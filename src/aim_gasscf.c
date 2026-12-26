/*
 * aim_gasscf.c — AIM-Guided GASSCF / CASSCF Active-Space Selection via Real-Space Basin Overlap S_ij(Omega_A)
 *
 * Works without requiring atom-centered basis functions: discovers topological attractors and their
 * zero-flux basins directly from electron density, evaluates full MO/NO + overlap-metric orthogonalized virtual
 * basin overlap matrices S_ij(Omega_A), and ranks occupied/correlating orbitals by target-basin localization
 * and inter-basin boundary entanglement 4 w_i (1 - w_i) to generate host-ready GASSCF input cards.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim/observables.h"
#include "aim/gasscf_ensemble.h"
#include "aim_gasscf_ensemble_internal.h"
#include "aim_gasscf_export_internal.h"
#include "aim_gasscf_electric.h"
#include "aim_gasscf_multiroot.h"
#include "aim_gasscf_spin_projector.h"
#include "aim_gasscf_joint.h"
#include "aim_gasscf_ci_manifold.h"
#include "aim_sym_det_action.h"
#include "aim_sym_axial.h"

#include <ctype.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* Exact projected diagonalization is inexpensive for the small determinant
 * spaces used by normal GAS controls. Larger spaces remain matrix-free. */
enum { AIM_GASSCF_CI_DENSE_DETERMINANT_LIMIT = 512 };

static double aim_gas_ensemble_ci_dot_local(int32_t n, const double *a, const double *b)
{
    long double sum = 0.0L;
    long double correction = 0.0L;
    for (int32_t i = 0; i < n; ++i) {
        const long double term = (long double)a[i] * (long double)b[i] - correction;
        const long double next = sum + term;
        correction = (next - sum) - term;
        sum = next;
    }
    return (double)sum;
}

static int aim_gas_is_selected(int32_t atom_idx, int32_t n_sel, const int32_t *sel_1based)
{
    if (n_sel <= 0 || !sel_1based) return 1;
    for (int32_t i = 0; i < n_sel; ++i) {
        if (sel_1based[i] == atom_idx + 1) return 1;
    }
    return 0;
}

/* The rows 0 .. n_have - 1 of C_full_out are orthonormal in the overlap metric: complete them to n_orb_tot rows by the AO
 * complement, two-pass Gram-Schmidt in AO order. */
static int32_t aim_gas_complete_orthonormal_rows(
    int32_t nao, int32_t n_have, int32_t n_orb_tot, const double *S_ao, double *C_full_out)
{
    if (n_have >= n_orb_tot) return AIM_OK;
    int32_t cur = n_have;
    if ((size_t)nao > SIZE_MAX / (2u * sizeof(double))) return AIM_ERR_RANGE;
    if ((size_t)n_orb_tot > SIZE_MAX / (size_t)nao / sizeof(double)) return AIM_ERR_RANGE;
    double *work = (double *)malloc(2u * (size_t)nao * sizeof(double));
    double *s_orb = (double *)calloc((size_t)n_orb_tot * (size_t)nao, sizeof(double));
    if (!work || !s_orb) { free(work); free(s_orb); return AIM_ERR_NOMEM; }
    double *vec = work, *svec = work + nao;

    /* Cache S*C for the existing orthonormal orbitals. Each cached row stores
     * (S*C_j)^T so every Gram-Schmidt subtraction updates both vectors with
     * Level-1 BLAS instead of recomputing a full matrix-vector product. */
    int32_t rc = aim_dgemm(0, 1, cur, nao, nao, 1.0, C_full_out, S_ao, 0.0, s_orb);
    if (rc != AIM_OK) { free(work); free(s_orb); return rc; }

    for (int32_t mu = 0; mu < nao && cur < n_orb_tot; ++mu) {
        memset(vec, 0, (size_t)nao * sizeof(double));
        vec[mu] = 1.0;
        rc = aim_dgemv(0, nao, nao, 1.0, S_ao, vec, 0.0, svec);
        if (rc != AIM_OK) { free(work); free(s_orb); return rc; }
        for (int pass = 0; pass < 2; ++pass) {
            for (int32_t j = 0; j < cur; ++j) {
                const double *Cj = C_full_out + (size_t)j * (size_t)nao;
                const double *SCj = s_orb + (size_t)j * (size_t)nao;
                double dot = 0.0;
                rc = aim_ddot(nao, Cj, svec, &dot);
                if (rc == AIM_OK) rc = aim_daxpy(nao, -dot, Cj, vec);
                if (rc == AIM_OK) rc = aim_daxpy(nao, -dot, SCj, svec);
                if (rc != AIM_OK) { free(work); free(s_orb); return rc; }
            }
        }
        double norm2 = 0.0;
        rc = aim_ddot(nao, vec, svec, &norm2);
        if (rc != AIM_OK) { free(work); free(s_orb); return rc; }
        if (norm2 > 1e-10 * S_ao[(size_t)mu * (size_t)nao + (size_t)mu]) {
            double inv = 1.0 / sqrt(norm2);
            double *Cnew = C_full_out + (size_t)cur * (size_t)nao;
            double *SCnew = s_orb + (size_t)cur * (size_t)nao;
            rc = aim_dcopy(nao, vec, Cnew);
            if (rc == AIM_OK) rc = aim_dscal(nao, inv, Cnew);
            if (rc == AIM_OK) rc = aim_dcopy(nao, svec, SCnew);
            if (rc == AIM_OK) rc = aim_dscal(nao, inv, SCnew);
            if (rc != AIM_OK) { free(work); free(s_orb); return rc; }
            ++cur;
        }
    }
    free(work);
    free(s_orb);
    return cur == n_orb_tot ? AIM_OK : AIM_ERR_PRECISION;
}

static int32_t aim_gas_build_full_orthonormal_orbitals(
    const aim_wfn *wfn, int32_t n_orb_tot, const double *S_ao, double *C_full_out)
{
    int32_t nao = wfn->nao;
    int32_t n_no = wfn->n_no;
    /* Copy existing MO/NOs first (rows 0 .. n_no - 1) */
    for (int32_t i = 0; i < n_no && i < n_orb_tot; ++i) {
        memcpy(C_full_out + (size_t)i * (size_t)nao,
               wfn->no_C + (size_t)i * (size_t)nao,
               (size_t)nao * sizeof(double));
    }
    return aim_gas_complete_orthonormal_rows(nao, n_no, n_orb_tot, S_ao, C_full_out);
}

/* A seed that is an exact restricted or restricted-open-shell determinant: the doubly occupied rows, then the singly occupied
 * rows with their spin, and a density matrix that is the density of those rows. Correlated and otherwise unsupported
 * occupations have no determinant Fock operator. */
static int aim_gas_seed_is_determinant(const aim_wfn *seed)
{
    return seed && seed->no_C && seed->no_occ && seed->dm1_ao && !seed->mo_C_im && !seed->wfx_is_spinor &&
           !seed->no_exchange && !seed->pair_unavailable && seed->xc_is_det_exchange &&
           seed->xc_tier == AIM_XC_HF_EXCHANGE;
}

/* The Fock operator F = h + J(D) - (K(D_alpha) + K(D_beta)) / 2 of the determinant that the n_no rows describe, in the AO basis.
 * The densities are the alpha and beta densities of the rows (doubly occupied: both; singly occupied: the spin of the row). They are
 * the density that the seed carries when the two agree to the tolerance of the symmetry state of the run (ten times the convergence
 * that the seed declares, at least 1e-8): a seed that is symmetric only to its own convergence is also a determinant only to
 * that. *supported_out is 0, and F is not formed, when the occupations are not a determinant or the densities do not agree. */
static int32_t aim_gas_seed_determinant_fock(
    aim_ctx *ctx, const aim_wfn *seed, const aim_ints *ints, aim_gas_sym *sym, const double *h_ao,
    const double *rows, double *F, int *supported_out)
{
    if (!ctx || !seed || !ints || !sym || !h_ao || !rows || !F || !supported_out || seed->nao < 1) return AIM_ERR_ARG;
    *supported_out = 0;
    const int32_t nao = seed->nao;
    if ((size_t)nao > SIZE_MAX / (size_t)nao / sizeof(double) ||
        (size_t)nao * (size_t)nao > SIZE_MAX / (6u * sizeof(double))) return AIM_ERR_RANGE;
    const size_t nn = (size_t)nao * (size_t)nao;
    double *work = (double *)calloc(6u * nn, sizeof(double));
    if (!work) return AIM_ERR_NOMEM;
    double *D_alpha = work;
    double *D_beta = D_alpha + nn;
    double *J_alpha = D_beta + nn;
    double *J_beta = J_alpha + nn;
    double *K_alpha = J_beta + nn;
    double *K_beta = K_alpha + nn;
    int32_t rc = AIM_OK;
    int supported = 1;
    for (int32_t i = 0; i < seed->n_no && rc == AIM_OK; ++i) {
        const double occ = seed->no_occ[i];
        const double *ci = rows + (size_t)i * (size_t)nao;
        const uint8_t spin = seed->no_spin ? seed->no_spin[i] : AIM_SPIN_ANY;
        int alpha = 0, beta = 0;
        if (fabs(occ) <= 1e-10) continue;
        if (fabs(occ - 2.0) <= 1e-10) alpha = beta = 1;
        else if (fabs(occ - 1.0) <= 1e-10 && spin == AIM_SPIN_ALPHA) alpha = 1;
        else if (fabs(occ - 1.0) <= 1e-10 && spin == AIM_SPIN_BETA) beta = 1;
        else { supported = 0; break; }
        if (alpha) rc = aim_dger(nao, nao, 1.0, ci, ci, D_alpha, nao);
        if (rc == AIM_OK && beta) rc = aim_dger(nao, nao, 1.0, ci, ci, D_beta, nao);
    }
    if (rc == AIM_OK && supported) {
        /* twice the state tolerance: the rows may have been moved by the state tolerance in each spin density by the symmetrization
         * of the rows (aim_gas_symmetrize_determinant_rows), and the total density is the sum of the two */
        const double density_tolerance = 2.0 * fmax(1e-8, aim_gas_sym_state_tol(sym));
        double density_defect = 0.0, density_scale = 1.0;
        for (size_t u = 0u; u < nn; ++u) {
            density_defect = fmax(density_defect, fabs(D_alpha[u] + D_beta[u] - seed->dm1_ao[u]));
            density_scale = fmax(density_scale, fabs(seed->dm1_ao[u]));
        }
        if (!(density_defect <= density_tolerance * density_scale)) supported = 0;
    }
    if (rc == AIM_OK && supported)
        rc = aim_gas_sym_jk(sym, ctx, ints, AIM_GAS_PASS_FOCK, 2, D_alpha, J_alpha, K_alpha);
    if (rc == AIM_OK && supported) {
        for (size_t u = 0u; u < nn; ++u)
            F[u] = h_ao[u] + J_alpha[u] + J_beta[u] - 0.5 * (K_alpha[u] + K_beta[u]);
        *supported_out = 1;
    }
    free(work);
    return rc;
}

/* The rows [n_have, n_orb_tot) of C_full, the orthogonal complement of the first n_have, replaced by the eigenvectors of the
 * Fock operator F projected into the complement, in ascending energy. */
static int32_t aim_gas_canonicalize_complement_rows(
    const double *F, int32_t nao, int32_t n_have, int32_t n_orb_tot, double *C_full)
{
    if (!F || !C_full || nao < 1 || n_have < 0 || n_orb_tot < n_have) return AIM_ERR_ARG;
    const int32_t n_missing = n_orb_tot - n_have;
    if (n_missing < 1) return AIM_OK;
    if ((size_t)n_missing > SIZE_MAX / (size_t)nao / sizeof(double) ||
        (size_t)n_missing > SIZE_MAX / (size_t)n_missing / sizeof(double)) return AIM_ERR_RANGE;
    double *tmp = (double *)malloc((size_t)n_missing * (size_t)nao * sizeof(double));
    double *fsub = (double *)malloc((size_t)n_missing * (size_t)n_missing * sizeof(double));
    double *eval = (double *)malloc((size_t)n_missing * sizeof(double));
    double *evec = (double *)malloc((size_t)n_missing * (size_t)n_missing * sizeof(double));
    double *cnew = (double *)malloc((size_t)n_missing * (size_t)nao * sizeof(double));
    int32_t rc = (tmp && fsub && eval && evec && cnew) ? AIM_OK : AIM_ERR_NOMEM;
    double *C_virt = C_full + (size_t)n_have * (size_t)nao;
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_missing, nao, nao, 1.0, C_virt, F, 0.0, tmp);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_missing, n_missing, nao, 1.0, tmp, C_virt, 0.0, fsub);
    if (rc == AIM_OK) {
        for (int32_t p = 0; p < n_missing; ++p)
            for (int32_t q = p + 1; q < n_missing; ++q) {
                const double average = 0.5 * (fsub[(size_t)p * (size_t)n_missing + (size_t)q] +
                                              fsub[(size_t)q * (size_t)n_missing + (size_t)p]);
                fsub[(size_t)p * (size_t)n_missing + (size_t)q] = average;
                fsub[(size_t)q * (size_t)n_missing + (size_t)p] = average;
            }
        rc = aim_dsyev(n_missing, fsub, eval, evec);
    }
    if (rc == AIM_OK) rc = aim_dgemm(1, 0, n_missing, nao, n_missing, 1.0, evec, C_virt, 0.0, cnew);
    if (rc == AIM_OK) memcpy(C_virt, cnew, (size_t)n_missing * (size_t)nao * sizeof(double));
    free(tmp); free(fsub); free(eval); free(evec); free(cnew);
    return rc;
}

/* The seed of a native SCF is symmetric to the convergence that it declares (1e-7), not to rounding: the asymmetry of its density
 * and of its rows is noise of that size, and the certificates of the solver (the Stiefel projections of the CI tangent at 1e-8,
 * the idempotence of the orbital projector at 2e-9) are tighter than it. Which of them a given run passes then depends on the
 * rounding of the seed, that is on the number of threads that made it (the E multiplet of CH3 runs with a frame whose stabilizer
 * action is defective by 1e-11 from one thread and by 2e-7 from two). A determinant seed whose density is invariant to the state
 * tolerance under a subgroup of the group of the integrals has its occupied rows replaced by their projections on the range of the
 * density projected onto the invariant part, orthonormalised in each block (the closed rows, the singly occupied rows) by Loewdin:
 * the rows keep their positions and their identities (a row moves by the noise that it carried) and the spans that the partition into
 * spaces draws from them are exactly invariant. A density that is invariant to rounding already (the change is below
 * AIM_GAS_SEED_SYMMETRY_FLOOR) is left as it is, and so is a state that is not symmetric (a 2Pi radical: no subgroup is left). *changed_out
 * says whether the rows were replaced. */
#define AIM_GAS_SEED_SYMMETRY_FLOOR 1e-13

static int32_t aim_gas_symmetrize_determinant_rows(
    const aim_wfn *seed, aim_gas_sym *sym, const double *S_ao, int32_t n_rows, double *C_rows, int *changed_out)
{
    if (!seed || !sym || !S_ao || !C_rows || !changed_out || seed->nao < 1) return AIM_ERR_ARG;
    *changed_out = 0;
    if (!aim_gas_seed_is_determinant(seed) || seed->n_no < 1 || seed->n_no > n_rows) return AIM_OK;
    const int32_t nao = seed->nao, n_no = seed->n_no;
    int32_t n_closed = 0, n_open = 0;
    while (n_closed < n_no && fabs(seed->no_occ[n_closed] - 2.0) <= 1e-10) ++n_closed;
    for (int32_t i = n_closed; i < n_no; ++i) {
        const uint8_t spin = seed->no_spin ? seed->no_spin[i] : AIM_SPIN_ANY;
        if (fabs(seed->no_occ[i] - 1.0) > 1e-10 || spin != AIM_SPIN_ALPHA) return AIM_OK;
        ++n_open;
    }
    if ((size_t)nao > SIZE_MAX / (size_t)nao / sizeof(double) ||
        (size_t)nao * (size_t)nao > SIZE_MAX / (4u * sizeof(double))) return AIM_ERR_RANGE;
    const size_t nn = (size_t)nao * (size_t)nao;
    double *work = (double *)calloc(3u * nn + (size_t)n_no * (size_t)nao * 2u, sizeof(double));
    if (!work) return AIM_ERR_NOMEM;
    double *D = work;             /* [alpha, beta] densities of the rows, projected in place */
    double *P_open = work + 2u * nn;
    double *SC = work + 3u * nn;  /* [n_no * nao] S C */
    double *Cp = SC + (size_t)n_no * (size_t)nao;
    int32_t rc = AIM_OK;
    for (int32_t i = 0; i < n_no && rc == AIM_OK; ++i) {
        const double *ci = C_rows + (size_t)i * (size_t)nao;
        rc = aim_dger(nao, nao, 1.0, ci, ci, D, nao);                      /* alpha: closed and open */
        if (rc == AIM_OK && i < n_closed) rc = aim_dger(nao, nao, 1.0, ci, ci, D + nn, nao); /* beta: closed */
    }
    int32_t n_ops_used = 1;
    double change = 0.0;
    if (rc == AIM_OK) rc = aim_gas_sym_symmetrize_densities(sym, 2, D, &n_ops_used, &change);
    if (rc != AIM_OK || n_ops_used <= 1 || !(change > AIM_GAS_SEED_SYMMETRY_FLOOR)) { free(work); return rc; }
    for (size_t u = 0u; u < nn; ++u) P_open[u] = D[u] - D[nn + u];
    rc = aim_dgemm(0, 0, n_no, nao, nao, 1.0, C_rows, S_ao, 0.0, SC);
    /* the rows projected onto the symmetric spans: closed rows on the range of the beta density, open rows on that of alpha - beta */
    if (rc == AIM_OK && n_closed > 0) rc = aim_dgemm(0, 0, n_closed, nao, nao, 1.0, SC, D + nn, 0.0, Cp);
    if (rc == AIM_OK && n_open > 0)
        rc = aim_dgemm(0, 0, n_open, nao, nao, 1.0, SC + (size_t)n_closed * (size_t)nao, P_open, 0.0,
                       Cp + (size_t)n_closed * (size_t)nao);
    /* Loewdin orthonormalization of each block in the overlap metric */
    const int32_t block_first[2] = {0, n_closed}, block_size[2] = {n_closed, n_open};
    for (int b = 0; b < 2 && rc == AIM_OK; ++b) {
        const int32_t k = block_size[b];
        if (k < 1) continue;
        double *rows = Cp + (size_t)block_first[b] * (size_t)nao;
        double *Srows = (double *)malloc((size_t)k * (size_t)nao * sizeof(double));
        double *G = (double *)malloc((size_t)k * (size_t)k * sizeof(double));
        double *ev = (double *)malloc((size_t)k * sizeof(double));
        double *V = (double *)malloc((size_t)k * (size_t)k * sizeof(double));
        double *X = (double *)malloc((size_t)k * (size_t)k * sizeof(double));
        double *out = (double *)malloc((size_t)k * (size_t)nao * sizeof(double));
        double *cross = b == 1 && n_closed > 0 ? (double *)malloc((size_t)k * (size_t)n_closed * sizeof(double)) : NULL;
        if (!Srows || !G || !ev || !V || !X || !out || (b == 1 && n_closed > 0 && !cross)) rc = AIM_ERR_NOMEM;
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, k, nao, nao, 1.0, rows, S_ao, 0.0, Srows);
        if (rc == AIM_OK && cross) {
            /* the projections of the two blocks are orthogonal to the second order of the asymmetry: remove the rest from the open
             * rows (the closed rows have been orthonormalized) so that the occupied rows are orthonormal to rounding */
            rc = aim_dgemm(0, 1, k, n_closed, nao, 1.0, Srows, Cp, 0.0, cross);
            if (rc == AIM_OK) rc = aim_dgemm(0, 0, k, nao, n_closed, -1.0, cross, Cp, 1.0, rows);
            if (rc == AIM_OK) rc = aim_dgemm(0, 0, k, nao, nao, 1.0, rows, S_ao, 0.0, Srows);
        }
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, k, k, nao, 1.0, Srows, rows, 0.0, G);
        if (rc == AIM_OK) {
            for (int32_t p = 0; p < k; ++p)
                for (int32_t q = p + 1; q < k; ++q) {
                    const double average = 0.5 * (G[(size_t)p * (size_t)k + (size_t)q] + G[(size_t)q * (size_t)k + (size_t)p]);
                    G[(size_t)p * (size_t)k + (size_t)q] = average;
                    G[(size_t)q * (size_t)k + (size_t)p] = average;
                }
            rc = aim_dsyev(k, G, ev, V);
        }
        if (rc == AIM_OK) {
            /* the projected rows differ from the rows by noise: their overlap matrix is the identity to that noise; anything else is
             * a density that does not describe these rows, and they are left alone */
            for (int32_t j = 0; j < k; ++j) if (!(ev[j] > 0.5 && ev[j] < 1.5)) { rc = AIM_ERR_UNSUPPORTED; break; }
        }
        if (rc == AIM_OK) {
            for (int32_t p = 0; p < k; ++p)
                for (int32_t q = 0; q < k; ++q) {
                    double v = 0.0;
                    for (int32_t j = 0; j < k; ++j)
                        v += V[(size_t)p * (size_t)k + (size_t)j] * V[(size_t)q * (size_t)k + (size_t)j] / sqrt(ev[j]);
                    X[(size_t)p * (size_t)k + (size_t)q] = v;
                }
            rc = aim_dgemm(0, 0, k, nao, k, 1.0, X, rows, 0.0, out);
        }
        if (rc == AIM_OK) memcpy(rows, out, (size_t)k * (size_t)nao * sizeof(double));
        free(Srows); free(G); free(ev); free(V); free(X); free(out); free(cross);
    }
    if (rc == AIM_ERR_UNSUPPORTED) { free(work); return AIM_OK; }
    if (rc == AIM_OK) {
        memcpy(C_rows, Cp, (size_t)n_no * (size_t)nao * sizeof(double));
        *changed_out = 1;
    }
    free(work);
    return rc;
}

/* When a determinant seed supplies occupied orbitals but no virtual frame, AO-order
 * completion is not a meaningful active-space ordering. Preserve every supplied row
 * and diagonalize the exact seed RHF/ROHF Fock only inside the appended orthogonal
 * complement. Correlated seeds do not have a determinant Fock and retain the
 * established complement behavior. */
static int32_t aim_gas_canonicalize_missing_determinant_virtuals(
    aim_ctx *ctx, const aim_wfn *seed, const aim_ints *ints, aim_gas_sym *sym, int32_t n_orb_tot,
    const double *h_ao, double *C_full)
{
    if (!ctx || !seed || !ints || !sym || !h_ao || !C_full || seed->nao < 1 ||
        n_orb_tot < 1 || seed->n_no < 0) return AIM_ERR_ARG;
    const int32_t nao = seed->nao;
    if (seed->n_no >= n_orb_tot) return AIM_OK;
    if (!aim_gas_seed_is_determinant(seed)) return AIM_OK;
    if ((size_t)nao > SIZE_MAX / (size_t)nao / sizeof(double) ||
        (size_t)n_orb_tot > SIZE_MAX / (size_t)nao / sizeof(double)) return AIM_ERR_RANGE;
    double *F = (double *)calloc((size_t)nao * (size_t)nao, sizeof(double));
    if (!F) return AIM_ERR_NOMEM;
    int supported = 0;
    int32_t rc = aim_gas_seed_determinant_fock(ctx, seed, ints, sym, h_ao, C_full, F, &supported);
    if (rc == AIM_OK && supported)
        rc = aim_gas_canonicalize_complement_rows(F, nao, seed->n_no, n_orb_tot, C_full);
    free(F);
    return rc;
}

/* The closed rows of a determinant seed (the leading rows of occupation two), replaced by the eigenvectors of the Fock operator F
 * in the closed space, in ascending energy. A determinant does not fix a basis of its closed space: any rotation among the
 * doubly occupied rows is the same state. The native Newton SCF rotates only occupied-virtual pairs, so its closed rows are in
 * the basis that its steps left them in, neither energy ordered nor adapted to the point group, with the Fock operator coupling
 * them (0.14 Ha and more for every seed of the point-group tests). The canonical basis is the one in which the highest closed
 * orbitals are the frontier orbitals and, for a symmetric operator, each row is of one irrep. */
static int32_t aim_gas_semicanonicalize_closed_rows(
    const aim_wfn *seed, const double *F, double *C_rows)
{
    if (!seed || !F || !C_rows || seed->nao < 1 || !seed->no_occ) return AIM_ERR_ARG;
    const int32_t nao = seed->nao;
    int32_t n_closed = 0;
    while (n_closed < seed->n_no && fabs(seed->no_occ[n_closed] - 2.0) <= 1e-10) ++n_closed;
    for (int32_t i = n_closed; i < seed->n_no; ++i)
        if (fabs(seed->no_occ[i] - 2.0) <= 1e-10) return AIM_OK; /* the doubly occupied rows are not the leading block */
    if (n_closed < 2) return AIM_OK;
    const size_t nc = (size_t)n_closed;
    double *tmp = (double *)malloc(nc * (size_t)nao * sizeof(double));
    double *fsub = (double *)malloc(nc * nc * sizeof(double));
    double *eval = (double *)malloc(nc * sizeof(double));
    double *evec = (double *)malloc(nc * nc * sizeof(double));
    double *cnew = (double *)malloc(nc * (size_t)nao * sizeof(double));
    int32_t rc = (tmp && fsub && eval && evec && cnew) ? AIM_OK : AIM_ERR_NOMEM;
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_closed, nao, nao, 1.0, C_rows, F, 0.0, tmp);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_closed, n_closed, nao, 1.0, tmp, C_rows, 0.0, fsub);
    if (rc == AIM_OK) {
        for (size_t p = 0u; p < nc; ++p)
            for (size_t q = p + 1u; q < nc; ++q) {
                const double average = 0.5 * (fsub[p * nc + q] + fsub[q * nc + p]);
                fsub[p * nc + q] = average;
                fsub[q * nc + p] = average;
            }
        rc = aim_dsyev(n_closed, fsub, eval, evec);
    }
    if (rc == AIM_OK) rc = aim_dgemm(1, 0, n_closed, nao, n_closed, 1.0, evec, C_rows, 0.0, cnew);
    if (rc == AIM_OK) memcpy(C_rows, cnew, nc * (size_t)nao * sizeof(double));
    free(tmp); free(fsub); free(eval); free(evec); free(cnew);
    return rc;
}

/* The frame of a determinant seed in its canonical basis, for a seed whose supplied rows are a poor basis of the spaces that a
 * GAS partition draws (aim_gas_ensemble_repair_seed_frame): the occupied rows with the symmetry noise of the seed removed (the
 * adaptation of all of them as one space to the irreps of the group, which projects a row that carries a small admixture of
 * another irrep and leaves a multiplet in its supplied orientation), the closed rows in the canonical basis of the Fock operator
 * of that determinant, in ascending energy, and the orthogonal complement as its eigenvectors, in ascending energy. Every
 * operator is built from the cleaned rows, so a seed that is symmetric to the tolerance of its symmetry state gives a frame
 * that is symmetric to rounding. *built_out is 0 when the seed is not a supported determinant, supplies virtual rows, or its
 * density is not that of its rows; C_out [n_orb_tot * nao] is then not written. */
static int32_t aim_gas_build_canonical_determinant_frame(
    aim_ctx *ctx, const aim_wfn *seed, const aim_ints *ints, aim_gas_sym *sym,
    const double *S_ao, const double *h_ao, int32_t n_orb_tot, const double *supplied_rows,
    double *C_out, int *built_out)
{
    if (!ctx || !seed || !ints || !sym || !S_ao || !h_ao || !supplied_rows || !C_out || !built_out || seed->nao < 1 ||
        n_orb_tot < 1 || seed->n_no < 1) return AIM_ERR_ARG;
    *built_out = 0;
    if (!aim_gas_seed_is_determinant(seed) || seed->n_no > n_orb_tot) return AIM_OK;
    const int32_t nao = seed->nao, n_no = seed->n_no;
    for (int32_t i = 0; i < n_no; ++i)   /* every supplied row is occupied: the virtual rows are the solver's to build */
        if (!(seed->no_occ[i] > 0.5)) return AIM_OK;
    if ((size_t)nao > SIZE_MAX / (size_t)nao / sizeof(double) ||
        (size_t)n_orb_tot > SIZE_MAX / (size_t)nao / sizeof(double)) return AIM_ERR_RANGE;
    double *F = (double *)calloc((size_t)nao * (size_t)nao, sizeof(double));
    if (!F) return AIM_ERR_NOMEM;
    memcpy(C_out, supplied_rows, (size_t)n_no * (size_t)nao * sizeof(double));
    /* the adaptation restores the rows and reports success when it cannot adapt them (no group, no verified labels) */
    int32_t rc = aim_gas_sym_clean_rows(sym, S_ao, n_no, C_out);
    int supported = 0;
    if (rc == AIM_OK) rc = aim_gas_seed_determinant_fock(ctx, seed, ints, sym, h_ao, C_out, F, &supported);
    if (rc == AIM_OK && supported) rc = aim_gas_semicanonicalize_closed_rows(seed, F, C_out);
    if (rc == AIM_OK && supported) rc = aim_gas_complete_orthonormal_rows(nao, n_no, n_orb_tot, S_ao, C_out);
    if (rc == AIM_OK && supported) rc = aim_gas_canonicalize_complement_rows(F, nao, n_no, n_orb_tot, C_out);
    free(F);
    if (rc == AIM_OK && supported) *built_out = 1;
    return rc;
}

static int32_t aim_gas_build_seed_orthonormal_space(
    const aim_wfn *wfn, int32_t n_orb_tot, const double *S_ao,
    const double *S_eigenvalues, const double *S_eigenvectors, double *C_seed_out)
{
    if (!wfn || n_orb_tot < 1 || !S_ao || !S_eigenvalues || !S_eigenvectors ||
        !C_seed_out || !wfn->no_C || wfn->nao < 1 || wfn->n_no < 0) return AIM_ERR_ARG;
    const int32_t nao = wfn->nao;
    if ((size_t)n_orb_tot > SIZE_MAX / (size_t)nao / sizeof(double) ||
        (size_t)nao > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    const double s_max = S_eigenvalues[nao - 1] > 0.0 ? S_eigenvalues[nao - 1] : 1.0;
    int32_t current = 0;
    double *svec = (double *)malloc((size_t)nao * sizeof(double));
    if (!svec) return AIM_ERR_NOMEM;
    int32_t rc = AIM_OK;
    for (int32_t pass = 0; pass < 2 && current < n_orb_tot && rc == AIM_OK; ++pass) {
        const int32_t source_count = pass == 0 ? wfn->n_no : nao;
        for (int32_t source = 0; source < source_count && current < n_orb_tot; ++source) {
            double *dst = C_seed_out + (size_t)current * (size_t)nao;
            if (pass == 0) {
                memcpy(dst, wfn->no_C + (size_t)source * (size_t)nao,
                       (size_t)nao * sizeof(double));
            } else {
                if (!(S_eigenvalues[source] > 1e-9 * s_max)) continue;
                const double inverse_root = 1.0 / sqrt(S_eigenvalues[source]);
                for (int32_t mu = 0; mu < nao; ++mu)
                    dst[mu] = S_eigenvectors[(size_t)mu * (size_t)nao + (size_t)source] * inverse_root;
            }
            for (int32_t pass_gs = 0; pass_gs < 2 && rc == AIM_OK; ++pass_gs) {
                rc = aim_dgemv(0, nao, nao, 1.0, S_ao, dst, 0.0, svec);
                for (int32_t prior = 0; prior < current && rc == AIM_OK; ++prior) {
                    const double *c_prior = C_seed_out + (size_t)prior * (size_t)nao;
                    double overlap = 0.0;
                    rc = aim_ddot(nao, c_prior, svec, &overlap);
                    if (rc == AIM_OK) rc = aim_daxpy(nao, -overlap, c_prior, dst);
                }
            }
            if (rc != AIM_OK) break;
            rc = aim_dgemv(0, nao, nao, 1.0, S_ao, dst, 0.0, svec);
            double norm_squared = 0.0;
            if (rc == AIM_OK) rc = aim_ddot(nao, dst, svec, &norm_squared);
            if (rc != AIM_OK) break;
            if (norm_squared > 1e-10) {
                rc = aim_dscal(nao, 1.0 / sqrt(norm_squared), dst);
                if (rc == AIM_OK) ++current;
            }
        }
    }
    free(svec);
    if (rc != AIM_OK) return rc;
    return current == n_orb_tot ? AIM_OK : AIM_ERR_PRECISION;
}

int32_t aim_select_gasscf_active_space(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_selected_basins,
    const int32_t *selected_basins_1based,
    int32_t max_active_orb,
    const char *host_slug_opt,
    aim_gasscf_plan *plan_out,
    int32_t orb_cap,
    aim_gasscf_orbital_entry *orbs_out)
{
    if (!wfn || !plan_out || n_selected_basins < 0 || orb_cap < 0 ||
        (n_selected_basins && !selected_basins_1based) || (orb_cap > 0 && !orbs_out)) return AIM_ERR_ARG;
    const char *host = host_slug_opt && *host_slug_opt ? host_slug_opt : "dirac";
    if (strcmp(host, "dirac") && strcmp(host, "dirac_neo") && strcmp(host, "dirac-neo") && strcmp(host, "openmolcas") &&
        strcmp(host, "pyscf") && strcmp(host, "pyscf_cneo")) return AIM_ERR_UNSUPPORTED;
    int32_t nao = wfn->nao;
    int32_t nat = wfn->n_atoms;
    if (nao <= 0 || nat <= 0 || !wfn->no_C || !wfn->no_occ) return AIM_ERR_ARG;

    if (wfn->mo_C_im || wfn->n_no > nao) return AIM_ERR_UNSUPPORTED;
    if ((size_t)nat > SIZE_MAX / (size_t)nao / (size_t)nao / sizeof(double) ||
        (size_t)nat > SIZE_MAX / (size_t)nat / sizeof(double)) return AIM_ERR_RANGE;
    for (int32_t i = 0; i < n_selected_basins; ++i) {
        if (selected_basins_1based[i] < 1 || selected_basins_1based[i] > nat) return AIM_ERR_RANGE;
    }
    memset(plan_out, 0, sizeof(*plan_out));

    /* Compute AO overlap S_ao to guarantee complete orthonormal occupied + virtual space */
    size_t n2 = (size_t)nao * (size_t)nao;
    double *S_ao = (double *)calloc(n2, sizeof(double));
    if (!S_ao) return AIM_ERR_NOMEM;
    int32_t rc = aim_md_int1e(wfn, S_ao, NULL, NULL);
    if (rc != AIM_OK) { free(S_ao); return rc; }

    int32_t n_orb = nao;
    double *C_full = (double *)calloc((size_t)n_orb * (size_t)nao, sizeof(double));
    double *occ_full = (double *)calloc((size_t)n_orb, sizeof(double));
    if (!C_full || !occ_full) {
        free(S_ao); free(C_full); free(occ_full);
        return AIM_ERR_NOMEM;
    }

    for (int32_t i = 0; i < wfn->n_no && i < n_orb; ++i) occ_full[i] = wfn->no_occ[i];
    rc = aim_gas_build_full_orthonormal_orbitals(wfn, n_orb, S_ao, C_full);
    if (rc != AIM_OK) {
        free(S_ao); free(C_full); free(occ_full);
        return rc;
    }

    /* Zero-occupation virtuals leave the physical density and all primitive centers
     * unchanged. Borrow the AO basis while evaluating the completed orbital set. */
    aim_wfn full = *wfn;
    full.n_no = n_orb;
    full.no_C = C_full;
    full.no_occ = occ_full;
    aim_aom_atom_result *aom_res = (aim_aom_atom_result *)calloc((size_t)nat, sizeof(aim_aom_atom_result));
    double *aom_full = (double *)calloc((size_t)nat * (size_t)n_orb * (size_t)n_orb, sizeof(double));
    double *del_full = (double *)calloc((size_t)nat * (size_t)nat, sizeof(double));
    if (!aom_res || !aom_full || !del_full) {
        free(aom_res); free(aom_full); free(del_full);
        free(S_ao); free(C_full); free(occ_full);
        return AIM_ERR_NOMEM;
    }

    rc = aim_compute_aom_localization(ctx, &full, nat, NULL,
                                      aom_res, aom_full, del_full, NULL);

    aim_gasscf_orbital_entry *entries = (aim_gasscf_orbital_entry *)calloc((size_t)n_orb, sizeof(aim_gasscf_orbital_entry));
    double *scores = (double *)calloc((size_t)n_orb, sizeof(double));
    if (!entries || !scores) {
        free(entries); free(scores); free(aom_res); free(aom_full); free(del_full);
        free(S_ao); free(C_full); free(occ_full);
        return AIM_ERR_NOMEM;
    }

    if (rc == AIM_OK) {
        int32_t sel_cnt = 0;
        double sel_e = 0.0, inter_di = 0.0;
        for (int32_t a = 0; a < nat; ++a) {
            if (aim_gas_is_selected(a, n_selected_basins, selected_basins_1based)) {
                ++sel_cnt;
                sel_e += aom_res[a].N;
                for (int32_t b = 0; b < nat; ++b) {
                    if (!aim_gas_is_selected(b, n_selected_basins, selected_basins_1based)) {
                        inter_di += del_full[(size_t)a * (size_t)nat + (size_t)b];
                    }
                }
            }
        }
        plan_out->n_orb = n_orb;
        plan_out->n_selected_basins = sel_cnt;
        plan_out->target_electron_sum = sel_e;
        plan_out->inter_region_deloc = inter_di;

        for (int32_t i = 0; i < n_orb; ++i) {
            double w_sel = 0.0, w_tot = 0.0;
            for (int32_t a = 0; a < nat; ++a) {
                double s_ii = aom_full[((size_t)a * (size_t)n_orb + (size_t)i) * (size_t)n_orb + (size_t)i];
                if (s_ii < 0.0) s_ii = 0.0;
                w_tot += s_ii;
                if (aim_gas_is_selected(a, n_selected_basins, selected_basins_1based)) w_sel += s_ii;
            }
            double w_norm = (w_tot > 1e-12) ? (w_sel / w_tot) : 0.0;
            if (w_norm > 1.0) w_norm = 1.0;
            double ent = 4.0 * w_norm * (1.0 - w_norm);

            entries[i].mo_index = i;
            entries[i].occupation = occ_full[i];
            entries[i].target_basin_weight = w_norm;
            entries[i].boundary_entanglement = ent;
            entries[i].gas_space = (occ_full[i] > 1e-3) ? AIM_GAS_INACTIVE_CORE : AIM_GAS_SECONDARY_VIRT;

            /* Score combines target-basin localization + covalent boundary entanglement + near-Fermi fractional occ */
            double frac = occ_full[i] * (2.0 - occ_full[i]);
            scores[i] = w_norm + 0.55 * ent + 0.35 * frac;
        }

        int use_cut = aim_ctx_param_is_set_key(ctx, "obs.gasscf_cutoff");
        double loc_cutoff = use_cut ? aim_ctx_param_f64_or(ctx, "obs.gasscf_cutoff", 0.20) : 0.0;
        int32_t eff_max_active = (max_active_orb > 0) ? max_active_orb
            : (aim_ctx_param_is_set_key(ctx, "obs.gasscf_max_active")
               ? (int32_t)aim_ctx_param_i64_or(ctx, "obs.gasscf_max_active", 6) : 0);
        int32_t budget = (eff_max_active > 0 && eff_max_active <= n_orb) ? eff_max_active
                       : ((eff_max_active > n_orb) ? n_orb : ((n_orb >= 6) ? 6 : n_orb));
        int32_t occ_budget = (budget + 1) / 2;
        int32_t virt_budget = budget - occ_budget;

        /* Select highest-scoring occupied orbitals -> GAS1 */
        for (int32_t pick = 0; pick < occ_budget; ++pick) {
            int32_t best = -1;
            double bval = -1.0;
            for (int32_t i = 0; i < n_orb; ++i) {
                if (entries[i].occupation > 1e-3 && entries[i].gas_space == AIM_GAS_INACTIVE_CORE &&
                    (!use_cut || entries[i].target_basin_weight >= loc_cutoff) &&
                    scores[i] > bval) {
                    bval = scores[i];
                    best = i;
                }
            }
            if (best < 0 && use_cut) {
                for (int32_t i = 0; i < n_orb; ++i) {
                    if (entries[i].occupation > 1e-3 && entries[i].gas_space == AIM_GAS_INACTIVE_CORE &&
                        scores[i] > bval) {
                        bval = scores[i];
                        best = i;
                    }
                }
            }
            if (best < 0) break;
            entries[best].gas_space = AIM_GAS1_ACTIVE_OCC;
        }

        /* Select highest-scoring correlating virtuals/weak NOs -> GAS2 */
        for (int32_t pick = 0; pick < virt_budget; ++pick) {
            int32_t best = -1;
            double bval = -1.0;
            for (int32_t i = 0; i < n_orb; ++i) {
                if (entries[i].occupation <= 1e-3 && entries[i].gas_space == AIM_GAS_SECONDARY_VIRT &&
                    (!use_cut || entries[i].target_basin_weight >= loc_cutoff) &&
                    scores[i] > bval) {
                    bval = scores[i];
                    best = i;
                }
            }
            if (best < 0 && use_cut) {
                for (int32_t i = 0; i < n_orb; ++i) {
                    if (entries[i].occupation <= 1e-3 && entries[i].gas_space == AIM_GAS_SECONDARY_VIRT &&
                        scores[i] > bval) {
                        bval = scores[i];
                        best = i;
                    }
                }
            }
            if (best < 0) break;
            entries[best].gas_space = AIM_GAS2_ACTIVE_CORR;
        }

        double e_act = 0.0;
        for (int32_t i = 0; i < n_orb; ++i) {
            if (entries[i].gas_space == AIM_GAS_INACTIVE_CORE) plan_out->n_inactive_orb += 1;
            else if (entries[i].gas_space == AIM_GAS1_ACTIVE_OCC) {
                plan_out->n_gas1_orb += 1;
                e_act += entries[i].occupation;
            } else if (entries[i].gas_space == AIM_GAS2_ACTIVE_CORR) {
                plan_out->n_gas2_orb += 1;
                e_act += entries[i].occupation;
            }
        }
        plan_out->n_active_orb = plan_out->n_gas1_orb + plan_out->n_gas2_orb;
        plan_out->n_active_elec = (int32_t)llround(e_act);

        if (strcmp(host, "openmolcas") == 0) {
            snprintf(plan_out->deck_snippet, sizeof(plan_out->deck_snippet),
                     "&RASSCF\n  Spin= 1\n  NactEl= %d 0 0\n  Inactive= %d\n  GAS= 2\n  %d / 0\n  %d / %d\n",
                     (int)plan_out->n_active_elec, (int)plan_out->n_inactive_orb,
                     (int)plan_out->n_gas1_orb, (int)plan_out->n_gas2_orb, (int)plan_out->n_active_elec);
        } else if (strcmp(host, "pyscf") == 0 || strcmp(host, "pyscf_cneo") == 0) {
            snprintf(plan_out->deck_snippet, sizeof(plan_out->deck_snippet),
                     "mc = mcscf.CASSCF(mf, %d, %d) # AIM basins: %d, N_target=%.3f, GAS1=%d GAS2=%d",
                     (int)plan_out->n_active_orb, (int)plan_out->n_active_elec,
                     (int)plan_out->n_selected_basins, plan_out->target_electron_sum,
                     (int)plan_out->n_gas1_orb, (int)plan_out->n_gas2_orb);
        } else {
            snprintf(plan_out->deck_snippet, sizeof(plan_out->deck_snippet),
                     "**WAVE FUNCTIONS\n.KRMCSCF\n*KRMCSCF\n.GAS SHELLS\n2\n%d %d / %d\n%d %d / %d\n.INACTIVE\n%d\n",
                     (int)(2 * plan_out->n_gas1_orb - 2), (int)(2 * plan_out->n_gas1_orb), (int)plan_out->n_gas1_orb,
                     (int)plan_out->n_active_elec, (int)plan_out->n_active_elec, (int)plan_out->n_gas2_orb,
                     (int)plan_out->n_inactive_orb);
        }

        if (orbs_out && orb_cap > 0) {
            int32_t nw = (n_orb < orb_cap) ? n_orb : orb_cap;
            memcpy(orbs_out, entries, (size_t)nw * sizeof(aim_gasscf_orbital_entry));
        }
    }

    free(entries); free(scores); free(aom_res); free(aom_full); free(del_full);
    free(S_ao); free(C_full); free(occ_full);
    return rc;
}

/* -------------------------------------------------------------------------
 * Spin-Pure Generalized Active Space SCF (GASSCF / CASSCF / RASSCF) Solver
 * ------------------------------------------------------------------------- */

/* The most determinants that the solver enumerates for one (n_alpha, n_beta) block of a CAS. A CAS with more is refused by name,
 * status AIM_ERR_RANGE, "GAS determinant enumeration". 4096 until 1.1.1 and 8192 from it, for the complete pi space of [8]annulene,
 * CAS(8,8), whose 4900 determinants the cap refused (CONVENTIONS.md, Section 9, the annulene-states item). What scales with the
 * cap: the determinant lists (8 bytes each); the excitation topology (built in n_det^2 pair tests and held in n_det times the
 * connectivity: 14 MB for CAS(8,8), 25 MB for CAS(6,9), 7056 determinants, the largest of the spaces under the cap); the Davidson
 * subspace of the single-root solver (24 vectors); the search space of the matrix-free ensemble solver (clipped below to 256 MiB
 * at the cap); the projected-Hessian certificate, which works in the reduced coordinates, with its rank bound and 64 MiB scratch
 * unchanged (aim_gasscf_ci_manifold.c); and the multiplet bundle check of aim_sym_rep.c (the same cap). */
#define AIM_GAS_MAX_DETS      8192
#define AIM_GAS_SPIN_PENALTY  2.0 /* Ha*(S^2 - S(S+1)); preserves pure-spin eigenstates exactly */
#define AIM_GAS_SQRT2         1.41421356237309504880168872420969808

typedef struct aim_gas_pair1 {
    int32_t i;
    int32_t j;
    int8_t  p;
    int8_t  q;
    int8_t  ph;
} aim_gas_pair1;

typedef struct aim_gas_pair2 {
    int32_t i;
    int32_t j;
    int8_t  p;
    int8_t  r;
    int8_t  q;
    int8_t  s;
    int8_t  ph;
} aim_gas_pair2;

typedef struct aim_gas_pair_ab {
    int32_t i;
    int32_t j;
    int8_t  pa;
    int8_t  qa;
    int8_t  pb;
    int8_t  qb;
    int8_t  ph;
} aim_gas_pair_ab;

typedef struct aim_gas_pair_sf {
    int32_t i;
    int32_t j;
    int8_t  ph;
} aim_gas_pair_sf;

typedef struct aim_gas_ci_topo {
    int32_t          n_act;
    int32_t          n_det;
    double          *s2_diag;
    size_t           n_a1, n_b1, n_aa2, n_bb2, n_ab2, n_sf;
    aim_gas_pair1   *a1;
    aim_gas_pair1   *b1;
    aim_gas_pair2   *aa2;
    aim_gas_pair2   *bb2;
    aim_gas_pair_ab *ab2;
    aim_gas_pair_sf *sf;
} aim_gas_ci_topo;

static int aim_gas_popcnt32(uint32_t x)
{
    int c = 0;
    while (x) {
        x &= (x - 1u);
        ++c;
    }
    return c;
}

static int aim_gas_ctz32(uint32_t x)
{
    int n = 0;
    if (!x) return 32;
    while ((x & 1u) == 0u) {
        x >>= 1;
        ++n;
    }
    return n;
}

static int aim_gas_phase_before(uint32_t str, int orb)
{
    uint32_t mask = (orb > 0) ? ((1u << orb) - 1u) : 0u;
    return (aim_gas_popcnt32(str & mask) & 1) ? -1 : 1;
}

static int aim_gas_diff1(uint32_t sa, uint32_t sb, int *p_out, int *q_out)
{
    uint32_t x = sa ^ sb;
    if (aim_gas_popcnt32(x) != 2) return 0;
    uint32_t rem = sa & x;
    uint32_t add = sb & x;
    if (aim_gas_popcnt32(rem) != 1 || aim_gas_popcnt32(add) != 1) return 0;
    int p = aim_gas_ctz32(rem);
    int q = aim_gas_ctz32(add);
    int ph = aim_gas_phase_before(sa, p);
    uint32_t mid = sa & ~(1u << p);
    ph *= aim_gas_phase_before(mid, q);
    *p_out = p;
    *q_out = q;
    return ph;
}

static int aim_gas_diff2(uint32_t sa, uint32_t sb, int *p_out, int *r_out, int *q_out, int *s_out)
{
    uint32_t x = sa ^ sb;
    if (aim_gas_popcnt32(x) != 4) return 0;
    uint32_t rem = sa & x;
    uint32_t add = sb & x;
    if (aim_gas_popcnt32(rem) != 2 || aim_gas_popcnt32(add) != 2) return 0;
    int p = aim_gas_ctz32(rem);
    int r = aim_gas_ctz32(rem & ~(1u << p));
    int q = aim_gas_ctz32(add);
    int s = aim_gas_ctz32(add & ~(1u << q));
    int ph = aim_gas_phase_before(sa, p);
    uint32_t t1 = sa & ~(1u << p);
    ph *= aim_gas_phase_before(t1, r);
    uint32_t t2 = t1 & ~(1u << r);
    ph *= aim_gas_phase_before(t2, s);
    uint32_t t3 = t2 | (1u << s);
    ph *= aim_gas_phase_before(t3, q);
    *p_out = p; *r_out = r; *q_out = q; *s_out = s;
    return ph;
}

static void aim_gas_ci_topo_free(aim_gas_ci_topo *tp)
{
    if (!tp) return;
    free(tp->s2_diag);
    free(tp->a1);
    free(tp->b1);
    free(tp->aa2);
    free(tp->bb2);
    free(tp->ab2);
    free(tp->sf);
    memset(tp, 0, sizeof(*tp));
}

static int32_t aim_gas_enumerate_dets(
    int32_t n_act, int32_t n_gas, const int32_t *gas_norb,
    const int32_t *cum_min, const int32_t *cum_max,
    int32_t n_a, int32_t n_b, int32_t max_dets,
    uint32_t **det_a_out, uint32_t **det_b_out, int32_t *n_det_out)
{
    if (n_act < 1 || n_act > AIM_GASSCF_MAX_ACT_ORBITALS || n_a < 0 || n_b < 0 ||
        n_a > n_act || n_b > n_act) {
        return AIM_ERR_RANGE;
    }
    uint32_t cum_mask[AIM_GASSCF_MAX_SPACES];
    int32_t sh = 0;
    for (int32_t g = 0; g < n_gas; ++g) {
        sh += gas_norb[g];
        cum_mask[g] = (sh >= 32) ? UINT32_MAX : ((1u << sh) - 1u);
    }

    int32_t n_str_a = 1, n_str_b = 1;
    uint32_t str_a[924], str_b[924]; /* max C(12, 6) = 924 */
    if (n_a == 0) {
        str_a[0] = 0u;
    } else {
        uint32_t limit = 1u << n_act;
        uint32_t cur = (1u << n_a) - 1u;
        int32_t cnt = 0;
        while (cur < limit) {
            str_a[cnt++] = cur;
            uint32_t c = cur & (uint32_t)(-(int32_t)cur);
            uint32_t r = cur + c;
            cur = (((r ^ cur) >> 2) / c) | r;
        }
        n_str_a = cnt;
    }
    if (n_b == 0) {
        str_b[0] = 0u;
    } else {
        uint32_t limit = 1u << n_act;
        uint32_t cur = (1u << n_b) - 1u;
        int32_t cnt = 0;
        while (cur < limit) {
            str_b[cnt++] = cur;
            uint32_t c = cur & (uint32_t)(-(int32_t)cur);
            uint32_t r = cur + c;
            cur = (((r ^ cur) >> 2) / c) | r;
        }
        n_str_b = cnt;
    }

    uint32_t *da = (uint32_t *)malloc((size_t)max_dets * sizeof(uint32_t));
    uint32_t *db = (uint32_t *)malloc((size_t)max_dets * sizeof(uint32_t));
    if (!da || !db) { free(da); free(db); return AIM_ERR_NOMEM; }

    int32_t nd = 0;
    for (int32_t ia = 0; ia < n_str_a; ++ia) {
        uint32_t ba = str_a[ia];
        for (int32_t ib = 0; ib < n_str_b; ++ib) {
            uint32_t bb = str_b[ib];
            int ok = 1;
            for (int32_t g = 0; g < n_gas; ++g) {
                int ce = aim_gas_popcnt32(ba & cum_mask[g]) + aim_gas_popcnt32(bb & cum_mask[g]);
                if (ce < cum_min[g] || ce > cum_max[g]) { ok = 0; break; }
            }
            if (!ok) continue;
            if (nd >= max_dets) {
                free(da); free(db);
                return AIM_ERR_RANGE;
            }
            da[nd] = ba;
            db[nd] = bb;
            ++nd;
        }
    }
    if (nd < 1) { free(da); free(db); return AIM_ERR_ARG; }
    *det_a_out = da;
    *det_b_out = db;
    *n_det_out = nd;
    return AIM_OK;
}

static int32_t aim_gas_build_ci_topo(
    int32_t n_act, int32_t n_det, const uint32_t *det_a, const uint32_t *det_b,
    int32_t two_spin_S, int32_t n_b_elec, aim_gas_ci_topo *tp)
{
    memset(tp, 0, sizeof(*tp));
    tp->n_act = n_act;
    tp->n_det = n_det;
    tp->s2_diag = (double *)malloc((size_t)n_det * sizeof(double));
    if (!tp->s2_diag) return AIM_ERR_NOMEM;

    double ms = 0.5 * (double)two_spin_S;
    double ms_term = ms * (ms + 1.0);
    for (int32_t i = 0; i < n_det; ++i) {
        int n_doub = aim_gas_popcnt32(det_a[i] & det_b[i]);
        tp->s2_diag[i] = ms_term + (double)(n_b_elec - n_doub);
    }

    size_t ca1 = 0, cb1 = 0, caa2 = 0, cbb2 = 0, cab2 = 0, csf = 0;
    for (int pass = 0; pass < 2; ++pass) {
        if (pass == 1) {
            tp->a1  = ca1  ? (aim_gas_pair1 *)malloc(ca1 * sizeof(*tp->a1))   : NULL;
            tp->b1  = cb1  ? (aim_gas_pair1 *)malloc(cb1 * sizeof(*tp->b1))   : NULL;
            tp->aa2 = caa2 ? (aim_gas_pair2 *)malloc(caa2 * sizeof(*tp->aa2)) : NULL;
            tp->bb2 = cbb2 ? (aim_gas_pair2 *)malloc(cbb2 * sizeof(*tp->bb2)) : NULL;
            tp->ab2 = cab2 ? (aim_gas_pair_ab *)malloc(cab2 * sizeof(*tp->ab2)) : NULL;
            tp->sf  = csf  ? (aim_gas_pair_sf *)malloc(csf * sizeof(*tp->sf)) : NULL;
            if ((ca1 && !tp->a1) || (cb1 && !tp->b1) || (caa2 && !tp->aa2) ||
                (cbb2 && !tp->bb2) || (cab2 && !tp->ab2) || (csf && !tp->sf)) {
                aim_gas_ci_topo_free(tp);
                return AIM_ERR_NOMEM;
            }
            tp->n_a1 = ca1; tp->n_b1 = cb1;
            tp->n_aa2 = caa2; tp->n_bb2 = cbb2; tp->n_ab2 = cab2; tp->n_sf = csf;
            ca1 = cb1 = caa2 = cbb2 = cab2 = csf = 0;
        }
        for (int32_t i = 0; i < n_det; ++i) {
            uint32_t ia = det_a[i], ib = det_b[i];
            for (int32_t j = i + 1; j < n_det; ++j) {
                uint32_t ja = det_a[j], jb = det_b[j];
                uint32_t xa = ia ^ ja, xb = ib ^ jb;
                int ka = aim_gas_popcnt32(xa);
                int kb = aim_gas_popcnt32(xb);
                if (ka + kb > 4) continue;
                if (kb == 0 && ka == 2) {
                    int p, q;
                    int ph = aim_gas_diff1(ia, ja, &p, &q);
                    if (pass) tp->a1[ca1] = (aim_gas_pair1){i, j, (int8_t)p, (int8_t)q, (int8_t)ph};
                    ++ca1;
                } else if (ka == 0 && kb == 2) {
                    int p, q;
                    int ph = aim_gas_diff1(ib, jb, &p, &q);
                    if (pass) tp->b1[cb1] = (aim_gas_pair1){i, j, (int8_t)p, (int8_t)q, (int8_t)ph};
                    ++cb1;
                } else if (kb == 0 && ka == 4) {
                    int p, r, q, s;
                    int ph = aim_gas_diff2(ia, ja, &p, &r, &q, &s);
                    if (pass) tp->aa2[caa2] = (aim_gas_pair2){i, j, (int8_t)p, (int8_t)r, (int8_t)q, (int8_t)s, (int8_t)ph};
                    ++caa2;
                } else if (ka == 0 && kb == 4) {
                    int p, r, q, s;
                    int ph = aim_gas_diff2(ib, jb, &p, &r, &q, &s);
                    if (pass) tp->bb2[cbb2] = (aim_gas_pair2){i, j, (int8_t)p, (int8_t)r, (int8_t)q, (int8_t)s, (int8_t)ph};
                    ++cbb2;
                } else if (ka == 2 && kb == 2) {
                    int pa, qa, pb, qb;
                    int pha = aim_gas_diff1(ia, ja, &pa, &qa);
                    int phb = aim_gas_diff1(ib, jb, &pb, &qb);
                    int ph = pha * phb;
                    if (pass) tp->ab2[cab2] = (aim_gas_pair_ab){i, j, (int8_t)pa, (int8_t)qa, (int8_t)pb, (int8_t)qb, (int8_t)ph};
                    ++cab2;
                }
            }
        }
    }
    /* Collect S_- S_+ spin-flip pairs directly from ab2 list */
    for (size_t k = 0; k < tp->n_ab2; ++k) {
        if (tp->ab2[k].pa == tp->ab2[k].qb && tp->ab2[k].qa == tp->ab2[k].pb) ++csf;
    }
    if (csf > 0) {
        tp->sf = (aim_gas_pair_sf *)malloc(csf * sizeof(*tp->sf));
        if (!tp->sf) { aim_gas_ci_topo_free(tp); return AIM_ERR_NOMEM; }
        size_t w = 0;
        for (size_t k = 0; k < tp->n_ab2; ++k) {
            if (tp->ab2[k].pa == tp->ab2[k].qb && tp->ab2[k].qa == tp->ab2[k].pb) {
                tp->sf[w++] = (aim_gas_pair_sf){tp->ab2[k].i, tp->ab2[k].j, (int8_t)(-tp->ab2[k].ph)};
            }
        }
        tp->n_sf = w;
    }
    return AIM_OK;
}

static double aim_gas_eri_val(int32_t na, const double *eri, int t, int u, int v, int w)
{
    size_t n = (size_t)na;
    return eri[((((size_t)t * n + (size_t)u) * n + (size_t)v) * n + (size_t)w)];
}

static void aim_gas_ci_build_diag(
    const aim_gas_ci_topo *tp, const uint32_t *det_a, const uint32_t *det_b,
    const double *h_eff, const double *eri, double spin_shift, double s2_target,
    double *diag_out)
{
    int32_t na = tp->n_act;
    for (int32_t i = 0; i < tp->n_det; ++i) {
        uint32_t ia = det_a[i], ib = det_b[i];
        double e = 0.0;
        for (int t = 0; t < na; ++t) {
            int ta = (int)((ia >> t) & 1u);
            int tb = (int)((ib >> t) & 1u);
            if (!ta && !tb) continue;
            if (ta) e += h_eff[(size_t)t * (size_t)na + (size_t)t];
            if (tb) e += h_eff[(size_t)t * (size_t)na + (size_t)t];
            for (int u = t + 1; u < na; ++u) {
                int ua = (int)((ia >> u) & 1u);
                int ub = (int)((ib >> u) & 1u);
                double cuu = aim_gas_eri_val(na, eri, t, t, u, u);
                double exu = aim_gas_eri_val(na, eri, t, u, u, t);
                if (ta && ua) e += cuu - exu;
                if (tb && ub) e += cuu - exu;
                if (ta && ub) e += cuu;
                if (tb && ua) e += cuu;
            }
            if (ta && tb) e += aim_gas_eri_val(na, eri, t, t, t, t);
        }
        e += spin_shift * (tp->s2_diag[i] - s2_target);
        diag_out[i] = e;
    }
}

static void aim_gas_ci_matvec(
    const aim_gas_ci_topo *tp, const uint32_t *det_a, const uint32_t *det_b,
    const double *diag, const double *h_eff, const double *eri,
    double spin_shift, int32_t n_rhs, const double *vec, double *out)
{
    int32_t na = tp->n_act, nd = tp->n_det;
    for (int32_t r = 0; r < n_rhs; ++r) {
        const double *vr = vec + (size_t)r * (size_t)nd;
        double *or_ = out + (size_t)r * (size_t)nd;
        for (int32_t i = 0; i < nd; ++i) or_[i] = diag[i] * vr[i];
    }
    for (size_t k = 0; k < tp->n_a1; ++k) {
        int32_t i = tp->a1[k].i, j = tp->a1[k].j;
        int p = tp->a1[k].p, q = tp->a1[k].q;
        uint32_t shared_a = det_a[i] & det_a[j];
        uint32_t shared_b = det_b[i];
        double v = h_eff[(size_t)q * (size_t)na + (size_t)p];
        for (int u = 0; u < na; ++u) {
            if ((shared_a >> u) & 1u) v += aim_gas_eri_val(na, eri, q, p, u, u) - aim_gas_eri_val(na, eri, q, u, u, p);
            if ((shared_b >> u) & 1u) v += aim_gas_eri_val(na, eri, q, p, u, u);
        }
        v *= (double)tp->a1[k].ph;
        for (int32_t r = 0; r < n_rhs; ++r) {
            const double *vr = vec + (size_t)r * (size_t)nd;
            double *or_ = out + (size_t)r * (size_t)nd;
            or_[j] += v * vr[i];
            or_[i] += v * vr[j];
        }
    }
    for (size_t k = 0; k < tp->n_b1; ++k) {
        int32_t i = tp->b1[k].i, j = tp->b1[k].j;
        int p = tp->b1[k].p, q = tp->b1[k].q;
        uint32_t shared_a = det_a[i];
        uint32_t shared_b = det_b[i] & det_b[j];
        double v = h_eff[(size_t)q * (size_t)na + (size_t)p];
        for (int u = 0; u < na; ++u) {
            if ((shared_b >> u) & 1u) v += aim_gas_eri_val(na, eri, q, p, u, u) - aim_gas_eri_val(na, eri, q, u, u, p);
            if ((shared_a >> u) & 1u) v += aim_gas_eri_val(na, eri, q, p, u, u);
        }
        v *= (double)tp->b1[k].ph;
        for (int32_t r = 0; r < n_rhs; ++r) {
            const double *vr = vec + (size_t)r * (size_t)nd;
            double *or_ = out + (size_t)r * (size_t)nd;
            or_[j] += v * vr[i];
            or_[i] += v * vr[j];
        }
    }
    for (size_t k = 0; k < tp->n_aa2; ++k) {
        int32_t i = tp->aa2[k].i, j = tp->aa2[k].j;
        double v = (double)tp->aa2[k].ph * (
            aim_gas_eri_val(na, eri, tp->aa2[k].q, tp->aa2[k].p, tp->aa2[k].s, tp->aa2[k].r) -
            aim_gas_eri_val(na, eri, tp->aa2[k].q, tp->aa2[k].r, tp->aa2[k].s, tp->aa2[k].p));
        for (int32_t r = 0; r < n_rhs; ++r) {
            const double *vr = vec + (size_t)r * (size_t)nd;
            double *or_ = out + (size_t)r * (size_t)nd;
            or_[j] += v * vr[i];
            or_[i] += v * vr[j];
        }
    }
    for (size_t k = 0; k < tp->n_bb2; ++k) {
        int32_t i = tp->bb2[k].i, j = tp->bb2[k].j;
        double v = (double)tp->bb2[k].ph * (
            aim_gas_eri_val(na, eri, tp->bb2[k].q, tp->bb2[k].p, tp->bb2[k].s, tp->bb2[k].r) -
            aim_gas_eri_val(na, eri, tp->bb2[k].q, tp->bb2[k].r, tp->bb2[k].s, tp->bb2[k].p));
        for (int32_t r = 0; r < n_rhs; ++r) {
            const double *vr = vec + (size_t)r * (size_t)nd;
            double *or_ = out + (size_t)r * (size_t)nd;
            or_[j] += v * vr[i];
            or_[i] += v * vr[j];
        }
    }
    for (size_t k = 0; k < tp->n_ab2; ++k) {
        int32_t i = tp->ab2[k].i, j = tp->ab2[k].j;
        double v = (double)tp->ab2[k].ph * aim_gas_eri_val(
            na, eri, tp->ab2[k].qa, tp->ab2[k].pa, tp->ab2[k].qb, tp->ab2[k].pb);
        for (int32_t r = 0; r < n_rhs; ++r) {
            const double *vr = vec + (size_t)r * (size_t)nd;
            double *or_ = out + (size_t)r * (size_t)nd;
            or_[j] += v * vr[i];
            or_[i] += v * vr[j];
        }
    }
    if (spin_shift != 0.0) {
        for (size_t k = 0; k < tp->n_sf; ++k) {
            int32_t i = tp->sf[k].i, j = tp->sf[k].j;
            double v = spin_shift * (double)tp->sf[k].ph;
            for (int32_t r = 0; r < n_rhs; ++r) {
                const double *vr = vec + (size_t)r * (size_t)nd;
                double *or_ = out + (size_t)r * (size_t)nd;
                or_[j] += v * vr[i];
                or_[i] += v * vr[j];
            }
        }
    }
}

static double aim_gas_ci_eval_s2(const aim_gas_ci_topo *tp, const double *c0)
{
    double s2 = 0.0;
    for (int32_t i = 0; i < tp->n_det; ++i) s2 += tp->s2_diag[i] * c0[i] * c0[i];
    for (size_t k = 0; k < tp->n_sf; ++k) {
        s2 += 2.0 * (double)tp->sf[k].ph * c0[tp->sf[k].i] * c0[tp->sf[k].j];
    }
    return s2;
}

static int32_t aim_gas_ci_solve_ground(
    const aim_gas_ci_topo *tp, const uint32_t *det_a, const uint32_t *det_b,
    const double *h_eff, const double *eri, double spin_shift, double s2_target,
    double *c0_io, double *e_out, double *s2_out)
{
    int32_t nd = tp->n_det;
    double *diag = (double *)malloc((size_t)nd * sizeof(double));
    if (!diag) return AIM_ERR_NOMEM;
    aim_gas_ci_build_diag(tp, det_a, det_b, h_eff, eri, spin_shift, s2_target, diag);

    int32_t rc = AIM_OK;
    if (nd <= 256) {
        size_t nn = (size_t)nd * (size_t)nd;
        double *H = (double *)calloc(nn, sizeof(double));
        double *ev = (double *)malloc((size_t)nd * sizeof(double));
        double *U = (double *)malloc(nn * sizeof(double));
        double *basis = (double *)calloc(nn, sizeof(double));
        double *Hbasis = (double *)calloc(nn, sizeof(double));
        if (!H || !ev || !U || !basis || !Hbasis) {
            free(H); free(ev); free(U); free(basis); free(Hbasis); free(diag);
            return AIM_ERR_NOMEM;
        }
        for (int32_t i = 0; i < nd; ++i) basis[(size_t)i * (size_t)nd + (size_t)i] = 1.0;
        aim_gas_ci_matvec(tp, det_a, det_b, diag, h_eff, eri, spin_shift, nd, basis, Hbasis);
        for (int32_t i = 0; i < nd; ++i) {
            for (int32_t j = 0; j < nd; ++j) {
                H[(size_t)i * (size_t)nd + (size_t)j] = 0.5 * (
                    Hbasis[(size_t)j * (size_t)nd + (size_t)i] +
                    Hbasis[(size_t)i * (size_t)nd + (size_t)j]);
            }
        }
        rc = aim_dsyev(nd, H, ev, U);
        if (rc == AIM_OK) {
            for (int32_t i = 0; i < nd; ++i) c0_io[i] = U[(size_t)i * (size_t)nd];
            double s2v = aim_gas_ci_eval_s2(tp, c0_io);
            *s2_out = s2v;
            *e_out = ev[0] - spin_shift * (s2v - s2_target);
        }
        free(H); free(ev); free(U); free(basis); free(Hbasis);
        free(diag);
        return rc;
    }

    /* Davidson ground-state CI solver for 257 <= n_det <= AIM_GAS_MAX_DETS */
    int32_t max_sub = 24;
    if (max_sub > nd) max_sub = nd;
    double *B = (double *)calloc((size_t)max_sub * (size_t)nd, sizeof(double));
    double *HB = (double *)calloc((size_t)max_sub * (size_t)nd, sizeof(double));
    double *Gsub = (double *)calloc((size_t)max_sub * (size_t)max_sub, sizeof(double));
    double *ev = (double *)malloc((size_t)max_sub * sizeof(double));
    double *Usub = (double *)calloc((size_t)max_sub * (size_t)max_sub, sizeof(double));
    double *rvec = (double *)malloc((size_t)nd * sizeof(double));
    if (!B || !HB || !Gsub || !ev || !Usub || !rvec) {
        free(B); free(HB); free(Gsub); free(ev); free(Usub); free(rvec); free(diag);
        return AIM_ERR_NOMEM;
    }

    double c0_n2 = 0.0;
    for (int32_t i = 0; i < nd; ++i) c0_n2 += c0_io[i] * c0_io[i];
    int32_t k_sub = 0;
    if (c0_n2 > 0.5) {
        double inv = 1.0 / sqrt(c0_n2);
        for (int32_t i = 0; i < nd; ++i) B[i] = c0_io[i] * inv;
        k_sub = 1;
    } else {
        int32_t n_seed = nd < 4 ? nd : 4;
        if (n_seed > max_sub) n_seed = max_sub;
        int32_t picked[4] = {-1, -1, -1, -1};
        for (int32_t s = 0; s < n_seed; ++s) {
            int32_t best = -1;
            for (int32_t i = 0; i < nd; ++i) {
                int used = 0;
                for (int32_t p = 0; p < s; ++p) if (picked[p] == i) { used = 1; break; }
                if (used) continue;
                if (best < 0 || diag[i] < diag[best]) best = i;
            }
            if (best < 0) break;
            picked[s] = best;
            B[(size_t)s * (size_t)nd + (size_t)best] = 1.0;
            ++k_sub;
        }
    }

    aim_gas_ci_matvec(tp, det_a, det_b, diag, h_eff, eri, spin_shift, k_sub, B, HB);
    double e0 = 0.0;
    double final_rnorm = INFINITY;
    for (int iter = 0; iter < 80; ++iter) {
        memset(Gsub, 0, (size_t)k_sub * (size_t)k_sub * sizeof(double));
        for (int32_t p = 0; p < k_sub; ++p) {
            for (int32_t q = p; q < k_sub; ++q) {
                double dot = 0.0;
                for (int32_t i = 0; i < nd; ++i) {
                    dot += B[(size_t)p * (size_t)nd + (size_t)i] * HB[(size_t)q * (size_t)nd + (size_t)i];
                }
                Gsub[(size_t)p * (size_t)k_sub + (size_t)q] = dot;
                Gsub[(size_t)q * (size_t)k_sub + (size_t)p] = dot;
            }
        }
        rc = aim_dsyev(k_sub, Gsub, ev, Usub);
        if (rc != AIM_OK) break;
        e0 = ev[0];
        memset(c0_io, 0, (size_t)nd * sizeof(double));
        memset(rvec, 0, (size_t)nd * sizeof(double));
        for (int32_t p = 0; p < k_sub; ++p) {
            double u = Usub[(size_t)p * (size_t)k_sub];
            const double *bp = B + (size_t)p * (size_t)nd;
            const double *hbp = HB + (size_t)p * (size_t)nd;
            for (int32_t i = 0; i < nd; ++i) {
                c0_io[i] += u * bp[i];
                rvec[i] += u * hbp[i];
            }
        }
        double rnorm2 = 0.0;
        for (int32_t i = 0; i < nd; ++i) {
            rvec[i] -= e0 * c0_io[i];
            rnorm2 += rvec[i] * rvec[i];
        }
        final_rnorm = sqrt(rnorm2);
        if (!isfinite(final_rnorm)) { rc = AIM_ERR_PRECISION; break; }
        if (final_rnorm < 1e-10) break;

        if (k_sub >= max_sub) {
            memcpy(B, c0_io, (size_t)nd * sizeof(double));
            aim_gas_ci_matvec(tp, det_a, det_b, diag, h_eff, eri, spin_shift, 1, B, HB);
            k_sub = 1;
        }
        double *tnew = B + (size_t)k_sub * (size_t)nd;
        for (int32_t i = 0; i < nd; ++i) {
            double den = e0 - diag[i];
            if (fabs(den) < 0.05) den = (den >= 0.0) ? 0.05 : -0.05;
            tnew[i] = rvec[i] / den;
        }
        for (int pass = 0; pass < 2; ++pass) {
            for (int32_t p = 0; p < k_sub; ++p) {
                const double *bp = B + (size_t)p * (size_t)nd;
                double dot = 0.0;
                for (int32_t i = 0; i < nd; ++i) dot += bp[i] * tnew[i];
                for (int32_t i = 0; i < nd; ++i) tnew[i] -= dot * bp[i];
            }
        }
        double n2 = 0.0;
        for (int32_t i = 0; i < nd; ++i) n2 += tnew[i] * tnew[i];
        if (!(n2 > 1e-24)) break;
        double inv = 1.0 / sqrt(n2);
        for (int32_t i = 0; i < nd; ++i) tnew[i] *= inv;
        aim_gas_ci_matvec(tp, det_a, det_b, diag, h_eff, eri, spin_shift, 1, tnew,
                          HB + (size_t)k_sub * (size_t)nd);
        ++k_sub;
    }

    if (rc == AIM_OK && (!isfinite(final_rnorm) || final_rnorm >= 1e-8)) {
        rc = AIM_ERR_CONVERGE;
    }
    if (rc == AIM_OK) {
        double s2v = aim_gas_ci_eval_s2(tp, c0_io);
        *s2_out = s2v;
        *e_out = e0 - spin_shift * (s2v - s2_target);
    }
    free(B); free(HB); free(Gsub); free(ev); free(Usub); free(rvec); free(diag);
    return rc;
}

/* The CI density derivative in a normalized coefficient direction x is the bilinear
 * density of c and x plus its transpose. Keeping this operation beside the ordinary
 * density builder makes the mixed orbital/CI Hessian use the same Slater-Condon
 * topology and signs as the energy and response paths. */
static double aim_gas_ci_rdm_diag_weight(const double *c0, const double *dc, int32_t i)
{
    return dc ? 2.0 * c0[i] * dc[i] : c0[i] * c0[i];
}

static double aim_gas_ci_rdm_pair_weight(const double *c0, const double *dc, int32_t i, int32_t j)
{
    return dc ? c0[i] * dc[j] + dc[i] * c0[j] : c0[i] * c0[j];
}

static void aim_gas_ci_build_rdms(
    const aim_gas_ci_topo *tp, const uint32_t *det_a, const uint32_t *det_b,
    const double *c0, const double *dc, double *gamma1_out, double *gamma_spin_out, double *gamma2_out)
{
    int32_t na = tp->n_act;
    size_t n2 = (size_t)na * (size_t)na;
    size_t n4 = n2 * n2;
    memset(gamma1_out, 0, n2 * sizeof(double));
    memset(gamma_spin_out, 0, n2 * sizeof(double));
    memset(gamma2_out, 0, n4 * sizeof(double));

    for (int32_t i = 0; i < tp->n_det; ++i) {
        double w = aim_gas_ci_rdm_diag_weight(c0, dc, i);
        if (w == 0.0) continue;
        uint32_t ia = det_a[i], ib = det_b[i];
        for (int t = 0; t < na; ++t) {
            int ta = (int)((ia >> t) & 1u);
            int tb = (int)((ib >> t) & 1u);
            if (!ta && !tb) continue;
            gamma1_out[(size_t)t * (size_t)na + (size_t)t] += w * (double)(ta + tb);
            gamma_spin_out[(size_t)t * (size_t)na + (size_t)t] += w * (double)(ta - tb);
            for (int u = t + 1; u < na; ++u) {
                int ua = (int)((ia >> u) & 1u);
                int ub = (int)((ib >> u) & 1u);
                double coul = w * (double)(ta * ua + tb * ub + ta * ub + tb * ua);
                double exch = w * (double)(ta * ua + tb * ub);
                if (coul != 0.0) {
                    gamma2_out[((((size_t)t * (size_t)na + (size_t)t) * (size_t)na + (size_t)u) * (size_t)na + (size_t)u)] += coul;
                    gamma2_out[((((size_t)u * (size_t)na + (size_t)u) * (size_t)na + (size_t)t) * (size_t)na + (size_t)t)] += coul;
                }
                if (exch != 0.0) {
                    gamma2_out[((((size_t)t * (size_t)na + (size_t)u) * (size_t)na + (size_t)u) * (size_t)na + (size_t)t)] -= exch;
                    gamma2_out[((((size_t)u * (size_t)na + (size_t)t) * (size_t)na + (size_t)t) * (size_t)na + (size_t)u)] -= exch;
                }
            }
            if (ta && tb) {
                gamma2_out[((((size_t)t * (size_t)na + (size_t)t) * (size_t)na + (size_t)t) * (size_t)na + (size_t)t)] += 2.0 * w;
            }
        }
    }

    for (size_t k = 0; k < tp->n_a1; ++k) {
        int32_t i = tp->a1[k].i, j = tp->a1[k].j;
        int p = tp->a1[k].p, q = tp->a1[k].q;
        double cij = (double)tp->a1[k].ph * aim_gas_ci_rdm_pair_weight(c0, dc, i, j);
        if (cij == 0.0) continue;
        gamma1_out[(size_t)q * (size_t)na + (size_t)p] += cij;
        gamma1_out[(size_t)p * (size_t)na + (size_t)q] += cij;
        gamma_spin_out[(size_t)q * (size_t)na + (size_t)p] += cij;
        gamma_spin_out[(size_t)p * (size_t)na + (size_t)q] += cij;
        uint32_t sa = det_a[i] & det_a[j], sb = det_b[i];
        for (int u = 0; u < na; ++u) {
            int nu = (int)(((sa >> u) & 1u) + ((sb >> u) & 1u));
            if (nu > 0) {
                double vc = cij * (double)nu;
                gamma2_out[((((size_t)q * (size_t)na + (size_t)p) * (size_t)na + (size_t)u) * (size_t)na + (size_t)u)] += vc;
                gamma2_out[((((size_t)u * (size_t)na + (size_t)u) * (size_t)na + (size_t)q) * (size_t)na + (size_t)p)] += vc;
                gamma2_out[((((size_t)p * (size_t)na + (size_t)q) * (size_t)na + (size_t)u) * (size_t)na + (size_t)u)] += vc;
                gamma2_out[((((size_t)u * (size_t)na + (size_t)u) * (size_t)na + (size_t)p) * (size_t)na + (size_t)q)] += vc;
            }
            if ((sa >> u) & 1u) {
                gamma2_out[((((size_t)q * (size_t)na + (size_t)u) * (size_t)na + (size_t)u) * (size_t)na + (size_t)p)] -= cij;
                gamma2_out[((((size_t)u * (size_t)na + (size_t)p) * (size_t)na + (size_t)q) * (size_t)na + (size_t)u)] -= cij;
                gamma2_out[((((size_t)p * (size_t)na + (size_t)u) * (size_t)na + (size_t)u) * (size_t)na + (size_t)q)] -= cij;
                gamma2_out[((((size_t)u * (size_t)na + (size_t)q) * (size_t)na + (size_t)p) * (size_t)na + (size_t)u)] -= cij;
            }
        }
    }

    for (size_t k = 0; k < tp->n_b1; ++k) {
        int32_t i = tp->b1[k].i, j = tp->b1[k].j;
        int p = tp->b1[k].p, q = tp->b1[k].q;
        double cij = (double)tp->b1[k].ph * aim_gas_ci_rdm_pair_weight(c0, dc, i, j);
        if (cij == 0.0) continue;
        gamma1_out[(size_t)q * (size_t)na + (size_t)p] += cij;
        gamma1_out[(size_t)p * (size_t)na + (size_t)q] += cij;
        gamma_spin_out[(size_t)q * (size_t)na + (size_t)p] -= cij;
        gamma_spin_out[(size_t)p * (size_t)na + (size_t)q] -= cij;
        uint32_t sa = det_a[i], sb = det_b[i] & det_b[j];
        for (int u = 0; u < na; ++u) {
            int nu = (int)(((sa >> u) & 1u) + ((sb >> u) & 1u));
            if (nu > 0) {
                double vc = cij * (double)nu;
                gamma2_out[((((size_t)q * (size_t)na + (size_t)p) * (size_t)na + (size_t)u) * (size_t)na + (size_t)u)] += vc;
                gamma2_out[((((size_t)u * (size_t)na + (size_t)u) * (size_t)na + (size_t)q) * (size_t)na + (size_t)p)] += vc;
                gamma2_out[((((size_t)p * (size_t)na + (size_t)q) * (size_t)na + (size_t)u) * (size_t)na + (size_t)u)] += vc;
                gamma2_out[((((size_t)u * (size_t)na + (size_t)u) * (size_t)na + (size_t)p) * (size_t)na + (size_t)q)] += vc;
            }
            if ((sb >> u) & 1u) {
                gamma2_out[((((size_t)q * (size_t)na + (size_t)u) * (size_t)na + (size_t)u) * (size_t)na + (size_t)p)] -= cij;
                gamma2_out[((((size_t)u * (size_t)na + (size_t)p) * (size_t)na + (size_t)q) * (size_t)na + (size_t)u)] -= cij;
                gamma2_out[((((size_t)p * (size_t)na + (size_t)u) * (size_t)na + (size_t)u) * (size_t)na + (size_t)q)] -= cij;
                gamma2_out[((((size_t)u * (size_t)na + (size_t)q) * (size_t)na + (size_t)p) * (size_t)na + (size_t)u)] -= cij;
            }
        }
    }

    for (size_t k = 0; k < tp->n_aa2; ++k) {
        double cij = (double)tp->aa2[k].ph * aim_gas_ci_rdm_pair_weight(c0, dc, tp->aa2[k].i, tp->aa2[k].j);
        if (cij == 0.0) continue;
        int p = tp->aa2[k].p, r = tp->aa2[k].r, q = tp->aa2[k].q, s = tp->aa2[k].s;
        gamma2_out[((((size_t)q * (size_t)na + (size_t)p) * (size_t)na + (size_t)s) * (size_t)na + (size_t)r)] += cij;
        gamma2_out[((((size_t)s * (size_t)na + (size_t)r) * (size_t)na + (size_t)q) * (size_t)na + (size_t)p)] += cij;
        gamma2_out[((((size_t)p * (size_t)na + (size_t)q) * (size_t)na + (size_t)r) * (size_t)na + (size_t)s)] += cij;
        gamma2_out[((((size_t)r * (size_t)na + (size_t)s) * (size_t)na + (size_t)p) * (size_t)na + (size_t)q)] += cij;

        gamma2_out[((((size_t)q * (size_t)na + (size_t)r) * (size_t)na + (size_t)s) * (size_t)na + (size_t)p)] -= cij;
        gamma2_out[((((size_t)s * (size_t)na + (size_t)p) * (size_t)na + (size_t)q) * (size_t)na + (size_t)r)] -= cij;
        gamma2_out[((((size_t)r * (size_t)na + (size_t)q) * (size_t)na + (size_t)p) * (size_t)na + (size_t)s)] -= cij;
        gamma2_out[((((size_t)p * (size_t)na + (size_t)s) * (size_t)na + (size_t)r) * (size_t)na + (size_t)q)] -= cij;
    }

    for (size_t k = 0; k < tp->n_bb2; ++k) {
        double cij = (double)tp->bb2[k].ph * aim_gas_ci_rdm_pair_weight(c0, dc, tp->bb2[k].i, tp->bb2[k].j);
        if (cij == 0.0) continue;
        int p = tp->bb2[k].p, r = tp->bb2[k].r, q = tp->bb2[k].q, s = tp->bb2[k].s;
        gamma2_out[((((size_t)q * (size_t)na + (size_t)p) * (size_t)na + (size_t)s) * (size_t)na + (size_t)r)] += cij;
        gamma2_out[((((size_t)s * (size_t)na + (size_t)r) * (size_t)na + (size_t)q) * (size_t)na + (size_t)p)] += cij;
        gamma2_out[((((size_t)p * (size_t)na + (size_t)q) * (size_t)na + (size_t)r) * (size_t)na + (size_t)s)] += cij;
        gamma2_out[((((size_t)r * (size_t)na + (size_t)s) * (size_t)na + (size_t)p) * (size_t)na + (size_t)q)] += cij;

        gamma2_out[((((size_t)q * (size_t)na + (size_t)r) * (size_t)na + (size_t)s) * (size_t)na + (size_t)p)] -= cij;
        gamma2_out[((((size_t)s * (size_t)na + (size_t)p) * (size_t)na + (size_t)q) * (size_t)na + (size_t)r)] -= cij;
        gamma2_out[((((size_t)r * (size_t)na + (size_t)q) * (size_t)na + (size_t)p) * (size_t)na + (size_t)s)] -= cij;
        gamma2_out[((((size_t)p * (size_t)na + (size_t)s) * (size_t)na + (size_t)r) * (size_t)na + (size_t)q)] -= cij;
    }

    for (size_t k = 0; k < tp->n_ab2; ++k) {
        double cij = (double)tp->ab2[k].ph * aim_gas_ci_rdm_pair_weight(c0, dc, tp->ab2[k].i, tp->ab2[k].j);
        if (cij == 0.0) continue;
        int pa = tp->ab2[k].pa, qa = tp->ab2[k].qa, pb = tp->ab2[k].pb, qb = tp->ab2[k].qb;
        gamma2_out[((((size_t)qa * (size_t)na + (size_t)pa) * (size_t)na + (size_t)qb) * (size_t)na + (size_t)pb)] += cij;
        gamma2_out[((((size_t)qb * (size_t)na + (size_t)pb) * (size_t)na + (size_t)qa) * (size_t)na + (size_t)pa)] += cij;
        gamma2_out[((((size_t)pa * (size_t)na + (size_t)qa) * (size_t)na + (size_t)pb) * (size_t)na + (size_t)qb)] += cij;
        gamma2_out[((((size_t)pb * (size_t)na + (size_t)qb) * (size_t)na + (size_t)pa) * (size_t)na + (size_t)qa)] += cij;
    }
}

/* ---------------------------------------------------------------------------------------------------------------
 * the CI blocked by the irrep of the determinants
 *
 * With the orbitals labelled (aim_gasscf_sym.c) the Hamiltonian, the spin penalty and S^2 do not couple determinants of
 * different irreps: the irrep of a determinant is the product of the labels of its occupied spin orbitals (their exclusive
 * or), and (tu|vw) and h_tu that the labels say are zero are exactly zero. The CI is then solved in the determinants of one
 * irrep, a "sector", with the topology, the solvers and the density matrices of the full space, and the state returned is the
 * one the full-space solver returns. That solver finds the lowest root of the whole space when the space is small enough for
 * its dense branch (every sector is solved at every call here, and the lowest root is the state, so that a change of the
 * lowest sector along the macro-iteration is followed as it is in C1); above that it starts from the determinant of lowest
 * diagonal and stays in its irrep (that sector is followed). Two sectors with the same lowest root, a spatially degenerate
 * state whose C1 vector is an arbitrary combination, end the blocking: the full-space solver from then on. The state
 * exported to the response code is always in the full space (zero outside its sector).
 * ------------------------------------------------------------------------------------------------------------ */

#define AIM_GAS_BLK_TIE   1e-9 /* Ha: lowest roots of two sectors this close are degenerate */
#define AIM_GAS_ROT_TOL   1e-8 /* the orbital gradient between orbitals of different irreps is zero by symmetry to this */
#define AIM_GAS_DENSE_MAX 256  /* the dense branch of aim_gas_ci_solve_ground */

typedef struct aim_gas_sector {
    int32_t         irrep, n;
    int32_t        *idx;     /* [n] positions in the full determinant list */
    uint32_t       *da, *db; /* [n] */
    double         *c;       /* [n] work vector */
    aim_gas_ci_topo tp;
} aim_gas_sector;

typedef struct aim_gas_blk {
    int32_t        n_sec, n_full, dense, off, cur;
    aim_gas_sector sec[8];
    int32_t        n_solves, n_changes, n_ties;
    double         tie_gap;
    double         e_pen[8];   /* the lowest root of each sector at the last solve or scan, with the spin penalty as the solver has it */
    int32_t        have_e[8];
    double         spin_shift, s2_target;
} aim_gas_blk;

static int aim_gas_blk_is_off(const aim_gas_blk *b) { return b && b->off; }

static void aim_gas_blk_free(aim_gas_blk *b)
{
    if (!b) return;
    for (int32_t s = 0; s < 8; ++s) {
        free(b->sec[s].idx); free(b->sec[s].da); free(b->sec[s].db); free(b->sec[s].c);
        aim_gas_ci_topo_free(&b->sec[s].tp);
    }
    free(b);
}

static int32_t aim_gas_det_irrep(uint32_t a, uint32_t b, const int32_t *lab, int32_t n_act)
{
    int32_t g = 0;
    for (int32_t t = 0; t < n_act; ++t) {
        if ((a >> t) & 1u) g ^= lab[t];
        if ((b >> t) & 1u) g ^= lab[t];
    }
    return g;
}

/* NULL (the full space) when the determinants fall into one irrep or the orbitals are not labelled */
static aim_gas_blk *aim_gas_blk_build(
    int32_t n_act, int32_t n_det, const uint32_t *det_a, const uint32_t *det_b, const int32_t *lab, int32_t n_irrep,
    int32_t two_spin_S, int32_t n_b_elec)
{
    if (n_irrep < 2 || n_irrep > 8) return NULL;
    int32_t count[8] = {0, 0, 0, 0, 0, 0, 0, 0}, n_sec = 0;
    int32_t *irr = (int32_t *)malloc((size_t)n_det * sizeof(int32_t));
    if (!irr) return NULL;
    for (int32_t i = 0; i < n_det; ++i) {
        irr[i] = aim_gas_det_irrep(det_a[i], det_b[i], lab, n_act);
        if (irr[i] < 0 || irr[i] >= n_irrep) { free(irr); return NULL; }
        ++count[irr[i]];
    }
    for (int32_t g = 0; g < n_irrep; ++g) n_sec += count[g] > 0 ? 1 : 0;
    if (n_sec < 2) { free(irr); return NULL; }
    aim_gas_blk *b = (aim_gas_blk *)calloc(1u, sizeof(*b));
    if (!b) { free(irr); return NULL; }
    b->n_full = n_det;
    b->dense = (n_det <= AIM_GAS_DENSE_MAX);
    b->cur = -1;
    int32_t k = 0;
    for (int32_t g = 0; g < n_irrep; ++g) {
        if (count[g] == 0) continue;
        aim_gas_sector *sc = &b->sec[k++];
        sc->irrep = g;
        sc->n = count[g];
        sc->idx = (int32_t *)malloc((size_t)sc->n * sizeof(int32_t));
        sc->da = (uint32_t *)malloc((size_t)sc->n * sizeof(uint32_t));
        sc->db = (uint32_t *)malloc((size_t)sc->n * sizeof(uint32_t));
        sc->c = (double *)calloc((size_t)sc->n, sizeof(double));
        if (!sc->idx || !sc->da || !sc->db || !sc->c) { aim_gas_blk_free(b); free(irr); return NULL; }
        int32_t w = 0;
        for (int32_t i = 0; i < n_det; ++i) {
            if (irr[i] != g) continue;
            sc->idx[w] = i; sc->da[w] = det_a[i]; sc->db[w] = det_b[i];
            ++w;
        }
        if (aim_gas_build_ci_topo(n_act, sc->n, sc->da, sc->db, two_spin_S, n_b_elec, &sc->tp) != AIM_OK) {
            aim_gas_blk_free(b); free(irr); return NULL;
        }
        ++b->n_sec;
    }
    free(irr);
    return b;
}

static void aim_gas_blk_scatter(const aim_gas_sector *sc, int32_t n_full, double *c_full)
{
    memset(c_full, 0, (size_t)n_full * sizeof(double));
    for (int32_t k = 0; k < sc->n; ++k) c_full[sc->idx[k]] = sc->c[k];
}

static void aim_gas_blk_gather(aim_gas_sector *sc, const double *c_full)
{
    for (int32_t k = 0; k < sc->n; ++k) sc->c[k] = c_full[sc->idx[k]];
}

/* aim_gas_ci_solve_ground in the sector(s) of the blocked CI; c0_io is in the full space */
static int32_t aim_gas_blk_solve(
    aim_gas_blk *b, const aim_gas_ci_topo *tp, const uint32_t *det_a, const uint32_t *det_b, const double *h_eff,
    const double *eri, double spin_shift, double s2_target, double *c0_io, double *e_out, double *s2_out)
{
    if (!b || b->off) {
        return aim_gas_ci_solve_ground(tp, det_a, det_b, h_eff, eri, spin_shift, s2_target, c0_io, e_out, s2_out);
    }
    ++b->n_solves;
    b->spin_shift = spin_shift;
    b->s2_target = s2_target;
    int32_t rc = AIM_OK;
    if (b->dense) {
        double e_s[8], s2_s[8];
        int32_t best = -1, second = -1;
        for (int32_t s = 0; s < b->n_sec; ++s) {
            aim_gas_sector *sc = &b->sec[s];
            memset(sc->c, 0, (size_t)sc->n * sizeof(double));
            rc = aim_gas_ci_solve_ground(&sc->tp, sc->da, sc->db, h_eff, eri, spin_shift, s2_target, sc->c, &e_s[s], &s2_s[s]);
            if (rc != AIM_OK) return rc;
            b->e_pen[s] = e_s[s] + spin_shift * (s2_s[s] - s2_target);
            b->have_e[s] = 1;
            if (best < 0 || b->e_pen[s] < b->e_pen[best]) { second = best; best = s; }
            else if (second < 0 || b->e_pen[s] < b->e_pen[second]) second = s;
        }
        if (second >= 0 && b->e_pen[second] - b->e_pen[best] <= AIM_GAS_BLK_TIE) {
            const double gap = b->e_pen[second] - b->e_pen[best];
            ++b->n_ties;
            if (b->tie_gap == 0.0 || gap < b->tie_gap) b->tie_gap = gap;
            b->off = 1;
            return aim_gas_ci_solve_ground(tp, det_a, det_b, h_eff, eri, spin_shift, s2_target, c0_io, e_out, s2_out);
        }
        if (b->cur >= 0 && b->cur != best) ++b->n_changes;
        b->cur = best;
        aim_gas_blk_scatter(&b->sec[best], b->n_full, c0_io);
        *e_out = e_s[best];
        *s2_out = s2_s[best];
        return AIM_OK;
    }
    if (b->cur < 0) {
        /* the solver started from the determinant of lowest diagonal stays in its irrep */
        double *diag = (double *)malloc((size_t)tp->n_det * sizeof(double));
        if (!diag) return AIM_ERR_NOMEM;
        aim_gas_ci_build_diag(tp, det_a, det_b, h_eff, eri, spin_shift, s2_target, diag);
        int32_t best = 0;
        for (int32_t i = 1; i < tp->n_det; ++i) if (diag[i] < diag[best]) best = i;
        free(diag);
        for (int32_t s = 0; s < b->n_sec; ++s) {
            if (b->sec[s].n > 0 && b->sec[s].idx[0] <= best) {
                for (int32_t k = 0; k < b->sec[s].n; ++k) if (b->sec[s].idx[k] == best) b->cur = s;
            }
        }
        if (b->cur < 0) return AIM_ERR_ARG;
    }
    aim_gas_sector *sc = &b->sec[b->cur];
    aim_gas_blk_gather(sc, c0_io);
    rc = aim_gas_ci_solve_ground(&sc->tp, sc->da, sc->db, h_eff, eri, spin_shift, s2_target, sc->c, e_out, s2_out);
    if (rc != AIM_OK) return rc;
    b->e_pen[b->cur] = *e_out + spin_shift * (*s2_out - s2_target);
    b->have_e[b->cur] = 1;
    aim_gas_blk_scatter(sc, b->n_full, c0_io);
    return AIM_OK;
}

/* aim_gas_ci_build_rdms for the state of the sector it is in */
static void aim_gas_blk_rdms(
    aim_gas_blk *b, const aim_gas_ci_topo *tp, const uint32_t *det_a, const uint32_t *det_b, const double *c0,
    double *gamma1_out, double *gamma_spin_out, double *gamma2_out)
{
    if (!b || b->off || b->cur < 0) {
        aim_gas_ci_build_rdms(tp, det_a, det_b, c0, NULL, gamma1_out, gamma_spin_out, gamma2_out);
        return;
    }
    aim_gas_sector *sc = &b->sec[b->cur];
    aim_gas_blk_gather(sc, c0);
    aim_gas_ci_build_rdms(&sc->tp, sc->da, sc->db, sc->c, NULL, gamma1_out, gamma_spin_out, gamma2_out);
}

/* The blocked solver and the full-space solver on a Hamiltonian that is given (h [n_act^2], chemist (tu|vw) [n_act^4], orbitals
 * with the labels label[n_act] of n_irrep irreps, one GAS space): a model on which the tests put the choices of the blocked CI
 * that a molecule does not reach (a tie, a start sector that is not the lowest). Two solves, the second from the vector of the
 * first at a slightly different Hamiltonian, as the macro-iteration makes them. info[0..3]: blocked at the end (1/0), ties, the
 * dense branch (1/0), determinants; e_blk and e_full: the energies of the second solve, c_blk and c_full [n_det]: its vectors. */
AIM_INTERNAL int32_t aim_gasscf_ci_probe(
    int32_t n_act, int32_t n_a, int32_t n_b, const int32_t *label, int32_t n_irrep, const double *h, const double *eri, int32_t *info,
    double *e_blk, double *e_full, double *c_blk, double *c_full)
{
    if (n_act < 1 || n_act > AIM_GASSCF_MAX_ACT_ORBITALS || !label || !h || !eri || !info || !e_blk || !e_full) return AIM_ERR_ARG;
    const int32_t gas_norb[1] = {n_act}, cum[1] = {n_a + n_b};
    uint32_t *da = NULL, *db = NULL;
    int32_t nd = 0;
    int32_t rc = aim_gas_enumerate_dets(n_act, 1, gas_norb, cum, cum, n_a, n_b, AIM_GAS_MAX_DETS, &da, &db, &nd);
    if (rc != AIM_OK) return rc;
    const int32_t two_spin_S = n_a - n_b;
    const double ms = 0.5 * (double)two_spin_S, s2t = ms * (ms + 1.0);
    aim_gas_ci_topo tp;
    rc = aim_gas_build_ci_topo(n_act, nd, da, db, two_spin_S, n_b, &tp);
    aim_gas_blk *blk = rc == AIM_OK ? aim_gas_blk_build(n_act, nd, da, db, label, n_irrep, two_spin_S, n_b) : NULL;
    const size_t nh = (size_t)n_act * (size_t)n_act, ne = nh * nh;
    double *h2 = (double *)malloc(nh * sizeof(double)), *eri2 = (double *)malloc(ne * sizeof(double));
    double *cb = (double *)calloc((size_t)nd, sizeof(double)), *cf = (double *)calloc((size_t)nd, sizeof(double));
    if (rc == AIM_OK && (!h2 || !eri2 || !cb || !cf)) rc = AIM_ERR_NOMEM;
    double eb = 0.0, ef = 0.0, sb = 0.0, sf = 0.0;
    for (int pass = 0; pass < 2 && rc == AIM_OK; ++pass) {
        const double f = pass ? 1.0 + 1e-3 : 1.0;
        for (size_t i = 0; i < nh; ++i) h2[i] = h[i] * f;
        for (size_t i = 0; i < ne; ++i) eri2[i] = eri[i] * f;
        rc = aim_gas_blk_solve(blk, &tp, da, db, h2, eri2, AIM_GAS_SPIN_PENALTY, s2t, cb, &eb, &sb);
        if (rc == AIM_OK) rc = aim_gas_ci_solve_ground(&tp, da, db, h2, eri2, AIM_GAS_SPIN_PENALTY, s2t, cf, &ef, &sf);
    }
    if (rc == AIM_OK) {
        info[0] = (blk && !blk->off) ? 1 : 0;
        info[1] = blk ? blk->n_ties : 0;
        info[2] = blk ? blk->dense : (nd <= AIM_GAS_DENSE_MAX);
        info[3] = nd;
        *e_blk = eb; *e_full = ef;
        if (c_blk) memcpy(c_blk, cb, (size_t)nd * sizeof(double));
        if (c_full) memcpy(c_full, cf, (size_t)nd * sizeof(double));
    }
    free(h2); free(eri2); free(cb); free(cf); free(da); free(db);
    aim_gas_ci_topo_free(&tp);
    aim_gas_blk_free(blk);
    return rc;
}

/* what the blocked CI did, into the report of the state */
static int aim_gas_eq_ci(const char *a, const char *b)
{
    if (!a || !b || !a[0] || !b[0]) return 0;
    while (*a && *b) {
        const int ca = (*a >= 'A' && *a <= 'Z') ? *a - 'A' + 'a' : *a, cb = (*b >= 'A' && *b <= 'Z') ? *b - 'A' + 'a' : *b;
        if (ca != cb) return 0;
        ++a; ++b;
    }
    return *a == '\0' && *b == '\0';
}

static void aim_gas_blk_fill_report(const aim_gas_blk *b, int32_t n_det, const char *declared, aim_gasscf_sym_report *rep)
{
    rep->n_det_full = n_det;
    rep->n_det_ci = n_det;
    rep->ci_irrep = -1;
    rep->ci_lowest_irrep = -1;
    if (b) {
        rep->n_sector = b->n_sec;
        rep->ci_dense = b->dense;
        rep->ci_solves = b->n_solves;
        rep->ci_changes = b->n_changes;
        rep->ci_ties = b->n_ties;
        rep->ci_tie_gap = b->tie_gap;
        double lowest = 0.0;
        for (int32_t s = 0; s < b->n_sec; ++s) {
            const int32_t g = b->sec[s].irrep;
            rep->sector_dim[g] = b->sec[s].n;
            rep->sector_energy[g] = b->have_e[s] ? b->e_pen[s] : 0.0;
            if (b->have_e[s] && (rep->ci_lowest_irrep < 0 || b->e_pen[s] < lowest)) { lowest = b->e_pen[s]; rep->ci_lowest_irrep = g; }
        }
        if (!b->off && b->cur >= 0) {
            rep->ci_blocked = 1;
            rep->n_det_ci = b->sec[b->cur].n;
            rep->ci_irrep = b->sec[b->cur].irrep;
            snprintf(rep->ci_irrep_name, sizeof(rep->ci_irrep_name), "%s", rep->irrep_name[rep->ci_irrep]);
            if (!b->dense && rep->ci_lowest_irrep >= 0 && rep->ci_lowest_irrep != rep->ci_irrep && !rep->note[0]) {
                /* the full-space solver above its dense branch stays in the irrep of its start determinant: so does the blocked CI,
                 * and the state is not the lowest root of the space; the report says where that is */
                snprintf(rep->note, sizeof(rep->note),
                         "the CI follows irrep %s, the irrep of the lowest-diagonal determinant, as the full-space solver does; the lowest root of the space is in %s",
                         rep->irrep_name[rep->ci_irrep], rep->irrep_name[rep->ci_lowest_irrep]);
            }
        }
    }
    snprintf(rep->declared, sizeof(rep->declared), "%.23s", declared ? declared : "");
    for (int32_t g = 0; g < rep->n_irrep && g < 8; ++g) {
        if (aim_gas_eq_ci(rep->declared, rep->irrep_name[g])) {
            rep->declared_is_irrep = 1;
            if (g == rep->ci_irrep) rep->declared_is_state = 1;
        }
    }
}

/* the lowest root of every sector at the integrals of the final state: the sector of the state is the lowest in C1 when the
 * dense branch decides, and is where the solver started when it does not (the report says which, and by how much) */
static void aim_gas_blk_scan(aim_gas_blk *b, const double *h_eff, const double *eri)
{
    if (!b) return;
    for (int32_t s = 0; s < b->n_sec; ++s) {
        aim_gas_sector *sc = &b->sec[s];
        double e = 0.0, s2 = 0.0;
        memset(sc->c, 0, (size_t)sc->n * sizeof(double));
        if (aim_gas_ci_solve_ground(&sc->tp, sc->da, sc->db, h_eff, eri, b->spin_shift, b->s2_target, sc->c, &e, &s2) == AIM_OK) {
            b->e_pen[s] = e + b->spin_shift * (s2 - b->s2_target);
            b->have_e[s] = 1;
        }
    }
}

AIM_INTERNAL void aim_gasscf_state_destroy(aim_gasscf_state *st)
{
    if (!st) return;
    free(st->C_mo);
    free(st->F_inact_ao);
    free(st->F_act_ao);
    free(st->F_gen_mo);
    free(st->h_eff_act);
    free(st->eri_act);
    free(st->det_a);
    free(st->det_b);
    free(st->ci_c0);
    free(st->gamma1_act);
    free(st->gamma_spin_act);
    free(st->gamma2_act);
    free(st);
}

AIM_INTERNAL int32_t aim_gasscf_ci_solve_linear(
    const aim_gasscf_state *st, int apply_spin_shift,
    int32_t n_rhs, const double *rhs_det, double *sol_det)
{
    if (!st || n_rhs < 1 || !rhs_det || !sol_det || st->n_det < 1) return AIM_ERR_ARG;
    int32_t nd = st->n_det;
    int32_t n_act_e = 0;
    for (int32_t t = 0; t < st->n_act; ++t) n_act_e += (int32_t)llround(st->gamma1_act[(size_t)t * (size_t)st->n_act + (size_t)t]);
    int32_t n_b = (n_act_e - st->two_spin_S) / 2;

    aim_gas_ci_topo tp;
    int32_t rc = aim_gas_build_ci_topo(st->n_act, nd, st->det_a, st->det_b, st->two_spin_S, n_b, &tp);
    if (rc != AIM_OK) return rc;

    double spin_shift = apply_spin_shift ? AIM_GAS_SPIN_PENALTY : 0.0;
    double ms = 0.5 * (double)st->two_spin_S;
    double s2_target = ms * (ms + 1.0);
    double *diag = (double *)malloc((size_t)nd * sizeof(double));
    double *Hc0 = (double *)malloc((size_t)nd * sizeof(double));
    double *R = (double *)malloc((size_t)n_rhs * (size_t)nd * sizeof(double));
    double *Z = (double *)malloc((size_t)n_rhs * (size_t)nd * sizeof(double));
    double *P = (double *)malloc((size_t)n_rhs * (size_t)nd * sizeof(double));
    double *AP = (double *)malloc((size_t)n_rhs * (size_t)nd * sizeof(double));
    if (!diag || !Hc0 || !R || !Z || !P || !AP) {
        free(diag); free(Hc0); free(R); free(Z); free(P); free(AP);
        aim_gas_ci_topo_free(&tp);
        return AIM_ERR_NOMEM;
    }

    aim_gas_ci_build_diag(&tp, st->det_a, st->det_b, st->h_eff_act, st->eri_act,
                          spin_shift, s2_target, diag);
    aim_gas_ci_matvec(&tp, st->det_a, st->det_b, diag, st->h_eff_act, st->eri_act,
                      spin_shift, 1, st->ci_c0, Hc0);
    double e0_pen = 0.0;
    for (int32_t i = 0; i < nd; ++i) e0_pen += st->ci_c0[i] * Hc0[i];
    for (int32_t i = 0; i < nd; ++i) diag[i] -= e0_pen;

    memset(sol_det, 0, (size_t)n_rhs * (size_t)nd * sizeof(double));
    for (int32_t r = 0; r < n_rhs; ++r) {
        double *rr = R + (size_t)r * (size_t)nd;
        double *zr = Z + (size_t)r * (size_t)nd;
        double *pr = P + (size_t)r * (size_t)nd;
        const double *rhs_r = rhs_det + (size_t)r * (size_t)nd;
        double ov = 0.0;
        for (int32_t i = 0; i < nd; ++i) ov += st->ci_c0[i] * rhs_r[i];
        for (int32_t i = 0; i < nd; ++i) {
            double v = rhs_r[i] - ov * st->ci_c0[i];
            rr[i] = v;
            double d = (diag[i] > 0.05) ? diag[i] : 0.05;
            zr[i] = v / d;
        }
        double oz = 0.0;
        for (int32_t i = 0; i < nd; ++i) oz += st->ci_c0[i] * zr[i];
        for (int32_t i = 0; i < nd; ++i) {
            zr[i] -= oz * st->ci_c0[i];
            pr[i] = zr[i];
        }
    }

    int max_cg = (nd < 200) ? (nd + 20) : 200;
    for (int it = 0; it < max_cg; ++it) {
        aim_gas_ci_matvec(&tp, st->det_a, st->det_b, diag, st->h_eff_act, st->eri_act,
                          spin_shift, n_rhs, P, AP);
        int any_active = 0;
        for (int32_t r = 0; r < n_rhs; ++r) {
            double *xr = sol_det + (size_t)r * (size_t)nd;
            double *rr = R + (size_t)r * (size_t)nd;
            double *zr = Z + (size_t)r * (size_t)nd;
            double *pr = P + (size_t)r * (size_t)nd;
            double *apr = AP + (size_t)r * (size_t)nd;
            double r2 = 0.0, rz = 0.0, pAp = 0.0;
            for (int32_t i = 0; i < nd; ++i) {
                r2 += rr[i] * rr[i];
                rz += rr[i] * zr[i];
                pAp += pr[i] * apr[i];
            }
            if (!(sqrt(r2) > 1e-11) || !(pAp > 1e-24)) continue;
            any_active = 1;
            double alpha = rz / pAp;
            double rz_new = 0.0;
            for (int32_t i = 0; i < nd; ++i) {
                xr[i] += alpha * pr[i];
                rr[i] -= alpha * apr[i];
                double d = (diag[i] > 0.05) ? diag[i] : 0.05;
                zr[i] = rr[i] / d;
            }
            double ox = 0.0, oz = 0.0;
            for (int32_t i = 0; i < nd; ++i) {
                ox += st->ci_c0[i] * xr[i];
                oz += st->ci_c0[i] * zr[i];
            }
            for (int32_t i = 0; i < nd; ++i) {
                xr[i] -= ox * st->ci_c0[i];
                zr[i] -= oz * st->ci_c0[i];
                rz_new += rr[i] * zr[i];
            }
            double beta = (fabs(rz) > 1e-30) ? (rz_new / rz) : 0.0;
            for (int32_t i = 0; i < nd; ++i) pr[i] = zr[i] + beta * pr[i];
        }
        if (!any_active) break;
    }

    free(diag); free(Hc0); free(R); free(Z); free(P); free(AP);
    aim_gas_ci_topo_free(&tp);
    return AIM_OK;
}

static int32_t aim_gas_popcount_u32(uint32_t x)
{
    int32_t c = 0;
    while (x != 0u) { x &= x - 1u; ++c; }
    return c;
}

/* The ground state of the full space of determinants of a state, with the integrals the state holds and by the solver of the
 * macro-iteration: the reference that a CI blocked by irrep is compared with (c0_out [n_det], the energy of the active
 * space as aim_gasscf_state.e_act_0, <S^2>). */
AIM_INTERNAL int32_t aim_gasscf_ci_ground_full(const aim_gasscf_state *st, double *c0_out, double *e_out, double *s2_out)
{
    if (!st || !c0_out || !e_out || !s2_out || st->n_det < 1 || !st->det_a || !st->det_b || !st->h_eff_act || !st->eri_act) return AIM_ERR_ARG;
    const int32_t n_act_e = aim_gas_popcount_u32(st->det_a[0]) + aim_gas_popcount_u32(st->det_b[0]);
    aim_gas_ci_topo tp;
    int32_t rc = aim_gas_build_ci_topo(st->n_act, st->n_det, st->det_a, st->det_b, st->two_spin_S, (n_act_e - st->two_spin_S) / 2, &tp);
    if (rc != AIM_OK) return rc;
    const double ms = 0.5 * (double)st->two_spin_S;
    memset(c0_out, 0, (size_t)st->n_det * sizeof(double));
    rc = aim_gas_ci_solve_ground(&tp, st->det_a, st->det_b, st->h_eff_act, st->eri_act, AIM_GAS_SPIN_PENALTY, ms * (ms + 1.0), c0_out,
                                 e_out, s2_out);
    aim_gas_ci_topo_free(&tp);
    return rc;
}

AIM_INTERNAL void aim_gasscf_build_1rdm_transition(
    const aim_gasscf_state *st, const double *vec_r, int spin_diff, double *tdm_act_out)
{
    int32_t na = st->n_act, nd = st->n_det;
    memset(tdm_act_out, 0, (size_t)na * (size_t)na * sizeof(double));
    if (nd < 1 || !st->det_a || !st->det_b) return;
    const int32_t n_act_e = aim_gas_popcount_u32(st->det_a[0]) + aim_gas_popcount_u32(st->det_b[0]);
    int32_t n_b = (n_act_e - st->two_spin_S) / 2;
    aim_gas_ci_topo tp;
    if (aim_gas_build_ci_topo(na, nd, st->det_a, st->det_b, st->two_spin_S, n_b, &tp) != AIM_OK) return;

    double sgn_b = spin_diff ? -1.0 : 1.0;
    for (int32_t i = 0; i < nd; ++i) {
        double w = st->ci_c0[i] * vec_r[i];
        if (w == 0.0) continue;
        uint32_t ia = st->det_a[i], ib = st->det_b[i];
        for (int t = 0; t < na; ++t) {
            double c = ((ia >> t) & 1u ? 1.0 : 0.0) + sgn_b * ((ib >> t) & 1u ? 1.0 : 0.0);
            tdm_act_out[(size_t)t * (size_t)na + (size_t)t] += w * c;
        }
    }
    for (size_t k = 0; k < tp.n_a1; ++k) {
        int32_t i = tp.a1[k].i, j = tp.a1[k].j;
        int p = tp.a1[k].p, q = tp.a1[k].q;
        double ph = (double)tp.a1[k].ph;
        tdm_act_out[(size_t)q * (size_t)na + (size_t)p] += ph * vec_r[j] * st->ci_c0[i];
        tdm_act_out[(size_t)p * (size_t)na + (size_t)q] += ph * vec_r[i] * st->ci_c0[j];
    }
    for (size_t k = 0; k < tp.n_b1; ++k) {
        int32_t i = tp.b1[k].i, j = tp.b1[k].j;
        int p = tp.b1[k].p, q = tp.b1[k].q;
        double ph = sgn_b * (double)tp.b1[k].ph;
        tdm_act_out[(size_t)q * (size_t)na + (size_t)p] += ph * vec_r[j] * st->ci_c0[i];
        tdm_act_out[(size_t)p * (size_t)na + (size_t)q] += ph * vec_r[i] * st->ci_c0[j];
    }
    aim_gas_ci_topo_free(&tp);
}

AIM_INTERNAL int32_t aim_gasscf_ci_apply_1e(
    const aim_gasscf_state *st, const double *M_act, int spin_diff, double *out_det)
{
    if (!st || !M_act || !out_det) return AIM_ERR_ARG;
    int32_t na = st->n_act, nd = st->n_det;
    memset(out_det, 0, (size_t)nd * sizeof(double));
    int32_t n_act_e = 0;
    for (int32_t t = 0; t < na; ++t) n_act_e += (int32_t)llround(st->gamma1_act[(size_t)t * (size_t)na + (size_t)t]);
    int32_t n_b = (n_act_e - st->two_spin_S) / 2;
    aim_gas_ci_topo tp;
    int32_t rc = aim_gas_build_ci_topo(na, nd, st->det_a, st->det_b, st->two_spin_S, n_b, &tp);
    if (rc != AIM_OK) return rc;

    double sgn_b = spin_diff ? -1.0 : 1.0;
    for (int32_t i = 0; i < nd; ++i) {
        double d = 0.0;
        uint32_t ia = st->det_a[i], ib = st->det_b[i];
        for (int t = 0; t < na; ++t) {
            double c = ((ia >> t) & 1u ? 1.0 : 0.0) + sgn_b * ((ib >> t) & 1u ? 1.0 : 0.0);
            d += M_act[(size_t)t * (size_t)na + (size_t)t] * c;
        }
        out_det[i] += d * st->ci_c0[i];
    }
    for (size_t k = 0; k < tp.n_a1; ++k) {
        int32_t i = tp.a1[k].i, j = tp.a1[k].j;
        int p = tp.a1[k].p, q = tp.a1[k].q;
        double ph = (double)tp.a1[k].ph;
        out_det[j] += ph * M_act[(size_t)q * (size_t)na + (size_t)p] * st->ci_c0[i];
        out_det[i] += ph * M_act[(size_t)p * (size_t)na + (size_t)q] * st->ci_c0[j];
    }
    for (size_t k = 0; k < tp.n_b1; ++k) {
        int32_t i = tp.b1[k].i, j = tp.b1[k].j;
        int p = tp.b1[k].p, q = tp.b1[k].q;
        double ph = sgn_b * (double)tp.b1[k].ph;
        out_det[j] += ph * M_act[(size_t)q * (size_t)na + (size_t)p] * st->ci_c0[i];
        out_det[i] += ph * M_act[(size_t)p * (size_t)na + (size_t)q] * st->ci_c0[j];
    }
    aim_gas_ci_topo_free(&tp);
    return AIM_OK;
}

static int32_t aim_gas_eval_ao_and_eri(
    /* apply_parent_masks is caller-certified from the actual orbital frame;
     * false preserves exact integrals for parent-irrep-mixing subgroup frames. */
    aim_ctx *ctx, const aim_ints *ints, aim_gas_sym *gs, int32_t apply_parent_masks,
    int32_t nao, int32_t n_mo,
    int32_t n_inact, int32_t n_act, const double *C_mo,
    const double *h_ao, double v_nn, const double *gamma1_act,
    double *F_inact_ao, double *F_act_ao, double *h_eff_act,
    double *eri_act, double *J_ap_out, double *e_inact_vnn_out)
{
    size_t nn = (size_t)nao * (size_t)nao;
    size_t na = (size_t)n_act;
    const double *C_in = C_mo;
    const double *C_ac = C_mo + (size_t)n_inact * (size_t)nao;

    double *D_pack = (double *)calloc(2u * nn, sizeof(double));
    double *J_pack = (double *)calloc(2u * nn, sizeof(double));
    double *K_pack = (double *)calloc(2u * nn, sizeof(double));
    double *tmp = (double *)malloc((size_t)nao * na * sizeof(double));
    if (!D_pack || !J_pack || !K_pack || !tmp) {
        free(D_pack); free(J_pack); free(K_pack); free(tmp);
        return AIM_ERR_NOMEM;
    }

    int32_t rc = AIM_OK;
    if (n_inact > 0) rc = aim_dgemm(1, 0, nao, nao, n_inact, 2.0, C_in, C_in, 0.0, D_pack);
    if (rc == AIM_OK && n_act > 0) {
        rc = aim_dgemm(0, 0, n_act, nao, n_act, 1.0, gamma1_act, C_ac, 0.0, tmp);
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, nao, nao, n_act, 1.0, C_ac, tmp, 0.0, D_pack + nn);
    }
    if (rc == AIM_OK && ints) {
        rc = aim_gas_sym_jk(gs, ctx, ints, AIM_GAS_PASS_FOCK, 2, D_pack, J_pack, K_pack);
        if (rc != AIM_OK && !apply_parent_masks)
            (void)aim_error_detail_set("joint active/inactive symmetry J/K returned status %d", (int)rc);
    }
    if (rc == AIM_OK) {
        memcpy(F_inact_ao, h_ao, nn * sizeof(double));
        for (size_t u = 0; u < nn; ++u) {
            F_inact_ao[u] += J_pack[u] - 0.5 * K_pack[u];
            F_act_ao[u] = J_pack[nn + u] - 0.5 * K_pack[nn + u];
        }
        double e_in = 0.0;
        for (size_t u = 0; u < nn; ++u) e_in += 0.5 * D_pack[u] * (h_ao[u] + F_inact_ao[u]);
        *e_inact_vnn_out = v_nn + e_in;

        if (n_act > 0) {
            rc = aim_dgemm(0, 0, n_act, nao, nao, 1.0, C_ac, F_inact_ao, 0.0, tmp);
            if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_act, n_act, nao, 1.0, tmp, C_ac, 0.0, h_eff_act);
            if (rc == AIM_OK && gs && apply_parent_masks)
                (void)aim_gas_sym_mask_h(gs, n_act, h_eff_act); /* forbidden parent labels */
        }
    }
    free(D_pack); free(J_pack); free(K_pack);

    int32_t n_ap = (n_act * (n_act + 1)) / 2;
    if (rc == AIM_OK && n_ap > 0 && ints) {
        double *M_ap = (double *)calloc((size_t)n_ap * nn, sizeof(double));
        double *B_vw = (double *)malloc(na * na * sizeof(double));
        if (!M_ap || !B_vw) { free(M_ap); free(B_vw); free(tmp); return AIM_ERR_NOMEM; }
        int32_t ap = 0;
        for (int v = 0; v < n_act; ++v) {
            const double *cv = C_ac + (size_t)v * (size_t)nao;
            for (int w = v; w < n_act; ++w) {
                const double *cw = C_ac + (size_t)w * (size_t)nao;
                double *M = M_ap + (size_t)ap * nn;
                if (v == w) {
                    rc = aim_dger(nao, nao, 1.0, cv, cv, M, nao);
                } else {
                    rc = aim_dger(nao, nao, 0.5, cv, cw, M, nao);
                    if (rc == AIM_OK) rc = aim_dger(nao, nao, 0.5, cw, cv, M, nao);
                }
                if (rc != AIM_OK) break;
                ++ap;
            }
            if (rc != AIM_OK) break;
        }
        if (rc == AIM_OK) {
            rc = aim_gas_sym_pair_j(gs, ctx, ints, n_act, C_ac, n_ap, M_ap, J_ap_out);
            if (rc != AIM_OK && !apply_parent_masks)
                (void)aim_error_detail_set("joint active pair-J returned status %d", (int)rc);
        }
        free(M_ap);
        if (rc == AIM_OK) {
            memset(eri_act, 0, na * na * na * na * sizeof(double));
            ap = 0;
            for (int v = 0; v < n_act && rc == AIM_OK; ++v) {
                for (int w = v; w < n_act && rc == AIM_OK; ++w) {
                    const double *Jvw = J_ap_out + (size_t)ap * nn;
                    rc = aim_dgemm(0, 1, nao, n_act, nao, 1.0, Jvw, C_ac, 0.0, tmp);
                    if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_act, n_act, nao, 1.0, C_ac, tmp, 0.0, B_vw);
                    if (rc == AIM_OK) {
                        for (int t = 0; t < n_act; ++t) {
                            for (int u = 0; u < n_act; ++u) {
                                double val = B_vw[(size_t)t * na + (size_t)u];
                                eri_act[((((size_t)t * na + (size_t)u) * na + (size_t)v) * na + (size_t)w)] = val;
                                eri_act[((((size_t)t * na + (size_t)u) * na + (size_t)w) * na + (size_t)v)] = val;
                            }
                        }
                    }
                    ++ap;
                }
            }
        }
        free(B_vw);
        /* (tu|vw) vanishes unless the product of the four irreps is the totally symmetric one */
        if (rc == AIM_OK && gs && apply_parent_masks) (void)aim_gas_sym_mask_eri(gs, n_act, eri_act);
    } else if (rc == AIM_OK && n_act > 0) {
        memset(eri_act, 0, na * na * na * na * sizeof(double));
    }
    free(tmp);
    (void)n_mo;
    return rc;
}

static int32_t aim_gas_build_fock_gen(
    int32_t nao, int32_t n_mo, int32_t n_inact, int32_t n_act,
    const double *C_mo, const double *F_inact_ao, const double *F_act_ao,
    const double *gamma1_act, const double *gamma2_act, const double *J_ap,
    double *F_tot_mo, double *F_gen_mo)
{
    size_t nn = (size_t)nao * (size_t)nao;
    size_t na = (size_t)n_act;
    const double *C_ac = C_mo + (size_t)n_inact * (size_t)nao;

    double *tmp = (double *)malloc((size_t)n_mo * (size_t)nao * sizeof(double));
    double *FI_mo = (double *)malloc((size_t)n_mo * (size_t)n_mo * sizeof(double));
    double *Q_mo = (double *)calloc((size_t)n_mo * (na > 0 ? na : 1u), sizeof(double));
    double *t_mat = (double *)malloc((size_t)nao * (na > 0 ? na : 1u) * sizeof(double));
    double *T_pu = (double *)malloc((size_t)n_mo * (na > 0 ? na : 1u) * sizeof(double));
    if (!tmp || !FI_mo || !Q_mo || !t_mat || !T_pu) {
        free(tmp); free(FI_mo); free(Q_mo); free(t_mat); free(T_pu);
        return AIM_ERR_NOMEM;
    }

    int32_t rc = aim_dgemm(0, 0, n_mo, nao, nao, 1.0, C_mo, F_inact_ao, 0.0, tmp);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_mo, n_mo, nao, 1.0, tmp, C_mo, 0.0, FI_mo);
    if (rc == AIM_OK) {
        rc = aim_dgemm(0, 0, n_mo, nao, nao, 1.0, C_mo, F_act_ao, 0.0, tmp);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_mo, n_mo, nao, 1.0, tmp, C_mo, 0.0, F_tot_mo);
    }
    if (rc == AIM_OK) {
        for (size_t u = 0; u < (size_t)n_mo * (size_t)n_mo; ++u) F_tot_mo[u] += FI_mo[u];
    }

    if (rc == AIM_OK && n_act > 0 && J_ap) {
        int32_t ap = 0;
        for (int v = 0; v < n_act && rc == AIM_OK; ++v) {
            for (int w = v; w < n_act && rc == AIM_OK; ++w) {
                const double *Jvw = J_ap + (size_t)ap * nn;
                rc = aim_dgemm(0, 1, nao, n_act, nao, 1.0, Jvw, C_ac, 0.0, t_mat);
                if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_mo, n_act, nao, 1.0, C_mo, t_mat, 0.0, T_pu);
                if (rc == AIM_OK) {
                    for (int t = 0; t < n_act; ++t) {
                        for (int32_t p = 0; p < n_mo; ++p) {
                            double acc = 0.0;
                            for (int u = 0; u < n_act; ++u) {
                                double gval = (v == w)
                                    ? aim_gas_eri_val(n_act, gamma2_act, t, u, v, v)
                                    : (aim_gas_eri_val(n_act, gamma2_act, t, u, v, w) +
                                       aim_gas_eri_val(n_act, gamma2_act, t, u, w, v));
                                acc += T_pu[(size_t)p * na + (size_t)u] * gval;
                            }
                            Q_mo[(size_t)p * na + (size_t)t] += acc;
                        }
                    }
                }
                ++ap;
            }
        }
    }

    if (rc == AIM_OK) {
        memset(F_gen_mo, 0, (size_t)n_mo * (size_t)n_mo * sizeof(double));
        for (int32_t p = 0; p < n_mo; ++p) {
            for (int32_t i = 0; i < n_inact; ++i) {
                F_gen_mo[(size_t)p * (size_t)n_mo + (size_t)i] = 2.0 * F_tot_mo[(size_t)p * (size_t)n_mo + (size_t)i];
            }
            for (int32_t t = 0; t < n_act; ++t) {
                double acc = Q_mo[(size_t)p * na + (size_t)t];
                for (int32_t u = 0; u < n_act; ++u) {
                    acc += FI_mo[(size_t)p * (size_t)n_mo + (size_t)(n_inact + u)] *
                           gamma1_act[(size_t)t * na + (size_t)u];
                }
                F_gen_mo[(size_t)p * (size_t)n_mo + (size_t)(n_inact + t)] = acc;
            }
        }
    }

    free(tmp); free(FI_mo); free(Q_mo); free(t_mat); free(T_pu);
    return rc;
}

/* Mixed CI/orbital derivative of the generalized Fock matrix. The core Fock
 * belongs in the active one-body block, while only the transition active Fock
 * belongs in inactive-orbital columns; including the reference core Fock in
 * those columns would add a spurious CI-independent term. A NULL active-Fock
 * argument omits that response when its weighted JK action was already fused
 * into the orbital density derivative. */
static int32_t aim_gas_build_fock_gen_cross(
    int32_t nao, int32_t n_mo, int32_t n_inact, int32_t n_act,
    const double *C_mo, const double *F_core_ao, const double *F_act_transition_ao,
    const double *gamma1_transition, const double *gamma2_transition, const double *J_ap,
    double *F_gen_out)
{
    size_t nn = (size_t)nao * (size_t)nao;
    size_t na = (size_t)n_act;
    const double *C_act = C_mo + (size_t)n_inact * (size_t)nao;
    double *tmp = (double *)malloc((size_t)n_mo * (size_t)nao * sizeof(double));
    double *FI_mo = (double *)malloc((size_t)n_mo * (size_t)n_mo * sizeof(double));
    double *FA_mo = (double *)malloc((size_t)n_mo * (size_t)n_mo * sizeof(double));
    double *Q_mo = (double *)calloc((size_t)n_mo * na, sizeof(double));
    double *t_mat = (double *)malloc((size_t)nao * na * sizeof(double));
    double *T_pu = (double *)malloc((size_t)n_mo * na * sizeof(double));
    if (!tmp || !FI_mo || !FA_mo || !Q_mo || !t_mat || !T_pu) {
        free(tmp); free(FI_mo); free(FA_mo); free(Q_mo); free(t_mat); free(T_pu);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = aim_dgemm(0, 0, n_mo, nao, nao, 1.0, C_mo, F_core_ao, 0.0, tmp);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_mo, n_mo, nao, 1.0, tmp, C_mo, 0.0, FI_mo);
    if (F_act_transition_ao) {
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_mo, nao, nao, 1.0, C_mo, F_act_transition_ao, 0.0, tmp);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_mo, n_mo, nao, 1.0, tmp, C_mo, 0.0, FA_mo);
    } else {
        memset(FA_mo, 0, (size_t)n_mo * (size_t)n_mo * sizeof(double));
    }

    int32_t ap = 0;
    for (int32_t v = 0; rc == AIM_OK && v < n_act; ++v) {
        for (int32_t w = v; rc == AIM_OK && w < n_act; ++w, ++ap) {
            const double *Jvw = J_ap + (size_t)ap * nn;
            rc = aim_dgemm(0, 1, nao, n_act, nao, 1.0, Jvw, C_act, 0.0, t_mat);
            if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_mo, n_act, nao, 1.0, C_mo, t_mat, 0.0, T_pu);
            if (rc == AIM_OK) {
                for (int32_t t = 0; t < n_act; ++t) {
                    for (int32_t p = 0; p < n_mo; ++p) {
                        double acc = 0.0;
                        for (int32_t u = 0; u < n_act; ++u) {
                            double gval = (v == w)
                                ? aim_gas_eri_val(n_act, gamma2_transition, t, u, v, v)
                                : (aim_gas_eri_val(n_act, gamma2_transition, t, u, v, w) +
                                   aim_gas_eri_val(n_act, gamma2_transition, t, u, w, v));
                            acc += T_pu[(size_t)p * na + (size_t)u] * gval;
                        }
                        Q_mo[(size_t)p * na + (size_t)t] += acc;
                    }
                }
            }
        }
    }
    if (rc == AIM_OK) {
        memset(F_gen_out, 0, (size_t)n_mo * (size_t)n_mo * sizeof(double));
        for (int32_t p = 0; p < n_mo; ++p) {
            for (int32_t i = 0; i < n_inact; ++i) {
                F_gen_out[(size_t)p * (size_t)n_mo + (size_t)i] =
                    2.0 * FA_mo[(size_t)p * (size_t)n_mo + (size_t)i];
            }
            for (int32_t t = 0; t < n_act; ++t) {
                double acc = Q_mo[(size_t)p * na + (size_t)t];
                for (int32_t u = 0; u < n_act; ++u) {
                    acc += FI_mo[(size_t)p * (size_t)n_mo + (size_t)(n_inact + u)] *
                           gamma1_transition[(size_t)t * na + (size_t)u];
                }
                F_gen_out[(size_t)p * (size_t)n_mo + (size_t)(n_inact + t)] = acc;
            }
        }
    }
    free(tmp); free(FI_mo); free(FA_mo); free(Q_mo); free(t_mat); free(T_pu);
    return rc;
}

/* Apply the analytic CI Hamiltonian derivative dH(K) to a root vector once
 * the orbital derivative engine has formed d h_eff and d eri_act. */
static int32_t aim_gas_ci_integral_derivative_apply(
    const aim_gas_ci_topo *tp, const uint32_t *det_a, const uint32_t *det_b,
    const double *dh_eff, const double *deri_act, const double *c0, double *out)
{
    if (!tp || !det_a || !det_b || !dh_eff || !deri_act || !c0 || !out || tp->n_det < 1) return AIM_ERR_ARG;
    double *diag = (double *)malloc((size_t)tp->n_det * sizeof(double));
    if (!diag) return AIM_ERR_NOMEM;
    aim_gas_ci_build_diag(tp, det_a, det_b, dh_eff, deri_act, 0.0, 0.0, diag);
    aim_gas_ci_matvec(tp, det_a, det_b, diag, dh_eff, deri_act, 0.0, 1, c0, out);
    free(diag);
    return AIM_OK;
}

static int32_t aim_gas_ci_expectation(
    const aim_gas_ci_topo *tp, const uint32_t *det_a, const uint32_t *det_b,
    const double *h_eff, const double *eri, double spin_shift, double s2_target,
    const double *c0, double *energy_out, double *s2_out, double *residual_max_out)
{
    if (!tp || !det_a || !det_b || !h_eff || !eri || !c0 || !energy_out || !s2_out || tp->n_det < 1) return AIM_ERR_ARG;
    double norm2 = 0.0;
    for (int32_t i = 0; i < tp->n_det; ++i) norm2 += c0[i] * c0[i];
    if (!(norm2 > 1e-24) || fabs(norm2 - 1.0) > 1e-8) return AIM_ERR_PRECISION;
    double *diag = (double *)malloc((size_t)tp->n_det * sizeof(double));
    double *hc = (double *)malloc((size_t)tp->n_det * sizeof(double));
    if (!diag || !hc) { free(diag); free(hc); return AIM_ERR_NOMEM; }
    aim_gas_ci_build_diag(tp, det_a, det_b, h_eff, eri, spin_shift, s2_target, diag);
    aim_gas_ci_matvec(tp, det_a, det_b, diag, h_eff, eri, spin_shift, 1, c0, hc);
    double e_pen = 0.0;
    for (int32_t i = 0; i < tp->n_det; ++i) e_pen += c0[i] * hc[i];
    const double s2 = aim_gas_ci_eval_s2(tp, c0);
    double residual_max = 0.0;
    for (int32_t i = 0; i < tp->n_det; ++i) {
        const double r = hc[i] - e_pen * c0[i];
        if (fabs(r) > residual_max) residual_max = fabs(r);
    }
    *energy_out = e_pen - spin_shift * (s2 - s2_target);
    *s2_out = s2;
    if (residual_max_out) *residual_max_out = residual_max;
    free(diag); free(hc);
    return AIM_OK;
}

/* Exact derivative of the shared-orbital gradient with respect to one CI
 * tangent vector. `dc` is a coefficient-space tangent, and the density builder
 * forms d gamma1 and d gamma2 analytically from the Slater-Condon graph. The
 * same function can be accumulated with state weights for a state average. */
static int32_t aim_gas_ci_mixed_orbital_gradient(
    aim_ctx *ctx, const aim_ints *ints, aim_gas_sym *gs, int32_t nao, int32_t n_mo,
    int32_t n_inact, int32_t n_act, const double *C_mo, const double *F_core_ao,
    const aim_gas_ci_topo *tp, const uint32_t *det_a, const uint32_t *det_b,
    const double *c0, const double *dc, const double *J_ap,
    size_t n_pair, const int32_t *pair_p, const int32_t *pair_q,
    double *gradient_out)
{
    if (!ctx || !C_mo || !F_core_ao || !tp || !det_a || !det_b || !c0 || !dc ||
        !J_ap || (n_pair > 0 && (!pair_p || !pair_q || !gradient_out)) ||
        nao < 1 || n_mo < 1 || n_inact < 0 || n_act < 1) return AIM_ERR_ARG;
    size_t na = (size_t)n_act;
    size_t nn = (size_t)nao * (size_t)nao;
    size_t n2 = na * na;
    size_t n4 = n2 * n2;
    double *gamma1_dot = (double *)calloc(n2, sizeof(double));
    double *gamma_spin_dot = (double *)calloc(n2, sizeof(double));
    double *gamma2_dot = (double *)calloc(n4, sizeof(double));
    double *D_dot = (double *)calloc(nn, sizeof(double));
    double *J_dot = (double *)calloc(nn, sizeof(double));
    double *K_dot = (double *)calloc(nn, sizeof(double));
    double *F_act_dot = (double *)calloc(nn, sizeof(double));
    double *F_gen_dot = (double *)calloc((size_t)n_mo * (size_t)n_mo, sizeof(double));
    double *tmp = (double *)calloc(na * (size_t)nao, sizeof(double));
    if (!gamma1_dot || !gamma_spin_dot || !gamma2_dot || !D_dot || !J_dot || !K_dot ||
        !F_act_dot || !F_gen_dot || !tmp) {
        free(gamma1_dot); free(gamma_spin_dot); free(gamma2_dot); free(D_dot); free(J_dot); free(K_dot);
        free(F_act_dot); free(F_gen_dot); free(tmp);
        return AIM_ERR_NOMEM;
    }

    aim_gas_ci_build_rdms(tp, det_a, det_b, c0, dc, gamma1_dot, gamma_spin_dot, gamma2_dot);
    const double *C_act = C_mo + (size_t)n_inact * (size_t)nao;
    int32_t rc = aim_dgemm(0, 0, n_act, nao, n_act, 1.0, gamma1_dot, C_act, 0.0, tmp);
    if (rc == AIM_OK) rc = aim_dgemm(1, 0, nao, nao, n_act, 1.0, C_act, tmp, 0.0, D_dot);
    if (rc == AIM_OK && ints) rc = aim_gas_sym_jk_tol(gs, ctx, ints, AIM_GAS_PASS_FOCK, 1, D_dot,
                                                      AIM_GAS_SYM_DERIV_DENSITY_TOL, J_dot, K_dot);
    if (rc == AIM_OK) {
        for (size_t i = 0; i < nn; ++i) F_act_dot[i] = J_dot[i] - 0.5 * K_dot[i];
        rc = aim_gas_build_fock_gen_cross(nao, n_mo, n_inact, n_act, C_mo, F_core_ao, F_act_dot,
                                          gamma1_dot, gamma2_dot, J_ap, F_gen_dot);
    }
    if (rc == AIM_OK) {
        for (size_t k = 0; k < n_pair; ++k) {
            const int32_t p = pair_p[k], q = pair_q[k];
            gradient_out[k] = 2.0 * (F_gen_dot[(size_t)q * (size_t)n_mo + (size_t)p] -
                                     F_gen_dot[(size_t)p * (size_t)n_mo + (size_t)q]);
        }
    }
    free(gamma1_dot); free(gamma_spin_dot); free(gamma2_dot); free(D_dot); free(J_dot); free(K_dot);
    free(F_act_dot); free(F_gen_dot); free(tmp);
    return rc;
}

/* First derivatives of the active Hamiltonian integrals and generalized-Fock
 * gradient along a nonredundant orbital generator K. Optional weighted
 * transition RDMs add the CI-to-orbital mixed block to the same linear Fock
 * response. The CI-to-CI action and dH(K)c remain root-specific in the caller. */
static int32_t aim_gas_orbital_directional_derivatives_ex(
    aim_ctx *ctx, const aim_ints *ints, aim_gas_sym *gs,
    int32_t nao, int32_t n_mo, int32_t n_inact, int32_t n_act,
    const double *C_mo, const double *F_inact_ao, const double *F_act_ao,
    const double *gamma1_act, const double *gamma2_act, const double *J_ap,
    const double *gamma1_transition, const double *gamma2_transition,
    /* True only when the caller certified both point RDMs and K under the
     * full finite parent group; subgroup-only directions must retain entries. */
    int32_t apply_parent_masks, const double *K_mo,
    double *dh_eff_out, double *deri_act_out, double *dF_gen_out)
{
    if (!ctx || !C_mo || !F_inact_ao || !F_act_ao || !gamma1_act || !gamma2_act ||
        !J_ap || !K_mo || !dh_eff_out || !deri_act_out || !dF_gen_out ||
        nao < 1 || n_mo < 1 || n_inact < 0 || n_act < 1 ||
        ((gamma1_transition == NULL) != (gamma2_transition == NULL))) return AIM_ERR_ARG;
    const size_t nn = (size_t)nao * (size_t)nao;
    const size_t na = (size_t)n_act;
    const size_t n_mo2 = (size_t)n_mo * (size_t)n_mo;
    const size_t n_pair_act = (na * (na + 1u)) / 2u;
    const size_t n_pair_act_ao = n_pair_act * nn;
    const size_t n_active4 = na * na * na * na;
    const double *C_act = C_mo + (size_t)n_inact * (size_t)nao;

    double k_max = 0.0;
    for (size_t i = 0u; i < n_mo2; ++i) k_max = fmax(k_max, fabs(K_mo[i]));
    if (k_max == 0.0) {
        memset(dh_eff_out, 0, na * na * sizeof(double));
        memset(deri_act_out, 0, n_active4 * sizeof(double));
        memset(dF_gen_out, 0, n_mo2 * sizeof(double));
        if (!gamma1_transition) return AIM_OK;
        double g1_max = 0.0, g2_max = 0.0;
        for (size_t i = 0u; i < na * na; ++i) g1_max = fmax(g1_max, fabs(gamma1_transition[i]));
        for (size_t i = 0u; i < n_active4; ++i) g2_max = fmax(g2_max, fabs(gamma2_transition[i]));
        if (g1_max == 0.0 && g2_max == 0.0) return AIM_OK;
        double *F_act_trans = NULL;
        int32_t trc = AIM_OK;
        if (ints && n_inact > 0 && g1_max > 0.0) {
            double *tmp_tr = (double *)malloc(na * (size_t)nao * sizeof(double));
            double *D_tr = (double *)calloc(nn, sizeof(double));
            double *J_tr = (double *)calloc(nn, sizeof(double));
            double *K_tr = (double *)calloc(nn, sizeof(double));
            F_act_trans = (double *)calloc(nn, sizeof(double));
            if (!tmp_tr || !D_tr || !J_tr || !K_tr || !F_act_trans) {
                trc = AIM_ERR_NOMEM;
            } else {
                trc = aim_dgemm(0, 0, n_act, nao, n_act, 1.0, gamma1_transition, C_act, 0.0, tmp_tr);
                if (trc == AIM_OK)
                    trc = aim_dgemm(1, 0, nao, nao, n_act, 1.0, C_act, tmp_tr, 0.0, D_tr);
                if (trc == AIM_OK)
                    trc = aim_gas_sym_jk_tol(gs, ctx, ints, AIM_GAS_PASS_FOCK, 1, D_tr,
                                             AIM_GAS_SYM_DERIV_DENSITY_TOL, J_tr, K_tr);
                if (trc == AIM_OK)
                    for (size_t u = 0u; u < nn; ++u) F_act_trans[u] = J_tr[u] - 0.5 * K_tr[u];
            }
            free(tmp_tr); free(D_tr); free(J_tr); free(K_tr);
        }
        if (trc == AIM_OK) {
            trc = aim_gas_build_fock_gen_cross(nao, n_mo, n_inact, n_act, C_mo, F_inact_ao,
                F_act_trans, gamma1_transition, gamma2_transition, J_ap, dF_gen_out);
        }
        free(F_act_trans);
        return trc;
    }

    const int32_t n_fock = gamma1_transition ? 3 : 2;
    double *C_dot = (double *)calloc((size_t)n_mo * (size_t)nao, sizeof(double));
    double *D_dot = (double *)calloc((size_t)n_fock * nn, sizeof(double));
    double *J_dot = (double *)calloc((size_t)n_fock * nn, sizeof(double));
    double *K_dot = (double *)calloc((size_t)n_fock * nn, sizeof(double));
    double *F_in_dot = (double *)calloc(nn, sizeof(double));
    double *F_act_dot = (double *)calloc(nn, sizeof(double));
    double *F_tot_ao = (double *)malloc(nn * sizeof(double));
    double *F_tot_dot_ao = (double *)malloc(nn * sizeof(double));
    double *M_dot = (double *)calloc(n_pair_act_ao, sizeof(double));
    double *J_pair_dot = (double *)calloc(n_pair_act_ao, sizeof(double));
    double *tmp_ao_act = (double *)malloc((size_t)nao * na * sizeof(double));
    double *tmp_mo_ao = (double *)malloc((size_t)n_mo * (size_t)nao * sizeof(double));
    double *FI_dot = (double *)calloc(n_mo2, sizeof(double));
    double *F_tot_dot = (double *)calloc(n_mo2, sizeof(double));
    double *T_dot = (double *)calloc((size_t)n_mo * na, sizeof(double));
    double *Q_dot = (double *)calloc((size_t)n_mo * na, sizeof(double));
    double *B_dot = (double *)calloc(na * na, sizeof(double));
    double *Fgen_transition = gamma1_transition ? (double *)calloc(n_mo2, sizeof(double)) : NULL;
    if (!C_dot || !D_dot || !J_dot || !K_dot || !F_in_dot || !F_act_dot || !F_tot_ao ||
        !F_tot_dot_ao || !M_dot || !J_pair_dot || !tmp_ao_act || !tmp_mo_ao || !FI_dot ||
        !F_tot_dot || !T_dot || !Q_dot || !B_dot || (gamma1_transition && !Fgen_transition)) {
        free(C_dot); free(D_dot); free(J_dot); free(K_dot); free(F_in_dot); free(F_act_dot);
        free(F_tot_ao); free(F_tot_dot_ao); free(M_dot); free(J_pair_dot); free(tmp_ao_act);
        free(tmp_mo_ao); free(FI_dot); free(F_tot_dot); free(T_dot); free(Q_dot); free(B_dot);
        free(Fgen_transition);
        return AIM_ERR_NOMEM;
    }

    int32_t rc = aim_dgemm(0, 0, n_mo, nao, n_mo, 1.0, K_mo, C_mo, 0.0, C_dot);
    if (rc == AIM_OK) {
        for (int32_t i = 0; i < n_inact; ++i) {
            const double *ci = C_mo + (size_t)i * (size_t)nao;
            const double *di = C_dot + (size_t)i * (size_t)nao;
            for (int32_t mu = 0; mu < nao; ++mu) {
                for (int32_t nu = 0; nu < nao; ++nu) {
                    D_dot[(size_t)mu * (size_t)nao + (size_t)nu] +=
                        2.0 * (di[mu] * ci[nu] + ci[mu] * di[nu]);
                }
            }
        }
        double *D_act_dot = D_dot + nn;
        double *tmp_act = (double *)malloc(na * (size_t)nao * sizeof(double));
        double *tmp_act_dot = (double *)malloc(na * (size_t)nao * sizeof(double));
        if (!tmp_act || !tmp_act_dot) {
            free(tmp_act); free(tmp_act_dot); rc = AIM_ERR_NOMEM;
        } else {
            const double *C_act_dot = C_dot + (size_t)n_inact * (size_t)nao;
            rc = aim_dgemm(0, 0, n_act, nao, n_act, 1.0, gamma1_act, C_act, 0.0, tmp_act);
            if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_act, nao, n_act, 1.0, gamma1_act, C_act_dot, 0.0, tmp_act_dot);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, nao, nao, n_act, 1.0, C_act_dot, tmp_act, 0.0, D_act_dot);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, nao, nao, n_act, 1.0, C_act, tmp_act_dot, 1.0, D_act_dot);
            if (rc == AIM_OK && gamma1_transition) {
                rc = aim_dgemm(0, 0, n_act, nao, n_act, 1.0, gamma1_transition, C_act, 0.0, tmp_act);
                if (rc == AIM_OK) rc = aim_dgemm(1, 0, nao, nao, n_act, 1.0,
                                                  C_act, tmp_act, 0.0, D_dot + 2u * nn);
            }
            free(tmp_act); free(tmp_act_dot);
        }
    }
    if (rc == AIM_OK && ints) rc = aim_gas_sym_jk_tol(gs, ctx, ints, AIM_GAS_PASS_FOCK, n_fock, D_dot,
                                                      AIM_GAS_SYM_DERIV_DENSITY_TOL, J_dot, K_dot);
    if (rc == AIM_OK) {
        if (ints) {
            for (size_t u = 0; u < nn; ++u) {
                F_in_dot[u] = J_dot[u] - 0.5 * K_dot[u];
                F_act_dot[u] = J_dot[nn + u] - 0.5 * K_dot[nn + u];
                if (gamma1_transition) F_act_dot[u] += J_dot[2u * nn + u] - 0.5 * K_dot[2u * nn + u];
            }
        }
        for (size_t u = 0; u < nn; ++u) {
            F_tot_ao[u] = F_inact_ao[u] + F_act_ao[u];
            F_tot_dot_ao[u] = F_in_dot[u] + F_act_dot[u];
        }
    }

    if (rc == AIM_OK) {
        int32_t ap = 0;
        const double *C_act_dot = C_dot + (size_t)n_inact * (size_t)nao;
        for (int32_t v = 0; v < n_act; ++v) {
            const double *cv = C_act + (size_t)v * (size_t)nao;
            const double *dv = C_act_dot + (size_t)v * (size_t)nao;
            for (int32_t w = v; w < n_act; ++w, ++ap) {
                const double *cw = C_act + (size_t)w * (size_t)nao;
                const double *dw = C_act_dot + (size_t)w * (size_t)nao;
                double *M = M_dot + (size_t)ap * nn;
                if (v == w) {
                    rc = aim_dger(nao, nao, 1.0, dv, cv, M, nao);
                    if (rc == AIM_OK) rc = aim_dger(nao, nao, 1.0, cv, dv, M, nao);
                } else {
                    rc = aim_dger(nao, nao, 0.5, dv, cw, M, nao);
                    if (rc == AIM_OK) rc = aim_dger(nao, nao, 0.5, cv, dw, M, nao);
                    if (rc == AIM_OK) rc = aim_dger(nao, nao, 0.5, dw, cv, M, nao);
                    if (rc == AIM_OK) rc = aim_dger(nao, nao, 0.5, cw, dv, M, nao);
                }
                if (rc != AIM_OK) break;
            }
            if (rc != AIM_OK) break;
        }
    }
    if (rc == AIM_OK && ints) rc = aim_gas_sym_pair_j_tol(gs, ctx, ints, n_act, C_act,
                                                          (int32_t)n_pair_act, M_dot,
                                                          AIM_GAS_SYM_DERIV_DENSITY_TOL, J_pair_dot);

    if (rc == AIM_OK) {
        const double *C_act_dot = C_dot + (size_t)n_inact * (size_t)nao;
        rc = aim_dgemm(0, 0, n_act, nao, nao, 1.0, C_act_dot, F_inact_ao, 0.0, tmp_ao_act);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_act, n_act, nao, 1.0, tmp_ao_act, C_act, 0.0, dh_eff_out);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_act, nao, nao, 1.0, C_act, F_in_dot, 0.0, tmp_ao_act);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_act, n_act, nao, 1.0, tmp_ao_act, C_act, 1.0, dh_eff_out);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_act, nao, nao, 1.0, C_act, F_inact_ao, 0.0, tmp_ao_act);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_act, n_act, nao, 1.0, tmp_ao_act, C_act_dot, 1.0, dh_eff_out);
    }

    if (rc == AIM_OK) {
        memset(deri_act_out, 0, n_active4 * sizeof(double));
        int32_t ap = 0;
        const double *C_act_dot = C_dot + (size_t)n_inact * (size_t)nao;
        for (int32_t v = 0; v < n_act && rc == AIM_OK; ++v) {
            for (int32_t w = v; w < n_act && rc == AIM_OK; ++w, ++ap) {
                const double *Jvw = J_ap + (size_t)ap * nn;
                const double *dJvw = J_pair_dot + (size_t)ap * nn;
                rc = aim_dgemm(0, 1, nao, n_act, nao, 1.0, Jvw, C_act, 0.0, tmp_ao_act);
                if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_act, n_act, nao, 1.0, C_act_dot, tmp_ao_act, 0.0, B_dot);
                if (rc == AIM_OK) rc = aim_dgemm(0, 1, nao, n_act, nao, 1.0, dJvw, C_act, 0.0, tmp_mo_ao);
                if (rc == AIM_OK) rc = aim_dgemm(0, 1, nao, n_act, nao, 1.0, Jvw, C_act_dot, 1.0, tmp_mo_ao);
                if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_act, n_act, nao, 1.0, C_act, tmp_mo_ao, 1.0, B_dot);
                if (rc == AIM_OK) {
                    for (int32_t t = 0; t < n_act; ++t) {
                        for (int32_t u = 0; u < n_act; ++u) {
                            double val = B_dot[(size_t)t * na + (size_t)u];
                            deri_act_out[((((size_t)t * na + (size_t)u) * na + (size_t)v) * na + (size_t)w)] = val;
                            deri_act_out[((((size_t)t * na + (size_t)u) * na + (size_t)w) * na + (size_t)v)] = val;
                        }
                    }
                }
            }
        }
        if (rc == AIM_OK && gs && apply_parent_masks) {
            (void)aim_gas_sym_mask_h(gs, n_act, dh_eff_out);
            (void)aim_gas_sym_mask_eri(gs, n_act, deri_act_out);
        }
    }

    if (rc == AIM_OK) {
        memset(FI_dot, 0, n_mo2 * sizeof(double));
        memset(F_tot_dot, 0, n_mo2 * sizeof(double));
        rc = aim_dgemm(0, 0, n_mo, nao, nao, 1.0, C_dot, F_inact_ao, 0.0, tmp_mo_ao);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_mo, n_mo, nao, 1.0, tmp_mo_ao, C_mo, 0.0, FI_dot);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_mo, nao, nao, 1.0, C_mo, F_in_dot, 0.0, tmp_mo_ao);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_mo, n_mo, nao, 1.0, tmp_mo_ao, C_mo, 1.0, FI_dot);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_mo, nao, nao, 1.0, C_mo, F_inact_ao, 0.0, tmp_mo_ao);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_mo, n_mo, nao, 1.0, tmp_mo_ao, C_dot, 1.0, FI_dot);

        if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_mo, nao, nao, 1.0, C_dot, F_tot_ao, 0.0, tmp_mo_ao);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_mo, n_mo, nao, 1.0, tmp_mo_ao, C_mo, 0.0, F_tot_dot);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_mo, nao, nao, 1.0, C_mo, F_tot_dot_ao, 0.0, tmp_mo_ao);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_mo, n_mo, nao, 1.0, tmp_mo_ao, C_mo, 1.0, F_tot_dot);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_mo, nao, nao, 1.0, C_mo, F_tot_ao, 0.0, tmp_mo_ao);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_mo, n_mo, nao, 1.0, tmp_mo_ao, C_dot, 1.0, F_tot_dot);
    }

    if (rc == AIM_OK && ints) {
        int32_t ap = 0;
        const double *C_act_dot = C_dot + (size_t)n_inact * (size_t)nao;
        for (int32_t v = 0; v < n_act && rc == AIM_OK; ++v) {
            for (int32_t w = v; w < n_act && rc == AIM_OK; ++w, ++ap) {
                const double *Jvw = J_ap + (size_t)ap * nn;
                const double *dJvw = J_pair_dot + (size_t)ap * nn;
                rc = aim_dgemm(0, 1, nao, n_act, nao, 1.0, dJvw, C_act, 0.0, tmp_ao_act);
                if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_mo, n_act, nao, 1.0, C_mo, tmp_ao_act, 0.0, T_dot);
                if (rc == AIM_OK) rc = aim_dgemm(0, 1, nao, n_act, nao, 1.0, Jvw, C_act_dot, 0.0, tmp_ao_act);
                if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_mo, n_act, nao, 1.0, C_mo, tmp_ao_act, 1.0, T_dot);
                if (rc == AIM_OK) rc = aim_dgemm(0, 1, nao, n_act, nao, 1.0, Jvw, C_act, 0.0, tmp_ao_act);
                if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_mo, n_act, nao, 1.0, C_dot, tmp_ao_act, 1.0, T_dot);
                if (rc == AIM_OK) {
                    for (int32_t t = 0; t < n_act; ++t) {
                        for (int32_t p = 0; p < n_mo; ++p) {
                            double acc = 0.0;
                            for (int32_t u = 0; u < n_act; ++u) {
                                double gval = (v == w)
                                    ? aim_gas_eri_val(n_act, gamma2_act, t, u, v, v)
                                    : (aim_gas_eri_val(n_act, gamma2_act, t, u, v, w) +
                                       aim_gas_eri_val(n_act, gamma2_act, t, u, w, v));
                                acc += T_dot[(size_t)p * na + (size_t)u] * gval;
                            }
                            Q_dot[(size_t)p * na + (size_t)t] += acc;
                        }
                    }
                }
            }
        }
    }
    if (rc == AIM_OK) {
        memset(dF_gen_out, 0, n_mo2 * sizeof(double));
        for (int32_t p = 0; p < n_mo; ++p) {
            for (int32_t i = 0; i < n_inact; ++i) {
                dF_gen_out[(size_t)p * (size_t)n_mo + (size_t)i] = 2.0 * F_tot_dot[(size_t)p * (size_t)n_mo + (size_t)i];
            }
            for (int32_t t = 0; t < n_act; ++t) {
                double acc = Q_dot[(size_t)p * na + (size_t)t];
                for (int32_t u = 0; u < n_act; ++u) {
                    acc += FI_dot[(size_t)p * (size_t)n_mo + (size_t)(n_inact + u)] *
                           gamma1_act[(size_t)t * na + (size_t)u];
                }
                dF_gen_out[(size_t)p * (size_t)n_mo + (size_t)(n_inact + t)] = acc;
            }
        }
        if (gamma1_transition) {
            rc = aim_gas_build_fock_gen_cross(nao, n_mo, n_inact, n_act, C_mo, F_inact_ao,
                NULL, gamma1_transition, gamma2_transition, J_ap, Fgen_transition);
            if (rc == AIM_OK) for (size_t i = 0; i < n_mo2; ++i) dF_gen_out[i] += Fgen_transition[i];
        }
    }

    free(C_dot); free(D_dot); free(J_dot); free(K_dot); free(F_in_dot); free(F_act_dot);
    free(F_tot_ao); free(F_tot_dot_ao); free(M_dot); free(J_pair_dot); free(tmp_ao_act);
    free(tmp_mo_ao); free(FI_dot); free(F_tot_dot); free(T_dot); free(Q_dot); free(B_dot);
    free(Fgen_transition);
    return rc;
}

static int32_t aim_gas_orbital_directional_derivatives(
    aim_ctx *ctx, const aim_ints *ints, aim_gas_sym *gs,
    int32_t nao, int32_t n_mo, int32_t n_inact, int32_t n_act,
    const double *C_mo, const double *F_inact_ao, const double *F_act_ao,
    const double *gamma1_act, const double *gamma2_act, const double *J_ap,
    int32_t apply_parent_masks, const double *K_mo,
    double *dh_eff_out, double *deri_act_out, double *dF_gen_out)
{
    return aim_gas_orbital_directional_derivatives_ex(ctx, ints, gs, nao, n_mo, n_inact, n_act,
        C_mo, F_inact_ao, F_act_ao, gamma1_act, gamma2_act, J_ap, NULL, NULL,
        apply_parent_masks, K_mo, dh_eff_out, deri_act_out, dF_gen_out);
}

static int32_t aim_gas_rotate_mos_exp(
    int32_t n_mo, int32_t nao, const double *C_in, const double *K_skew,
    double alpha, const double *S_ao, double *C_out)
{
    size_t mm = (size_t)n_mo * (size_t)n_mo;
    double *T = (double *)malloc(mm * sizeof(double));
    double *A = (double *)malloc(mm * sizeof(double));
    double *B = (double *)malloc(mm * sizeof(double));
    double *svec = (double *)malloc((size_t)nao * sizeof(double));
    if (!T || !A || !B || !svec) {
        free(T); free(A); free(B); free(svec);
        return AIM_ERR_NOMEM;
    }

    /* Scaling & squaring of U = exp((alpha / 2^k) * K_skew) */
    double knorm = 0.0;
    for (size_t i = 0; i < mm; ++i) knorm = fmax(knorm, fabs(alpha * K_skew[i]));
    int n_sq = 0;
    double s = 1.0;
    while (knorm * s > 0.125 && n_sq < 8) { s *= 0.5; ++n_sq; }

    for (size_t i = 0; i < mm; ++i) T[i] = (alpha * s) * K_skew[i];
    memset(A, 0, mm * sizeof(double));
    for (int32_t i = 0; i < n_mo; ++i) A[(size_t)i * (size_t)n_mo + (size_t)i] = 1.0;
    memcpy(B, A, mm * sizeof(double));
    for (int term = 1; term <= 10; ++term) {
        int32_t rc = aim_dgemm(0, 0, n_mo, n_mo, n_mo, 1.0 / (double)term, T, B, 0.0, C_out);
        if (rc != AIM_OK) { free(T); free(A); free(B); free(svec); return rc; }
        memcpy(B, C_out, mm * sizeof(double));
        for (size_t i = 0; i < mm; ++i) A[i] += B[i];
    }
    for (int q = 0; q < n_sq; ++q) {
        int32_t rc = aim_dgemm(0, 0, n_mo, n_mo, n_mo, 1.0, A, A, 0.0, B);
        if (rc != AIM_OK) { free(T); free(A); free(B); free(svec); return rc; }
        memcpy(A, B, mm * sizeof(double));
    }
    int32_t rc = aim_dgemm(0, 0, n_mo, nao, n_mo, 1.0, A, C_in, 0.0, C_out);
    if (rc == AIM_OK) {
        /* 2-pass S-metric Gram-Schmidt cleanup against floating drift */
        for (int32_t i = 0; i < n_mo && rc == AIM_OK; ++i) {
            double *ci = C_out + (size_t)i * (size_t)nao;
            for (int pass = 0; pass < 2 && rc == AIM_OK; ++pass) {
                rc = aim_dgemv(0, nao, nao, 1.0, S_ao, ci, 0.0, svec);
                for (int32_t j = 0; j < i && rc == AIM_OK; ++j) {
                    const double *cj = C_out + (size_t)j * (size_t)nao;
                    double dot = 0.0;
                    rc = aim_ddot(nao, cj, svec, &dot);
                    if (rc == AIM_OK) rc = aim_daxpy(nao, -dot, cj, ci);
                }
            }
            if (rc == AIM_OK) rc = aim_dgemv(0, nao, nao, 1.0, S_ao, ci, 0.0, svec);
            double n2 = 0.0;
            if (rc == AIM_OK) rc = aim_ddot(nao, ci, svec, &n2);
            if (rc == AIM_OK && n2 > 1e-24) rc = aim_dscal(nao, 1.0 / sqrt(n2), ci);
            else if (rc == AIM_OK) rc = AIM_ERR_CONVERGE;
        }
    }

    free(T); free(A); free(B); free(svec);
    return rc;
}

/* The product tangent contains only rotations between distinct orbital spaces
 * and the normalized CI coefficient tangent. Its full Hessian action is
 * evaluated by the coupled callbacks above. */

/* a vector over the pairs of rotations, projected on the rotations that commute with the point group of the spaces */
static int32_t aim_gas_project_pairs(const aim_gas_sym *gs, int32_t m, size_t n_pair, const int32_t *pp, const int32_t *pq, double *Kbuf,
                                     double *vec)
{
    if (m < 1 || !pp || !pq || !Kbuf || !vec) return AIM_ERR_ARG;
    memset(Kbuf, 0, (size_t)m * (size_t)m * sizeof(double));
    for (size_t k = 0; k < n_pair; ++k) {
        Kbuf[(size_t)pp[k] * (size_t)m + (size_t)pq[k]] = vec[k];
        Kbuf[(size_t)pq[k] * (size_t)m + (size_t)pp[k]] = -vec[k];
    }
    const int32_t rc = aim_gas_sym_proj_apply(gs, Kbuf);
    if (rc != AIM_OK) return rc;
    for (size_t k = 0; k < n_pair; ++k) vec[k] = Kbuf[(size_t)pp[k] * (size_t)m + (size_t)pq[k]];
    return AIM_OK;
}

static void aim_gas_projection_error(aim_gasscf_solve_report *report_out, int32_t status)
{
    char detail[96];
    snprintf(detail, sizeof(detail), "GASSCF symmetry projection failed with status %d", (int)status);
    aim_error_detail_set("%s", detail);
    if (report_out) {
        report_out->status = status;
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", detail);
    }
}

static int32_t aim_gas_build_shell_or_prim_copy(
    const aim_wfn *proto, int32_t n_no, const double *occ, const double *no_C,
    aim_wfn **out_wfn)
{
    aim_wfn_basis_shells sh;
    if (aim_wfn_get_basis_shells(proto, &sh) == AIM_OK && sh.n_shells > 0 && sh.n_primitives > 0) {
        int32_t cart, normalized, nao;
        const int32_t convention_rc = aim_wfn_basis_constructor_convention(&sh, &cart, &normalized, &nao);
        if (convention_rc != AIM_OK) return convention_rc;
        if (nao != proto->nao) return AIM_ERR_UNSUPPORTED;
        int32_t *sh_n = (int32_t *)malloc((size_t)sh.n_shells * sizeof(int32_t));
        if (!sh_n) return AIM_ERR_NOMEM;
        for (int32_t s = 0; s < sh.n_shells; ++s) sh_n[s] = sh.primitive_offsets[s + 1] - sh.primitive_offsets[s];
        *out_wfn = aim_wfn_create_gto(
            proto->n_atoms, proto->atomic_Z, proto->atom_xyz,
            sh.n_shells, sh.center_index, sh.angular_momentum, sh_n,
            sh.exponents, sh.contraction_coefficients,
            cart, normalized,
            n_no, occ, no_C);
        free(sh_n);
        if (!*out_wfn) return AIM_ERR_CONVERGE;
        const int32_t rc = aim_wfn_set_basis_shells(*out_wfn, &sh);
        if (rc != AIM_OK) {
            aim_wfn_destroy(*out_wfn);
            *out_wfn = NULL;
        }
        return rc;
    }

    /* Fallback: unarchived primitive AOs via raw-primitive constructor */
    int32_t nao = proto->nao;
    int32_t *ctr = (int32_t *)malloc((size_t)nao * sizeof(int32_t));
    int32_t *lxyz = (int32_t *)malloc(3u * (size_t)nao * sizeof(int32_t));
    double *exps = (double *)malloc((size_t)nao * sizeof(double));
    double *C_raw = (double *)malloc((size_t)n_no * (size_t)nao * sizeof(double));
    if (!ctr || !lxyz || !exps || !C_raw) {
        free(ctr); free(lxyz); free(exps); free(C_raw);
        return AIM_ERR_NOMEM;
    }
    for (int32_t a = 0; a < nao; ++a) {
        const aim_prim_term *t = &proto->terms[proto->ao_term_off[a]];
        if (proto->ao_term_off[a + 1] - proto->ao_term_off[a] != 1) {
            free(ctr); free(lxyz); free(exps); free(C_raw);
            return AIM_ERR_UNSUPPORTED;
        }
        int32_t best_at = 0;
        double best_d2 = 1e30;
        for (int32_t at = 0; at < proto->n_atoms; ++at) {
            double dx = t->center[0] - proto->atom_xyz[3 * at + 0];
            double dy = t->center[1] - proto->atom_xyz[3 * at + 1];
            double dz = t->center[2] - proto->atom_xyz[3 * at + 2];
            double d2 = dx * dx + dy * dy + dz * dz;
            if (d2 < best_d2) { best_d2 = d2; best_at = at; }
        }
        ctr[a] = best_at;
        lxyz[3 * a + 0] = t->exp_xyz[0];
        lxyz[3 * a + 1] = t->exp_xyz[1];
        lxyz[3 * a + 2] = t->exp_xyz[2];
        exps[a] = t->alpha;
        for (int32_t k = 0; k < n_no; ++k) {
            C_raw[(size_t)k * (size_t)nao + (size_t)a] = no_C[(size_t)k * (size_t)nao + (size_t)a] * t->weight;
        }
    }
    int32_t st = AIM_OK;
    *out_wfn = aim_wfn_create_raw_prims(
        proto->n_atoms, proto->atomic_Z, proto->atom_xyz, nao, ctr, NULL, lxyz, exps,
        n_no, occ, C_raw, NULL, 1, NULL, NULL, &st);
    free(ctr); free(lxyz); free(exps); free(C_raw);
    return (*out_wfn != NULL) ? AIM_OK : (st != AIM_OK ? st : AIM_ERR_CONVERGE);
}

/* The default active space takes the first n_take orbitals of a list that is ordered by a key (the highest closed orbitals by energy, the
 * virtual orbitals by their exchange with the occupied ones). A set of orbitals of equal key is a degenerate set of the molecule,
 * and a space that holds one of its members and not the other is not closed under the point group: the energy of the state in
 * it is not that of the symmetric molecule, and the optimum breaks the symmetry. The count is moved to the end of the set when
 * the room allows, and to its start when it does not (so the whole set is outside). tol is relative to the size of the keys. */
#define AIM_GAS_DEGEN_TOL 1e-5
#define AIM_GAS_CORE_ENERGY (-3.0) /* Ha: a closed orbital below this energy is a core orbital of the default space */

static int32_t aim_gas_whole_sets(const double *key, int32_t n_key, int32_t n_take, int32_t room)
{
    if (!key || n_take <= 0 || n_take >= n_key) return n_take;
#define AIM_GAS_SAME_KEY(a, b) (fabs((a) - (b)) <= AIM_GAS_DEGEN_TOL * fmax(1.0, fmax(fabs(a), fabs(b))))
    if (!AIM_GAS_SAME_KEY(key[n_take - 1], key[n_take])) return n_take;
    int32_t hi = n_take;
    while (hi < n_key && AIM_GAS_SAME_KEY(key[hi - 1], key[hi])) ++hi;
    if (hi - n_take <= room) return hi;
    int32_t lo = n_take - 1;
    while (lo > 0 && AIM_GAS_SAME_KEY(key[lo - 1], key[lo])) --lo;
#undef AIM_GAS_SAME_KEY
    return lo;
}

/* The orbital optimizer of the macro-iteration: a limited-memory quasi-Newton method on the rotations between the orbitals of different
 * spaces (the energy of the state is invariant to the rotations within a space), preconditioned by the diagonal of the orbital
 * Hessian that the generalized Fock matrix gives.
 *
 * The energy E(kappa) of the orbitals C exp(kappa), with the CI solved for each, has the gradient g_pq = 2 (F_pq - F_qp) of the
 * generalized Fock matrix F. Its diagonal Hessian, in the approximation that the effective one-electron operator is held fixed, is
 *     h_pq = 2 (n_p Ftot_qq + n_q Ftot_pp) - 2 (F_pp + F_qq),
 * n the occupation of the orbital (2, the diagonal of the active density, 0). It is 4 (e_q - e_p) for an inactive and a virtual orbital, and
 * 2 (n_p - n_q)(Ftot_qq - Ftot_pp) when F_pp = n_p Ftot_pp, which are the diagonal Hessians of the Hartree-Fock and the mean-field
 * approximations; with the generalized Fock matrix it takes the correlation of the active electrons into account, which makes the
 * curvature of a rotation of a weakly occupied orbital as small as it is: the steps of an optimizer that bounds it from below by
 * a constant are an order of magnitude too short for those, and the iteration crawls (a gradient of 1e-2 unchanged for forty
 * macro-iterations). The two-electron terms of the Hessian are not in it, and the secant pairs of the last steps make up for them.
 * The pairs of rotations are in a fixed order, so that the pairs (s, y) of the steps stay comparable; a pair that does not satisfy
 * the curvature condition is not kept, which keeps the inverse Hessian positive definite and the direction a descent direction. */

#define AIM_GAS_QN_HISTORY  40     /* secant pairs kept */
#define AIM_GAS_STEP_MAX    0.30   /* the largest rotation of a step (the largest element of a pair's rotation, radian) */
#define AIM_GAS_HESS_FLOOR  0.003  /* the diagonal Hessian is not used below this (Ha): a curvature smaller than it is not believed */
#define AIM_GAS_LS_MAX      8      /* halvings of a step before the line search gives up on a direction */
#define AIM_GAS_ARMIJO      1e-4   /* the fraction of the decrease that the gradient predicts which a step must give */

typedef struct aim_gas_qn {
    size_t   n;
    int32_t  hist, count, head;
    double  *S, *Y, *rho, *a;
} aim_gas_qn;

static void aim_gas_qn_free(aim_gas_qn *q)
{
    if (!q) return;
    free(q->S); free(q->Y); free(q->rho); free(q->a); free(q);
}

static aim_gas_qn *aim_gas_qn_create(size_t n, int32_t hist)
{
    aim_gas_qn *q = (aim_gas_qn *)calloc(1, sizeof(*q));
    if (!q) return NULL;
    q->n = n;
    q->hist = hist;
    q->S = (double *)calloc((size_t)hist * (n > 0 ? n : 1u), sizeof(double));
    q->Y = (double *)calloc((size_t)hist * (n > 0 ? n : 1u), sizeof(double));
    q->rho = (double *)calloc((size_t)hist, sizeof(double));
    q->a = (double *)calloc((size_t)hist, sizeof(double));
    if (!q->S || !q->Y || !q->rho || !q->a) { aim_gas_qn_free(q); return NULL; }
    return q;
}

static void aim_gas_qn_reset(aim_gas_qn *q)
{
    if (q) { q->count = 0; q->head = 0; }
}

/* keeps the pair (s, y) if y.s is positive against the sizes of the two; returns 1 if kept */
static int aim_gas_qn_push(aim_gas_qn *q, const double *s, const double *y)
{
    double sy = 0.0, ss = 0.0, yy = 0.0;
    for (size_t k = 0; k < q->n; ++k) { sy += s[k] * y[k]; ss += s[k] * s[k]; yy += y[k] * y[k]; }
    if (!(sy > 1e-4 * sqrt(ss * yy)) || !(sy > 1e-14)) return 0;
    memcpy(q->S + (size_t)q->head * q->n, s, q->n * sizeof(double));
    memcpy(q->Y + (size_t)q->head * q->n, y, q->n * sizeof(double));
    q->rho[q->head] = 1.0 / sy;
    q->head = (q->head + 1) % q->hist;
    if (q->count < q->hist) ++q->count;
    return 1;
}

/* d = -H g, H the inverse Hessian of the secant pairs on top of the diagonal h (two-loop recursion) */
static void aim_gas_qn_direction(aim_gas_qn *q, const double *g, const double *h, double *d)
{
    const size_t n = q->n;
    for (size_t k = 0; k < n; ++k) d[k] = g[k];
    for (int32_t i = 0; i < q->count; ++i) {
        const int32_t idx = (q->head - 1 - i + 2 * q->hist) % q->hist;
        const double *si = q->S + (size_t)idx * n, *yi = q->Y + (size_t)idx * n;
        double dot = 0.0;
        for (size_t k = 0; k < n; ++k) dot += si[k] * d[k];
        q->a[i] = q->rho[idx] * dot;
        for (size_t k = 0; k < n; ++k) d[k] -= q->a[i] * yi[k];
    }
    for (size_t k = 0; k < n; ++k) d[k] /= h[k];
    for (int32_t i = q->count - 1; i >= 0; --i) {
        const int32_t idx = (q->head - 1 - i + 2 * q->hist) % q->hist;
        const double *si = q->S + (size_t)idx * n, *yi = q->Y + (size_t)idx * n;
        double dot = 0.0;
        for (size_t k = 0; k < n; ++k) dot += yi[k] * d[k];
        const double b = q->rho[idx] * dot;
        for (size_t k = 0; k < n; ++k) d[k] += si[k] * (q->a[i] - b);
    }
    for (size_t k = 0; k < n; ++k) d[k] = -d[k];
}
/* the diagonal of the orbital Hessian for the rotation of the orbitals p and q, kept at or above the floor and where the step of
 * the gradient would be larger than the largest rotation allowed (which makes the diagonal of the preconditioner the damping) */
static double aim_gas_diag_hessian(int32_t m, const double *F_tot, const double *F_gen,
                                   int32_t p, int32_t q, double n_p, double n_q, double g_pq)
{
    const double Fp = F_tot[(size_t)p * (size_t)m + (size_t)p], Fq = F_tot[(size_t)q * (size_t)m + (size_t)q];
    const double Gp = F_gen[(size_t)p * (size_t)m + (size_t)p], Gq = F_gen[(size_t)q * (size_t)m + (size_t)q];
    double h = 2.0 * (n_p * Fq + n_q * Fp) - 2.0 * (Gp + Gq);
    if (!(h > AIM_GAS_HESS_FLOOR)) h = AIM_GAS_HESS_FLOOR;
    const double damp = fabs(g_pq) / AIM_GAS_STEP_MAX;
    if (h < damp) h = damp;
    return h;
}

static AIM_MAYBE_UNUSED aim_wfn *aim_gasscf_run_impl(
    aim_ctx *ctx,
    const aim_wfn *seed_wfn,
    const aim_gasscf_spec *spec_opt,
    aim_gasscf_solve_report *report_out)
{
    if (!seed_wfn || seed_wfn->n_atoms <= 0 || seed_wfn->nao <= 0 ||
        !seed_wfn->no_C || !seed_wfn->no_occ || seed_wfn->wfx_is_spinor ||
        seed_wfn->mo_C_im || seed_wfn->n_edf) {
        return NULL;
    }
    if (spec_opt && (spec_opt->multiplicity < 0 || spec_opt->n_gas < 0 ||
                     spec_opt->n_gas > AIM_GASSCF_MAX_SPACES)) {
        return NULL;
    }
    if (report_out) memset(report_out, 0, sizeof(*report_out));

    aim_wfn *owned_seed = NULL;
    const aim_wfn *rw = NULL;
    if (aim_rsp_recontract_wfx_basis_ext(seed_wfn, 1, &owned_seed, &rw) != AIM_OK) return NULL;

    int32_t nat = rw->n_atoms, nao = rw->nao;
    int32_t n_elec = (int32_t)llround(rw->nelec);
    if (n_elec < 1 || fabs(rw->nelec - (double)n_elec) > 1e-3 || nao > AIM_MAX_SQUARE) {
        aim_wfn_destroy(owned_seed);
        return NULL;
    }

    int32_t mult = (spec_opt && spec_opt->multiplicity >= 1) ? spec_opt->multiplicity : 0;
    if (mult == 0) {
        if (rw->has_spin_1rdm) mult = rw->spin_two_S + 1;
        else {
            int32_t n_somo = 0;
            for (int32_t i = 0; i < rw->n_no; ++i) {
                if (fabs(rw->no_occ[i] - 1.0) <= 0.35) ++n_somo;
            }
            if (n_somo > 0 && ((n_elec - n_somo) & 1) == 0) mult = n_somo + 1;
            else mult = (n_elec & 1) ? 2 : 1;
        }
    }
    int32_t two_spin_S = mult - 1;
    if (two_spin_S < 0 || two_spin_S > n_elec || ((n_elec - two_spin_S) & 1) != 0) {
        aim_wfn_destroy(owned_seed);
        return NULL;
    }

    double v_nn = 0.0;
    for (int32_t a = 0; a < nat; ++a) {
        for (int32_t b = a + 1; b < nat; ++b) {
            double dx = rw->atom_xyz[3 * a + 0] - rw->atom_xyz[3 * b + 0];
            double dy = rw->atom_xyz[3 * a + 1] - rw->atom_xyz[3 * b + 1];
            double dz = rw->atom_xyz[3 * a + 2] - rw->atom_xyz[3 * b + 2];
            double r = sqrt(dx * dx + dy * dy + dz * dz);
            if (!(r > 0.0)) { aim_wfn_destroy(owned_seed); return NULL; }
            v_nn += rw->atomic_Z[a] * rw->atomic_Z[b] / r;
        }
    }

    size_t nn = (size_t)nao * (size_t)nao;
    double *S = (double *)calloc(nn, sizeof(double));
    double *T = (double *)calloc(nn, sizeof(double));
    double *Vn = (double *)calloc(nn, sizeof(double));
    double *h_ao = (double *)calloc(nn, sizeof(double));
    double *s_ev = (double *)malloc((size_t)nao * sizeof(double));
    double *s_U = (double *)malloc(nn * sizeof(double));
    double *C_seed = (double *)calloc(nn, sizeof(double));
    aim_ints *ints = (n_elec >= 2) ? aim_ints_create(rw) : NULL;
    if (ints) (void)aim_ints_store_warm(ctx, ints);
    if (!S || !T || !Vn || !h_ao || !s_ev || !s_U || !C_seed || (n_elec >= 2 && !ints)) {
        free(S); free(T); free(Vn); free(h_ao); free(s_ev); free(s_U); free(C_seed);
        aim_ints_destroy(ints); aim_wfn_destroy(owned_seed);
        return NULL;
    }

    if (aim_md_int1e(rw, S, T, Vn) != AIM_OK || aim_dsyev(nao, S, s_ev, s_U) != AIM_OK) {
        free(S); free(T); free(Vn); free(h_ao); free(s_ev); free(s_U); free(C_seed);
        aim_ints_destroy(ints); aim_wfn_destroy(owned_seed);
        return NULL;
    }
    for (size_t u = 0; u < nn; ++u) h_ao[u] = T[u] + Vn[u];

    /* Build full m-dimensional orthonormal seed space [m * nao], row-major */
    double s_max = (s_ev[nao - 1] > 0.0) ? s_ev[nao - 1] : 1.0;
    int32_t m = 0;
    for (int32_t i = 0; i < nao; ++i) if (s_ev[i] > 1e-9 * s_max) ++m;
    int32_t n_closed_s = (n_elec - two_spin_S) / 2;
    int32_t n_somo_s = two_spin_S;
    int32_t n_occ_s = n_closed_s + n_somo_s;
    if (m < n_occ_s || m < 1) {
        free(S); free(T); free(Vn); free(h_ao); free(s_ev); free(s_U); free(C_seed);
        aim_ints_destroy(ints); aim_wfn_destroy(owned_seed);
        return NULL;
    }

    int32_t seed_space_rc = aim_gas_build_seed_orthonormal_space(rw, m, S, s_ev, s_U, C_seed);
    if (seed_space_rc != AIM_OK) {
        free(S); free(T); free(Vn); free(h_ao); free(s_ev); free(s_U); free(C_seed);
        aim_ints_destroy(ints); aim_wfn_destroy(owned_seed);
        return NULL;
    }

    /* the point group of the integrals: the Fock passes below build one shell quartet per orbit of it when their densities
     * are invariant (aim_gasscf_sym.c); sym.mode report and off build as always */
    aim_gas_sym *gs = aim_gas_sym_create(ctx, rw, ints, S, h_ao);

    /* Evaluate seed SCF energy and canonicalize closed + IVO virtual orbitals */
    double closed_key[AIM_GASSCF_MAX_ACT_ORBITALS + 2], virt_key[AIM_GASSCF_MAX_ACT_ORBITALS + 2];
    int32_t n_closed_key = 0, n_virt_key = 0;
    /* the closed orbitals of the core (below AIM_GAS_CORE_ENERGY) are not taken into the default active space, and the correlating
     * virtuals of the default space are ranked by their exchange with the valence orbitals: with the core among the occupied
     * ones the first of them is the orbital that correlates the 1s shell (the exchange with the shell it is near is the
     * largest), which puts the polarization of the core into the contact density that the valence correlation should give.
     * An explicit space is not changed. */
    const int explicit_space = (spec_opt && spec_opt->n_gas > 0);
    int32_t n_core = 0;
    double e_seed = v_nn;
    double *D_a = (double *)calloc(nn, sizeof(double));
    double *D_b = (double *)calloc(nn, sizeof(double));
    double *J_s = (double *)calloc(2u * nn, sizeof(double));
    double *K_s = (double *)calloc(2u * nn, sizeof(double));
    double *F_avg = (double *)calloc(nn, sizeof(double));
    if (D_a && D_b && J_s && K_s && F_avg) {
        if (n_occ_s > 0) aim_dgemm(1, 0, nao, nao, n_occ_s, 1.0, C_seed, C_seed, 0.0, D_a);
        if (n_closed_s > 0) aim_dgemm(1, 0, nao, nao, n_closed_s, 1.0, C_seed, C_seed, 0.0, D_b);
        double *Da_pair = (double *)malloc(2u * nn * sizeof(double));
        if (Da_pair) {
            memcpy(Da_pair, D_a, nn * sizeof(double));
            memcpy(Da_pair + nn, D_b, nn * sizeof(double));
            if (ints) aim_gas_sym_jk(gs, ctx, ints, AIM_GAS_PASS_FOCK, 2, Da_pair, J_s, K_s);
            free(Da_pair);
        }
        for (size_t u = 0; u < nn; ++u) {
            double fa = h_ao[u] + J_s[u] + J_s[nn + u] - K_s[u];
            double fb = h_ao[u] + J_s[u] + J_s[nn + u] - K_s[nn + u];
            e_seed += 0.5 * (D_a[u] * (h_ao[u] + fa) + D_b[u] * (h_ao[u] + fb));
            F_avg[u] = 0.5 * (fa + fb);
        }
        /* Semicanonicalize closed MOs by ascending energy so frontier MOs lie adjacent to SOMO */
        if (n_closed_s > 1) {
            size_t nc = (size_t)n_closed_s;
            double *tmp = (double *)malloc(nc * (size_t)nao * sizeof(double));
            double *fsub = (double *)malloc(nc * nc * sizeof(double));
            double *fev = (double *)malloc(nc * sizeof(double));
            double *fU = (double *)malloc(nc * nc * sizeof(double));
            double *cnew = (double *)malloc(nc * (size_t)nao * sizeof(double));
            if (tmp && fsub && fev && fU && cnew) {
                if (aim_dgemm(0, 0, n_closed_s, nao, nao, 1.0, C_seed, F_avg, 0.0, tmp) == AIM_OK &&
                    aim_dgemm(0, 1, n_closed_s, n_closed_s, nao, 1.0, tmp, C_seed, 0.0, fsub) == AIM_OK &&
                    aim_dsyev(n_closed_s, fsub, fev, fU) == AIM_OK &&
                    aim_dgemm(1, 0, n_closed_s, nao, n_closed_s, 1.0, fU, C_seed, 0.0, cnew) == AIM_OK) {
                    memcpy(C_seed, cnew, nc * (size_t)nao * sizeof(double));
                    if (!explicit_space) {
                        while (n_core < n_closed_s - 1 && fev[n_core] < AIM_GAS_CORE_ENERGY) ++n_core;
                    }
                    /* the energies from the HOMO down, for the default space not to cut a degenerate set */
                    for (int32_t t = 0; t < n_closed_s && t < AIM_GASSCF_MAX_ACT_ORBITALS + 2; ++t) closed_key[n_closed_key++] = fev[n_closed_s - 1 - t];
                }
            }
            free(tmp); free(fsub); free(fev); free(fU); free(cnew);
        }
        /* Rank correlating virtuals by descending K[D_occ] exchange coupling (IVO localized virtuals) */
        int32_t n_virt = m - n_occ_s;
        if (n_virt > 1 && ints) {
            size_t nv = (size_t)n_virt;
            double *Kv = (double *)calloc(nn, sizeof(double));
            double *tmp = (double *)malloc(nv * (size_t)nao * sizeof(double));
            double *ksub = (double *)malloc(nv * nv * sizeof(double));
            double *kev = (double *)malloc(nv * sizeof(double));
            double *kU = (double *)malloc(nv * nv * sizeof(double));
            double *cnew = (double *)malloc(nv * (size_t)nao * sizeof(double));
            double *D_val = NULL;
            const double *D_ivo = D_a;
            if (n_core > 0) {
                D_val = (double *)malloc(nn * sizeof(double));
                if (D_val) {
                    memcpy(D_val, D_a, nn * sizeof(double));
                    if (aim_dgemm(1, 0, nao, nao, n_core, -1.0, C_seed, C_seed, 1.0, D_val) == AIM_OK) D_ivo = D_val;
                }
            }
            if (Kv && tmp && ksub && kev && kU && cnew) {
                const double *C_virt = C_seed + (size_t)n_occ_s * (size_t)nao;
                if (aim_gas_sym_jk(gs, ctx, ints, AIM_GAS_PASS_FOCK, 1, D_ivo, NULL, Kv) == AIM_OK &&
                    aim_dgemm(0, 0, n_virt, nao, nao, 1.0, C_virt, Kv, 0.0, tmp) == AIM_OK &&
                    aim_dgemm(0, 1, n_virt, n_virt, nao, 1.0, tmp, C_virt, 0.0, ksub) == AIM_OK) {
                    /* Negate so aim_dsyev ascending order places highest-exchange correlating virtuals first */
                    for (size_t u = 0; u < nv * nv; ++u) ksub[u] = -ksub[u];
                    if (aim_dsyev(n_virt, ksub, kev, kU) == AIM_OK &&
                        aim_dgemm(1, 0, n_virt, nao, n_virt, 1.0, kU, C_virt, 0.0, cnew) == AIM_OK) {
                        for (int32_t t = 0; t < n_virt && t < AIM_GASSCF_MAX_ACT_ORBITALS + 2; ++t) virt_key[n_virt_key++] = -kev[t];
                        memcpy(C_seed + (size_t)n_occ_s * (size_t)nao, cnew, nv * (size_t)nao * sizeof(double));
                    }
                }
            }
            free(Kv); free(tmp); free(ksub); free(kev); free(kU); free(cnew); free(D_val);
        }
    }
    free(D_a); free(D_b); free(J_s); free(K_s); free(F_avg);
    free(T); free(Vn); free(s_ev); free(s_U);

    /* Configure GAS specification */
    int32_t n_inact = 0, n_gas = 0, n_act = 0, n_act_e = 0;
    int32_t gas_norb[AIM_GASSCF_MAX_SPACES] = {0};
    int32_t cum_min[AIM_GASSCF_MAX_SPACES] = {0};
    int32_t cum_max[AIM_GASSCF_MAX_SPACES] = {0};
    int32_t max_iter = (spec_opt && spec_opt->max_iterations > 0) ? spec_opt->max_iterations : 200;
    double grad_tol = (spec_opt && spec_opt->grad_tol > 0.0) ? spec_opt->grad_tol : 1e-5;

    if (spec_opt && spec_opt->n_gas > 0) {
        n_gas = spec_opt->n_gas;
        for (int32_t g = 0; g < n_gas; ++g) {
            if (spec_opt->gas_norb[g] < 1 || spec_opt->cum_min[g] < 0 ||
                spec_opt->cum_max[g] < spec_opt->cum_min[g]) {
                free(S); free(h_ao); free(C_seed); aim_ints_destroy(ints); aim_gas_sym_destroy(gs); aim_wfn_destroy(owned_seed);
                return NULL;
            }
            gas_norb[g] = spec_opt->gas_norb[g];
            cum_min[g] = spec_opt->cum_min[g];
            cum_max[g] = spec_opt->cum_max[g];
            n_act += gas_norb[g];
        }
        if (cum_min[n_gas - 1] != cum_max[n_gas - 1]) {
            free(S); free(h_ao); free(C_seed); aim_ints_destroy(ints); aim_gas_sym_destroy(gs); aim_wfn_destroy(owned_seed);
            return NULL;
        }
        n_act_e = cum_min[n_gas - 1];
        if (spec_opt->n_inactive >= 0) n_inact = spec_opt->n_inactive;
        else {
            if (n_elec < n_act_e || ((n_elec - n_act_e) & 1) != 0) {
                free(S); free(h_ao); free(C_seed); aim_ints_destroy(ints); aim_gas_sym_destroy(gs); aim_wfn_destroy(owned_seed);
                return NULL;
            }
            n_inact = (n_elec - n_act_e) / 2;
        }
    } else {
        int32_t n_virt = m - n_occ_s;
        if (n_elec == 1) {
            n_inact = 0;
            n_gas = 1;
            gas_norb[0] = (m < 4) ? m : 4;
            cum_min[0] = cum_max[0] = 1;
            n_act = gas_norb[0];
            n_act_e = 1;
        } else if (n_somo_s > 0) {
            int32_t m1 = (n_closed_s - n_core < 4) ? n_closed_s - n_core : 4;
            int32_t m2 = (n_somo_s < 4) ? n_somo_s : 4;
            int32_t m3 = (n_virt < 4) ? n_virt : 4;
            /* the spaces are closed under the point group of the molecule: a degenerate set is in a space whole or not at all */
            m1 = aim_gas_whole_sets(closed_key, n_closed_key, m1, AIM_GASSCF_MAX_ACT_ORBITALS - m1 - m2 - m3);
            int32_t rem = AIM_GASSCF_MAX_ACT_ORBITALS - m1 - m2;
            if (m3 > rem) m3 = rem;
            m3 = aim_gas_whole_sets(virt_key, n_virt_key, m3, rem - m3);
            n_inact = n_closed_s - m1;
            n_act_e = 2 * m1 + n_somo_s;
            if (m1 > 0 && m3 > 0) {
                n_gas = 3;
                gas_norb[0] = m1; cum_min[0] = (2 * m1 >= 2) ? (2 * m1 - 2) : 0; cum_max[0] = 2 * m1;
                gas_norb[1] = m2; cum_min[1] = (n_act_e >= 2) ? (n_act_e - 2) : 0; cum_max[1] = n_act_e;
                gas_norb[2] = m3; cum_min[2] = n_act_e; cum_max[2] = n_act_e;
            } else if (m3 > 0) {
                n_gas = 2;
                gas_norb[0] = m2; cum_min[0] = (n_act_e >= 1) ? (n_act_e - 1) : 0; cum_max[0] = n_act_e;
                gas_norb[1] = m3; cum_min[1] = n_act_e; cum_max[1] = n_act_e;
            } else {
                n_gas = 1;
                gas_norb[0] = m1 + m2; cum_min[0] = n_act_e; cum_max[0] = n_act_e;
            }
            n_act = m1 + m2 + m3;
        } else {
            int32_t m1 = (n_closed_s - n_core < 3) ? n_closed_s - n_core : 3;
            int32_t m2 = (n_virt < 3) ? n_virt : 3;
            m1 = aim_gas_whole_sets(closed_key, n_closed_key, m1, AIM_GASSCF_MAX_ACT_ORBITALS - m1 - m2);
            m2 = aim_gas_whole_sets(virt_key, n_virt_key, m2, AIM_GASSCF_MAX_ACT_ORBITALS - m1 - m2);
            n_inact = n_closed_s - m1;
            n_act_e = 2 * m1;
            if (m2 > 0) {
                n_gas = 2;
                gas_norb[0] = m1; cum_min[0] = (2 * m1 >= 2) ? (2 * m1 - 2) : 0; cum_max[0] = 2 * m1;
                gas_norb[1] = m2; cum_min[1] = n_act_e; cum_max[1] = n_act_e;
            } else {
                n_gas = 1;
                gas_norb[0] = m1; cum_min[0] = n_act_e; cum_max[0] = n_act_e;
            }
            n_act = m1 + m2;
        }
    }

    int32_t n_act_a = (n_act_e + two_spin_S) / 2;
    int32_t n_act_b = (n_act_e - two_spin_S) / 2;
    if (n_act < 1 || n_act > AIM_GASSCF_MAX_ACT_ORBITALS ||
        n_inact < 0 || n_inact + n_act > m ||
        2 * n_inact + n_act_e != n_elec ||
        n_act_a + n_act_b != n_act_e || n_act_a < 0 || n_act_b < 0 ||
        n_act_a > n_act || n_act_b > n_act) {
        free(S); free(h_ao); free(C_seed); aim_ints_destroy(ints); aim_gas_sym_destroy(gs); aim_wfn_destroy(owned_seed);
        return NULL;
    }

    uint32_t *det_a = NULL, *det_b = NULL;
    int32_t n_det = 0;
    if (aim_gas_enumerate_dets(n_act, n_gas, gas_norb, cum_min, cum_max, n_act_a, n_act_b,
                               AIM_GAS_MAX_DETS, &det_a, &det_b, &n_det) != AIM_OK) {
        free(S); free(h_ao); free(C_seed); aim_ints_destroy(ints); aim_gas_sym_destroy(gs); aim_wfn_destroy(owned_seed);
        return NULL;
    }
    aim_gas_ci_topo tp;
    if (aim_gas_build_ci_topo(n_act, n_det, det_a, det_b, two_spin_S, n_act_b, &tp) != AIM_OK) {
        free(det_a); free(det_b); free(S); free(h_ao); free(C_seed);
        aim_ints_destroy(ints); aim_gas_sym_destroy(gs); aim_wfn_destroy(owned_seed);
        return NULL;
    }

    /* Label GAS shell ID for each MO 0..m-1 (-1 inactive, 0..n_gas-1 GAS, n_gas secondary) */
    int32_t *orb_space = (int32_t *)malloc((size_t)m * sizeof(int32_t));
    for (int32_t p = 0; p < n_inact; ++p) orb_space[p] = -1;
    int32_t ap_cur = n_inact;
    for (int32_t g = 0; g < n_gas; ++g) {
        for (int32_t k = 0; k < gas_norb[g]; ++k) orb_space[ap_cur++] = g;
    }
    for (; ap_cur < m; ++ap_cur) orb_space[ap_cur] = n_gas;

    size_t mm = (size_t)m * (size_t)m;
    size_t na = (size_t)n_act;
    size_t n_ap = (na * (na + 1u)) / 2u;
    double *C_mo = (double *)malloc((size_t)m * (size_t)nao * sizeof(double));
    double *C_try = (double *)malloc((size_t)m * (size_t)nao * sizeof(double));
    double *F_in = (double *)calloc(nn, sizeof(double));
    double *F_ac = (double *)calloc(nn, sizeof(double));
    double *h_eff = (double *)calloc(na * na, sizeof(double));
    double *eri_act = (double *)calloc(na * na * na * na, sizeof(double));
    double *J_ap = (double *)calloc((n_ap > 0 ? n_ap : 1u) * nn, sizeof(double));
    double *c0 = (double *)calloc((size_t)n_det, sizeof(double));
    double *c0_try = (double *)calloc((size_t)n_det, sizeof(double));
    double *gamma1 = (double *)calloc(na * na, sizeof(double));
    double *gspin = (double *)calloc(na * na, sizeof(double));
    double *gamma2 = (double *)calloc(na * na * na * na, sizeof(double));
    double *F_tot = (double *)calloc(mm, sizeof(double));
    double *F_gen = (double *)calloc(mm, sizeof(double));
    double *K_step = (double *)calloc(mm, sizeof(double));
    if (!orb_space || !C_mo || !C_try || !F_in || !F_ac || !h_eff || !eri_act || !J_ap ||
        !c0 || !c0_try || !gamma1 || !gspin || !gamma2 || !F_tot || !F_gen || !K_step) {
        free(orb_space); free(C_mo); free(C_try); free(F_in); free(F_ac); free(h_eff); free(eri_act);
        free(J_ap); free(c0); free(c0_try); free(gamma1); free(gspin); free(gamma2);
        free(F_tot); free(F_gen); free(K_step);
        aim_gas_ci_topo_free(&tp); free(det_a); free(det_b);
        free(S); free(h_ao); free(C_seed); aim_ints_destroy(ints); aim_gas_sym_destroy(gs); aim_wfn_destroy(owned_seed);
        return NULL;
    }

    memcpy(C_mo, C_seed, (size_t)m * (size_t)nao * sizeof(double));
    free(C_seed);
    /* the orbitals of each space adapted to the irreps of the Abelian subgroup that the spaces are closed under, and labelled */
    (void)aim_gas_sym_adapt(gs, S, m, n_inact, n_act, orb_space, C_mo);
    /* used by tests/test_gasscf_sym.c; referenced so that the single-file copy, where they are static, does not warn */
    (void)aim_gasscf_ci_ground_full;
    (void)aim_gasscf_ci_probe;
    /* the CI by irrep: with the orbitals labelled, the determinants of one irrep per solve */
    aim_gas_blk *blk = NULL;
    if (aim_gas_sym_n_irrep(gs) > 1 && n_act <= AIM_GASSCF_MAX_ACT_ORBITALS) {
        int32_t lab[AIM_GASSCF_MAX_ACT_ORBITALS];
        for (int32_t t = 0; t < n_act; ++t) lab[t] = aim_gas_sym_label(gs, n_inact + t);
        blk = aim_gas_blk_build(n_act, n_det, det_a, det_b, lab, aim_gas_sym_n_irrep(gs), two_spin_S, n_act_b);
    }
    for (int32_t t = 0; t < n_act && t < n_act_e; ++t) {
        /* Safe initial diagonal gamma1 weights for F_act before first CI */
        gamma1[(size_t)t * na + (size_t)t] = (t * 2 + 2 <= n_act_e) ? 2.0 : ((double)(n_act_e - 2 * t) > 0 ? 1.0 : 0.0);
    }

    double ms = 0.5 * (double)two_spin_S;
    double s2_target = ms * (ms + 1.0);
    double spin_shift = (two_spin_S >= 0) ? AIM_GAS_SPIN_PENALTY : 0.0;
    double e_in_vnn = v_nn, e_act = 0.0, e_tot = 0.0, s2_val = s2_target, g_max = 0.0;
    int converged = 0, macro_it = 0;

    int32_t rc = aim_gas_eval_ao_and_eri(ctx, ints, gs, 1, nao, m, n_inact, n_act, C_mo,
                                         h_ao, v_nn, gamma1, F_in, F_ac, h_eff, eri_act,
                                         J_ap, &e_in_vnn);
    if (rc == AIM_OK) {
        rc = aim_gas_blk_solve(blk, &tp, det_a, det_b, h_eff, eri_act,
                               spin_shift, s2_target, c0, &e_act, &s2_val);
    }
    if (rc == AIM_OK) {
        aim_gas_blk_rdms(blk, &tp, det_a, det_b, c0, gamma1, gspin, gamma2);
        rc = aim_gas_eval_ao_and_eri(ctx, ints, gs, 1, nao, m, n_inact, n_act, C_mo,
                                     h_ao, v_nn, gamma1, F_in, F_ac, h_eff, eri_act,
                                     J_ap, &e_in_vnn);
        e_tot = e_in_vnn + e_act;
    }

    /* The rotations of the macro-iteration. The state is of one irrep of A (a state whose C1 vector is a combination of degenerate
     * members, a tie of the CI, is not: the restriction ends there), so its density is invariant under A and the orbital gradient
     * between orbitals of different irreps is zero. Those pairs are left out of the step, and the orbitals keep their irreps to
     * rounding for the whole run: the symmetry-breaking rotations that rounding noise puts into the C1 step, which the macro-iteration
     * amplifies by a factor of ten per step, are not taken. What is left out is measured at every step, and the restriction is dropped
     * if it is not zero. */
    int32_t *lab_all = NULL;
    int rot_sym = 0, rot_dropped = 0;
    int32_t rot_iters = 0;
    int64_t rot_pairs = 0;
    double rot_forb_max = 0.0;
    if (aim_gas_sym_n_irrep(gs) > 1) {
        lab_all = (int32_t *)malloc((size_t)m * sizeof(int32_t));
        if (lab_all) {
            for (int32_t p = 0; p < m; ++p) lab_all[p] = aim_gas_sym_label(gs, p);
            rot_sym = 1;
        }
    }
    /* the rotations of the macro-iteration: the pairs of orbitals of different spaces, in a fixed order */
    size_t n_pair = 0;
    for (int32_t p = 0; p < m; ++p) {
        for (int32_t q = p + 1; q < m; ++q) {
            if (orb_space[p] != orb_space[q]) ++n_pair;
        }
    }
    const size_t n_pair_alloc = n_pair > 0 ? n_pair : 1u;
    int32_t *pair_p = (int32_t *)malloc(n_pair_alloc * sizeof(int32_t));
    int32_t *pair_q = (int32_t *)malloc(n_pair_alloc * sizeof(int32_t));
    double *g_vec = (double *)calloc(n_pair_alloc, sizeof(double));
    double *h_vec = (double *)calloc(n_pair_alloc, sizeof(double));
    double *d_vec = (double *)calloc(n_pair_alloc, sizeof(double));
    double *s_prev = (double *)calloc(n_pair_alloc, sizeof(double));
    double *g_prev = (double *)calloc(n_pair_alloc, sizeof(double));
    double *y_vec = (double *)calloc(n_pair_alloc, sizeof(double));
    aim_gas_qn *qn = aim_gas_qn_create(n_pair, AIM_GAS_QN_HISTORY);
    if (!pair_p || !pair_q || !g_vec || !h_vec || !d_vec || !s_prev || !g_prev || !y_vec || !qn) rc = AIM_ERR_NOMEM;
    if (rc == AIM_OK) {
        size_t kk = 0;
        for (int32_t p = 0; p < m; ++p) {
            for (int32_t q = p + 1; q < m; ++q) {
                if (orb_space[p] == orb_space[q]) continue;
                pair_p[kk] = p; pair_q[kk] = q; ++kk;
            }
        }
    }
    double *g_raw = (double *)calloc(n_pair_alloc, sizeof(double));
    if (!g_raw) rc = AIM_ERR_NOMEM;
    /* the projection on the group of the spaces, when it is larger than the Abelian subgroup of the labels (D3h, Td, D6h...) */
    int proj_dropped = 0;
    int32_t proj_ops = 0, proj_iters = 0, proj_skipped = 0;
    double proj_defect = 0.0;
    int have_prev = 0;        /* (s_prev, g_prev) are the step and the gradient before it, for the pairs of this iteration */
    int prev_restricted = -1;
    for (macro_it = 0; rc == AIM_OK && macro_it < max_iter; ++macro_it) {
        rc = aim_gas_build_fock_gen(nao, m, n_inact, n_act, C_mo, F_in, F_ac,
                                    gamma1, gamma2, J_ap, F_tot, F_gen);
        if (rc != AIM_OK) break;

        int restrict_now = rot_sym && !aim_gas_blk_is_off(blk);
        double g_forb = 0.0;
        int64_t n_excl = 0;
        for (int pass = 0; pass < 2; ++pass) {
            g_max = 0.0;
            g_forb = 0.0;
            n_excl = 0;
            for (size_t k = 0; k < n_pair; ++k) {
                const int32_t p = pair_p[k], q = pair_q[k];
                const double g_pq = 2.0 * (F_gen[(size_t)q * (size_t)m + (size_t)p] -
                                           F_gen[(size_t)p * (size_t)m + (size_t)q]);
                if (restrict_now && lab_all[p] != lab_all[q]) {
                    if (fabs(g_pq) > g_forb) g_forb = fabs(g_pq);
                    ++n_excl;
                    g_vec[k] = 0.0;
                    h_vec[k] = 1.0;
                    continue;
                }
                if (fabs(g_pq) > g_max) g_max = fabs(g_pq);
                const double occ_p = (orb_space[p] < 0) ? 2.0
                                   : ((orb_space[p] < n_gas) ? gamma1[(size_t)(p - n_inact) * na + (size_t)(p - n_inact)] : 0.0);
                const double occ_q = (orb_space[q] < 0) ? 2.0
                                   : ((orb_space[q] < n_gas) ? gamma1[(size_t)(q - n_inact) * na + (size_t)(q - n_inact)] : 0.0);
                g_vec[k] = g_pq;
                h_vec[k] = aim_gas_diag_hessian(m, F_tot, F_gen, p, q, occ_p, occ_q, g_pq);
            }
            if (restrict_now && g_forb > AIM_GAS_ROT_TOL) {
                /* the gradient that symmetry says is zero is not: the state is not of one irrep. The C1 step, from now on */
                rot_sym = 0;
                rot_dropped = 1;
                restrict_now = 0;
                continue;
            }
            break;
        }
        if (restrict_now) {
            ++rot_iters;
            rot_pairs = n_excl;
            if (g_forb > rot_forb_max) rot_forb_max = g_forb;
        }
        int proj_now = 0;
        if (restrict_now && !proj_dropped && g_raw) {
            double dfx = 0.0;
            const int32_t nops = aim_gas_sym_proj_prepare(gs, S, m, n_inact, n_act, orb_space, C_mo, gamma1, &dfx);
            if (dfx > proj_defect) proj_defect = dfx;
            if (nops > 1) {
                memcpy(g_raw, g_vec, n_pair * sizeof(double));
                rc = aim_gas_project_pairs(gs, m, n_pair, pair_p, pair_q, K_step, g_vec);
                if (rc != AIM_OK) { aim_gas_projection_error(report_out, rc); break; }
                double removed = 0.0;
                for (size_t k = 0; k < n_pair; ++k) removed = fmax(removed, fabs(g_raw[k] - g_vec[k]));
                if (removed > proj_defect) proj_defect = removed;
                if (removed > fmax(AIM_GAS_ROT_TOL, aim_gas_sym_state_tol(gs))) {
                    /* the gradient has a part that the group does not allow: the state is not symmetric. No projection from now on
                     * (the orbitals of a seed that is symmetric to its convergence have a part of the size of that, which the
                     * projection of the step leaves as it is) */
                    memcpy(g_vec, g_raw, n_pair * sizeof(double));
                    proj_dropped = 1;
                } else {
                    proj_now = 1;
                    proj_ops = nops;
                    ++proj_iters;
                    g_max = 0.0;
                    for (size_t k = 0; k < n_pair; ++k) g_max = fmax(g_max, fabs(g_vec[k]));
                }
            } else if (nops < 0) {
                ++proj_skipped;
            }
        }
        if (prev_restricted != restrict_now + 2 * proj_now) {
            /* a different set of rotations: the pairs of the earlier steps do not belong to this problem */
            aim_gas_qn_reset(qn);
            have_prev = 0;
            prev_restricted = restrict_now + 2 * proj_now;
        }
        if (g_max < grad_tol) { converged = 1; break; }

        /* the secant pair of the last step */
        if (have_prev) {
            for (size_t k = 0; k < n_pair; ++k) y_vec[k] = g_vec[k] - g_prev[k];
            (void)aim_gas_qn_push(qn, s_prev, y_vec);
        }

        int accepted = 0;
        for (int attempt = 0; attempt < 2 && !accepted; ++attempt) {
            if (attempt == 1) aim_gas_qn_reset(qn);   /* the quasi-Newton direction failed: the preconditioned gradient */
            aim_gas_qn_direction(qn, g_vec, h_vec, d_vec);
            if (proj_now) {
                rc = aim_gas_project_pairs(gs, m, n_pair, pair_p, pair_q, K_step, d_vec);
                if (rc != AIM_OK) { aim_gas_projection_error(report_out, rc); break; }
            }
            double gd = 0.0, dmax = 0.0;
            for (size_t k = 0; k < n_pair; ++k) {
                gd += g_vec[k] * d_vec[k];
                if (fabs(d_vec[k]) > dmax) dmax = fabs(d_vec[k]);
            }
            if (!(gd < 0.0) && qn->count > 0) {
                /* not a descent direction (rounding): the preconditioned gradient */
                aim_gas_qn_reset(qn);
                aim_gas_qn_direction(qn, g_vec, h_vec, d_vec);
                if (proj_now) {
                    rc = aim_gas_project_pairs(gs, m, n_pair, pair_p, pair_q, K_step, d_vec);
                    if (rc != AIM_OK) { aim_gas_projection_error(report_out, rc); break; }
                }
                gd = 0.0; dmax = 0.0;
                for (size_t k = 0; k < n_pair; ++k) {
                    gd += g_vec[k] * d_vec[k];
                    if (fabs(d_vec[k]) > dmax) dmax = fabs(d_vec[k]);
                }
            }
            if (!(gd < 0.0)) break;
            if (dmax > AIM_GAS_STEP_MAX) {
                const double sc = AIM_GAS_STEP_MAX / dmax;
                for (size_t k = 0; k < n_pair; ++k) d_vec[k] *= sc;
                gd *= sc;
            }
            memset(K_step, 0, mm * sizeof(double));
            for (size_t k = 0; k < n_pair; ++k) {
                K_step[(size_t)pair_p[k] * (size_t)m + (size_t)pair_q[k]] = d_vec[k];
                K_step[(size_t)pair_q[k] * (size_t)m + (size_t)pair_p[k]] = -d_vec[k];
            }
            double alpha = 1.0;
            for (int ls = 0; ls < AIM_GAS_LS_MAX; ++ls, alpha *= 0.5) {
                if (aim_gas_rotate_mos_exp(m, nao, C_mo, K_step, alpha, S, C_try) != AIM_OK) continue;
                double ein_try = 0.0, eact_try = 0.0, s2_try = s2_target;
                memcpy(c0_try, c0, (size_t)n_det * sizeof(double));
                if (aim_gas_eval_ao_and_eri(ctx, ints, gs, restrict_now, nao, m, n_inact, n_act, C_try,
                                            h_ao, v_nn, gamma1, F_in, F_ac, h_eff, eri_act,
                                            J_ap, &ein_try) != AIM_OK ||
                    aim_gas_blk_solve(blk, &tp, det_a, det_b, h_eff, eri_act,
                                      spin_shift, s2_target, c0_try, &eact_try, &s2_try) != AIM_OK) {
                    continue;
                }
                const double e_try = ein_try + eact_try;
                if (e_try <= e_tot + AIM_GAS_ARMIJO * alpha * gd + 1e-10) {
                    accepted = 1;
                    memcpy(C_mo, C_try, (size_t)m * (size_t)nao * sizeof(double));
                    memcpy(c0, c0_try, (size_t)n_det * sizeof(double));
                    aim_gas_blk_rdms(blk, &tp, det_a, det_b, c0, gamma1, gspin, gamma2);
                    rc = aim_gas_eval_ao_and_eri(ctx, ints, gs, restrict_now, nao, m, n_inact, n_act, C_mo,
                                                 h_ao, v_nn, gamma1, F_in, F_ac, h_eff, eri_act,
                                                 J_ap, &e_in_vnn);
                    e_act = eact_try;
                    e_tot = e_in_vnn + e_act;
                    s2_val = s2_try;
                    for (size_t k = 0; k < n_pair; ++k) { s_prev[k] = alpha * d_vec[k]; g_prev[k] = g_vec[k]; }
                    have_prev = 1;
                    break;
                }
            }
            if (rc != AIM_OK) break;
        }
        if (!accepted) break;
    }
    /* the gradient at the orbitals that are returned decides whether the run has converged: the one that the loop measured is at
     * the orbitals of the step before when the loop ended by its count or by a step that no search could take */
    if (rc == AIM_OK && !converged) {
        rc = aim_gas_build_fock_gen(nao, m, n_inact, n_act, C_mo, F_in, F_ac,
                                    gamma1, gamma2, J_ap, F_tot, F_gen);
        if (rc == AIM_OK) {
            const int restrict_end = rot_sym && !aim_gas_blk_is_off(blk);
            g_max = 0.0;
            for (size_t k = 0; k < n_pair; ++k) {
                const int32_t p = pair_p[k], q = pair_q[k];
                if (restrict_end && lab_all[p] != lab_all[q]) continue;
                const double g_pq = fabs(2.0 * (F_gen[(size_t)q * (size_t)m + (size_t)p] - F_gen[(size_t)p * (size_t)m + (size_t)q]));
                if (g_pq > g_max) g_max = g_pq;
            }
            if (g_max < grad_tol) converged = 1;
        }
    }
    free(pair_p); free(pair_q); free(g_vec); free(h_vec); free(d_vec); free(s_prev); free(g_prev); free(y_vec); free(g_raw);
    aim_gas_qn_free(qn);
    if (rc == AIM_OK) {
        rc = aim_gas_build_fock_gen(nao, m, n_inact, n_act, C_mo, F_in, F_ac,
                                    gamma1, gamma2, J_ap, F_tot, F_gen);
    }

    aim_gas_sym_final_check(gs, S, m, C_mo);
    if (blk) aim_gas_blk_scan(blk, h_eff, eri_act);

    /* Assemble natural orbitals in [0..n_inact+n_act-1] for the exported aim_wfn */
    aim_wfn *res = NULL;
    if (rc == AIM_OK) {
        int32_t n_occ_no = n_inact + n_act;
        double *no_occ = (double *)calloc((size_t)n_occ_no, sizeof(double));
        double *no_C = (double *)calloc((size_t)n_occ_no * (size_t)nao, sizeof(double));
        double *ev1 = (double *)calloc(na, sizeof(double));
        double *U1 = (double *)calloc(na * na, sizeof(double));
        if (!no_occ || !no_C || !ev1 || !U1) rc = AIM_ERR_NOMEM;
        if (rc == AIM_OK) {
            for (int32_t i = 0; i < n_inact; ++i) {
                no_occ[i] = 2.0;
                memcpy(no_C + (size_t)i * (size_t)nao, C_mo + (size_t)i * (size_t)nao, (size_t)nao * sizeof(double));
            }
            rc = aim_dsyev(n_act, gamma1, ev1, U1);
            if (rc == AIM_OK) {
                for (int32_t k = 0; k < n_act; ++k) {
                    int32_t src_col = n_act - 1 - k; /* descending natural occupation order */
                    double occ_k = ev1[src_col];
                    no_occ[n_inact + k] = (occ_k > 0.0) ? occ_k : 0.0;
                    double *dst = no_C + (size_t)(n_inact + k) * (size_t)nao;
                    for (int32_t u = 0; u < n_act; ++u) {
                        double c_uk = U1[(size_t)u * na + (size_t)src_col];
                        const double *cu = C_mo + (size_t)(n_inact + u) * (size_t)nao;
                        for (int32_t mu = 0; mu < nao; ++mu) dst[mu] += c_uk * cu[mu];
                    }
                }
            }
        }
        if (rc == AIM_OK) rc = aim_gas_build_shell_or_prim_copy(rw, n_occ_no, no_occ, no_C, &res);
        if (rc == AIM_OK && res) {
            if (n_elec == 1) {
                rc = aim_wfn_set_1e_exact_cumulant(res);
            } else {
                rc = aim_wfn_set_active_2rdm(res, n_inact, NULL, n_act, NULL, C_mo, gamma1, gamma2);
            }
            if (rc == AIM_OK && two_spin_S > 0) {
                double *dm_s = (double *)calloc(nn, sizeof(double));
                double *tmp_s = (double *)malloc(na * (size_t)nao * sizeof(double));
                if (!dm_s || !tmp_s) rc = AIM_ERR_NOMEM;
                else {
                    const double *C_ac = C_mo + (size_t)n_inact * (size_t)nao;
                    rc = aim_dgemm(0, 0, n_act, nao, n_act, 1.0, gspin, C_ac, 0.0, tmp_s);
                    if (rc == AIM_OK) rc = aim_dgemm(1, 0, nao, nao, n_act, 1.0, C_ac, tmp_s, 0.0, dm_s);
                    if (rc == AIM_OK) rc = aim_wfn_set_spin_1rdm(res, two_spin_S, s2_val, dm_s);
                }
                free(dm_s); free(tmp_s);
            }
            if (rc == AIM_OK) {
                aim_gasscf_state *st = (aim_gasscf_state *)calloc(1, sizeof(*st));
                if (!st) rc = AIM_ERR_NOMEM;
                else {
                    st->nao = nao;
                    st->n_mo = m;
                    st->n_inact = n_inact;
                    st->n_act = n_act;
                    st->n_gas = n_gas;
                    st->n_det = n_det;
                    st->two_spin_S = two_spin_S;
                    memcpy(st->gas_norb, gas_norb, sizeof(st->gas_norb));
                    memcpy(st->cum_min, cum_min, sizeof(st->cum_min));
                    memcpy(st->cum_max, cum_max, sizeof(st->cum_max));
                    st->s2_val = s2_val;
                    st->e_inact_plus_vnn = e_in_vnn;
                    st->e_act_0 = e_act;
                    st->C_mo = C_mo; C_mo = NULL;
                    st->F_inact_ao = F_in; F_in = NULL;
                    st->F_act_ao = F_ac; F_ac = NULL;
                    st->F_gen_mo = F_gen; F_gen = NULL;
                    st->h_eff_act = h_eff; h_eff = NULL;
                    st->eri_act = eri_act; eri_act = NULL;
                    st->det_a = det_a; det_a = NULL;
                    st->det_b = det_b; det_b = NULL;
                    st->ci_c0 = c0; c0 = NULL;
                    st->gamma1_act = gamma1; gamma1 = NULL;
                    st->gamma_spin_act = gspin; gspin = NULL;
                    st->gamma2_act = gamma2; gamma2 = NULL;
                    if (gs) {
                        st->sym = *aim_gas_sym_report_get(gs);
                        aim_gas_blk_fill_report(blk, n_det, seed_wfn->wfx_identity.symmetry, &st->sym);
                        st->sym.rot_restricted = rot_iters;
                        st->sym.rot_pairs = rot_pairs;
                        st->sym.rot_forbidden_max = rot_forb_max;
                        st->sym.rot_dropped = rot_dropped;
                        st->sym.rot_full_ops = proj_ops;
                        st->sym.rot_full_iters = proj_iters;
                        st->sym.rot_full_skipped = proj_skipped;
                        st->sym.rot_full_defect = proj_defect;
                    }
                    /* a symmetry-adapted GASSCF is a constrained optimization, and the result says to what */
                    aim_gas_sym_constraint_text(&st->sym, macro_it);
                    snprintf(res->gasscf_constraint, sizeof(res->gasscf_constraint), "%s", st->sym.constraint);
                    res->gasscf_state = st;
                }
            }
            if (rc != AIM_OK) { aim_wfn_destroy(res); res = NULL; }
        }
        free(no_occ); free(no_C); free(ev1); free(U1);
    }

    char not_converged[sizeof(report_out->detail)];
    not_converged[0] = '\0';
    if (res && !converged) {
        snprintf(not_converged, sizeof(not_converged),
                 "GASSCF did not converge: %d macro-iterations ended at an orbital gradient of %.3e, above the tolerance %.1e (E = %.10f Ha)",
                 (int)macro_it, g_max, grad_tol, e_tot);
        aim_error_detail_set("%s", not_converged);
    }
    if (res && report_out) {
        report_out->status = converged ? AIM_OK : AIM_ERR_CONVERGE;
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", not_converged);
        report_out->converged = converged ? 1 : 0;
        report_out->iterations = macro_it;
        report_out->nao = nao;
        report_out->n_mo = m;
        report_out->n_inactive = n_inact;
        report_out->n_active_orb = n_act;
        report_out->n_active_elec = n_act_e;
        report_out->n_gas = n_gas;
        report_out->n_det = n_det;
        report_out->two_spin_S = two_spin_S;
        report_out->seed_energy_ha = e_seed;
        report_out->total_energy_ha = e_tot;
        report_out->correlation_energy_ha = e_tot - e_seed;
        report_out->s2_expectation = s2_val;
        report_out->spin_contamination = fabs(s2_val - s2_target);
        report_out->orbital_grad_max = g_max;
        if (res->gasscf_state) {
            const aim_gasscf_sym_report *q = &res->gasscf_state->sym;
            report_out->sym_constrained = q->constrained;
            snprintf(report_out->sym_group, sizeof(report_out->sym_group), "%s", q->label[0] ? q->label : "C1");
            snprintf(report_out->sym_subgroup, sizeof(report_out->sym_subgroup), "%s", q->blocks ? q->abelian : "");
            report_out->sym_ops_projected = (q->rot_full_iters > 0) ? q->rot_full_ops : 0;
            report_out->sym_ci_dim = q->ci_blocked ? q->n_det_ci : n_det;
            snprintf(report_out->sym_constraint, sizeof(report_out->sym_constraint), "%s", q->constraint);
        }
    }
    /* an unconverged state is not handed back as if it were a solution */
    const int refuse = res && !converged && !(spec_opt && spec_opt->accept_unconverged);
    if (refuse) { aim_wfn_destroy(res); res = NULL; }
    if (!res && rc != AIM_OK && report_out && report_out->status == AIM_OK) report_out->status = rc;

    free(orb_space); free(C_mo); free(C_try); free(F_in); free(F_ac); free(h_eff); free(eri_act);
    free(J_ap); free(c0); free(c0_try); free(gamma1); free(gspin); free(gamma2);
    free(F_tot); free(F_gen); free(K_step);
    aim_gas_ci_topo_free(&tp); free(det_a); free(det_b);
    aim_gas_blk_free(blk);
    free(lab_all);
    free(S); free(h_ao);
    aim_ints_destroy(ints); aim_gas_sym_destroy(gs);
    aim_wfn_destroy(owned_seed);
    return res;
}

static int32_t aim_gasscf_seed_reference_energy(
    aim_ctx *ctx, const aim_wfn *seed, int32_t two_spin_S, double *energy_out)
{
    if (!ctx || !seed || !energy_out || seed->n_atoms < 1 || seed->nao < 1 ||
        !seed->atomic_Z || !seed->atom_xyz || !seed->no_C || !seed->no_occ || two_spin_S < 0)
        return AIM_ERR_ARG;
    const int32_t nao = seed->nao;
    if (!isfinite(seed->nelec) || seed->nelec < 1.0 || seed->nelec > 2.0 * (double)nao)
        return AIM_ERR_UNSUPPORTED;
    const int32_t n_electrons = (int32_t)llround(seed->nelec);
    if (fabs(seed->nelec - (double)n_electrons) > 1e-3 ||
        n_electrons < 1 || two_spin_S > n_electrons ||
        ((n_electrons - two_spin_S) & 1) != 0) return AIM_ERR_UNSUPPORTED;
    if ((size_t)nao > SIZE_MAX / (size_t)nao / sizeof(double)) return AIM_ERR_RANGE;
    const int32_t n_closed = (n_electrons - two_spin_S) / 2;
    const int32_t n_occupied = n_closed + two_spin_S;
    const size_t nn = (size_t)nao * (size_t)nao;
    if (nn > SIZE_MAX / (2u * sizeof(double))) return AIM_ERR_RANGE;
    if (!aim_all_finite(seed->atomic_Z, (size_t)seed->n_atoms) ||
        !aim_coords_ok(seed->atom_xyz, 3u * (size_t)seed->n_atoms)) return AIM_ERR_UNSUPPORTED;
    if (seed->nuclear_zeta) for (int32_t a = 0; a < seed->n_atoms; ++a)
        if (!isfinite(seed->nuclear_zeta[a]) || seed->nuclear_zeta[a] > 0.0) return AIM_ERR_UNSUPPORTED;
    double *S = (double *)calloc(nn, sizeof(double));
    double *T = (double *)calloc(nn, sizeof(double));
    double *V = (double *)calloc(nn, sizeof(double));
    double *h = (double *)calloc(nn, sizeof(double));
    double *S_eigenvalues = (double *)malloc((size_t)nao * sizeof(double));
    double *S_eigenvectors = (double *)malloc(nn * sizeof(double));
    if (!S || !T || !V || !h || !S_eigenvalues || !S_eigenvectors) {
        free(S); free(T); free(V); free(h); free(S_eigenvalues); free(S_eigenvectors);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = aim_md_int1e(seed, S, T, V);
    if (rc == AIM_OK) rc = aim_dsyev(nao, S, S_eigenvalues, S_eigenvectors);
    for (size_t i = 0u; i < nn && rc == AIM_OK; ++i) h[i] = T[i] + V[i];
    const double s_max = rc == AIM_OK && S_eigenvalues[nao - 1] > 0.0 ? S_eigenvalues[nao - 1] : 1.0;
    int32_t n_orbitals = 0;
    if (rc == AIM_OK) for (int32_t i = 0; i < nao; ++i)
        if (S_eigenvalues[i] > 1e-9 * s_max) ++n_orbitals;
    if (rc == AIM_OK && (n_orbitals < n_occupied || n_orbitals < 1)) rc = AIM_ERR_PRECISION;

    double *C = rc == AIM_OK ? (double *)calloc((size_t)n_orbitals * (size_t)nao, sizeof(double)) : NULL;
    double *D_alpha = rc == AIM_OK ? (double *)calloc(nn, sizeof(double)) : NULL;
    double *D_beta = rc == AIM_OK ? (double *)calloc(nn, sizeof(double)) : NULL;
    double *D_pair = rc == AIM_OK ? (double *)calloc(2u * nn, sizeof(double)) : NULL;
    double *J = rc == AIM_OK ? (double *)calloc(2u * nn, sizeof(double)) : NULL;
    double *K = rc == AIM_OK ? (double *)calloc(2u * nn, sizeof(double)) : NULL;
    if (rc == AIM_OK && (!C || !D_alpha || !D_beta || !D_pair || !J || !K)) rc = AIM_ERR_NOMEM;
    if (rc == AIM_OK) rc = aim_gas_build_seed_orthonormal_space(
        seed, n_orbitals, S, S_eigenvalues, S_eigenvectors, C);
    if (rc == AIM_OK && n_occupied > 0)
        rc = aim_dgemm(1, 0, nao, nao, n_occupied, 1.0, C, C, 0.0, D_alpha);
    if (rc == AIM_OK && n_closed > 0)
        rc = aim_dgemm(1, 0, nao, nao, n_closed, 1.0, C, C, 0.0, D_beta);
    if (rc == AIM_OK) {
        memcpy(D_pair, D_alpha, nn * sizeof(double));
        memcpy(D_pair + nn, D_beta, nn * sizeof(double));
        if (n_electrons >= 2) {
            aim_ints *ints = aim_ints_create(seed);
            if (!ints) rc = AIM_ERR_NOMEM;
            else {
                aim_gas_sym *sym = aim_gas_sym_create(ctx, seed, ints, S, h);
                rc = aim_gas_sym_jk(sym, ctx, ints, AIM_GAS_PASS_FOCK, 2, D_pair, J, K);
                aim_gas_sym_destroy(sym);
                aim_ints_destroy(ints);
            }
        }
    }
    double v_nn = 0.0;
    if (rc == AIM_OK) {
        for (int32_t a = 0; a < seed->n_atoms; ++a) for (int32_t b = a + 1; b < seed->n_atoms; ++b) {
            const double dx = seed->atom_xyz[3 * a] - seed->atom_xyz[3 * b];
            const double dy = seed->atom_xyz[3 * a + 1] - seed->atom_xyz[3 * b + 1];
            const double dz = seed->atom_xyz[3 * a + 2] - seed->atom_xyz[3 * b + 2];
            const double distance = sqrt(dx * dx + dy * dy + dz * dz);
            if (!(distance > 0.0) || !isfinite(distance)) { rc = AIM_ERR_RANGE; break; }
            v_nn += seed->atomic_Z[a] * seed->atomic_Z[b] / distance;
        }
    }
    double energy = v_nn;
    if (rc == AIM_OK) for (size_t i = 0u; i < nn; ++i) {
        const double f_alpha = h[i] + J[i] + J[nn + i] - K[i];
        const double f_beta = h[i] + J[i] + J[nn + i] - K[nn + i];
        energy += 0.5 * (D_alpha[i] * (h[i] + f_alpha) + D_beta[i] * (h[i] + f_beta));
    }
    if (rc == AIM_OK) {
        if (!isfinite(energy)) rc = AIM_ERR_PRECISION;
        else *energy_out = energy;
    }
    free(S); free(T); free(V); free(h); free(S_eigenvalues); free(S_eigenvectors);
    free(C); free(D_alpha); free(D_beta); free(D_pair); free(J); free(K);
    return rc;
}

static void aim_gasscf_not_run(aim_gasscf_solve_report *report_out, int32_t status, const char *what)
{
    aim_error_detail_set("%s", what);
    if (!report_out) return;
    report_out->status = status;
    snprintf(report_out->detail, sizeof(report_out->detail), "%s", what);
}

static void aim_gasscf_report_from_joint(
    const aim_gasscf_ensemble_report *joint, const aim_wfn *wfn,
    int32_t two_spin_S, double seed_energy, aim_gasscf_solve_report *report_out)
{
    if (!report_out) return;
    memset(report_out, 0, sizeof(*report_out));
    if (!joint) {
        report_out->status = AIM_ERR_ARG;
        return;
    }
    report_out->status = joint->status;
    report_out->converged = joint->converged;
    report_out->iterations = joint->iterations;
    report_out->n_inactive = joint->n_inactive;
    report_out->n_active_orb = joint->n_active_orbitals;
    report_out->n_active_elec = joint->n_active_electrons;
    report_out->seed_energy_ha = seed_energy;
    if (joint->has_aggregate_energy) {
        report_out->total_energy_ha = joint->aggregate_energy_hartree;
        report_out->correlation_energy_ha = joint->aggregate_energy_hartree - seed_energy;
    }
    if (joint->has_orbital_grad_max) report_out->orbital_grad_max = joint->orbital_grad_max;
    if (joint->detail[0]) snprintf(report_out->detail, sizeof(report_out->detail), "%s", joint->detail);
    const aim_gasscf_state *state = wfn ? wfn->gasscf_state : NULL;
    if (!state) return;
    report_out->nao = state->nao;
    report_out->n_mo = state->n_mo;
    report_out->n_inactive = state->n_inact;
    report_out->n_active_orb = state->n_act;
    report_out->n_gas = state->n_gas;
    report_out->n_det = state->n_det;
    report_out->two_spin_S = state->two_spin_S;
    report_out->total_energy_ha = state->e_inact_plus_vnn + state->e_act_0;
    report_out->correlation_energy_ha = report_out->total_energy_ha - seed_energy;
    report_out->s2_expectation = state->s2_val;
    const double spin = 0.5 * (double)two_spin_S;
    report_out->spin_contamination = fabs(state->s2_val - spin * (spin + 1.0));
    report_out->sym_constrained = state->sym.constrained;
    snprintf(report_out->sym_group, sizeof(report_out->sym_group), "%s",
        state->sym.label[0] ? state->sym.label : "C1");
    if (state->sym.blocks)
        snprintf(report_out->sym_subgroup, sizeof(report_out->sym_subgroup), "%s", state->sym.abelian);
    report_out->sym_ops_projected = state->sym.rot_full_iters > 0 ? state->sym.rot_full_ops : 0;
    report_out->sym_ci_dim = state->sym.ci_blocked ? state->sym.n_det_ci : state->n_det;
    snprintf(report_out->sym_constraint, sizeof(report_out->sym_constraint), "%s", state->sym.constraint);
}

static aim_gasscf_ensemble_result *aim_gas_run_ensemble_internal(
    aim_ctx *ctx, const aim_wfn *seed_wfn, const aim_gasscf_ensemble_spec *spec,
    int allow_unconverged, aim_wfn **unconverged_wfn_out,
    aim_gasscf_electric_state *electric_states, aim_gasscf_electric_report *electric,
    aim_gasscf_ensemble_report *report_out);

aim_wfn *aim_wfn_run_gasscf(
    aim_ctx *ctx,
    const aim_wfn *seed_wfn,
    const aim_gasscf_spec *spec_opt,
    aim_gasscf_solve_report *report_out)
{
    aim_error_detail_clear();
    if (report_out) memset(report_out, 0, sizeof(*report_out));
    if (!ctx || !seed_wfn) {
        aim_gasscf_not_run(report_out, AIM_ERR_ARG,
            "GASSCF requires a context and seed wavefunction");
        return NULL;
    }
    if (spec_opt && (spec_opt->multiplicity < 0 || spec_opt->n_gas < 0 ||
                     spec_opt->n_gas > AIM_GASSCF_MAX_SPACES)) {
        aim_gasscf_not_run(report_out, AIM_ERR_ARG,
            "GASSCF multiplicity or GAS count is outside the supported range");
        return NULL;
    }
    aim_wfn *owned_seed = NULL;
    const aim_wfn *rw = NULL;
    int32_t rc = aim_rsp_recontract_wfx_basis_ext(seed_wfn, 1, &owned_seed, &rw);
    if (rc != AIM_OK) {
        aim_gasscf_not_run(report_out, rc,
            "GASSCF could not reconstruct the exact scalar seed basis");
        aim_wfn_destroy(owned_seed);
        return NULL;
    }
    if (!rw || rw->n_atoms <= 0 || rw->nao <= 0 || !rw->atomic_Z || !rw->atom_xyz ||
        !rw->no_C || !rw->no_occ || rw->wfx_is_spinor || rw->mo_C_im || rw->n_edf) {
        aim_gasscf_not_run(report_out, AIM_ERR_UNSUPPORTED,
            "GASSCF requires a real scalar seed with a complete orbital frame");
        aim_wfn_destroy(owned_seed);
        return NULL;
    }
    if (!isfinite(rw->nelec) || rw->nelec < 1.0 || rw->nelec > 2.0 * (double)rw->nao ||
        (size_t)rw->nao > (size_t)AIM_MAX_SQUARE) {
        aim_gasscf_not_run(report_out, AIM_ERR_UNSUPPORTED,
            "GASSCF requires an integer electron count in the supported scalar basis");
        aim_wfn_destroy(owned_seed);
        return NULL;
    }
    const int32_t n_electrons = (int32_t)llround(rw->nelec);
    if (fabs(rw->nelec - (double)n_electrons) > 1e-3) {
        aim_gasscf_not_run(report_out, AIM_ERR_UNSUPPORTED,
            "GASSCF requires an integer electron count in the supported scalar basis");
        aim_wfn_destroy(owned_seed);
        return NULL;
    }
    int32_t multiplicity = spec_opt && spec_opt->multiplicity >= 1 ? spec_opt->multiplicity : 0;
    if (multiplicity == 0) {
        const aim_gasscf_state *seed_state = seed_wfn->gasscf_state ? seed_wfn->gasscf_state : rw->gasscf_state;
        if (seed_state && seed_state->two_spin_S >= 0) multiplicity = seed_state->two_spin_S + 1;
        else if (rw->has_spin_1rdm) multiplicity = rw->spin_two_S + 1;
        else {
            int32_t n_somo = 0;
            for (int32_t i = 0; i < rw->n_no; ++i)
                if (fabs(rw->no_occ[i] - 1.0) <= 0.35) ++n_somo;
            if (n_somo > 0 && ((n_electrons - n_somo) & 1) == 0) multiplicity = n_somo + 1;
            else multiplicity = (n_electrons & 1) ? 2 : 1;
        }
    }
    const int32_t two_spin_S = multiplicity - 1;
    if (two_spin_S < 0 || two_spin_S > n_electrons || ((n_electrons - two_spin_S) & 1) != 0) {
        aim_gasscf_not_run(report_out, AIM_ERR_UNSUPPORTED,
            "GASSCF multiplicity is inconsistent with the integer electron count");
        aim_wfn_destroy(owned_seed);
        return NULL;
    }
    double seed_energy = 0.0;
    rc = aim_gasscf_seed_reference_energy(ctx, rw, two_spin_S, &seed_energy);
    if (rc != AIM_OK) {
        char detail[200];
        snprintf(detail, sizeof(detail), "GASSCF could not recompute the matched seed reference energy (status %d)", (int)rc);
        aim_gasscf_not_run(report_out, rc, detail);
        aim_wfn_destroy(owned_seed);
        return NULL;
    }

    aim_gasscf_spec common;
    memset(&common, 0, sizeof(common));
    if (spec_opt) common = *spec_opt;
    common.multiplicity = 0;
    common.accept_unconverged = 0;
    aim_gasscf_state_request request;
    memset(&request, 0, sizeof(request));
    request.has_multiplicity = 1;
    request.multiplicity = multiplicity;
    request.irrep_component = -1;
    request.ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL;
    request.ordinal = 0;
    request.ordinal_index_base = 0;
    request.raw_weight = 1.0;
    request.selected = 1;
    aim_gasscf_ensemble_options options;
    options.require_symmetry_restored = 0;
    aim_gasscf_ensemble_spec *joint_spec = NULL;
    rc = aim_gasscf_ensemble_spec_create(&common, 1u, &request, &options, &joint_spec);
    if (rc != AIM_OK || !joint_spec) {
        aim_gasscf_not_run(report_out, rc != AIM_OK ? rc : AIM_ERR_PRECISION,
            "GASSCF could not form its exact-spin singleton joint request");
        aim_gasscf_ensemble_spec_destroy(joint_spec);
        aim_wfn_destroy(owned_seed);
        return NULL;
    }
    aim_gasscf_ensemble_report joint_report;
    memset(&joint_report, 0, sizeof(joint_report));
    aim_wfn *unconverged_wfn = NULL;
    aim_gasscf_ensemble_result *joint_result = aim_gas_run_ensemble_internal(
        ctx, rw, joint_spec, spec_opt && spec_opt->accept_unconverged ? 1 : 0,
        spec_opt && spec_opt->accept_unconverged ? &unconverged_wfn : NULL,
        NULL, NULL, &joint_report);
    aim_gasscf_ensemble_spec_destroy(joint_spec);
    aim_wfn *res = NULL;
    if (joint_result) {
        res = aim_gasscf_ensemble_result_take_state_wfn(joint_result, 0u);
        if (!res) {
            joint_report.status = AIM_ERR_PRECISION;
            joint_report.converged = 0;
            snprintf(joint_report.detail, sizeof(joint_report.detail),
                "joint GASSCF result did not own its requested state wavefunction");
        }
    } else if (unconverged_wfn) {
        res = unconverged_wfn;
        unconverged_wfn = NULL;
    }
    aim_gasscf_ensemble_result_destroy(joint_result);
    aim_wfn_destroy(unconverged_wfn);
    aim_gasscf_report_from_joint(&joint_report, res, two_spin_S, seed_energy, report_out);
    if (!res && joint_report.status == AIM_OK) {
        aim_gasscf_not_run(report_out, AIM_ERR_UNSUPPORTED,
            "GASSCF joint solver did not return its requested state");
    } else if (joint_report.detail[0]) {
        aim_error_detail_set("%s", joint_report.detail);
    }
    aim_wfn_destroy(owned_seed);
    return res;
}

aim_wfn *aim_wfn_gasscf_from_geometry(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    const aim_gasscf_spec *spec_opt,
    aim_gasscf_solve_report *report_out)
{
    aim_error_detail_clear();
    if (report_out) memset(report_out, 0, sizeof(*report_out));
    double e_seed = 0.0;
    aim_wfn *seed = aim_wfn_from_geometry(ctx, n_atoms, nuclear_charges, atom_xyz, net_charge, multiplicity, &e_seed);
    if (!seed) {
        char why[sizeof(report_out->detail)];
        const char *detail = aim_last_error_detail();
        if (!detail[0]) detail = "GASSCF did not run: the Hartree-Fock seed of the geometry did not converge";
        size_t why_len = strlen(detail);
        if (why_len >= sizeof(why)) why_len = sizeof(why) - 1u;
        memcpy(why, detail, why_len);
        why[why_len] = '\0';
        aim_gasscf_not_run(report_out, AIM_ERR_CONVERGE, why);
        return NULL;
    }
    aim_gasscf_spec loc_spec;
    if (spec_opt) {
        loc_spec = *spec_opt;
        if (loc_spec.multiplicity <= 0 && multiplicity >= 1) loc_spec.multiplicity = multiplicity;
    } else {
        memset(&loc_spec, 0, sizeof(loc_spec));
        loc_spec.multiplicity = multiplicity;
    }
    aim_wfn *res = aim_wfn_run_gasscf(ctx, seed, &loc_spec, report_out);
    if (res && report_out) {
        report_out->seed_energy_ha = e_seed;
        report_out->correlation_energy_ha = report_out->total_energy_ha - e_seed;
    }
    aim_wfn_destroy(seed);
    return res;
}

typedef struct aim_gas_ensemble_ci_sector {
    int32_t two_spin_S;
    int32_t irrep;
    int32_t irrep_component;
    int32_t n_alpha;
    int32_t n_beta;
    int32_t n_roots;
    int32_t n_det;
    uint32_t *det_a;
    uint32_t *det_b;
    aim_gas_ci_topo topo;
    const double *h_eff;
    const double *eri;
    double *diagonal;
    aim_gas_spin_projector *spin_projector;
    aim_sym_rep_ci_projector_plan *spatial_projector;
    aim_axial_ci *axial_projector;
    double *energies;
    double *vectors;
    double *residuals;
    int32_t *ordinals;
    int32_t *labels;
    double *overlaps;
    double *global_weights;
    double *block_weights;
    double block_weight;
    aim_gasscf_projected_basis *ci_basis;
    int32_t ci_rank;
    size_t ci_offset;
    size_t root_offset;
    size_t tangent_offset;
    size_t reduced_tangent_offset;
    aim_gas_ci_multiroot_report solve_report;
    const char *setup_failure_stage;
} aim_gas_ensemble_ci_sector;

/* One finite-group root representation for all positive-weight roots with an
 * identical spin/GAS determinant basis. Root columns from separate explicit
 * component sectors are combined here so the weighted non-Abelian partner
 * bundle is represented by its actual matrix action. */
typedef struct aim_gas_ensemble_ci_component_intersection {
    int32_t irrep;
    int32_t dimension;
    int32_t n_coordinate;
    int32_t *coordinate_root;
    int32_t *coordinate_component;
    double *small_projector;
    double *group_coefficients; /* [root_out][root_in][parent operation] */
    aim_sym_rep_ci_projector_plan *parent_irrep_projector;
} aim_gas_ensemble_ci_component_intersection;

typedef struct aim_gas_ensemble_ci_symmetry_block {
    int32_t n_det;
    int32_t n_columns;
    int32_t n_ops;
    int32_t *sector_index;
    int32_t *root_index;
    double *weights;
    aim_sym_det_action_plan **action;
    double *R_all;
    aim_gas_ensemble_ci_component_intersection *component_intersections;
    int32_t n_component_intersections;
    int32_t component_intersection_ready;
    /* The Stiefel constraint normals of this block's projections, kept per set of roots (aim_gasscf_stiefel_cache): of the positive
     * roots alone, and of the positive and zero-weight roots together. The projectors of a block are fixed for the solve (the
     * root representation and the component intersections are set once), so an entry depends on the roots alone. */
    aim_gasscf_stiefel_cache *positive_cache;
    aim_gasscf_stiefel_cache *zero_cache;
} aim_gas_ensemble_ci_symmetry_block;

static int32_t aim_gas_ensemble_ci_h_apply(
    void *context, int32_t n_det, int32_t n_vec, const double *in_root_major, double *out_root_major)
{
    aim_gas_ensemble_ci_sector *sector = (aim_gas_ensemble_ci_sector *)context;
    if (!sector || n_det != sector->n_det || n_vec < 1 || !in_root_major || !out_root_major) return AIM_ERR_ARG;
    if ((size_t)n_vec > SIZE_MAX / (size_t)n_det / sizeof(double)) return AIM_ERR_RANGE;
    aim_gas_ci_matvec(&sector->topo, sector->det_a, sector->det_b, sector->diagonal,
                      sector->h_eff, sector->eri, 0.0, n_vec, in_root_major, out_root_major);
    return AIM_OK;
}

static int32_t aim_gas_ensemble_ci_spin_project(
    void *context, int32_t n_det, int32_t n_vec, const double *in_root_major, double *out_root_major)
{
    aim_gas_ensemble_ci_sector *sector = (aim_gas_ensemble_ci_sector *)context;
    if (!sector || n_det != sector->n_det || n_vec < 1 || !in_root_major || !out_root_major) return AIM_ERR_ARG;
    if ((size_t)n_vec > SIZE_MAX / (size_t)n_det / sizeof(double)) return AIM_ERR_RANGE;
    if (sector->spin_projector)
        return aim_gas_spin_projector_apply(sector->spin_projector, n_det, n_vec, in_root_major, out_root_major);
    if (in_root_major != out_root_major) memcpy(out_root_major, in_root_major, (size_t)n_det * (size_t)n_vec * sizeof(double));
    return AIM_OK;
}

static int32_t aim_gas_ensemble_ci_sector_project(
    void *context, int32_t n_det, int32_t n_vec, const double *in_root_major, double *out_root_major)
{
    aim_gas_ensemble_ci_sector *sector = (aim_gas_ensemble_ci_sector *)context;
    if (!sector || n_det != sector->n_det || n_vec < 1 || !in_root_major || !out_root_major) return AIM_ERR_ARG;
    if ((size_t)n_vec > SIZE_MAX / (size_t)n_det / sizeof(double)) return AIM_ERR_RANGE;
    if (sector->spatial_projector)
        return aim_sym_rep_ci_projector_plan_apply(sector->spatial_projector, n_vec, in_root_major, out_root_major);
    if (sector->axial_projector)
        return aim_axial_ci_apply(sector->axial_projector, n_det, n_vec, in_root_major, out_root_major);
    if (in_root_major != out_root_major) memcpy(out_root_major, in_root_major, (size_t)n_det * (size_t)n_vec * sizeof(double));
    return AIM_OK;
}

static void aim_gas_ensemble_ci_sector_free(aim_gas_ensemble_ci_sector *sector)
{
    if (!sector) return;
    free(sector->det_a); free(sector->det_b);
    aim_gas_ci_topo_free(&sector->topo);
    free(sector->diagonal);
    aim_gas_spin_projector_destroy(sector->spin_projector);
    aim_sym_rep_ci_projector_plan_destroy(sector->spatial_projector);
    aim_axial_ci_destroy(sector->axial_projector);
    free(sector->energies); free(sector->vectors); free(sector->residuals);
    free(sector->ordinals); free(sector->labels); free(sector->overlaps);
    free(sector->global_weights); free(sector->block_weights);
    aim_gasscf_projected_basis_destroy(sector->ci_basis);
    memset(sector, 0, sizeof(*sector));
}

static int32_t aim_gas_ensemble_weighted_rdms(
    int32_t n_active,
    int32_t n_sector,
    aim_gas_ensemble_ci_sector *sectors,
    const double *const *root_vectors,
    double *gamma1_out,
    double *gamma_spin_out,
    double *gamma2_out)
{
    if (n_active < 1 || n_sector < 1 || !sectors || !root_vectors || !gamma1_out ||
        !gamma_spin_out || !gamma2_out) return AIM_ERR_ARG;
    const size_t na = (size_t)n_active;
    const size_t n2 = na * na, n4 = n2 * n2;
    memset(gamma1_out, 0, n2 * sizeof(double));
    memset(gamma_spin_out, 0, n2 * sizeof(double));
    memset(gamma2_out, 0, n4 * sizeof(double));
    double *g1 = (double *)calloc(n2, sizeof(double));
    double *gs = (double *)calloc(n2, sizeof(double));
    double *g2 = (double *)calloc(n4, sizeof(double));
    if (!g1 || !gs || !g2) { free(g1); free(gs); free(g2); return AIM_ERR_NOMEM; }
    int32_t rc = AIM_OK;
    for (int32_t b = 0; b < n_sector && rc == AIM_OK; ++b) {
        aim_gas_ensemble_ci_sector *sector = &sectors[b];
        const double *roots = root_vectors[b];
        if (!roots || !sector->global_weights || sector->n_det < 1 || sector->n_roots < 1) {
            rc = AIM_ERR_ARG;
            break;
        }
        for (int32_t r = 0; r < sector->n_roots && rc == AIM_OK; ++r) {
            const double *c = roots + (size_t)r * (size_t)sector->n_det;
            const double weight = sector->global_weights[r];
            if (!isfinite(weight) || weight < 0.0) { rc = AIM_ERR_RANGE; break; }
            if (weight == 0.0) continue;
            memset(g1, 0, n2 * sizeof(double));
            memset(gs, 0, n2 * sizeof(double));
            memset(g2, 0, n4 * sizeof(double));
            aim_gas_ci_build_rdms(&sector->topo, sector->det_a, sector->det_b,
                                  c, NULL, g1, gs, g2);
            for (size_t i = 0u; i < n2; ++i) {
                gamma1_out[i] += weight * g1[i];
                gamma_spin_out[i] += weight * gs[i];
            }
            for (size_t i = 0u; i < n4; ++i) gamma2_out[i] += weight * g2[i];
        }
    }
    free(g1); free(gs); free(g2);
    return rc;
}

typedef struct aim_gas_ensemble_shared {
    int32_t nao;
    int32_t n_mo;
    int32_t n_electrons;
    int32_t n_inactive;
    int32_t n_active;
    int32_t n_active_electrons;
    int32_t n_gas;
    int32_t gas_norb[AIM_GASSCF_MAX_SPACES];
    int32_t cum_min[AIM_GASSCF_MAX_SPACES];
    int32_t cum_max[AIM_GASSCF_MAX_SPACES];
    int32_t *orb_space;
    int32_t *orb_space_active;
    double v_nn;
    double e_inactive_vnn;
    double *S_ao;
    double *h_ao;
    double *C_mo;
    double *F_inactive_ao;
    double *F_active_ao;
    double *h_eff_active;
    double *eri_active;
    double *J_active_pairs;
    double *gamma1_zero;
    const double *U_all_ops;
    int32_t n_ops;
    aim_gas_sym_stabilizer *stabilizer;
    aim_gas_sym_stabilizer_view stabilizer_view;
    aim_axial_orbitals *axial;
    int32_t exact_axial;
    char axial_group[16];
    char symmetry_group[16];
    char symmetry_parent_group[16];
    aim_ints *ints;
    aim_gas_sym *sym;
    const aim_sym_rep *rep;
    double active_h_covariance_frobenius_relative;
    double active_eri_covariance_frobenius_relative;
} aim_gas_ensemble_shared;

typedef struct aim_gas_ensemble_resolved_request {
    int32_t two_spin_S;
    int32_t irrep;
    int32_t irrep_component;
    int32_t axial_lambda;
    int32_t axial_parity;
    int32_t axial_reflection;
    int32_t irrep_dimension;
    int64_t ordinal;
    char symmetry_fingerprint[AIM_SYM_REP_FINGERPRINT_CAP];
    char irrep_token[AIM_SYM_REP_IDENTITY_CAP];
} aim_gas_ensemble_resolved_request;

typedef struct aim_gas_ensemble_sector_key {
    int32_t two_spin_S;
    int32_t irrep;
    int32_t irrep_component;
    int32_t axial_lambda;
    int32_t axial_parity;
    int32_t axial_reflection;
    int32_t n_roots;
} aim_gas_ensemble_sector_key;

static void aim_gas_ensemble_shared_free(aim_gas_ensemble_shared *shared)
{
    if (!shared) return;
    free(shared->orb_space); free(shared->orb_space_active);
    free(shared->S_ao); free(shared->h_ao); free(shared->C_mo);
    free(shared->F_inactive_ao); free(shared->F_active_ao); free(shared->h_eff_active);
    free(shared->eri_active); free(shared->J_active_pairs); free(shared->gamma1_zero);
    aim_gas_sym_stabilizer_destroy(shared->stabilizer);
    aim_axial_orbitals_destroy(shared->axial);
    aim_gas_sym_destroy(shared->sym);
    aim_ints_destroy(shared->ints);
    memset(shared, 0, sizeof(*shared));
}

/* Keep an integral plan for exact point-group certification even for a
 * one-electron Hamiltonian. The energy and derivative kernels accept NULL to
 * skip every two-electron contraction in that case. */
static const aim_ints *aim_gas_ensemble_hamiltonian_ints(
    const aim_gas_ensemble_shared *shared)
{
    return shared && shared->n_electrons >= 2 ? shared->ints : NULL;
}

/* Match the legacy automatic GAS policy when the complete retained basis is
 * larger than the determinant kernel's full-CI limit. The occupied orbitals
 * are semicanonicalized and the virtuals are ordered by exchange with the
 * valence density. Boundaries move across degenerate orbital sets together,
 * so symmetry adaptation below sees closed orbital spaces. */
static int32_t aim_gas_ensemble_auto_space(
    aim_ctx *ctx, aim_gas_ensemble_shared *shared, int32_t two_spin_S)
{
    if (!ctx || !shared || !shared->C_mo || !shared->ints || !shared->sym ||
        shared->n_mo < 1 || shared->n_electrons < 1 || two_spin_S < 0 ||
        two_spin_S > shared->n_electrons ||
        ((shared->n_electrons - two_spin_S) & 1) != 0) return AIM_ERR_ARG;

    const int32_t m = shared->n_mo;
    const int32_t nao = shared->nao;
    const int32_t n_elec = shared->n_electrons;
    if (m <= AIM_GASSCF_MAX_ACT_ORBITALS) {
        shared->n_gas = 1;
        shared->n_active = m;
        shared->n_active_electrons = n_elec;
        shared->n_inactive = 0;
        shared->gas_norb[0] = m;
        shared->cum_min[0] = n_elec;
        shared->cum_max[0] = n_elec;
        return AIM_OK;
    }

    const int32_t n_closed = (n_elec - two_spin_S) / 2;
    const int32_t n_somo = two_spin_S;
    const int32_t n_occ = n_closed + n_somo;
    if (n_occ > m) return AIM_ERR_UNSUPPORTED;
    if (n_elec == 1) {
        shared->n_gas = 1;
        shared->n_active = m < 4 ? m : 4;
        shared->n_active_electrons = 1;
        shared->n_inactive = 0;
        shared->gas_norb[0] = shared->n_active;
        shared->cum_min[0] = shared->cum_max[0] = 1;
        return AIM_OK;
    }

    const size_t nn = (size_t)nao * (size_t)nao;
    double *density = (double *)calloc(2u * nn, sizeof(double));
    double *J = (double *)calloc(2u * nn, sizeof(double));
    double *K = (double *)calloc(2u * nn, sizeof(double));
    double *F = (double *)calloc(nn, sizeof(double));
    if (!density || !J || !K || !F) {
        free(density); free(J); free(K); free(F);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = aim_dgemm(1, 0, nao, nao, n_occ, 1.0, shared->C_mo,
        shared->C_mo, 0.0, density);
    if (rc == AIM_OK && n_closed > 0)
        rc = aim_dgemm(1, 0, nao, nao, n_closed, 1.0, shared->C_mo,
            shared->C_mo, 0.0, density + nn);
    if (rc == AIM_OK)
        rc = aim_gas_sym_jk(shared->sym, ctx, shared->ints, AIM_GAS_PASS_FOCK,
            2, density, J, K);
    if (rc == AIM_OK) {
        for (size_t u = 0u; u < nn; ++u) {
            const double fa = shared->h_ao[u] + J[u] + J[nn + u] - K[u];
            const double fb = shared->h_ao[u] + J[u] + J[nn + u] - K[nn + u];
            F[u] = 0.5 * (fa + fb);
        }
    }

    int32_t n_core = 0;
    double closed_key[AIM_GASSCF_MAX_ACT_ORBITALS + 2] = {0.0};
    double virtual_key[AIM_GASSCF_MAX_ACT_ORBITALS + 2] = {0.0};
    int32_t n_closed_key = 0, n_virtual_key = 0;
    if (rc == AIM_OK && n_closed > 1) {
        double *tmp = (double *)malloc((size_t)n_closed * (size_t)nao * sizeof(double));
        double *fsub = (double *)malloc((size_t)n_closed * (size_t)n_closed * sizeof(double));
        double *eval = (double *)malloc((size_t)n_closed * sizeof(double));
        double *evec = (double *)malloc((size_t)n_closed * (size_t)n_closed * sizeof(double));
        double *cnew = (double *)malloc((size_t)n_closed * (size_t)nao * sizeof(double));
        if (!tmp || !fsub || !eval || !evec || !cnew) rc = AIM_ERR_NOMEM;
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_closed, nao, nao, 1.0,
            shared->C_mo, F, 0.0, tmp);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_closed, n_closed, nao, 1.0,
            tmp, shared->C_mo, 0.0, fsub);
        if (rc == AIM_OK) rc = aim_dsyev(n_closed, fsub, eval, evec);
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, n_closed, nao, n_closed, 1.0,
            evec, shared->C_mo, 0.0, cnew);
        if (rc == AIM_OK) {
            memcpy(shared->C_mo, cnew, (size_t)n_closed * (size_t)nao * sizeof(double));
            while (n_core < n_closed - 1 && eval[n_core] < AIM_GAS_CORE_ENERGY) ++n_core;
            for (int32_t t = 0; t < n_closed &&
                 t < AIM_GASSCF_MAX_ACT_ORBITALS + 2; ++t)
                closed_key[n_closed_key++] = eval[n_closed - 1 - t];
        }
        free(tmp); free(fsub); free(eval); free(evec); free(cnew);
    }

    const int32_t n_virtual = m - n_occ;
    if (rc == AIM_OK && n_virtual > 1) {
        double *Kval = (double *)calloc(nn, sizeof(double));
        double *Dval = (double *)malloc(nn * sizeof(double));
        double *tmp = (double *)malloc((size_t)n_virtual * (size_t)nao * sizeof(double));
        double *ksub = (double *)malloc((size_t)n_virtual * (size_t)n_virtual * sizeof(double));
        double *eval = (double *)malloc((size_t)n_virtual * sizeof(double));
        double *evec = (double *)malloc((size_t)n_virtual * (size_t)n_virtual * sizeof(double));
        double *cnew = (double *)malloc((size_t)n_virtual * (size_t)nao * sizeof(double));
        if (!Kval || !Dval || !tmp || !ksub || !eval || !evec || !cnew) rc = AIM_ERR_NOMEM;
        if (rc == AIM_OK) {
            memcpy(Dval, density, nn * sizeof(double));
            if (n_core > 0)
                rc = aim_dgemm(1, 0, nao, nao, n_core, -1.0, shared->C_mo,
                    shared->C_mo, 1.0, Dval);
        }
        if (rc == AIM_OK) rc = aim_gas_sym_jk(shared->sym, ctx, shared->ints,
            AIM_GAS_PASS_FOCK, 1, Dval, NULL, Kval);
        const double *Cvirt = shared->C_mo + (size_t)n_occ * (size_t)nao;
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_virtual, nao, nao, 1.0,
            Cvirt, Kval, 0.0, tmp);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_virtual, n_virtual, nao, 1.0,
            tmp, Cvirt, 0.0, ksub);
        if (rc == AIM_OK) {
            for (size_t u = 0u; u < (size_t)n_virtual * (size_t)n_virtual; ++u)
                ksub[u] = -ksub[u];
            rc = aim_dsyev(n_virtual, ksub, eval, evec);
        }
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, n_virtual, nao, n_virtual, 1.0,
            evec, Cvirt, 0.0, cnew);
        if (rc == AIM_OK) {
            memcpy(shared->C_mo + (size_t)n_occ * (size_t)nao, cnew,
                (size_t)n_virtual * (size_t)nao * sizeof(double));
            for (int32_t t = 0; t < n_virtual &&
                 t < AIM_GASSCF_MAX_ACT_ORBITALS + 2; ++t)
                virtual_key[n_virtual_key++] = -eval[t];
        }
        free(Kval); free(Dval); free(tmp); free(ksub); free(eval); free(evec); free(cnew);
    }
    free(density); free(J); free(K); free(F);
    if (rc != AIM_OK) return rc;

    if (n_somo > 0) {
        int32_t m1 = n_closed - n_core < 4 ? n_closed - n_core : 4;
        int32_t m2 = n_somo < 4 ? n_somo : 4;
        int32_t m3 = n_virtual < 4 ? n_virtual : 4;
        m1 = aim_gas_whole_sets(closed_key, n_closed_key, m1,
            AIM_GASSCF_MAX_ACT_ORBITALS - m1 - m2 - m3);
        int32_t room = AIM_GASSCF_MAX_ACT_ORBITALS - m1 - m2;
        if (m3 > room) m3 = room;
        m3 = aim_gas_whole_sets(virtual_key, n_virtual_key, m3, room - m3);
        shared->n_inactive = n_closed - m1;
        shared->n_active_electrons = 2 * m1 + n_somo;
        if (m1 > 0 && m3 > 0) {
            shared->n_gas = 3;
            shared->gas_norb[0] = m1;
            shared->cum_min[0] = (2 * m1 >= 2) ? 2 * m1 - 2 : 0;
            shared->cum_max[0] = 2 * m1;
            shared->gas_norb[1] = m2;
            shared->cum_min[1] = shared->n_active_electrons >= 2 ?
                shared->n_active_electrons - 2 : 0;
            shared->cum_max[1] = shared->n_active_electrons;
            shared->gas_norb[2] = m3;
            shared->cum_min[2] = shared->n_active_electrons;
            shared->cum_max[2] = shared->n_active_electrons;
        } else if (m3 > 0) {
            shared->n_gas = 2;
            shared->gas_norb[0] = m2;
            shared->cum_min[0] = shared->n_active_electrons >= 1 ?
                shared->n_active_electrons - 1 : 0;
            shared->cum_max[0] = shared->n_active_electrons;
            shared->gas_norb[1] = m3;
            shared->cum_min[1] = shared->cum_max[1] = shared->n_active_electrons;
        } else {
            shared->n_gas = 1;
            shared->gas_norb[0] = m1 + m2;
            shared->cum_min[0] = shared->cum_max[0] = shared->n_active_electrons;
        }
        shared->n_active = m1 + m2 + m3;
    } else {
        int32_t m1 = n_closed - n_core < 3 ? n_closed - n_core : 3;
        int32_t m2 = n_virtual < 3 ? n_virtual : 3;
        m1 = aim_gas_whole_sets(closed_key, n_closed_key, m1,
            AIM_GASSCF_MAX_ACT_ORBITALS - m1 - m2);
        m2 = aim_gas_whole_sets(virtual_key, n_virtual_key, m2,
            AIM_GASSCF_MAX_ACT_ORBITALS - m1 - m2);
        shared->n_inactive = n_closed - m1;
        shared->n_active_electrons = 2 * m1;
        if (m2 > 0) {
            shared->n_gas = 2;
            shared->gas_norb[0] = m1;
            shared->cum_min[0] = (2 * m1 >= 2) ? 2 * m1 - 2 : 0;
            shared->cum_max[0] = 2 * m1;
            shared->gas_norb[1] = m2;
            shared->cum_min[1] = shared->cum_max[1] = shared->n_active_electrons;
        } else {
            shared->n_gas = 1;
            shared->gas_norb[0] = m1;
            shared->cum_min[0] = shared->cum_max[0] = shared->n_active_electrons;
        }
        shared->n_active = m1 + m2;
    }
    if (shared->n_active < 1 || shared->n_active > AIM_GASSCF_MAX_ACT_ORBITALS ||
        shared->n_inactive < 0 || shared->n_inactive + shared->n_active > m ||
        2 * shared->n_inactive + shared->n_active_electrons != n_elec) {
        (void)aim_error_detail_set(
            "automatic GAS selection could not form a symmetry-closed active space within %d orbitals",
            AIM_GASSCF_MAX_ACT_ORBITALS);
        return AIM_ERR_UNSUPPORTED;
    }
    return AIM_OK;
}

/* Check the actual shared active Hamiltonian under the same effective one-particle actions used by CI determinant
 * plans. This catches a block-polar representation that is algebraically clean but not a symmetry of h_eff/ERI. */
AIM_INTERNAL int32_t aim_gas_ensemble_effective_action_check(
    const aim_gas_sym_stabilizer_view *view, int32_t n_active,
    const double *h, const double *eri,
    double *h_defect_out, double *eri_defect_out)
{
    if (h_defect_out) *h_defect_out = 0.0;
    if (eri_defect_out) *eri_defect_out = 0.0;
    if (!view || !view->U_all_ops || view->n_ops < 1 || view->n_active != n_active || n_active < 1 ||
        !h || !eri || !h_defect_out || !eri_defect_out ||
        !isfinite(view->action_tolerance) || view->action_tolerance <= 0.0)
        return AIM_ERR_ARG;
    const double tolerance = view->action_tolerance;
    if ((size_t)n_active > SIZE_MAX / (size_t)n_active) return AIM_ERR_RANGE;
    const size_t n2 = (size_t)n_active * (size_t)n_active;
    if (n2 > SIZE_MAX / n2 || n2 > SIZE_MAX / sizeof(double) || n2 * n2 > SIZE_MAX / sizeof(double))
        return AIM_ERR_RANGE;
    const size_t n4 = n2 * n2;
    double *eri_a = (double *)calloc(n4, sizeof(double));
    double *eri_b = (double *)calloc(n4, sizeof(double));
    if (!eri_a || !eri_b) {
        free(eri_a); free(eri_b);
        return AIM_ERR_NOMEM;
    }
    long double h_norm2 = 0.0L, eri_norm2 = 0.0L;
    for (size_t k = 0u; k < n2; ++k) {
        if (!isfinite(h[k])) { free(eri_a); free(eri_b); return AIM_ERR_PRECISION; }
        h_norm2 += (long double)h[k] * (long double)h[k];
    }
    for (size_t k = 0u; k < n4; ++k) {
        if (!isfinite(eri[k])) { free(eri_a); free(eri_b); return AIM_ERR_PRECISION; }
        eri_norm2 += (long double)eri[k] * (long double)eri[k];
    }
    if (!isfinite((double)h_norm2) || !isfinite((double)eri_norm2) || h_norm2 < 0.0L || eri_norm2 < 0.0L) {
        free(eri_a); free(eri_b); return AIM_ERR_PRECISION;
    }
    const double h_scale = fmax(1.0, sqrt((double)h_norm2));
    const double eri_scale = fmax(1.0, sqrt((double)eri_norm2));
    int32_t rc = AIM_OK;
    for (int32_t op = 0; op < view->n_ops && rc == AIM_OK; ++op) {
        const double *Q = view->U_all_ops + (size_t)op * n2;
        double h_defect = 0.0, eri_defect = 0.0;
        long double h_error2 = 0.0L, eri_error2 = 0.0L;
        for (int32_t p = 0; p < n_active; ++p)
            for (int32_t q = 0; q < n_active; ++q) {
                long double value = 0.0L;
                for (int32_t a = 0; a < n_active; ++a)
                    for (int32_t b = 0; b < n_active; ++b)
                        value += (long double)Q[(size_t)a * (size_t)n_active + (size_t)p] *
                                 (long double)h[(size_t)a * (size_t)n_active + (size_t)b] *
                                 (long double)Q[(size_t)b * (size_t)n_active + (size_t)q];
                const double delta = (double)value - h[(size_t)p * (size_t)n_active + (size_t)q];
                if (!isfinite(delta)) { rc = AIM_ERR_PRECISION; break; }
                h_error2 += (long double)delta * (long double)delta;
            }
        if (rc == AIM_OK) {
            if (!isfinite((double)h_error2) || h_error2 < 0.0L) rc = AIM_ERR_PRECISION;
            else h_defect = sqrt((double)h_error2) / h_scale;
        }
        for (int32_t p = 0; p < n_active && rc == AIM_OK; ++p)
            for (int32_t q = 0; q < n_active; ++q)
                for (int32_t r = 0; r < n_active; ++r)
                    for (int32_t s = 0; s < n_active; ++s) {
                        long double value = 0.0L;
                        for (int32_t a = 0; a < n_active; ++a)
                            value += (long double)Q[(size_t)a * (size_t)n_active + (size_t)p] *
                                (long double)eri[(((size_t)a * (size_t)n_active + (size_t)q) *
                                    (size_t)n_active + (size_t)r) * (size_t)n_active + (size_t)s];
                        eri_a[(((size_t)p * (size_t)n_active + (size_t)q) *
                            (size_t)n_active + (size_t)r) * (size_t)n_active + (size_t)s] = (double)value;
                    }
        if (rc == AIM_OK) for (int32_t p = 0; p < n_active; ++p)
            for (int32_t q = 0; q < n_active; ++q)
                for (int32_t r = 0; r < n_active; ++r)
                    for (int32_t s = 0; s < n_active; ++s) {
                        long double value = 0.0L;
                        for (int32_t b = 0; b < n_active; ++b)
                            value += (long double)Q[(size_t)b * (size_t)n_active + (size_t)q] *
                                (long double)eri_a[(((size_t)p * (size_t)n_active + (size_t)b) *
                                    (size_t)n_active + (size_t)r) * (size_t)n_active + (size_t)s];
                        eri_b[(((size_t)p * (size_t)n_active + (size_t)q) *
                            (size_t)n_active + (size_t)r) * (size_t)n_active + (size_t)s] = (double)value;
                    }
        if (rc == AIM_OK) for (int32_t p = 0; p < n_active; ++p)
            for (int32_t q = 0; q < n_active; ++q)
                for (int32_t r = 0; r < n_active; ++r)
                    for (int32_t s = 0; s < n_active; ++s) {
                        long double value = 0.0L;
                        for (int32_t c = 0; c < n_active; ++c)
                            value += (long double)Q[(size_t)c * (size_t)n_active + (size_t)r] *
                                (long double)eri_b[(((size_t)p * (size_t)n_active + (size_t)q) *
                                    (size_t)n_active + (size_t)c) * (size_t)n_active + (size_t)s];
                        eri_a[(((size_t)p * (size_t)n_active + (size_t)q) *
                            (size_t)n_active + (size_t)r) * (size_t)n_active + (size_t)s] = (double)value;
                    }
        if (rc == AIM_OK) for (int32_t p = 0; p < n_active; ++p)
            for (int32_t q = 0; q < n_active; ++q)
                for (int32_t r = 0; r < n_active; ++r)
                    for (int32_t s = 0; s < n_active; ++s) {
                        long double value = 0.0L;
                        for (int32_t d = 0; d < n_active; ++d)
                            value += (long double)Q[(size_t)d * (size_t)n_active + (size_t)s] *
                                (long double)eri_a[(((size_t)p * (size_t)n_active + (size_t)q) *
                                    (size_t)n_active + (size_t)r) * (size_t)n_active + (size_t)d];
                        const size_t index = (((size_t)p * (size_t)n_active + (size_t)q) *
                            (size_t)n_active + (size_t)r) * (size_t)n_active + (size_t)s;
                        const double delta = (double)value - eri[index];
                        if (!isfinite(delta)) { rc = AIM_ERR_PRECISION; break; }
                        eri_error2 += (long double)delta * (long double)delta;
                    }
        if (rc == AIM_OK) {
            if (!isfinite((double)eri_error2) || eri_error2 < 0.0L) rc = AIM_ERR_PRECISION;
            else eri_defect = sqrt((double)eri_error2) / eri_scale;
        }
        *h_defect_out = fmax(*h_defect_out, h_defect);
        *eri_defect_out = fmax(*eri_defect_out, eri_defect);
        if (rc == AIM_OK && (h_defect > tolerance || eri_defect > tolerance)) rc = AIM_ERR_PRECISION;
    }
    free(eri_a); free(eri_b);
    return rc;
}

/* An explicit GAS partition draws its spaces by the position of the rows of the seed. The rows of a determinant seed are an
 * arbitrary basis of its closed space (aim_gas_semicanonicalize_closed_rows), so the partition that they give can fail to be
 * closed under the point group of the integrals although the determinant is symmetric: the boundary between the inactive and the
 * active orbitals cuts a row that carries a small admixture of another irrep (3e-3 for the closed rows of the native SCF of
 * ethylene, against the state tolerance of 1e-6), and the certified stabilizer is then a proper subgroup (Cs, of D2h) of a state
 * that has the whole group. When the supplied partition is not closed under every operation, and the leak of each operation
 * that it loses is at the level of the noise of a seed (below AIM_GAS_SEED_FRAME_LEAK_MAX, the amplitude at which the adaptation
 * itself treats a row as one irrep with noise), the canonical frame of the same determinant (aim_gas_build_canonical_determinant_frame)
 * replaces the supplied one if its partition is closed under more operations. A leak of order one is a multiplet that the caller
 * split between two spaces and is never repaired, and a supplied frame that is closed is never touched: the rows that a caller
 * placed by symmetry (the N2 fixtures) keep their order. The stabilizer that is certified afterwards is, as always, that of the
 * partition that the solver holds. */
#define AIM_GAS_SEED_FRAME_LEAK_MAX 3e-2 /* sqrt(1e-3): the amplitude of the admixture at which aim_gas_sym_adapt takes a row for one irrep with noise */

static int32_t aim_gas_ensemble_repair_seed_frame(
    aim_ctx *ctx, const aim_wfn *seed, aim_gas_ensemble_shared *shared)
{
    if (!ctx || !seed || !shared || !shared->sym || !shared->C_mo || !shared->orb_space) return AIM_ERR_ARG;
    int32_t n_ops = 1, n_closed = 1;
    double dropped_leak = 0.0;
    int32_t rc = aim_gas_sym_partition_closure(shared->sym, shared->S_ao, shared->n_mo, shared->n_inactive,
        shared->n_active, shared->orb_space, shared->C_mo, &n_ops, &n_closed, &dropped_leak);
    if (rc != AIM_OK) return rc;
    if (n_ops <= 1 || n_closed >= n_ops || !(dropped_leak <= AIM_GAS_SEED_FRAME_LEAK_MAX)) return AIM_OK;
    const size_t count = (size_t)shared->n_mo * (size_t)shared->nao;
    double *candidate = (double *)malloc(count * sizeof(double));
    if (!candidate) return AIM_ERR_NOMEM;
    int built = 0;
    rc = aim_gas_build_canonical_determinant_frame(ctx, seed, shared->ints, shared->sym, shared->S_ao,
        shared->h_ao, shared->n_mo, shared->C_mo, candidate, &built);
    if (rc == AIM_OK && built) {
        int32_t n_ops_candidate = 1, n_closed_candidate = 1;
        double candidate_leak = 0.0;
        rc = aim_gas_sym_partition_closure(shared->sym, shared->S_ao, shared->n_mo, shared->n_inactive,
            shared->n_active, shared->orb_space, candidate, &n_ops_candidate, &n_closed_candidate, &candidate_leak);
        if (rc == AIM_OK && n_closed_candidate > n_closed)
            memcpy(shared->C_mo, candidate, count * sizeof(double));
    }
    free(candidate);
    return rc;
}

static int32_t aim_gas_ensemble_shared_create(
    aim_ctx *ctx, const aim_wfn *seed, const aim_gasscf_spec *spec,
    int32_t auto_two_spin_S, aim_gas_ensemble_shared *shared, const char **failure_stage_out)
{
    if (shared) memset(shared, 0, sizeof(*shared));
    if (failure_stage_out) *failure_stage_out = "seed validation";
    if (!ctx || !seed || !spec || !shared || seed->n_atoms < 1 || seed->nao < 1 ||
        !seed->no_C || !seed->no_occ) return AIM_ERR_UNSUPPORTED;
    if (failure_stage_out) *failure_stage_out = "seed Hamiltonian and external-field validation";
    if (seed->wfx_is_spinor || seed->mo_C_im || seed->n_edf || seed->em_has_gauge_origin ||
        seed->em_has_vec_potential || seed->em_london_giao || seed->em_n_pulse_modes > 0 ||
        seed->nuclear_vel || seed->hamiltonian[0] != '\0') {
        (void)aim_error_detail_set(
            "GASSCF orbital setup rejects this seed metadata (spinor=%d, complex-MO=%d, EDF=%d, gauge-origin=%d, vector-potential=%d, London-GIAO=%d, pulse-modes=%d, nuclear-velocity=%d, nondefault-Hamiltonian=%d)",
            seed->wfx_is_spinor, seed->mo_C_im != NULL, seed->n_edf,
            seed->em_has_gauge_origin, seed->em_has_vec_potential, seed->em_london_giao,
            seed->em_n_pulse_modes, seed->nuclear_vel != NULL, seed->hamiltonian[0] != '\0');
        return AIM_ERR_UNSUPPORTED;
    }
    for (int32_t a = 0; a < 3; ++a)
        if (!isfinite(seed->ext_efield[a]) || !isfinite(seed->ext_bfield[a]) ||
            fabs(seed->ext_efield[a]) > 1e-14 || fabs(seed->ext_bfield[a]) > 1e-14) {
            (void)aim_error_detail_set("GASSCF supports zero external electric and magnetic fields in this scalar path");
            return AIM_ERR_UNSUPPORTED;
        }
    if (!aim_all_finite(seed->atomic_Z, (size_t)seed->n_atoms) ||
        !aim_coords_ok(seed->atom_xyz, 3u * (size_t)seed->n_atoms)) {
        (void)aim_error_detail_set("GASSCF seed nuclear charges or coordinates are invalid");
        return AIM_ERR_UNSUPPORTED;
    }
    if (seed->nuclear_zeta) for (int32_t a = 0; a < seed->n_atoms; ++a)
        if (!isfinite(seed->nuclear_zeta[a]) || seed->nuclear_zeta[a] > 0.0) {
            (void)aim_error_detail_set("GASSCF scalar path requires point nuclei");
            return AIM_ERR_UNSUPPORTED;
        }
    memset(shared, 0, sizeof(*shared));
    const int32_t nao = seed->nao;
    if (failure_stage_out) *failure_stage_out = "electron count validation";
    if (!isfinite(seed->nelec) || seed->nelec < 1.0 || seed->nelec > 2.0 * (double)nao + 1e-8) {
        (void)aim_error_detail_set("GASSCF seed electron count is outside the scalar orbital capacity");
        return AIM_ERR_UNSUPPORTED;
    }
    const int32_t n_elec = (int32_t)llround(seed->nelec);
    if (fabs(seed->nelec - (double)n_elec) > 1e-8 || n_elec < 1 || n_elec > 2 * nao) return AIM_ERR_PRECISION;
    if ((size_t)nao > SIZE_MAX / (size_t)nao / sizeof(double)) return AIM_ERR_RANGE;
    const size_t nn = (size_t)nao * (size_t)nao;
    shared->nao = nao;
    shared->n_electrons = n_elec;
    shared->S_ao = (double *)calloc(nn, sizeof(double));
    shared->h_ao = (double *)calloc(nn, sizeof(double));
    double *T_ao = (double *)calloc(nn, sizeof(double));
    double *V_ao = (double *)calloc(nn, sizeof(double));
    double *S_eig = (double *)calloc(nn, sizeof(double));
    double *s_eval = (double *)calloc((size_t)nao, sizeof(double));
    double *s_vec = (double *)calloc(nn, sizeof(double));
    if (!shared->S_ao || !shared->h_ao || !T_ao || !V_ao || !S_eig || !s_eval || !s_vec) {
        free(T_ao); free(V_ao); free(S_eig); free(s_eval); free(s_vec);
        aim_gas_ensemble_shared_free(shared);
        return AIM_ERR_NOMEM;
    }
    if (failure_stage_out) *failure_stage_out = "one-electron AO integral construction";
    int32_t rc = aim_md_int1e(seed, shared->S_ao, T_ao, V_ao);
    for (size_t i = 0u; i < nn && rc == AIM_OK; ++i) shared->h_ao[i] = T_ao[i] + V_ao[i];
    if (rc == AIM_OK) {
        if (failure_stage_out) *failure_stage_out = "overlap rank determination";
        memcpy(S_eig, shared->S_ao, nn * sizeof(double));
        rc = aim_dsyev(nao, S_eig, s_eval, s_vec);
    }
    if (rc != AIM_OK) {
        free(T_ao); free(V_ao); free(S_eig); free(s_eval); free(s_vec);
        aim_gas_ensemble_shared_free(shared);
        return rc;
    }
    const double s_max = (s_eval[nao - 1] > 0.0) ? s_eval[nao - 1] : 1.0;
    int32_t n_mo = 0;
    for (int32_t i = 0; i < nao; ++i) if (s_eval[i] > 1e-9 * s_max) ++n_mo;
    free(T_ao); free(V_ao); free(S_eig); free(s_eval); free(s_vec);
    if (n_mo < 1 || seed->n_no < 1) {
        aim_gas_ensemble_shared_free(shared);
        return AIM_ERR_PRECISION;
    }
    shared->n_mo = n_mo;
    shared->C_mo = (double *)calloc((size_t)n_mo * (size_t)nao, sizeof(double));
    if (!shared->C_mo) { aim_gas_ensemble_shared_free(shared); return AIM_ERR_NOMEM; }
    if (failure_stage_out) *failure_stage_out = "orthonormal orbital frame construction";
    rc = aim_gas_build_full_orthonormal_orbitals(seed, n_mo, shared->S_ao, shared->C_mo);
    if (rc != AIM_OK) { aim_gas_ensemble_shared_free(shared); return rc; }

    if (failure_stage_out) *failure_stage_out = "two-electron integral plan construction";
    shared->ints = aim_ints_create(seed);
    if (!shared->ints) { aim_gas_ensemble_shared_free(shared); return AIM_ERR_NOMEM; }
    (void)aim_ints_store_warm(ctx, shared->ints);
    if (failure_stage_out) *failure_stage_out = "point-group integral plan construction";
    shared->sym = aim_gas_sym_create(ctx, seed, shared->ints, shared->S_ao, shared->h_ao);
    if (!shared->sym) { aim_gas_ensemble_shared_free(shared); return AIM_ERR_NOMEM; }
    if (failure_stage_out) *failure_stage_out = "symmetrization of the determinant-seed rows";
    int seed_rows_symmetrized = 0;
    rc = aim_gas_symmetrize_determinant_rows(seed, shared->sym, shared->S_ao, n_mo, shared->C_mo, &seed_rows_symmetrized);
    if (rc == AIM_OK && seed_rows_symmetrized && seed->n_no < n_mo)
        rc = aim_gas_complete_orthonormal_rows(nao, seed->n_no, n_mo, shared->S_ao, shared->C_mo);
    if (rc != AIM_OK) { aim_gas_ensemble_shared_free(shared); return rc; }
    if (failure_stage_out) *failure_stage_out = "determinant-seed virtual complement canonicalization";
    rc = aim_gas_canonicalize_missing_determinant_virtuals(ctx, seed, shared->ints, shared->sym,
        n_mo, shared->h_ao, shared->C_mo);
    if (rc != AIM_OK) { aim_gas_ensemble_shared_free(shared); return rc; }

    if (spec->n_gas > 0) {
        if (failure_stage_out) *failure_stage_out = "explicit GAS space validation";
        shared->n_gas = spec->n_gas;
        for (int32_t g = 0; g < shared->n_gas; ++g) {
            if (spec->gas_norb[g] < 1 || spec->cum_min[g] < 0 || spec->cum_max[g] < spec->cum_min[g] ||
                (g > 0 && (spec->cum_min[g] < spec->cum_min[g - 1] || spec->cum_max[g] < spec->cum_max[g - 1]))) {
                aim_gas_ensemble_shared_free(shared);
                return AIM_ERR_ARG;
            }
            shared->gas_norb[g] = spec->gas_norb[g];
            shared->cum_min[g] = spec->cum_min[g];
            shared->cum_max[g] = spec->cum_max[g];
            shared->n_active += spec->gas_norb[g];
        }
        if (shared->cum_min[shared->n_gas - 1] != shared->cum_max[shared->n_gas - 1]) {
            aim_gas_ensemble_shared_free(shared);
            return AIM_ERR_ARG;
        }
        shared->n_active_electrons = shared->cum_min[shared->n_gas - 1];
        shared->n_inactive = spec->n_inactive >= 0 ? spec->n_inactive :
            ((n_elec >= shared->n_active_electrons && ((n_elec - shared->n_active_electrons) & 1) == 0)
                ? (n_elec - shared->n_active_electrons) / 2 : -1);
    } else {
        if (failure_stage_out) *failure_stage_out = "automatic GAS space construction";
        rc = aim_gas_ensemble_auto_space(ctx, shared, auto_two_spin_S);
        if (rc != AIM_OK) {
            aim_gas_ensemble_shared_free(shared);
            return rc;
        }
    }
    if (failure_stage_out) *failure_stage_out = "GAS orbital and electron consistency validation";
    if (shared->n_active < 1 || shared->n_active > AIM_GASSCF_MAX_ACT_ORBITALS ||
        shared->n_inactive < 0 || shared->n_inactive + shared->n_active > n_mo ||
        2 * shared->n_inactive + shared->n_active_electrons != n_elec ||
        shared->cum_min[shared->n_gas - 1] < 0 || shared->cum_max[shared->n_gas - 1] > 2 * shared->n_active) {
        (void)aim_error_detail_set(
            "GASSCF GAS layout has n_mo=%d n_inactive=%d n_active=%d N_active=%d n_electrons=%d n_gas=%d",
            (int)n_mo, (int)shared->n_inactive, (int)shared->n_active,
            (int)shared->n_active_electrons, (int)n_elec, (int)shared->n_gas);
        aim_gas_ensemble_shared_free(shared);
        return AIM_ERR_UNSUPPORTED;
    }
    if (failure_stage_out) *failure_stage_out = "orbital space label allocation";
    shared->orb_space = (int32_t *)malloc((size_t)n_mo * sizeof(int32_t));
    shared->orb_space_active = (int32_t *)malloc((size_t)shared->n_active * sizeof(int32_t));
    if (!shared->orb_space || !shared->orb_space_active) {
        aim_gas_ensemble_shared_free(shared);
        return AIM_ERR_NOMEM;
    }
    for (int32_t p = 0; p < shared->n_inactive; ++p) shared->orb_space[p] = -1;
    int32_t orbital = shared->n_inactive;
    for (int32_t g = 0; g < shared->n_gas; ++g) {
        for (int32_t p = 0; p < shared->gas_norb[g]; ++p) {
            if (orbital >= n_mo || orbital - shared->n_inactive >= shared->n_active) {
                aim_gas_ensemble_shared_free(shared);
                return AIM_ERR_RANGE;
            }
            shared->orb_space[orbital] = g;
            shared->orb_space_active[orbital - shared->n_inactive] = g;
            ++orbital;
        }
    }
    for (; orbital < n_mo; ++orbital) shared->orb_space[orbital] = shared->n_gas;

    const aim_gasscf_state *imported = seed->gasscf_state;
    const aim_gasscf_sym_report *new_sym_report = aim_gas_sym_report_get(shared->sym);
    const int imported_layout_matches = imported && imported->C_mo && imported->nao == nao &&
        imported->n_mo == n_mo && imported->n_inact == shared->n_inactive &&
        imported->n_act == shared->n_active && imported->n_gas == shared->n_gas &&
        memcmp(imported->gas_norb, shared->gas_norb, sizeof(shared->gas_norb)) == 0 &&
        memcmp(imported->cum_min, shared->cum_min, sizeof(shared->cum_min)) == 0 &&
        memcmp(imported->cum_max, shared->cum_max, sizeof(shared->cum_max)) == 0;
    const int preserve_imported_frame = imported_layout_matches && new_sym_report &&
        strcmp(imported->sym.label, new_sym_report->label) == 0 &&
        (imported->sym.constrained || strcmp(new_sym_report->label, "C1") == 0);
    if (preserve_imported_frame)
        memcpy(shared->C_mo, imported->C_mo, (size_t)n_mo * (size_t)nao * sizeof(double));
    else if (spec->n_gas > 0) {
        if (failure_stage_out) *failure_stage_out = "closure of the determinant-seed frame under the point group";
        rc = aim_gas_ensemble_repair_seed_frame(ctx, seed, shared);
        if (rc != AIM_OK) { aim_gas_ensemble_shared_free(shared); return rc; }
    }
    if (failure_stage_out) *failure_stage_out = "symmetry adaptation of the shared orbital frame";
    rc = aim_gas_sym_adapt(shared->sym, shared->S_ao, n_mo, shared->n_inactive,
                           shared->n_active, shared->orb_space, shared->C_mo);
    if (rc != AIM_OK) { aim_gas_ensemble_shared_free(shared); return rc; }

    double nuc_self = 0.0;
    int32_t external_centers = 0;
    if (failure_stage_out) *failure_stage_out = "nuclear repulsion construction";
    rc = aim_center_repulsion(seed->n_atoms, seed->atomic_Z, seed->atom_xyz,
        seed->center_role, &shared->v_nn, &nuc_self, &external_centers);
    if (rc != AIM_OK || external_centers || !isfinite(shared->v_nn)) {
        if (rc == AIM_OK && external_centers)
            (void)aim_error_detail_set("GASSCF point-nucleus energy rejects %d external centers", (int)external_centers);
        aim_gas_ensemble_shared_free(shared);
        return rc != AIM_OK ? rc : AIM_ERR_UNSUPPORTED;
    }
    const size_t na = (size_t)shared->n_active;
    const size_t na2 = na * na;
    const size_t na4 = na2 * na2;
    const size_t n_ap = na * (na + 1u) / 2u;
    shared->F_inactive_ao = (double *)calloc(nn, sizeof(double));
    shared->F_active_ao = (double *)calloc(nn, sizeof(double));
    shared->h_eff_active = (double *)calloc(na2, sizeof(double));
    shared->eri_active = (double *)calloc(na4, sizeof(double));
    shared->J_active_pairs = (double *)calloc((n_ap ? n_ap : 1u) * nn, sizeof(double));
    shared->gamma1_zero = (double *)calloc(na2, sizeof(double));
    if (!shared->F_inactive_ao || !shared->F_active_ao || !shared->h_eff_active || !shared->eri_active ||
        !shared->J_active_pairs || !shared->gamma1_zero) {
        aim_gas_ensemble_shared_free(shared);
        return AIM_ERR_NOMEM;
    }
    if (failure_stage_out) *failure_stage_out = "active Hamiltonian transform and integral evaluation";
    rc = aim_gas_eval_ao_and_eri(ctx, aim_gas_ensemble_hamiltonian_ints(shared), shared->sym, 1, nao, n_mo,
        shared->n_inactive, shared->n_active, shared->C_mo, shared->h_ao, shared->v_nn,
        shared->gamma1_zero, shared->F_inactive_ao, shared->F_active_ao, shared->h_eff_active,
        shared->eri_active, shared->J_active_pairs, &shared->e_inactive_vnn);
    const int axial_candidate = rc == AIM_OK && shared->sym && aim_gas_sym_is_exact_axial(shared->sym) &&
        aim_gas_sym_report_get(shared->sym)->mode == AIM_SYM_MODE_AUTO;
    if (axial_candidate) {
        if (failure_stage_out) *failure_stage_out = "exact axial symmetry construction";
        rc = aim_axial_orbitals_create(seed, shared->S_ao, shared->h_ao, n_mo,
                                       shared->C_mo, shared->orb_space, 1e-10, &shared->axial);
        if (rc == AIM_OK) {
            shared->exact_axial = 1;
            char fingerprint[AIM_SYM_REP_FINGERPRINT_CAP], token[AIM_SYM_REP_IDENTITY_CAP];
            int32_t dimension = 0;
            rc = aim_axial_identity(shared->axial, 0, 0, 1, fingerprint, sizeof(fingerprint),
                                    token, sizeof(token), &dimension);
            if (rc == AIM_OK) memcpy(shared->axial_group, "Cinfv", sizeof("Cinfv"));
            else {
                rc = aim_axial_identity(shared->axial, 0, 1, 1, fingerprint, sizeof(fingerprint),
                                        token, sizeof(token), &dimension);
                if (rc == AIM_OK) memcpy(shared->axial_group, "Dinfh", sizeof("Dinfh"));
            }
        }
    }
    if (axial_candidate && rc == AIM_ERR_UNSUPPORTED) {
        /* A split GAS can break the continuous axial representation while
         * retaining an exact finite subgroup of the certified parent
         * operations. Continue through that finite stabilizer path. */
        aim_axial_orbitals_destroy(shared->axial);
        shared->axial = NULL;
        shared->exact_axial = 0;
        aim_error_detail_clear();
        rc = AIM_OK;
    }
    if (rc == AIM_OK && !shared->exact_axial) {
        if (failure_stage_out) *failure_stage_out = "exact finite orbital-space stabilizer construction";
        rc = aim_gas_sym_stabilizer_create(shared->sym, shared->S_ao, n_mo,
            shared->n_inactive, shared->n_active, shared->n_active_electrons,
            shared->orb_space, shared->C_mo,
            &shared->stabilizer);
        if (rc == AIM_OK) rc = aim_gas_sym_stabilizer_view_get(shared->stabilizer,
            &shared->stabilizer_view);
        if (rc == AIM_OK && (!shared->stabilizer_view.rep || !shared->stabilizer_view.U_all_ops ||
            !shared->stabilizer_view.U_frame_all_ops ||
            !shared->stabilizer_view.sym_operation_index || !shared->stabilizer_view.multiplication_table ||
            shared->stabilizer_view.n_active != shared->n_active ||
            shared->stabilizer_view.n_mo != n_mo ||
            shared->stabilizer_view.n_ops < 1 ||
            shared->stabilizer_view.n_ops != shared->stabilizer_view.subgroup_order ||
            !shared->stabilizer_view.subgroup_label || !shared->stabilizer_view.subgroup_fingerprint ||
            !isfinite(shared->stabilizer_view.action_tolerance) || shared->stabilizer_view.action_tolerance <= 0.0 ||
            !isfinite(shared->stabilizer_view.max_induced_action_projection_bound) ||
            !isfinite(shared->stabilizer_view.max_induced_group_law_bound) ||
            !isfinite(shared->stabilizer_view.max_induced_frame_action_projection_bound) ||
            !isfinite(shared->stabilizer_view.max_induced_frame_group_law_bound) ||
            shared->stabilizer_view.max_induced_action_projection_bound >
                shared->stabilizer_view.action_tolerance ||
            shared->stabilizer_view.max_induced_group_law_bound >
                shared->stabilizer_view.action_tolerance ||
            shared->stabilizer_view.max_induced_frame_action_projection_bound >
                shared->stabilizer_view.action_tolerance ||
            shared->stabilizer_view.max_induced_frame_group_law_bound >
                shared->stabilizer_view.action_tolerance))
            rc = AIM_ERR_PRECISION;
        if (rc == AIM_OK) {
            shared->rep = shared->stabilizer_view.rep;
            shared->U_all_ops = shared->stabilizer_view.U_all_ops;
            shared->n_ops = shared->stabilizer_view.subgroup_order;
            snprintf(shared->symmetry_group, sizeof(shared->symmetry_group), "%s",
                     shared->stabilizer_view.subgroup_label);
            snprintf(shared->symmetry_parent_group, sizeof(shared->symmetry_parent_group), "%s",
                     shared->stabilizer_view.parent_geometry_group);
            rc = aim_gas_ensemble_effective_action_check(&shared->stabilizer_view,
                shared->n_active, shared->h_eff_active, shared->eri_active,
                &shared->active_h_covariance_frobenius_relative,
                &shared->active_eri_covariance_frobenius_relative);
            if (rc != AIM_OK) {
                if (failure_stage_out) *failure_stage_out = "effective finite action on the active Hamiltonian";
                (void)aim_error_detail_set(
                    "block-polar finite action fails active relative Frobenius h/ERI covariance (h %.3e, ERI %.3e, tolerance %.3e)",
                    shared->active_h_covariance_frobenius_relative,
                    shared->active_eri_covariance_frobenius_relative,
                    shared->stabilizer_view.action_tolerance);
            }
        }
    }
    if (rc == AIM_OK && shared->exact_axial) {
        snprintf(shared->symmetry_group, sizeof(shared->symmetry_group), "%s", shared->axial_group);
        snprintf(shared->symmetry_parent_group, sizeof(shared->symmetry_parent_group), "%s", shared->axial_group);
    }
    if (rc != AIM_OK) { aim_gas_ensemble_shared_free(shared); return rc; }
    return AIM_OK;
}

static int32_t aim_gas_ensemble_resolve_request(
    const aim_gas_ensemble_shared *shared,
    const aim_wfn *seed,
    const aim_gasscf_state_request *request,
    int is_named_multiplet_member,
    aim_gas_ensemble_resolved_request *resolved)
{
    if (!shared || !seed || !request || !resolved) return AIM_ERR_ARG;
    memset(resolved, 0, sizeof(*resolved));
    resolved->irrep = -1;
    resolved->irrep_component = -1;
    resolved->axial_lambda = -1;
    resolved->ordinal = 0;
    if (request->spin_sector) return AIM_ERR_UNSUPPORTED;
    if (!request->has_multiplicity || request->multiplicity < 1) return AIM_ERR_UNSUPPORTED;
    resolved->two_spin_S = request->multiplicity - 1;
    if (request->ordinal_kind == AIM_GASSCF_ORDINAL_NATIVE_ROOT) return AIM_ERR_UNSUPPORTED;
    if (request->ordinal_kind == AIM_GASSCF_ORDINAL_SECTOR_LOCAL) {
        if (request->ordinal < 0) return AIM_ERR_ARG;
        resolved->ordinal = request->ordinal;
    } else if (request->ordinal_kind != AIM_GASSCF_ORDINAL_UNSPECIFIED) {
        return AIM_ERR_ARG;
    }
    if (request->symmetry_group) {
        if (shared->exact_axial) {
            if (strcmp(request->symmetry_group, shared->axial_group) != 0) return AIM_ERR_UNSUPPORTED;
        } else {
            if (strcmp(request->symmetry_group, shared->symmetry_group) != 0)
                return AIM_ERR_UNSUPPORTED;
        }
    }
    if (!request->irrep) {
        if (request->symmetry_fingerprint || request->irrep_dimension > 0 ||
            (request->irrep_component != -1 && request->irrep_component != 0))
            return AIM_ERR_ARG;
        return AIM_OK;
    }
    if (!request->symmetry_fingerprint) return AIM_ERR_UNSUPPORTED;
    if (shared->exact_axial) {
        int32_t rc = aim_axial_resolve_identity(
            shared->axial, request->symmetry_fingerprint, request->irrep,
            request->irrep_dimension, request->irrep_component,
            &resolved->axial_lambda, &resolved->axial_parity,
            &resolved->axial_reflection, &resolved->irrep_dimension);
        if (rc != AIM_OK) return rc;
        if (resolved->irrep_dimension > 1 && request->irrep_component < 0) return AIM_ERR_UNSUPPORTED;
        resolved->irrep_component = resolved->irrep_dimension > 1 ? request->irrep_component : 0;
        const char *expected = (resolved->axial_parity == 0) ? "Cinfv" : "Dinfh";
        if (request->symmetry_group && strcmp(request->symmetry_group, expected) != 0)
            return AIM_ERR_UNSUPPORTED;
        size_t fp_len = strlen(request->symmetry_fingerprint);
        size_t token_len = strlen(request->irrep);
        if (fp_len >= sizeof(resolved->symmetry_fingerprint) || token_len >= sizeof(resolved->irrep_token))
            return AIM_ERR_RANGE;
        memcpy(resolved->symmetry_fingerprint, request->symmetry_fingerprint, fp_len + 1u);
        memcpy(resolved->irrep_token, request->irrep, token_len + 1u);
        return AIM_OK;
    }
    if (!shared->rep) return AIM_ERR_UNSUPPORTED;
    int32_t rc = aim_sym_rep_resolve_identity(
        shared->rep, request->symmetry_fingerprint, request->irrep,
        request->irrep_dimension, 0, &resolved->irrep);
    if (rc != AIM_OK) return rc;
    resolved->irrep_dimension = aim_sym_rep_irrep_dim(shared->rep, resolved->irrep);
    if (request->irrep_dimension > 0 && request->irrep_dimension != resolved->irrep_dimension)
        return AIM_ERR_UNSUPPORTED;
    if (resolved->irrep_dimension > 1) {
        if (is_named_multiplet_member && request->irrep_component == -1) {
            resolved->irrep_component = -1;
        } else {
            if (request->irrep_component < 0 || request->irrep_component >= resolved->irrep_dimension)
                return AIM_ERR_UNSUPPORTED;
            if (aim_sym_rep_irrep_schur_dim(shared->rep, resolved->irrep) != 1) return AIM_ERR_UNSUPPORTED;
            resolved->irrep_component = request->irrep_component;
        }
    } else if (request->irrep_component >= 0 && request->irrep_component != 0) {
        return AIM_ERR_ARG;
    } else {
        resolved->irrep_component = 0;
    }
    size_t fp_len = strlen(request->symmetry_fingerprint);
    size_t token_len = strlen(request->irrep);
    if (fp_len >= sizeof(resolved->symmetry_fingerprint) || token_len >= sizeof(resolved->irrep_token))
        return AIM_ERR_RANGE;
    memcpy(resolved->symmetry_fingerprint, request->symmetry_fingerprint, fp_len + 1u);
    memcpy(resolved->irrep_token, request->irrep, token_len + 1u);
    return AIM_OK;
}

/* Test-only: the orbital frame that the solver starts from for a seed and a specification, as the shared setup leaves it (the
 * supplied rows, the completed virtual rows or the canonical rows of an automatic space, the repaired frame of an explicit
 * space, all adapted to the irreps of the point group). A seed of the native SCF supplies the occupied rows only, so a test that
 * needs the initial frame of the run cannot read it from the seed. *C_out [n_mo * nao] is allocated here; the caller frees it. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_test_seed_frame(
    aim_ctx *ctx, const aim_wfn *seed, const aim_gasscf_spec *spec, int32_t *n_mo_out, double **C_out)
{
    if (!ctx || !seed || !spec || !n_mo_out || !C_out || !seed->no_occ) return AIM_ERR_ARG;
    *n_mo_out = 0;
    *C_out = NULL;
    int32_t two_spin_S = 0;
    if (seed->gasscf_state && seed->gasscf_state->two_spin_S >= 0) two_spin_S = seed->gasscf_state->two_spin_S;
    else if (seed->has_spin_1rdm && seed->spin_two_S >= 0) two_spin_S = seed->spin_two_S;
    else {
        int32_t n_somo = 0;
        for (int32_t i = 0; i < seed->n_no; ++i) if (fabs(seed->no_occ[i] - 1.0) <= 0.35) ++n_somo;
        if (n_somo > 0 && ((int32_t)llround(seed->nelec) - n_somo) % 2 == 0) two_spin_S = n_somo;
        else two_spin_S = ((int32_t)llround(seed->nelec) & 1) ? 1 : 0;
    }
    if (spec->multiplicity > 0 && spec->multiplicity - 1 > two_spin_S) two_spin_S = spec->multiplicity - 1;
    aim_gas_ensemble_shared shared;
    memset(&shared, 0, sizeof(shared));
    const char *failure_stage = NULL;
    int32_t rc = aim_gas_ensemble_shared_create(ctx, seed, spec, two_spin_S, &shared, &failure_stage);
    if (rc == AIM_OK) {
        const size_t count = (size_t)shared.n_mo * (size_t)shared.nao;
        double *frame = (double *)malloc(count * sizeof(double));
        if (!frame) rc = AIM_ERR_NOMEM;
        else {
            memcpy(frame, shared.C_mo, count * sizeof(double));
            *C_out = frame;
            *n_mo_out = shared.n_mo;
        }
    }
    aim_gas_ensemble_shared_free(&shared);
    return rc;
}

AIM_INTERNAL int32_t aim_gasscf_ensemble_symmetry_catalog_create_for_spec_internal(
    aim_ctx *ctx, const aim_wfn *seed_wfn, const aim_gasscf_spec *space_spec,
    aim_gasscf_ensemble_symmetry_catalog **catalog_out)
{
    if (!catalog_out) return AIM_ERR_ARG;
    *catalog_out = NULL;
    if (!ctx || !seed_wfn || !space_spec) return AIM_ERR_ARG;
    if (aim_sym_mode(ctx) != AIM_SYM_MODE_AUTO) {
        (void)aim_error_detail_set("GAS symmetry identity discovery requires sym.mode=auto");
        return AIM_ERR_UNSUPPORTED;
    }
    if (space_spec->n_gas < 0 || space_spec->n_gas > AIM_GASSCF_MAX_SPACES ||
        seed_wfn->nao < 1 || !isfinite(seed_wfn->nelec) || seed_wfn->nelec < 1.0 ||
        seed_wfn->nelec > 2.0 * (double)seed_wfn->nao || seed_wfn->nelec > (double)INT32_MAX)
        return AIM_ERR_ARG;
    int32_t auto_two_spin_S = 0;
    if (seed_wfn->gasscf_state && seed_wfn->gasscf_state->two_spin_S >= 0) {
        auto_two_spin_S = seed_wfn->gasscf_state->two_spin_S;
    } else if (seed_wfn->has_spin_1rdm && seed_wfn->spin_two_S >= 0) {
        auto_two_spin_S = seed_wfn->spin_two_S;
    } else {
        int32_t n_somo = 0;
        if (seed_wfn->no_occ) for (int32_t i = 0; i < seed_wfn->n_no; ++i)
            if (fabs(seed_wfn->no_occ[i] - 1.0) <= 0.35) ++n_somo;
        if (n_somo > 0 && ((int32_t)llround(seed_wfn->nelec) - n_somo) % 2 == 0)
            auto_two_spin_S = n_somo;
        else auto_two_spin_S = ((int32_t)llround(seed_wfn->nelec) & 1) ? 1 : 0;
    }
    if (space_spec->multiplicity > 0 && space_spec->multiplicity - 1 > auto_two_spin_S)
        auto_two_spin_S = space_spec->multiplicity - 1;
    if (auto_two_spin_S < 0) return AIM_ERR_ARG;
    aim_gas_ensemble_shared shared;
    memset(&shared, 0, sizeof(shared));
    const char *failure_stage = NULL;
    int32_t rc = aim_gas_ensemble_shared_create(ctx, seed_wfn, space_spec,
        auto_two_spin_S, &shared, &failure_stage);
    if (rc == AIM_OK && shared.exact_axial) {
        (void)aim_error_detail_set(
            "the requested active spaces retain an exact continuous axial group; use axial identities or query a finite split-GAS subgroup");
        rc = AIM_ERR_UNSUPPORTED;
    }
    if (rc == AIM_OK) rc = aim_gasscf_ensemble_symmetry_catalog_from_rep_internal(
        shared.rep, shared.symmetry_group, shared.n_ops,
        shared.symmetry_parent_group, shared.stabilizer_view.parent_geometry_order, catalog_out);
    if (rc != AIM_OK && failure_stage) {
        const char *detail = aim_last_error_detail();
        if (!detail || !detail[0])
            (void)aim_error_detail_set("GASSCF symmetry identity discovery failed during %s (status %d)",
                failure_stage, (int)rc);
    }
    aim_gas_ensemble_shared_free(&shared);
    return rc;
}

static int aim_gas_ensemble_same_sector_key(
    const aim_gas_ensemble_sector_key *key, const aim_gas_ensemble_resolved_request *request)
{
    return key && request && key->two_spin_S == request->two_spin_S &&
        key->irrep == request->irrep && key->irrep_component == request->irrep_component &&
        key->axial_lambda == request->axial_lambda && key->axial_parity == request->axial_parity &&
        key->axial_reflection == request->axial_reflection;
}

static int32_t aim_gas_ensemble_group_requests(
    size_t n_states,
    const aim_gas_ensemble_resolved_request *resolved,
    size_t *n_sector_out,
    aim_gas_ensemble_sector_key *keys,
    int32_t *request_sector,
    int32_t *request_root)
{
    if (!resolved || !n_sector_out || !keys || !request_sector || !request_root ||
        n_states == 0u || n_states > (size_t)INT32_MAX) return AIM_ERR_ARG;
    size_t n_sector = 0u;
    for (size_t i = 0u; i < n_states; ++i) {
        if (resolved[i].ordinal < 0 || resolved[i].ordinal >= AIM_GAS_MAX_DETS) return AIM_ERR_RANGE;
        size_t b = 0u;
        while (b < n_sector && !aim_gas_ensemble_same_sector_key(&keys[b], &resolved[i])) ++b;
        if (b == n_sector) {
            keys[b].two_spin_S = resolved[i].two_spin_S;
            keys[b].irrep = resolved[i].irrep;
            keys[b].irrep_component = resolved[i].irrep_component;
            keys[b].axial_lambda = resolved[i].axial_lambda;
            keys[b].axial_parity = resolved[i].axial_parity;
            keys[b].axial_reflection = resolved[i].axial_reflection;
            keys[b].n_roots = 0;
            ++n_sector;
        }
        const int32_t root = (int32_t)resolved[i].ordinal;
        if (root + 1 > keys[b].n_roots) keys[b].n_roots = root + 1;
        request_sector[i] = (int32_t)b;
        request_root[i] = root;
    }
    *n_sector_out = n_sector;
    return AIM_OK;
}

static int32_t aim_gas_ensemble_ci_exact_project(
    void *context, int32_t n_det, int32_t n_vec, const double *in_root_major, double *out_root_major)
{
    aim_gas_ensemble_ci_sector *sector = (aim_gas_ensemble_ci_sector *)context;
    if (!sector || n_det != sector->n_det || n_vec < 1 || !in_root_major || !out_root_major)
        return AIM_ERR_ARG;
    int32_t rc = aim_gas_ensemble_ci_spin_project(context, n_det, n_vec, in_root_major, out_root_major);
    if (rc == AIM_OK && sector->spatial_projector) {
        if ((size_t)n_vec > SIZE_MAX / (size_t)n_det / sizeof(double)) return AIM_ERR_RANGE;
        const size_t count = (size_t)n_vec * (size_t)n_det;
        double *projected = (double *)malloc(count * sizeof(double));
        if (!projected) return AIM_ERR_NOMEM;
        rc = aim_sym_rep_ci_projector_plan_apply(sector->spatial_projector, n_vec, out_root_major, projected);
        if (rc == AIM_OK) memcpy(out_root_major, projected, count * sizeof(double));
        free(projected);
    } else if (rc == AIM_OK) {
        rc = aim_gas_ensemble_ci_sector_project(context, n_det, n_vec, out_root_major, out_root_major);
    }
    return rc;
}

/* Solve one exact (S, spatial irrep, GAS) root block at fixed shared orbitals.
 * The result is an initializer for the joint orbital/CI Newton tangent; the
 * solver never re-solves this block on an orbital trial. */
/* Large exact CI sectors use the matrix-free solver. Give that path enough
 * search space to make progress. The 96-vector floor costs at most 12 MiB for
 * the current 8192-determinant cap (basis plus Hamiltonian images). Larger
 * root bundles retain the existing 4*n_roots+8 scaling, clipped to the exact
 * determinant dimension and to the room that keeps these two arrays within
 * 256 MiB (the dimension itself up to 4096 determinants, 2048 vectors at the
 * cap); the configured worst case is 256 MiB for these two arrays. */
static int32_t aim_gas_ensemble_ci_solver_limits(
    int32_t n_det,
    int32_t n_roots,
    int32_t *max_iterations_out,
    int32_t *max_subspace_out)
{
    if (!max_iterations_out || !max_subspace_out || n_det < 1 || n_roots < 1 || n_roots > n_det)
        return AIM_ERR_ARG;
    *max_iterations_out = 80;
    *max_subspace_out = 0;
    if (n_det <= AIM_GASSCF_CI_DENSE_DETERMINANT_LIMIT) return AIM_OK;
    int64_t requested = (int64_t)n_roots * 4 + 8;
    if (requested < 96) requested = 96;
    if (requested > n_det) requested = n_det;
    const int64_t room = ((int64_t)256 << 20) / (2 * (int64_t)sizeof(double) * (int64_t)n_det);
    if (requested > room) {
        requested = room;
        if (requested < 2 * (int64_t)n_roots) {
            /* only above 4096 determinants (below it the room is the dimension itself): refused by name, not left to the solver */
            aim_error_detail_set("the matrix-free CI of %d roots in %d determinants has no room for two search vectors per root "
                                 "within the 256 MiB of its two arrays (%d vectors)", (int)n_roots, (int)n_det, (int)room);
            return AIM_ERR_RANGE;
        }
    }
    *max_iterations_out = 200;
    *max_subspace_out = (int32_t)requested;
    return AIM_OK;
}

static int32_t aim_gas_ensemble_ci_sector_solve(
    aim_gas_ensemble_ci_sector *sector,
    const aim_gasscf_state *imported_state,
    int32_t n_act,
    int32_t n_gas,
    const int32_t *gas_norb,
    const int32_t *cum_min,
    const int32_t *cum_max,
    int32_t n_active_electrons,
    int32_t two_spin_S,
    int32_t n_roots,
    const aim_sym_rep *rep,
    int32_t irrep,
    int32_t irrep_component,
    const aim_axial_orbitals *axial,
    int32_t first_active,
    int32_t axial_lambda,
    int32_t axial_parity,
    int32_t axial_reflection,
    int32_t n_initial_vectors,
    const double *initial_vectors,
    const int32_t *initial_labels,
    const int32_t *orb_space_active,
    const double *U_all_ops,
    const double *h_eff,
    const double *eri,
    double residual_tolerance)
{
    if (!sector || n_act < 1 || n_act > AIM_GASSCF_MAX_ACT_ORBITALS || n_gas < 1 ||
        n_gas > AIM_GASSCF_MAX_SPACES || !gas_norb || !cum_min || !cum_max ||
        n_active_electrons < 0 || two_spin_S < 0 || n_roots < 1 || !h_eff || !eri ||
        !isfinite(residual_tolerance) || !(residual_tolerance > 0.0) ||
        ((n_active_electrons + two_spin_S) & 1) != 0 || n_initial_vectors < 0 ||
        (n_initial_vectors > 0 && !initial_vectors) ||
        ((n_active_electrons - two_spin_S) & 1) != 0) return AIM_ERR_ARG;
    memset(sector, 0, sizeof(*sector));
    sector->two_spin_S = two_spin_S;
    sector->n_alpha = (n_active_electrons + two_spin_S) / 2;
    sector->n_beta = (n_active_electrons - two_spin_S) / 2;
    sector->n_roots = n_roots;
    sector->h_eff = h_eff;
    sector->eri = eri;
    if (sector->n_alpha < 0 || sector->n_beta < 0 || sector->n_alpha > n_act || sector->n_beta > n_act)
        return AIM_ERR_UNSUPPORTED;

    sector->setup_failure_stage = "GAS determinant enumeration";
    int32_t rc = aim_gas_enumerate_dets(n_act, n_gas, gas_norb, cum_min, cum_max,
                                        sector->n_alpha, sector->n_beta, AIM_GAS_MAX_DETS,
                                        &sector->det_a, &sector->det_b, &sector->n_det);
    if (rc == AIM_OK) {
        sector->setup_failure_stage = "CI excitation topology construction";
        rc = aim_gas_build_ci_topo(n_act, sector->n_det, sector->det_a, sector->det_b,
                                   two_spin_S, sector->n_beta, &sector->topo);
    }
    if (rc == AIM_OK) {
        sector->setup_failure_stage = "exact total-spin projector construction";
        rc = aim_gas_spin_projector_create(
            n_act, sector->n_det, sector->det_a, sector->det_b, sector->n_alpha, sector->n_beta,
            two_spin_S, 0.0, &sector->spin_projector);
    }
    if (rc == AIM_OK && axial && axial_lambda >= 0) {
        sector->setup_failure_stage = "exact axial CI projector construction";
        if (irrep >= 0 || first_active < 0) rc = AIM_ERR_ARG;
        else rc = aim_axial_ci_create(
            axial, first_active, n_act, sector->n_det, sector->det_a, sector->det_b,
            sector->n_alpha, sector->n_beta, two_spin_S, axial_lambda, axial_parity,
            axial_reflection, &sector->axial_projector);
    } else if (rc == AIM_OK && irrep >= 0) {
        sector->setup_failure_stage = "exact spatial CI projector construction";
        if (!rep || !orb_space_active || !U_all_ops) rc = AIM_ERR_ARG;
        else if (irrep_component >= 0) rc = aim_sym_rep_ci_component_projector_plan_create(
            rep, irrep, irrep_component, n_act, sector->n_det, sector->det_a, sector->det_b,
            orb_space_active, U_all_ops, &sector->spatial_projector);
        else rc = aim_sym_rep_ci_projector_plan_create(
                rep, irrep, n_act, sector->n_det, sector->det_a, sector->det_b,
                orb_space_active, U_all_ops, &sector->spatial_projector);
    }
    size_t root_count = 0u;
    if (rc == AIM_OK && (sector->n_det < 1 || (size_t)n_roots > SIZE_MAX / (size_t)sector->n_det))
        rc = AIM_ERR_RANGE;
    else if (rc == AIM_OK) root_count = (size_t)n_roots * (size_t)sector->n_det;
    if (rc == AIM_OK && root_count > SIZE_MAX / sizeof(double)) rc = AIM_ERR_RANGE;
    if (rc == AIM_OK) {
        sector->setup_failure_stage = "CI root storage allocation";
        sector->diagonal = (double *)malloc((size_t)sector->n_det * sizeof(double));
        sector->energies = (double *)calloc((size_t)n_roots, sizeof(double));
        sector->vectors = (double *)calloc(root_count, sizeof(double));
        sector->residuals = (double *)calloc((size_t)n_roots, sizeof(double));
        sector->ordinals = (int32_t *)calloc((size_t)n_roots, sizeof(int32_t));
        sector->labels = (int32_t *)calloc((size_t)n_roots, sizeof(int32_t));
        sector->overlaps = (double *)calloc((size_t)n_roots, sizeof(double));
        if (!sector->diagonal || !sector->energies || !sector->vectors || !sector->residuals ||
            !sector->ordinals || !sector->labels || !sector->overlaps) rc = AIM_ERR_NOMEM;
    }
    if (rc == AIM_OK) {
        sector->setup_failure_stage = "exact-sector multiroot CI solve";
        aim_gas_ci_build_diag(&sector->topo, sector->det_a, sector->det_b, h_eff, eri, 0.0, 0.0,
                              sector->diagonal);
        int32_t imported_label = 0;
        int32_t solve_initial_count = n_initial_vectors;
        const double *solve_initial_vectors = initial_vectors;
        const int32_t *solve_initial_labels = initial_labels;
        if (solve_initial_count == 0 && imported_state && imported_state->ci_c0 &&
            imported_state->det_a && imported_state->det_b &&
            imported_state->n_act == n_act && imported_state->n_inact == first_active &&
            imported_state->n_gas == n_gas && imported_state->n_det == sector->n_det &&
            imported_state->two_spin_S == two_spin_S &&
            memcmp(imported_state->gas_norb, gas_norb, sizeof(imported_state->gas_norb)) == 0 &&
            memcmp(imported_state->cum_min, cum_min, sizeof(imported_state->cum_min)) == 0 &&
            memcmp(imported_state->cum_max, cum_max, sizeof(imported_state->cum_max)) == 0 &&
            memcmp(imported_state->det_a, sector->det_a, (size_t)sector->n_det * sizeof(uint32_t)) == 0 &&
            memcmp(imported_state->det_b, sector->det_b, (size_t)sector->n_det * sizeof(uint32_t)) == 0) {
            solve_initial_count = 1;
            solve_initial_vectors = imported_state->ci_c0;
            solve_initial_labels = &imported_label;
        }
        aim_gas_ci_multiroot_options options;
        memset(&options, 0, sizeof(options));
        int32_t ci_max_iterations = 0, ci_max_subspace = 0;
        rc = aim_gas_ensemble_ci_solver_limits(sector->n_det, n_roots,
            &ci_max_iterations, &ci_max_subspace);
        if (rc != AIM_OK) return rc;
        options.n_roots = n_roots;
        options.n_initial_vectors = solve_initial_count;
        options.initial_vectors = solve_initial_vectors;
        options.initial_labels = solve_initial_labels;
        options.spin_project = aim_gas_ensemble_ci_spin_project;
        options.diagonal_preconditioner = sector->diagonal;
        options.max_iterations = ci_max_iterations;
        options.max_subspace = ci_max_subspace;
        options.dense_limit = AIM_GASSCF_CI_DENSE_DETERMINANT_LIMIT;
        options.residual_tolerance = residual_tolerance;
        options.projector_tolerance = 1e-9;
        rc = aim_gas_ci_multiroot_solve(
            sector->n_det, aim_gas_ensemble_ci_h_apply, aim_gas_ensemble_ci_sector_project,
            sector, &options, sector->energies, sector->vectors, sector->residuals,
            sector->ordinals, sector->labels, sector->overlaps, &sector->solve_report);
    }
    if (rc == AIM_OK) {
        sector->setup_failure_stage = "exact spin and irrep tangent basis";
        rc = aim_gasscf_projected_basis_create(sector->n_det,
            aim_gas_ensemble_ci_exact_project, sector, 1e-10, &sector->ci_basis);
        if (rc == AIM_OK) {
            sector->ci_rank = aim_gasscf_projected_basis_rank(sector->ci_basis);
            if (sector->ci_rank < sector->n_roots) rc = AIM_ERR_PRECISION;
        }
        if (rc == AIM_OK) {
            const size_t reduced_count = (size_t)sector->ci_rank * (size_t)sector->n_roots;
            double *reduced = (double *)calloc(reduced_count, sizeof(double));
            double *roundtrip = (double *)calloc((size_t)sector->n_det * (size_t)sector->n_roots, sizeof(double));
            if (!reduced || !roundtrip) rc = AIM_ERR_NOMEM;
            if (rc == AIM_OK) rc = aim_gasscf_projected_basis_restrict(sector->ci_basis,
                sector->n_roots, sector->vectors, reduced);
            if (rc == AIM_OK) rc = aim_gasscf_projected_basis_lift(sector->ci_basis,
                sector->n_roots, reduced, roundtrip);
            if (rc == AIM_OK) for (size_t i = 0u; i < (size_t)sector->n_det * (size_t)sector->n_roots; ++i)
                if (fabs(roundtrip[i] - sector->vectors[i]) > 1e-9) { rc = AIM_ERR_PRECISION; break; }
            free(reduced);
            free(roundtrip);
        }
    }
    if (rc == AIM_OK) sector->setup_failure_stage = NULL;
    return rc;
}

typedef struct aim_gas_ensemble_point {
    double *C_mo;
    double *ci_roots;
    double *F_inact_ao;
    double *F_act_ao;
    double *h_eff_active;
    double *eri_active;
    double *J_active_pairs;
    double *gamma1;
    double *gamma_spin;
    double *gamma2;
    double *F_total_mo;
    double *F_generalized_mo;
    double *root_energy;
    double *root_s2;
    double *root_residual;
    double e_inact_vnn;
    double objective_terms; /* |nuclear repulsion| + |one-electron energy| + |two-electron energy|: the size that rounds the objective */
    double e_active_weighted;
    double objective;
    double orbital_symmetry_defect;
    int32_t project_orbitals;
    int32_t orbital_projection_ops;
    int32_t parent_labels_locked;
    int32_t mo_eri_occ_valid;
    int32_t mo_eri_occ_attempted;
    double *mo_eri_occ;       /* E[k, r, p, q] = (pq | rk), k in [0..n_occ-1], r,p,q in [0..n_mo-1] */
    double *F_inact_mo_cache; /* [n_mo * n_mo] */
    double *F_tot_mo_cache;   /* [n_mo * n_mo] */
    aim_gas_sym_orbital_projector *orbital_projector;
} aim_gas_ensemble_point;

typedef struct aim_gas_ensemble_joint_work {
    aim_ctx *ctx;
    const aim_wfn *proto;
    const aim_gasscf_ensemble_spec *ensemble_spec;
    const aim_gasscf_state_request *requests;
    const aim_gas_ensemble_resolved_request *resolved;
    const int32_t *request_sector;
    const int32_t *request_root;
    aim_gas_ensemble_shared *shared;
    aim_gas_ensemble_ci_sector *sectors;
    int32_t n_sector;
    aim_gas_ensemble_ci_symmetry_block *ci_symmetry_blocks;
    int32_t n_ci_symmetry_blocks;
    int32_t ci_root_representation_initialized;
    size_t n_pair;
    size_t n_pair_reduced;
    int32_t *pair_p;
    int32_t *pair_q;
    int32_t n_variable;
    int32_t n_variable_reduced;
    size_t n_root_total;
    size_t n_ci_total;
    size_t n_ci_tangent;
    size_t n_ci_tangent_reduced;
    aim_gasscf_projected_basis *orbital_basis;
    int32_t *state_symmetry_group_index;
    int32_t n_state_symmetry_ops;
    int32_t symmetry_locked;
    double state_symmetry_defect;
    char state_symmetry_group[16];
    int32_t n_projected_tangent;
    int32_t diagnostics_enabled;
    int64_t progress_t0_ns; /* when the optimization began (the time of the progress lines) */
    int32_t diagnostic_preconditioner_building;
    size_t diagnostic_preconditioner_rebuilds;
    size_t diagnostic_evaluate_calls;
    size_t diagnostic_retract_calls;
    size_t diagnostic_hvp_calls;
    size_t diagnostic_preconditioner_hvp_calls;
    double diagnostic_hvp_seconds;
    double diagnostic_preconditioner_hvp_seconds;
    aim_gas_ensemble_point point_a;
    aim_gas_ensemble_point point_b;
    aim_gas_ensemble_point *current;
    aim_gas_ensemble_point *trial;
    int32_t trial_active;
    int32_t trial_evaluated;
    int32_t require_symmetry_restored;
    int32_t require_minimum_certificate;
    int32_t soft_minimum_certificate;
    double *hvp_ambient_scratch;
    double *hvp_out_scratch;
    double gradient_tolerance;
    double residual_tolerance;
    int32_t max_iterations;
    char diagnostic_stage[72];
    int32_t diagnostic_status;
    double diagnostic_value;
    double diagnostic_scale;
} aim_gas_ensemble_joint_work;

static int32_t aim_gas_ensemble_ci_same_determinant_basis(
    const aim_gas_ensemble_ci_sector *a, const aim_gas_ensemble_ci_sector *b)
{
    return a && b && a->two_spin_S == b->two_spin_S && a->n_alpha == b->n_alpha &&
        a->n_beta == b->n_beta && a->n_det == b->n_det && a->n_det > 0 &&
        a->det_a && b->det_a && a->det_b && b->det_b &&
        memcmp(a->det_a, b->det_a, (size_t)a->n_det * sizeof(uint32_t)) == 0 &&
        memcmp(a->det_b, b->det_b, (size_t)a->n_det * sizeof(uint32_t)) == 0;
}

static void aim_gas_ensemble_ci_symmetry_block_free(aim_gas_ensemble_ci_symmetry_block *block)
{
    if (!block) return;
    if (block->action) for (int32_t op = 0; op < block->n_ops; ++op)
        aim_sym_det_action_plan_destroy(block->action[op]);
    free(block->action);
    free(block->sector_index);
    free(block->root_index);
    free(block->weights);
    free(block->R_all);
    if (block->component_intersections) for (int32_t i = 0; i < block->n_component_intersections; ++i) {
        aim_gas_ensemble_ci_component_intersection *intersection = &block->component_intersections[i];
        free(intersection->coordinate_root);
        free(intersection->coordinate_component);
        free(intersection->small_projector);
        free(intersection->group_coefficients);
        aim_sym_rep_ci_projector_plan_destroy(intersection->parent_irrep_projector);
    }
    free(block->component_intersections);
    aim_gasscf_stiefel_cache_destroy(block->positive_cache);
    aim_gasscf_stiefel_cache_destroy(block->zero_cache);
    memset(block, 0, sizeof(*block));
}

static void aim_gas_ensemble_ci_symmetry_blocks_free(aim_gas_ensemble_joint_work *work)
{
    if (!work || !work->ci_symmetry_blocks) return;
    for (int32_t b = 0; b < work->n_ci_symmetry_blocks; ++b) {
        const aim_gas_ensemble_ci_symmetry_block *block = &work->ci_symmetry_blocks[b];
        int64_t ph = 0, pm = 0, pv = 0, px = 0, zh = 0, zm = 0, zv = 0, zx = 0;
        aim_gasscf_stiefel_cache_counters(block->positive_cache, &ph, &pm, &pv, &px);
        aim_gasscf_stiefel_cache_counters(block->zero_cache, &zh, &zm, &zv, &zx);
        if (work->diagnostics_enabled || pv + px + zv + zx > 0) {
            fprintf(stderr, "gasscf-joint stiefel-cache: block %d positive hits=%lld misses=%lld verified=%lld mismatches=%lld; "
                "zero-weight hits=%lld misses=%lld verified=%lld mismatches=%lld\n", (int)b,
                (long long)ph, (long long)pm, (long long)pv, (long long)px,
                (long long)zh, (long long)zm, (long long)zv, (long long)zx);
            fflush(stderr);
        }
        aim_gas_ensemble_ci_symmetry_block_free(&work->ci_symmetry_blocks[b]);
    }
    free(work->ci_symmetry_blocks);
    work->ci_symmetry_blocks = NULL;
    work->n_ci_symmetry_blocks = 0;
    work->ci_root_representation_initialized = 0;
}

static void aim_gas_ensemble_note_failure(
    aim_gas_ensemble_joint_work *work, const char *stage, int32_t status,
    double value, double scale);

static int32_t aim_gas_ensemble_validate_labelled_sector_actions(aim_gas_ensemble_joint_work *work)
{
    if (!work || !work->shared || !work->sectors || work->n_sector < 1) return AIM_ERR_ARG;
    if (work->shared->exact_axial || work->shared->n_ops < 1) return AIM_OK;
    const size_t n2 = (size_t)work->shared->n_active * (size_t)work->shared->n_active;
    int32_t rc = AIM_OK;
    for (int32_t s = 0; s < work->n_sector && rc == AIM_OK; ++s) {
        const aim_gas_ensemble_ci_sector *sector = &work->sectors[s];
        if (sector->irrep < 0) continue;
        int duplicate_basis = 0;
        for (int32_t prior = 0; prior < s; ++prior)
            if (work->sectors[prior].irrep >= 0 &&
                aim_gas_ensemble_ci_same_determinant_basis(sector, &work->sectors[prior])) {
                duplicate_basis = 1;
                break;
            }
        if (duplicate_basis) continue;
        for (int32_t op = 0; op < work->shared->n_ops && rc == AIM_OK; ++op) {
            aim_sym_det_action_plan *plan = NULL;
            char reason[96] = {0};
            rc = aim_sym_det_action_plan_create_diagnostic(work->shared->n_active, sector->n_det,
                sector->det_a, sector->det_b, work->shared->orb_space_active,
                work->shared->U_all_ops + (size_t)op * n2,
                work->shared->stabilizer_view.action_tolerance, &plan, reason, sizeof(reason));
            aim_sym_det_action_plan_destroy(plan);
            if (rc != AIM_OK) {
                const int32_t parent_op = work->shared->stabilizer_view.sym_operation_index
                    ? work->shared->stabilizer_view.sym_operation_index[op] : -1;
                char stage[128];
                const int prefix_length = snprintf(stage, sizeof(stage),
                    "labelled sector %d action op %d/%d parent %d: ",
                    (int)s, (int)op, (int)work->shared->n_ops, (int)parent_op);
                if (prefix_length < 0) {
                    stage[0] = '\0';
                } else {
                    size_t used = (size_t)prefix_length;
                    if (used >= sizeof(stage)) used = sizeof(stage) - 1u;
                    const char *reason_text = reason[0] ? reason : "exact determinant closure failed";
                    size_t reason_length = strlen(reason_text);
                    const size_t available = sizeof(stage) - used - 1u;
                    if (reason_length > available) reason_length = available;
                    memcpy(stage + used, reason_text, reason_length);
                    stage[used + reason_length] = '\0';
                }
                aim_gas_ensemble_note_failure(work, stage, rc, (double)sector->n_det,
                    (double)work->shared->n_active);
            }
        }
    }
    return rc;
}

static int32_t aim_gas_ensemble_ci_symmetry_blocks_create(aim_gas_ensemble_joint_work *work)
{
    if (!work || !work->shared || !work->sectors || work->n_sector < 1) return AIM_ERR_ARG;
    if (work->shared->exact_axial || work->shared->n_ops < 1 || !work->shared->U_all_ops)
        return AIM_OK;
    int32_t labelled_rc = aim_gas_ensemble_validate_labelled_sector_actions(work);
    if (labelled_rc != AIM_OK) return labelled_rc;
    uint8_t *assigned = (uint8_t *)calloc((size_t)work->n_sector, sizeof(uint8_t));
    aim_gas_ensemble_ci_symmetry_block *blocks = (aim_gas_ensemble_ci_symmetry_block *)
        calloc((size_t)work->n_sector, sizeof(*blocks));
    if (!assigned || !blocks) { free(assigned); free(blocks); return AIM_ERR_NOMEM; }
    int32_t n_block = 0;
    int32_t rc = AIM_OK;
    for (int32_t b = 0; b < work->n_sector && rc == AIM_OK; ++b) {
        const aim_gas_ensemble_ci_sector *base = &work->sectors[b];
        if (assigned[b] || !(base->block_weight > 0.0)) continue;
        size_t n_columns = 0u;
        for (int32_t s = b; s < work->n_sector; ++s) {
            const aim_gas_ensemble_ci_sector *sector = &work->sectors[s];
            if (!(sector->block_weight > 0.0) ||
                !aim_gas_ensemble_ci_same_determinant_basis(base, sector)) continue;
            if (!sector->global_weights) { rc = AIM_ERR_PRECISION; break; }
            for (int32_t r = 0; r < sector->n_roots; ++r) {
                const double weight = sector->global_weights[r];
                if (!isfinite(weight) || weight < 0.0) { rc = AIM_ERR_RANGE; break; }
                if (weight > 0.0) {
                    if (n_columns == SIZE_MAX) { rc = AIM_ERR_RANGE; break; }
                    ++n_columns;
                }
            }
            if (rc != AIM_OK) break;
        }
        if (rc != AIM_OK) break;
        if (n_columns < 1u || n_columns > (size_t)INT32_MAX) { rc = AIM_ERR_RANGE; break; }
        aim_gas_ensemble_ci_symmetry_block *block = &blocks[n_block];
        block->n_det = base->n_det;
        block->n_columns = (int32_t)n_columns;
        block->n_ops = work->shared->n_ops;
        const size_t ncol = n_columns;
        if (ncol > SIZE_MAX / ncol || (size_t)block->n_ops > SIZE_MAX / (ncol * ncol) ||
            ncol > SIZE_MAX / (size_t)block->n_det ||
            ncol * (size_t)block->n_det > SIZE_MAX / sizeof(double) ||
            ncol > SIZE_MAX / sizeof(int32_t) || ncol > SIZE_MAX / sizeof(double) ||
            (size_t)block->n_ops * ncol * ncol > SIZE_MAX / sizeof(double)) {
            rc = AIM_ERR_RANGE;
            break;
        }
        block->sector_index = (int32_t *)calloc(ncol, sizeof(int32_t));
        block->root_index = (int32_t *)calloc(ncol, sizeof(int32_t));
        block->weights = (double *)calloc(ncol, sizeof(double));
        block->action = (aim_sym_det_action_plan **)calloc((size_t)block->n_ops,
            sizeof(aim_sym_det_action_plan *));
        const size_t R_count = (size_t)block->n_ops * ncol * ncol;
        block->R_all = (double *)calloc(R_count, sizeof(double));
        if (!block->sector_index || !block->root_index || !block->weights ||
            !block->action || !block->R_all) { rc = AIM_ERR_NOMEM; break; }
        block->positive_cache = aim_gasscf_stiefel_cache_create(); /* NULL (no memory) is a call without a cache */
        block->zero_cache = aim_gasscf_stiefel_cache_create();
        size_t column = 0u;
        for (int32_t s = b; s < work->n_sector; ++s) {
            aim_gas_ensemble_ci_sector *sector = &work->sectors[s];
            if (!(sector->block_weight > 0.0) ||
                !aim_gas_ensemble_ci_same_determinant_basis(base, sector)) continue;
            int has_positive_root = 0;
            for (int32_t r = 0; r < sector->n_roots; ++r) {
                if (!sector->global_weights || !isfinite(sector->global_weights[r]) ||
                    sector->global_weights[r] < 0.0) { rc = AIM_ERR_RANGE; break; }
                if (!(sector->global_weights[r] > 0.0)) continue;
                block->sector_index[column] = s;
                block->root_index[column] = r;
                block->weights[column] = sector->global_weights[r];
                ++column;
                has_positive_root = 1;
            }
            if (rc != AIM_OK) break;
            if (has_positive_root) assigned[s] = 1u;
        }
        if (rc != AIM_OK) break;
        if (column != n_columns) { rc = AIM_ERR_PRECISION; break; }
        const size_t n2 = (size_t)work->shared->n_active * (size_t)work->shared->n_active;
        for (int32_t op = 0; op < block->n_ops && rc == AIM_OK; ++op) {
            char reason[64];
            rc = aim_sym_det_action_plan_create_diagnostic(work->shared->n_active, block->n_det,
                base->det_a, base->det_b, work->shared->orb_space_active,
                work->shared->U_all_ops + (size_t)op * n2,
                work->shared->stabilizer_view.action_tolerance, &block->action[op],
                reason, sizeof(reason));
            if (rc != AIM_OK) {
                char stage[96];
                const int32_t parent_op = work->shared->stabilizer_view.sym_operation_index
                    ? work->shared->stabilizer_view.sym_operation_index[op] : -1;
                snprintf(stage, sizeof(stage), "CI op %d/%d parent %d: %.46s",
                    (int)op, (int)block->n_ops, (int)parent_op,
                    reason[0] ? reason : "unknown determinant-action rejection");
                aim_gas_ensemble_note_failure(work, stage, rc,
                    (double)block->n_det, (double)work->shared->n_active);
            }
        }
        if (rc == AIM_OK) ++n_block;
    }
    free(assigned);
    if (rc != AIM_OK) {
        for (int32_t b = 0; b < work->n_sector; ++b)
            aim_gas_ensemble_ci_symmetry_block_free(&blocks[b]);
        free(blocks);
        return rc;
    }
    work->ci_symmetry_blocks = blocks;
    work->n_ci_symmetry_blocks = n_block;
    return AIM_OK;
}

static int32_t aim_gas_ensemble_ci_symmetry_action(
    void *context, int32_t op, int32_t n_det, int32_t n_roots,
    const double *input, double *output)
{
    aim_gas_ensemble_ci_symmetry_block *block = (aim_gas_ensemble_ci_symmetry_block *)context;
    if (!block || op < 0 || op >= block->n_ops || n_det != block->n_det ||
        n_roots != block->n_columns || !block->action || !block->action[op]) return AIM_ERR_ARG;
    return aim_sym_det_action_plan_apply(block->action[op], n_roots, input, output);
}

static int32_t aim_gas_ensemble_ci_symmetry_pack(
    const aim_gas_ensemble_joint_work *work,
    const aim_gas_ensemble_point *point,
    const aim_gas_ensemble_ci_symmetry_block *block,
    double *root_major_out)
{
    if (!work || !point || !block || !root_major_out || block->n_det < 1 || block->n_columns < 1)
        return AIM_ERR_ARG;
    for (int32_t r = 0; r < block->n_columns; ++r) {
        const int32_t b = block->sector_index[r], root = block->root_index[r];
        if (b < 0 || b >= work->n_sector || root < 0 || root >= work->sectors[b].n_roots)
            return AIM_ERR_PRECISION;
        const aim_gas_ensemble_ci_sector *sector = &work->sectors[b];
        memcpy(root_major_out + (size_t)r * (size_t)block->n_det,
            point->ci_roots + sector->ci_offset + (size_t)root * (size_t)block->n_det,
            (size_t)block->n_det * sizeof(double));
    }
    return AIM_OK;
}

static int32_t aim_gas_ensemble_ci_root_representation_defects(
    aim_gas_ensemble_joint_work *work,
    const aim_gas_ensemble_point *point,
    double *operation_defect_out,
    int32_t initialize)
{
    if (!work || !point || !operation_defect_out || !work->shared || work->shared->n_ops < 1)
        return AIM_ERR_ARG;
    for (int32_t op = 0; op < work->shared->n_ops; ++op) operation_defect_out[op] = 0.0;
    for (int32_t b = 0; b < work->n_ci_symmetry_blocks; ++b) {
        aim_gas_ensemble_ci_symmetry_block *block = &work->ci_symmetry_blocks[b];
        const size_t count = (size_t)block->n_det * (size_t)block->n_columns;
        const size_t matrix_count = (size_t)block->n_columns * (size_t)block->n_columns;
        double *roots = (double *)calloc(count, sizeof(double));
        double *R_current = initialize ? block->R_all : (double *)calloc(
            (size_t)block->n_ops * matrix_count, sizeof(double));
        double *local_defect = (double *)calloc((size_t)block->n_ops, sizeof(double));
        if (!roots || !R_current || !local_defect) {
            free(roots); if (!initialize) free(R_current); free(local_defect); return AIM_ERR_NOMEM;
        }
        int32_t rc = aim_gas_ensemble_ci_symmetry_pack(work, point, block, roots);
        if (rc == AIM_OK) rc = aim_gasscf_ci_root_representation(block->n_det, block->n_columns,
            block->n_ops, roots, block->weights, aim_gas_ensemble_ci_symmetry_action,
            block, R_current, local_defect);
        if (rc == AIM_OK) for (int32_t op = 0; op < block->n_ops; ++op) {
            if (!initialize) {
                int selected = 0;
                for (int32_t q = 0; q < work->n_state_symmetry_ops; ++q)
                    if (work->state_symmetry_group_index[q] == op) { selected = 1; break; }
                if (!selected) continue;
                const double *R0 = block->R_all + (size_t)op * matrix_count;
                const double *R1 = R_current + (size_t)op * matrix_count;
                for (size_t k = 0u; k < matrix_count; ++k)
                    local_defect[op] = fmax(local_defect[op], fabs(R1[k] - R0[k]));
            }
            operation_defect_out[op] = fmax(operation_defect_out[op], local_defect[op]);
        }
        free(roots); if (!initialize) free(R_current); free(local_defect);
        if (rc != AIM_OK) return rc;
    }
    return AIM_OK;
}

static int32_t aim_gas_ensemble_ci_root_representation_group_check(
    const aim_gas_ensemble_joint_work *work)
{
    if (!work || !work->shared || !work->shared->stabilizer_view.multiplication_table ||
        work->n_state_symmetry_ops < 1) return AIM_ERR_ARG;
    const int32_t n_ops = work->shared->n_ops;
    for (int32_t b = 0; b < work->n_ci_symmetry_blocks; ++b) {
        const aim_gas_ensemble_ci_symmetry_block *block = &work->ci_symmetry_blocks[b];
        const size_t nroot = (size_t)block->n_columns;
        const size_t n2 = nroot * nroot;
        for (int32_t i = 0; i < work->n_state_symmetry_ops; ++i) {
            const int32_t op_i = work->state_symmetry_group_index[i];
            for (int32_t j = 0; j < work->n_state_symmetry_ops; ++j) {
                const int32_t op_j = work->state_symmetry_group_index[j];
                const int32_t op_product = work->shared->stabilizer_view.multiplication_table[
                    (size_t)op_i * (size_t)n_ops + (size_t)op_j];
                int included = 0;
                for (int32_t k = 0; k < work->n_state_symmetry_ops; ++k)
                    if (work->state_symmetry_group_index[k] == op_product) { included = 1; break; }
                if (!included || op_product < 0 || op_product >= block->n_ops) return AIM_ERR_PRECISION;
                const double *Ri = block->R_all + (size_t)op_i * n2;
                const double *Rj = block->R_all + (size_t)op_j * n2;
                const double *Rp = block->R_all + (size_t)op_product * n2;
                double defect = 0.0;
                for (int32_t r = 0; r < block->n_columns; ++r)
                    for (int32_t c = 0; c < block->n_columns; ++c) {
                        double value = 0.0;
                        for (int32_t k = 0; k < block->n_columns; ++k)
                            value += Ri[(size_t)r * nroot + (size_t)k] *
                                     Rj[(size_t)k * nroot + (size_t)c];
                        defect = fmax(defect, fabs(value - Rp[(size_t)r * nroot + (size_t)c]));
                    }
                if (!isfinite(defect) || defect > work->shared->stabilizer_view.action_tolerance)
                    return AIM_ERR_PRECISION;
            }
        }
    }
    return AIM_OK;
}

static int32_t aim_gas_ensemble_ci_intertwiner_project(
    aim_gas_ensemble_joint_work *work,
    const aim_gas_ensemble_point *point,
    double *vector)
{
    if (!work || !point || !vector) return AIM_ERR_ARG;
    if (work->shared->exact_axial || work->n_ci_symmetry_blocks == 0) return AIM_OK;
    if (!work->ci_root_representation_initialized) return AIM_ERR_PRECISION;
    for (int32_t b = 0; b < work->n_ci_symmetry_blocks; ++b) {
        aim_gas_ensemble_ci_symmetry_block *block = &work->ci_symmetry_blocks[b];
        const size_t count = (size_t)block->n_det * (size_t)block->n_columns;
        double *input = (double *)calloc(count, sizeof(double));
        double *output = (double *)calloc(count, sizeof(double));
        if (!input || !output) { free(input); free(output); return AIM_ERR_NOMEM; }
        for (int32_t r = 0; r < block->n_columns; ++r) {
            const int32_t s = block->sector_index[r], root = block->root_index[r];
            if (s < 0 || s >= work->n_sector || root < 0 || root >= work->sectors[s].n_roots) {
                free(input); free(output); return AIM_ERR_PRECISION;
            }
            const aim_gas_ensemble_ci_sector *sector = &work->sectors[s];
            const size_t offset = work->n_pair + sector->tangent_offset +
                (size_t)root * (size_t)block->n_det;
            memcpy(input + (size_t)r * (size_t)block->n_det, vector + offset,
                (size_t)block->n_det * sizeof(double));
        }
        int32_t rc = aim_gasscf_ci_intertwiner_project(block->n_det, block->n_columns,
            block->n_ops, work->state_symmetry_group_index, work->n_state_symmetry_ops,
            block->R_all, aim_gas_ensemble_ci_symmetry_action, block, input, output);
        if (rc == AIM_OK) for (int32_t r = 0; r < block->n_columns; ++r) {
            const int32_t s = block->sector_index[r], root = block->root_index[r];
            const aim_gas_ensemble_ci_sector *sector = &work->sectors[s];
            const size_t offset = work->n_pair + sector->tangent_offset +
                (size_t)root * (size_t)block->n_det;
            memcpy(vector + offset, output + (size_t)r * (size_t)block->n_det,
                (size_t)block->n_det * sizeof(double));
        }
        free(input); free(output);
        if (rc != AIM_OK) return rc;
    }
    return AIM_OK;
}

typedef struct aim_gas_ensemble_ci_positive_project_context {
    aim_gas_ensemble_joint_work *work;
    const aim_gas_ensemble_point *point;
    const aim_gas_ensemble_ci_symmetry_block *block;
} aim_gas_ensemble_ci_positive_project_context;

static int32_t aim_gas_ensemble_ci_group_algebra_solve(
    int32_t n_ops,
    int32_t dimension,
    const double *gamma_all,
    const double *component_operator,
    double tolerance,
    double *coefficients_out)
{
    if (n_ops < 1 || dimension < 1 || !gamma_all || !component_operator ||
        !(tolerance > 0.0) || !coefficients_out) return AIM_ERR_ARG;
    const size_t n = (size_t)n_ops, d = (size_t)dimension;
    if (n > SIZE_MAX / n || n * n > SIZE_MAX / sizeof(double) ||
        d > SIZE_MAX / d || d * d > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    double *gram = (double *)calloc(n * n, sizeof(double));
    double *eigenvalues = (double *)calloc(n, sizeof(double));
    double *eigenvectors = (double *)calloc(n * n, sizeof(double));
    double *rhs = (double *)calloc(n, sizeof(double));
    if (!gram || !eigenvalues || !eigenvectors || !rhs) {
        free(gram); free(eigenvalues); free(eigenvectors); free(rhs);
        return AIM_ERR_NOMEM;
    }
    double matrix_norm2 = 0.0, rhs_norm2 = 0.0;
    for (size_t i = 0u; i < d * d; ++i) matrix_norm2 += component_operator[i] * component_operator[i];
    for (int32_t g = 0; g < n_ops; ++g) {
        const double *gamma_g = gamma_all + (size_t)g * d * d;
        for (size_t i = 0u; i < d * d; ++i) rhs[g] += gamma_g[i] * component_operator[i];
        rhs_norm2 += rhs[g] * rhs[g];
        for (int32_t h = 0; h <= g; ++h) {
            const double *gamma_h = gamma_all + (size_t)h * d * d;
            double value = 0.0;
            for (size_t i = 0u; i < d * d; ++i) value += gamma_g[i] * gamma_h[i];
            gram[(size_t)g * n + (size_t)h] = value;
            gram[(size_t)h * n + (size_t)g] = value;
        }
    }
    int32_t rc = (!isfinite(matrix_norm2) || !isfinite(rhs_norm2) || matrix_norm2 < 0.0 || rhs_norm2 < 0.0)
        ? AIM_ERR_PRECISION : aim_dsyev(n_ops, gram, eigenvalues, eigenvectors);
    double largest = 0.0;
    if (rc == AIM_OK) for (int32_t k = 0; k < n_ops; ++k) {
        if (!isfinite(eigenvalues[k])) { rc = AIM_ERR_PRECISION; break; }
        largest = fmax(largest, eigenvalues[k]);
    }
    if (rc == AIM_OK && !(largest > 0.0)) rc = AIM_ERR_PRECISION;
    memset(coefficients_out, 0, n * sizeof(double));
    if (rc == AIM_OK) {
        const double cutoff = 512.0 * DBL_EPSILON * (double)n_ops * largest;
        const double null_tolerance = tolerance * fmax(1.0, sqrt(rhs_norm2));
        for (int32_t k = 0; k < n_ops && rc == AIM_OK; ++k) {
            const double eigenvalue = eigenvalues[k];
            if (eigenvalue < -cutoff) { rc = AIM_ERR_PRECISION; break; }
            double component = 0.0;
            for (int32_t g = 0; g < n_ops; ++g)
                component += eigenvectors[(size_t)g * n + (size_t)k] * rhs[g];
            if (!isfinite(component)) { rc = AIM_ERR_PRECISION; break; }
            if (eigenvalue <= cutoff) {
                if (fabs(component) > null_tolerance) rc = AIM_ERR_PRECISION;
                continue;
            }
            const double multiplier = component / eigenvalue;
            if (!isfinite(multiplier)) { rc = AIM_ERR_PRECISION; break; }
            for (int32_t g = 0; g < n_ops; ++g)
                coefficients_out[g] += eigenvectors[(size_t)g * n + (size_t)k] * multiplier;
        }
    }
    if (rc == AIM_OK) {
        double residual2 = 0.0;
        for (size_t i = 0u; i < d * d; ++i) {
            double represented = 0.0;
            for (int32_t g = 0; g < n_ops; ++g)
                represented += coefficients_out[g] * gamma_all[(size_t)g * d * d + i];
            const double residual = represented - component_operator[i];
            residual2 += residual * residual;
        }
        if (!isfinite(residual2) || residual2 < 0.0 ||
            sqrt(residual2) > tolerance * fmax(1.0, sqrt(matrix_norm2))) rc = AIM_ERR_PRECISION;
    }
    if (rc != AIM_OK) memset(coefficients_out, 0, n * sizeof(double));
    free(gram); free(eigenvalues); free(eigenvectors); free(rhs);
    return rc;
}

static int32_t aim_gas_ensemble_ci_component_intersection_prepare(
    aim_gas_ensemble_joint_work *work,
    aim_gas_ensemble_ci_symmetry_block *block)
{
    if (!work || !work->shared || !block || !work->shared->rep ||
        work->n_state_symmetry_ops < 1 || block->n_columns < 1) return AIM_ERR_ARG;
    if (block->component_intersection_ready) return AIM_OK;
    const int32_t n_irrep = aim_sym_rep_n_irrep(work->shared->rep);
    if (n_irrep < 1) return AIM_ERR_UNSUPPORTED;
    aim_gas_ensemble_ci_component_intersection *intersections =
        (aim_gas_ensemble_ci_component_intersection *)calloc((size_t)n_irrep, sizeof(*intersections));
    if (!intersections) return AIM_ERR_NOMEM;
    int32_t rc = AIM_OK;
    const size_t nroot = (size_t)block->n_columns;
    for (int32_t irrep = 0; irrep < n_irrep && rc == AIM_OK; ++irrep) {
        const int32_t dimension = aim_sym_rep_irrep_dim(work->shared->rep, irrep);
        if (dimension < 1) { rc = AIM_ERR_PRECISION; break; }
        size_t coordinate_count = 0u;
        for (int32_t r = 0; r < block->n_columns; ++r) {
            const int32_t s = block->sector_index[r];
            if (s < 0 || s >= work->n_sector) { rc = AIM_ERR_PRECISION; break; }
            const aim_gas_ensemble_ci_sector *sector = &work->sectors[s];
            if (sector->irrep >= n_irrep || sector->irrep < -1 || sector->irrep_component < -1 ||
                (sector->irrep >= 0 && sector->irrep_component >=
                    aim_sym_rep_irrep_dim(work->shared->rep, sector->irrep))) {
                rc = AIM_ERR_PRECISION;
                break;
            }
            if (sector->irrep >= 0 && sector->irrep != irrep) continue;
            const size_t add = sector->irrep_component < 0 ? (size_t)dimension : 1u;
            if (coordinate_count > SIZE_MAX - add) { rc = AIM_ERR_RANGE; break; }
            coordinate_count += add;
        }
        if (rc != AIM_OK || coordinate_count == 0u) continue;
        if (coordinate_count > (size_t)INT32_MAX ||
            coordinate_count > SIZE_MAX / coordinate_count ||
            coordinate_count * coordinate_count > SIZE_MAX / sizeof(double)) {
            rc = AIM_ERR_RANGE;
            break;
        }
        aim_gas_ensemble_ci_component_intersection *intersection = &intersections[irrep];
        intersection->irrep = irrep;
        intersection->dimension = dimension;
        intersection->n_coordinate = (int32_t)coordinate_count;
        intersection->coordinate_root = (int32_t *)calloc(coordinate_count, sizeof(int32_t));
        intersection->coordinate_component = (int32_t *)calloc(coordinate_count, sizeof(int32_t));
        intersection->small_projector = (double *)calloc(coordinate_count * coordinate_count, sizeof(double));
        double *matrix = (double *)calloc(coordinate_count * coordinate_count, sizeof(double));
        double *eigenvalues = (double *)calloc(coordinate_count, sizeof(double));
        double *eigenvectors = (double *)calloc(coordinate_count * coordinate_count, sizeof(double));
        const size_t dimension_size = (size_t)dimension;
        size_t gamma_count = 0u;
        if (dimension_size > SIZE_MAX / dimension_size ||
            (size_t)block->n_ops > SIZE_MAX / (dimension_size * dimension_size)) rc = AIM_ERR_RANGE;
        if (rc == AIM_OK) gamma_count = (size_t)block->n_ops * dimension_size * dimension_size;
        if (rc == AIM_OK && gamma_count > SIZE_MAX / sizeof(double)) rc = AIM_ERR_RANGE;
        double *gamma_all = rc == AIM_OK ? (double *)calloc(gamma_count, sizeof(double)) : NULL;
        if (!intersection->coordinate_root || !intersection->coordinate_component ||
            !intersection->small_projector || !matrix || !eigenvalues || !eigenvectors || !gamma_all) {
            if (rc == AIM_OK) rc = AIM_ERR_NOMEM;
            free(matrix); free(eigenvalues); free(eigenvectors); free(gamma_all);
            break;
        }
        size_t coordinate = 0u;
        for (int32_t r = 0; r < block->n_columns && rc == AIM_OK; ++r) {
            const aim_gas_ensemble_ci_sector *sector = &work->sectors[block->sector_index[r]];
            if (sector->irrep >= 0 && sector->irrep != irrep) continue;
            if (sector->irrep_component < 0) {
                for (int32_t component = 0; component < dimension; ++component) {
                    intersection->coordinate_root[coordinate] = r;
                    intersection->coordinate_component[coordinate] = component;
                    ++coordinate;
                }
            } else {
                intersection->coordinate_root[coordinate] = r;
                intersection->coordinate_component[coordinate] = sector->irrep_component;
                ++coordinate;
            }
        }
        if (rc == AIM_OK && coordinate != coordinate_count) rc = AIM_ERR_PRECISION;
        for (int32_t op = 0; op < block->n_ops && rc == AIM_OK; ++op)
            rc = aim_sym_rep_irrep_matrix(work->shared->rep, irrep, op,
                gamma_all + (size_t)op * (size_t)dimension * (size_t)dimension);
        for (int32_t selected = 0; selected < work->n_state_symmetry_ops && rc == AIM_OK; ++selected) {
            const int32_t op = work->state_symmetry_group_index[selected];
            if (op < 0 || op >= block->n_ops) { rc = AIM_ERR_PRECISION; break; }
            const double *gamma = gamma_all + (size_t)op * (size_t)dimension * (size_t)dimension;
            const double *R = block->R_all + (size_t)op * nroot * nroot;
            for (size_t i = 0u; i < coordinate_count; ++i)
                for (size_t j = 0u; j < coordinate_count; ++j) {
                    const int32_t mu = intersection->coordinate_component[i];
                    const int32_t nu = intersection->coordinate_component[j];
                    const int32_t root_i = intersection->coordinate_root[i];
                    const int32_t root_j = intersection->coordinate_root[j];
                    matrix[i * coordinate_count + j] += gamma[(size_t)mu * (size_t)dimension + (size_t)nu] *
                        R[(size_t)root_i * nroot + (size_t)root_j] /
                        (double)work->n_state_symmetry_ops;
                }
        }
        double symmetry_defect = 0.0, matrix_scale = 1.0;
        if (rc == AIM_OK) for (size_t i = 0u; i < coordinate_count; ++i)
            for (size_t j = 0u; j < coordinate_count; ++j) {
                if (!isfinite(matrix[i * coordinate_count + j])) { rc = AIM_ERR_PRECISION; break; }
                matrix_scale = fmax(matrix_scale, fabs(matrix[i * coordinate_count + j]));
                if (j > i) {
                    symmetry_defect = fmax(symmetry_defect,
                        fabs(matrix[i * coordinate_count + j] - matrix[j * coordinate_count + i]));
                    const double midpoint = 0.5 * (matrix[i * coordinate_count + j] +
                        matrix[j * coordinate_count + i]);
                    matrix[i * coordinate_count + j] = midpoint;
                    matrix[j * coordinate_count + i] = midpoint;
                }
            }
        const double construction_bound = 128.0 * DBL_EPSILON *
            (double)work->n_state_symmetry_ops * (double)coordinate_count * matrix_scale;
        if (rc == AIM_OK && (!isfinite(symmetry_defect) || symmetry_defect > 8.0 * construction_bound))
            rc = AIM_ERR_PRECISION;
        if (rc == AIM_OK) rc = aim_dsyev((int32_t)coordinate_count,
            matrix, eigenvalues, eigenvectors);
        double eigen_residual = 0.0;
        if (rc == AIM_OK) for (size_t k = 0u; k < coordinate_count; ++k) {
            double residual2 = 0.0;
            for (size_t i = 0u; i < coordinate_count; ++i) {
                double value = 0.0;
                for (size_t j = 0u; j < coordinate_count; ++j)
                    value += matrix[i * coordinate_count + j] * eigenvectors[j * coordinate_count + k];
                const double residual = value - eigenvalues[k] * eigenvectors[i * coordinate_count + k];
                residual2 += residual * residual;
            }
            if (!isfinite(residual2) || residual2 < 0.0) { rc = AIM_ERR_PRECISION; break; }
            eigen_residual = fmax(eigen_residual, sqrt(residual2));
        }
        const double unit_bound = 512.0 * DBL_EPSILON * (double)coordinate_count +
            8.0 * eigen_residual + 4.0 * symmetry_defect + 8.0 * construction_bound;
        const double ambiguous_gap = 16.0 * sqrt(DBL_EPSILON);
        int32_t projector_rank = 0;
        if (rc == AIM_OK) for (size_t k = 0u; k < coordinate_count; ++k) {
            const double value = eigenvalues[k];
            if (!isfinite(value) || value < -unit_bound || value > 1.0 + unit_bound) {
                rc = AIM_ERR_PRECISION;
                break;
            }
            const double gap = fabs(1.0 - value);
            if (gap <= unit_bound) {
                ++projector_rank;
                for (size_t i = 0u; i < coordinate_count; ++i)
                    for (size_t j = 0u; j < coordinate_count; ++j)
                        intersection->small_projector[i * coordinate_count + j] +=
                            eigenvectors[i * coordinate_count + k] * eigenvectors[j * coordinate_count + k];
            } else if (gap < ambiguous_gap) {
                rc = AIM_ERR_PRECISION;
                break;
            }
        }
        if (rc == AIM_OK && projector_rank > 0) {
            const aim_gas_ensemble_ci_sector *base = &work->sectors[block->sector_index[0]];
            rc = aim_sym_rep_ci_projector_plan_create(work->shared->rep, irrep,
                work->shared->n_active, block->n_det, base->det_a, base->det_b,
                work->shared->orb_space_active, work->shared->U_all_ops,
                &intersection->parent_irrep_projector);
            size_t pair_count = 0u;
            if (rc == AIM_OK && (nroot > SIZE_MAX / nroot)) rc = AIM_ERR_RANGE;
            if (rc == AIM_OK) pair_count = nroot * nroot;
            if (rc == AIM_OK && (pair_count > SIZE_MAX / (size_t)block->n_ops ||
                pair_count * (size_t)block->n_ops > SIZE_MAX / sizeof(double))) rc = AIM_ERR_RANGE;
            if (rc == AIM_OK) intersection->group_coefficients =
                (double *)calloc(pair_count * (size_t)block->n_ops, sizeof(double));
            double *component_operator = rc == AIM_OK ?
                (double *)calloc((size_t)dimension * (size_t)dimension, sizeof(double)) : NULL;
            if (rc == AIM_OK && (!intersection->group_coefficients || !component_operator)) rc = AIM_ERR_NOMEM;
            for (int32_t root_out = 0; root_out < block->n_columns && rc == AIM_OK; ++root_out)
                for (int32_t root_in = 0; root_in < block->n_columns && rc == AIM_OK; ++root_in) {
                    memset(component_operator, 0, (size_t)dimension * (size_t)dimension * sizeof(double));
                    for (size_t i = 0u; i < coordinate_count; ++i) {
                        if (intersection->coordinate_root[i] != root_out) continue;
                        for (size_t j = 0u; j < coordinate_count; ++j) {
                            if (intersection->coordinate_root[j] != root_in) continue;
                            component_operator[(size_t)intersection->coordinate_component[i] *
                                (size_t)dimension + (size_t)intersection->coordinate_component[j]] =
                                intersection->small_projector[i * coordinate_count + j];
                        }
                    }
                    rc = aim_gas_ensemble_ci_group_algebra_solve(block->n_ops, dimension,
                        gamma_all, component_operator, 1e-8,
                        intersection->group_coefficients +
                            ((size_t)root_out * nroot + (size_t)root_in) * (size_t)block->n_ops);
                }
            free(component_operator);
        }
        free(matrix); free(eigenvalues); free(eigenvectors); free(gamma_all);
    }
    if (rc == AIM_OK) {
        block->component_intersections = intersections;
        block->n_component_intersections = n_irrep;
        block->component_intersection_ready = 1;
        intersections = NULL;
    }
    if (intersections) {
        for (int32_t i = 0; i < n_irrep; ++i) {
            free(intersections[i].coordinate_root);
            free(intersections[i].coordinate_component);
            free(intersections[i].small_projector);
            free(intersections[i].group_coefficients);
            aim_sym_rep_ci_projector_plan_destroy(intersections[i].parent_irrep_projector);
        }
        free(intersections);
    }
    return rc;
}

static int32_t aim_gas_ensemble_ci_positive_exact_batch_project(
    void *context, int32_t n_det, int32_t n_roots,
    const double *input, double *output)
{
    aim_gas_ensemble_ci_positive_project_context *project_context =
        (aim_gas_ensemble_ci_positive_project_context *)context;
    if (!project_context || !project_context->work || !project_context->block ||
        n_det != project_context->block->n_det || n_roots != project_context->block->n_columns ||
        !input || !output || input == output) return AIM_ERR_ARG;
    int32_t rc = AIM_OK;
    for (int32_t r = 0; r < n_roots && rc == AIM_OK; ++r) {
        const int32_t sector_index = project_context->block->sector_index[r];
        if (sector_index < 0 || sector_index >= project_context->work->n_sector) return AIM_ERR_PRECISION;
        rc = aim_gas_ensemble_ci_exact_project(&project_context->work->sectors[sector_index],
            n_det, 1, input + (size_t)r * (size_t)n_det,
            output + (size_t)r * (size_t)n_det);
    }
    return rc;
}

typedef struct aim_gas_ensemble_ci_component_lift_context {
    const aim_gas_ensemble_ci_symmetry_block *block;
    const aim_gas_ensemble_ci_component_intersection *intersection;
    double *action_value;
    double *sum_value;
} aim_gas_ensemble_ci_component_lift_context;

static int32_t aim_gas_ensemble_ci_component_block_apply(
    void *context, int32_t n_det, int32_t output_root, int32_t input_root,
    int32_t n_component, const double *component_operator,
    const double *input, double *output)
{
    (void)component_operator;
    aim_gas_ensemble_ci_component_lift_context *lift =
        (aim_gas_ensemble_ci_component_lift_context *)context;
    if (!lift || !lift->block || !lift->intersection || !lift->action_value ||
        !lift->sum_value || n_det != lift->block->n_det || n_component != lift->intersection->dimension ||
        output_root < 0 || output_root >= lift->block->n_columns ||
        input_root < 0 || input_root >= lift->block->n_columns || !input || !output || input == output ||
        !lift->intersection->parent_irrep_projector || !lift->intersection->group_coefficients)
        return AIM_ERR_ARG;
    const size_t nroot = (size_t)lift->block->n_columns;
    const double *coefficients = lift->intersection->group_coefficients +
        ((size_t)output_root * nroot + (size_t)input_root) * (size_t)lift->block->n_ops;
    memset(lift->sum_value, 0, (size_t)n_det * sizeof(double));
    int32_t rc = AIM_OK;
    for (int32_t op = 0; op < lift->block->n_ops && rc == AIM_OK; ++op) {
        const double coefficient = coefficients[op];
        if (coefficient == 0.0) continue;
        if (!isfinite(coefficient) || !lift->block->action || !lift->block->action[op]) {
            rc = AIM_ERR_PRECISION;
            break;
        }
        rc = aim_sym_det_action_plan_apply(lift->block->action[op], 1, input,
            lift->action_value);
        if (rc == AIM_OK) for (int32_t d = 0; d < n_det; ++d)
            lift->sum_value[d] += coefficient * lift->action_value[d];
    }
    if (rc == AIM_OK) rc = aim_sym_rep_ci_projector_plan_apply(
        lift->intersection->parent_irrep_projector, 1, lift->sum_value, output);
    return rc;
}

static int32_t aim_gas_ensemble_ci_component_intersection_project(
    aim_gas_ensemble_ci_positive_project_context *project_context,
    int32_t n_det, int32_t n_roots,
    const double *ambient, double *projected)
{
    if (!project_context || !project_context->work || !project_context->block || !ambient || !projected)
        return AIM_ERR_ARG;
    aim_gas_ensemble_ci_symmetry_block *block =
        (aim_gas_ensemble_ci_symmetry_block *)project_context->block;
    if (n_det != block->n_det || n_roots != block->n_columns) return AIM_ERR_ARG;
    const size_t count = (size_t)n_det * (size_t)n_roots;
    memset(projected, 0, count * sizeof(double));
    double *sector_ambient = (double *)calloc(count, sizeof(double));
    int32_t rc = sector_ambient ? AIM_OK : AIM_ERR_NOMEM;
    if (rc == AIM_OK) rc = aim_gas_ensemble_ci_positive_exact_batch_project(project_context,
        n_det, n_roots, ambient, sector_ambient);
    int all_unlabelled = 1;
    for (int32_t r = 0; r < block->n_columns; ++r) {
        const int32_t sector_index = block->sector_index[r];
        if (sector_index < 0 || sector_index >= project_context->work->n_sector) {
            rc = AIM_ERR_PRECISION;
            break;
        }
        if (project_context->work->sectors[sector_index].irrep >= 0) all_unlabelled = 0;
    }
    if (rc == AIM_OK && all_unlabelled) {
        /* Unlabelled roots need only the positive-state H intertwiner. Keep this path independent of parent-irrep
         * matrix units; exact spin/GAS projection commutes with the certified effective Q_h actions. */
        if (project_context->work->n_state_symmetry_ops < 1 || !project_context->work->ci_root_representation_initialized)
            rc = AIM_ERR_PRECISION;
        else rc = aim_gasscf_ci_intertwiner_project(n_det, n_roots, block->n_ops,
            project_context->work->state_symmetry_group_index,
            project_context->work->n_state_symmetry_ops, block->R_all,
            aim_gas_ensemble_ci_symmetry_action, block, sector_ambient, projected);
        if (rc == AIM_OK && !aim_all_finite(projected, count)) rc = AIM_ERR_PRECISION;
        if (rc != AIM_OK) memset(projected, 0, count * sizeof(double));
        free(sector_ambient);
        return rc;
    }
    if (rc == AIM_OK) rc = aim_gas_ensemble_ci_component_intersection_prepare(project_context->work, block);
    double *part = rc == AIM_OK ? (double *)calloc(count, sizeof(double)) : NULL;
    double *action_value = (double *)calloc((size_t)n_det, sizeof(double));
    double *sum_value = (double *)calloc((size_t)n_det, sizeof(double));
    if (rc == AIM_OK && (!part || !action_value || !sum_value)) rc = AIM_ERR_NOMEM;
    if (rc != AIM_OK) {
        free(part); free(sector_ambient); free(action_value); free(sum_value);
        return rc;
    }
    for (int32_t b = 0; b < block->n_component_intersections && rc == AIM_OK; ++b) {
        const aim_gas_ensemble_ci_component_intersection *intersection = &block->component_intersections[b];
        if (intersection->n_coordinate < 1 || !intersection->coordinate_root ||
            !intersection->coordinate_component || !intersection->small_projector) continue;
        aim_gas_ensemble_ci_component_lift_context lift = {
            block, intersection, action_value, sum_value
        };
        double defect = 0.0;
        rc = aim_gasscf_ci_component_block_lift_project(n_det, n_roots,
            intersection->n_coordinate, intersection->dimension,
            intersection->coordinate_root, intersection->coordinate_component,
            intersection->small_projector, aim_gas_ensemble_ci_component_block_apply,
            &lift, sector_ambient, 1e-8, part, &defect);
        if (rc == AIM_OK) for (size_t i = 0u; i < count; ++i) projected[i] += part[i];
    }
    if (rc == AIM_OK && !aim_all_finite(projected, count)) rc = AIM_ERR_PRECISION;
    if (rc != AIM_OK) memset(projected, 0, count * sizeof(double));
    free(part); free(sector_ambient); free(action_value); free(sum_value);
    return rc;
}

static int32_t aim_gas_ensemble_ci_positive_base_project(
    void *context, int32_t n_det, int32_t n_roots,
    const double *ambient, double *projected)
{
    return aim_gas_ensemble_ci_component_intersection_project(
        (aim_gas_ensemble_ci_positive_project_context *)context,
        n_det, n_roots, ambient, projected);
}

static int32_t aim_gas_ensemble_ci_positive_gauge_remove(
    aim_gas_ensemble_joint_work *work,
    const aim_gas_ensemble_ci_symmetry_block *block,
    const double *roots,
    double *tangent)
{
    if (!work || !block || !roots || !tangent || block->n_columns < 1 || block->n_ops < 1 ||
        work->n_state_symmetry_ops < 1 || !work->state_symmetry_group_index)
        return AIM_ERR_ARG;
    size_t n_variable = 0u;
    for (int32_t i = 0; i < block->n_columns; ++i) for (int32_t j = i + 1; j < block->n_columns; ++j) {
        const aim_gas_ensemble_ci_sector *si = &work->sectors[block->sector_index[i]];
        const aim_gas_ensemble_ci_sector *sj = &work->sectors[block->sector_index[j]];
        if (block->weights[i] > 0.0 && block->weights[i] == block->weights[j] &&
            si->two_spin_S == sj->two_spin_S && si->irrep == sj->irrep &&
            si->irrep_component == sj->irrep_component) {
            if (n_variable == SIZE_MAX) return AIM_ERR_RANGE;
            ++n_variable;
        }
    }
    if (n_variable == 0u) return AIM_OK;
    if (n_variable > (size_t)INT32_MAX || n_variable > SIZE_MAX / sizeof(int32_t))
        return AIM_ERR_RANGE;
    int32_t *pair_i = (int32_t *)calloc(n_variable, sizeof(int32_t));
    int32_t *pair_j = (int32_t *)calloc(n_variable, sizeof(int32_t));
    if (!pair_i || !pair_j) { free(pair_i); free(pair_j); return AIM_ERR_NOMEM; }
    size_t pair = 0u;
    for (int32_t i = 0; i < block->n_columns; ++i) for (int32_t j = i + 1; j < block->n_columns; ++j) {
        const aim_gas_ensemble_ci_sector *si = &work->sectors[block->sector_index[i]];
        const aim_gas_ensemble_ci_sector *sj = &work->sectors[block->sector_index[j]];
        if (block->weights[i] > 0.0 && block->weights[i] == block->weights[j] &&
            si->two_spin_S == sj->two_spin_S && si->irrep == sj->irrep &&
            si->irrep_component == sj->irrep_component) {
            pair_i[pair] = i;
            pair_j[pair] = j;
            ++pair;
        }
    }
    int32_t rc = pair == n_variable ? AIM_OK : AIM_ERR_PRECISION;
    double gauge_defect = 0.0;
    if (rc == AIM_OK) rc = aim_gasscf_ci_equal_weight_gauge_project(
        block->n_det, block->n_columns, roots, block->n_ops,
        work->state_symmetry_group_index, work->n_state_symmetry_ops, block->R_all,
        (int32_t)n_variable, pair_i, pair_j, 1e-8, tangent, &gauge_defect);
    if (rc == AIM_OK && (!isfinite(gauge_defect) || gauge_defect > 1e-8)) rc = AIM_ERR_PRECISION;
    if (rc == AIM_OK) {
        const size_t tangent_count = (size_t)block->n_det * (size_t)block->n_columns;
        double *check = (double *)calloc(tangent_count, sizeof(double));
        if (!check) { free(pair_i); free(pair_j); return AIM_ERR_NOMEM; }
        aim_gas_ensemble_ci_positive_project_context base_context = {work, NULL, block};
        rc = aim_gas_ensemble_ci_positive_base_project(&base_context, block->n_det,
            block->n_columns, tangent, check);
        if (rc == AIM_OK) for (size_t i = 0u; i < tangent_count; ++i)
            if (fabs(check[i] - tangent[i]) > 1e-8 * fmax(1.0, fabs(tangent[i]))) {
                rc = AIM_ERR_PRECISION;
                break;
            }
        free(check);
    }
    free(pair_i); free(pair_j);
    return rc;
}

static int32_t aim_gas_ensemble_ci_positive_tangent_project_local(
    void *context, int32_t n_det, int32_t n_roots,
    const double *ambient, double *tangent)
{
    aim_gas_ensemble_ci_positive_project_context *project_context =
        (aim_gas_ensemble_ci_positive_project_context *)context;
    if (!project_context || !project_context->work || !project_context->point ||
        !project_context->block || !ambient || !tangent || ambient == tangent) return AIM_ERR_ARG;
    aim_gas_ensemble_joint_work *work = project_context->work;
    const aim_gas_ensemble_point *point = project_context->point;
    const aim_gas_ensemble_ci_symmetry_block *block = project_context->block;
    if (n_det != block->n_det || n_roots != block->n_columns ||
        block->n_det < 1 || block->n_columns < 1) return AIM_ERR_ARG;
    const size_t count = (size_t)n_det * (size_t)n_roots;
    const size_t matrix_count = (size_t)n_roots * (size_t)n_roots;
    double *roots = (double *)calloc(count, sizeof(double));
    double *projected = (double *)calloc((size_t)n_det, sizeof(double));
    double *transformed = (double *)calloc(count, sizeof(double));
    if (!roots || !projected || !transformed) {
        free(roots); free(projected); free(transformed);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = aim_gas_ensemble_ci_symmetry_pack(work, point, block, roots);
    double stiefel_defect = 0.0;
    if (rc == AIM_OK) rc = aim_gasscf_ci_positive_stiefel_intersection_project_cached(
        n_det, n_roots, roots, ambient, aim_gas_ensemble_ci_positive_base_project,
        project_context, 1e-8, tangent, &stiefel_defect, block->positive_cache);
    if (rc == AIM_OK) rc = aim_gas_ensemble_ci_positive_gauge_remove(work, block, roots, tangent);
    if (rc == AIM_OK && !aim_all_finite(tangent, count)) rc = AIM_ERR_PRECISION;
    double scale = 1.0, defect = stiefel_defect;
    for (size_t i = 0u; i < count && rc == AIM_OK; ++i) scale = fmax(scale, fabs(tangent[i]));
    for (int32_t r = 0; r < n_roots && rc == AIM_OK; ++r) {
        const int32_t s = block->sector_index[r];
        if (s < 0 || s >= work->n_sector) { rc = AIM_ERR_PRECISION; break; }
        const double *column = tangent + (size_t)r * (size_t)n_det;
        rc = aim_gas_ensemble_ci_exact_project(&work->sectors[s], n_det, 1, column, projected);
        if (rc != AIM_OK) break;
        for (int32_t i = 0; i < n_det; ++i)
            defect = fmax(defect, fabs(column[i] - projected[i]) / scale);
    }
    for (int32_t q = 0; q < work->n_state_symmetry_ops && rc == AIM_OK; ++q) {
        const int32_t op = work->state_symmetry_group_index[q];
        if (op < 0 || op >= block->n_ops) { rc = AIM_ERR_PRECISION; break; }
        rc = aim_gas_ensemble_ci_symmetry_action((void *)block, op, n_det, n_roots,
            tangent, transformed);
        if (rc != AIM_OK) break;
        if (!aim_all_finite(transformed, count)) { rc = AIM_ERR_PRECISION; break; }
        const double *R = block->R_all + (size_t)op * matrix_count;
        for (int32_t j = 0; j < n_roots && rc == AIM_OK; ++j)
            for (int32_t i = 0; i < n_det; ++i) {
                double represented = 0.0;
                for (int32_t r = 0; r < n_roots; ++r)
                    represented += tangent[(size_t)r * (size_t)n_det + (size_t)i] *
                        R[(size_t)r * (size_t)n_roots + (size_t)j];
                if (!isfinite(represented)) { rc = AIM_ERR_PRECISION; break; }
                defect = fmax(defect, fabs(transformed[(size_t)j * (size_t)n_det + (size_t)i] -
                    represented) / scale);
            }
    }
    if (rc == AIM_OK && (!isfinite(defect) || defect > 1e-8)) rc = AIM_ERR_PRECISION;
    free(roots); free(projected); free(transformed);
    return rc;
}

static int32_t aim_gas_ensemble_ci_group_stiefel_project(
    aim_gas_ensemble_joint_work *work,
    const aim_gas_ensemble_point *point,
    const aim_gas_ensemble_ci_symmetry_block *block,
    double *vector)
{
    if (!work || !point || !block || !vector || block->n_det < 1 || block->n_columns < 1)
        return AIM_ERR_ARG;
    const size_t count = (size_t)block->n_det * (size_t)block->n_columns;
    double *ambient = (double *)calloc(count, sizeof(double));
    double *tangent = (double *)calloc(count, sizeof(double));
    if (!ambient || !tangent) { free(ambient); free(tangent); return AIM_ERR_NOMEM; }
    for (int32_t r = 0; r < block->n_columns; ++r) {
        const int32_t s = block->sector_index[r], root = block->root_index[r];
        if (s < 0 || s >= work->n_sector || root < 0 || root >= work->sectors[s].n_roots) {
            free(ambient); free(tangent); return AIM_ERR_PRECISION;
        }
        const aim_gas_ensemble_ci_sector *sector = &work->sectors[s];
        memcpy(ambient + (size_t)r * (size_t)block->n_det,
            vector + work->n_pair + sector->tangent_offset + (size_t)root * (size_t)block->n_det,
            (size_t)block->n_det * sizeof(double));
    }
    aim_gas_ensemble_ci_positive_project_context project_context = {work, point, block};
    int32_t rc = aim_gas_ensemble_ci_positive_tangent_project_local(
        &project_context, block->n_det, block->n_columns, ambient, tangent);
    if (rc == AIM_OK) for (int32_t r = 0; r < block->n_columns; ++r) {
        const int32_t s = block->sector_index[r], root = block->root_index[r];
        const aim_gas_ensemble_ci_sector *sector = &work->sectors[s];
        memcpy(vector + work->n_pair + sector->tangent_offset +
            (size_t)root * (size_t)block->n_det,
            tangent + (size_t)r * (size_t)block->n_det,
            (size_t)block->n_det * sizeof(double));
    }
    free(ambient); free(tangent);
    return rc;
}

/* Zero-weight roots do not enter the state-density symmetry representation,
 * but they remain tracked orthonormal roots in each exact spin/spatial
 * sector. Project their tangent columns into the exact sector and impose the
 * Stiefel cross constraints against the positive roots. Skew rotations within
 * the zero-weight block are retained so root identity can be followed. */
typedef struct aim_gas_ensemble_ci_zero_project_context {
    aim_gas_ensemble_joint_work *work;
    int32_t n_zero;
    int32_t *sector_index;
} aim_gas_ensemble_ci_zero_project_context;

static int32_t aim_gas_ensemble_ci_zero_batch_project(
    void *context, int32_t n_det, int32_t n_vec, const double *input, double *output)
{
    aim_gas_ensemble_ci_zero_project_context *zero_context =
        (aim_gas_ensemble_ci_zero_project_context *)context;
    if (!zero_context || !zero_context->work || !zero_context->sector_index ||
        n_vec != zero_context->n_zero || n_det < 1 || !input || !output) return AIM_ERR_ARG;
    int32_t rc = AIM_OK;
    for (int32_t z = 0; z < n_vec && rc == AIM_OK; ++z) {
        const int32_t s = zero_context->sector_index[z];
        if (s < 0 || s >= zero_context->work->n_sector ||
            zero_context->work->sectors[s].n_det != n_det) return AIM_ERR_PRECISION;
        rc = aim_gas_ensemble_ci_exact_project(&zero_context->work->sectors[s], n_det, 1,
            input + (size_t)z * (size_t)n_det, output + (size_t)z * (size_t)n_det);
    }
    return rc;
}

static int32_t aim_gas_ensemble_ci_zero_stiefel_project(
    aim_gas_ensemble_joint_work *work,
    const aim_gas_ensemble_point *point,
    double *vector)
{
    if (!work || !point || !vector) return AIM_ERR_ARG;
    int32_t rc = AIM_OK;
    for (int32_t b = 0; b < work->n_ci_symmetry_blocks && rc == AIM_OK; ++b) {
        const aim_gas_ensemble_ci_symmetry_block *block = &work->ci_symmetry_blocks[b];
        if (block->n_columns < 1 || block->n_det < 1) return AIM_ERR_PRECISION;
        const aim_gas_ensemble_ci_sector *base = &work->sectors[block->sector_index[0]];
        size_t n_zero = 0u;
        for (int32_t s = 0; s < work->n_sector; ++s) {
            const aim_gas_ensemble_ci_sector *sector = &work->sectors[s];
            if (!(sector->block_weight > 0.0) ||
                !aim_gas_ensemble_ci_same_determinant_basis(base, sector)) continue;
            if (!sector->global_weights) return AIM_ERR_PRECISION;
            for (int32_t r = 0; r < sector->n_roots; ++r) {
                if (!isfinite(sector->global_weights[r]) || sector->global_weights[r] < 0.0)
                    return AIM_ERR_RANGE;
                if (sector->global_weights[r] == 0.0) {
                    if (n_zero == SIZE_MAX) return AIM_ERR_RANGE;
                    ++n_zero;
                }
            }
        }
        if (n_zero == 0u) continue;
        const size_t n_det = (size_t)block->n_det;
        if (n_zero > (size_t)INT32_MAX || n_zero > SIZE_MAX / sizeof(int32_t) ||
            n_zero > SIZE_MAX / n_det || n_zero * n_det > SIZE_MAX / sizeof(double) ||
            (size_t)block->n_columns > SIZE_MAX / n_det ||
            (size_t)block->n_columns * n_det > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
        int32_t *zero_sector = (int32_t *)calloc(n_zero, sizeof(int32_t));
        int32_t *zero_root = (int32_t *)calloc(n_zero, sizeof(int32_t));
        double *positive_roots = (double *)calloc((size_t)block->n_columns * n_det, sizeof(double));
        double *positive_ambient = (double *)calloc((size_t)block->n_columns * n_det, sizeof(double));
        double *positive_tangent = (double *)calloc((size_t)block->n_columns * n_det, sizeof(double));
        double *zero_roots = (double *)calloc(n_zero * n_det, sizeof(double));
        double *zero_ambient = (double *)calloc(n_zero * n_det, sizeof(double));
        double *zero_tangent = (double *)calloc(n_zero * n_det, sizeof(double));
        if (!zero_sector || !zero_root || !positive_roots || !positive_ambient ||
            !positive_tangent || !zero_roots || !zero_ambient || !zero_tangent) {
            free(zero_sector); free(zero_root); free(positive_roots); free(positive_ambient);
            free(positive_tangent); free(zero_roots); free(zero_ambient); free(zero_tangent);
            return AIM_ERR_NOMEM;
        }
        rc = aim_gas_ensemble_ci_symmetry_pack(work, point, block, positive_roots);
        for (int32_t p = 0; p < block->n_columns && rc == AIM_OK; ++p) {
            const int32_t s = block->sector_index[p], r = block->root_index[p];
            const aim_gas_ensemble_ci_sector *sector = &work->sectors[s];
            memcpy(positive_ambient + (size_t)p * n_det,
                vector + work->n_pair + sector->tangent_offset + (size_t)r * n_det,
                n_det * sizeof(double));
        }
        size_t z = 0u;
        for (int32_t s = 0; s < work->n_sector && rc == AIM_OK; ++s) {
            const aim_gas_ensemble_ci_sector *sector = &work->sectors[s];
            if (!(sector->block_weight > 0.0) ||
                !aim_gas_ensemble_ci_same_determinant_basis(base, sector)) continue;
            for (int32_t r = 0; r < sector->n_roots; ++r) {
                if (sector->global_weights[r] != 0.0) continue;
                if (z >= n_zero) { rc = AIM_ERR_PRECISION; break; }
                zero_sector[z] = s;
                zero_root[z] = r;
                memcpy(zero_roots + z * n_det,
                    point->ci_roots + sector->ci_offset + (size_t)r * n_det,
                    n_det * sizeof(double));
                memcpy(zero_ambient + z * n_det,
                    vector + work->n_pair + sector->tangent_offset + (size_t)r * n_det,
                    n_det * sizeof(double));
                ++z;
            }
        }
        if (rc == AIM_OK && z != n_zero) rc = AIM_ERR_PRECISION;
        aim_gas_ensemble_ci_positive_project_context positive_context = {work, point, block};
        aim_gas_ensemble_ci_zero_project_context zero_context = {work, (int32_t)n_zero, zero_sector};
        double defect = 0.0;
        if (rc == AIM_OK) rc = aim_gasscf_ci_positive_zero_stiefel_project_cached(
            block->n_det, block->n_columns, (int32_t)n_zero,
            positive_roots, zero_roots, positive_ambient, zero_ambient,
            aim_gas_ensemble_ci_positive_tangent_project_local, &positive_context,
            aim_gas_ensemble_ci_zero_batch_project, &zero_context,
            1e-8, positive_tangent, zero_tangent, &defect, block->zero_cache);
        if (rc == AIM_OK) for (int32_t p = 0; p < block->n_columns; ++p) {
            const int32_t s = block->sector_index[p], r = block->root_index[p];
            const aim_gas_ensemble_ci_sector *sector = &work->sectors[s];
            memcpy(vector + work->n_pair + sector->tangent_offset + (size_t)r * n_det,
                positive_tangent + (size_t)p * n_det, n_det * sizeof(double));
        }
        if (rc == AIM_OK) for (size_t i = 0u; i < n_zero; ++i) {
            const int32_t s = zero_sector[i], r = zero_root[i];
            const aim_gas_ensemble_ci_sector *sector = &work->sectors[s];
            memcpy(vector + work->n_pair + sector->tangent_offset + (size_t)r * n_det,
                zero_tangent + i * n_det, n_det * sizeof(double));
        }
        free(zero_sector); free(zero_root); free(positive_roots); free(positive_ambient);
        free(positive_tangent); free(zero_roots); free(zero_ambient); free(zero_tangent);
    }
    return rc;
}

static int32_t aim_gas_ensemble_ci_zero_weight_retract(aim_gas_ensemble_joint_work *work)
{
    if (!work || !work->current || !work->trial) return AIM_ERR_ARG;
    int32_t rc = AIM_OK;
    for (int32_t b = 0; b < work->n_sector && rc == AIM_OK; ++b) {
        const aim_gas_ensemble_ci_sector *sector = &work->sectors[b];
        if (!(sector->block_weight > 0.0)) continue;
        if (!sector->global_weights || sector->n_det < 1) return AIM_ERR_PRECISION;
        double *roots = work->trial->ci_roots + sector->ci_offset;
        const double *old = work->current->ci_roots + sector->ci_offset;
        for (int32_t r = 0; r < sector->n_roots && rc == AIM_OK; ++r) {
            if (sector->global_weights[r] != 0.0) continue;
            double *root = roots + (size_t)r * (size_t)sector->n_det;
            rc = aim_gas_ensemble_ci_exact_project((void *)sector, sector->n_det, 1, root, root);
            if (rc != AIM_OK) break;
            for (int32_t p = 0; p < sector->n_roots; ++p) {
                if (!(sector->global_weights[p] > 0.0)) continue;
                const double *positive = roots + (size_t)p * (size_t)sector->n_det;
                double overlap = aim_gas_ensemble_ci_dot_local(sector->n_det, positive, root);
                if (!isfinite(overlap)) { rc = AIM_ERR_PRECISION; break; }
                rc = aim_daxpy(sector->n_det, -overlap, positive, root);
                if (rc != AIM_OK) break;
            }
            for (int32_t p = 0; p < r && rc == AIM_OK; ++p) {
                if (sector->global_weights[p] != 0.0) continue;
                const double *previous = roots + (size_t)p * (size_t)sector->n_det;
                double overlap = aim_gas_ensemble_ci_dot_local(sector->n_det, previous, root);
                if (!isfinite(overlap)) { rc = AIM_ERR_PRECISION; break; }
                rc = aim_daxpy(sector->n_det, -overlap, previous, root);
            }
            double norm = 0.0;
            if (rc == AIM_OK) rc = aim_dnrm2(sector->n_det, root, &norm);
            if (rc != AIM_OK) break;
            if (!(norm > 1e-12) || !isfinite(norm)) { rc = AIM_ERR_CONVERGE; break; }
            rc = aim_dscal(sector->n_det, 1.0 / norm, root);
            double overlap = 0.0;
            if (rc == AIM_OK) rc = aim_ddot(sector->n_det,
                old + (size_t)r * (size_t)sector->n_det, root, &overlap);
            if (rc == AIM_OK && overlap < 0.0) rc = aim_dscal(sector->n_det, -1.0, root);
        }
        if (rc == AIM_OK) for (int32_t i = 0; i < sector->n_roots; ++i)
            for (int32_t j = 0; j < sector->n_roots; ++j) {
                const double overlap = aim_gas_ensemble_ci_dot_local(sector->n_det,
                    roots + (size_t)i * (size_t)sector->n_det,
                    roots + (size_t)j * (size_t)sector->n_det);
                if (!isfinite(overlap) || fabs(overlap - (i == j ? 1.0 : 0.0)) > 1e-8) {
                    rc = AIM_ERR_PRECISION;
                    break;
                }
            }
        for (int32_t other = 0; other < work->n_sector && rc == AIM_OK; ++other) {
            const aim_gas_ensemble_ci_sector *other_sector = &work->sectors[other];
            if (other == b || !aim_gas_ensemble_ci_same_determinant_basis(sector, other_sector)) continue;
            const double *other_roots = work->trial->ci_roots + other_sector->ci_offset;
            for (int32_t r = 0; r < sector->n_roots && rc == AIM_OK; ++r) {
                if (sector->global_weights[r] != 0.0) continue;
                const double *root = roots + (size_t)r * (size_t)sector->n_det;
                for (int32_t s = 0; s < other_sector->n_roots; ++s) {
                    const double overlap = aim_gas_ensemble_ci_dot_local(sector->n_det, root,
                        other_roots + (size_t)s * (size_t)other_sector->n_det);
                    if (!isfinite(overlap) || fabs(overlap) > 1e-8) {
                        rc = AIM_ERR_PRECISION;
                        break;
                    }
                }
            }
        }
    }
    return rc;
}

static void aim_gas_ensemble_note_failure(
    aim_gas_ensemble_joint_work *work, const char *stage, int32_t status,
    double value, double scale)
{
    if (!work || status == AIM_OK) return;
    const char *text = stage ? stage : "unknown stage";
    size_t length = strlen(text);
    if (length >= sizeof(work->diagnostic_stage)) length = sizeof(work->diagnostic_stage) - 1u;
    memmove(work->diagnostic_stage, text, length);
    work->diagnostic_stage[length] = '\0';
    work->diagnostic_status = status;
    work->diagnostic_value = value;
    work->diagnostic_scale = scale;
}

static void aim_gas_ensemble_point_free(aim_gas_ensemble_point *point)
{
    if (!point) return;
    aim_gas_sym_orbital_projector_destroy(point->orbital_projector);
    free(point->C_mo); free(point->ci_roots);
    free(point->F_inact_ao); free(point->F_act_ao); free(point->h_eff_active);
    free(point->eri_active); free(point->J_active_pairs);
    free(point->gamma1); free(point->gamma_spin); free(point->gamma2);
    free(point->F_total_mo); free(point->F_generalized_mo);
    free(point->root_energy); free(point->root_s2); free(point->root_residual);
    free(point->mo_eri_occ); free(point->F_inact_mo_cache); free(point->F_tot_mo_cache);
    memset(point, 0, sizeof(*point));
}

static int32_t aim_gas_ensemble_point_create(
    const aim_gas_ensemble_shared *shared,
    size_t n_root_total,
    size_t n_ci_total,
    aim_gas_ensemble_point *point)
{
    if (!shared || !point) return AIM_ERR_ARG;
    memset(point, 0, sizeof(*point));
    const size_t nao = (size_t)shared->nao;
    const size_t n_mo = (size_t)shared->n_mo;
    const size_t n_act = (size_t)shared->n_active;
    const size_t nn = nao * nao;
    const size_t mm = n_mo * n_mo;
    const size_t na2 = n_act * n_act;
    const size_t na4 = na2 * na2;
    const size_t n_ap = n_act * (n_act + 1u) / 2u;
    if (n_root_total > SIZE_MAX / sizeof(double) || n_ci_total > SIZE_MAX / sizeof(double) ||
        n_ap > SIZE_MAX / nn / sizeof(double)) return AIM_ERR_RANGE;
    point->C_mo = (double *)calloc(n_mo * nao, sizeof(double));
    point->ci_roots = (double *)calloc(n_ci_total ? n_ci_total : 1u, sizeof(double));
    point->F_inact_ao = (double *)calloc(nn, sizeof(double));
    point->F_act_ao = (double *)calloc(nn, sizeof(double));
    point->h_eff_active = (double *)calloc(na2, sizeof(double));
    point->eri_active = (double *)calloc(na4, sizeof(double));
    point->J_active_pairs = (double *)calloc((n_ap ? n_ap : 1u) * nn, sizeof(double));
    point->gamma1 = (double *)calloc(na2, sizeof(double));
    point->gamma_spin = (double *)calloc(na2, sizeof(double));
    point->gamma2 = (double *)calloc(na4, sizeof(double));
    point->F_total_mo = (double *)calloc(mm, sizeof(double));
    point->F_generalized_mo = (double *)calloc(mm, sizeof(double));
    point->root_energy = (double *)calloc(n_root_total ? n_root_total : 1u, sizeof(double));
    point->root_s2 = (double *)calloc(n_root_total ? n_root_total : 1u, sizeof(double));
    point->root_residual = (double *)calloc(n_root_total ? n_root_total : 1u, sizeof(double));
    if (!point->C_mo || !point->ci_roots || !point->F_inact_ao || !point->F_act_ao ||
        !point->h_eff_active || !point->eri_active || !point->J_active_pairs || !point->gamma1 ||
        !point->gamma_spin || !point->gamma2 || !point->F_total_mo || !point->F_generalized_mo ||
        !point->root_energy || !point->root_s2 || !point->root_residual) {
        aim_gas_ensemble_point_free(point);
        return AIM_ERR_NOMEM;
    }
    memcpy(point->C_mo, shared->C_mo, n_mo * nao * sizeof(double));
    return AIM_OK;
}

static aim_gas_ensemble_point *aim_gas_ensemble_current_point(aim_gas_ensemble_joint_work *work)
{
    if (!work) return NULL;
    return work->trial_active ? work->trial : work->current;
}

static int32_t aim_gas_ensemble_trace_enabled(void)
{
    const char *value = getenv("AIM_TEST_GASSCF_JOINT_TRACE");
    return value && strcmp(value, "1") == 0;
}

static double aim_gas_ensemble_trace_seconds(void)
{
    const int64_t now_ns = aim_sym_now_ns();
    return now_ns > 0 ? (double)now_ns * 1e-9 : 0.0;
}

typedef struct aim_gas_ensemble_orbital_project_context {
    const aim_gas_ensemble_shared *shared;
    const aim_gas_ensemble_point *point;
    const int32_t *pair_p;
    const int32_t *pair_q;
    size_t n_pair;
} aim_gas_ensemble_orbital_project_context;

static int32_t aim_gas_ensemble_orbital_project_apply(
    void *context, int32_t n_pair, int32_t n_vec, const double *input, double *output)
{
    const aim_gas_ensemble_orbital_project_context *project =
        (const aim_gas_ensemble_orbital_project_context *)context;
    if (!project || !project->shared || !project->point || n_pair < 0 ||
        (size_t)n_pair != project->n_pair || n_vec < 1 || !input || !output)
        return AIM_ERR_ARG;
    const int32_t n_mo = project->shared->n_mo;
    const size_t mm = (size_t)n_mo * (size_t)n_mo;
    if ((size_t)n_vec > SIZE_MAX / (size_t)(n_pair ? n_pair : 1) / sizeof(double) ||
        mm > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    if (!project->point->project_orbitals) {
        if (input != output) memcpy(output, input, (size_t)n_vec * (size_t)n_pair * sizeof(double));
        return AIM_OK;
    }
    double *K = (double *)calloc(mm ? mm : 1u, sizeof(double));
    if (!K) return AIM_ERR_NOMEM;
    int32_t rc = AIM_OK;
    for (int32_t r = 0; r < n_vec && rc == AIM_OK; ++r) {
        memset(K, 0, mm * sizeof(double));
        const double *xr = input + (size_t)r * (size_t)n_pair;
        for (int32_t k = 0; k < n_pair; ++k) {
            const int32_t p = project->pair_p[k], q = project->pair_q[k];
            K[(size_t)p * (size_t)n_mo + (size_t)q] = xr[k] / AIM_GAS_SQRT2;
            K[(size_t)q * (size_t)n_mo + (size_t)p] = -xr[k] / AIM_GAS_SQRT2;
        }
        if (project->shared->exact_axial)
            rc = aim_axial_orbitals_project(project->shared->axial, K);
        else
            rc = aim_gas_sym_orbital_projector_apply(project->point->orbital_projector, K);
        if (rc == AIM_OK) {
            double *yr = output + (size_t)r * (size_t)n_pair;
            for (int32_t k = 0; k < n_pair; ++k) {
                const int32_t p = project->pair_p[k], q = project->pair_q[k];
                yr[k] = AIM_GAS_SQRT2 * K[(size_t)p * (size_t)n_mo + (size_t)q];
            }
        }
    }
    free(K);
    return rc;
}

static int32_t aim_gas_ensemble_ci_reduced_layout(
    aim_gas_ensemble_ci_sector *sectors, int32_t n_sector, size_t *n_tangent_out)
{
    if (!sectors || n_sector < 1 || !n_tangent_out) return AIM_ERR_ARG;
    size_t total = 0u;
    for (int32_t b = 0; b < n_sector; ++b) {
        aim_gas_ensemble_ci_sector *sector = &sectors[b];
        sector->reduced_tangent_offset = SIZE_MAX;
        if (sector->block_weight <= 0.0) continue;
        if (!sector->ci_basis || sector->ci_rank < 1 || sector->n_roots < 1 ||
            (size_t)sector->ci_rank > SIZE_MAX / (size_t)sector->n_roots) return AIM_ERR_PRECISION;
        const size_t count = (size_t)sector->ci_rank * (size_t)sector->n_roots;
        if (count > SIZE_MAX - total) return AIM_ERR_RANGE;
        sector->reduced_tangent_offset = total;
        total += count;
    }
    *n_tangent_out = total;
    return AIM_OK;
}

static int32_t aim_gas_ensemble_evaluate(void *user, double *objective_out, double *gradient_out);
static int32_t aim_gas_ensemble_project(void *user, int32_t n, double *vector);
static int32_t aim_gas_ensemble_hvp(void *user, int32_t n, const double *vector, double *hvp);
static int32_t aim_gas_ensemble_retract(void *user, int32_t n, const double *step);

static int32_t aim_gas_ensemble_tangent_lift(
    const aim_gas_ensemble_joint_work *work, const double *reduced, double *ambient)
{
    if (!work || !reduced || !ambient || work->n_variable_reduced < 0 || work->n_variable < 0)
        return AIM_ERR_ARG;
    if (work->n_pair_reduced > 0u) {
        if (!work->orbital_basis) return AIM_ERR_PRECISION;
        int32_t rc = aim_gasscf_projected_basis_lift(work->orbital_basis, 1, reduced, ambient);
        if (rc != AIM_OK) return rc;
    }
    for (int32_t b = 0; b < work->n_sector; ++b) {
        const aim_gas_ensemble_ci_sector *sector = &work->sectors[b];
        if (!(sector->block_weight > 0.0)) continue;
        int32_t rc = aim_gasscf_projected_basis_lift(sector->ci_basis, sector->n_roots,
            reduced + work->n_pair_reduced + sector->reduced_tangent_offset,
            ambient + work->n_pair + sector->tangent_offset);
        if (rc != AIM_OK) return rc;
    }
    return AIM_OK;
}

static int32_t aim_gas_ensemble_tangent_restrict(
    const aim_gas_ensemble_joint_work *work, const double *ambient, double *reduced)
{
    if (!work || !ambient || !reduced || work->n_variable_reduced < 0 || work->n_variable < 0)
        return AIM_ERR_ARG;
    if (work->n_pair_reduced > 0u) {
        if (!work->orbital_basis) return AIM_ERR_PRECISION;
        int32_t rc = aim_gasscf_projected_basis_restrict(work->orbital_basis, 1, ambient, reduced);
        if (rc != AIM_OK) return rc;
    }
    for (int32_t b = 0; b < work->n_sector; ++b) {
        const aim_gas_ensemble_ci_sector *sector = &work->sectors[b];
        if (!(sector->block_weight > 0.0)) continue;
        int32_t rc = aim_gasscf_projected_basis_restrict(sector->ci_basis, sector->n_roots,
            ambient + work->n_pair + sector->tangent_offset,
            reduced + work->n_pair_reduced + sector->reduced_tangent_offset);
        if (rc != AIM_OK) return rc;
    }
    return AIM_OK;
}

static int32_t aim_gas_ensemble_reduced_evaluate(
    void *user, double *objective_out, double *gradient_out)
{
    aim_gas_ensemble_joint_work *work = (aim_gas_ensemble_joint_work *)user;
    if (!work || !objective_out || work->n_variable_reduced < 0 ||
        (work->n_variable_reduced > 0 && !gradient_out)) return AIM_ERR_ARG;
    int32_t rc = AIM_OK;
    if (work->n_variable_reduced == 0) {
        /* With no admissible tangent coordinates, the joint optimizer asks
         * only for the objective before validating roots and symmetry. Keep
         * that path objective-only; there is no reduced gradient to write. */
        rc = aim_gas_ensemble_evaluate(work, objective_out, NULL);
    } else {
        double *ambient = (double *)calloc(work->n_variable ? (size_t)work->n_variable : 1u, sizeof(double));
        if (!ambient) return AIM_ERR_NOMEM;
        rc = aim_gas_ensemble_evaluate(work, objective_out, ambient);
        if (rc == AIM_OK) rc = aim_gas_ensemble_tangent_restrict(work, ambient, gradient_out);
        free(ambient);
    }
    if (work->diagnostics_enabled) {
        ++work->diagnostic_evaluate_calls;
        if (work->diagnostic_evaluate_calls == 1u || work->diagnostic_evaluate_calls % 5u == 0u || rc != AIM_OK) {
            fprintf(stderr, "gasscf-joint evaluate: calls=%zu status=%d objective=%.12f\n",
                work->diagnostic_evaluate_calls, (int)rc,
                rc == AIM_OK ? *objective_out : NAN);
            fflush(stderr);
        }
    }
    return rc;
}

static int32_t aim_gas_ensemble_reduced_project(void *user, int32_t n, double *vector)
{
    aim_gas_ensemble_joint_work *work = (aim_gas_ensemble_joint_work *)user;
    if (!work || !vector || n != work->n_variable_reduced) return AIM_ERR_ARG;
    double *ambient = (double *)calloc(work->n_variable ? (size_t)work->n_variable : 1u, sizeof(double));
    double *projected = (double *)calloc(work->n_variable ? (size_t)work->n_variable : 1u, sizeof(double));
    if (!ambient || !projected) { free(ambient); free(projected); return AIM_ERR_NOMEM; }
    int32_t rc = aim_gas_ensemble_tangent_lift(work, vector, ambient);
    if (rc == AIM_OK) {
        memcpy(projected, ambient, (size_t)work->n_variable * sizeof(double));
        rc = aim_gas_ensemble_project(work, work->n_variable, projected);
    }
    if (rc == AIM_OK) {
        rc = aim_gas_ensemble_tangent_restrict(work, projected, vector);
        if (rc == AIM_OK && work->n_pair_reduced > 0u && work->orbital_basis &&
            !aim_gasscf_projected_basis_is_identity(work->orbital_basis)) {
            double defect = 0.0, scale = 1.0;
            for (size_t i = 0u; i < work->n_pair; ++i) {
                defect = fmax(defect, fabs(projected[i] - ambient[i]));
                scale = fmax(scale, fmax(fabs(ambient[i]), fabs(projected[i])));
            }
            if (defect > 1e-8 * scale) {
                aim_gas_ensemble_note_failure(work, "compressed orbital range changed under current projector",
                    AIM_ERR_PRECISION, defect, scale);
                rc = AIM_ERR_PRECISION;
            }
        }
    }
    free(ambient); free(projected);
    return rc;
}

static int32_t aim_gas_ensemble_reduced_hvp(
    void *user, int32_t n, const double *vector, double *hvp)
{
    aim_gas_ensemble_joint_work *work = (aim_gas_ensemble_joint_work *)user;
    if (!work || !vector || !hvp || n != work->n_variable_reduced) return AIM_ERR_ARG;
    const double started = work->diagnostics_enabled ? aim_gas_ensemble_trace_seconds() : 0.0;
    const size_t nv = work->n_variable ? (size_t)work->n_variable : 1u;
    int own_buf = 0;
    double *ambient = work->hvp_ambient_scratch;
    double *ambient_hvp = work->hvp_out_scratch;
    if (ambient && ambient_hvp) {
        memset(ambient, 0, nv * sizeof(double));
        memset(ambient_hvp, 0, nv * sizeof(double));
    } else {
        own_buf = 1;
        ambient = (double *)calloc(nv, sizeof(double));
        ambient_hvp = (double *)calloc(nv, sizeof(double));
        if (!ambient || !ambient_hvp) { free(ambient); free(ambient_hvp); return AIM_ERR_NOMEM; }
    }
    int32_t rc = aim_gas_ensemble_tangent_lift(work, vector, ambient);
    if (rc == AIM_OK) rc = aim_gas_ensemble_hvp(work, work->n_variable, ambient, ambient_hvp);
    if (rc == AIM_OK) rc = aim_gas_ensemble_tangent_restrict(work, ambient_hvp, hvp);
    if (own_buf) { free(ambient); free(ambient_hvp); }
    if (work->diagnostics_enabled) {
        const double stopped = aim_gas_ensemble_trace_seconds();
        if (work->diagnostic_preconditioner_building) {
            ++work->diagnostic_preconditioner_hvp_calls;
            work->diagnostic_preconditioner_hvp_seconds += fmax(0.0, stopped - started);
        } else {
            ++work->diagnostic_hvp_calls;
            work->diagnostic_hvp_seconds += fmax(0.0, stopped - started);
            if (work->diagnostic_hvp_calls == 1u || work->diagnostic_hvp_calls % 10u == 0u || rc != AIM_OK) {
                fprintf(stderr, "gasscf-joint hvp: calls=%zu elapsed=%.3f last=%.3f status=%d reduced=%d ambient=%d\n",
                    work->diagnostic_hvp_calls, work->diagnostic_hvp_seconds,
                    fmax(0.0, stopped - started), (int)rc,
                    (int)work->n_variable_reduced, (int)work->n_variable);
                fflush(stderr);
            }
        }
    }
    return rc;
}

static int32_t aim_gas_ensemble_prepare_trust_preconditioner(
    void *user, int32_t n, double *positive_diagonal_out, int32_t *hvp_applications_out)
{
    aim_gas_ensemble_joint_work *work = (aim_gas_ensemble_joint_work *)user;
    if (hvp_applications_out) *hvp_applications_out = 0;
    if (!work || n < 1 || n != work->n_variable_reduced || !positive_diagonal_out ||
        !hvp_applications_out || work->diagnostic_preconditioner_building) return AIM_ERR_ARG;
    const aim_gas_ensemble_point *point = aim_gas_ensemble_current_point(work);
    const aim_gas_ensemble_shared *shared = work->shared;
    if (!point || !shared) return AIM_ERR_ARG;
    memset(positive_diagonal_out, 0, (size_t)n * sizeof(double));
    int32_t rc = AIM_OK;
    const int32_t n_mo = shared->n_mo, n_inact = shared->n_inactive, n_act = shared->n_active;
    const size_t na = (size_t)n_act;
    if (work->n_pair_reduced > 0u) {
        double *d_orb = (double *)calloc(work->n_pair ? work->n_pair : 1u, sizeof(double));
        if (!d_orb) return AIM_ERR_NOMEM;
        for (size_t k = 0u; k < work->n_pair; ++k) {
            const int32_t p = work->pair_p[k], q = work->pair_q[k];
            const double occ_p = p < n_inact ? 2.0
                : (p < n_inact + n_act ? point->gamma1[(size_t)(p - n_inact) * na + (size_t)(p - n_inact)] : 0.0);
            const double occ_q = q < n_inact ? 2.0
                : (q < n_inact + n_act ? point->gamma1[(size_t)(q - n_inact) * na + (size_t)(q - n_inact)] : 0.0);
            const double g_pq = 2.0 * (point->F_generalized_mo[(size_t)q * (size_t)n_mo + (size_t)p] -
                                       point->F_generalized_mo[(size_t)p * (size_t)n_mo + (size_t)q]);
            d_orb[k] = aim_gas_diag_hessian(n_mo, point->F_total_mo, point->F_generalized_mo,
                                            p, q, occ_p, occ_q, g_pq);
        }
        rc = aim_gasscf_projected_basis_restrict_diagonal(work->orbital_basis, d_orb, positive_diagonal_out);
        free(d_orb);
    }
    for (int32_t b = 0; b < work->n_sector && rc == AIM_OK; ++b) {
        const aim_gas_ensemble_ci_sector *sector = &work->sectors[b];
        if (!(sector->block_weight > 0.0)) continue;
        double *d_ci = (double *)malloc((size_t)sector->n_det * sizeof(double));
        if (!d_ci) { rc = AIM_ERR_NOMEM; break; }
        for (int32_t r = 0; r < sector->n_roots && rc == AIM_OK; ++r) {
            const double w_r = sector->global_weights[r];
            const double e_r = point->root_energy[sector->root_offset + (size_t)r];
            for (int32_t i = 0; i < sector->n_det; ++i)
                d_ci[i] = w_r > 0.0 ? fabs(2.0 * w_r * (sector->diagonal[i] - e_r)) : 0.0;
            double *dst = positive_diagonal_out + work->n_pair_reduced +
                sector->reduced_tangent_offset + (size_t)r * (size_t)sector->ci_rank;
            rc = aim_gasscf_projected_basis_restrict_diagonal(sector->ci_basis, d_ci, dst);
            if (rc == AIM_OK && shared->exact_axial && point->project_orbitals &&
                !sector->axial_projector && sector->ci_rank > 1) {
                long double sum = 0.0L;
                for (int32_t q = 0; q < sector->ci_rank; ++q) sum += (long double)dst[q];
                const double mean = (double)(sum / (long double)sector->ci_rank);
                for (int32_t q = 0; q < sector->ci_rank; ++q) dst[q] = mean;
            }
        }
        free(d_ci);
    }
    if (rc == AIM_OK)
        rc = aim_newton_abs_diagonal_metric(n, positive_diagonal_out, positive_diagonal_out);
    if (rc == AIM_OK && work->diagnostics_enabled) {
        ++work->diagnostic_preconditioner_rebuilds;
        fprintf(stderr, "gasscf-joint preconditioner: rebuilds=%zu analytic-diagonal-hvp=0\n",
            work->diagnostic_preconditioner_rebuilds);
        fflush(stderr);
    }
    return rc;
}

static int32_t aim_gas_ensemble_reduced_retract(void *user, int32_t n, const double *step)
{
    aim_gas_ensemble_joint_work *work = (aim_gas_ensemble_joint_work *)user;
    if (!work || !step || n != work->n_variable_reduced) return AIM_ERR_ARG;
    double *ambient = (double *)calloc(work->n_variable ? (size_t)work->n_variable : 1u, sizeof(double));
    if (!ambient) return AIM_ERR_NOMEM;
    int32_t rc = aim_gas_ensemble_tangent_lift(work, step, ambient);
    if (rc == AIM_OK) rc = aim_gas_ensemble_retract(work, work->n_variable, ambient);
    free(ambient);
    if (work->diagnostics_enabled) {
        ++work->diagnostic_retract_calls;
        if (work->diagnostic_retract_calls == 1u || work->diagnostic_retract_calls % 5u == 0u || rc != AIM_OK) {
            fprintf(stderr, "gasscf-joint retract: calls=%zu status=%d\n",
                work->diagnostic_retract_calls, (int)rc);
            if (rc != AIM_OK) {
                const char *detail = aim_last_error_detail();
                fprintf(stderr, "gasscf-joint retract failure: stage=%s diagnostic_status=%d value=%.6e scale=%.6e detail=%s\n",
                    work->diagnostic_stage[0] ? work->diagnostic_stage : "unclassified retraction failure",
                    (int)work->diagnostic_status, work->diagnostic_value, work->diagnostic_scale,
                    detail && detail[0] ? detail : "(none)");
            }
            fflush(stderr);
        }
    }
    return rc;
}

static int32_t aim_gas_ensemble_reduced_projector_apply(
    void *context, int32_t n, int32_t n_vec, const double *input, double *output)
{
    aim_gas_ensemble_joint_work *work = (aim_gas_ensemble_joint_work *)context;
    if (!work || n != work->n_variable_reduced || n_vec < 1 ||
        !input || !output || input == output) return AIM_ERR_ARG;
    memcpy(output, input, (size_t)n_vec * (size_t)n * sizeof(double));
    for (int32_t v = 0; v < n_vec; ++v) {
        const int32_t rc = aim_gas_ensemble_reduced_project(work, n, output + (size_t)v * (size_t)n);
        if (rc != AIM_OK) return rc;
    }
    return AIM_OK;
}

static int32_t aim_gas_ensemble_layout(
    aim_gas_ensemble_ci_sector *sectors,
    int32_t n_sector,
    size_t *n_root_total_out,
    size_t *n_ci_total_out,
    size_t *n_ci_tangent_out)
{
    if (!sectors || n_sector < 1 || !n_root_total_out || !n_ci_total_out || !n_ci_tangent_out)
        return AIM_ERR_ARG;
    size_t n_roots = 0u, n_coeff = 0u, n_tangent = 0u;
    for (int32_t b = 0; b < n_sector; ++b) {
        aim_gas_ensemble_ci_sector *sector = &sectors[b];
        if (sector->n_roots < 1 || sector->n_det < 1 ||
            (size_t)sector->n_roots > SIZE_MAX / (size_t)sector->n_det) return AIM_ERR_RANGE;
        const size_t coeff = (size_t)sector->n_roots * (size_t)sector->n_det;
        sector->root_offset = n_roots;
        sector->ci_offset = n_coeff;
        if ((size_t)sector->n_roots > SIZE_MAX - n_roots || coeff > SIZE_MAX - n_coeff) return AIM_ERR_RANGE;
        n_roots += (size_t)sector->n_roots;
        n_coeff += coeff;
        if (sector->block_weight > 0.0) {
            sector->tangent_offset = n_tangent;
            if (coeff > SIZE_MAX - n_tangent) return AIM_ERR_RANGE;
            n_tangent += coeff;
        } else {
            sector->tangent_offset = SIZE_MAX;
        }
    }
    if (n_roots > SIZE_MAX / sizeof(double) || n_coeff > SIZE_MAX / sizeof(double) ||
        n_tangent > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    *n_root_total_out = n_roots;
    *n_ci_total_out = n_coeff;
    *n_ci_tangent_out = n_tangent;
    return AIM_OK;
}

/* Measure covariance of the complete weighted active 1- and 2-RDM under
 * every operation of the certified finite orbital-space stabilizer. */
static int32_t aim_gas_ensemble_finite_rdm_defects(
    const aim_gas_ensemble_shared *shared, const aim_gas_ensemble_point *point, double *defects_out)
{
    if (!shared || !point || !shared->U_all_ops || shared->n_ops < 1 || shared->n_active < 1 ||
        !point->gamma1 || !point->gamma2 || !defects_out) return AIM_ERR_ARG;
    const size_t n = (size_t)shared->n_active;
    if (n > SIZE_MAX / n) return AIM_ERR_RANGE;
    const size_t n2 = n * n;
    if (n2 > SIZE_MAX / n2) return AIM_ERR_RANGE;
    const size_t n4 = n2 * n2;
    if (n4 > SIZE_MAX / sizeof(double) || n2 > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    for (size_t i = 0u; i < n2; ++i) if (!isfinite(point->gamma1[i])) return AIM_ERR_PRECISION;
    for (size_t i = 0u; i < n4; ++i) if (!isfinite(point->gamma2[i])) return AIM_ERR_PRECISION;
    double *a = (double *)calloc(n4, sizeof(double));
    double *b = (double *)calloc(n4, sizeof(double));
    if (!a || !b) { free(a); free(b); return AIM_ERR_NOMEM; }
    const double tolerance = shared->stabilizer_view.action_tolerance;
    if (!isfinite(tolerance) || tolerance <= 0.0) { free(a); free(b); return AIM_ERR_PRECISION; }
    double scale1 = 1.0, scale2 = 1.0;
    for (size_t i = 0u; i < n2; ++i) scale1 = fmax(scale1, fabs(point->gamma1[i]));
    for (size_t i = 0u; i < n4; ++i) scale2 = fmax(scale2, fabs(point->gamma2[i]));
    int32_t rc = AIM_OK;
    for (int32_t op = 0; op < shared->n_ops && rc == AIM_OK; ++op) {
        defects_out[op] = 0.0;
        const double *u = shared->U_all_ops + (size_t)op * n2;
        for (size_t i = 0u; i < n2; ++i) if (!isfinite(u[i])) { rc = AIM_ERR_PRECISION; break; }
        if (rc != AIM_OK) break;
        double defect1 = 0.0;
        for (size_t p = 0; p < n && rc == AIM_OK; ++p)
            for (size_t q = 0; q < n && rc == AIM_OK; ++q) {
            double value = 0.0;
            for (size_t i = 0; i < n; ++i) for (size_t j = 0; j < n; ++j)
                value += u[i*n + p] * point->gamma1[i*n + j] * u[j*n + q];
            if (!isfinite(value)) { rc = AIM_ERR_PRECISION; break; }
            defect1 = fmax(defect1, fabs(value - point->gamma1[p*n + q]));
        }
        if (rc != AIM_OK) break;
        defects_out[op] = defect1 / scale1;
        if (defect1 > tolerance * scale1) continue;
        for (int32_t axis = 0; axis < 4 && rc == AIM_OK; ++axis) {
            const double *src = axis == 0 ? point->gamma2 : ((axis & 1) ? a : b);
            double *dst = (axis & 1) ? b : a;
            for (size_t p = 0; p < n && rc == AIM_OK; ++p)
                for (size_t q = 0; q < n && rc == AIM_OK; ++q)
                    for (size_t r = 0; r < n && rc == AIM_OK; ++r)
                        for (size_t s = 0; s < n && rc == AIM_OK; ++s) {
                    double value = 0.0;
                    for (size_t k = 0; k < n; ++k) {
                        size_t out_orb = axis == 0 ? p : axis == 1 ? q : axis == 2 ? r : s;
                        size_t in_index = axis == 0 ? ((k*n + q)*n + r)*n + s :
                            axis == 1 ? ((p*n + k)*n + r)*n + s :
                            axis == 2 ? ((p*n + q)*n + k)*n + s : ((p*n + q)*n + r)*n + k;
                        value += u[k*n + out_orb] * src[in_index];
                    }
                    if (!isfinite(value)) { rc = AIM_ERR_PRECISION; break; }
                    dst[((p*n + q)*n + r)*n + s] = value;
                }
        }
        if (rc == AIM_OK) {
            const double *transformed = b;
            double defect2 = 0.0;
            for (size_t i = 0u; i < n4; ++i)
                defect2 = fmax(defect2, fabs(transformed[i] - point->gamma2[i]));
            defects_out[op] = fmax(defects_out[op], defect2 / scale2);
        }
    }
    free(a); free(b);
    return rc;
}

static uint64_t aim_gas_ensemble_subgroup_hash(const uint8_t *mask, int32_t n)
{
    uint64_t hash = UINT64_C(1469598103934665603);
    for (int32_t i = 0; i < n; ++i) {
        hash ^= (uint64_t)mask[i];
        hash *= UINT64_C(1099511628211);
    }
    return hash;
}

static int32_t aim_gas_ensemble_subgroup_rehash(
    const uint8_t *masks, int32_t n_ops, size_t n_masks, const uint64_t *hashes,
    size_t table_capacity, size_t *table_out)
{
    if (!masks || n_ops < 1 || !hashes || table_capacity < 2u || !table_out ||
        (table_capacity & (table_capacity - 1u)) != 0u) return AIM_ERR_ARG;
    memset(table_out, 0, table_capacity * sizeof(size_t));
    for (size_t i = 0u; i < n_masks; ++i) {
        size_t slot = (size_t)hashes[i] & (table_capacity - 1u);
        while (table_out[slot] != 0u) slot = (slot + 1u) & (table_capacity - 1u);
        table_out[slot] = i + 1u;
    }
    return AIM_OK;
}

static int32_t aim_gas_ensemble_subgroup_add(
    int32_t n_ops, const uint8_t *candidate,
    uint8_t **masks_io, uint64_t **hashes_io, size_t *count_io, size_t *capacity_io,
    size_t **table_io, size_t *table_capacity_io)
{
    if (n_ops < 1 || !candidate || !masks_io || !hashes_io || !count_io || !capacity_io ||
        !table_io || !table_capacity_io || !*masks_io || !*hashes_io || !*table_io ||
        *capacity_io < 1u || *table_capacity_io < 2u) return AIM_ERR_ARG;
    const uint64_t hash = aim_gas_ensemble_subgroup_hash(candidate, n_ops);
    size_t slot = (size_t)hash & (*table_capacity_io - 1u);
    while ((*table_io)[slot] != 0u) {
        const size_t index = (*table_io)[slot] - 1u;
        if ((*hashes_io)[index] == hash &&
            memcmp(*masks_io + index * (size_t)n_ops, candidate, (size_t)n_ops) == 0) return AIM_OK;
        slot = (slot + 1u) & (*table_capacity_io - 1u);
    }
    if (*count_io + 1u > SIZE_MAX / 10u || *table_capacity_io > SIZE_MAX / 7u ||
        (*count_io + 1u) * 10u >= *table_capacity_io * 7u) {
        if (*table_capacity_io > SIZE_MAX / 2u / sizeof(size_t)) return AIM_ERR_RANGE;
        const size_t new_capacity = *table_capacity_io * 2u;
        size_t *new_table = (size_t *)calloc(new_capacity, sizeof(size_t));
        if (!new_table) return AIM_ERR_NOMEM;
        int32_t rc = aim_gas_ensemble_subgroup_rehash(*masks_io, n_ops, *count_io,
            *hashes_io, new_capacity, new_table);
        if (rc != AIM_OK) { free(new_table); return rc; }
        free(*table_io);
        *table_io = new_table;
        *table_capacity_io = new_capacity;
        slot = (size_t)hash & (new_capacity - 1u);
        while ((*table_io)[slot] != 0u) slot = (slot + 1u) & (new_capacity - 1u);
    }
    if (*count_io == *capacity_io) {
        if (*capacity_io > SIZE_MAX / 2u) return AIM_ERR_RANGE;
        const size_t new_capacity = *capacity_io * 2u;
        if (new_capacity > SIZE_MAX / (size_t)n_ops ||
            new_capacity > SIZE_MAX / sizeof(uint64_t)) return AIM_ERR_RANGE;
        uint8_t *new_masks = (uint8_t *)realloc(*masks_io, new_capacity * (size_t)n_ops);
        if (!new_masks) return AIM_ERR_NOMEM;
        uint64_t *new_hashes = (uint64_t *)realloc(*hashes_io, new_capacity * sizeof(uint64_t));
        if (!new_hashes) {
            *masks_io = new_masks;
            return AIM_ERR_NOMEM;
        }
        *masks_io = new_masks;
        *hashes_io = new_hashes;
        *capacity_io = new_capacity;
    }
    const size_t index = *count_io;
    memcpy(*masks_io + index * (size_t)n_ops, candidate, (size_t)n_ops);
    (*hashes_io)[index] = hash;
    (*table_io)[slot] = index + 1u;
    ++*count_io;
    return AIM_OK;
}

static int32_t aim_gas_ensemble_select_finite_state_subgroup(
    const aim_gas_ensemble_shared *shared, const double *defects,
    int32_t *group_index_out, int32_t *n_group_out)
{
    if (n_group_out) *n_group_out = 0;
    if (!shared || !defects || !group_index_out || !n_group_out || shared->n_ops < 1 ||
        shared->n_ops > AIM_SYM_MAX_OPS || !shared->stabilizer_view.multiplication_table)
        return AIM_ERR_ARG;
    const int32_t n = shared->n_ops;
    const double tolerance = shared->stabilizer_view.action_tolerance;
    if (!isfinite(tolerance) || tolerance <= 0.0) return AIM_ERR_PRECISION;
    if (!(defects[0] <= tolerance)) return AIM_ERR_PRECISION;
    int all_covariant = 1;
    for (int32_t g = 0; g < n; ++g) if (!(defects[g] <= tolerance)) { all_covariant = 0; break; }
    if (all_covariant) {
        for (int32_t g = 0; g < n; ++g) group_index_out[g] = g;
        *n_group_out = n;
        return AIM_OK;
    }
    /* Enumerate subgroups generated by the operations whose complete weighted
     * 1- and 2-RDMs are covariant. Every accepted closure stays inside that
     * measured set, so a lower state-specific subgroup is never guessed from
     * labels or an Abelian XOR code. */
    size_t capacity = 16u, table_capacity = 32u, n_subgroups = 0u;
    if ((size_t)n > SIZE_MAX / capacity) return AIM_ERR_RANGE;
    uint8_t *masks = (uint8_t *)calloc(capacity, (size_t)n);
    uint64_t *hashes = (uint64_t *)calloc(capacity, sizeof(uint64_t));
    size_t *table = (size_t *)calloc(table_capacity, sizeof(size_t));
    uint8_t *candidate = (uint8_t *)calloc((size_t)n, sizeof(uint8_t));
    if (!masks || !hashes || !table || !candidate) {
        free(masks); free(hashes); free(table); free(candidate);
        return AIM_ERR_NOMEM;
    }
    candidate[0] = 1u;
    int32_t rc = aim_gas_ensemble_subgroup_add(n, candidate, &masks, &hashes,
        &n_subgroups, &capacity, &table, &table_capacity);
    size_t cursor = 0u, best_index = 0u, best_order = 1u;
    while (rc == AIM_OK && cursor < n_subgroups) {
        const uint8_t *current_mask = masks + cursor * (size_t)n;
        size_t current_order = 0u;
        for (int32_t g = 0; g < n; ++g) current_order += current_mask[g] != 0u;
        if (current_order > best_order) { best_order = current_order; best_index = cursor; }
        for (int32_t generator = 0; generator < n && rc == AIM_OK; ++generator) {
            if (!(defects[generator] <= tolerance) || masks[cursor * (size_t)n + (size_t)generator]) continue;
            memcpy(candidate, masks + cursor * (size_t)n, (size_t)n);
            candidate[generator] = 1u;
            int valid = 1, changed = 1;
            for (int32_t pass = 0; pass <= n && valid && changed; ++pass) {
                changed = 0;
                for (int32_t left = 0; left < n && valid; ++left) {
                    if (!candidate[left]) continue;
                    for (int32_t right = 0; right < n; ++right) {
                        if (!candidate[right]) continue;
                        const int32_t product = shared->stabilizer_view.multiplication_table[
                            (size_t)left * (size_t)n + (size_t)right];
                        if (product < 0 || product >= n) { rc = AIM_ERR_PRECISION; valid = 0; break; }
                        if (!(defects[product] <= tolerance)) { valid = 0; break; }
                        if (!candidate[product]) { candidate[product] = 1u; changed = 1; }
                    }
                }
            }
            if (rc == AIM_OK && valid && changed) rc = AIM_ERR_PRECISION;
            if (rc == AIM_OK && valid) rc = aim_gas_ensemble_subgroup_add(n, candidate,
                &masks, &hashes, &n_subgroups, &capacity, &table, &table_capacity);
        }
        ++cursor;
    }
    if (rc == AIM_OK) {
        const uint8_t *best = masks + best_index * (size_t)n;
        int32_t count = 0;
        for (int32_t g = 0; g < n; ++g) if (best[g]) group_index_out[count++] = g;
        if (count < 1 || count != (int32_t)best_order) rc = AIM_ERR_PRECISION;
        else *n_group_out = count;
    }
    free(masks); free(hashes); free(table); free(candidate);
    return rc;
}

static double aim_gas_ensemble_projector_vector_norm(int32_t n_mo, const double *matrix)
{
    long double norm2 = 0.0L;
    const size_t mm = (size_t)n_mo * (size_t)n_mo;
    for (size_t i = 0u; i < mm; ++i)
        norm2 += (long double)matrix[i] * (long double)matrix[i];
    return sqrt((double)norm2);
}

/* The named-state regression checks the actual projector built for a joint
 * point. A parent-labelled CI sector must use the full initial parent action,
 * even when the positive weighted RDM has a proper subgroup. */
static int32_t aim_gas_ensemble_test_parent_frame_projector(
    aim_gas_ensemble_joint_work *work,
    const aim_gas_ensemble_point *point,
    const aim_gas_sym_orbital_projector *parent_projector)
{
    if (!work || !point || !work->shared || !parent_projector) return AIM_ERR_ARG;
    aim_ctx *ctx = work->ctx;
    const aim_gas_ensemble_shared *shared = work->shared;
    if (!ctx->gasscf_hvp_reference_verify_enabled || !point->parent_labels_locked ||
        work->n_state_symmetry_ops >= shared->n_ops ||
        ctx->gasscf_parent_frame_projector_verify_calls > 0) return AIM_OK;
    if (shared->n_ops < 2 || work->n_state_symmetry_ops < 1 || !work->pair_p || !work->pair_q ||
        !work->state_symmetry_group_index || !shared->stabilizer_view.sym_operation_index) return AIM_ERR_ARG;
    const int32_t n_mo = shared->n_mo;
    if (n_mo < 1 || (size_t)n_mo > SIZE_MAX / (size_t)n_mo) return AIM_ERR_RANGE;
    const size_t mm = (size_t)n_mo * (size_t)n_mo;
    if (mm > SIZE_MAX / sizeof(double) ||
        (size_t)shared->n_ops > SIZE_MAX / sizeof(int32_t) ||
        (size_t)work->n_state_symmetry_ops > SIZE_MAX / sizeof(int32_t)) return AIM_ERR_RANGE;
    double *raw = (double *)calloc(mm, sizeof(double));
    double *actual = (double *)calloc(mm, sizeof(double));
    double *reference = (double *)calloc(mm, sizeof(double));
    double *h_raw = (double *)calloc(mm, sizeof(double));
    double *h_projected = (double *)calloc(mm, sizeof(double));
    int32_t *parent_ops = (int32_t *)calloc((size_t)shared->n_ops, sizeof(int32_t));
    int32_t *state_ops = (int32_t *)calloc((size_t)work->n_state_symmetry_ops, sizeof(int32_t));
    aim_gas_sym_orbital_projector *parent_reference = NULL;
    aim_gas_sym_orbital_projector *state_projector = NULL;
    int32_t rc = (!raw || !actual || !reference || !h_raw || !h_projected || !parent_ops || !state_ops)
        ? AIM_ERR_NOMEM : AIM_OK;
    for (int32_t op = 0; op < shared->n_ops && rc == AIM_OK; ++op)
        parent_ops[op] = op;
    for (int32_t i = 0; i < work->n_state_symmetry_ops && rc == AIM_OK; ++i) {
        const int32_t op = work->state_symmetry_group_index[i];
        if (op < 0 || op >= shared->n_ops) { rc = AIM_ERR_PRECISION; break; }
        state_ops[i] = op;
    }
    double construction_defect = 0.0;
    if (rc == AIM_OK) rc = aim_gas_sym_stabilizer_orbital_projector_create(
        &shared->stabilizer_view, parent_ops, shared->n_ops, &parent_reference, &construction_defect);
    if (rc == AIM_OK) rc = aim_gas_sym_stabilizer_orbital_projector_create(
        &shared->stabilizer_view, state_ops, work->n_state_symmetry_ops, &state_projector, &construction_defect);
    double projector_defect = 0.0;
    if (rc == AIM_OK) {
        for (size_t k = 0u; k < work->n_pair; ++k) {
            const int32_t p = work->pair_p[k], q = work->pair_q[k];
            const double value = sin(0.731 * (double)(k + 1u)) + 0.37 * cos(0.419 * (double)(k + 2u));
            raw[(size_t)p * (size_t)n_mo + (size_t)q] = value;
            raw[(size_t)q * (size_t)n_mo + (size_t)p] = -value;
        }
        memcpy(actual, raw, mm * sizeof(double));
        memcpy(reference, raw, mm * sizeof(double));
        rc = aim_gas_sym_orbital_projector_apply(parent_projector, actual);
        if (rc == AIM_OK) rc = aim_gas_sym_orbital_projector_apply(parent_reference, reference);
        if (rc == AIM_OK) for (size_t i = 0u; i < mm; ++i) {
            const double scale = fmax(1.0, fmax(fabs(actual[i]), fabs(reference[i])));
            projector_defect = fmax(projector_defect, fabs(actual[i] - reference[i]) / scale);
        }
        if (rc == AIM_OK && (!isfinite(projector_defect) || projector_defect > 2e-10))
            rc = AIM_ERR_PRECISION;
    }
    double subgroup_norm = 0.0, leakage_ratio = INFINITY;
    int found_parent_mixing = 0;
    for (size_t k = 0u; k < work->n_pair && rc == AIM_OK && !found_parent_mixing; ++k) {
        const int32_t p = work->pair_p[k], q = work->pair_q[k];
        const int32_t label_p = aim_gas_sym_label(shared->sym, p);
        const int32_t label_q = aim_gas_sym_label(shared->sym, q);
        if (label_p < 0 || label_q < 0) continue;
        memset(h_raw, 0, mm * sizeof(double));
        h_raw[(size_t)p * (size_t)n_mo + (size_t)q] = 1.0;
        h_raw[(size_t)q * (size_t)n_mo + (size_t)p] = -1.0;
        memcpy(h_projected, h_raw, mm * sizeof(double));
        memcpy(actual, h_raw, mm * sizeof(double));
        rc = aim_gas_sym_orbital_projector_apply(state_projector, h_projected);
        if (rc == AIM_OK) rc = aim_gas_sym_orbital_projector_apply(parent_projector, actual);
        if (rc != AIM_OK) break;
        const double h_norm = aim_gas_ensemble_projector_vector_norm(n_mo, h_projected);
        const double full_norm = aim_gas_ensemble_projector_vector_norm(n_mo, actual);
        if (!(h_norm > 1e-8) || full_norm > 1e-8 * h_norm) continue;
        subgroup_norm = h_norm;
        leakage_ratio = full_norm / h_norm;
        found_parent_mixing = 1;
    }
    if (rc == AIM_OK && !found_parent_mixing) rc = AIM_ERR_PRECISION;
    if (rc == AIM_OK) {
        ++ctx->gasscf_parent_frame_projector_verify_calls;
        ctx->gasscf_parent_frame_projector_verify_max_scaled_defect = fmax(
            ctx->gasscf_parent_frame_projector_verify_max_scaled_defect, projector_defect);
        ctx->gasscf_parent_frame_projector_verify_min_subgroup_norm =
            ctx->gasscf_parent_frame_projector_verify_min_subgroup_norm == 0.0 ? subgroup_norm :
            fmin(ctx->gasscf_parent_frame_projector_verify_min_subgroup_norm, subgroup_norm);
        ctx->gasscf_parent_frame_projector_verify_max_leakage_ratio = fmax(
            ctx->gasscf_parent_frame_projector_verify_max_leakage_ratio, leakage_ratio);
    }
    aim_gas_sym_orbital_projector_destroy(parent_reference);
    aim_gas_sym_orbital_projector_destroy(state_projector);
    free(raw); free(actual); free(reference); free(h_raw); free(h_projected);
    free(parent_ops); free(state_ops);
    return rc;
}

static int32_t aim_gas_ensemble_point_update_symmetry(
    aim_gas_ensemble_joint_work *work,
    aim_gas_ensemble_point *point)
{
    if (!work || !point || !work->shared) return AIM_ERR_ARG;
    point->project_orbitals = 0;
    point->orbital_projection_ops = 0;
    point->parent_labels_locked = 0;
    for (int32_t sector = 0; sector < work->n_sector; ++sector)
        if (work->sectors[sector].irrep >= 0) { point->parent_labels_locked = 1; break; }
    if (work->shared->exact_axial) {
        double defect = 0.0;
        const double state_tol = aim_gas_sym_state_tol(work->shared->sym);
        const int32_t rc = aim_axial_rdm_check(work->shared->axial, work->shared->n_inactive,
            work->shared->n_active, point->gamma1, point->gamma2,
            state_tol, &defect);
        if (rc == AIM_OK) point->project_orbitals = 1;
        else if (work->require_symmetry_restored) {
            aim_gas_ensemble_note_failure(work, "exact axial weighted active-RDM covariance", rc,
                defect, state_tol);
            return rc;
        }
        snprintf(work->state_symmetry_group, sizeof(work->state_symmetry_group), "%s",
            point->project_orbitals ? work->shared->axial_group : "C1");
        if (work->orbital_basis && !aim_gasscf_projected_basis_is_identity(work->orbital_basis) &&
            !point->project_orbitals) {
            aim_gas_ensemble_note_failure(work, "lost exact axial projector in compressed orbital tangent",
                AIM_ERR_PRECISION, defect, state_tol);
            return AIM_ERR_PRECISION;
        }
        return AIM_OK;
    }
    if (!work->shared->stabilizer_view.sym_operation_index ||
        !work->shared->stabilizer_view.multiplication_table) return AIM_ERR_PRECISION;
    const size_t max_ops = (size_t)work->shared->n_ops;
    double *defects = (double *)calloc(max_ops, sizeof(double));
    double *root_defects = (double *)calloc(max_ops, sizeof(double));
    int32_t *selected = (int32_t *)calloc(max_ops, sizeof(int32_t));
    if (!defects || !root_defects || !selected) {
        free(defects); free(root_defects); free(selected); return AIM_ERR_NOMEM;
    }
    /* Exact finite CI projectors and determinant action plans are built in
     * the initial parent-adapted active frame. A named sector must keep that
     * frame action, including when its request has zero objective weight.
     * Unlabelled roots retain the smaller positive-state subgroup path. */
    const int32_t preserve_parent_labels = point->parent_labels_locked;
    if (work->symmetry_locked) {
        double frame_defect = 0.0;
        const int32_t *frame_group_index = work->state_symmetry_group_index;
        int32_t n_frame_group = work->n_state_symmetry_ops;
        if (preserve_parent_labels) {
            for (int32_t op = 0; op < work->shared->n_ops; ++op) selected[op] = op;
            frame_group_index = selected;
            n_frame_group = work->shared->n_ops;
        }
        int32_t frame_rc = aim_gas_sym_stabilizer_frame_action_check(work->shared->sym,
            &work->shared->stabilizer_view, work->shared->S_ao, work->shared->n_mo,
            work->shared->n_inactive, work->shared->n_active, work->shared->n_electrons,
            work->shared->orb_space,
            point->C_mo, frame_group_index, n_frame_group,
            &frame_defect);
        if (frame_rc != AIM_OK) {
            aim_gas_ensemble_note_failure(work, preserve_parent_labels
                ? "explicit parent-irrep orbital representation changed"
                : "finite subgroup active orbital representation changed",
                frame_rc, frame_defect, fmax(1.0, frame_defect));
            free(defects); free(root_defects); free(selected);
            return frame_rc;
        }
    }
    int32_t rc = aim_gas_ensemble_finite_rdm_defects(work->shared, point, defects);
    if (rc == AIM_OK) rc = aim_gas_ensemble_ci_root_representation_defects(
        work, point, root_defects, !work->ci_root_representation_initialized);
    if (rc == AIM_OK) for (int32_t op = 0; op < work->shared->n_ops; ++op)
        defects[op] = fmax(defects[op], root_defects[op]);
    if (rc == AIM_OK && !work->symmetry_locked) {
        rc = aim_gas_ensemble_select_finite_state_subgroup(work->shared, defects, selected,
            &work->n_state_symmetry_ops);
        if (rc == AIM_OK) {
            memcpy(work->state_symmetry_group_index, selected,
                (size_t)work->n_state_symmetry_ops * sizeof(int32_t));
            work->state_symmetry_defect = 0.0;
            for (int32_t i = 0; i < work->n_state_symmetry_ops; ++i)
                work->state_symmetry_defect = fmax(work->state_symmetry_defect,
                    defects[work->state_symmetry_group_index[i]]);
            rc = aim_gas_sym_stabilizer_subset_label(work->shared->sym,
                &work->shared->stabilizer_view, work->state_symmetry_group_index,
                work->n_state_symmetry_ops, work->state_symmetry_group,
                sizeof(work->state_symmetry_group));
        }
        if (rc == AIM_OK) {
            rc = aim_gas_ensemble_ci_root_representation_group_check(work);
        }
        if (rc == AIM_OK) {
            work->symmetry_locked = 1;
            work->ci_root_representation_initialized = 1;
        }
    } else if (rc == AIM_OK) {
        work->state_symmetry_defect = 0.0;
        for (int32_t i = 0; i < work->n_state_symmetry_ops; ++i) {
            const int32_t group_index = work->state_symmetry_group_index[i];
            if (group_index < 0 || group_index >= work->shared->n_ops ||
                !(defects[group_index] <= work->shared->stabilizer_view.action_tolerance)) {
                rc = AIM_ERR_PRECISION;
                break;
            }
            work->state_symmetry_defect = fmax(work->state_symmetry_defect, defects[group_index]);
        }
    }
    const int32_t n_orbital_ops = preserve_parent_labels
        ? work->shared->n_ops : work->n_state_symmetry_ops;
    if (rc == AIM_OK && n_orbital_ops > 1) {
        int32_t *group_index = (int32_t *)calloc((size_t)n_orbital_ops, sizeof(int32_t));
        if (!group_index) rc = AIM_ERR_NOMEM;
        if (rc == AIM_OK) for (int32_t i = 0; i < n_orbital_ops; ++i)
            group_index[i] = preserve_parent_labels
                ? i : work->state_symmetry_group_index[i];
        double orbital_defect = 0.0;
        aim_gas_sym_orbital_projector *projector = NULL;
        if (rc == AIM_OK) rc = aim_gas_sym_stabilizer_orbital_projector_create(
            &work->shared->stabilizer_view, group_index, n_orbital_ops, &projector, &orbital_defect);
        free(group_index);
        if (rc == AIM_OK && work->ctx->gasscf_hvp_reference_verify_enabled)
            rc = aim_gas_ensemble_test_parent_frame_projector(work, point, projector);
        if (rc != AIM_OK) aim_gas_sym_orbital_projector_destroy(projector);
        if (rc == AIM_OK) {
            aim_gas_sym_orbital_projector_destroy(point->orbital_projector);
            point->orbital_projector = projector;
            point->orbital_symmetry_defect = orbital_defect;
            point->project_orbitals = 1;
            point->orbital_projection_ops = n_orbital_ops;
        }
    } else if (rc == AIM_OK) {
        aim_gas_sym_orbital_projector_destroy(point->orbital_projector);
        point->orbital_projector = NULL;
        point->orbital_symmetry_defect = 0.0;
        point->orbital_projection_ops = n_orbital_ops;
    }
    if (rc != AIM_OK) {
        aim_gas_ensemble_note_failure(work, "state-covariant finite subgroup and root representation", rc,
            0.0, 0.0);
    }
    free(defects); free(root_defects); free(selected);
    if (rc != AIM_OK) return rc;
    return AIM_OK;
}

/* Parent integral masks are exact only after the locked state group is the
 * complete finite orbital-space stabilizer and the point RDM/K projections
 * certify that full group. Proper subgroup frames retain parent-label mixing. */
static int32_t aim_gas_ensemble_parent_masks_certified(
    const aim_gas_ensemble_joint_work *work, const aim_gas_ensemble_point *point)
{
    if (!work || !point || !work->shared) return 0;
    const aim_gas_ensemble_shared *shared = work->shared;
    return work->symmetry_locked && point->project_orbitals && !shared->exact_axial &&
        shared->n_ops > 1 && work->n_state_symmetry_ops == shared->n_ops;
}

static int32_t aim_gas_ensemble_point_gradient(
    aim_gas_ensemble_joint_work *work,
    aim_gas_ensemble_point *point,
    double *gradient_out);

/* The one-electron energy of the doubly occupied inactive rows and of the active density matrix over the active rows of C_mo. */
static double aim_gas_one_electron_energy(
    int32_t nao, int32_t n_inact, int32_t n_act, const double *C_mo, const double *h_ao, const double *gamma1)
{
    const size_t n = (size_t)nao, ni = (size_t)n_inact, na = (size_t)n_act;
    double energy = 0.0;
    for (size_t u = 0; u < ni + na; ++u) {
        const double *cu = C_mo + u * n;
        for (size_t mu = 0; mu < n; ++mu) {
            double hc = 0.0, d = 0.0;
            for (size_t nu = 0; nu < n; ++nu) hc += h_ao[mu * n + nu] * cu[nu];
            if (u < ni) d = 2.0 * cu[mu];
            else for (size_t t = 0; t < na; ++t) d += gamma1[t * na + (u - ni)] * C_mo[(ni + t) * n + mu];
            energy += d * hc;
        }
    }
    return energy;
}

static int32_t aim_gas_ensemble_point_evaluate(
    aim_gas_ensemble_joint_work *work,
    aim_gas_ensemble_point *point,
    double *objective_out,
    double *gradient_out)
{
    if (!work || !point || !objective_out || !work->shared || !work->sectors) return AIM_ERR_ARG;
    point->mo_eri_occ_valid = 0;
    point->mo_eri_occ_attempted = 0;
    aim_gas_ensemble_shared *shared = work->shared;
    const int32_t nao = shared->nao, n_mo = shared->n_mo, n_act = shared->n_active;
    if ((size_t)work->n_sector > SIZE_MAX / sizeof(const double *)) return AIM_ERR_RANGE;
    const double **root_vectors = (const double **)calloc((size_t)work->n_sector, sizeof(*root_vectors));
    if (!root_vectors) return AIM_ERR_NOMEM;
    for (int32_t b = 0; b < work->n_sector; ++b) {
        aim_gas_ensemble_ci_sector *sector = &work->sectors[b];
        root_vectors[b] = point->ci_roots + sector->ci_offset;
        sector->h_eff = point->h_eff_active;
        sector->eri = point->eri_active;
    }
    int32_t rc = aim_gas_ensemble_weighted_rdms(n_act, work->n_sector, work->sectors,
        root_vectors, point->gamma1, point->gamma_spin, point->gamma2);
    free(root_vectors);
    if (rc != AIM_OK) {
        (void)aim_error_detail_set("joint weighted RDM construction returned status %d", (int)rc);
        return rc;
    }
    /* This trial/current transform precedes a fresh weighted-RDM and frame
     * subgroup certificate below, so do not reuse the accepted point's mask
     * authorization. Dynamic JK and pair-J reductions still verify each input. */
    const int32_t apply_parent_masks = 0;
    if (rc == AIM_OK) rc = aim_gas_eval_ao_and_eri(work->ctx,
        aim_gas_ensemble_hamiltonian_ints(shared), shared->sym, apply_parent_masks,
        nao, n_mo, shared->n_inactive, n_act, point->C_mo, shared->h_ao, shared->v_nn,
        point->gamma1, point->F_inact_ao, point->F_act_ao, point->h_eff_active,
        point->eri_active, point->J_active_pairs, &point->e_inact_vnn);
    if (rc != AIM_OK) {
        const char *nested = aim_last_error_detail();
        if (!nested || !nested[0])
            (void)aim_error_detail_set("joint AO/ERI evaluation returned status %d", (int)rc);
        return rc;
    }

    double weighted_active = 0.0;
    for (int32_t b = 0; b < work->n_sector; ++b) {
        aim_gas_ensemble_ci_sector *sector = &work->sectors[b];
        const double *roots = point->ci_roots + sector->ci_offset;
        sector->h_eff = point->h_eff_active;
        sector->eri = point->eri_active;
        aim_gas_ci_build_diag(&sector->topo, sector->det_a, sector->det_b,
            point->h_eff_active, point->eri_active, 0.0, 0.0, sector->diagonal);
        for (int32_t r = 0; r < sector->n_roots; ++r) {
            const size_t root = sector->root_offset + (size_t)r;
            const double *c = roots + (size_t)r * (size_t)sector->n_det;
            double e = 0.0, s2 = 0.0, residual = 0.0;
            rc = aim_gas_ci_expectation(&sector->topo, sector->det_a, sector->det_b,
                point->h_eff_active, point->eri_active, 0.0, 0.0, c, &e, &s2, &residual);
            if (rc != AIM_OK) {
                (void)aim_error_detail_set("joint CI expectation root %d in sector %d returned status %d",
                    (int)r, (int)b, (int)rc);
                return rc;
            }
            point->root_energy[root] = e;
            point->root_s2[root] = s2;
            point->root_residual[root] = residual;
            weighted_active += sector->global_weights[r] * e;
        }
    }
    point->e_active_weighted = weighted_active;
    point->objective = point->e_inact_vnn + weighted_active;
    if (!isfinite(point->objective)) return AIM_ERR_PRECISION;
    const double e_one = aim_gas_one_electron_energy(nao, shared->n_inactive, n_act, point->C_mo, shared->h_ao, point->gamma1);
    point->objective_terms = fabs(shared->v_nn) + fabs(e_one) + fabs(point->objective - shared->v_nn - e_one);
    rc = aim_gas_build_fock_gen(nao, n_mo, shared->n_inactive, n_act, point->C_mo,
        point->F_inact_ao, point->F_act_ao, point->gamma1, point->gamma2,
        point->J_active_pairs, point->F_total_mo, point->F_generalized_mo);
    if (rc != AIM_OK) {
        (void)aim_error_detail_set("joint generalized Fock build returned status %d", (int)rc);
        return rc;
    }
    rc = aim_gas_ensemble_point_update_symmetry(work, point);
    if (rc != AIM_OK) return rc;
    *objective_out = point->objective;
    return gradient_out ? aim_gas_ensemble_point_gradient(work, point, gradient_out) : AIM_OK;
}

static int32_t aim_gas_ensemble_point_gradient(
    aim_gas_ensemble_joint_work *work,
    aim_gas_ensemble_point *point,
    double *gradient_out)
{
    if (!work || !point || !gradient_out) return AIM_ERR_ARG;
    const int32_t n_mo = work->shared->n_mo;
    int32_t rc = AIM_OK;
    memset(gradient_out, 0, (size_t)work->n_variable * sizeof(double));
    for (size_t k = 0u; k < work->n_pair; ++k) {
        const int32_t p = work->pair_p[k], q = work->pair_q[k];
        gradient_out[k] = 2.0 * (point->F_generalized_mo[(size_t)q * (size_t)n_mo + (size_t)p] -
                                 point->F_generalized_mo[(size_t)p * (size_t)n_mo + (size_t)q]) /
                          AIM_GAS_SQRT2;
    }
    for (int32_t b = 0; b < work->n_sector; ++b) {
        aim_gas_ensemble_ci_sector *sector = &work->sectors[b];
        if (!(sector->block_weight > 0.0)) continue;
        const size_t count = (size_t)sector->n_det * (size_t)sector->n_roots;
        double *local = (double *)calloc(count, sizeof(double));
        if (!local) return AIM_ERR_NOMEM;
        double ci_objective = 0.0;
        rc = aim_gasscf_ci_weighted_gradient(sector->n_det, sector->n_roots,
            point->ci_roots + sector->ci_offset, sector->block_weights,
            aim_gas_ensemble_ci_h_apply, aim_gas_ensemble_ci_exact_project, sector,
            1e-9, &ci_objective, local);
        if (rc == AIM_OK) for (size_t i = 0u; i < count; ++i)
            gradient_out[work->n_pair + sector->tangent_offset + i] = sector->block_weight * local[i];
        free(local);
        if (rc != AIM_OK) return rc;
    }
    return AIM_OK;
}

static int32_t aim_gas_ensemble_ci_block_has_zero_roots(
    const aim_gas_ensemble_joint_work *work,
    const aim_gas_ensemble_ci_symmetry_block *block)
{
    if (!work || !block || block->n_columns < 1 || !block->sector_index) return 0;
    const aim_gas_ensemble_ci_sector *base = &work->sectors[block->sector_index[0]];
    for (int32_t s = 0; s < work->n_sector; ++s) {
        const aim_gas_ensemble_ci_sector *sector = &work->sectors[s];
        if (!(sector->block_weight > 0.0) || !sector->global_weights ||
            !aim_gas_ensemble_ci_same_determinant_basis(base, sector)) continue;
        for (int32_t r = 0; r < sector->n_roots; ++r)
            if (sector->global_weights[r] == 0.0) return 1;
    }
    return 0;
}

static int32_t aim_gas_ensemble_project_unscaled(void *user, int32_t n, double *vector)
{
    aim_gas_ensemble_joint_work *work = (aim_gas_ensemble_joint_work *)user;
    if (!work || !vector || n != work->n_variable) return AIM_ERR_ARG;
    aim_gas_ensemble_point *point = aim_gas_ensemble_current_point(work);
    if (!point) return AIM_ERR_ARG;
    const int32_t n_mo = work->shared->n_mo;
    const size_t mm = (size_t)n_mo * (size_t)n_mo;
    double *K = (double *)calloc(mm, sizeof(double));
    if (!K) return AIM_ERR_NOMEM;
    for (size_t k = 0u; k < work->n_pair; ++k) {
        const int32_t p = work->pair_p[k], q = work->pair_q[k];
        K[(size_t)p * (size_t)n_mo + (size_t)q] = vector[k] / AIM_GAS_SQRT2;
        K[(size_t)q * (size_t)n_mo + (size_t)p] = -vector[k] / AIM_GAS_SQRT2;
    }
    int32_t rc = AIM_OK;
    if (point->project_orbitals) {
        rc = work->shared->exact_axial ? aim_axial_orbitals_project(work->shared->axial, K)
                                       : aim_gas_sym_orbital_projector_apply(point->orbital_projector, K);
        if (rc != AIM_OK) aim_gas_ensemble_note_failure(work, "orbital tangent symmetry projection", rc, 0.0, 0.0);
    }
    if (rc == AIM_OK) for (size_t k = 0u; k < work->n_pair; ++k)
        vector[k] = AIM_GAS_SQRT2 * K[(size_t)work->pair_p[k] * (size_t)n_mo + (size_t)work->pair_q[k]];
    free(K);
    if (rc != AIM_OK) return rc;

    rc = aim_gas_ensemble_ci_intertwiner_project(work, point, vector);
    if (rc != AIM_OK) {
        aim_gas_ensemble_note_failure(work, "weighted CI root-representation tangent projection", rc, 0.0, 0.0);
        return rc;
    }

    if (!work->shared->exact_axial && work->n_ci_symmetry_blocks > 0) {
        /* The root representation can couple complete non-Abelian partner
         * sectors. Project the direct-sum Stiefel tangent as one block so
         * cross-partner orthogonality and equal-weight gauge directions are
         * treated in the same root coordinates as the intertwiner constraint.
         * Blocks that have zero-weight roots are projected immediately below by
         * aim_gas_ensemble_ci_zero_stiefel_project, which invokes the same
         * positive-root projector internally. */
        for (int32_t b = 0; b < work->n_ci_symmetry_blocks; ++b) {
            if (aim_gas_ensemble_ci_block_has_zero_roots(work, &work->ci_symmetry_blocks[b])) continue;
            rc = aim_gas_ensemble_ci_group_stiefel_project(work, point,
                &work->ci_symmetry_blocks[b], vector);
            if (rc != AIM_OK) {
                aim_gas_ensemble_note_failure(work,
                    "weighted CI subgroup-equivariant Stiefel tangent projection", rc, 0.0, 0.0);
                return rc;
            }
        }
        rc = aim_gas_ensemble_ci_zero_stiefel_project(work, point, vector);
        if (rc != AIM_OK) {
            aim_gas_ensemble_note_failure(work,
                "zero-weight CI exact-sector/Stiefel tangent projection", rc, 0.0, 0.0);
            return rc;
        }
    } else {
        for (int32_t b = 0; b < work->n_sector; ++b) {
            aim_gas_ensemble_ci_sector *sector = &work->sectors[b];
            if (!(sector->block_weight > 0.0)) continue;
            const size_t count = (size_t)sector->n_det * (size_t)sector->n_roots;
            double *projected = (double *)calloc(count, sizeof(double));
            if (!projected) return AIM_ERR_NOMEM;
            rc = aim_gasscf_ci_stiefel_project(sector->n_det, sector->n_roots,
                point->ci_roots + sector->ci_offset, sector->block_weights,
                vector + work->n_pair + sector->tangent_offset, AIM_GASSCF_CI_TANGENT_PROJECTIVE,
                aim_gas_ensemble_ci_exact_project, sector, 1e-9, projected);
            if (rc == AIM_OK) memcpy(vector + work->n_pair + sector->tangent_offset,
                                     projected, count * sizeof(double));
            free(projected);
            if (rc != AIM_OK) {
                aim_gas_ensemble_note_failure(work, "state-averaged CI Stiefel tangent projection", rc, 0.0, 0.0);
                return rc;
            }
        }
    }
    return AIM_OK;
}

/* The tangent projection of the joint solver: linear in its argument, applied at unit scale (aim_gasscf_apply_at_unit_scale). The
 * Krylov directions and residuals of the trust subproblem are of any norm; the certificates inside the projection (the Stiefel
 * constraints that are linearly dependent by the symmetry of the roots must be consistent, the gauge and the symmetry action must
 * leave a defect below the tolerance) are tolerances on quantities that are linear in the vector. With the roots of the E
 * multiplet of CH3 symmetric to about 1e-10, the consistency component of the null constraints was 0.2 of its absolute tolerance
 * for a direction whose largest element was 15, in proportion to the norm of the direction, and 5.5 times the tolerance for the
 * first direction scaled by 100: a refusal of the projection (status -9) that depended on the scale of the direction. */
static int32_t aim_gas_ensemble_project(void *user, int32_t n, double *vector)
{
    aim_gas_ensemble_joint_work *work = (aim_gas_ensemble_joint_work *)user;
    if (!work || !vector || n != work->n_variable) return AIM_ERR_ARG;
    return aim_gasscf_apply_at_unit_scale(n, vector, aim_gas_ensemble_project_unscaled, user);
}

/* The power of two that brings a direction of two-norm above one below one, 0 for a direction of at most unit norm. Two
 * implementations of a linear map are compared at unit scale, as the projections are applied (aim_gasscf_apply_at_unit_scale): the
 * difference between them is the rounding of cancellations in the larger terms, in proportion to the direction (1e-15 for a
 * direction of norm 1.1, 4e-11 for one of norm 19 and 1.6e-10 for one of norm 28, with outputs of norm 4e3 and 1.9e3 and entries
 * compared of 0.2 and 0.7), and the Krylov directions of the solver are of any norm. */
static int aim_gas_ensemble_unit_scale_exponent(const double *v, size_t n)
{
    long double norm2 = 0.0L;
    for (size_t i = 0u; i < n; ++i) norm2 += (long double)v[i] * (long double)v[i];
    const double norm = (double)sqrtl(norm2);
    int exponent = 0;
    if (isfinite(norm) && norm > 1.0) (void)frexp(norm, &exponent);
    return exponent > 0 ? exponent : 0;
}

static double aim_gas_ensemble_array_scaled_defect_at(const double *a, const double *b, size_t n, int exponent)
{
    if (!a || !b) return INFINITY;
    double defect = 0.0;
    for (size_t i = 0u; i < n; ++i) {
        if (!isfinite(a[i]) || !isfinite(b[i])) return INFINITY;
        const double ai = ldexp(a[i], -exponent), bi = ldexp(b[i], -exponent);
        const double scale = fmax(1.0, fmax(fabs(ai), fabs(bi)));
        defect = fmax(defect, fabs(ai - bi) / scale);
    }
    return defect;
}

static double aim_gas_ensemble_array_scaled_defect(const double *a, const double *b, size_t n)
{
    return aim_gas_ensemble_array_scaled_defect_at(a, b, n, 0);
}

static int aim_gas_ensemble_test_parent_mixing(
    const aim_gas_ensemble_shared *shared, const double *K)
{
    double kmax = 0.0;
    for (int32_t p = 0; p < shared->n_mo; ++p)
        for (int32_t q = 0; q < shared->n_mo; ++q)
            kmax = fmax(kmax, fabs(K[(size_t)p * (size_t)shared->n_mo + (size_t)q]));
    const double mixing_threshold = 1e-8 * fmax(1.0, kmax);
    for (int32_t p = 0; p < shared->n_mo; ++p) {
        const int32_t lp = aim_gas_sym_label(shared->sym, p);
        if (lp < 0) continue;
        for (int32_t q = p + 1; q < shared->n_mo; ++q) {
            const int32_t lq = aim_gas_sym_label(shared->sym, q);
            if (lq >= 0 && lp != lq &&
                fabs(K[(size_t)p * (size_t)shared->n_mo + (size_t)q]) > mixing_threshold) return 1;
        }
    }
    return 0;
}

static int32_t aim_gas_ensemble_test_compare_explicit_derivative(
    aim_gas_ensemble_joint_work *work, const aim_gas_ensemble_point *point,
    const double *gamma1_transition, const double *gamma2_transition,
    const double *K, const double *dh, const double *deri, const double *dF)
{
    aim_ctx *ctx = work->ctx;
    aim_gas_ensemble_shared *shared = work->shared;
    const size_t na = (size_t)shared->n_active;
    const size_t na2 = na * na;
    const size_t na4 = na2 * na2;
    const size_t mm = (size_t)shared->n_mo * (size_t)shared->n_mo;
    double *dh_full = (double *)calloc(na2, sizeof(double));
    double *eri_full = (double *)calloc(na4, sizeof(double));
    double *dF_full = (double *)calloc(mm, sizeof(double));
    if (!dh_full || !eri_full || !dF_full) {
        free(dh_full); free(eri_full); free(dF_full);
        return AIM_ERR_NOMEM;
    }
    const int32_t rc = aim_gas_orbital_directional_derivatives_ex(
        work->ctx, aim_gas_ensemble_hamiltonian_ints(shared), NULL,
        shared->nao, shared->n_mo, shared->n_inactive, shared->n_active, point->C_mo,
        point->F_inact_ao, point->F_act_ao, point->gamma1, point->gamma2, point->J_active_pairs,
        gamma1_transition, gamma2_transition, 0, K, dh_full, eri_full, dF_full);
    double defect = INFINITY;
    if (rc == AIM_OK) {
        const int exponent = aim_gas_ensemble_unit_scale_exponent(K, mm);
        defect = fmax(aim_gas_ensemble_array_scaled_defect_at(dh, dh_full, na2, exponent),
            fmax(aim_gas_ensemble_array_scaled_defect_at(deri, eri_full, na4, exponent),
                 aim_gas_ensemble_array_scaled_defect_at(dF, dF_full, mm, exponent)));
    }
    free(dh_full); free(eri_full); free(dF_full);
    ++ctx->gasscf_hvp_explicit_oracle_calls;
    if (defect > ctx->gasscf_hvp_explicit_oracle_max_scaled_defect)
        ctx->gasscf_hvp_explicit_oracle_max_scaled_defect = defect;
    if (rc != AIM_OK) return rc;
    return defect <= 2e-10 ? AIM_OK : AIM_ERR_PRECISION;
}

static int32_t aim_gas_ensemble_test_compare_explicit_frame(
    aim_gas_ensemble_joint_work *work, const aim_gas_ensemble_point *point,
    const double *K, double *masked_effect_out)
{
    aim_gas_ensemble_shared *shared = work->shared;
    const size_t nao = (size_t)shared->nao, n_mo = (size_t)shared->n_mo;
    const size_t nn = nao * nao, na = (size_t)shared->n_active;
    const size_t na2 = na * na, na4 = na2 * na2;
    const size_t n_ap = na * (na + 1u) / 2u;
    if (n_ap > SIZE_MAX / nn) return AIM_ERR_RANGE;
    const size_t napnn = n_ap * nn;
    double *C_sub = (double *)calloc(n_mo * nao, sizeof(double));
    double *F_in_sym = (double *)calloc(nn, sizeof(double));
    double *F_act_sym = (double *)calloc(nn, sizeof(double));
    double *h_sym = (double *)calloc(na2, sizeof(double));
    double *eri_sym = (double *)calloc(na4, sizeof(double));
    double *J_sym = (double *)calloc(napnn, sizeof(double));
    double *h_masked = (double *)calloc(na2, sizeof(double));
    double *eri_masked = (double *)calloc(na4, sizeof(double));
    double *F_in_full = (double *)calloc(nn, sizeof(double));
    double *F_act_full = (double *)calloc(nn, sizeof(double));
    double *h_full = (double *)calloc(na2, sizeof(double));
    double *eri_full = (double *)calloc(na4, sizeof(double));
    double *J_full = (double *)calloc(napnn, sizeof(double));
    if (!C_sub || !F_in_sym || !F_act_sym || !h_sym || !eri_sym || !J_sym || !h_masked || !eri_masked ||
        !F_in_full || !F_act_full || !h_full || !eri_full || !J_full) {
        free(C_sub); free(F_in_sym); free(F_act_sym); free(h_sym); free(eri_sym); free(J_sym);
        free(h_masked); free(eri_masked);
        free(F_in_full); free(F_act_full); free(h_full); free(eri_full); free(J_full);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = aim_gas_rotate_mos_exp(shared->n_mo, shared->nao, point->C_mo, K,
        0.05, shared->S_ao, C_sub);
    double e_sym = 0.0, e_full = 0.0;
    if (rc == AIM_OK) rc = aim_gas_eval_ao_and_eri(work->ctx,
        aim_gas_ensemble_hamiltonian_ints(shared), shared->sym, 0,
        shared->nao, shared->n_mo, shared->n_inactive, shared->n_active, C_sub,
        shared->h_ao, shared->v_nn, point->gamma1, F_in_sym, F_act_sym, h_sym, eri_sym, J_sym, &e_sym);
    if (rc == AIM_OK) rc = aim_gas_eval_ao_and_eri(work->ctx,
        aim_gas_ensemble_hamiltonian_ints(shared), NULL, 0,
        shared->nao, shared->n_mo, shared->n_inactive, shared->n_active, C_sub,
        shared->h_ao, shared->v_nn, point->gamma1, F_in_full, F_act_full, h_full, eri_full, J_full, &e_full);
    double defect = INFINITY, masked_effect = 0.0;
    if (rc == AIM_OK) {
        const double energy_defect = isfinite(e_sym) && isfinite(e_full) ?
            fabs(e_sym - e_full) / fmax(1.0, fmax(fabs(e_sym), fabs(e_full))) : INFINITY;
        defect = fmax(aim_gas_ensemble_array_scaled_defect(F_in_sym, F_in_full, nn),
            fmax(aim_gas_ensemble_array_scaled_defect(F_act_sym, F_act_full, nn),
            fmax(aim_gas_ensemble_array_scaled_defect(h_sym, h_full, na2),
            fmax(aim_gas_ensemble_array_scaled_defect(eri_sym, eri_full, na4),
            fmax(aim_gas_ensemble_array_scaled_defect(J_sym, J_full, napnn),
                 energy_defect)))));

        double objective_sym = e_sym, objective_full = e_full;
        for (int32_t b = 0; b < work->n_sector && rc == AIM_OK; ++b) {
            const aim_gas_ensemble_ci_sector *sector = &work->sectors[b];
            const double *roots = point->ci_roots + sector->ci_offset;
            for (int32_t r = 0; r < sector->n_roots && rc == AIM_OK; ++r) {
                if (sector->global_weights[r] == 0.0) continue;
                const double *root = roots + (size_t)r * (size_t)sector->n_det;
                double e_root_sym = 0.0, e_root_full = 0.0, s2 = 0.0;
                rc = aim_gas_ci_expectation(&sector->topo, sector->det_a, sector->det_b,
                    h_sym, eri_sym, 0.0, 0.0, root, &e_root_sym, &s2, NULL);
                if (rc == AIM_OK) rc = aim_gas_ci_expectation(&sector->topo, sector->det_a, sector->det_b,
                    h_full, eri_full, 0.0, 0.0, root, &e_root_full, &s2, NULL);
                if (rc == AIM_OK) {
                    objective_sym += sector->global_weights[r] * e_root_sym;
                    objective_full += sector->global_weights[r] * e_root_full;
                }
            }
        }
        if (rc == AIM_OK) {
            const double objective_defect = isfinite(objective_sym) && isfinite(objective_full) ?
                fabs(objective_sym - objective_full) /
                    fmax(1.0, fmax(fabs(objective_sym), fabs(objective_full))) : INFINITY;
            defect = fmax(defect, objective_defect);
            rc = aim_gas_eval_ao_and_eri(work->ctx,
                aim_gas_ensemble_hamiltonian_ints(shared), shared->sym, 1,
                shared->nao, shared->n_mo, shared->n_inactive, shared->n_active, C_sub,
                shared->h_ao, shared->v_nn, point->gamma1, F_in_sym, F_act_sym,
                h_masked, eri_masked, J_sym, &e_sym);
            if (rc == AIM_OK) {
                masked_effect = fmax(aim_gas_ensemble_array_scaled_defect(h_masked, h_full, na2),
                    aim_gas_ensemble_array_scaled_defect(eri_masked, eri_full, na4));
            }
        }
    }
    free(C_sub); free(F_in_sym); free(F_act_sym); free(h_sym); free(eri_sym); free(J_sym);
    free(h_masked); free(eri_masked);
    free(F_in_full); free(F_act_full); free(h_full); free(eri_full); free(J_full);
    ++work->ctx->gasscf_hvp_explicit_oracle_calls;
    if (defect > work->ctx->gasscf_hvp_explicit_oracle_max_scaled_defect)
        work->ctx->gasscf_hvp_explicit_oracle_max_scaled_defect = defect;
    if (masked_effect > work->ctx->gasscf_hvp_explicit_oracle_max_masked_effect)
        work->ctx->gasscf_hvp_explicit_oracle_max_masked_effect = masked_effect;
    if (masked_effect_out) *masked_effect_out = masked_effect;
    if (rc != AIM_OK) return rc;
    /* Whether the parent mask changes the active tensors is fixture-specific:
     * a same-irrep active space (for example, radial s shells) has no forbidden
     * active h/ERI entries to remove. The dedicated Td/CH3 tests assert a
     * nonzero masked effect when they need that witness. */
    return defect <= 2e-10 ? AIM_OK : AIM_ERR_PRECISION;
}

/* Test-only independent contraction oracle. A finite order-two subgroup of
 * the certified point group can admit K between distinct parent labels. Such
 * a K is projected with its exact subgroup action, then the symmetry-aware
 * analytic derivative is compared with a full explicit JK/pair-J contraction.
 * The current point RDM is already certified under the full group, hence also
 * under every subgroup used here. */
static int32_t aim_gas_ensemble_test_explicit_derivative_oracle(
    aim_gas_ensemble_joint_work *work, const aim_gas_ensemble_point *point,
    const double *gamma1_transition, const double *gamma2_transition,
    const double *K, const double *dh, const double *deri, const double *dF)
{
    if (!work || !point || !K || !dh || !deri || !dF) return AIM_ERR_ARG;
    aim_ctx *ctx = work->ctx;
    aim_gas_ensemble_shared *shared = work->shared;
    if (!ctx || !ctx->gasscf_hvp_reference_verify_enabled || shared->exact_axial ||
        !point->project_orbitals || shared->n_ops < 2) return AIM_OK;

    if (work->n_state_symmetry_ops < shared->n_ops) {
        ctx->gasscf_hvp_explicit_oracle_saw_subgroup = 1;
        if (aim_gas_ensemble_test_parent_mixing(shared, K)) {
            ctx->gasscf_hvp_explicit_oracle_saw_parent_mixing = 1;
            return aim_gas_ensemble_test_compare_explicit_derivative(work, point,
                gamma1_transition, gamma2_transition, K, dh, deri, dF);
        }
    }
    if (work->n_state_symmetry_ops != shared->n_ops || ctx->gasscf_hvp_explicit_oracle_calls > 0)
        return AIM_OK;

    const aim_gas_sym_stabilizer_view *view = &shared->stabilizer_view;
    if (!view->multiplication_table || !view->sym_operation_index) return AIM_ERR_PRECISION;
    const size_t mm = (size_t)shared->n_mo * (size_t)shared->n_mo;
    double *raw_K = (double *)calloc(mm, sizeof(double));
    double *subgroup_K = (double *)calloc(mm, sizeof(double));
    if (!raw_K || !subgroup_K) { free(raw_K); free(subgroup_K); return AIM_ERR_NOMEM; }
    for (size_t k = 0u; k < work->n_pair; ++k) {
        const int32_t p = work->pair_p[k], q = work->pair_q[k];
        const double value = sin(0.731 * (double)(k + 1u)) + 0.37 * cos(0.419 * (double)(k + 2u));
        raw_K[(size_t)p * (size_t)shared->n_mo + (size_t)q] = value;
        raw_K[(size_t)q * (size_t)shared->n_mo + (size_t)p] = -value;
    }
    int32_t rc = AIM_OK;
    for (int32_t op = 1; op < shared->n_ops && rc == AIM_OK; ++op) {
        if (view->multiplication_table[(size_t)op * (size_t)shared->n_ops + (size_t)op] != 0) continue;
        const int32_t subgroup_ops[2] = {0, op};
        aim_gas_sym_orbital_projector *projector = NULL;
        double projector_defect = 0.0;
        rc = aim_gas_sym_stabilizer_orbital_projector_create(view,
            subgroup_ops, 2, &projector, &projector_defect);
        if (rc != AIM_OK) { aim_gas_sym_orbital_projector_destroy(projector); break; }
        memcpy(subgroup_K, raw_K, mm * sizeof(double));
        rc = aim_gas_sym_orbital_projector_apply(projector, subgroup_K);
        aim_gas_sym_orbital_projector_destroy(projector);
        if (rc != AIM_OK) break;
        if (!aim_gas_ensemble_test_parent_mixing(shared, subgroup_K)) continue;
        const size_t na = (size_t)shared->n_active;
        const size_t na2 = na * na;
        const size_t na4 = na2 * na2;
        double *dh_sub = (double *)calloc(na2, sizeof(double));
        double *eri_sub = (double *)calloc(na4, sizeof(double));
        double *dF_sub = (double *)calloc(mm, sizeof(double));
        if (!dh_sub || !eri_sub || !dF_sub) {
            free(dh_sub); free(eri_sub); free(dF_sub); rc = AIM_ERR_NOMEM; break;
        }
        rc = aim_gas_orbital_directional_derivatives_ex(work->ctx,
            aim_gas_ensemble_hamiltonian_ints(shared), shared->sym,
            shared->nao, shared->n_mo, shared->n_inactive, shared->n_active, point->C_mo,
            point->F_inact_ao, point->F_act_ao, point->gamma1, point->gamma2,
            point->J_active_pairs, gamma1_transition, gamma2_transition, 0,
            subgroup_K, dh_sub, eri_sub, dF_sub);
        if (rc == AIM_OK) {
            ctx->gasscf_hvp_explicit_oracle_saw_subgroup = 1;
            double masked_effect = 0.0;
            rc = aim_gas_ensemble_test_compare_explicit_frame(work, point, subgroup_K, &masked_effect);
            if (rc == AIM_OK && masked_effect > 1e-10)
                ctx->gasscf_hvp_explicit_oracle_saw_parent_mixing = 1;
            if (rc == AIM_OK) rc = aim_gas_ensemble_test_compare_explicit_derivative(work, point,
                gamma1_transition, gamma2_transition, subgroup_K, dh_sub, eri_sub, dF_sub);
        }
        free(dh_sub); free(eri_sub); free(dF_sub);
        break;
    }
    free(raw_K); free(subgroup_K);
    return rc;
}

AIM_INTERNAL AIM_MAYBE_UNUSED void aim_gasscf_test_hvp_reference_verify_begin(aim_ctx *ctx)
{
    if (!ctx) return;
    ctx->gasscf_hvp_reference_verify_enabled = 1;
    ctx->gasscf_hvp_reference_verify_t0_ns = aim_sym_now_ns();
    ctx->gasscf_hvp_reference_verify_seen = 0;
    /* AIM_TEST_GASSCF_HVP_VERIFY_STRIDE=k compares only every k-th product after the first 25 (a run that has to end in an hour); the
     * default, 1, compares every product */
    ctx->gasscf_hvp_reference_verify_stride = 1;
    const char *stride_text = getenv("AIM_TEST_GASSCF_HVP_VERIFY_STRIDE");
    if (stride_text) {
        const long stride = strtol(stride_text, NULL, 10);
        if (stride > 1 && stride < 1000000L) ctx->gasscf_hvp_reference_verify_stride = (int32_t)stride;
    }
    ctx->gasscf_hvp_reference_verify_calls = 0;
    ctx->gasscf_hvp_reference_verify_max_scaled_defect = 0.0;
    ctx->gasscf_hvp_reference_verify_saw_orbital = 0;
    ctx->gasscf_hvp_reference_verify_saw_ci = 0;
    ctx->gasscf_hvp_symmetry_verify_calls = 0;
    ctx->gasscf_hvp_symmetry_verify_max_scaled_defect = 0.0;
    ctx->gasscf_hvp_explicit_oracle_calls = 0;
    ctx->gasscf_hvp_explicit_oracle_max_scaled_defect = 0.0;
    ctx->gasscf_hvp_explicit_oracle_max_masked_effect = 0.0;
    ctx->gasscf_hvp_explicit_oracle_saw_subgroup = 0;
    ctx->gasscf_hvp_explicit_oracle_saw_parent_mixing = 0;
    ctx->gasscf_parent_frame_projector_verify_calls = 0;
    ctx->gasscf_parent_frame_projector_verify_max_scaled_defect = 0.0;
    ctx->gasscf_parent_frame_projector_verify_min_subgroup_norm = 0.0;
    ctx->gasscf_parent_frame_projector_verify_max_leakage_ratio = 0.0;
}

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_test_hvp_reference_verify_end(
    aim_ctx *ctx, int64_t *calls_out, double *max_scaled_defect_out,
    int32_t *saw_orbital_out, int32_t *saw_ci_out,
    int64_t *explicit_calls_out, double *explicit_max_scaled_defect_out,
    double *explicit_max_masked_effect_out,
    int32_t *explicit_saw_subgroup_out, int32_t *explicit_saw_parent_mixing_out,
    int64_t *symmetry_calls_out, double *symmetry_max_scaled_defect_out)
{
    if (!ctx || !ctx->gasscf_hvp_reference_verify_enabled || !calls_out || !max_scaled_defect_out ||
        !saw_orbital_out || !saw_ci_out || !explicit_calls_out || !explicit_max_scaled_defect_out ||
        !explicit_max_masked_effect_out || !explicit_saw_subgroup_out || !explicit_saw_parent_mixing_out ||
        !symmetry_calls_out || !symmetry_max_scaled_defect_out)
        return AIM_ERR_ARG;
    ctx->gasscf_hvp_reference_verify_enabled = 0;
    *calls_out = ctx->gasscf_hvp_reference_verify_calls;
    *max_scaled_defect_out = ctx->gasscf_hvp_reference_verify_max_scaled_defect;
    *saw_orbital_out = ctx->gasscf_hvp_reference_verify_saw_orbital;
    *saw_ci_out = ctx->gasscf_hvp_reference_verify_saw_ci;
    *explicit_calls_out = ctx->gasscf_hvp_explicit_oracle_calls;
    *explicit_max_scaled_defect_out = ctx->gasscf_hvp_explicit_oracle_max_scaled_defect;
    *explicit_max_masked_effect_out = ctx->gasscf_hvp_explicit_oracle_max_masked_effect;
    *explicit_saw_subgroup_out = ctx->gasscf_hvp_explicit_oracle_saw_subgroup;
    *explicit_saw_parent_mixing_out = ctx->gasscf_hvp_explicit_oracle_saw_parent_mixing;
    *symmetry_calls_out = ctx->gasscf_hvp_symmetry_verify_calls;
    *symmetry_max_scaled_defect_out = ctx->gasscf_hvp_symmetry_verify_max_scaled_defect;
    return AIM_OK;
}

static int32_t aim_gas_ensemble_hvp_reference(void *user, int32_t n, const double *v, double *Hv)
{
    aim_gas_ensemble_joint_work *work = (aim_gas_ensemble_joint_work *)user;
    if (!work || !v || !Hv || n != work->n_variable) return AIM_ERR_ARG;
    aim_gas_ensemble_point *point = aim_gas_ensemble_current_point(work);
    if (!point) return AIM_ERR_ARG;
    aim_gas_ensemble_shared *shared = work->shared;
    const int32_t nao = shared->nao, n_mo = shared->n_mo, n_inact = shared->n_inactive, n_act = shared->n_active;
    const size_t mm = (size_t)n_mo * (size_t)n_mo;
    const size_t na = (size_t)n_act, na2 = na * na, na4 = na2 * na2;
    memset(Hv, 0, (size_t)n * sizeof(double));
    double *K = (double *)calloc(mm, sizeof(double));
    double *dh = (double *)calloc(na2, sizeof(double));
    double *deri = (double *)calloc(na4, sizeof(double));
    double *dF = (double *)calloc(mm, sizeof(double));
    if (!K || !dh || !deri || !dF) {
        free(K); free(dh); free(deri); free(dF);
        return AIM_ERR_NOMEM;
    }
    for (size_t k = 0u; k < work->n_pair; ++k) {
        const int32_t p = work->pair_p[k], q = work->pair_q[k];
        K[(size_t)p * (size_t)n_mo + (size_t)q] = v[k] / AIM_GAS_SQRT2;
        K[(size_t)q * (size_t)n_mo + (size_t)p] = -v[k] / AIM_GAS_SQRT2;
    }
    int32_t rc = AIM_OK;
    if (point->project_orbitals) rc = shared->exact_axial ? aim_axial_orbitals_project(shared->axial, K)
                                                          : aim_gas_sym_orbital_projector_apply(point->orbital_projector, K);
    if (rc != AIM_OK) aim_gas_ensemble_note_failure(work, "orbital HVP symmetry projection", rc, 0.0, 0.0);
    /* This reference orbital block contains no CI transition RDM. Point
     * update certified the full finite parent density symmetry, and the
     * exact full-group projector above certifies K when this condition holds. */
    const int32_t apply_parent_masks = aim_gas_ensemble_parent_masks_certified(work, point);
    if (rc == AIM_OK && work->n_pair > 0u) rc = aim_gas_orbital_directional_derivatives(
        work->ctx, aim_gas_ensemble_hamiltonian_ints(shared), shared->sym,
        nao, n_mo, n_inact, n_act, point->C_mo,
        point->F_inact_ao, point->F_act_ao, point->gamma1, point->gamma2, point->J_active_pairs,
        apply_parent_masks, K, dh, deri, dF);
    if (rc != AIM_OK && work->diagnostic_status == AIM_OK)
        aim_gas_ensemble_note_failure(work, "analytic orbital directional derivatives", rc, 0.0, 0.0);
    if (rc == AIM_OK && work->n_pair > 0u) {
        for (size_t k = 0u; k < work->n_pair; ++k) {
            const int32_t p = work->pair_p[k], q = work->pair_q[k];
            Hv[k] = (2.0 / AIM_GAS_SQRT2) *
                (dF[(size_t)q * (size_t)n_mo + (size_t)p] - dF[(size_t)p * (size_t)n_mo + (size_t)q]);
            double comm_gradient = 0.0;
            for (int32_t a = 0; a < n_mo; ++a) for (int32_t b = a + 1; b < n_mo; ++b) {
                double z = 0.0;
                if (a == p) z += K[(size_t)q * (size_t)n_mo + (size_t)b];
                if (a == q) z -= K[(size_t)p * (size_t)n_mo + (size_t)b];
                if (b == q) z -= K[(size_t)a * (size_t)n_mo + (size_t)p];
                if (b == p) z += K[(size_t)a * (size_t)n_mo + (size_t)q];
                const double g = 2.0 * (point->F_generalized_mo[(size_t)b * (size_t)n_mo + (size_t)a] -
                                        point->F_generalized_mo[(size_t)a * (size_t)n_mo + (size_t)b]);
                comm_gradient += g * z;
            }
            Hv[k] -= 0.5 * comm_gradient / AIM_GAS_SQRT2;
        }
    }

    for (int32_t b = 0; b < work->n_sector && rc == AIM_OK; ++b) {
        aim_gas_ensemble_ci_sector *sector = &work->sectors[b];
        if (!(sector->block_weight > 0.0)) continue;
        const size_t count = (size_t)sector->n_det * (size_t)sector->n_roots;
        double *dH_roots = (double *)calloc(count, sizeof(double));
        double *ci_hv = (double *)calloc(count, sizeof(double));
        double *mixed = (double *)calloc(work->n_pair ? work->n_pair : 1u, sizeof(double));
        if (!dH_roots || !ci_hv || !mixed) {
            free(dH_roots); free(ci_hv); free(mixed); rc = AIM_ERR_NOMEM; break;
        }
        const double *roots = point->ci_roots + sector->ci_offset;
        double k_max = 0.0;
        for (size_t i = 0u; i < mm; ++i) k_max = fmax(k_max, fabs(K[i]));
        if (k_max > 0.0) {
            for (int32_t r = 0; r < sector->n_roots && rc == AIM_OK; ++r)
                rc = aim_gas_ci_integral_derivative_apply(&sector->topo, sector->det_a, sector->det_b,
                    dh, deri, roots + (size_t)r * (size_t)sector->n_det,
                    dH_roots + (size_t)r * (size_t)sector->n_det);
        }
        if (rc != AIM_OK && work->diagnostic_status == AIM_OK)
            aim_gas_ensemble_note_failure(work, "CI Hamiltonian orbital derivative action", rc, 0.0, 0.0);
        if (rc == AIM_OK) rc = aim_gasscf_ci_weighted_hvp(sector->n_det, sector->n_roots,
            roots, sector->block_weights, v + work->n_pair + sector->tangent_offset, dH_roots,
            AIM_GASSCF_CI_TANGENT_PROJECTIVE, aim_gas_ensemble_ci_h_apply,
            aim_gas_ensemble_ci_exact_project, sector, 1e-9, ci_hv);
        if (rc != AIM_OK && work->diagnostic_status == AIM_OK)
            aim_gas_ensemble_note_failure(work, "weighted CI Stiefel Hessian action", rc, 0.0, 0.0);
        if (rc == AIM_OK) for (size_t i = 0u; i < count; ++i)
            Hv[work->n_pair + sector->tangent_offset + i] = sector->block_weight * ci_hv[i];
        for (int32_t r = 0; r < sector->n_roots && rc == AIM_OK; ++r) {
            const double weight = sector->global_weights[r];
            if (weight == 0.0) continue;
            memset(mixed, 0, (work->n_pair ? work->n_pair : 1u) * sizeof(double));
            rc = aim_gas_ci_mixed_orbital_gradient(work->ctx,
                aim_gas_ensemble_hamiltonian_ints(shared), shared->sym,
                nao, n_mo, n_inact, n_act, point->C_mo, point->F_inact_ao, &sector->topo,
                sector->det_a, sector->det_b,
                roots + (size_t)r * (size_t)sector->n_det,
                v + work->n_pair + sector->tangent_offset + (size_t)r * (size_t)sector->n_det,
                point->J_active_pairs, work->n_pair, work->pair_p, work->pair_q, mixed);
            if (rc != AIM_OK && work->diagnostic_status == AIM_OK)
                aim_gas_ensemble_note_failure(work, "mixed CI-orbital Hessian block", rc, 0.0, 0.0);
            if (rc == AIM_OK) for (size_t k = 0u; k < work->n_pair; ++k)
                Hv[k] += weight * mixed[k] / AIM_GAS_SQRT2;
        }
        free(dH_roots); free(ci_hv); free(mixed);
    }
    free(K); free(dh); free(deri); free(dF);
    if (rc == AIM_OK) {
        rc = aim_gas_ensemble_project(user, n, Hv);
        if (rc != AIM_OK && work->diagnostic_status == AIM_OK)
            aim_gas_ensemble_note_failure(work, "projected joint Hessian output", rc, 0.0, 0.0);
    }
    return rc;
}

static int32_t aim_gas_ensemble_transition_rdms(
    const aim_gas_ensemble_joint_work *work, const aim_gas_ensemble_point *point, const double *vector,
    double *gamma1_transition, double *gamma2_transition)
{
    if (!work || !point || !vector || !gamma1_transition || !gamma2_transition || work->shared->n_active < 1)
        return AIM_ERR_ARG;
    const size_t na = (size_t)work->shared->n_active;
    const size_t na2 = na * na, na4 = na2 * na2;
    double *gamma1 = (double *)calloc(na2, sizeof(double));
    double *gamma_spin = (double *)calloc(na2, sizeof(double));
    double *gamma2 = (double *)calloc(na4, sizeof(double));
    if (!gamma1 || !gamma_spin || !gamma2) {
        free(gamma1); free(gamma_spin); free(gamma2);
        return AIM_ERR_NOMEM;
    }
    memset(gamma1_transition, 0, na2 * sizeof(double));
    memset(gamma2_transition, 0, na4 * sizeof(double));
    int32_t rc = AIM_OK;
    for (int32_t b = 0; b < work->n_sector && rc == AIM_OK; ++b) {
        const aim_gas_ensemble_ci_sector *sector = &work->sectors[b];
        if (!(sector->block_weight > 0.0)) continue;
        const double *roots = point->ci_roots + sector->ci_offset;
        for (int32_t r = 0; r < sector->n_roots && rc == AIM_OK; ++r) {
            const double weight = sector->global_weights[r];
            if (weight == 0.0) continue;
            const double *dc = vector + work->n_pair + sector->tangent_offset +
                (size_t)r * (size_t)sector->n_det;
            aim_gas_ci_build_rdms(&sector->topo, sector->det_a, sector->det_b,
                roots + (size_t)r * (size_t)sector->n_det, dc, gamma1, gamma_spin, gamma2);
            for (size_t i = 0; i < na2; ++i) gamma1_transition[i] += weight * gamma1[i];
            for (size_t i = 0; i < na4; ++i) gamma2_transition[i] += weight * gamma2[i];
        }
    }
    free(gamma1); free(gamma_spin); free(gamma2);
    return rc;
}

static int32_t aim_gas_mat_is_symmetric(int32_t n, const double *A, double tol)
{
    if (!A || n < 0) return 0;
    for (int32_t i = 0; i < n; ++i)
        for (int32_t j = i + 1; j < n; ++j)
            if (fabs(A[(size_t)i * (size_t)n + (size_t)j] -
                     A[(size_t)j * (size_t)n + (size_t)i]) > tol) return 0;
    return 1;
}

static int32_t aim_gas_ensemble_ensure_mo_eri_occ(
    aim_gas_ensemble_joint_work *work,
    aim_gas_ensemble_point *point)
{
    if (!work || !point || !work->shared) return AIM_ERR_ARG;
    if (point->mo_eri_occ_valid) return AIM_OK;
    if (point->mo_eri_occ_attempted) return AIM_ERR_UNSUPPORTED;
    point->mo_eri_occ_attempted = 1;
    aim_gas_ensemble_shared *shared = work->shared;
    const aim_ints *ints = aim_gas_ensemble_hamiltonian_ints(shared);
    const int32_t nao = shared->nao, n_mo = shared->n_mo;
    const int32_t n_inact = shared->n_inactive, n_act = shared->n_active;
    const int32_t n_occ = n_inact + n_act;
    if (!ints || n_act < 1 || n_occ < 1 || n_mo < 1 || n_mo > 96 || n_occ > n_mo)
        return AIM_ERR_UNSUPPORTED;
    const size_t nm = (size_t)n_mo, no = (size_t)n_occ, na_ao = (size_t)nao;
    const size_t mm = nm * nm, nn = na_ao * na_ao;
    if (no > 2097152u / mm / nm) return AIM_ERR_UNSUPPORTED;
    const size_t e_count = no * nm * mm;
    if (!point->mo_eri_occ) point->mo_eri_occ = (double *)malloc(e_count * sizeof(double));
    if (!point->F_inact_mo_cache) point->F_inact_mo_cache = (double *)malloc(mm * sizeof(double));
    if (!point->F_tot_mo_cache) point->F_tot_mo_cache = (double *)malloc(mm * sizeof(double));
    if (!point->mo_eri_occ || !point->F_inact_mo_cache || !point->F_tot_mo_cache)
        return AIM_ERR_NOMEM;

    const size_t chunk_cap = 64u;
    double *M_chunk = (double *)malloc(chunk_cap * nn * sizeof(double));
    double *J_chunk = (double *)malloc(chunk_cap * nn * sizeof(double));
    double *tmp = (double *)malloc(nm * na_ao * sizeof(double));
    double *F_tot_ao = (double *)malloc(nn * sizeof(double));
    double *B = (double *)malloc(mm * sizeof(double));
    int32_t *pk = (int32_t *)malloc(chunk_cap * sizeof(int32_t));
    int32_t *pr = (int32_t *)malloc(chunk_cap * sizeof(int32_t));
    if (!M_chunk || !J_chunk || !tmp || !F_tot_ao || !B || !pk || !pr) {
        free(M_chunk); free(J_chunk); free(tmp); free(F_tot_ao); free(B); free(pk); free(pr);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = AIM_OK;
    for (size_t u = 0u; u < nn; ++u) F_tot_ao[u] = point->F_inact_ao[u] + point->F_act_ao[u];
    rc = aim_dgemm(0, 0, n_mo, nao, nao, 1.0, point->C_mo, point->F_inact_ao, 0.0, tmp);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_mo, n_mo, nao, 1.0, tmp, point->C_mo, 0.0, point->F_inact_mo_cache);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_mo, nao, nao, 1.0, point->C_mo, F_tot_ao, 0.0, tmp);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_mo, n_mo, nao, 1.0, tmp, point->C_mo, 0.0, point->F_tot_mo_cache);

    int32_t cur = 0;
    for (int32_t k = 0; k < n_occ && rc == AIM_OK; ++k) {
        const double *ck = point->C_mo + (size_t)k * na_ao;
        for (int32_t r = k; r < n_mo && rc == AIM_OK; ++r) {
            const double *cr = point->C_mo + (size_t)r * na_ao;
            double *M = M_chunk + (size_t)cur * nn;
            for (size_t mu = 0u; mu < na_ao; ++mu) {
                const double ckm = ck[mu], crm = cr[mu];
                double *row = M + mu * na_ao;
                for (size_t nu = 0u; nu < na_ao; ++nu)
                    row[nu] = 0.5 * (ckm * cr[nu] + crm * ck[nu]);
            }
            pk[cur] = k;
            pr[cur] = r;
            ++cur;
            const int flush = (cur == (int32_t)chunk_cap) || (k == n_occ - 1 && r == n_mo - 1);
            if (!flush) continue;
            rc = aim_ints_jk(work->ctx, ints, cur, M_chunk, 0.0, J_chunk, NULL, NULL);
            for (int32_t c = 0; c < cur && rc == AIM_OK; ++c) {
                const double *Jc = J_chunk + (size_t)c * nn;
                rc = aim_dgemm(0, 0, n_mo, nao, nao, 1.0, point->C_mo, Jc, 0.0, tmp);
                if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_mo, n_mo, nao, 1.0, tmp, point->C_mo, 0.0, B);
                if (rc != AIM_OK) break;
                const size_t kk = (size_t)pk[c], rr = (size_t)pr[c];
                memcpy(point->mo_eri_occ + (kk * nm + rr) * mm, B, mm * sizeof(double));
                if (rr < no && rr != kk)
                    memcpy(point->mo_eri_occ + (rr * nm + kk) * mm, B, mm * sizeof(double));
            }
            cur = 0;
        }
    }
    free(M_chunk); free(J_chunk); free(tmp); free(F_tot_ao); free(B); free(pk); free(pr);
    if (rc == AIM_OK) point->mo_eri_occ_valid = 1;
    return rc;
}

static int32_t aim_gas_mo_fock_from_weights(
    int32_t n_mo, int32_t n_occ, const double *E, const double *W,
    double *J_buf, double *A_buf, double *F_out)
{
    const size_t nm = (size_t)n_mo, no = (size_t)n_occ, mm = nm * nm;
    int32_t rc = aim_dgemv(1, (int32_t)(no * nm), (int32_t)mm, 1.0, E, W, 0.0, J_buf);
    if (rc != AIM_OK) return rc;
    memset(A_buf, 0, mm * sizeof(double));
    for (size_t k = 0u; k < no; ++k) {
        const double *wk = W + k * nm;
        int any = 0;
        for (size_t r = 0u; r < nm; ++r) if (wk[r] != 0.0) { any = 1; break; }
        if (!any) continue;
        const double *ek = E + k * nm * mm;
        for (size_t q = 0u; q < nm; ++q) {
            const double *ekq = ek + q * mm;
            for (size_t p = 0u; p < nm; ++p) {
                const double *ekqp = ekq + p * nm;
                double sum = 0.0;
                for (size_t r = 0u; r < nm; ++r) sum += wk[r] * ekqp[r];
                A_buf[p * nm + q] += sum;
            }
        }
    }
    for (size_t p = 0u; p < nm; ++p)
        for (size_t q = 0u; q < nm; ++q)
            F_out[p * nm + q] = J_buf[p * nm + q] - 0.25 * (A_buf[p * nm + q] + A_buf[q * nm + p]);
    return AIM_OK;
}

static int32_t aim_gas_orbital_directional_derivatives_mo(
    aim_gas_sym *gs, int32_t n_mo, int32_t n_inact, int32_t n_act,
    const double *E, const double *F_inact_mo, const double *F_tot_mo,
    const double *gamma1_act, const double *gamma2_act,
    const double *gamma1_transition, const double *gamma2_transition,
    int32_t apply_parent_masks, const double *K_mo,
    double *dh_eff_out, double *deri_act_out, double *dF_gen_out)
{
    const int32_t n_occ = n_inact + n_act;
    const size_t nm = (size_t)n_mo, na = (size_t)n_act, no = (size_t)n_occ;
    const size_t mm = nm * nm, na2 = na * na, na4 = na2 * na2;
    double k_max = 0.0;
    for (size_t i = 0u; i < mm; ++i) k_max = fmax(k_max, fabs(K_mo[i]));

    if (k_max == 0.0) {
        memset(dh_eff_out, 0, na2 * sizeof(double));
        memset(deri_act_out, 0, na4 * sizeof(double));
        memset(dF_gen_out, 0, mm * sizeof(double));
        if (!gamma1_transition) return AIM_OK;
        double g1_max = 0.0, g2_max = 0.0;
        for (size_t i = 0u; i < na2; ++i) g1_max = fmax(g1_max, fabs(gamma1_transition[i]));
        for (size_t i = 0u; i < na4; ++i) g2_max = fmax(g2_max, fabs(gamma2_transition[i]));
        if (g1_max == 0.0 && g2_max == 0.0) return AIM_OK;
        double *W = (double *)calloc(no * nm, sizeof(double));
        double *J_buf = (double *)malloc(mm * sizeof(double));
        double *A_buf = (double *)malloc(mm * sizeof(double));
        double *FA_mo = (double *)calloc(mm, sizeof(double));
        double *Q_tr = (double *)calloc(nm * na, sizeof(double));
        if (!W || !J_buf || !A_buf || !FA_mo || !Q_tr) {
            free(W); free(J_buf); free(A_buf); free(FA_mo); free(Q_tr);
            return AIM_ERR_NOMEM;
        }
        int32_t rc = AIM_OK;
        if (n_inact > 0 && g1_max > 0.0) {
            for (int32_t t = 0; t < n_act; ++t)
                for (int32_t u = 0; u < n_act; ++u)
                    W[(size_t)(n_inact + t) * nm + (size_t)(n_inact + u)] =
                        gamma1_transition[(size_t)t * na + (size_t)u];
            rc = aim_gas_mo_fock_from_weights(n_mo, n_occ, E, W, J_buf, A_buf, FA_mo);
        }
        if (rc == AIM_OK) {
            for (int32_t v = 0; v < n_act; ++v) {
                for (int32_t w = v; w < n_act; ++w) {
                    const double *Evw = E + (((size_t)(n_inact + w) * nm) + (size_t)(n_inact + v)) * mm;
                    for (int32_t t = 0; t < n_act; ++t) {
                        for (int32_t p = 0; p < n_mo; ++p) {
                            const double *Ep = Evw + (size_t)p * nm + (size_t)n_inact;
                            double acc = 0.0;
                            for (int32_t u = 0; u < n_act; ++u) {
                                const double gval = (v == w)
                                    ? aim_gas_eri_val(n_act, gamma2_transition, t, u, v, v)
                                    : (aim_gas_eri_val(n_act, gamma2_transition, t, u, v, w) +
                                       aim_gas_eri_val(n_act, gamma2_transition, t, u, w, v));
                                acc += Ep[u] * gval;
                            }
                            Q_tr[(size_t)p * na + (size_t)t] += acc;
                        }
                    }
                }
            }
            for (int32_t p = 0; p < n_mo; ++p) {
                for (int32_t i = 0; i < n_inact; ++i)
                    dF_gen_out[(size_t)p * nm + (size_t)i] = 2.0 * FA_mo[(size_t)p * nm + (size_t)i];
                for (int32_t t = 0; t < n_act; ++t) {
                    double acc = Q_tr[(size_t)p * na + (size_t)t];
                    for (int32_t u = 0; u < n_act; ++u)
                        acc += F_inact_mo[(size_t)p * nm + (size_t)(n_inact + u)] *
                               gamma1_transition[(size_t)t * na + (size_t)u];
                    dF_gen_out[(size_t)p * nm + (size_t)(n_inact + t)] = acc;
                }
            }
        }
        free(W); free(J_buf); free(A_buf); free(FA_mo); free(Q_tr);
        return rc;
    }

    double *W_in = (double *)calloc(no * nm, sizeof(double));
    double *W_tot = (double *)calloc(no * nm, sizeof(double));
    double *J_buf = (double *)malloc(mm * sizeof(double));
    double *A_buf = (double *)malloc(mm * sizeof(double));
    double *FI_dot = (double *)malloc(mm * sizeof(double));
    double *F_tot_dot = (double *)malloc(mm * sizeof(double));
    double *E_act = (double *)malloc(nm * nm * na * sizeof(double));
    double *Z = (double *)malloc(na * na * nm * na * sizeof(double));
    double *E_vw_act = (double *)malloc(nm * na * sizeof(double));
    double *T_dot = (double *)malloc(nm * na * sizeof(double));
    double *Q_dot = (double *)calloc(nm * na, sizeof(double));
    if (!W_in || !W_tot || !J_buf || !A_buf || !FI_dot || !F_tot_dot ||
        !E_act || !Z || !E_vw_act || !T_dot || !Q_dot) {
        free(W_in); free(W_tot); free(J_buf); free(A_buf); free(FI_dot); free(F_tot_dot);
        free(E_act); free(Z); free(E_vw_act); free(T_dot); free(Q_dot);
        return AIM_ERR_NOMEM;
    }
    for (int32_t i = 0; i < n_inact; ++i)
        for (int32_t r = 0; r < n_mo; ++r)
            W_in[(size_t)i * nm + (size_t)r] = 4.0 * K_mo[(size_t)i * nm + (size_t)r];
    memcpy(W_tot, W_in, no * nm * sizeof(double));
    const double *K_act = K_mo + (size_t)n_inact * nm;
    for (int32_t u = 0; u < n_act; ++u) {
        double *wu = W_tot + (size_t)(n_inact + u) * nm;
        for (int32_t t = 0; t < n_act; ++t) {
            const double g = 2.0 * gamma1_act[(size_t)u * na + (size_t)t];
            if (g == 0.0) continue;
            const double *kt = K_act + (size_t)t * nm;
            for (int32_t r = 0; r < n_mo; ++r) wu[r] += g * kt[r];
        }
    }
    if (gamma1_transition) {
        for (int32_t t = 0; t < n_act; ++t)
            for (int32_t u = 0; u < n_act; ++u)
                W_tot[(size_t)(n_inact + t) * nm + (size_t)(n_inact + u)] +=
                    gamma1_transition[(size_t)t * na + (size_t)u];
    }

    int32_t rc = aim_gas_mo_fock_from_weights(n_mo, n_occ, E, W_in, J_buf, A_buf, FI_dot);
    if (rc == AIM_OK) rc = aim_gas_mo_fock_from_weights(n_mo, n_occ, E, W_tot, J_buf, A_buf, F_tot_dot);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_mo, n_mo, n_mo, 1.0, K_mo, F_inact_mo, 1.0, FI_dot);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_mo, n_mo, n_mo, 1.0, F_inact_mo, K_mo, 1.0, FI_dot);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_mo, n_mo, n_mo, 1.0, K_mo, F_tot_mo, 1.0, F_tot_dot);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_mo, n_mo, n_mo, 1.0, F_tot_mo, K_mo, 1.0, F_tot_dot);

    if (rc == AIM_OK) {
        for (int32_t t = 0; t < n_act; ++t)
            for (int32_t u = 0; u < n_act; ++u)
                dh_eff_out[(size_t)t * na + (size_t)u] =
                    FI_dot[(size_t)(n_inact + t) * nm + (size_t)(n_inact + u)];
        for (int32_t w = 0; w < n_act && rc == AIM_OK; ++w) {
            const double *Ew = E + (size_t)(n_inact + w) * nm * mm;
            for (int32_t r = 0; r < n_mo; ++r) {
                const double *Ewr = Ew + (size_t)r * mm;
                double *dst_r = E_act + (size_t)r * nm * na;
                for (int32_t p = 0; p < n_mo; ++p)
                    memcpy(dst_r + (size_t)p * na, Ewr + (size_t)p * nm + (size_t)n_inact, na * sizeof(double));
            }
            rc = aim_dgemm(0, 0, n_act, n_mo * n_act, n_mo, 1.0, K_act, E_act, 0.0,
                           Z + (size_t)w * na * nm * na);
        }
    }

    if (rc == AIM_OK) {
        memset(deri_act_out, 0, na4 * sizeof(double));
        for (int32_t v = 0; v < n_act && rc == AIM_OK; ++v) {
            for (int32_t w = v; w < n_act && rc == AIM_OK; ++w) {
                const double *Evw = E + (((size_t)(n_inact + w) * nm) + (size_t)(n_inact + v)) * mm;
                const double *Zwv = Z + ((size_t)w * na + (size_t)v) * nm * na;
                const double *Zvw = Z + ((size_t)v * na + (size_t)w) * nm * na;
                for (size_t i = 0u; i < nm * na; ++i) T_dot[i] = Zwv[i] + Zvw[i];
                for (int32_t r = 0; r < n_mo; ++r)
                    memcpy(E_vw_act + (size_t)r * na, Evw + (size_t)r * nm + (size_t)n_inact, na * sizeof(double));
                rc = aim_dgemm(0, 0, n_mo, n_act, n_mo, 1.0, K_mo, E_vw_act, 1.0, T_dot);
                if (rc == AIM_OK)
                    rc = aim_dgemm(0, 1, n_mo, n_act, n_mo, 1.0, Evw, K_act, 1.0, T_dot);
                if (rc != AIM_OK) break;
                for (int32_t t = 0; t < n_act; ++t) {
                    const double *td_t = T_dot + (size_t)(n_inact + t) * na;
                    for (int32_t u = 0; u < n_act; ++u) {
                        const double val = td_t[u];
                        deri_act_out[((((size_t)t * na + (size_t)u) * na + (size_t)v) * na + (size_t)w)] = val;
                        deri_act_out[((((size_t)t * na + (size_t)u) * na + (size_t)w) * na + (size_t)v)] = val;
                    }
                }
                for (int32_t t = 0; t < n_act; ++t) {
                    for (int32_t p = 0; p < n_mo; ++p) {
                        const double *tp = T_dot + (size_t)p * na;
                        double acc = 0.0;
                        for (int32_t u = 0; u < n_act; ++u) {
                            const double gval = (v == w)
                                ? aim_gas_eri_val(n_act, gamma2_act, t, u, v, v)
                                : (aim_gas_eri_val(n_act, gamma2_act, t, u, v, w) +
                                   aim_gas_eri_val(n_act, gamma2_act, t, u, w, v));
                            acc += tp[u] * gval;
                        }
                        Q_dot[(size_t)p * na + (size_t)t] += acc;
                    }
                }
            }
        }
        if (rc == AIM_OK && gs && apply_parent_masks) {
            (void)aim_gas_sym_mask_h(gs, n_act, dh_eff_out);
            (void)aim_gas_sym_mask_eri(gs, n_act, deri_act_out);
        }
    }
    if (rc == AIM_OK) {
        memset(dF_gen_out, 0, mm * sizeof(double));
        for (int32_t p = 0; p < n_mo; ++p) {
            for (int32_t i = 0; i < n_inact; ++i)
                dF_gen_out[(size_t)p * nm + (size_t)i] = 2.0 * F_tot_dot[(size_t)p * nm + (size_t)i];
            for (int32_t t = 0; t < n_act; ++t) {
                double acc = Q_dot[(size_t)p * na + (size_t)t];
                for (int32_t u = 0; u < n_act; ++u)
                    acc += FI_dot[(size_t)p * nm + (size_t)(n_inact + u)] *
                           gamma1_act[(size_t)t * na + (size_t)u];
                dF_gen_out[(size_t)p * nm + (size_t)(n_inact + t)] = acc;
            }
        }
        if (gamma1_transition) {
            memset(Q_dot, 0, nm * na * sizeof(double));
            for (int32_t v = 0; v < n_act; ++v) {
                for (int32_t w = v; w < n_act; ++w) {
                    const double *Evw = E + (((size_t)(n_inact + w) * nm) + (size_t)(n_inact + v)) * mm;
                    for (int32_t t = 0; t < n_act; ++t) {
                        for (int32_t p = 0; p < n_mo; ++p) {
                            const double *Ep = Evw + (size_t)p * nm + (size_t)n_inact;
                            double acc = 0.0;
                            for (int32_t u = 0; u < n_act; ++u) {
                                const double gval = (v == w)
                                    ? aim_gas_eri_val(n_act, gamma2_transition, t, u, v, v)
                                    : (aim_gas_eri_val(n_act, gamma2_transition, t, u, v, w) +
                                       aim_gas_eri_val(n_act, gamma2_transition, t, u, w, v));
                                acc += Ep[u] * gval;
                            }
                            Q_dot[(size_t)p * na + (size_t)t] += acc;
                        }
                    }
                }
            }
            for (int32_t p = 0; p < n_mo; ++p) {
                for (int32_t t = 0; t < n_act; ++t) {
                    double acc = Q_dot[(size_t)p * na + (size_t)t];
                    for (int32_t u = 0; u < n_act; ++u)
                        acc += F_inact_mo[(size_t)p * nm + (size_t)(n_inact + u)] *
                               gamma1_transition[(size_t)t * na + (size_t)u];
                    dF_gen_out[(size_t)p * nm + (size_t)(n_inact + t)] += acc;
                }
            }
        }
    }
    free(W_in); free(W_tot); free(J_buf); free(A_buf); free(FI_dot); free(F_tot_dot);
    free(E_act); free(Z); free(E_vw_act); free(T_dot); free(Q_dot);
    return rc;
}

static int32_t aim_gas_ensemble_hvp_fused(void *user, int32_t n, const double *v, double *Hv)
{
    aim_gas_ensemble_joint_work *work = (aim_gas_ensemble_joint_work *)user;
    if (!work || !v || !Hv || n != work->n_variable) return AIM_ERR_ARG;
    aim_gas_ensemble_point *point = aim_gas_ensemble_current_point(work);
    if (!point) return AIM_ERR_ARG;
    aim_gas_ensemble_shared *shared = work->shared;
    const int32_t nao = shared->nao, n_mo = shared->n_mo, n_inact = shared->n_inactive, n_act = shared->n_active;
    const size_t mm = (size_t)n_mo * (size_t)n_mo;
    const size_t na = (size_t)n_act, na2 = na * na, na4 = na2 * na2;
    memset(Hv, 0, (size_t)n * sizeof(double));
    double *K = (double *)calloc(mm, sizeof(double));
    double *dh = (double *)calloc(na2, sizeof(double));
    double *deri = (double *)calloc(na4, sizeof(double));
    double *dF = (double *)calloc(mm, sizeof(double));
    double *gamma1_transition = work->n_pair ? (double *)calloc(na2, sizeof(double)) : NULL;
    double *gamma2_transition = work->n_pair ? (double *)calloc(na4, sizeof(double)) : NULL;
    if (!K || !dh || !deri || !dF || (work->n_pair && (!gamma1_transition || !gamma2_transition))) {
        free(K); free(dh); free(deri); free(dF); free(gamma1_transition); free(gamma2_transition);
        return AIM_ERR_NOMEM;
    }
    for (size_t k = 0u; k < work->n_pair; ++k) {
        const int32_t p = work->pair_p[k], q = work->pair_q[k];
        K[(size_t)p * (size_t)n_mo + (size_t)q] = v[k] / AIM_GAS_SQRT2;
        K[(size_t)q * (size_t)n_mo + (size_t)p] = -v[k] / AIM_GAS_SQRT2;
    }
    int32_t rc = AIM_OK;
    if (point->project_orbitals) rc = shared->exact_axial ? aim_axial_orbitals_project(shared->axial, K)
                                                          : aim_gas_sym_orbital_projector_apply(point->orbital_projector, K);
    if (rc != AIM_OK) aim_gas_ensemble_note_failure(work, "orbital HVP symmetry projection", rc, 0.0, 0.0);
    /* The Coulomb/exchange map is linear: aggregate only the weighted CI
     * transition RDMs, and combine them with the orbital density derivative
     * in one exact symmetry-aware response pass. dH(K)c and each Stiefel
     * block below remain state-specific. */
    if (rc == AIM_OK && work->n_pair > 0u) rc = aim_gas_ensemble_transition_rdms(
        work, point, v, gamma1_transition, gamma2_transition);
    /* apply_parent_masks zeros parent-forbidden dh/deri entries only when the
     * locked state group is the full parent group (matching hvp_reference);
     * proper subgroups keep apply_parent_masks == 0 and dF_gen stays unmasked. */
    const int32_t apply_parent_masks = aim_gas_ensemble_parent_masks_certified(work, point);
    if (rc == AIM_OK && work->n_pair > 0u) {
        int use_mo = 0;
        if (aim_gas_mat_is_symmetric(n_act, point->gamma1, 1e-13) &&
            (!gamma1_transition || aim_gas_mat_is_symmetric(n_act, gamma1_transition, 1e-13))) {
            const int32_t mo_rc = aim_gas_ensemble_ensure_mo_eri_occ(work, point);
            if (mo_rc == AIM_OK) use_mo = 1;
            else if (mo_rc == AIM_ERR_NOMEM) rc = mo_rc;
        }
        if (rc == AIM_OK && use_mo) {
            rc = aim_gas_orbital_directional_derivatives_mo(
                shared->sym, n_mo, n_inact, n_act,
                point->mo_eri_occ, point->F_inact_mo_cache, point->F_tot_mo_cache,
                point->gamma1, point->gamma2, gamma1_transition, gamma2_transition,
                apply_parent_masks, K, dh, deri, dF);
        } else if (rc == AIM_OK) {
            rc = aim_gas_orbital_directional_derivatives_ex(
                work->ctx, aim_gas_ensemble_hamiltonian_ints(shared), shared->sym,
                nao, n_mo, n_inact, n_act, point->C_mo,
                point->F_inact_ao, point->F_act_ao, point->gamma1, point->gamma2, point->J_active_pairs,
                gamma1_transition, gamma2_transition, apply_parent_masks, K, dh, deri, dF);
        }
    }
    if (rc == AIM_OK && work->n_pair > 0u) rc = aim_gas_ensemble_test_explicit_derivative_oracle(
        work, point, gamma1_transition, gamma2_transition, K, dh, deri, dF);
    if (rc != AIM_OK && work->diagnostic_status == AIM_OK)
        aim_gas_ensemble_note_failure(work, "fused analytic orbital and CI transition-RDM derivatives", rc, 0.0, 0.0);
    if (rc == AIM_OK && work->n_pair > 0u) {
        for (size_t k = 0u; k < work->n_pair; ++k) {
            const int32_t p = work->pair_p[k], q = work->pair_q[k];
            Hv[k] = (2.0 / AIM_GAS_SQRT2) *
                (dF[(size_t)q * (size_t)n_mo + (size_t)p] - dF[(size_t)p * (size_t)n_mo + (size_t)q]);
            double comm_gradient = 0.0;
            for (int32_t a = 0; a < n_mo; ++a) for (int32_t b = a + 1; b < n_mo; ++b) {
                double z = 0.0;
                if (a == p) z += K[(size_t)q * (size_t)n_mo + (size_t)b];
                if (a == q) z -= K[(size_t)p * (size_t)n_mo + (size_t)b];
                if (b == q) z -= K[(size_t)a * (size_t)n_mo + (size_t)p];
                if (b == p) z += K[(size_t)a * (size_t)n_mo + (size_t)q];
                const double g = 2.0 * (point->F_generalized_mo[(size_t)b * (size_t)n_mo + (size_t)a] -
                                        point->F_generalized_mo[(size_t)a * (size_t)n_mo + (size_t)b]);
                comm_gradient += g * z;
            }
            Hv[k] -= 0.5 * comm_gradient / AIM_GAS_SQRT2;
        }
    }

    for (int32_t b = 0; b < work->n_sector && rc == AIM_OK; ++b) {
        aim_gas_ensemble_ci_sector *sector = &work->sectors[b];
        if (!(sector->block_weight > 0.0)) continue;
        const size_t count = (size_t)sector->n_det * (size_t)sector->n_roots;
        double *dH_roots = (double *)calloc(count, sizeof(double));
        double *ci_hv = (double *)calloc(count, sizeof(double));
        if (!dH_roots || !ci_hv) {
            free(dH_roots); free(ci_hv); rc = AIM_ERR_NOMEM; break;
        }
        const double *roots = point->ci_roots + sector->ci_offset;
        double k_max = 0.0;
        for (size_t i = 0u; i < mm; ++i) k_max = fmax(k_max, fabs(K[i]));
        if (k_max > 0.0) {
            for (int32_t r = 0; r < sector->n_roots && rc == AIM_OK; ++r)
                rc = aim_gas_ci_integral_derivative_apply(&sector->topo, sector->det_a, sector->det_b,
                    dh, deri, roots + (size_t)r * (size_t)sector->n_det,
                    dH_roots + (size_t)r * (size_t)sector->n_det);
        }
        if (rc != AIM_OK && work->diagnostic_status == AIM_OK)
            aim_gas_ensemble_note_failure(work, "CI Hamiltonian orbital derivative action", rc, 0.0, 0.0);
        if (rc == AIM_OK) rc = aim_gasscf_ci_weighted_hvp(sector->n_det, sector->n_roots,
            roots, sector->block_weights, v + work->n_pair + sector->tangent_offset, dH_roots,
            AIM_GASSCF_CI_TANGENT_PROJECTIVE, aim_gas_ensemble_ci_h_apply,
            aim_gas_ensemble_ci_exact_project, sector, 1e-9, ci_hv);
        if (rc != AIM_OK && work->diagnostic_status == AIM_OK)
            aim_gas_ensemble_note_failure(work, "weighted CI Stiefel Hessian action", rc, 0.0, 0.0);
        if (rc == AIM_OK) for (size_t i = 0u; i < count; ++i)
            Hv[work->n_pair + sector->tangent_offset + i] = sector->block_weight * ci_hv[i];
        free(dH_roots); free(ci_hv);
    }
    free(K); free(dh); free(deri); free(dF); free(gamma1_transition); free(gamma2_transition);
    if (rc == AIM_OK) {
        rc = aim_gas_ensemble_project(user, n, Hv);
        if (rc != AIM_OK && work->diagnostic_status == AIM_OK)
            aim_gas_ensemble_note_failure(work, "projected joint Hessian output", rc, 0.0, 0.0);
    }
    return rc;
}

static int32_t aim_gas_ensemble_hvp_bilinear_symmetry_check(
    aim_gas_ensemble_joint_work *work, int32_t n)
{
    if (!work || !work->ctx || n < 2) return AIM_ERR_ARG;
    double *x = (double *)calloc((size_t)n, sizeof(double));
    double *y = (double *)calloc((size_t)n, sizeof(double));
    double *hx = (double *)calloc((size_t)n, sizeof(double));
    double *hy = (double *)calloc((size_t)n, sizeof(double));
    if (!x || !y || !hx || !hy) {
        free(x); free(y); free(hx); free(hy);
        return AIM_ERR_NOMEM;
    }
    for (int32_t i = 0; i < n; ++i) {
        const double index = (double)(i + 1);
        x[i] = sin(0.371 * index) + 0.17 * cos(0.113 * index);
        y[i] = cos(0.257 * index) - 0.23 * sin(0.197 * index);
    }
    int32_t rc = aim_gas_ensemble_project(work, n, x);
    if (rc == AIM_OK) rc = aim_gas_ensemble_project(work, n, y);
    double x_norm = 0.0, y_norm = 0.0, overlap = 0.0;
    if (rc == AIM_OK) rc = aim_dnrm2(n, x, &x_norm);
    if (rc == AIM_OK && (!(x_norm > 1e-12) || !isfinite(x_norm))) rc = AIM_ERR_CONVERGE;
    if (rc == AIM_OK) rc = aim_ddot(n, x, y, &overlap);
    if (rc == AIM_OK) rc = aim_daxpy(n, -overlap / (x_norm * x_norm), x, y);
    if (rc == AIM_OK) rc = aim_gas_ensemble_project(work, n, y);
    if (rc == AIM_OK) rc = aim_dnrm2(n, y, &y_norm);
    if (rc == AIM_OK && (!(y_norm > 1e-12) || !isfinite(y_norm))) rc = AIM_ERR_CONVERGE;
    if (rc == AIM_OK) rc = aim_dscal(n, 1.0 / x_norm, x);
    if (rc == AIM_OK) rc = aim_dscal(n, 1.0 / y_norm, y);
    if (rc == AIM_OK) rc = aim_gas_ensemble_hvp_fused(work, n, x, hx);
    if (rc == AIM_OK) rc = aim_gas_ensemble_hvp_fused(work, n, y, hy);
    double left = 0.0, right = 0.0;
    if (rc == AIM_OK) rc = aim_ddot(n, x, hy, &left);
    if (rc == AIM_OK) rc = aim_ddot(n, hx, y, &right);
    if (rc == AIM_OK && (!isfinite(left) || !isfinite(right))) rc = AIM_ERR_PRECISION;
    if (rc == AIM_OK) {
        const double scale = fmax(1.0, fmax(fabs(left), fabs(right)));
        const double defect = fabs(left - right) / scale;
        work->ctx->gasscf_hvp_symmetry_verify_calls += 1;
        work->ctx->gasscf_hvp_symmetry_verify_max_scaled_defect = fmax(
            work->ctx->gasscf_hvp_symmetry_verify_max_scaled_defect, defect);
        if (!isfinite(defect) || defect > 2e-8) {
            aim_gas_ensemble_note_failure(work, "projected joint HVP bilinear symmetry", AIM_ERR_PRECISION,
                defect, 2e-8);
            rc = AIM_ERR_PRECISION;
        }
    }
    free(x); free(y); free(hx); free(hy);
    return rc;
}

static int32_t aim_gas_ensemble_hvp(void *user, int32_t n, const double *v, double *Hv)
{
    int32_t rc = aim_gas_ensemble_hvp_fused(user, n, v, Hv);
    if (rc != AIM_OK) return rc;
    aim_gas_ensemble_joint_work *work = (aim_gas_ensemble_joint_work *)user;
    if (!work || n != work->n_variable) return AIM_ERR_ARG;
    aim_ctx *ctx = work->ctx;
    if (!ctx || !ctx->gasscf_hvp_reference_verify_enabled || work->diagnostic_preconditioner_building) return AIM_OK;
    ++ctx->gasscf_hvp_reference_verify_seen;
    if (ctx->gasscf_hvp_reference_verify_stride > 1 && ctx->gasscf_hvp_reference_verify_seen > 25 &&
        ctx->gasscf_hvp_reference_verify_seen % ctx->gasscf_hvp_reference_verify_stride != 0) return AIM_OK;
    if (ctx->gasscf_hvp_symmetry_verify_calls == 0) {
        const int32_t symmetry_rc = aim_gas_ensemble_hvp_bilinear_symmetry_check(work, n);
        if (symmetry_rc != AIM_OK) return symmetry_rc;
    }
    double *reference = (double *)calloc((size_t)n, sizeof(double));
    double *projected_input = (double *)calloc((size_t)n, sizeof(double));
    if (!reference || !projected_input) { free(reference); free(projected_input); return AIM_ERR_NOMEM; }
    int32_t reference_rc = aim_gas_ensemble_hvp_reference(user, n, v, reference);
    ++ctx->gasscf_hvp_reference_verify_calls;
    double orbital_norm2 = 0.0, ci_norm2 = 0.0, defect = 0.0;
    memcpy(projected_input, v, (size_t)n * sizeof(double));
    int32_t project_rc = aim_gas_ensemble_project(work, n, projected_input);
    if (project_rc == AIM_OK) {
        for (size_t i = 0; i < work->n_pair; ++i) orbital_norm2 += projected_input[i] * projected_input[i];
        for (int32_t b = 0; b < work->n_sector; ++b) {
            const aim_gas_ensemble_ci_sector *sector = &work->sectors[b];
            if (!(sector->block_weight > 0.0)) continue;
            const size_t count = (size_t)sector->n_det * (size_t)sector->n_roots;
            for (size_t i = 0; i < count; ++i) {
                const double x = projected_input[work->n_pair + sector->tangent_offset + i];
                ci_norm2 += x * x;
            }
        }
    }
    if (orbital_norm2 > 1e-24) ctx->gasscf_hvp_reference_verify_saw_orbital = 1;
    if (ci_norm2 > 1e-24) ctx->gasscf_hvp_reference_verify_saw_ci = 1;
    if (reference_rc == AIM_OK) {
        const int exponent = aim_gas_ensemble_unit_scale_exponent(v, (size_t)n);
        for (int32_t i = 0; i < n; ++i) {
            const double fused_i = ldexp(Hv[i], -exponent), reference_i = ldexp(reference[i], -exponent);
            const double scale = fmax(1.0, fmax(fabs(fused_i), fabs(reference_i)));
            const double d = fabs(fused_i - reference_i) / scale;
            if (!isfinite(d)) { defect = INFINITY; break; }
            defect = fmax(defect, d);
        }
    } else {
        defect = INFINITY;
    }
    if (project_rc != AIM_OK) defect = INFINITY;
    free(reference); free(projected_input);
    if (defect > ctx->gasscf_hvp_reference_verify_max_scaled_defect)
        ctx->gasscf_hvp_reference_verify_max_scaled_defect = defect;
    /* a long run reports its progress: the first comparison and every twenty-fifth */
    if (ctx->gasscf_hvp_reference_verify_calls == 1 || ctx->gasscf_hvp_reference_verify_calls % 25 == 0) {
        fprintf(stderr, "gasscf-test hvp-verify: %lld of %lld Hessian-vector products compared with the reference (stride %d), largest scaled defect %.3e (limit 2e-10), %.0f s into the run\n",
            (long long)ctx->gasscf_hvp_reference_verify_calls, (long long)ctx->gasscf_hvp_reference_verify_seen,
            (int)ctx->gasscf_hvp_reference_verify_stride, ctx->gasscf_hvp_reference_verify_max_scaled_defect,
            1e-9 * (double)(aim_sym_now_ns() - ctx->gasscf_hvp_reference_verify_t0_ns));
        fflush(stderr);
    }
    if (defect > 2e-10) {
        aim_gas_ensemble_note_failure(work, "fused/reference analytic joint HVP equivalence", AIM_ERR_PRECISION,
            defect, 2e-10);
        return AIM_ERR_PRECISION;
    }
    return AIM_OK;
}

typedef struct aim_gas_ensemble_ci_response_work {
    aim_gas_ensemble_ci_sector *sector;
    const double *roots;
    int32_t target_root;
    double target_energy;
} aim_gas_ensemble_ci_response_work;

/* Orthogonal complement of the complete tracked root block in its exact spin,
 * spatial and GAS sector. This is the physical response space for a tracked
 * zero-weight eigenvector after the joint step has handled root-to-root
 * rotations inside any positive-weight ensemble block. */
static int32_t aim_gas_ensemble_ci_response_project(void *user, int32_t n, double *vector)
{
    aim_gas_ensemble_ci_response_work *response = (aim_gas_ensemble_ci_response_work *)user;
    if (!response || !response->sector || !response->roots || !vector || n != response->sector->n_det)
        return AIM_ERR_ARG;
    aim_gas_ensemble_ci_sector *sector = response->sector;
    double *projected = (double *)calloc((size_t)n, sizeof(double));
    if (!projected) return AIM_ERR_NOMEM;
    int32_t rc = aim_gas_ensemble_ci_exact_project(sector, n, 1, vector, projected);
    if (rc == AIM_OK) {
        for (int32_t r = 0; r < sector->n_roots; ++r) {
            const double *root = response->roots + (size_t)r * (size_t)n;
            double overlap = 0.0;
            rc = aim_ddot(n, root, projected, &overlap);
            if (rc == AIM_OK) rc = aim_daxpy(n, -overlap, root, projected);
            if (rc != AIM_OK) break;
        }
    }
    if (rc == AIM_OK) memcpy(vector, projected, (size_t)n * sizeof(double));
    free(projected);
    return rc;
}

static int32_t aim_gas_ensemble_ci_response_hvp(void *user, int32_t n, const double *vector, double *Hv)
{
    aim_gas_ensemble_ci_response_work *response = (aim_gas_ensemble_ci_response_work *)user;
    if (!response || !response->sector || !vector || !Hv || n != response->sector->n_det ||
        !isfinite(response->target_energy)) return AIM_ERR_ARG;
    int32_t rc = aim_gas_ensemble_ci_h_apply(response->sector, n, 1, vector, Hv);
    if (rc == AIM_OK) {
        for (int32_t i = 0; i < n; ++i) Hv[i] -= response->target_energy * vector[i];
        rc = aim_gas_ensemble_ci_response_project(response, n, Hv);
    }
    return rc;
}

static int32_t aim_gas_ensemble_zero_sector_diagonalize(
    aim_gas_ensemble_joint_work *work, aim_gas_ensemble_ci_sector *sector)
{
    if (!work || !sector || !sector->global_weights || sector->n_roots < 1) return AIM_ERR_ARG;
    size_t n_zero = 0u;
    for (int32_t r = 0; r < sector->n_roots; ++r) {
        if (!isfinite(sector->global_weights[r]) || sector->global_weights[r] < 0.0)
            return AIM_ERR_RANGE;
        if (sector->global_weights[r] == 0.0) ++n_zero;
    }
    if (n_zero < 2u) return AIM_OK;
    const int32_t nd = sector->n_det, nr = sector->n_roots;
    if (nd < 1 || (size_t)nd > SIZE_MAX / (size_t)nr ||
        n_zero > SIZE_MAX / n_zero || n_zero * n_zero > SIZE_MAX / sizeof(double) ||
        n_zero > SIZE_MAX / (size_t)nd || n_zero * (size_t)nd > SIZE_MAX / sizeof(double) ||
        n_zero > SIZE_MAX / sizeof(int32_t)) return AIM_ERR_RANGE;
    const size_t count = (size_t)nd * (size_t)nr;
    const size_t matrix_count = n_zero * n_zero;
    int32_t *zero_root = (int32_t *)calloc(n_zero, sizeof(int32_t));
    double *h_roots = (double *)calloc(count, sizeof(double));
    double *matrix = (double *)calloc(matrix_count, sizeof(double));
    double *eval = (double *)calloc(n_zero, sizeof(double));
    double *evec = (double *)calloc(matrix_count, sizeof(double));
    double *rotated = (double *)calloc(n_zero * (size_t)nd, sizeof(double));
    if (!zero_root || !h_roots || !matrix || !eval || !evec || !rotated) {
        free(zero_root); free(h_roots); free(matrix); free(eval); free(evec); free(rotated);
        return AIM_ERR_NOMEM;
    }
    size_t zero = 0u;
    for (int32_t r = 0; r < nr; ++r)
        if (sector->global_weights[r] == 0.0) zero_root[zero++] = r;
    if (zero != n_zero) {
        free(zero_root); free(h_roots); free(matrix); free(eval); free(evec); free(rotated);
        return AIM_ERR_PRECISION;
    }
    double *roots = work->trial->ci_roots + sector->ci_offset;
    int32_t rc = aim_gas_ensemble_ci_h_apply(sector, nd, nr, roots, h_roots);
    double offdiag = 0.0;
    int reorder = 0;
    if (rc == AIM_OK) {
        for (size_t i = 0u; i < n_zero; ++i) {
            for (size_t j = 0u; j < n_zero; ++j) {
                rc = aim_ddot(nd, roots + (size_t)zero_root[i] * (size_t)nd,
                              h_roots + (size_t)zero_root[j] * (size_t)nd,
                              &matrix[i * n_zero + j]);
                if (rc != AIM_OK) break;
            }
            if (rc != AIM_OK) break;
            if (i > 0u && matrix[(i - 1u) * n_zero + (i - 1u)] > matrix[i * n_zero + i])
                reorder = 1;
        }
    }
    if (rc == AIM_OK) {
        /* the coupling of the zero-weight roots through H, not the asymmetry of its matrix (zero for a Hermitian operator): the
         * Rayleigh-Ritz rotation is made when the roots are coupled, and a trial point of the optimization has them coupled to
         * first order in the step */
        for (size_t i = 0u; i < n_zero; ++i) for (size_t j = i + 1u; j < n_zero; ++j)
            offdiag = fmax(offdiag, fabs(0.5 * (matrix[i * n_zero + j] + matrix[j * n_zero + i])));
        if (offdiag > work->residual_tolerance || reorder) {
            rc = aim_dsyev((int32_t)n_zero, matrix, eval, evec);
            if (rc == AIM_OK) {
                for (size_t r = 0u; r < n_zero; ++r) {
                    for (int32_t i = 0; i < nd; ++i) {
                        double value = 0.0;
                        for (size_t s = 0u; s < n_zero; ++s)
                            value += roots[(size_t)zero_root[s] * (size_t)nd + (size_t)i] *
                                     evec[s * n_zero + r];
                        rotated[r * (size_t)nd + (size_t)i] = value;
                    }
                    double overlap = 0.0;
                    const int32_t root_index = zero_root[r];
                    rc = aim_ddot(nd, roots + (size_t)root_index * (size_t)nd,
                                  rotated + r * (size_t)nd, &overlap);
                    if (rc != AIM_OK) break;
                    if (overlap < 0.0) rc = aim_dscal(nd, -1.0, rotated + r * (size_t)nd);
                    if (rc != AIM_OK) break;
                    sector->energies[root_index] = eval[r];
                    sector->ordinals[root_index] = root_index;
                    work->trial->root_energy[sector->root_offset + (size_t)root_index] = eval[r];
                }
                if (rc == AIM_OK) for (size_t r = 0u; r < n_zero; ++r)
                    memcpy(roots + (size_t)zero_root[r] * (size_t)nd,
                        rotated + r * (size_t)nd, (size_t)nd * sizeof(double));
            }
        }
    }
    free(zero_root); free(h_roots); free(matrix); free(eval); free(evec); free(rotated);
    return rc;
}

/* First-order CI response for every exact zero-weight root. The zero-weight
 * subspace first diagonalizes within its already tracked root slots, including
 * when positive roots share the sector. The remaining response solves the
 * exact projected (H-E) equation outside the full tracked root subspace. */
static int32_t aim_gas_ensemble_zero_weight_response(aim_gas_ensemble_joint_work *work)
{
    if (!work || !work->trial) return AIM_ERR_ARG;
    int32_t rc = AIM_OK;
    for (int32_t b = 0; b < work->n_sector && rc == AIM_OK; ++b) {
        aim_gas_ensemble_ci_sector *sector = &work->sectors[b];
        rc = aim_gas_ensemble_zero_sector_diagonalize(work, sector);
        if (rc != AIM_OK) break;
        const double *roots = work->trial->ci_roots + sector->ci_offset;
        for (int32_t r = 0; r < sector->n_roots && rc == AIM_OK; ++r) {
            if (sector->global_weights[r] != 0.0) continue;
            const size_t root_index = sector->root_offset + (size_t)r;
            const double energy = work->trial->root_energy[root_index];
            double *root = work->trial->ci_roots + sector->ci_offset + (size_t)r * (size_t)sector->n_det;
            double *hroot = (double *)calloc((size_t)sector->n_det, sizeof(double));
            double *residual = (double *)calloc((size_t)sector->n_det, sizeof(double));
            double *response_step = (double *)calloc((size_t)sector->n_det, sizeof(double));
            if (!hroot || !residual || !response_step) {
                free(hroot); free(residual); free(response_step); rc = AIM_ERR_NOMEM; break;
            }
            rc = aim_gas_ensemble_ci_h_apply(sector, sector->n_det, 1, root, hroot);
            if (rc == AIM_OK) {
                for (int32_t i = 0; i < sector->n_det; ++i) residual[i] = hroot[i] - energy * root[i];
                aim_gas_ensemble_ci_response_work response = {sector, roots, r, energy};
                rc = aim_gas_ensemble_ci_response_project(&response, sector->n_det, residual);
                double residual_norm = 0.0;
                if (rc == AIM_OK) rc = aim_dnrm2(sector->n_det, residual, &residual_norm);
                if (rc == AIM_OK && residual_norm > work->residual_tolerance) {
                    const int32_t max_krylov = sector->n_det < 256 ? sector->n_det : 256;
                    aim_newton_root_options options;
                    aim_newton_root_report report;
                    memset(&report, 0, sizeof(report));
                    options.radius = 1.0;
                    options.stationarity_tol = work->residual_tolerance;
                    options.max_iterations = max_krylov;
                    response.target_energy = energy;
                    aim_newton_root_lanczos *lanczos = NULL;
                    rc = aim_newton_root_lanczos_create(sector->n_det, residual,
                        aim_gas_ensemble_ci_response_hvp, aim_gas_ensemble_ci_response_project,
                        &response, max_krylov, &lanczos);
                    if (rc == AIM_OK)
                        rc = aim_newton_root_lanczos_step(lanczos, &options, response_step, &report);
                    aim_newton_root_lanczos_destroy(lanczos);
                    if (rc == AIM_ERR_CONVERGE && report.candidate_available &&
                        report.step_norm > 0.0 && report.predicted_residual_reduction > 0.0)
                        rc = AIM_OK;
                    if (rc == AIM_OK && !(report.candidate_available &&
                        (report.linear_converged || report.predicted_residual_reduction > 0.0)))
                        rc = AIM_ERR_CONVERGE;
                    if (rc == AIM_OK) rc = aim_daxpy(sector->n_det, 1.0, response_step, root);
                    if (rc == AIM_OK) rc = aim_gas_ensemble_ci_exact_project(
                        sector, sector->n_det, 1, root, hroot);
                    if (rc == AIM_OK) memcpy(root, hroot, (size_t)sector->n_det * sizeof(double));
                    if (rc == AIM_OK) {
                        for (int32_t j = 0; j < sector->n_roots; ++j) {
                            if (j == r) continue;
                            double overlap = 0.0;
                            const double *other = roots + (size_t)j * (size_t)sector->n_det;
                            rc = aim_ddot(sector->n_det, other, root, &overlap);
                            if (rc == AIM_OK) rc = aim_daxpy(sector->n_det, -overlap, other, root);
                            if (rc != AIM_OK) break;
                        }
                    }
                    double norm = 0.0;
                    if (rc == AIM_OK) rc = aim_dnrm2(sector->n_det, root, &norm);
                    if (rc == AIM_OK && !(norm > 1e-12)) rc = AIM_ERR_CONVERGE;
                    if (rc == AIM_OK) rc = aim_dscal(sector->n_det, 1.0 / norm, root);
                }
            }
            free(hroot); free(residual); free(response_step);
        }
    }
    return rc;
}

/* The residual of every exact zero-weight root at the trial point, outside the span of the positive-weight roots of its sector:
 * the Hamiltonian residual (H - E) c, E the Rayleigh quotient, with its components along the positive roots removed.
 * A zero-weight root is a tracked eigenvector that the objective does not see, but the objective does see the rotation of a
 * positive root into it. That rotation is a variable of the joint step, its gradient is the coupling <c_pos|H|c_zero>, and the
 * step is what drives the coupling to zero; at a trial point that is not stationary the coupling is of first order in the
 * step. A test of the full residual therefore refuses every trial that is not already converged: the first trial of the E
 * multiplet of CH3 had a coupling of 7.3e-2 of a residual of 7.3e-2, and every trial down to the minimum radius was refused.
 * The coupling is certified where it belongs, by the final validation, which checks the full residual of every tracked root.
 * *worst_out is the largest norm, and sector_out and root_out (nullable) say where it occurs. */
static int32_t aim_gas_ensemble_zero_root_residual(
    aim_gas_ensemble_joint_work *work, double *worst_out, int32_t *sector_out, int32_t *root_out)
{
    if (!work || !work->trial || !worst_out) return AIM_ERR_ARG;
    *worst_out = 0.0;
    if (sector_out) *sector_out = -1;
    if (root_out) *root_out = -1;
    int32_t rc = AIM_OK;
    for (int32_t b = 0; b < work->n_sector && rc == AIM_OK; ++b) {
        aim_gas_ensemble_ci_sector *sector = &work->sectors[b];
        if (!sector->global_weights || sector->n_det < 1 || sector->n_roots < 1) continue;
        const size_t nd = (size_t)sector->n_det;
        const double *roots = work->trial->ci_roots + sector->ci_offset;
        double *hroot = (double *)calloc(nd, sizeof(double));
        double *rho = (double *)calloc(nd, sizeof(double));
        if (!hroot || !rho) { free(hroot); free(rho); return AIM_ERR_NOMEM; }
        for (int32_t r = 0; r < sector->n_roots && rc == AIM_OK; ++r) {
            if (sector->global_weights[r] != 0.0) continue;
            const double *c = roots + (size_t)r * nd;
            rc = aim_gas_ensemble_ci_h_apply(sector, sector->n_det, 1, c, hroot);
            if (rc != AIM_OK) break;
            const double energy = work->trial->root_energy[sector->root_offset + (size_t)r];
            for (size_t i = 0u; i < nd; ++i) rho[i] = hroot[i] - energy * c[i];
            for (int32_t j = 0; j < sector->n_roots && rc == AIM_OK; ++j) {
                if (!(sector->global_weights[j] > 0.0)) continue;
                const double *positive = roots + (size_t)j * nd;
                double overlap = 0.0;
                rc = aim_ddot(sector->n_det, positive, rho, &overlap);
                if (rc == AIM_OK) rc = aim_daxpy(sector->n_det, -overlap, positive, rho);
            }
            double norm = 0.0;
            if (rc == AIM_OK) rc = aim_dnrm2(sector->n_det, rho, &norm);
            if (rc == AIM_OK && !isfinite(norm)) rc = AIM_ERR_PRECISION;
            if (rc == AIM_OK && norm > *worst_out) {
                *worst_out = norm;
                if (sector_out) *sector_out = b;
                if (root_out) *root_out = r;
            }
        }
        free(hroot); free(rho);
    }
    return rc;
}

/* sweeps of the zero-weight response (the Rayleigh-Ritz of the zero-weight block, then the Newton correction outside the tracked
 * space) before the trial is refused: the correction is a single Newton step, quadratically convergent, so a few sweeps reach the
 * tolerance from the residual of any step that the trust region allows */
#define AIM_GAS_ZERO_RESPONSE_SWEEPS 12

/* Direct reduced-space zero-weight CI response for small exact sectors (ci_rank <= 512):
 * project H into the certified sector basis, build the orthogonal complement of all
 * positive-weight roots sharing the determinant basis, and diagonalize once via aim_dsyev.
 * Refreshes only zero-weight root energies/S^2/residuals without rebuilding AO integrals. */
static int32_t aim_gas_ensemble_zero_weight_direct(aim_gas_ensemble_joint_work *work, int *handled_out)
{
    if (handled_out) *handled_out = 0;
    if (!work || !work->trial) return AIM_ERR_ARG;
    int32_t n_zero_total = 0;
    for (int32_t b = 0; b < work->n_sector; ++b) {
        const aim_gas_ensemble_ci_sector *sector = &work->sectors[b];
        if (!sector->global_weights) continue;
        int32_t nz = 0;
        for (int32_t r = 0; r < sector->n_roots; ++r)
            if (sector->global_weights[r] == 0.0) ++nz;
        if (nz == 0) continue;
        if (!sector->ci_basis || sector->ci_rank < 1 || sector->ci_rank > 512) return AIM_OK;
        n_zero_total += nz;
    }
    if (n_zero_total == 0) { if (handled_out) *handled_out = 1; return AIM_OK; }
    int32_t rc = AIM_OK;
    for (int32_t b = 0; b < work->n_sector && rc == AIM_OK; ++b) {
        aim_gas_ensemble_ci_sector *sector = &work->sectors[b];
        if (!sector->global_weights || sector->n_roots < 1 || sector->n_det < 1) continue;
        int32_t n_zero = 0;
        for (int32_t r = 0; r < sector->n_roots; ++r)
            if (sector->global_weights[r] == 0.0) ++n_zero;
        if (n_zero == 0) continue;
        const int32_t nd = sector->n_det, rank = sector->ci_rank;
        const size_t n_d = (size_t)nd, n_r = (size_t)rank;
        int32_t *zero_root = (int32_t *)calloc((size_t)n_zero, sizeof(int32_t));
        double *eye = (double *)calloc(n_r * n_r, sizeof(double));
        double *Q = (double *)calloc(n_r * n_d, sizeof(double));
        double *HQ = (double *)calloc(n_r * n_d, sizeof(double));
        double *H_red = (double *)calloc(n_r * n_r, sizeof(double));
        double *P_pos = (double *)calloc(n_r * n_r, sizeof(double));
        double *U_perp = (double *)calloc(n_r * n_r, sizeof(double));
        double *tmp_r = (double *)calloc(n_r, sizeof(double));
        double *roots_old = (double *)calloc((size_t)n_zero * n_d, sizeof(double));
        if (!zero_root || !eye || !Q || !HQ || !H_red || !P_pos || !U_perp || !tmp_r || !roots_old) {
            free(zero_root); free(eye); free(Q); free(HQ); free(H_red);
            free(P_pos); free(U_perp); free(tmp_r); free(roots_old);
            return AIM_ERR_NOMEM;
        }
        double *roots = work->trial->ci_roots + sector->ci_offset;
        int32_t z = 0;
        for (int32_t r = 0; r < sector->n_roots; ++r) {
            if (sector->global_weights[r] == 0.0) {
                zero_root[z] = r;
                memcpy(roots_old + (size_t)z * n_d, roots + (size_t)r * n_d, n_d * sizeof(double));
                ++z;
            }
        }
        for (int32_t i = 0; i < rank; ++i) eye[(size_t)i * n_r + (size_t)i] = 1.0;
        rc = aim_gasscf_projected_basis_lift(sector->ci_basis, rank, eye, Q);
        if (rc == AIM_OK) rc = aim_gas_ensemble_ci_h_apply(sector, nd, rank, Q, HQ);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, rank, rank, nd, 1.0, Q, HQ, 0.0, H_red);
        if (rc == AIM_OK) {
            for (int32_t i = 0; i < rank; ++i)
                for (int32_t j = i + 1; j < rank; ++j) {
                    const double avg = 0.5 * (H_red[(size_t)i * n_r + (size_t)j] + H_red[(size_t)j * n_r + (size_t)i]);
                    H_red[(size_t)i * n_r + (size_t)j] = avg;
                    H_red[(size_t)j * n_r + (size_t)i] = avg;
                }
        }
        int32_t n_pos = 0;
        for (int32_t s = 0; s < work->n_sector && rc == AIM_OK; ++s) {
            const aim_gas_ensemble_ci_sector *other = &work->sectors[s];
            if (s != b && !aim_gas_ensemble_ci_same_determinant_basis(sector, other)) continue;
            const double *oroots = work->trial->ci_roots + other->ci_offset;
            for (int32_t j = 0; j < other->n_roots && rc == AIM_OK; ++j) {
                if (!(other->global_weights[j] > 0.0)) continue;
                rc = aim_gasscf_projected_basis_restrict(sector->ci_basis, 1, oroots + (size_t)j * n_d, tmp_r);
                if (rc != AIM_OK) break;
                for (int32_t pass = 0; pass < 2; ++pass)
                    for (int32_t p = 0; p < n_pos; ++p) {
                        double dot = 0.0;
                        for (int32_t q = 0; q < rank; ++q) dot += P_pos[(size_t)p * n_r + (size_t)q] * tmp_r[q];
                        for (int32_t q = 0; q < rank; ++q) tmp_r[q] -= dot * P_pos[(size_t)p * n_r + (size_t)q];
                    }
                double n2 = 0.0;
                for (int32_t q = 0; q < rank; ++q) n2 += tmp_r[q] * tmp_r[q];
                if (n2 > 1e-24 && n_pos < rank) {
                    const double inv = 1.0 / sqrt(n2);
                    for (int32_t q = 0; q < rank; ++q) P_pos[(size_t)n_pos * n_r + (size_t)q] = tmp_r[q] * inv;
                    ++n_pos;
                }
            }
        }
        int32_t m_comp = 0;
        if (rc == AIM_OK) {
            if (rank - n_pos < n_zero) rc = AIM_ERR_RANGE;
            for (int32_t i = 0; i < rank && rc == AIM_OK && m_comp < rank - n_pos; ++i) {
                memset(tmp_r, 0, n_r * sizeof(double));
                tmp_r[i] = 1.0;
                for (int32_t pass = 0; pass < 2; ++pass) {
                    for (int32_t p = 0; p < n_pos; ++p) {
                        double dot = 0.0;
                        for (int32_t q = 0; q < rank; ++q) dot += P_pos[(size_t)p * n_r + (size_t)q] * tmp_r[q];
                        for (int32_t q = 0; q < rank; ++q) tmp_r[q] -= dot * P_pos[(size_t)p * n_r + (size_t)q];
                    }
                    for (int32_t p = 0; p < m_comp; ++p) {
                        double dot = 0.0;
                        for (int32_t q = 0; q < rank; ++q) dot += U_perp[(size_t)p * n_r + (size_t)q] * tmp_r[q];
                        for (int32_t q = 0; q < rank; ++q) tmp_r[q] -= dot * U_perp[(size_t)p * n_r + (size_t)q];
                    }
                }
                double n2 = 0.0;
                for (int32_t q = 0; q < rank; ++q) n2 += tmp_r[q] * tmp_r[q];
                if (n2 > 1e-12) {
                    const double inv = 1.0 / sqrt(n2);
                    for (int32_t q = 0; q < rank; ++q) U_perp[(size_t)m_comp * n_r + (size_t)q] = tmp_r[q] * inv;
                    ++m_comp;
                }
            }
            if (rc == AIM_OK && m_comp < n_zero) rc = AIM_ERR_PRECISION;
        }
        if (rc == AIM_OK) {
            const size_t mc = (size_t)m_comp;
            double *UH = (double *)calloc(mc * n_r, sizeof(double));
            double *H_comp = (double *)calloc(mc * mc, sizeof(double));
            double *eval = (double *)calloc(mc, sizeof(double));
            double *evec = (double *)calloc(mc * mc, sizeof(double));
            double *proj = (double *)calloc(n_d, sizeof(double));
            if (!UH || !H_comp || !eval || !evec || !proj) rc = AIM_ERR_NOMEM;
            if (rc == AIM_OK) rc = aim_dgemm(0, 0, m_comp, rank, rank, 1.0, U_perp, H_red, 0.0, UH);
            if (rc == AIM_OK) rc = aim_dgemm(0, 1, m_comp, m_comp, rank, 1.0, UH, U_perp, 0.0, H_comp);
            if (rc == AIM_OK) {
                for (size_t i = 0u; i < mc; ++i)
                    for (size_t j = i + 1u; j < mc; ++j) {
                        const double avg = 0.5 * (H_comp[i * mc + j] + H_comp[j * mc + i]);
                        H_comp[i * mc + j] = avg;
                        H_comp[j * mc + i] = avg;
                    }
                rc = aim_dsyev(m_comp, H_comp, eval, evec);
            }
            for (int32_t k = 0; k < n_zero && rc == AIM_OK; ++k) {
                const int32_t r = zero_root[k];
                memset(tmp_r, 0, n_r * sizeof(double));
                for (size_t m = 0u; m < mc; ++m) {
                    const double coeff = evec[m * mc + (size_t)k];
                    for (size_t q = 0u; q < n_r; ++q) tmp_r[q] += coeff * U_perp[m * n_r + q];
                }
                double *dst = roots + (size_t)r * n_d;
                rc = aim_gasscf_projected_basis_lift(sector->ci_basis, 1, tmp_r, dst);
                if (rc == AIM_OK) rc = aim_gas_ensemble_ci_exact_project(sector, nd, 1, dst, proj);
                if (rc == AIM_OK) memcpy(dst, proj, n_d * sizeof(double));
                if (rc == AIM_OK) {
                    for (int32_t s = 0; s < work->n_sector && rc == AIM_OK; ++s) {
                        const aim_gas_ensemble_ci_sector *other = &work->sectors[s];
                        if (s != b && !aim_gas_ensemble_ci_same_determinant_basis(sector, other)) continue;
                        const double *oroots = work->trial->ci_roots + other->ci_offset;
                        for (int32_t j = 0; j < other->n_roots && rc == AIM_OK; ++j) {
                            if (!(other->global_weights[j] > 0.0)) continue;
                            double ov = 0.0;
                            rc = aim_ddot(nd, oroots + (size_t)j * n_d, dst, &ov);
                            if (rc == AIM_OK) rc = aim_daxpy(nd, -ov, oroots + (size_t)j * n_d, dst);
                        }
                    }
                    for (int32_t j = 0; j < k && rc == AIM_OK; ++j) {
                        const double *prev = roots + (size_t)zero_root[j] * n_d;
                        double ov = 0.0;
                        rc = aim_ddot(nd, prev, dst, &ov);
                        if (rc == AIM_OK) rc = aim_daxpy(nd, -ov, prev, dst);
                    }
                }
                double norm = 0.0;
                if (rc == AIM_OK) rc = aim_dnrm2(nd, dst, &norm);
                if (rc == AIM_OK && (!(norm > 1e-12) || !isfinite(norm))) rc = AIM_ERR_CONVERGE;
                if (rc == AIM_OK) rc = aim_dscal(nd, 1.0 / norm, dst);
                double ov_old = 0.0;
                if (rc == AIM_OK) rc = aim_ddot(nd, roots_old + (size_t)k * n_d, dst, &ov_old);
                if (rc == AIM_OK && ov_old < 0.0) rc = aim_dscal(nd, -1.0, dst);
                double e = 0.0, s2 = 0.0, res = 0.0;
                if (rc == AIM_OK) rc = aim_gas_ci_expectation(&sector->topo, sector->det_a, sector->det_b,
                    work->trial->h_eff_active, work->trial->eri_active, 0.0, 0.0, dst, &e, &s2, &res);
                if (rc == AIM_OK) {
                    const size_t ri = sector->root_offset + (size_t)r;
                    work->trial->root_energy[ri] = e;
                    work->trial->root_s2[ri] = s2;
                    work->trial->root_residual[ri] = res;
                    sector->energies[r] = e;
                }
            }
            free(UH); free(H_comp); free(eval); free(evec); free(proj);
        }
        free(zero_root); free(eye); free(Q); free(HQ); free(H_red);
        free(P_pos); free(U_perp); free(tmp_r); free(roots_old);
    }
    if (rc == AIM_OK && handled_out) *handled_out = 1;
    return rc;
}

/* True when every positive-weight CI sector forms a variational Ky-Fan prefix
 * (contiguous lowest roots 0..k-1 with non-increasing global weights). Zero-weight
 * spectator roots do not contribute to the objective. */
static int32_t aim_gas_ensemble_is_ky_fan_minimum(const aim_gas_ensemble_joint_work *work)
{
    if (!work || !work->sectors || work->n_sector < 1) return 0;
    int32_t has_positive_sector = 0;
    for (int32_t b = 0; b < work->n_sector; ++b) {
        const aim_gas_ensemble_ci_sector *sector = &work->sectors[b];
        if (!(sector->block_weight > 0.0)) continue;
        has_positive_sector = 1;
        if (sector->n_roots < 1 || !sector->global_weights || !(sector->global_weights[0] > 0.0))
            return 0;
        int32_t seen_zero = 0;
        double prev_w = sector->global_weights[0];
        for (int32_t r = 1; r < sector->n_roots; ++r) {
            const double w = sector->global_weights[r];
            if (!(w >= 0.0) || !isfinite(w)) return 0;
            if (w == 0.0) {
                seen_zero = 1;
            } else {
                if (seen_zero) return 0;
                if (w > prev_w + 1e-14 * fmax(1.0, prev_w)) return 0;
                prev_w = fmin(prev_w, w);
            }
        }
    }
    return has_positive_sector;
}

/* Rayleigh-Ritz canonicalization inside equal-weight positive sub-blocks of a
 * single non-intertwined sector. Leaves weighted RDMs, Fock matrices, and the
 * ensemble energy invariant while driving individual root residuals to zero. */
static int32_t aim_gas_ensemble_canonicalize_equal_weight_subblocks(
    aim_gas_ensemble_joint_work *work,
    aim_gas_ensemble_point *point)
{
    if (!work || !point || !work->sectors) return AIM_ERR_ARG;
    for (int32_t b = 0; b < work->n_sector; ++b) {
        aim_gas_ensemble_ci_sector *sector = &work->sectors[b];
        if (!(sector->block_weight > 0.0) || sector->n_roots < 2 || !sector->global_weights) continue;
        int coupled_multi_sector = 0;
        for (int32_t sb = 0; sb < work->n_ci_symmetry_blocks && !coupled_multi_sector; ++sb) {
            const aim_gas_ensemble_ci_symmetry_block *blk = &work->ci_symmetry_blocks[sb];
            int has_b = 0, has_other = 0;
            for (int32_t c = 0; c < blk->n_columns; ++c) {
                if (blk->sector_index[c] == b) has_b = 1;
                else has_other = 1;
            }
            if (has_b && has_other) coupled_multi_sector = 1;
        }
        if (coupled_multi_sector) continue;
        const int32_t nd = sector->n_det;
        int32_t r0 = 0;
        while (r0 < sector->n_roots) {
            const double w0 = sector->global_weights[r0];
            if (!(w0 > 0.0)) { ++r0; continue; }
            int32_t r1 = r0 + 1;
            while (r1 < sector->n_roots &&
                   sector->global_weights[r1] > 0.0 &&
                   fabs(sector->global_weights[r1] - w0) <= 1e-14 * fmax(1.0, w0))
                ++r1;
            const int32_t m = r1 - r0;
            if (m >= 2) {
                const size_t mm = (size_t)m * (size_t)m;
                const size_t mn = (size_t)m * (size_t)nd;
                double *c_sub = point->ci_roots + sector->ci_offset + (size_t)r0 * (size_t)nd;
                const double *c_ref = work->current
                    ? (work->current->ci_roots + sector->ci_offset + (size_t)r0 * (size_t)nd) : c_sub;
                double *h_raw = (double *)calloc(mn, sizeof(double));
                double *h_sub = (double *)calloc(mn, sizeof(double));
                double *mat = (double *)calloc(mm, sizeof(double));
                double *eval = (double *)calloc((size_t)m, sizeof(double));
                double *evec = (double *)calloc(mm, sizeof(double));
                double *rot = (double *)calloc(mn, sizeof(double));
                if (!h_raw || !h_sub || !mat || !eval || !evec || !rot) {
                    free(h_raw); free(h_sub); free(mat); free(eval); free(evec); free(rot);
                    return AIM_ERR_NOMEM;
                }
                int32_t rc = aim_gas_ensemble_ci_h_apply(sector, nd, m, c_sub, h_raw);
                if (rc == AIM_OK) rc = aim_gas_ensemble_ci_exact_project(sector, nd, m, h_raw, h_sub);
                if (rc == AIM_OK) {
                    double offdiag = 0.0;
                    for (int32_t p = 0; p < m; ++p) {
                        for (int32_t q = 0; q < m; ++q) {
                            double d = 0.0;
                            rc = aim_ddot(nd, c_sub + (size_t)p * (size_t)nd,
                                          h_sub + (size_t)q * (size_t)nd, &d);
                            if (rc != AIM_OK) break;
                            mat[(size_t)p * (size_t)m + (size_t)q] = d;
                        }
                        if (rc != AIM_OK) break;
                    }
                    if (rc == AIM_OK) {
                        for (int32_t p = 0; p < m; ++p) for (int32_t q = p + 1; q < m; ++q) {
                            const double sym = 0.5 * (mat[(size_t)p * (size_t)m + (size_t)q] +
                                                      mat[(size_t)q * (size_t)m + (size_t)p]);
                            mat[(size_t)p * (size_t)m + (size_t)q] = sym;
                            mat[(size_t)q * (size_t)m + (size_t)p] = sym;
                            offdiag = fmax(offdiag, fabs(sym));
                        }
                    }
                    if (rc == AIM_OK && offdiag > 1e-14) {
                        rc = aim_dsyev(m, mat, eval, evec);
                        if (rc == AIM_OK) {
                            for (int32_t p = 0; p < m; ++p) {
                                double *dst = rot + (size_t)p * (size_t)nd;
                                for (int32_t i = 0; i < nd; ++i) {
                                    double sum = 0.0;
                                    for (int32_t q = 0; q < m; ++q)
                                        sum += c_sub[(size_t)q * (size_t)nd + (size_t)i] *
                                               evec[(size_t)q * (size_t)m + (size_t)p];
                                    dst[i] = sum;
                                }
                                double ov = 0.0;
                                rc = aim_ddot(nd, c_ref + (size_t)p * (size_t)nd, dst, &ov);
                                if (rc != AIM_OK) break;
                                if (ov < 0.0) rc = aim_dscal(nd, -1.0, dst);
                                if (rc != AIM_OK) break;
                            }
                        }
                        if (rc == AIM_OK) {
                            memcpy(c_sub, rot, mn * sizeof(double));
                            for (int32_t p = 0; p < m && rc == AIM_OK; ++p) {
                                const size_t root = sector->root_offset + (size_t)(r0 + p);
                                double e = 0.0, s2 = 0.0, res = 0.0;
                                rc = aim_gas_ci_expectation(&sector->topo, sector->det_a, sector->det_b,
                                    point->h_eff_active, point->eri_active, 0.0, 0.0,
                                    c_sub + (size_t)p * (size_t)nd, &e, &s2, &res);
                                if (rc == AIM_OK) {
                                    point->root_energy[root] = e;
                                    point->root_s2[root] = s2;
                                    point->root_residual[root] = res;
                                }
                            }
                        }
                    }
                }
                free(h_raw); free(h_sub); free(mat); free(eval); free(evec); free(rot);
                if (rc != AIM_OK) return rc;
            }
            r0 = r1;
        }
    }
    return AIM_OK;
}

static int32_t aim_gas_ensemble_retract(void *user, int32_t n, const double *step)
{
    aim_gas_ensemble_joint_work *work = (aim_gas_ensemble_joint_work *)user;
    if (!work || !step || n != work->n_variable || work->trial_active) return AIM_ERR_ARG;
    work->trial_evaluated = 0;
    work->trial->mo_eri_occ_valid = 0;
    work->trial->mo_eri_occ_attempted = 0;
    const int32_t n_mo = work->shared->n_mo, nao = work->shared->nao;
    const size_t mm = (size_t)n_mo * (size_t)n_mo;
    const size_t mo_count = (size_t)n_mo * (size_t)nao;
    memcpy(work->trial->C_mo, work->current->C_mo, mo_count * sizeof(double));
    memcpy(work->trial->ci_roots, work->current->ci_roots, work->n_ci_total * sizeof(double));
    double *K = (double *)calloc(mm, sizeof(double));
    if (!K) return AIM_ERR_NOMEM;
    for (size_t k = 0u; k < work->n_pair; ++k) {
        const int32_t p = work->pair_p[k], q = work->pair_q[k];
        K[(size_t)p * (size_t)n_mo + (size_t)q] = step[k] / AIM_GAS_SQRT2;
        K[(size_t)q * (size_t)n_mo + (size_t)p] = -step[k] / AIM_GAS_SQRT2;
    }
    int32_t rc = aim_gas_rotate_mos_exp(n_mo, nao, work->current->C_mo, K, 1.0,
        work->shared->S_ao, work->trial->C_mo);
    free(K);
    if (rc != AIM_OK) {
        aim_gas_ensemble_note_failure(work, "orbital exponential retraction", rc, 0.0, 0.0);
        return rc;
    }
    for (int32_t b = 0; b < work->n_sector && rc == AIM_OK; ++b) {
        aim_gas_ensemble_ci_sector *sector = &work->sectors[b];
        if (!(sector->block_weight > 0.0)) continue;
        const size_t count = (size_t)sector->n_det * (size_t)sector->n_roots;
        double *roots = work->trial->ci_roots + sector->ci_offset;
        const double *old = work->current->ci_roots + sector->ci_offset;
        const double *delta = step + work->n_pair + sector->tangent_offset;
        for (size_t i = 0u; i < count; ++i) roots[i] = old[i] + delta[i];
        double *projected = (double *)calloc(count, sizeof(double));
        if (!projected) { rc = AIM_ERR_NOMEM; break; }
        rc = aim_gas_ensemble_ci_exact_project(sector, sector->n_det, sector->n_roots, roots, projected);
        if (rc != AIM_OK)
            aim_gas_ensemble_note_failure(work, "exact-sector CI projection during retraction", rc,
                (double)b, (double)work->n_sector);
        if (rc == AIM_OK && work->shared->exact_axial) {
            for (int32_t r = 0; r < sector->n_roots; ++r) {
                double *cr = projected + (size_t)r * (size_t)sector->n_det;
                for (int32_t s = 0; s < r; ++s) {
                    const double *cs = projected + (size_t)s * (size_t)sector->n_det;
                    double overlap = 0.0;
                    rc = aim_ddot(sector->n_det, cs, cr, &overlap);
                    if (rc == AIM_OK) rc = aim_daxpy(sector->n_det, -overlap, cs, cr);
                    if (rc != AIM_OK) break;
                }
                double norm = 0.0;
                if (rc == AIM_OK) rc = aim_dnrm2(sector->n_det, cr, &norm);
                if (rc != AIM_OK) break;
                if (!(norm > 1e-12) || !isfinite(norm)) {
                    rc = AIM_ERR_CONVERGE;
                    aim_gas_ensemble_note_failure(work, "exact-sector CI root normalization during retraction",
                        rc, norm, 1e-12);
                    break;
                }
                rc = aim_dscal(sector->n_det, 1.0 / norm, cr);
                double overlap = 0.0;
                if (rc == AIM_OK) rc = aim_ddot(sector->n_det,
                    old + (size_t)r * (size_t)sector->n_det, cr, &overlap);
                if (rc == AIM_OK && overlap < 0.0) rc = aim_dscal(sector->n_det, -1.0, cr);
                if (rc != AIM_OK)
                    aim_gas_ensemble_note_failure(work, "exact-sector CI root normalization during retraction",
                        rc, overlap, 1.0);
            }
        }
        if (rc == AIM_OK) memcpy(roots, projected, count * sizeof(double));
        free(projected);
    }
    if (rc == AIM_OK && !work->shared->exact_axial) {
        for (int32_t b = 0; b < work->n_ci_symmetry_blocks && rc == AIM_OK; ++b) {
            aim_gas_ensemble_ci_symmetry_block *block = &work->ci_symmetry_blocks[b];
            const size_t count = (size_t)block->n_det * (size_t)block->n_columns;
            double *candidate = (double *)calloc(count, sizeof(double));
            double *retracted = (double *)calloc(count, sizeof(double));
            if (!candidate || !retracted) { free(candidate); free(retracted); rc = AIM_ERR_NOMEM; break; }
            rc = aim_gas_ensemble_ci_symmetry_pack(work, work->trial, block, candidate);
            double defect = 0.0;
            aim_gas_ensemble_ci_positive_project_context project_context = {work, work->trial, block};
            if (rc == AIM_OK) rc = aim_gas_ensemble_ci_component_intersection_project(
                &project_context, block->n_det, block->n_columns, candidate, retracted);
            if (rc == AIM_OK) rc = aim_gasscf_ci_equivariant_polar_retract(block->n_det,
                block->n_columns, block->n_ops, work->state_symmetry_group_index,
                work->n_state_symmetry_ops, block->R_all, aim_gas_ensemble_ci_symmetry_action,
                block, retracted, 1e-8, candidate, &defect);
            double *sector_check = NULL;
            if (rc == AIM_OK) {
                sector_check = (double *)calloc((size_t)block->n_det, sizeof(double));
                if (!sector_check) rc = AIM_ERR_NOMEM;
            }
            if (rc == AIM_OK) for (int32_t r = 0; r < block->n_columns; ++r) {
                const int32_t s = block->sector_index[r];
                if (s < 0 || s >= work->n_sector) { rc = AIM_ERR_PRECISION; break; }
                aim_gas_ensemble_ci_sector *sector = &work->sectors[s];
                const double *root = candidate + (size_t)r * (size_t)block->n_det;
                rc = aim_gas_ensemble_ci_exact_project(sector, block->n_det, 1, root, sector_check);
                if (rc != AIM_OK) break;
                if (!aim_all_finite(sector_check, (size_t)block->n_det)) {
                    rc = AIM_ERR_PRECISION;
                    break;
                }
                double root_scale = 1.0, sector_defect = 0.0;
                for (int32_t i = 0; i < block->n_det; ++i) {
                    root_scale = fmax(root_scale, fabs(root[i]));
                    sector_defect = fmax(sector_defect, fabs(root[i] - sector_check[i]));
                }
                if (!isfinite(sector_defect) || sector_defect > 1e-8 * root_scale) {
                    defect = fmax(defect, sector_defect / root_scale);
                    rc = AIM_ERR_PRECISION;
                    break;
                }
            }
            free(sector_check);
            if (rc == AIM_OK) for (int32_t r = 0; r < block->n_columns; ++r) {
                const int32_t s = block->sector_index[r], root = block->root_index[r];
                if (s < 0 || s >= work->n_sector || root < 0 || root >= work->sectors[s].n_roots) {
                    rc = AIM_ERR_PRECISION;
                    break;
                }
                aim_gas_ensemble_ci_sector *sector = &work->sectors[s];
                memcpy(work->trial->ci_roots + sector->ci_offset +
                    (size_t)root * (size_t)block->n_det,
                    candidate + (size_t)r * (size_t)block->n_det,
                    (size_t)block->n_det * sizeof(double));
            }
            if (rc != AIM_OK)
                aim_gas_ensemble_note_failure(work, "weighted CI root-representation polar retraction", rc,
                    defect, 1.0);
            free(candidate); free(retracted);
        }
        if (rc == AIM_OK) {
            rc = aim_gas_ensemble_ci_zero_weight_retract(work);
            if (rc != AIM_OK)
                aim_gas_ensemble_note_failure(work, "zero-weight CI exact-sector/Stiefel retraction", rc, 0.0, 0.0);
        }
    }
    if (rc == AIM_OK) {
        double trial_objective = 0.0;
        rc = aim_gas_ensemble_point_evaluate(work, work->trial, &trial_objective, NULL);
        if (rc == AIM_OK)
            rc = aim_gas_ensemble_canonicalize_equal_weight_subblocks(work, work->trial);
        if (rc != AIM_OK && work->diagnostic_stage[0] == '\0')
            aim_gas_ensemble_note_failure(work, "retracted trial Hamiltonian evaluation", rc, trial_objective, 1.0);
    }
    if (rc == AIM_OK) {
        int32_t n_zero_total = 0;
        for (int32_t b = 0; b < work->n_sector; ++b) {
            const aim_gas_ensemble_ci_sector *sector = &work->sectors[b];
            if (!sector->global_weights) continue;
            for (int32_t r = 0; r < sector->n_roots; ++r)
                if (sector->global_weights[r] == 0.0) ++n_zero_total;
        }
        if (n_zero_total > 0) {
            const double root_limit = fmax(work->residual_tolerance, 0.1 * work->gradient_tolerance);
            double worst = 0.0;
            int handled = 0;
            rc = aim_gas_ensemble_zero_weight_direct(work, &handled);
            if (rc == AIM_OK && handled) {
                rc = aim_gas_ensemble_zero_root_residual(work, &worst, NULL, NULL);
                if (rc == AIM_OK && !(worst <= root_limit)) handled = 0;
            }
            if (rc == AIM_OK && !handled) {
                for (int32_t sweep = 0; sweep < AIM_GAS_ZERO_RESPONSE_SWEEPS && rc == AIM_OK; ++sweep) {
                    rc = aim_gas_ensemble_zero_weight_response(work);
                    if (rc != AIM_OK && work->diagnostic_stage[0] == '\0')
                        aim_gas_ensemble_note_failure(work, "zero-weight CI response after retraction", rc, 0.0, 0.0);
                    double trial_objective = 0.0;
                    if (rc == AIM_OK) {
                        rc = aim_gas_ensemble_point_evaluate(work, work->trial, &trial_objective, NULL);
                        if (rc != AIM_OK && work->diagnostic_stage[0] == '\0')
                            aim_gas_ensemble_note_failure(work, "post-response trial Hamiltonian evaluation", rc, trial_objective, 1.0);
                    }
                    if (rc == AIM_OK) rc = aim_gas_ensemble_zero_root_residual(work, &worst, NULL, NULL);
                    if (rc == AIM_OK && worst <= root_limit) break;
                }
                if (rc == AIM_OK && !(worst <= root_limit)) {
                    rc = AIM_ERR_CONVERGE;
                    aim_gas_ensemble_note_failure(work, "zero-weight root residual after retraction", rc, worst, root_limit);
                }
            }
        }
    }
    if (rc == AIM_OK) { work->trial_active = 1; work->trial_evaluated = 1; }
    return rc;
}

static int32_t aim_gas_ensemble_evaluate(void *user, double *objective_out, double *gradient_out)
{
    aim_gas_ensemble_joint_work *work = (aim_gas_ensemble_joint_work *)user;
    aim_gas_ensemble_point *point = aim_gas_ensemble_current_point(work);
    if (!point) return AIM_ERR_ARG;
    if (work->trial_active && work->trial_evaluated && point == work->trial) {
        if (objective_out) *objective_out = point->objective;
        if (!gradient_out) return AIM_OK;
        const int32_t grc = aim_gas_ensemble_point_gradient(work, point, gradient_out);
        if (grc != AIM_OK)
            aim_gas_ensemble_note_failure(work, "current-point analytic energy/gradient evaluation", grc, 0.0, 0.0);
        return grc;
    }
    const int32_t rc = aim_gas_ensemble_point_evaluate(work, point, objective_out, gradient_out);
    if (rc != AIM_OK)
        aim_gas_ensemble_note_failure(work, "current-point analytic energy/gradient evaluation", rc, 0.0, 0.0);
    return rc;
}

static double aim_gas_ensemble_objective_scale(void *user)
{
    const aim_gas_ensemble_point *point = aim_gas_ensemble_current_point((aim_gas_ensemble_joint_work *)user);
    return point ? point->objective_terms : 0.0;
}

static int32_t aim_gas_ensemble_commit(void *user)
{
    aim_gas_ensemble_joint_work *work = (aim_gas_ensemble_joint_work *)user;
    if (!work || !work->trial_active) return AIM_ERR_ARG;
    aim_gas_ensemble_point *swap = work->current;
    work->current = work->trial;
    work->trial = swap;
    work->trial_active = 0;
    work->trial_evaluated = 0;
    return AIM_OK;
}

/* The name of the refusal of an ensemble that holds only part of an exactly degenerate multiplet of its sector (the one-root state of one
 * component of a Delta pair; an ensemble whose last root has a partner above it). The magnetic response of a state refuses the same
 * request under the same name (aim_gasscf_magnetic.c). */
#define AIM_GAS_ENSEMBLE_CUT_MULTIPLET "degenerate_partner_outside_ensemble"
/* Two roots of a sector are degenerate when their energies differ by at most this (hartree): the components of a symmetry-protected multiplet
 * agree to the rounding of the CI solve, and the magnetic response counts the degenerate states of a root within the same tolerance by
 * default (aim_gasscf_magnetic_options_default). */
#define AIM_GAS_ENSEMBLE_DEGENERACY_TOL 1e-8

/* The weight of the reference root `ref` in the span of the re-solved roots first..last-1 of one cluster: the squared length of the projection
 * of the reference on the span. It does not depend on the basis that the re-solve chose inside an exactly degenerate cluster. */
static double aim_gas_ensemble_cluster_weight(
    int32_t n_det, const double *ref, const double *vectors, int32_t first, int32_t last)
{
    double weight = 0.0;
    for (int32_t s = first; s < last; ++s) {
        const double *v = vectors + (size_t)s * (size_t)n_det;
        double dot = 0.0;
        for (int32_t i = 0; i < n_det; ++i) dot += ref[i] * v[i];
        weight += dot * dot;
    }
    return weight;
}

/* The tracked roots of every sector against a re-solve of its lowest roots at the current Hamiltonian, started from the tracked roots, with
 * one root more than the ensemble holds, so that a degenerate partner above the last one is seen.
 *  - A root that is not degenerate with another is determined: its place in the ordering, its label and its energy must be those of the
 *    tracked root, and the overlap of the two vectors at least one half.
 *  - The roots of an exactly degenerate cluster (energies within AIM_GAS_ENSEMBLE_DEGENERACY_TOL, consecutive) are not individually
 *    determined: any rotation among them is an eigenbasis, and a re-solve returns them in an order and a rotation that the rounding of
 *    the start decides. What is determined is the cluster: its energy, and its span. The check compares the span, through the weight of each
 *    tracked root in the span of the re-solved cluster (at least a quarter, the square of the one half of a single root), and not labels
 *    and overlaps of single roots.
 *  - A cluster that the tracked roots cut (the root above the last tracked one belongs to it) is the state of one component of a
 *    multiplet: its density and its orbital gradient depend on the rotation inside the cluster and are not determined. It is refused,
 *    by name (AIM_GAS_ENSEMBLE_CUT_MULTIPLET, AIM_ERR_PRECISION), the same whatever the rounding, unless the ensemble holds the whole
 *    multiplet. */
static int32_t aim_gas_ensemble_final_root_check(
    aim_gas_ensemble_joint_work *work, int require_energy_match)
{
    if (!work || !work->current || !work->sectors) return AIM_ERR_ARG;
    int32_t rc = AIM_OK;
    for (int32_t b = 0; b < work->n_sector && rc == AIM_OK; ++b) {
        aim_gas_ensemble_ci_sector *sector = &work->sectors[b];
        const int32_t n_req = sector->n_roots;
        const int32_t sector_dim = sector->ci_rank > 0 ? sector->ci_rank : sector->n_det;
        const int32_t n_solve = sector_dim > n_req ? n_req + 1 : n_req;
        const size_t count = (size_t)sector->n_det * (size_t)n_solve;
        const double *reference = work->current->ci_roots + sector->ci_offset;
        double *energies = (double *)calloc((size_t)n_solve, sizeof(double));
        double *vectors = (double *)calloc(count, sizeof(double));
        double *residuals = (double *)calloc((size_t)n_solve, sizeof(double));
        int32_t *ordinals = (int32_t *)calloc((size_t)n_solve, sizeof(int32_t));
        int32_t *labels = (int32_t *)calloc((size_t)n_solve, sizeof(int32_t));
        double *overlaps = (double *)calloc((size_t)n_solve, sizeof(double));
        int32_t *initial_labels = (int32_t *)calloc((size_t)n_req, sizeof(int32_t));
        if (!energies || !vectors || !residuals || !ordinals || !labels || !overlaps || !initial_labels) {
            free(energies); free(vectors); free(residuals); free(ordinals); free(labels); free(overlaps); free(initial_labels);
            return AIM_ERR_NOMEM;
        }
        for (int32_t r = 0; r < n_req; ++r) initial_labels[r] = r;
        /* with the root above the tracked ones; a sector whose exact-spin and symmetry range holds no more roots than the ensemble (a one-root
         * sector of a symmetry block) has none above, and its re-solve is the ensemble's alone */
        int32_t n_found = n_solve;
        for (int attempt = 0; attempt < 2; ++attempt) {
            n_found = attempt == 0 ? n_solve : n_req;
            aim_gas_ci_multiroot_options options;
            memset(&options, 0, sizeof(options));
            int32_t ci_max_iterations = 0, ci_max_subspace = 0;
            rc = aim_gas_ensemble_ci_solver_limits(sector->n_det, n_found, &ci_max_iterations, &ci_max_subspace);
            if (rc != AIM_OK) break;
            options.n_roots = n_found;
            options.n_initial_vectors = n_req;
            options.initial_vectors = reference;
            options.initial_labels = initial_labels;
            options.spin_project = aim_gas_ensemble_ci_spin_project;
            options.diagonal_preconditioner = sector->diagonal;
            options.max_iterations = ci_max_iterations;
            options.max_subspace = ci_max_subspace;
            options.dense_limit = AIM_GASSCF_CI_DENSE_DETERMINANT_LIMIT;
            options.residual_tolerance = work->residual_tolerance;
            options.projector_tolerance = 1e-9;
            aim_gas_ci_multiroot_report solve_report;
            rc = aim_gas_ci_multiroot_solve(sector->n_det, aim_gas_ensemble_ci_h_apply,
                aim_gas_ensemble_ci_sector_project, sector, &options, energies, vectors,
                residuals, ordinals, labels, overlaps, &solve_report);
            if (rc == AIM_OK || rc == AIM_ERR_NOMEM || n_found == n_req || sector->ci_rank > 0) break;
        }
        if (rc == AIM_ERR_NOMEM) {
            free(initial_labels); free(energies); free(vectors); free(residuals); free(ordinals); free(labels); free(overlaps);
            return rc;
        }
        for (int32_t first = 0; first < n_req && rc == AIM_OK;) {
            int32_t last = first + 1;
            while (last < n_found && energies[last] - energies[last - 1] <= AIM_GAS_ENSEMBLE_DEGENERACY_TOL) ++last;
            if (last > n_req) {
                /* the cluster of the last tracked roots reaches the root above them: the ensemble cuts a multiplet */
                const double gap = energies[n_req] - energies[n_req - 1];
                aim_error_detail_set("%s: sector %d, the ensemble holds roots %d to %d of a degenerate cluster of %d (E = %.12f, gap to the next "
                                     "root %.2e): the whole multiplet must be requested", AIM_GAS_ENSEMBLE_CUT_MULTIPLET, (int)b, (int)first,
                                     (int)(n_req - 1), (int)(last - first), energies[first], gap);
                aim_gas_ensemble_note_failure(work, AIM_GAS_ENSEMBLE_CUT_MULTIPLET, AIM_ERR_PRECISION, gap, AIM_GAS_ENSEMBLE_DEGENERACY_TOL);
                rc = AIM_ERR_PRECISION;
                break;
            }
            for (int32_t r = first; r < last && rc == AIM_OK; ++r) {
                const double current_energy = work->current->root_energy[sector->root_offset + (size_t)r];
                const double energy_tol = 8.0 * work->residual_tolerance * fmax(1.0, fmax(fabs(current_energy), fabs(energies[r])));
                double overlap = overlaps[r];
                int tracked = ordinals[r] == r && labels[r] == r && overlap >= 0.5;
                if (last - first > 1) {
                    const double weight = aim_gas_ensemble_cluster_weight(sector->n_det, reference + (size_t)r * (size_t)sector->n_det,
                                                                           vectors, first, last);
                    tracked = weight >= 0.25;
                    overlap = sqrt(fmin(weight, 1.0));
                }
                if (!tracked || (require_energy_match && fabs(energies[r] - current_energy) > energy_tol)) rc = AIM_ERR_CONVERGE;
                else {
                    sector->labels[r] = r;
                    sector->overlaps[r] = overlap;
                }
            }
            first = last;
        }
        free(initial_labels); free(energies); free(vectors); free(residuals);
        free(ordinals); free(labels); free(overlaps);
    }
    return rc;
}

/* The rank bound of the dense minimum certificate: the supported range (AIM_GASSCF_MINIMUM_CERTIFICATE_MAX_RANK), or the smaller one
 * that a test asks for. */
static int32_t aim_gas_ensemble_certificate_rank_bound(const aim_gas_ensemble_joint_work *work)
{
    const int32_t supported = AIM_GASSCF_MINIMUM_CERTIFICATE_MAX_RANK;
    if (work && work->ctx && work->ctx->gasscf_certificate_max_rank > 0 &&
        work->ctx->gasscf_certificate_max_rank < supported) return work->ctx->gasscf_certificate_max_rank;
    return supported;
}

/* A solve whose projected tangent is above the rank bound is refused after the optimization, when the certificate counts it: the
 * whole solve was then spent on a result that the minimum claim cannot accept. On the finite-group path the group of the state
 * is locked before the solve, and the rank is a property of the reduced coordinates and of that group, not of the point (a state
 * whose symmetry is released during the solve can only gain directions), so a count at the initial point that is above the bound is
 * the count at the end, and the solve is refused before the first step at the price of one application of the projector per
 * reduced coordinate. The exact-axial path recomputes its orbital projection at every point and is not counted in advance. The
 * rank is at most the number of reduced coordinates, so a solve with no more coordinates than the bound needs no count. Only a
 * measured rank above the bound refuses: a count that fails for any other reason leaves the decision to the certificate, which
 * repeats its checks, and the diagnostic that the failed count left is dropped. */
static int32_t aim_gas_ensemble_minimum_certificate_preflight(aim_gas_ensemble_joint_work *work)
{
    if (!work || !work->require_minimum_certificate || (work->shared && work->shared->exact_axial)) return AIM_OK;
    const int32_t bound = aim_gas_ensemble_certificate_rank_bound(work);
    const int32_t n = work->n_variable_reduced;
    if (n <= bound) return AIM_OK;
    int32_t rank = -1;
    char saved_stage[sizeof(work->diagnostic_stage)];
    memcpy(saved_stage, work->diagnostic_stage, sizeof(saved_stage));
    const int32_t saved_status = work->diagnostic_status;
    const double saved_value = work->diagnostic_value, saved_scale = work->diagnostic_scale;
    const int32_t count_rc = aim_gasscf_projected_rank_count(n, aim_gas_ensemble_reduced_projector_apply, work, 1e-10, &rank);
    if (work->diagnostics_enabled) {
        fprintf(stderr, "gasscf-joint tangent preflight: rank=%d bound=%d reduced=%d ambient=%d status=%d\n",
            (int)rank, (int)bound, (int)n, (int)work->n_variable, (int)count_rc);
        fflush(stderr);
    }
    if (count_rc != AIM_OK) {
        memcpy(work->diagnostic_stage, saved_stage, sizeof(saved_stage));
        work->diagnostic_status = saved_status;
        work->diagnostic_value = saved_value;
        work->diagnostic_scale = saved_scale;
        return AIM_OK;
    }
    if (rank <= bound) return AIM_OK;
    if (work->soft_minimum_certificate) {
        work->require_minimum_certificate = 0;
        return AIM_OK;
    }
    work->n_projected_tangent = rank;
    aim_gas_ensemble_note_failure(work, "projected tangent rank exceeds dense certificate bound (preflight)",
        AIM_ERR_CONVERGE, (double)rank, (double)bound);
    return AIM_ERR_CONVERGE;
}

/* A ground-root return is accepted only after a complete projected Hessian
 * certificate. Large matrix-free Ritz samples cannot rule out an unvisited
 * negative mode, so this source slice refuses a minimum claim above the
 * explicit rank or dense-scratch limit. Excited and state-average targets use
 * the separate stationary-root contract and are not relabelled as minima. */
static int32_t aim_gas_ensemble_minimum_certificate(aim_gas_ensemble_joint_work *work)
{
    if (!work || !work->require_minimum_certificate) return AIM_OK;
    const int32_t n = work->n_variable_reduced;
    if (n == 0) { work->n_projected_tangent = 0; return AIM_OK; }
    aim_gasscf_projected_hessian_report certificate;
    const size_t workspace_limit = AIM_GASSCF_MINIMUM_CERTIFICATE_SCRATCH_BYTES;
    const int32_t rank_bound = aim_gas_ensemble_certificate_rank_bound(work);
    const int32_t rc = aim_gasscf_projected_hessian_certify_minimum(n,
        aim_gas_ensemble_reduced_projector_apply, work,
        aim_gas_ensemble_reduced_hvp, work, 1e-10,
        rank_bound, workspace_limit, 1e-7, 1e-8, &certificate);
    if (certificate.rank >= 0) work->n_projected_tangent = certificate.rank;
    if (work->diagnostics_enabled) {
        fprintf(stderr, "gasscf-joint tangent certificate: rank=%d reduced=%d ambient=%d hvp=%d workspace=%zu/%zu symmetry=%.3e/%.3e min-eigenvalue=%.3e max-eigenvalue=%.3e status=%d\n",
            (int)certificate.rank, (int)n, (int)work->n_variable,
            (int)certificate.hvp_applications, certificate.workspace_bytes, workspace_limit,
            certificate.symmetry_defect, certificate.symmetry_scale,
            certificate.minimum_eigenvalue, certificate.maximum_eigenvalue, (int)rc);
        fflush(stderr);
    }
    if (rc != AIM_OK && work->soft_minimum_certificate &&
        (certificate.rank > rank_bound || certificate.workspace_bytes > workspace_limit)) {
        work->diagnostic_stage[0] = '\0';
        work->diagnostic_status = AIM_OK;
        aim_error_detail_clear();
        return AIM_OK;
    }
    if (rc != AIM_OK && certificate.failure_stage) {
        double value = 0.0, scale = 0.0;
        if (certificate.rank > rank_bound) {
            value = (double)certificate.rank;
            scale = (double)rank_bound;
        } else if (certificate.workspace_bytes > workspace_limit) {
            value = (double)certificate.workspace_bytes;
            scale = (double)workspace_limit;
        } else if (strcmp(certificate.failure_stage, "projected joint Hessian symmetry certificate") == 0) {
            value = certificate.symmetry_defect;
            scale = certificate.symmetry_scale;
        } else if (strcmp(certificate.failure_stage, "negative projected joint-Hessian eigenvalue") == 0) {
            value = certificate.minimum_eigenvalue;
            scale = fabs(certificate.maximum_eigenvalue);
        }
        aim_gas_ensemble_note_failure(work, certificate.failure_stage, rc, value, scale);
    }
    return rc;
}

static int32_t aim_gas_ensemble_symmetry_restoration_check(
    aim_gas_ensemble_joint_work *work, int32_t *restored_out)
{
    if (restored_out) *restored_out = 0;
    if (!work || !work->current || !work->ensemble_spec || !work->requests || !work->resolved ||
        !work->request_sector || !work->request_root || !restored_out) return AIM_ERR_ARG;
    if (!work->require_symmetry_restored) return AIM_OK;
    if (!work->current->project_orbitals) return AIM_ERR_PRECISION;
    const size_t n_state = aim_gasscf_ensemble_spec_state_count(work->ensemble_spec);
    if (n_state < 1u || n_state > (size_t)INT32_MAX) return AIM_ERR_RANGE;
    int32_t rc = AIM_OK;
    if (work->shared->exact_axial) {
        uint8_t *checked = (uint8_t *)calloc(n_state, sizeof(uint8_t));
        if (!checked) return AIM_ERR_NOMEM;
        for (size_t i = 0u; i < n_state && rc == AIM_OK; ++i) {
            if (checked[i]) continue;
            if (work->requests[i].raw_weight == 0.0) { checked[i] = 1u; continue; }
            const aim_gas_ensemble_resolved_request *ri = &work->resolved[i];
            const int32_t si = work->request_sector[i], rr_i = work->request_root[i];
            if (si < 0 || si >= work->n_sector || rr_i < 0) { rc = AIM_ERR_ARG; break; }
            aim_gas_ensemble_ci_sector *a = &work->sectors[si];
            const size_t root_i = a->root_offset + (size_t)rr_i;
            if (ri->axial_lambda == 0) {
                double e[1] = {work->current->root_energy[root_i]};
                double w[1] = {work->requests[i].raw_weight};
                double defect = 0.0;
                rc = aim_axial_ci_multiplet_check(a->axial_projector, 1,
                    work->current->ci_roots + a->ci_offset + (size_t)rr_i * (size_t)a->n_det,
                    e, w, aim_gas_sym_state_tol(work->shared->sym), &defect);
                checked[i] = 1u;
                continue;
            }
            size_t partner = n_state;
            const int32_t other_component = 1 - ri->irrep_component;
            for (size_t j = 0u; j < n_state; ++j) {
                if (j == i || checked[j]) continue;
                const aim_gas_ensemble_resolved_request *rj = &work->resolved[j];
                if (rj->two_spin_S == ri->two_spin_S && rj->axial_lambda == ri->axial_lambda &&
                    rj->axial_parity == ri->axial_parity && rj->irrep_component == other_component &&
                    rj->ordinal == ri->ordinal) { partner = j; break; }
            }
            if (partner == n_state) { rc = AIM_ERR_PRECISION; break; }
            const int32_t sj = work->request_sector[partner], rr_j = work->request_root[partner];
            if (sj < 0 || sj >= work->n_sector || rr_j < 0) { rc = AIM_ERR_ARG; break; }
            aim_gas_ensemble_ci_sector *b = &work->sectors[sj];
            if (a->n_det != b->n_det || a->two_spin_S != b->two_spin_S) { rc = AIM_ERR_PRECISION; break; }
            double *ci = (double *)calloc(2u * (size_t)a->n_det, sizeof(double));
            if (!ci) { rc = AIM_ERR_NOMEM; break; }
            const int32_t first_component = ri->irrep_component;
            const size_t first_request = first_component == 0 ? i : partner;
            const size_t second_request = first_component == 0 ? partner : i;
            const int32_t first_sector = work->request_sector[first_request];
            const int32_t second_sector = work->request_sector[second_request];
            const int32_t first_root = work->request_root[first_request];
            const int32_t second_root = work->request_root[second_request];
            memcpy(ci, work->current->ci_roots + work->sectors[first_sector].ci_offset +
                    (size_t)first_root * (size_t)a->n_det, (size_t)a->n_det * sizeof(double));
            memcpy(ci + (size_t)a->n_det, work->current->ci_roots + work->sectors[second_sector].ci_offset +
                    (size_t)second_root * (size_t)a->n_det, (size_t)a->n_det * sizeof(double));
            const size_t first_global = work->sectors[first_sector].root_offset + (size_t)first_root;
            const size_t second_global = work->sectors[second_sector].root_offset + (size_t)second_root;
            double energy[2] = {work->current->root_energy[first_global], work->current->root_energy[second_global]};
            double raw_weight[2] = {work->requests[first_request].raw_weight,
                                    work->requests[second_request].raw_weight};
            double defect = 0.0;
            rc = aim_axial_ci_multiplet_check(a->axial_projector, 2, ci, energy, raw_weight,
                aim_gas_sym_state_tol(work->shared->sym), &defect);
            free(ci);
            checked[i] = 1u; checked[partner] = 1u;
        }
        free(checked);
        if (rc == AIM_OK) {
            double defect = 0.0;
            rc = aim_axial_rdm_check(work->shared->axial, work->shared->n_inactive,
                work->shared->n_active, work->current->gamma1, work->current->gamma2,
                aim_gas_sym_state_tol(work->shared->sym), &defect);
        }
    } else {
        uint8_t *checked = (uint8_t *)calloc(n_state, sizeof(uint8_t));
        if (!checked) return AIM_ERR_NOMEM;
        const int32_t n_act = work->shared->n_active;
        const size_t n2 = (size_t)n_act * (size_t)n_act;
        const size_t n4 = n2 * n2;
        for (size_t i = 0u; i < n_state && rc == AIM_OK; ++i) {
            if (checked[i]) continue;
            if (work->requests[i].raw_weight == 0.0) { checked[i] = 1u; continue; }
            const int32_t bundle_index = aim_gasscf_ensemble_spec_state_multiplet_index(
                work->ensemble_spec, i);
            if (bundle_index >= 0) {
                size_t first_state = 0u, bundle_count = 0u;
                aim_gasscf_multiplet_request bundle_request = {0};
                rc = aim_gasscf_ensemble_spec_multiplet_state_range(work->ensemble_spec,
                    (size_t)bundle_index, &first_state, &bundle_count);
                if (rc == AIM_OK) rc = aim_gasscf_ensemble_spec_multiplet_request(
                    work->ensemble_spec, (size_t)bundle_index, &bundle_request);
                if (rc != AIM_OK) break;
                if (first_state > n_state || bundle_count == 0u || bundle_count > n_state - first_state ||
                    i != first_state || bundle_count > (size_t)INT32_MAX ||
                    bundle_request.irrep_dimension != (int32_t)bundle_count) {
                    rc = AIM_ERR_PRECISION;
                    break;
                }
                const aim_gas_ensemble_resolved_request *first = &work->resolved[first_state];
                const int32_t sector_index = work->request_sector[first_state];
                if (first->irrep < 0 || first->irrep_dimension != (int32_t)bundle_count ||
                    first->irrep_component != -1 || sector_index < 0 || sector_index >= work->n_sector) {
                    rc = AIM_ERR_PRECISION;
                    break;
                }
                aim_gas_ensemble_ci_sector *base = &work->sectors[sector_index];
                const size_t ci_count = bundle_count * (size_t)base->n_det;
                if (ci_count > SIZE_MAX / sizeof(double) || bundle_count > SIZE_MAX / n2 ||
                    bundle_count > SIZE_MAX / n2 / sizeof(double) ||
                    bundle_count > SIZE_MAX / n4 / sizeof(double)) { rc = AIM_ERR_RANGE; break; }
                double *ci = (double *)calloc(ci_count, sizeof(double));
                double *rdm1 = (double *)calloc(bundle_count * n2, sizeof(double));
                double *rdm2 = (double *)calloc(bundle_count * n4, sizeof(double));
                double *spin = (double *)calloc(n2, sizeof(double));
                double *energy = (double *)calloc(bundle_count, sizeof(double));
                double *weight = (double *)calloc(bundle_count, sizeof(double));
                if (!ci || !rdm1 || !rdm2 || !spin || !energy || !weight) {
                    free(ci); free(rdm1); free(rdm2); free(spin); free(energy); free(weight);
                    rc = AIM_ERR_NOMEM;
                    break;
                }
                for (size_t c = 0u; c < bundle_count && rc == AIM_OK; ++c) {
                    const size_t request_index = first_state + c;
                    const int32_t member_sector_index = work->request_sector[request_index];
                    const int32_t root_index = work->request_root[request_index];
                    const aim_gas_ensemble_resolved_request *member = &work->resolved[request_index];
                    if (aim_gasscf_ensemble_spec_state_multiplet_index(work->ensemble_spec, request_index) !=
                            bundle_index || member_sector_index != sector_index || root_index < 0 ||
                        member->two_spin_S != first->two_spin_S || member->irrep != first->irrep ||
                        member->irrep_component != -1 || member->ordinal != first->ordinal + (int64_t)c) {
                        rc = AIM_ERR_PRECISION;
                        break;
                    }
                    const double *root = work->current->ci_roots + base->ci_offset +
                        (size_t)root_index * (size_t)base->n_det;
                    memcpy(ci + c * (size_t)base->n_det, root, (size_t)base->n_det * sizeof(double));
                    memset(spin, 0, n2 * sizeof(double));
                    aim_gas_ci_build_rdms(&base->topo, base->det_a, base->det_b, root, NULL,
                        rdm1 + c * n2, spin, rdm2 + c * n4);
                    energy[c] = work->current->root_energy[base->root_offset + (size_t)root_index];
                    weight[c] = 1.0 / (double)bundle_count;
                    checked[request_index] = 1u;
                }
                double defect = 0.0;
                if (rc == AIM_OK) rc = aim_sym_rep_ci_bundle_check(work->shared->rep,
                    n_act, base->n_det, base->det_a, base->det_b, work->shared->orb_space_active,
                    work->shared->U_all_ops, first->irrep, (int32_t)bundle_count,
                    ci, energy, weight, rdm1, rdm2, 1e-8, &defect);
                free(ci); free(rdm1); free(rdm2); free(spin); free(energy); free(weight);
                continue;
            }
            const aim_gas_ensemble_resolved_request *ri = &work->resolved[i];
            if (ri->irrep < 0 || ri->irrep_dimension < 1) { rc = AIM_ERR_PRECISION; break; }
            const int32_t d = ri->irrep_dimension;
            size_t family[16];
            if (d > (int32_t)(sizeof(family) / sizeof(family[0]))) { rc = AIM_ERR_UNSUPPORTED; break; }
            for (int32_t c = 0; c < d; ++c) family[c] = n_state;
            for (size_t j = 0u; j < n_state; ++j) {
                if (work->requests[j].raw_weight == 0.0) continue;
                const aim_gas_ensemble_resolved_request *rj = &work->resolved[j];
                if (rj->two_spin_S == ri->two_spin_S && rj->irrep == ri->irrep && rj->ordinal == ri->ordinal &&
                    rj->irrep_dimension == d && rj->irrep_component >= 0 && rj->irrep_component < d)
                    family[rj->irrep_component] = j;
            }
            for (int32_t c = 0; c < d; ++c) if (family[c] == n_state) { rc = AIM_ERR_PRECISION; break; }
            if (rc != AIM_OK) break;
            const int32_t first_sector = work->request_sector[family[0]];
            const int32_t first_root = work->request_root[family[0]];
            if (first_sector < 0 || first_sector >= work->n_sector || first_root < 0) { rc = AIM_ERR_ARG; break; }
            aim_gas_ensemble_ci_sector *base = &work->sectors[first_sector];
            const int32_t nd = base->n_det;
            size_t ci_count = (size_t)d * (size_t)nd;
            if ((size_t)d > SIZE_MAX / n2 || (size_t)d > SIZE_MAX / n4 ||
                ci_count > SIZE_MAX / sizeof(double) || (size_t)d * n4 > SIZE_MAX / sizeof(double)) {
                rc = AIM_ERR_RANGE; break;
            }
            double *ci = (double *)calloc(ci_count, sizeof(double));
            double *rdm1 = (double *)calloc((size_t)d * n2, sizeof(double));
            double *rdm2 = (double *)calloc((size_t)d * n4, sizeof(double));
            double *spin = (double *)calloc(n2, sizeof(double));
            int32_t *multiplet_id = (int32_t *)calloc((size_t)d, sizeof(int32_t));
            int32_t *irrep_id = (int32_t *)calloc((size_t)d, sizeof(int32_t));
            int32_t *partner_id = (int32_t *)calloc((size_t)d, sizeof(int32_t));
            double *energy = (double *)calloc((size_t)d, sizeof(double));
            double *weight = (double *)calloc((size_t)d, sizeof(double));
            if (!ci || !rdm1 || !rdm2 || !spin || !multiplet_id || !irrep_id || !partner_id || !energy || !weight) {
                free(ci); free(rdm1); free(rdm2); free(spin); free(multiplet_id); free(irrep_id);
                free(partner_id); free(energy); free(weight); rc = AIM_ERR_NOMEM; break;
            }
            for (int32_t c = 0; c < d && rc == AIM_OK; ++c) {
                const size_t req = family[c];
                const int32_t sb = work->request_sector[req], rb = work->request_root[req];
                if (sb < 0 || sb >= work->n_sector || rb < 0) { rc = AIM_ERR_ARG; break; }
                aim_gas_ensemble_ci_sector *sector = &work->sectors[sb];
                if (sector->n_det != nd || sector->two_spin_S != base->two_spin_S) { rc = AIM_ERR_PRECISION; break; }
                const double *root = work->current->ci_roots + sector->ci_offset + (size_t)rb * (size_t)nd;
                memcpy(ci + (size_t)c * (size_t)nd, root, (size_t)nd * sizeof(double));
                memset(spin, 0, n2 * sizeof(double));
                aim_gas_ci_build_rdms(&sector->topo, sector->det_a, sector->det_b, root, NULL,
                    rdm1 + (size_t)c * n2, spin, rdm2 + (size_t)c * n4);
                multiplet_id[c] = 0;
                irrep_id[c] = ri->irrep;
                partner_id[c] = c;
                energy[c] = work->current->root_energy[sector->root_offset + (size_t)rb];
                weight[c] = 1.0 / (double)d;
            }
            double defect = 0.0;
            if (rc == AIM_OK) rc = aim_sym_rep_ci_multiplet_check(work->shared->rep, n_act, nd,
                base->det_a, base->det_b, work->shared->orb_space_active, work->shared->U_all_ops,
                d, multiplet_id, irrep_id, partner_id, ci,
                work->shared->stabilizer_view.action_tolerance, &defect);
            if (rc == AIM_OK && work->requests[family[0]].raw_weight > 0.0)
                rc = aim_sym_rep_multiplet_check(work->shared->rep, n_act, work->shared->U_all_ops,
                    d, multiplet_id, irrep_id, partner_id, energy, weight, rdm1, rdm2,
                    work->shared->stabilizer_view.action_tolerance, &defect);
            for (int32_t c = 0; c < d; ++c) checked[family[c]] = 1u;
            free(ci); free(rdm1); free(rdm2); free(spin); free(multiplet_id); free(irrep_id);
            free(partner_id); free(energy); free(weight);
        }
        free(checked);
    }
    if (rc == AIM_OK) *restored_out = 1;
    return rc;
}

static int32_t aim_gas_ensemble_attach_private_state(
    aim_gas_ensemble_joint_work *work, aim_gas_ensemble_ci_sector *sector,
    int32_t root_index, const double *gamma1, const double *gamma_spin,
    const double *gamma2, aim_wfn *wfn)
{
    if (!work || !work->shared || !work->current || !sector || root_index < 0 ||
        root_index >= sector->n_roots || !gamma1 || !gamma_spin || !gamma2 || !wfn || wfn->gasscf_state)
        return AIM_ERR_ARG;
    aim_gas_ensemble_shared *shared = work->shared;
    aim_gas_ensemble_point *point = work->current;
    const int32_t n_mo = shared->n_mo, nao = shared->nao, n_inactive = shared->n_inactive;
    const int32_t n_active = shared->n_active;
    const size_t na = (size_t)n_active, na2 = na * na, na4 = na2 * na2;
    const size_t nn = (size_t)nao * (size_t)nao, mm = (size_t)n_mo * (size_t)n_mo;
    const size_t n_ap = na * (na + 1u) / 2u;
    if (na4 > SIZE_MAX / sizeof(double) || n_ap > SIZE_MAX / nn / sizeof(double) ||
        (size_t)sector->n_det > SIZE_MAX / sizeof(uint32_t)) return AIM_ERR_RANGE;
    aim_gasscf_state *state = (aim_gasscf_state *)calloc(1u, sizeof(*state));
    if (!state) return AIM_ERR_NOMEM;
    state->nao = nao;
    state->n_mo = n_mo;
    state->n_inact = n_inactive;
    state->n_act = n_active;
    state->n_gas = shared->n_gas;
    state->n_det = sector->n_det;
    state->two_spin_S = sector->two_spin_S;
    memcpy(state->gas_norb, shared->gas_norb, sizeof(state->gas_norb));
    memcpy(state->cum_min, shared->cum_min, sizeof(state->cum_min));
    memcpy(state->cum_max, shared->cum_max, sizeof(state->cum_max));
    state->C_mo = (double *)malloc(mm * sizeof(double));
    state->F_inact_ao = (double *)calloc(nn, sizeof(double));
    state->F_act_ao = (double *)calloc(nn, sizeof(double));
    state->F_gen_mo = (double *)calloc(mm, sizeof(double));
    state->h_eff_act = (double *)calloc(na2, sizeof(double));
    state->eri_act = (double *)calloc(na4, sizeof(double));
    state->det_a = (uint32_t *)malloc((size_t)sector->n_det * sizeof(uint32_t));
    state->det_b = (uint32_t *)malloc((size_t)sector->n_det * sizeof(uint32_t));
    state->ci_c0 = (double *)malloc((size_t)sector->n_det * sizeof(double));
    state->gamma1_act = (double *)malloc(na2 * sizeof(double));
    state->gamma_spin_act = (double *)malloc(na2 * sizeof(double));
    state->gamma2_act = (double *)malloc(na4 * sizeof(double));
    double *j_ap = (double *)calloc(n_ap * nn, sizeof(double));
    double *f_total = (double *)calloc(mm, sizeof(double));
    if (!state->C_mo || !state->F_inact_ao || !state->F_act_ao || !state->F_gen_mo ||
        !state->h_eff_act || !state->eri_act || !state->det_a || !state->det_b ||
        !state->ci_c0 || !state->gamma1_act || !state->gamma_spin_act || !state->gamma2_act ||
        !j_ap || !f_total) {
        free(j_ap); free(f_total); aim_gasscf_state_destroy(state);
        return AIM_ERR_NOMEM;
    }
    const size_t root = sector->root_offset + (size_t)root_index;
    memcpy(state->C_mo, point->C_mo, mm * sizeof(double));
    memcpy(state->det_a, sector->det_a, (size_t)sector->n_det * sizeof(uint32_t));
    memcpy(state->det_b, sector->det_b, (size_t)sector->n_det * sizeof(uint32_t));
    memcpy(state->ci_c0, point->ci_roots + sector->ci_offset +
        (size_t)root_index * (size_t)sector->n_det, (size_t)sector->n_det * sizeof(double));
    memcpy(state->gamma1_act, gamma1, na2 * sizeof(double));
    memcpy(state->gamma_spin_act, gamma_spin, na2 * sizeof(double));
    memcpy(state->gamma2_act, gamma2, na4 * sizeof(double));
    const int32_t apply_parent_masks = aim_gas_ensemble_parent_masks_certified(work, point);
    int32_t rc = aim_gas_eval_ao_and_eri(work->ctx, aim_gas_ensemble_hamiltonian_ints(shared),
        shared->sym, apply_parent_masks, nao, n_mo, n_inactive, n_active, point->C_mo, shared->h_ao, shared->v_nn,
        gamma1, state->F_inact_ao, state->F_act_ao, state->h_eff_act, state->eri_act,
        j_ap, &state->e_inact_plus_vnn);
    if (rc == AIM_OK) rc = aim_gas_build_fock_gen(nao, n_mo, n_inactive, n_active,
        point->C_mo, state->F_inact_ao, state->F_act_ao, gamma1, gamma2, j_ap, f_total,
        state->F_gen_mo);
    free(j_ap); free(f_total);
    if (rc != AIM_OK) { aim_gasscf_state_destroy(state); return rc; }
    state->e_act_0 = point->root_energy[root];
    state->s2_val = point->root_s2[root];
    const aim_gasscf_sym_report *sym_report = aim_gas_sym_report_get(shared->sym);
    if (sym_report) state->sym = *sym_report;
    snprintf(state->sym.label, sizeof(state->sym.label), "%s", shared->symmetry_group);
    if (!shared->exact_axial) {
        state->sym.n_verified = shared->stabilizer_view.subgroup_order;
        state->sym.n_closed = shared->stabilizer_view.subgroup_order;
    }
    state->sym.constrained = point->project_orbitals;
    state->sym.rot_full_ops = point->project_orbitals && !shared->exact_axial
        ? point->orbital_projection_ops : 0;
    state->sym.rot_full_iters = point->project_orbitals ? 1 : 0;
    state->sym.n_det_full = sector->n_det;
    state->sym.ci_blocked = sector->spatial_projector || sector->axial_projector;
    state->sym.n_det_ci = sector->n_det;
    if (sector->spatial_projector) state->sym.n_det_ci = sector->solve_report.sector_dimension;
    if (sector->axial_projector) state->sym.n_det_ci = aim_axial_ci_rank(sector->axial_projector);
    char constraint_text[512];
    snprintf(constraint_text, sizeof(constraint_text),
        "joint analytic Newton; exact spin sector; orbital projection %s, order %d%s; Q action bounds active %.2e/%.2e frame %.2e/%.2e h/ERI %.2e/%.2e; state group %s, order %d under geometry %s",
        point->project_orbitals ? "active" : "inactive",
        point->orbital_projection_ops,
        point->parent_labels_locked ? "; parent labels locked" : "",
        shared->exact_axial ? 0.0 : shared->stabilizer_view.max_induced_action_projection_bound,
        shared->exact_axial ? 0.0 : shared->stabilizer_view.max_induced_group_law_bound,
        shared->exact_axial ? 0.0 : shared->stabilizer_view.max_induced_frame_action_projection_bound,
        shared->exact_axial ? 0.0 : shared->stabilizer_view.max_induced_frame_group_law_bound,
        shared->exact_axial ? 0.0 : shared->active_h_covariance_frobenius_relative,
        shared->exact_axial ? 0.0 : shared->active_eri_covariance_frobenius_relative,
        work->state_symmetry_group[0] ? work->state_symmetry_group : "C1",
        point->project_orbitals ? (work->shared->exact_axial ? 0 : work->n_state_symmetry_ops) : 1,
        shared->symmetry_parent_group[0] ? shared->symmetry_parent_group : "C1");
    snprintf(state->sym.constraint, sizeof(state->sym.constraint), "%.*s",
        (int)(sizeof(state->sym.constraint) - 1u), constraint_text);
    snprintf(wfn->gasscf_constraint, sizeof(wfn->gasscf_constraint), "%s", state->sym.constraint);
    wfn->gasscf_state = state;
    return AIM_OK;
}

static void aim_gas_ensemble_rollback(void *user)
{
    aim_gas_ensemble_joint_work *work = (aim_gas_ensemble_joint_work *)user;
    if (!work) return;
    work->trial_active = 0;
    work->trial_evaluated = 0;
    for (int32_t b = 0; b < work->n_sector; ++b) {
        work->sectors[b].h_eff = work->current->h_eff_active;
        work->sectors[b].eri = work->current->eri_active;
        if (work->sectors[b].diagonal && work->current &&
            work->current->h_eff_active && work->current->eri_active) {
            aim_gas_ci_build_diag(&work->sectors[b].topo,
                work->sectors[b].det_a, work->sectors[b].det_b,
                work->current->h_eff_active, work->current->eri_active,
                0.0, 0.0, work->sectors[b].diagonal);
        }
    }
}

static int32_t aim_gas_ensemble_stationarity_residual(
    void *user, double *residual_norm_out, double *tolerance_out)
{
    aim_gas_ensemble_joint_work *work = (aim_gas_ensemble_joint_work *)user;
    if (!work || !work->current || !residual_norm_out || !tolerance_out) return AIM_ERR_ARG;
    double residual_max = 0.0;
    for (size_t r = 0u; r < work->n_root_total; ++r) {
        const double residual = work->current->root_residual[r];
        if (!isfinite(residual) || residual < 0.0) return AIM_ERR_PRECISION;
        residual_max = fmax(residual_max, residual);
    }
    *residual_norm_out = residual_max;
    *tolerance_out = fmax(work->residual_tolerance, 0.1 * work->gradient_tolerance);
    return isfinite(*tolerance_out) && *tolerance_out >= 0.0 ? AIM_OK : AIM_ERR_PRECISION;
}

/* The progress line of a long solve: shown when the solve is traced and when its Hessian-vector products are verified (a test). */
static void aim_gas_ensemble_joint_progress(
    void *user, int32_t iteration, int32_t accepted_steps, int32_t rejected_trials,
    double objective, double gradient_norm, double trust_radius)
{
    aim_gas_ensemble_joint_work *work = (aim_gas_ensemble_joint_work *)user;
    if (!work || !(work->diagnostics_enabled || (work->ctx && work->ctx->gasscf_hvp_reference_verify_enabled))) return;
    fprintf(stderr, "gasscf-joint newton: iteration %d, %d steps accepted, %d trials rejected, objective %.12f, projected gradient %.3e, trust radius %.2e, %.0f s\n",
        (int)iteration, (int)accepted_steps, (int)rejected_trials, objective, gradient_norm, trust_radius,
        1e-9 * (double)(aim_sym_now_ns() - work->progress_t0_ns));
    fflush(stderr);
}

static int32_t aim_gas_ensemble_validate_stationary(void *user, double objective, double gradient_norm)
{
    aim_gas_ensemble_joint_work *work = (aim_gas_ensemble_joint_work *)user;
    if (!work || !work->current || !isfinite(objective) || !isfinite(gradient_norm)) return AIM_ERR_ARG;
    work->diagnostic_stage[0] = '\0';
    work->diagnostic_status = AIM_OK;
    work->diagnostic_value = 0.0;
    work->diagnostic_scale = 0.0;
    double residual_max = 0.0;
    for (size_t r = 0u; r < work->n_root_total; ++r)
        residual_max = fmax(residual_max, work->current->root_residual[r]);
    if (residual_max > fmax(work->residual_tolerance, 0.1 * work->gradient_tolerance)) {
        aim_gas_ensemble_note_failure(work, "tracked CI root residual check", AIM_ERR_CONVERGE,
            residual_max, fmax(work->residual_tolerance, 0.1 * work->gradient_tolerance));
        return AIM_ERR_CONVERGE;
    }
    int32_t restored = 0;
    int32_t rc = aim_gas_ensemble_symmetry_restoration_check(work, &restored);
    if (rc != AIM_OK)
        aim_gas_ensemble_note_failure(work, "weighted state symmetry restoration check", rc, 0.0, 0.0);
    if (rc == AIM_OK) {
        rc = aim_gas_ensemble_final_root_check(work, 1);
        if (rc != AIM_OK && strcmp(work->diagnostic_stage, AIM_GAS_ENSEMBLE_CUT_MULTIPLET) != 0)
            aim_gas_ensemble_note_failure(work, "tracked CI root eigenpair check", rc, 0.0, 0.0);
    }
    if (rc == AIM_OK) {
        rc = aim_gas_ensemble_minimum_certificate(work);
        if (rc != AIM_OK && work->diagnostic_status == AIM_OK)
            aim_gas_ensemble_note_failure(work, "stationary joint minimum certificate", rc, 0.0, 0.0);
    }
    return rc;
}

static void aim_gas_ensemble_report_failure(
    aim_gasscf_ensemble_report *report, int32_t status, const char *detail);

static int32_t aim_gas_ensemble_partial_report(
    aim_gas_ensemble_joint_work *work, const aim_gasscf_joint_report *joint_report,
    aim_gasscf_ensemble_report *report)
{
    if (!work || !work->current || !joint_report || !report ||
        (joint_report->accepted_steps <= 0 && !joint_report->stationary_candidate)) return AIM_ERR_CONVERGE;
    double *gradient = (double *)calloc(work->n_variable ? (size_t)work->n_variable : 1u, sizeof(double));
    if (!gradient) return AIM_ERR_NOMEM;
    double objective = 0.0;
    int32_t rc = aim_gas_ensemble_point_evaluate(work, work->current, &objective, gradient);
    if (rc == AIM_OK && work->n_variable > 0)
        rc = aim_gas_ensemble_project(work, work->n_variable, gradient);
    if (rc == AIM_OK) rc = aim_gas_ensemble_final_root_check(work, 0);
    if (rc == AIM_OK) {
        double orbital_max = 0.0;
        for (size_t k = 0u; k < work->n_pair; ++k) orbital_max = fmax(orbital_max, fabs(gradient[k]));
        report->iterations = joint_report->iterations;
        report->has_aggregate_energy = 1;
        report->aggregate_energy_hartree = objective;
        report->has_orbital_objective = 1;
        report->orbital_objective_hartree = objective;
        report->has_orbital_grad_max = 1;
        report->orbital_grad_max = orbital_max;
        int32_t restored = 0;
        const int32_t symmetry_rc = aim_gas_ensemble_symmetry_restoration_check(work, &restored);
        if (symmetry_rc == AIM_OK) report->symmetry_restored = restored;
        else if (work->require_symmetry_restored) rc = symmetry_rc;
    }
    free(gradient);
    if (rc == AIM_OK) {
        char detail[200];
        if (joint_report->accepted_steps > 0)
            snprintf(detail, sizeof(detail),
                "joint GASSCF returned the last accepted trial after %d accepted steps; projected residual %.3e, status %d",
                (int)joint_report->accepted_steps, joint_report->projected_gradient_norm, (int)joint_report->status);
        else
            snprintf(detail, sizeof(detail),
                "joint GASSCF retained its valid initial trial; stationarity or stability was inconclusive (residual %.3e, status %d)",
                joint_report->projected_gradient_norm, (int)joint_report->status);
        aim_gas_ensemble_report_failure(report, AIM_ERR_CONVERGE, detail);
    }
    return rc;
}

static void aim_gas_ensemble_report_failure(
    aim_gasscf_ensemble_report *report, int32_t status, const char *detail)
{
    if (!detail || !detail[0]) detail = "coupled state-average GASSCF did not converge";
    if (report) {
        report->converged = 0;
        report->status = status;
        size_t len = strlen(detail);
        if (len >= sizeof(report->detail)) len = sizeof(report->detail) - 1u;
        memcpy(report->detail, detail, len);
        report->detail[len] = '\0';
    }
    aim_error_detail_set("%s", detail);
}

/* Borrow the exact CI Hamiltonian and accepted integrals while the common
 * orbital frame is still live. X acts only in the active determinant space.
 * Inactive and nuclear identity terms enter the permanent moment separately. */
static int32_t aim_gas_cp_one_body(void *ptr, const double *X, const double *ci, double *out)
{
    aim_gas_ensemble_ci_sector *sector = ptr;
    size_t na = (size_t)sector->topo.n_act;
    double *zero = calloc(na*na*na*na, sizeof(double));
    if (!zero) return AIM_ERR_NOMEM;
    int32_t rc = aim_gas_ci_integral_derivative_apply(&sector->topo, sector->det_a,
                                                       sector->det_b, X, zero, ci, out);
    free(zero);
    return rc;
}

static int32_t aim_gas_cp_orbital_column(void *ptr, const double *K, double *dF, double *dH_ci)
{
    aim_gas_ensemble_joint_work *w = ptr;
    const aim_gas_ensemble_shared *s = w->shared;
    const aim_gas_ensemble_point *point = w->current;
    size_t na = (size_t)s->n_active, count = aim_gasscf_ensemble_spec_state_count(w->ensemble_spec);
    double *dh = calloc(na*na, sizeof(double)), *deri = calloc(na*na*na*na, sizeof(double));
    if (!dh || !deri) { free(dh); free(deri); return AIM_ERR_NOMEM; }
    /* Same derivative engine as the joint HVP. This unconstrained response
     * keeps every derivative integral for its supplied orbital perturbation. */
    int32_t rc = aim_gas_orbital_directional_derivatives(w->ctx, aim_gas_ensemble_hamiltonian_ints(s), NULL,
        s->nao, s->n_mo, s->n_inactive, s->n_active, point->C_mo, point->F_inact_ao,
        point->F_act_ao, point->gamma1, point->gamma2, point->J_active_pairs, 0, K, dh, deri, dF);
    for (size_t i = 0; i < count && rc == AIM_OK; ++i) {
        const aim_gas_ensemble_ci_sector *sector = w->sectors + w->request_sector[i];
        size_t n = (size_t)sector->n_det;
        const double *ci = point->ci_roots + sector->ci_offset + (size_t)w->request_root[i]*n;
        rc = aim_gas_ci_integral_derivative_apply(&sector->topo, sector->det_a, sector->det_b,
                                                   dh, deri, ci, dH_ci);
        dH_ci += n;
    }
    free(dh); free(deri);
    return rc;
}

static int32_t aim_gas_cp_mixed_column(void *ptr, size_t i, const double *dc, size_t n, double *gradient)
{
    aim_gas_ensemble_joint_work *w = ptr;
    const aim_gas_ensemble_shared *s = w->shared;
    const aim_gas_ensemble_point *point = w->current;
    const aim_gas_ensemble_ci_sector *sector = w->sectors + w->request_sector[i];
    const double *ci = point->ci_roots + sector->ci_offset + (size_t)w->request_root[i]*(size_t)sector->n_det;
    if (w->n_pair != n) return AIM_ERR_PRECISION;
    int32_t rc = aim_gas_ci_mixed_orbital_gradient(w->ctx, aim_gas_ensemble_hamiltonian_ints(s), NULL,
        s->nao, s->n_mo, s->n_inactive, s->n_active, point->C_mo, point->F_inact_ao, &sector->topo,
        sector->det_a, sector->det_b, ci, dc, point->J_active_pairs, n, w->pair_p, w->pair_q, gradient);
    if (rc == AIM_OK) for (size_t k = 0; k < n; ++k) gradient[k] /= AIM_GAS_SQRT2;
    return rc;
}

static int32_t aim_gas_ensemble_electric(
    aim_gas_ensemble_joint_work *w, aim_wfn *const *state_wfns,
    aim_gasscf_electric_state *states, aim_gasscf_electric_report *report)
{
    const aim_gas_ensemble_shared *s = w->shared;
    const aim_gas_ensemble_point *point = w->current;
    const size_t count = aim_gasscf_ensemble_spec_state_count(w->ensemble_spec);
    if (count > SIZE_MAX / sizeof(aim_gas_cp_root)) return AIM_ERR_RANGE;
    aim_gas_cp_root *roots = calloc(count, sizeof(*roots));
    if (!roots) return AIM_ERR_NOMEM;
    int32_t rc = AIM_OK;
    for (size_t i = 0; i < count; ++i) {
        aim_gas_ensemble_ci_sector *sector = w->sectors + w->request_sector[i];
        const size_t r = (size_t)w->request_root[i];
        const int64_t id = w->requests[i].has_state_id ? w->requests[i].state_id : (int64_t)i;
        aim_rdm_record one;
        rc = aim_rdm_archive_record_info(state_wfns[i]->rdm_archive, 0, &one);
        if (rc != AIM_OK) break;
        if (one.rank != 1 || one.bra_state_id != id || one.ket_state_id != id ||
            one.value_count != (size_t)s->n_active*(size_t)s->n_active ||
            !one.density_kind || !one.real_values || strcmp(one.density_kind, "state_expectation")) { rc = AIM_ERR_UNSUPPORTED; break; }
        roots[i] = (aim_gas_cp_root){
            .state_id = id, .weight = sector->global_weights[r],
            .energy = point->root_energy[sector->root_offset+r],
            .two_S = sector->two_spin_S, .n_det = sector->n_det,
            .ci = point->ci_roots + sector->ci_offset + r*(size_t)sector->n_det,
            .gamma = one.real_values, .sector = sector, .spin = aim_gas_ensemble_ci_spin_project,
            .hamiltonian = aim_gas_ensemble_ci_h_apply, .one_body = aim_gas_cp_one_body
        };
    }
    aim_gas_cp_view view = {
        .proto = w->proto, .n_mo = s->n_mo, .n_inactive = s->n_inactive, .n_active = s->n_active,
        .C = point->C_mo, .space = s->orb_space, .n_states = count, .roots = roots,
        .F_gen = point->F_generalized_mo, .F_core = point->F_inact_ao,
        .work = w, .orbital = aim_gas_cp_orbital_column, .mixed = aim_gas_cp_mixed_column
    };
    if (rc == AIM_OK) rc = aim_gas_cp_electric(&view, states, report);
    free(roots);
    return rc;
}

/* A response that needs the live converged workspaces (the electric block below, and the magnetic one of
 * aim_gasscf_magnetic_glue.inc) runs once, after the state WFNs and the aggregate WFN exist and before they are handed
 * to the result. A non-OK status is recorded by the callee in its own report and leaves the converged optimization
 * itself unchanged; the result is then not created, as for the electric response. */
typedef struct aim_gas_post_solve {
    int32_t (*run)(void *user, aim_gas_ensemble_joint_work *work, aim_wfn *const *state_wfns, aim_wfn *aggregate_wfn);
    void *user;
} aim_gas_post_solve;

/* Shared normal entry: one shared orbital frame, dynamic exact spin/symmetry
 * CI blocks, and one simultaneous CI/orbital stationarity solve. Initial
 * multiroot diagonalizations define the root identities at the starting frame;
 * no CI re-solve occurs on orbital trials. A final non-mutating multiroot
 * check verifies the requested root ordinals against the accepted Hamiltonian. */
static aim_gasscf_ensemble_result *aim_gas_run_ensemble_post(
    aim_ctx *ctx,
    const aim_wfn *seed_wfn,
    const aim_gasscf_ensemble_spec *spec,
    int allow_unconverged,
    aim_wfn **unconverged_wfn_out,
    aim_gasscf_electric_state *electric_states,
    aim_gasscf_electric_report *electric,
    const aim_gas_post_solve *post,
    aim_gasscf_ensemble_report *report_out)
{
    aim_error_detail_clear();
    if (unconverged_wfn_out) *unconverged_wfn_out = NULL;
    aim_gasscf_ensemble_report report;
    memset(&report, 0, sizeof(report));
    report.status = AIM_ERR_ARG;
    const aim_gasscf_spec *common = aim_gasscf_ensemble_spec_common_internal(spec);
    const size_t n_state = aim_gasscf_ensemble_spec_state_count(spec);
    if (!ctx || !seed_wfn || !spec || !common || n_state == 0u || n_state > (size_t)INT32_MAX ||
        (allow_unconverged != 0 && (allow_unconverged != 1 || !unconverged_wfn_out || n_state != 1u))) {
        aim_gas_ensemble_report_failure(&report, AIM_ERR_ARG,
            "GASSCF ensemble requires a context, seed wavefunction and nonempty state list");
        if (report_out) *report_out = report;
        return NULL;
    }
    const int32_t single_thread_linalg = (!ctx || ctx->n_threads <= 1);
    const int32_t saved_linalg_threads = single_thread_linalg ? aim_linalg_parallel_worker_enter() : -1;
    report.n_states = n_state;
    aim_gasscf_state_request *requests = (aim_gasscf_state_request *)calloc(n_state, sizeof(*requests));
    aim_gas_ensemble_resolved_request *resolved =
        (aim_gas_ensemble_resolved_request *)calloc(n_state, sizeof(*resolved));
    aim_gas_ensemble_sector_key *keys = (aim_gas_ensemble_sector_key *)calloc(n_state, sizeof(*keys));
    int32_t *request_sector = (int32_t *)calloc(n_state, sizeof(*request_sector));
    int32_t *request_root = (int32_t *)calloc(n_state, sizeof(*request_root));
    aim_gasscf_ensemble_state_output *state_outputs =
        (aim_gasscf_ensemble_state_output *)calloc(n_state, sizeof(*state_outputs));
    aim_wfn **state_wfns = (aim_wfn **)calloc(n_state, sizeof(*state_wfns));
    aim_gasscf_ensemble_result *result = NULL;
    int partial = 0;
    aim_wfn *aggregate_wfn = NULL;
    aim_gas_ensemble_shared shared;
    memset(&shared, 0, sizeof(shared));
    aim_gas_ensemble_ci_sector *sectors = NULL;
    aim_gas_ensemble_joint_work work;
    memset(&work, 0, sizeof(work));
    int32_t rc = AIM_OK;
    const char *failure_stage = "ensemble request validation";
    char failure_context[128] = "";
    if (!requests || !resolved || !keys || !request_sector || !request_root || !state_outputs || !state_wfns)
        rc = AIM_ERR_NOMEM;
    for (size_t i = 0u; i < n_state && rc == AIM_OK; ++i) {
        rc = aim_gasscf_ensemble_spec_state_request(spec, i, &requests[i]);
        const double weight = aim_gasscf_ensemble_spec_normalized_weight(spec, i);
        if (rc == AIM_OK && (!isfinite(weight) || weight < 0.0)) rc = AIM_ERR_PRECISION;
    }
    if (rc == AIM_OK) {
        int32_t inferred_two_spin_S = 0;
        if (seed_wfn->gasscf_state && seed_wfn->gasscf_state->two_spin_S >= 0)
            inferred_two_spin_S = seed_wfn->gasscf_state->two_spin_S;
        else if (seed_wfn->has_spin_1rdm && seed_wfn->spin_two_S >= 0)
            inferred_two_spin_S = seed_wfn->spin_two_S;
        else {
            int32_t n_somo = 0;
            if (seed_wfn->no_occ) for (int32_t i = 0; i < seed_wfn->n_no; ++i)
                if (fabs(seed_wfn->no_occ[i] - 1.0) <= 0.35) ++n_somo;
            if (n_somo > 0 && ((int32_t)llround(seed_wfn->nelec) - n_somo) % 2 == 0)
                inferred_two_spin_S = n_somo;
            else inferred_two_spin_S = ((int32_t)llround(seed_wfn->nelec) & 1) ? 1 : 0;
        }
        int32_t auto_two_spin_S = inferred_two_spin_S;
        for (size_t i = 0u; i < n_state; ++i) if (requests[i].has_multiplicity &&
            requests[i].multiplicity > 0 && requests[i].multiplicity - 1 > auto_two_spin_S)
            auto_two_spin_S = requests[i].multiplicity - 1;
        const char *shared_failure_stage = NULL;
        rc = aim_gas_ensemble_shared_create(ctx, seed_wfn, common,
            auto_two_spin_S, &shared, &shared_failure_stage);
        if (rc != AIM_OK && shared_failure_stage) failure_stage = shared_failure_stage;
    }
    if (rc == AIM_OK) {
        report.n_inactive = shared.n_inactive;
        report.n_active_orbitals = shared.n_active;
        report.n_active_electrons = shared.n_active_electrons;
    }
    for (size_t i = 0u; i < n_state && rc == AIM_OK; ++i) {
        failure_stage = "state spin and symmetry resolution";
        const int32_t bundle_index = aim_gasscf_ensemble_spec_state_multiplet_index(spec, i);
        rc = aim_gas_ensemble_resolve_request(&shared, seed_wfn, &requests[i], bundle_index >= 0,
            &resolved[i]);
        if (rc == AIM_OK && (resolved[i].two_spin_S > shared.n_active_electrons ||
            resolved[i].two_spin_S > 2 * shared.n_active - shared.n_active_electrons ||
            ((shared.n_active_electrons + resolved[i].two_spin_S) & 1) != 0 ||
            ((shared.n_active_electrons - resolved[i].two_spin_S) & 1) != 0)) rc = AIM_ERR_UNSUPPORTED;
    }
    size_t n_sector = 0u;
    if (rc == AIM_OK) {
        failure_stage = "CI request grouping";
        rc = aim_gas_ensemble_group_requests(n_state, resolved, &n_sector,
            keys, request_sector, request_root);
    }
    if (rc == AIM_OK && (n_sector < 1u || n_sector > (size_t)INT32_MAX ||
        n_sector > SIZE_MAX / sizeof(*sectors))) rc = AIM_ERR_RANGE;
    if (rc == AIM_OK) {
        sectors = (aim_gas_ensemble_ci_sector *)calloc(n_sector, sizeof(*sectors));
        if (!sectors) rc = AIM_ERR_NOMEM;
    }
    const double grad_tol = common->grad_tol > 0.0 ? common->grad_tol : 1e-5;
    const double root_tol = fmax(1e-10, fmin(1e-7, 0.1 * grad_tol));
    for (size_t b = 0u; b < n_sector && rc == AIM_OK; ++b) {
        if (keys[b].n_roots < 1) { rc = AIM_ERR_ARG; break; }
        failure_stage = "CI sector determinant, spin projector and root setup";
        rc = aim_gas_ensemble_ci_sector_solve(&sectors[b], seed_wfn->gasscf_state,
            shared.n_active, shared.n_gas,
            shared.gas_norb, shared.cum_min, shared.cum_max, shared.n_active_electrons,
            keys[b].two_spin_S, keys[b].n_roots, shared.rep, keys[b].irrep,
            keys[b].irrep_component, shared.exact_axial ? shared.axial : NULL,
            shared.n_inactive, keys[b].axial_lambda, keys[b].axial_parity,
            keys[b].axial_reflection, 0, NULL, NULL, shared.orb_space_active,
            shared.U_all_ops, shared.h_eff_active, shared.eri_active, root_tol);
        if (rc == AIM_OK) {
            sectors[b].irrep = keys[b].irrep;
            sectors[b].irrep_component = keys[b].irrep_component;
        }
        if (rc != AIM_OK && sectors[b].setup_failure_stage)
            failure_stage = sectors[b].setup_failure_stage;
        if (rc != AIM_OK) {
            if (strcmp(failure_stage, "exact-sector multiroot CI solve") == 0) {
                const aim_gas_ci_multiroot_report *sr = &sectors[b].solve_report;
                snprintf(failure_context, sizeof(failure_context),
                    "sector %zu det %d rank %d dense %d it %d roots %d/%d residual %.3e stagnated %d",
                    b, (int)sectors[b].n_det, (int)sr->sector_dimension, (int)sr->used_dense,
                    (int)sr->iterations, (int)sr->converged_roots, (int)sectors[b].n_roots,
                    sr->max_residual, (int)sr->stagnated);
            }
            break;
        }
        failure_stage = "CI sector weight storage";
        sectors[b].global_weights = (double *)calloc((size_t)sectors[b].n_roots, sizeof(double));
        sectors[b].block_weights = (double *)calloc((size_t)sectors[b].n_roots, sizeof(double));
        if (!sectors[b].global_weights || !sectors[b].block_weights) rc = AIM_ERR_NOMEM;
    }
    if (rc == AIM_OK) {
        failure_stage = "CI state weight map";
        for (size_t i = 0u; i < n_state && rc == AIM_OK; ++i) {
            const int32_t b = request_sector[i], r = request_root[i];
            if (b < 0 || (size_t)b >= n_sector || r < 0 || r >= sectors[b].n_roots ||
                sectors[b].global_weights[r] != 0.0 || aim_gasscf_ensemble_spec_normalized_weight(spec, i) == 0.0) {
                if (b < 0 || (size_t)b >= n_sector || r < 0 || r >= sectors[b].n_roots) rc = AIM_ERR_ARG;
                else if (sectors[b].global_weights[r] != 0.0) rc = AIM_ERR_ARG;
                else if (aim_gasscf_ensemble_spec_normalized_weight(spec, i) == 0.0) {
                    /* A zero-weight request still occupies a unique tracked root slot. */
                    for (size_t j = 0u; j < i; ++j)
                        if (request_sector[j] == b && request_root[j] == r) rc = AIM_ERR_ARG;
                }
                if (rc != AIM_OK) break;
            }
            const double weight = aim_gasscf_ensemble_spec_normalized_weight(spec, i);
            if (weight > 0.0) sectors[b].global_weights[r] = weight;
        }
    }
    if (rc == AIM_OK) {
        failure_stage = "CI request root uniqueness";
        /* A zero-weight root is still a unique request identity; record its
         * occupancy separately because 0.0 is also the physical weight. */
        for (size_t i = 0u; i < n_state && rc == AIM_OK; ++i) for (size_t j = 0u; j < i; ++j)
            if (request_sector[i] == request_sector[j] && request_root[i] == request_root[j]) rc = AIM_ERR_ARG;
    }
    if (rc == AIM_OK) {
        for (size_t i = 0u; i < n_state; ++i) {
            const int32_t b = request_sector[i], r = request_root[i];
            const double weight = aim_gasscf_ensemble_spec_normalized_weight(spec, i);
            sectors[b].global_weights[r] = weight;
            sectors[b].block_weight += weight;
        }
        for (size_t b = 0u; b < n_sector; ++b) if (sectors[b].block_weight > 0.0)
            for (int32_t r = 0; r < sectors[b].n_roots; ++r)
                sectors[b].block_weights[r] = sectors[b].global_weights[r] / sectors[b].block_weight;
    }
    size_t n_root_total = 0u, n_ci_total = 0u, n_ci_tangent = 0u, n_ci_tangent_reduced = 0u;
    if (rc == AIM_OK) {
        failure_stage = "joint CI tangent layout";
        rc = aim_gas_ensemble_layout(sectors, (int32_t)n_sector,
            &n_root_total, &n_ci_total, &n_ci_tangent);
    }
    if (rc == AIM_OK) {
        failure_stage = "orthonormal CI tangent layout";
        rc = aim_gas_ensemble_ci_reduced_layout(sectors, (int32_t)n_sector,
            &n_ci_tangent_reduced);
    }
    if (rc == AIM_OK && (n_root_total > SIZE_MAX / sizeof(double) ||
        n_ci_total > SIZE_MAX / sizeof(double) || n_ci_tangent > SIZE_MAX / sizeof(double))) rc = AIM_ERR_RANGE;
    size_t n_pair = 0u;
    if (rc == AIM_OK) {
        failure_stage = "joint orbital and CI tangent dimension";
        for (int32_t p = 0; p < shared.n_mo; ++p) for (int32_t q = p + 1; q < shared.n_mo; ++q)
            if (shared.orb_space[p] != shared.orb_space[q]) ++n_pair;
        if (n_pair > (size_t)INT32_MAX || n_pair > SIZE_MAX - n_ci_tangent ||
            n_pair + n_ci_tangent > (size_t)INT32_MAX)
            rc = AIM_ERR_RANGE;
    }
    if (rc == AIM_OK) {
        failure_stage = "joint tangent state and point allocation";
        work.ctx = ctx;
        work.proto = seed_wfn;
        work.ensemble_spec = spec;
        work.requests = requests;
        work.resolved = resolved;
        work.request_sector = request_sector;
        work.request_root = request_root;
        work.shared = &shared;
        work.sectors = sectors;
        work.n_sector = (int32_t)n_sector;
        work.n_pair = n_pair;
        work.n_variable = (int32_t)(n_pair + n_ci_tangent);
        work.n_root_total = n_root_total;
        work.n_ci_total = n_ci_total;
        work.n_ci_tangent = n_ci_tangent;
        work.n_ci_tangent_reduced = n_ci_tangent_reduced;
        work.diagnostics_enabled = aim_gas_ensemble_trace_enabled();
        work.require_symmetry_restored = aim_gasscf_ensemble_spec_requires_symmetry_restored(spec);
        work.gradient_tolerance = grad_tol;
        work.residual_tolerance = root_tol;
        work.max_iterations = common->max_iterations > 0 ? common->max_iterations : 200;
        const size_t pair_alloc = n_pair ? n_pair : 1u;
        const size_t var_alloc = work.n_variable ? (size_t)work.n_variable : 1u;
        work.pair_p = (int32_t *)calloc(pair_alloc, sizeof(int32_t));
        work.pair_q = (int32_t *)calloc(pair_alloc, sizeof(int32_t));
        work.state_symmetry_group_index = (int32_t *)calloc(
            (size_t)shared.n_ops, sizeof(int32_t));
        work.hvp_ambient_scratch = (double *)calloc(var_alloc, sizeof(double));
        work.hvp_out_scratch = (double *)calloc(var_alloc, sizeof(double));
        if (!work.pair_p || !work.pair_q || !work.state_symmetry_group_index ||
            !work.hvp_ambient_scratch || !work.hvp_out_scratch) rc = AIM_ERR_NOMEM;
        if (rc == AIM_OK) {
            size_t k = 0u;
            for (int32_t p = 0; p < shared.n_mo; ++p) for (int32_t q = p + 1; q < shared.n_mo; ++q)
                if (shared.orb_space[p] != shared.orb_space[q]) { work.pair_p[k] = p; work.pair_q[k] = q; ++k; }
            rc = aim_gas_ensemble_point_create(&shared, n_root_total, n_ci_total, &work.point_a);
        }
        if (rc == AIM_OK) rc = aim_gas_ensemble_point_create(&shared, n_root_total, n_ci_total, &work.point_b);
        if (rc == AIM_OK) {
            work.current = &work.point_a;
            work.trial = &work.point_b;
            for (int32_t b = 0; b < work.n_sector; ++b)
                memcpy(work.current->ci_roots + sectors[b].ci_offset, sectors[b].vectors,
                       (size_t)sectors[b].n_det * (size_t)sectors[b].n_roots * sizeof(double));
            double objective = 0.0;
            failure_stage = "initial shared Hamiltonian evaluation";
            rc = aim_gas_ensemble_ci_symmetry_blocks_create(&work);
            if (rc == AIM_OK)
                rc = aim_gas_ensemble_point_evaluate(&work, work.current, &objective, NULL);
        }
        if (rc == AIM_OK && n_pair > 0u) {
            failure_stage = "orthonormal orbital tangent basis";
            int allow_dynamic_axial_subgroup = 0;
            if (shared.exact_axial && !work.require_symmetry_restored) {
                for (int32_t b = 0; b < work.n_sector && !allow_dynamic_axial_subgroup; ++b) {
                    const aim_gas_ensemble_ci_sector *sector = &work.sectors[b];
                    if (sector->block_weight > 0.0 && !sector->axial_projector)
                        allow_dynamic_axial_subgroup = 1;
                }
            }
            /* An unlabelled CI root can lower the axial state symmetry during
             * optimization. Keep the ambient interspace coordinates so the
             * point-dependent exact projector can then release the forbidden
             * directions without expanding a basis that was compressed at
             * the initial point. Named sectors and symmetry-restored
             * ensembles keep their certified parent-frame compression. */
            if (work.current->project_orbitals && !allow_dynamic_axial_subgroup) {
                aim_gas_ensemble_orbital_project_context project_context = {
                    &shared, work.current, work.pair_p, work.pair_q, n_pair
                };
                rc = aim_gasscf_projected_basis_create((int32_t)n_pair,
                    aim_gas_ensemble_orbital_project_apply, &project_context, 1e-10,
                    &work.orbital_basis);
            } else {
                work.orbital_basis = aim_gasscf_projected_basis_identity((int32_t)n_pair);
                if (!work.orbital_basis) rc = AIM_ERR_NOMEM;
            }
            if (rc == AIM_OK) work.n_pair_reduced =
                (size_t)aim_gasscf_projected_basis_rank(work.orbital_basis);
        }
        if (rc == AIM_OK) {
            const size_t reduced_total = work.n_pair_reduced + work.n_ci_tangent_reduced;
            if (reduced_total > (size_t)INT32_MAX) rc = AIM_ERR_RANGE;
            else work.n_variable_reduced = (int32_t)reduced_total;
        }
        if (rc == AIM_OK && work.diagnostics_enabled)
            fprintf(stderr, "gasscf-joint setup: orbital-group=%s state-group=%s ops=%d/%d rdm-defect=%.3e orbital-defect=%.3e orbital-pairs=%zu/%zu ci-coordinates=%zu/%zu coupled=%d/%d\n",
                shared.symmetry_group, work.state_symmetry_group,
                (int)work.n_state_symmetry_ops, (int)shared.n_ops,
                work.state_symmetry_defect, work.current->orbital_symmetry_defect,
                work.n_pair_reduced, work.n_pair,
                work.n_ci_tangent_reduced, work.n_ci_tangent,
                work.n_variable_reduced, work.n_variable);
        if (rc == AIM_OK && work.diagnostics_enabled) fflush(stderr);
    }
    aim_gasscf_joint_report joint_report;
    memset(&joint_report, 0, sizeof(joint_report));
    if (rc == AIM_OK) {
        /* An ensemble that holds part of an exactly degenerate multiplet is refused here, at the starting orbitals and before any
         * optimization, by the name that the final check of the accepted point gives (aim_gas_ensemble_final_root_check): a symmetry-
         * protected degeneracy does not depend on the orbitals, and the refusal does not depend on the rounding of a re-solve. */
        failure_stage = "tracked CI root and degenerate multiplet check";
        rc = aim_gas_ensemble_final_root_check(&work, 0);
    }
    if (rc == AIM_OK) {
        failure_stage = "coupled Newton optimization";
        aim_gasscf_joint_callbacks callbacks;
        callbacks.evaluate = aim_gas_ensemble_reduced_evaluate;
        callbacks.objective_scale = aim_gas_ensemble_objective_scale;
        callbacks.retract = aim_gas_ensemble_reduced_retract;
        callbacks.commit = aim_gas_ensemble_commit;
        callbacks.rollback = aim_gas_ensemble_rollback;
        callbacks.prepare_trust_preconditioner = aim_gas_ensemble_prepare_trust_preconditioner;
        callbacks.stationarity_residual = aim_gas_ensemble_stationarity_residual;
        callbacks.validate_stationary = aim_gas_ensemble_validate_stationary;
        callbacks.progress = aim_gas_ensemble_joint_progress;
        work.progress_t0_ns = aim_sym_now_ns();
        aim_gasscf_joint_options options;
        const int32_t ky_fan_min = aim_gas_ensemble_is_ky_fan_minimum(&work);
        options.mode = ky_fan_min
            ? AIM_GASSCF_JOINT_MINIMIZE : AIM_GASSCF_JOINT_STATIONARY_ROOT;
        options.max_iterations = work.max_iterations;
        options.max_backtracks = 16;
        /* A root solve takes the Lanczos step of the whole reduced space as its budget (the space cannot be larger, so the budget is also
         * where the process terminates), with the forcing term of the Newton iteration; a minimization keeps its PCG budget. */
        const int root_mode = options.mode == AIM_GASSCF_JOINT_STATIONARY_ROOT;
        options.krylov_iterations = root_mode
            ? (work.n_variable_reduced < 1 ? 1 : (work.n_variable_reduced < 1024 ? work.n_variable_reduced : 1024)) : 128;
        options.root_solver = root_mode ? AIM_GASSCF_JOINT_ROOT_LANCZOS : AIM_GASSCF_JOINT_ROOT_CGLS;
        options.root_forcing = root_mode;
        options.initial_radius = 0.2;
        options.maximum_radius = 2.0;
        options.minimum_radius = 1e-8;
        options.gradient_tolerance = grad_tol;
        options.curvature_tolerance = 1e-10;
        options.acceptance_ratio = 0.1;
        work.require_minimum_certificate = (options.mode == AIM_GASSCF_JOINT_MINIMIZE);
        work.soft_minimum_certificate = (work.require_minimum_certificate && n_state > 1u);
        /* a caller that accepts an unconverged result is given the stationary state with the refusal of the certificate, as before */
        rc = allow_unconverged ? AIM_OK : aim_gas_ensemble_minimum_certificate_preflight(&work);
        if (rc == AIM_OK) rc = aim_gasscf_joint_optimize(work.n_variable_reduced, aim_gas_ensemble_reduced_hvp,
            aim_gas_ensemble_reduced_project, &work, &callbacks, &options, &joint_report);
    }
    if (rc == AIM_OK) failure_stage = "accepted-point stationarity and symmetry certification";
    if (rc == AIM_OK) {
        double objective = 0.0;
        double *gradient = (double *)calloc(work.n_variable ? (size_t)work.n_variable : 1u, sizeof(double));
        if (!gradient) rc = AIM_ERR_NOMEM;
        if (rc == AIM_OK) rc = aim_gas_ensemble_point_evaluate(&work, work.current, &objective, gradient);
        if (rc == AIM_OK && work.n_variable > 0) rc = aim_gas_ensemble_project(&work, work.n_variable, gradient);
        if (rc == AIM_OK) {
            double grad_max = 0.0;
            for (size_t k = 0u; k < work.n_pair; ++k) grad_max = fmax(grad_max, fabs(gradient[k]));
            report.converged = 1;
            report.symmetry_restored = 0;
            report.iterations = joint_report.iterations;
            report.has_aggregate_energy = 1;
            report.aggregate_energy_hartree = work.current->objective;
            report.has_orbital_objective = 1;
            report.orbital_objective_hartree = work.current->objective;
            report.has_orbital_grad_max = 1;
            report.orbital_grad_max = grad_max;
            report.status = AIM_OK;
            report.detail[0] = '\0';
            int32_t restored = 0;
            rc = aim_gas_ensemble_symmetry_restoration_check(&work, &restored);
            if (rc == AIM_OK) report.symmetry_restored = restored;
        }
        free(gradient);
    }
    if (rc == AIM_ERR_CONVERGE && n_state == 1u &&
        (joint_report.accepted_steps > 0 || joint_report.stationary_candidate)) {
        const int32_t partial_rc = aim_gas_ensemble_partial_report(&work, &joint_report, &report);
        if (partial_rc == AIM_OK && allow_unconverged && unconverged_wfn_out) {
            partial = 1;
            rc = AIM_OK;
        } else if (partial_rc != AIM_OK) {
            rc = partial_rc;
        }
    }
    if (rc == AIM_ERR_CONVERGE && work.current) {
        report.iterations = joint_report.iterations;
        double *last_gradient = (double *)calloc(work.n_variable ? (size_t)work.n_variable : 1u,
            sizeof(double));
        if (last_gradient) {
            double last_objective = 0.0;
            int32_t diagnostic_rc = aim_gas_ensemble_point_evaluate(&work, work.current,
                &last_objective, last_gradient);
            if (diagnostic_rc == AIM_OK && work.n_variable > 0)
                diagnostic_rc = aim_gas_ensemble_project(&work, work.n_variable, last_gradient);
            if (diagnostic_rc == AIM_OK) {
                double orbital_max = 0.0;
                for (size_t k = 0u; k < work.n_pair; ++k)
                    orbital_max = fmax(orbital_max, fabs(last_gradient[k]));
                report.has_aggregate_energy = 1;
                report.aggregate_energy_hartree = last_objective;
                report.has_orbital_objective = 1;
                report.orbital_objective_hartree = last_objective;
                report.has_orbital_grad_max = 1;
                report.orbital_grad_max = orbital_max;
            }
            free(last_gradient);
        }
    }
    if (rc == AIM_OK) failure_stage = "state and aggregate RDM export";
    for (size_t i = 0u; i < n_state && rc == AIM_OK; ++i) {
        const int32_t b = request_sector[i], r = request_root[i];
        if (b < 0 || b >= work.n_sector || r < 0 || r >= sectors[b].n_roots) { rc = AIM_ERR_ARG; break; }
        aim_gas_ensemble_ci_sector *sector = &sectors[b];
        aim_gasscf_ensemble_state_output *out = &state_outputs[i];
        out->request_index = i;
        out->two_spin_S = resolved[i].two_spin_S;
        out->symmetry_group = shared.symmetry_group;
        out->symmetry_fingerprint = requests[i].irrep ? resolved[i].symmetry_fingerprint : NULL;
        out->irrep = requests[i].irrep;
        out->spin_sector = NULL;
        out->irrep_dimension = requests[i].irrep ? resolved[i].irrep_dimension : 0;
        out->irrep_component = requests[i].irrep ? resolved[i].irrep_component : -1;
        out->raw_weight = requests[i].raw_weight;
        out->normalized_weight = aim_gasscf_ensemble_spec_normalized_weight(spec, i);
        out->topology_identity = &sector->topo;
        out->n_ci_coefficients = (size_t)sector->n_det;
        out->ci_coefficients_real = work.current->ci_roots + sector->ci_offset +
            (size_t)r * (size_t)sector->n_det;
        out->has_resolved_sector_ordinal = 1;
        out->resolved_sector_ordinal = sector->ordinals[r];
        out->solved = 1;
        out->converged = partial ? 0 : 1;
        out->status = partial ? AIM_ERR_CONVERGE : AIM_OK;
        out->has_physical_energy = 1;
        out->physical_energy_hartree = work.current->e_inact_vnn +
            work.current->root_energy[sector->root_offset + (size_t)r];
        out->has_solver_root_value = 1;
        out->solver_root_value_hartree = work.current->root_energy[sector->root_offset + (size_t)r];
        out->has_s2_expectation = 1;
        out->s2_expectation = work.current->root_s2[sector->root_offset + (size_t)r];
        out->has_root_follow_overlap = sector->labels[r] == r;
        out->root_follow_overlap = out->has_root_follow_overlap ? sector->overlaps[r] : 0.0;
        out->detail = partial ? "last accepted joint CI/orbital Newton trial; unconverged" :
            "joint coupled CI/orbital Newton solve converged";
    }
    for (size_t i = 0u; i < n_state && rc == AIM_OK; ++i) {
        const int32_t b = request_sector[i], r = request_root[i];
        if (b < 0 || b >= work.n_sector || r < 0 || r >= sectors[b].n_roots) { rc = AIM_ERR_ARG; break; }
        aim_gas_ensemble_ci_sector *sector = &sectors[b];
        const aim_gasscf_ensemble_state_output *out = &state_outputs[i];
        const size_t na = (size_t)shared.n_active;
        const size_t n2 = na * na, n4 = n2 * n2;
        double *gamma1 = (double *)calloc(n2, sizeof(double));
        double *gamma_spin = (double *)calloc(n2, sizeof(double));
        double *gamma2 = (double *)calloc(n4, sizeof(double));
        if (!gamma1 || !gamma_spin || !gamma2) {
            free(gamma1); free(gamma_spin); free(gamma2); rc = AIM_ERR_NOMEM; break;
        }
        aim_gas_ci_build_rdms(&sector->topo, sector->det_a, sector->det_b,
            out->ci_coefficients_real, NULL, gamma1, gamma_spin, gamma2);
        if (partial) rc = aim_gasscf_export_wfn_partial(seed_wfn, spec, state_outputs, &report, i,
            work.current->C_mo, gamma1, gamma_spin, gamma2, &state_wfns[i]);
        else rc = aim_gasscf_export_wfn(seed_wfn, spec, state_outputs, &report, i,
            work.current->C_mo, gamma1, gamma_spin, gamma2, &state_wfns[i]);
        if (rc == AIM_OK && n_state == 1u) rc = aim_gas_ensemble_attach_private_state(
            &work, sector, r, gamma1, gamma_spin, gamma2, state_wfns[i]);
        free(gamma1); free(gamma_spin); free(gamma2);
    }
    if (rc == AIM_OK && !partial) rc = aim_gasscf_export_wfn(seed_wfn, spec, state_outputs, &report,
        SIZE_MAX, work.current->C_mo, work.current->gamma1, NULL, work.current->gamma2, &aggregate_wfn);
    if (rc == AIM_OK && !partial) {
        rc = aim_gasscf_export_check_average(spec, state_wfns, aggregate_wfn);
    }
    if (rc == AIM_OK && !partial && electric) {
        const int32_t cp_rc = aim_gas_ensemble_electric(&work, state_wfns, electric_states, electric);
        electric->status = cp_rc;
        if (cp_rc != AIM_OK) {
            snprintf(report.detail, sizeof(report.detail),
                     "GASSCF converged but the static electric response was unavailable (status %d)", (int)cp_rc);
            aim_error_detail_set("%s", report.detail);
        }
    }
    int32_t post_rc = AIM_OK;
    if (rc == AIM_OK && !partial && post && post->run) {
        post_rc = post->run(post->user, &work, state_wfns, aggregate_wfn);
        if (post_rc != AIM_OK) {
            snprintf(report.detail, sizeof(report.detail),
                     "GASSCF converged but the post-solve response was unavailable (status %d)", (int)post_rc);
            aim_error_detail_set("%s", report.detail);
        }
    }
    if (rc == AIM_OK && !partial && (!electric || electric->status == AIM_OK) && post_rc == AIM_OK) {
        result = aim_gasscf_ensemble_result_create_owned(spec, state_outputs, state_wfns,
            aggregate_wfn, &report);
        if (!result) rc = AIM_ERR_PRECISION;
        else {
            memset(state_wfns, 0, n_state * sizeof(*state_wfns));
            aggregate_wfn = NULL;
        }
    }
    if (rc == AIM_OK && partial && state_wfns && state_wfns[0]) {
        *unconverged_wfn_out = state_wfns[0];
        state_wfns[0] = NULL;
    }
    if (aggregate_wfn) aim_wfn_destroy(aggregate_wfn);
    for (size_t i = 0u; i < n_state; ++i) aim_wfn_destroy(state_wfns ? state_wfns[i] : NULL);
    free(work.pair_p); free(work.pair_q); free(work.state_symmetry_group_index);
    free(work.hvp_ambient_scratch); free(work.hvp_out_scratch);
    aim_gas_ensemble_ci_symmetry_blocks_free(&work);
    aim_gasscf_projected_basis_destroy(work.orbital_basis);
    aim_gas_ensemble_point_free(&work.point_a);
    aim_gas_ensemble_point_free(&work.point_b);
    if (sectors) for (size_t b = 0u; b < n_sector; ++b) aim_gas_ensemble_ci_sector_free(&sectors[b]);
    free(sectors);
    aim_gas_ensemble_shared_free(&shared);
    free(requests); free(resolved); free(keys); free(request_sector); free(request_root);
    free(state_outputs); free(state_wfns);
    if (rc != AIM_OK) {
        char detail[200];
        const char *cause = aim_last_error_detail();
        if (rc == AIM_ERR_PRECISION && strcmp(work.diagnostic_stage, AIM_GAS_ENSEMBLE_CUT_MULTIPLET) == 0)
            snprintf(detail, sizeof(detail),
                "%s: the ensemble holds part of a degenerate multiplet of its sector (the next root lies %.1e above its last root, "
                "within %.0e): request the whole multiplet", AIM_GAS_ENSEMBLE_CUT_MULTIPLET, work.diagnostic_value, work.diagnostic_scale);
        else if (work.diagnostic_stage[0] && work.diagnostic_status != AIM_OK)
            snprintf(detail, sizeof(detail),
                "joint GASSCF failed at %.68s (status %d; defect/scale %.2e/%.2e; inner %d/%d; g %.2e)",
                work.diagnostic_stage, (int)work.diagnostic_status,
                work.diagnostic_value, work.diagnostic_scale,
                joint_report.last_inner_status, joint_report.last_inner_iterations,
                joint_report.projected_gradient_norm);
        else if (strcmp(failure_stage, "coupled Newton optimization") == 0 && rc == AIM_ERR_CONVERGE)
            snprintf(detail, sizeof(detail),
                "joint GASSCF did not converge: Newton it/accept/reject %d/%d/%d; g %.1e; radius %.1e; inner %d/%d; cand %d; pred/actual %.1e/%.1e; ret %d",
                joint_report.iterations, joint_report.accepted_steps, joint_report.rejected_trials,
                joint_report.projected_gradient_norm, joint_report.trust_radius,
                joint_report.last_inner_status, joint_report.last_inner_iterations,
                joint_report.last_inner_candidate, joint_report.last_predicted_reduction,
                joint_report.last_actual_reduction, joint_report.last_retract_status);
        else if (strcmp(failure_stage, "coupled Newton optimization") == 0 && work.diagnostic_stage[0])
            snprintf(detail, sizeof(detail),
                "joint GASSCF Newton failed at %.82s (status %d; inner %d/%d; candidate %d; g %.2e)",
                work.diagnostic_stage, (int)work.diagnostic_status,
                joint_report.last_inner_status, joint_report.last_inner_iterations,
                joint_report.last_inner_candidate, joint_report.projected_gradient_norm);
        else if (strcmp(failure_stage, "coupled Newton optimization") == 0 &&
                 joint_report.last_inner_failure_stage)
            snprintf(detail, sizeof(detail),
                "joint GASSCF trust kernel failed at %.80s (status %d; inner %d/%d; residual %.2e; g %.2e)",
                joint_report.last_inner_failure_stage, joint_report.last_inner_status,
                joint_report.last_inner_status, joint_report.last_inner_iterations,
                joint_report.last_inner_residual_norm, joint_report.projected_gradient_norm);
        else if (failure_context[0])
            snprintf(detail, sizeof(detail), "joint GASSCF %s failed: %.120s",
                failure_stage, failure_context);
        else if (strcmp(failure_stage, "coupled Newton optimization") == 0)
            snprintf(detail, sizeof(detail),
                "joint GASSCF Newton failed (status %d; inner %d/%d; candidate %d; projected gradient %.2e)",
                (int)rc, joint_report.last_inner_status, joint_report.last_inner_iterations,
                joint_report.last_inner_candidate, joint_report.projected_gradient_norm);
        else if (rc == AIM_ERR_CONVERGE)
            snprintf(detail, sizeof(detail),
                "joint GASSCF did not converge: %s was inconclusive (status %d)", failure_stage, (int)rc);
        else if (cause && cause[0])
            snprintf(detail, sizeof(detail), "joint GASSCF %s failed: %.120s",
                failure_stage, cause);
        else
            snprintf(detail, sizeof(detail),
                "joint GASSCF %s failed (status %d)", failure_stage, (int)rc);
        aim_gas_ensemble_report_failure(&report, rc, detail);
        if (report_out) *report_out = report;
        aim_gasscf_ensemble_result_destroy(result);
        if (single_thread_linalg) aim_linalg_parallel_worker_leave(saved_linalg_threads);
        return NULL;
    }
    if (single_thread_linalg) aim_linalg_parallel_worker_leave(saved_linalg_threads);
    if (report_out) *report_out = report;
    if (partial) return NULL;
    return result;
}

static aim_gasscf_ensemble_result *aim_gas_run_ensemble_internal(
    aim_ctx *ctx,
    const aim_wfn *seed_wfn,
    const aim_gasscf_ensemble_spec *spec,
    int allow_unconverged,
    aim_wfn **unconverged_wfn_out,
    aim_gasscf_electric_state *electric_states,
    aim_gasscf_electric_report *electric,
    aim_gasscf_ensemble_report *report_out)
{
    return aim_gas_run_ensemble_post(ctx, seed_wfn, spec, allow_unconverged, unconverged_wfn_out,
                                     electric_states, electric, NULL, report_out);
}

aim_gasscf_ensemble_result *aim_wfn_run_gasscf_ensemble(
    aim_ctx *ctx, const aim_wfn *seed_wfn, const aim_gasscf_ensemble_spec *spec,
    aim_gasscf_ensemble_report *report_out)
{
    aim_error_detail_clear();
    if (!ctx || !seed_wfn || !spec)
        return aim_gas_run_ensemble_internal(ctx, seed_wfn, spec, 0, NULL, NULL, NULL, report_out);
    aim_wfn *owned_seed = NULL;
    const aim_wfn *basis_seed = NULL;
    int32_t rc = aim_rsp_recontract_wfx_basis_ext(seed_wfn, 1, &owned_seed, &basis_seed);
    if (rc != AIM_OK || !basis_seed) {
        if (rc == AIM_OK) rc = AIM_ERR_PRECISION;
        aim_gasscf_ensemble_report report;
        memset(&report, 0, sizeof(report));
        report.n_states = aim_gasscf_ensemble_spec_state_count(spec);
        report.status = rc;
        const char *cause = aim_last_error_detail();
        if (cause && cause[0])
            snprintf(report.detail, sizeof(report.detail),
                "GASSCF exact basis reconstruction failed: %.145s", cause);
        else
            snprintf(report.detail, sizeof(report.detail),
                "GASSCF exact basis reconstruction failed (status %d)", (int)rc);
        if (report_out) *report_out = report;
        aim_error_detail_set("%s", report.detail);
        aim_wfn_destroy(owned_seed);
        return NULL;
    }
    aim_gasscf_ensemble_result *result = aim_gas_run_ensemble_internal(
        ctx, basis_seed, spec, 0, NULL, NULL, NULL, report_out);
    aim_wfn_destroy(owned_seed);
    return result;
}

aim_gasscf_ensemble_result *aim_wfn_run_gasscf_ensemble_electric(
    aim_ctx *ctx, const aim_wfn *seed_wfn, const aim_gasscf_ensemble_spec *spec,
    size_t state_capacity, aim_gasscf_electric_state *states_out,
    aim_gasscf_electric_report *electric_out, aim_gasscf_ensemble_report *report_out)
{
    aim_error_detail_clear();
    size_t count = aim_gasscf_ensemble_spec_state_count(spec);
    if (!electric_out || !states_out || state_capacity < count) {
        int32_t status = state_capacity < count ? AIM_ERR_RANGE : AIM_ERR_ARG;
        if (report_out) *report_out = (aim_gasscf_ensemble_report){.status = status, .n_states = count};
        if (electric_out) *electric_out = (aim_gasscf_electric_report){.status = status, .n_states = count};
        aim_error_detail_set("The electric response requires output storage for all requested states");
        return NULL;
    }
    *electric_out = (aim_gasscf_electric_report){.status = AIM_ERR_ARG, .n_states = count};
    if (!ctx || !seed_wfn || !spec) {
        aim_gasscf_ensemble_report solve = {0};
        aim_gasscf_ensemble_result *result = aim_gas_run_ensemble_internal(ctx, seed_wfn, spec, 0, NULL,
            states_out, electric_out, &solve);
        if (!result && solve.status != AIM_OK) electric_out->status = solve.status;
        if (report_out) *report_out = solve;
        return result;
    }
    aim_wfn *owned_seed = NULL;
    const aim_wfn *basis_seed = NULL;
    int32_t basis_rc = aim_rsp_recontract_wfx_basis_ext(seed_wfn, 1, &owned_seed, &basis_seed);
    if (basis_rc != AIM_OK || !basis_seed) {
        if (basis_rc == AIM_OK) basis_rc = AIM_ERR_PRECISION;
        *electric_out = (aim_gasscf_electric_report){.status = basis_rc, .n_states = count};
        aim_gasscf_ensemble_report solve;
        memset(&solve, 0, sizeof(solve));
        solve.status = basis_rc;
        solve.n_states = count;
        const char *cause = aim_last_error_detail();
        if (cause && cause[0]) snprintf(solve.detail, sizeof(solve.detail),
            "GASSCF exact basis reconstruction failed: %.145s", cause);
        else snprintf(solve.detail, sizeof(solve.detail),
            "GASSCF exact basis reconstruction failed (status %d)", (int)basis_rc);
        if (report_out) *report_out = solve;
        aim_error_detail_set("%s", solve.detail);
        aim_wfn_destroy(owned_seed);
        return NULL;
    }
    aim_gasscf_ensemble_report solve = {0};
    aim_gasscf_ensemble_result *result = aim_gas_run_ensemble_internal(ctx, basis_seed, spec, 0, NULL,
        states_out, electric_out, &solve);
    if (!result && solve.status != AIM_OK) electric_out->status = solve.status;
    if (report_out) *report_out = solve;
    aim_wfn_destroy(owned_seed);
    return result;
}

#ifdef AIM_GASSCF_MAGNETIC_GLUE
#include "aim_gasscf_magnetic_glue.inc"
#endif
