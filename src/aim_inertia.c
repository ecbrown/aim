/*
 * aim_inertia.c — Rank and Signature of a Small Symmetric Matrix, With an Undetermined Outcome
 *
 * Sylvester: a congruence D A D with a positive diagonal D preserves the inertia. A is equilibrated that way (by
 * powers of two, so the scaling is exact) before its eigenvalues are judged, which makes the decision much less
 * sensitive to the units of the individual coordinates (t in atomic units or x0 = c t in bohr); independence needs
 * error bounds. An eigenvalue that cannot be told
 * from zero is counted as undetermined, never silently dropped from the rank.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_internal.h"

#define AIM_INERTIA_TOL   1e-10
/* a row this small beside the largest entry cannot be told from the rounding of that entry's evaluation */
#define AIM_INERTIA_FLOOR (64.0 * DBL_EPSILON)

/* Half the binary exponent of r > 0, toward zero: 2^(-2 * this) r lies in [1/4, 2) */
static int aim_half_exp(double r)
{
    int e = 0;
    (void)frexp(r, &e);
    return e / 2;
}

/* Symmetric average without losing low subnormals; for ordinary magnitudes retain the original expression. */
static double aim_symmetric_average(double a, double b)
{
    if (a == b) return a;
    double big = fmax(fabs(a), fabs(b));
    if (big < 2.0 * DBL_MIN && big > 0.0) {
        int e = 0;
        (void)frexp(big, &e);
        return ldexp(0.5 * ldexp(a, -e) + 0.5 * ldexp(b, -e), e);
    }
    return 0.5 * a + 0.5 * b;
}

/* Bound rounding in the symmetric average, including its final subnormal rounding. */
static double aim_average_round_bound(double a, double b)
{
    if (a == b) return 0.0;
    double big = fmax(fabs(a), fabs(b));
    if (!(big > 0.0)) return 0.0;
    double bound = DBL_EPSILON * big;
    if (bound == 0.0) bound = nextafter(0.0, 1.0);
    return bound;
}

/* Integer exponents k with max_j |S_ij| 2^(k_i + k_j) near 1; rows marked fixed keep their k */
static void aim_equilibrate(int n, const double S[16], const int fixed[4], int k[4])
{
    for (int it = 0; it < 64; ++it) {
        int step[4] = {0, 0, 0, 0}, moved = 0;
        for (int i = 0; i < n; ++i) {
            if (fixed[i]) continue;
            double r = 0.0;
            for (int j = 0; j < n; ++j) r = fmax(r, ldexp(fabs(S[n * i + j]), k[i] + k[j]));
            if (!(r > 0.0)) continue;
            step[i] = -aim_half_exp(r);
        }
        for (int i = 0; i < n; ++i) {
            k[i] += step[i];
            moved |= step[i] != 0;
        }
        if (!moved) break;
    }
}

int32_t aim_symmetric_inertia(
    int32_t n, const double *a_rowmajor, const double *err_rowmajor, double tol, int32_t *inertia_out4)
{
    if (n < 1 || n > 4 || !a_rowmajor || !inertia_out4 || !isfinite(tol)) return AIM_ERR_ARG;
    for (int i = 0; i < n * n; ++i) {
        if (!isfinite(a_rowmajor[i]) || (err_rowmajor && !(err_rowmajor[i] >= 0.0 && isfinite(err_rowmajor[i])))) {
            return AIM_ERR_ARG;
        }
    }
    /* drop the rows that are exactly zero with no error: each is an exact zero eigenvalue */
    int idx[4], m = 0;
    double big = 0.0;
    for (int i = 0; i < n; ++i) {
        double r = 0.0;
        for (int j = 0; j < n; ++j) {
            r = fmax(r, fmax(fabs(a_rowmajor[n * i + j]), fabs(a_rowmajor[n * j + i])));
            if (err_rowmajor) r = fmax(r, fmax(err_rowmajor[n * i + j], err_rowmajor[n * j + i]));
        }
        if (r > 0.0) idx[m++] = i;
        big = fmax(big, r);
    }
    int32_t n_pos = 0, n_neg = 0, n_und = 0;
    if (m > 0) {
        double A[16] = {0.0}, S[16] = {0.0}, scale[16] = {0.0}, B[16] = {0.0}, e[4] = {0.0};
        int fixed[4] = {0, 0, 0, 0}, k[4] = {0, 0, 0, 0};
        for (int i = 0; i < m; ++i) {
            double row = 0.0;
            for (int j = 0; j < m; ++j) {
                int p = n * idx[i] + idx[j], q = n * idx[j] + idx[i];
                A[m * i + j] = aim_symmetric_average(a_rowmajor[p], a_rowmajor[q]);
                /* with error bounds, the bounds (and at least the rounding of each entry) set the scale */
                if (err_rowmajor) {
                    double entry_error = fmax(err_rowmajor[p], err_rowmajor[q]);
                    double average_error = aim_average_round_bound(a_rowmajor[p], a_rowmajor[q]);
                    entry_error = (average_error > DBL_MAX - entry_error) ? DBL_MAX : entry_error + average_error;
                    S[m * i + j] = fmax(entry_error, DBL_EPSILON * fabs(A[m * i + j]));
                    /* If the uncertainty underflows to zero, use the entry only to choose a safe coordinate scale. */
                    scale[m * i + j] = (S[m * i + j] > 0.0) ? S[m * i + j] : fabs(A[m * i + j]);
                } else {
                    S[m * i + j] = fabs(A[m * i + j]);
                    scale[m * i + j] = S[m * i + j];
                }
                row = fmax(row, fabs(A[m * i + j]));
            }
            if (!err_rowmajor && row <= AIM_INERTIA_FLOOR * big) {
                fixed[i] = 1;
                k[i] = -aim_half_exp(big);
            }
        }
        aim_equilibrate(m, scale, fixed, k);
        double b_max = 0.0, f_norm = 0.0;
        for (int i = 0; i < m; ++i) {
            double f = 0.0;
            for (int j = 0; j < m; ++j) {
                B[m * i + j] = ldexp(A[m * i + j], k[i] + k[j]);
                f += ldexp(S[m * i + j], k[i] + k[j]);
                b_max = fmax(b_max, fabs(B[m * i + j]));
            }
            f_norm = fmax(f_norm, f);
        }
        /* Keep Jacobi eigenvalues and the error norm in the same O(1) scale, even for subnormal inputs. */
        double matrix_scale = fmax(b_max, f_norm);
        if (matrix_scale > 0.0 && isfinite(matrix_scale)) {
            int e_scale = 0;
            (void)frexp(matrix_scale, &e_scale);
            for (int i = 0; i < m * m; ++i) B[i] = ldexp(B[i], -e_scale);
            b_max = ldexp(b_max, -e_scale);
            f_norm = ldexp(f_norm, -e_scale);
        }
        if (!isfinite(b_max) || !isfinite(f_norm)) {
            n_und = m;
        } else {
            aim_jacobi_sym(m, B, e, NULL);
            double e_max = 0.0;
            for (int i = 0; i < m; ++i) e_max = fmax(e_max, fabs(e[i]));
            /* Weyl: no eigenvalue moves by more than the norm of the error; else a tolerance on the equilibrated one */
            double cut = err_rowmajor ? f_norm + 8.0 * m * DBL_EPSILON * b_max
                                      : ((tol > 0.0) ? tol : AIM_INERTIA_TOL) * e_max;
            for (int i = 0; i < m; ++i) {
                if (e[i] > cut) ++n_pos;
                else if (e[i] < -cut) ++n_neg;
                else ++n_und;
            }
        }
    }
    inertia_out4[0] = n_pos;
    inertia_out4[1] = n_neg;
    inertia_out4[2] = n - m;
    inertia_out4[3] = n_und;
    return n_und ? AIM_ERR_CONVERGE : AIM_OK;
}

int32_t aim_spacetime_sylvester_4d(
    const double *hess4x4_rowmajor, double eig_tol, int32_t *rank_sig_out)
{
    if (!hess4x4_rowmajor || !rank_sig_out) return AIM_ERR_ARG;
    int32_t in[4];
    int32_t rc = aim_symmetric_inertia(4, hess4x4_rowmajor, NULL, eig_tol, in);
    if (rc != AIM_OK && rc != AIM_ERR_CONVERGE) return rc;
    rank_sig_out[0] = in[0] + in[1];
    rank_sig_out[1] = in[0] - in[1];
    return rc;
}
