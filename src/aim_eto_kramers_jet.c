/*
 * aim_eto_kramers_jet.c — degenerate Kramers spectral-projector response
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_eto_kramers_jet.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static void aim_eto_kramers_decode(int32_t index, int32_t *r_order, int32_t *b_order)
{
    static const int32_t r_values[AIM_ETO_KRAMERS_JET_COUNT] = {0, 1, 0, 2, 1, 2};
    static const int32_t b_values[AIM_ETO_KRAMERS_JET_COUNT] = {0, 0, 1, 0, 1, 1};
    *r_order = r_values[index];
    *b_order = b_values[index];
}

int32_t aim_eto_kramers_jet_index(int32_t r_order, int32_t b_order)
{
    if (r_order == 0 && b_order == 0) return 0;
    if (r_order == 1 && b_order == 0) return 1;
    if (r_order == 0 && b_order == 1) return 2;
    if (r_order == 2 && b_order == 0) return 3;
    if (r_order == 1 && b_order == 1) return 4;
    if (r_order == 2 && b_order == 1) return 5;
    return -1;
}

static void aim_eto_kramers_matmul(
    int32_t n, const double *a_re, const double *a_im,
    const double *b_re, const double *b_im,
    double *out_re, double *out_im)
{
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            double sr = 0.0, si = 0.0;
            for (int32_t k = 0; k < n; ++k) {
                const size_t ik = (size_t)i * (size_t)n + (size_t)k;
                const size_t kj = (size_t)k * (size_t)n + (size_t)j;
                sr += a_re[ik] * b_re[kj] - a_im[ik] * b_im[kj];
                si += a_re[ik] * b_im[kj] + a_im[ik] * b_re[kj];
            }
            const size_t ij = (size_t)i * (size_t)n + (size_t)j;
            out_re[ij] = sr;
            out_im[ij] = si;
        }
    }
}

static void aim_eto_kramers_adjoint(
    int32_t n, const double *a_re, const double *a_im,
    double *out_re, double *out_im)
{
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            const size_t ij = (size_t)i * (size_t)n + (size_t)j;
            const size_t ji = (size_t)j * (size_t)n + (size_t)i;
            out_re[ij] = a_re[ji];
            out_im[ij] = -a_im[ji];
        }
    }
}

static int32_t aim_eto_kramers_symmetrize(
    int32_t n, const double *in_re, const double *in_im,
    double *out_re, double *out_im)
{
    double scale = 1.0;
    for (size_t k = 0; k < (size_t)n * (size_t)n; ++k) {
        if (!isfinite(in_re[k]) || !isfinite(in_im[k])) return AIM_ERR_PRECISION;
        const double ar = fabs(in_re[k]);
        const double ai = fabs(in_im[k]);
        if (ar > scale) scale = ar;
        if (ai > scale) scale = ai;
    }
    const double tol = 512.0 * DBL_EPSILON * (double)n * scale;
    for (int32_t i = 0; i < n; ++i) {
        const size_t ii = (size_t)i * (size_t)n + (size_t)i;
        if (fabs(in_im[ii]) > tol) return AIM_ERR_PRECISION;
        out_re[ii] = in_re[ii];
        out_im[ii] = 0.0;
        for (int32_t j = i + 1; j < n; ++j) {
            const size_t ij = (size_t)i * (size_t)n + (size_t)j;
            const size_t ji = (size_t)j * (size_t)n + (size_t)i;
            const double dr = in_re[ij] - in_re[ji];
            const double di = in_im[ij] + in_im[ji];
            if (fabs(dr) > tol || fabs(di) > tol) return AIM_ERR_PRECISION;
            const double sr = 0.5 * (in_re[ij] + in_re[ji]);
            const double si = 0.5 * (in_im[ij] - in_im[ji]);
            out_re[ij] = out_re[ji] = sr;
            out_im[ij] = si;
            out_im[ji] = -si;
        }
    }
    return AIM_OK;
}

static int32_t aim_eto_kramers_jet_residual(
    int32_t n, const double *h_re, const double *h_im,
    const double *p_re, const double *p_im, double tolerance)
{
    const size_t n2 = (size_t)n * (size_t)n;
    double *work = (double *)calloc(8u * n2, sizeof(double));
    if (!work) return AIM_ERR_NOMEM;
    double *a_re = work;
    double *a_im = a_re + n2;
    double *b_re = a_im + n2;
    double *b_im = b_re + n2;
    double *c_re = b_im + n2;
    double *c_im = c_re + n2;
    double *d_re = c_im + n2;
    double *d_im = d_re + n2;
    int32_t rc = AIM_OK;
    double scale = 1.0;
    for (size_t k = 0; k < (size_t)AIM_ETO_KRAMERS_JET_COUNT * n2; ++k) {
        if (!isfinite(h_re[k]) || !isfinite(h_im[k]) || !isfinite(p_re[k]) || !isfinite(p_im[k])) {
            free(work);
            return AIM_ERR_PRECISION;
        }
        if (fabs(h_re[k]) > scale) scale = fabs(h_re[k]);
        if (fabs(h_im[k]) > scale) scale = fabs(h_im[k]);
        if (fabs(p_re[k]) > scale) scale = fabs(p_re[k]);
        if (fabs(p_im[k]) > scale) scale = fabs(p_im[k]);
    }
    aim_eto_kramers_matmul(n, p_re, p_im, p_re, p_im, a_re, a_im);
    for (size_t k = 0; k < n2; ++k) {
        const double value = hypot(a_re[k] - p_re[k], a_im[k] - p_im[k]);
        if (value > tolerance * scale) rc = AIM_ERR_PRECISION;
    }
    for (int32_t slot = 1; slot < AIM_ETO_KRAMERS_JET_COUNT && rc == AIM_OK; ++slot) {
        int32_t ar = 0, ab = 0;
        aim_eto_kramers_decode(slot, &ar, &ab);
        memset(a_re, 0, n2 * sizeof(double));
        memset(a_im, 0, n2 * sizeof(double));
        memset(c_re, 0, n2 * sizeof(double));
        memset(c_im, 0, n2 * sizeof(double));
        for (int32_t beta = 1; beta < AIM_ETO_KRAMERS_JET_COUNT; ++beta) {
            int32_t br = 0, bb = 0;
            aim_eto_kramers_decode(beta, &br, &bb);
            if (br > ar || bb > ab) continue;
            const int32_t prev = aim_eto_kramers_jet_index(ar - br, ab - bb);
            if (prev < 0) { rc = AIM_ERR_PRECISION; break; }
            aim_eto_kramers_matmul(n, h_re + (size_t)beta * n2, h_im + (size_t)beta * n2,
                                   p_re + (size_t)prev * n2, p_im + (size_t)prev * n2,
                                   b_re, b_im);
            aim_eto_kramers_matmul(n, p_re + (size_t)prev * n2, p_im + (size_t)prev * n2,
                                   h_re + (size_t)beta * n2, h_im + (size_t)beta * n2,
                                   d_re, d_im);
            for (size_t k = 0; k < n2; ++k) {
                a_re[k] += b_re[k] - d_re[k];
                a_im[k] += b_im[k] - d_im[k];
            }
            if (beta != slot) {
                aim_eto_kramers_matmul(n, p_re + (size_t)beta * n2, p_im + (size_t)beta * n2,
                                       p_re + (size_t)prev * n2, p_im + (size_t)prev * n2,
                                       b_re, b_im);
                for (size_t k = 0; k < n2; ++k) {
                    c_re[k] += b_re[k];
                    c_im[k] += b_im[k];
                }
            }
        }
        if (rc != AIM_OK) break;
        aim_eto_kramers_matmul(n, h_re, h_im, p_re + (size_t)slot * n2,
                               p_im + (size_t)slot * n2, b_re, b_im);
        aim_eto_kramers_matmul(n, p_re + (size_t)slot * n2, p_im + (size_t)slot * n2,
                               h_re, h_im, d_re, d_im);
        for (size_t k = 0; k < n2; ++k) {
            const double comm = hypot(b_re[k] - d_re[k] + a_re[k], b_im[k] - d_im[k] + a_im[k]);
            if (comm > tolerance * scale) rc = AIM_ERR_PRECISION;
        }
        aim_eto_kramers_matmul(n, p_re, p_im, p_re + (size_t)slot * n2,
                               p_im + (size_t)slot * n2, b_re, b_im);
        aim_eto_kramers_matmul(n, p_re + (size_t)slot * n2, p_im + (size_t)slot * n2,
                               p_re, p_im, d_re, d_im);
        for (size_t k = 0; k < n2; ++k) {
            const double idempotency = hypot(b_re[k] + d_re[k] + c_re[k] -
                                             p_re[(size_t)slot * n2 + k],
                                             b_im[k] + d_im[k] + c_im[k] -
                                             p_im[(size_t)slot * n2 + k]);
            if (idempotency > tolerance * scale) rc = AIM_ERR_PRECISION;
        }
    }
    free(work);
    return rc;
}

int32_t aim_eto_kramers_projector_jet(
    int32_t n, const double *hamiltonian_taylor_re, const double *hamiltonian_taylor_im,
    double degeneracy_tol, double gap_tol,
    double *projector_taylor_re, double *projector_taylor_im)
{
    if (n < 2 || n > AIM_ETO_KRAMERS_MAX_DIM || !hamiltonian_taylor_re || !hamiltonian_taylor_im ||
        !projector_taylor_re || !projector_taylor_im || projector_taylor_re == projector_taylor_im ||
        !isfinite(degeneracy_tol) || degeneracy_tol < 0.0 || !isfinite(gap_tol) || gap_tol < 0.0)
        return (n > AIM_ETO_KRAMERS_MAX_DIM) ? AIM_ERR_RANGE : AIM_ERR_ARG;

    const size_t n_size = (size_t)n;
    if (n_size > SIZE_MAX / n_size) return AIM_ERR_RANGE;
    const size_t n2 = n_size * n_size;
    if (n2 > SIZE_MAX / AIM_ETO_KRAMERS_JET_COUNT ||
        AIM_ETO_KRAMERS_JET_COUNT * n2 > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    const size_t jet_len = (size_t)AIM_ETO_KRAMERS_JET_COUNT * n2;

    double *h_re = (double *)calloc(jet_len, sizeof(double));
    double *h_im = (double *)calloc(jet_len, sizeof(double));
    double *p_re = (double *)calloc(jet_len, sizeof(double));
    double *p_im = (double *)calloc(jet_len, sizeof(double));
    double *u_re = (double *)calloc(n2, sizeof(double));
    double *u_im = (double *)calloc(n2, sizeof(double));
    double *evals = (double *)calloc(n_size, sizeof(double));
    double *work_re = (double *)calloc(4u * n2, sizeof(double));
    double *work_im = (double *)calloc(4u * n2, sizeof(double));
    if (!h_re || !h_im || !p_re || !p_im || !u_re || !u_im || !evals || !work_re || !work_im) {
        free(h_re); free(h_im); free(p_re); free(p_im); free(u_re); free(u_im); free(evals); free(work_re); free(work_im);
        return AIM_ERR_NOMEM;
    }
    double *tmp_re = work_re;
    double *tmp_im = work_im;
    double *tmp2_re = work_re + n2;
    double *tmp2_im = work_im + n2;
    double *adj_re = work_re + 2u * n2;
    double *adj_im = work_im + 2u * n2;
    double *scratch_re = work_re + 3u * n2;
    double *scratch_im = work_im + 3u * n2;

    int32_t rc = AIM_OK;
    for (int32_t slot = 0; slot < AIM_ETO_KRAMERS_JET_COUNT && rc == AIM_OK; ++slot) {
        rc = aim_eto_kramers_symmetrize(n,
            hamiltonian_taylor_re + (size_t)slot * n2,
            hamiltonian_taylor_im + (size_t)slot * n2,
            h_re + (size_t)slot * n2,
            h_im + (size_t)slot * n2);
    }
    if (rc == AIM_OK) {
        rc = aim_hermitian_eig(n, h_re, h_im, evals, u_re, u_im);
    }
    if (rc == AIM_OK) {
        for (int32_t k = 0; k < n; ++k) {
            if (!isfinite(evals[k])) rc = AIM_ERR_PRECISION;
        }
        const double e_scale = 1.0 + fmax(fabs(evals[0]), fabs(evals[1]));
        if (rc == AIM_OK && fabs(evals[1] - evals[0]) > degeneracy_tol * e_scale) rc = AIM_ERR_PRECISION;
        if (rc == AIM_OK && n > 2 &&
            evals[2] - evals[1] <= gap_tol * (1.0 + fmax(fabs(evals[1]), fabs(evals[2]))))
            rc = AIM_ERR_PRECISION;
    }
    if (rc == AIM_OK) {
        for (int32_t slot = 0; slot < AIM_ETO_KRAMERS_JET_COUNT; ++slot) {
            aim_eto_kramers_matmul(n, h_re + (size_t)slot * n2, h_im + (size_t)slot * n2,
                                   u_re, u_im, tmp_re, tmp_im);
            aim_eto_kramers_adjoint(n, u_re, u_im, adj_re, adj_im);
            aim_eto_kramers_matmul(n, adj_re, adj_im, tmp_re, tmp_im,
                                   tmp2_re, tmp2_im);
            memcpy(h_re + (size_t)slot * n2, tmp2_re, n2 * sizeof(double));
            memcpy(h_im + (size_t)slot * n2, tmp2_im, n2 * sizeof(double));
        }
        p_re[0] = 1.0;
        p_re[n2 + (size_t)n + 1u] = 1.0;

        for (int32_t slot = 1; slot < AIM_ETO_KRAMERS_JET_COUNT && rc == AIM_OK; ++slot) {
            int32_t ar = 0, ab = 0;
            aim_eto_kramers_decode(slot, &ar, &ab);
            double *known_re = tmp_re, *known_im = tmp_im;
            double *product_re = tmp2_re, *product_im = tmp2_im;
            double *reverse_re = adj_re, *reverse_im = adj_im;
            memset(known_re, 0, n2 * sizeof(double));
            memset(known_im, 0, n2 * sizeof(double));
            memset(product_re, 0, n2 * sizeof(double));
            memset(product_im, 0, n2 * sizeof(double));

            for (int32_t beta = 1; beta < AIM_ETO_KRAMERS_JET_COUNT; ++beta) {
                int32_t br = 0, bb = 0;
                aim_eto_kramers_decode(beta, &br, &bb);
                if (br > ar || bb > ab) continue;
                const int32_t prev = aim_eto_kramers_jet_index(ar - br, ab - bb);
                if (prev < 0) { rc = AIM_ERR_PRECISION; break; }
                const double *hbr = h_re + (size_t)beta * n2;
                const double *hbi = h_im + (size_t)beta * n2;
                const double *ppr = p_re + (size_t)prev * n2;
                const double *ppi = p_im + (size_t)prev * n2;
                aim_eto_kramers_matmul(n, hbr, hbi, ppr, ppi, scratch_re, scratch_im);
                aim_eto_kramers_matmul(n, ppr, ppi, hbr, hbi, reverse_re, reverse_im);
                for (size_t k = 0; k < n2; ++k) {
                    known_re[k] += scratch_re[k] - reverse_re[k];
                    known_im[k] += scratch_im[k] - reverse_im[k];
                }
            }
            if (rc != AIM_OK) break;

            for (int32_t beta = 1; beta < AIM_ETO_KRAMERS_JET_COUNT; ++beta) {
                int32_t br = 0, bb = 0;
                aim_eto_kramers_decode(beta, &br, &bb);
                if (br > ar || bb > ab || (br == ar && bb == ab)) continue;
                const int32_t prev = aim_eto_kramers_jet_index(ar - br, ab - bb);
                if (prev < 0) { rc = AIM_ERR_PRECISION; break; }
                aim_eto_kramers_matmul(n,
                    p_re + (size_t)beta * n2, p_im + (size_t)beta * n2,
                    p_re + (size_t)prev * n2, p_im + (size_t)prev * n2,
                    scratch_re, scratch_im);
                for (size_t k = 0; k < n2; ++k) {
                    product_re[k] += scratch_re[k];
                    product_im[k] += scratch_im[k];
                }
            }
            if (rc != AIM_OK) break;

            double *out_re = p_re + (size_t)slot * n2;
            double *out_im = p_im + (size_t)slot * n2;
            for (int32_t i = 0; i < n; ++i) {
                for (int32_t j = 0; j < n; ++j) {
                    const size_t ij = (size_t)i * n_size + (size_t)j;
                    const int i_in = (i < 2), j_in = (j < 2);
                    if (i_in && j_in) {
                        out_re[ij] = -product_re[ij];
                        out_im[ij] = -product_im[ij];
                    } else if (!i_in && !j_in) {
                        out_re[ij] = product_re[ij];
                        out_im[ij] = product_im[ij];
                    } else {
                        const double den = evals[i] - evals[j];
                        if (fabs(den) <= DBL_MIN) { rc = AIM_ERR_PRECISION; break; }
                        out_re[ij] = -known_re[ij] / den;
                        out_im[ij] = -known_im[ij] / den;
                    }
                }
                if (rc != AIM_OK) break;
            }
            if (rc != AIM_OK) break;

            /* Enforce Hermiticity within roundoff; the Sylvester solution is
             * Hermitian analytically because H and the projector jets are. */
            for (int32_t i = 0; i < n; ++i) {
                const size_t ii = (size_t)i * n_size + (size_t)i;
                if (fabs(out_im[ii]) > 1e-9 * (1.0 + fabs(out_re[ii]))) { rc = AIM_ERR_PRECISION; break; }
                out_im[ii] = 0.0;
                for (int32_t j = i + 1; j < n; ++j) {
                    const size_t ij = (size_t)i * n_size + (size_t)j;
                    const size_t ji = (size_t)j * n_size + (size_t)i;
                    const double dr = out_re[ij] - out_re[ji];
                    const double di = out_im[ij] + out_im[ji];
                    const double hscale = 1.0 + fmax(fabs(out_re[ij]), fabs(out_re[ji]));
                    if (fabs(dr) > 1e-8 * hscale || fabs(di) > 1e-8 * hscale) {
                        rc = AIM_ERR_PRECISION;
                        break;
                    }
                    const double sr = 0.5 * (out_re[ij] + out_re[ji]);
                    const double si = 0.5 * (out_im[ij] - out_im[ji]);
                    out_re[ij] = out_re[ji] = sr;
                    out_im[ij] = si;
                    out_im[ji] = -si;
                }
                if (rc != AIM_OK) break;
            }
        }
    }

    if (rc == AIM_OK) {
        const double residual_tol = 4096.0 * DBL_EPSILON * (double)n * (double)n;
        rc = aim_eto_kramers_jet_residual(n, h_re, h_im, p_re, p_im, residual_tol);
    }
    if (rc == AIM_OK) {
        for (int32_t slot = 0; slot < AIM_ETO_KRAMERS_JET_COUNT && rc == AIM_OK; ++slot) {
            aim_eto_kramers_matmul(n, u_re, u_im, p_re + (size_t)slot * n2,
                                   p_im + (size_t)slot * n2, tmp_re, tmp_im);
            aim_eto_kramers_adjoint(n, u_re, u_im, adj_re, adj_im);
            aim_eto_kramers_matmul(n, tmp_re, tmp_im, adj_re, adj_im,
                                   tmp2_re, tmp2_im);
            memcpy(p_re + (size_t)slot * n2, tmp2_re, n2 * sizeof(double));
            memcpy(p_im + (size_t)slot * n2, tmp2_im, n2 * sizeof(double));
        }
    }
    if (rc == AIM_OK) {
        memcpy(projector_taylor_re, p_re, jet_len * sizeof(double));
        memcpy(projector_taylor_im, p_im, jet_len * sizeof(double));
    }
    free(h_re); free(h_im); free(p_re); free(p_im); free(u_re); free(u_im); free(evals); free(work_re); free(work_im);
    return rc;
}
