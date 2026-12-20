/*
 * aim_sym_axial.c -- continuous Cinfv and Dinfh symmetry in a Gaussian CI basis
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_sym_axial.h"
#include "aim_sym_det_action.h"
#include "aim_gasscf_spin_projector.h"

#include <float.h>
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const double axial_identity[9] = {1,0,0, 0,1,0, 0,0,1};
static const double axial_inversion[9] = {-1,0,0, 0,-1,0, 0,0,-1};

static double axial_norm(const double x[3])
{
    return hypot(hypot(x[0], x[1]), x[2]);
}

static int axial_on_line(const aim_axial_frame *f, const double x[3])
{
    double d[3], dot = 0.0;
    for (int k = 0; k < 3; ++k) {
        d[k] = x[k] - f->pivot[k];
        dot += d[k] * f->axis[k];
    }
    for (int k = 0; k < 3; ++k) d[k] -= dot * f->axis[k];
    return axial_norm(d) <= f->match_tol;
}

/* The axis comes from two distinct sites. A loose point-group detection
 * tolerance is insufficient here. Require every nucleus and every
 * Gaussian centre to lie on the same line to coordinate roundoff. */
static int32_t axial_frame_build(
    int32_t n, const double *xyz, const double *Z, const double *zeta, const double E[3], const double B[3],
    int32_t n_term, const aim_prim_term *terms, aim_axial_frame *f)
{
    if (n < 2 || !xyz || !Z || n_term < 1 || !terms) return AIM_ERR_UNSUPPORTED;
    double scale = 1.0, longest = 0.0;
    memset(f, 0, sizeof(*f));
    for (int k = 0; k < 3; ++k)
        if (E[k] != 0.0 || B[k] != 0.0) return AIM_ERR_UNSUPPORTED;
    for (int32_t i = 0; i < n; ++i) {
        const double *r = xyz + 3u * (size_t)i;
        if (!isfinite(Z[i]) || (zeta && !isfinite(zeta[i]))) return AIM_ERR_ARG;
        double d[3];
        for (int k = 0; k < 3; ++k) {
            if (!isfinite(r[k])) return AIM_ERR_ARG;
            scale = fmax(scale, fabs(r[k]));
            d[k] = r[k] - xyz[k];
            f->pivot[k] += d[k] / n;
        }
        const double len = axial_norm(d);
        if (len > longest) {
            longest = len;
            for (int k = 0; k < 3; ++k) f->axis[k] = d[k] / len;
        }
    }
    f->match_tol = 128.0 * DBL_EPSILON * scale;
    if (!isfinite(longest) || longest <= f->match_tol) return AIM_ERR_UNSUPPORTED;
    for (int k = 0; k < 3; ++k) f->pivot[k] += xyz[k];
    f->centrosymmetric = 1;
    for (int32_t i = 0; i < n; ++i) {
        const double *r = xyz + 3u * (size_t)i;
        if (!axial_on_line(f, r)) return AIM_ERR_UNSUPPORTED;
        int found = 0;
        for (int32_t j = 0; j < n; ++j) {
            const double *s = xyz + 3u * (size_t)j;
            double d[3], sum[3];
            for (int k = 0; k < 3; ++k) {
                d[k] = s[k] - r[k];
                sum[k] = (s[k] - f->pivot[k]) + (r[k] - f->pivot[k]);
            }
            if (j != i && axial_norm(d) <= 2.0 * f->match_tol) return AIM_ERR_UNSUPPORTED;
            if (Z[i] == Z[j] && (!zeta || zeta[i] == zeta[j]) && axial_norm(sum) <= f->match_tol) found = 1;
        }
        if (!found) f->centrosymmetric = 0;
    }
    for (int32_t i = 0; i < n_term; ++i)
        if (!axial_on_line(f, terms[i].center) || !isfinite(terms[i].alpha) ||
            !isfinite(terms[i].weight)) return AIM_ERR_UNSUPPORTED;

    /* Vertical mirror. For the positive z axis take the xz plane. */
    int j = 0;
    for (int k = 1; k < 3; ++k) if (fabs(f->axis[k]) < fabs(f->axis[j])) j = k;
    f->normal[(j + 1) % 3] = f->axis[(j + 2) % 3];
    f->normal[(j + 2) % 3] = -f->axis[(j + 1) % 3];
    const double normal = axial_norm(f->normal);
    for (int k = 0; k < 3; ++k) f->normal[k] /= normal;
    for (int k = 0; k < 9; ++k)
        f->mirror[k] = axial_identity[k] - 2.0 * f->normal[k / 3] * f->normal[k % 3];
    return AIM_OK;
}

static void axial_residual(double *worst, double error)
{
    if (!isfinite(error)) *worst = INFINITY;
    else *worst = fmax(*worst, fabs(error));
}

static size_t axial_at(int32_t i, int32_t j, int32_t n)
{
    return (size_t)i * (size_t)n + (size_t)j;
}

static void axial_hash_word(uint64_t h[2], uint64_t bits)
{
    for (int j = 0; j < 8; ++j) aim_sym_fingerprint_byte(h, h+1, (uint8_t)(bits >> (8*j)));
}

static void axial_hash_double(uint64_t h[2], double value)
{
    uint64_t bits = 0;
    if (value != 0.0) memcpy(&bits, &value, sizeof(bits)); /* signed zero has one representation */
    axial_hash_word(h, bits);
}

/* Hash the actual unrolled AO polynomials in their declared order.
 * No LAPACK eigenvector, orbital gauge, sampled operation or SCF
 * tolerance enters the key. The schema fixes G e = lambda o, F e = e. */
static int32_t axial_basis_hash(const aim_wfn *w, uint64_t h[2])
{
    if (sizeof(double) != sizeof(uint64_t)) return AIM_ERR_UNSUPPORTED;
    static const uint8_t schema[] = "AIM-AXIAL-SCALAR-AO-v1";
    h[0] = UINT64_C(14695981039346656037);
    h[1] = UINT64_C(0x6a09e667f3bcc909);
    for (size_t k = 0; k + 1u < sizeof(schema); ++k) aim_sym_fingerprint_byte(h,h+1,schema[k]);
    axial_hash_word(h,(uint64_t)w->n_atoms);
    for (int32_t i = 0; i < w->n_atoms; ++i) {
        axial_hash_double(h,w->atomic_Z[i]);
        axial_hash_double(h,aim_wfn_nuclear_zeta(w,i));
        for (int k = 0; k < 3; ++k) axial_hash_double(h,w->atom_xyz[3u*(size_t)i+(size_t)k]);
    }
    axial_hash_word(h,(uint64_t)w->cart);
    axial_hash_word(h,(uint64_t)w->nao);
    for (int32_t i = 0; i < w->nao; ++i) {
        axial_hash_word(h,(uint64_t)(w->ao_term_off[i+1]-w->ao_term_off[i]));
        for (int32_t j = w->ao_term_off[i]; j < w->ao_term_off[i+1]; ++j) {
            const aim_prim_term *t = &w->terms[j];
            for (int k = 0; k < 3; ++k) {
                axial_hash_double(h,t->center[k]);
                axial_hash_word(h,(uint64_t)t->exp_xyz[k]);
            }
            axial_hash_double(h,t->alpha);
            axial_hash_double(h,t->weight);
        }
    }
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_axial_identity(
    const aim_axial_orbitals *p, int32_t lambda, int32_t parity, int32_t sigma,
    char *fp, size_t fp_cap, char *token, size_t token_cap, int32_t *dimension)
{
    if (!p || !fp || !token || !dimension || lambda < 0 ||
        (p->frame.centrosymmetric ? (parity != 1 && parity != -1) : parity != 0) ||
        (lambda ? sigma != 0 : (sigma != 1 && sigma != -1))) return AIM_ERR_ARG;
    *dimension = 0;
    if (fp_cap) fp[0] = '\0';
    if (token_cap) token[0] = '\0';
    if (fp_cap < AIM_SYM_REP_FINGERPRINT_CAP || !token_cap) return AIM_ERR_RANGE;
    const aim_axial_frame *f = &p->frame;
    uint64_t h[2] = {p->basis_hash[0],p->basis_hash[1]};
    axial_hash_word(h,(uint64_t)f->centrosymmetric);
    for (int k = 0; k < 3; ++k) {
        axial_hash_double(h,f->pivot[k]);
        axial_hash_double(h,f->axis[k]);
        axial_hash_double(h,f->normal[k]);
    }
    for (int k = 0; k < 9; ++k) axial_hash_double(h,f->mirror[k]);
    const int nf = snprintf(fp,fp_cap,"%016" PRIx64 "%016" PRIx64,h[0],h[1]);
    if (nf < 0 || (size_t)nf >= fp_cap) { fp[0] = '\0'; return AIM_ERR_RANGE; }
    const int32_t dim = lambda ? 2 : 1;
    const int nt = snprintf(token,token_cap,"aim.axial.v1:%s:%s:P%d:S%d:D%d:L%" PRId32,
                            fp,f->centrosymmetric ? "Dinfh" : "Cinfv",(int)parity,(int)sigma,(int)dim,lambda);
    if (nt < 0 || (size_t)nt >= token_cap) { token[0] = '\0'; return AIM_ERR_RANGE; }
    *dimension = dim;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_axial_resolve_identity(
    const aim_axial_orbitals *p, const char *fp, const char *token, int32_t requested, int32_t component,
    int32_t *lambda, int32_t *parity, int32_t *reflection, int32_t *dimension)
{
    if (!p || !fp || !token || !lambda || !parity || !reflection || !dimension ||
        requested < 0 || component < -1) return AIM_ERR_ARG;
    *lambda = -1;
    *parity = *reflection = *dimension = 0;
    /* Decode only the unbounded integer, then compare the entire
     * regenerated canonical string. No alias or partial parse. */
    const char *digits = strrchr(token, ':');
    if (!digits || digits[1] != 'L' || !digits[2]) return AIM_ERR_UNSUPPORTED;
    int32_t l = 0;
    for (digits += 2; *digits; ++digits) {
        const int32_t d = *digits - '0';
        if (d < 0 || d > 9 || l > (INT32_MAX-d)/10) return AIM_ERR_UNSUPPORTED;
        l = 10*l + d;
    }
    const int32_t inv = p->frame.centrosymmetric, sigma = l ? 0 : 1;
    for (int32_t g = -inv; g <= inv; g += 2) {
        for (int32_t s = -sigma; s <= sigma; s += 2) {
            int32_t dim = 0;
            char key[AIM_SYM_REP_FINGERPRINT_CAP], label[AIM_SYM_REP_IDENTITY_CAP];
            int32_t rc = aim_axial_identity(p,l,g,s,key,sizeof(key),label,sizeof(label),&dim);
            if (rc != AIM_OK) return rc;
            if (strcmp(key,fp) || strcmp(label,token)) continue;
            if ((requested && requested != dim) || component >= dim) return AIM_ERR_UNSUPPORTED;
            *lambda = l;
            *parity = g;
            *reflection = !l ? s : component < 0 ? 0 : component == 0 ? 1 : -1;
            *dimension = dim;
            return AIM_OK;
        }
    }
    return AIM_ERR_UNSUPPORTED;
}

/* Test G^T A + A G = 0 or U^T A U = A for each of S and h. */
static int32_t axial_covariant(
    int32_t n, const double *A, const double *T, int generator, double *t1, double *t2, double *defect)
{
    int32_t rc = aim_dgemm(0, 0, n, n, n, 1.0, A, T, 0.0, t1);
    if (rc == AIM_OK) rc = aim_dgemm(1, 0, n, n, n, 1.0, T, generator ? A : t1, 0.0, t2);
    if (rc != AIM_OK) return rc;
    double scale = 1.0, worst = 0.0;
    for (size_t i = 0; i < (size_t)n * (size_t)n; ++i) {
        scale = fmax(scale, fabs(A[i]));
        axial_residual(&worst, generator ? t2[i] + t1[i] : t2[i] - A[i]);
        axial_residual(&worst, A[i] - A[(i % (size_t)n) * (size_t)n + i / (size_t)n]);
    }
    axial_residual(defect, worst / scale);
    return AIM_OK;
}

/* C rows are S-orthonormal. A projected matrix alone cannot certify a
 * generator. Form the omitted vectors T c_q - sum_(p in space q) c_p U_pq
 * and test their metric norms, including leakage outside the MO span. */
static int32_t axial_ao_to_mo(
    aim_axial_orbitals *p, const aim_wfn *w, const double *S, const double *h, const double *C,
    int generator, const double *R, double *U, double *T, double *t1, double *t2)
{
    const int32_t a = w->nao, m = p->n_mo;
    const aim_axial_frame *f = &p->frame;
    double closure = 0.0;
    int32_t rc = aim_sym_axial_ao_matrix(w, R, f->pivot, generator ? f->axis : NULL, f->match_tol, T, &closure);
    axial_residual(&p->defect, closure);
    if (rc == AIM_OK) rc = axial_covariant(a, S, T, generator, t1, t2, &p->defect);
    if (rc == AIM_OK) rc = axial_covariant(a, h, T, generator, t1, t2, &p->defect);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, m, a, a, 1.0, C, T, 0.0, t1);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, m, a, a, 1.0, C, S, 0.0, t2);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, m, m, a, 1.0, t2, t1, 0.0, U);
    if (rc != AIM_OK) return rc;
    for (int32_t i = 0; i < m; ++i)
        for (int32_t j = 0; j < m; ++j) {
            const size_t k = axial_at(i, j, m);
            if (p->space[i] != p->space[j]) {
                axial_residual(&p->defect, U[k]);
                U[k] = 0.0;
            } else {
                const double v = U[axial_at(j, i, m)];
                axial_residual(&p->defect, generator ? U[k] + v : U[k] - v);
            }
        }
    rc = aim_dgemm(1, 0, m, a, m, -1.0, U, C, 1.0, t1);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, m, a, a, 1.0, t1, S, 0.0, t2);
    if (rc != AIM_OK) return rc;
    for (int32_t i = 0; i < m; ++i) {
        double d = 0.0;
        for (int32_t j = 0; j < a; ++j) {
            const size_t k = axial_at(i, j, a);
            d += t1[k] * t2[k];
        }
        axial_residual(&p->defect, sqrt(fabs(d)));
    }
    return p->defect <= p->tolerance ? AIM_OK : AIM_ERR_UNSUPPORTED;
}

/* The commuting real symmetric operators -G^2, F and inversion have
 * joint eigenvalues (m^2, f, i). The integer 8 m^2 + 2 f + i separates
 * all such triples, including i = 0 when inversion is absent. Construct
 * every odd member by G e / m, which fixes the relative gauge even for
 * degenerate radial copies. Verify the actual operators afterwards. */
static int32_t axial_real_basis(aim_axial_orbitals *p, double *H, double *V, double *G2)
{
    const int32_t m = p->n_mo;
    const double *G = p->generator;
    int32_t rc = aim_dgemm(1, 0, m, m, m, 1.0, G, G, 0.0, G2);
    if (rc != AIM_OK) return rc;
    double *ev = (double *)malloc((size_t)m * sizeof(double));
    int32_t *idx = (int32_t *)malloc((size_t)m * sizeof(int32_t));
    if (!ev || !idx) { free(ev); free(idx); return AIM_ERR_NOMEM; }
    for (int32_t first = 0; first < m && rc == AIM_OK; ++first) {
        if (p->reflection[first] != 0) continue;
        int32_t n = 0, used = 0;
        for (int32_t j = first; j < m; ++j) if (p->space[j] == p->space[first]) idx[n++] = j;
        for (int32_t i = 0; i < n; ++i)
            for (int32_t j = 0; j < n; ++j) {
                const size_t k = axial_at(idx[i], idx[j], m);
                H[axial_at(i, j, n)] = 8.0 * G2[k] + 2.0 * p->mirror_mo[k] + p->inversion_mo[k];
            }
        rc = aim_dsyev(n, H, ev, V);
        for (int32_t b = 0; b < n && rc == AIM_OK; ++b) {
            int32_t l = -1, f = 0, g = 0;
            if (!isfinite(ev[b])) { rc = AIM_ERR_UNSUPPORTED; break; }
            for (int32_t k = 0; k <= AIM_MAX_ANGULAR_MOMENTUM; ++k) {
                const double d = ev[b] - 8.0 * k * k;
                if (fabs(d) >= 3.5) continue;
                l = k;
                f = d > 0.0 ? 1 : -1;
                if (p->frame.centrosymmetric) g = d > 2.0 * f ? 1 : -1;
            }
            if (l < 0 || (l == 0 && f < 0)) { rc = AIM_ERR_UNSUPPORTED; break; }
            if (f < 0) continue;
            if (used + (l > 0 ? 2 : 1) > n) { rc = AIM_ERR_UNSUPPORTED; break; }
            const int32_t even = idx[used++], odd = l > 0 ? idx[used++] : even;
            p->partner[even] = odd;
            p->partner[odd] = even;
            p->lambda[even] = l;
            p->lambda[odd] = l;
            p->parity[even] = g;
            p->parity[odd] = g;
            p->reflection[even] = 1;
            if (l > 0) p->reflection[odd] = -1;
            for (int32_t i = 0; i < n; ++i) {
                p->Q[axial_at(idx[i], even, m)] = V[axial_at(i, b, n)];
                if (l == 0) continue;
                double x = 0.0;
                for (int32_t j = 0; j < n; ++j)
                    x += G[axial_at(idx[i], idx[j], m)] * V[axial_at(j, b, n)];
                p->Q[axial_at(idx[i], odd, m)] = x / l;
            }
        }
        if (rc == AIM_OK && used != n) rc = AIM_ERR_UNSUPPORTED;
    }
    free(ev); free(idx);
    if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, m, m, 1.0, p->Q, p->Q, 0.0, H);
    if (rc != AIM_OK) return rc;
    for (int32_t i = 0; i < m; ++i)
        for (int32_t j = 0; j < m; ++j)
            axial_residual(&p->defect, H[axial_at(i, j, m)] - (i == j ? 1.0 : 0.0));
    const double *ops[3] = {G, p->mirror_mo, p->inversion_mo};
    for (int op = 0; op < 3; ++op) {
        rc = aim_dgemm(0, 0, m, m, m, 1.0, ops[op], p->Q, 0.0, H);
        if (rc != AIM_OK) return rc;
        for (int32_t j = 0; j < m; ++j) {
            const int32_t target = op == 0 ? p->partner[j] : j;
            const int32_t scale = op == 0 ? p->reflection[j] * p->lambda[j]
                                          : op == 1 ? p->reflection[j] : p->parity[j];
            for (int32_t i = 0; i < m; ++i)
                axial_residual(&p->defect, H[axial_at(i, j, m)] - scale * p->Q[axial_at(i, target, m)]);
        }
    }
    return p->defect <= p->tolerance ? AIM_OK : AIM_ERR_UNSUPPORTED;
}

AIM_INTERNAL void aim_axial_orbitals_destroy(aim_axial_orbitals *p)
{
    if (!p) return;
    free(p->space);
    free(p->Q);
    free(p);
}

AIM_INTERNAL int32_t aim_axial_orbitals_create(
    const aim_wfn *w, const double *S, const double *h, int32_t m, const double *C,
    const int32_t *orb_space, double tolerance, aim_axial_orbitals **out)
{
    if (!out) return AIM_ERR_ARG;
    *out = NULL;
    if (!w || !S || !h || !C || m <= 0 || m > w->nao || !w->ao_term_off ||
        !(tolerance > 0.0 && tolerance <= 1e-6)) return AIM_ERR_ARG;
    if (w->wfx_is_spinor || w->em_london_giao || w->em_has_vec_potential || w->em_n_pulse_modes)
        return AIM_ERR_UNSUPPORTED;
    const int32_t n = w->nao;
    if ((size_t)n > SIZE_MAX / (4u * sizeof(double)) / (size_t)n) return AIM_ERR_RANGE;
    aim_axial_orbitals *p = (aim_axial_orbitals *)calloc(1u, sizeof(*p));
    if (!p) return AIM_ERR_NOMEM;
    int32_t rc = axial_frame_build(w->n_atoms, w->atom_xyz, w->atomic_Z, w->nuclear_zeta,
                                   w->ext_efield, w->ext_bfield, w->ao_term_off[n], w->terms, &p->frame);
    if (rc != AIM_OK) { aim_axial_orbitals_destroy(p); return rc; }
    const size_t mm = (size_t)m * (size_t)m, nn = (size_t)n * (size_t)n;
    double *T = (double *)malloc(3u * nn * sizeof(double));
    p->space = (int32_t *)calloc(5u * (size_t)m, sizeof(int32_t));
    p->Q = (double *)calloc(4u * mm, sizeof(double));
    if (!T || !p->space || !p->Q) {
        free(T); aim_axial_orbitals_destroy(p); return AIM_ERR_NOMEM;
    }
    double *t1 = T + nn, *t2 = t1 + nn;
    p->n_mo = m;
    p->tolerance = tolerance;
    p->lambda = p->space + m;
    p->reflection = p->lambda + m;
    p->parity = p->reflection + m;
    p->partner = p->parity + m;
    p->generator = p->Q + mm;
    p->mirror_mo = p->generator + mm;
    p->inversion_mo = p->mirror_mo + mm;
    if (orb_space) memcpy(p->space, orb_space, (size_t)m * sizeof(int32_t));
    rc = aim_dgemm(0, 0, m, n, n, 1.0, C, S, 0.0, t1);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, m, m, n, 1.0, t1, C, 0.0, T);
    if (rc == AIM_OK) {
        for (int32_t i = 0; i < m; ++i)
            for (int32_t j = 0; j < m; ++j)
                axial_residual(&p->defect, T[axial_at(i, j, m)] - (i == j ? 1.0 : 0.0));
        if (p->defect > tolerance) rc = AIM_ERR_UNSUPPORTED;
    }
    if (rc == AIM_OK) rc = axial_ao_to_mo(p, w, S, h, C, 1, axial_identity, p->generator, T, t1, t2);
    if (rc == AIM_OK) rc = axial_ao_to_mo(p, w, S, h, C, 0, p->frame.mirror, p->mirror_mo, T, t1, t2);
    if (rc == AIM_OK && p->frame.centrosymmetric)
        rc = axial_ao_to_mo(p, w, S, h, C, 0, axial_inversion, p->inversion_mo, T, t1, t2);
    if (rc == AIM_OK) rc = axial_real_basis(p, T, t1, t2);
    if (rc == AIM_OK) rc = axial_basis_hash(w, p->basis_hash);
    free(T);
    if (rc != AIM_OK) { aim_axial_orbitals_destroy(p); return rc; }
    *out = p;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_axial_orbitals_rotate(const aim_axial_orbitals *p, double theta, double *U)
{
    if (!p || !U || !isfinite(theta)) return AIM_ERR_ARG;
    const int32_t n = p->n_mo;
    double *t = (double *)malloc((size_t)n * (size_t)n * sizeof(double));
    if (!t) return AIM_ERR_NOMEM;
    for (int32_t j = 0; j < n; ++j) {
        const double angle = theta * p->lambda[j];
        if (!isfinite(angle)) { free(t); return AIM_ERR_RANGE; }
        const double c = cos(angle), s = p->reflection[j] * sin(angle);
        for (int32_t i = 0; i < n; ++i)
            t[axial_at(i, j, n)] = c * p->Q[axial_at(i, j, n)] + s * p->Q[axial_at(i, p->partner[j], n)];
    }
    const int32_t rc = aim_dgemm(0, 1, n, n, n, 1.0, t, p->Q, 0.0, U);
    free(t);
    return rc;
}

AIM_INTERNAL int32_t aim_axial_orbitals_project(const aim_axial_orbitals *p, double *K)
{
    if (!p || !K) return AIM_ERR_ARG;
    const int32_t n = p->n_mo;
    const size_t nn = (size_t)n * (size_t)n;
    for (size_t i = 0; i < nn; ++i) if (!isfinite(K[i])) return AIM_ERR_RANGE;
    double *t = (double *)malloc(2u * nn * sizeof(double));
    if (!t) return AIM_ERR_NOMEM;
    double *b = t + nn;
    int32_t rc = aim_dgemm(1, 0, n, n, n, 1.0, p->Q, K, 0.0, t);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, n, n, n, 1.0, t, p->Q, 0.0, b);
    if (rc == AIM_OK) {
        /* Average the equal diagonal rows of equivalent copies. Vertical
         * reflection kills the antisymmetric intertwiner of SO(2). */
        for (int32_t i = 0; i < n; ++i) {
            for (int32_t j = 0; j < n; ++j) {
                const size_t k = axial_at(i, j, n);
                if (p->lambda[i] != p->lambda[j] || p->parity[i] != p->parity[j] ||
                    p->reflection[i] != p->reflection[j]) b[k] = 0.0;
                else if (p->lambda[i] && p->reflection[i] > 0) {
                    const size_t o = axial_at(p->partner[i], p->partner[j], n);
                    b[o] = b[k] = 0.5 * (b[k] + b[o]);
                }
            }
        }
        rc = aim_dgemm(0, 0, n, n, n, 1.0, p->Q, b, 0.0, t);
    }
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, n, n, n, 1.0, t, p->Q, 0.0, K);
    free(t);
    return rc;
}

struct aim_axial_ci {
    int32_t nd, lambda, reflection, n_pair, rank;
    int32_t even[6], odd[6]; /* at most twelve active spatial MOs */
    int32_t *M, *F;
    double tolerance;
    aim_gas_spin_projector *spin;
    aim_sym_det_action_plan *to_real, *from_real;
};

AIM_INTERNAL void aim_axial_ci_destroy(aim_axial_ci *s)
{
    if (!s) return;
    aim_gas_spin_projector_destroy(s->spin);
    aim_sym_det_action_plan_destroy(s->to_real);
    aim_sym_det_action_plan_destroy(s->from_real);
    free(s->M);
    free(s);
}

AIM_INTERNAL int32_t aim_axial_ci_rank(const aim_axial_ci *s)
{
    return s ? s->rank : 0;
}

/* At most 12 singly occupied spatial orbitals. */
static int32_t axial_choose(int32_t n, int32_t k)
{
    if (k < 0 || k > n) return 0;
    int32_t v = 1;
    for (int32_t j = 1; j <= k; ++j) v = v * (n - j + 1) / j;
    return v;
}

/* Trace of F at fixed M_s on a single F-invariant spatial occupation
 * pattern in the circular basis. Every singly occupied (+m,-m) pair
 * must have equal spins to contribute and contributes a fermion sign
 * -1. A doubly occupied pair exchanges both spin strings, sign +1. */
static int32_t axial_mirror_trace(int32_t single, int32_t pairs, int32_t beta)
{
    int32_t t = 0;
    for (int32_t i = 0; i <= pairs; ++i)
        t += axial_choose(pairs, i) * axial_choose(single - 2 * pairs, beta - 2 * i);
    return (pairs & 1) ? -t : t;
}

/* Spin closure supplies all assignments for each spatial occupation.
 * Count it once by requiring all alpha singles before all beta singles.
 * Tr_S(X) = Tr_(M_s=S)(X) - Tr_(M_s=S+1)(X) for spin scalars X.
 * For nonzero Lambda the reflection trace vanishes identically. */
static int32_t axial_ci_dimension(
    const aim_axial_ci *s, int32_t n, const uint32_t *a, const uint32_t *b, int32_t two_S)
{
    int64_t dim = 0, trace = 0;
    for (int32_t d = 0; d < s->nd; ++d) {
        if (!s->F[d] || abs(s->M[d]) != s->lambda) continue;
        int32_t occ[12], single = 0, beta_seen = 0, canonical = 1;
        for (int32_t i = 0; i < n; ++i) {
            const uint32_t bit = UINT32_C(1) << i;
            occ[i] = ((a[d] & bit) != 0) + ((b[d] & bit) != 0);
            if (occ[i] == 1) {
                ++single;
                if (b[d] & bit) beta_seen = 1;
                else if (beta_seen) canonical = 0;
            }
        }
        if (!canonical || single < two_S) continue;
        const int32_t beta = (single - two_S) / 2;
        dim += axial_choose(single, beta) - axial_choose(single, beta - 1);
        if (s->lambda) continue;
        int32_t pairs = 0, invariant = 1;
        for (int32_t i = 0; i < s->n_pair; ++i) {
            const int32_t x = occ[s->even[i]], y = occ[s->odd[i]];
            if (x != y) { invariant = 0; break; }
            if (x == 1) ++pairs;
        }
        if (invariant) trace += axial_mirror_trace(single, pairs, beta) - axial_mirror_trace(single, pairs, beta - 1);
    }
    if (s->reflection) {
        dim += s->reflection * trace;
        if (dim % 2 != 0) return -1;
        dim /= 2;
    }
    return (dim < 0 || dim > s->nd) ? -1 : (int32_t)dim;
}

AIM_INTERNAL int32_t aim_axial_ci_create(
    const aim_axial_orbitals *p, int32_t first, int32_t n, int32_t nd, const uint32_t *a, const uint32_t *b,
    int32_t na, int32_t nb, int32_t two_S, int32_t lambda, int32_t parity, int32_t reflection, aim_axial_ci **out)
{
    if (!out) return AIM_ERR_ARG;
    *out = NULL;
    if (!p || first < 0 || n < 1 || first > p->n_mo - n || nd < 1 || !a || !b ||
        lambda < 0 || reflection < -1 || reflection > 1 || (!lambda && !reflection) ||
        (p->frame.centrosymmetric ? (parity != 1 && parity != -1) : parity != 0)) return AIM_ERR_ARG;
    if (n > 12 || (size_t)nd > SIZE_MAX / (2u * sizeof(int32_t))) return AIM_ERR_RANGE;
    const int32_t *space = p->space + first;
    for (int32_t i = 0; i < first; ++i)
        for (int32_t j = first + n; j < p->n_mo; ++j)
            if (p->space[i] == p->space[j]) return AIM_ERR_UNSUPPORTED;
    for (int32_t i = 0; i < n; ++i)
        for (int32_t j = 0; j < p->n_mo; ++j)
            if ((j < first || j >= first + n) && space[i] == p->space[j]) return AIM_ERR_UNSUPPORTED;
    aim_axial_ci *s = (aim_axial_ci *)calloc(1u, sizeof(*s));
    if (!s) return AIM_ERR_NOMEM;
    s->nd = nd;
    s->lambda = lambda;
    s->reflection = reflection;
    s->tolerance = p->tolerance;
    s->M = (int32_t *)malloc(2u * (size_t)nd * sizeof(int32_t));
    if (!s->M) { aim_axial_ci_destroy(s); return AIM_ERR_NOMEM; }
    s->F = s->M + nd;
    int32_t rc = aim_gas_spin_projector_create(n, nd, a, b, na, nb, two_S, p->tolerance, &s->spin);
    if (rc == AIM_OK && aim_gas_spin_projector_target_two_spin_S(s->spin) != two_S)
        rc = AIM_ERR_PRECISION;
    double U[144], V[144];
    for (int32_t i = 0; i < n; ++i)
        for (int32_t j = 0; j < n; ++j) {
            U[axial_at(i, j, n)] = p->Q[axial_at(first + i, first + j, p->n_mo)];
            V[axial_at(j, i, n)] = U[axial_at(i, j, n)];
        }
    if (rc == AIM_OK) rc = aim_sym_det_action_plan_create(n, nd, a, b, space, V, p->tolerance, &s->to_real);
    if (rc == AIM_OK) rc = aim_sym_det_action_plan_create(n, nd, a, b, space, U, p->tolerance, &s->from_real);
    for (int32_t i = 0; i < n && rc == AIM_OK; ++i) {
        const int32_t j = p->partner[first + i] - first;
        if (j <= i) continue;
        rc = aim_sym_det_action_check_pair(s->to_real, i, j);
        s->even[s->n_pair] = i;
        s->odd[s->n_pair++] = j;
    }
    if (rc != AIM_OK) { aim_axial_ci_destroy(s); return rc; }

    /* F is diagonal in the real basis. M is diagonal in the circular
     * basis, whose two slots have signed m = +/- lambda. Inversion is
     * diagonal in both bases. Inactive closed shells contribute +1. */
    for (int32_t d = 0; d < nd; ++d) {
        int32_t M = 0, F = 1, P = 1;
        for (int32_t i = 0; i < n; ++i) {
            const int32_t j = first + i;
            const int32_t occ = (int32_t)(((a[d] >> i) & 1u) + ((b[d] >> i) & 1u));
            M += occ * p->lambda[j] * p->reflection[j];
            if (occ == 1) {
                F *= p->reflection[j];
                P *= p->parity[j];
            }
        }
        s->M[d] = M;
        s->F[d] = (parity && P != parity) ? 0 : F;
    }
    s->rank = axial_ci_dimension(s, n, a, b, two_S);
    if (s->rank < 0 || s->rank > aim_gas_spin_projector_rank(s->spin)) {
        aim_axial_ci_destroy(s); return AIM_ERR_PRECISION;
    }
    if (!s->rank) { aim_axial_ci_destroy(s); return AIM_ERR_UNSUPPORTED; }
    *out = s;
    return AIM_OK;
}

static int32_t axial_ci_action(
    const aim_axial_ci *s, int32_t nd, int32_t nv, const double *in, double *out, int partner)
{
    if (!s || nd != s->nd || nv <= 0 || !in || !out || (partner && !s->lambda)) return AIM_ERR_ARG;
    if ((size_t)nv > SIZE_MAX / sizeof(double) / (size_t)nd) return AIM_ERR_RANGE;
    const size_t length = (size_t)nv * (size_t)nd;
    double *im = (double *)calloc(length, sizeof(double));
    if (!im) return AIM_ERR_NOMEM;
    int32_t rc = aim_gas_spin_projector_apply(s->spin, nd, nv, in, out);
    if (rc == AIM_OK) rc = aim_sym_det_action_plan_apply(s->to_real, nv, out, out);
    if (rc == AIM_OK)
        for (size_t k = 0; k < length; ++k) {
            const int32_t sign = s->F[k % (size_t)nd];
            if (!sign || (s->reflection && sign != s->reflection)) out[k] = 0.0;
        }
    for (int32_t k = 0; k < s->n_pair && rc == AIM_OK; ++k)
        rc = aim_sym_det_action_circular_pair(s->to_real, s->even[k], s->odd[k], 0, nv, out, im);
    if (rc == AIM_OK) {
        for (size_t k = 0; k < length; ++k) {
            const int32_t M = s->M[k % (size_t)nd];
            if (abs(M) != s->lambda) out[k] = im[k] = 0.0;
            else if (partner) {
                const double phase = M > 0 ? 1.0 : -1.0;
                const double re = out[k];
                out[k] = phase * im[k];
                im[k] = -phase * re;
            }
        }
    }
    for (int32_t k = s->n_pair - 1; k >= 0 && rc == AIM_OK; --k)
        rc = aim_sym_det_action_circular_pair(s->to_real, s->even[k], s->odd[k], 1, nv, out, im);
    for (int32_t v = 0; v < nv && rc == AIM_OK; ++v) {
        double norm = 1.0, residual = 0.0;
        for (int32_t d = 0; d < nd; ++d) {
            const size_t k = axial_at(v, d, nd);
            axial_residual(&residual, im[k]);
            if (!isfinite(out[k])) { rc = AIM_ERR_RANGE; break; }
            norm = fmax(norm, fabs(out[k]));
        }
        if (residual > s->tolerance * norm) rc = AIM_ERR_UNSUPPORTED;
    }
    if (rc == AIM_OK) rc = aim_sym_det_action_plan_apply(s->from_real, nv, out, out);
    free(im);
    return rc;
}

AIM_INTERNAL int32_t aim_axial_ci_apply(
    void *sector, int32_t n_det, int32_t n_vec, const double *in, double *out)
{
    return axial_ci_action((const aim_axial_ci *)sector, n_det, n_vec, in, out, 0);
}

AIM_INTERNAL int32_t aim_axial_ci_partner(
    void *sector, int32_t n_det, int32_t n_vec, const double *in, double *out)
{
    return axial_ci_action((const aim_axial_ci *)sector, n_det, n_vec, in, out, 1);
}

/* Spinor orbitals. The continuous generator is G = -i J_axis. The
 * vertical mirror is lifted by the pi spin rotation about its normal
 * and the small-component sign. Thus F^2 = -1 and F G = -G F. */

AIM_INTERNAL void aim_axial_spinors_destroy(aim_axial_spinors *p)
{
    if (!p) return;
    free(p->space);
    free(p->Qr);
    free(p);
}

static int32_t axial_spinor_basis(
    aim_axial_spinors *p, const int32_t *space, const double *Gr, const double *Gi,
    const double *Fr, const double *Fi, const double *Ir, const double *Ii, double *work)
{
    const int32_t m = p->n;
    const size_t mm = (size_t)m * (size_t)m;
    double *Hr = work, *Hi = Hr+mm, *Vr = Hi+mm, *Vi = Vr+mm, *ev = Vi+mm;
    int32_t *idx = (int32_t *)malloc((size_t)m * sizeof(int32_t));
    if (!idx) return AIM_ERR_NOMEM;
    int32_t rc = AIM_OK, used = 0;
    for (int32_t first = 0; first < m && rc == AIM_OK; ++first) {
        const int32_t label = space ? space[first] : 0;
        int32_t seen = 0;
        for (int32_t j = 0; j < used; ++j) if (p->space[j] == label) seen = 1;
        if (seen) continue;
        int32_t n = 0;
        for (int32_t j = first; j < m; ++j) if (!space || space[j] == label) idx[n++] = j;
        if (n % 2) { rc = AIM_ERR_UNSUPPORTED; break; }
        /* The signed eigenvalue 4 Omega + parity uniquely distinguishes
         * +/-1/2, +/-3/2, ... and g/u. Recheck G,F,I on all columns. */
        for (int32_t i = 0; i < n; ++i)
            for (int32_t j = 0; j < n; ++j) {
                const size_t k = axial_at(idx[i],idx[j],m);
                Hr[axial_at(i,j,n)] = -4.0 * Gi[k] + Ir[k];
                Hi[axial_at(i,j,n)] =  4.0 * Gr[k] + Ii[k];
            }
        rc = aim_hermitian_eig(n,Hr,Hi,ev,Vr,Vi);
        const int32_t start = used;
        for (int32_t b = n/2; b < n && rc == AIM_OK; ++b) {
            int32_t two = 0;
            for (int32_t k = 1; k <= 2*AIM_MAX_ANGULAR_MOMENTUM+1; k += 2)
                if (fabs(ev[b] - 2.0*k) < 1.5) two = k;
            if (!two) { rc = AIM_ERR_UNSUPPORTED; break; }
            const int32_t parity = p->frame.centrosymmetric ? (ev[b] > 2.0*two ? 1 : -1) : 0;
            const int32_t a = used, c = used+1;
            p->two_omega[a] = two;
            p->two_omega[c] = -two;
            p->parity[a] = p->parity[c] = parity;
            p->space[a] = p->space[c] = label;
            used += 2;
            for (int32_t i = 0; i < n; ++i) {
                const size_t row = axial_at(idx[i],a,m);
                p->Qr[row] = Vr[axial_at(i,b,n)];
                p->Qi[row] = Vi[axial_at(i,b,n)];
                for (int32_t j = 0; j < n; ++j) {
                    const size_t ij = axial_at(idx[i],idx[j],m), jb = axial_at(j,b,n);
                    p->Qr[row+1u] += Fr[ij]*Vr[jb] - Fi[ij]*Vi[jb];
                    p->Qi[row+1u] += Fr[ij]*Vi[jb] + Fi[ij]*Vr[jb];
                }
            }
        }
        if (rc == AIM_OK && used != start+n) rc = AIM_ERR_UNSUPPORTED;
    }
    free(idx);
    if (rc != AIM_OK) return rc;
    if (used != m) return AIM_ERR_PRECISION;
    const double *op_r[4] = {p->Qr,Gr,Fr,Ir}, *op_i[4] = {p->Qi,Gi,Fi,Ii};
    for (int op = 0; op < 4; ++op) {
        rc = aim_zgemm(op ? 0 : 2,0,m,m,m,1.0,op_r[op],op_i[op],p->Qr,p->Qi,0.0,Hr,Hi);
        if (rc != AIM_OK) return rc;
        for (int32_t i = 0; i < m; ++i) {
            for (int32_t j = 0; j < m; ++j) {
                const size_t k = axial_at(i,j,m);
                double re = i == j ? 1.0 : 0.0, im = 0.0;
                if (op == 1) {
                    re =  0.5*p->two_omega[j]*p->Qi[k];
                    im = -0.5*p->two_omega[j]*p->Qr[k];
                } else if (op == 2) {
                    const size_t v = axial_at(i,j^1,m);
                    const double sign = j % 2 ? -1.0 : 1.0;
                    re = sign*p->Qr[v]; im = sign*p->Qi[v];
                } else if (op == 3) {
                    re = p->parity[j]*p->Qr[k]; im = p->parity[j]*p->Qi[k];
                }
                axial_residual(&p->defect, hypot(Hr[k]-re,Hi[k]-im));
            }
        }
    }
    return p->defect <= p->tolerance ? AIM_OK : AIM_ERR_UNSUPPORTED;
}

AIM_INTERNAL int32_t aim_axial_spinors_create(
    const aim_wfx_4c_density *d, const int32_t *orb_space, double tol, aim_axial_spinors **out)
{
    if (!out) return AIM_ERR_ARG;
    *out = NULL;
    if (!d || !(tol > 0.0 && tol <= 1e-6)) return AIM_ERR_ARG;
    const int32_t m = d->n_active_spinors;
    if (m <= 0 || m % 2 || m > 4000 || d->em_london_giao ||
        d->em_has_vec_potential || d->em_n_pulse_modes) return AIM_ERR_UNSUPPORTED;
    if ((size_t)m > SIZE_MAX / (11u * sizeof(double)) / (size_t)m) return AIM_ERR_RANGE;
    aim_axial_spinors *p = (aim_axial_spinors *)calloc(1u,sizeof(*p));
    if (!p) return AIM_ERR_NOMEM;
    int32_t rc = axial_frame_build(d->n_atoms, d->atom_xyz, d->atomic_Z, d->nuclear_zeta,
                                   d->em_efield, d->em_bfield, d->n_prims, d->terms, &p->frame);
    if (rc != AIM_OK) { free(p); return rc; }
    p->n = m;
    p->tolerance = tol;
    const size_t mm = (size_t)m * (size_t)m;
    double *w = (double *)malloc((10u*mm+(size_t)m)*sizeof(double));
    p->space = (int32_t *)malloc(3u*(size_t)m*sizeof(int32_t));
    p->Qr = (double *)calloc(2u*mm,sizeof(double));
    if (!p->space || !p->Qr || !w) { free(w); aim_axial_spinors_destroy(p); return AIM_ERR_NOMEM; }
    p->two_omega = p->space + m;
    p->parity = p->two_omega + m;
    p->Qi = p->Qr + mm;
    double *Gr = w, *Gi = Gr+mm, *Fr = Gi+mm, *Fi = Fr+mm, *Ir = Fi+mm, *Ii = Ir+mm;
    rc = aim_sym_axial_spinor_matrices(d,&p->frame,Gr,Gi,Fr,Fi,Ir,Ii,&p->defect);
    if (rc == AIM_OK && p->defect > tol) rc = AIM_ERR_UNSUPPORTED;
    if (rc == AIM_OK) rc = axial_spinor_basis(p,orb_space,Gr,Gi,Fr,Fi,Ir,Ii,Ii+mm);
    free(w);
    if (rc != AIM_OK) { aim_axial_spinors_destroy(p); return rc; }
    *out = p;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_axial_spinors_rotate(const aim_axial_spinors *p, double theta, double *Ur, double *Ui)
{
    if (!p || !isfinite(theta) || !Ur || !Ui || Ur == Ui) return AIM_ERR_ARG;
    const int32_t m = p->n;
    const size_t mm = (size_t)m * (size_t)m;
    double *Ar = (double *)malloc(2u*mm*sizeof(double));
    if (!Ar) return AIM_ERR_NOMEM;
    double *Ai = Ar+mm;
    for (int32_t j = 0; j < m; ++j) {
        const double angle = -0.5 * theta * p->two_omega[j];
        if (!isfinite(angle)) { free(Ar); return AIM_ERR_RANGE; }
        const double c = cos(angle), s = sin(angle);
        for (int32_t i = 0; i < m; ++i) {
            const size_t k = axial_at(i,j,m);
            Ar[k] = c*p->Qr[k] - s*p->Qi[k];
            Ai[k] = s*p->Qr[k] + c*p->Qi[k];
        }
    }
    const int32_t rc = aim_zgemm(0,2,m,m,m,1.0,Ar,Ai,p->Qr,p->Qi,0.0,Ur,Ui);
    free(Ar);
    return rc;
}

static int32_t axial_mask_index(int32_t n, const uint64_t *det, uint64_t key)
{
    int32_t lo = 0, hi = n;
    while (lo < hi) {
        const int32_t mid = lo + (hi-lo)/2;
        if (det[mid] < key) lo = mid+1;
        else hi = mid;
    }
    return lo < n && det[lo] == key ? lo : -1;
}

AIM_INTERNAL int32_t aim_axial_spinor_ci_project(
    const aim_axial_spinors *p, int32_t nd, const uint64_t *det, int32_t two_abs_omega,
    int32_t parity, int32_t row, int32_t partner, const double *in_r, const double *in_i,
    double *out_r, double *out_i, int32_t *rank)
{
    if (!p || nd < 1 || !det || !in_r || !in_i || !out_r || !out_i || !rank || out_r == out_i ||
        two_abs_omega < 0 || row < -1 || row > 1 || (partner != 0 && partner != 1) ||
        (!two_abs_omega && (!row || partner)) ||
        (p->frame.centrosymmetric ? (parity != 1 && parity != -1) : parity != 0)) return AIM_ERR_ARG;
    *rank = 0;
    if (p->n > 64 || (size_t)nd > SIZE_MAX / (2u * sizeof(double))) return AIM_ERR_RANGE;
    for (int32_t i = 0; i < nd; ++i)
        if ((p->n < 64 && (det[i] >> p->n)) || (i && det[i] <= det[i-1]) ||
            !isfinite(in_r[i]) || !isfinite(in_i[i])) return AIM_ERR_ARG;
    double *zr = (double *)calloc(2u*(size_t)nd,sizeof(double));
    if (!zr) return AIM_ERR_NOMEM;
    double *zi = zr+nd;
    int32_t ne = -1, dimension = 0, rc = AIM_OK;
    for (int32_t i = 0; i < nd; ++i) {
        uint64_t mirror = 0u;
        int32_t two = 0, sign = 1, P = 1, count = 0;
        for (int32_t j = 0; j < p->n; j += 2) {
            const uint64_t occ = (det[i] >> j) & UINT64_C(3);
            if (!occ) continue;
            if (occ == 3u) {
                /* F exchanges both orbitals and contributes one intrinsic
                 * minus, hence det(F) = +1 for a filled pair. */
                mirror |= occ << j;
                count += 2;
            } else {
                ++count;
                const int32_t slot = occ == 1u ? j : j+1;
                mirror |= UINT64_C(1) << (slot^1);
                two += p->two_omega[slot];
                P *= p->parity[slot];
                if (occ == 2u) sign = -sign;
            }
        }
        if (ne < 0) ne = count;
        if (count != ne) { rc = AIM_ERR_ARG; break; }
        const int32_t j = axial_mask_index(nd,det,mirror);
        if (j < 0) { rc = AIM_ERR_UNSUPPORTED; break; }
        if ((parity && P != parity) || abs(two) != two_abs_omega) continue;
        if (two_abs_omega) {
            if ((row > 0 && two < 0) || (row < 0 && two > 0)) continue;
            const int32_t k = partner ? j : i;
            const int32_t phase = partner ? sign : 1;
            zr[k] = phase*in_r[i];
            zi[k] = phase*in_i[i];
            ++dimension;
        } else {
            /* Omega=0 implies even electron count and F^2=+1. */
            zr[i] = 0.5*(in_r[i]+row*sign*in_r[j]);
            zi[i] = 0.5*(in_i[i]+row*sign*in_i[j]);
            if (i < j || (i == j && row == sign)) ++dimension;
        }
    }
    if (rc == AIM_OK && !dimension) rc = AIM_ERR_UNSUPPORTED;
    if (rc == AIM_OK) {
        memcpy(out_r,zr,(size_t)nd*sizeof(double));
        memcpy(out_i,zi,(size_t)nd*sizeof(double));
        *rank = dimension;
    }
    free(zr);
    return rc;
}

/* A pair of unrelated roots from two radial copies can have identical
 * energy and pass both component projectors. Compare the partner
 * itself, allowing the independent overall sign of either eigenvector. */
AIM_INTERNAL int32_t aim_axial_ci_multiplet_check(
    const aim_axial_ci *s, int32_t n_member, const double *ci, const double *energy,
    const double *raw_weight, double tol, double *defect)
{
    if (defect) *defect = INFINITY;
    if (!s || !ci || !energy || !raw_weight || !(tol > 0.0 && tol <= 1e-6)) return AIM_ERR_ARG;
    if (n_member != (s->lambda ? 2 : 1)) return AIM_ERR_UNSUPPORTED;
    double worst = 0.0;
    for (int32_t j = 0; j < n_member; ++j) {
        if (!isfinite(energy[j]) || !isfinite(raw_weight[j]) || raw_weight[j] < 0.0) return AIM_ERR_ARG;
        if (raw_weight[j] != raw_weight[0]) return AIM_ERR_PRECISION;
        axial_residual(&worst,(energy[j]-energy[0])/fmax(1.0,fmax(fabs(energy[j]),fabs(energy[0]))));
    }
    const int32_t nd = s->nd;
    double *v = (double *)malloc((size_t)nd*sizeof(double));
    if (!v) return AIM_ERR_NOMEM;
    int32_t rc = AIM_OK;
    aim_axial_ci row = *s;
    for (int32_t j = 0; j < n_member && rc == AIM_OK; ++j) {
        if (s->lambda) row.reflection = j ? -1 : 1;
        const double *x = ci + (size_t)j*(size_t)nd;
        rc = aim_axial_ci_apply(&row,nd,1,x,v);
        if (rc != AIM_OK) break;
        double norm = 0.0, diff = 0.0, dot = 0.0;
        for (int32_t k = 0; k < nd; ++k) {
            norm += x[k]*x[k];
            diff += (v[k]-x[k])*(v[k]-x[k]);
            if (j) dot += ci[k]*x[k];
        }
        axial_residual(&worst,norm-1.0);
        axial_residual(&worst,sqrt(diff));
        axial_residual(&worst,dot);
    }
    if (rc == AIM_OK && s->lambda) {
        row.reflection = 1;
        rc = aim_axial_ci_partner(&row,nd,1,ci,v);
        if (rc == AIM_OK) {
            double minus = 0.0, plus = 0.0;
            for (int32_t k = 0; k < nd; ++k) {
                const double odd = ci[(size_t)nd+(size_t)k];
                minus += (v[k]-odd)*(v[k]-odd);
                plus += (v[k]+odd)*(v[k]+odd);
            }
            axial_residual(&worst,sqrt(fmin(minus,plus)));
        }
    }
    free(v);
    if (rc != AIM_OK) return rc;
    if (defect) *defect = worst;
    return worst <= tol ? AIM_OK : AIM_ERR_PRECISION;
}

/* Convert every real spatial index with Q, rotating the leading axis
 * to the end after each contraction. In this basis F and inversion
 * are diagonal. Each row of G has exactly one possible nonzero entry.
 * sum_slot G(slot) D = 0 characterizes all SO(2) rotations. */
static int32_t axial_tensor_check(
    const aim_axial_orbitals *p, int32_t first, int32_t n, const double *Q,
    int32_t order, const double *input, double *t, double *worst)
{
    int32_t length = 1;
    for (int32_t j = 0; j < order; ++j) {
        if (length > INT32_MAX / n) return AIM_ERR_RANGE;
        length *= n;
    }
    for (int32_t k = 0; k < length; ++k) if (!isfinite(input[k])) return AIM_ERR_ARG;
    const double *D = input;
    for (int32_t j = 0; j < order; ++j) {
        double *next = t + (j % 2 ? length : 0);
        int32_t rc = aim_dgemm(1,0,length/n,n,n,1.0,D,Q,0.0,next);
        if (rc != AIM_OK) return rc;
        D = next;
    }
    double scale = 0.0, error = 0.0;
    for (int32_t k = 0; k < length; ++k) {
        int32_t F = 1, P = 1, stride = 1;
        double derivative = 0.0;
        for (int32_t j = 0; j < order; ++j) {
            const int32_t idx = first + (k/stride)%n;
            F *= p->reflection[idx];
            P *= p->parity[idx];
            derivative -= p->lambda[idx]*p->reflection[idx]*D[k+(p->partner[idx]-idx)*stride];
            stride *= n;
        }
        axial_residual(&scale,D[k]);
        axial_residual(&error,derivative);
        if (F < 0 || P < 0) axial_residual(&error,2.0*D[k]);
    }
    axial_residual(worst,scale > 0.0 ? error/scale : error);
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_axial_rdm_check(
    const aim_axial_orbitals *p, int32_t first, int32_t n, const double *avg1, const double *avg2,
    double tol, double *defect)
{
    if (defect) *defect = INFINITY;
    if (!p || first < 0 || n < 1 || first > p->n_mo-n || !avg1 || !avg2 ||
        !(tol > 0.0 && tol <= 1e-6)) return AIM_ERR_ARG;
    if (n > 12) return AIM_ERR_RANGE;
    double Q[144];
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < p->n_mo; ++j)
            if ((j < first || j >= first+n) && p->space[first+i] == p->space[j]) return AIM_ERR_UNSUPPORTED;
        for (int32_t j = 0; j < n; ++j)
            Q[axial_at(i,j,n)] = p->Q[axial_at(first+i,first+j,p->n_mo)];
    }
    const size_t nn = (size_t)n*(size_t)n;
    if (nn > SIZE_MAX / (2u * nn * sizeof(double))) return AIM_ERR_RANGE;
    double *t = (double *)malloc(2u*nn*nn*sizeof(double));
    if (!t) return AIM_ERR_NOMEM;
    double worst = 0.0;
    int32_t rc = axial_tensor_check(p,first,n,Q,2,avg1,t,&worst);
    if (rc == AIM_OK) rc = axial_tensor_check(p,first,n,Q,4,avg2,t,&worst);
    free(t);
    if (rc != AIM_OK) return rc;
    if (defect) *defect = worst;
    return worst <= tol ? AIM_OK : AIM_ERR_PRECISION;
}
