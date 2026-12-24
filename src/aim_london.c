/*
 * aim_london.c -- London (GIAO) orbitals in a uniform magnetic field (CONVENTIONS.md Section 4.12)
 *
 * A basis function of a state with the London flag and a nonzero field B is g(r) exp(i k . r), g the Gaussian
 * primitive on the centre R, k = -(1/2) B x (R - O) (O: <Field Gauge Origin>, the origin of the frame without one). This
 * module holds what the evaluators of the density share: the test of a state, the phases, the complex jets of the basis
 * functions, the vector potential A(r) = (1/2) B x (r - O) of the kinetic energy of the mechanical momentum, and the
 * analytic overlap of the phased functions, with which the electron count and the orthonormality of a state are checked.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

/* the gauge origin O of the phases and of the vector potential */
static void aim_london_origin(const aim_wfn *wfn, double o[3])
{
    for (int a = 0; a < 3; ++a) o[a] = wfn->em_has_gauge_origin ? wfn->em_gauge_origin[a] : 0.0;
}

/* k = -(1/2) B x (R - O) of a function on the centre c */
static void aim_london_wavevector(const aim_wfn *wfn, const double o[3], const double *c, double k[3])
{
    const double dx = c[0] - o[0], dy = c[1] - o[1], dz = c[2] - o[2];
    const double *b = wfn->ext_bfield;
    k[0] = -0.5 * (b[1] * dz - b[2] * dy);
    k[1] = -0.5 * (b[2] * dx - b[0] * dz);
    k[2] = -0.5 * (b[0] * dy - b[1] * dx);
}

AIM_INTERNAL void aim_london_vector_potential(const aim_wfn *wfn, const double xyz[3], double a[3])
{
    double o[3];
    aim_london_origin(wfn, o);
    const double dx = xyz[0] - o[0], dy = xyz[1] - o[1], dz = xyz[2] - o[2];
    const double *b = wfn->ext_bfield;
    a[0] = 0.5 * (b[1] * dz - b[2] * dy);
    a[1] = 0.5 * (b[2] * dx - b[0] * dz);
    a[2] = 0.5 * (b[0] * dy - b[1] * dx);
}

/* the centre of basis function mu (its first term's), the gauge origin for one without terms (no phase, no value) */
static const double *aim_london_centre(const aim_wfn *wfn, int32_t mu, const double *origin)
{
    const int32_t t0 = wfn->ao_term_off[mu];
    return t0 < wfn->ao_term_off[mu + 1] ? wfn->terms[t0].center : origin;
}

static void aim_london_why(char *why, size_t cap, const char *text)
{
    if (why && cap > 0) (void)snprintf(why, cap, "%s", text);
}

AIM_INTERNAL int32_t aim_wfn_london_supported(const aim_wfn *wfn, char *why, size_t why_cap)
{
    if (why && why_cap > 0) why[0] = '\0';
    if (!wfn) return AIM_ERR_ARG;
    if (!aim_wfn_london_active(wfn)) return AIM_OK;
    if (!aim_all_finite(wfn->ext_bfield, 3) || !aim_all_finite(wfn->em_gauge_origin, 3)) {
        aim_london_why(why, why_cap, "the field or the gauge origin is not finite");
        return AIM_ERR_UNSUPPORTED;
    }
    if (wfn->n_edf > 0) {
        aim_london_why(why, why_cap, "an effective-core density has no phase factors");
        return AIM_ERR_UNSUPPORTED;
    }
    if (wfn->em_has_vec_potential || wfn->em_n_pulse_modes > 0) {
        aim_london_why(why, why_cap, "an explicit vector potential or a pulse changes the gauge that the phases belong to");
        return AIM_ERR_UNSUPPORTED;
    }
    if (wfn->nao <= 0 || !wfn->ao_term_off || !wfn->terms) return AIM_ERR_ARG;
    for (int32_t mu = 0; mu < wfn->nao; ++mu) {
        const int32_t t0 = wfn->ao_term_off[mu], t1 = wfn->ao_term_off[mu + 1];
        for (int32_t it = t0 + 1; it < t1; ++it) {
            for (int a = 0; a < 3; ++a) {
                if (fabs(wfn->terms[it].center[a] - wfn->terms[t0].center[a]) > 1e-10) {
                    aim_london_why(why, why_cap, "a basis function has terms on more than one centre");
                    return AIM_ERR_UNSUPPORTED;
                }
            }
        }
    }
    return AIM_OK;
}

/* -------------------------------------------------------------------------
 * Complex jets of the basis functions
 * ------------------------------------------------------------------------- */

/* d^a (g P) of one function for every component a to order, P = exp(i phi): the terms of the Leibniz sum
 * C(a, b) (i k)^(a - b) d^b g, with i^n by n mod 4, are collected before P is applied. g_j(c) = g_in[c * stride]. The
 * binomial table binom is (order + 1)^2 doubles. */
static void aim_london_leibniz(int32_t order, const double k[3], const double *g_in, size_t stride, const double *binom,
                               double c, double s, double *out_re, double *out_im, size_t out_stride)
{
    const size_t bs = (size_t)order + 1u;
    double kp[3][AIM_AO_JET_MAX_ORDER + 1];
    for (int ax = 0; ax < 3; ++ax) {
        kp[ax][0] = 1.0;
        for (int32_t n = 1; n <= order; ++n) kp[ax][n] = kp[ax][n - 1] * k[ax];
    }
    int32_t comp = 0;
    for (int32_t n = 0; n <= order; ++n) {
        for (int32_t lx = n; lx >= 0; --lx) {
            for (int32_t ly = n - lx; ly >= 0; --ly, ++comp) {
                const int32_t lz = n - lx - ly;
                double vr = 0.0, vi = 0.0;
                for (int32_t p = 0; p <= lx; ++p) {
                    for (int32_t q = 0; q <= ly; ++q) {
                        for (int32_t r = 0; r <= lz; ++r) {
                            const int32_t m = (lx - p) + (ly - q) + (lz - r);
                            const double w = binom[(size_t)lx * bs + (size_t)p] * binom[(size_t)ly * bs + (size_t)q] *
                                             binom[(size_t)lz * bs + (size_t)r] * kp[0][lx - p] * kp[1][ly - q] *
                                             kp[2][lz - r] * g_in[(size_t)AIM_AO_JET_INDEX(p, q, r) * stride];
                            switch (m & 3) {
                            case 0: vr += w; break;
                            case 1: vi += w; break;
                            case 2: vr -= w; break;
                            default: vi -= w; break;
                            }
                        }
                    }
                }
                out_re[(size_t)comp * out_stride] = vr * c - vi * s;
                out_im[(size_t)comp * out_stride] = vr * s + vi * c;
            }
        }
    }
}

AIM_INTERNAL int32_t aim_london_apply_jets(const aim_wfn *wfn, const double xyz[3], int32_t order, const double *ao,
                              double *ao_re, double *ao_im)
{
    if (!wfn || !xyz || !ao || !ao_re || !ao_im || order < 0 || order > AIM_AO_JET_MAX_ORDER) return AIM_ERR_ARG;
    const int32_t nao = wfn->nao;
    const size_t un = (size_t)nao;
    double o[3];
    aim_london_origin(wfn, o);

    double *binom = NULL;
    if (order > 2) {
        const size_t bs = (size_t)order + 1u;
        binom = (double *)malloc(bs * bs * sizeof(double));
        if (!binom) return AIM_ERR_NOMEM;
        for (size_t i = 0; i < bs; ++i) {
            for (size_t j = 0; j < bs; ++j) binom[i * bs + j] = 0.0;
            binom[i * bs] = 1.0;
            for (size_t j = 1; j <= i; ++j) binom[i * bs + j] = binom[(i - 1) * bs + (j - 1)] + (j < i ? binom[(i - 1) * bs + j] : 0.0);
        }
    }

    double k_prev[3] = {NAN, NAN, NAN}, c = 1.0, s = 0.0;
    for (int32_t mu = 0; mu < nao; ++mu) {
        double k[3];
        aim_london_wavevector(wfn, o, aim_london_centre(wfn, mu, o), k);
        if (k[0] != k_prev[0] || k[1] != k_prev[1] || k[2] != k_prev[2]) {
            const double phi = k[0] * xyz[0] + k[1] * xyz[1] + k[2] * xyz[2];
            c = cos(phi);
            s = sin(phi);
            k_prev[0] = k[0]; k_prev[1] = k[1]; k_prev[2] = k[2];
        }
        const double g = ao[mu];
        if (order <= 2) {
            ao_re[mu] = g * c;
            ao_im[mu] = g * s;
            if (order >= 1) {
                for (int a = 0; a < 3; ++a) {
                    const double ga = ao[(size_t)(1 + a) * un + (size_t)mu];
                    const double vi = k[a] * g;
                    ao_re[(size_t)(1 + a) * un + (size_t)mu] = ga * c - vi * s;
                    ao_im[(size_t)(1 + a) * un + (size_t)mu] = ga * s + vi * c;
                }
            }
            if (order >= 2) {
                static const int ia[6] = {0, 0, 0, 1, 1, 2};
                static const int ib[6] = {0, 1, 2, 1, 2, 2};
                for (int m = 0; m < 6; ++m) {
                    const int a = ia[m], b = ib[m];
                    const double gab = ao[(size_t)(4 + m) * un + (size_t)mu];
                    const double vr = gab - k[a] * k[b] * g;
                    const double vi = k[a] * ao[(size_t)(1 + b) * un + (size_t)mu] +
                                      k[b] * ao[(size_t)(1 + a) * un + (size_t)mu];
                    ao_re[(size_t)(4 + m) * un + (size_t)mu] = vr * c - vi * s;
                    ao_im[(size_t)(4 + m) * un + (size_t)mu] = vr * s + vi * c;
                }
            }
        } else {
            aim_london_leibniz(order, k, ao + mu, un, binom, c, s, ao_re + mu, ao_im + mu, un);
        }
    }
    free(binom);
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_london_jet_bounds(const aim_wfn *wfn, const double xyz[3], int32_t order, const double *g, const double *bv,
                              const double *ev, double *ba, double *ea)
{
    if (!wfn || !xyz || !g || !bv || !ev || !ba || !ea || order < 0 || order > AIM_AO_JET_MAX_ORDER) return AIM_ERR_ARG;
    const int32_t nao = wfn->nao;
    const size_t un = (size_t)nao, bs = (size_t)order + 1u;
    const double u = 0.5 * DBL_EPSILON;
    double *binom = (double *)malloc(bs * bs * sizeof(double));
    if (!binom) return AIM_ERR_NOMEM;
    for (size_t i = 0; i < bs; ++i) {
        for (size_t j = 0; j < bs; ++j) binom[i * bs + j] = 0.0;
        binom[i * bs] = 1.0;
        for (size_t j = 1; j <= i; ++j) binom[i * bs + j] = binom[(i - 1) * bs + (j - 1)] + (j < i ? binom[(i - 1) * bs + j] : 0.0);
    }
    double o[3];
    aim_london_origin(wfn, o);
    for (int32_t mu = 0; mu < nao; ++mu) {
        double k[3];
        aim_london_wavevector(wfn, o, aim_london_centre(wfn, mu, o), k);
        const double phi = fabs(k[0] * xyz[0]) + fabs(k[1] * xyz[1]) + fabs(k[2] * xyz[2]);
        double kp[3][AIM_AO_JET_MAX_ORDER + 1];
        for (int ax = 0; ax < 3; ++ax) {
            kp[ax][0] = 1.0;
            for (int32_t n = 1; n <= order; ++n) kp[ax][n] = kp[ax][n - 1] * fabs(k[ax]);
        }
        int32_t comp = 0;
        for (int32_t n = 0; n <= order; ++n) {
            for (int32_t lx = n; lx >= 0; --lx) {
                for (int32_t ly = n - lx; ly >= 0; --ly, ++comp) {
                    const int32_t lz = n - lx - ly;
                    double m = 0.0, b = 0.0, e = 0.0;
                    for (int32_t p = 0; p <= lx; ++p) {
                        for (int32_t q = 0; q <= ly; ++q) {
                            for (int32_t r = 0; r <= lz; ++r) {
                                const double w = binom[(size_t)lx * bs + (size_t)p] * binom[(size_t)ly * bs + (size_t)q] *
                                                 binom[(size_t)lz * bs + (size_t)r] * kp[0][lx - p] * kp[1][ly - q] *
                                                 kp[2][lz - r];
                                const size_t j = (size_t)AIM_AO_JET_INDEX(p, q, r) * un + (size_t)mu;
                                m += w * fabs(g[j]);
                                b += w * bv[j];
                                e += w * ev[j];
                            }
                        }
                    }
                    const double nt = (double)((lx + 1) * (ly + 1) * (lz + 1));
                    const size_t j = (size_t)comp * un + (size_t)mu;
                    ba[j] = b + u * m * (nt + 12.0 + 8.0 * phi);
                    ea[j] = e + u * m * (2.0 + phi);
                }
            }
        }
    }
    free(binom);
    return AIM_OK;
}

AIM_INTERNAL void aim_london_contract_mo_batch(int32_t count, int32_t nao, int32_t n_comp, const double *cr, const double *ci,
                                  const double *a_re, const double *a_im, double *out_re, double *out_im)
{
    double t[32 * 10];
    const int32_t n = count * n_comp;
    aim_density_contract_mo_batch(count, nao, n_comp, cr, a_re, out_re);
    aim_density_contract_mo_batch(count, nao, n_comp, cr, a_im, out_im);
    if (ci) {
        aim_density_contract_mo_batch(count, nao, n_comp, ci, a_im, t);
        for (int32_t q = 0; q < n; ++q) out_re[q] -= t[q];
        aim_density_contract_mo_batch(count, nao, n_comp, ci, a_re, t);
        for (int32_t q = 0; q < n; ++q) out_im[q] += t[q];
    }
}

/* -------------------------------------------------------------------------
 * The overlap of the phased functions
 * ------------------------------------------------------------------------- */

/* One axis of the integral of a product of two Cartesian primitives with a plane wave:
 *   int (x - A)^i (x - B)^j exp(-a (x - A)^2 - b (x - B)^2) exp(i q x) dx
 *     = sqrt(pi / p) exp(-q^2 / (4 p)) exp(i q P) sum_t E_t^{ij} (i q)^t,   p = a + b, P = (a A + b B) / p,
 * E_t^{ij} the McMurchie-Davidson coefficients of the product in Hermite Gaussians (E_0^{00} = exp(-a b (A - B)^2 / p)):
 * the Hermite function of order t integrates to (i q)^t times the Gaussian, since P enters only through exp(i q P). The
 * table e holds E^{ij}_t at ((i * (lj + 1) + j) * (li + lj + 1) + t). */
static void aim_london_axis(int32_t li, int32_t lj, double a, double b, double xa, double xb, double q, double *e,
                            double *re, double *im)
{
    const double p = a + b;
    const double xab = xa - xb;
    const double xpa = -b * xab / p, xpb = a * xab / p;
    const double inv2p = 0.5 / p;
    const size_t nt = (size_t)(li + lj + 1);
#define AIM_LONDON_E(i, j, t) e[(((size_t)(i) * (size_t)(lj + 1) + (size_t)(j)) * nt) + (size_t)(t)]
    for (int32_t i = 0; i <= li; ++i)
        for (int32_t j = 0; j <= lj; ++j)
            for (size_t t = 0; t < nt; ++t) AIM_LONDON_E(i, j, t) = 0.0;
    AIM_LONDON_E(0, 0, 0) = exp(-a * b * xab * xab / p);
    for (int32_t i = 0; i < li; ++i) {
        for (int32_t t = 0; t <= i + 1; ++t) {
            double v = 0.0;
            if (t <= i) v += xpa * AIM_LONDON_E(i, 0, t);
            if (t > 0) v += inv2p * AIM_LONDON_E(i, 0, t - 1);
            if (t + 1 <= i) v += (double)(t + 1) * AIM_LONDON_E(i, 0, t + 1);
            AIM_LONDON_E(i + 1, 0, t) = v;
        }
    }
    for (int32_t i = 0; i <= li; ++i) {
        for (int32_t j = 0; j < lj; ++j) {
            for (int32_t t = 0; t <= i + j + 1; ++t) {
                double v = 0.0;
                if (t <= i + j) v += xpb * AIM_LONDON_E(i, j, t);
                if (t > 0) v += inv2p * AIM_LONDON_E(i, j, t - 1);
                if (t + 1 <= i + j) v += (double)(t + 1) * AIM_LONDON_E(i, j, t + 1);
                AIM_LONDON_E(i, j + 1, t) = v;
            }
        }
    }
    double sr = 0.0, si = 0.0, pr = 1.0, pi = 0.0; /* (i q)^t */
    for (int32_t t = 0; t <= li + lj; ++t) {
        const double et = AIM_LONDON_E(li, lj, t);
        sr += et * pr;
        si += et * pi;
        const double nr = -q * pi, ni = q * pr;
        pr = nr;
        pi = ni;
    }
#undef AIM_LONDON_E
    const double pref = sqrt(AIM_PI / p) * exp(-q * q / (4.0 * p));
    const double ph = q * (a * xa + b * xb) / p;
    const double c = cos(ph), s = sin(ph);
    *re = pref * (sr * c - si * s);
    *im = pref * (sr * s + si * c);
}

AIM_INTERNAL int32_t aim_london_overlap(const aim_wfn *wfn, double *s_re, double *s_im)
{
    if (!wfn || !s_re || !s_im || wfn->nao <= 0 || !wfn->ao_term_off || !wfn->terms) return AIM_ERR_ARG;
    const int32_t nao = wfn->nao;
    const size_t un = (size_t)nao;
    int32_t lmax = 0;
    for (int32_t it = 0; it < wfn->ao_term_off[nao]; ++it) {
        for (int a = 0; a < 3; ++a) {
            if (wfn->terms[it].exp_xyz[a] > lmax) lmax = wfn->terms[it].exp_xyz[a];
        }
    }
    if (lmax > AIM_MAX_PRIM_L) return AIM_ERR_UNSUPPORTED;
    const size_t ntab = (size_t)(lmax + 1) * (size_t)(lmax + 1) * (size_t)(2 * lmax + 1);
    double *e = (double *)malloc(ntab * sizeof(double));
    if (!e) return AIM_ERR_NOMEM;
    double o[3];
    aim_london_origin(wfn, o);
    for (int32_t mu = 0; mu < nao; ++mu) {
        double k_mu[3];
        aim_london_wavevector(wfn, o, aim_london_centre(wfn, mu, o), k_mu);
        for (int32_t nu = mu; nu < nao; ++nu) {
            double k_nu[3];
            aim_london_wavevector(wfn, o, aim_london_centre(wfn, nu, o), k_nu);
            const double q[3] = {k_nu[0] - k_mu[0], k_nu[1] - k_mu[1], k_nu[2] - k_mu[2]};
            double sr = 0.0, si = 0.0;
            for (int32_t it = wfn->ao_term_off[mu]; it < wfn->ao_term_off[mu + 1]; ++it) {
                const aim_prim_term *t = &wfn->terms[it];
                for (int32_t iu = wfn->ao_term_off[nu]; iu < wfn->ao_term_off[nu + 1]; ++iu) {
                    const aim_prim_term *u = &wfn->terms[iu];
                    const double rab2 = (t->center[0] - u->center[0]) * (t->center[0] - u->center[0]) +
                                        (t->center[1] - u->center[1]) * (t->center[1] - u->center[1]) +
                                        (t->center[2] - u->center[2]) * (t->center[2] - u->center[2]);
                    if (t->alpha * u->alpha / (t->alpha + u->alpha) * rab2 > 700.0) continue;
                    double fr[3], fi[3];
                    for (int ax = 0; ax < 3; ++ax) {
                        aim_london_axis(t->exp_xyz[ax], u->exp_xyz[ax], t->alpha, u->alpha, t->center[ax], u->center[ax],
                                        q[ax], e, &fr[ax], &fi[ax]);
                    }
                    const double xr = fr[0] * fr[1] - fi[0] * fi[1], xi = fr[0] * fi[1] + fi[0] * fr[1];
                    const double w = t->weight * u->weight;
                    sr += w * (xr * fr[2] - xi * fi[2]);
                    si += w * (xr * fi[2] + xi * fr[2]);
                }
            }
            s_re[(size_t)mu * un + (size_t)nu] = sr;
            s_im[(size_t)mu * un + (size_t)nu] = si;
            s_re[(size_t)nu * un + (size_t)mu] = sr;
            s_im[(size_t)nu * un + (size_t)mu] = -si;
        }
    }
    free(e);
    return AIM_OK;
}

/* max |<psi_p|psi_q> - delta_pq| over the orbitals of one spin or of any (alpha and beta orbitals need not be orthogonal),
 * and the integral sum_p n_p <psi_p|psi_p> of the density, from the London overlap */
static int32_t aim_london_orbital_overlap(const aim_wfn *wfn, double *max_err_out, double *n_out)
{
    const int32_t nao = wfn->nao, nmo = wfn->n_no;
    const size_t un = (size_t)nao, um = (size_t)nmo;
    if (nmo <= 0 || !wfn->no_C || !wfn->no_occ) return AIM_ERR_ARG;
    double *s_re = (double *)malloc(un * un * sizeof(double));
    double *s_im = (double *)malloc(un * un * sizeof(double));
    double *t_re = (double *)malloc(um * un * sizeof(double));
    double *t_im = (double *)malloc(um * un * sizeof(double));
    double *m_re = (double *)malloc(um * um * sizeof(double));
    double *m_im = (double *)malloc(um * um * sizeof(double));
    int32_t rc = (s_re && s_im && t_re && t_im && m_re && m_im) ? AIM_OK : AIM_ERR_NOMEM;
    if (rc == AIM_OK) rc = aim_london_overlap(wfn, s_re, s_im);
    const double *cr = wfn->no_C, *ci = wfn->mo_C_im;
    /* T = conj(C) S: (cr - i ci)(sr + i si) = (cr sr + ci si) + i (cr si - ci sr), and M = T C^T */
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, nmo, nao, nao, 1.0, cr, s_re, 0.0, t_re);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, nmo, nao, nao, 1.0, cr, s_im, 0.0, t_im);
    if (rc == AIM_OK && ci) rc = aim_dgemm(0, 0, nmo, nao, nao, 1.0, ci, s_im, 1.0, t_re);
    if (rc == AIM_OK && ci) rc = aim_dgemm(0, 0, nmo, nao, nao, -1.0, ci, s_re, 1.0, t_im);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, nmo, nmo, nao, 1.0, t_re, cr, 0.0, m_re);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, nmo, nmo, nao, 1.0, t_im, cr, 0.0, m_im);
    if (rc == AIM_OK && ci) rc = aim_dgemm(0, 1, nmo, nmo, nao, -1.0, t_im, ci, 1.0, m_re);
    if (rc == AIM_OK && ci) rc = aim_dgemm(0, 1, nmo, nmo, nao, 1.0, t_re, ci, 1.0, m_im);
    if (rc == AIM_OK) {
        double n_int = 0.0, max_err = 0.0;
        for (int32_t p = 0; p < nmo; ++p) {
            n_int += wfn->no_occ[p] * m_re[(size_t)p * um + (size_t)p];
            for (int32_t q = 0; q <= p; ++q) {
                if (wfn->no_spin && wfn->no_spin[p] != AIM_SPIN_ANY && wfn->no_spin[q] != AIM_SPIN_ANY &&
                    wfn->no_spin[p] != wfn->no_spin[q]) continue;
                const double err = hypot(m_re[(size_t)p * um + (size_t)q] - (p == q ? 1.0 : 0.0),
                                         m_im[(size_t)p * um + (size_t)q]);
                if (!isfinite(err)) { rc = AIM_ERR_RANGE; break; }
                if (err > max_err) max_err = err;
            }
        }
        if (n_out) *n_out = n_int;
        if (max_err_out) *max_err_out = max_err;
    }
    free(s_re); free(s_im); free(t_re); free(t_im); free(m_re); free(m_im);
    return rc;
}

AIM_INTERNAL int32_t aim_wfn_london_refresh(aim_wfn *wfn, double *ortho_err_out)
{
    if (!wfn) return AIM_ERR_ARG;
    if (!aim_wfn_london_active(wfn)) {
        /* A state that was London and no longer is has an electron count that is that of the phased functions, not of
         * the field-free ones it now has: unknown, until a loader computes it again. Its pair density stays withheld. */
        if (strcmp(wfn->pair_unavailable_reason, AIM_LONDON_BIE_CODE) == 0) wfn->norm_known = 0;
        return AIM_OK;
    }
    /* The pair density of these orbitals is not evaluated: the Hermite tables of the pair machinery are those of real
     * Gaussians, and the exchange of orbitals with phases has none. What was built from the field-free overlap is
     * dropped, and the reason of this state comes first. */
    aim_wfn_mark_pair_unavailable(wfn);
    (void)snprintf(wfn->pair_unavailable_reason, sizeof(wfn->pair_unavailable_reason), "%s", AIM_LONDON_BIE_CODE);
    wfn->norm_known = 0;
    if (aim_wfn_london_supported(wfn, NULL, 0) != AIM_OK) return AIM_OK;
    double max_err = NAN, n_int = NAN;
    const int32_t rc = aim_london_orbital_overlap(wfn, &max_err, &n_int);
    if (rc == AIM_OK && isfinite(n_int)) {
        wfn->norm_n = n_int;
        wfn->norm_nelec = wfn->nelec;
        wfn->norm_known = 1;
    }
    if (ortho_err_out && rc == AIM_OK) *ortho_err_out = max_err;
    return (rc == AIM_ERR_NOMEM) ? rc : AIM_OK;
}

/* -------------------------------------------------------------------------
 * One-electron integrals of the phased functions: kinetic energy of the mechanical momentum, nuclear attraction, position
 * ------------------------------------------------------------------------- */

#define AIM_LONDON_MAXPOW 40

/* One axis of the integral of two Cartesian primitives, a plane wave and (g > 0) a third Gaussian about xc:
 *   J = int (x - xa)^i (x - xb)^j exp(-a (x - xa)^2 - b (x - xb)^2 - g (x - xc)^2) exp(i q x) dx.
 * The three Gaussians are one Gaussian of exponent p' about P' with the product constant K; (x - xa) = y + (P' - xa) with
 * y = x - P' turns the polynomials into a binomial sum of moments of exp(-p' y^2 + i q y), whose recursion is
 * mu_0 = 1, mu_1 = i q / (2 p'), mu_{m+1} = (i q / (2 p')) mu_m + m mu_{m-1} / (2 p'). */
static void aim_london_j1(int32_t i, int32_t j, double a, double xa, double b, double xb, double g, double xc, double q,
                          double *re, double *im)
{
    const double p = a + b, p1 = (a * xa + b * xb) / p;
    const double pp = p + g, px = g > 0.0 ? (p * p1 + g * xc) / pp : p1;
    const double k = exp(-a * b * (xa - xb) * (xa - xb) / p) * (g > 0.0 ? exp(-p * g * (p1 - xc) * (p1 - xc) / pp) : 1.0);
    const double da = px - xa, db = px - xb;
    double ca[AIM_LONDON_MAXPOW + 1], cb[AIM_LONDON_MAXPOW + 1], c[2 * AIM_LONDON_MAXPOW + 2];
    double bin[AIM_LONDON_MAXPOW + 1][AIM_LONDON_MAXPOW + 1];
    for (int32_t n = 0; n <= i + j; ++n) {
        bin[n][0] = 1.0;
        for (int32_t m = 1; m <= n; ++m) bin[n][m] = bin[n - 1][m - 1] + (m <= n - 1 ? bin[n - 1][m] : 0.0);
    }
    /* c_m = coefficients of y^m in (y + da)^i (y + db)^j */
    for (int32_t m = 0; m <= i; ++m) ca[m] = bin[i][m] * pow(da, (double)(i - m));
    for (int32_t m = 0; m <= j; ++m) cb[m] = bin[j][m] * pow(db, (double)(j - m));
    for (int32_t m = 0; m <= i + j; ++m) c[m] = 0.0;
    for (int32_t m1 = 0; m1 <= i; ++m1)
        for (int32_t m2 = 0; m2 <= j; ++m2) c[m1 + m2] += ca[m1] * cb[m2];
    /* moments */
    const double h = q / (2.0 * pp);
    double mr = 1.0, mi = 0.0, pr = 0.0, pi_ = 0.0; /* mu_m and mu_{m-1} */
    double sr = 0.0, si = 0.0;
    for (int32_t m = 0; m <= i + j; ++m) {
        sr += c[m] * mr;
        si += c[m] * mi;
        /* mu_{m+1} = i h mu_m + (m / (2 p')) mu_{m-1} */
        const double nr = -h * mi + (double)m / (2.0 * pp) * pr, ni = h * mr + (double)m / (2.0 * pp) * pi_;
        pr = mr; pi_ = mi;
        mr = nr; mi = ni;
    }
    const double pref = k * sqrt(AIM_PI / pp) * exp(-q * q / (4.0 * pp));
    const double ph = q * px, cs = cos(ph), sn = sin(ph);
    *re = pref * (sr * cs - si * sn);
    *im = pref * (sr * sn + si * cs);
}

/* a factor of an operator acting on a primitive: sum of coef * (powers shifted by shift) */
typedef struct aim_london_opterm {
    double re, im;
    int32_t shift[3];
} aim_london_opterm;

/* terms of  s_d i d/dx_a + b_a  on the primitive t, where b_a = (1/2)(B x (r - R))_a and the derivative term carries the factor
 * (sd_re + i sd_im): (+i) on the bra, (-i) on the ket */
static int32_t aim_london_pi_terms(const aim_prim_term *t, int axis, double sd_im, const double *bfield, aim_london_opterm *out)
{
    int32_t n = 0;
    if (t->exp_xyz[axis] > 0) {
        out[n].re = 0.0; out[n].im = sd_im * (double)t->exp_xyz[axis];
        out[n].shift[0] = out[n].shift[1] = out[n].shift[2] = 0; out[n].shift[axis] = -1; ++n;
    }
    out[n].re = 0.0; out[n].im = sd_im * (-2.0 * t->alpha);
    out[n].shift[0] = out[n].shift[1] = out[n].shift[2] = 0; out[n].shift[axis] = +1; ++n;
    /* (B x rho)_a = eps_{abc} B_b rho_c: for a: (b, c) = (a+1, a+2) with +, (a+2, a+1) with - (cyclic) */
    const int b1 = (axis + 1) % 3, c1 = (axis + 2) % 3;
    if (bfield[b1] != 0.0) {
        out[n].re = 0.5 * bfield[b1]; out[n].im = 0.0;
        out[n].shift[0] = out[n].shift[1] = out[n].shift[2] = 0; out[n].shift[c1] = +1; ++n;
    }
    if (bfield[c1] != 0.0) {
        out[n].re = -0.5 * bfield[c1]; out[n].im = 0.0;
        out[n].shift[0] = out[n].shift[1] = out[n].shift[2] = 0; out[n].shift[b1] = +1; ++n;
    }
    return n;
}

/* integral of the product of the primitive t with its powers shifted by st, the primitive u shifted by su, the plane wave
 * exp(i q.r) and, if g > 0, exp(-g |r - C|^2); weights are not applied */
static void aim_london_prim_pair(const aim_prim_term *t, const int32_t st[3], const aim_prim_term *u, const int32_t su[3],
                                 const double q[3], double g, const double c[3], double *re, double *im)
{
    double fr[3], fi[3];
    for (int ax = 0; ax < 3; ++ax) {
        const int32_t i = t->exp_xyz[ax] + st[ax], j = u->exp_xyz[ax] + su[ax];
        if (i < 0 || j < 0) { fr[0] = fr[1] = fr[2] = fi[0] = fi[1] = fi[2] = 0.0; break; }
        aim_london_j1(i, j, t->alpha, t->center[ax], u->alpha, u->center[ax], g, c ? c[ax] : 0.0, q[ax], &fr[ax], &fi[ax]);
    }
    const double xr = fr[0] * fr[1] - fi[0] * fi[1], xi = fr[0] * fi[1] + fi[0] * fr[1];
    *re = xr * fr[2] - xi * fi[2];
    *im = xr * fi[2] + xi * fr[2];
}

/* The s-integral of the Coulomb kernel, 1/r = (2 / sqrt(pi)) int_0^inf exp(-s^2 r^2) ds, in the variable s = s0 t / (1 - t):
 * the integrand decays as s^-3, so it vanishes linearly at t = 1. It is integrated by the adaptive engine of aim_quad.c
 * (error-controlled panels); the split points only seed the first panels. */
static const double aim_london_s_splits[9] = {0.1, 0.25, 0.45, 0.65, 0.8, 0.9, 0.95, 0.98, 0.995};

typedef struct aim_london_s_integrand {
    const aim_prim_term *t, *u;
    double q[3], s0, centre[3];
} aim_london_s_integrand;

static int32_t aim_london_s_eval(double tt, double *f_out, void *user)
{
    const aim_london_s_integrand *c = (const aim_london_s_integrand *)user;
    const double s = c->s0 * tt / (1.0 - tt), ds = c->s0 / ((1.0 - tt) * (1.0 - tt));
    const int32_t zero[3] = {0, 0, 0};
    double jr, ji;
    aim_london_prim_pair(c->t, zero, c->u, zero, c->q, s * s, c->centre, &jr, &ji);
    f_out[0] = ds * jr;
    f_out[1] = ds * ji;
    return isfinite(f_out[0]) && isfinite(f_out[1]) ? AIM_OK : AIM_ERR_RANGE;
}

AIM_INTERNAL int32_t aim_london_one_electron(const aim_ctx *ctx, const aim_wfn *wfn, const double dipole_origin[3],
                                             double *t_re, double *t_im, double *v_re, double *v_im,
                                             double *d_re, double *d_im)
{
    if (!ctx || !wfn || !aim_wfn_london_active(wfn) || wfn->nao <= 0 || !wfn->ao_term_off || !wfn->terms || !dipole_origin)
        return AIM_ERR_ARG;
    const int32_t nao = wfn->nao;
    const size_t un = (size_t)nao, n2 = un * un;
    for (int32_t it = 0; it < wfn->ao_term_off[nao]; ++it)
        for (int a = 0; a < 3; ++a)
            if (wfn->terms[it].exp_xyz[a] > 12) return AIM_ERR_UNSUPPORTED;
    double o[3];
    aim_london_origin(wfn, o);
    const double *bf = wfn->ext_bfield;
    int32_t n_nuc = 0;
    for (int32_t a = 0; a < wfn->n_atoms; ++a) if (wfn->atomic_Z[a] != 0.0) ++n_nuc;
    for (int32_t mu = 0; mu < nao; ++mu) {
        double k_mu[3];
        aim_london_wavevector(wfn, o, aim_london_centre(wfn, mu, o), k_mu);
        for (int32_t nu = mu; nu < nao; ++nu) {
            double k_nu[3];
            aim_london_wavevector(wfn, o, aim_london_centre(wfn, nu, o), k_nu);
            const double q[3] = {k_nu[0] - k_mu[0], k_nu[1] - k_mu[1], k_nu[2] - k_mu[2]};
            double tr = 0.0, ti = 0.0, vr = 0.0, vi = 0.0, dr[3] = {0, 0, 0}, di[3] = {0, 0, 0};
            const int32_t zero[3] = {0, 0, 0};
            for (int32_t it = wfn->ao_term_off[mu]; it < wfn->ao_term_off[mu + 1]; ++it) {
                const aim_prim_term *t = &wfn->terms[it];
                for (int32_t iu = wfn->ao_term_off[nu]; iu < wfn->ao_term_off[nu + 1]; ++iu) {
                    const aim_prim_term *u = &wfn->terms[iu];
                    const double w = t->weight * u->weight;
                    const double rab2 = (t->center[0] - u->center[0]) * (t->center[0] - u->center[0]) +
                                        (t->center[1] - u->center[1]) * (t->center[1] - u->center[1]) +
                                        (t->center[2] - u->center[2]) * (t->center[2] - u->center[2]);
                    if (t->alpha * u->alpha / (t->alpha + u->alpha) * rab2 > 700.0) continue;
                    /* kinetic energy: (1/2) sum_a (bra: +i d_a + b^mu_a)(ket: -i d_a + b^nu_a) */
                    if (t_re) {
                        for (int ax = 0; ax < 3; ++ax) {
                            aim_london_opterm bra[4], ket[4];
                            const int32_t nb = aim_london_pi_terms(t, ax, +1.0, bf, bra);
                            const int32_t nk = aim_london_pi_terms(u, ax, -1.0, bf, ket);
                            for (int32_t x = 0; x < nb; ++x)
                                for (int32_t y = 0; y < nk; ++y) {
                                    double jr, ji;
                                    aim_london_prim_pair(t, bra[x].shift, u, ket[y].shift, q, 0.0, NULL, &jr, &ji);
                                    const double cr = bra[x].re * ket[y].re - bra[x].im * ket[y].im;
                                    const double ci = bra[x].re * ket[y].im + bra[x].im * ket[y].re;
                                    tr += 0.5 * w * (cr * jr - ci * ji);
                                    ti += 0.5 * w * (cr * ji + ci * jr);
                                }
                        }
                    }
                    /* position relative to the origin: (x_a - O_a) = (x_a - B_a) + (B_a - O_a) on the ket */
                    if (d_re) {
                        double sr, si;
                        aim_london_prim_pair(t, zero, u, zero, q, 0.0, NULL, &sr, &si);
                        for (int ax = 0; ax < 3; ++ax) {
                            int32_t su[3] = {0, 0, 0};
                            su[ax] = 1;
                            double jr, ji;
                            aim_london_prim_pair(t, zero, u, su, q, 0.0, NULL, &jr, &ji);
                            const double off = u->center[ax] - dipole_origin[ax];
                            dr[ax] += w * (jr + off * sr);
                            di[ax] += w * (ji + off * si);
                        }
                    }
                    /* nuclear attraction: -Z (2/sqrt(pi)) int ds prod_ax J(s^2), the s-integral adaptive and error-controlled */
                    if (v_re && n_nuc > 0) {
                        aim_london_s_integrand fn;
                        fn.t = t;
                        fn.u = u;
                        memcpy(fn.q, q, sizeof(fn.q));
                        fn.s0 = sqrt(t->alpha + u->alpha);
                        for (int32_t a = 0; a < wfn->n_atoms; ++a) {
                            const double za = wfn->atomic_Z[a];
                            if (za == 0.0) continue;
                            const double zeta = aim_wfn_nuclear_zeta(wfn, a);
                            const double tcap = zeta > 0.0 ? sqrt(zeta) / (sqrt(zeta) + fn.s0) : 1.0;
                            double splits[9];
                            for (int k = 0; k < 9; ++k) splits[k] = tcap * aim_london_s_splits[k];
                            aim_quad_1d_opts qo;
                            memset(&qo, 0, sizeof(qo));
                            qo.abs_tol = 1e-14;
                            qo.rel_tol = 1e-12;
                            qo.max_panels = 4096;
                            qo.max_depth = 40;
                            qo.high_order = 1;
                            qo.n_splits = 9;
                            qo.splits = splits;
                            memcpy(fn.centre, &wfn->atom_xyz[3 * (size_t)a], sizeof(fn.centre));
                            double acc[2] = {0.0, 0.0};
                            aim_quad_1d_report qr;
                            const int32_t qrc = aim_quad_1d_vec(ctx, 0.0, tcap, 2, aim_london_s_eval, &fn, &qo, acc, &qr);
                            if (qrc != AIM_OK) return qrc;
                            if (qr.unconverged != 0) return AIM_ERR_CONVERGE;
                            vr -= w * za * (2.0 / sqrt(AIM_PI)) * acc[0];
                            vi -= w * za * (2.0 / sqrt(AIM_PI)) * acc[1];
                        }
                    }
                }
            }
            const size_t mn = (size_t)mu * un + (size_t)nu, nm = (size_t)nu * un + (size_t)mu;
            if (t_re) { t_re[mn] = tr; t_im[mn] = ti; t_re[nm] = tr; t_im[nm] = -ti; }
            if (v_re) { v_re[mn] = vr; v_im[mn] = vi; v_re[nm] = vr; v_im[nm] = -vi; }
            if (d_re)
                for (int ax = 0; ax < 3; ++ax) {
                    d_re[(size_t)ax * n2 + mn] = dr[ax]; d_im[(size_t)ax * n2 + mn] = di[ax];
                    d_re[(size_t)ax * n2 + nm] = dr[ax]; d_im[(size_t)ax * n2 + nm] = -di[ax];
                }
        }
    }
    return AIM_OK;
}
