/*
 * aim_pi_space.c - The pi space of a planar molecule as an explicit GASSCF partition
 *
 * A planar molecule has the mirror of its plane among the symmetries of its integrals, and its pi orbitals are the ones that are
 * odd under it. The rows of an RHF or ROHF seed are an arbitrary basis of its closed space (a rotation among the doubly occupied
 * rows is the same determinant), and the native Newton SCF leaves them in the basis that its occupied-virtual steps left, not in
 * energy order, the sigma and the pi orbitals interleaved. An explicit GAS partition draws its spaces by the position of the rows, so a window of rows around the Fermi level
 * is not the pi space (benzene: the pi orbital of a2u lies below the sigma orbitals of e2g). aim_wfn_place_pi_space rotates the
 * closed rows of the seed into the sigma rows and then the pi rows, each block in the basis of the Fock operator of the
 * determinant in ascending energy (the determinant, its density and its energy do not change), and reports how many of the
 * leading virtual orbitals of that operator are odd: those are the ones that the GASSCF solver completes the frame with. The
 * complete pi space is then the partition n_inactive = report.n_inactive with one GAS space of the pi electrons.
 *
 * Internal in 1.1.1; the entry is not part of the public interface.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

/* Parity of every basis function under the mirror x_axis -> 2 plane - x_axis: the powers of the axis coordinate of the primitive
 * terms of an AO, which has a parity only if all of them have the same one and its centre is in the plane. */
static int32_t aim_pi_ao_parity(const aim_wfn *w, int32_t axis, double plane, int8_t *par, int32_t *n_odd_out)
{
    int32_t n_odd = 0;
    if (!w->ao_term_off || !w->terms) return AIM_ERR_UNSUPPORTED;
    for (int32_t a = 0; a < w->nao; ++a) {
        int p = 0;
        const int32_t t0 = w->ao_term_off[a], t1 = w->ao_term_off[a + 1];
        if (t1 <= t0) return AIM_ERR_UNSUPPORTED;
        for (int32_t t = t0; t < t1; ++t) {
            const aim_prim_term *term = &w->terms[t];
            if (fabs(term->center[axis] - plane) > 1e-9) return AIM_ERR_UNSUPPORTED;
            const int tp = (term->exp_xyz[axis] & 1) ? -1 : 1;
            if (p == 0) p = tp;
            else if (p != tp) return AIM_ERR_UNSUPPORTED;
        }
        par[a] = (int8_t)p;
        if (p < 0) ++n_odd;
    }
    *n_odd_out = n_odd;
    return AIM_OK;
}

/* U = R (S P) R^T for the nr rows R [nr * nao] and the parity operator P = diag(par) of the basis: the matrix of the mirror in the
 * span of the rows (symmetrized, as it is symmetric to the rounding of the rows). */
static int32_t aim_pi_mirror_matrix(
    int32_t nr, const double *R, int32_t nao, const double *S, const int8_t *par, double *U_out)
{
    const size_t n = (size_t)nao;
    double *RS = (double *)malloc((size_t)nr * n * sizeof(double));
    if (!RS) return AIM_ERR_NOMEM;
    int32_t rc = aim_dgemm(0, 0, nr, nao, nao, 1.0, R, S, 0.0, RS);
    if (rc == AIM_OK) {
        for (int32_t i = 0; i < nr; ++i)
            for (size_t mu = 0; mu < n; ++mu) RS[(size_t)i * n + mu] *= (double)par[mu];
        rc = aim_dgemm(0, 1, nr, nr, nao, 1.0, RS, R, 0.0, U_out);
    }
    free(RS);
    if (rc != AIM_OK) return rc;
    for (int32_t i = 0; i < nr; ++i)
        for (int32_t j = i + 1; j < nr; ++j) {
            const double avg = 0.5 * (U_out[(size_t)i * (size_t)nr + (size_t)j] + U_out[(size_t)j * (size_t)nr + (size_t)i]);
            U_out[(size_t)i * (size_t)nr + (size_t)j] = avg;
            U_out[(size_t)j * (size_t)nr + (size_t)i] = avg;
        }
    return AIM_OK;
}

/* The rows R [k * nao] replaced by the eigenvectors of the Fock operator F in their span, in ascending energy; the energies are
 * returned in e_out [k]. */
static int32_t aim_pi_canonicalize_block(int32_t k, double *R, int32_t nao, const double *F, double *e_out)
{
    if (k < 1) return AIM_OK;
    const size_t kk = (size_t)k * (size_t)k;
    double *tmp = (double *)malloc((size_t)k * (size_t)nao * sizeof(double));
    double *fb = (double *)malloc(kk * sizeof(double));
    double *ev = (double *)malloc((size_t)k * sizeof(double));
    double *V = (double *)malloc(kk * sizeof(double));
    double *out = (double *)malloc((size_t)k * (size_t)nao * sizeof(double));
    int32_t rc = (tmp && fb && ev && V && out) ? AIM_OK : AIM_ERR_NOMEM;
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, k, nao, nao, 1.0, R, F, 0.0, tmp);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, k, k, nao, 1.0, tmp, R, 0.0, fb);
    if (rc == AIM_OK) {
        for (int32_t p = 0; p < k; ++p)
            for (int32_t q = p + 1; q < k; ++q) {
                const double avg = 0.5 * (fb[(size_t)p * (size_t)k + (size_t)q] + fb[(size_t)q * (size_t)k + (size_t)p]);
                fb[(size_t)p * (size_t)k + (size_t)q] = avg;
                fb[(size_t)q * (size_t)k + (size_t)p] = avg;
            }
        rc = aim_dsyev(k, fb, ev, V);
    }
    if (rc == AIM_OK) rc = aim_dgemm(1, 0, k, nao, k, 1.0, V, R, 0.0, out);
    if (rc == AIM_OK) {
        memcpy(R, out, (size_t)k * (size_t)nao * sizeof(double));
        if (e_out) memcpy(e_out, ev, (size_t)k * sizeof(double));
    }
    free(tmp); free(fb); free(ev); free(V); free(out);
    return rc;
}

/* a named refusal: the text goes to the report and to aim_last_error_detail */
static int32_t aim_pi_refuse(int32_t rc, aim_pi_space_report *rep, const char *text)
{
    aim_error_detail_set("%s", text);
    if (rep) snprintf(rep->detail, sizeof(rep->detail), "%s", text);
    return rc;
}

int32_t aim_wfn_place_pi_space(aim_ctx *ctx, aim_wfn *seed, int32_t axis, aim_pi_space_report *report_out)
{
    aim_pi_space_report rep;
    memset(&rep, 0, sizeof(rep));
    if (report_out) memset(report_out, 0, sizeof(*report_out));
    if (!ctx || !seed || axis < 0 || axis > 2) return AIM_ERR_ARG;
    aim_error_detail_clear();
    if (!seed->no_C || !seed->no_occ || seed->nao < 1 || seed->n_atoms < 3 || seed->mo_C_im || seed->wfx_is_spinor ||
        seed->n_edf || seed->pair_unavailable || !seed->xc_is_det_exchange || seed->xc_tier != AIM_XC_HF_EXCHANGE) {
        const int32_t rc = aim_pi_refuse(AIM_ERR_UNSUPPORTED, &rep,
            "pi space: the seed is not a real restricted or restricted-open-shell determinant of at least three centres");
        if (report_out) *report_out = rep;
        return rc;
    }
    const int32_t nao = seed->nao, n_no = seed->n_no;
    const size_t nn = (size_t)nao * (size_t)nao;
    int32_t n_closed = 0, n_open = 0;
    while (n_closed < n_no && fabs(seed->no_occ[n_closed] - 2.0) <= 1e-10) ++n_closed;
    for (int32_t i = n_closed; i < n_no; ++i) {
        const uint8_t spin = seed->no_spin ? seed->no_spin[i] : AIM_SPIN_ANY;
        if (fabs(seed->no_occ[i] - 1.0) > 1e-10 || spin != AIM_SPIN_ALPHA) {
            const int32_t rc = aim_pi_refuse(AIM_ERR_UNSUPPORTED, &rep,
                "pi space: the rows of the seed are not closed rows followed by singly occupied alpha rows");
            if (report_out) *report_out = rep;
            return rc;
        }
        ++n_open;
    }
    if (n_closed < 1 || seed->nelec < 2.0) {
        const int32_t rc = aim_pi_refuse(AIM_ERR_UNSUPPORTED, &rep, "pi space: the seed has no closed rows");
        if (report_out) *report_out = rep;
        return rc;
    }

    /* the plane of the nuclei, perpendicular to the axis */
    double plane = 0.0, spread = 0.0;
    for (int32_t a = 0; a < seed->n_atoms; ++a) plane += seed->atom_xyz[3 * (size_t)a + (size_t)axis];
    plane /= (double)seed->n_atoms;
    for (int32_t a = 0; a < seed->n_atoms; ++a)
        spread = fmax(spread, fabs(seed->atom_xyz[3 * (size_t)a + (size_t)axis] - plane));
    rep.plane_coordinate = plane;
    rep.plane_spread = spread;
    if (!(spread <= 1e-8)) {
        char text[200];
        snprintf(text, sizeof(text),
                 "pi space: the nuclei are not in one plane perpendicular to the axis (largest distance from it %.3e bohr, limit 1e-8)", spread);
        const int32_t rc = aim_pi_refuse(AIM_ERR_UNSUPPORTED, &rep, text);
        if (report_out) *report_out = rep;
        return rc;
    }

    int8_t *par = (int8_t *)malloc((size_t)nao * sizeof(int8_t));
    double *S = (double *)calloc(nn, sizeof(double));
    double *T = (double *)calloc(nn, sizeof(double));
    double *V = (double *)calloc(nn, sizeof(double));
    double *F = (double *)calloc(nn, sizeof(double));
    if (!par || !S || !T || !V || !F) {
        free(par); free(S); free(T); free(V); free(F);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = aim_pi_ao_parity(seed, axis, plane, par, &rep.n_pi_ao);
    if (rc != AIM_OK) {
        rc = aim_pi_refuse(rc, &rep, "pi space: a basis function has no definite parity under the mirror of the plane");
        if (report_out) *report_out = rep;
        free(par); free(S); free(T); free(V); free(F);
        return rc;
    }
    rc = aim_md_int1e(seed, S, T, V);

    /* the mirror in the span of the closed rows, and of the open ones */
    const size_t nc = (size_t)n_closed;
    double *Uc = (double *)malloc(nc * nc * sizeof(double));
    double *evc = (double *)malloc(nc * sizeof(double));
    double *Vc = (double *)malloc(nc * nc * sizeof(double));
    double *rows = (double *)malloc((size_t)n_closed * (size_t)nao * sizeof(double));
    double *e_sig = (double *)malloc(nc * sizeof(double));
    double *e_pi = (double *)malloc(nc * sizeof(double));
    if (!Uc || !evc || !Vc || !rows || !e_sig || !e_pi) rc = AIM_ERR_NOMEM;
    if (rc == AIM_OK) rc = aim_pi_mirror_matrix(n_closed, seed->no_C, nao, S, par, Uc);
    if (rc == AIM_OK) rc = aim_dsyev(n_closed, Uc, evc, Vc);
    int32_t n_pi_closed = 0;
    double leak = 0.0;
    if (rc == AIM_OK) {
        for (int32_t j = 0; j < n_closed; ++j) {
            if (evc[j] < 0.0) ++n_pi_closed;
            leak = fmax(leak, sqrt(fmax(0.0, 0.5 * (1.0 - fabs(evc[j])))));
        }
        rep.mirror_leak = leak;
        if (!(leak <= 1e-4)) {
            char text[200];
            snprintf(text, sizeof(text),
                     "pi space: the closed space of the seed is not invariant under the mirror (leak %.2e, limit 1e-4): "
                     "the determinant breaks the mirror; use the full-group determinant", leak);
            rc = aim_pi_refuse(AIM_ERR_UNSUPPORTED, &rep, text);
        }
    }
    double *Uo = NULL, *evo = NULL, *Vo = NULL;
    if (rc == AIM_OK && n_open > 0) {
        const size_t no = (size_t)n_open;
        Uo = (double *)malloc(no * no * sizeof(double));
        evo = (double *)malloc(no * sizeof(double));
        Vo = (double *)malloc(no * no * sizeof(double));
        if (!Uo || !evo || !Vo) rc = AIM_ERR_NOMEM;
        if (rc == AIM_OK) rc = aim_pi_mirror_matrix(n_open, seed->no_C + (size_t)n_closed * (size_t)nao, nao, S, par, Uo);
        if (rc == AIM_OK) rc = aim_dsyev(n_open, Uo, evo, Vo);
        if (rc == AIM_OK) {
            for (int32_t j = 0; j < n_open; ++j) {
                if (!(evo[j] <= -1.0 + 2e-8)) {
                    char text[200];
                    snprintf(text, sizeof(text),
                             "pi space: a singly occupied row is not odd under the mirror (eigenvalue %.6f): the open shell is not a pi shell", evo[j]);
                    rc = aim_pi_refuse(AIM_ERR_UNSUPPORTED, &rep, text);
                    break;
                }
            }
        }
    }

    /* the Fock operator of the determinant: F = h + J(D_alpha + D_beta) - (K_alpha + K_beta) / 2 */
    aim_ints *ints = NULL;
    double *D = NULL, *J = NULL, *K = NULL;
    if (rc == AIM_OK) {
        D = (double *)calloc(2u * nn, sizeof(double));
        J = (double *)calloc(2u * nn, sizeof(double));
        K = (double *)calloc(2u * nn, sizeof(double));
        ints = (seed->nelec >= 2.0) ? aim_ints_create(seed) : NULL;
        if (!D || !J || !K || !ints) rc = AIM_ERR_NOMEM;
    }
    if (rc == AIM_OK) {
        for (int32_t i = 0; i < n_no && rc == AIM_OK; ++i) {
            const double *ci = seed->no_C + (size_t)i * (size_t)nao;
            rc = aim_dger(nao, nao, 1.0, ci, ci, D, nao);
            if (rc == AIM_OK && i < n_closed) rc = aim_dger(nao, nao, 1.0, ci, ci, D + nn, nao);
        }
        if (rc == AIM_OK) rc = aim_ints_jk(ctx, ints, 2, D, AIM_INTS_TAU_DEFAULT, J, K, NULL);
        if (rc == AIM_OK)
            for (size_t u = 0; u < nn; ++u) F[u] = T[u] + V[u] + J[u] + J[nn + u] - 0.5 * (K[u] + K[nn + u]);
    }

    /* the rotated rows: sigma, then pi, each in the basis of F; the open rows are left as they are */
    int32_t n_sigma = 0;
    if (rc == AIM_OK) {
        n_sigma = n_closed - n_pi_closed;
        double *sig = rows;
        double *pi_rows = rows + (size_t)n_sigma * (size_t)nao;
        int32_t i_sig = 0, i_pi = 0;
        for (int32_t j = 0; j < n_closed && rc == AIM_OK; ++j) {
            double *dst = (evc[j] < 0.0) ? pi_rows + (size_t)(i_pi++) * (size_t)nao : sig + (size_t)(i_sig++) * (size_t)nao;
            memset(dst, 0, (size_t)nao * sizeof(double));
            for (int32_t i = 0; i < n_closed; ++i) {
                const double v = Vc[(size_t)i * nc + (size_t)j];
                rc = aim_daxpy(nao, v, seed->no_C + (size_t)i * (size_t)nao, dst);
                if (rc != AIM_OK) break;
            }
        }
        if (rc == AIM_OK) rc = aim_pi_canonicalize_block(n_sigma, sig, nao, F, e_sig);
        if (rc == AIM_OK) rc = aim_pi_canonicalize_block(n_pi_closed, pi_rows, nao, F, e_pi);
    }

    /* the leading virtual orbitals of F in the complement of the rows: the ones that the solver completes the frame with */
    int32_t n_lead = 0;
    double lumo_e = 0.0, lead_e[8];
    int32_t lead_odd[8];
    int32_t n_lead_rec = 0;
    if (rc == AIM_OK) {
        const size_t n = (size_t)nao;
        double *Sc = (double *)malloc(nn * sizeof(double));
        double *sev = (double *)malloc(n * sizeof(double));
        double *sU = (double *)malloc(nn * sizeof(double));
        double *B = (double *)calloc(nn, sizeof(double));     /* rows: S-orthonormal basis vectors of the whole space */
        double *O = (double *)malloc((size_t)n_no * n * sizeof(double));
        double *RS = (double *)malloc((size_t)n_no * n * sizeof(double));
        double *Gm = (double *)calloc(nn, sizeof(double));
        double *gev = (double *)malloc(n * sizeof(double));
        double *gV = (double *)malloc(nn * sizeof(double));
        double *FB = (double *)malloc(nn * sizeof(double));
        double *tmp = (double *)malloc(nn * sizeof(double));
        double *fev = (double *)malloc(n * sizeof(double));
        double *fV = (double *)malloc(nn * sizeof(double));
        double *E = (double *)malloc(nn * sizeof(double));
        double *Va = (double *)malloc(nn * sizeof(double));
        if (!Sc || !sev || !sU || !B || !O || !RS || !Gm || !gev || !gV || !FB || !tmp || !fev || !fV || !E || !Va) rc = AIM_ERR_NOMEM;
        int32_t m_b = 0;
        if (rc == AIM_OK) {
            /* the occupied rows in their final order */
            memcpy(Sc, S, nn * sizeof(double));
            rc = aim_dsyev(nao, Sc, sev, sU);
        }
        if (rc == AIM_OK) {
            const double s_max = sev[nao - 1] > 0.0 ? sev[nao - 1] : 1.0;
            for (int32_t k = 0; k < nao; ++k) {
                if (!(sev[k] > 1e-9 * s_max)) continue;
                const double inv = 1.0 / sqrt(sev[k]);
                for (int32_t mu = 0; mu < nao; ++mu) B[(size_t)m_b * n + (size_t)mu] = sU[(size_t)mu * n + (size_t)k] * inv;
                ++m_b;
            }
            /* the closed rows are now in rows[], the open ones in the seed: gather them */
            double *all = (double *)malloc((size_t)n_no * n * sizeof(double));
            if (!all) rc = AIM_ERR_NOMEM;
            if (rc == AIM_OK) {
                memcpy(all, rows, (size_t)n_closed * n * sizeof(double));
                if (n_open > 0) memcpy(all + (size_t)n_closed * n, seed->no_C + (size_t)n_closed * n, (size_t)n_open * n * sizeof(double));
                rc = aim_dgemm(0, 0, n_no, nao, nao, 1.0, all, S, 0.0, RS);
                if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_no, m_b, nao, 1.0, RS, B, 0.0, O);
            }
            free(all);
        }
        if (rc == AIM_OK) {
            /* the projector of the complement in the coordinates of B: 1 - O^T O */
            for (int32_t a = 0; a < m_b; ++a) Gm[(size_t)a * (size_t)m_b + (size_t)a] = 1.0;
            rc = aim_dgemm(1, 0, m_b, m_b, n_no, -1.0, O, O, 1.0, Gm);
        }
        if (rc == AIM_OK) rc = aim_dsyev(m_b, Gm, gev, gV);
        const int32_t n_v = m_b - n_no;
        if (rc == AIM_OK && n_v < 1) rc = AIM_ERR_UNSUPPORTED;
        if (rc == AIM_OK) {
            /* FB = B F B^T, restricted to the complement: Vc = the last n_v eigenvectors of the projector (eigenvalue 1) */
            rc = aim_dgemm(0, 0, m_b, nao, nao, 1.0, B, F, 0.0, tmp);
            if (rc == AIM_OK) rc = aim_dgemm(0, 1, m_b, m_b, nao, 1.0, tmp, B, 0.0, FB);
        }
        if (rc == AIM_OK) {
            double *Vcm = (double *)malloc((size_t)m_b * (size_t)n_v * sizeof(double));
            double *FV = (double *)malloc((size_t)m_b * (size_t)n_v * sizeof(double));
            double *Fc = (double *)malloc((size_t)n_v * (size_t)n_v * sizeof(double));
            if (!Vcm || !FV || !Fc) rc = AIM_ERR_NOMEM;
            if (rc == AIM_OK) {
                for (int32_t k = 0; k < m_b; ++k)
                    for (int32_t j = 0; j < n_v; ++j) Vcm[(size_t)k * (size_t)n_v + (size_t)j] = gV[(size_t)k * (size_t)m_b + (size_t)(n_no + j)];
                rc = aim_dgemm(0, 0, m_b, n_v, m_b, 1.0, FB, Vcm, 0.0, FV);
                if (rc == AIM_OK) rc = aim_dgemm(1, 0, n_v, n_v, m_b, 1.0, Vcm, FV, 0.0, Fc);
            }
            if (rc == AIM_OK) {
                for (int32_t p = 0; p < n_v; ++p)
                    for (int32_t q = p + 1; q < n_v; ++q) {
                        const double avg = 0.5 * (Fc[(size_t)p * (size_t)n_v + (size_t)q] + Fc[(size_t)q * (size_t)n_v + (size_t)p]);
                        Fc[(size_t)p * (size_t)n_v + (size_t)q] = avg;
                        Fc[(size_t)q * (size_t)n_v + (size_t)p] = avg;
                    }
                rc = aim_dsyev(n_v, Fc, fev, fV);
            }
            if (rc == AIM_OK) {
                /* AO vectors of the complement orbitals: v_j = B^T (Vcm fV[:, j]) */
                rc = aim_dgemm(0, 0, m_b, n_v, n_v, 1.0, Vcm, fV, 0.0, E);
            }
            if (rc == AIM_OK) {
                const int32_t n_check = n_v < 8 ? n_v : 8;
                int counting = 1;
                for (int32_t j = 0; j < n_check; ++j) {
                    double *v = Va;
                    memset(v, 0, n * sizeof(double));
                    for (int32_t k = 0; k < m_b; ++k) {
                        const double e = E[(size_t)k * (size_t)n_v + (size_t)j];
                        for (int32_t mu = 0; mu < nao; ++mu) v[mu] += e * B[(size_t)k * n + (size_t)mu];
                    }
                    double pj = 0.0;
                    for (int32_t mu = 0; mu < nao; ++mu) {
                        double sv = 0.0;
                        for (int32_t nu = 0; nu < nao; ++nu) sv += S[(size_t)mu * n + (size_t)nu] * (double)par[nu] * v[nu];
                        pj += v[mu] * sv;
                    }
                    lead_e[n_lead_rec] = fev[j];
                    lead_odd[n_lead_rec] = pj < -0.5 ? 1 : (pj > 0.5 ? 0 : -1);
                    ++n_lead_rec;
                    if (counting && pj < -0.5) ++n_lead;
                    else counting = 0;
                }
                lumo_e = fev[0];
            }
            free(Vcm); free(FV); free(Fc);
        }
        free(Sc); free(sev); free(sU); free(B); free(O); free(RS); free(Gm); free(gev); free(gV); free(FB); free(tmp); free(fev);
        free(fV); free(E); free(Va);
    }

    if (rc == AIM_OK) {
        /* the rows: sigma, pi, then the open rows as they were; the determinant is the same, and its exchange modes follow the rows */
        memcpy(seed->no_C, rows, (size_t)n_closed * (size_t)nao * sizeof(double));
        rc = aim_wfn_set_rhf_exchange_cumulant(seed);
    }
    if (rc == AIM_OK) {
        rep.n_inactive = n_sigma;
        rep.n_pi_closed = n_pi_closed;
        rep.n_pi_open = n_open;
        rep.n_pi_electrons = 2 * n_pi_closed + n_open;
        rep.n_pi_virtual_lead = n_lead;
        rep.lumo_energy_ha = lumo_e;
        rep.n_lead = n_lead_rec;
        for (int32_t j = 0; j < n_lead_rec; ++j) { rep.lead_energy_ha[j] = lead_e[j]; rep.lead_odd[j] = lead_odd[j]; }
        snprintf(rep.detail, sizeof(rep.detail),
                 "pi space: %d sigma rows, %d closed and %d open pi rows (%d pi electrons), %d of the leading virtual orbitals are pi; "
                 "mirror leak %.2e", (int)n_sigma, (int)n_pi_closed, (int)n_open, (int)rep.n_pi_electrons, (int)n_lead, leak);
    }
    if (report_out) *report_out = rep;
    aim_ints_destroy(ints);
    free(par); free(S); free(T); free(V); free(F); free(Uc); free(evc); free(Vc); free(rows); free(e_sig); free(e_pi);
    free(Uo); free(evo); free(Vo); free(D); free(J); free(K);
    return rc;
}

/* The closed rows of a seed in the basis of the Fock operator of its determinant, in ascending energy (the determinant, its density
 * and its energy do not change), with the exchange modes of the seed rebuilt from them. A frontier window of rows is then a window of
 * orbitals by energy, which is the partition of a molecule without a mirror that separates sigma from pi (the tub of [8]annulene);
 * a window must still be closed under the point group: it does not cut a degenerate set (the solver certifies that). */
int32_t aim_wfn_order_closed_rows(aim_ctx *ctx, aim_wfn *seed, int32_t *n_closed_out)
{
    if (n_closed_out) *n_closed_out = 0;
    if (!ctx || !seed) return AIM_ERR_ARG;
    aim_error_detail_clear();
    if (!seed->no_C || !seed->no_occ || seed->nao < 1 || seed->mo_C_im || seed->wfx_is_spinor || seed->n_edf ||
        seed->pair_unavailable || !seed->xc_is_det_exchange || seed->xc_tier != AIM_XC_HF_EXCHANGE || seed->nelec < 2.0) {
        return aim_pi_refuse(AIM_ERR_UNSUPPORTED, NULL,
                             "closed rows: the seed is not a real restricted or restricted-open-shell determinant");
    }
    const int32_t nao = seed->nao, n_no = seed->n_no;
    const size_t nn = (size_t)nao * (size_t)nao;
    int32_t n_closed = 0;
    while (n_closed < n_no && fabs(seed->no_occ[n_closed] - 2.0) <= 1e-10) ++n_closed;
    for (int32_t i = n_closed; i < n_no; ++i) {
        const uint8_t spin = seed->no_spin ? seed->no_spin[i] : AIM_SPIN_ANY;
        if (fabs(seed->no_occ[i] - 1.0) > 1e-10 || spin != AIM_SPIN_ALPHA)
            return aim_pi_refuse(AIM_ERR_UNSUPPORTED, NULL,
                                 "closed rows: the rows of the seed are not closed rows followed by singly occupied alpha rows");
    }
    double *S = (double *)calloc(nn, sizeof(double)), *T = (double *)calloc(nn, sizeof(double));
    double *V = (double *)calloc(nn, sizeof(double)), *F = (double *)calloc(nn, sizeof(double));
    double *D = (double *)calloc(2u * nn, sizeof(double)), *J = (double *)calloc(2u * nn, sizeof(double));
    double *K = (double *)calloc(2u * nn, sizeof(double));
    double *rows = (double *)malloc((size_t)(n_closed > 0 ? n_closed : 1) * (size_t)nao * sizeof(double));
    aim_ints *ints = aim_ints_create(seed);
    int32_t rc = (S && T && V && F && D && J && K && rows && ints) ? AIM_OK : AIM_ERR_NOMEM;
    if (rc == AIM_OK) rc = aim_md_int1e(seed, S, T, V);
    for (int32_t i = 0; i < n_no && rc == AIM_OK; ++i) {
        const double *ci = seed->no_C + (size_t)i * (size_t)nao;
        rc = aim_dger(nao, nao, 1.0, ci, ci, D, nao);
        if (rc == AIM_OK && i < n_closed) rc = aim_dger(nao, nao, 1.0, ci, ci, D + nn, nao);
    }
    if (rc == AIM_OK) rc = aim_ints_jk(ctx, ints, 2, D, AIM_INTS_TAU_DEFAULT, J, K, NULL);
    if (rc == AIM_OK) {
        for (size_t u = 0; u < nn; ++u) F[u] = T[u] + V[u] + J[u] + J[nn + u] - 0.5 * (K[u] + K[nn + u]);
        memcpy(rows, seed->no_C, (size_t)n_closed * (size_t)nao * sizeof(double));
        rc = aim_pi_canonicalize_block(n_closed, rows, nao, F, NULL);
    }
    if (rc == AIM_OK) {
        memcpy(seed->no_C, rows, (size_t)n_closed * (size_t)nao * sizeof(double));
        rc = aim_wfn_set_rhf_exchange_cumulant(seed);
    }
    if (rc == AIM_OK && n_closed_out) *n_closed_out = n_closed;
    aim_ints_destroy(ints);
    free(S); free(T); free(V); free(F); free(D); free(J); free(K); free(rows);
    return rc;
}
