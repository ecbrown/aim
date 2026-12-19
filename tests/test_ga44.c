/*
 * test_ga44.c -- The G(4,4,0) algebra: the metric signature, the null conformal Witt pair and virial bivector, the
 * dyadic to Witt bivector bijection and its commutator, the Faraday stress sandwich, the origin-covariant dipole,
 * the MTH polar spinor at the Klein horizon, the Compton erf-Maxwell potential and the Furry POVM; and a sector
 * plugin loaded at run time (not in the hosted build).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>

/* A sparse multivector with `terms` nonzero blades at deterministic places */
static void sparse_mv(aim_mv44 *m, unsigned seed, int terms)
{
    aim_mv44_zero(m);
    unsigned x = seed * 2654435761u + 12345u;
    for (int t = 0; t < terms; ++t) {
        x = x * 1664525u + 1013904223u;
        const unsigned mask = (x >> 12) % AIM_GA44_DIM;
        m->c[mask] += 0.3 * (double)((int)((x >> 5) % 19) - 9) + 0.07 * (double)t;
    }
}

static double mv_max_diff(const aim_mv44 *a, const aim_mv44 *b)
{
    double d = 0.0;
    for (int i = 0; i < AIM_GA44_DIM; ++i) d = fmax(d, fabs(a->c[i] - b->c[i]));
    return d;
}

static int popcount8(unsigned v)
{
    int n = 0;
    for (; v != 0u; v >>= 1u) n += (int)(v & 1u);
    return n;
}

/* The constructors and products of the G(4,4,0) multivector algebra that the Witt-pair and Faraday checks below do not
 * call: zero, scalar, blade, wedge, left contraction, reverse. Each against what the algebra says, not against another
 * call of the same code: the generators square to the signature, distinct ones anticommute, a vector product is its
 * scalar and bivector parts, the left contraction of a vector on a bivector is the textbook (u.v) w - (u.w) v, the
 * reverse is an anti-automorphism of the geometric product, and the wedge is associative. */
static int check_mv44_algebra(void)
{
    int32_t sig[8];
    aim_mv44 a, b, c, d, e;
    if (aim_ga44_metric_sig(sig) != AIM_OK) return 0;

    /* zero, scalar, blade: they overwrite the whole multivector */
    for (int i = 0; i < AIM_GA44_DIM; ++i) a.c[i] = 7.0;
    aim_mv44_zero(&a);
    for (int i = 0; i < AIM_GA44_DIM; ++i) if (a.c[i] != 0.0) { fprintf(stderr, "FAIL: aim_mv44_zero left a component\n"); return 0; }
    for (int i = 0; i < AIM_GA44_DIM; ++i) a.c[i] = 7.0;
    aim_mv44_scalar(2.5, &a);
    for (int i = 0; i < AIM_GA44_DIM; ++i)
        if (a.c[i] != (i == 0 ? 2.5 : 0.0)) { fprintf(stderr, "FAIL: aim_mv44_scalar at %d\n", i); return 0; }
    aim_mv44_zero(NULL); /* nothing to write: no crash */
    aim_mv44_scalar(1.0, NULL);
    for (int i = 0; i < AIM_GA44_DIM; ++i) a.c[i] = 7.0;
    if (aim_mv44_blade(0x96u, -1.5, &a) != AIM_OK) return 0;
    for (int i = 0; i < AIM_GA44_DIM; ++i)
        if (a.c[i] != (i == 0x96 ? -1.5 : 0.0)) { fprintf(stderr, "FAIL: aim_mv44_blade at %d\n", i); return 0; }
    if (aim_mv44_blade(255u, 1.0, &a) != AIM_OK || a.c[255] != 1.0 || aim_mv44_blade(256u, 1.0, &a) != AIM_ERR_ARG ||
        aim_mv44_blade(0u, 1.0, NULL) != AIM_ERR_ARG) {
        fprintf(stderr, "FAIL: aim_mv44_blade accepted a blade past 255 or a missing output\n");
        return 0;
    }

    /* generators: e_i e_i = sig_i, e_i e_j = - e_j e_i, e_i ^ e_j = + (e_i e_j) for i < j and e_i ^ e_i = 0 */
    for (int i = 0; i < 8; ++i) {
        for (int j = 0; j < 8; ++j) {
            aim_mv44_blade(1u << i, 1.0, &a);
            aim_mv44_blade(1u << j, 1.0, &b);
            aim_mv44_gp(&a, &b, &c);
            aim_mv44_gp(&b, &a, &d);
            aim_mv44_wedge(&a, &b, &e);
            if (i == j) {
                aim_mv44 want;
                aim_mv44_scalar((double)sig[i], &want);
                aim_mv44_zero(&d);
                if (mv_max_diff(&c, &want) != 0.0 || mv_max_diff(&e, &d) != 0.0) {
                    fprintf(stderr, "FAIL: generator %d squares to %d, or e ^ e is not 0\n", i, (int)sig[i]);
                    return 0;
                }
            } else {
                aim_mv44 want;
                aim_mv44_blade((1u << i) | (1u << j), i < j ? 1.0 : -1.0, &want);
                for (int k = 0; k < AIM_GA44_DIM; ++k) d.c[k] = -d.c[k];
                if (mv_max_diff(&c, &want) != 0.0 || mv_max_diff(&c, &d) != 0.0 || mv_max_diff(&e, &want) != 0.0) {
                    fprintf(stderr, "FAIL: e_%d e_%d is not minus e_%d e_%d, or the wedge of two generators is not their product\n",
                            i, j, j, i);
                    return 0;
                }
            }
        }
    }

    /* two vectors: u v = u.v + u ^ v, the scalar part with the metric, the bivector part the wedge */
    aim_mv44 u, v, w, uv, uw, vw;
    aim_mv44_zero(&u);
    aim_mv44_zero(&v);
    aim_mv44_zero(&w);
    for (int i = 0; i < 8; ++i) {
        u.c[1u << i] = 0.4 + 0.15 * (double)i;
        v.c[1u << i] = 0.9 - 0.2 * (double)i + 0.01 * (double)(i * i);
        w.c[1u << i] = -0.5 + 0.1 * (double)(i * (i - 3));
    }
    double u_dot_v = 0.0, u_dot_w = 0.0;
    for (int i = 0; i < 8; ++i) {
        u_dot_v += (double)sig[i] * u.c[1u << i] * v.c[1u << i];
        u_dot_w += (double)sig[i] * u.c[1u << i] * w.c[1u << i];
    }
    aim_mv44_gp(&u, &v, &uv);
    aim_mv44_wedge(&u, &v, &vw); /* reuse vw as u ^ v here */
    for (int m = 0; m < AIM_GA44_DIM; ++m) {
        const int grade = popcount8((unsigned)m);
        const double want = m == 0 ? u_dot_v : (grade == 2 ? vw.c[m] : 0.0);
        if (fabs(uv.c[m] - want) > 1e-14) { fprintf(stderr, "FAIL: u v is not u.v + u ^ v at blade %d\n", m); return 0; }
    }
    for (int i = 0; i < 8; ++i)
        for (int j = i + 1; j < 8; ++j)
            if (fabs(vw.c[(1u << i) | (1u << j)] - (u.c[1u << i] * v.c[1u << j] - u.c[1u << j] * v.c[1u << i])) > 1e-14) {
                fprintf(stderr, "FAIL: wedge of two vectors is not the determinant of their components (%d,%d)\n", i, j);
                return 0;
            }
    aim_mv44_wedge(&u, &u, &a);
    aim_mv44_zero(&b);
    if (mv_max_diff(&a, &b) > 1e-15) { fprintf(stderr, "FAIL: u ^ u is not 0\n"); return 0; }

    /* left contraction: u _| v = u.v; u _| (v ^ w) = (u.v) w - (u.w) v; scalar _| X = s X; a higher grade on a lower is 0 */
    aim_mv44_lcontract(&u, &v, &a);
    aim_mv44_scalar(u_dot_v, &b);
    if (mv_max_diff(&a, &b) > 1e-14) { fprintf(stderr, "FAIL: u _| v is not the inner product\n"); return 0; }
    aim_mv44_wedge(&v, &w, &vw);
    aim_mv44_lcontract(&u, &vw, &a);
    for (int m = 0; m < AIM_GA44_DIM; ++m) {
        const double want = u_dot_v * w.c[m] - u_dot_w * v.c[m];
        if (fabs(a.c[m] - want) > 1e-13) { fprintf(stderr, "FAIL: u _| (v ^ w) differs from (u.v) w - (u.w) v at %d\n", m); return 0; }
    }
    aim_mv44_lcontract(&vw, &u, &a);
    aim_mv44_zero(&b);
    if (mv_max_diff(&a, &b) != 0.0) { fprintf(stderr, "FAIL: a bivector contracted on a vector is not 0\n"); return 0; }
    sparse_mv(&c, 3u, 9);
    aim_mv44_scalar(-1.75, &a);
    aim_mv44_lcontract(&a, &c, &d);
    for (int m = 0; m < AIM_GA44_DIM; ++m)
        if (fabs(d.c[m] + 1.75 * c.c[m]) > 1e-15) { fprintf(stderr, "FAIL: scalar _| X is not s X\n"); return 0; }

    /* the wedge is associative and may write over an input */
    sparse_mv(&a, 11u, 10);
    sparse_mv(&b, 12u, 10);
    sparse_mv(&c, 13u, 10);
    aim_mv44_wedge(&a, &b, &d);
    aim_mv44_wedge(&d, &c, &e);
    aim_mv44_wedge(&b, &c, &d);
    aim_mv44_wedge(&a, &d, &uw);
    if (mv_max_diff(&e, &uw) > 1e-12) { fprintf(stderr, "FAIL: the wedge is not associative\n"); return 0; }
    aim_mv44_wedge(&a, &b, &d);
    aim_mv44 inplace = a;
    aim_mv44_wedge(&inplace, &b, &inplace);
    if (mv_max_diff(&inplace, &d) != 0.0) { fprintf(stderr, "FAIL: wedge written over its first input\n"); return 0; }

    /* reverse: the grade sign (+ + - - + + - - +), an involution, and an anti-automorphism of the geometric product */
    for (unsigned m = 0; m < AIM_GA44_DIM; ++m) {
        aim_mv44_blade(m, 1.0, &a);
        aim_mv44_reverse(&a, &b);
        const int g = popcount8(m);
        const double sign = ((g * (g - 1) / 2) & 1) ? -1.0 : 1.0;
        if (b.c[m] != sign) { fprintf(stderr, "FAIL: reverse of blade %u (grade %d)\n", m, g); return 0; }
    }
    sparse_mv(&a, 21u, 10);
    sparse_mv(&b, 22u, 10);
    aim_mv44_reverse(&a, &c);
    aim_mv44_reverse(&c, &d);
    if (mv_max_diff(&a, &d) != 0.0) { fprintf(stderr, "FAIL: reverse is not an involution\n"); return 0; }
    aim_mv44_gp(&a, &b, &c);
    aim_mv44_reverse(&c, &d);             /* rev(a b) */
    aim_mv44_reverse(&a, &uv);
    aim_mv44_reverse(&b, &uw);
    aim_mv44_gp(&uw, &uv, &e);            /* rev(b) rev(a) */
    if (mv_max_diff(&d, &e) > 1e-11 * (1.0 + mv_max_diff(&d, &uv))) { fprintf(stderr, "FAIL: rev(a b) is not rev(b) rev(a)\n"); return 0; }

    /* a missing input or output is refused by every product */
    if (aim_mv44_wedge(NULL, &b, &c) != AIM_ERR_ARG || aim_mv44_wedge(&a, NULL, &c) != AIM_ERR_ARG ||
        aim_mv44_wedge(&a, &b, NULL) != AIM_ERR_ARG || aim_mv44_lcontract(NULL, &b, &c) != AIM_ERR_ARG ||
        aim_mv44_lcontract(&a, NULL, &c) != AIM_ERR_ARG || aim_mv44_lcontract(&a, &b, NULL) != AIM_ERR_ARG ||
        aim_mv44_reverse(NULL, &c) != AIM_ERR_ARG || aim_mv44_reverse(&a, NULL) != AIM_ERR_ARG) {
        fprintf(stderr, "FAIL: wedge, left contraction or reverse accepted a missing pointer\n");
        return 0;
    }
    return 1;
}

int main(void)
{
    if (!check_mv44_algebra()) return 1;

    /* 8. G_{4+M_F,4+M_F,0|M_B,M_B} Core, Dyadic <-> Witt Isomorphism, MTH 4c Horizon, & DSO Plugin */
    {
        int32_t sig8[8] = {0};
        aim_ga44_metric_sig(sig8);
        int n_plus = 0, n_minus = 0;
        for (int i = 0; i < 8; ++i) {
            if (sig8[i] == 1) ++n_plus;
            else if (sig8[i] == -1) ++n_minus;
        }
        if (n_plus != 4 || n_minus != 4) {
            fprintf(stderr, "FAIL: G_{4,4,0} expected (4,4,0), got (%d,%d)\n", n_plus, n_minus);
            return 1;
        }

        /* Null conformal Witt pair (e_o, e_inf) & Bader virial bivector D_vir = e_o ^ e_inf */
        aim_mv44 eo, einf, dvir, eo2, ei2, eoei, eieo, dv2;
        aim_mv44_null_conformal(&eo, &einf, &dvir);
        aim_mv44_gp(&eo, &eo, &eo2);
        aim_mv44_gp(&einf, &einf, &ei2);
        aim_mv44_gp(&eo, &einf, &eoei);
        aim_mv44_gp(&einf, &eo, &eieo);
        aim_mv44_gp(&dvir, &dvir, &dv2);
        double eo_dot_ei = 0.5 * (eoei.c[0] + eieo.c[0]);
        if (fabs(eo2.c[0]) > 1e-15 || fabs(ei2.c[0]) > 1e-15 ||
            fabs(eo_dot_ei + 1.0) > 1e-15 || fabs(dv2.c[0] - 1.0) > 1e-15) {
            fprintf(stderr, "FAIL: G_{1,1,0} conformal Witt/virial identities violated\n");
            return 1;
        }

        /* Bijective 3x3 Dyadic <-> G_{3,3,0}^+ Witt bivector & Lie commutator [B_A, B_B] == B_{[A,B]} */
        const double MA[9] = { 1.25, -0.40,  0.15,  -0.40, -2.10,  0.33,   0.15,  0.33,  0.55 };
        const double MB[9] = {-0.30,  0.70, -0.20,   0.25,  0.85, -0.45,  -0.10,  0.60, -0.15 };
        double MC_ref[9] = {0.0}, MA_rec[9] = {0.0}, MC_rec[9] = {0.0}, trA = 0.0;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                for (int k = 0; k < 3; ++k)
                    MC_ref[3 * i + j] += MA[3 * i + k] * MB[3 * k + j] - MB[3 * i + k] * MA[3 * k + j];
        aim_mv44 BA, BB, BC;
        aim_dyadic3x3_to_witt44(MA, &BA);
        aim_dyadic3x3_to_witt44(MB, &BB);
        aim_witt44_to_dyadic3x3(&BA, MA_rec, &trA);
        aim_mv44_commutator(&BA, &BB, &BC);
        aim_witt44_to_dyadic3x3(&BC, MC_rec, NULL);
        for (int i = 0; i < 9; ++i) {
            if (fabs(MA_rec[i] - MA[i]) > 1e-14 || fabs(MC_rec[i] - MC_ref[i]) > 1e-14) {
                fprintf(stderr, "FAIL: Dyadic <-> G_{3,3,0}^+ Witt bijection/commutator mismatch at %d\n", i);
                return 1;
            }
        }
        if (fabs(trA - (MA[0] + MA[4] + MA[8])) > 1e-14) return 1;

        /* Faraday bivector sandwich -F v F / (8 pi) == 3x3 Maxwell stress dyadic */
        const double E3[3] = {0.35, -0.22, 0.48};
        const double B3[3] = {-0.004, 0.009, -0.003};
        double l_em = 0.0, u_em = 0.0, S3[3] = {0.0}, T9[9] = {0.0};
        aim_maxwell_faraday_stress44(E3, B3, AIM_C_AU, NULL, &l_em, &u_em, S3, T9);
        double e2 = E3[0]*E3[0] + E3[1]*E3[1] + E3[2]*E3[2];
        double cb2 = AIM_C_AU * AIM_C_AU * (B3[0]*B3[0] + B3[1]*B3[1] + B3[2]*B3[2]);
        if (fabs(l_em - (e2 - cb2) / AIM_MAXWELL_ENERGY_DIV) > 1e-15 ||
            fabs(u_em - (e2 + cb2) / AIM_MAXWELL_ENERGY_DIV) > 1e-15) {
            fprintf(stderr, "FAIL: Faraday L_EM / u_EM mismatch\n");
            return 1;
        }
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                double t_ref = (E3[i]*E3[j] + AIM_C_AU*AIM_C_AU*B3[i]*B3[j]
                              - ((i == j) ? 0.5 * (e2 + cb2) : 0.0)) / AIM_POISSON_RHS_FACTOR;
                if (fabs(T9[3 * i + j] - t_ref) > 1e-14) {
                    fprintf(stderr, "FAIL: Faraday stress sandwich != 3x3 Maxwell dyadic at (%d,%d)\n", i, j);
                    return 1;
                }
            }
        }

        /* Origin-covariant dipole on charged B2- basin (Q_A = -0.5) */
        const double d_raw[3] = {0.0, 0.0, -0.412}, Y0[3] = {0.3, -0.7, 1.535};
        double d_sh[3] = {0.0};
        aim_covariant_dipole44(d_raw, -0.5, Y0, NULL, NULL, d_sh);
        for (int k = 0; k < 3; ++k) {
            if (fabs(d_sh[k] - (d_raw[k] - (-0.5) * Y0[k])) > 1e-15) {
                fprintf(stderr, "FAIL: Origin-covariant G_{4,4,0} dipole shift mismatch\n");
                return 1;
            }
        }

        /* MTH 4c polar spinor at the beta = pi/2 Klein horizon (|psi_L|^2 == |psi_S|^2 => sigma = 0) */
        const double sp_klein[8] = {0.6, -0.2, 0.3, 0.1,  0.0, 0.0, 0.0, sqrt(0.50)};
        double g_osm = 0.0, sig_b = 1.0, om_p = 0.0, rho0 = 0.0, beta = 0.0, J4[4] = {0.0}, R8[8] = {0.0};
        aim_dirac_polar_mth(sp_klein, &g_osm, &sig_b, &om_p, &rho0, &beta, J4, R8);
        if (fabs(sig_b) > 1e-15 || fabs(g_osm - 1.0) > 1e-15 || fabs(fabs(beta) - 0.5 * 3.14159265358979323846) > 1e-14) {
            fprintf(stderr, "FAIL: MTH Klein horizon expected sigma=0, Gamma_osm=1.0, |beta|=pi/2, got %.2e %.6f %.6f\n",
                    sig_b, g_osm, beta);
            return 1;
        }

        /* Auto-telescoping Compton Erf-Maxwell & Furry POVM partition of unity */
        double phi_0 = 0.0, e_0 = 0.0, phi_lim = 0.0, e_lim = 0.0;
        aim_compton_erf_coulomb(0.0, AIM_LAMBDA_COMPTON_AU, &phi_0, &e_0);
        aim_compton_erf_coulomb(1.5, 1e-9, &phi_lim, &e_lim);
        if (!(phi_0 > 100.0 && fabs(e_0) < 1e-15) || fabs(phi_lim - 1.0 / 1.5) > 1e-14) {
            fprintf(stderr, "FAIL: Compton Erf-Maxwell core finiteness / L_BO limit recovery failed\n");
            return 1;
        }
        double wA = aim_compton_povm_weight(-0.004, 0.18, AIM_LAMBDA_COMPTON_AU);
        double wB = aim_compton_povm_weight(+0.004, -0.18, AIM_LAMBDA_COMPTON_AU);
        if (fabs((wA + wB) - 1.0) > 1e-15) {
            fprintf(stderr, "FAIL: Furry Compton POVM partition of unity violated\n");
            return 1;
        }

#ifdef AIM_DEMO_PLUGIN_PATH
#  if !defined(AIM_FORCE_INTERNAL_MATHLIB)
        /* Live runtime DSO load (dlopen / LoadLibraryA) on libaim_demo_plugin */
        aim_sector_plugin plug;
        int32_t st_p = -1;
        aim_plugin_dso *dso = aim_plugin_load_dso(AIM_DEMO_PLUGIN_PATH, NULL, &plug, &st_p);
        if (!dso || st_p != AIM_OK || plug.m_fermi != 4 || plug.m_bose != 2) {
            fprintf(stderr, "FAIL: aim_plugin_load_dso failed st=%d path=%s\n", (int)st_p, AIM_DEMO_PLUGIN_PATH);
            return 1;
        }
        aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        aim_wfn *w_pl = aim_wfn_from_sector_plugin(ctx, &plug, &st_p);
        int32_t xct = -1;
        double xcr = 0.0, lam_w = 0.0;
        aim_wfn_xc_info(w_pl, &xct, &xcr, &lam_w);
        if (!w_pl || xct != AIM_XC_LOWRANK_MODES || fabs(xcr - 1.25e-8) > 1e-15 ||
            fabs(lam_w - AIM_LAMBDA_COMPTON_AU) > 1e-12) {
            fprintf(stderr, "FAIL: Sector plugin metadata/horizon mismatch xct=%d xcr=%.2e lam=%.3e\n",
                    (int)xct, xcr, lam_w);
            return 1;
        }
        aim_wfn_destroy(w_pl);
        aim_plugin_unload_dso(dso, &plug);
        aim_ctx_destroy(ctx);
#  endif
#endif
    }

    printf("PASS: G(4,4,0) algebra, Faraday stress, Klein horizon, Compton POVM, sector plugin\n");
    return 0;
}
