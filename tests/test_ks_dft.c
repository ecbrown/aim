/*
 * test_ks_dft.c — semilocal Kohn-Sham exchange-correlation energy densities (aim_ks_component_eps and the definition
 *                 helpers), against reference values of the published formulas, the host's libxc, and the limits
 *
 * What is checked
 *   1. Each leaf functional that aim evaluates (libxc numbers 1, 7, 8, 101, 106, 130, 131) at ten spin-polarized and
 *      unpolarized points, against values computed in 400-bit arithmetic from the published formulas:
 *        - Slater exchange with spin scaling,                       E_x[a,b] = (E_x[2a] + E_x[2b]) / 2;
 *        - B88, Becke, Phys. Rev. A 38, 3098 (1988), eq. 8;
 *        - PBE exchange and correlation, Perdew, Burke, Ernzerhof, Phys. Rev. Lett. 77, 3865 (1996), with the unpolarized
 *          enhancement factor spin-scaled for exchange, the PW92 local part of Perdew and Wang, Phys. Rev. B 45, 13244
 *          (1992) and the gradient correction H(rs, zeta, t) written with t = |grad n| / (2 phi k_s n);
 *        - VWN, Vosko, Wilk, Nusair, Can. J. Phys. 58, 1200 (1980), eq. 4.4 with the RPA (Table 5) and the
 *          Ceperley-Alder (Table 4) parameters, the paper's rydbergs halved, with f(zeta) for RPA and the
 *          alpha_c / zeta^4 interpolation for fit V;
 *        - LYP, Lee, Yang, Parr, Phys. Rev. B 37, 785 (1988), in the closed form of Miehlich, Savin, Stoll, Preuss,
 *          Chem. Phys. Lett. 157, 200 (1989), eq. 2.
 *      The reference values were written in the algebraic arrangement of those papers, which differs from the
 *      arrangement of this implementation (spin variables zeta, rs and reduced gradients), so they check the
 *      transcription and not only the arithmetic. The same table was evaluated offline with libxc 7.0.0, the library
 *      the ChronusQ host calls (xc_lda_exc and xc_gga_exc, polarized input; this test does not link libxc): the
 *      largest relative difference to the reference is 2.9e-9 at the fully polarized correlation point, where libxc
 *      raises the empty spin density to its threshold of 1e-12 and so does this implementation; every other value
 *      agrees to 2e-14 relative. Over 100000 random spin-polarized points per functional the same offline comparison
 *      gave at most 2.5e-15 (Slater, B88, PBE exchange), 1.4e-14 (the two VWN fits), 1.3e-11 (PBE correlation, at an
 *      almost fully polarized density, 1.3e-13 absolute) and 8.4e-11 (LYP where |eps| > 1e-6, 2.7e-16 absolute).
 *   2. The exchange of the two spin channels is the same function (swap symmetry of all seven functionals), the
 *      gradient-free B88 and PBE exchange are the Slater exchange, and the unpolarized Slater exchange is the closed form
 *      -(3/4)(3/pi)^(1/3) n^(1/3).
 *   3. The definition helpers: the energy density of B3LYP, PBE0 and BHandH as the sums of their leaf functionals with
 *      the coefficients the hosts export, and every refusal of aim_ks_definition_support with its reason.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

typedef struct {
    int32_t id;
    double ra, rb, saa, sab, sbb;
    double eps;     /* energy per particle, hartree, from the published formula in 400-bit arithmetic */
    double tol_rel; /* relative tolerance; 1e-13 absolute is added (the LYP value of a one-spin density is exactly 0) */
} ks_ref;

#define T 1e-11
static const ks_ref REFS[] = {
    {1, 0.10, 0.10, 0, 0, 0, -0.4319117867227291, T},
    {1, 0.10, 0.10, 0.02, 0.02, 0.02, -0.4319117867227291, T},
    {1, 0.30, 0.05, 0.10, 0.012, 0.004, -0.5829080207385613, T},
    {1, 8e-4, 6e-4, 1e-7, -2e-8, 5e-8, -0.08299716713720308, T},
    {1, 2.5, 2.0, 3.0, 2.0, 1.5, -1.2226827199314436, T},
    {1, 0.5, 0, 0.3, 0, 0, -0.7385587663820224, T},
    {1, 0.7, 0.7, 0.9, 0.9, 0.9, -0.8262175250288462, T},
    {1, 0.02, 0.18, 0.006, 0.001, 0.2, -0.4981138061154075, T},
    {1, 1e-3, 4e-3, 1e-6, 2e-6, 4e-6, -0.13677991734810557, T},
    {1, 1.2, 0.4, 0.5, -0.2, 0.3, -0.9130276668325289, T},
    {7, 0.10, 0.10, 0, 0, 0, -0.05864492023249509, T},
    {7, 0.10, 0.10, 0.02, 0.02, 0.02, -0.05864492023249509, T},
    {7, 0.30, 0.05, 0.10, 0.012, 0.004, -0.0511349244024677, T},
    {7, 8e-4, 6e-4, 1e-7, -2e-8, 5e-8, -0.026349430759172714, T},
    {7, 2.5, 2.0, 3.0, 2.0, 1.5, -0.0841760124272518, T},
    {7, 0.5, 0, 0.3, 0, 0, -0.03448721383577543, T},
    {7, 0.7, 0.7, 0.9, 0.9, 0.9, -0.07442013369219035, T},
    {7, 0.02, 0.18, 0.006, 0.001, 0.2, -0.04401924824039677, T},
    {7, 1e-3, 4e-3, 1e-6, 2e-6, 4e-6, -0.02915482399398775, T},
    {7, 1.2, 0.4, 0.5, -0.2, 0.3, -0.06914961685836034, T},
    {8, 0.10, 0.10, 0, 0, 0, -0.07781432101244055, T},
    {8, 0.10, 0.10, 0.02, 0.02, 0.02, -0.07781432101244055, T},
    {8, 0.30, 0.05, 0.10, 0.012, 0.004, -0.06924609556903785, T},
    {8, 8e-4, 6e-4, 1e-7, -2e-8, 5e-8, -0.040950605038438025, T},
    {8, 2.5, 2.0, 3.0, 2.0, 1.5, -0.10511635620765544, T},
    {8, 0.5, 0, 0.3, 0, 0, -0.05535922280941035, T},
    {8, 0.7, 0.7, 0.9, 0.9, 0.9, -0.09482234684554897, T},
    {8, 0.02, 0.18, 0.006, 0.001, 0.2, -0.06204216863523859, T},
    {8, 1e-3, 4e-3, 1e-6, 2e-6, 4e-6, -0.0448250412550872, T},
    {8, 1.2, 0.4, 0.5, -0.2, 0.3, -0.08833710310830466, T},
    {101, 0.10, 0.10, 0, 0, 0, -0.4319117867227291, T},
    {101, 0.10, 0.10, 0.02, 0.02, 0.02, -0.4458150332141937, T},
    {101, 0.30, 0.05, 0.10, 0.012, 0.004, -0.5896177973831942, T},
    {101, 8e-4, 6e-4, 1e-7, -2e-8, 5e-8, -0.08816733269282444, T},
    {101, 2.5, 2.0, 3.0, 2.0, 1.5, -1.2237865321673556, T},
    {101, 0.5, 0, 0.3, 0, 0, -0.7435975088920103, T},
    {101, 0.7, 0.7, 0.9, 0.9, 0.9, -0.8330986075319341, T},
    {101, 0.02, 0.18, 0.006, 0.001, 0.2, -0.5382407852187171, T},
    {101, 1e-3, 4e-3, 1e-6, 2e-6, 4e-6, -0.14547259013461525, T},
    {101, 1.2, 0.4, 0.5, -0.2, 0.3, -0.9159559525709381, T},
    {106, 0.10, 0.10, 0, 0, 0, -0.4319117867227291, T},
    {106, 0.10, 0.10, 0.02, 0.02, 0.02, -0.44777613576955216, T},
    {106, 0.30, 0.05, 0.10, 0.012, 0.004, -0.5908340931725122, T},
    {106, 8e-4, 6e-4, 1e-7, -2e-8, 5e-8, -0.08866057918939922, T},
    {106, 2.5, 2.0, 3.0, 2.0, 1.5, -1.2240551871658991, T},
    {106, 0.5, 0, 0.3, 0, 0, -0.7446693744825063, T},
    {106, 0.7, 0.7, 0.9, 0.9, 0.9, -0.8345195559939833, T},
    {106, 0.02, 0.18, 0.006, 0.001, 0.2, -0.5418960135182574, T},
    {106, 1e-3, 4e-3, 1e-6, 2e-6, 4e-6, -0.14617413486411698, T},
    {106, 1.2, 0.4, 0.5, -0.2, 0.3, -0.9165593343103657, T},
    {130, 0.10, 0.10, 0, 0, 0, -0.05841995804196818, T},
    {130, 0.10, 0.10, 0.02, 0.02, 0.02, -0.04659404559976011, T},
    {130, 0.30, 0.05, 0.10, 0.012, 0.004, -0.045519006731284395, T},
    {130, 8e-4, 6e-4, 1e-7, -2e-8, 5e-8, -0.02437163571866837, T},
    {130, 2.5, 2.0, 3.0, 2.0, 1.5, -0.08262405168748906, T},
    {130, 0.5, 0, 0.3, 0, 0, -0.03016300524490609, 5e-9},
    {130, 0.7, 0.7, 0.9, 0.9, 0.9, -0.06772697747230043, T},
    {130, 0.02, 0.18, 0.006, 0.001, 0.2, -0.023344203170403817, T},
    {130, 1e-3, 4e-3, 1e-6, 2e-6, 4e-6, -0.02178061562442021, T},
    {130, 1.2, 0.4, 0.5, -0.2, 0.3, -0.06815554032687861, T},
    {131, 0.10, 0.10, 0, 0, 0, -0.03836911614901112, T},
    {131, 0.10, 0.10, 0.02, 0.02, 0.02, -0.036517255959896334, T},
    {131, 0.30, 0.05, 0.10, 0.012, 0.004, -0.024981550124021996, T},
    {131, 8e-4, 6e-4, 1e-7, -2e-8, 5e-8, -0.011922123596322519, T},
    {131, 2.5, 2.0, 3.0, 2.0, 1.5, -0.053440871801551326, T},
    {131, 0.5, 0, 0.3, 0, 0, -0.0, T},
    {131, 0.7, 0.7, 0.9, 0.9, 0.9, -0.04831138365067214, T},
    {131, 0.02, 0.18, 0.006, 0.001, 0.2, -0.019123309955488638, T},
    {131, 1e-3, 4e-3, 1e-6, 2e-6, 4e-6, -0.010435950186233733, T},
    {131, 1.2, 0.4, 0.5, -0.2, 0.3, -0.041846120488080556, T},
};
#undef T

static int failures;

static void check(int ok, const char *what)
{
    if (!ok) {
        fprintf(stderr, "FAIL: %s\n", what);
        ++failures;
    }
}

static int close_to(double got, double want, double rel, double abs_floor)
{
    return isfinite(got) && fabs(got - want) <= rel * fabs(want) + abs_floor;
}

static double eps1(int32_t id, double ra, double rb, double saa, double sab, double sbb)
{
    const double rho[2] = {ra, rb}, sigma[3] = {saa, sab, sbb};
    double e = NAN;
    if (aim_ks_component_eps(id, rho, sigma, &e) != AIM_OK) return NAN;
    return e;
}

static void test_reference_table(void)
{
    double worst = 0.0;
    for (size_t i = 0; i < sizeof(REFS) / sizeof(REFS[0]); ++i) {
        const ks_ref *r = &REFS[i];
        const double got = eps1(r->id, r->ra, r->rb, r->saa, r->sab, r->sbb);
        char msg[160];
        (void)snprintf(msg, sizeof(msg), "%s row %zu: got %.17e want %.17e", aim_ks_component_name(r->id), i % 10 + 1,
                       got, r->eps);
        check(close_to(got, r->eps, r->tol_rel, 1e-13), msg);
        const double rel = fabs(got - r->eps) / fmax(fabs(r->eps), 1e-300);
        if (r->eps != 0.0 && rel > worst && r->tol_rel <= 1e-11) worst = rel;
    }
    printf("reference table: %zu values, largest relative deviation %.2e (tolerance 1e-11)\n",
           sizeof(REFS) / sizeof(REFS[0]), worst);
}

static void test_symmetries_and_limits(void)
{
    static const int32_t ids[7] = {1, 7, 8, 101, 106, 130, 131};
    static const double pts[4][5] = {
        {0.30, 0.05, 0.10, 0.012, 0.004}, {0.02, 0.18, 0.006, 0.001, 0.2},
        {1.2, 0.4, 0.5, -0.2, 0.3}, {0.004, 0.001, 4e-6, 2e-6, 1e-6}};
    for (int k = 0; k < 7; ++k) {
        for (int p = 0; p < 4; ++p) {
            const double *q = pts[p];
            const double a = eps1(ids[k], q[0], q[1], q[2], q[3], q[4]);
            const double b = eps1(ids[k], q[1], q[0], q[4], q[3], q[2]);
            char msg[120];
            (void)snprintf(msg, sizeof(msg), "%s: swapping the spin channels changes the energy per particle",
                           aim_ks_component_name(ids[k]));
            check(close_to(a, b, 1e-13, 1e-15), msg);
        }
    }
    /* a gradient-free GGA exchange is the Slater exchange; the unpolarized closed form */
    for (int p = 0; p < 4; ++p) {
        const double ra = pts[p][0], rb = pts[p][1];
        const double s = eps1(1, ra, rb, 0, 0, 0);
        check(close_to(eps1(106, ra, rb, 0, 0, 0), s, 1e-13, 0.0), "B88 without a gradient is the Slater exchange");
        check(close_to(eps1(101, ra, rb, 0, 0, 0), s, 1e-13, 0.0), "PBE exchange without a gradient is the Slater exchange");
        const double n = ra + ra;
        check(close_to(eps1(1, ra, ra, 0, 0, 0), -0.75 * cbrt(3.0 / 3.14159265358979323846) * cbrt(n), 1e-14, 0.0),
              "unpolarized Slater exchange is -(3/4)(3/pi)^(1/3) n^(1/3)");
    }
    /* the exchange of a one-spin density, E_x[a, 0] = E_x[2a] / 2, per particle: 2^(1/3) times the unpolarized value at
     * the same total density (n = 0.5: a fully polarized, a = b = 0.25 unpolarized) */
    const double one = eps1(1, 0.5, 0.0, 0, 0, 0), two = eps1(1, 0.25, 0.25, 0, 0, 0);
    check(close_to(one, two * pow(2.0, 1.0 / 3.0), 1e-13, 0.0), "fully polarized Slater exchange is 2^(1/3) the unpolarized one");
    /* the thresholds: below the density threshold nothing contributes; a negative or non-finite input is refused */
    double e = 1.0;
    const double zero[2] = {0.0, 0.0}, g0[3] = {0.0, 0.0, 0.0};
    check(aim_ks_component_eps(131, zero, g0, &e) == AIM_OK && e == 0.0, "no density, no energy");
    const double neg[2] = {-1e-3, 1e-3};
    check(aim_ks_component_eps(1, neg, g0, &e) == AIM_ERR_ARG, "a negative spin density is refused");
    const double bad[2] = {NAN, 0.1};
    check(aim_ks_component_eps(1, bad, g0, &e) == AIM_ERR_ARG, "a non-finite density is refused");
    check(aim_ks_component_eps(1, zero, NULL, &e) == AIM_ERR_ARG, "a missing gradient array is refused");
    check(aim_ks_component_eps(428, zero, g0, &e) == AIM_ERR_UNSUPPORTED, "a functional aim does not evaluate is named unsupported");
    check(aim_ks_component_name(428) == NULL && strcmp(aim_ks_component_name(131), "XC_GGA_C_LYP") == 0, "names");
}

static void set_component(aim_ks_xc_definition *d, int k, int32_t id, double c, const char *name)
{
    d->component_number[k] = id;
    d->component_coefficient[k] = c;
    (void)snprintf(d->component_name[k], sizeof(d->component_name[k]), "%s", name);
}

static aim_ks_xc_definition def_b3lyp(void)
{
    aim_ks_xc_definition d;
    memset(&d, 0, sizeof(d));
    d.version = 1;
    d.exchange_in_two_electron = 1;
    d.exact_exchange[0] = 0.2;
    d.n_components = 4;
    set_component(&d, 0, 1, 0.08, "XC_LDA_X");
    set_component(&d, 1, 106, 0.72, "XC_GGA_X_B88");
    set_component(&d, 2, 8, 0.19, "XC_LDA_C_VWN_RPA");
    set_component(&d, 3, 131, 0.81, "XC_GGA_C_LYP");
    (void)snprintf(d.name, sizeof(d.name), "B3LYP");
    return d;
}

static void test_definitions(void)
{
    char why[96];
    /* B3LYP, PBE0 and BHandH as the host exports them: the sum of the leaves, rho times the sum of eps_k c_k */
    aim_ks_xc_definition b3 = def_b3lyp();
    aim_ks_xc_definition pbe0, bh;
    memset(&pbe0, 0, sizeof(pbe0));
    pbe0.version = 1; pbe0.exchange_in_two_electron = 1; pbe0.exact_exchange[0] = 0.25; pbe0.n_components = 2;
    set_component(&pbe0, 0, 101, 0.75, "XC_GGA_X_PBE");
    set_component(&pbe0, 1, 130, 1.0, "XC_GGA_C_PBE");
    memset(&bh, 0, sizeof(bh));
    bh.version = 1; bh.exchange_in_two_electron = 1; bh.exact_exchange[0] = 0.5; bh.n_components = 2;
    set_component(&bh, 0, 1, 0.5, "XC_LDA_X");
    set_component(&bh, 1, 131, 1.0, "XC_GGA_C_LYP");
    check(aim_ks_definition_support(&b3, why, sizeof(why)) == AIM_OK && why[0] == '\0', "B3LYP is supported");
    check(aim_ks_definition_support(&pbe0, why, sizeof(why)) == AIM_OK, "PBE0 is supported");
    check(aim_ks_definition_support(&bh, why, sizeof(why)) == AIM_OK, "BHandH is supported");
    const double rho[2] = {0.30, 0.05}, sg[3] = {0.10, 0.012, 0.004};
    double e = NAN;
    check(aim_ks_definition_energy_density(&b3, rho, sg, &e) == AIM_OK, "B3LYP density");
    const double n = rho[0] + rho[1];
    const double want_b3 = n * (0.08 * eps1(1, 0.30, 0.05, 0.10, 0.012, 0.004) + 0.72 * eps1(106, 0.30, 0.05, 0.10, 0.012, 0.004) +
                                0.19 * eps1(8, 0.30, 0.05, 0.10, 0.012, 0.004) + 0.81 * eps1(131, 0.30, 0.05, 0.10, 0.012, 0.004));
    check(close_to(e, want_b3, 1e-14, 0.0), "B3LYP: the energy density is the sum of its leaves");
    /* the first row of each hybrid in the table: values of the published formulas combined with the exported
     * coefficients, an independent sum of the reference column */
    double ref_b3 = 0.0, ref_pbe0 = 0.0, ref_bh = 0.0;
    for (size_t i = 0; i < sizeof(REFS) / sizeof(REFS[0]); ++i) {
        const ks_ref *r = &REFS[i];
        if (!(r->ra == 0.30 && r->rb == 0.05)) continue; /* P3 */
        if (r->id == 1) { ref_b3 += 0.08 * r->eps; ref_bh += 0.5 * r->eps; }
        if (r->id == 106) ref_b3 += 0.72 * r->eps;
        if (r->id == 8) ref_b3 += 0.19 * r->eps;
        if (r->id == 131) { ref_b3 += 0.81 * r->eps; ref_bh += r->eps; }
        if (r->id == 101) ref_pbe0 += 0.75 * r->eps;
        if (r->id == 130) ref_pbe0 += r->eps;
    }
    check(close_to(e, n * ref_b3, 1e-11, 1e-13), "B3LYP at P3 against the reference column");
    check(aim_ks_definition_energy_density(&pbe0, rho, sg, &e) == AIM_OK && close_to(e, n * ref_pbe0, 1e-11, 1e-13),
          "PBE0 at P3 against the reference column");
    check(aim_ks_definition_energy_density(&bh, rho, sg, &e) == AIM_OK && close_to(e, n * ref_bh, 1e-11, 1e-13),
          "BHandH at P3 against the reference column");
    printf("hybrid definitions: B3LYP %.12f, PBE0 %.12f, BHandH %.12f hartree/bohr^3 at P3\n", n * ref_b3, n * ref_pbe0,
           n * ref_bh);

    /* every refusal names its reason */
    aim_ks_xc_definition d = def_b3lyp();
    d.exact_exchange[1] = -0.46; d.exact_exchange[2] = 0.33;
    check(aim_ks_definition_support(&d, why, sizeof(why)) == AIM_ERR_UNSUPPORTED &&
          strcmp(why, "ks_range_separated_exchange_not_implemented") == 0, "range separation is refused by name");
    d = def_b3lyp(); d.component_number[1] = 0;
    check(aim_ks_definition_support(&d, why, sizeof(why)) == AIM_ERR_UNSUPPORTED &&
          strcmp(why, "ks_component_0_not_implemented") == 0, "a host kernel without a number is refused");
    d = def_b3lyp(); d.component_number[2] = 428;
    check(aim_ks_definition_support(&d, why, sizeof(why)) == AIM_ERR_UNSUPPORTED &&
          strcmp(why, "ks_component_428_not_implemented") == 0, "a functional outside the table is refused by number");
    d = def_b3lyp(); d.noncollinear = 1;
    check(aim_ks_definition_support(&d, why, sizeof(why)) == AIM_ERR_UNSUPPORTED &&
          strcmp(why, "ks_noncollinear_spinor_functional_unsupported") == 0, "a noncollinear functional is refused");
    d = def_b3lyp(); d.exchange_in_two_electron = 0;
    check(aim_ks_definition_support(&d, why, sizeof(why)) == AIM_ERR_UNSUPPORTED &&
          strcmp(why, "ks_manifest_exchange_convention_unsupported") == 0, "the other manifest convention is refused");
    d = def_b3lyp(); d.version = 2;
    check(aim_ks_definition_support(&d, why, sizeof(why)) == AIM_ERR_UNSUPPORTED &&
          strcmp(why, "ks_definition_version_unsupported") == 0, "another version is refused");
    d = def_b3lyp(); (void)snprintf(d.unknown_keys, sizeof(d.unknown_keys), "PARAMETER");
    check(aim_ks_definition_support(&d, why, sizeof(why)) == AIM_ERR_UNSUPPORTED &&
          strcmp(why, "ks_definition_unknown_key") == 0, "an unknown key is refused by name");
    d = def_b3lyp(); d.n_components = 0;
    check(aim_ks_definition_support(&d, why, sizeof(why)) == AIM_ERR_UNSUPPORTED, "no component is refused");
    check(aim_ks_definition_support(NULL, why, sizeof(why)) == AIM_ERR_ARG, "no definition is an argument error");
    check(aim_ks_definition_energy_density(&b3, rho, sg, NULL) == AIM_ERR_ARG, "no output is an argument error");
    d = def_b3lyp(); d.component_number[0] = 428;
    check(aim_ks_definition_energy_density(&d, rho, sg, &e) == AIM_ERR_UNSUPPORTED, "an unsupported leaf stops the sum");
}

int main(void)
{
    test_reference_table();
    test_symmetries_and_limits();
    test_definitions();
    if (failures) {
        fprintf(stderr, "%d check(s) failed\n", failures);
        return 1;
    }
    printf("ks_dft: all checks passed\n");
    return 0;
}
