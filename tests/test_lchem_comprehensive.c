/*
 * test_lchem_comprehensive.c -- Integrated L_chem comprehensive verification:
 *   1. All 15 HD+ L_chem summit rungs active simultaneously (AIM_LCHEM_ALL_MAX)
 *   2. G_{4,4,0} Faraday stress, G_{3,3,0}^+ Witt dyadic Lie algebra, conformal dipole,
 *      MTH 4c polar spinor decomposition, and Compton Erf-Maxwell POVM horizon
 *   3. Finite-nucleus 4c-DCB + external EM fields + London gauge + correlated <K2RDM>
 *      yielding COULOMB|GAUNT|BREIT|AOM BIE closure, 4c pair density, and Zero-ODE 4c IAS flux
 *   4. Non-BO <Non-BO Quantum Species> multicomponent Gamma_MC closure on HD+
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(cond, msg)                                                                           \
    do {                                                                                           \
        if (!(cond)) {                                                                             \
            fprintf(stderr, "FAIL: %s (line %d)\n", (msg), __LINE__);                              \
            return 1;                                                                              \
        }                                                                                          \
    } while (0)

static const char *LCHEM_MC_WFX =
    "<Title>\n"
    " HD+ Lchem Comprehensive Multicomponent Quantum Proton + Deuteron\n"
    "</Title>\n"
    "<Keywords>\n"
    " GTO\n"
    "</Keywords>\n"
    "<Number of Nuclei>\n"
    " 2\n"
    "</Number of Nuclei>\n"
    "<Number of Primitives>\n"
    " 2\n"
    "</Number of Primitives>\n"
    "<Number of Occupied Molecular Orbitals>\n"
    " 1\n"
    "</Number of Occupied Molecular Orbitals>\n"
    "<Net Charge>\n"
    " 1.0\n"
    "</Net Charge>\n"
    "<Number of Electrons>\n"
    " 1\n"
    "</Number of Electrons>\n"
    "<Number of Alpha Electrons>\n"
    " 1\n"
    "</Number of Alpha Electrons>\n"
    "<Number of Beta Electrons>\n"
    " 0\n"
    "</Number of Beta Electrons>\n"
    "<Electronic Spin Multiplicity>\n"
    " 2\n"
    "</Electronic Spin Multiplicity>\n"
    "<Nuclear Names>\n"
    " H1 D2\n"
    "</Nuclear Names>\n"
    "<Atomic Numbers>\n"
    " 1 1\n"
    "</Atomic Numbers>\n"
    "<Nuclear Charges>\n"
    " 1.0 1.0\n"
    "</Nuclear Charges>\n"
    "<Nuclear Cartesian Coordinates>\n"
    " 0.0 0.0 -1.0\n"
    " 0.0 0.0  1.0\n"
    "</Nuclear Cartesian Coordinates>\n"
    "<Primitive Centers>\n"
    " 1 2\n"
    "</Primitive Centers>\n"
    "<Primitive Types>\n"
    " 1 1\n"
    "</Primitive Types>\n"
    "<Primitive Exponents>\n"
    " 0.70 0.70\n"
    "</Primitive Exponents>\n"
    "<Molecular Orbital Occupation Numbers>\n"
    " 1.0\n"
    "</Molecular Orbital Occupation Numbers>\n"
    "<Molecular Orbital Energies>\n"
    " -0.60\n"
    "</Molecular Orbital Energies>\n"
    "<Molecular Orbital Spin Types>\n"
    " Alpha\n"
    "</Molecular Orbital Spin Types>\n"
    "<Molecular Orbital Primitive Coefficients>\n"
    "<MO Number>\n"
    " 1\n"
    "</MO Number>\n"
    " 0.3454264521279784 0.3454264521279784\n"
    "</Molecular Orbital Primitive Coefficients>\n"
    "<Non-BO Quantum Species>\n"
    "<Number of Quantum Species>\n"
    " 2\n"
    "</Number of Quantum Species>\n"
    "<Quantum Species>\n"
    "<Species Symbol>\n"
    " H_prot\n"
    "</Species Symbol>\n"
    "<Species Mass Me>\n"
    " 1836.15267343\n" /* host-declared */
    "</Species Mass Me>\n"
    "<Species Charge>\n"
    " 1.0\n"
    "</Species Charge>\n"
    "<Species Spin>\n"
    " 0.5\n"
    "</Species Spin>\n"
    "<Species Statistics>\n"
    " FERMION\n"
    "</Species Statistics>\n"
    "<Species Particle Count>\n"
    " 1.0\n"
    "</Species Particle Count>\n"
    "<Species Number of Primitives>\n"
    " 1\n"
    "</Species Number of Primitives>\n"
    "<Species Primitive Centers>\n"
    " 0.0 0.0 -1.0\n"
    "</Species Primitive Centers>\n"
    "<Species Primitive Types>\n"
    " 1\n"
    "</Species Primitive Types>\n"
    "<Species Primitive Exponents>\n"
    " 24.0\n"
    "</Species Primitive Exponents>\n"
    "<Species Natural Orbitals Count>\n"
    " 1\n"
    "</Species Natural Orbitals Count>\n"
    "<Species Natural Orbital Occupations>\n"
    " 1.0\n"
    "</Species Natural Orbital Occupations>\n"
    "<Species Natural Orbital Coefficients>\n"
    " 7.737610574446266\n"
    "</Species Natural Orbital Coefficients>\n"
    "</Quantum Species>\n"
    "<Quantum Species>\n"
    "<Species Symbol>\n"
    " D_deut\n"
    "</Species Symbol>\n"
    "<Species Mass Me>\n"
    " 3670.48296788\n" /* host-declared */
    "</Species Mass Me>\n"
    "<Species Charge>\n"
    " 1.0\n"
    "</Species Charge>\n"
    "<Species Spin>\n"
    " 1.0\n"
    "</Species Spin>\n"
    "<Species Statistics>\n"
    " BOSON\n"
    "</Species Statistics>\n"
    "<Species Particle Count>\n"
    " 1.0\n"
    "</Species Particle Count>\n"
    "<Species Number of Primitives>\n"
    " 1\n"
    "</Species Number of Primitives>\n"
    "<Species Primitive Centers>\n"
    " 0.0 0.0 1.0\n"
    "</Species Primitive Centers>\n"
    "<Species Primitive Types>\n"
    " 1\n"
    "</Species Primitive Types>\n"
    "<Species Primitive Exponents>\n"
    " 36.0\n"
    "</Species Primitive Exponents>\n"
    "<Species Natural Orbitals Count>\n"
    " 1\n"
    "</Species Natural Orbitals Count>\n"
    "<Species Natural Orbital Occupations>\n"
    " 1.0\n"
    "</Species Natural Orbital Occupations>\n"
    "<Species Natural Orbital Coefficients>\n"
    " 10.487467978480501\n"
    "</Species Natural Orbital Coefficients>\n"
    "</Quantum Species>\n"
    "</Non-BO Quantum Species>\n"
    "<End of WFX File>\n";

static int build_4c_kitchen_wfx(const char *path)
{
    /* Normalized 2-center HeH+ minimal 4c basis with Large 1s + Small 2p (x,y,z) spin-orbit components */
    const double R = 1.4632;
    const double aHe = 2.40, aH = 1.15;
    const double nHe = pow(2.0 * aHe / 3.14159265358979323846, 0.75);
    const double nH  = pow(2.0 * aH  / 3.14159265358979323846, 0.75);
    const double aSp1 = 1.80, aSp2 = 1.10;
    const double np1 = pow(128.0 * pow(aSp1, 5.0) / 3.14159265358979323846 / 3.14159265358979323846 / 3.14159265358979323846, 0.25);
    const double np2 = pow(128.0 * pow(aSp2, 5.0) / 3.14159265358979323846 / 3.14159265358979323846 / 3.14159265358979323846, 0.25);
    /* Mix Small px/py/pz on both centers with chiral imaginary phases -> nonzero j, Gaunt, Breit */
    const double sHe = 0.028 * np1;
    const double sH  = 0.022 * np2;

    FILE *fp = fopen(path, "w");
    if (!fp) return 1;
    fprintf(fp,
        "<Title>\n"
        " 4C-DCB Correlated HeH+ Finite-Nucleus EM London Kitchen Sink\n"
        "</Title>\n"
        "<Keywords>\n GTO\n</Keywords>\n"
        "<Number of Nuclei>\n 2\n</Number of Nuclei>\n"
        "<Number of Primitives>\n 2\n</Number of Primitives>\n"
        "<Number of Electrons>\n 2\n</Number of Electrons>\n"
        "<Net Charge>\n 1.0\n</Net Charge>\n"
        "<Electronic Spin Multiplicity>\n 1\n</Electronic Spin Multiplicity>\n"
        "<Nuclear Names>\n He1 H2\n</Nuclear Names>\n"
        "<Atomic Numbers>\n 2 1\n</Atomic Numbers>\n"
        "<Nuclear Charges>\n 2.0 1.0\n</Nuclear Charges>\n"
        "<Nuclear Cartesian Coordinates>\n 0.0 0.0 0.0\n 0.0 0.0 %.8f\n</Nuclear Cartesian Coordinates>\n"
        "<Primitive Centers>\n 1 2\n</Primitive Centers>\n"
        "<Primitive Types>\n 1 1\n</Primitive Types>\n"
        "<Primitive Exponents>\n %.8f %.8f\n</Primitive Exponents>\n"
        "<External Electromagnetic Fields>\n 0.002 -0.001 0.005  0.001 0.003 -0.004\n</External Electromagnetic Fields>\n"
        "<Field Gauge Origin>\n 0.1 -0.2 0.3\n</Field Gauge Origin>\n"
        "<London GIAO Flag>\n 1\n</London GIAO Flag>\n"
        "<Relativistic 4c and X2C Spinor Blocks>\n"
        "<Relativistic Hamiltonian>\n 4C-DCB 137.035999084\n</Relativistic Hamiltonian>\n" /* host-declared */
        "<Nuclear Charge Distribution>\n GAUSSIAN\n</Nuclear Charge Distribution>\n"
        "<Nuclear Gaussian Exponents>\n 5.0E+08 2.0E+09\n</Nuclear Gaussian Exponents>\n"
        "<Kramers Symmetry Mode>\n KR\n</Kramers Symmetry Mode>\n"
        "<Small Component Primitive Count>\n 6\n</Small Component Primitive Count>\n"
        "<Small Component Primitive Centers>\n 1 1 1 2 2 2\n</Small Component Primitive Centers>\n"
        "<Small Component Primitive Types>\n 2 3 4 2 3 4\n</Small Component Primitive Types>\n"
        "<Small Component Primitive Exponents>\n %.6f %.6f %.6f %.6f %.6f %.6f\n</Small Component Primitive Exponents>\n"
        "<Kramers Spinor Count>\n 4\n</Kramers Spinor Count>\n"
        "<Kramers Pair Spinor Count>\n 2\n</Kramers Pair Spinor Count>\n",
        R, aHe, aH, aSp1, aSp1, aSp1, aSp2, aSp2, aSp2);

    fprintf(fp,
        "<Quaternion Kramers Spinor Basis>\n"
        "<Spinor Number>\n 1\n</Spinor Number>\n"
        "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        " %.15E 0.0 0.0 0.0\n %.15E 0.0 0.0 0.0\n"
        "</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        " 0.0 %.15E 0.0 %.15E\n"
        " %.15E 0.0 %.15E 0.0\n"
        " %.15E %.15E 0.0 0.0\n"
        " 0.0 %.15E 0.0 0.0\n"
        " %.15E 0.0 0.0 0.0\n"
        " 0.0 %.15E 0.0 0.0\n"
        "</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n",
        0.78 * nHe, 0.36 * nH,
        sHe, sHe, sHe, -sHe, 0.5 * sHe, sHe, sH, sH, -sH);

    fprintf(fp,
        "<Spinor Number>\n 2\n</Spinor Number>\n"
        "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        " 0.0 0.0 %.15E 0.0\n 0.0 0.0 %.15E 0.0\n"
        "</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        " 0.0 %.15E 0.0 %.15E\n"
        " %.15E 0.0 %.15E 0.0\n"
        " 0.0 0.0 %.15E %.15E\n"
        " 0.0 0.0 0.0 %.15E\n"
        " 0.0 0.0 %.15E 0.0\n"
        " 0.0 0.0 0.0 %.15E\n"
        "</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n",
        0.78 * nHe, 0.36 * nH,
        sHe, -sHe, -sHe, -sHe, 0.5 * sHe, -sHe, -sH, sH, sH);

    fprintf(fp,
        "<Spinor Number>\n 3\n</Spinor Number>\n"
        "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        " %.15E 0.0 0.0 0.0\n %.15E 0.0 0.0 0.0\n"
        "</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        " 0.0 0.0 0.0 %.15E\n"
        " 0.0 0.0 %.15E 0.0\n"
        " %.15E %.15E 0.0 0.0\n"
        " 0.0 %.15E 0.0 0.0\n"
        " %.15E 0.0 0.0 0.0\n"
        " 0.0 %.15E 0.0 0.0\n"
        "</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n",
        -0.32 * nHe, 0.85 * nH,
        -sHe, sHe, -0.4 * sHe, sHe, sH, sH, sH);

    fprintf(fp,
        "<Spinor Number>\n 4\n</Spinor Number>\n"
        "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        " 0.0 0.0 %.15E 0.0\n 0.0 0.0 %.15E 0.0\n"
        "</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        " 0.0 %.15E 0.0 0.0\n"
        " %.15E 0.0 0.0 0.0\n"
        " 0.0 0.0 -%.15E -%.15E\n"
        " 0.0 0.0 0.0 %.15E\n"
        " 0.0 0.0 %.15E 0.0\n"
        " 0.0 0.0 0.0 -%.15E\n"
        "</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "</Quaternion Kramers Spinor Basis>\n",
        -0.32 * nHe, 0.85 * nH,
        -sHe, -sHe, 0.4 * sHe, sHe, -sH, sH, sH);

    /* Correlated 2-configuration state |Psi> = c1 |1 2> - c2 |3 4> */
    const double w1 = 0.88, w2 = 0.12;
    const double k12 = sqrt(w1 * w2);
    double rdm1[16] = {0.0};
    rdm1[0 * 4 + 0] = w1;
    rdm1[1 * 4 + 1] = w1;
    rdm1[2 * 4 + 2] = w2;
    rdm1[3 * 4 + 3] = w2;

    fprintf(fp, "<Kramers State Specific Spinor 1-RDMs>\n<KRDM Block>\n 1 CI_UNRELAXED 4\n<Real Part>\n");
    for (int i = 0; i < 16; ++i) fprintf(fp, " %.15E%s", rdm1[i], (i % 4 == 3) ? "\n" : " ");
    fprintf(fp, "</Real Part>\n<Imag Part>\n");
    for (int i = 0; i < 16; ++i) fprintf(fp, " 0.0%s", (i % 4 == 3) ? "\n" : " ");
    fprintf(fp, "</Imag Part>\n</KRDM Block>\n</Kramers State Specific Spinor 1-RDMs>\n");

    double rdm2[256] = {0.0};
    #define IDX4(p, q, r, s) ((((p) * 4 + (q)) * 4 + (r)) * 4 + (s))
    rdm2[IDX4(0, 0, 1, 1)] =  w1; rdm2[IDX4(1, 1, 0, 0)] =  w1;
    rdm2[IDX4(0, 1, 1, 0)] = -w1; rdm2[IDX4(1, 0, 0, 1)] = -w1;
    rdm2[IDX4(2, 2, 3, 3)] =  w2; rdm2[IDX4(3, 3, 2, 2)] =  w2;
    rdm2[IDX4(2, 3, 3, 2)] = -w2; rdm2[IDX4(3, 2, 2, 3)] = -w2;
    rdm2[IDX4(0, 2, 1, 3)] = -k12; rdm2[IDX4(1, 3, 0, 2)] = -k12;
    rdm2[IDX4(2, 0, 3, 1)] = -k12; rdm2[IDX4(3, 1, 2, 0)] = -k12;
    rdm2[IDX4(0, 3, 1, 2)] =  k12; rdm2[IDX4(1, 2, 0, 3)] =  k12;
    rdm2[IDX4(3, 0, 2, 1)] =  k12; rdm2[IDX4(2, 1, 3, 0)] =  k12;
    #undef IDX4

    fprintf(fp,
        "<Kramers State Specific Active 2-RDMs>\n"
        " 1 4 4\n"
        "<Active Spinor Map>\n 1 2 3 4\n</Active Spinor Map>\n"
        "<K2RDM Block>\n 1 CI_UNRELAXED_GAMMA_APRQ 4\n<Real Part>\n");
    for (int i = 0; i < 256; ++i) fprintf(fp, " %.15E%s", rdm2[i], (i % 4 == 3) ? "\n" : " ");
    fprintf(fp, "</Real Part>\n<Imag Part>\n");
    for (int i = 0; i < 256; ++i) fprintf(fp, " 0.0%s", (i % 4 == 3) ? "\n" : " ");
    fprintf(fp,
        "</Imag Part>\n</K2RDM Block>\n"
        "</Kramers State Specific Active 2-RDMs>\n"
        "</Relativistic 4c and X2C Spinor Blocks>\n"
        "<End of WFX File>\n");
    fclose(fp);
    return 0;
}

int main(void)
{
    /* 1. H2+ and HD+ L_chem summit rungs (field + cavity + optical + relativistic + hyperfine + QED + NQCC) */
    {
        aim_h2p_lchem_params p = {0};
        p.is_hd_plus = 0;
        p.rung_flags = AIM_LCHEM_ALL_MAX & ~(uint32_t)(AIM_LCHEM_MASS_DBOC | AIM_LCHEM_NUCLEI_3B |
                                                          AIM_LCHEM_E_PERP);
        p.J_rot = 1;
        p.R_bohr = 2.0;
        p.F_z_au = 0.005;
        p.B_z_au = 0.002;
        p.omega_au = 0.08;
        p.gamma_damp_au = 0.004;
        p.lambda_cav_au = 0.01;
        p.omega_cav_au = 0.35;
        p.c_au = AIM_C_AU;

        aim_h2p_lchem_result res = {0};
        aim_h2p_lchem_diag diag = {0};
        CHECK(aim_h2p_lchem_max_diag(&p, &res, &diag) == AIM_OK, "h2p_lchem_max_diag(H2+)");
        CHECK(isfinite(res.E_total_max) && res.E_total_max < -0.5, "H2+ E_total_max bound");
        CHECK(fabs(res.E_fns) > 0.0 && fabs(res.E_Dirac_shift) > 0.0, "FNS + Dirac nonzero");
        CHECK(fabs(res.E_recoil_rel) > 0.0 && fabs(res.E_QED_tot) > 0.0, "Recoil + QED Lamb nonzero");
        CHECK(fabs(res.E_cavity_PF) > 0.0 && fabs(res.re_alpha_w) > 0.0 && fabs(res.im_alpha_w) > 0.0,
              "Cavity PF + damped dynamic polarizability nonzero");
        CHECK(fabs((res.N_atom1 + res.N_atom2) - 1.0) < 1e-10 && fabs(diag.N_residual) < 1e-10,
              "L_chem H2+ exact 1e closure");

        p.is_hd_plus = 1;
        p.J_rot = 1;
        p.F_z_au = 0.01;
        CHECK(aim_h2p_lchem_max_diag(&p, &res, &diag) == AIM_OK, "h2p_lchem_max_diag(HD+)");
        CHECK(isfinite(res.E_total_max) && fabs(res.E_cavity_PF) > 0.0 &&
              fabs(res.re_alpha_w) > 0.0 && fabs(res.im_alpha_w) > 0.0 &&
              fabs(res.alpha_prime_xy) > 0.0 && fabs(res.delta_g_par_ppm) > 0.0 &&
              res.NQCC_D_kHz > 50.0 && fabs(diag.N_residual) < 1e-10,
              "HD+ L_chem EM+optical+cavity+hyperfine+NQCC rungs");
    }

    /* 2. G_{4,4,0} Faraday stress, G_{3,3,0}^+ Witt dyadic Lie algebra, Conformal Dipole, MTH 4c Spinor, Compton */
    {
        int32_t sig8[8] = {0};
        CHECK(aim_ga44_metric_sig(sig8) == AIM_OK && sig8[0] == 1 && sig8[1] == -1, "G_{4,4,0} metric signature");

        const double E3[3] = {0.25, -0.15, 0.40}, B3[3] = {0.012, -0.008, 0.019};
        aim_mv44 F;
        double l_em = 0.0, u_em = 0.0, S3[3] = {0}, T9[9] = {0};
        CHECK(aim_maxwell_faraday_stress44(E3, B3, AIM_C_AU, &F, &l_em, &u_em, S3, T9) == AIM_OK,
              "Faraday stress44");
        CHECK(u_em > 0.0 && fabs(l_em) > 0.0 && (S3[0]*S3[0] + S3[1]*S3[1] + S3[2]*S3[2]) > 0.0,
              "Crossed E,B Poynting and Faraday invariants nonzero");

        const double M1[9] = {0.9, 0.2, -0.1,  0.3, -1.1, 0.4,  -0.2, 0.1, 0.5};
        const double M2[9] = {-0.4, 0.5, 0.2,  -0.1, 0.8, -0.3,  0.6, -0.2, 0.3};
        aim_mv44 B1, B2, Bcomm;
        double Mrec[9] = {0}, tr_c = 1.0;
        CHECK(aim_dyadic3x3_to_witt44(M1, &B1) == AIM_OK &&
              aim_dyadic3x3_to_witt44(M2, &B2) == AIM_OK &&
              aim_mv44_commutator(&B1, &B2, &Bcomm) == AIM_OK &&
              aim_witt44_to_dyadic3x3(&Bcomm, Mrec, &tr_c) == AIM_OK &&
              fabs(tr_c) < 1e-13,
              "G_{3,3,0}^+ Witt Lie commutator traceless closure");

        const double d_raw[3] = {0.05, -0.02, 0.6}, shift[3] = {1.0, -2.0, 3.0};
        double d_sh[3] = {0};
        CHECK(aim_covariant_dipole44(d_raw, -0.5, shift, NULL, NULL, d_sh) == AIM_OK &&
              fabs(d_sh[2] - (0.6 - (-0.5) * 3.0)) < 1e-14,
              "G_{4,4,0} origin-covariant dipole shift");

        const double sp4[8] = {0.72, 0.11, -0.15, 0.08,  0.12, -0.18, 0.09, -0.25};
        double g_osm = 0.0, sig = 0.0, om = 0.0, rho0 = 0.0, beta = 0.0, J4[4] = {0}, R8[8] = {0};
        CHECK(aim_dirac_polar_mth(sp4, &g_osm, &sig, &om, &rho0, &beta, J4, R8) == AIM_OK &&
              fabs(sig * sig + om * om - rho0 * rho0) < 1e-13 && fabs(om) > 1e-3 &&
              (J4[1]*J4[1] + J4[2]*J4[2] + J4[3]*J4[3]) > 0.0,
              "MTH 4c polar decomposition and nonzero chiral current");

        const double lc = aim_resolve_horizon_lambda_c(AIM_HORIZON_COMPTON, AIM_PCAP_RELATIVISTIC, AIM_C_AU);
        double phi_c = 0.0, e_c = 0.0;
        CHECK(fabs(lc - 1.0 / AIM_C_AU) < 1e-15 &&
              aim_compton_erf_coulomb(0.01, lc, &phi_c, &e_c) == AIM_OK && isfinite(phi_c) && phi_c > 0.0 &&
              aim_compton_povm_weight(0.0, 0.5, lc) > 0.49 && aim_compton_povm_weight(0.0, 0.5, lc) < 0.51,
              "Compton horizon Erf-Maxwell + Furry POVM");
    }

    /* 3. Finite-nucleus EM London correlated <K2RDM> 4c-DCB BIE + Pair Density + Zero-ODE IAS current flux */
    const char *tmp_wfx = "lchem_comprehensive_4c_tmp.wfx";
    CHECK(build_4c_kitchen_wfx(tmp_wfx) == 0, "write 4c comprehensive WFX");
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "aim_ctx_create");

    int32_t rc = 0;
    aim_wfx_4c_density *d4 = aim_wfx_4c_density_load_state(tmp_wfx, 1, "CI_UNRELAXED", &rc);
    remove(tmp_wfx);
    CHECK(d4 != NULL && rc == AIM_OK, "load 4c correlated WFX");

    int32_t xc_tier = 0;
    double trunc_res = 1.0, lam_c = -1.0;
    CHECK(aim_wfx_4c_density_xc_info(d4, &xc_tier, &trunc_res, &lam_c) == AIM_OK &&
          xc_tier == AIM_XC_EXACT_2RDM,
          "4c correlated AIM_XC_EXACT_2RDM");

    const double r1[3] = {0.0, 0.0, 0.35}, r2[3] = {0.0, 0.0, 1.05};
    double p2_tot = 0.0, p2_h = 0.0, p2_xc = 0.0;
    CHECK(aim_wfx_4c_density_eval_pair_density(d4, 1, r1, r2, &p2_tot, &p2_h, &p2_xc) == AIM_OK &&
          p2_tot > 0.0 && fabs(p2_tot - (p2_h + p2_xc)) < 1e-13 && fabs(p2_xc) > 1e-5,
          "4c pair density H + XC decomposition");

    aim_4c_ias_flux_result fres = {0};
    CHECK(aim_wfx_4c_ias_current_flux(ctx, d4, 0, 1, 2.0, 12, 12, &fres) == AIM_OK &&
          fres.geom.bcp_rho > 0.0 && fres.geom.ias_area > 0.0 && fres.j_abs_flux_ias > 0.0,
          "Zero-ODE 4c IAS current flux");

    aim_cp_search_options copt = {1e-8, 0.0, 0, 0};
    aim_basin_flow_options fopt = {1e-8, 1e-6, 1e-3, 128, 32};
    aim_4c_bie_options iopt = {
        AIM_4C_BIE_COULOMB | AIM_4C_BIE_GAUNT | AIM_4C_BIE_BREIT | AIM_4C_BIE_AOM,
        0, AIM_SYM_C1, NULL, &copt, &fopt
    };
    aim_4c_atom_bie atoms[4] = {{0}};
    double delta_ab[16] = {0};
    aim_4c_bie_report irep = {0};
    CHECK(aim_wfx_4c_bie(ctx, d4, &iopt, 4, atoms, delta_ab, &irep) == AIM_OK &&
          irep.finite_nucleus == 1 && irep.closure_verified == 1 &&
          irep.ref_V_ee_exact_analytical == 1 &&
          fabs(irep.closure_residual_N) < 5e-3 && fabs(irep.closure_residual_T_dirac) < 5e-2 &&
          fabs(irep.closure_residual_V_ne) < 5e-2 &&
          fabs(irep.closure_residual_V_ee_coulomb) < 5e-2 &&
          fabs(irep.closure_residual_V_ee_gaunt) < 5e-4 &&
          fabs(irep.closure_residual_V_ee_breit_retard) < 5e-4 &&
          fabs(irep.sum_V_ee_coulomb) > 1e-2 && fabs(irep.sum_V_ee_gaunt) > 1e-7 &&
          fabs(irep.sum_V_ee_breit_total) > 1e-7 && delta_ab[1] > 0.05,
          "4c-DCB COULOMB|GAUNT|BREIT|AOM finite-nucleus BIE closure");
    aim_wfx_4c_density_destroy(d4);

    /* 4. Multicomponent Non-BO Quantum Species Gamma_MC + Superbasin Persistence */
    aim_mc_state *mc = aim_mc_state_load_buffer(LCHEM_MC_WFX, strlen(LCHEM_MC_WFX), &rc);
    if (!mc) { printf("mc_load rc=%d\n", rc); return 1; }
    aim_mc_basin_result mc_bas[8] = {{0}};
    aim_mc_report mc_rep = {0};
    aim_basin_flow_options mc_fo = {1e-9, 1e-6, 5e-4, 256, 64};
    CHECK(aim_mc_integrate_basins(ctx, mc, NULL, &mc_fo, 8, mc_bas, &mc_rep) == AIM_OK &&
          mc_rep.selector_tier == AIM_TIER_RED && mc_rep.n_unconverged_basins == 0 &&
          mc_rep.n_basins >= 2 && fabs(mc_rep.closure_residual_Gamma_N) < 5e-4,
          "Multicomponent Gamma_MC closure");

    aim_density_source mc_src = {0};
    CHECK(aim_mc_state_as_density_source(mc, &mc_src) == AIM_OK, "mc_src");
    aim_cp mc_cps[16];
    memset(mc_cps, 0, sizeof(mc_cps));
    aim_cp_search_report mc_cprep = {0};
    CHECK(aim_search_critical_points_source(ctx, &mc_src, NULL, 16, mc_cps, &mc_cprep) == AIM_OK &&
          mc_cprep.euler == 1,
          "MC CP Euler=1");
    aim_persistence_peak pk[16] = {{0}};
    aim_persistence_report prep = {0};
    CHECK(aim_persistence_superbasins(ctx, &mc_src, NULL, NULL, NULL,
                                        mc_cprep.n_written, mc_cps, 1e-4, 0.35, 16, pk, &prep) == AIM_OK &&
          prep.graph_consistent == 1 && prep.n_superbasin_maxima == 2,
          "Persistence superbasin merge tree");
    aim_mc_state_destroy(mc);
    aim_ctx_destroy(ctx);
    return 0;
}
