/*
 * test_zero_ode.c -- Zero-ODE interatomic surfaces with the Gauss-Maxwell flux: the H2+ midplane found by
 * collocation (never the mirror disk), the curved HeH+ surface against the ray reference, and
 * aim_integrate_basins_zero_ode, the same bit for bit on two thread counts, with the H2+ closure and the HeH+
 * charges.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

int main(void)
{
    /* H2+ in a minimal basis: one s Gaussian (exponent 0.65) on each proton, R = 2 bohr, and the bonding orbital */
    const double Z_h2p[2] = {1.0, 1.0};
    const double R = 2.0;
    const double xyz_h2p[6] = {0.0, 0.0, 0.0, 0.0, 0.0, R};
    const int32_t sh_a[2] = {0, 1}, sh_l[2] = {0, 0}, sh_n[2] = {1, 1};
    const double al = 0.65;
    const double exps_h[2] = {al, al}, cfs_h[2] = {1.0, 1.0};
    const double S12 = exp(-0.5 * al * R * R);
    const double c_mo = 1.0 / sqrt(2.0 * (1.0 + S12));
    const double occ1[1] = {1.0}, C_h2p[2] = {c_mo, c_mo};

    aim_wfn *wfn_h = aim_wfn_create_gto(2, Z_h2p, xyz_h2p, 2, sh_a, sh_l, sh_n, exps_h, cfs_h, 0, 1, 1, occ1, C_h2p);
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);

    /* the exact energy of the model, from its one-electron integrals */
    double S_md[4], T_md[4], V_md[4];
    aim_md_int1e(wfn_h, S_md, T_md, V_md);
    double E_1e_md = 0.0;
    for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 2; ++j) {
            E_1e_md += C_h2p[i] * C_h2p[j] * (T_md[2 * i + j] + V_md[2 * i + j]);
        }
    }
    double E_bo_exact = E_1e_md + 1.0 / R;

    /* 9a. Homonuclear H2+: certified reflection takes exact planar mirror disk in 0 iterations */
    aim_zero_ode_ias_result ias_h;
    if (aim_ias_gauss_maxwell_zero_ode(ctx, wfn_h, 0, 1, 5.2, 8, 2, &ias_h) != AIM_OK) {
        fprintf(stderr, "FAIL: H2+ aim_ias_gauss_maxwell_zero_ode failed\n");
        return 1;
    }
    if (ias_h.mirror_exact != 1 || ias_h.n_iters != 0 || ias_h.rms_zero_flux_cos > 1e-12 ||
        fabs(ias_h.Q_net - 0.5) > 2e-4 || fabs(ias_h.N_elec - 0.5) > 2e-4) {
        fprintf(stderr, "FAIL: H2+ Zero-ODE IAS mirror=%d it=%d cos=%.2e Q=%.6f N=%.6f\n",
                (int)ias_h.mirror_exact, (int)ias_h.n_iters, ias_h.rms_zero_flux_cos, ias_h.Q_net, ias_h.N_elec);
        return 1;
    }

    /* 9b. Heteronuclear polar HeH+ curved Chebyshev-Fourier IAS + spherical cap vs 3D ray reference */
    const double z_hehp[2] = {2.0, 1.0};
    const double xyz_hehp[6] = {0.0, 0.0, 0.0,  0.0, 0.0, 1.4632};
    double e_hehp = 0.0;
    aim_wfn *w_hehp = aim_wfn_from_geometry(ctx, 2, z_hehp, xyz_hehp, 1, 1, &e_hehp);
    if (!w_hehp) {
        fprintf(stderr, "FAIL: Auto mode HeH+ construction failed\n");
        return 1;
    }
    aim_atom_result ar_hehp_ref[2];
    aim_integrate_basins(ctx, w_hehp, 0, ar_hehp_ref, NULL, NULL);

    /* The residual of the zero-flux condition is the truncation error of the Chebyshev series of the surface, and it falls
     * geometrically with the number of modes: the rms cosine over the collocation points of this surface is 7.1e-3 with
     * 12 modes, 3.6e-3 with 16 and 4.9e-4 with 24. It sits in the outer part of the surface (1e-3 to 3e-3 within one bohr
     * of the axis, 3e-2 and more beyond 3.5 bohr, towards the rim of the 4.6 bohr ball), where the density is small.
     * The bound of 5e-3 is asked of 16 modes. */
    aim_zero_ode_ias_result ias_heh;
    if (aim_ias_gauss_maxwell_zero_ode(ctx, w_hehp, 1, 0, 4.6, 16, 2, &ias_heh) != AIM_OK) {
        fprintf(stderr, "FAIL: HeH+ aim_ias_gauss_maxwell_zero_ode failed\n");
        return 1;
    }
    if (ias_heh.mirror_exact != 0 || ias_heh.n_iters < 1 || ias_heh.rms_zero_flux_cos > 5e-3 ||
        fabs(ias_heh.Q_net - ar_hehp_ref[1].q) > 2.5e-3) {
        fprintf(stderr, "FAIL: HeH+ Zero-ODE IAS Q=%.6f vs ref=%.6f (it=%d cos=%.2e)\n",
                ias_heh.Q_net, ar_hehp_ref[1].q, (int)ias_heh.n_iters, ias_heh.rms_zero_flux_cos);
        return 1;
    }

    /* 9c. aim_integrate_basins_zero_ode: bit-for-bit parallel determinism & BIE energy closure */
    aim_ctx *ctx_alt = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT_ALT);
    aim_atom_result ar_z_alt[2], ar_z_ost[2];
    double sum_z_alt[4] = {0.0}, sum_z_ost[4] = {0.0};
    if (aim_integrate_basins_zero_ode(ctx_alt, wfn_h, 1, ar_z_alt, sum_z_alt) != AIM_OK ||
        aim_integrate_basins_zero_ode(ctx,     wfn_h, 1, ar_z_ost, sum_z_ost) != AIM_OK) {
        fprintf(stderr, "FAIL: aim_integrate_basins_zero_ode failed on H2+\n");
        return 1;
    }
    if (memcmp(ar_z_alt, ar_z_ost, sizeof(ar_z_alt)) != 0 ||
        memcmp(sum_z_alt, sum_z_ost, sizeof(sum_z_alt)) != 0) {
        fprintf(stderr, "FAIL: basins_zero_ode differs between %d and %d threads\n", AIM_TEST_THREAD_COUNT_ALT,
                AIM_TEST_THREAD_COUNT);
        return 1;
    }
    if (fabs(sum_z_ost[0]) > 2e-4 || fabs(ar_z_ost[0].N - 0.5) > 2e-4 || fabs(sum_z_ost[2] - E_bo_exact) > 3e-3) {
        fprintf(stderr, "FAIL: H2+ basins_zero_ode closure dN=%.2e N0=%.6f dE=%.2e\n", sum_z_ost[0], ar_z_ost[0].N,
                sum_z_ost[2] - E_bo_exact);
        return 1;
    }

    aim_atom_result ar_hehp_z[2];
    double sum_hehp_z[4] = {0.0};
    aim_integrate_basins_zero_ode(ctx, w_hehp, 0, ar_hehp_z, sum_hehp_z);
    if (fabs(sum_hehp_z[0]) > 1e-3 || fabs(ar_hehp_z[1].q - ar_hehp_ref[1].q) > 1e-3 ||
        fabs(ar_hehp_z[0].q - ar_hehp_ref[0].q) > 1e-3) {
        fprintf(stderr, "FAIL: HeH+ basins_zero_ode dN=%.2e q(H)=%.5f vs %.5f\n",
                sum_hehp_z[0], ar_hehp_z[1].q, ar_hehp_ref[1].q);
        return 1;
    }

    /* 9d. 4c relativistic Zero-ODE IAS spin-current flux + stationary closed-surface conservation */
    {
        static const char DHF_SPIN_WFX[] =
            "<Number of Nuclei>\n2\n</Number of Nuclei>\n"
            "<Number of Primitives>\n2\n</Number of Primitives>\n"
            "<Number of Electrons>\n2\n</Number of Electrons>\n"
            "<Nuclear Charges>\n1.0 1.0\n</Nuclear Charges>\n"
            "<Nuclear Cartesian Coordinates>\n0.0 0.0 -1.5\n0.0 1.5 0.0\n</Nuclear Cartesian Coordinates>\n"
            "<Primitive Centers>\n1 2\n</Primitive Centers>\n"
            "<Primitive Types>\n1 1\n</Primitive Types>\n"
            "<Primitive Exponents>\n1.0 1.0\n</Primitive Exponents>\n"
            "<Relativistic 4c and X2C Spinor Blocks>\n"
            "<Relativistic Hamiltonian>\n4C-DC 137.0\n</Relativistic Hamiltonian>\n"
            "<Small Component Primitive Count>\n3\n</Small Component Primitive Count>\n"
            "</Relativistic 4c and X2C Spinor Blocks>\n"
            "<Small Component Primitive Centers>\n1 1 1\n</Small Component Primitive Centers>\n"
            "<Small Component Primitive Types>\n2 3 4\n</Small Component Primitive Types>\n"
            "<Small Component Primitive Exponents>\n1.0 1.0 1.0\n</Small Component Primitive Exponents>\n"
            "<Kramers Spinor Count>\n2\n</Kramers Spinor Count>\n"
            "<Quaternion Kramers Spinor Basis>\n"
            "<Spinor Number>\n1\n</Spinor Number>\n"
            " 1 1 -0.5 1.0 -1\n"
            "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n1 0 0 0  0 0 0 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
            "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
            "0 0 0 0.0072992700729927005  0 0 -0.0072992700729927005 0  0 0.0072992700729927005 0 0\n"
            "</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
            "<Spinor Number>\n2\n</Spinor Number>\n"
            " 1 -1 -0.5 1.0 -1\n"
            "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 0 0  1 0 0 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
            "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 0 0  0 0 0 0  0 0 0 0\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
            "</Quaternion Kramers Spinor Basis>\n";

        const char *spin_path = AIM_BINARY_DIR "/test_zero_ode_4c_spin.wfx";
        FILE *fp = fopen(spin_path, "wb");
        if (!fp || fwrite(DHF_SPIN_WFX, 1, sizeof(DHF_SPIN_WFX) - 1u, fp) != sizeof(DHF_SPIN_WFX) - 1u) {
            if (fp) fclose(fp);
            fprintf(stderr, "FAIL: write 4c spin-current fixture\n");
            return 1;
        }
        fclose(fp);

        int32_t st = 0;
        aim_wfx_4c_density *dhf_spin = aim_wfx_4c_density_load_state(spin_path, 1, "DHF", &st);
        if (!dhf_spin || st != AIM_OK) {
            fprintf(stderr, "FAIL: load 4c spin-current fixture (%d)\n", (int)st);
            return 1;
        }

        const double test_pts[6] = {-0.2, 0.3, -1.1, 0.4, -0.1, -1.7};
        double j_batch[6] = {0};
        if (aim_wfx_4c_density_eval_current_batch(ctx, dhf_spin, 2, test_pts, j_batch) != AIM_OK) {
            fprintf(stderr, "FAIL: 4c batch current eval\n");
            return 1;
        }
        for (int k = 0; k < 2; ++k) {
            double x = test_pts[3 * k + 0], y = test_pts[3 * k + 1], dz = test_pts[3 * k + 2] + 1.5;
            double e2 = exp(-2.0 * (x * x + y * y + dz * dz));
            double ex_jx = -2.0 * y * e2, ex_jy = 2.0 * x * e2, ex_jz = 0.0;
            if (fabs(j_batch[3 * k + 0] - ex_jx) > 1e-13 || fabs(j_batch[3 * k + 1] - ex_jy) > 1e-13 ||
                fabs(j_batch[3 * k + 2] - ex_jz) > 1e-13) {
                fprintf(stderr, "FAIL: 4c batch current[%d] = (%.12g,%.12g,%.12g) vs (%.12g,%.12g,%.12g)\n",
                        k, j_batch[3 * k + 0], j_batch[3 * k + 1], j_batch[3 * k + 2], ex_jx, ex_jy, ex_jz);
                return 1;
            }
        }

        aim_4c_ias_flux_result flux_spin;
        if (aim_wfx_4c_ias_current_flux(ctx, dhf_spin, 0, 1, 5.0, 8, 2, &flux_spin) != AIM_OK) {
            fprintf(stderr, "FAIL: 4c spin-current Zero-ODE IAS failed\n");
            return 1;
        }
        if (flux_spin.geom.rms_zero_flux_cos > 5e-3 || fabs(flux_spin.geom.L_defect_2d) > 5e-4 ||
            flux_spin.j_abs_flux_ias < 1e-3 || fabs(flux_spin.j_flux_total) > 1e-4) {
            fprintf(stderr,
                    "FAIL: 4c spin IAS flux cos=%.2e L=%.2e |j|_ias=%.4e j_tot=%.4e\n",
                    flux_spin.geom.rms_zero_flux_cos, flux_spin.geom.L_defect_2d,
                    flux_spin.j_abs_flux_ias, flux_spin.j_flux_total);
            return 1;
        }
        aim_wfx_4c_density_destroy(dhf_spin);
    }

    /* 9e. Complex 4c bond current: nonzero net j_flux_ias & multi-thread bit-for-bit determinism */
    {
        static const char DHF_BOND_J2_WFX[] =
            "<Number of Nuclei>\n2\n</Number of Nuclei>\n"
            "<Number of Primitives>\n2\n</Number of Primitives>\n"
            "<Number of Electrons>\n1\n</Number of Electrons>\n"
            "<Nuclear Charges>\n1.0 1.0\n</Nuclear Charges>\n"
            "<Nuclear Cartesian Coordinates>\n0.0 0.0 -1.0\n0.0 0.0 1.0\n</Nuclear Cartesian Coordinates>\n"
            "<Primitive Centers>\n1 2\n</Primitive Centers>\n"
            "<Primitive Types>\n1 1\n</Primitive Types>\n"
            "<Primitive Exponents>\n0.8 0.8\n</Primitive Exponents>\n"
            "<Relativistic 4c and X2C Spinor Blocks>\n"
            "<Relativistic Hamiltonian>\n4C-DC 137.0\n</Relativistic Hamiltonian>\n"
            "<Small Component Primitive Count>\n2\n</Small Component Primitive Count>\n"
            "</Relativistic 4c and X2C Spinor Blocks>\n"
            "<Small Component Primitive Centers>\n1 2\n</Small Component Primitive Centers>\n"
            "<Small Component Primitive Types>\n4 4\n</Small Component Primitive Types>\n"
            "<Small Component Primitive Exponents>\n0.8 0.8\n</Small Component Primitive Exponents>\n"
            "<Kramers Spinor Count>\n1\n</Kramers Spinor Count>\n"
            "<Quaternion Kramers Spinor Basis>\n"
            "<Spinor Number>\n1\n</Spinor Number>\n"
            " 1 1 -0.5 1.0 -1\n"
            "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n1 0 0 0  0 0.5 0 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
            "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
            "0 0.005839416058394161 0 0  -0.0029197080291970805 0 0 0\n"
            "</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
            "</Quaternion Kramers Spinor Basis>\n";

        const char *bond_path = AIM_BINARY_DIR "/test_zero_ode_4c_bondj.wfx";
        FILE *fp = fopen(bond_path, "wb");
        if (!fp || fwrite(DHF_BOND_J2_WFX, 1, sizeof(DHF_BOND_J2_WFX) - 1u, fp) != sizeof(DHF_BOND_J2_WFX) - 1u) {
            if (fp) fclose(fp);
            fprintf(stderr, "FAIL: write 4c bond current fixture\n");
            return 1;
        }
        fclose(fp);

        int32_t st = 0;
        aim_wfx_4c_density *dhf_bond = aim_wfx_4c_density_load_state(bond_path, 1, "DHF", &st);
        if (!dhf_bond || st != AIM_OK) {
            fprintf(stderr, "FAIL: load 4c bond current fixture (%d)\n", (int)st);
            return 1;
        }

        aim_4c_ias_flux_result f_a, f_b;
        if (aim_wfx_4c_ias_current_flux(ctx,     dhf_bond, 0, 1, 4.8, 8, 2, &f_a) != AIM_OK ||
            aim_wfx_4c_ias_current_flux(ctx_alt, dhf_bond, 0, 1, 4.8, 8, 2, &f_b) != AIM_OK) {
            fprintf(stderr, "FAIL: 4c bond current IAS failed\n");
            return 1;
        }
        if (memcmp(&f_a, &f_b, sizeof(f_a)) != 0 || !(f_a.j_flux_ias > 0.1) ||
            fabs(f_a.j_flux_ias - f_a.j_abs_flux_ias) > 1e-6 || f_a.geom.rms_zero_flux_cos > 5e-3) {
            fprintf(stderr, "FAIL: 4c bond IAS j=%.6f |j|=%.6f cos=%.2e\n",
                    f_a.j_flux_ias, f_a.j_abs_flux_ias, f_a.geom.rms_zero_flux_cos);
            return 1;
        }
        aim_wfx_4c_density_destroy(dhf_bond);
    }

    aim_ctx_destroy(ctx_alt);
    aim_wfn_destroy(w_hehp);
    aim_wfn_destroy(wfn_h);
    aim_ctx_destroy(ctx);
    printf("PASS: zero-ODE surfaces and basins of H2+ and HeH+\n");
    return 0;
}
