/*
 * test_mc_state_source.c - aim_mc_state_attach_electrons_wfn and aim_mc_state_as_kinetic_source: the electrons of a
 * multicomponent state from a wavefunction, and the kinetic densities of the whole state as a callback.
 *
 * The electrons are a borrowed wavefunction; the state's kinetic callback is then, with the electrons alone, the G and K of
 * aim_eval_density_batch of that wavefunction, and with a quantum proton added it is the sum of the species' own G and K
 * that aim_mc_state_eval_point reports. A second wavefunction attached over the first replaces the electrons: their count,
 * the trace of Gamma_MC (the electrons plus m_e / m_p for the proton) and the electronic kinetic densities are those of the second.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int expect(int cond, const char *msg)
{
    if (!cond) fprintf(stderr, "FAIL: %s\n", msg);
    return cond;
}

static int nearly_equal(double got, double want, double rel)
{
    return fabs(got - want) <= rel * fabs(want) + 1e-16;
}

int main(void)
{
    const double m_proton = AIM_M_PROTON_AU;
    int rc_main = 1;
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    int32_t st = AIM_OK;
    aim_wfn *lih = aim_wfn_load_file(AIM_SOURCE_DIR "/tests/data/lih_rhf_631gs.wfx", NULL, NULL, NULL, &st);
    const double z2[2] = {1.0, 1.0}, xyz2[6] = {0.0, 0.0, -0.7, 0.0, 0.0, 0.7};
    aim_wfn *h2 = ctx ? aim_wfn_from_geometry(ctx, 2, z2, xyz2, 0, 1, NULL) : NULL;
    aim_mc_state *mc = aim_mc_state_create("body_frame", AIM_MC_NORM_PARTICLE_COUNTING, NULL);
    double *scratch = NULL;
    if (!expect(ctx != NULL && lih != NULL && st == AIM_OK && h2 != NULL && mc != NULL, "LiH, H2 and an empty multicomponent state")) goto done;

    /* refusals, and an empty state has no kinetic callback */
    aim_kinetic_eval_fn kin = NULL;
    aim_int n_scratch = -1;
    if (!expect(aim_mc_state_attach_electrons_wfn(NULL, lih) == AIM_ERR_ARG && aim_mc_state_attach_electrons_wfn(mc, NULL) == AIM_ERR_ARG,
                "attach: no state or no wavefunction is AIM_ERR_ARG")) goto done;
    if (!expect(aim_mc_state_as_kinetic_source(mc, &kin, &n_scratch) == AIM_ERR_ARG && kin == NULL,
                "a state without a species has no kinetic callback")) goto done;

    /* the electrons of LiH: four of them, the trace of Gamma_MC four, and the kinetic callback is that of the wavefunction */
    aim_mc_state_info info;
    if (!expect(aim_mc_state_attach_electrons_wfn(mc, lih) == AIM_OK && aim_mc_state_get_info(mc, &info) == AIM_OK &&
                info.has_electrons == 1 && info.total_species == 1 && info.n_quantum_species == 0 && info.n_electrons == 4.0 &&
                nearly_equal(info.tr_gamma_mc, 4.0, 1e-14), "attach LiH: one species, four electrons, tr Gamma_MC = 4")) goto done;
    if (!expect(aim_mc_state_as_kinetic_source(NULL, &kin, &n_scratch) == AIM_ERR_ARG &&
                aim_mc_state_as_kinetic_source(mc, NULL, &n_scratch) == AIM_ERR_ARG &&
                aim_mc_state_as_kinetic_source(mc, &kin, NULL) == AIM_ERR_ARG &&
                aim_mc_state_as_kinetic_source(mc, &kin, &n_scratch) == AIM_OK && kin != NULL && n_scratch > 0,
                "kinetic source: a missing state or output is refused; the state gives a callback and its scratch size")) goto done;
    aim_density_source dsrc;
    if (!expect(aim_mc_state_as_density_source(mc, &dsrc) == AIM_OK && dsrc.n_scratch == n_scratch && dsrc.n_centers == 2,
                "the density source of the state asks the same scratch, and has the two nuclei as centers")) goto done;
    scratch = (double *)calloc((size_t)n_scratch, sizeof(double));
    if (!expect(scratch != NULL, "scratch")) goto done;
    const double pts[9] = {0.30, 0.20, 0.90, -0.40, 0.10, 1.80, 0.05, -0.05, 0.10};
    for (int i = 0; i < 3; ++i) {
        double G = 0.0, K = 0.0, rho = 0.0, g[3], H[9], lap = 0.0, Gb = 0.0, Kb = 0.0;
        if (!expect(kin(mc, pts + 3 * i, scratch, &G, &K) == AIM_OK &&
                    aim_eval_density_batch(ctx, lih, 1, pts + 3 * i, 2, 1, &rho, g, H, &lap, &Gb, &Kb) == AIM_OK &&
                    nearly_equal(G, Gb, 1e-13) && nearly_equal(K, Kb, 1e-13) && Gb > 0.0,
                    "kinetic callback of the electrons: the G and K of the wavefunction")) {
            fprintf(stderr, "      point %d: callback G %.12g K %.12g, wavefunction G %.12g K %.12g\n", i, G, K, Gb, Kb);
            goto done;
        }
    }

    /* a quantum proton at the position of the H nucleus: the callback is the sum of the species' kinetic densities, and
     * Gamma_MC is the electron density plus m_e / m_p times the proton density. The centers of dsrc are the state's own
     * array, which adding a species frees and builds again (as it changes the scratch size, which the test asks for again
     * below): the position of the H nucleus is copied, and dsrc is not read after the species is added. Reading it through
     * a pointer, as this test did, is a read of freed memory that only a sanitizer sees. */
    const double cH[3] = {dsrc.center_xyz[3], dsrc.center_xyz[4], dsrc.center_xyz[5]};
    const double c_s = pow(2.0 * 50.0 / 3.14159265358979323846, 0.75);
    const int32_t prim_type[1] = {1};
    const double prim_exp[1] = {50.0}, occ[1] = {1.0}, mo[1] = {c_s}, cx[3] = {cH[0], cH[1], cH[2]};
    if (!expect(aim_mc_state_add_species_gto(mc, "H+", m_proton, 1.0, 0.5, AIM_MC_FERMION, 1.0, 1, cx, prim_type, prim_exp, 1, occ, mo, NULL) == AIM_OK &&
                aim_mc_state_get_info(mc, &info) == AIM_OK && info.total_species == 2 && info.n_quantum_species == 1 &&
                nearly_equal(info.tr_gamma_mc, 4.0 + 1.0 / m_proton, 1e-14), "add the proton: two species, tr Gamma_MC = 4 + m_e / m_p")) goto done;
    free(scratch);
    n_scratch = -1;
    if (!expect(aim_mc_state_as_kinetic_source(mc, &kin, &n_scratch) == AIM_OK && n_scratch > 0, "kinetic source of the two species")) goto done;
    scratch = (double *)calloc((size_t)n_scratch, sizeof(double));
    if (!expect(scratch != NULL, "scratch of the two species")) goto done;
    const double near_proton[3] = {cH[0], cH[1], cH[2] + 0.05};
    {
        double G = 0.0, K = 0.0, gamma = 0.0, rho_s[2], G_s[2], K_s[2];
        if (!expect(kin(mc, near_proton, scratch, &G, &K) == AIM_OK &&
                    aim_mc_state_eval_point(mc, near_proton, &gamma, NULL, NULL, rho_s, G_s, K_s) == AIM_OK &&
                    nearly_equal(G, G_s[0] + G_s[1], 1e-13) && nearly_equal(K, K_s[0] + K_s[1], 1e-13) && G_s[1] > 10.0 * G_s[0] &&
                    nearly_equal(gamma, rho_s[0] + rho_s[1] / m_proton, 1e-13) && rho_s[1] > 100.0,
                    "two species: the callback is the sum of the species' G and K, Gamma_MC the electrons plus m_e / m_p of the proton")) {
            fprintf(stderr, "      callback G %.12g K %.12g, species G %.12g + %.12g, K %.12g + %.12g, gamma %.12g\n", G, K, G_s[0], G_s[1],
                    K_s[0], K_s[1], gamma);
            goto done;
        }
    }

    /* attaching H2 over LiH replaces the electrons: two of them, the proton kept, and the electronic G is that of H2 */
    if (!expect(aim_mc_state_attach_electrons_wfn(mc, h2) == AIM_OK && aim_mc_state_get_info(mc, &info) == AIM_OK &&
                info.n_electrons == 2.0 && info.total_species == 2 && nearly_equal(info.tr_gamma_mc, 2.0 + 1.0 / m_proton, 1e-14),
                "attach H2 over LiH: two electrons, the proton kept, tr Gamma_MC = 2 + m_e / m_p")) goto done;
    free(scratch);
    n_scratch = -1;
    if (!expect(aim_mc_state_as_kinetic_source(mc, &kin, &n_scratch) == AIM_OK && n_scratch > 0, "kinetic source after the replacement")) goto done;
    scratch = (double *)calloc((size_t)n_scratch, sizeof(double));
    if (!expect(scratch != NULL, "scratch after the replacement")) goto done;
    {
        const double p[3] = {0.1, -0.1, 0.4};
        double G = 0.0, K = 0.0, rho_s[2], G_s[2], K_s[2], gamma = 0.0;
        double rho = 0.0, g[3], H[9], lap = 0.0, Gb = 0.0, Kb = 0.0;
        if (!expect(kin(mc, p, scratch, &G, &K) == AIM_OK && aim_mc_state_eval_point(mc, p, &gamma, NULL, NULL, rho_s, G_s, K_s) == AIM_OK &&
                    aim_eval_density_batch(ctx, h2, 1, p, 2, 1, &rho, g, H, &lap, &Gb, &Kb) == AIM_OK &&
                    nearly_equal(G_s[0], Gb, 1e-13) && nearly_equal(K_s[0], Kb, 1e-13) && nearly_equal(rho_s[0], rho, 1e-13) && nearly_equal(G, G_s[0] + G_s[1], 1e-13),
                    "after the replacement the electronic species is H2: its density, G and K, and the callback is the sum")) {
            fprintf(stderr, "      electronic G %.12g (H2 %.12g), rho %.12g (H2 %.12g)\n", G_s[0], Gb, rho_s[0], rho);
            goto done;
        }
    }

    printf("PASS: multicomponent state: electrons attached from a wavefunction, replaced, and the kinetic callback is the sum of the species\n");
    rc_main = 0;
done:
    free(scratch);
    aim_mc_state_destroy(mc);
    aim_wfn_destroy(h2);
    aim_wfn_destroy(lih);
    aim_ctx_destroy(ctx);
    return rc_main;
}
