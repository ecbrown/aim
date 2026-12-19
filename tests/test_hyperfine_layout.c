/*
 * test_hyperfine_layout.c -- the spin-dipole and paramagnetic spin-orbit matrices of a nucleus are a function of the molecule
 *
 * The McMurchie-Davidson tables of the two-centre integrals <a| (3 r r - r^2) / r^5 |b> and <a| l_C / r_C^3 |b> are laid out for
 * the pair they are generated for, and were read back with the dimensions of the largest angular momentum of the basis: the
 * s-p, p-p and higher pairs read past the table into the heap, and the tensors that depend on them (the dipolar and the
 * paramagnetic parts of J(A,B) and of the hyperfine A) changed from one call to the next. This test calls the same
 * computation twice, each on its own wavefunction and context, and requires the same numbers; it checks that the isotropic
 * J of the basin terms closes onto the total (the sum over the basins of the isotropic terms is J), which a mismatched
 * matrix does not; and that the dipolar hyperfine tensor of the methyl radical is traceless and of the size of an
 * ordinary hyperfine anisotropy (it was 3e8 MHz).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(c, ...) \
    do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

static int j_water(aim_nmr_j_pair_result *pairs, aim_nmr_j_report *rep)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx) return 1;
    const double z[3] = {8.0, 1.0, 1.0};
    const double xyz[9] = {0.0, 0.0, 0.22, 1.43, 0.0, -0.89, -1.43, 0.0, -0.89};
    aim_wfn *w = aim_wfn_from_geometry(ctx, 3, z, xyz, 0, 1, NULL);
    const int rc = w ? aim_eval_nmr_j_coupling(ctx, w, NULL, 3, 12, pairs, NULL, rep) : 1;
    aim_wfn_destroy(w);
    aim_ctx_destroy(ctx);
    return rc != AIM_OK;
}

static int epr_methyl(aim_epr_nucleus_result *nuc, aim_epr_hyperfine_report *rep)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx) return 1;
    const double r_ch = 2.040;
    const double z[4] = {6.0, 1.0, 1.0, 1.0};
    const double xyz[12] = {0.0, 0.0, 0.0, r_ch, 0.0, 0.0, -0.5 * r_ch, 0.8660254037844386 * r_ch, 0.0,
                            -0.5 * r_ch, -0.8660254037844386 * r_ch, 0.0};
    aim_wfn *w = aim_wfn_from_geometry(ctx, 4, z, xyz, 0, 2, NULL);
    const int rc = w ? aim_eval_epr_hyperfine(ctx, w, NULL, 16, nuc, NULL, rep) : 1;
    aim_wfn_destroy(w);
    aim_ctx_destroy(ctx);
    return rc != AIM_OK;
}

int main(void)
{
    aim_nmr_j_pair_result p1[3], p2[3];
    aim_nmr_j_report r1, r2;
    memset(p1, 0, sizeof(p1)); memset(p2, 0, sizeof(p2));
    CHECK(j_water(p1, &r1) == 0 && j_water(p2, &r2) == 0, "J coupling of water");
    double dj = 0.0, jmax = 0.0;
    for (int p = 0; p < 3; ++p) {
        const double *t1[5] = {p1[p].J_dso_hz, p1[p].J_pso_hz, p1[p].J_fc_hz, p1[p].J_sd_hz, p1[p].J_fc_sd_cross_hz};
        const double *t2[5] = {p2[p].J_dso_hz, p2[p].J_pso_hz, p2[p].J_fc_hz, p2[p].J_sd_hz, p2[p].J_fc_sd_cross_hz};
        for (int t = 0; t < 5; ++t)
            for (int i = 0; i < 9; ++i) {
                if (fabs(t1[t][i] - t2[t][i]) > dj) dj = fabs(t1[t][i] - t2[t][i]);
                if (fabs(t1[t][i]) > jmax) jmax = fabs(t1[t][i]);
            }
    }
    printf("water J(A,B): two calls differ by %.2e Hz (largest tensor element %.1f Hz), closure of the basin terms %.2e Hz\n", dj, jmax,
           r1.max_closure_error_hz);
    CHECK(dj < 1e-9, "the same computation gives different couplings: %.3e Hz", dj);
    CHECK(r1.max_closure_error_hz < 0.2 && r2.max_closure_error_hz < 0.2, "the basin terms do not close onto the total: %.3e %.3e Hz",
          r1.max_closure_error_hz, r2.max_closure_error_hz);
    CHECK(jmax < 2000.0, "a coupling tensor element of %.3e Hz", jmax);

    aim_epr_nucleus_result n1[4], n2[4];
    aim_epr_hyperfine_report e1, e2;
    memset(n1, 0, sizeof(n1)); memset(n2, 0, sizeof(n2));
    CHECK(epr_methyl(n1, &e1) == 0 && epr_methyl(n2, &e2) == 0, "hyperfine of the methyl radical");
    double da = 0.0, amax = 0.0, tr = 0.0;
    for (int a = 0; a < 4; ++a) {
        for (int i = 0; i < 9; ++i) {
            if (fabs(n1[a].A_sd_mhz[i] - n2[a].A_sd_mhz[i]) > da) da = fabs(n1[a].A_sd_mhz[i] - n2[a].A_sd_mhz[i]);
            if (fabs(n1[a].A_pso_mhz[i] - n2[a].A_pso_mhz[i]) > da) da = fabs(n1[a].A_pso_mhz[i] - n2[a].A_pso_mhz[i]);
            if (fabs(n1[a].A_sd_mhz[i]) > amax) amax = fabs(n1[a].A_sd_mhz[i]);
        }
        const double t = fabs(n1[a].A_sd_mhz[0] + n1[a].A_sd_mhz[4] + n1[a].A_sd_mhz[8]);
        if (t > tr) tr = t;
    }
    printf("methyl radical hyperfine: two calls differ by %.2e MHz, largest dipolar element %.1f MHz, trace %.1e MHz\n", da, amax, tr);
    CHECK(da < 1e-9, "the same computation gives different hyperfine tensors: %.3e MHz", da);
    CHECK(amax < 1000.0, "a dipolar hyperfine element of %.3e MHz", amax);
    CHECK(tr < 1e-8, "the dipolar hyperfine tensor is not traceless: %.3e MHz", tr);
    printf("test_hyperfine_layout: ok\n");
    return 0;
}
