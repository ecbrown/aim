/*
 * test_h5_hermite_jet2.c -- Quadratic Hermite Vee approximation against direct H2O point potentials.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "aim_internal.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static int direct_electron_potential(
    const aim_wfn *wfn, const double pt[3], double *scratch, double *potential_out,
    double *rho_out, double *vxc_out)
{
    double rho = 0.0, vne = 0.0, vh = 0.0, vxc = 0.0;
    aim_eval_wfn_bie_potentials_point(wfn, pt, scratch, &rho, &vne, &vh, &vxc);
    (void)vne;
    if (!(rho > 1e-14) || !isfinite(rho) || !isfinite(vh) || !isfinite(vxc)) return 0;
    if (potential_out) *potential_out = 2.0 * vh / rho;
    if (rho_out) *rho_out = rho;
    if (vxc_out) *vxc_out = vxc;
    return 1;
}

int main(void)
{
    char path[1024];
    int32_t fmt = 0, rep = 0, st = 0;
    double oerr = 1.0;
    (void)snprintf(path, sizeof(path), "%s/tests/data/h2o_rhf_631gs.wfx", AIM_SOURCE_DIR);
    aim_wfn *wfn = aim_wfn_load_file(path, &fmt, &oerr, &rep, &st);
    if (!wfn || wfn->nao <= 0 || wfn->n_xc_modes < 0 || wfn->n_no < 0) {
        fprintf(stderr, "FAIL: could not load the H2O WFX fixture for the Hermite test\n");
        aim_wfn_destroy(wfn);
        return 1;
    }

    const size_t n_modes = (size_t)wfn->n_xc_modes;
    const size_t nao = (size_t)wfn->nao;
    const size_t n_no = (size_t)wfn->n_no;
    if (n_modes >= SIZE_MAX / (10u * sizeof(double)) || nao >= SIZE_MAX ||
        n_modes > SIZE_MAX - nao - 1u || n_no > SIZE_MAX / 2u ||
        nao + n_modes > SIZE_MAX - 2u * n_no) {
        fprintf(stderr, "FAIL: H2O Hermite test scratch size overflow\n");
        aim_wfn_destroy(wfn);
        return 1;
    }
    const size_t jet_len = 10u * (1u + n_modes);
    const size_t direct_len = nao + 1u + n_modes;
    const size_t pair_len = nao + n_modes + 2u * n_no;
    if (jet_len > SIZE_MAX / sizeof(double) || direct_len > SIZE_MAX / sizeof(double) ||
        pair_len > SIZE_MAX / sizeof(double) || nao > SIZE_MAX / sizeof(int32_t)) {
        fprintf(stderr, "FAIL: H2O Hermite test allocation size overflow\n");
        aim_wfn_destroy(wfn);
        return 1;
    }
    double *jet = (double *)calloc(jet_len, sizeof(double));
    double *fine_jet = (double *)calloc(jet_len, sizeof(double));
    double *direct_scratch = (double *)calloc(direct_len, sizeof(double));
    double *pair_scratch = (double *)calloc(pair_len, sizeof(double));
    int32_t *indices = (int32_t *)malloc(nao * sizeof(int32_t));
    if (!jet || !fine_jet || !direct_scratch || !pair_scratch || !indices) {
        fprintf(stderr, "FAIL: H2O Hermite test allocation failed\n");
        free(jet); free(fine_jet); free(direct_scratch); free(pair_scratch); free(indices);
        aim_wfn_destroy(wfn);
        return 1;
    }

    const double center[3] = {wfn->atom_xyz[0] + 0.31, wfn->atom_xyz[1] - 0.22,
                              wfn->atom_xyz[2] + 0.17};
    const double pt[3] = {center[0] + 0.06, center[1] - 0.045, center[2] + 0.04};
    const double child_center[3] = {center[0] + 0.5 * (pt[0] - center[0]),
                                    center[1] + 0.5 * (pt[1] - center[1]),
                                    center[2] + 0.5 * (pt[2] - center[2])};
    int32_t rc = aim_eval_wfn_hermite_potentials_jet2(wfn, center, jet);
    if (rc == AIM_OK) rc = aim_eval_wfn_hermite_potentials_jet2(wfn, child_center, fine_jet);
    double rho = 0.0, vne = 0.0, direct_vh = 0.0, direct_vxc = 0.0;
    aim_eval_wfn_bie_potentials_point(wfn, pt, direct_scratch, &rho, &vne, &direct_vh, &direct_vxc);
    double fallback_rho = 0.0, fallback_vne = 0.0, fallback_vh = 0.0, fallback_vxc = 0.0;
    aim_eval_wfn_bie_potentials_point(wfn, pt, direct_scratch, &fallback_rho, &fallback_vne,
                                      &fallback_vh, &fallback_vxc);
    double exact_center = NAN, rho_center = 0.0, center_vxc = 0.0;
    int have_center = direct_electron_potential(wfn, center, direct_scratch,
                                                &exact_center, &rho_center, &center_vxc);
    double parent_vh = 0.0, parent_vxc = 0.0, child_vh = 0.0, child_vxc = 0.0;
    if (rc == AIM_OK) {
        rc = aim_eval_wfn_bie_vee_from_jet2_pair_point(
            wfn, pt, center, jet, child_center, fine_jet, rho, pair_scratch, indices,
            &parent_vh, &parent_vxc, &child_vh, &child_vxc);
    }
    const int32_t n_tot = 1 + wfn->n_xc_modes;
    const double analytic_grad[3] = {-jet[n_tot], -jet[2 * n_tot], -jet[3 * n_tot]};
    const double analytic_hess[6] = {jet[4 * n_tot], jet[5 * n_tot], jet[6 * n_tot],
                                     jet[7 * n_tot], jet[8 * n_tot], jet[9 * n_tot]};
    const double delta[3] = {pt[0] - center[0], pt[1] - center[1], pt[2] - center[2]};
    const double quadratic_p = jet[0] + analytic_grad[0] * delta[0] +
        analytic_grad[1] * delta[1] + analytic_grad[2] * delta[2] +
        0.5 * (analytic_hess[0] * delta[0] * delta[0] +
               2.0 * analytic_hess[1] * delta[0] * delta[1] +
               2.0 * analytic_hess[2] * delta[0] * delta[2] +
               analytic_hess[3] * delta[1] * delta[1] +
               2.0 * analytic_hess[4] * delta[1] * delta[2] +
               analytic_hess[5] * delta[2] * delta[2]);
    printf("H2O p(center): exact=%.12f jet=%.12f diff=%+.3e; p(offset): exact=%.12f parent=%.12f child=%.12f\n",
           exact_center, jet[0], jet[0] - exact_center, 2.0 * direct_vh / rho,
           quadratic_p, child_vh * 2.0 / rho);
    static const double fd_steps[2] = {0.04, 0.02};
    static const char *const axis_name[3] = {"x", "y", "z"};
    double max_grad_error[2] = {0.0, 0.0};
    double max_hess_error[2] = {0.0, 0.0};
    for (int step = 0; step < 2; ++step) {
        const double h = fd_steps[step];
        for (int axis = 0; axis < 3; ++axis) {
            double plus[3] = {center[0], center[1], center[2]};
            double minus[3] = {center[0], center[1], center[2]};
            double pp = NAN, pm = NAN;
            plus[axis] += h;
            minus[axis] -= h;
            int points_ok = direct_electron_potential(wfn, plus, direct_scratch, &pp, NULL, NULL) &&
                            direct_electron_potential(wfn, minus, direct_scratch, &pm, NULL, NULL);
            double fd_grad = points_ok ? (pp - pm) / (2.0 * h) : NAN;
            double fd_hess = points_ok ? (pp - 2.0 * exact_center + pm) / (h * h) : NAN;
            double h_analytic = analytic_hess[axis == 0 ? 0 : (axis == 1 ? 3 : 5)];
            if (points_ok) {
                max_grad_error[step] = fmax(max_grad_error[step], fabs(fd_grad - analytic_grad[axis]));
                max_hess_error[step] = fmax(max_hess_error[step], fabs(fd_hess - h_analytic));
            }
            printf("  h=%.3f %s: grad analytic=%+.9g fd=%+.9g; Hess analytic=%+.9g fd=%+.9g\n",
                   h, axis_name[axis], analytic_grad[axis], fd_grad, h_analytic, fd_hess);
        }
        for (int a = 0; a < 3; ++a) {
            for (int b = a + 1; b < 3; ++b) {
                double pp[3] = {center[0], center[1], center[2]};
                double pm[3] = {center[0], center[1], center[2]};
                double mp[3] = {center[0], center[1], center[2]};
                double mm[3] = {center[0], center[1], center[2]};
                pp[a] += h; pp[b] += h;
                pm[a] += h; pm[b] -= h;
                mp[a] -= h; mp[b] += h;
                mm[a] -= h; mm[b] -= h;
                double ppp = NAN, ppm = NAN, pmp = NAN, pmm = NAN;
                int points_ok = direct_electron_potential(wfn, pp, direct_scratch, &ppp, NULL, NULL) &&
                                direct_electron_potential(wfn, pm, direct_scratch, &ppm, NULL, NULL) &&
                                direct_electron_potential(wfn, mp, direct_scratch, &pmp, NULL, NULL) &&
                                direct_electron_potential(wfn, mm, direct_scratch, &pmm, NULL, NULL);
                double fd = points_ok ? (ppp - ppm - pmp + pmm) / (4.0 * h * h) : NAN;
                int hi = (a == 0 && b == 1) ? 1 : ((a == 0 && b == 2) ? 2 : 4);
                if (points_ok) max_hess_error[step] = fmax(max_hess_error[step], fabs(fd - analytic_hess[hi]));
                printf("  h=%.3f %s%s: Hess analytic=%+.9g fd=%+.9g\n",
                       h, axis_name[a], axis_name[b], analytic_hess[hi], fd);
            }
        }
    }
    const double err_h = fabs(child_vh - parent_vh);
    const double err_xc = fabs(child_vxc - parent_vxc);
    const double tolerance_h = 2e-4 * fmax(1.0, fabs(direct_vh));
    const double tolerance_xc = 2e-4 * fmax(1.0, fabs(direct_vxc));
    const double estimator_tolerance = 3e-3 / (2.0 * 3.0);
    const int estimator_rejects_parent = (err_h > estimator_tolerance || err_xc > estimator_tolerance);
    int ok = rc == AIM_OK && isfinite(vne) &&
             have_center && fabs(jet[0] - exact_center) <= 1e-11 &&
             max_grad_error[1] < max_grad_error[0] && max_hess_error[1] < max_hess_error[0] &&
             max_grad_error[1] < 0.015 && max_hess_error[1] < 0.10 &&
             fabs(parent_vh - direct_vh) > tolerance_h &&
             estimator_rejects_parent &&
             fallback_rho == rho && isfinite(fallback_vne) &&
             fabs(fallback_vh - direct_vh) <= tolerance_h &&
             fabs(fallback_vxc - direct_vxc) <= tolerance_xc;
    if (!ok) {
        fprintf(stderr,
                "FAIL: H2O parent-child estimator/fallback rc=%d H parent %.9g exact %.9g fallback %.9g child %.9g XC fallback %.9g exact %.9g estimate %.9g/%.9g\n",
                rc, parent_vh, direct_vh, fallback_vh, child_vh, fallback_vxc, direct_vxc, err_h, err_xc);
    } else {
        printf("PASS: H2O parent-child estimate rejects coarse point and direct exact fallback passes; estimate=%.3e/%.3e\n",
               err_h, err_xc);
    }
    free(jet); free(fine_jet); free(direct_scratch); free(pair_scratch); free(indices);
    aim_wfn_destroy(wfn);
    return ok ? 0 : 1;
}
