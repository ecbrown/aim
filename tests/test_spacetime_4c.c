/*
 * test_spacetime_4c.c - aim_spacetime_eval_4c_frames and aim_search_spacetime_4c_critical_points: the spacetime jet and the
 * spacetime critical points of a four-component density that is given at a few times.
 *
 * The frames are hydrogenic Dirac spinors (aim_test_spinor.h) of different exponents on one proton, as a breathing
 * density. Between frames the density, its spatial derivatives and the current are interpolated in time by a natural cubic
 * spline, which for two frames is the straight line: the spacetime jet of two frames is then known from the jets of
 * the frames (aim_spacetime_eval_4c_stationary), the time derivatives being the differences divided by the time between
 * them. Three equal frames are the stationary density; a density that is largest at the middle of three times has a
 * spacetime maximum there, at the nucleus.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_spinor.h"

#include <math.h>
#include <stdio.h>
#include <string.h>
#if defined(_WIN32)
#  include <process.h>
#  define AIM_TEST_PID() ((int)_getpid())
#else
#  include <unistd.h>
#  define AIM_TEST_PID() ((int)getpid())
#endif

static int expect(int cond, const char *msg)
{
    if (!cond) fprintf(stderr, "FAIL: %s\n", msg);
    return cond;
}

static int close_to(double got, double want, double rel, double abs_floor)
{
    return fabs(got - want) <= rel * fabs(want) + abs_floor;
}

int main(void)
{
    const double a_slow = 1.0, a_fast = 1.3, a_peak = 1.6;
    char p0[512], p1[512], p2[512];
    snprintf(p0, sizeof(p0), "%s/spacetime_4c_a%d_%d.wfx", AIM_BINARY_DIR, 10, AIM_TEST_PID());
    snprintf(p1, sizeof(p1), "%s/spacetime_4c_a%d_%d.wfx", AIM_BINARY_DIR, 13, AIM_TEST_PID());
    snprintf(p2, sizeof(p2), "%s/spacetime_4c_a%d_%d.wfx", AIM_BINARY_DIR, 16, AIM_TEST_PID());
    int rc_main = 1;
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    aim_wfx_4c_density *d0 = NULL, *d1 = NULL, *d2 = NULL;
    if (!expect(ctx != NULL && aim_test_write_hydrogenic_spinor(p0, a_slow, 1, 0.0) &&
                aim_test_write_hydrogenic_spinor(p1, a_fast, 1, 0.0) && aim_test_write_hydrogenic_spinor(p2, a_peak, 1, 0.0),
                "write the three spinor files")) goto done;
    int32_t st0 = -1, st1 = -1, st2 = -1;
    d0 = aim_wfx_4c_density_load_state(p0, 1, "CI_UNRELAXED", &st0);
    d1 = aim_wfx_4c_density_load_state(p1, 1, "CI_UNRELAXED", &st1);
    d2 = aim_wfx_4c_density_load_state(p2, 1, "CI_UNRELAXED", &st2);
    if (!expect(d0 && d1 && d2 && st0 == AIM_OK && st1 == AIM_OK && st2 == AIM_OK, "load the three densities")) goto done;

    /* refusals: fewer than two frames, no frames, a missing frame, times that do not increase, a point that is not one */
    const aim_wfx_4c_density *two[2] = {d0, d1}, *with_null[2] = {d0, NULL}, *one[1] = {d0};
    const double tx[4] = {0.5, 0.31, -0.22, 0.17};
    const double times2[2] = {0.0, 2.0};
    aim_spacetime_cp cp;
    if (!expect(aim_spacetime_eval_4c_frames(ctx, 1, one, NULL, tx, 1e-10, &cp) == AIM_ERR_ARG &&
                aim_spacetime_eval_4c_frames(ctx, 0, two, times2, tx, 1e-10, &cp) == AIM_ERR_ARG &&
                aim_spacetime_eval_4c_frames(ctx, 2, NULL, times2, tx, 1e-10, &cp) == AIM_ERR_ARG &&
                aim_spacetime_eval_4c_frames(ctx, 2, with_null, times2, tx, 1e-10, &cp) == AIM_ERR_ARG &&
                aim_spacetime_eval_4c_frames(ctx, 2, two, times2, NULL, 1e-10, &cp) == AIM_ERR_ARG &&
                aim_spacetime_eval_4c_frames(ctx, 2, two, times2, tx, 1e-10, NULL) == AIM_ERR_ARG,
                "eval: one frame is not inferred to be stationary; missing frames, point or output are refused")) goto done;
    {
        const double same[2] = {1.0, 1.0}, back[2] = {1.0, 0.0}, nan_t[2] = {0.0, NAN};
        const double bad_tx[4] = {0.5, NAN, 0.0, 0.0};
        if (!expect(aim_spacetime_eval_4c_frames(ctx, 2, two, same, tx, 1e-10, &cp) == AIM_ERR_ARG &&
                    aim_spacetime_eval_4c_frames(ctx, 2, two, back, tx, 1e-10, &cp) == AIM_ERR_ARG &&
                    aim_spacetime_eval_4c_frames(ctx, 2, two, nan_t, tx, 1e-10, &cp) == AIM_ERR_ARG &&
                    aim_spacetime_eval_4c_frames(ctx, 2, two, times2, bad_tx, 1e-10, &cp) == AIM_ERR_ARG,
                    "eval: times that are equal, decreasing or not numbers, and a point that is not a number, are refused")) goto done;
    }

    /* two frames: the natural cubic spline of two points is the straight line. The jet at (t, x) is the interpolation of the
     * jets of the frames at x, and the time derivatives are the differences over the time between the frames. */
    {
        const double w = (tx[0] - times2[0]) / (times2[1] - times2[0]);
        aim_spacetime_cp f0, f1;
        const double tx0[4] = {times2[0], tx[1], tx[2], tx[3]}, tx1[4] = {times2[1], tx[1], tx[2], tx[3]};
        if (!expect(aim_spacetime_eval_4c_stationary(d0, tx0, 1e-10, &f0) == AIM_OK &&
                    aim_spacetime_eval_4c_stationary(d1, tx1, 1e-10, &f1) == AIM_OK &&
                    aim_spacetime_eval_4c_frames(ctx, 2, two, times2, tx, 1e-10, &cp) == AIM_OK,
                    "the jets of the two frames and of their interpolation")) goto done;
        const double dt = times2[1] - times2[0];
        int ok = cp.tx[0] == tx[0] && cp.tx[1] == tx[1] && cp.tx[2] == tx[2] && cp.tx[3] == tx[3] &&
                 close_to(cp.rho, (1.0 - w) * f0.rho + w * f1.rho, 1e-12, 0.0) &&
                 close_to(cp.grad4[0], (f1.rho - f0.rho) / dt, 1e-12, 0.0) && cp.rho > 1e-3 && fabs(cp.grad4[0]) > 1e-4 &&
                 fabs(cp.hess4[0]) < 1e-12;
        for (int i = 0; i < 3; ++i) {
            ok = ok && close_to(cp.grad4[i + 1], (1.0 - w) * f0.grad4[i + 1] + w * f1.grad4[i + 1], 1e-12, 1e-15) &&
                 close_to(cp.hess4[i + 1], (f1.grad4[i + 1] - f0.grad4[i + 1]) / dt, 1e-12, 1e-15) &&
                 close_to(cp.hess4[4 * (i + 1)], cp.hess4[i + 1], 1e-15, 0.0) &&
                 close_to(cp.current3[i], (1.0 - w) * f0.current3[i] + w * f1.current3[i], 1e-12, 1e-15);
            for (int j = 0; j < 3; ++j)
                ok = ok && close_to(cp.hess4[4 * (i + 1) + (j + 1)],
                                    (1.0 - w) * f0.hess4[4 * (i + 1) + (j + 1)] + w * f1.hess4[4 * (i + 1) + (j + 1)], 1e-12, 1e-15);
        }
        ok = ok && close_to(cp.div_current, (1.0 - w) * f0.div_current + w * f1.div_current, 1e-12, 1e-15) &&
             close_to(cp.continuity_residual, cp.grad4[0] + cp.div_current, 1e-14, 1e-15);
        if (!expect(ok, "two frames: the jet is the interpolation of the jets of the frames, the time derivative their difference")) {
            fprintf(stderr, "      rho %.12g (frames %.12g, %.12g), d_t rho %.12g (difference %.12g), residual %.3e\n", cp.rho, f0.rho,
                    f1.rho, cp.grad4[0], (f1.rho - f0.rho) / dt, cp.continuity_residual);
            goto done;
        }
    }

    /* three equal frames at times that are not evenly spaced: the stationary density, with no time dependence at all */
    {
        const aim_wfx_4c_density *same3[3] = {d0, d0, d0};
        const double times3[3] = {-3.0, -1.0, 2.0};
        aim_spacetime_cp stat;
        if (!expect(aim_spacetime_eval_4c_stationary(d0, tx, 1e-10, &stat) == AIM_OK &&
                    aim_spacetime_eval_4c_frames(ctx, 3, same3, times3, tx, 1e-10, &cp) == AIM_OK,
                    "stationary reference and three equal frames")) goto done;
        int ok = close_to(cp.rho, stat.rho, 1e-13, 0.0) && fabs(cp.grad4[0]) < 1e-13 * stat.rho && fabs(cp.hess4[0]) < 1e-13 &&
                 close_to(cp.div_current, stat.div_current, 1e-12, 1e-14);
        for (int i = 0; i < 3; ++i) {
            ok = ok && close_to(cp.grad4[i + 1], stat.grad4[i + 1], 1e-13, 1e-16) && fabs(cp.hess4[i + 1]) < 1e-13 &&
                 close_to(cp.current3[i], stat.current3[i], 1e-12, 1e-14);
            for (int j = 0; j < 3; ++j)
                ok = ok && close_to(cp.hess4[4 * (i + 1) + (j + 1)], stat.hess4[4 * (i + 1) + (j + 1)], 1e-13, 1e-16);
        }
        if (!expect(ok && cp.rank == 3 && cp.type == AIM_STCP_DEGENERATE,
                    "three equal frames give the stationary jet, with no time dependence (rank 3: a ridge in time)")) goto done;
    }

    /* a density that is largest at the middle of three times: at the nucleus, at that time, a spacetime maximum */
    const aim_wfx_4c_density *breathing[3] = {d0, d2, d0};
    const double times3[3] = {0.0, 1.0, 2.0};
    const double event[4] = {1.0, 0.0, 0.0, 0.0};
    if (!expect(aim_spacetime_eval_4c_frames(ctx, 3, breathing, times3, event, 1e-10, &cp) == AIM_OK &&
                close_to(cp.rho, pow(2.0 * a_peak / 3.14159265358979323846, 1.5), 1e-12, 0.0) && fabs(cp.grad4[0]) < 1e-12 &&
                fabs(cp.grad4[1]) < 1e-12 && fabs(cp.grad4[2]) < 1e-12 && fabs(cp.grad4[3]) < 1e-12 && cp.hess4[0] < -0.01 &&
                cp.rank == 4 && cp.signature == -4 && cp.type == AIM_STCP_MAXIMUM,
                "the middle frame is the largest: at (t = 1, nucleus) the 4D gradient is 0 and the Hessian is negative definite")) {
        fprintf(stderr, "      rho %.12g, d_t rho %.3e, d_tt rho %.3e, rank %d, signature %d, type %d\n", cp.rho, cp.grad4[0],
                cp.hess4[0], (int)cp.rank, (int)cp.signature, (int)cp.type);
        goto done;
    }

    /* the search finds that maximum, and refuses what the evaluation refuses */
    aim_spacetime_options opt;
    memset(&opt, 0, sizeof(opt));
    opt.rho_floor = 1e-4;
    opt.grad4_tol = 1e-8;
    aim_spacetime_cp cps[32];
    int32_t n_found = -1;
    if (!expect(aim_search_spacetime_4c_critical_points(ctx, 1, one, NULL, &opt, 32, cps, &n_found) == AIM_ERR_ARG &&
                aim_search_spacetime_4c_critical_points(ctx, 3, NULL, times3, &opt, 32, cps, &n_found) == AIM_ERR_ARG &&
                aim_search_spacetime_4c_critical_points(ctx, 3, breathing, times3, &opt, -1, cps, &n_found) == AIM_ERR_ARG &&
                aim_search_spacetime_4c_critical_points(ctx, 3, breathing, times3, &opt, 32, NULL, &n_found) == AIM_ERR_ARG &&
                aim_search_spacetime_4c_critical_points(ctx, 3, breathing, times3, &opt, 32, cps, NULL) == AIM_ERR_ARG,
                "search: one frame, no frames, a negative capacity, no output array or count are refused")) goto done;
    const aim_wfx_4c_density *with_null3[3] = {d0, NULL, d0};
    const double back3[3] = {0.0, 2.0, 1.0};
    if (!expect(aim_search_spacetime_4c_critical_points(ctx, 3, with_null3, times3, &opt, 32, cps, &n_found) == AIM_ERR_ARG &&
                aim_search_spacetime_4c_critical_points(ctx, 3, breathing, back3, &opt, 32, cps, &n_found) == AIM_ERR_ARG,
                "search: a missing frame and times that do not increase are refused")) goto done;
    n_found = -1;
    const int32_t rc = aim_search_spacetime_4c_critical_points(ctx, 3, breathing, times3, &opt, 32, cps, &n_found);
    int found_max = 0;
    for (int32_t i = 0; rc == AIM_OK && i < n_found; ++i) {
        if (cps[i].type == AIM_STCP_MAXIMUM && cps[i].rank == 4 && cps[i].signature == -4 && fabs(cps[i].tx[0] - 1.0) < 1e-3 &&
            fabs(cps[i].tx[1]) < 1e-4 && fabs(cps[i].tx[2]) < 1e-4 && fabs(cps[i].tx[3]) < 1e-4 &&
            close_to(cps[i].rho, pow(2.0 * a_peak / 3.14159265358979323846, 1.5), 1e-6, 0.0))
            found_max = 1;
    }
    if (!expect(rc == AIM_OK && n_found >= 1 && found_max,
                "the search finds the spacetime maximum at t = 1 on the nucleus, with the density of the middle frame")) {
        fprintf(stderr, "      rc %d, %d points found\n", (int)rc, (int)n_found);
        for (int32_t i = 0; i < n_found && i < 8; ++i)
            fprintf(stderr, "      type %d rank %d sig %d tx (%.5f, %.5f, %.5f, %.5f) rho %.6g\n", (int)cps[i].type, (int)cps[i].rank,
                    (int)cps[i].signature, cps[i].tx[0], cps[i].tx[1], cps[i].tx[2], cps[i].tx[3], cps[i].rho);
        goto done;
    }

    printf("PASS: 4c spacetime frames: the two-frame jet is the interpolation of the frame jets, three equal frames are stationary, "
           "and the search finds the spacetime maximum of the breathing density (%d point%s)\n", (int)n_found, n_found == 1 ? "" : "s");
    rc_main = 0;
done:
    aim_wfx_4c_density_destroy(d0);
    aim_wfx_4c_density_destroy(d1);
    aim_wfx_4c_density_destroy(d2);
    aim_ctx_destroy(ctx);
    remove(p0);
    remove(p1);
    remove(p2);
    return rc_main;
}
