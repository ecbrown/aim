/* test_regional_green_h2p.c -- Exact mirror IAS and finite-ball scalar Green ledger for H2+.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int close_enough(const char *what, double got, double want, double atol, double rtol)
{
    const double error = fabs(got - want);
    const double limit = atol + rtol * fabs(want);
    if (error <= limit) return 1;
    fprintf(stderr, "%s: got %.16g, expected %.16g (error %.3e, limit %.3e)\n",
            what, got, want, error, limit);
    return 0;
}

static int32_t h2p_density_eval(void *user, const double xyz[3], int32_t order, double *scratch,
                                double *rho, double grad[3], double hess[9])
{
    const aim_wfn *wfn = (const aim_wfn *)user;
    aim_eval_density_point_buf(wfn, xyz, order, scratch, rho, grad, hess, NULL, NULL, NULL);
    return AIM_OK;
}

typedef struct aim_h2p_tail_integrand {
    const aim_wfn *wfn;
    double origin_z;
    double radius;
    int32_t punctured_atom;
    int32_t source_only;
} aim_h2p_tail_integrand;

static int32_t h2p_cap_integrand(double mu, double *out, void *user)
{
    aim_h2p_tail_integrand *p = (aim_h2p_tail_integrand *)user;
    if (!p || !isfinite(mu) || !(fabs(mu) <= 1.0)) return AIM_ERR_RANGE;
    const double transverse = sqrt(fmax(0.0, 1.0 - mu * mu));
    const double pt[3] = {p->radius * transverse, 0.0, p->origin_z + p->radius * mu};
    double scratch[8] = {0.0}, flux[3] = {0.0, 0.0, 0.0};
    const int32_t rc = aim_eval_maxwell_green_flux_point(p->wfn, pt, scratch, flux);
    if (rc != AIM_OK) return rc;
    out[0] = (p->radius * p->radius / 4.0) * (flux[0] * transverse + flux[2] * mu);
    return isfinite(out[0]) ? AIM_OK : AIM_ERR_RANGE;
}

static int32_t h2p_exterior_integrand(double t, double mu, double *out, void *user)
{
    aim_h2p_tail_integrand *p = (aim_h2p_tail_integrand *)user;
    if (!p || !(t > 0.0) || !isfinite(t) || !isfinite(mu) || !(fabs(mu) <= 1.0)) return AIM_ERR_RANGE;
    const double r = 1.0 / t;
    const double transverse = sqrt(fmax(0.0, 1.0 - mu * mu));
    const double pt[3] = {r * transverse, 0.0, p->origin_z + r * mu};
    double mode_scratch[8] = {0.0};
    double ao_scratch[2] = {0.0};
    double u = 0.0, rho = 0.0, vne = 0.0;
    if (p->source_only) {
        aim_eval_wfn_bie_rho_vne_point(p->wfn, pt, ao_scratch, &rho, &vne, NULL);
        /* No point nuclei lie in the exterior. The symmetric source allocation is A/2;
         * the one-electron fixture has no net electron-electron pair term. */
        out[0] = AIM_PI * vne / (t * t * t * t);
    } else {
        aim_eval_maxwell_point(p->wfn, pt, p->punctured_atom, mode_scratch, NULL, NULL, NULL, NULL, &u);
        out[0] = 2.0 * AIM_PI * u / (t * t * t * t);
    }
    return isfinite(out[0]) ? AIM_OK : AIM_ERR_RANGE;
}

static double h2p_ias_flux(const aim_wfn *wfn, const aim_ias_patch_geometry *geom, int32_t *rc_out)
{
    const size_t nmode = (size_t)wfn->n_xc_modes + 1u;
    double *scratch = (double *)calloc(4u * nmode, sizeof(double));
    if (!scratch) { *rc_out = AIM_ERR_NOMEM; return NAN; }
    double sum = 0.0;
    for (int32_t q = 0; q < geom->nq_tot; ++q) {
        double flux[3] = {0.0, 0.0, 0.0};
        const int32_t rc = aim_eval_maxwell_green_flux_point(wfn, geom->Pq_ias + 3 * (size_t)q, scratch, flux);
        if (rc != AIM_OK) { *rc_out = rc; free(scratch); return NAN; }
        const double *normal = geom->Nq_ias + 3 * (size_t)q;
        sum += (flux[0] * normal[0] + flux[1] * normal[1] + flux[2] * normal[2]) /
               AIM_MAXWELL_ENERGY_DIV;
    }
    free(scratch);
    *rc_out = AIM_OK;
    return sum;
}

static int check_h2p_finite_ball_ledger_and_ray(void)
{
    const double Z[2] = {1.0, 1.0}, Rnn = 2.0;
    const double centers[6] = {0.0, 0.0, 0.0, 0.0, 0.0, Rnn};
    const int32_t sh_a[2] = {0, 1}, sh_l[2] = {0, 0}, sh_n[2] = {1, 1};
    const double exponent = 0.65, exps[2] = {exponent, exponent}, coeffs[2] = {1.0, 1.0};
    const double overlap = exp(-0.5 * exponent * Rnn * Rnn);
    const double c = 1.0 / sqrt(2.0 * (1.0 + overlap));
    const double occ[1] = {1.0}, mo[2] = {c, c};
    aim_wfn *wfn = aim_wfn_create_gto(2, Z, centers, 2, sh_a, sh_l, sh_n, exps, coeffs, 0, 1, 1, occ, mo);
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    if (!wfn || !ctx || wfn->nao != 2 || wfn->n_xc_modes != 1 || !wfn->xc_lambdas ||
        fabs(wfn->xc_lambdas[0] + 1.0) > 1e-12) {
        fprintf(stderr, "H2+ fixture lacks its exact one-electron pair cancellation\n");
        aim_wfn_destroy(wfn); aim_ctx_destroy(ctx); return 0;
    }

    double S[4], T[4], V[4], E1 = 0.0;
    if (aim_md_int1e(wfn, S, T, V) != AIM_OK) {
        aim_wfn_destroy(wfn); aim_ctx_destroy(ctx); return 0;
    }
    for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j)
        E1 += mo[i] * mo[j] * (T[2 * i + j] + V[2 * i + j]);
    const double Ebo = E1 + 1.0 / Rnn;

    aim_atom_result ray[2];
    aim_basin_report ray_rep[2];
    memset(ray, 0, sizeof(ray));
    memset(ray_rep, 0, sizeof(ray_rep));
    int32_t n_unique = 0;
    double summary[4] = {0.0};
    const int32_t ray_rc = aim_integrate_basins_sym_tol(
        ctx, wfn, 5e-5, 3e-4, 400000, 1, AIM_SYM_MAXIMAL, 1,
        ray, ray_rep, &n_unique, NULL, summary);
    if (ray_rc != AIM_OK || ray_rep[0].converged != 1 || ray_rep[1].converged != 1 ||
        n_unique != 1 || fabs(ray[0].E_BIE - ray[1].E_BIE) > 1e-12) {
        fprintf(stderr, "H2+ ray reference failed (rc=%d, converged=%d/%d, unique=%d, energies=%.17g/%.17g)\n",
                (int)ray_rc, (int)ray_rep[0].converged, (int)ray_rep[1].converged, (int)n_unique,
                ray[0].E_BIE, ray[1].E_BIE);
        aim_wfn_destroy(wfn); aim_ctx_destroy(ctx); return 0;
    }

    /* A common midpoint-centred sphere clips the exact mirror plane at radius Rclip. The solver's ball is centred on
     * one atom, so choose its radius to produce that same disk on the perpendicular bisector. */
    const double Rclip = 4.0, half_sep = 0.5 * Rnn;
    const double rball = sqrt(Rclip * Rclip + half_sep * half_sep);
    aim_density_source source;
    memset(&source, 0, sizeof(source));
    source.eval = h2p_density_eval;
    source.user = wfn;
    source.n_scratch = (aim_int)10 * wfn->nao;
    source.n_centers = wfn->n_atoms;
    source.center_xyz = wfn->atom_xyz;
    aim_ias_patch_geometry lower, upper;
    memset(&lower, 0, sizeof(lower)); memset(&upper, 0, sizeof(upper));
    int32_t geom_rc = aim_ias_solve_patch_source(ctx, &source, 0, 1, rball, 8, 2, &lower);
    if (geom_rc == AIM_OK) geom_rc = aim_ias_solve_patch_source(ctx, &source, 1, 0, rball, 8, 2, &upper);
    if (geom_rc != AIM_OK || !lower.mirror_exact || !upper.mirror_exact || lower.nq_tot <= 0 || upper.nq_tot <= 0) {
        fprintf(stderr, "H2+ exact mirror IAS geometry failed (rc=%d)\n", (int)geom_rc);
        aim_ias_patch_geometry_free(&lower); aim_ias_patch_geometry_free(&upper);
        aim_wfn_destroy(wfn); aim_ctx_destroy(ctx); return 0;
    }

    double area_vec_lower[3] = {0.0}, area_vec_upper[3] = {0.0};
    for (int32_t q = 0; q < lower.nq_tot; ++q)
        for (int k = 0; k < 3; ++k) area_vec_lower[k] += lower.Nq_ias[3 * (size_t)q + (size_t)k];
    for (int32_t q = 0; q < upper.nq_tot; ++q)
        for (int k = 0; k < 3; ++k) area_vec_upper[k] += upper.Nq_ias[3 * (size_t)q + (size_t)k];
    const double disk_area = AIM_PI * Rclip * Rclip;
    int32_t flux_rc = AIM_OK;
    const double Iin_lower = h2p_ias_flux(wfn, &lower, &flux_rc);
    const double Iin_upper = (flux_rc == AIM_OK) ? h2p_ias_flux(wfn, &upper, &flux_rc) : NAN;
    if (flux_rc != AIM_OK || !close_enough("H2+ lower IAS oriented area z", area_vec_lower[2], disk_area, 2e-9, 2e-11) ||
        !close_enough("H2+ upper IAS oriented area z", area_vec_upper[2], -disk_area, 2e-9, 2e-11) ||
        !close_enough("H2+ opposite shared IAS normals", area_vec_lower[2] + area_vec_upper[2], 0.0, 3e-9, 0.0) ||
        !close_enough("H2+ exact mirror IAS Green flux lower", Iin_lower, 0.0, 2e-10, 0.0) ||
        !close_enough("H2+ exact mirror IAS Green flux upper", Iin_upper, 0.0, 2e-10, 0.0)) {
        fprintf(stderr, "H2+ IAS flux assembly failed (rc=%d)\n", (int)flux_rc);
        aim_ias_patch_geometry_free(&lower); aim_ias_patch_geometry_free(&upper);
        aim_wfn_destroy(wfn); aim_ctx_destroy(ctx); return 0;
    }

    aim_h2p_tail_integrand tail = {wfn, 0.5 * Rnn, Rclip, 0, 0};
    const aim_quad_1d_opts opts1 = {1e-10, 1e-10, 256, 18, 0, 0, NULL};
    const aim_quad_1d_opts opts2 = {2e-9, 2e-8, 512, 20, 0, 0, NULL};
    double Kcap[2] = {0.0}, Qout[2] = {0.0}, Vout[2] = {0.0};
    aim_quad_1d_report cap_rep[2], q_rep[2], v_rep[2];
    memset(cap_rep, 0, sizeof(cap_rep));
    memset(q_rep, 0, sizeof(q_rep));
    memset(v_rep, 0, sizeof(v_rep));
    int32_t rc = AIM_OK;
    for (int b = 0; b < 2 && rc == AIM_OK; ++b) {
        const double mu_lo = b == 0 ? -1.0 : 0.0;
        const double mu_hi = b == 0 ? 0.0 : 1.0;
        tail.punctured_atom = b;
        rc = aim_quad_1d_vec(ctx, mu_lo, mu_hi, 1, h2p_cap_integrand, &tail, &opts1, &Kcap[b], &cap_rep[b]);
        tail.source_only = 1;
        if (rc == AIM_OK) rc = aim_quad_2d_vec(ctx, 0.0, 1.0 / Rclip, mu_lo, mu_hi, 1,
                                               h2p_exterior_integrand, &tail, &opts2, &Qout[b], &q_rep[b]);
        tail.source_only = 0;
        if (rc == AIM_OK) rc = aim_quad_2d_vec(ctx, 0.0, 1.0 / Rclip, mu_lo, mu_hi, 1,
                                               h2p_exterior_integrand, &tail, &opts2, &Vout[b], &v_rep[b]);
        const double err = cap_rep[b].err_est + q_rep[b].err_est + v_rep[b].err_est;
        if (rc != AIM_OK || cap_rep[b].unconverged || q_rep[b].unconverged || v_rep[b].unconverged ||
            !close_enough("H2+ finite-cap exterior compensation", Vout[b] - Qout[b], Kcap[b],
                          2e-8 + 4.0 * err, 2e-8)) {
            fprintf(stderr, "H2+ finite-ball ledger basin %d failed (rc=%d, I_in=%.3e, K=%.12g, Vout=%.12g, Qout=%.12g, errors %.2e %.2e %.2e)\n",
                    b, (int)rc, b == 0 ? Iin_lower : Iin_upper, Kcap[b], Vout[b], Qout[b],
                    cap_rep[b].err_est, v_rep[b].err_est, q_rep[b].err_est);
            aim_ias_patch_geometry_free(&lower); aim_ias_patch_geometry_free(&upper);
            aim_wfn_destroy(wfn); aim_ctx_destroy(ctx); return 0;
        }
    }
    for (int i = 0; i < 3; ++i) {
        const double outside_plane[3] = {(double)(4 + 17 * i), 0.0, 0.5 * Rnn};
        double scratch[8] = {0.0}, flux[3] = {0.0};
        if (aim_eval_maxwell_green_flux_point(wfn, outside_plane, scratch, flux) != AIM_OK ||
            !close_enough("H2+ outer mirror IAS normal flux", flux[2], 0.0, 2e-12, 0.0)) {
            fprintf(stderr, "H2+ outer mirror IAS flux failed at radius %.1f\n", outside_plane[0]);
            aim_ias_patch_geometry_free(&lower); aim_ias_patch_geometry_free(&upper);
            aim_wfn_destroy(wfn); aim_ctx_destroy(ctx); return 0;
        }
    }

    /* Reflection gives equal full P1 rows and zero inner/outer IAS flux. The finite cap is not dropped: its exact
     * compensation above is V_out-Q_out, while the full ray P2 rows are compared with the complete molecular sum. */
    for (int b = 0; b < 2; ++b) {
        const double allowance = 4e-3 + ray_rep[b].radial_error_E + ray_rep[b].angular_error_E;
        if (!isfinite(ray[b].E_BIE) || fabs(ray[b].E_BIE - 0.5 * Ebo) > allowance) {
            fprintf(stderr, "H2+ bridge versus ray P2 basin %d: ray %.12g, P1 %.12g, estimated allowance %.3e\n",
                    b, ray[b].E_BIE, 0.5 * Ebo, allowance);
            aim_ias_patch_geometry_free(&lower); aim_ias_patch_geometry_free(&upper);
            aim_wfn_destroy(wfn); aim_ctx_destroy(ctx); return 0;
        }
        printf("H2+ basin %d: IAS flux %.12g, cap %.12g, Vout %.12g, Qout %.12g, ray %.12g, P1 %.12g\n",
               b, b == 0 ? Iin_lower : Iin_upper, Kcap[b], Vout[b], Qout[b], ray[b].E_BIE, 0.5 * Ebo);
    }
    aim_ias_patch_geometry_free(&lower); aim_ias_patch_geometry_free(&upper);
    aim_wfn_destroy(wfn); aim_ctx_destroy(ctx);
    return 1;
}

int main(void)
{
    return check_h2p_finite_ball_ledger_and_ray() ? EXIT_SUCCESS : EXIT_FAILURE;
}
