/*
 * aim_h5_symmetry.c -- /aim/symmetry: the group a run used, its certificate and the residual of every operation
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_h5_internal.h"

#ifdef AIM_HAVE_HDF5

enum { AIM_H5_SYM_NAME = 24 };

AIM_INTERNAL int32_t aim_h5_write_symmetry(
    const char *h5_path, const aim_sym_state *st, int32_t mode, int64_t certificate_evaluations)
{
    if (!h5_path || !*h5_path) return AIM_ERR_ARG;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1;
    int close_mol = 0;
    int32_t rc = AIM_OK;
    g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (g_aim < 0) {
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return rc != AIM_OK ? rc : AIM_ERR_IO;
    }
    aim_h5_h5_delete_if_exists(g_aim, "symmetry");
    hid_t g = aim_h5_h5_group_create(g_aim, "symmetry");
    int ok = g >= 0;
    char line[1024];
    if (!st) {
        snprintf(line, sizeof(line), "mode off: every stage computes in C1; no symmetry certificate was evaluated");
    } else {
        snprintf(line, sizeof(line), "mode %s: %s%s", aim_sym_mode_name(mode), st->summary,
                 mode == AIM_SYM_MODE_REPORT ? "; reported only, every stage computes in C1" : "");
    }
    if (ok) {
        const int32_t zero = 0;
        ok = aim_h5_h5_put_i32_scalar(g, "mode", mode) &&
             aim_h5_h5_put_str_scalar(g, "mode_label", aim_sym_mode_name(mode)) &&
             aim_h5_h5_put_str_scalar(g, "summary", line) &&
             aim_h5_h5_put_i64_attr(g, "certificate_evaluations", certificate_evaluations) &&
             aim_h5_h5_put_i32_scalar(g, "n_found", st ? st->n_found : zero) &&
             aim_h5_h5_put_i32_scalar(g, "n_used", st ? st->n_used : 1) &&
             aim_h5_h5_put_i32_scalar(g, "n_rejected", st ? st->n_rejected : zero) &&
             aim_h5_h5_put_i32_scalar(g, "n_near_miss", st ? st->n_near_miss : zero) &&
             aim_h5_h5_put_str_scalar(g, "label_found", st ? st->found.schoenflies : "") &&
             aim_h5_h5_put_str_scalar(g, "label_used", st ? st->used.schoenflies : "C1") &&
             aim_h5_h5_put_i32_scalar(g, "certificate_kind", st ? st->certificate_kind : AIM_SYM_CERT_NONE) &&
             aim_h5_h5_put_str_scalar(g, "certificate_label",
                 !st ? "none" : (st->certificate_kind == AIM_SYM_CERT_ORBITAL ? "orbital" : "sampling")) &&
             aim_h5_h5_put_i32_scalar(g, "sentinel", st ? st->sentinel : zero) &&
             aim_h5_h5_put_i32_scalar(g, "residuals_measured", st ? st->residuals : zero) &&
             aim_h5_h5_put_i32_scalar(g, "state_tol_source", st ? st->tols.state_tol_source : AIM_SYM_TOL_DEFAULT) &&
             aim_h5_h5_put_str_scalar(g, "state_tol_source_label",
                 !st ? "none" : (st->tols.state_tol_source == AIM_SYM_TOL_DECLARED ? "10 x declared SCF convergence"
                               : (st->tols.state_tol_source == AIM_SYM_TOL_USER ? "sym.state_tol" : "default"))) &&
             aim_h5_h5_put_f64_scalar(g, "geom_tol", st ? st->tols.geom_tol : NAN) &&
             aim_h5_h5_put_f64_scalar(g, "field_tol", st ? st->tols.field_tol : NAN) &&
             aim_h5_h5_put_f64_scalar(g, "state_tol", st ? st->tols.state_tol : NAN) &&
             aim_h5_h5_put_f64_scalar(g, "site_tol", st ? st->tols.site_tol : NAN) &&
             aim_h5_h5_put_f64_scalar(g, "declared_scf_convergence", st ? st->tols.declared_conv : 0.0) &&
             aim_h5_h5_put_f64_scalar(g, "worst_rejected_ratio", st ? st->worst_rejected_ratio : 0.0) &&
             aim_h5_h5_put_f64_scalar(g, "worst_rejected_residual_rho", st ? st->worst_rejected_rho : 0.0) &&
             aim_h5_h5_put_f64_scalar(g, "worst_rejected_residual_grad", st ? st->worst_rejected_grad : 0.0) &&
             aim_h5_h5_put_f64_scalar(g, "worst_certified_ratio", st ? st->worst_kept_ratio : 0.0) &&
             aim_h5_h5_put_f64_scalar(g, "worst_rejected_residual_leak", st ? st->worst_rejected_leak : 0.0) &&
             aim_h5_h5_put_f64_scalar(g, "worst_rejected_residual_unitary", st ? st->worst_rejected_unitary : 0.0) &&
             aim_h5_h5_put_f64_scalar(g, "worst_rejected_residual_occupation", st ? st->worst_rejected_occupation : 0.0) &&
             aim_h5_h5_put_str_scalar(g, "orbital_certificate_note", st ? st->orbital_why : "") &&
             aim_h5_h5_put_i32_scalar(g, "n_antiunitary", st ? st->n_antiunitary : zero) &&
             aim_h5_h5_put_i32_scalar(g, "hamiltonian_pv", st ? st->hamiltonian_pv : zero) &&
             aim_h5_h5_put_i32_scalar(g, "closure_repaired", st ? st->closure_repaired : zero) &&
             aim_h5_h5_put_str_scalar(g, "not_evaluated", st ? st->not_evaluated : "everything: the mode is off") &&
             aim_h5_h5_put_i32_scalar(g, "notice_n_window", st ? st->notice_n_window : zero) &&
             aim_h5_h5_put_i32_scalar(g, "notice_n_used", st ? st->notice_n_used : zero) &&
             aim_h5_h5_put_f64_scalar(g, "notice_ratio", st ? st->notice_ratio : 0.0) &&
             aim_h5_h5_put_f64_scalar(g, "notice_tol", st ? st->notice_tol : 0.0) &&
             aim_h5_h5_put_str_scalar(g, "notice_group", st ? st->notice_group : "") &&
             aim_h5_h5_put_str_scalar(g, "notice", st ? st->notice : "");
    }
    if (ok && st && st->n_found > 0 && st->ops) {
        hid_t go = aim_h5_h5_group_create(g, "operations");
        if (go < 0) {
            ok = 0;
        } else {
            const int32_t n = st->n_found;
            const hsize_t d1[1] = {(hsize_t)n};
            const hsize_t d2[2] = {(hsize_t)n, 9};
            double *R = (double *)calloc((size_t)n * 9u, sizeof(double));
            double *det = (double *)calloc((size_t)n, sizeof(double));
            double *rr = (double *)calloc((size_t)n, sizeof(double));
            double *rg = (double *)calloc((size_t)n, sizeof(double));
            double *ra = (double *)calloc((size_t)n, sizeof(double));
            double *rlk = (double *)calloc((size_t)n, sizeof(double));
            double *ru = (double *)calloc((size_t)n, sizeof(double));
            double *ro = (double *)calloc((size_t)n, sizeof(double));
            double *rcl = (double *)calloc((size_t)n, sizeof(double));
            int32_t *kept = (int32_t *)calloc((size_t)n, sizeof(int32_t));
            int32_t *near_miss = (int32_t *)calloc((size_t)n, sizeof(int32_t));
            int32_t *lowb = (int32_t *)calloc((size_t)n, sizeof(int32_t));
            int32_t *wobs = (int32_t *)calloc((size_t)n, sizeof(int32_t));
            char *names = (char *)calloc((size_t)n, AIM_H5_SYM_NAME);
            if (!R || !det || !rr || !rg || !ra || !rlk || !ru || !ro || !rcl || !kept || !near_miss || !lowb || !wobs || !names) {
                ok = 0;
            } else {
                for (int32_t k = 0; k < n; ++k) {
                    memcpy(R + 9 * (size_t)k, st->found.ops[k].R, 9u * sizeof(double));
                    det[k] = st->found.ops[k].det;
                    rr[k] = st->ops[k].res_rho;
                    rg[k] = st->ops[k].res_grad;
                    ra[k] = st->ops[k].ratio;
                    rlk[k] = st->ops[k].res_leak;
                    ru[k] = st->ops[k].res_unitary;
                    ro[k] = st->ops[k].res_occupation;
                    rcl[k] = st->ops[k].res_closure;
                    kept[k] = st->ops[k].kept;
                    near_miss[k] = st->ops[k].near_miss;
                    lowb[k] = st->ops[k].lower_bound;
                    wobs[k] = st->ops[k].worst_obs;
                    snprintf(names + (size_t)k * AIM_H5_SYM_NAME, AIM_H5_SYM_NAME, "%s", st->ops[k].name);
                }
                ok = aim_h5_h5_put_f64_arr(go, "R", 2, d2, R) &&
                     aim_h5_h5_put_f64_arr(go, "det", 1, d1, det) &&
                     aim_h5_h5_put_i32_arr(go, "kept", 1, d1, kept) &&
                     aim_h5_h5_put_i32_arr(go, "near_miss", 1, d1, near_miss) &&
                     aim_h5_h5_put_i32_arr(go, "lower_bound", 1, d1, lowb) &&
                     aim_h5_h5_put_i32_arr(go, "worst_observable", 1, d1, wobs) &&
                     aim_h5_h5_put_f64_arr(go, "residual_rho", 1, d1, rr) &&
                     aim_h5_h5_put_f64_arr(go, "residual_grad", 1, d1, rg) &&
                     aim_h5_h5_put_f64_arr(go, "residual_ratio", 1, d1, ra) &&
                     aim_h5_h5_put_f64_arr(go, "residual_leak", 1, d1, rlk) &&
                     aim_h5_h5_put_f64_arr(go, "residual_unitary", 1, d1, ru) &&
                     aim_h5_h5_put_f64_arr(go, "residual_occupation", 1, d1, ro) &&
                     aim_h5_h5_put_f64_arr(go, "residual_closure", 1, d1, rcl) &&
                     aim_h5_h5_put_str_arr(go, "name", (size_t)n, AIM_H5_SYM_NAME, names);
            }
            free(R); free(det); free(rr); free(rg); free(ra); free(rlk); free(ru); free(ro); free(rcl);
            free(kept); free(near_miss); free(lowb); free(wobs); free(names);
            H5Gclose(go);
        }
    }
    if (g >= 0) H5Gclose(g);
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return ok ? AIM_OK : AIM_ERR_IO;
}

int32_t aim_h5_read_symmetry(const char *h5_path, aim_h5_symmetry_report *out)
{
    if (!h5_path || !*h5_path || !out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t open_rc = AIM_ERR_IO;
    hid_t g_aim = aim_h5_open_mol_subgroup_ro_locked(h5_path, "aim", &fid, &mol, &close_mol, &open_rc);
    int32_t rc = AIM_ERR_UNSUPPORTED;
    hid_t g = (g_aim >= 0) ? aim_h5_h5_group_open_opt(g_aim, "symmetry") : -1;
    if (g >= 0) {
        int64_t n_cert = 0;
        int ok = aim_h5_h5_get_i32_scalar(g, "mode", &out->mode) &&
                 aim_h5_h5_get_i32_scalar(g, "n_found", &out->n_found) &&
                 aim_h5_h5_get_i32_scalar(g, "n_used", &out->n_used) &&
                 aim_h5_h5_get_i32_scalar(g, "n_rejected", &out->n_rejected) &&
                 aim_h5_h5_get_i32_scalar(g, "n_near_miss", &out->n_near_miss) &&
                 aim_h5_h5_get_i32_scalar(g, "certificate_kind", &out->certificate_kind) &&
                 aim_h5_h5_get_i32_scalar(g, "sentinel", &out->sentinel) &&
                 aim_h5_h5_get_i32_scalar(g, "residuals_measured", &out->residuals_measured) &&
                 aim_h5_h5_get_i32_scalar(g, "state_tol_source", &out->state_tol_source) &&
                 aim_h5_h5_get_f64_scalar(g, "geom_tol", &out->geom_tol) &&
                 aim_h5_h5_get_f64_scalar(g, "field_tol", &out->field_tol) &&
                 aim_h5_h5_get_f64_scalar(g, "state_tol", &out->state_tol) &&
                 aim_h5_h5_get_f64_scalar(g, "site_tol", &out->site_tol) &&
                 aim_h5_h5_get_f64_scalar(g, "declared_scf_convergence", &out->declared_scf_convergence) &&
                 aim_h5_h5_get_str_scalar(g, "summary", out->summary, sizeof(out->summary));
        if (ok) {
            (void)aim_h5_h5_get_i32_scalar(g, "n_antiunitary", &out->n_antiunitary);
            (void)aim_h5_h5_get_i32_scalar(g, "hamiltonian_pv", &out->hamiltonian_pv);
            (void)aim_h5_h5_get_i32_scalar(g, "closure_repaired", &out->closure_repaired);
            (void)aim_h5_h5_get_f64_scalar(g, "worst_rejected_ratio", &out->worst_rejected_ratio);
            (void)aim_h5_h5_get_f64_scalar(g, "worst_rejected_residual_rho", &out->worst_rejected_rho);
            (void)aim_h5_h5_get_f64_scalar(g, "worst_rejected_residual_grad", &out->worst_rejected_grad);
            (void)aim_h5_h5_get_f64_scalar(g, "worst_certified_ratio", &out->worst_certified_ratio);
            (void)aim_h5_h5_get_f64_scalar(g, "worst_rejected_residual_leak", &out->worst_rejected_leak);
            (void)aim_h5_h5_get_f64_scalar(g, "worst_rejected_residual_unitary", &out->worst_rejected_unitary);
            (void)aim_h5_h5_get_f64_scalar(g, "worst_rejected_residual_occupation", &out->worst_rejected_occupation);
            (void)aim_h5_h5_get_str_scalar(g, "label_found", out->label_found, sizeof(out->label_found));
            (void)aim_h5_h5_get_str_scalar(g, "label_used", out->label_used, sizeof(out->label_used));
            (void)aim_h5_h5_get_str_scalar(g, "not_evaluated", out->not_evaluated, sizeof(out->not_evaluated));
            /* a file written before the notice has none of these */
            (void)aim_h5_h5_get_i32_scalar(g, "notice_n_window", &out->notice_n_window);
            (void)aim_h5_h5_get_i32_scalar(g, "notice_n_used", &out->notice_n_used);
            (void)aim_h5_h5_get_f64_scalar(g, "notice_ratio", &out->notice_ratio);
            (void)aim_h5_h5_get_f64_scalar(g, "notice_tol", &out->notice_tol);
            (void)aim_h5_h5_get_str_scalar(g, "notice_group", out->notice_group, sizeof(out->notice_group));
            (void)aim_h5_h5_get_str_scalar(g, "notice", out->notice, sizeof(out->notice));
            if (aim_h5_h5_get_i64_attr(g, "certificate_evaluations", &n_cert)) out->certificate_evaluations = n_cert;
            rc = AIM_OK;
        } else {
            rc = AIM_ERR_PARSE;
        }
        H5Gclose(g);
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

int32_t aim_h5_read_symmetry_ops(const char *h5_path, int32_t max_ops, aim_h5_symmetry_op *out, int32_t *n_out)
{
    if (!h5_path || !*h5_path || !n_out || (out && max_ops < 0)) return AIM_ERR_ARG;
    *n_out = 0;
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t open_rc = AIM_ERR_IO;
    hid_t g_aim = aim_h5_open_mol_subgroup_ro_locked(h5_path, "aim", &fid, &mol, &close_mol, &open_rc);
    int32_t rc = AIM_ERR_UNSUPPORTED;
    hid_t g = (g_aim >= 0) ? aim_h5_h5_group_open_opt(g_aim, "symmetry") : -1;
    hid_t go = (g >= 0) ? aim_h5_h5_group_open_opt(g, "operations") : -1;
    if (go >= 0) {
        size_t n = 0, nn = 0, stride = 0;
        double *det = aim_h5_h5_read_f64_all(go, "det", NULL, NULL, &n);
        int32_t *kept = aim_h5_h5_read_i32_all(go, "kept", NULL, NULL, &nn);
        int32_t *near_miss = aim_h5_h5_read_i32_all(go, "near_miss", NULL, NULL, &nn);
        int32_t *lowb = aim_h5_h5_read_i32_all(go, "lower_bound", NULL, NULL, &nn);
        int32_t *wobs = aim_h5_h5_read_i32_all(go, "worst_observable", NULL, NULL, &nn);
        double *rr = aim_h5_h5_read_f64_all(go, "residual_rho", NULL, NULL, &nn);
        double *rg = aim_h5_h5_read_f64_all(go, "residual_grad", NULL, NULL, &nn);
        double *ra = aim_h5_h5_read_f64_all(go, "residual_ratio", NULL, NULL, &nn);
        double *rlk = aim_h5_h5_read_f64_all(go, "residual_leak", NULL, NULL, &nn); /* absent in files of a run before the orbital certificate */
        double *ru = aim_h5_h5_read_f64_all(go, "residual_unitary", NULL, NULL, &nn);
        double *ro = aim_h5_h5_read_f64_all(go, "residual_occupation", NULL, NULL, &nn);
        double *rcl = aim_h5_h5_read_f64_all(go, "residual_closure", NULL, NULL, &nn);
        char *names = aim_h5_h5_read_str_arr(go, "name", &nn, &stride);
        if (det && kept && near_miss && lowb && wobs && rr && rg && ra && names && n <= INT32_MAX) {
            *n_out = (int32_t)n;
            rc = AIM_OK;
            if (out) {
                for (size_t k = 0; k < n && (int64_t)k < max_ops; ++k) {
                    memset(&out[k], 0, sizeof(out[k]));
                    snprintf(out[k].name, sizeof(out[k].name), "%s", names + k * stride);
                    out[k].det = det[k];
                    out[k].kept = kept[k];
                    out[k].near_miss = near_miss[k];
                    out[k].lower_bound = lowb[k];
                    out[k].worst_observable = wobs[k];
                    out[k].residual_rho = rr[k];
                    out[k].residual_grad = rg[k];
                    out[k].residual_ratio = ra[k];
                    if (rlk) out[k].residual_leak = rlk[k];
                    if (ru) out[k].residual_unitary = ru[k];
                    if (ro) out[k].residual_occupation = ro[k];
                    if (rcl) out[k].residual_closure = rcl[k];
                }
            }
        } else {
            rc = AIM_ERR_PARSE;
        }
        free(det); free(kept); free(near_miss); free(lowb); free(wobs); free(rr); free(rg); free(ra); free(names);
        free(rlk); free(ru); free(ro); free(rcl);
        H5Gclose(go);
    }
    if (g >= 0) H5Gclose(g);
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

#else

int32_t aim_h5_read_symmetry(const char *h5_path, aim_h5_symmetry_report *out)
{
    (void)h5_path;
    if (out) memset(out, 0, sizeof(*out));
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_symmetry_ops(const char *h5_path, int32_t max_ops, aim_h5_symmetry_op *out, int32_t *n_out)
{
    (void)h5_path; (void)max_ops; (void)out;
    if (n_out) *n_out = 0;
    return AIM_ERR_UNSUPPORTED;
}

#endif
