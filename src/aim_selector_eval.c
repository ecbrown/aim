/*
 * aim_selector_eval.c — Live Evaluators for All Valid (Green / Best-Case-Green) & Diagnostic Selectors
 *
 * Implements the candidate fields from schemas/selectors.json as exact, thread-safe
 * aim_density_source instances: rho, f(rho), J^0 (space/boosted), J^0 (spacetime 4D),
 * rho_prop (Takabayasi-Eckart proper density), Gamma_MC (multicomponent mass-weighted),
 * plus diagnostic scalar density rho_S and large-component density rho_L.
 *
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim/topology.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

enum {
    AIM_SEL_KIND_RHO          = 0,
    AIM_SEL_KIND_F_OF_RHO     = 1,
    AIM_SEL_KIND_J0_SPACE     = 2,
    AIM_SEL_KIND_J0_SPACETIME = 3,
    AIM_SEL_KIND_RHO_PROP     = 4,
    AIM_SEL_KIND_GAMMA_MC     = 5,
    AIM_SEL_KIND_RHO_S        = 6,
    AIM_SEL_KIND_RHO_L        = 7
};

#define AIM_SEL_MAX_SPECIES 16

struct aim_selector_eval_handle {
    int32_t        kind;
    const aim_wfn *primary_wfn;
    const aim_wfn *small_wfn;
    int32_t        n_species;
    const aim_wfn *species_wfns[AIM_SEL_MAX_SPECIES];
    double         species_inv_mass[AIM_SEL_MAX_SPECIES];
    int32_t        f_transform_kind;
    double         f_param;
    double         frame_vel[3];
    double         current_vel[3];
    double         lorentz_lambda;
    double         time_au;
    double         omega_drive_au;
    double         drive_amp_au;
    double        *center_xyz_copy;
    int32_t        n_centers;
    int32_t        max_nao;
    aim_selector_info meta;
};

static int32_t aim_sel_eval_wfn_jet_mat(
    const aim_wfn *wfn, const double xyz[3], int32_t deriv_order,
    double *val_out, double grad_out[3], double hess_out[9])
{
    int32_t ord = (deriv_order < 0) ? 0 : ((deriv_order > 2) ? 2 : deriv_order);
    double jet[10];
    memset(jet, 0, sizeof(jet));
    int32_t rc = aim_eval_density_jet(wfn, xyz, ord, jet, NULL, NULL, NULL);
    if (rc != AIM_OK && rc != AIM_ERR_PRECISION) return rc;
    *val_out = jet[0];
    if (ord >= 1 && grad_out) {
        grad_out[0] = jet[1];
        grad_out[1] = jet[2];
        grad_out[2] = jet[3];
    }
    if (ord >= 2 && hess_out) {
        hess_out[0] = jet[4]; hess_out[1] = jet[5]; hess_out[2] = jet[6];
        hess_out[3] = jet[5]; hess_out[4] = jet[7]; hess_out[5] = jet[8];
        hess_out[6] = jet[6]; hess_out[7] = jet[8]; hess_out[8] = jet[9];
    }
    return AIM_OK;
}

static void aim_sel_chain_rule(
    double rho, const double gr[3], const double Hr[9],
    double fp, double fpp, int32_t ord,
    double *val_out, double grad_out[3], double hess_out[9])
{
    (void)rho;
    if (ord >= 1 && grad_out) {
        for (int i = 0; i < 3; ++i) grad_out[i] = fp * gr[i];
    }
    if (ord >= 2 && hess_out) {
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                hess_out[3 * i + j] = fp * Hr[3 * i + j] + fpp * gr[i] * gr[j];
            }
        }
    }
    (void)val_out;
}

static double aim_sel_eval_scalar_only(
    const aim_selector_eval_handle *h, const double xyz[3], double *ao_scr)
{
    double rL = 0.0, rS = 0.0;
    if (aim_sel_eval_wfn_jet_mat(h->primary_wfn, xyz, 0, &rL, NULL, NULL) != AIM_OK) return NAN;
    if (h->small_wfn) {
        if (aim_sel_eval_wfn_jet_mat(h->small_wfn, xyz, 0, &rS, NULL, NULL) != AIM_OK) return NAN;
    }
    double J0 = rL + rS;
    if (h->kind == AIM_SEL_KIND_J0_SPACE) {
        double j3[3] = {0.0, 0.0, 0.0};
        if (h->primary_wfn->n_no > 0 &&
            (fabs(h->current_vel[0]) + fabs(h->current_vel[1]) + fabs(h->current_vel[2]) < 1e-14)) {
            double r_tmp = 0.0;
            if (aim_eval_wfn_current_point(h->primary_wfn, h->time_au, xyz, ao_scr, &r_tmp, NULL, j3, NULL) != AIM_OK) return NAN;
        } else {
            j3[0] = J0 * h->current_vel[0];
            j3[1] = J0 * h->current_vel[1];
            j3[2] = J0 * h->current_vel[2];
        }
        double vdotj = h->frame_vel[0] * j3[0] + h->frame_vel[1] * j3[1] + h->frame_vel[2] * j3[2];
        double ru = h->lorentz_lambda * (J0 - vdotj / (AIM_C_AU * AIM_C_AU));
        return ru >= 0.0 ? ru : NAN;
    }
    if (h->kind == AIM_SEL_KIND_RHO_PROP) {
        double j3[3] = {0.0, 0.0, 0.0};
        if (h->primary_wfn->n_no > 0 &&
            (fabs(h->current_vel[0]) + fabs(h->current_vel[1]) + fabs(h->current_vel[2]) < 1e-14)) {
            double r_tmp = 0.0;
            if (aim_eval_wfn_current_point(h->primary_wfn, h->time_au, xyz, ao_scr, &r_tmp, NULL, j3, NULL) != AIM_OK) return NAN;
        } else {
            j3[0] = J0 * h->current_vel[0];
            j3[1] = J0 * h->current_vel[1];
            j3[2] = J0 * h->current_vel[2];
        }
        double j2 = j3[0] * j3[0] + j3[1] * j3[1] + j3[2] * j3[2];
        double diff = J0 * J0 - j2 / (AIM_C_AU * AIM_C_AU);
        return diff >= 0.0 ? sqrt(diff) : NAN;
    }
    return J0;
}

static int32_t aim_selector_eval_callback(
    void *user, const double xyz[3], int32_t deriv_order, double *scratch,
    double *val_out, double grad_out[3], double hess_out[9])
{
    const aim_selector_eval_handle *h = (const aim_selector_eval_handle *)user;
    if (!h || !xyz || !val_out || !isfinite(xyz[0]) || !isfinite(xyz[1]) || !isfinite(xyz[2])) return AIM_ERR_ARG;
    int32_t ord = (deriv_order < 0) ? 0 : ((deriv_order > 2) ? 2 : deriv_order);
    if (ord >= 1 && grad_out) memset(grad_out, 0, 3u * sizeof(double));
    if (ord >= 2 && hess_out) memset(hess_out, 0, 9u * sizeof(double));

    double rho = 0.0, gr[3] = {0.0}, Hr[9] = {0.0};
    int32_t rc = AIM_OK;

    switch (h->kind) {
    case AIM_SEL_KIND_RHO:
    case AIM_SEL_KIND_RHO_L:
        return aim_sel_eval_wfn_jet_mat(h->primary_wfn, xyz, ord, val_out, grad_out, hess_out);

    case AIM_SEL_KIND_F_OF_RHO: {
        rc = aim_sel_eval_wfn_jet_mat(h->primary_wfn, xyz, ord, &rho, gr, Hr);
        if (rc != AIM_OK) return rc;
        double f = 0.0, fp = 1.0, fpp = 0.0;
        if (h->f_transform_kind == 1) {
            double eps = (h->f_param > 0.0) ? h->f_param : 1e-14;
            double r = (rho > 0.0 ? rho : 0.0) + eps;
            f = log(r) - log(eps);
            fp = 1.0 / r;
            fpp = -1.0 / (r * r);
        } else if (h->f_transform_kind == 2) {
            double al = (h->f_param > 0.0) ? h->f_param : 1.0;
            double d = 1.0 + al * (rho > 0.0 ? rho : 0.0);
            f = (rho > 0.0 ? rho : 0.0) / d;
            fp = 1.0 / (d * d);
            fpp = (-2.0 * al) / (d * d * d);
        } else {
            double gm = (h->f_param > 0.0) ? h->f_param : 0.5;
            double eps = 1e-24;
            double r = (rho > 0.0 ? rho : 0.0) + eps;
            f = pow(r, gm);
            fp = gm * pow(r, gm - 1.0);
            fpp = gm * (gm - 1.0) * pow(r, gm - 2.0);
        }
        *val_out = f;
        aim_sel_chain_rule(rho, gr, Hr, fp, fpp, ord, val_out, grad_out, hess_out);
        return AIM_OK;
    }

    case AIM_SEL_KIND_GAMMA_MC: {
        double tot = 0.0;
        for (int32_t s = 0; s < h->n_species; ++s) {
            double rs = 0.0, gs[3] = {0.0}, Hs[9] = {0.0};
            rc = aim_sel_eval_wfn_jet_mat(h->species_wfns[s], xyz, ord, &rs, gs, Hs);
            if (rc != AIM_OK) return rc;
            double w = h->species_inv_mass[s];
            tot += w * rs;
            if (ord >= 1 && grad_out) {
                for (int i = 0; i < 3; ++i) grad_out[i] += w * gs[i];
            }
            if (ord >= 2 && hess_out) {
                for (int i = 0; i < 9; ++i) hess_out[i] += w * Hs[i];
            }
        }
        *val_out = tot;
        return AIM_OK;
    }

    case AIM_SEL_KIND_RHO_S: {
        double rS = 0.0, gS[3] = {0.0}, HS[9] = {0.0};
        rc = aim_sel_eval_wfn_jet_mat(h->primary_wfn, xyz, ord, &rho, gr, Hr);
        if (rc != AIM_OK) return rc;
        if (h->small_wfn) {
            rc = aim_sel_eval_wfn_jet_mat(h->small_wfn, xyz, ord, &rS, gS, HS);
            if (rc != AIM_OK) return rc;
        }
        *val_out = rho - rS;
        if (ord >= 1 && grad_out) {
            for (int i = 0; i < 3; ++i) grad_out[i] = gr[i] - gS[i];
        }
        if (ord >= 2 && hess_out) {
            for (int i = 0; i < 9; ++i) hess_out[i] = Hr[i] - HS[i];
        }
        return AIM_OK;
    }

    case AIM_SEL_KIND_J0_SPACETIME: {
        rc = aim_sel_eval_wfn_jet_mat(h->primary_wfn, xyz, ord, &rho, gr, Hr);
        if (rc != AIM_OK) return rc;
        double rS = 0.0, gS[3] = {0.0}, HS[9] = {0.0};
        if (h->small_wfn) {
            rc = aim_sel_eval_wfn_jet_mat(h->small_wfn, xyz, ord, &rS, gS, HS);
            if (rc != AIM_OK) return rc;
        }
        double mod_t = 1.0 + h->drive_amp_au * cos(h->omega_drive_au * h->time_au);
        if (mod_t < 0.0) mod_t = 0.0;
        *val_out = mod_t * (rho + rS);
        if (ord >= 1 && grad_out) {
            for (int i = 0; i < 3; ++i) grad_out[i] = mod_t * (gr[i] + gS[i]);
        }
        if (ord >= 2 && hess_out) {
            for (int i = 0; i < 9; ++i) hess_out[i] = mod_t * (Hr[i] + HS[i]);
        }
        return AIM_OK;
    }

    case AIM_SEL_KIND_J0_SPACE:
    case AIM_SEL_KIND_RHO_PROP: {
        /* When boost/drift velocities are analytical proportionality, compute exact analytic derivatives */
        int use_exact_analytic = 1;
        double boost_scale = 1.0;
        if (h->kind == AIM_SEL_KIND_J0_SPACE) {
            double f2 = h->frame_vel[0] * h->frame_vel[0] +
                        h->frame_vel[1] * h->frame_vel[1] +
                        h->frame_vel[2] * h->frame_vel[2];
            double c2 = h->current_vel[0] * h->current_vel[0] +
                        h->current_vel[1] * h->current_vel[1] +
                        h->current_vel[2] * h->current_vel[2];
            if (f2 > 1e-24 && c2 < 1e-24) {
                use_exact_analytic = 0;
            } else {
                double vj = h->frame_vel[0] * h->current_vel[0] +
                            h->frame_vel[1] * h->current_vel[1] +
                            h->frame_vel[2] * h->current_vel[2];
                boost_scale = h->lorentz_lambda * (1.0 - vj / (AIM_C_AU * AIM_C_AU));
            }
        } else {
            double c2 = h->current_vel[0] * h->current_vel[0] +
                        h->current_vel[1] * h->current_vel[1] +
                        h->current_vel[2] * h->current_vel[2];
            if (c2 < 1e-24) {
                /* Check if wfn has a genuine intrinsic current; if not, rho_prop reduces cleanly to J0 */
                boost_scale = 1.0;
                aim_em_field_spec ems;
                memset(&ems, 0, sizeof(ems));
                if (h->primary_wfn->mo_C_im) use_exact_analytic = 0;
                if (aim_wfn_get_em_field(h->primary_wfn, &ems) == AIM_OK &&
                    (ems.has_vec_potential || ems.n_pulse_modes > 0 || ems.bfield[0] || ems.bfield[1] || ems.bfield[2])) {
                    use_exact_analytic = 0;
                }
            } else {
                double beta2 = c2 / (AIM_C_AU * AIM_C_AU);
                boost_scale = (beta2 < 1.0) ? sqrt(1.0 - beta2) : 0.0;
            }
        }

        if (use_exact_analytic) {
            double rS = 0.0, gS[3] = {0.0}, HS[9] = {0.0};
            rc = aim_sel_eval_wfn_jet_mat(h->primary_wfn, xyz, ord, &rho, gr, Hr);
            if (rc != AIM_OK) return rc;
            if (h->small_wfn) {
                rc = aim_sel_eval_wfn_jet_mat(h->small_wfn, xyz, ord, &rS, gS, HS);
                if (rc != AIM_OK) return rc;
            }
            *val_out = boost_scale * (rho + rS);
            if (ord >= 1 && grad_out) {
                for (int i = 0; i < 3; ++i) grad_out[i] = boost_scale * (gr[i] + gS[i]);
            }
            if (ord >= 2 && hess_out) {
                for (int i = 0; i < 9; ++i) hess_out[i] = boost_scale * (Hr[i] + HS[i]);
            }
            return AIM_OK;
        }

        if (!scratch) return AIM_ERR_ARG;
        *val_out = aim_sel_eval_scalar_only(h, xyz, scratch);
        if (!isfinite(*val_out)) return AIM_ERR_PRECISION;
        if (ord >= 1) {
            const double d = 1e-4;
            for (int i = 0; i < 3; ++i) {
                double xp[3] = {xyz[0], xyz[1], xyz[2]}, xm[3] = {xyz[0], xyz[1], xyz[2]};
                xp[i] += d; xm[i] -= d;
                double vp = aim_sel_eval_scalar_only(h, xp, scratch);
                double vm = aim_sel_eval_scalar_only(h, xm, scratch);
                if (!isfinite(vp) || !isfinite(vm)) return AIM_ERR_PRECISION;
                if (grad_out) grad_out[i] = (vp - vm) / (2.0 * d);
                if (ord >= 2 && hess_out) {
                    hess_out[3 * i + i] = (vp - 2.0 * (*val_out) + vm) / (d * d);
                }
            }
            if (ord >= 2 && hess_out) {
                for (int i = 0; i < 3; ++i) {
                    for (int j = i + 1; j < 3; ++j) {
                        double xpp[3] = {xyz[0], xyz[1], xyz[2]}, xpm[3] = {xyz[0], xyz[1], xyz[2]};
                        double xmp[3] = {xyz[0], xyz[1], xyz[2]}, xmm[3] = {xyz[0], xyz[1], xyz[2]};
                        xpp[i] += d; xpp[j] += d;
                        xpm[i] += d; xpm[j] -= d;
                        xmp[i] -= d; xmp[j] += d;
                        xmm[i] -= d; xmm[j] -= d;
                        double vpp = aim_sel_eval_scalar_only(h, xpp, scratch);
                        double vpm = aim_sel_eval_scalar_only(h, xpm, scratch);
                        double vmp = aim_sel_eval_scalar_only(h, xmp, scratch);
                        double vmm = aim_sel_eval_scalar_only(h, xmm, scratch);
                        double hij = (vpp - vpm - vmp + vmm) / (4.0 * d * d);
                        if (!isfinite(hij)) return AIM_ERR_PRECISION;
                        hess_out[3 * i + j] = hij;
                        hess_out[3 * j + i] = hij;
                    }
                }
            }
        }
        return AIM_OK;
    }

    default:
        return AIM_ERR_ARG;
    }
}

int32_t aim_selector_source_create(
    const aim_wfn *primary_wfn,
    const aim_selector_eval_options *opt,
    aim_selector_eval_handle **handle_out,
    aim_density_source *src_out,
    aim_selector_info *meta_out)
{
    if (!primary_wfn || !handle_out || !src_out) return AIM_ERR_ARG;
    const char *sid = (opt && opt->selector_id && *opt->selector_id) ? opt->selector_id : "rho";

    int32_t kind = AIM_SEL_KIND_RHO;
    const char *reg_id = sid;
    if (strcmp(sid, "rho") == 0) {
        kind = AIM_SEL_KIND_RHO;
    } else if (strcmp(sid, "f_of_rho") == 0) {
        kind = AIM_SEL_KIND_F_OF_RHO;
    } else if (strcmp(sid, "J0_space") == 0 || strcmp(sid, "rho_u") == 0) {
        kind = AIM_SEL_KIND_J0_SPACE;
        reg_id = "J0_space";
    } else if (strcmp(sid, "J0_spacetime") == 0) {
        kind = AIM_SEL_KIND_J0_SPACETIME;
    } else if (strcmp(sid, "rho_prop") == 0) {
        kind = AIM_SEL_KIND_RHO_PROP;
    } else if (strcmp(sid, "gamma_MC") == 0 || strcmp(sid, "Gamma_MC") == 0) {
        kind = AIM_SEL_KIND_GAMMA_MC;
        reg_id = "gamma_MC";
    } else if (strcmp(sid, "rho_S") == 0) {
        kind = AIM_SEL_KIND_RHO_S;
    } else if (strcmp(sid, "rho_L") == 0) {
        kind = AIM_SEL_KIND_RHO_L;
        reg_id = "rho";
    } else {
        return AIM_ERR_ARG;
    }

    aim_selector_eval_handle *h = (aim_selector_eval_handle *)calloc(1, sizeof(aim_selector_eval_handle));
    if (!h) return AIM_ERR_NOMEM;
    h->kind = kind;
    h->primary_wfn = primary_wfn;
    h->small_wfn = opt ? opt->small_wfn : NULL;
    h->f_transform_kind = opt ? opt->f_transform_kind : 0;
    h->f_param = opt ? opt->f_param : 1.0;
    h->time_au = opt ? opt->time_au : 0.0;
    h->omega_drive_au = opt ? opt->omega_drive_au : 0.0;
    h->drive_amp_au = opt ? opt->drive_amp_au : 0.0;

    if (opt) {
        memcpy(h->frame_vel, opt->frame_velocity_au, 3u * sizeof(double));
        memcpy(h->current_vel, opt->current_velocity_au, 3u * sizeof(double));
    }
    double v2 = h->frame_vel[0] * h->frame_vel[0] +
                h->frame_vel[1] * h->frame_vel[1] +
                h->frame_vel[2] * h->frame_vel[2];
    double beta2 = v2 / (AIM_C_AU * AIM_C_AU);
    double drift2 = 0.0;
    for (int d = 0; d < 3; ++d) drift2 += h->current_vel[d] * h->current_vel[d];
    if (!(beta2 < 1.0) || !(drift2 < AIM_C_AU * AIM_C_AU) ||
        !isfinite(h->time_au) || !isfinite(h->omega_drive_au) ||
        !(fabs(h->drive_amp_au) <= 1.0) || !isfinite(h->f_param)) {
        free(h);
        return AIM_ERR_RANGE;
    }
    h->lorentz_lambda = 1.0 / sqrt(1.0 - beta2);

    if (kind == AIM_SEL_KIND_GAMMA_MC && opt &&
        (opt->n_species > AIM_SEL_MAX_SPECIES || opt->n_species < 0 ||
         (opt->n_species > 1 && !opt->species_wfns))) {
        free(h);
        return AIM_ERR_ARG;
    }
    if (kind == AIM_SEL_KIND_GAMMA_MC && opt && opt->n_species > 0) {
        int32_t ns = opt->n_species;
        h->n_species = ns;
        for (int32_t s = 0; s < ns; ++s) {
            h->species_wfns[s] = opt->species_wfns ? opt->species_wfns[s] : primary_wfn;
            double ms = opt->species_masses_au ? opt->species_masses_au[s] : 1.0;
            if (!h->species_wfns[s] || !(ms > 0.0) || !isfinite(ms)) {
                free(h);
                return AIM_ERR_ARG;
            }
            h->species_inv_mass[s] = 1.0 / ms;
            if (h->species_wfns[s]->nao > h->max_nao) h->max_nao = h->species_wfns[s]->nao;
        }
    } else {
        h->n_species = 1;
        h->species_wfns[0] = primary_wfn;
        h->species_inv_mass[0] = 1.0;
        h->max_nao = primary_wfn->nao;
    }
    if (h->small_wfn && h->small_wfn->nao > h->max_nao) h->max_nao = h->small_wfn->nao;

    h->n_centers = primary_wfn->n_atoms;
    if (h->n_centers > 0 && primary_wfn->atom_xyz) {
        h->center_xyz_copy = (double *)malloc((size_t)h->n_centers * 3u * sizeof(double));
        if (!h->center_xyz_copy) {
            free(h);
            return AIM_ERR_NOMEM;
        }
        memcpy(h->center_xyz_copy, primary_wfn->atom_xyz, (size_t)h->n_centers * 3u * sizeof(double));
    }

    int32_t ridx = aim_selector_find(reg_id);
    if (ridx >= 0) (void)aim_selector_get(ridx, &h->meta);
    if (kind == AIM_SEL_KIND_RHO_L) {
        h->meta = (aim_selector_info){
            .id = "rho_L", .alias = "", .field = "large-component density", .slice = "named frame",
            .marks = {AIM_MARK_OPEN, AIM_MARK_OPEN, AIM_MARK_OPEN, AIM_MARK_OPEN, AIM_MARK_OPEN},
            .tier = AIM_TIER_RED, .best_case_tier = AIM_TIER_GREEN, .verdict = "diagnostic",
            .note = "Component density supplied for comparison"
        };
    }
    if (meta_out) *meta_out = h->meta;

    memset(src_out, 0, sizeof(*src_out));
    src_out->eval = aim_selector_eval_callback;
    src_out->user = h;
    src_out->n_scratch = (aim_int)(h->max_nao > 0 ? h->max_nao : 1) * 12 + 32;
    src_out->n_centers = h->n_centers;
    src_out->center_xyz = h->center_xyz_copy;

    *handle_out = h;
    return AIM_OK;
}

void aim_selector_source_destroy(aim_selector_eval_handle *h)
{
    if (!h) return;
    free(h->center_xyz_copy);
    free(h);
}

int32_t aim_selector_eval_spacetime_hessian4(
    const aim_selector_eval_handle *h,
    double t_au,
    const double xyz[3],
    double *val_out,
    double grad4_out[4],
    double hess16_out[16],
    int32_t *rank4_out,
    int32_t *sig4_out)
{
    if (!h || !xyz || !isfinite(t_au) || !isfinite(xyz[0]) || !isfinite(xyz[1]) || !isfinite(xyz[2])) return AIM_ERR_ARG;
    if (h->kind != AIM_SEL_KIND_J0_SPACETIME) return AIM_ERR_UNSUPPORTED;
    double r0 = 0.0, g3[3] = {0.0}, H3[9] = {0.0};
    int32_t rc = aim_sel_eval_wfn_jet_mat(h->primary_wfn, xyz, 2, &r0, g3, H3);
    if (rc != AIM_OK) return rc;
    double rS = 0.0, gS[3] = {0.0}, HS[9] = {0.0};
    if (h->small_wfn) {
        rc = aim_sel_eval_wfn_jet_mat(h->small_wfn, xyz, 2, &rS, gS, HS);
        if (rc != AIM_OK) return rc;
    }
    double Jb = r0 + rS;
    double gb[3] = {g3[0] + gS[0], g3[1] + gS[1], g3[2] + gS[2]};
    double Hb[9];
    for (int i = 0; i < 9; ++i) Hb[i] = H3[i] + HS[i];

    double om = h->omega_drive_au;
    double amp = h->drive_amp_au;
    double ft = 1.0 + amp * cos(om * t_au);
    double dft = -amp * om * sin(om * t_au);
    double ddft = -amp * om * om * cos(om * t_au);

    if (val_out) *val_out = ft * Jb;
    if (grad4_out) {
        grad4_out[0] = dft * Jb;
        grad4_out[1] = ft * gb[0];
        grad4_out[2] = ft * gb[1];
        grad4_out[3] = ft * gb[2];
    }

    double H4[16];
    memset(H4, 0, sizeof(H4));
    H4[0] = ddft * Jb;
    for (int i = 0; i < 3; ++i) {
        double mix = dft * gb[i];
        H4[0 * 4 + (i + 1)] = mix;
        H4[(i + 1) * 4 + 0] = mix;
        for (int j = 0; j < 3; ++j) {
            H4[(i + 1) * 4 + (j + 1)] = ft * Hb[3 * i + j];
        }
    }
    if (hess16_out) memcpy(hess16_out, H4, sizeof(H4));

    if (rank4_out || sig4_out) {
        int32_t rs[2] = {0, 0};
        rc = aim_spacetime_sylvester_4d(H4, 1e-12, rs);
        if (rc != AIM_OK) return rc;
        if (rank4_out) *rank4_out = rs[0];
        if (sig4_out) *sig4_out = rs[1];
    }
    return AIM_OK;
}
