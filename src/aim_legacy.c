/*
 * aim_legacy.c — Quarantined Legacy Literature Wall & Generous Reconciliations
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_h5_internal.h"

#ifdef AIM_ENABLE_LEGACY_LITERATURE

int32_t aim_legacy_reconcile_bader(
    int32_t legacy_opt_in,
    int32_t n_atoms,
    const aim_atom_result *atoms,
    aim_legacy_bader_reconcile *out)
{
    if (!legacy_opt_in) return AIM_ERR_LEGACY_WALLED;
    if (n_atoms <= 0 || !atoms || !out) return AIM_ERR_ARG;

    for (int32_t a = 0; a < n_atoms; ++a) {
        double ev = isfinite(atoms[a].G) ? (-atoms[a].G) : NAN;
        double ei = atoms[a].E_BIE;
        double vi = atoms[a].V_BIE;
        double def = (isfinite(atoms[a].G) && isfinite(vi)) ? (2.0 * atoms[a].G + vi) : NAN;
        double res = (isfinite(ei) && isfinite(ev) && isfinite(def)) ? fabs((ei - ev) - def) : NAN;
        out[a].atom_index = atoms[a].atom_index;
        out[a].E_virial_assumed = ev;
        out[a].E_bie_canonical = ei;
        out[a].virial_defect = def;
        out[a].boundary_lagrangian_defect = atoms[a].L;
        out[a].reconciliation_residual = res;
    }
    return AIM_OK;
}

int32_t aim_legacy_reconcile_oviedo(
    int32_t legacy_opt_in,
    int32_t n_atoms,
    const aim_atom_result *atoms,
    const double *e_intra,
    const double *e_inter_matrix,
    aim_legacy_oviedo_reconcile *out)
{
    if (!legacy_opt_in) return AIM_ERR_LEGACY_WALLED;
    if (n_atoms <= 0 || !atoms || !e_intra || !e_inter_matrix || !out) return AIM_ERR_ARG;

    for (int32_t a = 0; a < n_atoms; ++a) {
        double v_inter_half = 0.0;
        for (int32_t b = 0; b < n_atoms; ++b) {
            if (b != a) v_inter_half += 0.5 * e_inter_matrix[(size_t)a * (size_t)n_atoms + (size_t)b];
        }
        double e_eff = e_intra[a] + v_inter_half;
        out[a].atom_index = atoms[a].atom_index;
        out[a].E_self_oviedo = e_intra[a];
        out[a].V_inter_oviedo_halfsum = v_inter_half;
        out[a].E_eff_oviedo = e_eff;
        out[a].E_bie_canonical = atoms[a].E_BIE;
        out[a].dV_maxwell_surface = isfinite(atoms[a].E_BIE) ? (e_eff - atoms[a].E_BIE) : NAN;
    }
    return AIM_OK;
}

int32_t aim_legacy_reconcile_keith(
    int32_t legacy_opt_in,
    int32_t n_atoms,
    const aim_atom_result *atoms,
    const double *origin_xyz3,
    int32_t n_bonds,
    const int32_t *bond_pairs2,
    aim_legacy_keith_reconcile *out)
{
    if (!legacy_opt_in) return AIM_ERR_LEGACY_WALLED;
    if (n_atoms <= 0 || !atoms || !out) return AIM_ERR_ARG;

    if (n_bonds < 0 || (n_bonds && !bond_pairs2)) return AIM_ERR_ARG;
    for (int32_t e = 0; e < n_bonds; ++e) {
        int32_t a = bond_pairs2[2u * (size_t)e], b = bond_pairs2[2u * (size_t)e + 1u];
        if (a < 0 || b < 0 || a >= n_atoms || b >= n_atoms || a == b) return AIM_ERR_ARG;
    }

    const double zero_orig[3] = {0.0, 0.0, 0.0};
    const double *orig = origin_xyz3 ? origin_xyz3 : zero_orig;

    double q_tot = 0.0;
    for (int32_t a = 0; a < n_atoms; ++a) q_tot += atoms[a].q;
    double q_shift = q_tot / (double)n_atoms;

    double *phi = (double *)calloc((size_t)n_atoms, sizeof(double));
    double *rhs = (double *)calloc((size_t)n_atoms, sizeof(double));
    double *lap = (double *)calloc((size_t)n_atoms * (size_t)n_atoms, sizeof(double));
    double *adj = (double *)calloc((size_t)n_atoms * (size_t)n_atoms, sizeof(double));
    if (!phi || !rhs || !lap || !adj) {
        free(phi); free(rhs); free(lap); free(adj);
        return AIM_ERR_NOMEM;
    }
    for (int32_t a = 0; a < n_atoms; ++a) rhs[a] = atoms[a].q - q_shift;

    if (n_bonds > 0 && bond_pairs2) {
        for (int32_t e = 0; e < n_bonds; ++e) {
            int32_t u = bond_pairs2[2u * (size_t)e + 0];
            int32_t v = bond_pairs2[2u * (size_t)e + 1];
            if (u >= 0 && u < n_atoms && v >= 0 && v < n_atoms && u != v) {
                adj[(size_t)u * (size_t)n_atoms + (size_t)v] = 1.0;
                adj[(size_t)v * (size_t)n_atoms + (size_t)u] = 1.0;
            }
        }
    } else {
        for (int32_t a = 0; a < n_atoms; ++a) {
            for (int32_t b = a + 1; b < n_atoms; ++b) {
                adj[(size_t)a * (size_t)n_atoms + (size_t)b] = 1.0;
                adj[(size_t)b * (size_t)n_atoms + (size_t)a] = 1.0;
            }
        }
    }

    for (int32_t a = 0; a < n_atoms; ++a) {
        double deg = 0.0;
        for (int32_t b = 0; b < n_atoms; ++b) {
            double w = adj[(size_t)a * (size_t)n_atoms + (size_t)b];
            if (w > 0.0) {
                lap[(size_t)a * (size_t)n_atoms + (size_t)b] = -w;
                deg += w;
            }
        }
        lap[(size_t)a * (size_t)n_atoms + (size_t)a] = deg;
    }
    /* Pin one graph potential. The reduced Laplacian of a connected graph
     * is positive definite and the omitted equation follows from sum(rhs)=0. */
    for (int32_t a = 0; a < n_atoms; ++a) {
        lap[a] = 0.0;
        lap[(size_t)a * n_atoms] = 0.0;
    }
    lap[0] = 1.0;
    rhs[0] = 0.0;
    int32_t rc = aim_cholesky_solve(n_atoms, 1, lap, rhs, phi);
    if (rc != AIM_OK) {
        free(phi); free(rhs); free(lap); free(adj);
        return rc;
    }

    for (int32_t a = 0; a < n_atoms; ++a) {
        out[a].atom_index = atoms[a].atom_index;
        out[a].nuclear_charge = atoms[a].nuclear_charge;
        out[a].N = atoms[a].N;
        out[a].q = atoms[a].q;
        for (int c = 0; c < 3; ++c) {
            out[a].mu_pol_aim[c] = atoms[a].dipole[c];
            out[a].mu_ct_legacy[c] = atoms[a].q * (atoms[a].center[c] - orig[c]);
            double bf = 0.0;
            for (int32_t b = 0; b < n_atoms; ++b) {
                double w = adj[(size_t)a * (size_t)n_atoms + (size_t)b];
                if (w > 0.0) {
                    double f_ab = w * (phi[a] - phi[b]);
                    bf += 0.5 * f_ab * (atoms[a].center[c] - atoms[b].center[c]);
                }
            }
            out[a].mu_bond_flux_aim[c] = bf;
        }
    }

    free(phi); free(rhs); free(lap); free(adj);
    return AIM_OK;
}

int32_t aim_legacy_write_h5(
    int32_t legacy_opt_in,
    const char *h5_path,
    int32_t n_atoms,
    const aim_legacy_bader_reconcile *bader_opt,
    const aim_legacy_oviedo_reconcile *oviedo_opt,
    const aim_legacy_keith_reconcile *keith_opt)
{
    if (!legacy_opt_in) return AIM_ERR_LEGACY_WALLED;
    if (!h5_path || !*h5_path || n_atoms <= 0) return AIM_ERR_ARG;
#ifndef AIM_HAVE_HDF5
    (void)bader_opt; (void)oviedo_opt; (void)keith_opt;
    return AIM_ERR_UNSUPPORTED;
#else
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t wrc = AIM_OK;
    hid_t g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &wrc);
    if (g_aim < 0) {
        aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return (wrc != AIM_OK) ? wrc : AIM_ERR_IO;
    }

    int ok = 1;
    hid_t g_leg = aim_h5_h5_ensure_group(g_aim, "legacy_literature");
    if (g_leg < 0) ok = 0;
    const size_t n = (size_t)n_atoms;
    hsize_t d1[1] = {(hsize_t)n};
    hsize_t d2[2] = {(hsize_t)n, 3};

    if (ok && bader_opt) {
        hid_t gb = aim_h5_h5_ensure_group(g_leg, "bader_1990");
        double *ev = (double *)malloc(n * sizeof(double));
        double *ei = (double *)malloc(n * sizeof(double));
        double *vd = (double *)malloc(n * sizeof(double));
        double *ld = (double *)malloc(n * sizeof(double));
        if (gb >= 0 && ev && ei && vd && ld) {
            for (size_t i = 0; i < n; ++i) {
                ev[i] = bader_opt[i].E_virial_assumed;
                ei[i] = bader_opt[i].E_bie_canonical;
                vd[i] = bader_opt[i].virial_defect;
                ld[i] = bader_opt[i].boundary_lagrangian_defect;
            }
            ok = aim_h5_h5_replace_f64_arr(gb, "E_virial_assumed", 1, d1, ev) &&
                 aim_h5_h5_replace_f64_arr(gb, "E_bie_canonical", 1, d1, ei) &&
                 aim_h5_h5_replace_f64_arr(gb, "virial_defect", 1, d1, vd) &&
                 aim_h5_h5_replace_f64_arr(gb, "boundary_lagrangian_defect", 1, d1, ld);
        } else {
            ok = 0;
        }
        free(ev); free(ei); free(vd); free(ld);
        if (gb >= 0) H5Gclose(gb);
    }

    if (ok && oviedo_opt) {
        hid_t go = aim_h5_h5_ensure_group(g_leg, "oviedo_iqa");
        double *es = (double *)malloc(n * sizeof(double));
        double *vi = (double *)malloc(n * sizeof(double));
        double *ee = (double *)malloc(n * sizeof(double));
        double *ds = (double *)malloc(n * sizeof(double));
        if (go >= 0 && es && vi && ee && ds) {
            for (size_t i = 0; i < n; ++i) {
                es[i] = oviedo_opt[i].E_self_oviedo;
                vi[i] = oviedo_opt[i].V_inter_oviedo_halfsum;
                ee[i] = oviedo_opt[i].E_eff_oviedo;
                ds[i] = oviedo_opt[i].dV_maxwell_surface;
            }
            ok = aim_h5_h5_replace_f64_arr(go, "E_self_oviedo", 1, d1, es) &&
                 aim_h5_h5_replace_f64_arr(go, "V_inter_oviedo_halfsum", 1, d1, vi) &&
                 aim_h5_h5_replace_f64_arr(go, "E_eff_oviedo", 1, d1, ee) &&
                 aim_h5_h5_replace_f64_arr(go, "dV_maxwell_surface", 1, d1, ds);
        } else {
            ok = 0;
        }
        free(es); free(vi); free(ee); free(ds);
        if (go >= 0) H5Gclose(go);
    }

    if (ok && keith_opt) {
        hid_t gk = aim_h5_h5_ensure_group(g_leg, "keith_response");
        double *mct = (double *)malloc(3u * n * sizeof(double));
        double *mpol = (double *)malloc(3u * n * sizeof(double));
        double *mbf = (double *)malloc(3u * n * sizeof(double));
        if (gk >= 0 && mct && mpol && mbf) {
            for (size_t i = 0; i < n; ++i) {
                for (int c = 0; c < 3; ++c) {
                    mct[3u * i + (size_t)c] = keith_opt[i].mu_ct_legacy[c];
                    mpol[3u * i + (size_t)c] = keith_opt[i].mu_pol_aim[c];
                    mbf[3u * i + (size_t)c] = keith_opt[i].mu_bond_flux_aim[c];
                }
            }
            ok = aim_h5_h5_replace_f64_arr(gk, "mu_ct_legacy", 2, d2, mct) &&
                 aim_h5_h5_replace_f64_arr(gk, "mu_pol_aim", 2, d2, mpol) &&
                 aim_h5_h5_replace_f64_arr(gk, "mu_bond_flux_aim", 2, d2, mbf);
        } else {
            ok = 0;
        }
        free(mct); free(mpol); free(mbf);
        if (gk >= 0) H5Gclose(gk);
    }

    if (g_leg >= 0) H5Gclose(g_leg);
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return ok ? AIM_OK : AIM_ERR_IO;
#endif
}

int32_t aim_legacy_reconcile_keith_bader_mc(
    int32_t legacy_opt_in,
    const aim_h2p_series_report *series,
    aim_legacy_keith_bader_mc_reconcile *out)
{
    if (!legacy_opt_in) return AIM_ERR_LEGACY_WALLED;
    if (!series || !out) return AIM_ERR_ARG;

    const aim_h2p_series_rung *kb = &series->rungs[AIM_H2P_RUNG_KEITH_BADER_ETO];
    const aim_h2p_series_rung *qr = &series->rungs[AIM_H2P_RUNG_AIM_QUANTUM_REL];

    out->rung_id = kb->rung_id;
    out->E0_ha = kb->E0_ha;
    out->c2_par_bader_negT = -kb->kinetic_c2_par;
    out->c2_par_lchem_exact = kb->stark_c2_exact_par;
    out->virial_stark_defect = out->c2_par_bader_negT - out->c2_par_lchem_exact;
    out->raw_cation_shift_10bohr = fabs(10.0 * (2.0 - kb->N_A - kb->N_B));
    out->joint_N_A = qr->joint_N_A;
    out->comp_line_N_A = qr->comp_line_N_A;
    return AIM_OK;
}

int32_t aim_legacy_reconcile_keith_polarizability(
    int32_t legacy_opt_in,
    int32_t n_basins,
    const aim_electric_basin_result *basins,
    const double *origin_xyz3,
    aim_legacy_keith_polarizability_reconcile *out)
{
    if (!legacy_opt_in) return AIM_ERR_LEGACY_WALLED;
    if (n_basins <= 0 || !basins || !out) return AIM_ERR_ARG;

    const double zero_orig[3] = {0.0, 0.0, 0.0};
    const double *orig = origin_xyz3 ? origin_xyz3 : zero_orig;

    for (int32_t a = 0; a < n_basins; ++a) {
        out[a].basin_index = basins[a].basin_index;
        out[a].atom_index = basins[a].atom_index;
        for (int j = 0; j < 3; ++j) out[a].dq_dE[j] = basins[a].dq_dE[j];
        for (int i = 0; i < 3; ++i) {
            double ri = basins[a].center[i] - orig[i];
            for (int j = 0; j < 3; ++j) {
                int k = 3 * i + j;
                out[a].alpha_pol_aim[k] = basins[a].alpha_pol[k];
                out[a].alpha_ct_legacy[k] = ri * basins[a].dq_dE[j];
                out[a].alpha_total_legacy[k] = basins[a].alpha_pol[k] + out[a].alpha_ct_legacy[k];
                out[a].alpha_ct_flux_aim[k] = basins[a].alpha_ct_flux[k];
                out[a].alpha_total_aim[k] = basins[a].alpha_total[k];
            }
        }
    }
    return AIM_OK;
}

#else

typedef int aim_legacy_disabled_tu_anchor;

#endif /* AIM_ENABLE_LEGACY_LITERATURE */
