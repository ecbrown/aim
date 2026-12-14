/*
 * aim_h5_wfx.c — aimh5 v1.0 Structured 14-Group Wavefunction & WFX Codec
 *
 * SPDX-License-Identifier: MIT
 */

#include "aim_h5_internal.h"

#ifdef AIM_HAVE_HDF5

static int aimh5_write_unrolled_prims(
    hid_t g_basis, const char *sector_name, int32_t n_prims,
    const int32_t *ctr0, const int32_t *lx, const int32_t *ly, const int32_t *lz,
    const double *exps, const double *coeffs_opt)
{
    hid_t gs = aimh5_h5_group_create(g_basis, sector_name);
    if (gs < 0) return 0;
    hid_t gu = aimh5_h5_group_create(gs, "unrolled_primitives");
    if (gu < 0) { H5Gclose(gs); return 0; }
    hsize_t dp[1] = {(hsize_t)n_prims};
    int ok = aimh5_h5_put_i32_scalar(gu, "n_primitives", n_prims) &&
             aimh5_h5_put_i32_arr(gu, "center_index", 1, dp, ctr0) &&
             aimh5_h5_put_i32_arr(gu, "lx", 1, dp, lx) &&
             aimh5_h5_put_i32_arr(gu, "ly", 1, dp, ly) &&
             aimh5_h5_put_i32_arr(gu, "lz", 1, dp, lz) &&
             aimh5_h5_put_f64_arr(gu, "exponents", 1, dp, exps);
    if (ok && coeffs_opt) {
        ok = aimh5_h5_put_f64_arr(gu, "coefficients", 1, dp, coeffs_opt);
    }
    H5Gclose(gu);
    H5Gclose(gs);
    return ok;
}

static int aimh5_write_multicomp_from_wfx(hid_t g_mc, const char *buf, const char *end)
{
    const char *sec_close = NULL;
    const char *sec = aimh5_find_tag_span(buf, end, "Non-BO Quantum Species", &sec_close);
    if (!sec || !sec_close) return 1;
    int32_t n_sp = 0;
    if (!aimh5_block_ints_span(sec, sec_close, "Number of Quantum Species", 1, &n_sp) ||
        n_sp <= 0 || n_sp >= AIM_MC_MAX_SPECIES) {
        return 0;
    }
    char frame[64] = "body_frame";
    char rnorm_tok[64] = "PARTICLE_COUNTING";
    (void)aimh5_copy_trimmed_tag(sec, sec_close, "Coordinate Frame", frame, sizeof(frame));
    (void)aimh5_copy_trimmed_tag(sec, sec_close, "RDM Normalization", rnorm_tok, sizeof(rnorm_tok));
    int32_t rdm_norm = (strcmp(rnorm_tok, "UNIT") == 0)
                           ? AIM_MC_NORM_UNIT
                           : AIM_MC_NORM_PARTICLE_COUNTING;

    int ok = aimh5_h5_put_str_scalar(g_mc, "coordinate_frame", frame) &&
             aimh5_h5_put_i32_scalar(g_mc, "rdm_norm", rdm_norm) &&
             aimh5_h5_put_i32_scalar(g_mc, "n_species", n_sp);

    const char *cur = sec;
    for (int32_t s = 0; ok && s < n_sp; ++s) {
        const char *sp_close = NULL;
        const char *sp = aimh5_find_tag_span(cur, sec_close, "Quantum Species", &sp_close);
        if (!sp || !sp_close) { ok = 0; break; }
        char sym[32] = {0}, stats[32] = {0};
        double mass_me = 0.0, chg = 0.0, spin = 0.0, npart = 0.0;
        int32_t np = 0;
        if (!aimh5_copy_trimmed_tag(sp, sp_close, "Species Symbol", sym, sizeof(sym)) ||
            !aimh5_block_reals_span(sp, sp_close, "Species Mass Me", 1, &mass_me) ||
            !aimh5_block_reals_span(sp, sp_close, "Species Charge", 1, &chg) ||
            !aimh5_block_reals_span(sp, sp_close, "Species Spin", 1, &spin) ||
            !aimh5_copy_trimmed_tag(sp, sp_close, "Species Statistics", stats, sizeof(stats)) ||
            !aimh5_block_reals_span(sp, sp_close, "Species Particle Count", 1, &npart) ||
            !aimh5_block_ints_span(sp, sp_close, "Species Number of Primitives", 1, &np) ||
            np <= 0) {
            ok = 0;
            break;
        }
        size_t unp = (size_t)np;
        double *ctr = (double *)calloc(3u * unp, sizeof(double));
        int32_t *ptyp = (int32_t *)calloc(unp, sizeof(int32_t));
        int32_t *plxyz = (int32_t *)calloc(3u * unp, sizeof(int32_t));
        int32_t *lx = (int32_t *)calloc(unp, sizeof(int32_t));
        int32_t *ly = (int32_t *)calloc(unp, sizeof(int32_t));
        int32_t *lz = (int32_t *)calloc(unp, sizeof(int32_t));
        double *exps = (double *)calloc(unp, sizeof(double));
        if (!ctr || !ptyp || !plxyz || !lx || !ly || !lz || !exps) {
            free(ctr); free(ptyp); free(plxyz); free(lx); free(ly); free(lz); free(exps);
            ok = 0;
            break;
        }
        int has_lxyz = aimh5_find_tag_span(sp, sp_close, "Species Primitive Exponents Lx Ly Lz", NULL) != NULL;
        ok = aimh5_block_reals_span(sp, sp_close, "Species Primitive Centers", 3u * unp, ctr) &&
             aimh5_block_ints_span(sp, sp_close, "Species Primitive Types", unp, ptyp) &&
             aimh5_block_reals_span(sp, sp_close, "Species Primitive Exponents", unp, exps) &&
             (!has_lxyz || aimh5_block_ints_span(sp, sp_close, "Species Primitive Exponents Lx Ly Lz", 3u * unp, plxyz));
        if (ok) {
            for (int32_t mu = 0; mu < np; ++mu) {
                int32_t e[3] = {0, 0, 0};
                if (has_lxyz) {
                    e[0] = plxyz[3 * mu + 0];
                    e[1] = plxyz[3 * mu + 1];
                    e[2] = plxyz[3 * mu + 2];
                } else if (aim_keith_type_to_lxyz(ptyp[mu], e) != AIM_OK) {
                    ok = 0;
                    break;
                }
                lx[mu] = e[0]; ly[mu] = e[1]; lz[mu] = e[2];
            }
        }
        if (ok) {
            char gname[32];
            (void)snprintf(gname, sizeof(gname), "species_%d", (int)s);
            hid_t gs = aimh5_h5_group_create(g_mc, gname);
            if (gs < 0) {
                ok = 0;
            } else {
                hsize_t d_ctr[2] = {(hsize_t)np, 3};
                hsize_t d_1[1] = {(hsize_t)np};
                ok = aimh5_h5_put_str_scalar(gs, "symbol", sym) &&
                     aimh5_h5_put_f64_scalar(gs, "mass_me", mass_me) &&
                     aimh5_h5_put_f64_scalar(gs, "charge", chg) &&
                     aimh5_h5_put_f64_scalar(gs, "spin", spin) &&
                     aimh5_h5_put_str_scalar(gs, "statistics", stats) &&
                     aimh5_h5_put_f64_scalar(gs, "n_particles", npart) &&
                     aimh5_h5_put_i32_scalar(gs, "n_prims", np) &&
                     aimh5_h5_put_f64_arr(gs, "coordinates_bohr", 2, d_ctr, ctr) &&
                     aimh5_h5_put_i32_arr(gs, "lx", 1, d_1, lx) &&
                     aimh5_h5_put_i32_arr(gs, "ly", 1, d_1, ly) &&
                     aimh5_h5_put_i32_arr(gs, "lz", 1, d_1, lz) &&
                     aimh5_h5_put_f64_arr(gs, "exponents", 1, d_1, exps);
                if (ok && aimh5_find_tag_span(sp, sp_close, "Species Natural Orbitals Count", NULL)) {
                    int32_t norb = 0;
                    if (!aimh5_block_ints_span(sp, sp_close, "Species Natural Orbitals Count", 1, &norb) || norb <= 0) {
                        ok = 0;
                    } else {
                        double *occ = (double *)calloc((size_t)norb, sizeof(double));
                        double *moc = (double *)calloc((size_t)norb * unp, sizeof(double));
                        if (!occ || !moc ||
                            !aimh5_block_reals_span(sp, sp_close, "Species Natural Orbital Occupations", (size_t)norb, occ) ||
                            !aimh5_block_reals_span(sp, sp_close, "Species Natural Orbital Coefficients", (size_t)norb * unp, moc)) {
                            ok = 0;
                        } else {
                            hsize_t d_no[1] = {(hsize_t)norb};
                            hsize_t d_mc[2] = {(hsize_t)norb, (hsize_t)np};
                            ok = aimh5_h5_put_i32_scalar(gs, "n_orb", norb) &&
                                 aimh5_h5_put_f64_arr(gs, "occ", 1, d_no, occ) &&
                                 aimh5_h5_put_f64_arr(gs, "orb_coeffs", 2, d_mc, moc);
                        }
                        free(occ); free(moc);
                    }
                } else if (ok && aimh5_find_tag_span(sp, sp_close, "Species Primitive 1-RDM", NULL)) {
                    double *gp = (double *)calloc(unp * unp, sizeof(double));
                    if (!gp || !aimh5_block_reals_span(sp, sp_close, "Species Primitive 1-RDM", unp * unp, gp)) {
                        ok = 0;
                    } else {
                        hsize_t d_gp[2] = {(hsize_t)np, (hsize_t)np};
                        ok = aimh5_h5_put_i32_scalar(gs, "n_orb", 0) &&
                             aimh5_h5_put_f64_arr(gs, "rdm1", 2, d_gp, gp);
                    }
                    free(gp);
                }
                const char *pea_c = NULL;
                const char *pea = ok ? aimh5_find_tag_span(sp, sp_close, "Species Electron-Nucleus Pair 2-RDM", &pea_c) : NULL;
                if (ok && pea && pea_c) {
                    int32_t edims[2] = {0, 0};
                    const char *pc = pea;
                    if (!aimh5_read_ints_cur(&pc, pea_c, 2, edims) || edims[0] <= 0 || edims[1] <= 0) {
                        ok = 0;
                    } else {
                        size_t ne2 = (size_t)edims[0] * (size_t)edims[0];
                        size_t na2 = (size_t)edims[1] * (size_t)edims[1];
                        double *gea = (double *)calloc(ne2 * na2, sizeof(double));
                        if (!gea || !aimh5_read_reals_cur(&pc, pea_c, ne2 * na2, gea)) {
                            ok = 0;
                        } else {
                            hsize_t d_ea[1] = {(hsize_t)(ne2 * na2)};
                            ok = aimh5_h5_put_i32_scalar(gs, "has_ea_2rdm", 1) &&
                                 aimh5_h5_put_i32_scalar(gs, "ea_n_e_orb", edims[0]) &&
                                 aimh5_h5_put_i32_scalar(gs, "ea_n_sp_orb", edims[1]) &&
                                 aimh5_h5_put_f64_arr(gs, "gamma_ea", 1, d_ea, gea);
                        }
                        free(gea);
                    }
                }
                H5Gclose(gs);
            }
        }
        free(ctr); free(ptyp); free(plxyz); free(lx); free(ly); free(lz); free(exps);
        cur = sp_close;
    }
    return ok;
}

static int aimh5_write_four_component(
    hid_t fid, hid_t g_geom, hid_t g_sys, hid_t g_basis, hid_t g_orb, hid_t g_rdm,
    hid_t g_fields, hid_t g_meta, hid_t g_resp, const char *buf, size_t len)
{
    const char *end = buf + len;
    int32_t n_atoms = 0, n_prim_l = 0, n_prim_s = 0;
    double n_elec_d = 0.0;
    if (!aimh5_block_ints_span(buf, end, "Number of Nuclei", 1, &n_atoms) ||
        !aimh5_block_ints_span(buf, end, "Number of Primitives", 1, &n_prim_l) ||
        !aimh5_block_reals_span(buf, end, "Number of Electrons", 1, &n_elec_d) ||
        !aimh5_block_ints_span(buf, end, "Small Component Primitive Count", 1, &n_prim_s) ||
        n_atoms < 1 || n_prim_l < 1 || n_prim_s < 0) {
        return 0;
    }

    int32_t n_spinors = 0, n_kp = 0;
    if (!aimh5_block_ints_span(buf, end, "Kramers Spinor Count", 1, &n_spinors)) {
        if (!aimh5_block_ints_span(buf, end, "Kramers Pair Spinor Count", 1, &n_kp)) return 0;
        n_spinors = 2 * n_kp;
    } else if (!aimh5_block_ints_span(buf, end, "Kramers Pair Spinor Count", 1, &n_kp)) {
        n_kp = n_spinors / 2;
    }
    if (n_spinors < 1) return 0;

    double *Z = (double *)calloc((size_t)n_atoms, sizeof(double));
    double *at_num = (double *)calloc((size_t)n_atoms, sizeof(double));
    double *xyz = (double *)calloc(3u * (size_t)n_atoms, sizeof(double));
    int32_t *lc0 = (int32_t *)calloc((size_t)n_prim_l, sizeof(int32_t));
    int32_t *lt = (int32_t *)calloc((size_t)n_prim_l, sizeof(int32_t));
    int32_t *llx = (int32_t *)calloc((size_t)n_prim_l, sizeof(int32_t));
    int32_t *lly = (int32_t *)calloc((size_t)n_prim_l, sizeof(int32_t));
    int32_t *llz = (int32_t *)calloc((size_t)n_prim_l, sizeof(int32_t));
    double *le = (double *)calloc((size_t)n_prim_l, sizeof(double));
    int ok = Z && at_num && xyz && lc0 && lt && llx && lly && llz && le;

    if (ok) {
        ok = aimh5_block_reals_span(buf, end, "Nuclear Charges", (size_t)n_atoms, Z) &&
             aimh5_block_reals_span(buf, end, "Nuclear Cartesian Coordinates", 3u * (size_t)n_atoms, xyz) &&
             aimh5_block_ints_span(buf, end, "Primitive Centers", (size_t)n_prim_l, lc0) &&
             aimh5_block_ints_span(buf, end, "Primitive Types", (size_t)n_prim_l, lt) &&
             aimh5_block_reals_span(buf, end, "Primitive Exponents", (size_t)n_prim_l, le);
    }
    if (ok) {
        if (!aimh5_block_reals_span(buf, end, "Atomic Numbers", (size_t)n_atoms, at_num)) {
            for (int32_t a = 0; a < n_atoms; ++a) at_num[a] = floor(Z[a] + 0.5);
        }
        int has_ll = aimh5_find_tag_span(buf, end, "Primitive Exponents Lx Ly Lz", NULL) != NULL;
        int32_t *tmp_lxyz = has_ll ? (int32_t *)calloc(3u * (size_t)n_prim_l, sizeof(int32_t)) : NULL;
        if (has_ll && (!tmp_lxyz || !aimh5_block_ints_span(buf, end, "Primitive Exponents Lx Ly Lz", 3u * (size_t)n_prim_l, tmp_lxyz))) {
            ok = 0;
        }
        for (int32_t i = 0; ok && i < n_prim_l; ++i) {
            lc0[i] -= 1;
            int32_t e[3] = {0, 0, 0};
            if (has_ll) {
                e[0] = tmp_lxyz[3 * i + 0]; e[1] = tmp_lxyz[3 * i + 1]; e[2] = tmp_lxyz[3 * i + 2];
            } else if (aim_keith_type_to_lxyz(lt[i], e) != AIM_OK) {
                ok = 0;
                break;
            }
            llx[i] = e[0]; lly[i] = e[1]; llz[i] = e[2];
        }
        free(tmp_lxyz);
    }
    if (ok) {
        hsize_t da[1] = {(hsize_t)n_atoms};
        hsize_t dc[2] = {(hsize_t)n_atoms, 3};
        ok = aimh5_h5_put_i32_scalar(g_geom, "n_atoms", n_atoms) &&
             aimh5_h5_put_f64_arr(g_geom, "atomic_numbers", 1, da, at_num) &&
             aimh5_h5_put_f64_arr(g_geom, "nuclear_charges", 1, da, Z) &&
             aimh5_h5_put_f64_arr(g_geom, "coordinates_bohr", 2, dc, xyz) &&
             aimh5_write_unrolled_prims(g_basis, "electronic_large", n_prim_l, lc0, llx, lly, llz, le, NULL);
        double *gnu = (double *)calloc((size_t)n_atoms, sizeof(double));
        if (ok && gnu && aimh5_block_reals_span(buf, end, "Nuclear Gaussian Exponents", (size_t)n_atoms, gnu)) {
            ok = aimh5_h5_put_f64_arr(g_geom, "nuclear_gaussian_exponents", 1, da, gnu);
        }
        free(gnu);
        char nuc_mod[64] = {0};
        if (ok && aimh5_copy_trimmed_tag(buf, end, "Nuclear Charge Distribution", nuc_mod, sizeof(nuc_mod))) {
            ok = aimh5_h5_put_str_scalar(g_geom, "nuclear_charge_model", nuc_mod);
        }
    }
    free(Z); free(at_num); free(xyz); free(lc0); free(lt); free(llx); free(lly); free(llz); free(le);

    if (ok && n_prim_s > 0) {
        int32_t *sc0 = (int32_t *)calloc((size_t)n_prim_s, sizeof(int32_t));
        int32_t *st = (int32_t *)calloc((size_t)n_prim_s, sizeof(int32_t));
        int32_t *slx = (int32_t *)calloc((size_t)n_prim_s, sizeof(int32_t));
        int32_t *sly = (int32_t *)calloc((size_t)n_prim_s, sizeof(int32_t));
        int32_t *slz = (int32_t *)calloc((size_t)n_prim_s, sizeof(int32_t));
        double *se = (double *)calloc((size_t)n_prim_s, sizeof(double));
        ok = sc0 && st && slx && sly && slz && se &&
             aimh5_block_ints_span(buf, end, "Small Component Primitive Centers", (size_t)n_prim_s, sc0) &&
             aimh5_block_ints_span(buf, end, "Small Component Primitive Types", (size_t)n_prim_s, st) &&
             aimh5_block_reals_span(buf, end, "Small Component Primitive Exponents", (size_t)n_prim_s, se);
        if (ok) {
            int has_sl = aimh5_find_tag_span(buf, end, "Small Component Primitive Exponents Lx Ly Lz", NULL) != NULL;
            int32_t *tmp_sl = has_sl ? (int32_t *)calloc(3u * (size_t)n_prim_s, sizeof(int32_t)) : NULL;
            if (has_sl && (!tmp_sl || !aimh5_block_ints_span(buf, end, "Small Component Primitive Exponents Lx Ly Lz",
                                                             3u * (size_t)n_prim_s, tmp_sl))) {
                ok = 0;
            }
            for (int32_t i = 0; ok && i < n_prim_s; ++i) {
                sc0[i] -= 1;
                int32_t e[3] = {0, 0, 0};
                if (has_sl) {
                    e[0] = tmp_sl[3 * i + 0]; e[1] = tmp_sl[3 * i + 1]; e[2] = tmp_sl[3 * i + 2];
                } else if (aim_keith_type_to_lxyz(st[i], e) != AIM_OK) {
                    ok = 0;
                    break;
                }
                slx[i] = e[0]; sly[i] = e[1]; slz[i] = e[2];
            }
            free(tmp_sl);
            if (ok) ok = aimh5_write_unrolled_prims(g_basis, "electronic_small", n_prim_s, sc0, slx, sly, slz, se, NULL);
        }
        free(sc0); free(st); free(slx); free(sly); free(slz); free(se);
    }

    if (ok) {
        char title[256] = "AIM 4c Wavefunction", kw[128] = "GTO", model[128] = "Dirac-Coulomb";
        char ham[64] = {0}, ksm[32] = {0}, pga_ver[128] = {0}, aim_ver[128] = {0};
        double net_chg = 0.0, etot = 0.0, vir = 2.0, c_au = AIM_C_AU;
        int32_t na = 0, nb = 0, mult = 1, npert = 0;
        (void)aimh5_copy_trimmed_tag(buf, end, "Title", title, sizeof(title));
        (void)aimh5_copy_trimmed_tag(buf, end, "Keywords", kw, sizeof(kw));
        (void)aimh5_copy_trimmed_tag(buf, end, "Model", model, sizeof(model));
        (void)aimh5_copy_trimmed_tag(buf, end, "Relativistic Hamiltonian", ham, sizeof(ham));
        (void)aimh5_copy_trimmed_tag(buf, end, "Kramers Symmetry Mode", ksm, sizeof(ksm));
        (void)aimh5_copy_trimmed_tag(buf, end, "PGA Extended WFX Version", pga_ver, sizeof(pga_ver));
        (void)aimh5_copy_trimmed_tag(buf, end, "AIM Extended WFX Version", aim_ver, sizeof(aim_ver));
        (void)aimh5_block_reals_span(buf, end, "Net Charge", 1, &net_chg);
        (void)aimh5_block_reals_span(buf, end, "Energy = T + Vne + Vee + Vnn", 1, &etot);
        (void)aimh5_block_reals_span(buf, end, "Virial Ratio (-V/T)", 1, &vir);
        (void)aimh5_block_reals_span(buf, end, "Speed of Light au", 1, &c_au);

        (void)aimh5_h5_put_str_attr(fid, "title", title);
        ok = aimh5_h5_put_str_scalar(g_sys, "title", title) &&
             aimh5_h5_put_str_scalar(g_sys, "keywords", kw) &&
             aimh5_h5_put_str_scalar(g_sys, "model", model) &&
             aimh5_h5_put_f64_scalar(g_sys, "net_charge", net_chg) &&
             aimh5_h5_put_f64_scalar(g_sys, "n_electrons", n_elec_d) &&
             aimh5_h5_put_f64_scalar(g_sys, "energy_hartree", etot) &&
             aimh5_h5_put_f64_scalar(g_sys, "virial_ratio", vir) &&
             aimh5_h5_put_i32_scalar(g_sys, "is_four_component", 1) &&
             aimh5_h5_put_i32_scalar(g_sys, "is_spinor", 1) &&
             aimh5_h5_put_i32_scalar(g_sys, "is_spin_free", 0) &&
             aimh5_h5_put_f64_scalar(g_sys, "c_au", c_au);
        if (ok && aimh5_block_ints_span(buf, end, "Number of Alpha Electrons", 1, &na)) {
            ok = aimh5_h5_put_i32_scalar(g_sys, "n_alpha_electrons", na);
        }
        if (ok && aimh5_block_ints_span(buf, end, "Number of Beta Electrons", 1, &nb)) {
            ok = aimh5_h5_put_i32_scalar(g_sys, "n_beta_electrons", nb);
        }
        if (ok && aimh5_block_ints_span(buf, end, "Electronic Spin Multiplicity", 1, &mult)) {
            ok = aimh5_h5_put_i32_scalar(g_sys, "multiplicity", mult);
        }
        if (ok && aimh5_block_ints_span(buf, end, "Number of Perturbations", 1, &npert)) {
            ok = aimh5_h5_put_i32_scalar(g_sys, "n_perturbations", npert);
        }
        if (ok && ham[0]) ok = aimh5_h5_put_str_scalar(g_sys, "relativistic_hamiltonian", ham);
        if (ok && ksm[0]) ok = aimh5_h5_put_str_scalar(g_sys, "kramers_symmetry_mode", ksm);
        if (ok && pga_ver[0]) ok = aimh5_h5_put_str_scalar(g_sys, "pga_extended_wfx_version", pga_ver);
        if (ok && aim_ver[0]) ok = aimh5_h5_put_str_scalar(g_sys, "aim_extended_wfx_version", aim_ver);
        if (ok && strstr(buf, "<AIM Pair Density Unavailable>")) {
            ok = aimh5_h5_put_i32_scalar(g_sys, "pair_density_unavailable", 1);
        }
        if (ok) (void)aimh5_h5_put_str_scalar(g_meta, "wfx_source_tag", pga_ver[0] ? pga_ver : aim_ver);
    }

    /* Optional scalar projection MOs in 4c WFX */
    if (ok) {
        int32_t nmo = 0;
        if (aimh5_block_ints_span(buf, end, "Number of Occupied Molecular Orbitals", 1, &nmo) && nmo > 0) {
            const char *mc_c = NULL;
            const char *mc_b = aimh5_find_tag_span(buf, end, "Molecular Orbital Primitive Coefficients", &mc_c);
            double *occ = (double *)calloc((size_t)nmo, sizeof(double));
            double *ene = (double *)calloc((size_t)nmo, sizeof(double));
            double *coef = (double *)calloc((size_t)nmo * (size_t)n_prim_l, sizeof(double));
            if (occ && coef && mc_b && mc_c &&
                aimh5_block_reals_span(buf, end, "Molecular Orbital Occupation Numbers", (size_t)nmo, occ)) {
                const char *cur = mc_b;
                int mok = 1;
                for (int32_t im = 0; mok && im < nmo; ++im) {
                    int32_t mn = 0;
                    const char *mn_c = NULL;
                    const char *mn_b = aimh5_find_tag_span(cur, mc_c, "MO Number", &mn_c);
                    if (!mn_b || !mn_c) { mok = 0; break; }
                    const char *mcur = mn_b;
                    if (!aimh5_read_ints_cur(&mcur, mn_c, 1, &mn)) { mok = 0; break; }
                    cur = mn_c + 12; /* past </MO Number> */
                    if (!aimh5_read_reals_cur(&cur, mc_c, (size_t)n_prim_l, coef + (size_t)im * (size_t)n_prim_l)) {
                        mok = 0;
                        break;
                    }
                }
                if (mok) {
                    hsize_t d_no[1] = {(hsize_t)nmo};
                    hsize_t d_mc[2] = {(hsize_t)nmo, (hsize_t)n_prim_l};
                    ok = aimh5_h5_put_i32_scalar(g_orb, "mo_count", nmo) &&
                         aimh5_h5_put_f64_arr(g_orb, "occupations", 1, d_no, occ) &&
                         aimh5_h5_put_f64_arr(g_orb, "prim_coeffs_re", 2, d_mc, coef);
                    if (ok && ene &&
                        aimh5_block_reals_span(buf, end, "Molecular Orbital Energies", (size_t)nmo, ene)) {
                        ok = aimh5_h5_put_f64_arr(g_orb, "energies_hartree", 1, d_no, ene);
                    }
                } else {
                    ok = 0;
                }
            }
            free(occ); free(ene); free(coef);
        }
    }

    /* 4c Quaternion Kramers Spinor Basis -> /orbitals/spinor_basis */
    if (ok) {
        const char *spb_c = NULL;
        const char *spb = aimh5_find_tag_span(buf, end, "Quaternion Kramers Spinor Basis", &spb_c);
        if (!spb || !spb_c) {
            ok = 0;
        } else {
            ok = aimh5_h5_put_i32_scalar(g_orb, "n_spinors", n_spinors) &&
                 aimh5_h5_put_i32_scalar(g_orb, "n_kramers_pairs", n_kp);
            hid_t gspb = ok ? aimh5_h5_group_create(g_orb, "spinor_basis") : -1;
            if (gspb < 0) {
                ok = 0;
            } else {
                int32_t *pair_idx = (int32_t *)calloc((size_t)n_spinors, sizeof(int32_t));
                int32_t *kpartner = (int32_t *)calloc((size_t)n_spinors, sizeof(int32_t));
                int32_t *sclass   = (int32_t *)calloc((size_t)n_spinors, sizeof(int32_t));
                double  *s_ene    = (double *)calloc((size_t)n_spinors, sizeof(double));
                double  *s_occ    = (double *)calloc((size_t)n_spinors, sizeof(double));
                double  *l_ab     = (double *)calloc((size_t)n_spinors * (size_t)n_prim_l * 4u, sizeof(double));
                double  *s_ab     = (n_prim_s > 0)
                    ? (double *)calloc((size_t)n_spinors * (size_t)n_prim_s * 4u, sizeof(double))
                    : NULL;
                ok = pair_idx && kpartner && sclass && s_ene && s_occ && l_ab && (n_prim_s == 0 || s_ab);
                const char *cur = spb;
                for (int32_t s = 0; ok && s < n_spinors; ++s) {
                    const char *sn_c = NULL;
                    const char *sn_b = aimh5_find_tag_span(cur, spb_c, "Spinor Number", &sn_c);
                    if (!sn_b || !sn_c) { ok = 0; break; }
                    const char *after_sn = sn_c + strlen("</Spinor Number>");
                    const char *next_sn = strstr(after_sn, "<Spinor Number>");
                    const char *blk_end = (next_sn && next_sn < spb_c) ? next_sn : spb_c;
                    const char *lc_c = NULL;
                    const char *lc_b = aimh5_find_tag_span(after_sn, blk_end, "Large Spinor AlphaRe AlphaIm BetaRe BetaIm", &lc_c);
                    if (!lc_b || !lc_c) { ok = 0; break; }
                    const char *hdr_end = strstr(after_sn, "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>");
                    const char *hcur = after_sn;
                    int32_t pi1 = s / 2 + 1, kp1 = (s % 2 == 0) ? 1 : -1, sc = 0;
                    double ee = 0.0, oo = 0.0;
                    if (hdr_end && hdr_end > after_sn) {
                        int32_t tmp_i[2] = {0, 0};
                        double tmp_r[2] = {0.0, 0.0};
                        if (aimh5_read_ints_cur(&hcur, hdr_end, 2, tmp_i) &&
                            aimh5_read_reals_allow_unavail_cur(&hcur, hdr_end, 2, tmp_r)) {
                            pi1 = tmp_i[0];
                            kp1 = tmp_i[1];
                            ee = tmp_r[0];
                            oo = tmp_r[1];
                            (void)aimh5_read_ints_cur(&hcur, hdr_end, 1, &sc);
                        }
                    }
                    pair_idx[s] = (pi1 > 0) ? (pi1 - 1) : (s / 2);
                    kpartner[s] = kp1;
                    s_ene[s] = ee;
                    s_occ[s] = oo;
                    sclass[s] = sc;
                    const char *lcur = lc_b;
                    if (!aimh5_read_reals_cur(&lcur, lc_c, 4u * (size_t)n_prim_l,
                                              l_ab + (size_t)s * (size_t)n_prim_l * 4u)) {
                        ok = 0;
                        break;
                    }
                    if (n_prim_s > 0) {
                        const char *sc_c = NULL;
                        const char *sc_b = aimh5_find_tag_span(after_sn, blk_end, "Small Spinor AlphaRe AlphaIm BetaRe BetaIm", &sc_c);
                        const char *scur = sc_b;
                        if (!sc_b || !sc_c ||
                            !aimh5_read_reals_cur(&scur, sc_c, 4u * (size_t)n_prim_s,
                                                  s_ab + (size_t)s * (size_t)n_prim_s * 4u)) {
                            ok = 0;
                            break;
                        }
                    }
                    cur = blk_end;
                }
                if (ok) {
                    hsize_t ds1[1] = {(hsize_t)n_spinors};
                    hsize_t d_la[3] = {(hsize_t)n_spinors, (hsize_t)n_prim_l, 4};
                    ok = aimh5_h5_put_i32_arr(gspb, "pair_index", 1, ds1, pair_idx) &&
                         aimh5_h5_put_i32_arr(gspb, "kramers_partner", 1, ds1, kpartner) &&
                         aimh5_h5_put_f64_arr(gspb, "energies_hartree", 1, ds1, s_ene) &&
                         aimh5_h5_put_f64_arr(gspb, "occupations", 1, ds1, s_occ) &&
                         aimh5_h5_put_i32_arr(gspb, "shell_class", 1, ds1, sclass) &&
                         aimh5_h5_put_f64_arr(gspb, "large_alpha_beta_re_im", 3, d_la, l_ab);
                    if (ok && n_prim_s > 0 && s_ab) {
                        hsize_t d_sa[3] = {(hsize_t)n_spinors, (hsize_t)n_prim_s, 4};
                        ok = aimh5_h5_put_f64_arr(gspb, "small_alpha_beta_re_im", 3, d_sa, s_ab);
                    }
                }
                free(pair_idx); free(kpartner); free(sclass); free(s_ene); free(s_occ); free(l_ab); free(s_ab);
                H5Gclose(gspb);
            }
        }
    }

    /* 4c Kramers State Specific Spinor 1-RDMs -> /rdm/kramers_1rdm */
    if (ok) {
        const char *sec_c = NULL;
        const char *sec_b = aimh5_find_tag_span(buf, end, "Kramers State Specific Spinor 1-RDMs", &sec_c);
        if (sec_b && sec_c) {
            int32_t nblk = 0;
            const char *cur = sec_b;
            while (cur < sec_c) {
                const char *bc = NULL;
                const char *bb = aimh5_find_tag_span(cur, sec_c, "KRDM Block", &bc);
                if (!bb || !bc) break;
                ++nblk;
                cur = bc + strlen("</KRDM Block>");
            }
            if (nblk > 0) {
                hid_t gk1 = aimh5_h5_group_create(g_rdm, "kramers_1rdm");
                if (gk1 < 0) {
                    ok = 0;
                } else {
                    size_t nmat = (size_t)n_spinors * (size_t)n_spinors;
                    int32_t *st_idx = (int32_t *)calloc((size_t)nblk, sizeof(int32_t));
                    int32_t *dim_a = (int32_t *)calloc((size_t)nblk, sizeof(int32_t));
                    char *kbuf = (char *)calloc((size_t)nblk * 64u, 1u);
                    double *dre = (double *)calloc((size_t)nblk * nmat, sizeof(double));
                    double *dim = (double *)calloc((size_t)nblk * nmat, sizeof(double));
                    ok = st_idx && dim_a && kbuf && dre && dim;
                    cur = sec_b;
                    for (int32_t b = 0; ok && b < nblk; ++b) {
                        const char *bc = NULL;
                        const char *bb = aimh5_find_tag_span(cur, sec_c, "KRDM Block", &bc);
                        if (!bb || !bc) { ok = 0; break; }
                        const char *hcur = bb;
                        char st_tok[32], kd_tok[64], dm_tok[32];
                        if (!aimh5_read_token_cur(&hcur, bc, st_tok, sizeof(st_tok)) ||
                            !aimh5_read_token_cur(&hcur, bc, kd_tok, sizeof(kd_tok)) ||
                            !aimh5_read_token_cur(&hcur, bc, dm_tok, sizeof(dm_tok))) {
                            ok = 0;
                            break;
                        }
                        int32_t sv = (int32_t)strtol(st_tok, NULL, 10);
                        int32_t dv = (int32_t)strtol(dm_tok, NULL, 10);
                        if (sv < 1 || dv != n_spinors) { ok = 0; break; }
                        st_idx[b] = sv - 1;
                        dim_a[b] = dv;
                        (void)snprintf(kbuf + (size_t)b * 64u, 64u, "%s", kd_tok);
                        if (!aimh5_block_reals_span(hcur, bc, "Real Part", nmat, dre + (size_t)b * nmat) ||
                            !aimh5_block_reals_span(hcur, bc, "Imag Part", nmat, dim + (size_t)b * nmat)) {
                            ok = 0;
                            break;
                        }
                        cur = bc + strlen("</KRDM Block>");
                    }
                    if (ok) {
                        hsize_t db1[1] = {(hsize_t)nblk};
                        hsize_t dm3[3] = {(hsize_t)nblk, (hsize_t)n_spinors, (hsize_t)n_spinors};
                        ok = aimh5_h5_put_i32_scalar(gk1, "block_count", nblk) &&
                             aimh5_h5_put_i32_arr(gk1, "state_index", 1, db1, st_idx) &&
                             aimh5_h5_put_str_arr(gk1, "kind", (size_t)nblk, 64u, kbuf) &&
                             aimh5_h5_put_i32_arr(gk1, "dimension", 1, db1, dim_a) &&
                             aimh5_h5_put_f64_arr(gk1, "re", 3, dm3, dre) &&
                             aimh5_h5_put_f64_arr(gk1, "im", 3, dm3, dim);
                    }
                    free(st_idx); free(dim_a); free(kbuf); free(dre); free(dim);
                    H5Gclose(gk1);
                }
            }
        }
    }

    /* 4c Kramers State Specific Active 2-RDMs -> /rdm/kramers_active_2rdm */
    if (ok) {
        const char *sec_c = NULL;
        const char *sec_b = aimh5_find_tag_span(buf, end, "Kramers State Specific Active 2-RDMs", &sec_c);
        if (sec_b && sec_c) {
            int32_t hdr[3] = {0, 0, 0};
            const char *cur = sec_b;
            if (!aimh5_read_ints_cur(&cur, sec_c, 3, hdr) || hdr[1] < 0 || hdr[2] != n_spinors) {
                ok = 0;
            } else if (hdr[1] > 0) {
                int32_t n_roots = hdr[0], n_act = hdr[1], n_sp_h = hdr[2];
                int32_t *amap = (int32_t *)calloc((size_t)n_act, sizeof(int32_t));
                if (!amap || !aimh5_block_ints_span(cur, sec_c, "Active Spinor Map", (size_t)n_act, amap)) {
                    ok = 0;
                } else {
                    for (int32_t u = 0; u < n_act; ++u) amap[u] -= 1;
                    int32_t nblk = 0;
                    const char *bcur = cur;
                    while (bcur < sec_c) {
                        const char *bc = NULL;
                        const char *bb = aimh5_find_tag_span(bcur, sec_c, "K2RDM Block", &bc);
                        if (!bb || !bc) break;
                        ++nblk;
                        bcur = bc + strlen("</K2RDM Block>");
                    }
                    hid_t gk2 = aimh5_h5_group_create(g_rdm, "kramers_active_2rdm");
                    if (gk2 < 0) {
                        ok = 0;
                    } else {
                        size_t n4 = (size_t)n_act * (size_t)n_act * (size_t)n_act * (size_t)n_act;
                        hsize_t dam[1] = {(hsize_t)n_act};
                        ok = aimh5_h5_put_i32_scalar(gk2, "n_roots", n_roots) &&
                             aimh5_h5_put_i32_scalar(gk2, "n_active", n_act) &&
                             aimh5_h5_put_i32_scalar(gk2, "n_spinors", n_sp_h) &&
                             aimh5_h5_put_i32_arr(gk2, "active_spinor_map", 1, dam, amap) &&
                             aimh5_h5_put_i32_scalar(gk2, "block_count", nblk);
                        if (ok && nblk > 0) {
                            int32_t *st_idx = (int32_t *)calloc((size_t)nblk, sizeof(int32_t));
                            char *kbuf = (char *)calloc((size_t)nblk * 64u, 1u);
                            double *kre = (double *)calloc((size_t)nblk * n4, sizeof(double));
                            double *kim = (double *)calloc((size_t)nblk * n4, sizeof(double));
                            ok = st_idx && kbuf && kre && kim;
                            bcur = cur;
                            for (int32_t b = 0; ok && b < nblk; ++b) {
                                const char *bc = NULL;
                                const char *bb = aimh5_find_tag_span(bcur, sec_c, "K2RDM Block", &bc);
                                if (!bb || !bc) { ok = 0; break; }
                                const char *hcur = bb;
                                char st_tok[32], kd_tok[64], dm_tok[32];
                                if (!aimh5_read_token_cur(&hcur, bc, st_tok, sizeof(st_tok)) ||
                                    !aimh5_read_token_cur(&hcur, bc, kd_tok, sizeof(kd_tok)) ||
                                    !aimh5_read_token_cur(&hcur, bc, dm_tok, sizeof(dm_tok))) {
                                    ok = 0;
                                    break;
                                }
                                int32_t sv = (int32_t)strtol(st_tok, NULL, 10);
                                int32_t dv = (int32_t)strtol(dm_tok, NULL, 10);
                                if (sv < 1 || dv != n_act) { ok = 0; break; }
                                st_idx[b] = sv - 1;
                                (void)snprintf(kbuf + (size_t)b * 64u, 64u, "%s", kd_tok);
                                if (!aimh5_block_reals_span(hcur, bc, "Real Part", n4, kre + (size_t)b * n4) ||
                                    !aimh5_block_reals_span(hcur, bc, "Imag Part", n4, kim + (size_t)b * n4)) {
                                    ok = 0;
                                    break;
                                }
                                bcur = bc + strlen("</K2RDM Block>");
                            }
                            if (ok) {
                                hsize_t db1[1] = {(hsize_t)nblk};
                                hsize_t d2r[2] = {(hsize_t)nblk, (hsize_t)n4};
                                ok = aimh5_h5_put_i32_arr(gk2, "state_index", 1, db1, st_idx) &&
                                     aimh5_h5_put_str_arr(gk2, "kind", (size_t)nblk, 64u, kbuf) &&
                                     aimh5_h5_put_f64_arr(gk2, "re", 2, d2r, kre) &&
                                     aimh5_h5_put_f64_arr(gk2, "im", 2, d2r, kim);
                            }
                            free(st_idx); free(kbuf); free(kre); free(kim);
                        }
                        H5Gclose(gk2);
                    }
                }
                free(amap);
            }
        }
    }

    /* Optional COSCI / KR-SA-GASSCF / State Ensemble provenance tags preserved natively */
    if (ok) {
        static const struct { const char *tag; const char *ds; } prov_tags[] = {
            { "COSCI TRDM Density Provenance", "cosci_trdm_provenance_wfx" },
            { "State Ensemble Metadata", "state_ensemble_wfx" },
            { "KR-SA-GASSCF Convergence", "kr_sa_gasscf_convergence_wfx" },
            { "GAS Subspace Specification", "gas_subspace_wfx" },
            { "Kramers Transition Spinor 1-RDMs", "kramers_transition_1rdm_wfx" }
        };
        for (size_t it = 0; ok && it < sizeof(prov_tags) / sizeof(prov_tags[0]); ++it) {
            const char *tc = NULL;
            const char *tb = aimh5_find_tag_span(buf, end, prov_tags[it].tag, &tc);
            if (tb && tc && tc >= tb) {
                hsize_t du[1] = {(hsize_t)(tc - tb)};
                if (du[0] > 0) {
                    ok = aimh5_h5_put_u8_arr(g_rdm, prov_tags[it].ds, 1, du, (const uint8_t *)tb);
                }
            }
        }
    }

    /* Optional EM fields inside 4c WFX -> /fields */
    if (ok) {
        double ef[3] = {0.0, 0.0, 0.0}, bf[3] = {0.0, 0.0, 0.0};
        const char *emc = NULL;
        const char *emb = aimh5_find_tag_span(buf, end, "External Electromagnetic Fields", &emc);
        if (emb && emc) {
            double eb[6] = {0};
            const char *cur = emb;
            if (aimh5_read_reals_cur(&cur, emc, 6, eb)) {
                memcpy(ef, eb, 3u * sizeof(double));
                memcpy(bf, eb + 3, 3u * sizeof(double));
            }
        }
        (void)aimh5_block_reals_span(buf, end, "External Electric Field", 3, ef);
        (void)aimh5_block_reals_span(buf, end, "External Magnetic Field", 3, bf);
        hsize_t d3[1] = {3};
        ok = aimh5_h5_put_i32_scalar(g_fields, "has_ext_field_frame", 0) &&
             aimh5_h5_put_f64_arr(g_fields, "ext_efield_au", 1, d3, ef) &&
             aimh5_h5_put_f64_arr(g_fields, "ext_bfield_au", 1, d3, bf);
        double go[3] = {0}, vp[3] = {0};
        if (ok && aimh5_block_reals_span(buf, end, "Field Gauge Origin", 3, go)) {
            ok = aimh5_h5_put_f64_arr(g_fields, "gauge_origin_bohr", 1, d3, go);
        }
        if (ok && aimh5_block_reals_span(buf, end, "External Vector Potential", 3, vp)) {
            ok = aimh5_h5_put_f64_arr(g_fields, "vector_potential_au", 1, d3, vp);
        }
        int32_t giao = 0;
        if (ok && aimh5_block_ints_span(buf, end, "London GIAO Flag", 1, &giao)) {
            ok = aimh5_h5_put_i32_scalar(g_fields, "london_giao", giao);
        }
    }
    (void)g_resp;
    return ok;
}

static int aimh5_write_scalar_or_wide(
    hid_t fid, hid_t g_geom, hid_t g_sys, hid_t g_basis, hid_t g_orb, hid_t g_rdm,
    hid_t g_fields, hid_t g_mc, hid_t g_meta, const char *buf, size_t len)
{
    const char *end = buf + len;
    int has_nuclei = (strstr(buf, "<Number of Nuclei>") != NULL);
    int has_mc = (strstr(buf, "<Non-BO Quantum Species>") != NULL);

    /* Validate & decode through libaim when electronic density exists */
    aim_wfn *wfn = NULL;
    int32_t fmt = AIM_FMT_UNKNOWN;
    if (has_nuclei || !has_mc) {
        int32_t wfn_st = AIM_OK;
        wfn = aim_wfx_load_wfn_buffer_internal(buf, len, &wfn_st);
        if (!wfn) return 0;
        if (!has_nuclei) {
            fmt = (strncmp(buf, "WIDE WFN", 8) == 0 || strstr(buf, "WIDE_WFN") != NULL)
                      ? AIM_FMT_WIDE_WFN
                      : AIM_FMT_WFN_CLASSIC;
        } else if (strstr(buf, "<AIM Extended WFX Version>")) {
            fmt = AIM_FMT_WFX_3_0;
        } else if (strstr(buf, "<PGA Extended WFX Version>")) {
            fmt = AIM_FMT_PGA_WFX_2_0;
        } else {
            fmt = AIM_FMT_WFX_1_0;
        }
    }

    int ok = 1;
    if (has_mc) {
        ok = aimh5_write_multicomp_from_wfx(g_mc, buf, end);
    }
    if (!ok || !wfn) {
        if (wfn) aim_wfn_destroy(wfn);
        return ok;
    }

    const char *src_fmt_str = (fmt == AIM_FMT_WFN_CLASSIC) ? "WFN-Classic"
                            : (fmt == AIM_FMT_WIDE_WFN)    ? "Wide-WFN"
                            : (fmt == AIM_FMT_WFX_1_0)     ? "WFX-1.0"
                            : (fmt == AIM_FMT_PGA_WFX_2_0) ? "PGA-WFX-2.0"
                                                             : "AIM-WFX-3.0";
    (void)aimh5_h5_put_str_attr(fid, "source_format", src_fmt_str);

    /* Determine raw primitive set & unfurled (lx, ly, lz) */
    int32_t n_atoms = wfn->n_atoms;
    int32_t n_prims = 0;
    int32_t n_mo_occ = wfn->n_no;
    int32_t *ctr0 = NULL, *lx = NULL, *ly = NULL, *lz = NULL;
    double *exps = NULL, *occ = NULL, *coef_re = NULL, *coef_im = NULL;
    char *spin_strs = NULL;

    if (has_nuclei) {
        int32_t p_npr = 0, p_nmo_o = 0;
        if (!aimh5_block_ints_span(buf, end, "Number of Primitives", 1, &p_npr) ||
            !aimh5_block_ints_span(buf, end, "Number of Occupied Molecular Orbitals", 1, &p_nmo_o) ||
            p_npr <= 0 || p_nmo_o <= 0) {
            ok = 0;
        } else {
            n_prims = p_npr;
            n_mo_occ = p_nmo_o;
            ctr0 = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
            int32_t *ptyp = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
            lx = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
            ly = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
            lz = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
            exps = (double *)calloc((size_t)n_prims, sizeof(double));
            occ = (double *)calloc((size_t)n_mo_occ, sizeof(double));
            coef_re = (double *)calloc((size_t)n_mo_occ * (size_t)n_prims, sizeof(double));
            ok = ctr0 && ptyp && lx && ly && lz && exps && occ && coef_re &&
                 aimh5_block_ints_span(buf, end, "Primitive Centers", (size_t)n_prims, ctr0) &&
                 aimh5_block_ints_span(buf, end, "Primitive Types", (size_t)n_prims, ptyp) &&
                 aimh5_block_reals_span(buf, end, "Primitive Exponents", (size_t)n_prims, exps) &&
                 aimh5_block_reals_span(buf, end, "Molecular Orbital Occupation Numbers", (size_t)n_mo_occ, occ);
            if (ok) {
                int has_lxyz = aimh5_find_tag_span(buf, end, "Primitive Exponents Lx Ly Lz", NULL) != NULL;
                int32_t *lxyz_file = has_lxyz ? (int32_t *)calloc(3u * (size_t)n_prims, sizeof(int32_t)) : NULL;
                if (has_lxyz && (!lxyz_file || !aimh5_block_ints_span(buf, end, "Primitive Exponents Lx Ly Lz",
                                                                      3u * (size_t)n_prims, lxyz_file))) {
                    ok = 0;
                }
                for (int32_t ip = 0; ok && ip < n_prims; ++ip) {
                    ctr0[ip] -= 1;
                    if (has_lxyz) {
                        lx[ip] = lxyz_file[3 * ip + 0];
                        ly[ip] = lxyz_file[3 * ip + 1];
                        lz[ip] = lxyz_file[3 * ip + 2];
                    } else if (wfn->nao == n_prims) {
                        /* Honor any d..i shell ordering repair performed during wfn load */
                        lx[ip] = wfn->terms[ip].exp_xyz[0];
                        ly[ip] = wfn->terms[ip].exp_xyz[1];
                        lz[ip] = wfn->terms[ip].exp_xyz[2];
                    } else {
                        int32_t e[3] = {0, 0, 0};
                        if (aim_keith_type_to_lxyz(ptyp[ip], e) != AIM_OK) { ok = 0; break; }
                        lx[ip] = e[0]; ly[ip] = e[1]; lz[ip] = e[2];
                    }
                }
                free(lxyz_file);
            }
            /* Parse exact MO coefficients block */
            if (ok) {
                const char *mc_c = NULL;
                const char *mc_b = aimh5_find_tag_span(buf, end, "Molecular Orbital Primitive Coefficients", &mc_c);
                const char *cur = mc_b;
                if (!mc_b || !mc_c) ok = 0;
                for (int32_t im = 0; ok && im < n_mo_occ; ++im) {
                    const char *mn_c = NULL;
                    const char *mn_b = aimh5_find_tag_span(cur, mc_c, "MO Number", &mn_c);
                    int32_t mn = 0;
                    if (!mn_b || !mn_c) { ok = 0; break; }
                    const char *mcur = mn_b;
                    if (!aimh5_read_ints_cur(&mcur, mn_c, 1, &mn)) { ok = 0; break; }
                    cur = mn_c + strlen("</MO Number>");
                    if (!aimh5_read_reals_cur(&cur, mc_c, (size_t)n_prims,
                                              coef_re + (size_t)im * (size_t)n_prims)) {
                        ok = 0;
                        break;
                    }
                }
                const char *mci_c = NULL;
                const char *mci_b = ok ? aimh5_find_tag_span(buf, end, "Molecular Orbital Primitive Coefficients Imag", &mci_c) : NULL;
                if (ok && mci_b && mci_c) {
                    coef_im = (double *)calloc((size_t)n_mo_occ * (size_t)n_prims, sizeof(double));
                    if (!coef_im) ok = 0;
                    const char *icur = mci_b;
                    for (int32_t im = 0; ok && im < n_mo_occ; ++im) {
                        const char *mn_c = NULL;
                        const char *mn_b = aimh5_find_tag_span(icur, mci_c, "MO Number", &mn_c);
                        int32_t mn = 0;
                        if (!mn_b || !mn_c) { ok = 0; break; }
                        const char *mcur = mn_b;
                        if (!aimh5_read_ints_cur(&mcur, mn_c, 1, &mn)) { ok = 0; break; }
                        icur = mn_c + strlen("</MO Number>");
                        if (!aimh5_read_reals_cur(&icur, mci_c, (size_t)n_prims,
                                                  coef_im + (size_t)im * (size_t)n_prims)) {
                            ok = 0;
                            break;
                        }
                    }
                }
            }
            free(ptyp);
        }
    } else {
        /* Classic .wfn or Wide-WFN: obtain unfolded raw Cartesian primitives + MOs from aim_wfn */
        int32_t *ptyp = NULL, *plxyz = NULL;
        n_prims = aim_wfx_unfold_raw_primitives_internal(wfn, &ctr0, &ptyp, &plxyz, &exps, &coef_re, &coef_im);
        free(ptyp);
        if (n_prims <= 0 || !plxyz) {
            free(plxyz);
            ok = 0;
        } else {
            lx = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
            ly = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
            lz = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
            occ = (double *)calloc((size_t)n_mo_occ, sizeof(double));
            if (!lx || !ly || !lz || !occ) {
                ok = 0;
            } else {
                for (int32_t i = 0; i < n_prims; ++i) {
                    lx[i] = plxyz[3 * i + 0];
                    ly[i] = plxyz[3 * i + 1];
                    lz[i] = plxyz[3 * i + 2];
                }
                memcpy(occ, wfn->no_occ, (size_t)n_mo_occ * sizeof(double));
            }
            free(plxyz);
        }
    }

    if (ok) {
        /* /geometry */
        double *at_num = (double *)calloc((size_t)n_atoms, sizeof(double));
        if (!at_num) {
            ok = 0;
        } else {
            if (!has_nuclei || !aimh5_block_reals_span(buf, end, "Atomic Numbers", (size_t)n_atoms, at_num)) {
                for (int32_t a = 0; a < n_atoms; ++a) at_num[a] = floor(wfn->atomic_Z[a] + 0.5);
            }
            hsize_t da[1] = {(hsize_t)n_atoms};
            hsize_t dc[2] = {(hsize_t)n_atoms, 3};
            ok = aimh5_h5_put_i32_scalar(g_geom, "n_atoms", n_atoms) &&
                 aimh5_h5_put_f64_arr(g_geom, "atomic_numbers", 1, da, at_num) &&
                 aimh5_h5_put_f64_arr(g_geom, "nuclear_charges", 1, da, wfn->atomic_Z) &&
                 aimh5_h5_put_f64_arr(g_geom, "coordinates_bohr", 2, dc, wfn->atom_xyz);
            if (ok && wfn->nuclear_vel) {
                ok = aimh5_h5_put_f64_arr(g_geom, "nuclear_velocities_au", 2, dc, wfn->nuclear_vel);
            }
            free(at_num);
        }
    }

    if (ok) {
        /* /system */
        char title[256] = "AIM Wavefunction", kw[128] = "GTO", model[128] = "Unknown";
        char pga_ver[128] = {0}, aim_ver[128] = {0};
        if (has_nuclei) {
            (void)aimh5_copy_trimmed_tag(buf, end, "Title", title, sizeof(title));
            (void)aimh5_copy_trimmed_tag(buf, end, "Keywords", kw, sizeof(kw));
            (void)aimh5_copy_trimmed_tag(buf, end, "Model", model, sizeof(model));
            (void)aimh5_copy_trimmed_tag(buf, end, "PGA Extended WFX Version", pga_ver, sizeof(pga_ver));
            (void)aimh5_copy_trimmed_tag(buf, end, "AIM Extended WFX Version", aim_ver, sizeof(aim_ver));
        }
        double z_tot = 0.0;
        for (int32_t a = 0; a < n_atoms; ++a) z_tot += wfn->atomic_Z[a];
        double net_chg = z_tot - wfn->nelec;
        if (has_nuclei) (void)aimh5_block_reals_span(buf, end, "Net Charge", 1, &net_chg);
        double etot = 0.0, vir = 2.0;
        int has_e = has_nuclei && aimh5_block_reals_span(buf, end, "Energy = T + Vne + Vee + Vnn", 1, &etot);
        int has_v = has_nuclei && aimh5_block_reals_span(buf, end, "Virial Ratio (-V/T)", 1, &vir);

        (void)aimh5_h5_put_str_attr(fid, "title", title);
        int file_has_pair_unavail = has_nuclei ? (strstr(buf, "<AIM Pair Density Unavailable>") != NULL)
                                               : (wfn->pair_unavailable != 0);
        int file_has_no_exch = has_nuclei ? (strstr(buf, "<AIM No Exchange>") != NULL)
                                          : (wfn->no_exchange != 0);
        int32_t file_xc_tier = wfn->xc_tier;
        int has_file_xc_tier = !has_nuclei;
        if (has_nuclei && aimh5_block_ints_span(buf, end, "AIM XC Tier", 1, &file_xc_tier)) {
            has_file_xc_tier = 1;
        }
        ok = aimh5_h5_put_str_scalar(g_sys, "title", title) &&
             aimh5_h5_put_str_scalar(g_sys, "keywords", kw) &&
             aimh5_h5_put_str_scalar(g_sys, "model", model) &&
             aimh5_h5_put_f64_scalar(g_sys, "net_charge", net_chg) &&
             aimh5_h5_put_f64_scalar(g_sys, "n_electrons", wfn->nelec) &&
             aimh5_h5_put_i32_scalar(g_sys, "is_four_component", 0) &&
             aimh5_h5_put_i32_scalar(g_sys, "is_spinor", 0) &&
             aimh5_h5_put_i32_scalar(g_sys, "is_spin_free", 1) &&
             aimh5_h5_put_f64_scalar(g_sys, "c_au", wfn->c_light > 0.0 ? wfn->c_light : AIM_C_AU) &&
             aimh5_h5_put_f64_scalar(g_sys, "xc_trunc_residual", wfn->xc_trunc_residual) &&
             aimh5_h5_put_f64_scalar(g_sys, "horizon_lambda_c", wfn->horizon_lambda_c) &&
             aimh5_h5_put_i32_scalar(g_sys, "pair_density_unavailable", file_has_pair_unavail ? 1 : 0) &&
             aimh5_h5_put_i32_scalar(g_sys, "no_exchange", file_has_no_exch ? 1 : 0);
        if (ok && has_file_xc_tier) {
            ok = aimh5_h5_put_i32_scalar(g_sys, "xc_tier", file_xc_tier);
        }
        if (ok && has_e) ok = aimh5_h5_put_f64_scalar(g_sys, "energy_hartree", etot);
        if (ok && has_v) ok = aimh5_h5_put_f64_scalar(g_sys, "virial_ratio", vir);
        if (ok && has_nuclei) {
            int32_t na = 0, nb = 0, mult = 0;
            if (aimh5_block_ints_span(buf, end, "Number of Alpha Electrons", 1, &na)) {
                ok = aimh5_h5_put_i32_scalar(g_sys, "n_alpha_electrons", na);
            }
            if (ok && aimh5_block_ints_span(buf, end, "Number of Beta Electrons", 1, &nb)) {
                ok = aimh5_h5_put_i32_scalar(g_sys, "n_beta_electrons", nb);
            }
            if (ok && aimh5_block_ints_span(buf, end, "Electronic Spin Multiplicity", 1, &mult)) {
                ok = aimh5_h5_put_i32_scalar(g_sys, "multiplicity", mult);
            }
        }
        if (ok && pga_ver[0]) ok = aimh5_h5_put_str_scalar(g_sys, "pga_extended_wfx_version", pga_ver);
        if (ok && aim_ver[0]) ok = aimh5_h5_put_str_scalar(g_sys, "aim_extended_wfx_version", aim_ver);
        if (ok) (void)aimh5_h5_put_str_scalar(g_meta, "wfx_source_tag", aim_ver[0] ? aim_ver : pga_ver);
    }

    if (ok) {
        /* /basis/electronic_scalar/unrolled_primitives (+ optional /basis/edf) */
        ok = aimh5_write_unrolled_prims(g_basis, "electronic_scalar", n_prims, ctr0, lx, ly, lz, exps, NULL);
        if (ok && wfn->n_edf > 0 && wfn->edf_terms) {
            int32_t ne = wfn->n_edf;
            size_t une = (size_t)ne;
            int32_t *ec0 = (int32_t *)calloc(une, sizeof(int32_t));
            int32_t *elx = (int32_t *)calloc(une, sizeof(int32_t));
            int32_t *ely = (int32_t *)calloc(une, sizeof(int32_t));
            int32_t *elz = (int32_t *)calloc(une, sizeof(int32_t));
            double *eex = (double *)calloc(une, sizeof(double));
            double *ecf = (double *)calloc(une, sizeof(double));
            if (ec0 && elx && ely && elz && eex && ecf) {
                for (int32_t i = 0; i < ne; ++i) {
                    int32_t best_a = 0;
                    double best_d2 = 1e300;
                    for (int32_t a = 0; a < n_atoms; ++a) {
                        double dx = wfn->edf_terms[i].center[0] - wfn->atom_xyz[3 * a + 0];
                        double dy = wfn->edf_terms[i].center[1] - wfn->atom_xyz[3 * a + 1];
                        double dz = wfn->edf_terms[i].center[2] - wfn->atom_xyz[3 * a + 2];
                        double d2 = dx * dx + dy * dy + dz * dz;
                        if (d2 < best_d2) { best_d2 = d2; best_a = a; }
                    }
                    ec0[i] = best_a;
                    elx[i] = wfn->edf_terms[i].exp_xyz[0];
                    ely[i] = wfn->edf_terms[i].exp_xyz[1];
                    elz[i] = wfn->edf_terms[i].exp_xyz[2];
                    eex[i] = wfn->edf_terms[i].alpha;
                    ecf[i] = wfn->edf_terms[i].coeff;
                }
                ok = aimh5_write_unrolled_prims(g_basis, "edf", ne, ec0, elx, ely, elz, eex, ecf);
            } else {
                ok = 0;
            }
            free(ec0); free(elx); free(ely); free(elz); free(eex); free(ecf);
        }
    }

    if (ok) {
        /* /orbitals */
        hsize_t d_no[1] = {(hsize_t)n_mo_occ};
        hsize_t d_mc[2] = {(hsize_t)n_mo_occ, (hsize_t)n_prims};
        ok = aimh5_h5_put_i32_scalar(g_orb, "mo_count", n_mo_occ) &&
             aimh5_h5_put_f64_arr(g_orb, "occupations", 1, d_no, occ) &&
             aimh5_h5_put_f64_arr(g_orb, "prim_coeffs_re", 2, d_mc, coef_re);
        if (ok && coef_im) {
            ok = aimh5_h5_put_f64_arr(g_orb, "prim_coeffs_im", 2, d_mc, coef_im);
        }
        if (ok && wfn->no_spin) {
            spin_strs = (char *)calloc((size_t)n_mo_occ * 16u, 1u);
            if (!spin_strs) {
                ok = 0;
            } else {
                for (int32_t im = 0; im < n_mo_occ; ++im) {
                    uint8_t sp = (im < wfn->n_no) ? wfn->no_spin[im] : AIM_SPIN_ANY;
                    const char *lbl = (sp == AIM_SPIN_ALPHA) ? "Alpha"
                                    : (sp == AIM_SPIN_BETA)  ? "Beta"
                                                               : "Alpha and Beta";
                    (void)snprintf(spin_strs + (size_t)im * 16u, 16u, "%s", lbl);
                }
                ok = aimh5_h5_put_str_arr(g_orb, "spin_types", (size_t)n_mo_occ, 16u, spin_strs);
            }
            free(spin_strs);
        }
        if (ok && has_nuclei) {
            double *ene = (double *)calloc((size_t)n_mo_occ, sizeof(double));
            if (ene && aimh5_block_reals_span(buf, end, "Molecular Orbital Energies", (size_t)n_mo_occ, ene)) {
                ok = aimh5_h5_put_f64_arr(g_orb, "energies_hartree", 1, d_no, ene);
            }
            free(ene);

            /* Optional Extended MO Primitive Coefficients + State Specific 1-RDMs */
            int32_t n_ext = 0;
            const char *ec_c = NULL;
            const char *ec_b = aimh5_find_tag_span(buf, end, "Extended MO Primitive Coefficients", &ec_c);
            if (ok && ec_b && ec_c && aimh5_block_ints_span(buf, end, "Extended MO Count", 1, &n_ext) && n_ext > 0) {
                double *ecoef = (double *)calloc((size_t)n_ext * (size_t)n_prims, sizeof(double));
                if (!ecoef) {
                    ok = 0;
                } else {
                    const char *cur = ec_b;
                    for (int32_t im = 0; ok && im < n_ext; ++im) {
                        const char *mn_c = NULL;
                        const char *mn_b = aimh5_find_tag_span(cur, ec_c, "MO Number", &mn_c);
                        int32_t mn = 0;
                        if (!mn_b || !mn_c) { ok = 0; break; }
                        const char *mcur = mn_b;
                        if (!aimh5_read_ints_cur(&mcur, mn_c, 1, &mn)) { ok = 0; break; }
                        cur = mn_c + strlen("</MO Number>");
                        if (!aimh5_read_reals_cur(&cur, ec_c, (size_t)n_prims,
                                                  ecoef + (size_t)im * (size_t)n_prims)) {
                            ok = 0;
                            break;
                        }
                    }
                    if (ok) {
                        hsize_t d_ex[2] = {(hsize_t)n_ext, (hsize_t)n_prims};
                        ok = aimh5_h5_put_i32_scalar(g_orb, "extended_mo_count", n_ext) &&
                             aimh5_h5_put_f64_arr(g_orb, "extended_prim_coeffs_re", 2, d_ex, ecoef);
                    }
                    free(ecoef);
                }
            }
        }
    }

    if (ok && has_nuclei) {
        /* /rdm: State Specific 1-RDMs */
        const char *ss_c = NULL;
        const char *ss_b = aimh5_find_tag_span(buf, end, "State Specific 1-RDMs", &ss_c);
        int32_t n_ext_dim = 0;
        (void)aimh5_block_ints_span(buf, end, "Extended MO Count", 1, &n_ext_dim);
        if (n_ext_dim <= 0) n_ext_dim = n_mo_occ;
        if (ss_b && ss_c) {
            int32_t nblk = 0;
            const char *cur = ss_b;
            while (cur < ss_c) {
                const char *bc = NULL;
                const char *bb = aimh5_find_tag_span(cur, ss_c, "RDM Block", &bc);
                if (!bb || !bc) break;
                ++nblk;
                cur = bc + strlen("</RDM Block>");
            }
            if (nblk > 0) {
                hid_t gss = aimh5_h5_group_create(g_rdm, "state_specific_1rdm");
                if (gss < 0) {
                    ok = 0;
                } else {
                    size_t n2 = (size_t)n_ext_dim * (size_t)n_ext_dim;
                    int32_t *st_idx = (int32_t *)calloc((size_t)nblk, sizeof(int32_t));
                    char *kbuf = (char *)calloc((size_t)nblk * 32u, 1u);
                    double *mats = (double *)calloc((size_t)nblk * n2, sizeof(double));
                    ok = st_idx && kbuf && mats;
                    cur = ss_b;
                    for (int32_t b = 0; ok && b < nblk; ++b) {
                        const char *bc = NULL;
                        const char *bb = aimh5_find_tag_span(cur, ss_c, "RDM Block", &bc);
                        if (!bb || !bc) { ok = 0; break; }
                        const char *hcur = bb;
                        char st_tok[32], kd_tok[32];
                        if (!aimh5_read_token_cur(&hcur, bc, st_tok, sizeof(st_tok)) ||
                            !aimh5_read_token_cur(&hcur, bc, kd_tok, sizeof(kd_tok))) {
                            ok = 0;
                            break;
                        }
                        int32_t sv = (int32_t)strtol(st_tok, NULL, 10);
                        if (sv < 1) { ok = 0; break; }
                        st_idx[b] = sv - 1;
                        (void)snprintf(kbuf + (size_t)b * 32u, 32u, "%s", kd_tok);
                        /* Advance to end of header line in case extra token was present */
                        const char *nl = strchr(hcur, '\n');
                        if (nl && nl < bc) hcur = nl + 1;
                        if (!aimh5_read_reals_cur(&hcur, bc, n2, mats + (size_t)b * n2)) {
                            ok = 0;
                            break;
                        }
                        cur = bc + strlen("</RDM Block>");
                    }
                    if (ok) {
                        hsize_t db1[1] = {(hsize_t)nblk};
                        hsize_t dm3[3] = {(hsize_t)nblk, (hsize_t)n_ext_dim, (hsize_t)n_ext_dim};
                        ok = aimh5_h5_put_i32_scalar(gss, "block_count", nblk) &&
                             aimh5_h5_put_i32_scalar(gss, "dimension", n_ext_dim) &&
                             aimh5_h5_put_i32_arr(gss, "state_index", 1, db1, st_idx) &&
                             aimh5_h5_put_str_arr(gss, "kind", (size_t)nblk, 32u, kbuf) &&
                             aimh5_h5_put_f64_arr(gss, "matrices", 3, dm3, mats);
                    }
                    free(st_idx); free(kbuf); free(mats);
                    H5Gclose(gss);
                }
            }
        }

        /* /rdm: Active 2-RDMs */
        const char *a2_c = NULL;
        const char *a2_b = aimh5_find_tag_span(buf, end, "Active 2-RDMs", &a2_c);
        if (ok && a2_b && a2_c) {
            const char *cur = a2_b;
            int32_t n_act = -1;
            if (!aimh5_read_ints_cur(&cur, a2_c, 1, &n_act) || n_act < 0 || n_act > 200) {
                ok = 0;
            } else {
                hid_t ga2 = aimh5_h5_group_create(g_rdm, "active_2rdm");
                if (ga2 < 0) {
                    ok = 0;
                } else {
                    ok = aimh5_h5_put_i32_scalar(ga2, "n_active", n_act);
                    if (ok && n_act > 0) {
                        int32_t *aidx = (int32_t *)calloc((size_t)n_act, sizeof(int32_t));
                        if (!aidx || !aimh5_read_ints_cur(&cur, a2_c, (size_t)n_act, aidx)) {
                            ok = 0;
                        } else {
                            for (int32_t u = 0; u < n_act; ++u) aidx[u] -= 1;
                            hsize_t da[1] = {(hsize_t)n_act};
                            ok = aimh5_h5_put_i32_arr(ga2, "active_mo_indices", 1, da, aidx);
                            if (ok) {
                                int32_t nblk = 0;
                                const char *bcur = cur;
                                while (bcur < a2_c) {
                                    const char *bc = NULL;
                                    const char *bb = aimh5_find_tag_span(bcur, a2_c, "2RDM Block", &bc);
                                    if (!bb || !bc) break;
                                    ++nblk;
                                    bcur = bc + strlen("</2RDM Block>");
                                }
                                ok = aimh5_h5_put_i32_scalar(ga2, "block_count", nblk);
                                if (ok && nblk > 0) {
                                    size_t n4 = (size_t)n_act * (size_t)n_act * (size_t)n_act * (size_t)n_act;
                                    int32_t *st_idx = (int32_t *)calloc((size_t)nblk, sizeof(int32_t));
                                    double *tens = (double *)calloc((size_t)nblk * n4, sizeof(double));
                                    ok = st_idx && tens;
                                    bcur = cur;
                                    for (int32_t b = 0; ok && b < nblk; ++b) {
                                        const char *bc = NULL;
                                        const char *bb = aimh5_find_tag_span(bcur, a2_c, "2RDM Block", &bc);
                                        if (!bb || !bc) { ok = 0; break; }
                                        const char *tcur = bb;
                                        int32_t sv = 0;
                                        if (!aimh5_read_ints_cur(&tcur, bc, 1, &sv) || sv < 1 ||
                                            !aimh5_read_reals_cur(&tcur, bc, n4, tens + (size_t)b * n4)) {
                                            ok = 0;
                                            break;
                                        }
                                        st_idx[b] = sv - 1;
                                        bcur = bc + strlen("</2RDM Block>");
                                    }
                                    if (ok) {
                                        hsize_t db1[1] = {(hsize_t)nblk};
                                        hsize_t dt2[2] = {(hsize_t)nblk, (hsize_t)n4};
                                        ok = aimh5_h5_put_i32_arr(ga2, "state_index", 1, db1, st_idx) &&
                                             aimh5_h5_put_f64_arr(ga2, "tensors", 2, dt2, tens);
                                    }
                                    free(st_idx); free(tens);
                                }
                            }
                        }
                        free(aidx);
                    }
                    H5Gclose(ga2);
                }
            }
        }
    }

    if (ok) {
        ok = aimh5_write_wfn_fields(g_fields, wfn);
    }

    free(ctr0); free(lx); free(ly); free(lz);
    free(exps); free(occ); free(coef_re); free(coef_im);
    aim_wfn_destroy(wfn);
    return ok;
}



static int32_t aimh5_write_raw_wfx_into_mol_root(
    hid_t file_root, hid_t mol_root, const char *raw_buf, size_t raw_len, const char *title_opt)
{
    int ok = aimh5_h5_replace_i32_attr(mol_root, "index_base", 0) &&
             aimh5_h5_replace_str_attr(mol_root, "format", "aimh5") &&
             aimh5_h5_replace_str_attr(mol_root, "format_name", "AIM HDF5") &&
             aimh5_h5_replace_str_attr(mol_root, "format_version", "1.0.0") &&
             aimh5_h5_replace_str_attr(mol_root, "units", "hartree_atomic_units");

    hid_t g_geom   = ok ? aimh5_h5_group_create(mol_root, "geometry") : -1;
    hid_t g_sys    = ok ? aimh5_h5_group_create(mol_root, "system") : -1;
    hid_t g_bas    = ok ? aimh5_h5_group_create(mol_root, "basis") : -1;
    hid_t g_orb    = ok ? aimh5_h5_group_create(mol_root, "orbitals") : -1;
    hid_t g_rdm    = ok ? aimh5_h5_group_create(mol_root, "rdm") : -1;
    hid_t g_fld    = ok ? aimh5_h5_group_create(mol_root, "fields") : -1;
    hid_t g_mc     = ok ? aimh5_h5_group_create(mol_root, "multicomponent") : -1;
    hid_t g_int    = ok ? aimh5_h5_group_create(mol_root, "integrals") : -1;
    hid_t g_approx = ok ? aimh5_h5_group_create(mol_root, "approx_density") : -1;
    hid_t g_aim     = ok ? aimh5_h5_group_create(mol_root, "aim") : -1;
    hid_t g_meta   = ok ? aimh5_h5_group_create(mol_root, "metadata") : -1;
    hid_t g_traj   = ok ? aimh5_h5_group_create(mol_root, "trajectory") : -1;
    hid_t g_resp   = ok ? aimh5_h5_group_create(mol_root, "response") : -1;
    hid_t g_pass   = ok ? aimh5_h5_group_create(mol_root, "wfx_passthrough") : -1;
    if (g_geom < 0 || g_sys < 0 || g_bas < 0 || g_orb < 0 || g_rdm < 0 || g_fld < 0 ||
        g_mc < 0 || g_int < 0 || g_approx < 0 || g_aim < 0 || g_meta < 0 ||
        g_traj < 0 || g_resp < 0 || g_pass < 0) {
        ok = 0;
    }

    if (ok) {
        ok = aimh5_h5_put_i32_scalar(g_int, "has_integrals", 0) &&
             aimh5_h5_put_i32_attr(g_approx, "present", 0) &&
             aimh5_h5_put_str_scalar(g_aim, "status", "pending") &&
             aimh5_h5_put_i32_scalar(g_aim, "has_topology", 0) &&
             aimh5_h5_put_i32_scalar(g_aim, "has_basins", 0) &&
             aimh5_h5_put_i32_scalar(g_aim, "has_iqa", 0) &&
             aimh5_h5_put_str_scalar(g_meta, "producer", "libaim") &&
             aimh5_h5_put_str_scalar(g_meta, "format_version", "1.0.0");
    }

    int is_4c = (strstr(raw_buf, "<Small Component Primitive Count>") != NULL) ||
                (strstr(raw_buf, "<Quaternion Kramers Spinor Basis>") != NULL);
    if (ok) {
        if (is_4c) {
            if (file_root == mol_root) (void)aimh5_h5_replace_str_attr(file_root, "source_format", "PGA-WFX-2.0");
            (void)aimh5_h5_replace_str_attr(mol_root, "source_format", "PGA-WFX-2.0");
            ok = aimh5_write_four_component(mol_root, g_geom, g_sys, g_bas, g_orb, g_rdm,
                                            g_fld, g_meta, g_resp, raw_buf, raw_len);
        } else {
            ok = aimh5_write_scalar_or_wide(mol_root, g_geom, g_sys, g_bas, g_orb, g_rdm,
                                            g_fld, g_mc, g_meta, raw_buf, raw_len);
        }
    }

    if (ok && title_opt && *title_opt && g_meta >= 0) {
        (void)aimh5_h5_replace_str_scalar(g_meta, "molecule_title", title_opt);
    }

    /* Optional audit passthrough only for provenance; structured readers never depend on it */
    if (ok && raw_len > 0) {
        hsize_t d_raw[1] = {(hsize_t)raw_len};
        ok = aimh5_h5_put_u8_arr(g_pass, "raw_wfx_text", 1, d_raw, (const uint8_t *)raw_buf);
    }

    if (g_pass   >= 0) H5Gclose(g_pass);
    if (g_resp   >= 0) H5Gclose(g_resp);
    if (g_traj   >= 0) H5Gclose(g_traj);
    if (g_meta   >= 0) H5Gclose(g_meta);
    if (g_aim     >= 0) H5Gclose(g_aim);
    if (g_approx >= 0) H5Gclose(g_approx);
    if (g_int    >= 0) H5Gclose(g_int);
    if (g_mc     >= 0) H5Gclose(g_mc);
    if (g_fld    >= 0) H5Gclose(g_fld);
    if (g_rdm    >= 0) H5Gclose(g_rdm);
    if (g_orb    >= 0) H5Gclose(g_orb);
    if (g_bas    >= 0) H5Gclose(g_bas);
    if (g_sys    >= 0) H5Gclose(g_sys);
    if (g_geom   >= 0) H5Gclose(g_geom);

    return ok ? AIM_OK : AIM_ERR_PARSE;
}

static int32_t aimh5_add_raw_wfx_molecule_locked(
    const char *h5_path, const char *mol_id, const char *raw_buf, size_t raw_len, const char *title_opt)
{
    int32_t rc = AIM_OK;
    int exists = aim_h5_file_has_magic(h5_path);
    H5E_auto2_t old_f; void *old_c;
    aimh5_silence_h5_errors_begin(&old_f, &old_c);
    hid_t fid = -1;
    if (!exists) {
        hid_t fcpl = aimh5_make_fcpl();
        hid_t fapl = aimh5_make_fapl(1);
        fid = (fcpl >= 0 && fapl >= 0) ? H5Fcreate(h5_path, H5F_ACC_TRUNC, fcpl, fapl) : -1;
        if (fcpl >= 0) H5Pclose(fcpl);
        if (fapl >= 0) H5Pclose(fapl);
        if (fid >= 0) rc = aimh5_init_project_root_nolock(fid, NULL);
        else rc = AIM_ERR_IO;
    } else {
        hid_t fapl = aimh5_make_fapl(1);
        fid = (fapl >= 0) ? H5Fopen(h5_path, H5F_ACC_RDWR, fapl) : -1;
        if (fapl >= 0) H5Pclose(fapl);
        if (fid < 0) rc = AIM_ERR_IO;
        else {
            char fmt[64] = {0};
            if (!aimh5_h5_get_str_attr(fid, "format", fmt, sizeof(fmt)) || strncmp(fmt, "aimh5", 5) != 0) {
                rc = AIM_ERR_PARSE;
            }
        }
    }

    if (fid >= 0 && rc == AIM_OK) {
        if (!aimh5_h5_link_exists(fid, "project") || !aimh5_h5_link_exists(fid, "molecules")) {
            /* Do not silently convert a non-empty root single-molecule file lacking /molecules unless empty */
            if (aimh5_is_root_single_mol_nolock(fid)) {
                rc = AIM_ERR_UNSUPPORTED;
            } else {
                rc = aimh5_init_project_root_nolock(fid, NULL);
            }
        }
    }

    if (fid >= 0 && rc == AIM_OK) {
        hid_t gm = aimh5_h5_ensure_group(fid, "molecules");
        if (gm < 0) {
            rc = AIM_ERR_IO;
        } else {
            aimh5_h5_delete_if_exists(gm, mol_id);
            hid_t mol_gid = aimh5_h5_group_create(gm, mol_id);
            if (mol_gid < 0) {
                rc = AIM_ERR_IO;
            } else {
                rc = aimh5_write_raw_wfx_into_mol_root(fid, mol_gid, raw_buf, raw_len, title_opt);
                H5Gclose(mol_gid);
                if (rc != AIM_OK) {
                    aimh5_h5_delete_if_exists(gm, mol_id);
                }
            }
            H5Gclose(gm);
        }
        if (rc == AIM_OK) {
            char **ids = NULL;
            int32_t cnt = 0;
            if (aimh5_list_molecules_nolock(fid, &ids, &cnt) == AIM_OK) {
                hid_t gp = aimh5_h5_ensure_group(fid, "project");
                if (gp >= 0) {
                    char act[256] = {0};
                    (void)aimh5_h5_get_str_attr(gp, "active_molecule", act, sizeof(act));
                    if (!act[0]) (void)aimh5_h5_replace_str_attr(gp, "active_molecule", mol_id);
                    (void)aimh5_h5_replace_i32_attr(gp, "molecule_count", cnt);
                    H5Gclose(gp);
                }
            }
            aimh5_free_molecule_list(ids, cnt);
        }
    }
    if (fid >= 0) H5Fclose(fid);
    aimh5_silence_h5_errors_end(old_f, old_c);
    return rc;
}

/* -------------------------------------------------------------------------
 * Bidirectional <AIM ...> WFX Results Serializer & Parser + aim_wfx_augment_from_h5
 * ------------------------------------------------------------------------- */

static void aimh5_emit_f64_tok(aimh5_sbuf *sb, double v)
{
    if (isfinite(v)) aimh5_sbuf_printf(sb, " %.17e", v);
    else if (isnan(v)) aimh5_sbuf_printf(sb, " NaN");
    else if (v < 0.0) aimh5_sbuf_printf(sb, " -Inf");
    else aimh5_sbuf_printf(sb, " Inf");
}

static int aimh5_read_reals_allow_nan_cur(
    const char **cur, const char *end, size_t n, double *out)
{
    const char *p = *cur;
    for (size_t i = 0; i < n; ++i) {
        while (p < end && isspace((unsigned char)*p)) ++p;
        if (p >= end || *p == '<') return 0;
        const char *s = p;
        while (p < end && !isspace((unsigned char)*p) && *p != '<') ++p;
        size_t tlen = (size_t)(p - s);
        if (tlen == 0 || tlen > 63u) return 0;
        char tmp[64];
        for (size_t k = 0; k < tlen; ++k) {
            char c = s[k];
            if (c == 'D' || c == 'd') c = 'E';
            tmp[k] = c;
        }
        tmp[tlen] = '\0';
        int ci_nan = ((tlen == 3u && (tmp[0] == 'n' || tmp[0] == 'N') &&
                       (tmp[1] == 'a' || tmp[1] == 'A') && (tmp[2] == 'n' || tmp[2] == 'N')) ||
                      (tlen == 4u && (tmp[0] == '+' || tmp[0] == '-') &&
                       (tmp[1] == 'n' || tmp[1] == 'N') && (tmp[2] == 'a' || tmp[2] == 'A') &&
                       (tmp[3] == 'n' || tmp[3] == 'N')));
        if (ci_nan) {
            out[i] = NAN;
            continue;
        }
        if ((tlen == 3u && tolower((unsigned char)tmp[0]) == 'i' &&
             tolower((unsigned char)tmp[1]) == 'n' && tolower((unsigned char)tmp[2]) == 'f') ||
            (tlen == 4u && tmp[0] == '+' && tolower((unsigned char)tmp[1]) == 'i' &&
             tolower((unsigned char)tmp[2]) == 'n' && tolower((unsigned char)tmp[3]) == 'f')) {
            out[i] = INFINITY;
            continue;
        }
        if (tlen == 4u && tmp[0] == '-' && tolower((unsigned char)tmp[1]) == 'i' &&
            tolower((unsigned char)tmp[2]) == 'n' && tolower((unsigned char)tmp[3]) == 'f') {
            out[i] = -INFINITY;
            continue;
        }
        char *e = NULL;
        double v = aim_wfx_strtod_fortran(s, &e);
        if (e != p || !isfinite(v)) return 0;
        out[i] = v;
    }
    *cur = p;
    return 1;
}

static int aimh5_read_i64_cur(const char **cur, const char *end, size_t n, int64_t *out)
{
    const char *p = *cur;
    for (size_t i = 0; i < n; ++i) {
        while (p < end && isspace((unsigned char)*p)) ++p;
        if (p >= end || *p == '<') return 0;
        char *e = NULL;
        long long v = strtoll(p, &e, 10);
        if (e == p || (e < end && !isspace((unsigned char)*e) && *e != '<')) return 0;
        out[i] = (int64_t)v;
        p = e;
    }
    *cur = p;
    return 1;
}

static int aimh5_read_aim_iqa_block_data(
    const char *h5_path, int32_t nat, int32_t *is_4c_out,
    double **mats_out, aim_4c_atom_iqa **a4c_out, aim_4c_iqa_report **r4c_out)
{
    static const char *const mnames[8] = {
        "e_intra", "e_inter_matrix", "v_coul_matrix", "v_xc_matrix",
        "v_gaunt_matrix", "v_breit_retard_matrix", "v_nuc_rep_matrix", "4c_delta_ab"
    };
    *is_4c_out = 0;
    for (int m = 0; m < 8; ++m) mats_out[m] = NULL;
    *a4c_out = NULL;
    *r4c_out = NULL;

    for (int m = 0; m < 8; ++m) {
        int32_t nr = 0, nc = 0;
        if (aim_h5_read_iqa_matrix(h5_path, mnames[m], &nr, &nc, 0, NULL) == AIM_OK && nr > 0 && nc > 0) {
            size_t tot = (size_t)nr * (size_t)nc;
            double *buf = (double *)malloc(tot * sizeof(double));
            if (buf) {
                if (aim_h5_read_iqa_matrix(h5_path, mnames[m], &nr, &nc, tot, buf) == AIM_OK) {
                    mats_out[m] = buf;
                } else {
                    free(buf);
                }
            }
        }
    }

    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aimh5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t open_rc = AIM_ERR_IO;
    hid_t g_aim = aimh5_open_mol_subgroup_ro_locked(h5_path, "aim", &fid, &mol, &close_mol, &open_rc);
    int found_iqa = 0;
    if (g_aim >= 0) {
        hid_t giqa = aimh5_h5_group_open_opt(g_aim, "iqa");
        if (giqa >= 0) {
            found_iqa = 1;
            int32_t n_at_iqa = nat, is4c = 0;
            (void)aimh5_h5_get_i32_scalar(giqa, "n_atoms", &n_at_iqa);
            (void)aimh5_h5_get_i32_scalar(giqa, "is_four_component", &is4c);
            *is_4c_out = is4c ? 1 : 0;
            if (is4c && n_at_iqa > 0 && aimh5_h5_link_exists(giqa, "4c_T_dirac")) {
                aim_4c_atom_iqa *a4 = (aim_4c_atom_iqa *)calloc((size_t)n_at_iqa, sizeof(aim_4c_atom_iqa));
                if (a4) {
                    size_t n = (size_t)n_at_iqa, dummy = 0;
                    int32_t *conv = aimh5_h5_read_i32_all(giqa, "4c_converged", NULL, NULL, &dummy);
                    double *td   = aimh5_h5_read_f64_all(giqa, "4c_T_dirac", NULL, NULL, &dummy);
                    double *vns  = aimh5_h5_read_f64_all(giqa, "4c_V_ne_self", NULL, NULL, &dummy);
                    double *vno  = aimh5_h5_read_f64_all(giqa, "4c_V_ne_other", NULL, NULL, &dummy);
                    double *vnt  = aimh5_h5_read_f64_all(giqa, "4c_V_ne_total", NULL, NULL, &dummy);
                    double *vnn  = aimh5_h5_read_f64_all(giqa, "4c_V_nn_half", NULL, NULL, &dummy);
                    double *vch  = aimh5_h5_read_f64_all(giqa, "4c_V_ee_coulomb_hartree", NULL, NULL, &dummy);
                    double *vcx  = aimh5_h5_read_f64_all(giqa, "4c_V_ee_coulomb_xc", NULL, NULL, &dummy);
                    double *vct  = aimh5_h5_read_f64_all(giqa, "4c_V_ee_coulomb_total", NULL, NULL, &dummy);
                    double *vgh  = aimh5_h5_read_f64_all(giqa, "4c_V_ee_gaunt_hartree", NULL, NULL, &dummy);
                    double *vgx  = aimh5_h5_read_f64_all(giqa, "4c_V_ee_gaunt_xc", NULL, NULL, &dummy);
                    double *vgt  = aimh5_h5_read_f64_all(giqa, "4c_V_ee_gaunt_total", NULL, NULL, &dummy);
                    double *vbh  = aimh5_h5_read_f64_all(giqa, "4c_V_ee_breit_retard_hartree", NULL, NULL, &dummy);
                    double *vbx  = aimh5_h5_read_f64_all(giqa, "4c_V_ee_breit_retard_xc", NULL, NULL, &dummy);
                    double *vbr  = aimh5_h5_read_f64_all(giqa, "4c_V_ee_breit_retard_total", NULL, NULL, &dummy);
                    double *vbt  = aimh5_h5_read_f64_all(giqa, "4c_V_ee_breit_total", NULL, NULL, &dummy);
                    double *ec   = aimh5_h5_read_f64_all(giqa, "4c_E_coulomb", NULL, NULL, &dummy);
                    double *edcg = aimh5_h5_read_f64_all(giqa, "4c_E_dcg", NULL, NULL, &dummy);
                    double *edcb = aimh5_h5_read_f64_all(giqa, "4c_E_dcb", NULL, NULL, &dummy);
                    double *lam  = aimh5_h5_read_f64_all(giqa, "4c_lambda_loc", NULL, NULL, &dummy);
                    for (size_t i = 0; i < n; ++i) {
                        a4[i].atom_index = (int32_t)i;
                        a4[i].converged = conv ? conv[i] : 1;
                        a4[i].T_dirac = td ? td[i] : NAN;
                        a4[i].V_ne_self = vns ? vns[i] : NAN;
                        a4[i].V_ne_other = vno ? vno[i] : NAN;
                        a4[i].V_ne_total = vnt ? vnt[i] : NAN;
                        a4[i].V_nn_half = vnn ? vnn[i] : NAN;
                        a4[i].V_ee_coulomb_hartree = vch ? vch[i] : NAN;
                        a4[i].V_ee_coulomb_xc = vcx ? vcx[i] : NAN;
                        a4[i].V_ee_coulomb_total = vct ? vct[i] : NAN;
                        a4[i].V_ee_gaunt_hartree = vgh ? vgh[i] : NAN;
                        a4[i].V_ee_gaunt_xc = vgx ? vgx[i] : NAN;
                        a4[i].V_ee_gaunt_total = vgt ? vgt[i] : NAN;
                        a4[i].V_ee_breit_retard_hartree = vbh ? vbh[i] : NAN;
                        a4[i].V_ee_breit_retard_xc = vbx ? vbx[i] : NAN;
                        a4[i].V_ee_breit_retard_total = vbr ? vbr[i] : NAN;
                        a4[i].V_ee_breit_total = vbt ? vbt[i] : NAN;
                        a4[i].E_coulomb = ec ? ec[i] : NAN;
                        a4[i].E_dcg = edcg ? edcg[i] : NAN;
                        a4[i].E_dcb = edcb ? edcb[i] : NAN;
                        a4[i].lambda_loc = lam ? lam[i] : NAN;
                    }
                    free(conv); free(td); free(vns); free(vno); free(vnt); free(vnn);
                    free(vch); free(vcx); free(vct); free(vgh); free(vgx); free(vgt);
                    free(vbh); free(vbx); free(vbr); free(vbt); free(ec); free(edcg); free(edcb); free(lam);
                    *a4c_out = a4;
                }
            }
            if (is4c && aimh5_h5_link_exists(giqa, "4c_sum_N")) {
                aim_4c_iqa_report *r4 = (aim_4c_iqa_report *)calloc(1, sizeof(aim_4c_iqa_report));
                if (r4) {
                    r4->n_atoms = n_at_iqa;
                    r4->ref_energy_total = NAN;
                    r4->closure_residual_N = NAN;
                    r4->closure_residual_T_dirac = NAN;
                    r4->closure_residual_V_ne = NAN;
                    r4->closure_residual_V_ee_coulomb = NAN;
                    r4->closure_residual_V_ee_gaunt = NAN;
                    r4->closure_residual_V_ee_breit_retard = NAN;
                    (void)aimh5_h5_get_i32_scalar(giqa, "4c_xc_tier", &r4->xc_tier);
                    (void)aimh5_h5_get_i32_scalar(giqa, "4c_finite_nucleus", &r4->finite_nucleus);
                    (void)aimh5_h5_get_i32_scalar(giqa, "4c_closure_verified", &r4->closure_verified);
                    (void)aimh5_h5_get_f64_scalar(giqa, "4c_sum_N", &r4->sum_N);
                    (void)aimh5_h5_get_f64_scalar(giqa, "4c_sum_T_dirac", &r4->sum_T_dirac);
                    (void)aimh5_h5_get_f64_scalar(giqa, "4c_sum_V_ne", &r4->sum_V_ne);
                    (void)aimh5_h5_get_f64_scalar(giqa, "4c_sum_V_nn", &r4->sum_V_nn);
                    (void)aimh5_h5_get_f64_scalar(giqa, "4c_sum_V_ee_coulomb", &r4->sum_V_ee_coulomb);
                    (void)aimh5_h5_get_f64_scalar(giqa, "4c_sum_V_ee_gaunt", &r4->sum_V_ee_gaunt);
                    (void)aimh5_h5_get_f64_scalar(giqa, "4c_sum_V_ee_breit_retard", &r4->sum_V_ee_breit_retard);
                    (void)aimh5_h5_get_f64_scalar(giqa, "4c_sum_V_ee_breit_total", &r4->sum_V_ee_breit_total);
                    (void)aimh5_h5_get_f64_scalar(giqa, "4c_sum_E_coulomb", &r4->sum_E_coulomb);
                    (void)aimh5_h5_get_f64_scalar(giqa, "4c_sum_E_dcg", &r4->sum_E_dcg);
                    (void)aimh5_h5_get_f64_scalar(giqa, "4c_sum_E_dcb", &r4->sum_E_dcb);
                    (void)aimh5_h5_get_f64_scalar(giqa, "4c_ref_energy_total", &r4->ref_energy_total);
                    (void)aimh5_h5_get_f64_scalar(giqa, "4c_closure_residual_N", &r4->closure_residual_N);
                    (void)aimh5_h5_get_f64_scalar(giqa, "4c_closure_residual_T_dirac", &r4->closure_residual_T_dirac);
                    (void)aimh5_h5_get_f64_scalar(giqa, "4c_closure_residual_V_ne", &r4->closure_residual_V_ne);
                    (void)aimh5_h5_get_f64_scalar(giqa, "4c_closure_residual_V_ee_coulomb", &r4->closure_residual_V_ee_coulomb);
                    (void)aimh5_h5_get_f64_scalar(giqa, "4c_closure_residual_V_ee_gaunt", &r4->closure_residual_V_ee_gaunt);
                    (void)aimh5_h5_get_f64_scalar(giqa, "4c_closure_residual_V_ee_breit_retard", &r4->closure_residual_V_ee_breit_retard);
                    *r4c_out = r4;
                }
            }
            H5Gclose(giqa);
        }
    }
    aimh5_close_mol_handles(fid, mol, close_mol, g_aim);
    aimh5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return found_iqa;
}

static int aimh5_append_aim_results_to_sbuf(const char *h5_path, aimh5_sbuf *sb)
{
    char status_str[64] = {0}, ver_str[64] = {0};
    double wall_s = NAN;
    int32_t has_top = 0, has_bas = 0, has_iqa = 0, has_ap = 0, has_tp = 0;
    int32_t errs_pres = 0, report_pres = 0;
    int32_t ap_ncent = 0, ap_lmax = 0, ap_nlm = 0, ap_nang = 0, ap_tnod = 0;

    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aimh5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t open_rc = AIM_ERR_IO;
    hid_t g_aim = aimh5_open_mol_subgroup_ro_locked(h5_path, "aim", &fid, &mol, &close_mol, &open_rc);
    if (g_aim >= 0) {
        (void)aimh5_h5_get_str_scalar(g_aim, "status", status_str, sizeof(status_str));
        (void)aimh5_h5_get_str_scalar(g_aim, "engine_version", ver_str, sizeof(ver_str));
        (void)aimh5_h5_get_f64_scalar(g_aim, "wall_time_sec", &wall_s);
        (void)aimh5_h5_get_i32_scalar(g_aim, "has_topology", &has_top);
        (void)aimh5_h5_get_i32_scalar(g_aim, "has_basins", &has_bas);
        (void)aimh5_h5_get_i32_scalar(g_aim, "has_iqa", &has_iqa);
        hid_t gtop = aimh5_h5_group_open_opt(g_aim, "topology");
        if (gtop >= 0) {
            has_top = 1;
            (void)aimh5_h5_get_i32_scalar(gtop, "report_present", &report_pres);
            H5Gclose(gtop);
        }
        hid_t gbas = aimh5_h5_group_open_opt(g_aim, "basins");
        if (gbas >= 0) {
            has_bas = 1;
            (void)aimh5_h5_get_i32_scalar(gbas, "errors_present", &errs_pres);
            H5Gclose(gbas);
        }
        hid_t gdbg = aimh5_h5_group_open_opt(g_aim, "debug");
        if (gdbg >= 0) {
            hid_t gtp = aimh5_h5_group_open_opt(gdbg, "traced_paths");
            if (gtp >= 0) {
                int32_t np = 0;
                if (aimh5_h5_get_i32_scalar(gtp, "n_paths", &np) && np > 0) has_tp = 1;
                H5Gclose(gtp);
            }
            H5Gclose(gdbg);
        }
    }
    aimh5_close_mol_handles(fid, mol, close_mol, g_aim);

    fid = -1; mol = -1; close_mol = 0; open_rc = AIM_ERR_IO;
    hid_t g_ap = aimh5_open_mol_subgroup_ro_locked(h5_path, "approx_density", &fid, &mol, &close_mol, &open_rc);
    if (g_ap >= 0) {
        int32_t pres = 0;
        if (aimh5_h5_get_i32_attr(g_ap, "present", &pres) && pres) {
            has_ap = 1;
            (void)aimh5_h5_get_i32_attr(g_ap, "n_centers", &ap_ncent);
            (void)aimh5_h5_get_i32_attr(g_ap, "lmax", &ap_lmax);
            (void)aimh5_h5_get_i32_attr(g_ap, "nlm", &ap_nlm);
            (void)aimh5_h5_get_i32_attr(g_ap, "n_angular", &ap_nang);
            (void)aimh5_h5_get_i32_attr(g_ap, "n_total_nodes", &ap_tnod);
        }
    }
    aimh5_close_mol_handles(fid, mol, close_mol, g_ap);
    aimh5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();

    if (!has_top && !has_bas && !has_iqa && !has_ap && !has_tp && !status_str[0]) {
        return 1;
    }

    int32_t ncps = 0, nat = 0, np_tp = 0, npts_tp = 0, n_peaks = 0;
    if (has_top) (void)aim_h5_read_topology(h5_path, &ncps, 0, NULL, NULL);
    if (has_bas) (void)aim_h5_read_basins(h5_path, &nat, &has_iqa, 0, NULL, NULL);
    if (has_tp) (void)aim_h5_read_traced_paths(h5_path, &np_tp, &npts_tp, 0, NULL, 0, NULL, NULL, NULL);
    aim_persistence_report prep;
    memset(&prep, 0, sizeof(prep));
    int has_pers = (aim_h5_read_persistence_tree(h5_path, &n_peaks, 0, NULL, &prep) == AIM_OK && n_peaks > 0);

    double *iqa_mats[8];
    aim_4c_atom_iqa *a4c = NULL;
    aim_4c_iqa_report *r4c = NULL;
    int32_t is_4c_iqa = 0;
    int has_iqa_grp = 0;
    if (has_iqa || nat > 0) {
        has_iqa_grp = aimh5_read_aim_iqa_block_data(h5_path, nat, &is_4c_iqa, iqa_mats, &a4c, &r4c);
    } else {
        for (int m = 0; m < 8; ++m) iqa_mats[m] = NULL;
    }

    aimh5_sbuf_printf(sb, "<AIM Results Summary>\n");
    aimh5_sbuf_printf(sb, "status %s\n", status_str[0] ? status_str : "unknown");
    aimh5_sbuf_printf(sb, "engine_version %s\n", ver_str[0] ? ver_str : "0.0.1");
    aimh5_sbuf_printf(sb, "wall_time_sec");
    aimh5_emit_f64_tok(sb, wall_s);
    aimh5_sbuf_printf(sb, "\nhas_topology %d\nhas_basins %d\nhas_iqa %d\nis_four_component %d\nhas_approx_density %d\nhas_traced_paths %d\n",
                      (int)has_top, (int)has_bas, (int)has_iqa, (int)is_4c_iqa, (int)has_ap, (int)(np_tp > 0));
    aimh5_sbuf_printf(sb, "</AIM Results Summary>\n");

    if (has_top) {
        aim_cp *cps = (ncps > 0) ? (aim_cp *)calloc((size_t)ncps, sizeof(aim_cp)) : NULL;
        aim_cp_search_report rep;
        memset(&rep, 0, sizeof(rep));
        if ((ncps == 0 || cps) && aim_h5_read_topology(h5_path, &ncps, ncps, cps, &rep) == AIM_OK) {
            aimh5_sbuf_printf(sb, "<AIM Critical Points>\n");
            aimh5_sbuf_printf(sb, " %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %lld %lld %lld %lld\n",
                              (int)ncps, (int)rep.counts_nbrc[0], (int)rep.counts_nbrc[1],
                              (int)rep.counts_nbrc[2], (int)rep.counts_nbrc[3], (int)rep.euler,
                              (int)report_pres, (int)rep.status_flags, (int)rep.n_found, (int)rep.n_written,
                              (int)rep.n_degenerate, (int)rep.n_local_test_failed, (int)rep.rounds,
                              (int)rep.n_new_last_round, (int)rep.source_status,
                              (long long)rep.n_seeds, (long long)rep.n_unconverged,
                              (long long)rep.n_left_region, (long long)rep.n_below_floor);
            for (int32_t i = 0; i < ncps; ++i) {
                aimh5_sbuf_printf(sb, " %d %d %d %d %d",
                                  (int)(i + 1), (int)cps[i].rank, (int)cps[i].signature,
                                  (int)cps[i].type, (int)cps[i].local_test_passed);
                aimh5_emit_f64_tok(sb, cps[i].xyz[0]);
                aimh5_emit_f64_tok(sb, cps[i].xyz[1]);
                aimh5_emit_f64_tok(sb, cps[i].xyz[2]);
                aimh5_emit_f64_tok(sb, cps[i].rho);
                aimh5_emit_f64_tok(sb, cps[i].grad_norm);
                aimh5_emit_f64_tok(sb, cps[i].hess_eig[0]);
                aimh5_emit_f64_tok(sb, cps[i].hess_eig[1]);
                aimh5_emit_f64_tok(sb, cps[i].hess_eig[2]);
                aimh5_emit_f64_tok(sb, cps[i].laplacian);
                aimh5_emit_f64_tok(sb, cps[i].krawczyk_radius);
                aimh5_sbuf_printf(sb, "\n");
            }
            aimh5_sbuf_printf(sb, "</AIM Critical Points>\n");
        }
        free(cps);
    }

    if (has_bas && nat > 0) {
        aim_atom_result *atoms = (aim_atom_result *)calloc((size_t)nat, sizeof(aim_atom_result));
        aim_basin_error *errs = (aim_basin_error *)calloc((size_t)nat, sizeof(aim_basin_error));
        if (atoms && errs && aim_h5_read_basins(h5_path, &nat, &has_iqa, nat, atoms, errs) == AIM_OK) {
            aimh5_sbuf_printf(sb, "<AIM Atomic Basins>\n");
            aimh5_sbuf_printf(sb, " %d %d %d\n", (int)nat, (int)(has_iqa ? 1 : 0), (int)(errs_pres ? 1 : 0));
            for (int32_t i = 0; i < nat; ++i) {
                aimh5_sbuf_printf(sb, " %d", (int)(atoms[i].atom_index + 1));
                aimh5_emit_f64_tok(sb, atoms[i].nuclear_charge);
                aimh5_emit_f64_tok(sb, atoms[i].center[0]);
                aimh5_emit_f64_tok(sb, atoms[i].center[1]);
                aimh5_emit_f64_tok(sb, atoms[i].center[2]);
                aimh5_emit_f64_tok(sb, atoms[i].N);
                aimh5_emit_f64_tok(sb, atoms[i].q);
                aimh5_emit_f64_tok(sb, atoms[i].dipole[0]);
                aimh5_emit_f64_tok(sb, atoms[i].dipole[1]);
                aimh5_emit_f64_tok(sb, atoms[i].dipole[2]);
                aimh5_emit_f64_tok(sb, atoms[i].volume);
                aimh5_emit_f64_tok(sb, atoms[i].G);
                aimh5_emit_f64_tok(sb, atoms[i].K);
                aimh5_emit_f64_tok(sb, atoms[i].L);
                aimh5_emit_f64_tok(sb, atoms[i].E_virial);
                aimh5_emit_f64_tok(sb, atoms[i].V_IQA);
                aimh5_emit_f64_tok(sb, atoms[i].E_IQA);
                aimh5_emit_f64_tok(sb, atoms[i].dV_surf);
                aimh5_emit_f64_tok(sb, atoms[i].lambda_loc);
                aimh5_emit_f64_tok(sb, errs[i].radial_error_N);
                aimh5_emit_f64_tok(sb, errs[i].radial_error_L);
                aimh5_sbuf_printf(sb, " %lld %d\n", (long long)errs[i].n_points, (int)errs[i].n_unconverged_panels);
            }
            aimh5_sbuf_printf(sb, "</AIM Atomic Basins>\n");
        }
        free(atoms); free(errs);
    }

    if (has_iqa && has_iqa_grp && nat > 0) {
        static const char *const mtags[8] = {
            "AIM IQA e_intra", "AIM IQA e_inter_matrix", "AIM IQA v_coul_matrix", "AIM IQA v_xc_matrix",
            "AIM IQA v_gaunt_matrix", "AIM IQA v_breit_retard_matrix", "AIM IQA v_nuc_rep_matrix", "AIM IQA 4c Delta AB"
        };
        aimh5_sbuf_printf(sb, "<AIM IQA>\n %d %d\n", (int)nat, (int)is_4c_iqa);
        for (int m = 0; m < 8; ++m) {
            if (!iqa_mats[m]) continue;
            size_t cnt = (m == 0) ? (size_t)nat : (size_t)nat * (size_t)nat;
            aimh5_sbuf_printf(sb, "<%s>\n", mtags[m]);
            for (size_t k = 0; k < cnt; ++k) {
                aimh5_emit_f64_tok(sb, iqa_mats[m][k]);
                if (k % 5u == 4u || k + 1u == cnt) aimh5_sbuf_printf(sb, "\n");
            }
            aimh5_sbuf_printf(sb, "</%s>\n", mtags[m]);
        }
        if (a4c) {
            aimh5_sbuf_printf(sb, "<AIM IQA 4c Atoms>\n");
            for (int32_t i = 0; i < nat; ++i) {
                aimh5_sbuf_printf(sb, " %d %d", (int)(i + 1), (int)a4c[i].converged);
                aimh5_emit_f64_tok(sb, a4c[i].T_dirac);
                aimh5_emit_f64_tok(sb, a4c[i].V_ne_self);
                aimh5_emit_f64_tok(sb, a4c[i].V_ne_other);
                aimh5_emit_f64_tok(sb, a4c[i].V_ne_total);
                aimh5_emit_f64_tok(sb, a4c[i].V_nn_half);
                aimh5_emit_f64_tok(sb, a4c[i].V_ee_coulomb_hartree);
                aimh5_emit_f64_tok(sb, a4c[i].V_ee_coulomb_xc);
                aimh5_emit_f64_tok(sb, a4c[i].V_ee_coulomb_total);
                aimh5_emit_f64_tok(sb, a4c[i].V_ee_gaunt_hartree);
                aimh5_emit_f64_tok(sb, a4c[i].V_ee_gaunt_xc);
                aimh5_emit_f64_tok(sb, a4c[i].V_ee_gaunt_total);
                aimh5_emit_f64_tok(sb, a4c[i].V_ee_breit_retard_hartree);
                aimh5_emit_f64_tok(sb, a4c[i].V_ee_breit_retard_xc);
                aimh5_emit_f64_tok(sb, a4c[i].V_ee_breit_retard_total);
                aimh5_emit_f64_tok(sb, a4c[i].V_ee_breit_total);
                aimh5_emit_f64_tok(sb, a4c[i].E_coulomb);
                aimh5_emit_f64_tok(sb, a4c[i].E_dcg);
                aimh5_emit_f64_tok(sb, a4c[i].E_dcb);
                aimh5_emit_f64_tok(sb, a4c[i].lambda_loc);
                aimh5_sbuf_printf(sb, "\n");
            }
            aimh5_sbuf_printf(sb, "</AIM IQA 4c Atoms>\n");
        }
        if (r4c) {
            aimh5_sbuf_printf(sb, "<AIM IQA 4c Report>\n %d %d %d",
                              (int)r4c->xc_tier, (int)r4c->finite_nucleus, (int)r4c->closure_verified);
            aimh5_emit_f64_tok(sb, r4c->sum_N);
            aimh5_emit_f64_tok(sb, r4c->sum_T_dirac);
            aimh5_emit_f64_tok(sb, r4c->sum_V_ne);
            aimh5_emit_f64_tok(sb, r4c->sum_V_nn);
            aimh5_emit_f64_tok(sb, r4c->sum_V_ee_coulomb);
            aimh5_emit_f64_tok(sb, r4c->sum_V_ee_gaunt);
            aimh5_emit_f64_tok(sb, r4c->sum_V_ee_breit_retard);
            aimh5_emit_f64_tok(sb, r4c->sum_V_ee_breit_total);
            aimh5_emit_f64_tok(sb, r4c->sum_E_coulomb);
            aimh5_emit_f64_tok(sb, r4c->sum_E_dcg);
            aimh5_emit_f64_tok(sb, r4c->sum_E_dcb);
            aimh5_emit_f64_tok(sb, r4c->ref_energy_total);
            aimh5_emit_f64_tok(sb, r4c->closure_residual_N);
            aimh5_emit_f64_tok(sb, r4c->closure_residual_T_dirac);
            aimh5_emit_f64_tok(sb, r4c->closure_residual_V_ne);
            aimh5_emit_f64_tok(sb, r4c->closure_residual_V_ee_coulomb);
            aimh5_emit_f64_tok(sb, r4c->closure_residual_V_ee_gaunt);
            aimh5_emit_f64_tok(sb, r4c->closure_residual_V_ee_breit_retard);
            aimh5_sbuf_printf(sb, "\n</AIM IQA 4c Report>\n");
        }
        aimh5_sbuf_printf(sb, "</AIM IQA>\n");
    }
    for (int m = 0; m < 8; ++m) free(iqa_mats[m]);
    free(a4c);
    free(r4c);

    if (has_ap) {
        aimh5_sbuf_printf(sb, "<AIM Approximate Density Summary>\n %d %d %d %d %d\n</AIM Approximate Density Summary>\n",
                          (int)ap_ncent, (int)ap_lmax, (int)ap_nlm, (int)ap_nang, (int)ap_tnod);
    }
    if (has_pers) {
        aim_persistence_peak *pks = (aim_persistence_peak *)calloc((size_t)n_peaks, sizeof(aim_persistence_peak));
        if (pks && aim_h5_read_persistence_tree(h5_path, &n_peaks, n_peaks, pks, &prep) == AIM_OK) {
            aimh5_sbuf_printf(sb, "<AIM Persistence Peaks>\n %d %d %d %d %d %d",
                              (int)n_peaks, (int)prep.n_superbasin_maxima, (int)prep.n_folded_ripples,
                              (int)prep.n_loop_bonds, (int)prep.n_loop_rings, (int)prep.graph_consistent);
            aimh5_emit_f64_tok(sb, prep.persistence_tol);
            aimh5_emit_f64_tok(sb, prep.atom_capture_bohr);
            aimh5_sbuf_printf(sb, "\n");
            for (int32_t i = 0; i < n_peaks; ++i) {
                aimh5_sbuf_printf(sb, " %d %d %d %d %d %d",
                                  (pks[i].cp_index >= 0) ? (int)(pks[i].cp_index + 1) : 0,
                                  (pks[i].parent_peak >= 0) ? (int)(pks[i].parent_peak + 1) : 0,
                                  (pks[i].saddle_cp_index >= 0) ? (int)(pks[i].saddle_cp_index + 1) : 0,
                                  (pks[i].superbasin_maximum_peak >= 0) ? (int)(pks[i].superbasin_maximum_peak + 1) : 0,
                                  (pks[i].nearest_atom >= 0) ? (int)(pks[i].nearest_atom + 1) : 0,
                                  (int)pks[i].is_superbasin_maximum);
                aimh5_emit_f64_tok(sb, pks[i].xyz[0]);
                aimh5_emit_f64_tok(sb, pks[i].xyz[1]);
                aimh5_emit_f64_tok(sb, pks[i].xyz[2]);
                aimh5_emit_f64_tok(sb, pks[i].rho);
                aimh5_emit_f64_tok(sb, pks[i].persistence);
                aimh5_sbuf_printf(sb, "\n");
            }
            aimh5_sbuf_printf(sb, "</AIM Persistence Peaks>\n");
        }
        free(pks);
    }

    if (np_tp > 0 && npts_tp > 0) {
        aim_h5_traced_path_meta *pmeta = (aim_h5_traced_path_meta *)calloc((size_t)np_tp, sizeof(aim_h5_traced_path_meta));
        double *pxyz = (double *)malloc((size_t)npts_tp * 3u * sizeof(double));
        double *prho = (double *)malloc((size_t)npts_tp * sizeof(double));
        double *pgrd = (double *)malloc((size_t)npts_tp * sizeof(double));
        if (pmeta && pxyz && prho && pgrd &&
            aim_h5_read_traced_paths(h5_path, &np_tp, &npts_tp, np_tp, pmeta, (size_t)npts_tp, pxyz, prho, pgrd) == AIM_OK) {
            aimh5_sbuf_printf(sb, "<AIM Traced Paths>\n %d %d\n<AIM Traced Path Meta>\n",
                              (int)np_tp, (int)npts_tp);
            for (int32_t i = 0; i < np_tp; ++i) {
                aimh5_sbuf_printf(sb, " %d %d %d %d %d %d %d %d %d",
                                  (int)(i + 1), (int)pmeta[i].path_kind,
                                  (pmeta[i].source_cp_index >= 0) ? (int)(pmeta[i].source_cp_index + 1) : 0,
                                  (int)pmeta[i].branch_sign,
                                  (pmeta[i].terminus_atom_index >= 0) ? (int)(pmeta[i].terminus_atom_index + 1) : 0,
                                  (pmeta[i].terminus_cp_index >= 0) ? (int)(pmeta[i].terminus_cp_index + 1) : 0,
                                  (int)pmeta[i].n_points, (int)pmeta[i].point_offset, (int)pmeta[i].converged);
                aimh5_emit_f64_tok(sb, pmeta[i].arc_length_bohr);
                aimh5_emit_f64_tok(sb, pmeta[i].min_rho);
                aimh5_emit_f64_tok(sb, pmeta[i].max_rho);
                aimh5_sbuf_printf(sb, "\n");
            }
            aimh5_sbuf_printf(sb, "</AIM Traced Path Meta>\n<AIM Traced Path Points>\n");
            for (int32_t j = 0; j < npts_tp; ++j) {
                aimh5_emit_f64_tok(sb, pxyz[3 * j + 0]);
                aimh5_emit_f64_tok(sb, pxyz[3 * j + 1]);
                aimh5_emit_f64_tok(sb, pxyz[3 * j + 2]);
                aimh5_emit_f64_tok(sb, prho[j]);
                aimh5_emit_f64_tok(sb, pgrd[j]);
                aimh5_sbuf_printf(sb, "\n");
            }
            aimh5_sbuf_printf(sb, "</AIM Traced Path Points>\n</AIM Traced Paths>\n");
        }
        free(pmeta); free(pxyz); free(prho); free(pgrd);
    }

    return 1;
}

static int32_t aimh5_parse_wfx_aim_results_into_target(
    const char *h5_spec, const char *raw_buf, size_t raw_len)
{
    if (!h5_spec || !raw_buf || raw_len == 0) return AIM_OK;
    const char *end = raw_buf + raw_len;
    const char *c_end = NULL;

    /* 1. <AIM Critical Points> */
    const char *cp_span = aimh5_find_tag_span(raw_buf, end, "AIM Critical Points", &c_end);
    if (cp_span && c_end) {
        const char *p = cp_span;
        int32_t head_i[15] = {0};
        int64_t head_l[4] = {0};
        if (aimh5_read_ints_cur(&p, c_end, 15, head_i) && aimh5_read_i64_cur(&p, c_end, 4, head_l)) {
            int32_t ncps = head_i[0];
            int32_t rep_pres = head_i[6];
            aim_cp_search_report rep;
            memset(&rep, 0, sizeof(rep));
            rep.counts_nbrc[0] = head_i[1];
            rep.counts_nbrc[1] = head_i[2];
            rep.counts_nbrc[2] = head_i[3];
            rep.counts_nbrc[3] = head_i[4];
            rep.euler = head_i[5];
            rep.status_flags = head_i[7];
            rep.n_found = head_i[8];
            rep.n_written = head_i[9];
            rep.n_degenerate = head_i[10];
            rep.n_local_test_failed = head_i[11];
            rep.rounds = head_i[12];
            rep.n_new_last_round = head_i[13];
            rep.source_status = head_i[14];
            rep.n_seeds = head_l[0];
            rep.n_unconverged = head_l[1];
            rep.n_left_region = head_l[2];
            rep.n_below_floor = head_l[3];
            if (ncps >= 0 && ncps < 1000000) {
                aim_cp *cps = (ncps > 0) ? (aim_cp *)calloc((size_t)ncps, sizeof(aim_cp)) : NULL;
                int ok = (ncps == 0 || cps != NULL);
                for (int32_t i = 0; ok && i < ncps; ++i) {
                    int32_t row_i[5] = {0};
                    double row_d[10] = {0};
                    if (!aimh5_read_ints_cur(&p, c_end, 5, row_i) ||
                        !aimh5_read_reals_allow_nan_cur(&p, c_end, 10, row_d)) {
                        ok = 0;
                        break;
                    }
                    cps[i].rank = row_i[1];
                    cps[i].signature = row_i[2];
                    cps[i].type = row_i[3];
                    cps[i].local_test_passed = row_i[4];
                    cps[i].xyz[0] = row_d[0];
                    cps[i].xyz[1] = row_d[1];
                    cps[i].xyz[2] = row_d[2];
                    cps[i].rho = row_d[3];
                    cps[i].grad_norm = row_d[4];
                    cps[i].hess_eig[0] = row_d[5];
                    cps[i].hess_eig[1] = row_d[6];
                    cps[i].hess_eig[2] = row_d[7];
                    cps[i].laplacian = row_d[8];
                    cps[i].krawczyk_radius = row_d[9];
                }
                if (ok) {
                    int32_t rc = aim_h5_write_topology(h5_spec, ncps, cps, rep_pres ? &rep : NULL);
                    free(cps);
                    if (rc != AIM_OK) return rc;
                } else {
                    free(cps);
                }
            }
        }
    }

    /* 2. <AIM Atomic Basins> */
    int32_t parsed_nat = 0, parsed_has_iqa = 0;
    const char *bas_span = aimh5_find_tag_span(raw_buf, end, "AIM Atomic Basins", &c_end);
    if (bas_span && c_end) {
        const char *p = bas_span;
        int32_t hdr[3] = {0};
        if (aimh5_read_ints_cur(&p, c_end, 3, hdr) && hdr[0] > 0 && hdr[0] < 100000) {
            int32_t nat = hdr[0], hiqa = hdr[1], epres = hdr[2];
            parsed_nat = nat;
            parsed_has_iqa = hiqa ? 1 : 0;
            aim_atom_result *atoms = (aim_atom_result *)calloc((size_t)nat, sizeof(aim_atom_result));
            aim_basin_error *errs = (aim_basin_error *)calloc((size_t)nat, sizeof(aim_basin_error));
            int ok = (atoms != NULL && errs != NULL);
            for (int32_t i = 0; ok && i < nat; ++i) {
                int32_t idx1 = 0, nun = 0;
                int64_t npt = 0;
                double vals[20] = {0};
                if (!aimh5_read_ints_cur(&p, c_end, 1, &idx1) ||
                    !aimh5_read_reals_allow_nan_cur(&p, c_end, 20, vals) ||
                    !aimh5_read_i64_cur(&p, c_end, 1, &npt) ||
                    !aimh5_read_ints_cur(&p, c_end, 1, &nun)) {
                    ok = 0;
                    break;
                }
                atoms[i].atom_index = (idx1 > 0) ? (idx1 - 1) : -1;
                atoms[i].nuclear_charge = vals[0];
                atoms[i].center[0] = vals[1];
                atoms[i].center[1] = vals[2];
                atoms[i].center[2] = vals[3];
                atoms[i].N = vals[4];
                atoms[i].q = vals[5];
                atoms[i].dipole[0] = vals[6];
                atoms[i].dipole[1] = vals[7];
                atoms[i].dipole[2] = vals[8];
                atoms[i].volume = vals[9];
                atoms[i].G = vals[10];
                atoms[i].K = vals[11];
                atoms[i].L = vals[12];
                atoms[i].E_virial = vals[13];
                atoms[i].V_IQA = vals[14];
                atoms[i].E_IQA = vals[15];
                atoms[i].dV_surf = vals[16];
                atoms[i].lambda_loc = vals[17];
                errs[i].radial_error_N = vals[18];
                errs[i].radial_error_L = vals[19];
                errs[i].n_points = npt;
                errs[i].n_unconverged_panels = nun;
            }
            if (ok) {
                int32_t rc = aim_h5_write_basins(h5_spec, nat, atoms, epres ? errs : NULL, parsed_has_iqa);
                free(atoms); free(errs);
                if (rc != AIM_OK) return rc;
            } else {
                free(atoms); free(errs);
            }
        }
    }

    /* 3. <AIM IQA> */
    const char *iqa_span = aimh5_find_tag_span(raw_buf, end, "AIM IQA", &c_end);
    if (iqa_span && c_end) {
        const char *p = iqa_span;
        int32_t ihdr[2] = {0};
        if (aimh5_read_ints_cur(&p, c_end, 2, ihdr) && ihdr[0] > 0 && ihdr[0] < 100000) {
            int32_t nat = ihdr[0], is_4c = ihdr[1];
            static const char *const mtags[8] = {
                "AIM IQA e_intra", "AIM IQA e_inter_matrix", "AIM IQA v_coul_matrix", "AIM IQA v_xc_matrix",
                "AIM IQA v_gaunt_matrix", "AIM IQA v_breit_retard_matrix", "AIM IQA v_nuc_rep_matrix", "AIM IQA 4c Delta AB"
            };
            double *mats[8];
            for (int m = 0; m < 8; ++m) {
                mats[m] = NULL;
                const char *me = NULL;
                const char *ms = aimh5_find_tag_span(iqa_span, c_end, mtags[m], &me);
                if (ms && me) {
                    size_t cnt = (m == 0) ? (size_t)nat : (size_t)nat * (size_t)nat;
                    double *buf = (double *)malloc(cnt * sizeof(double));
                    const char *mp = ms;
                    if (buf && aimh5_read_reals_allow_nan_cur(&mp, me, cnt, buf)) {
                        mats[m] = buf;
                    } else {
                        free(buf);
                    }
                }
            }
            aim_4c_atom_iqa *a4c = NULL;
            const char *ae = NULL;
            const char *as = aimh5_find_tag_span(iqa_span, c_end, "AIM IQA 4c Atoms", &ae);
            if (as && ae) {
                a4c = (aim_4c_atom_iqa *)calloc((size_t)nat, sizeof(aim_4c_atom_iqa));
                const char *ap = as;
                int ok4 = (a4c != NULL);
                for (int32_t i = 0; ok4 && i < nat; ++i) {
                    int32_t h2[2] = {0};
                    double v19[19] = {0};
                    if (!aimh5_read_ints_cur(&ap, ae, 2, h2) ||
                        !aimh5_read_reals_allow_nan_cur(&ap, ae, 19, v19)) {
                        ok4 = 0;
                        break;
                    }
                    a4c[i].atom_index = i;
                    a4c[i].converged = h2[1];
                    a4c[i].T_dirac = v19[0];
                    a4c[i].V_ne_self = v19[1];
                    a4c[i].V_ne_other = v19[2];
                    a4c[i].V_ne_total = v19[3];
                    a4c[i].V_nn_half = v19[4];
                    a4c[i].V_ee_coulomb_hartree = v19[5];
                    a4c[i].V_ee_coulomb_xc = v19[6];
                    a4c[i].V_ee_coulomb_total = v19[7];
                    a4c[i].V_ee_gaunt_hartree = v19[8];
                    a4c[i].V_ee_gaunt_xc = v19[9];
                    a4c[i].V_ee_gaunt_total = v19[10];
                    a4c[i].V_ee_breit_retard_hartree = v19[11];
                    a4c[i].V_ee_breit_retard_xc = v19[12];
                    a4c[i].V_ee_breit_retard_total = v19[13];
                    a4c[i].V_ee_breit_total = v19[14];
                    a4c[i].E_coulomb = v19[15];
                    a4c[i].E_dcg = v19[16];
                    a4c[i].E_dcb = v19[17];
                    a4c[i].lambda_loc = v19[18];
                }
                if (!ok4) { free(a4c); a4c = NULL; }
            }
            aim_4c_iqa_report *r4c = NULL;
            const char *re = NULL;
            const char *rs = aimh5_find_tag_span(iqa_span, c_end, "AIM IQA 4c Report", &re);
            if (rs && re) {
                const char *rp = rs;
                int32_t rh[3] = {0};
                double rv[18] = {0};
                if (aimh5_read_ints_cur(&rp, re, 3, rh) &&
                    aimh5_read_reals_allow_nan_cur(&rp, re, 18, rv)) {
                    r4c = (aim_4c_iqa_report *)calloc(1, sizeof(aim_4c_iqa_report));
                    if (r4c) {
                        r4c->n_atoms = nat;
                        r4c->xc_tier = rh[0];
                        r4c->finite_nucleus = rh[1];
                        r4c->closure_verified = rh[2];
                        r4c->sum_N = rv[0];
                        r4c->sum_T_dirac = rv[1];
                        r4c->sum_V_ne = rv[2];
                        r4c->sum_V_nn = rv[3];
                        r4c->sum_V_ee_coulomb = rv[4];
                        r4c->sum_V_ee_gaunt = rv[5];
                        r4c->sum_V_ee_breit_retard = rv[6];
                        r4c->sum_V_ee_breit_total = rv[7];
                        r4c->sum_E_coulomb = rv[8];
                        r4c->sum_E_dcg = rv[9];
                        r4c->sum_E_dcb = rv[10];
                        r4c->ref_energy_total = rv[11];
                        r4c->closure_residual_N = rv[12];
                        r4c->closure_residual_T_dirac = rv[13];
                        r4c->closure_residual_V_ne = rv[14];
                        r4c->closure_residual_V_ee_coulomb = rv[15];
                        r4c->closure_residual_V_ee_gaunt = rv[16];
                        r4c->closure_residual_V_ee_breit_retard = rv[17];
                    }
                }
            }
            aim_h5_iqa_data iqa_d;
            memset(&iqa_d, 0, sizeof(iqa_d));
            iqa_d.n_atoms = nat;
            iqa_d.is_four_component = is_4c ? 1 : 0;
            iqa_d.e_intra = mats[0];
            iqa_d.e_inter_matrix = mats[1];
            iqa_d.v_coul_matrix = mats[2];
            iqa_d.v_xc_matrix = mats[3];
            iqa_d.v_gaunt_matrix = mats[4];
            iqa_d.v_breit_retard_matrix = mats[5];
            iqa_d.v_nuc_rep_matrix = mats[6];
            iqa_d.atoms_4c = a4c;
            iqa_d.report_4c = r4c;
            int32_t rc = aim_h5_write_iqa(h5_spec, &iqa_d);
            if (rc == AIM_OK && (mats[7] || r4c)) {
                aim_h5_io_lock();
                H5E_auto2_t old_func = NULL; void *old_client = NULL;
                aimh5_silence_h5_errors_begin(&old_func, &old_client);
                hid_t fid = -1, mol = -1; int close_mol = 0; int32_t orc = AIM_OK;
                hid_t g_aim = aimh5_open_mol_subgroup_rw_locked(h5_spec, "aim", &fid, &mol, &close_mol, &orc);
                if (g_aim >= 0) {
                    hid_t giqa = aimh5_h5_group_open_opt(g_aim, "iqa");
                    if (giqa >= 0) {
                        if (mats[7]) {
                            hsize_t d2[2] = {(hsize_t)nat, (hsize_t)nat};
                            (void)aimh5_h5_replace_f64_arr(giqa, "4c_delta_ab", 2, d2, mats[7]);
                        }
                        if (r4c) {
                            (void)aimh5_h5_replace_f64_scalar(giqa, "4c_ref_energy_total", r4c->ref_energy_total);
                            (void)aimh5_h5_replace_f64_scalar(giqa, "4c_closure_residual_N", r4c->closure_residual_N);
                            (void)aimh5_h5_replace_f64_scalar(giqa, "4c_closure_residual_T_dirac", r4c->closure_residual_T_dirac);
                            (void)aimh5_h5_replace_f64_scalar(giqa, "4c_closure_residual_V_ne", r4c->closure_residual_V_ne);
                            (void)aimh5_h5_replace_f64_scalar(giqa, "4c_closure_residual_V_ee_coulomb", r4c->closure_residual_V_ee_coulomb);
                            (void)aimh5_h5_replace_f64_scalar(giqa, "4c_closure_residual_V_ee_gaunt", r4c->closure_residual_V_ee_gaunt);
                            (void)aimh5_h5_replace_f64_scalar(giqa, "4c_closure_residual_V_ee_breit_retard", r4c->closure_residual_V_ee_breit_retard);
                        }
                        H5Gclose(giqa);
                    }
                }
                aimh5_close_mol_handles(fid, mol, close_mol, g_aim);
                aimh5_silence_h5_errors_end(old_func, old_client);
                aim_h5_io_unlock();
            }
            for (int m = 0; m < 8; ++m) free(mats[m]);
            free(a4c);
            free(r4c);
            if (rc != AIM_OK) return rc;
        }
    }

    /* 4. <AIM Persistence Peaks> */
    const char *pk_span = aimh5_find_tag_span(raw_buf, end, "AIM Persistence Peaks", &c_end);
    if (pk_span && c_end) {
        const char *p = pk_span;
        int32_t ph[6] = {0};
        double pd[2] = {0};
        if (aimh5_read_ints_cur(&p, c_end, 6, ph) && aimh5_read_reals_allow_nan_cur(&p, c_end, 2, pd)) {
            int32_t npk = ph[0];
            if (npk > 0 && npk < 1000000) {
                aim_persistence_report prep;
                memset(&prep, 0, sizeof(prep));
                prep.n_peaks = npk;
                prep.n_superbasin_maxima = ph[1];
                prep.n_folded_ripples = ph[2];
                prep.n_loop_bonds = ph[3];
                prep.n_loop_rings = ph[4];
                prep.graph_consistent = ph[5];
                prep.persistence_tol = pd[0];
                prep.atom_capture_bohr = pd[1];
                aim_persistence_peak *pks = (aim_persistence_peak *)calloc((size_t)npk, sizeof(aim_persistence_peak));
                int ok = (pks != NULL);
                for (int32_t i = 0; ok && i < npk; ++i) {
                    int32_t ri[6] = {0};
                    double rd[5] = {0};
                    if (!aimh5_read_ints_cur(&p, c_end, 6, ri) ||
                        !aimh5_read_reals_allow_nan_cur(&p, c_end, 5, rd)) {
                        ok = 0;
                        break;
                    }
                    pks[i].cp_index = (ri[0] > 0) ? (ri[0] - 1) : -1;
                    pks[i].parent_peak = (ri[1] > 0) ? (ri[1] - 1) : -1;
                    pks[i].saddle_cp_index = (ri[2] > 0) ? (ri[2] - 1) : -1;
                    pks[i].superbasin_maximum_peak = (ri[3] > 0) ? (ri[3] - 1) : -1;
                    pks[i].nearest_atom = (ri[4] > 0) ? (ri[4] - 1) : -1;
                    pks[i].is_superbasin_maximum = ri[5];
                    pks[i].xyz[0] = rd[0];
                    pks[i].xyz[1] = rd[1];
                    pks[i].xyz[2] = rd[2];
                    pks[i].rho = rd[3];
                    pks[i].persistence = rd[4];
                }
                if (ok) {
                    int32_t rc = aim_h5_write_persistence_tree(h5_spec, npk, pks, &prep);
                    free(pks);
                    if (rc != AIM_OK) return rc;
                } else {
                    free(pks);
                }
            }
        }
    }

    /* 5. <AIM Traced Paths> */
    const char *tp_span = aimh5_find_tag_span(raw_buf, end, "AIM Traced Paths", &c_end);
    if (tp_span && c_end) {
        const char *p = tp_span;
        int32_t th[2] = {0};
        if (aimh5_read_ints_cur(&p, c_end, 2, th) && th[0] > 0 && th[1] > 0 &&
            th[0] < 1000000 && th[1] < 50000000) {
            int32_t np = th[0], npts = th[1];
            const char *me = NULL, *pe = NULL;
            const char *ms = aimh5_find_tag_span(tp_span, c_end, "AIM Traced Path Meta", &me);
            const char *ps = aimh5_find_tag_span(tp_span, c_end, "AIM Traced Path Points", &pe);
            if (ms && me && ps && pe) {
                aim_h5_traced_path_meta *pmeta = (aim_h5_traced_path_meta *)calloc((size_t)np, sizeof(aim_h5_traced_path_meta));
                double *pxyz = (double *)malloc((size_t)npts * 3u * sizeof(double));
                double *prho = (double *)malloc((size_t)npts * sizeof(double));
                double *pgrd = (double *)malloc((size_t)npts * sizeof(double));
                int ok = (pmeta && pxyz && prho && pgrd);
                const char *mp = ms;
                for (int32_t i = 0; ok && i < np; ++i) {
                    int32_t ri[9] = {0};
                    double rd[3] = {0};
                    if (!aimh5_read_ints_cur(&mp, me, 9, ri) ||
                        !aimh5_read_reals_allow_nan_cur(&mp, me, 3, rd)) {
                        ok = 0;
                        break;
                    }
                    pmeta[i].path_kind = ri[1];
                    pmeta[i].source_cp_index = (ri[2] > 0) ? (ri[2] - 1) : -1;
                    pmeta[i].branch_sign = ri[3];
                    pmeta[i].terminus_atom_index = (ri[4] > 0) ? (ri[4] - 1) : -1;
                    pmeta[i].terminus_cp_index = (ri[5] > 0) ? (ri[5] - 1) : -1;
                    pmeta[i].n_points = ri[6];
                    pmeta[i].point_offset = ri[7];
                    pmeta[i].converged = ri[8];
                    pmeta[i].arc_length_bohr = rd[0];
                    pmeta[i].min_rho = rd[1];
                    pmeta[i].max_rho = rd[2];
                }
                const char *pp = ps;
                for (int32_t j = 0; ok && j < npts; ++j) {
                    double pt5[5] = {0};
                    if (!aimh5_read_reals_allow_nan_cur(&pp, pe, 5, pt5)) {
                        ok = 0;
                        break;
                    }
                    pxyz[3 * j + 0] = pt5[0];
                    pxyz[3 * j + 1] = pt5[1];
                    pxyz[3 * j + 2] = pt5[2];
                    prho[j] = pt5[3];
                    pgrd[j] = pt5[4];
                }
                if (ok) {
                    int32_t rc = aim_h5_write_traced_paths(h5_spec, np, pmeta, npts, pxyz, prho, pgrd);
                    free(pmeta); free(pxyz); free(prho); free(pgrd);
                    if (rc != AIM_OK) return rc;
                } else {
                    free(pmeta); free(pxyz); free(prho); free(pgrd);
                }
            }
        }
    }

    /* 6. <AIM Results Summary> metadata */
    const char *sum_span = aimh5_find_tag_span(raw_buf, end, "AIM Results Summary", &c_end);
    if (sum_span && c_end) {
        char st_tok[64] = {0}, ver_tok[64] = {0};
        double wall_s = NAN;
        const char *p = sum_span;
        char kbuf[64], vbuf[64];
        while (aimh5_read_token_cur(&p, c_end, kbuf, sizeof(kbuf))) {
            if (!aimh5_read_token_cur(&p, c_end, vbuf, sizeof(vbuf))) break;
            if (strcmp(kbuf, "status") == 0) {
                (void)snprintf(st_tok, sizeof(st_tok), "%s", vbuf);
            } else if (strcmp(kbuf, "engine_version") == 0) {
                (void)snprintf(ver_tok, sizeof(ver_tok), "%s", vbuf);
            } else if (strcmp(kbuf, "wall_time_sec") == 0) {
                const char *vp = vbuf;
                (void)aimh5_read_reals_allow_nan_cur(&vp, vbuf + strlen(vbuf), 1, &wall_s);
            }
        }
        if (st_tok[0] || ver_tok[0] || isfinite(wall_s)) {
            aim_h5_io_lock();
            H5E_auto2_t old_func = NULL; void *old_client = NULL;
            aimh5_silence_h5_errors_begin(&old_func, &old_client);
            hid_t fid = -1, mol = -1; int close_mol = 0; int32_t orc = AIM_OK;
            hid_t g_aim = aimh5_open_mol_subgroup_rw_locked(h5_spec, "aim", &fid, &mol, &close_mol, &orc);
            if (g_aim >= 0) {
                if (st_tok[0]) (void)aimh5_h5_replace_str_scalar(g_aim, "status", st_tok);
                if (ver_tok[0]) (void)aimh5_h5_replace_str_scalar(g_aim, "engine_version", ver_tok);
                if (isfinite(wall_s)) (void)aimh5_h5_replace_f64_scalar(g_aim, "wall_time_sec", wall_s);
            }
            aimh5_close_mol_handles(fid, mol, close_mol, g_aim);
            aimh5_silence_h5_errors_end(old_func, old_client);
            aim_h5_io_unlock();
        }
    }
    (void)parsed_nat;
    return AIM_OK;
}

int32_t aim_h5_add_wfx_molecule(
    const char *h5_path, const char *mol_id, const char *wfx_path)
{
    if (!h5_path || !*h5_path || !mol_id || !*mol_id || !wfx_path || !*wfx_path) return AIM_ERR_ARG;
    for (const char *p = mol_id; *p; ++p) {
        unsigned char c = (unsigned char)*p;
        if (c == '/' || c == '\\' || c == '#' || c < 0x20) return AIM_ERR_ARG;
    }
    if (strcmp(mol_id, ".") == 0 || strcmp(mol_id, "..") == 0) return AIM_ERR_ARG;
    if (aim_h5_file_has_magic(wfx_path)) return AIM_ERR_PARSE;

    char *fpath = NULL, *unused_mid = NULL;
    int32_t rc = aimh5_split_path_target(h5_path, &fpath, &unused_mid);
    free(unused_mid);
    if (rc != AIM_OK) { free(fpath); return rc; }

    size_t raw_len = 0;
    char *raw_buf = aim_wfx_read_raw_file_buf(wfx_path, &raw_len, &rc);
    if (!raw_buf) { free(fpath); return rc != AIM_OK ? rc : AIM_ERR_IO; }

    aim_h5_io_lock();
    rc = aimh5_add_raw_wfx_molecule_locked(fpath, mol_id, raw_buf, raw_len, NULL);
    aim_h5_io_unlock();
    if (rc == AIM_OK) {
        char spec[1400];
        int sn = snprintf(spec, sizeof(spec), "%s#%s", fpath, mol_id);
        if (sn > 0 && (size_t)sn < sizeof(spec)) {
            rc = aimh5_parse_wfx_aim_results_into_target(spec, raw_buf, raw_len);
        }
    }
    free(raw_buf);
    free(fpath);
    return rc;
}

int32_t aim_h5_add_wfn_molecule(
    const char *h5_path, const char *mol_id, const aim_wfn *wfn, const char *title)
{
    if (!h5_path || !*h5_path || !mol_id || !*mol_id || !wfn) return AIM_ERR_ARG;
    for (const char *p = mol_id; *p; ++p) {
        unsigned char c = (unsigned char)*p;
        if (c == '/' || c == '\\' || c == '#' || c < 0x20) return AIM_ERR_ARG;
    }
    if (strcmp(mol_id, ".") == 0 || strcmp(mol_id, "..") == 0) return AIM_ERR_ARG;

    char *fpath = NULL, *unused_mid = NULL;
    int32_t rc = aimh5_split_path_target(h5_path, &fpath, &unused_mid);
    free(unused_mid);
    if (rc != AIM_OK) { free(fpath); return rc; }

    char tmp_wfx[1200];
    int pn = snprintf(tmp_wfx, sizeof(tmp_wfx), "%s.%s.%d.tmp.wfx", fpath, mol_id, aimh5_pid());
    if (pn < 0 || (size_t)pn >= sizeof(tmp_wfx)) {
        free(fpath);
        return AIM_ERR_RANGE;
    }
    rc = aim_wfn_write_wfx3(wfn, tmp_wfx);
    if (rc != AIM_OK) {
        (void)remove(tmp_wfx);
        free(fpath);
        return rc;
    }
    size_t raw_len = 0;
    char *raw_buf = aim_wfx_read_raw_file_buf(tmp_wfx, &raw_len, &rc);
    (void)remove(tmp_wfx);
    if (!raw_buf) {
        free(fpath);
        return rc != AIM_OK ? rc : AIM_ERR_IO;
    }
    aim_h5_io_lock();
    rc = aimh5_add_raw_wfx_molecule_locked(fpath, mol_id, raw_buf, raw_len, title);
    aim_h5_io_unlock();
    free(raw_buf);
    free(fpath);
    return rc;
}

int32_t aim_wfx_to_h5(const char *wfx_path, const char *h5_path)
{
    if (!wfx_path || !*wfx_path || !h5_path || !*h5_path) return AIM_ERR_ARG;
    if (aim_h5_file_has_magic(wfx_path)) return AIM_ERR_PARSE;

    char *fpath = NULL, *mol_id = NULL;
    int32_t rc = aimh5_split_path_target(h5_path, &fpath, &mol_id);
    if (rc != AIM_OK) { free(fpath); free(mol_id); return rc; }

    if (mol_id && *mol_id) {
        rc = aim_h5_add_wfx_molecule(fpath, mol_id, wfx_path);
        free(fpath);
        free(mol_id);
        return rc;
    }
    free(mol_id);

    size_t raw_len = 0;
    char *raw_buf = aim_wfx_read_raw_file_buf(wfx_path, &raw_len, &rc);
    if (!raw_buf) { free(fpath); return rc != AIM_OK ? rc : AIM_ERR_IO; }

    char tmp_path[1152];
    int pn = snprintf(tmp_path, sizeof(tmp_path), "%s.tmp.%d", fpath, aimh5_pid());
    if (pn < 0 || (size_t)pn >= sizeof(tmp_path)) {
        free(raw_buf);
        free(fpath);
        return AIM_ERR_RANGE;
    }

    int32_t lv_lo = AIM_H5_LIBVER_V110, lv_hi = AIM_H5_LIBVER_V110;
    (void)aim_h5_get_libver(&lv_lo, &lv_hi);

    aim_h5_io_lock();
    H5E_auto2_t old_func; void *old_client;
    aimh5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fcpl = aimh5_make_fcpl();
    hid_t fapl = aimh5_make_fapl(1);
    hid_t fid = (fcpl >= 0 && fapl >= 0) ? H5Fcreate(tmp_path, H5F_ACC_TRUNC, fcpl, fapl) : -1;
    if (fcpl >= 0) H5Pclose(fcpl);
    if (fapl >= 0) H5Pclose(fapl);
    int32_t wrc = AIM_ERR_IO;
    if (fid >= 0) {
        int ok = aimh5_h5_put_str_attr(fid, "format", "aimh5") &&
                 aimh5_h5_put_str_attr(fid, "format_name", "AIM HDF5") &&
                 aimh5_h5_put_str_attr(fid, "format_version", "1.0.0") &&
                 aimh5_h5_put_str_attr(fid, "container_kind", "single_molecule") &&
                 aimh5_h5_put_str_attr(fid, "units", "hartree_atomic_units") &&
                 aimh5_h5_put_i32_attr(fid, "index_base", 0) &&
                 aimh5_h5_put_str_attr(fid, "producer", "libaim") &&
                 aimh5_h5_put_str_attr(fid, "hdf5_libver", aimh5_libver_tag(lv_lo));
        wrc = ok ? aimh5_write_raw_wfx_into_mol_root(fid, fid, raw_buf, raw_len, NULL) : AIM_ERR_IO;
        H5Fclose(fid);
    }
    aimh5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    if (wrc != AIM_OK) {
        (void)remove(tmp_path);
        free(raw_buf);
        free(fpath);
        return wrc;
    }
    if (rename(tmp_path, fpath) != 0) {
        (void)remove(tmp_path);
        free(raw_buf);
        free(fpath);
        return AIM_ERR_IO;
    }
    int32_t arc = aimh5_parse_wfx_aim_results_into_target(fpath, raw_buf, raw_len);
    free(raw_buf);
    free(fpath);
    return arc;
}


static int aimh5_synth_unrolled_prims(
    hid_t g_bas, const char *sector, int32_t idx_base,
    int32_t *n_out, int32_t **ctr1_out, int32_t **typ_out, int32_t **lxyz_out,
    double **exp_out, double **coeff_out)
{
    hid_t gs = aimh5_h5_group_open_opt(g_bas, sector);
    if (gs < 0) return 0;
    hid_t gu = aimh5_h5_group_open_opt(gs, "unrolled_primitives");
    H5Gclose(gs);
    if (gu < 0) return 0;

    int32_t np = 0;
    size_t nc = 0, nlx = 0, nly = 0, nlz = 0, ne = 0;
    int32_t *ctr = aimh5_h5_read_i32_all(gu, "center_index", NULL, NULL, &nc);
    int32_t *lx  = aimh5_h5_read_i32_all(gu, "lx", NULL, NULL, &nlx);
    int32_t *ly  = aimh5_h5_read_i32_all(gu, "ly", NULL, NULL, &nly);
    int32_t *lz  = aimh5_h5_read_i32_all(gu, "lz", NULL, NULL, &nlz);
    double  *ex  = aimh5_h5_read_f64_all(gu, "exponents", NULL, NULL, &ne);
    double  *cf  = NULL;
    if (coeff_out && aimh5_h5_link_exists(gu, "coefficients")) {
        size_t ncf = 0;
        cf = aimh5_h5_read_f64_all(gu, "coefficients", NULL, NULL, &ncf);
        if (!cf || ncf != ne) {
            free(ctr); free(lx); free(ly); free(lz); free(ex); free(cf);
            H5Gclose(gu);
            return 0;
        }
    }
    if (aimh5_h5_get_i32_scalar(gu, "n_primitives", &np)) {
        if ((size_t)np != nc) np = (int32_t)nc;
    } else {
        np = (int32_t)nc;
    }
    H5Gclose(gu);

    if (!ctr || !lx || !ly || !lz || !ex || np <= 0 ||
        nc != (size_t)np || nlx != (size_t)np || nly != (size_t)np || nlz != (size_t)np || ne != (size_t)np) {
        free(ctr); free(lx); free(ly); free(lz); free(ex); free(cf);
        return 0;
    }
    int32_t *typ = (int32_t *)calloc((size_t)np, sizeof(int32_t));
    int32_t *lxyz = (int32_t *)calloc(3u * (size_t)np, sizeof(int32_t));
    if (!typ || !lxyz) {
        free(ctr); free(lx); free(ly); free(lz); free(ex); free(cf); free(typ); free(lxyz);
        return 0;
    }
    int32_t shift = (idx_base == 0) ? 1 : 0;
    for (int32_t i = 0; i < np; ++i) {
        ctr[i] += shift;
        int32_t e0 = lx[i], e1 = ly[i], e2 = lz[i];
        int32_t kt = aim_lxyz_to_keith_type(e0, e1, e2);
        typ[i] = (kt > 0) ? kt : 1;
        lxyz[3 * i + 0] = e0;
        lxyz[3 * i + 1] = e1;
        lxyz[3 * i + 2] = e2;
    }
    free(lx); free(ly); free(lz);
    *n_out = np;
    *ctr1_out = ctr;
    *typ_out = typ;
    *lxyz_out = lxyz;
    *exp_out = ex;
    if (coeff_out) *coeff_out = cf;
    else free(cf);
    return 1;
}

static void aimh5_emit_int_list(aimh5_sbuf *sb, const char *tag, size_t n, const int32_t *arr)
{
    aimh5_sbuf_printf(sb, "<%s>\n", tag);
    for (size_t i = 0; i < n; ++i) {
        aimh5_sbuf_printf(sb, " %d%s", (int)arr[i], (i % 5u == 4u || i + 1u == n) ? "\n" : "");
    }
    aimh5_sbuf_printf(sb, "</%s>\n", tag);
}

static void aimh5_emit_real_list(aimh5_sbuf *sb, const char *tag, size_t n, const double *arr)
{
    aimh5_sbuf_printf(sb, "<%s>\n", tag);
    for (size_t i = 0; i < n; ++i) {
        aimh5_sbuf_printf(sb, " %.17e%s", arr[i], (i % 5u == 4u || i + 1u == n) ? "\n" : "");
    }
    aimh5_sbuf_printf(sb, "</%s>\n", tag);
}

static void aimh5_emit_lxyz_list(aimh5_sbuf *sb, const char *tag, size_t n, const int32_t *lxyz)
{
    aimh5_sbuf_printf(sb, "<%s>\n", tag);
    for (size_t i = 0; i < n; ++i) {
        aimh5_sbuf_printf(sb, " %d %d %d\n",
                          (int)lxyz[3u * i + 0u], (int)lxyz[3u * i + 1u], (int)lxyz[3u * i + 2u]);
    }
    aimh5_sbuf_printf(sb, "</%s>\n", tag);
}

static int aimh5_emit_multicomp_to_sbuf(aimh5_sbuf *sb, hid_t g_mc)
{
    int32_t n_sp = 0;
    if (g_mc < 0 || !aimh5_h5_get_i32_scalar(g_mc, "n_species", &n_sp) || n_sp <= 0) return 1;

    char frame[64] = "body_frame";
    int32_t rdm_norm = AIM_MC_NORM_PARTICLE_COUNTING;
    (void)aimh5_h5_get_str_scalar(g_mc, "coordinate_frame", frame, sizeof(frame));
    (void)aimh5_h5_get_i32_scalar(g_mc, "rdm_norm", &rdm_norm);

    aimh5_sbuf_printf(sb, "<Non-BO Quantum Species>\n");
    aimh5_sbuf_printf(sb, "<Number of Quantum Species>\n %d\n</Number of Quantum Species>\n", (int)n_sp);
    aimh5_sbuf_printf(sb, "<Coordinate Frame>\n %s\n</Coordinate Frame>\n", frame);
    aimh5_sbuf_printf(sb, "<RDM Normalization>\n %s\n</RDM Normalization>\n",
                      (rdm_norm == AIM_MC_NORM_UNIT) ? "UNIT" : "PARTICLE_COUNTING");

    for (int32_t s = 0; s < n_sp; ++s) {
        char gname[32];
        (void)snprintf(gname, sizeof(gname), "species_%d", (int)s);
        hid_t gs = aimh5_h5_group_open_opt(g_mc, gname);
        if (gs < 0) return 0;
        char sym[32] = "H+", stats[32] = "FERMION";
        double mass_me = 1836.15267343, chg = 1.0, spin = 0.5, npart = 1.0;
        int32_t np = 0, norb = 0;
        (void)aimh5_h5_get_str_scalar(gs, "symbol", sym, sizeof(sym));
        (void)aimh5_h5_get_f64_scalar(gs, "mass_me", &mass_me);
        (void)aimh5_h5_get_f64_scalar(gs, "charge", &chg);
        (void)aimh5_h5_get_f64_scalar(gs, "spin", &spin);
        (void)aimh5_h5_get_str_scalar(gs, "statistics", stats, sizeof(stats));
        (void)aimh5_h5_get_f64_scalar(gs, "n_particles", &npart);
        (void)aimh5_h5_get_i32_scalar(gs, "n_prims", &np);
        (void)aimh5_h5_get_i32_scalar(gs, "n_orb", &norb);

        size_t n_ctr = 0, nlx = 0, nly = 0, nlz = 0, nex = 0;
        double  *ctr = aimh5_h5_read_f64_all(gs, "coordinates_bohr", NULL, NULL, &n_ctr);
        int32_t *lx  = aimh5_h5_read_i32_all(gs, "lx", NULL, NULL, &nlx);
        int32_t *ly  = aimh5_h5_read_i32_all(gs, "ly", NULL, NULL, &nly);
        int32_t *lz  = aimh5_h5_read_i32_all(gs, "lz", NULL, NULL, &nlz);
        double  *ex  = aimh5_h5_read_f64_all(gs, "exponents", NULL, NULL, &nex);
        if (np <= 0 || !ctr || !lx || !ly || !lz || !ex ||
            n_ctr != 3u * (size_t)np || nlx != (size_t)np || nly != (size_t)np || nlz != (size_t)np || nex != (size_t)np) {
            free(ctr); free(lx); free(ly); free(lz); free(ex);
            H5Gclose(gs);
            return 0;
        }
        int32_t *ptyp = (int32_t *)calloc((size_t)np, sizeof(int32_t));
        int32_t *lxyz = (int32_t *)calloc(3u * (size_t)np, sizeof(int32_t));
        if (!ptyp || !lxyz) {
            free(ctr); free(lx); free(ly); free(lz); free(ex); free(ptyp); free(lxyz);
            H5Gclose(gs);
            return 0;
        }
        for (int32_t i = 0; i < np; ++i) {
            int32_t kt = aim_lxyz_to_keith_type(lx[i], ly[i], lz[i]);
            ptyp[i] = (kt > 0) ? kt : 1;
            lxyz[3 * i + 0] = lx[i];
            lxyz[3 * i + 1] = ly[i];
            lxyz[3 * i + 2] = lz[i];
        }
        free(lx); free(ly); free(lz);

        aimh5_sbuf_printf(sb, "<Quantum Species>\n");
        aimh5_sbuf_printf(sb, "<Species Symbol>\n %s\n</Species Symbol>\n", sym);
        aimh5_sbuf_printf(sb, "<Species Mass Me>\n %.17e\n</Species Mass Me>\n", mass_me);
        aimh5_sbuf_printf(sb, "<Species Charge>\n %.17e\n</Species Charge>\n", chg);
        aimh5_sbuf_printf(sb, "<Species Spin>\n %.17e\n</Species Spin>\n", spin);
        aimh5_sbuf_printf(sb, "<Species Statistics>\n %s\n</Species Statistics>\n", stats);
        aimh5_sbuf_printf(sb, "<Species Particle Count>\n %.17e\n</Species Particle Count>\n", npart);
        aimh5_sbuf_printf(sb, "<Species Number of Primitives>\n %d\n</Species Number of Primitives>\n", (int)np);
        aimh5_emit_real_list(sb, "Species Primitive Centers", 3u * (size_t)np, ctr);
        aimh5_emit_int_list(sb, "Species Primitive Types", (size_t)np, ptyp);
        aimh5_emit_real_list(sb, "Species Primitive Exponents", (size_t)np, ex);
        aimh5_emit_lxyz_list(sb, "Species Primitive Exponents Lx Ly Lz", (size_t)np, lxyz);
        free(ctr); free(ptyp); free(lxyz); free(ex);

        if (norb > 0) {
            size_t no = 0, nmc = 0;
            double *occ = aimh5_h5_read_f64_all(gs, "occ", NULL, NULL, &no);
            double *moc = aimh5_h5_read_f64_all(gs, "orb_coeffs", NULL, NULL, &nmc);
            if (!occ || !moc || no != (size_t)norb || nmc != (size_t)norb * (size_t)np) {
                free(occ); free(moc);
                H5Gclose(gs);
                return 0;
            }
            aimh5_sbuf_printf(sb, "<Species Natural Orbitals Count>\n %d\n</Species Natural Orbitals Count>\n", (int)norb);
            aimh5_emit_real_list(sb, "Species Natural Orbital Occupations", no, occ);
            aimh5_emit_real_list(sb, "Species Natural Orbital Coefficients", nmc, moc);
            free(occ); free(moc);
        } else if (aimh5_h5_link_exists(gs, "rdm1")) {
            size_t np2 = 0;
            double *gp = aimh5_h5_read_f64_all(gs, "rdm1", NULL, NULL, &np2);
            if (!gp || np2 != (size_t)np * (size_t)np) {
                free(gp);
                H5Gclose(gs);
                return 0;
            }
            aimh5_emit_real_list(sb, "Species Primitive 1-RDM", np2, gp);
            free(gp);
        }

        int32_t has_ea = 0;
        if (aimh5_h5_get_i32_scalar(gs, "has_ea_2rdm", &has_ea) && has_ea) {
            int32_t ne_o = 0, nsp_o = 0;
            size_t ngea = 0;
            double *gea = aimh5_h5_read_f64_all(gs, "gamma_ea", NULL, NULL, &ngea);
            if (!aimh5_h5_get_i32_scalar(gs, "ea_n_e_orb", &ne_o) ||
                !aimh5_h5_get_i32_scalar(gs, "ea_n_sp_orb", &nsp_o) || !gea) {
                free(gea);
                H5Gclose(gs);
                return 0;
            }
            aimh5_sbuf_printf(sb, "<Species Electron-Nucleus Pair 2-RDM>\n %d %d\n", (int)ne_o, (int)nsp_o);
            for (size_t i = 0; i < ngea; ++i) {
                aimh5_sbuf_printf(sb, " %.17e%s", gea[i], (i % 5u == 4u || i + 1u == ngea) ? "\n" : "");
            }
            aimh5_sbuf_printf(sb, "</Species Electron-Nucleus Pair 2-RDM>\n");
            free(gea);
        }

        aimh5_sbuf_printf(sb, "</Quantum Species>\n");
        H5Gclose(gs);
    }
    aimh5_sbuf_printf(sb, "</Non-BO Quantum Species>\n");
    return 1;
}

static void aimh5_emit_fields_to_sbuf(aimh5_sbuf *sb, hid_t g_fld)
{
    if (g_fld < 0) return;
    double ef[3] = {0}, bf[3] = {0}, go[3] = {0}, vp[3] = {0};
    int32_t has_ff = 0, giao = 0, tstep = 0;
    double tau = 0.0;
    (void)aimh5_h5_get_i32_scalar(g_fld, "has_ext_field_frame", &has_ff);
    (void)aimh5_h5_get_i32_scalar(g_fld, "london_giao", &giao);
    size_t n_ef = 0, n_bf = 0;
    double *ef_p = aimh5_h5_read_f64_all(g_fld, "ext_efield_au", NULL, NULL, &n_ef);
    double *bf_p = aimh5_h5_read_f64_all(g_fld, "ext_bfield_au", NULL, NULL, &n_bf);
    if (ef_p && n_ef == 3) memcpy(ef, ef_p, 3u * sizeof(double));
    if (bf_p && n_bf == 3) memcpy(bf, bf_p, 3u * sizeof(double));
    free(ef_p); free(bf_p);

    int nonzero_em = has_ff ||
        fabs(ef[0]) + fabs(ef[1]) + fabs(ef[2]) + fabs(bf[0]) + fabs(bf[1]) + fabs(bf[2]) > 0.0;
    if (nonzero_em) {
        aimh5_sbuf_printf(sb, "<External Electromagnetic Fields>\n %.17e %.17e %.17e\n %.17e %.17e %.17e\n</External Electromagnetic Fields>\n",
                          ef[0], ef[1], ef[2], bf[0], bf[1], bf[2]);
    }
    if (aimh5_h5_link_exists(g_fld, "gauge_origin_bohr")) {
        size_t ng = 0;
        double *gp = aimh5_h5_read_f64_all(g_fld, "gauge_origin_bohr", NULL, NULL, &ng);
        if (gp && ng == 3) {
            memcpy(go, gp, 3u * sizeof(double));
            aimh5_sbuf_printf(sb, "<Field Gauge Origin>\n %.17e %.17e %.17e\n</Field Gauge Origin>\n",
                              go[0], go[1], go[2]);
        }
        free(gp);
    }
    if (aimh5_h5_link_exists(g_fld, "vector_potential_au")) {
        size_t nv = 0;
        double *vp_p = aimh5_h5_read_f64_all(g_fld, "vector_potential_au", NULL, NULL, &nv);
        if (vp_p && nv == 3) {
            memcpy(vp, vp_p, 3u * sizeof(double));
            aimh5_sbuf_printf(sb, "<External Vector Potential>\n %.17e %.17e %.17e\n</External Vector Potential>\n",
                              vp[0], vp[1], vp[2]);
        }
        free(vp_p);
    }
    if (giao) {
        aimh5_sbuf_printf(sb, "<London GIAO Flag>\n 1\n</London GIAO Flag>\n");
    }
    if (aimh5_h5_get_f64_scalar(g_fld, "time_au", &tau) &&
        aimh5_h5_get_i32_scalar(g_fld, "time_step_index", &tstep)) {
        aimh5_sbuf_printf(sb, "<Time Units>\n AU\n</Time Units>\n<Time Step Index>\n %d\n</Time Step Index>\n<Time>\n %.17e\n</Time>\n",
                          (int)tstep, tau);
    }

    hid_t gp = aimh5_h5_group_open_opt(g_fld, "pulse_modes");
    if (gp >= 0) {
        int32_t m = 0;
        if (aimh5_h5_get_i32_scalar(gp, "mode_count", &m) && m > 0) {
            size_t ne = 0, np5 = 0, ner = 0, nei = 0, nbr = 0, nbi = 0, nar = 0, nai = 0;
            int32_t *env = aimh5_h5_read_i32_all(gp, "envelope", NULL, NULL, &ne);
            double *p5 = aimh5_h5_read_f64_all(gp, "params", NULL, NULL, &np5);
            double *ere = aimh5_h5_read_f64_all(gp, "e_re", NULL, NULL, &ner);
            double *eim = aimh5_h5_read_f64_all(gp, "e_im", NULL, NULL, &nei);
            double *bre = aimh5_h5_read_f64_all(gp, "b_re", NULL, NULL, &nbr);
            double *bim = aimh5_h5_read_f64_all(gp, "b_im", NULL, NULL, &nbi);
            double *are = aimh5_h5_read_f64_all(gp, "a_re", NULL, NULL, &nar);
            double *aim = aimh5_h5_read_f64_all(gp, "a_im", NULL, NULL, &nai);
            if (env && p5 && ere && eim && bre && bim && are && aim &&
                ne == (size_t)m && np5 == 5u * (size_t)m && ner == 3u * (size_t)m) {
                aimh5_sbuf_printf(sb, "<Frequency Dependent Electromagnetic Fields>\n %d\n", (int)m);
                for (int32_t i = 0; i < m; ++i) {
                    aimh5_sbuf_printf(sb, "<EM Mode>\n %s %.17e %.17e %.17e %.17e %.17e\n",
                                      aimh5_envelope_name(env[i]),
                                      p5[5 * i + 0], p5[5 * i + 1], p5[5 * i + 2], p5[5 * i + 3], p5[5 * i + 4]);
                    aimh5_sbuf_printf(sb, " %.17e %.17e %.17e %.17e %.17e %.17e\n",
                                      ere[3 * i + 0], ere[3 * i + 1], ere[3 * i + 2],
                                      eim[3 * i + 0], eim[3 * i + 1], eim[3 * i + 2]);
                    aimh5_sbuf_printf(sb, " %.17e %.17e %.17e %.17e %.17e %.17e\n",
                                      bre[3 * i + 0], bre[3 * i + 1], bre[3 * i + 2],
                                      bim[3 * i + 0], bim[3 * i + 1], bim[3 * i + 2]);
                    aimh5_sbuf_printf(sb, " %.17e %.17e %.17e %.17e %.17e %.17e\n</EM Mode>\n",
                                      are[3 * i + 0], are[3 * i + 1], are[3 * i + 2],
                                      aim[3 * i + 0], aim[3 * i + 1], aim[3 * i + 2]);
                }
                aimh5_sbuf_printf(sb, "</Frequency Dependent Electromagnetic Fields>\n");
            }
            free(env); free(p5); free(ere); free(eim); free(bre); free(bim); free(are); free(aim);
        }
        H5Gclose(gp);
    }

    for (int k = 0; k < 2; ++k) {
        hid_t gr = aimh5_h5_group_open_opt(g_fld, (k == 0) ? "freq_response_1rdm" : "freq_response_2rdm");
        if (gr >= 0) {
            int32_t cnt = 0;
            if (aimh5_h5_get_i32_scalar(gr, "block_count", &cnt) && cnt > 0) {
                const char *sec = (k == 0) ? "Frequency Response 1-RDMs" : "Frequency Response 2-RDMs";
                const char *blk = (k == 0) ? "FRDM1 Block" : "FRDM2 Block";
                aimh5_sbuf_printf(sb, "<%s>\n %d\n", sec, (int)cnt);
                for (int32_t b = 0; b < cnt; ++b) {
                    char bname[32];
                    (void)snprintf(bname, sizeof(bname), "block_%d", (int)b);
                    hid_t gb = aimh5_h5_group_open_opt(gr, bname);
                    if (gb < 0) break;
                    int32_t bidx = b + 1, is_4c = 0, dim = 0;
                    double omega = 0.0, damp = 0.0;
                    char lbl[64] = "ALPHA";
                    (void)aimh5_h5_get_i32_scalar(gb, "block_index", &bidx);
                    (void)aimh5_h5_get_str_scalar(gb, "label", lbl, sizeof(lbl));
                    (void)aimh5_h5_get_f64_scalar(gb, "omega_au", &omega);
                    (void)aimh5_h5_get_f64_scalar(gb, "damping_au", &damp);
                    (void)aimh5_h5_get_i32_scalar(gb, "is_4c", &is_4c);
                    (void)aimh5_h5_get_i32_scalar(gb, "dim", &dim);
                    size_t nr = 0, ni = 0;
                    double *re = aimh5_h5_read_f64_all(gb, "re", NULL, NULL, &nr);
                    double *im = aimh5_h5_read_f64_all(gb, "im", NULL, NULL, &ni);
                    aimh5_sbuf_printf(sb, "<%s>\n %d %s %.17e %.17e %d %d\n",
                                      blk, (int)bidx, lbl, omega, damp, (int)is_4c, (int)dim);
                    if (re && nr > 0) aimh5_emit_real_list(sb, "Real Part", nr, re);
                    if (im && ni > 0) aimh5_emit_real_list(sb, "Imag Part", ni, im);
                    aimh5_sbuf_printf(sb, "</%s>\n", blk);
                    free(re); free(im);
                    H5Gclose(gb);
                }
                aimh5_sbuf_printf(sb, "</%s>\n", sec);
            }
            H5Gclose(gr);
        }
    }
    (void)aimh5_parse_envelope_name;
}



static char *aimh5_read_as_wfx_buf_ex(
    const char *h5_path, int include_aim_results, size_t *len_out, int32_t *status_out)
{
    if (len_out) *len_out = 0;
    if (status_out) *status_out = AIM_OK;
    if (!h5_path || !*h5_path) {
        if (status_out) *status_out = AIM_ERR_ARG;
        return NULL;
    }

    char *fpath = NULL, *mid = NULL;
    int32_t s_rc = aimh5_split_path_target(h5_path, &fpath, &mid);
    if (s_rc != AIM_OK) {
        free(fpath); free(mid);
        if (status_out) *status_out = s_rc;
        return NULL;
    }

    aim_h5_io_lock();
    H5E_auto2_t old_func; void *old_client;
    aimh5_silence_h5_errors_begin(&old_func, &old_client);

    hid_t fapl = aimh5_make_fapl(0);
    hid_t fid = (fapl >= 0) ? H5Fopen(fpath, H5F_ACC_RDONLY, fapl) : -1;
    if (fapl >= 0) H5Pclose(fapl);
    free(fpath);
    if (fid < 0) {
        aimh5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        free(mid);
        if (status_out) *status_out = AIM_ERR_IO;
        return NULL;
    }

    char fmt[64] = {0};
    int32_t idx_base = 0;
    if (!aimh5_h5_get_str_attr(fid, "format", fmt, sizeof(fmt)) || strncmp(fmt, "aimh5", 5) != 0) {
        H5Fclose(fid);
        aimh5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        free(mid);
        if (status_out) *status_out = AIM_ERR_PARSE;
        return NULL;
    }

    int close_mol = 0;
    int32_t res_st = AIM_OK;
    hid_t mol = aimh5_open_mol_root_ro_nolock(fid, mid, &close_mol, &res_st);
    free(mid);
    if (mol < 0) {
        H5Fclose(fid);
        aimh5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        if (status_out) *status_out = res_st != AIM_OK ? res_st : AIM_ERR_PARSE;
        return NULL;
    }

    if (!aimh5_h5_get_i32_attr(mol, "index_base", &idx_base)) {
        (void)aimh5_h5_get_i32_attr(fid, "index_base", &idx_base);
    }
    int32_t idx_shift = (idx_base == 0) ? 1 : 0;

    hid_t g_geom = aimh5_h5_group_open_opt(mol, "geometry");
    hid_t g_sys  = aimh5_h5_group_open_opt(mol, "system");
    hid_t g_bas  = aimh5_h5_group_open_opt(mol, "basis");
    hid_t g_orb  = aimh5_h5_group_open_opt(mol, "orbitals");
    hid_t g_rdm  = aimh5_h5_group_open_opt(mol, "rdm");
    hid_t g_fld  = aimh5_h5_group_open_opt(mol, "fields");
    hid_t g_mc   = aimh5_h5_group_open_opt(mol, "multicomponent");

    aimh5_sbuf sb = {NULL, 0, 0, 0};
    int ok = 1;

    /* Pure non-BO multicomponent without electronic geometry */
    if (g_geom < 0 || !aimh5_h5_link_exists(g_geom, "nuclear_charges")) {
        if (g_mc >= 0) {
            ok = aimh5_emit_multicomp_to_sbuf(&sb, g_mc);
        } else {
            ok = 0;
        }
        goto done_synth;
    }

    int32_t n_atoms = 0, is_4c = 0;
    if (!aimh5_h5_get_i32_scalar(g_geom, "n_atoms", &n_atoms) || n_atoms < 1) {
        ok = 0;
        goto done_synth;
    }
    if (g_sys >= 0) (void)aimh5_h5_get_i32_scalar(g_sys, "is_four_component", &is_4c);
    if (!is_4c && g_bas >= 0 && aimh5_h5_link_exists(g_bas, "electronic_large") &&
        aimh5_h5_link_exists(g_bas, "electronic_small")) {
        is_4c = 1;
    }

    size_t n_z = 0, n_xyz = 0, n_atn = 0;
    double *Z = aimh5_h5_read_f64_all(g_geom, "nuclear_charges", NULL, NULL, &n_z);
    double *xyz = aimh5_h5_read_f64_all(g_geom, "coordinates_bohr", NULL, NULL, &n_xyz);
    double *atn = aimh5_h5_read_f64_all(g_geom, "atomic_numbers", NULL, NULL, &n_atn);
    if (!Z || !xyz || n_z != (size_t)n_atoms || n_xyz != 3u * (size_t)n_atoms) {
        free(Z); free(xyz); free(atn);
        ok = 0;
        goto done_synth;
    }

    int32_t n_prim = 0, *ctr1 = NULL, *ptyp = NULL, *plxyz = NULL;
    double *pexp = NULL;
    const char *prim_sector = is_4c ? "electronic_large" : "electronic_scalar";
    if (g_bas < 0 || (!aimh5_synth_unrolled_prims(g_bas, prim_sector, idx_base,
                                                  &n_prim, &ctr1, &ptyp, &plxyz, &pexp, NULL) &&
                      !(is_4c && aimh5_synth_unrolled_prims(g_bas, "electronic_scalar", idx_base,
                                                            &n_prim, &ctr1, &ptyp, &plxyz, &pexp, NULL)))) {
        free(Z); free(xyz); free(atn);
        ok = 0;
        goto done_synth;
    }

    int32_t n_mo_occ = 0;
    double *occ = NULL, *coef_re = NULL, *coef_im = NULL, *ene = NULL;
    size_t n_occ_sz = 0, n_cre_sz = 0, n_cim_sz = 0, n_ene_sz = 0;
    if (g_orb >= 0) {
        (void)aimh5_h5_get_i32_scalar(g_orb, "mo_count", &n_mo_occ);
        occ = aimh5_h5_read_f64_all(g_orb, "occupations", NULL, NULL, &n_occ_sz);
        coef_re = aimh5_h5_read_f64_all(g_orb, "prim_coeffs_re", NULL, NULL, &n_cre_sz);
        coef_im = aimh5_h5_read_f64_all(g_orb, "prim_coeffs_im", NULL, NULL, &n_cim_sz);
        ene = aimh5_h5_read_f64_all(g_orb, "energies_hartree", NULL, NULL, &n_ene_sz);
    }
    if (!is_4c && (n_mo_occ <= 0 || !occ || !coef_re ||
                   n_occ_sz != (size_t)n_mo_occ || n_cre_sz != (size_t)n_mo_occ * (size_t)n_prim)) {
        free(Z); free(xyz); free(atn); free(ctr1); free(ptyp); free(plxyz); free(pexp);
        free(occ); free(coef_re); free(coef_im); free(ene);
        ok = 0;
        goto done_synth;
    }

    char title[256] = "aimh5 Wavefunction", kw[128] = "GTO", model[128] = "Unknown";
    double net_chg = 0.0, n_elec = 0.0, etot = 0.0, vir = 2.0, c_au = AIM_C_AU;
    int has_e = 0, has_v = 0, has_na = 0, has_nb = 0, has_mult = 0, has_np = 0;
    int32_t na = 0, nb = 0, mult = 1, npert = 0;
    if (g_sys >= 0) {
        (void)aimh5_h5_get_str_scalar(g_sys, "title", title, sizeof(title));
        (void)aimh5_h5_get_str_scalar(g_sys, "keywords", kw, sizeof(kw));
        (void)aimh5_h5_get_str_scalar(g_sys, "model", model, sizeof(model));
        (void)aimh5_h5_get_f64_scalar(g_sys, "net_charge", &net_chg);
        (void)aimh5_h5_get_f64_scalar(g_sys, "n_electrons", &n_elec);
        has_e = aimh5_h5_get_f64_scalar(g_sys, "energy_hartree", &etot);
        has_v = aimh5_h5_get_f64_scalar(g_sys, "virial_ratio", &vir);
        (void)aimh5_h5_get_f64_scalar(g_sys, "c_au", &c_au);
        has_na = aimh5_h5_get_i32_scalar(g_sys, "n_alpha_electrons", &na);
        has_nb = aimh5_h5_get_i32_scalar(g_sys, "n_beta_electrons", &nb);
        has_mult = aimh5_h5_get_i32_scalar(g_sys, "multiplicity", &mult);
        has_np = aimh5_h5_get_i32_scalar(g_sys, "n_perturbations", &npert);
    }

    aimh5_sbuf_printf(&sb, "<Title>\n %s\n</Title>\n<Keywords>\n %s\n</Keywords>\n", title, kw);
    aimh5_sbuf_printf(&sb, "<Number of Nuclei>\n %d\n</Number of Nuclei>\n", (int)n_atoms);
    aimh5_sbuf_printf(&sb, "<Number of Primitives>\n %d\n</Number of Primitives>\n", (int)n_prim);
    if (n_mo_occ > 0) {
        aimh5_sbuf_printf(&sb, "<Number of Occupied Molecular Orbitals>\n %d\n</Number of Occupied Molecular Orbitals>\n",
                          (int)n_mo_occ);
    }
    if (has_np) {
        aimh5_sbuf_printf(&sb, "<Number of Perturbations>\n %d\n</Number of Perturbations>\n", (int)npert);
    }
    aimh5_sbuf_printf(&sb, "<Net Charge>\n %.17e\n</Net Charge>\n", net_chg);
    if (fabs(n_elec) < 1e9 && fabs(n_elec - floor(n_elec + 0.5)) <= 1e-6) {
        aimh5_sbuf_printf(&sb, "<Number of Electrons>\n %d\n</Number of Electrons>\n", (int)floor(n_elec + 0.5));
    } else {
        aimh5_sbuf_printf(&sb, "<Number of Electrons>\n %.12f\n</Number of Electrons>\n", n_elec);
    }
    if (has_na) aimh5_sbuf_printf(&sb, "<Number of Alpha Electrons>\n %d\n</Number of Alpha Electrons>\n", (int)na);
    if (has_nb) aimh5_sbuf_printf(&sb, "<Number of Beta Electrons>\n %d\n</Number of Beta Electrons>\n", (int)nb);
    if (has_mult) aimh5_sbuf_printf(&sb, "<Electronic Spin Multiplicity>\n %d\n</Electronic Spin Multiplicity>\n", (int)mult);
    aimh5_sbuf_printf(&sb, "<Model>\n %s\n</Model>\n", model);
    if (atn && n_atn == (size_t)n_atoms) {
        aimh5_sbuf_printf(&sb, "<Atomic Numbers>\n");
        for (int32_t a = 0; a < n_atoms; ++a) aimh5_sbuf_printf(&sb, " %d\n", (int)floor(atn[a] + 0.5));
        aimh5_sbuf_printf(&sb, "</Atomic Numbers>\n");
    }
    aimh5_emit_real_list(&sb, "Nuclear Charges", (size_t)n_atoms, Z);
    aimh5_sbuf_printf(&sb, "<Nuclear Cartesian Coordinates>\n");
    for (int32_t a = 0; a < n_atoms; ++a) {
        aimh5_sbuf_printf(&sb, " %.17e %.17e %.17e\n",
                          xyz[3 * a + 0], xyz[3 * a + 1], xyz[3 * a + 2]);
    }
    aimh5_sbuf_printf(&sb, "</Nuclear Cartesian Coordinates>\n");
    if (g_geom >= 0 && aimh5_h5_link_exists(g_geom, "nuclear_velocities_au")) {
        size_t nvel = 0;
        double *vel = aimh5_h5_read_f64_all(g_geom, "nuclear_velocities_au", NULL, NULL, &nvel);
        if (vel && nvel == 3u * (size_t)n_atoms) {
            aimh5_sbuf_printf(&sb, "<Nuclear Velocities>\n");
            for (int32_t a = 0; a < n_atoms; ++a) {
                aimh5_sbuf_printf(&sb, " %.17e %.17e %.17e\n",
                                  vel[3 * a + 0], vel[3 * a + 1], vel[3 * a + 2]);
            }
            aimh5_sbuf_printf(&sb, "</Nuclear Velocities>\n");
        }
        free(vel);
    }

    aimh5_emit_int_list(&sb, "Primitive Centers", (size_t)n_prim, ctr1);
    aimh5_emit_int_list(&sb, "Primitive Types", (size_t)n_prim, ptyp);
    aimh5_emit_real_list(&sb, "Primitive Exponents", (size_t)n_prim, pexp);

    if (n_mo_occ > 0 && occ && coef_re) {
        aimh5_emit_real_list(&sb, "Molecular Orbital Occupation Numbers", (size_t)n_mo_occ, occ);
        if (ene && n_ene_sz == (size_t)n_mo_occ) {
            aimh5_emit_real_list(&sb, "Molecular Orbital Energies", (size_t)n_mo_occ, ene);
        }
        if (g_orb >= 0 && aimh5_h5_link_exists(g_orb, "spin_types")) {
            size_t ns = 0, ss_stride = 0;
            char *sp_arr = aimh5_h5_read_str_arr(g_orb, "spin_types", &ns, &ss_stride);
            if (sp_arr && ns == (size_t)n_mo_occ) {
                aimh5_sbuf_printf(&sb, "<Molecular Orbital Spin Types>\n");
                for (size_t im = 0; im < ns; ++im) {
                    aimh5_sbuf_printf(&sb, " %s\n", sp_arr + im * ss_stride);
                }
                aimh5_sbuf_printf(&sb, "</Molecular Orbital Spin Types>\n");
            }
            free(sp_arr);
        }
        aimh5_sbuf_printf(&sb, "<Molecular Orbital Primitive Coefficients>\n");
        for (int32_t im = 0; im < n_mo_occ; ++im) {
            aimh5_sbuf_printf(&sb, "<MO Number>\n %d\n</MO Number>\n", (int)(im + 1));
            const double *row = coef_re + (size_t)im * (size_t)n_prim;
            for (int32_t ip = 0; ip < n_prim; ++ip) {
                aimh5_sbuf_printf(&sb, " %.17e%s", row[ip], (ip % 5 == 4 || ip + 1 == n_prim) ? "\n" : "");
            }
        }
        aimh5_sbuf_printf(&sb, "</Molecular Orbital Primitive Coefficients>\n");
        if (coef_im && n_cim_sz == (size_t)n_mo_occ * (size_t)n_prim) {
            aimh5_sbuf_printf(&sb, "<Molecular Orbital Primitive Coefficients Imag>\n");
            for (int32_t im = 0; im < n_mo_occ; ++im) {
                aimh5_sbuf_printf(&sb, "<MO Number>\n %d\n</MO Number>\n", (int)(im + 1));
                const double *row = coef_im + (size_t)im * (size_t)n_prim;
                for (int32_t ip = 0; ip < n_prim; ++ip) {
                    aimh5_sbuf_printf(&sb, " %.17e%s", row[ip], (ip % 5 == 4 || ip + 1 == n_prim) ? "\n" : "");
                }
            }
            aimh5_sbuf_printf(&sb, "</Molecular Orbital Primitive Coefficients Imag>\n");
        }
    }

    if (has_e) aimh5_sbuf_printf(&sb, "<Energy = T + Vne + Vee + Vnn>\n %.17e\n</Energy = T + Vne + Vee + Vnn>\n", etot);
    if (has_v) aimh5_sbuf_printf(&sb, "<Virial Ratio (-V/T)>\n %.17e\n</Virial Ratio (-V/T)>\n", vir);

    /* Always emit AIM-WFX-3.0 / PGA-WFX-2.0 header + explicit Lx Ly Lz */
    char pga_ver[128] = "PGA-WFX-2.0  aimh5", aim_ver[128] = "AIM-WFX-3.0  aimh5";
    int has_pga_v = (g_sys >= 0 && aimh5_h5_get_str_scalar(g_sys, "pga_extended_wfx_version", pga_ver, sizeof(pga_ver)));
    int has_aim_ver = (g_sys >= 0 && aimh5_h5_get_str_scalar(g_sys, "aim_extended_wfx_version", aim_ver, sizeof(aim_ver)));
    if (has_pga_v || is_4c) {
        aimh5_sbuf_printf(&sb, "<PGA Extended WFX Version>\n %s\n</PGA Extended WFX Version>\n", pga_ver);
    }
    if (has_aim_ver || !is_4c) {
        aimh5_sbuf_printf(&sb, "<AIM Extended WFX Version>\n %s\n</AIM Extended WFX Version>\n", aim_ver);
    }
    aimh5_emit_lxyz_list(&sb, "Primitive Exponents Lx Ly Lz", (size_t)n_prim, plxyz);

    if (g_sys >= 0) {
        double tmp_r = 0.0;
        int32_t tmp_i = 0;
        if (aimh5_h5_get_f64_scalar(g_sys, "c_au", &tmp_r) && tmp_r > 0.0) {
            aimh5_sbuf_printf(&sb, "<Speed of Light au>\n %.17e\n</Speed of Light au>\n", tmp_r);
        }
        if (aimh5_h5_get_i32_scalar(g_sys, "xc_tier", &tmp_i)) {
            aimh5_sbuf_printf(&sb, "<AIM XC Tier>\n %d\n</AIM XC Tier>\n", (int)tmp_i);
        }
        if (aimh5_h5_get_f64_scalar(g_sys, "xc_trunc_residual", &tmp_r)) {
            aimh5_sbuf_printf(&sb, "<AIM XC Truncation Residual>\n %.17e\n</AIM XC Truncation Residual>\n", tmp_r);
        }
        if (aimh5_h5_get_f64_scalar(g_sys, "horizon_lambda_c", &tmp_r) && tmp_r > 0.0) {
            aimh5_sbuf_printf(&sb, "<AIM Horizon Lambda C>\n %.17e\n</AIM Horizon Lambda C>\n", tmp_r);
        }
        if (aimh5_h5_get_i32_scalar(g_sys, "pair_density_unavailable", &tmp_i) && tmp_i) {
            aimh5_sbuf_printf(&sb, "<AIM Pair Density Unavailable>\n 1\n</AIM Pair Density Unavailable>\n");
        }
        if (aimh5_h5_get_i32_scalar(g_sys, "no_exchange", &tmp_i) && tmp_i) {
            aimh5_sbuf_printf(&sb, "<AIM No Exchange>\n 1\n</AIM No Exchange>\n");
        }
    }

    /* Optional <EDF> core density primitives */
    if (!is_4c && g_bas >= 0 && aimh5_h5_link_exists(g_bas, "edf")) {
        int32_t n_edf = 0, *ec1 = NULL, *et = NULL, *el = NULL;
        double *ee = NULL, *ecf = NULL;
        if (aimh5_synth_unrolled_prims(g_bas, "edf", idx_base, &n_edf, &ec1, &et, &el, &ee, &ecf) && ecf) {
            aimh5_sbuf_printf(&sb, "<Number of EDF Primitives>\n %d\n</Number of EDF Primitives>\n", (int)n_edf);
            aimh5_emit_int_list(&sb, "EDF Primitive Centers", (size_t)n_edf, ec1);
            aimh5_emit_int_list(&sb, "EDF Primitive Types", (size_t)n_edf, et);
            aimh5_emit_real_list(&sb, "EDF Primitive Exponents", (size_t)n_edf, ee);
            aimh5_emit_real_list(&sb, "EDF Primitive Coefficients", (size_t)n_edf, ecf);
            aimh5_emit_lxyz_list(&sb, "EDF Primitive Exponents Lx Ly Lz", (size_t)n_edf, el);
        } else {
            ok = 0;
        }
        free(ec1); free(et); free(el); free(ee); free(ecf);
        if (!ok) {
            free(Z); free(xyz); free(atn); free(ctr1); free(ptyp); free(plxyz); free(pexp);
            free(occ); free(coef_re); free(coef_im); free(ene);
            goto done_synth;
        }
    }

    /* Extended MOs + Scalar State Specific 1-RDMs + Active 2-RDMs */
    if (!is_4c && g_orb >= 0 && aimh5_h5_link_exists(g_orb, "extended_mo_count")) {
        int32_t n_ext = 0;
        size_t n_ec = 0;
        double *ec = aimh5_h5_read_f64_all(g_orb, "extended_prim_coeffs_re", NULL, NULL, &n_ec);
        if (aimh5_h5_get_i32_scalar(g_orb, "extended_mo_count", &n_ext) && n_ext > 0 && ec &&
            n_ec == (size_t)n_ext * (size_t)n_prim) {
            aimh5_sbuf_printf(&sb, "<Extended MO Count>\n %d\n</Extended MO Count>\n", (int)n_ext);
            aimh5_sbuf_printf(&sb, "<Extended MO Primitive Coefficients>\n");
            for (int32_t im = 0; im < n_ext; ++im) {
                aimh5_sbuf_printf(&sb, "<MO Number>\n %d\n</MO Number>\n", (int)(im + 1));
                const double *row = ec + (size_t)im * (size_t)n_prim;
                for (int32_t ip = 0; ip < n_prim; ++ip) {
                    aimh5_sbuf_printf(&sb, " %.17e%s", row[ip], (ip % 5 == 4 || ip + 1 == n_prim) ? "\n" : "");
                }
            }
            aimh5_sbuf_printf(&sb, "</Extended MO Primitive Coefficients>\n");
        }
        free(ec);
    }
    if (!is_4c && g_rdm >= 0) {
        hid_t gss = aimh5_h5_group_open_opt(g_rdm, "state_specific_1rdm");
        if (gss >= 0) {
            int32_t nblk = 0, dim = 0;
            (void)aimh5_h5_get_i32_scalar(gss, "block_count", &nblk);
            (void)aimh5_h5_get_i32_scalar(gss, "dimension", &dim);
            size_t ns = 0, nk = 0, kstr = 0, nm = 0;
            int32_t *st_idx = aimh5_h5_read_i32_all(gss, "state_index", NULL, NULL, &ns);
            char *kinds = aimh5_h5_read_str_arr(gss, "kind", &nk, &kstr);
            double *mats = aimh5_h5_read_f64_all(gss, "matrices", NULL, NULL, &nm);
            if (nblk > 0 && dim > 0 && st_idx && kinds && mats &&
                ns == (size_t)nblk && nk == (size_t)nblk && nm == (size_t)nblk * (size_t)dim * (size_t)dim) {
                aimh5_sbuf_printf(&sb, "<State Specific 1-RDMs>\n");
                size_t n2 = (size_t)dim * (size_t)dim;
                for (int32_t b = 0; b < nblk; ++b) {
                    aimh5_sbuf_printf(&sb, "<RDM Block>\n %d %s\n",
                                      (int)(st_idx[b] + idx_shift), kinds + (size_t)b * kstr);
                    const double *m = mats + (size_t)b * n2;
                    for (size_t i = 0; i < n2; ++i) {
                        aimh5_sbuf_printf(&sb, " %.17e%s", m[i], (i % 5u == 4u || i + 1u == n2) ? "\n" : "");
                    }
                    aimh5_sbuf_printf(&sb, "</RDM Block>\n");
                }
                aimh5_sbuf_printf(&sb, "</State Specific 1-RDMs>\n");
            }
            free(st_idx); free(kinds); free(mats);
            H5Gclose(gss);
        }

        hid_t ga2 = aimh5_h5_group_open_opt(g_rdm, "active_2rdm");
        if (ga2 >= 0) {
            int32_t n_act = 0, nblk = 0;
            (void)aimh5_h5_get_i32_scalar(ga2, "n_active", &n_act);
            (void)aimh5_h5_get_i32_scalar(ga2, "block_count", &nblk);
            aimh5_sbuf_printf(&sb, "<Active 2-RDMs>\n %d\n", (int)n_act);
            if (n_act > 0) {
                size_t na_sz = 0, ns_sz = 0, nt_sz = 0;
                int32_t *aidx = aimh5_h5_read_i32_all(ga2, "active_mo_indices", NULL, NULL, &na_sz);
                int32_t *st_idx = aimh5_h5_read_i32_all(ga2, "state_index", NULL, NULL, &ns_sz);
                double *tens = aimh5_h5_read_f64_all(ga2, "tensors", NULL, NULL, &nt_sz);
                size_t n4 = (size_t)n_act * (size_t)n_act * (size_t)n_act * (size_t)n_act;
                if (aidx && na_sz == (size_t)n_act) {
                    for (size_t u = 0; u < na_sz; ++u) {
                        aimh5_sbuf_printf(&sb, " %d%s", (int)(aidx[u] + idx_shift), (u + 1u == na_sz) ? "\n" : "");
                    }
                }
                if (nblk > 0 && st_idx && tens && ns_sz == (size_t)nblk && nt_sz == (size_t)nblk * n4) {
                    for (int32_t b = 0; b < nblk; ++b) {
                        aimh5_sbuf_printf(&sb, "<2RDM Block>\n %d\n", (int)(st_idx[b] + idx_shift));
                        const double *t = tens + (size_t)b * n4;
                        for (size_t i = 0; i < n4; ++i) {
                            aimh5_sbuf_printf(&sb, " %.17e%s", t[i], (i % 5u == 4u || i + 1u == n4) ? "\n" : "");
                        }
                        aimh5_sbuf_printf(&sb, "</2RDM Block>\n");
                    }
                }
                free(aidx); free(st_idx); free(tens);
            }
            aimh5_sbuf_printf(&sb, "</Active 2-RDMs>\n");
            H5Gclose(ga2);
        }
    }

    aimh5_emit_fields_to_sbuf(&sb, g_fld);
    if (g_mc >= 0) {
        if (!aimh5_emit_multicomp_to_sbuf(&sb, g_mc)) ok = 0;
    }

    /* Four-component sections */
    if (ok && is_4c) {
        aimh5_sbuf_printf(&sb, "<Relativistic 4c and X2C Spinor Blocks>\n");
        char ham[64] = "DIRAC-COULOMB";
        if (g_sys >= 0) (void)aimh5_h5_get_str_scalar(g_sys, "relativistic_hamiltonian", ham, sizeof(ham));
        aimh5_sbuf_printf(&sb, "<Relativistic Hamiltonian>\n %s\n</Relativistic Hamiltonian>\n", ham);
        aimh5_sbuf_printf(&sb, "<Speed of Light au>\n %.17e\n</Speed of Light au>\n", c_au);
        if (g_geom >= 0) {
            char nmod[64] = {0};
            if (aimh5_h5_get_str_scalar(g_geom, "nuclear_charge_model", nmod, sizeof(nmod))) {
                aimh5_sbuf_printf(&sb, "<Nuclear Charge Distribution>\n %s\n</Nuclear Charge Distribution>\n", nmod);
            }
            size_t ng = 0;
            double *gnu = aimh5_h5_read_f64_all(g_geom, "nuclear_gaussian_exponents", NULL, NULL, &ng);
            if (gnu && ng == (size_t)n_atoms) aimh5_emit_real_list(&sb, "Nuclear Gaussian Exponents", ng, gnu);
            free(gnu);
        }

        int32_t n_prim_s = 0, *sc1 = NULL, *st = NULL, *slxyz = NULL;
        double *se = NULL;
        if (g_bas >= 0 && aimh5_h5_link_exists(g_bas, "electronic_small")) {
            if (!aimh5_synth_unrolled_prims(g_bas, "electronic_small", idx_base, &n_prim_s, &sc1, &st, &slxyz, &se, NULL)) {
                ok = 0;
            }
        }
        aimh5_sbuf_printf(&sb, "<Small Component Primitive Count>\n %d\n</Small Component Primitive Count>\n", (int)n_prim_s);
        if (ok && n_prim_s > 0) {
            aimh5_emit_int_list(&sb, "Small Component Primitive Centers", (size_t)n_prim_s, sc1);
            aimh5_emit_int_list(&sb, "Small Component Primitive Types", (size_t)n_prim_s, st);
            aimh5_emit_real_list(&sb, "Small Component Primitive Exponents", (size_t)n_prim_s, se);
            aimh5_emit_lxyz_list(&sb, "Small Component Primitive Exponents Lx Ly Lz", (size_t)n_prim_s, slxyz);
        }
        free(sc1); free(st); free(slxyz); free(se);

        if (ok && g_orb >= 0) {
            int32_t n_spinors = 0, n_kp = 0;
            (void)aimh5_h5_get_i32_scalar(g_orb, "n_spinors", &n_spinors);
            (void)aimh5_h5_get_i32_scalar(g_orb, "n_kramers_pairs", &n_kp);
            if (n_kp <= 0 && n_spinors > 0) n_kp = n_spinors / 2;
            aimh5_sbuf_printf(&sb, "<Kramers Spinor Count>\n %d\n</Kramers Spinor Count>\n", (int)n_spinors);
            aimh5_sbuf_printf(&sb, "<Kramers Pair Spinor Count>\n %d\n</Kramers Pair Spinor Count>\n", (int)n_kp);
            hid_t gspb = aimh5_h5_group_open_opt(g_orb, "spinor_basis");
            if (gspb >= 0 && n_spinors > 0) {
                size_t n1 = 0, n2 = 0, n3 = 0, n4 = 0, n5 = 0, nla = 0, nsa = 0;
                int32_t *pi = aimh5_h5_read_i32_all(gspb, "pair_index", NULL, NULL, &n1);
                int32_t *kp = aimh5_h5_read_i32_all(gspb, "kramers_partner", NULL, NULL, &n2);
                double *se_v = aimh5_h5_read_f64_all(gspb, "energies_hartree", NULL, NULL, &n3);
                double *so_v = aimh5_h5_read_f64_all(gspb, "occupations", NULL, NULL, &n4);
                int32_t *sc_v = aimh5_h5_read_i32_all(gspb, "shell_class", NULL, NULL, &n5);
                double *lab = aimh5_h5_read_f64_all(gspb, "large_alpha_beta_re_im", NULL, NULL, &nla);
                double *sab = (n_prim_s > 0) ? aimh5_h5_read_f64_all(gspb, "small_alpha_beta_re_im", NULL, NULL, &nsa) : NULL;
                if (lab && nla == (size_t)n_spinors * (size_t)n_prim * 4u &&
                    (n_prim_s == 0 || (sab && nsa == (size_t)n_spinors * (size_t)n_prim_s * 4u))) {
                    aimh5_sbuf_printf(&sb, "<Quaternion Kramers Spinor Basis>\n");
                    for (int32_t s = 0; s < n_spinors; ++s) {
                        int32_t pi1 = (pi && n1 == (size_t)n_spinors) ? (pi[s] + idx_shift) : (s / 2 + 1);
                        int32_t kp1 = (kp && n2 == (size_t)n_spinors) ? kp[s] : ((s % 2 == 0) ? 1 : -1);
                        double ev = (se_v && n3 == (size_t)n_spinors) ? se_v[s] : 0.0;
                        double ov = (so_v && n4 == (size_t)n_spinors) ? so_v[s] : 0.0;
                        int32_t scv = (sc_v && n5 == (size_t)n_spinors) ? sc_v[s] : 0;
                        aimh5_sbuf_printf(&sb, "<Spinor Number>\n %d\n</Spinor Number>\n", (int)(s + 1));
                        aimh5_sbuf_printf(&sb, " %d %d %.17e %.17e %d\n", (int)pi1, (int)kp1, ev, ov, (int)scv);
                        aimh5_sbuf_printf(&sb, "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n");
                        const double *sl = lab + (size_t)s * (size_t)n_prim * 4u;
                        for (int32_t i = 0; i < n_prim; ++i) {
                            aimh5_sbuf_printf(&sb, " %.17e %.17e %.17e %.17e\n",
                                              sl[4 * i + 0], sl[4 * i + 1], sl[4 * i + 2], sl[4 * i + 3]);
                        }
                        aimh5_sbuf_printf(&sb, "</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n");
                        if (n_prim_s > 0 && sab) {
                            aimh5_sbuf_printf(&sb, "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n");
                            const double *ss = sab + (size_t)s * (size_t)n_prim_s * 4u;
                            for (int32_t i = 0; i < n_prim_s; ++i) {
                                aimh5_sbuf_printf(&sb, " %.17e %.17e %.17e %.17e\n",
                                                  ss[4 * i + 0], ss[4 * i + 1], ss[4 * i + 2], ss[4 * i + 3]);
                            }
                            aimh5_sbuf_printf(&sb, "</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n");
                        }
                    }
                    aimh5_sbuf_printf(&sb, "</Quaternion Kramers Spinor Basis>\n");
                } else {
                    ok = 0;
                }
                free(pi); free(kp); free(se_v); free(so_v); free(sc_v); free(lab); free(sab);
            } else {
                ok = 0;
            }
            if (gspb >= 0) H5Gclose(gspb);
        }

        if (ok && g_rdm >= 0) {
            static const struct { const char *ds; const char *tag; } ptags[] = {
                { "kr_sa_gasscf_convergence_wfx", "KR-SA-GASSCF Convergence" },
                { "gas_subspace_wfx", "GAS Subspace Specification" },
                { "state_ensemble_wfx", "State Ensemble Metadata" },
                { "cosci_trdm_provenance_wfx", "COSCI TRDM Density Provenance" }
            };
            for (size_t it = 0; it < sizeof(ptags) / sizeof(ptags[0]); ++it) {
                if (aimh5_h5_link_exists(g_rdm, ptags[it].ds)) {
                    size_t nl = 0;
                    uint8_t *raw = aimh5_h5_read_u8_all(g_rdm, ptags[it].ds, &nl);
                    if (raw && nl > 0) {
                        aimh5_sbuf_printf(&sb, "<%s>\n", ptags[it].tag);
                        aimh5_sbuf_append_n(&sb, (const char *)raw, nl);
                        aimh5_sbuf_printf(&sb, "\n</%s>\n", ptags[it].tag);
                    }
                    free(raw);
                }
            }

            hid_t gk1 = aimh5_h5_group_open_opt(g_rdm, "kramers_1rdm");
            if (gk1 >= 0) {
                int32_t nblk = 0;
                (void)aimh5_h5_get_i32_scalar(gk1, "block_count", &nblk);
                size_t ns = 0, nk = 0, kstr = 0, nd = 0, nr = 0, ni = 0;
                int32_t *st_idx = aimh5_h5_read_i32_all(gk1, "state_index", NULL, NULL, &ns);
                char *kinds = aimh5_h5_read_str_arr(gk1, "kind", &nk, &kstr);
                int32_t *dims = aimh5_h5_read_i32_all(gk1, "dimension", NULL, NULL, &nd);
                double *re = aimh5_h5_read_f64_all(gk1, "re", NULL, NULL, &nr);
                double *im = aimh5_h5_read_f64_all(gk1, "im", NULL, NULL, &ni);
                if (nblk > 0 && st_idx && kinds && dims && re && im && ns == (size_t)nblk && nk == (size_t)nblk) {
                    size_t off = 0;
                    aimh5_sbuf_printf(&sb, "<Kramers State Specific Spinor 1-RDMs>\n");
                    for (int32_t b = 0; b < nblk; ++b) {
                        int32_t d = dims[b];
                        size_t n2 = (size_t)d * (size_t)d;
                        if (off + n2 > nr || off + n2 > ni) { ok = 0; break; }
                        aimh5_sbuf_printf(&sb, "<KRDM Block>\n %d %s %d\n",
                                          (int)(st_idx[b] + idx_shift), kinds + (size_t)b * kstr, (int)d);
                        aimh5_emit_real_list(&sb, "Real Part", n2, re + off);
                        aimh5_emit_real_list(&sb, "Imag Part", n2, im + off);
                        aimh5_sbuf_printf(&sb, "</KRDM Block>\n");
                        off += n2;
                    }
                    aimh5_sbuf_printf(&sb, "</Kramers State Specific Spinor 1-RDMs>\n");
                }
                free(st_idx); free(kinds); free(dims); free(re); free(im);
                H5Gclose(gk1);
            }

            if (ok && aimh5_h5_link_exists(g_rdm, "kramers_transition_1rdm_wfx")) {
                size_t nl = 0;
                uint8_t *raw = aimh5_h5_read_u8_all(g_rdm, "kramers_transition_1rdm_wfx", &nl);
                if (raw && nl > 0) {
                    aimh5_sbuf_printf(&sb, "<Kramers Transition Spinor 1-RDMs>\n");
                    aimh5_sbuf_append_n(&sb, (const char *)raw, nl);
                    aimh5_sbuf_printf(&sb, "\n</Kramers Transition Spinor 1-RDMs>\n");
                }
                free(raw);
            }

            hid_t gk2 = aimh5_h5_group_open_opt(g_rdm, "kramers_active_2rdm");
            if (ok && gk2 >= 0) {
                int32_t n_roots = 0, n_act = 0, n_sp_h = 0, nblk = 0;
                (void)aimh5_h5_get_i32_scalar(gk2, "n_roots", &n_roots);
                (void)aimh5_h5_get_i32_scalar(gk2, "n_active", &n_act);
                (void)aimh5_h5_get_i32_scalar(gk2, "n_spinors", &n_sp_h);
                (void)aimh5_h5_get_i32_scalar(gk2, "block_count", &nblk);
                if (n_act > 0 && nblk > 0) {
                    size_t nm = 0, ns = 0, nk = 0, kstr = 0, nr = 0, ni = 0;
                    int32_t *amap = aimh5_h5_read_i32_all(gk2, "active_spinor_map", NULL, NULL, &nm);
                    int32_t *st_idx = aimh5_h5_read_i32_all(gk2, "state_index", NULL, NULL, &ns);
                    char *kinds = aimh5_h5_read_str_arr(gk2, "kind", &nk, &kstr);
                    double *kre = aimh5_h5_read_f64_all(gk2, "re", NULL, NULL, &nr);
                    double *kim = aimh5_h5_read_f64_all(gk2, "im", NULL, NULL, &ni);
                    size_t n4 = (size_t)n_act * (size_t)n_act * (size_t)n_act * (size_t)n_act;
                    if (amap && st_idx && kinds && kre && kim && nm == (size_t)n_act &&
                        ns == (size_t)nblk && nk == (size_t)nblk && nr == (size_t)nblk * n4 && ni == (size_t)nblk * n4) {
                        aimh5_sbuf_printf(&sb, "<Kramers State Specific Active 2-RDMs>\n %d %d %d\n",
                                          (int)n_roots, (int)n_act, (int)n_sp_h);
                        aimh5_sbuf_printf(&sb, "<Active Spinor Map>\n");
                        for (int32_t u = 0; u < n_act; ++u) {
                            aimh5_sbuf_printf(&sb, " %d%s", (int)(amap[u] + idx_shift), (u + 1 == n_act) ? "\n" : "");
                        }
                        aimh5_sbuf_printf(&sb, "</Active Spinor Map>\n");
                        for (int32_t b = 0; b < nblk; ++b) {
                            aimh5_sbuf_printf(&sb, "<K2RDM Block>\n %d %s %d\n",
                                              (int)(st_idx[b] + idx_shift), kinds + (size_t)b * kstr, (int)n_act);
                            aimh5_emit_real_list(&sb, "Real Part", n4, kre + (size_t)b * n4);
                            aimh5_emit_real_list(&sb, "Imag Part", n4, kim + (size_t)b * n4);
                            aimh5_sbuf_printf(&sb, "</K2RDM Block>\n");
                        }
                        aimh5_sbuf_printf(&sb, "</Kramers State Specific Active 2-RDMs>\n");
                    } else {
                        ok = 0;
                    }
                    free(amap); free(st_idx); free(kinds); free(kre); free(kim);
                }
                H5Gclose(gk2);
            }
        }
        aimh5_sbuf_printf(&sb, "</Relativistic 4c and X2C Spinor Blocks>\n");
    }

    free(Z); free(xyz); free(atn); free(ctr1); free(ptyp); free(plxyz); free(pexp);
    free(occ); free(coef_re); free(coef_im); free(ene);

done_synth:
    if (g_mc   >= 0) H5Gclose(g_mc);
    if (g_fld  >= 0) H5Gclose(g_fld);
    if (g_rdm  >= 0) H5Gclose(g_rdm);
    if (g_orb  >= 0) H5Gclose(g_orb);
    if (g_bas  >= 0) H5Gclose(g_bas);
    if (g_sys  >= 0) H5Gclose(g_sys);
    if (g_geom >= 0) H5Gclose(g_geom);
    if (close_mol && mol >= 0 && mol != fid) H5Gclose(mol);
    H5Fclose(fid);
    aimh5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();

    if (ok && include_aim_results) {
        ok = aimh5_append_aim_results_to_sbuf(h5_path, &sb);
    }
    if (ok) {
        aimh5_sbuf_printf(&sb, "<End of WFX File>\n");
    }

    if (!ok || sb.oom || !sb.data) {
        aimh5_sbuf_free(&sb);
        if (status_out) *status_out = AIM_ERR_PARSE;
        return NULL;
    }
    if (len_out) *len_out = sb.len;
    return sb.data;
}

AIM_INTERNAL char *aim_h5_read_as_wfx_buf(const char *h5_path, size_t *len_out, int32_t *status_out)
{
    return aimh5_read_as_wfx_buf_ex(h5_path, 0, len_out, status_out);
}

static size_t aimh5_strip_existing_aim_blocks(char *buf, size_t len)
{
    static const char *const strip_tags[] = {
        "AIM Results Summary", "AIM Critical Points", "AIM Atomic Basins",
        "AIM IQA", "AIM Approximate Density Summary", "AIM Persistence Peaks",
        "AIM Traced Paths", "End of WFX File"
    };
    size_t cur_len = len;
    for (size_t t = 0; t < sizeof(strip_tags) / sizeof(strip_tags[0]); ++t) {
        char open[64], close[64];
        (void)snprintf(open, sizeof(open), "<%s>", strip_tags[t]);
        (void)snprintf(close, sizeof(close), "</%s>", strip_tags[t]);
        size_t olen = strlen(open), clen = strlen(close);
        for (;;) {
            char *p = strstr(buf, open);
            if (!p) break;
            char *cut_end = NULL;
            if (strcmp(strip_tags[t], "End of WFX File") == 0) {
                cut_end = p + olen;
                while (*cut_end == '\r' || *cut_end == '\n' || *cut_end == ' ' || *cut_end == '\t') ++cut_end;
            } else {
                char *c = strstr(p + olen, close);
                if (!c) {
                    cut_end = p + olen;
                } else {
                    cut_end = c + clen;
                    while (*cut_end == '\r' || *cut_end == '\n') ++cut_end;
                }
            }
            size_t tail_len = strlen(cut_end);
            memmove(p, cut_end, tail_len + 1u);
            cur_len = (size_t)(p - buf) + tail_len;
        }
    }
    while (cur_len > 0 && (buf[cur_len - 1u] == '\r' || buf[cur_len - 1u] == '\n' ||
                           buf[cur_len - 1u] == ' ' || buf[cur_len - 1u] == '\t')) {
        --cur_len;
        buf[cur_len] = '\0';
    }
    return cur_len;
}

int32_t aim_wfx_augment_from_h5(
    const char *in_wfx_path, const char *h5_path, const char *out_wfx_path)
{
    if (!in_wfx_path || !*in_wfx_path || !h5_path || !*h5_path || !out_wfx_path || !*out_wfx_path) {
        return AIM_ERR_ARG;
    }
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;

    size_t raw_len = 0;
    int32_t rc = AIM_OK;
    char *raw_buf = aim_wfx_read_raw_file_buf(in_wfx_path, &raw_len, &rc);
    if (!raw_buf) return rc != AIM_OK ? rc : AIM_ERR_IO;

    size_t base_len = aimh5_strip_existing_aim_blocks(raw_buf, raw_len);
    aimh5_sbuf sb = {NULL, 0, 0, 0};
    aimh5_sbuf_append_n(&sb, raw_buf, base_len);
    free(raw_buf);
    if (base_len > 0) aimh5_sbuf_printf(&sb, "\n");
    int ok = aimh5_append_aim_results_to_sbuf(h5_path, &sb);
    aimh5_sbuf_printf(&sb, "<End of WFX File>\n");
    if (!ok || sb.oom || !sb.data) {
        aimh5_sbuf_free(&sb);
        return AIM_ERR_NOMEM;
    }

    char tmp_path[1400];
    int pn = snprintf(tmp_path, sizeof(tmp_path), "%s.tmp.%d", out_wfx_path, aimh5_pid());
    if (pn < 0 || (size_t)pn >= sizeof(tmp_path)) {
        aimh5_sbuf_free(&sb);
        return AIM_ERR_RANGE;
    }
    FILE *fp = fopen(tmp_path, "wb");
    if (!fp) {
        aimh5_sbuf_free(&sb);
        return AIM_ERR_IO;
    }
    size_t nw = fwrite(sb.data, 1, sb.len, fp);
    int ferr = ferror(fp);
    fclose(fp);
    size_t want_len = sb.len;
    aimh5_sbuf_free(&sb);
    if (ferr || nw != want_len || rename(tmp_path, out_wfx_path) != 0) {
        (void)remove(tmp_path);
        return AIM_ERR_IO;
    }
    return AIM_OK;
}

int32_t aim_h5_to_wfx(const char *h5_path, const char *wfx_path)
{
    if (!h5_path || !*h5_path || !wfx_path || !*wfx_path) return AIM_ERR_ARG;
    size_t len = 0;
    int32_t rc = AIM_OK;
    char *buf = aimh5_read_as_wfx_buf_ex(h5_path, 1, &len, &rc);
    if (!buf) return rc != AIM_OK ? rc : AIM_ERR_IO;
    FILE *fp = fopen(wfx_path, "wb");
    if (!fp) {
        free(buf);
        return AIM_ERR_IO;
    }
    size_t nw = fwrite(buf, 1, len, fp);
    int err = ferror(fp);
    fclose(fp);
    free(buf);
    return (!err && nw == len) ? AIM_OK : AIM_ERR_IO;
}

int32_t aim_h5_extract_molecule_wfx(
    const char *h5_path, const char *mol_id, const char *wfx_out_path)
{
    if (!h5_path || !*h5_path || !mol_id || !*mol_id || !wfx_out_path || !*wfx_out_path) return AIM_ERR_ARG;
    for (const char *p = mol_id; *p; ++p) {
        unsigned char c = (unsigned char)*p;
        if (c == '/' || c == '\\' || c == '#' || c < 0x20) return AIM_ERR_ARG;
    }
    char spec[1400];
    int n = snprintf(spec, sizeof(spec), "%s#%s", h5_path, mol_id);
    if (n < 0 || (size_t)n >= sizeof(spec)) return AIM_ERR_RANGE;
    return aim_h5_to_wfx(spec, wfx_out_path);
}

aim_wfn *aim_h5_load_molecule(
    const char *h5_path, const char *mol_id, double *ortho_err_out, int32_t *status_out)
{
    if (!h5_path || !*h5_path || !mol_id || !*mol_id) {
        if (status_out) *status_out = AIM_ERR_ARG;
        return NULL;
    }
    for (const char *p = mol_id; *p; ++p) {
        unsigned char c = (unsigned char)*p;
        if (c == '/' || c == '\\' || c == '#' || c < 0x20) {
            if (status_out) *status_out = AIM_ERR_ARG;
            return NULL;
        }
    }
    char spec[1400];
    int n = snprintf(spec, sizeof(spec), "%s#%s", h5_path, mol_id);
    if (n < 0 || (size_t)n >= sizeof(spec)) {
        if (status_out) *status_out = AIM_ERR_RANGE;
        return NULL;
    }
    return aim_wfn_load_file(spec, NULL, ortho_err_out, NULL, status_out);
}

#endif /* AIM_HAVE_HDF5 */
