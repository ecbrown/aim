/*
 * test_wfn_formats.c -- Wavefunction formats: the Keith primitive types 1 to 84 (s to i) and the
 * reverse-lexicographic order of the h and i shells; Wide-WFN and AIM-WFX-3.0 round trips of the H2+ model;
 * automatic repair of a third-party lexicographic d-shell order; and raw primitives in memory against the GTO
 * density.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "../src/aim_internal.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Both writers must check representability before touching the destination. */
static int refused_without_overwrite(const aim_wfn *wfn, const char *path,
                                     int32_t (*writer)(const aim_wfn *, const char *))
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    int ok = fputc('Q', fp) != EOF;
    if (fclose(fp) != 0) ok = 0;
    if (ok) ok = writer(wfn, path) == AIM_ERR_UNSUPPORTED;
    fp = fopen(path, "rb");
    if (!fp) return 0;
    if (fgetc(fp) != 'Q' || fgetc(fp) != EOF || ferror(fp)) ok = 0;
    fclose(fp);
    remove(path);
    return ok;
}

static int test_primitive_identity(void)
{
    const char *wfx = AIM_BINARY_DIR "/test_primitive_identity.wfx";
    const char *wide = AIM_BINARY_DIR "/test_primitive_identity.wwfn";
    const double z = 1.0, origin[3] = {0.0, 0.0, 0.0}, occ[2] = {1.0, 0.0};
    const int32_t center[5] = {0}, lxyz[15] = {0,0,0, 0,0,0, 7,0,0, 0,7,0, 0,0,8};
    const double exps[5] = {1.0, nextafter(1.0, 2.0), 0.8, 0.8, 0.8};
    const double norm = pow(2.0 / AIM_PI, 0.75);
    const double coeff[10] = {0.25*norm, 0.75*norm, 0.0, 0.0, 0.0,
                              0.0, 0.0, 0.25, -0.5, 0.125};
    int32_t status = AIM_OK;
    aim_wfn *source = aim_wfn_create_raw_prims(1, &z, origin, 5, center, NULL, lxyz, exps,
                                               2, occ, coeff, NULL, 0, NULL, NULL, &status);
    int ok = source && status == AIM_OK && aim_wfn_write_wfx3(source, wfx) == AIM_OK;
    aim_wfn *copy = ok ? aim_wfn_load_wfx(wfx, &status) : NULL;
    ok = copy && status == AIM_OK && copy->nao == 5 && copy->n_no == 2 && copy->no_occ[1] == 0.0;
    for (int k = 0; ok && k < 5; ++k) {
        int j = 0;
        while (j < 5 && (copy->terms[j].alpha != exps[k] ||
                         memcmp(copy->terms[j].exp_xyz, lxyz + 3*k, 3*sizeof(*lxyz)) != 0)) ++j;
        ok = j < 5 && fabs(copy->no_C[j] - coeff[k]) < 1e-15 && copy->no_C[5+j] == coeff[5+k];
    }
    if (ok) ok = refused_without_overwrite(source, wide, aim_wfn_write_wide_wfn);
    aim_wfn_destroy(source);
    aim_wfn_destroy(copy);
    remove(wfx);
    return ok;
}

static int test_sparse_complex_frames(const char *base_path)
{
    const char *path = AIM_BINARY_DIR "/test_sparse_complex_frames.wfx";
    FILE *in = fopen(base_path, "rb");
    if (!in) return 0;
    FILE *out = fopen(path, "wb");
    if (!out) { fclose(in); return 0; }
    char line[256];
    int found_end = 0;
    while (fgets(line, sizeof(line), in)) {
        if (strstr(line, "<End of WFX File>")) { found_end = 1; break; }
        fputs(line, out);
    }
    fclose(in);
    fputs("<Time-Dependent Wavefunction Frames>\n"
          "<Frame>\n<Time>\n 0.0\n</Time>\n</Frame>\n"
          "<Frame>\n<Molecular Orbital Primitive Coefficients>\n<MO Number>\n 1\n</MO Number>\n"
          " 0.3 -0.4\n</Molecular Orbital Primitive Coefficients>\n</Frame>\n"
          "</Time-Dependent Wavefunction Frames>\n<End of WFX File>\n", out);
    int ok = found_end && !ferror(out);
    if (fclose(out) != 0) ok = 0;
    aim_wfn *first = ok ? aim_wfx_load_frame(path, 0, NULL, NULL) : NULL;
    aim_wfn *second = ok ? aim_wfx_load_frame(path, 1, NULL, NULL) : NULL;
    ok = first && first->mo_C_im && second && !second->mo_C_im && second->nao == 2 &&
         second->no_C[0] == 0.3 && second->no_C[1] == -0.4;
    aim_wfn_destroy(first);
    aim_wfn_destroy(second);
    remove(path);
    return ok;
}

int main(void)
{
    /* 1. Keith 1..84 (s..i) bijection & high-shell reverse-lexicographic switch */
    for (int32_t t = 1; t <= 84; ++t) {
        int32_t lxyz[3] = {-1, -1, -1};
        if (aim_keith_type_to_lxyz(t, lxyz) != AIM_OK) return 1;
        if (aim_lxyz_to_keith_type(lxyz[0], lxyz[1], lxyz[2]) != t) {
            fprintf(stderr, "FAIL: Keith type roundtrip failed at t=%d\n", (int)t);
            return 1;
        }
    }
    int32_t h_first[3], h_last[3], i_first[3], i_last[3];
    aim_keith_type_to_lxyz(36, h_first);
    aim_keith_type_to_lxyz(56, h_last);
    aim_keith_type_to_lxyz(57, i_first);
    aim_keith_type_to_lxyz(84, i_last);
    if (h_first[2] != 5 || h_last[0] != 5 || i_first[2] != 6 || i_last[0] != 6) {
        fprintf(stderr, "FAIL: Keith reverse-lexicographic h/i boundary check failed\n");
        return 1;
    }
    if (!test_primitive_identity()) {
        fprintf(stderr, "FAIL: adjacent Gaussian exponents or unoccupied high-l primitives lost in export\n");
        return 1;
    }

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

    /* Test Wide-WFN & AIM-WFX-3.0 roundtrip + automatic MO overlap verification */
    char wwfn_path[1024], wfx3_path[1024];
    snprintf(wwfn_path, sizeof(wwfn_path), "%s/test_h2p.wwfn", AIM_BINARY_DIR);
    snprintf(wfx3_path, sizeof(wfx3_path), "%s/test_h2p_v3.wfx", AIM_BINARY_DIR);
    if (aim_wfn_write_wide_wfn(wfn_h, wwfn_path) != AIM_OK ||
        aim_wfn_write_wfx3(wfn_h, wfx3_path) != AIM_OK) {
        return 1;
    }
    int32_t fmt_w = 0, fmt_x = 0, rep_w = 0, st_w = 0, st_x = 0;
    double oerr_w = 1.0, oerr_x = 1.0;
    aim_wfn *w_wide = aim_wfn_load_file(wwfn_path, &fmt_w, &oerr_w, &rep_w, &st_w);
    aim_wfn *w_wfx3 = aim_wfn_load_file(wfx3_path, &fmt_x, &oerr_x, NULL,   &st_x);
    if (!w_wide || !w_wfx3 || fmt_w != AIM_FMT_WIDE_WFN || fmt_x != AIM_FMT_WFX_3_0 ||
        oerr_w > 1e-13 || oerr_x > 1e-13) {
        fprintf(stderr, "FAIL: Wide-WFN / AIM-WFX-3.0 roundtrip failed (fmt=%d,%d oerr=%.2e,%.2e)\n",
                (int)fmt_w, (int)fmt_x, oerr_w, oerr_x);
        return 1;
    }
    const double probe[3] = {0.1, -0.2, 0.7};
    double r_orig = 0.0, r_wide = 0.0, r_wfx3 = 0.0;
    aim_eval_density_batch(ctx, wfn_h,  1, probe, 0, 0, &r_orig, NULL, NULL, NULL, NULL, NULL);
    aim_eval_density_batch(ctx, w_wide, 1, probe, 0, 0, &r_wide, NULL, NULL, NULL, NULL, NULL);
    aim_eval_density_batch(ctx, w_wfx3, 1, probe, 0, 0, &r_wfx3, NULL, NULL, NULL, NULL, NULL);
    if (fabs(r_orig - r_wide) > 1e-13 || fabs(r_orig - r_wfx3) > 1e-13) return 1;
    aim_wfn_destroy(w_wide);
    aim_wfn_destroy(w_wfx3);

    /* Test automatic third-party lexicographic d-shell permutation detection & repair!
     * Suppose an external program wrote MO coeffs in lexicographic d-order (xx, xy, xz, yy, yz, zz)
     * across two bonded centers (so off-center <xx_A | xy_B> != <yy_A | xy_B> breaks C S C^T == I
     * whenever the shell is mislabelled as Keith axis-first 5..10 = xx, yy, zz, xy, xz, yz)! */
    {
        char mis_path[1024];
        snprintf(mis_path, sizeof(mis_path), "%s/test_misordered_d.wfx", AIM_BINARY_DIR);
        double al_d = 0.8;
        /* Construct an exact normalized MO over 12 lexicographic d-primitives on 2 centers at (0,0,0) and (0.7, 0.5, 1.1) */
        const double dxyz[6] = {0.0, 0.0, 0.0,  0.7, 0.5, 1.1};
        const double dZ[2]   = {6.0, 6.0};
        const int32_t dsh_a[2] = {0, 1}, dsh_l[2] = {2, 2}, dsh_n[2] = {1, 1};
        const double dexps[2] = {al_d, al_d}, dcfs[2] = {1.0, 1.0};
        /* Note: aim_wfn_create_gto(..., cart=1) builds AOs in EXACT lexicographic order (xx, xy, xz, yy, yz, zz)! */
        double raw_c[12] = {0.35, -0.22, 0.18, 0.41, -0.15, 0.27,  0.29, 0.31, -0.19, -0.24, 0.33, 0.14};
        aim_wfn *w_lex = aim_wfn_create_gto(2, dZ, dxyz, 2, dsh_a, dsh_l, dsh_n, dexps, dcfs, 1, 1, 1, occ1, raw_c);
        double S12d[144];
        aim_md_int1e(w_lex, S12d, NULL, NULL);
        double norm_sq = 0.0;
        for (int i = 0; i < 12; ++i)
            for (int j = 0; j < 12; ++j)
                norm_sq += raw_c[i] * S12d[12 * i + j] * raw_c[j];
        for (int i = 0; i < 12; ++i) raw_c[i] /= sqrt(norm_sq);

        /* Convert normalized Cart AO coeffs to unnormalized raw primitive coeffs in LEXICOGRAPHIC order,
         * but mislabel <Primitive Types> as 5 6 7 8 9 10! */
        double n_diag = pow(2.0 * al_d / 3.14159265358979323846, 0.75) * (4.0 * al_d / sqrt(3.0));
        double n_off  = pow(2.0 * al_d / 3.14159265358979323846, 0.75) * (4.0 * al_d);
        const double lex_norms[6] = {n_diag, n_off, n_off, n_diag, n_off, n_diag};
        FILE *fm = fopen(mis_path, "wb");
        fprintf(fm,
            "<Title>\n Third-party lexicographic d-shell test\n</Title>\n"
            "<Number of Nuclei>\n 2\n</Number of Nuclei>\n"
            "<Number of Primitives>\n 12\n</Number of Primitives>\n"
            "<Number of Occupied Molecular Orbitals>\n 1\n</Number of Occupied Molecular Orbitals>\n"
            "<Nuclear Charges>\n 6.0 6.0\n</Nuclear Charges>\n"
            "<Nuclear Cartesian Coordinates>\n 0.0 0.0 0.0\n 0.7 0.5 1.1\n</Nuclear Cartesian Coordinates>\n"
            "<Primitive Centers>\n 1 1 1 1 1 1  2 2 2 2 2 2\n</Primitive Centers>\n"
            "<Primitive Types>\n 5 6 7 8 9 10  5 6 7 8 9 10\n</Primitive Types>\n"
            "<Primitive Exponents>\n %.12f %.12f %.12f %.12f %.12f %.12f %.12f %.12f %.12f %.12f %.12f %.12f\n</Primitive Exponents>\n"
            "<Molecular Orbital Occupation Numbers>\n 1.0\n</Molecular Orbital Occupation Numbers>\n"
            "<Molecular Orbital Primitive Coefficients>\n<MO Number>\n 1\n</MO Number>\n",
            al_d, al_d, al_d, al_d, al_d, al_d, al_d, al_d, al_d, al_d, al_d, al_d);
        for (int i = 0; i < 12; ++i) fprintf(fm, " %.16e", raw_c[i] * lex_norms[i % 6]);
        fprintf(fm, "\n</Molecular Orbital Primitive Coefficients>\n");
        fclose(fm);
        aim_wfn_destroy(w_lex);

        int32_t fmt_m = 0, repaired_m = 0, st_m = 0;
        double oerr_m = 1.0;
        aim_wfn *w_m = aim_wfn_load_file(mis_path, &fmt_m, &oerr_m, &repaired_m, &st_m);
        if (!w_m || st_m != AIM_OK || repaired_m != 1 || oerr_m > 1e-12) {
            fprintf(stderr, "FAIL: Third-party d-shell permutation auto-repair expected repaired=1 oerr<1e-12, got %d %.3e\n",
                    (int)repaired_m, oerr_m);
            return 1;
        }
        aim_wfn_destroy(w_m);
    }

    {
        /* In-memory aim_wfn_create_raw_prims == WFX-3.0 exact parity */
        const int32_t p_ctr0[2] = {0, 1};
        const int32_t p_typ[2]  = {1, 1};
        const double  n_1s = pow(2.0 * al / 3.14159265358979323846, 0.75);
        const double  raw_mo[2] = {c_mo * n_1s, c_mo * n_1s};
        double oerr_mem = 1.0;
        int32_t rep_mem = 0, st_mem = 0;
        aim_wfn *w_mem = aim_wfn_create_raw_prims(
            2, Z_h2p, xyz_h2p, 2, p_ctr0, p_typ, NULL, exps_h, 1, occ1, raw_mo, NULL, 1,
            &oerr_mem, &rep_mem, &st_mem);
        if (!w_mem || st_mem != AIM_OK || oerr_mem > 1e-14) {
            fprintf(stderr, "FAIL: aim_wfn_create_raw_prims failed oerr=%.3e\n", oerr_mem);
            return 1;
        }
        double r_mem = 0.0;
        aim_eval_density_batch(ctx, w_mem, 1, probe, 0, 0, &r_mem, NULL, NULL, NULL, NULL, NULL);
        if (fabs(r_mem - r_orig) > 1e-15) {
            fprintf(stderr, "FAIL: in-memory raw prims != GTO density diff=%.3e\n", fabs(r_mem - r_orig));
            return 1;
        }
        aim_wfn_destroy(w_mem);
    }

    /* The public raw/GTO constructors attach every primitive to a nucleus. Move one term to
     * form a floating AO, both between the nuclei and just off a nuclear coordinate. */
    for (int i = 0; i < 2; ++i) {
        wfn_h->terms[0].center[2] = i ? 1e-10 : 0.5 * R;
        if (!refused_without_overwrite(wfn_h, AIM_BINARY_DIR "/test_floating_center.wfx", aim_wfn_write_wfx3) ||
            !refused_without_overwrite(wfn_h, AIM_BINARY_DIR "/test_floating_center.wwfn", aim_wfn_write_wide_wfn)) {
            fprintf(stderr, "FAIL: export of a floating AO at z=%.16g\n", wfn_h->terms[0].center[2]);
            return 1;
        }
    }
    aim_wfn_destroy(wfn_h);

    /* 5. Expanded AIM-WFX-3.0: static EM (6/9/12), gauge/A/London, pulse envelopes,
     *    frequency-response 1-/2-RDMs, complex RT-TDDFT MOs, velocities & multi-frame <Frame> */
    {
        aim_wfn *em_wfn = aim_wfn_create_gto(
            2, Z_h2p, xyz_h2p, 2, sh_a, sh_l, sh_n, exps_h, cfs_h, 0, 1, 1, occ1, C_h2p);
        aim_em_field_spec spec = {0};
        spec.efield[0] = 0.001; spec.efield[1] = -0.002; spec.efield[2] = 0.003;
        spec.bfield[0] = 0.0;   spec.bfield[1] = 0.0;    spec.bfield[2] = 0.015;
        spec.gauge_origin[0] = 0.25; spec.gauge_origin[1] = -0.5; spec.gauge_origin[2] = 0.75;
        spec.has_gauge_origin = 1;
        spec.vec_potential[0] = 0.01; spec.vec_potential[1] = -0.02; spec.vec_potential[2] = 0.03;
        spec.has_vec_potential = 1;
        spec.london_giao = 1;
        spec.time_au = 4.25;
        spec.time_step_index = 17;
        aim_em_pulse_mode pmodes[2];
        memset(pmodes, 0, sizeof(pmodes));
        pmodes[0].envelope = AIM_EM_ENV_GAUSSIAN;
        pmodes[0].omega_au = 0.05695; pmodes[0].damping_au = 0.001; pmodes[0].t0_au = 10.0; pmodes[0].duration_au = 4.0;
        pmodes[0].phase_rad = 0.2;
        pmodes[0].e_re[2] = 0.01; pmodes[0].e_im[0] = -0.004;
        pmodes[1].envelope = AIM_EM_ENV_SIN2;
        pmodes[1].omega_au = 0.1; pmodes[1].t0_au = 2.0; pmodes[1].duration_au = 8.0;
        pmodes[1].b_re[2] = 0.005; pmodes[1].a_im[1] = 0.002;
        const double vels[6] = {0.001, -0.002, 0.003, -0.001, 0.002, -0.003};
        if (aim_wfn_set_em_field(em_wfn, &spec) != AIM_OK ||
            aim_wfn_set_em_pulse_modes(em_wfn, 2, pmodes) != AIM_OK ||
            aim_wfn_set_nuclear_velocities(em_wfn, vels) != AIM_OK) {
            fprintf(stderr, "FAIL: setting EM/pulse/velocities failed\n");
            return 1;
        }
        char em_path[1024];
        snprintf(em_path, sizeof(em_path), "%s/test_h2p_em_ext.wfx", AIM_BINARY_DIR);
        if (aim_wfn_write_wfx3(em_wfn, em_path) != AIM_OK) {
            fprintf(stderr, "FAIL: writing expanded WFX failed\n");
            return 1;
        }
        /* Inject frequency response 1- and 2-RDM blocks cleanly before <End of WFX File> and reload */
        {
            FILE *fp_r = fopen(em_path, "rb");
            if (!fp_r) return 1;
            fseek(fp_r, 0, SEEK_END);
            long sz = ftell(fp_r);
            fseek(fp_r, 0, SEEK_SET);
            char *fbuf = (char *)malloc((size_t)sz + 1);
            if (!fbuf || fread(fbuf, 1, (size_t)sz, fp_r) != (size_t)sz) return 1;
            fclose(fp_r);
            fbuf[sz] = '\0';
            const char *eof_m = strstr(fbuf, "<End of WFX File>");
            if (!eof_m) return 1;
            FILE *fp_w = fopen(em_path, "wb");
            if (!fp_w) return 1;
            fwrite(fbuf, 1, (size_t)(eof_m - fbuf), fp_w);
            fprintf(fp_w,
                    "<Frequency Response 1-RDMs>\n<FRDM1 Block>\n ZDIPLEN 0.0428 0.001 0 2\n"
                    " <Real Part>\n  1.0 -0.25\n -0.25 1.0\n </Real Part>\n"
                    " <Imag Part>\n  0.0 0.125\n -0.125 0.0\n </Imag Part>\n</FRDM1 Block>\n</Frequency Response 1-RDMs>\n"
                    "<Frequency Response 2-RDMs>\n<FRDM2 Block>\n ZQUAD 0.0428 0.001 0 1\n"
                    " <Real Part>\n  0.5\n </Real Part>\n</FRDM2 Block>\n</Frequency Response 2-RDMs>\n"
                    "<End of WFX File>\n");
            fclose(fp_w);
            free(fbuf);
        }

        int32_t st_em = 0;
        aim_wfn *em_re = aim_wfn_load_wfx(em_path, &st_em);
        if (!em_re || st_em != AIM_OK) {
            fprintf(stderr, "FAIL: reload expanded EM WFX failed st=%d\n", (int)st_em);
            return 1;
        }
        aim_em_field_spec spec_out = {0};
        aim_em_pulse_mode pm_out[2];
        int32_t np_out = 0;
        double vel_out[6] = {0.0};
        aim_wfx_frame_meta fm_out = {0};
        if (aim_wfn_get_em_field(em_re, &spec_out) != AIM_OK ||
            aim_wfn_get_em_pulse_modes(em_re, &np_out, 2, pm_out) != AIM_OK ||
            aim_wfn_get_frame_meta(em_re, &fm_out, vel_out) != AIM_OK) {
            fprintf(stderr, "FAIL: EM getters failed\n");
            return 1;
        }
        if (np_out != 2 || spec_out.has_gauge_origin != 1 || spec_out.has_vec_potential != 1 ||
            spec_out.london_giao != 1 || spec_out.time_step_index != 17 ||
            fabs(spec_out.time_au - 4.25) > 1e-13 ||
            fabs(spec_out.gauge_origin[1] + 0.5) > 1e-13 ||
            fabs(vel_out[4] - 0.002) > 1e-13 ||
            pm_out[0].envelope != AIM_EM_ENV_GAUSSIAN || pm_out[1].envelope != AIM_EM_ENV_SIN2) {
            fprintf(stderr, "FAIL: EM metadata mismatch after WFX roundtrip\n");
            return 1;
        }
        /* Verify analytical point field eval: E(t), B(t), A(r,t) = A0(t) + 0.5 * B(t) x (r - R_G) */
        const double r_pt[3] = {1.25, 0.5, 0.75};
        double eval_e[3], eval_b[3], eval_a[3];
        if (aim_em_field_eval_point(&spec_out, np_out, pm_out, 6.0, r_pt, eval_e, eval_b, eval_a) != AIM_OK) {
            fprintf(stderr, "FAIL: aim_em_field_eval_point failed\n");
            return 1;
        }
        double tau0 = 6.0 - 10.0, env0 = exp(-0.5 * (tau0 / 4.0) * (tau0 / 4.0)) * exp(-0.001 * fabs(tau0));
        double th0 = 0.05695 * tau0 + 0.2;
        double tau1 = 6.0 - 2.0, s1 = sin(3.14159265358979323846 * tau1 / 8.0), env1 = s1 * s1;
        double th1 = 0.1 * tau1;
        double exp_ex = 0.001 + env0 * (-0.004 * sin(th0));
        double exp_bz = 0.015 + env1 * (0.005 * cos(th1));
        /* dx = (1, 1, 0), B = (0, 0, exp_bz) => 0.5*(B x dx) = (-0.5*exp_bz, 0.5*exp_bz, 0) */
        double exp_ax = 0.01 - 0.5 * exp_bz;
        double exp_ay = -0.02 + env1 * (0.002 * sin(th1)) + 0.5 * exp_bz;
        if (fabs(eval_e[0] - exp_ex) > 1e-13 || fabs(eval_b[2] - exp_bz) > 1e-13 ||
            fabs(eval_a[0] - exp_ax) > 1e-13 || fabs(eval_a[1] - exp_ay) > 1e-13) {
            fprintf(stderr, "FAIL: analytical EM field evaluation mismatch\n");
            return 1;
        }
        /* Frequency-response 1-/2-RDMs */
        if (aim_wfn_freq_response_1rdm_count(em_re) != 1 || aim_wfn_freq_response_2rdm_count(em_re) != 1) {
            fprintf(stderr, "FAIL: freq response count mismatch\n");
            return 1;
        }
        aim_freq_response_meta rmeta = {0};
        double f1_re[4], f1_im[4], f2_re[1], f2_im[1];
        if (aim_wfn_get_freq_response_1rdm(em_re, 0, &rmeta, 4, f1_re, f1_im) != AIM_OK ||
            strcmp(rmeta.label, "ZDIPLEN") != 0 || rmeta.dim != 2 ||
            fabs(f1_im[1] - 0.125) > 1e-13 ||
            aim_wfn_get_freq_response_2rdm(em_re, 0, &rmeta, 1, f2_re, f2_im) != AIM_OK ||
            fabs(f2_re[0] - 0.5) > 1e-13 || fabs(f2_im[0]) > 1e-15 ||
            aim_wfn_get_freq_response_1rdm(em_re, 0, NULL, 2, f1_re, NULL) != AIM_ERR_RANGE) {
            fprintf(stderr, "FAIL: freq response getter/range mismatch\n");
            return 1;
        }
        aim_wfn_destroy(em_re);
        aim_wfn_destroy(em_wfn);

        /* Strict rejection of malformed EM counts (e.g. 5 or 7 reals) vs acceptance of 9 reals */
        char em9_path[1024], em7_path[1024];
        snprintf(em9_path, sizeof(em9_path), "%s/test_em9.wfx", AIM_BINARY_DIR);
        snprintf(em7_path, sizeof(em7_path), "%s/test_em7_bad.wfx", AIM_BINARY_DIR);
        const char *em_blocks[2] = {
            "<External Field>\n 0.1 0.2 0.3 0.0 0.0 0.4 0.5 0.6 0.7\n</External Field>\n",
            "<External Electromagnetic Fields>\n 0.1 0.2 0.3 0.0 0.0 0.4 0.5\n</External Electromagnetic Fields>\n"
        };
        const char *paths_chk[2] = {em9_path, em7_path};
        for (int pass = 0; pass < 2; ++pass) {
            FILE *fp_r = fopen(wfx3_path, "rb");
            if (!fp_r) return 1;
            fseek(fp_r, 0, SEEK_END);
            long sz = ftell(fp_r);
            fseek(fp_r, 0, SEEK_SET);
            char *fbuf = (char *)malloc((size_t)sz + 1);
            if (!fbuf || fread(fbuf, 1, (size_t)sz, fp_r) != (size_t)sz) return 1;
            fclose(fp_r);
            fbuf[sz] = '\0';
            const char *eof_m = strstr(fbuf, "<End of WFX File>");
            FILE *fp_w = fopen(paths_chk[pass], "wb");
            if (!fp_w || !eof_m) return 1;
            fwrite(fbuf, 1, (size_t)(eof_m - fbuf), fp_w);
            fprintf(fp_w, "%s<End of WFX File>\n", em_blocks[pass]);
            fclose(fp_w);
            free(fbuf);
        }
        aim_wfn *w9 = aim_wfn_load_wfx(em9_path, &st_em);
        if (!w9 || st_em != AIM_OK) return 1;
        aim_wfn_get_em_field(w9, &spec_out);
        if (!spec_out.has_vec_potential || fabs(spec_out.vec_potential[2] - 0.7) > 1e-13) return 1;
        aim_wfn_destroy(w9);
        if (aim_wfn_load_wfx(em7_path, &st_em) != NULL || st_em != AIM_ERR_PARSE) {
            fprintf(stderr, "FAIL: 7-real External Electromagnetic Fields should fail parse\n");
            return 1;
        }

        /* Complex RT-TDDFT <Molecular Orbital Primitive Coefficients Imag> + Multi-frame append/load + truncation */
        char cx_path[1024], traj_path[1024], trunc_path[1024];
        snprintf(cx_path, sizeof(cx_path), "%s/test_h2p_complex_mo.wfx", AIM_BINARY_DIR);
        snprintf(traj_path, sizeof(traj_path), "%s/test_h2p_traj.wfx", AIM_BINARY_DIR);
        snprintf(trunc_path, sizeof(trunc_path), "%s/test_h2p_traj_trunc.wfx", AIM_BINARY_DIR);
        {
            double n0 = pow(2.0 * al / 3.14159265358979323846, 0.75);
            double S_raw = pow(3.14159265358979323846 / (2.0 * al), 1.5);
            double norm_c = c_mo * n0;
            /* Unitary phase rotation e^{i phi} on MO gives complex coeffs with identical |psi|^2 density */
            double phi = 0.6;
            double c_re = norm_c * cos(phi), c_im = norm_c * sin(phi);
            (void)S_raw;
            FILE *fp = fopen(cx_path, "wb");
            if (!fp) return 1;
            fprintf(fp,
                    "<Title>\n Complex RT-TDDFT H2+\n</Title>\n<Keywords>\n GTO\n</Keywords>\n"
                    "<Number of Nuclei>\n 2\n</Number of Nuclei>\n"
                    "<Number of Primitives>\n 2\n</Number of Primitives>\n"
                    "<Number of Occupied Molecular Orbitals>\n 1\n</Number of Occupied Molecular Orbitals>\n"
                    "<Number of Electrons>\n 1\n</Number of Electrons>\n"
                    "<Nuclear Charges>\n 1.0\n 1.0\n</Nuclear Charges>\n"
                    "<Nuclear Cartesian Coordinates>\n 0.0 0.0 0.0\n 0.0 0.0 %.15e\n</Nuclear Cartesian Coordinates>\n"
                    "<Primitive Centers>\n 1 2\n</Primitive Centers>\n<Primitive Types>\n 1 1\n</Primitive Types>\n"
                    "<Primitive Exponents>\n %.15e %.15e\n</Primitive Exponents>\n"
                    "<Molecular Orbital Occupation Numbers>\n 1.0\n</Molecular Orbital Occupation Numbers>\n"
                    "<Molecular Orbital Primitive Coefficients>\n<MO Number>\n 1\n</MO Number>\n %.15e %.15e\n</Molecular Orbital Primitive Coefficients>\n"
                    "<Molecular Orbital Primitive Coefficients Imag>\n<MO Number>\n 1\n</MO Number>\n %.15e %.15e\n</Molecular Orbital Primitive Coefficients Imag>\n"
                    "<AIM Extended WFX Version>\n AIM-WFX-3.0\n</AIM Extended WFX Version>\n"
                    "<Time Units>\n FS\n</Time Units>\n<Time Step Index>\n 3\n</Time Step Index>\n<Time>\n %.17g\n</Time>\n"
                    "<End of WFX File>\n",
                    R, al, al, c_re, c_re, c_im, c_im, AIM_FS_PER_AU); /* one atomic unit of time, in fs */
            fclose(fp);
        }
        double oerr_cx = 1.0;
        int32_t st_cx = 0;
        aim_wfn *w_cx = aim_wfn_load_file(cx_path, NULL, &oerr_cx, NULL, &st_cx);
        if (!w_cx || st_cx != AIM_OK || oerr_cx > 1e-13) {
            fprintf(stderr, "FAIL: complex MO load failed st=%d oerr=%.3e\n", (int)st_cx, oerr_cx);
            return 1;
        }
        if (!test_sparse_complex_frames(cx_path)) {
            fprintf(stderr, "FAIL: partial WFX frames inherited incorrect imaginary coefficients\n");
            return 1;
        }
        double r_cx = 0.0;
        aim_eval_density_batch(ctx, w_cx, 1, probe, 0, 0, &r_cx, NULL, NULL, NULL, NULL, NULL);
        if (fabs(r_cx - r_orig) > 1e-12) {
            fprintf(stderr, "FAIL: complex MO |psi|^2 density mismatch diff=%.3e\n", fabs(r_cx - r_orig));
            return 1;
        }
        aim_wfn_get_em_field(w_cx, &spec_out);
        if (spec_out.time_step_index != 3 || fabs(spec_out.time_au - 1.0) > 1e-12) {
            fprintf(stderr, "FAIL: FS time conversion mismatch time_au=%.12f\n", spec_out.time_au);
            return 1;
        }

        /* Append frames -> trajectory of 3 frames and verify random-access frame loading */
        const double xyz_f1[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 2.2};
        const double xyz_f2[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 2.5};
        aim_wfn *wf1 = aim_wfn_create_gto(2, Z_h2p, xyz_f1, 2, sh_a, sh_l, sh_n, exps_h, cfs_h, 0, 1, 1, occ1, C_h2p);
        const double s_f2 = exp(-0.5 * al * 2.5 * 2.5);
        const double g_f2 = 1.0 / sqrt(2.0 * (1.0 + s_f2)), u_f2 = 1.0 / sqrt(2.0 * (1.0 - s_f2));
        const double occ_f2[2] = {2.0, 1.0}, c_f2[4] = {g_f2, g_f2, u_f2, -u_f2};
        aim_wfn *wf2 = aim_wfn_create_gto(2, Z_h2p, xyz_f2, 2, sh_a, sh_l, sh_n, exps_h, cfs_h,
                                          0, 1, 2, occ_f2, c_f2);
        if (!wf1 || !wf2) return 1;
        aim_wfx_frame_meta m1 = {1, 10, 2.5, 1, 1};
        aim_wfx_frame_meta m2 = {2, 20, 5.0, 0, 1};
        aim_em_field_spec sf1 = {0}; sf1.efield[2] = 0.02;
        aim_wfn_set_em_field(wf1, &sf1);
        const double vf1[6] = {0.0, 0.0, -0.01, 0.0, 0.0, 0.01};
        aim_wfn_set_nuclear_velocities(wf1, vf1);
        aim_em_field_spec sf2 = {0}; sf2.efield[2] = 0.04;
        aim_wfn_set_em_field(wf2, &sf2);
        if (aim_wfn_write_wfx3(w_cx, traj_path) != AIM_OK) return 1;
        aim_wfn *cx_copy = aim_wfn_load_wfx(traj_path, &st_cx);
        int cx_ok = cx_copy && st_cx == AIM_OK && cx_copy->nao == 2 && cx_copy->n_no == 1 &&
                    cx_copy->mo_C_im && w_cx->mo_C_im;
        for (int k = 0; cx_ok && k < 2; ++k) {
            cx_ok = w_cx->mo_C_im[k] != 0.0 && fabs(cx_copy->mo_C_im[k] - w_cx->mo_C_im[k]) < 1e-15 &&
                    fabs(cx_copy->no_C[k] - w_cx->no_C[k]) < 1e-15;
        }
        aim_wfn_destroy(cx_copy);
        if (!cx_ok || !refused_without_overwrite(w_cx, AIM_BINARY_DIR "/test_complex_export.wwfn",
                                                  aim_wfn_write_wide_wfn)) {
            fprintf(stderr, "FAIL: complex MO primitive coefficients lost in export\n");
            return 1;
        }
        if (aim_wfx_append_frame(traj_path, wf1, &m1) != AIM_OK ||
            aim_wfx_append_frame(traj_path, wf2, &m2) != AIM_OK) {
            fprintf(stderr, "FAIL: aim_wfx_append_frame failed\n");
            return 1;
        }
        int32_t st_fc = 0;
        if (aim_wfx_frame_count(traj_path, &st_fc) != 3 || st_fc != AIM_OK) {
            fprintf(stderr, "FAIL: trajectory frame_count != 3\n");
            return 1;
        }
        aim_wfx_frame_meta gm = {0};
        double v_chk[6] = {0.0};
        aim_wfn *lf0 = aim_wfx_load_frame(traj_path, 0, &gm, &st_fc);
        aim_wfn *lf1 = aim_wfx_load_frame(traj_path, 1, &gm, &st_fc);
        aim_wfn *lf2 = aim_wfx_load_frame(traj_path, 2, &gm, &st_fc);
        if (!lf0 || !lf1 || !lf2 || st_fc != AIM_OK || !lf0->mo_C_im || lf1->mo_C_im || lf2->mo_C_im ||
            lf2->n_no != 2 || lf2->nelec != 3.0 || lf2->nuclear_vel ||
            gm.frame_index != 2 || gm.time_step_index != 20 || gm.time_au != 5.0) {
            fprintf(stderr, "FAIL: trajectory frame occupations, imaginary MOs or metadata\n");
            return 1;
        }
        const aim_wfn *before[3] = {w_cx, wf1, wf2}, *after[3] = {lf0, lf1, lf2};
        for (int k = 0; k < 3; ++k) {
            double a = 0.0, b = 0.0;
            if (aim_eval_density_batch(ctx, before[k], 1, probe, 0, 0, &a, NULL, NULL, NULL, NULL, NULL) != AIM_OK ||
                aim_eval_density_batch(ctx, after[k], 1, probe, 0, 0, &b, NULL, NULL, NULL, NULL, NULL) != AIM_OK ||
                fabs(a - b) > 1e-14) {
                fprintf(stderr, "FAIL: frame %d density changed from %.16g to %.16g\n", k, a, b);
                return 1;
            }
        }
        if (aim_has_hdf5()) {
            const char *h5 = AIM_BINARY_DIR "/test_frame_series.aimh5";
            const char *wfx = AIM_BINARY_DIR "/test_frame_series_restored.wfx";
            if (aim_wfx_to_h5(traj_path, h5) != AIM_OK || aim_h5_to_wfx(h5, wfx) != AIM_OK) return 1;
            const char *paths[] = {h5, wfx};
            for (size_t p = 0; p < sizeof(paths) / sizeof(paths[0]); ++p) {
                if (aim_wfx_frame_count(paths[p], &st_fc) != 3 || st_fc != AIM_OK) return 1;
                for (int k = 0; k < 3; ++k) {
                    aim_wfn *rec = aim_wfx_load_frame(paths[p], k, &gm, &st_fc);
                    int ok = rec && st_fc == AIM_OK && gm.frame_index == k && rec->nao == 2 &&
                             rec->n_no == after[k]->n_no && rec->nelec == after[k]->nelec &&
                             (rec->mo_C_im != NULL) == (after[k]->mo_C_im != NULL);
                    for (int mo = 0; ok && mo < rec->n_no; ++mo) {
                        ok = rec->no_occ[mo] == after[k]->no_occ[mo];
                        for (int i = 2 * mo; ok && i < 2 * (mo + 1); ++i)
                            ok = rec->no_C[i] == after[k]->no_C[i] &&
                                 (!rec->mo_C_im || rec->mo_C_im[i] == after[k]->mo_C_im[i]);
                    }
                    aim_wfn_destroy(rec);
                    if (!ok) {
                        fprintf(stderr, "FAIL: HDF5 trajectory round trip of frame %d from %s\n", k, paths[p]);
                        return 1;
                    }
                }
            }
            remove(wfx);
            remove(h5);
        }
        aim_wfn_get_frame_meta(lf1, &gm, v_chk);
        aim_wfn_get_em_field(lf1, &spec_out);
        if (gm.frame_index != 1 || gm.time_step_index != 10 || fabs(gm.time_au - 2.5) > 1e-13 ||
            !gm.has_nuclear_velocities || fabs(v_chk[5] - 0.01) > 1e-13 ||
            fabs(spec_out.efield[2] - 0.02) > 1e-13) {
            fprintf(stderr, "FAIL: frame 1 metadata/velocities/field mismatch\n");
            return 1;
        }
        if (aim_wfx_load_frame(traj_path, 3, NULL, &st_fc) != NULL || st_fc != AIM_ERR_RANGE) {
            fprintf(stderr, "FAIL: out-of-range frame index should fail with AIM_ERR_RANGE\n");
            return 1;
        }
        const char *one_path = AIM_BINARY_DIR "/test_frame_from_scratch.wfx";
        remove(one_path);
        if (aim_wfx_append_frame(one_path, wf2, &m2) != AIM_OK ||
            aim_wfx_frame_count(one_path, &st_fc) != 1) return 1;
        aim_wfn *one = aim_wfx_load_frame(one_path, 0, &gm, &st_fc);
        if (!one || st_fc != AIM_OK || gm.time_step_index != 20 || gm.time_au != 5.0 || one->n_no != 2) return 1;
        aim_wfn_destroy(one);
        remove(one_path);
        /* Truncated multi-frame file check */
        {
            FILE *fp_r = fopen(traj_path, "rb");
            if (!fp_r) return 1;
            fseek(fp_r, 0, SEEK_END);
            long sz = ftell(fp_r);
            fseek(fp_r, 0, SEEK_SET);
            char *fbuf = (char *)malloc((size_t)sz + 1);
            if (!fbuf || fread(fbuf, 1, (size_t)sz, fp_r) != (size_t)sz) return 1;
            fclose(fp_r);
            wf1->terms[0].alpha = nextafter(al, 2.0);
            int32_t bad_exponent = aim_wfx_append_frame(traj_path, wf1, NULL);
            wf1->terms[0].alpha = al;
            wf1->terms[0].exp_xyz[0] = 1;
            int32_t bad_power = aim_wfx_append_frame(traj_path, wf1, NULL);
            wf1->terms[0].exp_xyz[0] = 0;
            wf1->terms[0].center[2] = xyz_f1[5];
            wf1->terms[1].center[2] = xyz_f1[2];
            int32_t bad_atoms = aim_wfx_append_frame(traj_path, wf1, NULL);
            wf1->terms[0].center[2] = xyz_f1[2];
            wf1->terms[1].center[2] = xyz_f1[5];
            if (bad_exponent != AIM_ERR_ARG || bad_power != AIM_ERR_ARG || bad_atoms != AIM_ERR_ARG) {
                fprintf(stderr, "FAIL: incompatible trajectory primitive basis accepted\n");
                return 1;
            }
            fp_r = fopen(traj_path, "rb");
            if (!fp_r) return 1;
            for (long i = 0; i < sz; ++i) if (fgetc(fp_r) != (unsigned char)fbuf[i]) return 1;
            if (fgetc(fp_r) != EOF || ferror(fp_r)) return 1;
            fclose(fp_r);
            FILE *fp_w = fopen(trunc_path, "wb");
            if (!fp_w) return 1;
            fwrite(fbuf, 1, (size_t)(sz > 80 ? sz - 80 : sz / 2), fp_w);
            fclose(fp_w);
            free(fbuf);
            if (aim_wfx_frame_count(trunc_path, &st_fc) != -1 || st_fc != AIM_ERR_PARSE) {
                fprintf(stderr, "FAIL: truncated multi-frame trajectory should return AIM_ERR_PARSE\n");
                return 1;
            }
        }
        aim_wfn_destroy(lf0);
        aim_wfn_destroy(lf1);
        aim_wfn_destroy(lf2);
        aim_wfn_destroy(wf1);
        aim_wfn_destroy(wf2);
        aim_wfn_destroy(w_cx);

        /* Complex closed-shell 4e Be-like minimal check for complex exchange cumulant + pair density */
        char cx2_path[1024];
        snprintf(cx2_path, sizeof(cx2_path), "%s/test_h2_complex_closed.wfx", AIM_BINARY_DIR);
        {
            double n0 = pow(2.0 * al / 3.14159265358979323846, 0.75);
            double S12_s = exp(-0.5 * al * R * R);
            double cg = n0 / sqrt(2.0 * (1.0 + S12_s));
            double cu = n0 / sqrt(2.0 * (1.0 - S12_s));
            double phi0 = 0.35, phi1 = -0.5;
            FILE *fp = fopen(cx2_path, "wb");
            if (!fp) return 1;
            fprintf(fp,
                    "<Title>\n Complex Closed Shell H2-\n</Title>\n<Keywords>\n GTO\n</Keywords>\n"
                    "<Number of Nuclei>\n 2\n</Number of Nuclei>\n"
                    "<Number of Primitives>\n 2\n</Number of Primitives>\n"
                    "<Number of Occupied Molecular Orbitals>\n 2\n</Number of Occupied Molecular Orbitals>\n"
                    "<Number of Electrons>\n 4\n</Number of Electrons>\n"
                    "<Nuclear Charges>\n 2.0\n 2.0\n</Nuclear Charges>\n"
                    "<Nuclear Cartesian Coordinates>\n 0.0 0.0 0.0\n 0.0 0.0 %.15e\n</Nuclear Cartesian Coordinates>\n"
                    "<Primitive Centers>\n 1 2\n</Primitive Centers>\n<Primitive Types>\n 1 1\n</Primitive Types>\n"
                    "<Primitive Exponents>\n %.15e %.15e\n</Primitive Exponents>\n"
                    "<Molecular Orbital Occupation Numbers>\n 2.0\n 2.0\n</Molecular Orbital Occupation Numbers>\n"
                    "<Molecular Orbital Primitive Coefficients>\n"
                    "<MO Number>\n 1\n</MO Number>\n %.15e %.15e\n"
                    "<MO Number>\n 2\n</MO Number>\n %.15e %.15e\n"
                    "</Molecular Orbital Primitive Coefficients>\n"
                    "<Molecular Orbital Primitive Coefficients Imag>\n"
                    "<MO Number>\n 1\n</MO Number>\n %.15e %.15e\n"
                    "<MO Number>\n 2\n</MO Number>\n %.15e %.15e\n"
                    "</Molecular Orbital Primitive Coefficients Imag>\n"
                    "<AIM Extended WFX Version>\n AIM-WFX-3.0\n</AIM Extended WFX Version>\n"
                    "<End of WFX File>\n",
                    R, al, al,
                    cg * cos(phi0), cg * cos(phi0), cu * cos(phi1), -cu * cos(phi1),
                    cg * sin(phi0), cg * sin(phi0), cu * sin(phi1), -cu * sin(phi1));
            fclose(fp);
        }
        double oerr_c2 = 1.0;
        int32_t st_c2 = 0;
        aim_wfn *w_c2 = aim_wfn_load_file(cx2_path, NULL, &oerr_c2, NULL, &st_c2);
        const double occ2[2] = {2.0, 2.0};
        const double Z_he2[2] = {2.0, 2.0};
        double C_r2[4] = {1.0 / sqrt(2.0 * (1.0 + S12)), 1.0 / sqrt(2.0 * (1.0 + S12)),
                          1.0 / sqrt(2.0 * (1.0 - S12)), -1.0 / sqrt(2.0 * (1.0 - S12))};
        aim_wfn *w_ref2 = aim_wfn_create_gto(
            2, Z_he2, xyz_h2p, 2, sh_a, sh_l, sh_n, exps_h, cfs_h, 0, 1, 2, occ2, C_r2);
        if (!w_c2 || !w_ref2 || st_c2 != AIM_OK || oerr_c2 > 1e-13) return 1;
        if (aim_wfn_set_rhf_exchange_cumulant(w_ref2) != AIM_OK) return 1;
        int32_t tier_c2 = 0;
        if (aim_wfn_xc_info(w_c2, &tier_c2, NULL, NULL) != AIM_OK || tier_c2 != AIM_XC_HF_EXCHANGE) {
            fprintf(stderr, "FAIL: complex closed-shell xc tier=%d\n", (int)tier_c2);
            return 1;
        }
        aim_atom_result atoms_c2[2], atoms_r2[2];
        double delta_c2[4], delta_r2[4], sum_c2[8], sum_r2[8];
        if (aim_integrate_basins(ctx, w_c2, 1, atoms_c2, delta_c2, sum_c2) != AIM_OK ||
            aim_integrate_basins(ctx, w_ref2, 1, atoms_r2, delta_r2, sum_r2) != AIM_OK ||
            fabs(atoms_c2[0].N - atoms_r2[0].N) > 1e-11 ||
            fabs(atoms_c2[0].E_BIE - atoms_r2[0].E_BIE) > 1e-11 ||
            fabs(delta_c2[1] - delta_r2[1]) > 1e-11) {
            fprintf(stderr, "FAIL: complex closed-shell BIE/DI mismatch E_BIE=(%.12e vs %.12e)\n",
                    atoms_c2[0].E_BIE, atoms_r2[0].E_BIE);
            return 1;
        }
        aim_wfn_destroy(w_c2);
        aim_wfn_destroy(w_ref2);
    }

    aim_ctx_destroy(ctx);
    printf("PASS: Keith types, Wide-WFN and WFX-3.0 round trips, d-shell repair, raw primitives, EM/pulses/frames\n");
    return 0;
}
