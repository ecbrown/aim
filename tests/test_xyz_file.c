/*
 * test_xyz_file.c - aim_xyz_parse_file and aim_wfn_from_xyz_file: the geometry of a .xyz file on disk, its frames, and the
 * wavefunction built from it.
 *
 * A file of two H-F frames (0.92 and 1.10 angstrom; the second with a charge and a multiplicity in its comment) and a file
 * of one H2. The parse of a file is the parse of its text (aim_xyz_parse_buffer), the frame is the argument or the
 * "#frame" suffix of the path, a frame the file does not have is AIM_ERR_RANGE; the wavefunction of an .xyz file is the
 * SCF of aim_wfn_from_geometry at the same geometry in bohr, with the charge and the multiplicity of the file unless the
 * caller overrides them. The angstrom in bohr is taken from the parser's own conversion of the H2 file (its two atoms are 0.74
 * angstrom apart) and held only to the 1.88972612 that the 2018 and the 2022 CODATA constants both give to 2e-8 (they differ by 4e-10
 * relative): the library's factor is one of them, and the test does not choose between them.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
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

static int write_text(const char *path, const char *text)
{
    FILE *f = fopen(path, "wb");
    if (!f) return 0;
    const size_t n = strlen(text);
    const int bad = fwrite(text, 1u, n, f) != n;
    return fclose(f) == 0 && !bad;
}

int main(void)
{
    static const char hf_frames[] =
        "2\ncharge=0 mult=1 HF equilibrium\nH 0.0 0.0 0.0\nF 0.0 0.0 0.92\n"
        "2\ncharge=1 mult=2 HF+ stretched\nH 0.0 0.0 0.0\nF 0.0 0.0 1.10\n";
    static const char h2_text[] = "2\ncharge=0 mult=1 H2\nH 0.0 0.0 -0.37\nH 0.0 0.0 0.37\n";
    char hf_path[512], h2_path[512], suffixed[600], missing[512];
    snprintf(hf_path, sizeof(hf_path), "%s/xyz_file_hf_%d.xyz", AIM_BINARY_DIR, AIM_TEST_PID());
    snprintf(h2_path, sizeof(h2_path), "%s/xyz_file_h2_%d.xyz", AIM_BINARY_DIR, AIM_TEST_PID());
    snprintf(missing, sizeof(missing), "%s/xyz_file_no_such_%d.xyz", AIM_BINARY_DIR, AIM_TEST_PID());
    int rc_main = 1;
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    aim_xyz_geometry g0, g1, gb, gs, gh;
    memset(&gh, 0, sizeof(gh));
    memset(&g0, 0, sizeof(g0));
    memset(&g1, 0, sizeof(g1));
    memset(&gb, 0, sizeof(gb));
    memset(&gs, 0, sizeof(gs));
    aim_wfn *w_file = NULL, *w_ref = NULL, *w_ion = NULL, *w_ion_ref = NULL;
    if (!expect(ctx != NULL && write_text(hf_path, hf_frames) && write_text(h2_path, h2_text), "write the two files")) goto done;

    /* the angstrom in bohr, as the parser converts it: the H2 file has its atoms at z = -0.37 and +0.37 angstrom */
    if (!expect(aim_xyz_parse_file(h2_path, 0, &gh) == AIM_OK && gh.n_atoms == 2 && gh.atom_xyz_bohr != NULL &&
                gh.atom_xyz_bohr[2] == -gh.atom_xyz_bohr[5], "H2 file: two atoms symmetric about the origin")) {
        aim_xyz_geometry_free(&gh);
        goto done;
    }
    const double bohr_per_angstrom = gh.atom_xyz_bohr[5] / 0.37;
    if (!expect(fabs(bohr_per_angstrom - 1.88972612) < 2e-8, "the parser converts the angstrom to 1.88972612 bohr (to 2e-8)")) {
        aim_xyz_geometry_free(&gh);
        goto done;
    }

    /* the file is its text: frame 0 and frame 1, as the buffer parser gives them */
    if (!expect(aim_xyz_parse_file(hf_path, 0, &g0) == AIM_OK && g0.n_atoms == 2 && g0.net_charge == 0 && g0.multiplicity == 1 &&
                !g0.units_were_bohr && fabs(g0.atomic_Z[0] - 1.0) < 1e-12 && fabs(g0.atomic_Z[1] - 9.0) < 1e-12 &&
                fabs(g0.atom_xyz_bohr[5] - 0.92 * bohr_per_angstrom) < 1e-13 * bohr_per_angstrom && g0.atom_xyz_bohr[0] == 0.0 &&
                g0.nuclear_mass_au != NULL && isnan(g0.nuclear_mass_au[1]),
                "frame 0 of the file: H and F, charge 0, singlet, 0.92 angstrom in bohr")) goto done;
    if (!expect(aim_xyz_parse_file(hf_path, 1, &g1) == AIM_OK && g1.n_atoms == 2 && g1.net_charge == 1 && g1.multiplicity == 2 &&
                fabs(g1.atom_xyz_bohr[5] - 1.10 * bohr_per_angstrom) < 1e-13 * bohr_per_angstrom,
                "frame 1 of the file: its own charge, multiplicity and geometry")) goto done;
    if (!expect(aim_xyz_parse_buffer(hf_frames, strlen(hf_frames), 1, &gb) == AIM_OK && gb.n_atoms == g1.n_atoms &&
                memcmp(gb.atom_xyz_bohr, g1.atom_xyz_bohr, 6u * sizeof(double)) == 0 &&
                memcmp(gb.atomic_Z, g1.atomic_Z, 2u * sizeof(double)) == 0 && gb.net_charge == g1.net_charge &&
                gb.multiplicity == g1.multiplicity && strcmp(gb.title, g1.title) == 0,
                "the file of frame 1 and its text parse to the same geometry")) goto done;

    /* the frame in the path: "file#1" takes frame 1 whatever the argument; a suffix that is not a number is part of the name */
    snprintf(suffixed, sizeof(suffixed), "%s#1", hf_path);
    if (!expect(aim_xyz_parse_file(suffixed, 0, &gs) == AIM_OK && gs.n_atoms == 2 && gs.net_charge == 1 &&
                fabs(gs.atom_xyz_bohr[5] - g1.atom_xyz_bohr[5]) < 1e-15,
                "path#1 selects frame 1")) goto done;
    aim_xyz_geometry_free(&gs);
    snprintf(suffixed, sizeof(suffixed), "%s#0", hf_path);
    if (!expect(aim_xyz_parse_file(suffixed, 1, &gs) == AIM_OK && gs.net_charge == 0,
                "path#0 beats the frame argument")) goto done;
    aim_xyz_geometry_free(&gs);
    snprintf(suffixed, sizeof(suffixed), "%s#1x", hf_path);
    if (!expect(aim_xyz_parse_file(suffixed, 0, &gs) == AIM_ERR_PARSE, "path#1x is not a frame")) goto done;

    /* what is not there: a third frame, no path, no output, a file that does not exist, a negative frame */
    if (!expect(aim_xyz_parse_file(hf_path, 2, &gs) == AIM_ERR_RANGE, "the file has no frame 2 (AIM_ERR_RANGE)")) goto done;
    snprintf(suffixed, sizeof(suffixed), "%s#99999999999", hf_path);
    if (!expect(aim_xyz_parse_file(suffixed, 0, &gs) == AIM_ERR_RANGE, "a frame past int32 is AIM_ERR_RANGE")) goto done;
    if (!expect(aim_xyz_parse_file(NULL, 0, &gs) == AIM_ERR_ARG && aim_xyz_parse_file("", 0, &gs) == AIM_ERR_ARG &&
                aim_xyz_parse_file(hf_path, 0, NULL) == AIM_ERR_ARG, "no path, an empty path or no output is AIM_ERR_ARG")) goto done;
    if (!expect(aim_xyz_parse_file(missing, 0, &gs) == AIM_ERR_IO, "a file that does not exist is AIM_ERR_IO")) goto done;

    /* the wavefunction of an .xyz file: the SCF of the same geometry in bohr, with the file's charge and multiplicity */
    double e_file = 0.0, e_ref = 0.0;
    int32_t st = -1;
    const double z_h2[2] = {1.0, 1.0};
    const double *xyz_h2 = gh.atom_xyz_bohr; /* the parser's geometry of the H2 file, in bohr */
    w_file = aim_wfn_from_xyz_file(ctx, h2_path, 0, 0, 0, &e_file, &st);
    w_ref = aim_wfn_from_geometry(ctx, 2, z_h2, xyz_h2, 0, 1, &e_ref);
    if (!expect(w_file != NULL && st == AIM_OK && w_ref != NULL && fabs(aim_wfn_nelec(w_file) - 2.0) < 1e-12 &&
                fabs(e_file - e_ref) < 1e-12 && e_file < -1.0 && e_file > -1.2,
                "H2 from its file: the SCF energy of the same geometry (-1.13 Ha)")) {
        fprintf(stderr, "      E(file) = %.12f, E(geometry) = %.12f\n", e_file, e_ref);
        goto done;
    }
    /* the density of the two is the same: at the bond midpoint and off axis */
    {
        const double pts[6] = {0.0, 0.0, 0.0, 0.3, -0.2, 0.5};
        double rho_a[2] = {0.0}, rho_b[2] = {0.0};
        if (!expect(aim_eval_density_batch(ctx, w_file, 2, pts, 0, 0, rho_a, NULL, NULL, NULL, NULL, NULL) == AIM_OK &&
                    aim_eval_density_batch(ctx, w_ref, 2, pts, 0, 0, rho_b, NULL, NULL, NULL, NULL, NULL) == AIM_OK &&
                    rho_a[0] > 0.05 && fabs(rho_a[0] - rho_b[0]) < 1e-12 && fabs(rho_a[1] - rho_b[1]) < 1e-12,
                    "the densities of the file's wavefunction and of the geometry's agree")) goto done;
    }
    /* the caller's charge and multiplicity override the file's: H2+ doublet from a neutral singlet file */
    w_ion = aim_wfn_from_xyz_file(ctx, h2_path, 1, 1, 2, &e_file, &st);
    w_ion_ref = aim_wfn_from_geometry(ctx, 2, z_h2, xyz_h2, 1, 2, &e_ref);
    if (!expect(w_ion != NULL && st == AIM_OK && w_ion_ref != NULL && fabs(aim_wfn_nelec(w_ion) - 1.0) < 1e-12 &&
                fabs(e_file - e_ref) < 1e-12 && e_file > -0.7 && e_file < -0.5,
                "charge +1 and multiplicity 2 override the file: H2+ with the energy of the geometry (-0.6 Ha)")) {
        fprintf(stderr, "      E(file) = %.12f, E(geometry) = %.12f\n", e_file, e_ref);
        goto done;
    }
    /* without the status output, and with the failures: no file, no path, and an electron count the multiplicity cannot fit */
    {
        aim_wfn *w_none = aim_wfn_from_xyz_file(ctx, h2_path, 0, 0, 0, NULL, NULL);
        const int ok_null = w_none != NULL;
        aim_wfn_destroy(w_none);
        if (!expect(ok_null, "the energy and status outputs are optional")) goto done;
    }
    st = AIM_OK;
    if (!expect(aim_wfn_from_xyz_file(ctx, missing, 0, 0, 0, NULL, &st) == NULL && st == AIM_ERR_IO,
                "a file that does not exist: no wavefunction, AIM_ERR_IO")) goto done;
    st = AIM_OK;
    if (!expect(aim_wfn_from_xyz_file(ctx, NULL, 0, 0, 0, NULL, &st) == NULL && st == AIM_ERR_ARG,
                "no path: no wavefunction, AIM_ERR_ARG")) goto done;
    st = AIM_OK;
    if (!expect(aim_wfn_from_xyz_file(ctx, h2_path, 1, 1, 1, NULL, &st) == NULL && st != AIM_OK,
                "one electron cannot be a singlet: no wavefunction and a status that is not AIM_OK")) goto done;

    printf("PASS: .xyz files: frames and suffix, the geometry in bohr, and the wavefunction of the file equals that of the geometry\n");
    rc_main = 0;
done:
    aim_wfn_destroy(w_file);
    aim_wfn_destroy(w_ref);
    aim_wfn_destroy(w_ion);
    aim_wfn_destroy(w_ion_ref);
    aim_xyz_geometry_free(&g0);
    aim_xyz_geometry_free(&g1);
    aim_xyz_geometry_free(&gb);
    aim_xyz_geometry_free(&gs);
    aim_xyz_geometry_free(&gh);
    aim_ctx_destroy(ctx);
    remove(hf_path);
    remove(h2_path);
    return rc_main;
}
