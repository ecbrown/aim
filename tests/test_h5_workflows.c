/*
 * test_h5_workflows.c -- End-to-End Standalone (.h5 / .aimh5) & Multi-Molecule Bundle Workflows
 *
 * Verifies:
 *   1. Standalone per-test files (test_h5wf_he2.h5 and test_h5wf_lih.aimh5) with aim_is_h5_file,
 *      AIM_FMT_H5 detection, default libver (V110, V110), aim_h5_run_project(..., bie=1, ints=2),
 *      /aim/{topology,basins,bie,debug/traced_paths}, /approx_density(+/persistence), and /integrals.
 *   2. Multi-molecule .h5 library bundle (test_h5wf_bundle.h5 containing #he2 and #lih) via
 *      aim_h5_project_create, aim_h5_add_wfx_molecule, aim_h5_run_all_molecules, and
 *      "bundle.h5#mol_id" addressing, asserting identical topology, basins, BIE, and integrals
 *      plus aim_h5_extract_molecule_wfx round-trip density parity (< 1e-13).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"
#include "aim_test_skip.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef AIM_HAVE_HDF5
#include <hdf5.h>
#endif

#define CHECK(cond, msg)                                                                           \
    do {                                                                                           \
        if (!(cond)) {                                                                             \
            fprintf(stderr, "FAIL: %s (line %d)\n", (msg), __LINE__);                              \
            return 1;                                                                              \
        }                                                                                          \
    } while (0)

typedef struct h5_mol_snapshot {
    int32_t n_cps;
    aim_cp  cps[16];
    aim_cp_search_report cp_rep;

    int32_t         n_atoms;
    int32_t         has_bie;
    aim_atom_result atoms[4];
    aim_basin_error errors[4];

    int32_t         n_paths;
    int32_t         total_path_pts;
    aim_h5_traced_path_meta paths[32];

    double core_energy;
    int32_t n_basis;
    double overlap_diag0;
    double overlap_diag1;
    double e_intra0;
    int32_t n_peaks;
    double cartoon_rho_probe;
} h5_mol_snapshot;

static int capture_snapshot(const char *spec, h5_mol_snapshot *out, double expected_nelec)
{
    memset(out, 0, sizeof(*out));
    if (aim_h5_read_topology(spec, &out->n_cps, 16, out->cps, &out->cp_rep) != AIM_OK) {
        fprintf(stderr, "FAIL: aim_h5_read_topology failed for %s\n", spec);
        return 0;
    }
    if (out->n_cps < 3 || out->cp_rep.euler != 1) {
        fprintf(stderr, "FAIL: unexpected topology for %s (n_cps=%d euler=%d)\n",
                spec, (int)out->n_cps, (int)out->cp_rep.euler);
        return 0;
    }
    for (int32_t i = 0; i < out->n_cps; ++i) {
        if (out->cps[i].local_test_passed != 1) {
            fprintf(stderr, "FAIL: CP %d failed local test for %s\n", (int)i, spec);
            return 0;
        }
    }

    if (aim_h5_read_basins(spec, &out->n_atoms, &out->has_bie, 4, out->atoms, out->errors) != AIM_OK) {
        fprintf(stderr, "FAIL: aim_h5_read_basins failed for %s\n", spec);
        return 0;
    }
    if (out->n_atoms != 2 || out->has_bie != 1) {
        fprintf(stderr, "FAIL: expected 2 atoms with BIE for %s\n", spec);
        return 0;
    }
    double sum_n = 0.0;
    for (int32_t a = 0; a < out->n_atoms; ++a) {
        sum_n += out->atoms[a].N;
        if (!isfinite(out->atoms[a].E_BIE) || !isfinite(out->atoms[a].V_BIE)) {
            fprintf(stderr, "FAIL: non-finite BIE for atom %d in %s\n", (int)a, spec);
            return 0;
        }
    }
    if (fabs(sum_n - expected_nelec) > 1e-3) {
        fprintf(stderr, "FAIL: closure |sum_N - %.1f| = %.3e for %s\n",
                expected_nelec, fabs(sum_n - expected_nelec), spec);
        return 0;
    }

    int32_t bie_r = 0, bie_c = 0;
    double e_intra[4] = {0.0, 0.0, 0.0, 0.0};
    if (aim_h5_read_bie_matrix(spec, "e_intra", &bie_r, &bie_c, 4, e_intra) != AIM_OK ||
        bie_r != 2 || bie_c != 1 || !isfinite(e_intra[0]) || !isfinite(e_intra[1])) {
        fprintf(stderr, "FAIL: e_intra invalid for %s\n", spec);
        return 0;
    }
    out->e_intra0 = e_intra[0];

    double *pts_xyz = (double *)calloc(16384u * 3u, sizeof(double));
    if (!pts_xyz) return 0;
    int32_t prc = aim_h5_read_traced_paths(
        spec, &out->n_paths, &out->total_path_pts, 32, out->paths, 16384u, pts_xyz, NULL, NULL);
    free(pts_xyz);
    if (prc != AIM_OK || out->n_paths < 2 || out->total_path_pts < 4) {
        fprintf(stderr, "FAIL: traced_paths invalid for %s (rc=%d, n_paths=%d, n_pts=%d)\n",
                spec, (int)prc, (int)out->n_paths, (int)out->total_path_pts);
        return 0;
    }

    if (aim_h5_read_core_energy(spec, &out->core_energy) != AIM_OK || !isfinite(out->core_energy)) {
        fprintf(stderr, "FAIL: core_energy invalid for %s\n", spec);
        return 0;
    }

    int32_t ncomp = 0, nr = 0, nc = 0;
    if (aim_h5_read_int1e_matrix(spec, "overlap", &ncomp, &nr, &nc, 0u, NULL) != AIM_OK ||
        ncomp != 1 || nr <= 0 || nr != nc || nr > 64) {
        fprintf(stderr, "FAIL: overlap shape invalid for %s\n", spec);
        return 0;
    }
    out->n_basis = nr;
    double ovlp[4096];
    if (aim_h5_read_int1e_matrix(spec, "overlap", &ncomp, &nr, &nc, 4096u, ovlp) != AIM_OK) {
        fprintf(stderr, "FAIL: overlap read failed for %s\n", spec);
        return 0;
    }
    out->overlap_diag0 = ovlp[0];
    out->overlap_diag1 = ovlp[nr + 1];

    int32_t nb_eri = 0;
    if (aim_h5_read_eri_dense(spec, &nb_eri, 0u, NULL) != AIM_OK || nb_eri != out->n_basis) {
        fprintf(stderr, "FAIL: ERI query invalid for %s (nb=%d vs %d)\n",
                spec, (int)nb_eri, (int)out->n_basis);
        return 0;
    }

    int32_t mad_st = AIM_OK;
    aim_multipole_approx_density_report mrep;
    memset(&mrep, 0, sizeof(mrep));
    aim_multipole_approx_density *mad = aim_h5_load_approx_density(spec, &mrep, &mad_st);
    if (!mad || mad_st != AIM_OK) {
        fprintf(stderr, "FAIL: approx_density load failed for %s\n", spec);
        return 0;
    }
    const double probe[3] = {0.2, -0.1, 0.5};
    double rho_p = 0.0;
    int32_t ev_rc = aim_multipole_approx_density_eval(mad, 1, probe, 0, &rho_p, NULL, NULL);
    aim_multipole_approx_density_destroy(mad);
    if (ev_rc != AIM_OK || !isfinite(rho_p) || rho_p <= 0.0) {
        fprintf(stderr, "FAIL: approx_density eval failed for %s\n", spec);
        return 0;
    }
    out->cartoon_rho_probe = rho_p;

    aim_persistence_peak pks[16];
    aim_persistence_report prep;
    memset(pks, 0, sizeof(pks));
    memset(&prep, 0, sizeof(prep));
    if (aim_h5_read_persistence_tree(spec, &out->n_peaks, 16, pks, &prep) != AIM_OK ||
        out->n_peaks < 2) {
        fprintf(stderr, "FAIL: persistence tree invalid for %s (n_peaks=%d)\n",
                spec, (int)out->n_peaks);
        return 0;
    }
    return 1;
}

static int write_polar_hehp_wfx(const char *path)
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    const double pi = 3.14159265358979323846;
    const double a1 = 1.60, a2 = 1.20, r = 3.00;
    const double n1 = pow(2.0 * a1 / pi, 0.75);
    const double n2 = pow(2.0 * a2 / pi, 0.75);
    const double s12 = pow(4.0 * a1 * a2 / ((a1 + a2) * (a1 + a2)), 0.75) *
                       exp(-(a1 * a2 / (a1 + a2)) * r * r);
    const double u1 = 0.72, u2 = 0.68;
    const double norm = 1.0 / sqrt(u1 * u1 + u2 * u2 + 2.0 * u1 * u2 * s12);
    const double c1 = u1 * norm * n1;
    const double c2 = u2 * norm * n2;
    fprintf(fp,
        "<Title>\n HeH+ Polar 1-RDM + 2-RDM RHF Test\n</Title>\n"
        "<Keywords>\n GTO\n</Keywords>\n"
        "<Number of Nuclei>\n 2\n</Number of Nuclei>\n"
        "<Number of Primitives>\n 2\n</Number of Primitives>\n"
        "<Number of Occupied Molecular Orbitals>\n 1\n</Number of Occupied Molecular Orbitals>\n"
        "<Net Charge>\n 1.0\n</Net Charge>\n"
        "<Number of Electrons>\n 2\n</Number of Electrons>\n"
        "<Number of Alpha Electrons>\n 1\n</Number of Alpha Electrons>\n"
        "<Number of Beta Electrons>\n 1\n</Number of Beta Electrons>\n"
        "<Nuclear Charges>\n 2.0 1.0\n</Nuclear Charges>\n"
        "<Nuclear Cartesian Coordinates>\n 0.0 0.0 0.0\n 0.0 0.0 %.17g\n</Nuclear Cartesian Coordinates>\n"
        "<Primitive Centers>\n 1 2\n</Primitive Centers>\n"
        "<Primitive Types>\n 1 1\n</Primitive Types>\n"
        "<Primitive Exponents>\n %.17g %.17g\n</Primitive Exponents>\n"
        "<Molecular Orbital Occupation Numbers>\n 2.0\n</Molecular Orbital Occupation Numbers>\n"
        "<Molecular Orbital Spin Types>\n Alpha and Beta\n</Molecular Orbital Spin Types>\n"
        "<Molecular Orbital Primitive Coefficients>\n"
        "<MO Number>\n 1\n</MO Number>\n %.17g %.17g\n"
        "</Molecular Orbital Primitive Coefficients>\n"
        "<End of WFX File>\n",
        r, a1, a2, c1, c2);
    return !ferror(fp) && fclose(fp) == 0;
}

static int write_unavail_pair_hehp_wfx(const char *path)
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    fprintf(fp,
        "<Title>\n HeH+ Unavailable Pair Density Test\n</Title>\n"
        "<Keywords>\n GTO\n</Keywords>\n"
        "<Number of Nuclei>\n 2\n</Number of Nuclei>\n"
        "<Number of Primitives>\n 2\n</Number of Primitives>\n"
        "<Number of Occupied Molecular Orbitals>\n 1\n</Number of Occupied Molecular Orbitals>\n"
        "<Net Charge>\n 1.0\n</Net Charge>\n"
        "<Number of Electrons>\n 2\n</Number of Electrons>\n"
        "<Nuclear Charges>\n 2.0 1.0\n</Nuclear Charges>\n"
        "<Nuclear Cartesian Coordinates>\n 0.0 0.0 0.0\n 0.0 0.0 3.0\n</Nuclear Cartesian Coordinates>\n"
        "<Primitive Centers>\n 1 2\n</Primitive Centers>\n"
        "<Primitive Types>\n 1 1\n</Primitive Types>\n"
        "<Primitive Exponents>\n 1.60 1.20\n</Primitive Exponents>\n"
        "<Molecular Orbital Occupation Numbers>\n 2.0\n</Molecular Orbital Occupation Numbers>\n"
        "<Molecular Orbital Primitive Coefficients>\n"
        "<MO Number>\n 1\n</MO Number>\n 0.65 0.35\n"
        "</Molecular Orbital Primitive Coefficients>\n"
        "<AIM Pair Density Unavailable>\n"
        " 1\n"
        "</AIM Pair Density Unavailable>\n"
        "<End of WFX File>\n");
    return !ferror(fp) && fclose(fp) == 0;
}

static int write_unassigned_centers_wfx(const char *path)
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    const double alpha = 2.0;
    const double coeff = pow(2.0 * alpha / 3.14159265358979323846, 0.75);
    fprintf(fp,
        "<Title>\n HeH+ With an Unassigned Zero-Charge Center\n</Title>\n"
        "<Keywords>\n GTO\n</Keywords>\n"
        "<Number of Nuclei>\n 3\n</Number of Nuclei>\n"
        "<Number of Primitives>\n 1\n</Number of Primitives>\n"
        "<Number of Occupied Molecular Orbitals>\n 1\n</Number of Occupied Molecular Orbitals>\n"
        "<Net Charge>\n 1.0\n</Net Charge>\n"
        "<Number of Electrons>\n 2\n</Number of Electrons>\n"
        "<Number of Alpha Electrons>\n 1\n</Number of Alpha Electrons>\n"
        "<Number of Beta Electrons>\n 1\n</Number of Beta Electrons>\n"
        "<Electronic Spin Multiplicity>\n 1\n</Electronic Spin Multiplicity>\n"
        "<Nuclear Names>\n He1 H2 X3\n</Nuclear Names>\n"
        "<Atomic Numbers>\n 2 1 0\n</Atomic Numbers>\n"
        "<Nuclear Charges>\n 2.0 1.0 0.0\n</Nuclear Charges>\n"
        "<Nuclear Cartesian Coordinates>\n"
        " 0.0 0.0 0.0\n 0.0 0.0 0.8\n 0.0 0.0 5.0\n"
        "</Nuclear Cartesian Coordinates>\n"
        "<Primitive Centers>\n 1\n</Primitive Centers>\n"
        "<Primitive Types>\n 1\n</Primitive Types>\n"
        "<Primitive Exponents>\n %.17g\n</Primitive Exponents>\n"
        "<Molecular Orbital Occupation Numbers>\n 2.0\n</Molecular Orbital Occupation Numbers>\n"
        "<Molecular Orbital Spin Types>\n Alpha and Beta\n</Molecular Orbital Spin Types>\n"
        "<Molecular Orbital Primitive Coefficients>\n"
        "<MO Number>\n 1\n</MO Number>\n %.17g\n"
        "</Molecular Orbital Primitive Coefficients>\n"
        "<End of WFX File>\n",
        alpha, coeff);
    return !ferror(fp) && fclose(fp) == 0;
}

static int file_contains_all_tags(const char *path, const char *const *tags, size_t n_tags)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return 0;
    if (fseek(fp, 0, SEEK_END) != 0) { fclose(fp); return 0; }
    long sz = ftell(fp);
    if (sz <= 0 || fseek(fp, 0, SEEK_SET) != 0) { fclose(fp); return 0; }
    char *buf = (char *)malloc((size_t)sz + 1u);
    if (!buf) { fclose(fp); return 0; }
    size_t nr = fread(buf, 1, (size_t)sz, fp);
    fclose(fp);
    buf[nr] = '\0';
    int ok = 1;
    const char *eof_pos = strstr(buf, "<End of WFX File>");
    if (!eof_pos) ok = 0;
    for (size_t i = 0; ok && i < n_tags; ++i) {
        const char *tp = strstr(buf, tags[i]);
        if (!tp || tp > eof_pos) ok = 0;
    }
    free(buf);
    return ok;
}

static int write_zero_elec_4c_wfx(const char *path)
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    fprintf(fp,
        "<Title>\n Zero-Electron 4c Test\n</Title>\n"
        "<Keywords>\n GTO\n</Keywords>\n"
        "<Number of Nuclei>\n 2\n</Number of Nuclei>\n"
        "<Number of Primitives>\n 2\n</Number of Primitives>\n"
        "<Number of Occupied Molecular Orbitals>\n 1\n</Number of Occupied Molecular Orbitals>\n"
        "<Net Charge>\n 2.0\n</Net Charge>\n"
        "<Number of Electrons>\n 0\n</Number of Electrons>\n"
        "<Nuclear Charges>\n 1.0 1.0\n</Nuclear Charges>\n"
        "<Nuclear Cartesian Coordinates>\n 0.0 0.0 -0.7\n 0.0 0.0 0.7\n</Nuclear Cartesian Coordinates>\n"
        "<Primitive Centers>\n 1 2\n</Primitive Centers>\n"
        "<Primitive Types>\n 1 1\n</Primitive Types>\n"
        "<Primitive Exponents>\n 1.1 1.1\n</Primitive Exponents>\n"
        "<Molecular Orbital Occupation Numbers>\n 0.0\n</Molecular Orbital Occupation Numbers>\n"
        "<Molecular Orbital Primitive Coefficients>\n"
        "<MO Number>\n 1\n</MO Number>\n 0.0 0.0\n"
        "</Molecular Orbital Primitive Coefficients>\n"
        "<PGA Extended WFX Version>\n PGA-WFX-2.0  test\n</PGA Extended WFX Version>\n"
        "<Relativistic 4c and X2C Spinor Blocks>\n"
        "<Relativistic Hamiltonian>\n DIRAC-COULOMB\n</Relativistic Hamiltonian>\n"
        "<Speed of Light au>\n 137.035999084\n</Speed of Light au>\n" /* host-declared */
        "<Small Component Primitive Count>\n 2\n</Small Component Primitive Count>\n"
        "<Small Component Primitive Centers>\n 1 2\n</Small Component Primitive Centers>\n"
        "<Small Component Primitive Types>\n 2 2\n</Small Component Primitive Types>\n"
        "<Small Component Primitive Exponents>\n 3.5 3.5\n</Small Component Primitive Exponents>\n"
        "<Small Component Primitive Exponents Lx Ly Lz>\n 1 0 0\n 1 0 0\n</Small Component Primitive Exponents Lx Ly Lz>\n"
        "<Kramers Spinor Count>\n 2\n</Kramers Spinor Count>\n"
        "<Kramers Pair Spinor Count>\n 1\n</Kramers Pair Spinor Count>\n"
        "<Quaternion Kramers Spinor Basis>\n"
        "<Spinor Number>\n 1\n</Spinor Number>\n 1 1 -0.5 0.0 1\n"
        "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n 0.0 0 0 0\n 0.0 0 0 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n 0.0 0 0 0\n 0.0 0 0 0\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Spinor Number>\n 2\n</Spinor Number>\n 1 -1 -0.5 0.0 1\n"
        "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n 0 0 0.0 0\n 0 0 0.0 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n 0 0 0.0 0\n 0 0 0.0 0\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "</Quaternion Kramers Spinor Basis>\n"
        "<Kramers State Specific Spinor 1-RDMs>\n<KRDM Block>\n 1 CI_UNRELAXED 2\n"
        "<Real Part>\n 0 0 0 0\n</Real Part>\n<Imag Part>\n 0 0 0 0\n</Imag Part>\n</KRDM Block>\n"
        "</Kramers State Specific Spinor 1-RDMs>\n"
        "</Relativistic 4c and X2C Spinor Blocks>\n"
        "<End of WFX File>\n");
    return !ferror(fp) && fclose(fp) == 0;
}

static int scale_4c_h5_spinors(const char *path, double factor)
{
#ifdef AIM_HAVE_HDF5
    static const char *const datasets[] = {
        "/orbitals/spinor_basis/large_alpha_beta_re_im",
        "/orbitals/spinor_basis/small_alpha_beta_re_im"
    };
    hid_t file = H5Fopen(path, H5F_ACC_RDWR, H5P_DEFAULT);
    if (file < 0) return 0;
    int ok = 1;
    int found_large = 0;
    for (size_t i = 0; ok && i < sizeof(datasets) / sizeof(datasets[0]); ++i) {
        htri_t exists = H5Lexists(file, datasets[i], H5P_DEFAULT);
        if (exists < 0) { ok = 0; break; }
        if (exists == 0) continue;
        hid_t dataset = H5Dopen2(file, datasets[i], H5P_DEFAULT);
        hid_t space = (dataset >= 0) ? H5Dget_space(dataset) : -1;
        hssize_t count = (space >= 0) ? H5Sget_simple_extent_npoints(space) : -1;
        if (count <= 0 || (uintmax_t)count > (uintmax_t)(SIZE_MAX / sizeof(double))) {
            ok = 0;
        } else {
            size_t n = (size_t)count;
            double *values = (double *)malloc(n * sizeof(double));
            if (!values) {
                ok = 0;
            } else {
                if (H5Dread(dataset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, values) < 0) {
                    ok = 0;
                } else {
                    for (size_t j = 0; j < n; ++j) values[j] *= factor;
                    if (H5Dwrite(dataset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, values) < 0) ok = 0;
                }
                free(values);
            }
        }
        if (i == 0 && ok) found_large = 1;
        if (space >= 0 && H5Sclose(space) < 0) ok = 0;
        if (dataset >= 0 && H5Dclose(dataset) < 0) ok = 0;
    }
    if (H5Fclose(file) < 0) ok = 0;
    return ok && found_large;
#else
    (void)path;
    (void)factor;
    return 0;
#endif
}

static int reshape_approx_t_nodes_rank2(const char *path)
{
#ifdef AIM_HAVE_HDF5
    const char *dataset_path = "/approx_density/t_nodes";
    hid_t file = H5Fopen(path, H5F_ACC_RDWR, H5P_DEFAULT);
    if (file < 0) return 0;
    hid_t dataset = H5Dopen2(file, dataset_path, H5P_DEFAULT);
    hid_t space = dataset >= 0 ? H5Dget_space(dataset) : -1;
    hsize_t original_dims[1] = {0};
    const int rank = space >= 0 ? H5Sget_simple_extent_ndims(space) : -1;
    hssize_t count = rank == 1 ? H5Sget_simple_extent_npoints(space) : -1;
    if (rank == 1 && H5Sget_simple_extent_dims(space, original_dims, NULL) != 1) count = -1;
    int ok = count > 0 && (uintmax_t)count <= SIZE_MAX / sizeof(double);
    double *values = ok ? (double *)malloc((size_t)count * sizeof(double)) : NULL;
    if (ok && !values) ok = 0;
    if (ok && H5Dread(dataset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, values) < 0) ok = 0;
    if (space >= 0 && H5Sclose(space) < 0) ok = 0;
    if (dataset >= 0 && H5Dclose(dataset) < 0) ok = 0;
    if (ok && H5Ldelete(file, dataset_path, H5P_DEFAULT) < 0) ok = 0;
    hsize_t malformed_dims[2] = {1, original_dims[0]};
    hid_t malformed_space = ok ? H5Screate_simple(2, malformed_dims, NULL) : -1;
    hid_t malformed_dataset = malformed_space >= 0
                                  ? H5Dcreate2(file, dataset_path, H5T_IEEE_F64LE, malformed_space,
                                               H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
    if (malformed_dataset < 0 || H5Dwrite(malformed_dataset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL,
                                          H5P_DEFAULT, values) < 0) ok = 0;
    if (malformed_dataset >= 0 && H5Dclose(malformed_dataset) < 0) ok = 0;
    if (malformed_space >= 0 && H5Sclose(malformed_space) < 0) ok = 0;
    free(values);
    if (H5Fclose(file) < 0) ok = 0;
    return ok;
#else
    (void)path;
    return 0;
#endif
}

static int write_ecp_hollow_core_wfx(const char *path)
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    double cp = pow(2.0 * 1.2 / 3.14159265358979323846, 0.75) * 2.0 * sqrt(1.2);
    double cs = pow(2.0 * 1.1 / 3.14159265358979323846, 0.75);
    fprintf(fp,
        "<Title>\n Hollow-Core ECP Valence Test\n</Title>\n"
        "<Keywords>\n GTO\n</Keywords>\n"
        "<Number of Nuclei>\n 2\n</Number of Nuclei>\n"
        "<Number of Primitives>\n 4\n</Number of Primitives>\n"
        "<Number of Occupied Molecular Orbitals>\n 4\n</Number of Occupied Molecular Orbitals>\n"
        "<Net Charge>\n 0.0\n</Net Charge>\n"
        "<Number of Electrons>\n 8\n</Number of Electrons>\n"
        "<Atomic Numbers>\n 53 1\n</Atomic Numbers>\n"
        "<Nuclear Charges>\n 7.0 1.0\n</Nuclear Charges>\n"
        "<Nuclear Cartesian Coordinates>\n 0.0 0.0 0.0\n 0.0 0.0 3.5\n</Nuclear Cartesian Coordinates>\n"
        "<Primitive Centers>\n 1 1 1 2\n</Primitive Centers>\n"
        "<Primitive Types>\n 2 3 4 1\n</Primitive Types>\n"
        "<Primitive Exponents>\n 1.2 1.2 1.2 1.1\n</Primitive Exponents>\n"
        "<Molecular Orbital Occupation Numbers>\n 2.0 2.0 2.0 2.0\n</Molecular Orbital Occupation Numbers>\n"
        "<Molecular Orbital Primitive Coefficients>\n"
        "<MO Number>\n 1\n</MO Number>\n %.17g 0.0 0.0 0.0\n"
        "<MO Number>\n 2\n</MO Number>\n 0.0 %.17g 0.0 0.0\n"
        "<MO Number>\n 3\n</MO Number>\n 0.0 0.0 %.17g 0.0\n"
        "<MO Number>\n 4\n</MO Number>\n 0.0 0.0 0.0 %.17g\n"
        "</Molecular Orbital Primitive Coefficients>\n"
        "<End of WFX File>\n",
        cp, cp, cp, cs);
    return !ferror(fp) && fclose(fp) == 0;
}

int main(void)
{
    if (!aim_has_hdf5()) {
        aim_test_skip("test_h5_workflows (libaim built without HDF5)");
        return aim_test_status(0);
    }

    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "aim_ctx_create");

    char wfx_he2[1024], wfx_hehp[1024], wfx_unavail[1024], wfx_unassigned[1024];
    char h5_he2[1024], h5_hehp[1024], h5_bundle[1024], wfx_rt[1024];
    char aug_wfx_he2[1024], aug_wfx_hehp[1024], reimp_h5[1024], unavail_h5[1024], unassigned_h5[1024];
    char spec_he2[1088], spec_hehp[1088];

    snprintf(wfx_he2, sizeof(wfx_he2), "%s/tests/data/he2_8bohr_631g.wfx", AIM_SOURCE_DIR);
    snprintf(wfx_hehp, sizeof(wfx_hehp), "%s/test_h5wf_hehp_src.wfx", AIM_BINARY_DIR);
    snprintf(wfx_unavail, sizeof(wfx_unavail), "%s/test_h5wf_unavail.wfx", AIM_BINARY_DIR);
    snprintf(wfx_unassigned, sizeof(wfx_unassigned), "%s/test_h5wf_unassigned.wfx", AIM_BINARY_DIR);
    snprintf(h5_he2, sizeof(h5_he2), "%s/test_h5wf_he2.h5", AIM_BINARY_DIR);
    snprintf(h5_hehp, sizeof(h5_hehp), "%s/test_h5wf_hehp.aimh5", AIM_BINARY_DIR);
    snprintf(h5_bundle, sizeof(h5_bundle), "%s/test_h5wf_bundle.h5", AIM_BINARY_DIR);
    snprintf(wfx_rt, sizeof(wfx_rt), "%s/test_h5wf_he2_rt.wfx", AIM_BINARY_DIR);
    snprintf(aug_wfx_he2, sizeof(aug_wfx_he2), "%s/test_h5wf_he2_aug.wfx", AIM_BINARY_DIR);
    snprintf(aug_wfx_hehp, sizeof(aug_wfx_hehp), "%s/test_h5wf_hehp_aug.wfx", AIM_BINARY_DIR);
    snprintf(reimp_h5, sizeof(reimp_h5), "%s/test_h5wf_reimp.h5", AIM_BINARY_DIR);
    snprintf(unavail_h5, sizeof(unavail_h5), "%s/test_h5wf_unavail.h5", AIM_BINARY_DIR);
    snprintf(unassigned_h5, sizeof(unassigned_h5), "%s/test_h5wf_unassigned.h5", AIM_BINARY_DIR);
    snprintf(spec_he2, sizeof(spec_he2), "%s#he2", h5_bundle);
    snprintf(spec_hehp, sizeof(spec_hehp), "%s#hehp", h5_bundle);

    (void)remove(wfx_hehp);
    (void)remove(wfx_unavail);
    (void)remove(wfx_unassigned);
    (void)remove(h5_he2);
    (void)remove(h5_hehp);
    (void)remove(h5_bundle);
    (void)remove(wfx_rt);
    (void)remove(aug_wfx_he2);
    (void)remove(aug_wfx_hehp);
    (void)remove(reimp_h5);
    (void)remove(unavail_h5);
    (void)remove(unassigned_h5);

    CHECK(write_polar_hehp_wfx(wfx_hehp), "write_polar_hehp_wfx");

    /* 1. Standalone per-test .h5 and .aimh5 workflows */
    CHECK(aim_wfx_to_h5(wfx_he2, h5_he2) == AIM_OK, "wfx_to_h5 standalone .h5");
    CHECK(aim_wfx_to_h5(wfx_hehp, h5_hehp) == AIM_OK, "wfx_to_h5 standalone .aimh5");
    CHECK(aim_is_h5_file(h5_he2) == 1 && aim_is_h5_file(h5_hehp) == 1, "aim_is_h5_file on both extensions");

    int32_t lv_lo = 0, lv_hi = 0;
    CHECK(aim_h5_get_file_libver(h5_he2, &lv_lo, &lv_hi) == AIM_OK &&
              lv_lo == AIM_H5_LIBVER_V110 && lv_hi == AIM_H5_LIBVER_V110,
          "default standalone libver is V110");

    int32_t fmt = 0, rep_perm = 0, st = 0;
    double oerr = 1.0;
    aim_wfn *w_he2_direct = aim_wfn_load_file(h5_he2, &fmt, &oerr, &rep_perm, &st);
    CHECK(w_he2_direct != NULL && st == AIM_OK && fmt == AIM_FMT_H5, "detect AIM_FMT_H5");
    aim_wfn_destroy(w_he2_direct);

    int32_t ncps = 0, nat = 0;
    CHECK(aim_h5_run_project(ctx, h5_he2, 1, 2, &ncps, &nat) == AIM_OK && ncps >= 3 && nat == 2,
          "run standalone .h5 project");
    {
        char partition[48] = {0};
        aim_h5_bie_status_record bie_status;
        memset(&bie_status, 0, sizeof(bie_status));
        CHECK(aim_h5_read_bie_partition(h5_he2, partition, sizeof(partition), NULL) == AIM_OK &&
              strcmp(partition, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_RAY) == 0 &&
              aim_h5_read_bie_status(h5_he2, &bie_status) == AIM_OK &&
              strcmp(bie_status.status, "available") == 0 && bie_status.recorded == 1,
              "the default supported two-centre route records canonical ray BIE");
    }
    CHECK(aim_h5_run_project(ctx, h5_hehp, 1, 2, &ncps, &nat) == AIM_OK && ncps >= 3 && nat == 2,
          "run standalone .aimh5 project");

    h5_mol_snapshot snap_he2, snap_hehp;
    CHECK(capture_snapshot(h5_he2, &snap_he2, 4.0), "capture standalone He2 snapshot");
    CHECK(capture_snapshot(h5_hehp, &snap_hehp, 2.0), "capture standalone HeH+ snapshot");

    /* 2. Multi-molecule .h5 library bundle (#he2 + #hehp) */
    CHECK(aim_h5_project_create(h5_bundle, "AIM DIRAC Test Workflow Bundle") == AIM_OK,
          "aim_h5_project_create");
    CHECK(aim_h5_add_wfx_molecule(h5_bundle, "he2", wfx_he2) == AIM_OK, "add #he2");
    CHECK(aim_h5_add_wfx_molecule(h5_bundle, "hehp", wfx_hehp) == AIM_OK, "add #hehp");

    int32_t mcnt = 0;
    char mid0[64], mid1[64];
    CHECK(aim_h5_molecule_count(h5_bundle, &mcnt) == AIM_OK && mcnt == 2, "molecule_count == 2");
    CHECK(aim_h5_molecule_id(h5_bundle, 0, (int32_t)sizeof(mid0), mid0) == AIM_OK && strcmp(mid0, "he2") == 0,
          "molecule_id[0] == he2");
    CHECK(aim_h5_molecule_id(h5_bundle, 1, (int32_t)sizeof(mid1), mid1) == AIM_OK && strcmp(mid1, "hehp") == 0,
          "molecule_id[1] == hehp");
    CHECK(aim_h5_get_file_libver(h5_bundle, &lv_lo, &lv_hi) == AIM_OK &&
              lv_lo == AIM_H5_LIBVER_V110 && lv_hi == AIM_H5_LIBVER_V110,
          "bundle libver is V110");

    int32_t n_done = 0;
    CHECK(aim_h5_run_all_molecules(ctx, h5_bundle, 1, 2, &n_done) == AIM_OK && n_done == 2,
          "run_all_molecules completed 2 molecules");

    h5_mol_snapshot bundle_he2, bundle_hehp;
    CHECK(capture_snapshot(spec_he2, &bundle_he2, 4.0), "capture bundle#he2 snapshot");
    CHECK(capture_snapshot(spec_hehp, &bundle_hehp, 2.0), "capture bundle#hehp snapshot");

    CHECK(snap_he2.n_cps == bundle_he2.n_cps &&
              snap_he2.n_paths == bundle_he2.n_paths &&
              snap_he2.n_basis == bundle_he2.n_basis &&
              snap_he2.n_peaks == bundle_he2.n_peaks &&
              fabs(snap_he2.atoms[0].N - bundle_he2.atoms[0].N) < 1e-12 &&
              fabs(snap_he2.atoms[0].E_BIE - bundle_he2.atoms[0].E_BIE) < 1e-12 &&
              fabs(snap_he2.e_intra0 - bundle_he2.e_intra0) < 1e-12 &&
              fabs(snap_he2.core_energy - bundle_he2.core_energy) < 1e-13 &&
              fabs(snap_he2.overlap_diag0 - bundle_he2.overlap_diag0) < 1e-14 &&
              fabs(snap_he2.cartoon_rho_probe - bundle_he2.cartoon_rho_probe) < 1e-14,
          "standalone .h5 vs bundle#he2 exact parity");

    CHECK(snap_hehp.n_cps == bundle_hehp.n_cps &&
              snap_hehp.n_paths == bundle_hehp.n_paths &&
              snap_hehp.n_basis == bundle_hehp.n_basis &&
              snap_hehp.n_peaks == bundle_hehp.n_peaks &&
              fabs(snap_hehp.atoms[0].N - bundle_hehp.atoms[0].N) < 1e-12 &&
              fabs(snap_hehp.atoms[1].N - bundle_hehp.atoms[1].N) < 1e-12 &&
              fabs(snap_hehp.atoms[0].E_BIE - bundle_hehp.atoms[0].E_BIE) < 1e-12 &&
              fabs(snap_hehp.e_intra0 - bundle_hehp.e_intra0) < 1e-12 &&
              fabs(snap_hehp.core_energy - bundle_hehp.core_energy) < 1e-13 &&
              fabs(snap_hehp.overlap_diag1 - bundle_hehp.overlap_diag1) < 1e-14 &&
              fabs(snap_hehp.cartoon_rho_probe - bundle_hehp.cartoon_rho_probe) < 1e-14,
          "standalone .aimh5 vs bundle#hehp exact parity");

    /* 3. Extract molecule back to .wfx and verify < 1e-13 density parity */
    CHECK(aim_h5_extract_molecule_wfx(h5_bundle, "he2", wfx_rt) == AIM_OK,
          "aim_h5_extract_molecule_wfx");
    aim_wfn *w_orig = aim_wfn_load_wfx(wfx_he2, &st);
    aim_wfn *w_rt = aim_wfn_load_wfx(wfx_rt, &st);
    aim_wfn *w_frag = aim_wfn_load_file(spec_he2, &fmt, &oerr, &rep_perm, &st);
    CHECK(w_orig != NULL && w_rt != NULL && w_frag != NULL && fmt == AIM_FMT_H5,
          "load original, extracted wfx, and bundle#he2");

    const double probes[3][3] = {
        {0.0, 0.0, -3.5},
        {0.15, -0.22, 0.0},
        {-0.3, 0.4, 3.8}
    };
    double rho_orig[3] = {0}, rho_rt[3] = {0}, rho_frag[3] = {0};
    CHECK(aim_eval_density_batch(ctx, w_orig, 3, &probes[0][0], 0, 0, rho_orig, NULL, NULL, NULL, NULL, NULL) == AIM_OK &&
              aim_eval_density_batch(ctx, w_rt, 3, &probes[0][0], 0, 0, rho_rt, NULL, NULL, NULL, NULL, NULL) == AIM_OK &&
              aim_eval_density_batch(ctx, w_frag, 3, &probes[0][0], 0, 0, rho_frag, NULL, NULL, NULL, NULL, NULL) == AIM_OK,
          "evaluate densities for round-trip comparison");
    for (int i = 0; i < 3; ++i) {
        CHECK(fabs(rho_orig[i] - rho_rt[i]) < 1e-13, "wfx <-> h5 extracted density parity < 1e-13");
        CHECK(fabs(rho_orig[i] - rho_frag[i]) < 1e-13, "wfx vs bundle#he2 density parity < 1e-13");
    }

    aim_wfn_destroy(w_orig);
    aim_wfn_destroy(w_rt);
    aim_wfn_destroy(w_frag);

    /* 4. Bidirectional augmented .wfx (<AIM ...> blocks) round-trip */
    CHECK(aim_wfx_augment_from_h5(wfx_he2, h5_he2, aug_wfx_he2) == AIM_OK, "aim_wfx_augment_from_h5");
    CHECK(aim_h5_to_wfx(h5_hehp, aug_wfx_hehp) == AIM_OK, "aim_h5_to_wfx with AIM blocks");
    static const char *const required_aim_tags[5] = {
        "<AIM Results Summary>", "<AIM Critical Points>", "<AIM Atomic Basins>",
        "<AIM BIE>", "<AIM Traced Paths>"
    };
    CHECK(file_contains_all_tags(aug_wfx_he2, required_aim_tags, 5), "aug_wfx_he2 contains all <AIM ...> blocks");
    CHECK(file_contains_all_tags(aug_wfx_hehp, required_aim_tags, 5), "aug_wfx_hehp contains all <AIM ...> blocks");

    aim_wfn *w_aug = aim_wfn_load_file(aug_wfx_he2, &fmt, &oerr, &rep_perm, &st);
    CHECK(w_aug != NULL && st == AIM_OK, "aim_wfn_load_file loads augmented .wfx");
    aim_wfn_destroy(w_aug);

    CHECK(aim_wfx_to_h5(aug_wfx_hehp, reimp_h5) == AIM_OK, "aim_wfx_to_h5 reimports <AIM ...> blocks");
    {
        int32_t rcps = 0, rnat = 0, rhbie = 0, rnp = 0, rnpts = 0, ri_r = 0, ri_c = 0;
        aim_cp rcps_arr[16];
        aim_cp_search_report rcp_rep;
        aim_atom_result ratoms[4];
        aim_basin_error rerrs[4];
        aim_h5_traced_path_meta rpaths[32];
        double re_intra[4] = {0.0, 0.0, 0.0, 0.0};
        memset(rcps_arr, 0, sizeof(rcps_arr));
        memset(&rcp_rep, 0, sizeof(rcp_rep));
        memset(ratoms, 0, sizeof(ratoms));
        memset(rerrs, 0, sizeof(rerrs));
        memset(rpaths, 0, sizeof(rpaths));
        CHECK(aim_h5_read_topology(reimp_h5, &rcps, 16, rcps_arr, &rcp_rep) == AIM_OK &&
                  rcps == snap_hehp.n_cps &&
                  rcp_rep.counts_nbrc[0] == snap_hehp.cp_rep.counts_nbrc[0] &&
                  rcp_rep.counts_nbrc[1] == snap_hehp.cp_rep.counts_nbrc[1] &&
                  rcp_rep.euler == snap_hehp.cp_rep.euler,
              "reimp_h5 topology parity");
        CHECK(aim_h5_read_basins(reimp_h5, &rnat, &rhbie, 4, ratoms, rerrs) == AIM_OK &&
                  rnat == snap_hehp.n_atoms && rhbie == 1 &&
                  fabs(ratoms[0].N - snap_hehp.atoms[0].N) < 1e-13 &&
                  fabs(ratoms[1].N - snap_hehp.atoms[1].N) < 1e-13 &&
                  fabs(ratoms[0].G - snap_hehp.atoms[0].G) < 1e-13 &&
                  fabs(ratoms[0].E_BIE - snap_hehp.atoms[0].E_BIE) < 1e-13,
              "reimp_h5 basins parity < 1e-13");
        CHECK(aim_h5_read_bie_matrix(reimp_h5, "e_intra", &ri_r, &ri_c, 4, re_intra) == AIM_OK &&
                  ri_r == 2 && ri_c == 1 && fabs(re_intra[0] - snap_hehp.e_intra0) < 1e-13,
              "reimp_h5 e_intra parity < 1e-13");
        CHECK(aim_h5_read_traced_paths(reimp_h5, &rnp, &rnpts, 32, rpaths, 0, NULL, NULL, NULL) == AIM_OK &&
                  rnp == snap_hehp.n_paths && rnpts == snap_hehp.total_path_pts,
              "reimp_h5 traced_paths parity");
    }

    /* 5. AIM_H5_BIE_AUTO fallback vs AIM_H5_BIE_ON strict refusal */
    CHECK(write_unavail_pair_hehp_wfx(wfx_unavail), "write_unavail_pair_hehp_wfx");
    CHECK(aim_wfx_to_h5(wfx_unavail, unavail_h5) == AIM_OK, "wfx_to_h5 unavail pair");
    CHECK(aim_h5_run_project(ctx, unavail_h5, AIM_H5_BIE_ON, 0, &ncps, &nat) == AIM_ERR_UNSUPPORTED,
          "AIM_H5_BIE_ON returns AIM_ERR_UNSUPPORTED");
    CHECK(aim_h5_run_project(ctx, unavail_h5, AIM_H5_BIE_AUTO, 0, &ncps, &nat) == AIM_OK &&
              ncps > 0 && nat == 2,
          "AIM_H5_BIE_AUTO succeeds cleanly");
    {
        int32_t u_nat = 0, u_bie = 1;
        char partition[48] = {0};
        aim_h5_bie_status_record bie_status;
        int32_t pair_fmt = 0, pair_perm = 0, pair_status = AIM_OK;
        double pair_ortho_err = 0.0;
        char pair_reason[64] = {0};
        aim_wfn *pair_wfn = aim_wfn_load_file(unavail_h5, &pair_fmt, &pair_ortho_err, &pair_perm, &pair_status);
        const int has_pair_reason = pair_wfn &&
            aim_wfn_pair_density_unavailable(pair_wfn, pair_reason, sizeof(pair_reason)) == 1;
        memset(&bie_status, 0, sizeof(bie_status));
        CHECK(aim_h5_read_basins(unavail_h5, &u_nat, &u_bie, 0, NULL, NULL) == AIM_OK &&
                  u_nat == 2 && u_bie == 0 &&
                  aim_h5_read_bie_partition(unavail_h5, partition, sizeof(partition), NULL) == AIM_ERR_UNSUPPORTED &&
                  aim_h5_read_bie_status(unavail_h5, &bie_status) == AIM_OK &&
                  strcmp(bie_status.status, "unavailable") == 0 && bie_status.recorded == 1 &&
                  has_pair_reason && strcmp(bie_status.reason, pair_reason) == 0,
              "AIM_H5_BIE_AUTO keeps populations, writes no component-sum partition, and preserves the pair reason");
        aim_wfn_destroy(pair_wfn);
    }

    /* Missing attractors and zero-charge centers do not have basin panels. The proton lies inside the He basin, which
     * holds it (CONVENTIONS.md K3): a multi-nuclear basin, reported and not a failed run. A nucleus on a zero-flux
     * surface, which no basin holds, stays a warning (test_basins_k3). */
    CHECK(write_unassigned_centers_wfx(wfx_unassigned), "write_unassigned_centers_wfx");
    CHECK(aim_wfx_to_h5(wfx_unassigned, unassigned_h5) == AIM_OK,
          "wfx_to_h5 unassigned centers");
    CHECK(aim_h5_run_project(ctx, unassigned_h5, AIM_H5_BIE_OFF, 0, &ncps, &nat) == AIM_OK &&
              ncps == 1 && nat == 3,
          "a positive nucleus without an attractor, inside another basin, is held by it and is not a project warning");
    {
        int32_t unassigned_nat = 0, unassigned_bie = 1;
        aim_atom_result unassigned_atoms[3];
        aim_basin_error unassigned_errors[3];
        CHECK(aim_h5_read_basins(unassigned_h5, &unassigned_nat, &unassigned_bie, 3,
                                 unassigned_atoms, unassigned_errors) == AIM_OK &&
                  unassigned_nat == 3 && unassigned_bie == 0 &&
                  fabs(unassigned_atoms[0].N - 2.0) < 1e-8 &&
                  fabs(unassigned_atoms[1].N) < 1e-12 &&
                  fabs(unassigned_atoms[2].N) < 1e-12 &&
                  unassigned_errors[1].n_unconverged_panels == 0 &&
                  unassigned_errors[2].n_unconverged_panels == 0,
              "non-basin center rows do not inherit a basin integration failure");
        CHECK(unassigned_atoms[0].host_basin == 0 && fabs(unassigned_atoms[0].nuclear_charge - 3.0) < 1e-12 &&
                  unassigned_atoms[1].host_basin == 1 && unassigned_atoms[1].nuclear_charge == 0.0 &&
                  unassigned_atoms[2].host_basin == 0,
              "the proton without an attractor is held by the basin of He, whose charge is that of both nuclei");
        const int64_t base_points = unassigned_errors[0].n_points;
        aim_h5_project_options scaled_options = {0};
        scaled_options.compute_bie = AIM_H5_BIE_OFF;
        scaled_options.scale_factor = 1.5;
        CHECK(aim_h5_run_project_ext(ctx, unassigned_h5, &scaled_options, &ncps, &nat) == AIM_OK &&
                  ncps == 1 && nat == 3,
              "scaled Becke refinement keeps the held nucleus without a warning");
        CHECK(aim_h5_read_basins(unassigned_h5, &unassigned_nat, &unassigned_bie, 3,
                                 unassigned_atoms, unassigned_errors) == AIM_OK &&
                  unassigned_nat == 3 && unassigned_bie == 0 && base_points > 0 &&
                  unassigned_errors[0].n_points > base_points &&
                  unassigned_errors[1].n_unconverged_panels == 0 &&
                  unassigned_errors[2].n_unconverged_panels == 0,
              "scale_factor increases the fallback Becke grid without adding placeholder basin panels");
    }

    /* 6. Zero-electron 4c WFX -> H5 run & hollow-core ECP 1c convergence */
    {
        const char *wfx_z4c = "test_h5wf_zero4c.wfx";
        const char *h5_z4c  = "test_h5wf_zero4c.h5";
        const char *wfx_ecp = "test_h5wf_ecp_hollow.wfx";
        const char *h5_ecp  = "test_h5wf_ecp_hollow.h5";
        int32_t z_ncps = -1, z_nat = 0, zb_nat = 0, zb_bie = 0;
        int32_t e_ncps = -1, e_nat = 0, eb_nat = 0, eb_bie = 1;
        aim_atom_result zatoms[2], eatoms[2];
        aim_basin_error zerrs[2], eerrs[2];

        CHECK(write_zero_elec_4c_wfx(wfx_z4c), "write_zero_elec_4c_wfx");
        CHECK(aim_wfx_to_h5(wfx_z4c, h5_z4c) == AIM_OK, "wfx_to_h5 zero4c");
        aim_h5_project_options graph = {0};
        graph.graph_only = 1;
        graph.store_cartesian_ias = 1;
        CHECK(aim_h5_run_project_ext(ctx, h5_z4c, &graph, &z_ncps, &z_nat) == AIM_OK &&
                  z_ncps == 0 && z_nat == 0, "4c graph-only run stops before basin integration");
        int32_t graph_cps = -1, graph_bonds = -1;
        CHECK(aim_h5_read_molecular_graph(h5_z4c, &graph_cps, &graph_bonds, 0, NULL, NULL) == AIM_OK &&
                  graph_cps == 0 && graph_bonds == 0, "zero-electron 4c graph records zero edges");
        CHECK(aim_ctx_set_param_str(ctx, "basin.bie_partition", "topological_component_sum", NULL, 0) == AIM_OK,
              "select the component sum for the zero-electron four-component comparison");
        CHECK(aim_h5_run_project(ctx, h5_z4c, AIM_H5_BIE_AUTO, 0, &z_ncps, &z_nat) == AIM_OK &&
                  z_ncps == 0 && z_nat == 2,
              "zero-electron 4c project run succeeds cleanly");
        CHECK(aim_h5_read_basins(h5_z4c, &zb_nat, &zb_bie, 2, zatoms, zerrs) == AIM_OK &&
                  zb_nat == 2 && zb_bie == 1 &&
                  fabs(zatoms[0].N) < 1e-14 && fabs(zatoms[1].N) < 1e-14 &&
                  fabs((zatoms[0].E_BIE + zatoms[1].E_BIE) - (1.0 / 1.4)) < 1e-10,
              "zero-electron 4c basins preserve exact nuclear V_nn");
        CHECK(aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0) == AIM_OK,
              "restore automatic routing after the four-component comparison");

        CHECK(write_ecp_hollow_core_wfx(wfx_ecp), "write_ecp_hollow_core_wfx");
        CHECK(aim_wfx_to_h5(wfx_ecp, h5_ecp) == AIM_OK, "wfx_to_h5 ecp_hollow");
        int32_t ecp_rc = aim_h5_run_project(ctx, h5_ecp, 0, 0, &e_ncps, &e_nat);
        CHECK(ecp_rc == AIM_ERR_CONVERGE && e_nat == 2,
              "hollow-core ECP project reports unresolved topology/basin warning");
        aim_cp ecp_cps[16];
        aim_cp_search_report ecp_rep;
        CHECK(aim_h5_read_topology(h5_ecp, &e_ncps, 16, ecp_cps, &ecp_rep) == AIM_OK &&
                  ecp_rep.euler == 1 &&
                  (ecp_rep.status_flags & (AIM_CPS_DEGENERATE_POINTS | AIM_CPS_BELOW_FLOOR_ZEROS)) ==
                      (AIM_CPS_DEGENERATE_POINTS | AIM_CPS_BELOW_FLOOR_ZEROS) &&
                  (ecp_rep.status_flags & AIM_CPS_LOCAL_TEST_FAILED) == 0,
              "hollow-core ECP topology records the degeneracy without a false local-test failure");
        CHECK(aim_h5_read_basins(h5_ecp, &eb_nat, &eb_bie, 2, eatoms, eerrs) == AIM_OK &&
                  eb_nat == 2 && eb_bie == 0 &&
                  eerrs[0].n_unconverged_panels == 0 && eerrs[1].n_unconverged_panels == 0 &&
                  fabs((eatoms[0].N + eatoms[1].N) - 8.0) < 2e-3,
              "hollow-core ECP retains full-electron basin estimates with no unconverged panels");

        (void)remove(wfx_z4c);
        (void)remove(h5_z4c);
        (void)remove(wfx_ecp);
        (void)remove(h5_ecp);
    }

    /* Spinor RDM trace alone cannot detect coefficients with the wrong norm. */
    {
        char wfx_spinor[1024];
        const char *h5_spinor = "test_h5wf_spinor_population.h5";
        snprintf(wfx_spinor, sizeof(wfx_spinor), "%s/tests/data/tilted_gaussian_pair_4c.wfx", AIM_SOURCE_DIR);
        CHECK(aim_wfx_to_h5(wfx_spinor, h5_spinor) == AIM_OK, "wfx_to_h5 normalized 4c spinor fixture");
        CHECK(scale_4c_h5_spinors(h5_spinor, 0.5), "scale both 4c spinor components");
        aim_h5_project_options spinor_options = {0};
        spinor_options.compute_bie = AIM_H5_BIE_OFF;
        int32_t spinor_ncps = 0, spinor_nat = 0;
        CHECK(aim_h5_run_project_ext(ctx, h5_spinor, &spinor_options, &spinor_ncps, &spinor_nat) ==
                  AIM_ERR_CONVERGE && spinor_ncps > 0 && spinor_nat > 0,
              "4c project reports electron-count closure failure for under-normalized spinors");
        int32_t spinor_rows = 0, spinor_bie = 1;
        aim_atom_result spinor_atoms[64];
        aim_basin_error spinor_errors[64];
        CHECK(aim_h5_read_basins(h5_spinor, &spinor_rows, &spinor_bie, 64,
                                 spinor_atoms, spinor_errors) == AIM_OK && spinor_rows > 0 && spinor_bie == 0,
              "4c population closure failure preserves the unscaled basin results");
        double spinor_sum_N = 0.0;
        for (int32_t i = 0; i < spinor_rows; ++i) spinor_sum_N += spinor_atoms[i].N;
        CHECK(spinor_sum_N > 0.01 && spinor_sum_N < 1.0,
              "4c basin populations remain the raw integral of the supplied spinor field");
        (void)remove(h5_spinor);
    }

    CHECK(reshape_approx_t_nodes_rank2(h5_he2), "reshape approximate-density nodes as malformed rank-2 data");
    int32_t malformed_mad_status = AIM_OK;
    aim_multipole_approx_density *malformed_mad =
        aim_h5_load_approx_density(h5_he2, NULL, &malformed_mad_status);
    const int malformed_mad_rejected = !malformed_mad && malformed_mad_status == AIM_ERR_PARSE;
    aim_multipole_approx_density_destroy(malformed_mad);
    CHECK(malformed_mad_rejected, "approximate-density loader rejects mismatched dataset rank before reading");

    (void)remove(wfx_hehp);
    (void)remove(wfx_unavail);
    (void)remove(wfx_unassigned);
    (void)remove(h5_he2);
    (void)remove(h5_hehp);
    (void)remove(h5_bundle);
    (void)remove(wfx_rt);
    (void)remove(aug_wfx_he2);
    (void)remove(aug_wfx_hehp);
    (void)remove(reimp_h5);
    (void)remove(unavail_h5);
    (void)remove(unassigned_h5);
    aim_ctx_destroy(ctx);

    printf("PASS: test_h5_workflows (standalone .h5/.aimh5 + multi-molecule bundle + WFX<->H5 AIM round-trip + BIE_AUTO).\n");
    return 0;
}
