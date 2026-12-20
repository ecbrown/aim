/*
 * test_h5.c — Verification of AIM HDF5 v1.0 Storage Standard (.h5 / .aimh5)
 *
 * Tests (on both libaim shared library and single-file hosted aim.c copy):
 *   1. aim_has_hdf5() / aim_is_h5_file() detection and negative checks
 *      (.wfx, .wfn, missing file, non-aim_h5 plain HDF5 file).
 *   2. Explicit 1D lx, ly, lz storage inside /basis/<sector>/unrolled_primitives
 *      with ZERO keith_type or 2D lmn inside .aimh5, including deletion of
 *      /wfx_passthrough to prove structured HDF5 datasets are authoritative.
 *   3. High angular momentum (h-shell l=5, i-shell l=6) unfurling at import:
 *      both explicit <Primitive Exponents Lx Ly Lz> and third-party
 *      lexicographic h-shell auto-repair without Lx Ly Lz.
 *   4. Round-trips (.wfx -> .aimh5 -> .wfx AND direct .aimh5 loading) with
 *      format_out == AIM_FMT_H5 and max |delta_rho| < 1e-13 across:
 *        (a) Scalar GTO + external electromagnetic pulse/fields
 *        (b) ECP + <EDF> core density primitives
 *        (c) <Extended MO Count> + <State Specific 1-RDMs> + <Active 2-RDMs>
 *        (d) <Non-BO Quantum Species> (MC-AIM) via aim_mc_state_load_file
 *        (e) 4-component spinor <Quaternion Kramers Spinor Basis> + <KRDM Block>
 *            + <K2RDM Block> via aim_wfx_4c_density_load_state (+ pair density)
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef AIM_HAVE_HDF5
#  include <hdf5.h>
#  if !defined(_WIN32)
#    include <pthread.h>
#  endif

static int write_text_file(const char *path, const char *text)
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    size_t n = strlen(text);
    size_t nw = fwrite(text, 1u, n, fp);
    return fclose(fp) == 0 && nw == n;
}

static int set_h5_i32_scalar(const char *path, const char *dataset_path, int32_t value)
{
    hid_t file = H5Fopen(path, H5F_ACC_RDWR, H5P_DEFAULT);
    hid_t dataset = file >= 0 ? H5Dopen2(file, dataset_path, H5P_DEFAULT) : -1;
    int ok = dataset >= 0 &&
        H5Dwrite(dataset, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, &value) >= 0;
    if (dataset >= 0) H5Dclose(dataset);
    if (file >= 0) H5Fclose(file);
    return ok;
}

static int get_h5_f64_scalar(const char *path, const char *dataset_path, double *value)
{
    hid_t file = H5Fopen(path, H5F_ACC_RDONLY, H5P_DEFAULT);
    hid_t dataset = file >= 0 ? H5Dopen2(file, dataset_path, H5P_DEFAULT) : -1;
    int ok = dataset >= 0 && value &&
        H5Dread(dataset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, value) >= 0;
    if (dataset >= 0) H5Dclose(dataset);
    if (file >= 0) H5Fclose(file);
    return ok;
}

static int file_contains_text(const char *path, const char *needle)
{
    FILE *fp = fopen(path, "rb");
    if (!fp || fseek(fp, 0, SEEK_END) != 0) {
        if (fp) fclose(fp);
        return -1;
    }
    long length = ftell(fp);
    if (length < 0 || (uintmax_t)length >= SIZE_MAX || fseek(fp, 0, SEEK_SET) != 0) {
        fclose(fp);
        return -1;
    }
    char *buffer = (char *)malloc((size_t)length + 1u);
    if (!buffer) {
        fclose(fp);
        return -1;
    }
    size_t count = fread(buffer, 1u, (size_t)length, fp);
    int ok = !ferror(fp) && count == (size_t)length;
    fclose(fp);
    buffer[count] = '\0';
    int found = ok ? (strstr(buffer, needle) != NULL) : -1;
    free(buffer);
    return found;
}

static const double g_probes[4][3] = {
    { 0.13, -0.27,  0.41},
    {-0.35,  0.19, -0.52},
    { 0.48,  0.31,  0.17},
    {-0.11, -0.44,  0.89}
};

static int compare_wfn_density(
    aim_ctx *ctx, const aim_wfn *a, const aim_wfn *b, const char *label, double tol)
{
    if (!a || !b) {
        fprintf(stderr, "FAIL [%s]: NULL wfn pointer\n", label);
        return 0;
    }
    double rho_a[4] = {0}, rho_b[4] = {0};
    double g_a[12] = {0}, g_b[12] = {0};
    double h_a[36] = {0}, h_b[36] = {0};
    double lap_a[4] = {0}, lap_b[4] = {0};
    double G_a[4] = {0}, G_b[4] = {0};
    double K_a[4] = {0}, K_b[4] = {0};
    int32_t rc1 = aim_eval_density_batch(ctx, a, 4, &g_probes[0][0], 2, 1, rho_a, g_a, h_a, lap_a, G_a, K_a);
    int32_t rc2 = aim_eval_density_batch(ctx, b, 4, &g_probes[0][0], 2, 1, rho_b, g_b, h_b, lap_b, G_b, K_b);
    if (rc1 != AIM_OK || rc2 != AIM_OK) {
        fprintf(stderr, "FAIL [%s]: batch eval status %d vs %d\n", label, (int)rc1, (int)rc2);
        return 0;
    }
    double max_dr = 0.0, max_dg = 0.0, max_dG = 0.0;
    for (int i = 0; i < 4; ++i) {
        double dr = fabs(rho_a[i] - rho_b[i]);
        double dG = fabs(G_a[i] - G_b[i]);
        if (!isfinite(dr) || !isfinite(dG)) return 0;
        if (dr > max_dr) max_dr = dr;
        if (dG > max_dG) max_dG = dG;
        for (int k = 0; k < 3; ++k) {
            double dg = fabs(g_a[3 * i + k] - g_b[3 * i + k]);
            if (!isfinite(dg)) return 0;
            if (dg > max_dg) max_dg = dg;
        }
    }
    if (!isfinite(max_dr) || max_dr > tol || max_dg > tol || max_dG > tol) {
        fprintf(stderr, "FAIL [%s]: max|drho|=%.3e max|dgrad|=%.3e max|dG|=%.3e (tol=%.1e)\n",
                label, max_dr, max_dg, max_dG, tol);
        return 0;
    }
    return 1;
}

static int create_plain_non_aim_h5_h5(const char *path)
{
    hid_t fid = H5Fcreate(path, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    if (fid < 0) return 0;
    hsize_t d1[1] = {2};
    double vals[2] = {1.0, 2.0};
    hid_t sid = H5Screate_simple(1, d1, NULL);
    hid_t did = (sid >= 0) ? H5Dcreate2(fid, "plain_data", H5T_IEEE_F64LE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
    if (did >= 0) {
        (void)H5Dwrite(did, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, vals);
        H5Dclose(did);
    }
    if (sid >= 0) H5Sclose(sid);
    H5Fclose(fid);
    return did >= 0;
}

static int create_empty_rdm_collection(hid_t rdm, const char *name, int add_extra_child)
{
    hid_t group = H5Gcreate2(rdm, name, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    hid_t space = H5Screate(H5S_SCALAR);
    hid_t attr = group >= 0 && space >= 0
        ? H5Acreate2(group, "record_count", H5T_STD_I64LE, space, H5P_DEFAULT, H5P_DEFAULT) : -1;
    int64_t count = 0;
    int ok = attr >= 0 && H5Awrite(attr, H5T_NATIVE_INT64, &count) >= 0;
    hid_t extra = -1;
    if (ok && add_extra_child)
        extra = H5Gcreate2(group, "unlisted_state", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (add_extra_child && extra < 0) ok = 0;
    if (extra >= 0) H5Gclose(extra);
    if (attr >= 0) H5Aclose(attr);
    if (space >= 0) H5Sclose(space);
    if (group >= 0) H5Gclose(group);
    return ok;
}

static int add_unaccounted_rdm_state(const char *path)
{
    hid_t file = H5Fopen(path, H5F_ACC_RDWR, H5P_DEFAULT);
    hid_t rdm = file >= 0
        ? (H5Lexists(file, "rdm", H5P_DEFAULT) > 0
            ? H5Gopen2(file, "rdm", H5P_DEFAULT)
            : H5Gcreate2(file, "rdm", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT))
        : -1;
    hid_t space = -1, schema = -1;
    int ok = rdm >= 0;
    if (ok) {
        space = H5Screate(H5S_SCALAR);
        schema = space >= 0
            ? H5Dcreate2(rdm, "schema_version", H5T_STD_I32LE, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT)
            : -1;
        int32_t version = 1;
        ok = schema >= 0 && H5Dwrite(schema, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, &version) >= 0;
    }
    if (ok) ok = create_empty_rdm_collection(rdm, "state_catalog", 1) &&
                 create_empty_rdm_collection(rdm, "tensors", 0) &&
                 create_empty_rdm_collection(rdm, "basis_roots", 0) &&
                 create_empty_rdm_collection(rdm, "basis_maps", 0) &&
                 create_empty_rdm_collection(rdm, "coverage", 0);
    if (schema >= 0) H5Dclose(schema);
    if (space >= 0) H5Sclose(space);
    if (rdm >= 0) H5Gclose(rdm);
    if (file >= 0) H5Fclose(file);
    return ok;
}

static int check_4c_operator_labels(const char *path)
{
    const char *const labels[] = {"4C-DC", "4C-DCG", "4C-DCB", "UNKNOWN"};
    const uint32_t expected[] = {AIM_4C_BIE_COULOMB, AIM_4C_BIE_GAUNT, AIM_4C_BIE_BREIT, 0};
    hid_t type = H5Tcopy(H5T_C_S1), space = H5Screate(H5S_SCALAR);
    int ok = type >= 0 && space >= 0 && H5Tset_size(type, H5T_VARIABLE) >= 0 && H5Tset_cset(type, H5T_CSET_UTF8) >= 0;
    for (size_t i = 0; ok && i < sizeof(labels)/sizeof(labels[0]); ++i) {
        const char *field = "aim/bie/4c_energy_operator";
        hid_t f = H5Fopen(path, H5F_ACC_RDWR, H5P_DEFAULT);
        hid_t d = f >= 0 && H5Ldelete(f, field, H5P_DEFAULT) >= 0
            ? H5Dcreate2(f, field, type, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
        ok = d >= 0 && H5Dwrite(d, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, &labels[i]) >= 0;
        if (d >= 0) H5Dclose(d);
        if (f >= 0) H5Fclose(f);
        uint32_t op;
        int32_t rc = aim_h5_read_4c_energy_operator(path, &op);
        ok = ok && rc == (expected[i] ? AIM_OK : AIM_ERR_PARSE) && op == expected[i];
    }
    if (space >= 0) H5Sclose(space);
    if (type >= 0) H5Tclose(type);
    return ok;
}

static int strip_wfx_passthrough_and_check_schema(const char *path, int is_4c, int expect_n_atoms)
{
    hid_t fid = H5Fopen(path, H5F_ACC_RDWR, H5P_DEFAULT);
    if (fid < 0) return 0;
    int ok = 1;
    if (H5Lexists(fid, "wfx_passthrough", H5P_DEFAULT) > 0) {
        if (H5Ldelete(fid, "wfx_passthrough", H5P_DEFAULT) < 0) ok = 0;
    }

    if (H5Lexists(fid, "approx_density", H5P_DEFAULT) <= 0) {
        fprintf(stderr, "FAIL: missing /approx_density group\n");
        ok = 0;
    }
    if (H5Lexists(fid, "aim", H5P_DEFAULT) <= 0 || H5Lexists(fid, "qtaim", H5P_DEFAULT) > 0) {
        fprintf(stderr, "FAIL: expected /aim group and no legacy /qtaim group\n");
        ok = 0;
    }

    int32_t ib = -1;
    if (H5Aexists(fid, "index_base") <= 0) {
        ok = 0;
    } else {
        hid_t aid = H5Aopen(fid, "index_base", H5P_DEFAULT);
        if (aid < 0 || H5Aread(aid, H5T_NATIVE_INT32, &ib) < 0 || ib != 0) ok = 0;
        if (aid >= 0) H5Aclose(aid);
    }

    const char *sec = is_4c ? "/basis/electronic_large/unrolled_primitives"
                            : "/basis/electronic_scalar/unrolled_primitives";
    hid_t gu = H5Gopen2(fid, sec, H5P_DEFAULT);
    if (gu < 0) {
        ok = 0;
    } else {
        if (H5Lexists(gu, "lx", H5P_DEFAULT) <= 0 ||
            H5Lexists(gu, "ly", H5P_DEFAULT) <= 0 ||
            H5Lexists(gu, "lz", H5P_DEFAULT) <= 0 ||
            H5Lexists(gu, "center_index", H5P_DEFAULT) <= 0 ||
            H5Lexists(gu, "exponents", H5P_DEFAULT) <= 0) {
            fprintf(stderr, "FAIL: missing required dataset in %s\n", sec);
            ok = 0;
        }
        if (H5Lexists(gu, "keith_type", H5P_DEFAULT) > 0 ||
            H5Lexists(gu, "lmn", H5P_DEFAULT) > 0) {
            fprintf(stderr, "FAIL: forbidden keith_type or 2D lmn present in %s\n", sec);
            ok = 0;
        }
        hid_t dctr = H5Dopen2(gu, "center_index", H5P_DEFAULT);
        if (dctr >= 0) {
            hid_t s = H5Dget_space(dctr);
            hsize_t n = 0;
            if (s >= 0 && H5Sget_simple_extent_dims(s, &n, NULL) == 1 && n > 0) {
                int32_t *c = (int32_t *)calloc((size_t)n, sizeof(int32_t));
                if (c && H5Dread(dctr, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, c) >= 0) {
                    for (hsize_t i = 0; i < n; ++i) {
                        if (c[i] < 0 || c[i] >= expect_n_atoms) {
                            fprintf(stderr, "FAIL: non-0-based center_index %d\n", (int)c[i]);
                            ok = 0;
                            break;
                        }
                    }
                } else {
                    ok = 0;
                }
                free(c);
            } else {
                ok = 0;
            }
            if (s >= 0) H5Sclose(s);
            H5Dclose(dctr);
        } else {
            ok = 0;
        }
        H5Gclose(gu);
    }
    H5Fclose(fid);
    return ok;
}
#endif

static void make_scratch_path(char *out, size_t cap, const char *name)
{
    (void)snprintf(out, cap, "%s/%s", AIM_BINARY_DIR, name);
}

#ifdef AIM_HAVE_HDF5
static int check_exact_wfx_state_h5(aim_ctx *ctx)
{
    char wfx[1024], h5[1024], h5_no_basis[1024], project[1024];
    make_scratch_path(wfx, sizeof(wfx), "aim_h5_test_exact_state.wfx");
    make_scratch_path(h5, sizeof(h5), "aim_h5_test_exact_state.aimh5");
    make_scratch_path(h5_no_basis, sizeof(h5_no_basis), "aim_h5_test_exact_state_no_basis.aimh5");
    make_scratch_path(project, sizeof(project), "aim_h5_test_exact_state_project.aimh5");
    (void)remove(wfx);
    (void)remove(h5);
    (void)remove(h5_no_basis);
    (void)remove(project);

    const double coefficient = pow(1.0 / 3.14159265358979323846, 0.75);
    char text[8192];
    int text_length = snprintf(text, sizeof(text),
        "<Title>\n Exact State H5 Test\n</Title>\n<Keywords>\n GTO\n</Keywords>\n"
        "<Number of Nuclei>\n 1\n</Number of Nuclei>\n<Number of Primitives>\n 1\n</Number of Primitives>\n"
        "<Number of Occupied Molecular Orbitals>\n 1\n</Number of Occupied Molecular Orbitals>\n"
        "<Net Charge>\n 0.0\n</Net Charge>\n<Number of Electrons>\n 2\n</Number of Electrons>\n"
        "<Nuclear Charges>\n 2.0\n</Nuclear Charges>\n"
        "<Nuclear Cartesian Coordinates>\n 0.0 0.0 0.0\n</Nuclear Cartesian Coordinates>\n"
        "<Primitive Centers>\n 1\n</Primitive Centers>\n<Primitive Types>\n 1\n</Primitive Types>\n"
        "<Primitive Exponents>\n 0.5\n</Primitive Exponents>\n"
        "<Molecular Orbital Occupation Numbers>\n 2.0\n</Molecular Orbital Occupation Numbers>\n"
        "<Molecular Orbital Primitive Coefficients>\n<MO Number>\n 1\n</MO Number>\n %.17e\n"
        "</Molecular Orbital Primitive Coefficients>\n"
        "<AIM Extended WFX Version>\n AIM-WFX-3.0 test\n</AIM Extended WFX Version>\n"
        "<Extended MO Count>\n 1\n</Extended MO Count>\n"
        "<Extended MO Primitive Coefficients>\n<MO Number>\n 1\n</MO Number>\n %.17e\n"
        "</Extended MO Primitive Coefficients>\n"
        "<AIM RDM WFX Orbital Basis ID>\n mo_basis\n</AIM RDM WFX Orbital Basis ID>\n"
        "<AIM RDM State Catalog>\n<AIM State Identity Record>\n"
        "<AIM State ID>\n 42\n</AIM State ID>\n<AIM Has Native Root>\n 1\n</AIM Has Native Root>\n"
        "<AIM Native Root>\n 1\n</AIM Native Root>\n<AIM Native Root Index Base>\n 1\n</AIM Native Root Index Base>\n"
        "<AIM Native Root Resolved>\n 1\n</AIM Native Root Resolved>\n"
        "<AIM State Symmetry>\n A1\n</AIM State Symmetry>\n"
        "<AIM Has State Multiplicity>\n 0\n</AIM Has State Multiplicity>\n"
        "<AIM Has State Spin Projection>\n 0\n</AIM Has State Spin Projection>\n"
        "<AIM Has State Energy>\n 0\n</AIM Has State Energy>\n<AIM Has Ensemble ID>\n 0\n</AIM Has Ensemble ID>\n"
        "<AIM Has Ensemble Member>\n 0\n</AIM Has Ensemble Member>\n"
        "<AIM Has Ensemble Weight>\n 0\n</AIM Has Ensemble Weight>\n"
        "<AIM State Solved>\n 1\n</AIM State Solved>\n<AIM State Converged>\n 1\n</AIM State Converged>\n"
        "<AIM State Selected>\n 1\n</AIM State Selected>\n"
        "<AIM RDM Block Link>\n<AIM RDM Record ID>\n 7\n</AIM RDM Record ID>\n"
        "<AIM RDM Rank>\n 1\n</AIM RDM Rank>\n<AIM Density Kind>\n CI_UNRELAXED\n</AIM Density Kind>\n"
        "<AIM WFX State Ordinal>\n 1\n</AIM WFX State Ordinal>\n<AIM RDM Storage>\n RDM_BLOCK\n</AIM RDM Storage>\n"
        "</AIM RDM Block Link>\n</AIM State Identity Record>\n</AIM RDM State Catalog>\n"
        "<AIM RDM Basis Maps>\n<AIM RDM Basis Root>\n<AIM RDM Basis ID>\n primitive_basis\n</AIM RDM Basis ID>\n"
        "<AIM RDM Basis Function Count>\n 1\n</AIM RDM Basis Function Count>\n</AIM RDM Basis Root>\n"
        "<AIM RDM Basis Map>\n<AIM RDM Basis ID>\n mo_basis\n</AIM RDM Basis ID>\n"
        "<AIM RDM Parent Basis ID>\n primitive_basis\n</AIM RDM Parent Basis ID>\n"
        "<AIM State ID>\n 42\n</AIM State ID>\n"
        "<AIM RDM Parent Function Count>\n 1\n</AIM RDM Parent Function Count>\n"
        "<AIM RDM Function Count>\n 1\n</AIM RDM Function Count>\n"
        "<AIM RDM Coefficients Real>\n %.17e\n</AIM RDM Coefficients Real>\n"
        "</AIM RDM Basis Map>\n</AIM RDM Basis Maps>\n",
        coefficient, coefficient, coefficient);
    if (text_length < 0 || (size_t)text_length >= sizeof(text)) {
        fprintf(stderr, "FAIL: format exact-state WFX fixture\n");
        return 0;
    }
    const size_t remaining = sizeof(text) - (size_t)text_length;
    int tensor_length = snprintf(text + text_length, remaining,
        "<AIM RDM Tensor Blocks>\n<AIM RDM Tensor Block>\n<AIM RDM Record ID>\n 7\n</AIM RDM Record ID>\n"
        "<AIM Bra State ID>\n 42\n</AIM Bra State ID>\n<AIM Ket State ID>\n 42\n</AIM Ket State ID>\n"
        "<AIM RDM Rank>\n 1\n</AIM RDM Rank>\n<AIM RDM Species Axis>\n electron\n</AIM RDM Species Axis>\n"
        "<AIM RDM Species Axis>\n electron\n</AIM RDM Species Axis>\n"
        "<AIM RDM Basis Axis>\n mo_basis\n</AIM RDM Basis Axis>\n"
        "<AIM RDM Basis Axis>\n mo_basis\n</AIM RDM Basis Axis>\n"
        "<AIM RDM Axis Dimension>\n 1\n</AIM RDM Axis Dimension>\n"
        "<AIM RDM Axis Dimension>\n 1\n</AIM RDM Axis Dimension>\n"
        "<AIM RDM Density Kind>\n CI_UNRELAXED\n</AIM RDM Density Kind>\n"
        "<AIM RDM Normalization>\n particle_counting\n</AIM RDM Normalization>\n"
        "<AIM RDM Basis Scope>\n full\n</AIM RDM Basis Scope>\n"
        "<AIM RDM Representation>\n real\n</AIM RDM Representation>\n"
        "<AIM RDM Index Convention>\n aim.rdm.normal_ordered.v1\n</AIM RDM Index Convention>\n"
        "<AIM RDM Metric Convention>\n orthonormal_delta\n</AIM RDM Metric Convention>\n"
        "<AIM RDM Has Trace>\n 1\n</AIM RDM Has Trace>\n"
        "<AIM RDM Trace>\n 2.0 0.0\n</AIM RDM Trace>\n<AIM RDM Has Expected Trace>\n 1\n</AIM RDM Has Expected Trace>\n"
        "<AIM RDM Expected Trace>\n 2.0 0.0\n</AIM RDM Expected Trace>\n"
        "<AIM RDM Trace Tolerance>\n 1.0e-12\n</AIM RDM Trace Tolerance>\n"
        "<AIM RDM Trace Verified>\n 1\n</AIM RDM Trace Verified>\n<AIM RDM Real Values>\n 2.0\n</AIM RDM Real Values>\n"
        "</AIM RDM Tensor Block>\n</AIM RDM Tensor Blocks>\n<End of WFX File>\n");
    if (tensor_length < 0 || (size_t)tensor_length >= remaining || !write_text_file(wfx, text)) {
        fprintf(stderr, "FAIL: write exact-state WFX fixture\n");
        return 0;
    }

    aim_wfx_state_selector root_selector = {AIM_WFX_SELECT_NATIVE_ROOT, AIM_WFX_CI_UNRELAXED,
                                              -1, 1, 1, "A1"};
    aim_wfx_state_selector id_selector = {AIM_WFX_SELECT_STATE_ID, AIM_WFX_CI_UNRELAXED,
                                            42, -1, -1, NULL};
    int32_t status = AIM_OK;
    aim_wfn *wfn_wfx = aim_wfn_load_wfx_state_identity(wfx, &root_selector, &status);
    if (!wfn_wfx || status != AIM_OK) {
        fprintf(stderr, "FAIL: exact native-root WFX load status %d\n", (int)status);
        return 0;
    }

    if (aim_wfx_to_h5(wfx, h5) != AIM_OK || !strip_wfx_passthrough_and_check_schema(h5, 0, 1)) {
        fprintf(stderr, "FAIL: create structured exact-state AIM-H5 fixture\n");
        aim_wfn_destroy(wfn_wfx);
        return 0;
    }
    aim_wfn *wfn_h5 = aim_wfn_load_wfx_state_identity(h5, &root_selector, &status);
    if (!wfn_h5 || status != AIM_OK) {
        fprintf(stderr, "FAIL: exact native-root AIM-H5 load status %d\n", (int)status);
        aim_wfn_destroy(wfn_wfx);
        return 0;
    }
    aim_wfx_state_identity identity;
    if (aim_wfn_get_wfx_state_identity(wfn_h5, &identity) != AIM_OK || !identity.identity_record_present ||
        identity.state_id != 42 || identity.native_root != 1 || identity.native_root_index_base != 1 ||
        !identity.native_root_resolved || identity.wfx_state != 1 || identity.density_kind != AIM_WFX_CI_UNRELAXED) {
        fprintf(stderr, "FAIL: exact AIM-H5 state identity readback\n");
        aim_wfn_destroy(wfn_wfx);
        aim_wfn_destroy(wfn_h5);
        return 0;
    }
    aim_wfn *wfn_h5_by_id = aim_wfn_load_wfx_state_identity(h5, &id_selector, &status);
    if (!wfn_h5_by_id || status != AIM_OK ||
        !compare_wfn_density(ctx, wfn_wfx, wfn_h5, "exact_state_wfx_aim_h5", 1e-13) ||
        !compare_wfn_density(ctx, wfn_h5, wfn_h5_by_id, "exact_state_id_vs_root", 1e-13)) {
        fprintf(stderr, "FAIL: WFX/AIM-H5 exact-state density parity (status %d)\n", (int)status);
        aim_wfn_destroy(wfn_h5_by_id);
        aim_wfn_destroy(wfn_wfx);
        aim_wfn_destroy(wfn_h5);
        return 0;
    }
    aim_wfx_state_selector wrong_root = root_selector;
    wrong_root.native_root = 2;
    aim_wfn *wfn_missing = aim_wfn_load_wfx_state_identity(h5, &wrong_root, &status);
    int ok = wfn_missing == NULL && status == AIM_ERR_UNSUPPORTED;
    aim_wfn_destroy(wfn_missing);
    aim_wfn_destroy(wfn_h5_by_id);
    if (!ok) {
        fprintf(stderr, "FAIL: unmatched AIM-H5 root was not rejected (status %d)\n", (int)status);
        aim_wfn_destroy(wfn_wfx);
        aim_wfn_destroy(wfn_h5);
        return 0;
    }

    if (aim_wfx_to_h5(wfx, h5_no_basis) != AIM_OK ||
        !strip_wfx_passthrough_and_check_schema(h5_no_basis, 0, 1)) {
        aim_wfn_destroy(wfn_wfx);
        aim_wfn_destroy(wfn_h5);
        return 0;
    }
    hid_t file = H5Fopen(h5_no_basis, H5F_ACC_RDWR, H5P_DEFAULT);
    ok = file >= 0 && H5Ldelete(file, "/orbitals/extended_mo_count", H5P_DEFAULT) >= 0 &&
         H5Ldelete(file, "/orbitals/extended_prim_coeffs_re", H5P_DEFAULT) >= 0;
    if (file >= 0) H5Fclose(file);
    if (!ok) {
        fprintf(stderr, "FAIL: remove AIM-H5 extended orbital basis fixture\n");
        aim_wfn_destroy(wfn_wfx);
        aim_wfn_destroy(wfn_h5);
        return 0;
    }
    wfn_missing = aim_wfn_load_wfx_state_identity(h5_no_basis, &root_selector, &status);
    ok = wfn_missing == NULL && status == AIM_ERR_UNSUPPORTED;
    aim_wfn_destroy(wfn_missing);
    if (!ok) {
        fprintf(stderr, "FAIL: AIM-H5 exact RDM without orbital basis was not rejected (status %d)\n", (int)status);
        aim_wfn_destroy(wfn_wfx);
        aim_wfn_destroy(wfn_h5);
        return 0;
    }

    if (aim_h5_project_create(project, "Exact State Project") != AIM_OK ||
        aim_h5_add_wfx_molecule(project, "selected", wfx) != AIM_OK) {
        aim_wfn_destroy(wfn_wfx);
        aim_wfn_destroy(wfn_h5);
        return 0;
    }
    wfn_missing = aim_wfn_load_wfx_state_identity(project, &root_selector, &status);
    ok = wfn_missing == NULL && status == AIM_ERR_UNSUPPORTED;
    aim_wfn_destroy(wfn_missing);
    char selected_spec[1400];
    (void)snprintf(selected_spec, sizeof(selected_spec), "%s#selected", project);
    aim_wfn *wfn_project = aim_wfn_load_wfx_state_identity(selected_spec, &root_selector, &status);
    ok = ok && wfn_project && status == AIM_OK &&
         compare_wfn_density(ctx, wfn_h5, wfn_project, "exact_state_project_molecule", 1e-13);
    aim_wfn_destroy(wfn_project);
    aim_wfn_destroy(wfn_wfx);
    aim_wfn_destroy(wfn_h5);
    (void)remove(wfx);
    (void)remove(h5);
    (void)remove(h5_no_basis);
    (void)remove(project);
    if (!ok) fprintf(stderr, "FAIL: exact-state AIM-H5 molecule selection status %d\n", (int)status);
    return ok;
}
#endif

#if defined(AIM_HAVE_HDF5) && !defined(_WIN32)
typedef struct aim_h5_mt_worker_arg {
    int          tid;
    int          n_iters;
    const char  *shared_proj;
    const char  *mol_id;
    const char  *ro_file;
    int          failed;
    double       expected_rho0;
} aim_h5_mt_worker_arg;

static void *aim_h5_mt_worker(void *arg_p)
{
    aim_h5_mt_worker_arg *arg = (aim_h5_mt_worker_arg *)arg_p;
    char spec[1400];
    (void)snprintf(spec, sizeof(spec), "%s#%s", arg->shared_proj, arg->mol_id);
    aim_ctx *tctx = aim_ctx_create(AIM_EXEC_OSTHREAD, 1);
    if (!tctx) {
        arg->failed = 1;
        return NULL;
    }
    for (int it = 0; it < arg->n_iters; ++it) {
        int32_t st = AIM_OK, fmt = 0;
        aim_wfn *w = aim_wfn_load_file(spec, &fmt, NULL, NULL, &st);
        if (!w || st != AIM_OK || fmt != AIM_FMT_H5) {
            arg->failed = 1;
            if (w) aim_wfn_destroy(w);
            break;
        }
        double rho = 0.0;
        if (aim_eval_density_batch(tctx, w, 1, &g_probes[0][0], 0, 0, &rho, NULL, NULL, NULL, NULL, NULL) != AIM_OK ||
            fabs(rho - arg->expected_rho0) > 1e-12) {
            arg->failed = 1;
            aim_wfn_destroy(w);
            break;
        }
        aim_wfn_destroy(w);

        int32_t ncp = 0;
        aim_cp_search_report rep;
        memset(&rep, 0, sizeof(rep));
        if (aim_h5_read_topology(spec, &ncp, 0, NULL, &rep) != AIM_OK || ncp <= 0) {
            arg->failed = 1;
            break;
        }

        int32_t nc = 0, nr = 0, nk = 0;
        double s_buf[16];
        if (aim_h5_read_int1e_matrix(spec, "overlap", &nc, &nr, &nk, 16, s_buf) != AIM_OK ||
            nc != 1 || nr <= 0 || nr != nk) {
            arg->failed = 1;
            break;
        }

        aim_multipole_approx_density *mad = aim_h5_load_approx_density(spec, NULL, &st);
        if (!mad || st != AIM_OK) {
            arg->failed = 1;
            if (mad) aim_multipole_approx_density_destroy(mad);
            break;
        }
        double rho_ap = 0.0;
        if (aim_multipole_approx_density_eval(mad, 1, &g_probes[0][0], 0, &rho_ap, NULL, NULL) != AIM_OK ||
            !isfinite(rho_ap) || rho_ap <= 0.0) {
            arg->failed = 1;
        }
        aim_multipole_approx_density_destroy(mad);
        if (arg->failed) break;

        if ((it % 4) == 0) {
            /* Mix concurrent write & RO read across shared and separate .h5 files */
            aim_cp dummy_cp;
            memset(&dummy_cp, 0, sizeof(dummy_cp));
            dummy_cp.xyz[0] = 0.0; dummy_cp.xyz[1] = 0.0; dummy_cp.xyz[2] = 0.0;
            dummy_cp.rho = 0.5;
            dummy_cp.rank = 3; dummy_cp.signature = -3; dummy_cp.type = AIM_CP_ATTRACTOR; dummy_cp.local_test_passed = 1;
            char w_path[1400];
            (void)snprintf(w_path, sizeof(w_path), "%s#thr_%d", arg->shared_proj, arg->tid);
            if (aim_h5_write_topology(w_path, 1, &dummy_cp, NULL) != AIM_OK) {
                fprintf(stderr, "thread %d iter %d: write_topology(%s) failed\n", arg->tid, it, w_path);
                arg->failed = 1;
                break;
            }
            if (aim_is_h5_file(arg->ro_file) != 1) {
                fprintf(stderr, "thread %d iter %d: is_aim_h5_file(%s) failed\n", arg->tid, it, arg->ro_file);
                arg->failed = 1;
                break;
            }
        }
    }
    aim_ctx_destroy(tctx);
    return NULL;
}
#endif

int main(void)
{
    int32_t has_h5 = aim_has_hdf5();
    printf("aim_h5 v1.0 probe: aim_has_hdf5() = %d\n", (int)has_h5);

    if (aim_is_h5_file(NULL) != 0 ||
        aim_is_h5_file("") != 0 ||
        aim_is_h5_file("/nonexistent_aim_h5_file.aimh5") != 0) {
        fprintf(stderr, "FAIL: invalid paths should return 0 from aim_is_h5_file\n");
        return 1;
    }

    char wfx_a[1024], h5_a[1024], wfx_a2[1024];
    make_scratch_path(wfx_a,  sizeof(wfx_a),  "aim_h5_test_scalar_hiL.wfx");
    make_scratch_path(h5_a,   sizeof(h5_a),   "aim_h5_test_scalar_hiL.aimh5");
    make_scratch_path(wfx_a2, sizeof(wfx_a2), "aim_h5_test_scalar_hiL_rt.wfx");

    /* Build a minimal normalized 1-atom high-L test WFX (1s + 1 d-shell + 21-component h-shell l=5 in LEX order!)
     * Deliberately omit <Primitive Exponents Lx Ly Lz> on wfx_a to test 3rd-party lexicographic h-shell auto-repair! */
    static const char *scalar_hiL_hdr =
        "<Title>\n High-L H-Shell Test\n</Title>\n"
        "<Keywords>\n GTO\n</Keywords>\n"
        "<Number of Nuclei>\n 1\n</Number of Nuclei>\n"
        "<Number of Primitives>\n 22\n</Number of Primitives>\n"
        "<Number of Occupied Molecular Orbitals>\n 1\n</Number of Occupied Molecular Orbitals>\n"
        "<Net Charge>\n 0.0\n</Net Charge>\n"
        "<Number of Electrons>\n 2\n</Number of Electrons>\n"
        "<Electronic Spin Multiplicity>\n 1\n</Electronic Spin Multiplicity>\n"
        "<Nuclear Charges>\n 2.0\n</Nuclear Charges>\n"
        "<Nuclear Cartesian Coordinates>\n 0.0 0.0 0.0\n</Nuclear Cartesian Coordinates>\n";

    /* Compute analytical normalization N_l(alpha) for l=0 (alpha=1.0) and l=5 lexicographic components (alpha=0.8) */
    {
        FILE *fp = fopen(wfx_a, "wb");
        if (!fp) return 1;
        fprintf(fp, "%s", scalar_hiL_hdr);
        fprintf(fp, "<Primitive Centers>\n");
        for (int i = 0; i < 22; ++i) fprintf(fp, " 1%s", (i % 5 == 4 || i == 21) ? "\n" : "");
        fprintf(fp, "</Primitive Centers>\n<Primitive Types>\n 1");
        for (int t = 36; t <= 56; ++t) fprintf(fp, " %d%s", t, ((t - 35) % 5 == 4 || t == 56) ? "\n" : "");
        fprintf(fp, "</Primitive Types>\n<Primitive Exponents>\n 1.0");
        for (int i = 0; i < 21; ++i) fprintf(fp, " 0.8%s", (i % 5 == 3 || i == 20) ? "\n" : "");
        fprintf(fp, "</Primitive Exponents>\n<Molecular Orbital Occupation Numbers>\n 2.0\n</Molecular Orbital Occupation Numbers>\n");
        fprintf(fp, "<Molecular Orbital Primitive Coefficients>\n<MO Number>\n 1\n</MO Number>\n");
        /* s norm = (2/pi)^(3/4) = 0.7127054703549901; construct normalized linear combo of s and 2 x^5, y^5 */
        double ns = pow(2.0 / 3.14159265358979323846, 0.75);
        /* For alpha=0.8, l=5, (5,0,0): S = (pi/(2a))^(3/2) * (9!! / (4a)^5) */
        double pi = 3.14159265358979323846;
        double a = 0.8;
        double ov_x5 = pow(pi / (2.0 * a), 1.5) * (945.0 / pow(4.0 * a, 5));
        double nx5 = 1.0 / sqrt(ov_x5);
        double ov_x4z = pow(pi / (2.0 * a), 1.5) * (105.0 / pow(4.0 * a, 5));
        double nx4z = 1.0 / sqrt(ov_x4z);
        /* Orthogonalize against each other: mix s (0.8), (5,0,0), and (4,0,1) in LEX slot 2!
         * In Keith order slot 2 is (0,2,3) whose self-overlap is 45/(4a)^5 != 105/(4a)^5, giving ortho_err > 0.09 pre-repair. */
        double c_h[21];
        memset(c_h, 0, sizeof(c_h));
        c_h[0] = 0.45 * nx5;
        c_h[2] = sqrt(1.0 - 0.64 - 0.45 * 0.45) * nx4z;
        fprintf(fp, " %.17e", 0.8 * ns);
        for (int i = 0; i < 21; ++i) fprintf(fp, " %.17e%s", c_h[i], (i % 5 == 3 || i == 20) ? "\n" : "");
        fprintf(fp, "</Molecular Orbital Primitive Coefficients>\n");
        fprintf(fp, "<AIM Extended WFX Version>\n AIM-WFX-3.0  test\n</AIM Extended WFX Version>\n");
        fprintf(fp, "<External Electromagnetic Fields>\n 0.01 -0.02 0.03\n 0.0 0.0 0.05\n</External Electromagnetic Fields>\n");
        fprintf(fp, "<End of WFX File>\n");
        fclose(fp);
    }

    if (aim_is_h5_file(wfx_a) != 0) {
        fprintf(stderr, "FAIL: .wfx misidentified as .aimh5\n");
        return 1;
    }

#ifndef AIM_HAVE_HDF5
    /* Non-HDF5 build verification: conversion functions return AIM_ERR_UNSUPPORTED cleanly */
    if (aim_wfx_to_h5(wfx_a, h5_a) != AIM_ERR_UNSUPPORTED ||
        aim_h5_to_wfx(h5_a, wfx_a2) != AIM_ERR_UNSUPPORTED) {
        fprintf(stderr, "FAIL: expected AIM_ERR_UNSUPPORTED when HDF5 is disabled\n");
        return 1;
    }
    (void)remove(wfx_a);
    printf("PASS: test_h5 (non-HDF5 fallback path).\n");
    return 0;
#else
    if (!has_h5) {
        fprintf(stderr, "FAIL: AIM_HAVE_HDF5 is defined but aim_has_hdf5() == 0\n");
        return 1;
    }

    char plain_h5[1024];
    make_scratch_path(plain_h5, sizeof(plain_h5), "aim_h5_test_plain.h5");
    if (!create_plain_non_aim_h5_h5(plain_h5)) return 1;
    if (aim_is_h5_file(plain_h5) != 0) {
        fprintf(stderr, "FAIL: plain non-aim_h5 HDF5 file misidentified as aim_h5\n");
        return 1;
    }
    (void)remove(plain_h5);

    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, 0);
    if (!ctx) return 1;
    if (!check_exact_wfx_state_h5(ctx)) return 1;

    /* Test (a): High-L h-shell lexicographic auto-repair -> aim_h5 -> strip passthrough -> load & WFX roundtrip */
    int32_t fmt_orig = 0, perm_rep = 0, st = 0;
    double ortho_orig = 0.0;
    aim_wfn *wfn_a = aim_wfn_load_file(wfx_a, &fmt_orig, &ortho_orig, &perm_rep, &st);
    if (!wfn_a || st != AIM_OK || !perm_rep || ortho_orig > 1e-10) {
        fprintf(stderr, "FAIL (a): expected 3rd-party h-shell repair, got perm=%d ortho=%.3e st=%d\n",
                (int)perm_rep, ortho_orig, (int)st);
        return 1;
    }
    if (aim_wfx_to_h5(wfx_a, h5_a) != AIM_OK || !aim_is_h5_file(h5_a)) {
        fprintf(stderr, "FAIL (a): aim_wfx_to_h5 failed\n");
        return 1;
    }

    /* An HDF5 state catalog must reject a child omitted from its record_count. */
    {
        char h5_bad[1024], wfx_bad[1024];
        make_scratch_path(h5_bad, sizeof(h5_bad), "aim_h5_test_rdm_unlisted.aimh5");
        make_scratch_path(wfx_bad, sizeof(wfx_bad), "aim_h5_test_rdm_unlisted.wfx");
        if (aim_wfx_to_h5(wfx_a, h5_bad) != AIM_OK || !add_unaccounted_rdm_state(h5_bad) ||
            aim_h5_to_wfx(h5_bad, wfx_bad) == AIM_OK) {
            fprintf(stderr, "FAIL: HDF5 generic RDM reader accepted an uncounted state entry\n");
            return 1;
        }
        (void)remove(h5_bad);
        (void)remove(wfx_bad);
    }

    if (!strip_wfx_passthrough_and_check_schema(h5_a, 0, 1)) return 1;

    int32_t fmt_h5 = 0, perm_h5 = 0;
    double ortho_h5 = 0.0;
    aim_wfn *wfn_a_h5 = aim_wfn_load_file(h5_a, &fmt_h5, &ortho_h5, &perm_h5, &st);
    if (!wfn_a_h5 || st != AIM_OK || fmt_h5 != AIM_FMT_H5 || perm_h5 != 0 || ortho_h5 > 1e-10) {
        fprintf(stderr, "FAIL (a): direct aim_h5 load failed (fmt=%d perm=%d ortho=%.3e st=%d)\n",
                (int)fmt_h5, (int)perm_h5, ortho_h5, (int)st);
        return 1;
    }
    if (!compare_wfn_density(ctx, wfn_a, wfn_a_h5, "scalar_hiL_aim_h5", 1e-13)) return 1;

    if (aim_h5_to_wfx(h5_a, wfx_a2) != AIM_OK ||
        file_contains_text(wfx_a2, "<Electronic Spin Multiplicity>\n 1\n</Electronic Spin Multiplicity>") != 1) {
        fprintf(stderr, "FAIL (a): AIM-H5 to WFX did not preserve the known multiplicity\n");
        return 1;
    }
    aim_wfn *wfn_a_rt = aim_wfn_load_file(wfx_a2, &fmt_orig, &ortho_orig, &perm_rep, &st);
    if (!wfn_a_rt || st != AIM_OK || perm_rep != 0) {
        fprintf(stderr, "FAIL (a): round-tripped .wfx should load cleanly without needing repair (perm=%d st=%d)\n",
                (int)perm_rep, (int)st);
        return 1;
    }
    if (!compare_wfn_density(ctx, wfn_a, wfn_a_rt, "scalar_hiL_wfx_rt", 1e-13)) return 1;

    /* Zero is the AIM-H5 sentinel for an unresolved system multiplicity. It
     * must not become the invalid standard WFX value 0 on re-export. */
    if (!set_h5_i32_scalar(h5_a, "/system/multiplicity", 0)) {
        fprintf(stderr, "FAIL (a): could not set the HDF5 multiplicity sentinel\n");
        return 1;
    }
    if (aim_h5_to_wfx(h5_a, wfx_a2) != AIM_OK ||
        file_contains_text(wfx_a2, "<Electronic Spin Multiplicity>") != 0) {
        fprintf(stderr, "FAIL (a): unresolved HDF5 multiplicity leaked into standard WFX metadata\n");
        return 1;
    }
    aim_wfn *wfn_unknown_mult = aim_wfn_load_file(wfx_a2, &fmt_orig, &ortho_orig, &perm_rep, &st);
    if (!wfn_unknown_mult || st != AIM_OK) {
        fprintf(stderr, "FAIL (a): WFX without an unresolved multiplicity field did not load\n");
        return 1;
    }
    aim_wfn_destroy(wfn_unknown_mult);

    aim_wfn_destroy(wfn_a);
    aim_wfn_destroy(wfn_a_h5);
    aim_wfn_destroy(wfn_a_rt);
    (void)remove(wfx_a); (void)remove(h5_a); (void)remove(wfx_a2);

    /* Test (b): ECP + <EDF> core density round-trip */
    char wfx_b[1024], h5_b[1024], wfx_b2[1024];
    make_scratch_path(wfx_b,  sizeof(wfx_b),  "aim_h5_test_edf.wfx");
    make_scratch_path(h5_b,   sizeof(h5_b),   "aim_h5_test_edf.aimh5");
    make_scratch_path(wfx_b2, sizeof(wfx_b2), "aim_h5_test_edf_rt.wfx");
    {
        double ns = pow(2.0 * 0.5 / 3.14159265358979323846, 0.75);
        char txt[4096];
        (void)snprintf(txt, sizeof(txt),
            "<Title>\n EDF Test\n</Title>\n<Keywords>\n GTO\n</Keywords>\n"
            "<Number of Nuclei>\n 1\n</Number of Nuclei>\n"
            "<Number of Primitives>\n 1\n</Number of Primitives>\n"
            "<Number of Occupied Molecular Orbitals>\n 1\n</Number of Occupied Molecular Orbitals>\n"
            "<Net Charge>\n 0.0\n</Net Charge>\n<Number of Electrons>\n 2\n</Number of Electrons>\n"
            "<Nuclear Charges>\n 12.0\n</Nuclear Charges>\n"
            "<Nuclear Cartesian Coordinates>\n 0.0 0.0 0.0\n</Nuclear Cartesian Coordinates>\n"
            "<Primitive Centers>\n 1\n</Primitive Centers>\n<Primitive Types>\n 1\n</Primitive Types>\n"
            "<Primitive Exponents>\n 0.5\n</Primitive Exponents>\n"
            "<Molecular Orbital Occupation Numbers>\n 2.0\n</Molecular Orbital Occupation Numbers>\n"
            "<Molecular Orbital Primitive Coefficients>\n<MO Number>\n 1\n</MO Number>\n %.17e\n</Molecular Orbital Primitive Coefficients>\n"
            "<Number of EDF Primitives>\n 1\n</Number of EDF Primitives>\n"
            "<EDF Primitive Centers>\n 1\n</EDF Primitive Centers>\n<EDF Primitive Types>\n 1\n</EDF Primitive Types>\n"
            "<EDF Primitive Exponents>\n 8.5\n</EDF Primitive Exponents>\n<EDF Primitive Coefficients>\n 10.0\n</EDF Primitive Coefficients>\n"
            "<AIM Extended WFX Version>\n AIM-WFX-3.0  test\n</AIM Extended WFX Version>\n<End of WFX File>\n",
            ns);
        if (!write_text_file(wfx_b, txt)) return 1;
    }
    aim_wfn *wfn_b = aim_wfn_load_file(wfx_b, NULL, NULL, NULL, &st);
    if (!wfn_b || st != AIM_OK) return 1;
    if (aim_wfx_to_h5(wfx_b, h5_b) != AIM_OK) return 1;
    if (!strip_wfx_passthrough_and_check_schema(h5_b, 0, 1)) return 1;
    aim_wfn *wfn_b_h5 = aim_wfn_load_file(h5_b, &fmt_h5, NULL, NULL, &st);
    if (!wfn_b_h5 || st != AIM_OK || fmt_h5 != AIM_FMT_H5) return 1;
    if (!compare_wfn_density(ctx, wfn_b, wfn_b_h5, "edf_aim_h5", 1e-13)) return 1;
    if (aim_h5_to_wfx(h5_b, wfx_b2) != AIM_OK) return 1;
    aim_wfn *wfn_b_rt = aim_wfn_load_file(wfx_b2, NULL, NULL, NULL, &st);
    if (!wfn_b_rt || st != AIM_OK || !compare_wfn_density(ctx, wfn_b, wfn_b_rt, "edf_wfx_rt", 1e-13)) return 1;
    aim_wfn_destroy(wfn_b); aim_wfn_destroy(wfn_b_h5); aim_wfn_destroy(wfn_b_rt);
    (void)remove(wfx_b); (void)remove(h5_b); (void)remove(wfx_b2);

    /* Test (c): State-Specific 1-RDM + Active 2-RDM */
    char wfx_c[1024], h5_c[1024], wfx_c2[1024];
    make_scratch_path(wfx_c,  sizeof(wfx_c),  "aim_h5_test_act2.wfx");
    make_scratch_path(h5_c,   sizeof(h5_c),   "aim_h5_test_act2.aimh5");
    make_scratch_path(wfx_c2, sizeof(wfx_c2), "aim_h5_test_act2_rt.wfx");
    {
        double a1 = 1.2, a2 = 0.35;
        double n1 = pow(2.0 * a1 / 3.14159265358979323846, 0.75);
        double n2 = pow(2.0 * a2 / 3.14159265358979323846, 0.75);
        double s12 = pow(2.0 * sqrt(a1 * a2) / (a1 + a2), 1.5);
        /* Orthogonalized second orbital: phi2 = (chi2 - s12 chi1) / sqrt(1 - s12^2) */
        double inv = 1.0 / sqrt(1.0 - s12 * s12);
        double c21 = -s12 * inv * n1, c22 = inv * n2;
        const double d1[4] = {1.8, 0.05, 0.05, 0.2};
        double phi[4], pair_rdm[16];
        double root_det = sqrt(d1[0] * d1[3] - d1[1] * d1[2]);
        double root_scale = sqrt(2.0 * (d1[0] + d1[3] + 2.0 * root_det));
        for (int i = 0; i < 2; ++i) {
            for (int j = 0; j < 2; ++j) {
                phi[2 * i + j] = (d1[2 * i + j] + (i == j ? root_det : 0.0)) / root_scale;
            }
        }
        /* For a two-electron singlet geminal, P_uvxy = 2 Phi_ux Phi_vy and
         * 2 Phi Phi^T = D. This gives the fixture's 1-RDM exactly under
         * contraction and satisfies the required pair exchange symmetries. */
        for (int u = 0; u < 2; ++u) {
            for (int v = 0; v < 2; ++v) {
                for (int x = 0; x < 2; ++x) {
                    for (int y = 0; y < 2; ++y) {
                        size_t index = (size_t)(((u * 2 + v) * 2 + x) * 2 + y);
                        pair_rdm[index] = 2.0 * phi[2 * u + x] * phi[2 * v + y];
                    }
                }
            }
        }
        char txt[4096];
        (void)snprintf(txt, sizeof(txt),
            "<Title>\n Active 2-RDM State Test\n</Title>\n<Keywords>\n GTO\n</Keywords>\n"
            "<Number of Nuclei>\n 1\n</Number of Nuclei>\n<Number of Primitives>\n 2\n</Number of Primitives>\n"
            "<Number of Occupied Molecular Orbitals>\n 2\n</Number of Occupied Molecular Orbitals>\n"
            "<Net Charge>\n 0.0\n</Net Charge>\n<Number of Electrons>\n 2\n</Number of Electrons>\n"
            "<Nuclear Charges>\n 2.0\n</Nuclear Charges>\n"
            "<Nuclear Cartesian Coordinates>\n 0.0 0.0 0.0\n</Nuclear Cartesian Coordinates>\n"
            "<Primitive Centers>\n 1 1\n</Primitive Centers>\n<Primitive Types>\n 1 1\n</Primitive Types>\n"
            "<Primitive Exponents>\n 1.2 0.35\n</Primitive Exponents>\n"
            "<Molecular Orbital Occupation Numbers>\n 1.8 0.2\n</Molecular Orbital Occupation Numbers>\n"
            "<Molecular Orbital Primitive Coefficients>\n<MO Number>\n 1\n</MO Number>\n %.17e 0.0\n"
            "<MO Number>\n 2\n</MO Number>\n %.17e %.17e\n</Molecular Orbital Primitive Coefficients>\n"
            "<AIM Extended WFX Version>\n AIM-WFX-3.0  test\n</AIM Extended WFX Version>\n"
            "<Extended MO Count>\n 2\n</Extended MO Count>\n"
            "<Extended MO Primitive Coefficients>\n<MO Number>\n 1\n</MO Number>\n %.17e 0.0\n"
            "<MO Number>\n 2\n</MO Number>\n %.17e %.17e\n</Extended MO Primitive Coefficients>\n"
            "<State Specific 1-RDMs>\n<RDM Block>\n 1 CI_UNRELAXED\n 1.8 0.05 0.05 0.2\n</RDM Block>\n"
            "<RDM Block>\n 1 ZVEC_RELAXED\n 1.75 0.02 0.02 0.25\n</RDM Block>\n</State Specific 1-RDMs>\n"
            "<Active 2-RDMs>\n 2\n 1 2\n<2RDM Block>\n 1\n"
            " %.17e %.17e %.17e %.17e %.17e %.17e %.17e %.17e"
            " %.17e %.17e %.17e %.17e %.17e %.17e %.17e %.17e\n"
            "</2RDM Block>\n</Active 2-RDMs>\n"
            "<End of WFX File>\n",
            n1, c21, c22, n1, c21, c22,
            pair_rdm[0], pair_rdm[1], pair_rdm[2], pair_rdm[3],
            pair_rdm[4], pair_rdm[5], pair_rdm[6], pair_rdm[7],
            pair_rdm[8], pair_rdm[9], pair_rdm[10], pair_rdm[11],
            pair_rdm[12], pair_rdm[13], pair_rdm[14], pair_rdm[15]);
        if (!write_text_file(wfx_c, txt)) return 1;
    }
    if (aim_wfx_to_h5(wfx_c, h5_c) != AIM_OK) return 1;
    if (!strip_wfx_passthrough_and_check_schema(h5_c, 0, 1)) return 1;
    aim_wfn *wfn_c_ci   = aim_wfn_load_wfx_state(wfx_c, 1, AIM_WFX_CI_UNRELAXED, &st);
    aim_wfn *wfn_c_h5ci = aim_wfn_load_wfx_state(h5_c,  1, AIM_WFX_CI_UNRELAXED, &st);
    aim_wfn *wfn_c_zv   = aim_wfn_load_wfx_state(wfx_c, 1, AIM_WFX_ZVEC_RELAXED, &st);
    aim_wfn *wfn_c_h5zv = aim_wfn_load_wfx_state(h5_c,  1, AIM_WFX_ZVEC_RELAXED, &st);
    if (!wfn_c_ci || !wfn_c_h5ci || !wfn_c_zv || !wfn_c_h5zv) return 1;
    int32_t tier_c = 0, tier_h5 = 0;
    aim_wfn_xc_info(wfn_c_ci, &tier_c, NULL, NULL);
    aim_wfn_xc_info(wfn_c_h5ci, &tier_h5, NULL, NULL);
    if (tier_c != AIM_XC_EXACT_2RDM || tier_h5 != AIM_XC_EXACT_2RDM) {
        fprintf(stderr, "FAIL (c): expected AIM_XC_EXACT_2RDM, got %d vs %d\n", (int)tier_c, (int)tier_h5);
        return 1;
    }
    if (!compare_wfn_density(ctx, wfn_c_ci, wfn_c_h5ci, "ss_ci_aim_h5", 1e-13)) return 1;
    if (!compare_wfn_density(ctx, wfn_c_zv, wfn_c_h5zv, "ss_zv_aim_h5", 1e-13)) return 1;
    aim_wfn_destroy(wfn_c_ci); aim_wfn_destroy(wfn_c_h5ci);
    aim_wfn_destroy(wfn_c_zv); aim_wfn_destroy(wfn_c_h5zv);
    (void)remove(wfx_c); (void)remove(h5_c); (void)remove(wfx_c2);

    /* Test (d): Multicomponent <Non-BO Quantum Species> round-trip */
    char wfx_d[1024], h5_d[1024], wfx_d2[1024];
    make_scratch_path(wfx_d,  sizeof(wfx_d),  "aim_h5_test_mc.wfx");
    make_scratch_path(h5_d,   sizeof(h5_d),   "aim_h5_test_mc.aimh5");
    make_scratch_path(wfx_d2, sizeof(wfx_d2), "aim_h5_test_mc_rt.wfx");
    {
        double a_e = 0.5, a_p = 18.0;
        double ne_s = pow(2.0 * a_e / 3.14159265358979323846, 0.75);
        double np_s = pow(2.0 * a_p / 3.14159265358979323846, 0.75);
        char txt[4096];
        (void)snprintf(txt, sizeof(txt),
            "<Title>\n MC-AIM Test\n</Title>\n<Keywords>\n GTO\n</Keywords>\n"
            "<Number of Nuclei>\n 1\n</Number of Nuclei>\n<Number of Primitives>\n 1\n</Number of Primitives>\n"
            "<Number of Occupied Molecular Orbitals>\n 1\n</Number of Occupied Molecular Orbitals>\n"
            "<Net Charge>\n 0.0\n</Net Charge>\n<Number of Electrons>\n 1\n</Number of Electrons>\n"
            "<Nuclear Charges>\n 1.0\n</Nuclear Charges>\n"
            "<Nuclear Cartesian Coordinates>\n 0.0 0.0 0.0\n</Nuclear Cartesian Coordinates>\n"
            "<Primitive Centers>\n 1\n</Primitive Centers>\n<Primitive Types>\n 1\n</Primitive Types>\n"
            "<Primitive Exponents>\n 0.5\n</Primitive Exponents>\n"
            "<Molecular Orbital Occupation Numbers>\n 1.0\n</Molecular Orbital Occupation Numbers>\n"
            "<Molecular Orbital Primitive Coefficients>\n<MO Number>\n 1\n</MO Number>\n %.17e\n</Molecular Orbital Primitive Coefficients>\n"
            "<AIM Extended WFX Version>\n AIM-WFX-3.0  test\n</AIM Extended WFX Version>\n"
            "<Non-BO Quantum Species>\n<Number of Quantum Species>\n 1\n</Number of Quantum Species>\n"
            "<Coordinate Frame>\n body_frame\n</Coordinate Frame>\n"
            "<RDM Normalization>\n PARTICLE_COUNTING\n</RDM Normalization>\n"
            "<Quantum Species>\n<Species Symbol>\n p+\n</Species Symbol>\n"
            "<Species Mass Me>\n 1836.15267343\n</Species Mass Me>\n" /* host-declared */
            "<Species Charge>\n 1.0\n</Species Charge>\n<Species Spin>\n 0.5\n</Species Spin>\n"
            "<Species Statistics>\n FERMION\n</Species Statistics>\n"
            "<Species Particle Count>\n 1.0\n</Species Particle Count>\n"
            "<Species Number of Primitives>\n 1\n</Species Number of Primitives>\n"
            "<Species Primitive Centers>\n 0.0 0.0 0.0\n</Species Primitive Centers>\n"
            "<Species Primitive Types>\n 1\n</Species Primitive Types>\n"
            "<Species Primitive Exponents>\n 18.0\n</Species Primitive Exponents>\n"
            "<Species Natural Orbitals Count>\n 1\n</Species Natural Orbitals Count>\n"
            "<Species Natural Orbital Occupations>\n 1.0\n</Species Natural Orbital Occupations>\n"
            "<Species Natural Orbital Coefficients>\n %.17e\n</Species Natural Orbital Coefficients>\n"
            "</Quantum Species>\n</Non-BO Quantum Species>\n<End of WFX File>\n",
            ne_s, np_s);
        if (!write_text_file(wfx_d, txt)) return 1;
    }
    if (aim_wfx_to_h5(wfx_d, h5_d) != AIM_OK) return 1;
    if (!strip_wfx_passthrough_and_check_schema(h5_d, 0, 1)) return 1;
    if (aim_h5_to_wfx(h5_d, wfx_d2) != AIM_OK) return 1;
    aim_mc_state *mc_w = aim_mc_state_load_file(wfx_d, &st);
    aim_mc_state *mc_h = aim_mc_state_load_file(h5_d,  &st);
    aim_mc_state *mc_r = aim_mc_state_load_file(wfx_d2, &st);
    if (!mc_w || !mc_h || !mc_r) return 1;
    for (int i = 0; i < 4; ++i) {
        double gw = 0.0, gh = 0.0, gr = 0.0;
        if (aim_mc_state_eval_point(mc_w, g_probes[i], &gw, NULL, NULL, NULL, NULL, NULL) != AIM_OK ||
            aim_mc_state_eval_point(mc_h, g_probes[i], &gh, NULL, NULL, NULL, NULL, NULL) != AIM_OK ||
            aim_mc_state_eval_point(mc_r, g_probes[i], &gr, NULL, NULL, NULL, NULL, NULL) != AIM_OK) {
            return 1;
        }
        if (fabs(gw - gh) > 1e-13 || fabs(gw - gr) > 1e-13) {
            fprintf(stderr, "FAIL (d): MC Gamma_MC mismatch %.3e %.3e\n", fabs(gw - gh), fabs(gw - gr));
            return 1;
        }
    }
    aim_mc_state_destroy(mc_w); aim_mc_state_destroy(mc_h); aim_mc_state_destroy(mc_r);
    (void)remove(wfx_d); (void)remove(h5_d); (void)remove(wfx_d2);

    /* Test (e): 4-component Dirac <Quaternion Kramers Spinor Basis> + <KRDM Block> + <K2RDM Block> */
    char wfx_e[1024], h5_e[1024], wfx_e2[1024];
    make_scratch_path(wfx_e,  sizeof(wfx_e),  "aim_h5_test_4c.wfx");
    make_scratch_path(h5_e,   sizeof(h5_e),   "aim_h5_test_4c.aimh5");
    make_scratch_path(wfx_e2, sizeof(wfx_e2), "aim_h5_test_4c_rt.wfx");
    {
        double nl = pow(2.0 * 1.1 / 3.14159265358979323846, 0.75);
        double ns = pow(2.0 * 3.5 / 3.14159265358979323846, 0.75);
        const double occupied_large = nl * sqrt(1.0 - 0.05 * 0.05 / (4.0 * 3.5));
        char txt[4096];
        (void)snprintf(txt, sizeof(txt),
            "<Title>\n 4c Dirac Test\n</Title>\n<Keywords>\n GTO\n</Keywords>\n"
            "<Number of Nuclei>\n 1\n</Number of Nuclei>\n<Number of Primitives>\n 1\n</Number of Primitives>\n"
            "<Number of Occupied Molecular Orbitals>\n 1\n</Number of Occupied Molecular Orbitals>\n"
            "<Net Charge>\n 0.0\n</Net Charge>\n<Number of Electrons>\n 2\n</Number of Electrons>\n"
            "<Nuclear Charges>\n 2.0\n</Nuclear Charges>\n"
            "<Nuclear Cartesian Coordinates>\n 0.0 0.0 0.0\n</Nuclear Cartesian Coordinates>\n"
            "<Primitive Centers>\n 1\n</Primitive Centers>\n<Primitive Types>\n 1\n</Primitive Types>\n"
            "<Primitive Exponents>\n 1.1\n</Primitive Exponents>\n"
            "<PGA Extended WFX Version>\n PGA-WFX-2.0  test\n</PGA Extended WFX Version>\n"
            "<Relativistic 4c and X2C Spinor Blocks>\n"
            "<Relativistic Hamiltonian>\n DIRAC-COULOMB 10.0\n</Relativistic Hamiltonian>\n"
            "<Small Component Primitive Count>\n 1\n</Small Component Primitive Count>\n"
            "<Small Component Primitive Centers>\n 1\n</Small Component Primitive Centers>\n"
            "<Small Component Primitive Types>\n 2\n</Small Component Primitive Types>\n"
            "<Small Component Primitive Exponents>\n 3.5\n</Small Component Primitive Exponents>\n"
            "<Small Component Primitive Exponents Lx Ly Lz>\n 1 0 0\n</Small Component Primitive Exponents Lx Ly Lz>\n"
            "<Kramers Spinor Count>\n 2\n</Kramers Spinor Count>\n<Kramers Pair Spinor Count>\n 1\n</Kramers Pair Spinor Count>\n"
            "<Quaternion Kramers Spinor Basis>\n"
            "<Spinor Number>\n 1\n</Spinor Number>\n 1 1 -0.9 1.0 1\n"
            "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n %.17e 0 0 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
            "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n %.17e 0 0 0\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
            "<Spinor Number>\n 2\n</Spinor Number>\n 1 -1 -0.9 1.0 1\n"
            "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n 0 0 %.17e 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
            "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n 0 0 %.17e 0\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
            "</Quaternion Kramers Spinor Basis>\n"
            "<Kramers State Specific Spinor 1-RDMs>\n<KRDM Block>\n 1 CI_UNRELAXED 2\n"
            "<Real Part>\n 1 0 0 1\n</Real Part>\n<Imag Part>\n 0 0 0 0\n</Imag Part>\n</KRDM Block>\n"
            "</Kramers State Specific Spinor 1-RDMs>\n"
            "<Kramers State Specific Active 2-RDMs>\n 1 2 2\n<Active Spinor Map>\n 1 2\n</Active Spinor Map>\n"
            "<K2RDM Block>\n 1 CI_UNRELAXED 2\n"
            "<Real Part>\n 0 0 0 1  0 0 -1 0  0 -1 0 0  1 0 0 0\n</Real Part>\n"
            "<Imag Part>\n 0 0 0 0  0 0 0 0  0 0 0 0  0 0 0 0\n</Imag Part>\n</K2RDM Block>\n"
            "</Kramers State Specific Active 2-RDMs>\n"
            "</Relativistic 4c and X2C Spinor Blocks>\n<End of WFX File>\n",
            occupied_large, 0.05 * ns, occupied_large, -0.05 * ns);
        if (!write_text_file(wfx_e, txt)) return 1;
    }
    if (aim_wfx_to_h5(wfx_e, h5_e) != AIM_OK) return 1;
    double source_energy;
    uint32_t selected_operator;
    int32_t spinor_basins;
    if (aim_h5_read_source_energy(h5_e, &source_energy) != AIM_ERR_UNSUPPORTED ||
        !isnan(source_energy) ||
        aim_h5_read_spinor_basin_flag(h5_e, &spinor_basins) != AIM_ERR_UNSUPPORTED ||
        aim_h5_read_4c_energy_operator(h5_e, &selected_operator) != AIM_ERR_UNSUPPORTED) {
        fprintf(stderr, "FAIL (e): missing source or integration metadata\n");
        return 1;
    }
    if (!strip_wfx_passthrough_and_check_schema(h5_e, 1, 1)) return 1;
    if (aim_h5_to_wfx(h5_e, wfx_e2) != AIM_OK) return 1;
    aim_wfx_4c_density *d4_w = aim_wfx_4c_density_load_state(wfx_e,  1, "CI_UNRELAXED", &st);
    aim_wfx_4c_density *d4_h = aim_wfx_4c_density_load_state(h5_e,   1, "CI_UNRELAXED", &st);
    aim_wfx_4c_density *d4_r = aim_wfx_4c_density_load_state(wfx_e2, 1, "CI_UNRELAXED", &st);
    if (!d4_w || !d4_h || !d4_r) {
        fprintf(stderr, "FAIL (e): 4c load failed (st=%d)\n", (int)st);
        return 1;
    }
    for (int i = 0; i < 4; ++i) {
        double rw = 0.0, rh = 0.0, rr = 0.0;
        if (aim_wfx_4c_density_eval_point(d4_w, g_probes[i], 0, &rw, NULL, NULL) != AIM_OK ||
            aim_wfx_4c_density_eval_point(d4_h, g_probes[i], 0, &rh, NULL, NULL) != AIM_OK ||
            aim_wfx_4c_density_eval_point(d4_r, g_probes[i], 0, &rr, NULL, NULL) != AIM_OK) {
            return 1;
        }
        double p2w = 0.0, p2h = 0.0, p2r = 0.0;
        if (aim_wfx_4c_density_eval_pair_density(d4_w, 1, g_probes[i], g_probes[(i + 1) % 4], &p2w, NULL, NULL) != AIM_OK ||
            aim_wfx_4c_density_eval_pair_density(d4_h, 1, g_probes[i], g_probes[(i + 1) % 4], &p2h, NULL, NULL) != AIM_OK ||
            aim_wfx_4c_density_eval_pair_density(d4_r, 1, g_probes[i], g_probes[(i + 1) % 4], &p2r, NULL, NULL) != AIM_OK) {
            return 1;
        }
        if (fabs(rw - rh) > 1e-13 || fabs(rw - rr) > 1e-13 ||
            fabs(p2w - p2h) > 1e-13 || fabs(p2w - p2r) > 1e-13) {
            fprintf(stderr, "FAIL (e): 4c mismatch drho=%.3e dp2=%.3e\n", fabs(rw - rh), fabs(p2w - p2h));
            return 1;
        }
    }
    /* Both occupied p_x small components have norm 0.05^2/(4 alpha).
     * Their real coefficients give zero alpha.p trace with the real s orbitals. */
    const double expected_T = -2.0 * 10.0 * 10.0 * 2.0 * 0.05 * 0.05 / (4.0 * 3.5);
    int32_t cp_count, atom_count;
    if (aim_ctx_set_param_str(ctx, "basin.bie_partition", "topological_component_sum", NULL, 0) != AIM_OK) return 1;
    if (aim_h5_run_project(ctx, h5_e, AIM_H5_BIE_ON, 0, &cp_count, &atom_count) != AIM_OK || atom_count != 1) {
        fprintf(stderr, "FAIL: reduced-speed spinor project\n");
        return 1;
    }
    if (aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0) != AIM_OK) return 1;
    aim_atom_result he_atom;
    int32_t has_bie, nr, nc;
    double dc_energy;
    if (aim_h5_read_basins(h5_e, &atom_count, &has_bie, 1, &he_atom, NULL) != AIM_OK || !has_bie ||
        aim_h5_read_spinor_basin_flag(h5_e, &spinor_basins) != AIM_OK || spinor_basins != 1 ||
        aim_h5_read_4c_energy_operator(h5_e, &selected_operator) != AIM_OK || selected_operator != AIM_4C_BIE_COULOMB ||
        aim_h5_read_bie_matrix(h5_e, "4c_E_coulomb", &nr, &nc, 1, &dc_energy) != AIM_OK ||
        !(fabs(he_atom.N - 2.0) < 1e-12 && fabs(he_atom.G - expected_T) < 1e-12 &&
          fabs(he_atom.E_BIE - dc_energy) < 1e-12)) {
        fprintf(stderr, "FAIL: structured Dirac-Coulomb energy or reduced-speed Gaussian kinetic trace\n");
        return 1;
    }
    aim_wfx_4c_density_destroy(d4_w); aim_wfx_4c_density_destroy(d4_h); aim_wfx_4c_density_destroy(d4_r);
    if (aim_h5_to_wfx(h5_e, wfx_e2) != AIM_OK || aim_wfx_to_h5(wfx_e2, h5_e) != AIM_OK ||
        aim_h5_read_spinor_basin_flag(h5_e, &spinor_basins) != AIM_OK || spinor_basins != 1 ||
        aim_h5_read_4c_energy_operator(h5_e, &selected_operator) != AIM_OK || selected_operator != AIM_4C_BIE_COULOMB) {
        fprintf(stderr, "FAIL (e): WFX round trip of selected basin energy operator\n");
        return 1;
    }
    /* A declared 3x3 spinor RDM cannot be reconstructed from the 2x2 arrays. */
    {
        hid_t f = H5Fopen(h5_e, H5F_ACC_RDWR, H5P_DEFAULT);
        hid_t ds = f >= 0 ? H5Dopen2(f, "/rdm/kramers_1rdm/dimension", H5P_DEFAULT) : -1;
        int32_t dimension = 3;
        int ok = ds >= 0 && H5Dwrite(ds, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, &dimension) >= 0;
        if (ds >= 0) H5Dclose(ds);
        if (f >= 0) H5Fclose(f);
        if (!ok || aim_h5_to_wfx(h5_e, wfx_e2) == AIM_OK) {
            fprintf(stderr, "FAIL (e): inconsistent Kramers 1-RDM dimensions\n");
            return 1;
        }
    }
    if (!check_4c_operator_labels(h5_e)) {
        fprintf(stderr, "FAIL (e): UTF-8 BIE operator labels\n");
        return 1;
    }
    (void)remove(wfx_e); (void)remove(h5_e); (void)remove(wfx_e2);

    /* At the zero-flux plane separating these two equal-exponent s densities,
     * the one-dimensional derivative vanishes at s=0.045244384791621295.
     * Integrating the two Gaussian tails gives the two reference populations. */
    {
        const double ref[2] = {1.2956979938358453, 0.7043020061641547};
        const char *input = AIM_SOURCE_DIR "/tests/data/tilted_gaussian_pair_4c.wfx";
        char path[1024];
        make_scratch_path(path, sizeof(path), "aim_h5_tilted_4c.aimh5");
        if (aim_wfx_to_h5(input, path) != AIM_OK) return 1;
        for (int32_t mode = AIM_H5_BIE_OFF; mode <= AIM_H5_BIE_ON; ++mode) {
            if (aim_ctx_set_param_str(ctx, "basin.bie_partition",
                                      mode == AIM_H5_BIE_ON ? "topological_component_sum" : "auto", NULL, 0) != AIM_OK) {
                return 1;
            }
            int32_t rc = aim_h5_run_project(ctx, path, mode, 0, &cp_count, &atom_count);
            aim_atom_result pair[2];
            aim_basin_error error[2];
            if ((rc != AIM_OK && rc != AIM_ERR_CONVERGE) || cp_count != 3 || atom_count != 2 ||
                aim_h5_read_basins(path, &atom_count, &has_bie, 2, pair, error) != AIM_OK || has_bie != mode ||
                !(fabs(pair[0].N + pair[1].N - 2.0) < 1e-5)) {
                fprintf(stderr, "FAIL: tilted spinor pair project status %d\n", (int)rc);
                return 1;
            }
            for (int32_t a = 0; a < 2; ++a) {
                if (pair[a].atom_index != a || !isfinite(error[a].radial_error_N) ||
                    (fabs(pair[a].N - ref[a]) > 1e-4 &&
                     (rc != AIM_ERR_CONVERGE || error[a].n_unconverged_panels == 0))) {
                    fprintf(stderr, "FAIL: tilted basin %d, N=%.12g, exact=%.12g, estimate=%.4g, rc=%d\n",
                            (int)a, pair[a].N, ref[a], error[a].radial_error_N, (int)rc);
                    return 1;
                }
            }
        }
        if (aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0) != AIM_OK) return 1;
        (void)remove(path);
    }

    /* Test (f): /integrals storage (1e S/T/Vne/Hcore/Vnn, dense & 8-fold COO ERI, Cholesky DF, real+complex AOM) */
    {
        char wfx_f[1024], h5_f[1024];
        make_scratch_path(wfx_f, sizeof(wfx_f), "aim_h5_test_ints.wfx");
        make_scratch_path(h5_f,  sizeof(h5_f),  "aim_h5_test_ints.aimh5");
        const double Z_h2[2] = {1.0, 1.0};
        const double xyz_h2[6] = {0.0, 0.0, -0.7, 0.0, 0.0, 0.7};
        const int32_t ctr0[2] = {0, 1}, kt[2] = {1, 1};
        const double al = 0.5;
        const double exps2[2] = {al, al};
        const double R_h2 = 1.4;
        const double nrm = pow(2.0 * al / 3.14159265358979323846, 0.75);
        const double S12 = exp(-0.5 * al * R_h2 * R_h2);
        const double occ_rhf[1] = {2.0};
        const double c_orb = nrm / sqrt(2.0 * (1.0 + S12));
        const double mo2[2] = {c_orb, c_orb};
        aim_wfn *wfn_h2 = aim_wfn_create_raw_prims(
            2, Z_h2, xyz_h2, 2, ctr0, kt, NULL, exps2, 1, occ_rhf, mo2, NULL, 1, NULL, NULL, &st);
        if (!wfn_h2 || st != AIM_OK) {
            fprintf(stderr, "FAIL (f): create_raw_prims st=%d\n", (int)st);
            return 1;
        }
        if (aim_wfn_write_wfx3(wfn_h2, wfx_f) != AIM_OK ||
            aim_wfx_to_h5(wfx_f, h5_f) != AIM_OK) {
            fprintf(stderr, "FAIL (f): wfx_to_aim_h5 failed\n");
            return 1;
        }

        double S_ref[4] = {0}, T_ref[4] = {0}, V_ref[4] = {0}, ERI_ref[16] = {0};
        if (aim_md_int1e(wfn_h2, S_ref, T_ref, V_ref) != AIM_OK ||
            aim_md_int2e_full(ctx, wfn_h2, ERI_ref) != AIM_OK) return 1;

        /* 1. Dense /integrals population */
        if (aim_h5_populate_md_integrals(ctx, wfn_h2, h5_f, 1, 0, 1e-13) != AIM_OK) {
            fprintf(stderr, "FAIL (f): populate dense failed\n");
            return 1;
        }
        double vnn_read = 0.0;
        if (aim_h5_read_core_energy(h5_f, &vnn_read) != AIM_OK ||
            fabs(vnn_read - 1.0 / R_h2) > 1e-13) {
            fprintf(stderr, "FAIL (f): Vnn mismatch %.15f vs %.15f\n", vnn_read, 1.0 / R_h2);
            return 1;
        }
        int32_t nc = 0, nr = 0, nk = 0, nb_q = 0;
        double S_h5[4] = {0}, H_h5[4] = {0}, ERI_dense[16] = {0};
        if (aim_h5_read_int1e_matrix(h5_f, "overlap", &nc, &nr, &nk, 4, S_h5) != AIM_OK ||
            nc != 1 || nr != 2 || nk != 2 ||
            aim_h5_read_int1e_matrix(h5_f, "core_hamiltonian", &nc, &nr, &nk, 4, H_h5) != AIM_OK ||
            aim_h5_read_eri_dense(h5_f, &nb_q, 16, ERI_dense) != AIM_OK || nb_q != 2) {
            fprintf(stderr, "FAIL (f): read dense integrals failed\n");
            return 1;
        }
        for (int i = 0; i < 4; ++i) {
            if (fabs(S_h5[i] - S_ref[i]) > 1e-14 || fabs(H_h5[i] - (T_ref[i] + V_ref[i])) > 1e-14) {
                fprintf(stderr, "FAIL (f): 1e mismatch at %d\n", i);
                return 1;
            }
        }
        for (int i = 0; i < 16; ++i) {
            if (fabs(ERI_dense[i] - ERI_ref[i]) > 1e-14) {
                fprintf(stderr, "FAIL (f): dense ERI mismatch %.3e\n", fabs(ERI_dense[i] - ERI_ref[i]));
                return 1;
            }
        }

        /* 2. Reconstruct RHF H2 energy from stored /integrals and verify 8-fold sparse_coo round-trip */
        if (aim_h5_populate_md_integrals(ctx, wfn_h2, h5_f, 1, 1, 1e-15) != AIM_OK) {
            fprintf(stderr, "FAIL (f): populate sparse_coo failed\n");
            return 1;
        }
        double ERI_coo[16] = {0};
        if (aim_h5_read_eri_dense(h5_f, &nb_q, 16, ERI_coo) != AIM_OK) return 1;
        for (int i = 0; i < 16; ++i) {
            if (fabs(ERI_coo[i] - ERI_ref[i]) > 1e-14) {
                fprintf(stderr, "FAIL (f): sparse_coo 8-fold ERI mismatch %.3e\n", fabs(ERI_coo[i] - ERI_ref[i]));
                return 1;
            }
        }
        /* D = 2 * C * C^T in unrolled primitive space (mo2[p] / nrm * nrm = mo2[p]) */
        double D2[4];
        for (int p = 0; p < 2; ++p) for (int q = 0; q < 2; ++q) D2[p * 2 + q] = 2.0 * mo2[p] * mo2[q];
        double E_one = 0.0, E_two = 0.0;
        for (int p = 0; p < 2; ++p) {
            for (int q = 0; q < 2; ++q) {
                E_one += D2[p * 2 + q] * H_h5[p * 2 + q];
                for (int r = 0; r < 2; ++r) {
                    for (int s = 0; s < 2; ++s) {
                        double j_term = ERI_coo[((p * 2 + q) * 2 + r) * 2 + s];
                        double k_term = ERI_coo[((p * 2 + r) * 2 + q) * 2 + s];
                        E_two += 0.5 * D2[p * 2 + q] * D2[r * 2 + s] * (j_term - 0.5 * k_term);
                    }
                }
            }
        }
        double E_tot_coo = E_one + E_two + vnn_read;
        if (!isfinite(E_tot_coo) || fabs(E_tot_coo) < 0.5) {
            fprintf(stderr, "FAIL (f): implausible RHF E_tot = %.12f\n", E_tot_coo);
            return 1;
        }

        /* 3. Cholesky DF factor storage & exact ERI reconstruction check */
        double B_df[8] = {
            0.7, 0.2, 0.2, 0.7,
            0.1, -0.3, -0.3, 0.4
        };
        if (aim_h5_write_cholesky_df(h5_f, "unrolled_primitives", 2, 2, 1e-12, B_df) != AIM_OK) return 1;
        double ERI_df[16] = {0};
        if (aim_h5_read_eri_dense(h5_f, &nb_q, 16, ERI_df) != AIM_OK) return 1;
        for (int pq = 0; pq < 4; ++pq) {
            for (int rs = 0; rs < 4; ++rs) {
                double ref = B_df[pq] * B_df[rs] + B_df[4 + pq] * B_df[4 + rs];
                if (fabs(ERI_df[pq * 4 + rs] - ref) > 1e-14) {
                    fprintf(stderr, "FAIL (f): cholesky_df mismatch\n");
                    return 1;
                }
            }
        }

        /* 4. Real + Complex spinor AOM round-trip */
        double aom_re[8] = {0.5, 0.1, 0.1, 0.5,  0.5, -0.1, -0.1, 0.5};
        double aom_im[8] = {0.0, 0.05, -0.05, 0.0,  0.0, -0.05, 0.05, 0.0};
        double aom_re_r[8] = {0}, aom_im_r[8] = {0};
        int32_t nb_aom = 0, no_aom = 0, has_im = 0;
        if (aim_h5_write_aom(h5_f, "spinor", 2, 2, aom_re, aom_im) != AIM_OK ||
            aim_h5_read_aom(h5_f, &nb_aom, &no_aom, &has_im, 8, aom_re_r, aom_im_r) != AIM_OK ||
            nb_aom != 2 || no_aom != 2 || has_im != 1) {
            fprintf(stderr, "FAIL (f): AOM write/read failed\n");
            return 1;
        }
        for (int i = 0; i < 8; ++i) {
            if (fabs(aom_re[i] - aom_re_r[i]) > 1e-14 || fabs(aom_im[i] - aom_im_r[i]) > 1e-14) {
                fprintf(stderr, "FAIL (f): AOM data mismatch\n");
                return 1;
            }
        }

        aim_wfn_destroy(wfn_h2);
        (void)remove(wfx_f); (void)remove(h5_f);
    }

    /* Test (g): /aim calculation project runner + topology, basins, and 4c BIE persistence */
    {
        char wfx_g[1024], h5_g[1024];
        make_scratch_path(wfx_g, sizeof(wfx_g), "aim_h5_test_proj.wfx");
        make_scratch_path(h5_g,  sizeof(h5_g),  "aim_h5_test_proj.aimh5");
        const double Z_h2[2] = {1.0, 1.0};
        const double xyz_h2[6] = {0.0, 0.0, -0.7, 0.0, 0.0, 0.7};
        const int32_t ctr0[2] = {0, 1}, kt[2] = {1, 1};
        const double al_g = 1.5, exps2[2] = {al_g, al_g};
        double R_h2 = 1.4;
        double nrm = pow(2.0 * al_g / 3.14159265358979323846, 0.75);
        double s12 = exp(-0.5 * al_g * (R_h2 * R_h2));
        double norm1 = nrm / sqrt(2.0 * (1.0 + s12));
        double mo_c[2] = {norm1, norm1}, occ[1] = {2.0};
        aim_wfn *wfn_h2 = aim_wfn_create_raw_prims(
            2, Z_h2, xyz_h2, 2, ctr0, kt, NULL, exps2, 1, occ, mo_c, NULL, 1, NULL, NULL, &st);
        if (!wfn_h2 || st != AIM_OK || aim_wfn_set_rhf_exchange_cumulant(wfn_h2) != AIM_OK ||
            aim_wfn_write_wfx3(wfn_h2, wfx_g) != AIM_OK ||
            aim_wfx_to_h5(wfx_g, h5_g) != AIM_OK) {
            fprintf(stderr, "FAIL (g): H2 setup failed\n");
            return 1;
        }
        aim_wfn_destroy(wfn_h2);

        int32_t n_cps = 0, n_atoms = 0;
        if (aim_h5_run_project(ctx, h5_g, 0, 1, &n_cps, &n_atoms) != AIM_OK ||
            n_cps != 3 || n_atoms != 2) {
            fprintf(stderr, "FAIL (g): aim_h5_run_project failed (n_cps=%d n_atoms=%d)\n",
                    (int)n_cps, (int)n_atoms);
            return 1;
        }

        int32_t n_cps_q = 0, n_atoms_q = 0, has_bie = 0;
        if (aim_h5_read_topology(h5_g, &n_cps_q, 0, NULL, NULL) != AIM_OK || n_cps_q != 3 ||
            aim_h5_read_basins(h5_g, &n_atoms_q, &has_bie, 0, NULL, NULL) != AIM_OK ||
            n_atoms_q != 2 || has_bie != 0) {
            fprintf(stderr, "FAIL (g): query topology/basins failed\n");
            return 1;
        }
        aim_cp cps_r[8];
        aim_cp_search_report cp_rep;
        aim_atom_result at_r[2];
        aim_basin_error err_r[2];
        aim_basin_error sentinel[2] = {{123.0, 456.0, 789, 42}, {321.0, 654.0, 987, 24}};
        int32_t has_errors = 0;
        if (aim_h5_read_basin_errors_present(h5_g, &has_errors) != AIM_OK || has_errors != 1 ||
            aim_h5_read_basins(h5_g, &n_atoms_q, NULL, 1, NULL, sentinel) != AIM_ERR_RANGE ||
            n_atoms_q != 2 || sentinel[0].radial_error_N != 123.0 || sentinel[1].n_unconverged_panels != 24 ||
            aim_h5_read_basins(h5_g, &n_atoms_q, NULL, -1, NULL, sentinel) != AIM_ERR_ARG ||
            aim_h5_read_basins(h5_g, &n_atoms_q, NULL, 2, NULL, err_r) != AIM_OK) {
            fprintf(stderr, "FAIL (g): errors-only buffer capacity or metadata\n");
            return 1;
        }
        if (aim_h5_read_topology(h5_g, &n_cps_q, 8, cps_r, &cp_rep) != AIM_OK ||
            cp_rep.euler != 1 || cp_rep.counts_nbrc[0] != 2 || cp_rep.counts_nbrc[1] != 1 ||
            aim_h5_read_basins(h5_g, &n_atoms_q, &has_bie, 2, at_r, err_r) != AIM_OK ||
            fabs((at_r[0].N + at_r[1].N) - 2.0) > 1e-3) {
            fprintf(stderr, "FAIL (g): readback topology/basins mismatch\n");
            return 1;
        }
        double e_intra_r[2] = {0};
        int32_t nr_bie = 0, nc_bie = 0;

        /* Explicit 4c BIE + Gaunt/Breit channel persistence round-trip */
        const double eint[2] = {-1.1, -1.2};
        const double vg[4] = {0.0, 0.004, 0.004, 0.0};
        const double vb[4] = {0.0, -0.001, -0.001, 0.0};
        aim_4c_atom_bie a4c[2];
        memset(a4c, 0, sizeof(a4c));
        a4c[0].atom_index = 0; a4c[0].converged = 1; a4c[0].E_dcb = -1.097;
        a4c[1].atom_index = 1; a4c[1].converged = 1; a4c[1].E_dcb = -1.197;
        aim_4c_bie_report r4c;
        memset(&r4c, 0, sizeof(r4c));
        r4c.xc_tier = 1; r4c.closure_verified = 1; r4c.sum_E_dcb = -2.294;
        aim_h5_bie_data bie4;
        memset(&bie4, 0, sizeof(bie4));
        bie4.n_atoms = 2;
        bie4.is_four_component = 1;
        bie4.e_intra = eint;
        bie4.v_gaunt_matrix = vg;
        bie4.v_breit_retard_matrix = vb;
        bie4.atoms_4c = a4c;
        bie4.report_4c = &r4c;
        double vg_r[4] = {0}, vb_r[4] = {0};
        if (aim_h5_write_bie(h5_g, &bie4) != AIM_OK ||
            aim_h5_read_bie_matrix(h5_g, "e_intra", &nr_bie, &nc_bie, 2, e_intra_r) != AIM_OK ||
            nr_bie != 2 || nc_bie != 1 || fabs(e_intra_r[0] + 1.1) > 1e-13 ||
            aim_h5_read_bie_matrix(h5_g, "v_gaunt_matrix", &nr_bie, &nc_bie, 4, vg_r) != AIM_OK ||
            nr_bie != 2 || nc_bie != 2 || fabs(vg_r[1] - 0.004) > 1e-14 ||
            aim_h5_read_bie_matrix(h5_g, "v_breit_retard_matrix", &nr_bie, &nc_bie, 4, vb_r) != AIM_OK ||
            fabs(vb_r[2] + 0.001) > 1e-14) {
            fprintf(stderr, "FAIL (g): 4c BIE Gaunt/Breit persistence failed\n");
            return 1;
        }

        hid_t f = H5Fopen(h5_g, H5F_ACC_RDWR, H5P_DEFAULT);
        int ok = f >= 0 && H5Ldelete(f, "aim/basins/radial_error_N", H5P_DEFAULT) >= 0;
        if (f >= 0) H5Fclose(f);
        if (!ok || aim_h5_read_basins(h5_g, &n_atoms_q, NULL, 2, NULL, err_r) != AIM_ERR_PARSE) {
            fprintf(stderr, "FAIL (g): missing radial error column\n");
            return 1;
        }
        f = H5Fopen(h5_g, H5F_ACC_RDWR, H5P_DEFAULT);
        hid_t flag = f >= 0 ? H5Dopen2(f, "aim/basins/errors_present", H5P_DEFAULT) : -1;
        int32_t invalid = 2;
        ok = flag >= 0 && H5Dwrite(flag, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, &invalid) >= 0;
        if (flag >= 0) H5Dclose(flag);
        if (f >= 0) H5Fclose(f);
        if (!ok || aim_h5_read_basin_errors_present(h5_g, &has_errors) != AIM_ERR_PARSE ||
            aim_h5_read_basins(h5_g, &n_atoms_q, NULL, 0, NULL, NULL) != AIM_ERR_PARSE) {
            fprintf(stderr, "FAIL (g): malformed errors_present flag\n");
            return 1;
        }
        (void)remove(wfx_g); (void)remove(h5_g);
    }

    /* Test (h): HDF5 libver bounds (V110 default + superblock compatibility <= 3 + setter validation) */
    {
        int32_t lv_lo = 0, lv_hi = 0;
        if (aim_h5_get_libver(&lv_lo, &lv_hi) != AIM_OK ||
            lv_lo != AIM_H5_LIBVER_V110 || lv_hi != AIM_H5_LIBVER_V110) {
            fprintf(stderr, "FAIL (h): expected default libver V110..V110, got %d..%d\n", (int)lv_lo, (int)lv_hi);
            return 1;
        }
        if (aim_h5_set_libver(AIM_H5_LIBVER_V112, AIM_H5_LIBVER_V110) != AIM_ERR_ARG ||
            aim_h5_set_libver(0, AIM_H5_LIBVER_V110) != AIM_ERR_ARG) {
            fprintf(stderr, "FAIL (h): invalid libver bounds should return AIM_ERR_ARG\n");
            return 1;
        }
        char h5_h[1024];
        make_scratch_path(h5_h, sizeof(h5_h), "aim_h5_test_libver.aimh5");
        if (aim_h5_project_create(h5_h, "Libver Check") != AIM_OK) {
            fprintf(stderr, "FAIL (h): aim_h5_project_create failed\n");
            return 1;
        }
        int32_t f_lo = 0, f_hi = 0;
        if (aim_h5_get_file_libver(h5_h, &f_lo, &f_hi) != AIM_OK ||
            f_lo != AIM_H5_LIBVER_V110 || f_hi != AIM_H5_LIBVER_V110) {
            fprintf(stderr, "FAIL (h): file libver expected V110..V110, got %d..%d\n", (int)f_lo, (int)f_hi);
            return 1;
        }
        hid_t fid_chk = H5Fopen(h5_h, H5F_ACC_RDONLY, H5P_DEFAULT);
        H5F_info2_t finfo;
        memset(&finfo, 0, sizeof(finfo));
        if (fid_chk < 0 || H5Fget_info2(fid_chk, &finfo) < 0 || finfo.super.version > 3u) {
            fprintf(stderr, "FAIL (h): expected HDF5 superblock version <= 3 (V110 compat), got %u\n",
                    (unsigned)finfo.super.version);
            if (fid_chk >= 0) H5Fclose(fid_chk);
            return 1;
        }
        H5Fclose(fid_chk);
        if (aim_h5_set_libver(AIM_H5_LIBVER_V18, AIM_H5_LIBVER_V110) != AIM_OK ||
            aim_h5_get_libver(&lv_lo, &lv_hi) != AIM_OK ||
            lv_lo != AIM_H5_LIBVER_V18 || lv_hi != AIM_H5_LIBVER_V110 ||
            aim_h5_set_libver(AIM_H5_LIBVER_V110, AIM_H5_LIBVER_V110) != AIM_OK) {
            fprintf(stderr, "FAIL (h): set/restore libver failed\n");
            return 1;
        }
        (void)remove(h5_h);
    }

    /* Test (i), (j), (k): Multi-molecule project, /approx_density cartoon 0-ULP roundtrip, & MT HDF5 I/O stress */
    {
        char proj_h5[1024], wfx_edf_i[1024], wfx_he_i[1024], wfx_4c_i[1024], wfx_ext_i[1024];
        make_scratch_path(proj_h5,   sizeof(proj_h5),   "aim_h5_test_multi.h5");
        make_scratch_path(wfx_edf_i, sizeof(wfx_edf_i), "aim_h5_test_multi_edf.wfx");
        make_scratch_path(wfx_he_i,  sizeof(wfx_he_i),  "aim_h5_test_multi_he.wfx");
        make_scratch_path(wfx_4c_i,  sizeof(wfx_4c_i),  "aim_h5_test_multi_4c.wfx");
        make_scratch_path(wfx_ext_i, sizeof(wfx_ext_i), "aim_h5_test_multi_ext4c.wfx");

        const double Z_h2[2] = {1.0, 1.0};
        const double xyz_h2[6] = {0.11, -0.07, -0.7, 0.11, -0.07, 0.7};
        const int32_t ctr0[2] = {0, 1}, kt[2] = {1, 1};
        const double al_h2 = 1.4, exps2[2] = {al_h2, al_h2};
        const double nrm_h2 = pow(2.0 * al_h2 / 3.14159265358979323846, 0.75);
        const double s12_h2 = exp(-0.5 * al_h2 * 1.4 * 1.4);
        const double c_h2 = nrm_h2 / sqrt(2.0 * (1.0 + s12_h2));
        const double mo_h2[2] = {c_h2, c_h2}, occ_h2[1] = {2.0};
        aim_wfn *wfn_h2 = aim_wfn_create_raw_prims(
            2, Z_h2, xyz_h2, 2, ctr0, kt, NULL, exps2, 1, occ_h2, mo_h2, NULL, 1, NULL, NULL, &st);
        if (!wfn_h2 || st != AIM_OK) {
            fprintf(stderr, "FAIL (i): create H2 wfn failed\n");
            return 1;
        }
        {
            double ns = pow(2.0 * 0.65 / 3.14159265358979323846, 0.75);
            char txt[2048];
            (void)snprintf(txt, sizeof(txt),
                "<Title>\n He Atom\n</Title>\n<Keywords>\n GTO\n</Keywords>\n"
                "<Number of Nuclei>\n 1\n</Number of Nuclei>\n<Number of Primitives>\n 1\n</Number of Primitives>\n"
                "<Number of Occupied Molecular Orbitals>\n 1\n</Number of Occupied Molecular Orbitals>\n"
                "<Net Charge>\n 0.0\n</Net Charge>\n<Number of Electrons>\n 2\n</Number of Electrons>\n"
                "<Nuclear Charges>\n 2.0\n</Nuclear Charges>\n"
                "<Nuclear Cartesian Coordinates>\n 0.0 0.0 0.0\n</Nuclear Cartesian Coordinates>\n"
                "<Primitive Centers>\n 1\n</Primitive Centers>\n<Primitive Types>\n 1\n</Primitive Types>\n"
                "<Primitive Exponents>\n 0.65\n</Primitive Exponents>\n"
                "<Molecular Orbital Occupation Numbers>\n 2.0\n</Molecular Orbital Occupation Numbers>\n"
                "<Molecular Orbital Primitive Coefficients>\n<MO Number>\n 1\n</MO Number>\n %.17e\n</Molecular Orbital Primitive Coefficients>\n"
                "<End of WFX File>\n", ns);
            if (!write_text_file(wfx_he_i, txt)) return 1;
        }
        {
            double ns = pow(2.0 * 0.5 / 3.14159265358979323846, 0.75);
            char txt[4096];
            (void)snprintf(txt, sizeof(txt),
                "<Title>\n EDF Mg Multi\n</Title>\n<Keywords>\n GTO\n</Keywords>\n"
                "<Number of Nuclei>\n 1\n</Number of Nuclei>\n<Number of Primitives>\n 1\n</Number of Primitives>\n"
                "<Number of Occupied Molecular Orbitals>\n 1\n</Number of Occupied Molecular Orbitals>\n"
                "<Net Charge>\n 0.0\n</Net Charge>\n<Number of Electrons>\n 2\n</Number of Electrons>\n"
                "<Nuclear Charges>\n 12.0\n</Nuclear Charges>\n"
                "<Nuclear Cartesian Coordinates>\n 0.0 0.0 0.0\n</Nuclear Cartesian Coordinates>\n"
                "<Primitive Centers>\n 1\n</Primitive Centers>\n<Primitive Types>\n 1\n</Primitive Types>\n"
                "<Primitive Exponents>\n 0.5\n</Primitive Exponents>\n"
                "<Molecular Orbital Occupation Numbers>\n 2.0\n</Molecular Orbital Occupation Numbers>\n"
                "<Molecular Orbital Primitive Coefficients>\n<MO Number>\n 1\n</MO Number>\n %.17e\n</Molecular Orbital Primitive Coefficients>\n"
                "<Number of EDF Primitives>\n 1\n</Number of EDF Primitives>\n"
                "<EDF Primitive Centers>\n 1\n</EDF Primitive Centers>\n<EDF Primitive Types>\n 1\n</EDF Primitive Types>\n"
                "<EDF Primitive Exponents>\n 8.5\n</EDF Primitive Exponents>\n<EDF Primitive Coefficients>\n 10.0\n</EDF Primitive Coefficients>\n"
                "<End of WFX File>\n", ns);
            if (!write_text_file(wfx_edf_i, txt)) return 1;
        }
        {
            double nl = pow(2.0 * 1.1 / 3.14159265358979323846, 0.75);
            double ns = pow(2.0 * 3.5 / 3.14159265358979323846, 0.75);
            /* The large s component is unit normalized before its coefficient
             * scale; the small x-Gaussian contributes 1/(4 alpha) times the
             * corresponding normalized s-Gaussian norm. Normalize the complete
             * 4c spinor so the declared two-electron trace is physically true. */
            double norm4c = 1.0 / sqrt(0.99 * 0.99 + 0.05 * 0.05 / (4.0 * 3.5));
            char txt[4096];
            (void)snprintf(txt, sizeof(txt),
                "<Title>\n 4c Multi\n</Title>\n<Keywords>\n GTO\n</Keywords>\n"
                "<Number of Nuclei>\n 1\n</Number of Nuclei>\n<Number of Primitives>\n 1\n</Number of Primitives>\n"
                "<Number of Occupied Molecular Orbitals>\n 1\n</Number of Occupied Molecular Orbitals>\n"
                "<Net Charge>\n 0.0\n</Net Charge>\n<Number of Electrons>\n 2\n</Number of Electrons>\n"
                "<Nuclear Charges>\n 2.0\n</Nuclear Charges>\n"
                "<Nuclear Cartesian Coordinates>\n 0.0 0.0 0.0\n</Nuclear Cartesian Coordinates>\n"
                "<Primitive Centers>\n 1\n</Primitive Centers>\n<Primitive Types>\n 1\n</Primitive Types>\n"
                "<Primitive Exponents>\n 1.1\n</Primitive Exponents>\n"
                "<PGA Extended WFX Version>\n PGA-WFX-2.0  test\n</PGA Extended WFX Version>\n"
                "<Relativistic 4c and X2C Spinor Blocks>\n"
                "<Relativistic Hamiltonian>\n DIRAC-COULOMB\n</Relativistic Hamiltonian>\n"
                "<Speed of Light au>\n 137.035999084\n</Speed of Light au>\n" /* host-declared */
                "<Small Component Primitive Count>\n 1\n</Small Component Primitive Count>\n"
                "<Small Component Primitive Centers>\n 1\n</Small Component Primitive Centers>\n"
                "<Small Component Primitive Types>\n 2\n</Small Component Primitive Types>\n"
                "<Small Component Primitive Exponents>\n 3.5\n</Small Component Primitive Exponents>\n"
                "<Small Component Primitive Exponents Lx Ly Lz>\n 1 0 0\n</Small Component Primitive Exponents Lx Ly Lz>\n"
                "<Kramers Spinor Count>\n 2\n</Kramers Spinor Count>\n<Kramers Pair Spinor Count>\n 1\n</Kramers Pair Spinor Count>\n"
                "<Quaternion Kramers Spinor Basis>\n"
                "<Spinor Number>\n 1\n</Spinor Number>\n 1 1 -0.9 1.0 1\n"
                "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n %.17e 0 0 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
                "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n %.17e 0 0 0\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
                "<Spinor Number>\n 2\n</Spinor Number>\n 1 -1 -0.9 1.0 1\n"
                "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n 0 0 %.17e 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
                "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n 0 0 %.17e 0\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
                "</Quaternion Kramers Spinor Basis>\n"
                "<Kramers State Specific Spinor 1-RDMs>\n<KRDM Block>\n 1 CI_UNRELAXED 2\n"
                "<Real Part>\n 1 0 0 1\n</Real Part>\n<Imag Part>\n 0 0 0 0\n</Imag Part>\n</KRDM Block>\n"
                "</Kramers State Specific Spinor 1-RDMs>\n"
                "</Relativistic 4c and X2C Spinor Blocks>\n"
                "<AIM SCF Density Convergence>\n 1.0e-7\n</AIM SCF Density Convergence>\n"
                "<End of WFX File>\n",
                norm4c * 0.99 * nl, norm4c * 0.05 * ns,
                norm4c * 0.99 * nl, -norm4c * 0.05 * ns);
            if (!write_text_file(wfx_4c_i, txt)) return 1;
        }

        if (aim_h5_project_create(proj_h5, "Multi-Mol Suite") != AIM_OK ||
            aim_h5_add_wfn_molecule(proj_h5, "h2_rhf", wfn_h2, "H2 RHF") != AIM_OK ||
            aim_h5_add_wfx_molecule(proj_h5, "edf_mg", wfx_edf_i) != AIM_OK ||
            aim_h5_add_wfx_molecule(proj_h5, "he_atom", wfx_he_i) != AIM_OK) {
            fprintf(stderr, "FAIL (i): project create / add molecules failed\n");
            return 1;
        }
        int32_t mcnt = 0;
        if (aim_h5_molecule_count(proj_h5, &mcnt) != AIM_OK || mcnt != 3) {
            fprintf(stderr, "FAIL (i): expected molecule_count 3, got %d\n", (int)mcnt);
            return 1;
        }
        const char *exp_ids[3] = {"h2_rhf", "edf_mg", "he_atom"};
        for (int32_t m = 0; m < 3; ++m) {
            char mid[64] = {0};
            if (aim_h5_molecule_id(proj_h5, m, 64, mid) != AIM_OK || strcmp(mid, exp_ids[m]) != 0) {
                fprintf(stderr, "FAIL (i): molecule_id[%d] = '%s' != '%s'\n", (int)m, mid, exp_ids[m]);
                return 1;
            }
        }
        int32_t n_done = 0;
        if (aim_h5_run_all_molecules(ctx, proj_h5, 0, 1, &n_done) != AIM_OK || n_done != 3) {
            fprintf(stderr, "FAIL (i): aim_h5_run_all_molecules failed (n_done=%d)\n", (int)n_done);
            return 1;
        }
        if (aim_h5_add_wfx_molecule(proj_h5, "spinor_4c", wfx_4c_i) != AIM_OK ||
            aim_h5_molecule_count(proj_h5, &mcnt) != AIM_OK || mcnt != 4) {
            fprintf(stderr, "FAIL (i): adding 4c spinor molecule failed\n");
            return 1;
        }
        double scf_conv_h5 = 0.0;
        if (!get_h5_f64_scalar(proj_h5, "/molecules/spinor_4c/system/scf_density_convergence", &scf_conv_h5) ||
            fabs(scf_conv_h5 - 1.0e-7) > 1.0e-21) {
            fprintf(stderr, "FAIL (i): 4c WFX-to-H5 lost the declared SCF density convergence\n");
            return 1;
        }
        char spec_h2[1400], spec_4c[1400];
        (void)snprintf(spec_h2, sizeof(spec_h2), "%s#h2_rhf", proj_h5);
        (void)snprintf(spec_4c, sizeof(spec_4c), "%s#spinor_4c", proj_h5);
        int32_t fmt_h2 = 0;
        aim_wfn *wfn_h2_m1 = aim_wfn_load_file(spec_h2, &fmt_h2, NULL, NULL, &st);
        aim_wfn *wfn_h2_m2 = aim_h5_load_molecule(proj_h5, "h2_rhf", NULL, &st);
        if (!wfn_h2_m1 || !wfn_h2_m2 || fmt_h2 != AIM_FMT_H5 ||
            !compare_wfn_density(ctx, wfn_h2, wfn_h2_m1, "multi_h2_hash", 1e-13) ||
            !compare_wfn_density(ctx, wfn_h2, wfn_h2_m2, "multi_h2_api", 1e-13)) {
            return 1;
        }
        aim_wfn_destroy(wfn_h2_m1); aim_wfn_destroy(wfn_h2_m2);

        aim_wfx_4c_density *d4_m = aim_wfx_4c_density_load_state(spec_4c, 1, "CI_UNRELAXED", &st);
        aim_wfx_4c_density *d4_wfx = aim_wfx_4c_density_load_state(wfx_4c_i, 1, "CI_UNRELAXED", &st);
        if (!d4_m || !d4_wfx) {
            fprintf(stderr, "FAIL (i): 4c #spinor_4c load failed (st=%d)\n", (int)st);
            return 1;
        }
        double r4_a = 0.0, r4_b = 0.0;
        if (aim_wfx_4c_density_eval_point(d4_m, g_probes[0], 0, &r4_a, NULL, NULL) != AIM_OK ||
            aim_wfx_4c_density_eval_point(d4_wfx, g_probes[0], 0, &r4_b, NULL, NULL) != AIM_OK ||
            fabs(r4_a - r4_b) > 1e-13) {
            fprintf(stderr, "FAIL (i): 4c #spinor_4c density mismatch\n");
            return 1;
        }
        aim_wfx_4c_density_destroy(d4_m);
        aim_wfx_4c_density_destroy(d4_wfx);
        aim_multipole_approx_density_options mad_opt_4c = {2, 0, 0.0, 0.0, 0.0};
        if (aim_h5_build_and_store_approx_density(ctx, spec_4c, &mad_opt_4c) != AIM_OK) {
            fprintf(stderr, "FAIL (i): build_and_store_approx_density on 4c #spinor_4c failed\n");
            return 1;
        }
        int32_t ncp_4c = 0, nat_4c = 0;
        if (aim_ctx_set_param_str(ctx, "basin.bie_partition", "topological_component_sum", NULL, 0) != AIM_OK) return 1;
        if (aim_h5_run_project(ctx, spec_4c, 1, 0, &ncp_4c, &nat_4c) != AIM_OK || ncp_4c < 1 || nat_4c != 1) {
            fprintf(stderr, "FAIL (i): run_project on 4c #spinor_4c failed (ncp=%d, nat=%d)\n", (int)ncp_4c, (int)nat_4c);
            return 1;
        }
        if (aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0) != AIM_OK) return 1;
        aim_h5_symmetry_report sym4c;
        if (aim_h5_read_symmetry(spec_4c, &sym4c) != AIM_OK ||
            fabs(sym4c.declared_scf_convergence - 1.0e-7) > 1.0e-21 ||
            fabs(sym4c.state_tol - 1.0e-6) > 1.0e-15) {
            fprintf(stderr, "FAIL (i): 4c symmetry certificate ignored the declared density convergence\n");
            return 1;
        }
        if (aim_h5_extract_molecule_wfx(proj_h5, "spinor_4c", wfx_ext_i) != AIM_OK) {
            fprintf(stderr, "FAIL (i): extract_molecule_wfx spinor_4c failed\n");
            return 1;
        }
        if (file_contains_text(wfx_ext_i, "<AIM SCF Density Convergence>") != 1) {
            fprintf(stderr, "FAIL (i): spinor H5-to-WFX lost the SCF density convergence tag\n");
            return 1;
        }

        /* Verify /aim/debug traced paths generated by run_all_molecules on h2_rhf */
        {
            int32_t np_h2 = 0, npts_h2 = 0;
            if (aim_h5_read_traced_paths(spec_h2, &np_h2, &npts_h2, 0, NULL, 0, NULL, NULL, NULL) != AIM_OK ||
                np_h2 < 2 || npts_h2 < 4 || np_h2 > 64 || npts_h2 > 4096) {
                fprintf(stderr, "FAIL (i): read_traced_paths query on #h2_rhf failed (np=%d, npts=%d)\n",
                        (int)np_h2, (int)npts_h2);
                return 1;
            }
            aim_h5_traced_path_meta pmeta[64];
            double *pxyz = (double *)malloc((size_t)npts_h2 * 3u * sizeof(double));
            double *prho = (double *)malloc((size_t)npts_h2 * sizeof(double));
            double *pgrm = (double *)malloc((size_t)npts_h2 * sizeof(double));
            if (!pxyz || !prho || !pgrm) {
                free(pxyz); free(prho); free(pgrm);
                return 1;
            }
            int32_t np_got = 0, npts_got = 0;
            if (aim_h5_read_traced_paths(spec_h2, &np_got, &npts_got, np_h2, pmeta, (size_t)npts_h2, pxyz, prho, pgrm) != AIM_OK) {
                free(pxyz); free(prho); free(pgrm);
                fprintf(stderr, "FAIL (i): read_traced_paths load on #h2_rhf failed\n");
                return 1;
            }
            int saw_atom0 = 0, saw_atom1 = 0;
            for (int32_t ip = 0; ip < np_got; ++ip) {
                if (pmeta[ip].path_kind == AIM_H5_PATH_BOND_BRANCH && pmeta[ip].converged == 1) {
                    if (pmeta[ip].terminus_atom_index == 0) saw_atom0 = 1;
                    if (pmeta[ip].terminus_atom_index == 1) saw_atom1 = 1;
                }
            }
            free(pxyz); free(prho); free(pgrm);
            if (!saw_atom0 || !saw_atom1) {
                fprintf(stderr, "FAIL (i): #h2_rhf missing converged bond branches to atoms 0 & 1\n");
                return 1;
            }
        }

        /* Test (j): /approx_density cartoon (lmax=4) + persistence merge tree 0.0-ULP round-trip */
        aim_multipole_approx_density_options mad_opt = {4, 0, 0.0, 0.0, 0.0};
        aim_multipole_approx_density *mad_orig = aim_multipole_approx_density_build_wfn(ctx, wfn_h2, &mad_opt, &st);
        if (!mad_orig || st != AIM_OK) {
            fprintf(stderr, "FAIL (j): build approx_density failed (%d)\n", (int)st);
            return 1;
        }
        aim_cp cps_h2[16];
        aim_cp_search_report rep_h2;
        aim_multipole_approx_density_report mrep_orig, mrep_read;
        memset(&rep_h2, 0, sizeof(rep_h2));
        memset(&mrep_orig, 0, sizeof(mrep_orig));
        memset(&mrep_read, 0, sizeof(mrep_read));
        if (aim_search_critical_points_multipole_approx_density(
                ctx, wfn_h2, NULL, &mad_opt, 16, cps_h2, &rep_h2, &mrep_orig) != AIM_OK ||
            aim_h5_write_approx_density(spec_h2, mad_orig, &mrep_orig, rep_h2.n_written, cps_h2) != AIM_OK) {
            fprintf(stderr, "FAIL (j): write_approx_density failed\n");
            return 1;
        }
        aim_persistence_peak pks_orig[16], pks_read[16];
        aim_persistence_report prep_orig, prep_read;
        memset(pks_orig, 0, sizeof(pks_orig));
        memset(pks_read, 0, sizeof(pks_read));
        memset(&prep_orig, 0, sizeof(prep_orig));
        memset(&prep_read, 0, sizeof(prep_read));
        if (aim_persistence_superbasins_wfn(ctx, wfn_h2, &mad_opt, NULL, 1e-4, 0.0, 16, pks_orig, &prep_orig) != AIM_OK ||
            aim_h5_write_persistence_tree(spec_h2, prep_orig.n_peaks, pks_orig, &prep_orig) != AIM_OK) {
            fprintf(stderr, "FAIL (j): write_persistence_tree failed\n");
            return 1;
        }
        aim_multipole_approx_density *mad_load = aim_h5_load_approx_density(spec_h2, &mrep_read, &st);
        if (!mad_load || st != AIM_OK) {
            fprintf(stderr, "FAIL (j): load_approx_density failed (%d)\n", (int)st);
            return 1;
        }
        if (mrep_read.lmax != mrep_orig.lmax || mrep_read.n_candidates != mrep_orig.n_candidates ||
            mrep_read.error_rho != mrep_orig.error_rho) {
            fprintf(stderr, "FAIL (j): approx_density report mismatch\n");
            return 1;
        }
        double pts16[48];
        for (int i = 0; i < 16; ++i) {
            pts16[3 * i + 0] = 0.07 * (i + 1) * ((i & 1) ? -1.0 : 1.0);
            pts16[3 * i + 1] = -0.05 * (i + 2);
            pts16[3 * i + 2] = -0.8 + 0.11 * i;
        }
        double rho_o[16], grad_o[48], hess_o[144], rho_l[16], grad_l[48], hess_l[144];
        if (aim_multipole_approx_density_eval(mad_orig, 16, pts16, 2, rho_o, grad_o, hess_o) != AIM_OK ||
            aim_multipole_approx_density_eval(mad_load, 16, pts16, 2, rho_l, grad_l, hess_l) != AIM_OK ||
            memcmp(rho_o, rho_l, sizeof(rho_o)) != 0 ||
            memcmp(grad_o, grad_l, sizeof(grad_o)) != 0 ||
            memcmp(hess_o, hess_l, sizeof(hess_o)) != 0) {
            fprintf(stderr, "FAIL (j): approx_density 0-ULP memcmp round-trip failed\n");
            return 1;
        }
        int32_t npk_read = 0;
        if (aim_h5_read_persistence_tree(spec_h2, &npk_read, 16, pks_read, &prep_read) != AIM_OK ||
            npk_read != prep_orig.n_peaks ||
            memcmp(&prep_orig, &prep_read, sizeof(prep_orig)) != 0 ||
            memcmp(pks_orig, pks_read, (size_t)npk_read * sizeof(pks_orig[0])) != 0) {
            fprintf(stderr, "FAIL (j): persistence merge-tree exact round-trip failed\n");
            return 1;
        }
        aim_multipole_approx_density_destroy(mad_orig);
        aim_multipole_approx_density_destroy(mad_load);

#if !defined(_WIN32)
        /* Test (k): 8-thread concurrent HDF5 I/O stress test ("one thread access at a time") */
        {
            double rho_ref0 = 0.0;
            if (aim_eval_density_batch(ctx, wfn_h2, 1, &g_probes[0][0], 0, 0, &rho_ref0, NULL, NULL, NULL, NULL, NULL) != AIM_OK) {
                return 1;
            }
            for (int t = 0; t < 8; ++t) {
                char tid_name[32];
                (void)snprintf(tid_name, sizeof(tid_name), "thr_%d", t);
                if (aim_h5_add_wfx_molecule(proj_h5, tid_name, wfx_he_i) != AIM_OK) {
                    fprintf(stderr, "FAIL (k): could not pre-register %s\n", tid_name);
                    return 1;
                }
            }
            pthread_t thrs[8];
            aim_h5_mt_worker_arg args[8];
            for (int t = 0; t < 8; ++t) {
                args[t].tid = t;
                args[t].n_iters = 16;
                args[t].shared_proj = proj_h5;
                args[t].mol_id = "h2_rhf";
                args[t].ro_file = proj_h5;
                args[t].failed = 0;
                args[t].expected_rho0 = rho_ref0;
                if (pthread_create(&thrs[t], NULL, aim_h5_mt_worker, &args[t]) != 0) {
                    for (int k = 0; k < t; ++k) (void)pthread_join(thrs[k], NULL);
                    fprintf(stderr, "FAIL (k): pthread_create failed for thread %d\n", t);
                    return 1;
                }
            }
            int any_thr_failed = 0;
            for (int t = 0; t < 8; ++t) {
                (void)pthread_join(thrs[t], NULL);
                if (args[t].failed) {
                    fprintf(stderr, "FAIL (k): thread %d reported HDF5 I/O failure\n", t);
                    any_thr_failed = 1;
                }
            }
            if (any_thr_failed) return 1;
        }
#endif

        aim_wfn_destroy(wfn_h2);
        (void)remove(proj_h5); (void)remove(wfx_edf_i); (void)remove(wfx_he_i);
        (void)remove(wfx_4c_i); (void)remove(wfx_ext_i);
    }

    aim_ctx_destroy(ctx);
    printf("PASS: test_h5 (all 14-group schema, libver V110, multi-molecule, /approx_density cartoon, MT-mutex, & /aim project).\n");
    return 0;
#endif
}
