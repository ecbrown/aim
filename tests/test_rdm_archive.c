/*
 * test_rdm_archive.c — Checks canonical RDM contractions and basis extents.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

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

static int expect(int condition, const char *message)
{
    if (!condition) fprintf(stderr, "FAIL: %s\n", message);
    return condition;
}

static size_t offset4(size_t a, size_t b, size_t c, size_t d)
{
    return ((a * 2u + b) * 2u + c) * 2u + d;
}

static int check_active_pair(void)
{
    const double z[] = {2.0}, xyz[] = {0.0, 0.0, 0.0};
    const int32_t centers[] = {0, 0}, powers[] = {0, 0, 0, 1, 0, 0};
    const double exponents[] = {1.0, 1.0}, occupations[] = {1.0, 1.0};
    const double norm = pow(2.0 / 3.14159265358979323846, 0.75);
    const double coeff[] = {norm, 0.0, 0.0, 2.0 * norm};
    const double bad_coeff[] = {norm, 0.0, 0.0, norm};
    const double d[] = {1.0, 0.0, 0.0, 1.0};
    const double d_asymmetric[] = {1.0, 0.125, 0.0, 1.0};
    double pair[16] = {0.0}, wrong_state[16] = {0.0};
    pair[offset4(0, 0, 1, 1)] = pair[offset4(1, 1, 0, 0)] = 0.5;
    wrong_state[offset4(0, 0, 0, 0)] = 2.0;
    double ortho_err = 0.0;
    int32_t repaired = 0, st = AIM_OK, tier = AIM_XC_NONE;
    aim_wfn *w = aim_wfn_create_raw_prims(1, z, xyz, 2, centers, NULL, powers, exponents,
                                          2, occupations, coeff, NULL, 0, &ortho_err, &repaired, &st);
    if (!expect(w != NULL && st == AIM_OK, "construct two orthonormal active orbitals")) {
        aim_wfn_destroy(w);
        return 0;
    }
    int ok = expect(aim_wfn_set_active_2rdm(w, 0, NULL, 2, NULL, coeff, d, wrong_state) == AIM_ERR_UNSUPPORTED,
                    "refuse a pair tensor with the correct trace and the wrong one-particle contraction") &&
             expect(aim_wfn_xc_info(w, &tier, NULL, NULL) == AIM_OK && tier == AIM_XC_UNAVAILABLE,
                    "unmatched RDMs cannot enable exact pair density") &&
             expect(aim_wfn_set_active_2rdm(w, 0, NULL, 2, NULL, coeff, d_asymmetric, pair) == AIM_ERR_UNSUPPORTED,
                    "refuse a non-Hermitian active 1-RDM") &&
             expect(aim_wfn_set_active_2rdm(w, 0, NULL, 2, NULL, bad_coeff, d, pair) == AIM_ERR_UNSUPPORTED,
                    "refuse a matching contraction in a nonorthonormal reference") &&
             expect(aim_wfn_set_active_2rdm(w, 0, NULL, 2, NULL, coeff, d, pair) == AIM_OK,
                    "accept and normalize a matching half-trace active 2-RDM") &&
             expect(aim_wfn_xc_info(w, &tier, NULL, NULL) == AIM_OK && tier == AIM_XC_EXACT_2RDM,
                    "matched RDMs enable exact pair density");
    aim_wfn_destroy(w);
    return ok;
}

/* ---- the archive as a structure: counts, borrowed views, deep copies, clone, selection, maps, coverage, load ---- */

static int str_is(const char *s, const char *want)
{
    return s != NULL && strcmp(s, want) == 0;
}

#define CHECKA(cond, msg)                                                                                  \
    do {                                                                                                   \
        if (!(cond)) {                                                                                     \
            fprintf(stderr, "FAIL: %s (line %d)\n", (msg), __LINE__);                                      \
            return 0;                                                                                      \
        }                                                                                                  \
    } while (0)

/* A one-atom helium WFX with a one-state RDM catalog: state 42 with a primary-orbital link (the file of c_mcp_run). */
static int write_archive_wfx(const char *path, int include_symmetry)
{
    const double coefficient = pow(1.0 / 3.14159265358979323846, 0.75);
    char text[10000];
    int n = snprintf(text, sizeof(text),
        "<Title>\n Synthetic He with an RDM state catalog\n</Title>\n<Keywords>\n GTO\n</Keywords>\n"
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
        "<AIM Extended WFX Version>\n AIM-WFX-3.0 archive test\n</AIM Extended WFX Version>\n"
        "<Extended MO Count>\n 1\n</Extended MO Count>\n"
        "<Extended MO Primitive Coefficients>\n<MO Number>\n 1\n</MO Number>\n %.17e\n"
        "</Extended MO Primitive Coefficients>\n"
        "<AIM RDM State Catalog>\n<AIM State Identity Record>\n<AIM State ID>\n 42\n</AIM State ID>\n"
        "<AIM Has Native Root>\n 1\n</AIM Has Native Root>\n<AIM Native Root>\n 0\n</AIM Native Root>\n"
        "<AIM Native Root Index Base>\n 0\n</AIM Native Root Index Base>\n"
        "<AIM Native Root Resolved>\n 1\n</AIM Native Root Resolved>\n%s"
        "<AIM State Spin Sector>\n closed_shell\n</AIM State Spin Sector>\n"
        "<AIM Has State Multiplicity>\n 1\n</AIM Has State Multiplicity>\n<AIM State Multiplicity>\n 1\n</AIM State Multiplicity>\n"
        "<AIM Has State Spin Projection>\n 1\n</AIM Has State Spin Projection>\n<AIM State Spin Projection>\n 0.0\n</AIM State Spin Projection>\n"
        "<AIM Has State Energy>\n 1\n</AIM Has State Energy>\n<AIM State Energy Hartree>\n -1.0\n</AIM State Energy Hartree>\n"
        "<AIM Has Ensemble ID>\n 0\n</AIM Has Ensemble ID>\n<AIM Has Ensemble Member>\n 0\n</AIM Has Ensemble Member>\n"
        "<AIM Has Ensemble Weight>\n 0\n</AIM Has Ensemble Weight>\n"
        "<AIM Producer>\n synthetic_test_fixture\n</AIM Producer>\n"
        "<AIM Method>\n RHF\n</AIM Method>\n<AIM State Label>\n He test state\n</AIM State Label>\n"
        "<AIM State Solved>\n 1\n</AIM State Solved>\n<AIM State Converged>\n 1\n</AIM State Converged>\n"
        "<AIM State Selected>\n 1\n</AIM State Selected>\n<AIM RDM Block Link>\n"
        "<AIM RDM Record ID>\n -1\n</AIM RDM Record ID>\n<AIM RDM Rank>\n 1\n</AIM RDM Rank>\n"
        "<AIM WFX State Ordinal>\n 1\n</AIM WFX State Ordinal>\n<AIM Density Kind>\n PRIMARY_ORBITALS\n</AIM Density Kind>\n"
        "<AIM RDM Storage>\n PRIMARY_ORBITALS\n</AIM RDM Storage>\n</AIM RDM Block Link>\n"
        "</AIM State Identity Record>\n</AIM RDM State Catalog>\n<End of WFX File>\n",
        coefficient, coefficient, include_symmetry ? "<AIM State Symmetry>\n A1\n</AIM State Symmetry>\n" : "");
    if (n < 0 || (size_t)n >= sizeof(text)) return 0;
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    const size_t length = (size_t)n;
    const int write_error = fwrite(text, 1u, length, fp) != length;
    const int close_error = fclose(fp) != 0;
    return !write_error && !close_error;
}

enum {
    EXACT_PAIR_MATCH = 0,
    EXACT_PAIR_WRONG_STATE = 1,
    EXACT_PAIR_WRONG_BASIS = 2,
    EXACT_PAIR_WRONG_1RDM = 3,
    EXACT_PAIR_RELAXED = 4,
    EXACT_PAIR_HOST_UNAVAILABLE = 5,
    EXACT_PAIR_NONORTHOGONAL = 6,
    EXACT_PAIR_ACTIVE_SCOPE = 7,
    EXACT_PAIR_COMPLEX = 8,
    PRIMARY_HF_PAIR_MATCH = 9,
    PRIMARY_HF_PAIR_WRONG_STATE = 10,
    PRIMARY_HF_PAIR_WRONG_ORDINAL = 11,
    PRIMARY_HF_PAIR_HOST_UNAVAILABLE = 12,
    PRIMARY_HF_PAIR_SPIN_RESOLVED = 13
};

static int write_exact_pair_record(FILE *fp, int64_t record_id, int64_t state_id, uint64_t rank,
                                   const char *basis_id, const double *values, const char *density_kind,
                                   const char *basis_scope, const char *metric, int complex_values,
                                   size_t basis_count, double trace, const char *spin_component)
{
    const size_t n_axes = (size_t)(2u * rank);
    size_t count = 1u;
    for (size_t axis = 0u; axis < n_axes; ++axis) {
        if (basis_count == 0u || count > SIZE_MAX / basis_count) return 0;
        count *= basis_count;
    }
    const int hf_determinant = density_kind && strcmp(density_kind, "HF_DETERMINANT") == 0;
    if (fprintf(fp, "<AIM RDM Tensor Block>\n<AIM RDM Record ID>\n %lld\n</AIM RDM Record ID>\n"
                    "<AIM Bra State ID>\n %lld\n</AIM Bra State ID>\n"
                    "<AIM Ket State ID>\n %lld\n</AIM Ket State ID>\n<AIM RDM Rank>\n %llu\n</AIM RDM Rank>\n",
                (long long)record_id, (long long)state_id, (long long)state_id,
                (unsigned long long)rank) < 0) return 0;
    for (size_t axis = 0u; axis < n_axes; ++axis) {
        if (fprintf(fp, "<AIM RDM Species Axis>\n electron\n</AIM RDM Species Axis>\n"
                        "<AIM RDM Basis Axis>\n %s\n</AIM RDM Basis Axis>\n", basis_id) < 0) return 0;
        if (spin_component && fprintf(fp, "<AIM RDM Spin Component Axis>\n %s\n</AIM RDM Spin Component Axis>\n",
                                      spin_component) < 0) return 0;
        if (fprintf(fp, "<AIM RDM Axis Dimension>\n %zu\n</AIM RDM Axis Dimension>\n", basis_count) < 0) return 0;
    }
    if (fprintf(fp, "<AIM RDM Density Kind>\n %s\n</AIM RDM Density Kind>\n"
                    "<AIM RDM Normalization>\n %s\n</AIM RDM Normalization>\n"
                    "<AIM RDM Basis Scope>\n %s\n</AIM RDM Basis Scope>\n"
                    "<AIM RDM Representation>\n %s\n</AIM RDM Representation>\n"
                    "<AIM RDM Index Convention>\n %s\n</AIM RDM Index Convention>\n",
                density_kind, hf_determinant ? "PARTICLE_COUNTING" : "particle_number", basis_scope,
                hf_determinant ? "dense_real_row_major" : "real_spin_summed_spatial",
                AIM_RDM_INDEX_CANONICAL_V1) < 0) return 0;
    if (rank == 2u && fprintf(fp, "<AIM RDM Source Index Convention>\n %s\n"
                                "</AIM RDM Source Index Convention>\n"
                                "<AIM RDM Source Axis Permutation>\n 0 2 1 3\n"
                                "</AIM RDM Source Axis Permutation>\n",
                                spin_component ? "spin_resolved_alpha_pqrs.v1" :
                                    (hf_determinant ? "openlowdin.rdm2.pqrs.v1" :
                                     "chemist_spin_summed_spatial_pqrs.v1")) < 0)
        return 0;
    if (fprintf(fp, "<AIM RDM Metric Convention>\n %s\n</AIM RDM Metric Convention>\n"
                    "<AIM RDM Has Trace>\n 1\n</AIM RDM Has Trace>\n"
                    "<AIM RDM Trace>\n %.17g 0\n</AIM RDM Trace>\n"
                    "<AIM RDM Has Expected Trace>\n 1\n</AIM RDM Has Expected Trace>\n"
                    "<AIM RDM Expected Trace>\n %.17g 0\n</AIM RDM Expected Trace>\n"
                    "<AIM RDM Trace Tolerance>\n 1e-10\n</AIM RDM Trace Tolerance>\n"
                    "<AIM RDM Trace Verified>\n 1\n</AIM RDM Trace Verified>\n",
                metric, trace, trace) < 0) return 0;
    if (fprintf(fp, "<AIM RDM Real Values>\n") < 0) return 0;
    for (size_t value = 0u; value < count; ++value)
        if (fprintf(fp, " %.17e%s", values[value], value % 4u == 3u || value + 1u == count ? "\n" : "") < 0)
            return 0;
    if (complex_values) {
        if (fprintf(fp, "</AIM RDM Real Values>\n<AIM RDM Imag Values>\n") < 0) return 0;
        for (size_t value = 0u; value < count; ++value)
            if (fprintf(fp, " %.17e%s", value == 4u ? 1e-5 : 0.0,
                        value % 4u == 3u || value + 1u == count ? "\n" : "") < 0) return 0;
    }
    return fprintf(fp, "%s</AIM RDM Tensor Block>\n",
                   complex_values ? "</AIM RDM Imag Values>\n" : "</AIM RDM Real Values>\n") >= 0;
}

/* A producer-agnostic two-orbital real scalar triplet archive. The canonical rank-2 block is the exact determinant
 * pair density; variants deliberately break only the selected-state, basis, 1-RDM, or density-kind correspondence. */
static int write_exact_pair_wfx(const char *path, int variant)
{
    const double norm_s = pow(2.0 / 3.14159265358979323846, 0.75);
    const double c = 0.8, s = 0.6;
    const double one[4] = {1.0, 0.0, 0.0, 1.0};
    const double one_wrong[4] = {2.0, 0.0, 0.0, 0.0};
    double pair[16] = {0.0};
    double active_pair[16] = {0.0};
    pair[offset4(0u, 1u, 0u, 1u)] = 1.0;
    pair[offset4(1u, 0u, 1u, 0u)] = 1.0;
    pair[offset4(0u, 1u, 1u, 0u)] = -1.0;
    pair[offset4(1u, 0u, 0u, 1u)] = -1.0;
    for (size_t p = 0u; p < 2u; ++p)
        for (size_t q = 0u; q < 2u; ++q)
            for (size_t r = 0u; r < 2u; ++r)
                for (size_t t = 0u; t < 2u; ++t)
                    active_pair[offset4(p, q, r, t)] = pair[offset4(p, r, q, t)];
    const int primary_hf_pair = variant >= PRIMARY_HF_PAIR_MATCH;
    const int64_t pair_state = variant == EXACT_PAIR_WRONG_STATE || variant == PRIMARY_HF_PAIR_WRONG_STATE ? 43 : 42;
    const char *pair_basis = variant == EXACT_PAIR_WRONG_BASIS ? "other" : "mo";
    const char *pair_kind = primary_hf_pair ? "HF_DETERMINANT" : "CI_UNRELAXED";
    const int32_t pair_ordinal = variant == PRIMARY_HF_PAIR_WRONG_ORDINAL ? 2 : 1;
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    int ok = fprintf(fp,
        "<Title>\n External exact pair fixture\n</Title>\n<Keywords>\n GTO\n</Keywords>\n"
        "<Number of Nuclei>\n 1\n</Number of Nuclei>\n<Number of Primitives>\n 2\n</Number of Primitives>\n"
        "<Number of Occupied Molecular Orbitals>\n 2\n</Number of Occupied Molecular Orbitals>\n"
        "<Net Charge>\n 0\n</Net Charge>\n<Number of Electrons>\n 2\n</Number of Electrons>\n"
        "<Nuclear Charges>\n 2\n</Nuclear Charges>\n"
        "<Nuclear Cartesian Coordinates>\n 0 0 0\n</Nuclear Cartesian Coordinates>\n"
        "<Primitive Centers>\n 1 1\n</Primitive Centers>\n<Primitive Types>\n 1 1\n</Primitive Types>\n"
        "<Primitive Exponents>\n 1 1\n</Primitive Exponents>\n"
        "<Primitive Exponents Lx Ly Lz>\n 0 0 0\n 1 0 0\n</Primitive Exponents Lx Ly Lz>\n"
        "<Molecular Orbital Occupation Numbers>\n 1 1\n</Molecular Orbital Occupation Numbers>\n"
        "<Molecular Orbital Primitive Coefficients>\n"
        "<MO Number>\n 1\n</MO Number>\n %.17e %.17e\n"
        "<MO Number>\n 2\n</MO Number>\n %.17e %.17e\n"
        "</Molecular Orbital Primitive Coefficients>\n"
        "<AIM Extended WFX Version>\n AIM-WFX-3.0 external RDM fixture\n</AIM Extended WFX Version>\n"
        "<Extended MO Count>\n 2\n</Extended MO Count>\n"
        "<Extended MO Primitive Coefficients>\n"
        "<MO Number>\n 1\n</MO Number>\n %.17e %.17e\n"
        "<MO Number>\n 2\n</MO Number>\n %.17e %.17e\n"
        "</Extended MO Primitive Coefficients>\n"
        "<AIM RDM WFX Orbital Basis ID>\n mo\n</AIM RDM WFX Orbital Basis ID>\n"
        "<AIM RDM State Catalog>\n",
        c * norm_s, 2.0 * s * norm_s, -s * norm_s, 2.0 * c * norm_s,
        c * norm_s, 2.0 * s * norm_s, -s * norm_s, 2.0 * c * norm_s) >= 0;
    if (ok) {
        for (int state_index = 0; state_index <
             ((variant == EXACT_PAIR_WRONG_STATE || variant == PRIMARY_HF_PAIR_WRONG_STATE) ? 2 : 1); ++state_index) {
            int64_t id = state_index == 0 ? 42 : 43;
            int selected = state_index == 0;
            ok = fprintf(fp,
                "<AIM State Identity Record>\n<AIM State ID>\n %lld\n</AIM State ID>\n"
                "<AIM State Solved>\n 1\n</AIM State Solved>\n<AIM State Converged>\n 1\n</AIM State Converged>\n"
                "<AIM State Selected>\n %d\n</AIM State Selected>\n<AIM Has Native Root>\n 0\n</AIM Has Native Root>\n"
                "<AIM State Spin Sector>\n triplet\n</AIM State Spin Sector>\n"
                "<AIM Has State Multiplicity>\n 1\n</AIM Has State Multiplicity>\n<AIM State Multiplicity>\n 3\n</AIM State Multiplicity>\n"
                "<AIM Has State Spin Projection>\n 1\n</AIM Has State Spin Projection>\n<AIM State Spin Projection>\n 1\n</AIM State Spin Projection>\n"
                "<AIM Has State Energy>\n 0\n</AIM Has State Energy>\n"
                "<AIM Has Ensemble ID>\n 0\n</AIM Has Ensemble ID>\n"
                "<AIM Has Ensemble Member>\n 0\n</AIM Has Ensemble Member>\n"
                "<AIM Has Ensemble Weight>\n 0\n</AIM Has Ensemble Weight>\n"
                "<AIM Producer>\n external_qc_fixture\n</AIM Producer>\n"
                "<AIM Method>\n %s\n</AIM Method>\n",
                (long long)id, selected, primary_hf_pair ? "external_hf_fixture" : "external_ci_fixture") >= 0;
            if (!ok) break;
            if (selected) {
                ok = fprintf(fp,
                    "<AIM RDM Block Link>\n<AIM RDM Record ID>\n -1\n</AIM RDM Record ID>\n"
                    "<AIM RDM Rank>\n 1\n</AIM RDM Rank>\n<AIM Density Kind>\n PRIMARY_ORBITALS\n</AIM Density Kind>\n"
                    "<AIM WFX State Ordinal>\n 1\n</AIM WFX State Ordinal>\n"
                    "<AIM RDM Storage>\n PRIMARY_ORBITALS\n</AIM RDM Storage>\n</AIM RDM Block Link>\n") >= 0;
            }
            if (ok && primary_hf_pair && id == 42) {
                ok = fprintf(fp,
                    "<AIM RDM Block Link>\n<AIM RDM Record ID>\n 10\n</AIM RDM Record ID>\n"
                    "<AIM RDM Rank>\n 1\n</AIM RDM Rank>\n<AIM Density Kind>\n HF_DETERMINANT\n</AIM Density Kind>\n"
                    "<AIM WFX State Ordinal>\n 1\n</AIM WFX State Ordinal>\n"
                    "<AIM RDM Storage>\n RDM_BLOCK\n</AIM RDM Storage>\n</AIM RDM Block Link>\n") >= 0;
            }
            if (ok && primary_hf_pair && id == pair_state) {
                ok = fprintf(fp,
                    "<AIM RDM Block Link>\n<AIM RDM Record ID>\n 11\n</AIM RDM Record ID>\n"
                    "<AIM RDM Rank>\n 2\n</AIM RDM Rank>\n<AIM Density Kind>\n HF_DETERMINANT\n</AIM Density Kind>\n"
                    "<AIM WFX State Ordinal>\n %d\n</AIM WFX State Ordinal>\n"
                    "<AIM RDM Storage>\n RDM_BLOCK\n</AIM RDM Storage>\n</AIM RDM Block Link>\n",
                    (int)pair_ordinal) >= 0;
            }
            if (ok) ok = fprintf(fp, "</AIM State Identity Record>\n") >= 0;
        }
    }
    if (ok) {
        ok = fprintf(fp,
            "</AIM RDM State Catalog>\n<AIM RDM Basis Maps>\n"
            "<AIM RDM Basis Root>\n<AIM RDM Basis ID>\n primitive\n</AIM RDM Basis ID>\n"
            "<AIM RDM Basis Function Count>\n 2\n</AIM RDM Basis Function Count>\n</AIM RDM Basis Root>\n"
            "<AIM RDM Basis Map>\n<AIM RDM Basis ID>\n mo\n</AIM RDM Basis ID>\n"
            "<AIM RDM Parent Basis ID>\n primitive\n</AIM RDM Parent Basis ID>\n<AIM State ID>\n -1\n</AIM State ID>\n"
            "<AIM RDM Parent Function Count>\n 2\n</AIM RDM Parent Function Count>\n"
            "<AIM RDM Function Count>\n 2\n</AIM RDM Function Count>\n"
            "<AIM RDM Coefficients Real>\n %.17e %.17e %.17e %.17e\n"
            "</AIM RDM Coefficients Real>\n</AIM RDM Basis Map>\n",
            c * norm_s, -s * norm_s, 2.0 * s * norm_s, 2.0 * c * norm_s) >= 0;
        if (variant == EXACT_PAIR_WRONG_BASIS && ok)
            ok = fprintf(fp,
                "<AIM RDM Basis Map>\n<AIM RDM Basis ID>\n other\n</AIM RDM Basis ID>\n"
                "<AIM RDM Parent Basis ID>\n primitive\n</AIM RDM Parent Basis ID>\n<AIM State ID>\n -1\n</AIM State ID>\n"
                "<AIM RDM Parent Function Count>\n 2\n</AIM RDM Parent Function Count>\n"
                "<AIM RDM Function Count>\n 2\n</AIM RDM Function Count>\n"
                "<AIM RDM Coefficients Real>\n %.17e %.17e %.17e %.17e\n"
                "</AIM RDM Coefficients Real>\n</AIM RDM Basis Map>\n",
                c * norm_s, -s * norm_s, 2.0 * s * norm_s, 2.0 * c * norm_s) >= 0;
        if (ok) ok = fprintf(fp, "</AIM RDM Basis Maps>\n<AIM RDM Tensor Blocks>\n") >= 0;
    }
    if (ok) ok = write_exact_pair_record(fp, 10, 42, 1u, "mo",
                                          variant == EXACT_PAIR_WRONG_1RDM ? one_wrong : one,
                                          pair_kind, primary_hf_pair ? "full_determinant" : "full",
                                          AIM_RDM_METRIC_ORTHONORMAL_DELTA, 0, 2u, 2.0, NULL);
    if (ok) ok = write_exact_pair_record(fp, 11, pair_state, 2u, pair_basis, pair, pair_kind,
                                          primary_hf_pair ? "full_determinant" :
                                              (variant == EXACT_PAIR_ACTIVE_SCOPE ? "active" : "full"),
                                          variant == EXACT_PAIR_NONORTHOGONAL ? "externally_verified_nonorthogonal" :
                                              AIM_RDM_METRIC_ORTHONORMAL_DELTA,
                                          variant == EXACT_PAIR_COMPLEX, 2u, 2.0,
                                          variant == PRIMARY_HF_PAIR_SPIN_RESOLVED ? "alpha" : NULL);
    if (ok) {
        ok = fprintf(fp,
            "</AIM RDM Tensor Blocks>\n<AIM RDM Coverage>\n"
            "<AIM RDM Coverage Record>\n<AIM State ID>\n 42\n</AIM State ID>\n<AIM RDM Rank>\n 1\n</AIM RDM Rank>\n"
            "<AIM RDM Species Leg>\n electron\n</AIM RDM Species Leg>\n<AIM Density Kind>\n %s\n</AIM Density Kind>\n"
            "<AIM RDM Coverage Status>\n AVAILABLE\n</AIM RDM Coverage Status>\n</AIM RDM Coverage Record>\n"
            "<AIM RDM Coverage Record>\n<AIM State ID>\n %lld\n</AIM State ID>\n<AIM RDM Rank>\n 2\n</AIM RDM Rank>\n"
            "<AIM RDM Species Leg>\n electron\n</AIM RDM Species Leg>\n<AIM RDM Species Leg>\n electron\n</AIM RDM Species Leg>\n"
            "<AIM Density Kind>\n %s\n</AIM Density Kind>\n<AIM RDM Coverage Status>\n AVAILABLE\n</AIM RDM Coverage Status>\n"
            "</AIM RDM Coverage Record>\n</AIM RDM Coverage>\n",
            pair_kind, (long long)pair_state, pair_kind) >= 0;
    }
    if (ok && variant == EXACT_PAIR_RELAXED)
        ok = fprintf(fp, "<State Specific 1-RDMs>\n<RDM Block>\n 1 ZVEC_RELAXED\n 1 0 0 1\n</RDM Block>\n"
                         "</State Specific 1-RDMs>\n") >= 0;
    if (ok && variant == EXACT_PAIR_HOST_UNAVAILABLE)
        ok = fprintf(fp, "<AIM Pair Density Unavailable>\n 1\n</AIM Pair Density Unavailable>\n") >= 0;
    if (ok && primary_hf_pair) {
        ok = fprintf(fp, "<Active 2-RDMs>\n 2\n 1 2\n<2RDM Block>\n 1\n") >= 0;
        for (size_t value = 0u; ok && value < 16u; ++value)
            ok = fprintf(fp, " %.17e%s", active_pair[value], value % 4u == 3u ? "\n" : "") >= 0;
        if (ok) ok = fprintf(fp, "</2RDM Block>\n</Active 2-RDMs>\n") >= 0;
    }
    if (ok && variant == PRIMARY_HF_PAIR_HOST_UNAVAILABLE)
        ok = fprintf(fp, "<AIM Pair Density Unavailable>\n 1\n</AIM Pair Density Unavailable>\n") >= 0;
    if (ok) ok = fprintf(fp, "<End of WFX File>\n") >= 0;
    const int close_error = fclose(fp) != 0;
    return ok && !close_error;
}

static int write_primary_hf_subset_wfx(const char *path, int corrupt_active_pair)
{
    const double norm_s = pow(2.0 / 3.14159265358979323846, 0.75);
    const double norm_p = 2.0 * norm_s;
    const double occupations[4] = {2.0, 1.0, 0.0, 1.0};
    const double alpha[4] = {1.0, 1.0, 0.0, 1.0}, beta[4] = {1.0, 0.0, 0.0, 0.0};
    const size_t active_global[2] = {3u, 1u};
    double one[16] = {2.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0,
                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0};
    double pair_chemist[256] = {0.0}, pair_canonical[256] = {0.0}, active_pair[16] = {0.0};
    for (size_t p = 0u; p < 4u; ++p) {
        for (size_t q = 0u; q < 4u; ++q) {
            for (size_t r = 0u; r < 4u; ++r) {
                for (size_t s = 0u; s < 4u; ++s) {
                    const size_t i = ((p * 4u + q) * 4u + r) * 4u + s;
                    const double direct = p == q && r == s ? occupations[p] * occupations[r] : 0.0;
                    const double exchange = p == s && r == q
                        ? alpha[p] * alpha[r] + beta[p] * beta[r] : 0.0;
                    pair_chemist[i] = direct - exchange;
                    pair_canonical[((p * 4u + r) * 4u + q) * 4u + s] = pair_chemist[i];
                }
            }
        }
    }
    for (size_t p = 0u; p < 2u; ++p)
        for (size_t q = 0u; q < 2u; ++q)
            for (size_t r = 0u; r < 2u; ++r)
                for (size_t s = 0u; s < 2u; ++s)
                    active_pair[offset4(p, q, r, s)] = pair_chemist[
                        (((active_global[p] * 4u + active_global[q]) * 4u + active_global[r]) * 4u) + active_global[s]];
    if (corrupt_active_pair) active_pair[offset4(0u, 0u, 1u, 1u)] += 0.25;

    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    int ok = fprintf(fp,
        "<Title>\n Primary HF determinant subset fixture\n</Title>\n<Keywords>\n GTO\n</Keywords>\n"
        "<Number of Nuclei>\n 1\n</Number of Nuclei>\n<Number of Primitives>\n 4\n</Number of Primitives>\n"
        "<Number of Occupied Molecular Orbitals>\n 4\n</Number of Occupied Molecular Orbitals>\n"
        "<Net Charge>\n 0\n</Net Charge>\n<Number of Electrons>\n 4\n</Number of Electrons>\n"
        "<Nuclear Charges>\n 4\n</Nuclear Charges>\n<Nuclear Cartesian Coordinates>\n 0 0 0\n</Nuclear Cartesian Coordinates>\n"
        "<Primitive Centers>\n 1 1 1 1\n</Primitive Centers>\n<Primitive Types>\n 1 1 1 1\n</Primitive Types>\n"
        "<Primitive Exponents>\n 1 1 1 1\n</Primitive Exponents>\n"
        "<Primitive Exponents Lx Ly Lz>\n 0 0 0\n 1 0 0\n 0 1 0\n 0 0 1\n</Primitive Exponents Lx Ly Lz>\n"
        "<Molecular Orbital Occupation Numbers>\n 2 1 0 1\n</Molecular Orbital Occupation Numbers>\n"
        "<Molecular Orbital Primitive Coefficients>\n"
        "<MO Number>\n 1\n</MO Number>\n %.17e 0 0 0\n"
        "<MO Number>\n 2\n</MO Number>\n 0 %.17e 0 0\n"
        "<MO Number>\n 3\n</MO Number>\n 0 0 %.17e 0\n"
        "<MO Number>\n 4\n</MO Number>\n 0 0 0 %.17e\n"
        "</Molecular Orbital Primitive Coefficients>\n"
        "<AIM Extended WFX Version>\n AIM-WFX-3.0 external RDM fixture\n</AIM Extended WFX Version>\n"
        "<Extended MO Count>\n 4\n</Extended MO Count>\n<Extended MO Primitive Coefficients>\n"
        "<MO Number>\n 1\n</MO Number>\n %.17e 0 0 0\n"
        "<MO Number>\n 2\n</MO Number>\n 0 %.17e 0 0\n"
        "<MO Number>\n 3\n</MO Number>\n 0 0 %.17e 0\n"
        "<MO Number>\n 4\n</MO Number>\n 0 0 0 %.17e\n"
        "</Extended MO Primitive Coefficients>\n"
        "<AIM RDM WFX Orbital Basis ID>\n mo\n</AIM RDM WFX Orbital Basis ID>\n"
        "<AIM RDM State Catalog>\n<AIM State Identity Record>\n<AIM State ID>\n 42\n</AIM State ID>\n"
        "<AIM State Solved>\n 1\n</AIM State Solved>\n<AIM State Converged>\n 1\n</AIM State Converged>\n"
        "<AIM State Selected>\n 1\n</AIM State Selected>\n<AIM Has Native Root>\n 0\n</AIM Has Native Root>\n"
        "<AIM State Spin Sector>\n triplet\n</AIM State Spin Sector>\n"
        "<AIM Has State Multiplicity>\n 1\n</AIM Has State Multiplicity>\n<AIM State Multiplicity>\n 3\n</AIM State Multiplicity>\n"
        "<AIM Has State Spin Projection>\n 1\n</AIM Has State Spin Projection>\n<AIM State Spin Projection>\n 1\n</AIM State Spin Projection>\n"
        "<AIM Has State Energy>\n 0\n</AIM Has State Energy>\n<AIM Has Ensemble ID>\n 0\n</AIM Has Ensemble ID>\n"
        "<AIM Has Ensemble Member>\n 0\n</AIM Has Ensemble Member>\n<AIM Has Ensemble Weight>\n 0\n</AIM Has Ensemble Weight>\n"
        "<AIM Producer>\n external_qc_fixture\n</AIM Producer>\n<AIM Method>\n external_hf_fixture\n</AIM Method>\n"
        "<AIM RDM Block Link>\n<AIM RDM Record ID>\n -1\n</AIM RDM Record ID>\n<AIM RDM Rank>\n 1\n</AIM RDM Rank>\n"
        "<AIM Density Kind>\n PRIMARY_ORBITALS\n</AIM Density Kind>\n<AIM WFX State Ordinal>\n 1\n</AIM WFX State Ordinal>\n"
        "<AIM RDM Storage>\n PRIMARY_ORBITALS\n</AIM RDM Storage>\n</AIM RDM Block Link>\n"
        "<AIM RDM Block Link>\n<AIM RDM Record ID>\n 10\n</AIM RDM Record ID>\n<AIM RDM Rank>\n 1\n</AIM RDM Rank>\n"
        "<AIM Density Kind>\n HF_DETERMINANT\n</AIM Density Kind>\n<AIM WFX State Ordinal>\n 1\n</AIM WFX State Ordinal>\n"
        "<AIM RDM Storage>\n RDM_BLOCK\n</AIM RDM Storage>\n</AIM RDM Block Link>\n"
        "<AIM RDM Block Link>\n<AIM RDM Record ID>\n 11\n</AIM RDM Record ID>\n<AIM RDM Rank>\n 2\n</AIM RDM Rank>\n"
        "<AIM Density Kind>\n HF_DETERMINANT\n</AIM Density Kind>\n<AIM WFX State Ordinal>\n 1\n</AIM WFX State Ordinal>\n"
        "<AIM RDM Storage>\n RDM_BLOCK\n</AIM RDM Storage>\n</AIM RDM Block Link>\n</AIM State Identity Record>\n</AIM RDM State Catalog>\n"
        "<AIM RDM Basis Maps>\n<AIM RDM Basis Root>\n<AIM RDM Basis ID>\n primitive\n</AIM RDM Basis ID>\n"
        "<AIM RDM Basis Function Count>\n 4\n</AIM RDM Basis Function Count>\n</AIM RDM Basis Root>\n"
        "<AIM RDM Basis Map>\n<AIM RDM Basis ID>\n mo\n</AIM RDM Basis ID>\n<AIM RDM Parent Basis ID>\n primitive\n</AIM RDM Parent Basis ID>\n"
        "<AIM State ID>\n -1\n</AIM State ID>\n<AIM RDM Parent Function Count>\n 4\n</AIM RDM Parent Function Count>\n"
        "<AIM RDM Function Count>\n 4\n</AIM RDM Function Count>\n<AIM RDM Coefficients Real>\n %.17e 0 0 0 0 %.17e 0 0 0 0 %.17e 0 0 0 0 %.17e\n"
        "</AIM RDM Coefficients Real>\n</AIM RDM Basis Map>\n</AIM RDM Basis Maps>\n<AIM RDM Tensor Blocks>\n",
        norm_s, norm_p, norm_p, norm_p, norm_s, norm_p, norm_p, norm_p,
        norm_s, norm_p, norm_p, norm_p) >= 0;
    if (ok) ok = write_exact_pair_record(fp, 10, 42, 1u, "mo", one, "HF_DETERMINANT", "full_determinant",
                                          AIM_RDM_METRIC_ORTHONORMAL_DELTA, 0, 4u, 4.0, NULL);
    if (ok) ok = write_exact_pair_record(fp, 11, 42, 2u, "mo", pair_canonical, "HF_DETERMINANT", "full_determinant",
                                          AIM_RDM_METRIC_ORTHONORMAL_DELTA, 0, 4u, 12.0, NULL);
    if (ok) ok = fprintf(fp,
        "</AIM RDM Tensor Blocks>\n<AIM RDM Coverage>\n"
        "<AIM RDM Coverage Record>\n<AIM State ID>\n 42\n</AIM State ID>\n<AIM RDM Rank>\n 1\n</AIM RDM Rank>\n"
        "<AIM RDM Species Leg>\n electron\n</AIM RDM Species Leg>\n<AIM Density Kind>\n HF_DETERMINANT\n</AIM Density Kind>\n"
        "<AIM RDM Coverage Status>\n AVAILABLE\n</AIM RDM Coverage Status>\n</AIM RDM Coverage Record>\n"
        "<AIM RDM Coverage Record>\n<AIM State ID>\n 42\n</AIM State ID>\n<AIM RDM Rank>\n 2\n</AIM RDM Rank>\n"
        "<AIM RDM Species Leg>\n electron\n</AIM RDM Species Leg>\n<AIM RDM Species Leg>\n electron\n</AIM RDM Species Leg>\n"
        "<AIM Density Kind>\n HF_DETERMINANT\n</AIM Density Kind>\n<AIM RDM Coverage Status>\n AVAILABLE\n</AIM RDM Coverage Status>\n"
        "</AIM RDM Coverage Record>\n</AIM RDM Coverage>\n"
        "<Active 2-RDMs>\n 2\n 4 2\n<2RDM Block>\n 1\n") >= 0;
    for (size_t value = 0u; ok && value < 16u; ++value)
        ok = fprintf(fp, " %.17e%s", active_pair[value], value % 4u == 3u ? "\n" : "") >= 0;
    if (ok) ok = fprintf(fp, "</2RDM Block>\n</Active 2-RDMs>\n<End of WFX File>\n") >= 0;
    const int close_error = fclose(fp) != 0;
    return ok && !close_error;
}

static int check_exact_pair_rehydration(void)
{
    int ok = 1;
    for (int variant = EXACT_PAIR_MATCH; variant <= EXACT_PAIR_COMPLEX; ++variant) {
        char source[512], roundtrip[512];
        int n_source = snprintf(source, sizeof(source), "%s/rdm_exact_pair_%d_%d.wfx", AIM_BINARY_DIR,
                                AIM_TEST_PID(), variant);
        int n_roundtrip = snprintf(roundtrip, sizeof(roundtrip), "%s/rdm_exact_pair_roundtrip_%d.wfx",
                                   AIM_BINARY_DIR, AIM_TEST_PID());
        if (n_source < 0 || (size_t)n_source >= sizeof(source) || n_roundtrip < 0 ||
            (size_t)n_roundtrip >= sizeof(roundtrip) || !write_exact_pair_wfx(source, variant)) {
            fprintf(stderr, "FAIL: write producer-agnostic exact pair fixture %d\n", variant);
            return 0;
        }
        int32_t status = AIM_OK;
        aim_wfn *wfn = variant == EXACT_PAIR_RELAXED
            ? aim_wfn_load_wfx_state(source, 1, AIM_WFX_ZVEC_RELAXED, &status)
            : aim_wfn_load_wfx(source, &status);
        const char *labels[] = {"external selected-state pair", "wrong-state pair", "wrong-basis pair",
                                "unmatched 1-RDM", "relaxed density pair", "host-declared unavailable pair",
                                "nonorthogonal pair", "active-space-only pair", "complex pair"};
        if (!expect(wfn != NULL && status == AIM_OK, labels[variant])) {
            aim_wfn_destroy(wfn);
            remove(source);
            return 0;
        }
        int unavailable = aim_wfn_pair_density_unavailable(wfn, NULL, 0u) != 0;
        if (variant == EXACT_PAIR_MATCH) {
            int32_t tier = AIM_XC_NONE;
            int exact = aim_wfn_xc_info(wfn, &tier, NULL, NULL) == AIM_OK && tier == AIM_XC_EXACT_2RDM;
            ok = expect(exact && !unavailable, "accept a non-native producer's matching exact full pair") && ok;
            if (ok) {
                int32_t write_status = aim_wfn_write_wfx3(wfn, roundtrip);
                int32_t load_status = AIM_OK;
                aim_wfn *copy = write_status == AIM_OK ? aim_wfn_load_wfx(roundtrip, &load_status) : NULL;
                int32_t copy_tier = AIM_XC_NONE;
                int copy_exact = copy && load_status == AIM_OK &&
                    aim_wfn_xc_info(copy, &copy_tier, NULL, NULL) == AIM_OK && copy_tier == AIM_XC_EXACT_2RDM &&
                    aim_wfn_pair_density_unavailable(copy, NULL, 0u) == 0;
                ok = expect(copy_exact, "preserve a rehydrated external exact pair through WFX rewrite") && ok;
                aim_wfn_destroy(copy);
            }
        } else {
            ok = expect(unavailable, labels[variant]) && ok;
            if (variant == EXACT_PAIR_HOST_UNAVAILABLE && ok) {
                int32_t write_status = aim_wfn_write_wfx3(wfn, roundtrip);
                int32_t load_status = AIM_OK;
                aim_wfn *copy = write_status == AIM_OK ? aim_wfn_load_wfx(roundtrip, &load_status) : NULL;
                ok = expect(copy && load_status == AIM_OK &&
                            aim_wfn_pair_density_unavailable(copy, NULL, 0u) != 0,
                            "preserve host-declared pair unavailability through WFX rewrite") && ok;
                aim_wfn_destroy(copy);
                remove(roundtrip);
            }
        }
        aim_wfn_destroy(wfn);
        remove(source);
        if (variant == EXACT_PAIR_MATCH) remove(roundtrip);
        if (!ok) return 0;
    }
    if (!ok) return 0;
    const char *primary_labels[] = {
        "default primary orbitals with a matching HF determinant pair",
        "default primary orbitals with a determinant pair for another state",
        "default primary orbitals with a determinant pair on another WFX ordinal",
        "default primary orbitals with a host-declared unavailable determinant pair",
        "default primary orbitals with a spin-resolved determinant pair"
    };
    for (int variant = PRIMARY_HF_PAIR_MATCH; variant <= PRIMARY_HF_PAIR_SPIN_RESOLVED; ++variant) {
        char source[512], h5[512];
        int n_source = snprintf(source, sizeof(source), "%s/rdm_primary_hf_pair_%d_%d.wfx", AIM_BINARY_DIR,
                                AIM_TEST_PID(), variant);
        int n_h5 = snprintf(h5, sizeof(h5), "%s/rdm_primary_hf_pair_%d_%d.aimh5", AIM_BINARY_DIR,
                            AIM_TEST_PID(), variant);
        if (n_source < 0 || (size_t)n_source >= sizeof(source) || n_h5 < 0 ||
            (size_t)n_h5 >= sizeof(h5) || !write_exact_pair_wfx(source, variant)) {
            fprintf(stderr, "FAIL: write primary HF determinant pair fixture %d\n", variant);
            return 0;
        }
        const int pair_expected = variant == PRIMARY_HF_PAIR_MATCH;
        int32_t load_status = AIM_OK;
        aim_wfn *wfn = aim_wfn_load_file(source, NULL, NULL, NULL, &load_status);
        int32_t tier = AIM_XC_NONE;
        int loaded_exact = wfn && load_status == AIM_OK &&
            aim_wfn_xc_info(wfn, &tier, NULL, NULL) == AIM_OK && tier == AIM_XC_EXACT_2RDM &&
            aim_wfn_pair_density_unavailable(wfn, NULL, 0u) == 0;
        int loaded_unavailable = wfn && load_status == AIM_OK &&
            aim_wfn_xc_info(wfn, &tier, NULL, NULL) == AIM_OK && tier == AIM_XC_UNAVAILABLE &&
            aim_wfn_pair_density_unavailable(wfn, NULL, 0u) != 0;
        ok = expect(pair_expected ? loaded_exact : loaded_unavailable, primary_labels[variant - PRIMARY_HF_PAIR_MATCH]) && ok;
        aim_wfn_destroy(wfn);
        if (!ok) {
            remove(source);
            return 0;
        }
        if (aim_has_hdf5()) {
            int32_t h5_status = aim_wfx_to_h5(source, h5);
            if (!expect(h5_status == AIM_OK, "convert primary HF determinant fixture to AIM-H5")) {
                remove(source);
                remove(h5);
                return 0;
            }
            load_status = AIM_OK;
            wfn = aim_wfn_load_file(h5, NULL, NULL, NULL, &load_status);
            tier = AIM_XC_NONE;
            loaded_exact = wfn && load_status == AIM_OK &&
                aim_wfn_xc_info(wfn, &tier, NULL, NULL) == AIM_OK && tier == AIM_XC_EXACT_2RDM &&
                aim_wfn_pair_density_unavailable(wfn, NULL, 0u) == 0;
            loaded_unavailable = wfn && load_status == AIM_OK &&
                aim_wfn_xc_info(wfn, &tier, NULL, NULL) == AIM_OK && tier == AIM_XC_UNAVAILABLE &&
                aim_wfn_pair_density_unavailable(wfn, NULL, 0u) != 0;
            ok = expect(pair_expected ? loaded_exact : loaded_unavailable,
                        "AIM-H5 default load preserves the primary HF determinant pair binding") && ok;
            aim_wfn_destroy(wfn);
        }
        remove(source);
        remove(h5);
        if (!ok) return 0;
    }
    for (int corrupt = 0; corrupt <= 1; ++corrupt) {
        char source[512], h5[512];
        int n_source = snprintf(source, sizeof(source), "%s/rdm_primary_hf_subset_%d_%d.wfx", AIM_BINARY_DIR,
                                AIM_TEST_PID(), corrupt);
        int n_h5 = snprintf(h5, sizeof(h5), "%s/rdm_primary_hf_subset_%d_%d.aimh5", AIM_BINARY_DIR,
                            AIM_TEST_PID(), corrupt);
        if (n_source < 0 || (size_t)n_source >= sizeof(source) || n_h5 < 0 ||
            (size_t)n_h5 >= sizeof(h5) || !write_primary_hf_subset_wfx(source, corrupt)) {
            fprintf(stderr, "FAIL: write reordered noncontiguous primary HF active subset fixture\n");
            return 0;
        }
        const int pair_expected = !corrupt;
        int32_t load_status = AIM_OK, tier = AIM_XC_NONE;
        aim_wfn *wfn = aim_wfn_load_file(source, NULL, NULL, NULL, &load_status);
        int loaded_exact = wfn && load_status == AIM_OK &&
            aim_wfn_xc_info(wfn, &tier, NULL, NULL) == AIM_OK && tier == AIM_XC_EXACT_2RDM &&
            aim_wfn_pair_density_unavailable(wfn, NULL, 0u) == 0;
        int loaded_unavailable = wfn && load_status == AIM_OK &&
            aim_wfn_xc_info(wfn, &tier, NULL, NULL) == AIM_OK && tier == AIM_XC_UNAVAILABLE &&
            aim_wfn_pair_density_unavailable(wfn, NULL, 0u) != 0;
        ok = expect(pair_expected ? loaded_exact : loaded_unavailable,
                    pair_expected ? "accept a reordered noncontiguous active subset against the full determinant tensor"
                                  : "refuse a conflicting active tensor against the full determinant tensor") && ok;
        aim_wfn_destroy(wfn);
        if (!ok) {
            remove(source);
            return 0;
        }
        if (aim_has_hdf5()) {
            int32_t h5_status = aim_wfx_to_h5(source, h5);
            if (!expect(h5_status == AIM_OK, "convert primary HF subset fixture to AIM-H5")) {
                remove(source);
                remove(h5);
                return 0;
            }
            load_status = AIM_OK;
            tier = AIM_XC_NONE;
            wfn = aim_wfn_load_file(h5, NULL, NULL, NULL, &load_status);
            loaded_exact = wfn && load_status == AIM_OK &&
                aim_wfn_xc_info(wfn, &tier, NULL, NULL) == AIM_OK && tier == AIM_XC_EXACT_2RDM &&
                aim_wfn_pair_density_unavailable(wfn, NULL, 0u) == 0;
            loaded_unavailable = wfn && load_status == AIM_OK &&
                aim_wfn_xc_info(wfn, &tier, NULL, NULL) == AIM_OK && tier == AIM_XC_UNAVAILABLE &&
                aim_wfn_pair_density_unavailable(wfn, NULL, 0u) != 0;
            ok = expect(pair_expected ? loaded_exact : loaded_unavailable,
                        "AIM-H5 default load preserves reordered-subset acceptance and mismatch refusal") && ok;
            aim_wfn_destroy(wfn);
        }
        remove(source);
        remove(h5);
        if (!ok) return 0;
    }
    return ok;
}

static int check_archive_accessors(void)
{
    aim_rdm_archive *a = NULL, *b = NULL;
    const char *electron2[2] = {"electron", "electron"};
    const char *basis_orth4[4] = {"orthonormal", "orthonormal", "orthonormal", "orthonormal"};
    const char *basis_orth2[2] = {"orthonormal", "orthonormal"};
    const char *species4[4] = {"electron", "electron", "electron", "electron"};
    const char *species2[2] = {"electron", "electron"};
    const char *spin4[4] = {NULL, NULL, NULL, NULL}, *spin2[2] = {NULL, NULL};
    const uint64_t dims4[4] = {2u, 2u, 2u, 2u}, dims2[2] = {2u, 2u};
    double pair[16] = {0.0}, one[4] = {1.0, 0.0, 0.0, 1.0};
    pair[offset4(0u, 1u, 0u, 1u)] = pair[offset4(1u, 0u, 1u, 0u)] = 1.0;
    pair[offset4(0u, 1u, 1u, 0u)] = pair[offset4(1u, 0u, 0u, 1u)] = -1.0;

    aim_rdm_state s0, s1, st;
    memset(&s0, 0, sizeof(s0));
    s0.state_id = 0; s0.producer = "unit"; s0.method = "CI"; s0.has_native_root = 1; s0.native_root = 1;
    s0.root_index_base = 0; s0.root_resolved = 1; s0.symmetry = "A1"; s0.spin_sector = "singlet";
    s0.has_multiplicity = 1; s0.multiplicity = 1; s0.has_spin_projection = 1; s0.spin_projection = 0.0;
    s0.label = "ground"; s0.has_energy = 1; s0.energy = -1.25; s0.solved = 1; s0.converged = 1; s0.selected = 1;
    memset(&s1, 0, sizeof(s1));
    s1.state_id = 1; s1.label = "excited"; s1.has_energy = 1; s1.energy = -0.75; s1.solved = 1;
    s1.has_ensemble_id = 1; s1.ensemble_id = 7; s1.ensemble_label = "avg"; s1.has_ensemble_member = 1;
    s1.ensemble_member = 1; s1.has_ensemble_weight = 1; s1.ensemble_weight = 0.5;

    aim_rdm_basis_root root = {"orthonormal", 2u};
    const double identity[4] = {1.0, 0.0, 0.0, 1.0};
    const uint64_t active[2] = {0u, 1u};
    aim_rdm_basis_map map;
    memset(&map, 0, sizeof(map));
    map.basis_id = "active"; map.parent_basis_id = "orthonormal"; map.state_id = -1; map.n_parent_functions = 2u;
    map.n_functions = 2u; map.coefficients_real = identity; map.active_to_parent = active;

    aim_rdm_record r2, r1;
    memset(&r2, 0, sizeof(r2));
    r2.record_id = 9; r2.bra_state_id = 0; r2.ket_state_id = 0; r2.rank = 2u; r2.n_axes = 4u; r2.species_by_axis = species4;
    r2.basis_by_axis = basis_orth4; r2.spin_component_by_axis = spin4; r2.dimensions = dims4; r2.value_count = 16u;
    r2.real_values = pair; r2.density_kind = "CI_UNRELAXED"; r2.normalization = "particle_counting"; r2.basis_scope = "full";
    r2.representation = "real"; r2.index_convention = AIM_RDM_INDEX_CANONICAL_V1;
    r2.metric_convention = AIM_RDM_METRIC_ORTHONORMAL_DELTA; r2.label = "pair"; r2.has_expected_trace = 1;
    r2.expected_trace_real = 2.0; r2.trace_tolerance = 1e-12;
    r1 = r2;
    r1.record_id = 10; r1.rank = 1u; r1.n_axes = 2u; r1.species_by_axis = species2; r1.basis_by_axis = basis_orth2;
    r1.spin_component_by_axis = spin2; r1.dimensions = dims2; r1.value_count = 4u; r1.real_values = one;
    r1.density_kind = "PRIMARY_ORBITALS"; r1.label = NULL;

    aim_rdm_wfx_link prim = {0, -1, 1u, 1, "PRIMARY_ORBITALS", "PRIMARY_ORBITALS"};
    aim_rdm_wfx_link block = {0, 9, 2u, 1, "CI_UNRELAXED", "RDM_BLOCK"};
    aim_rdm_coverage cov_a = {0, 2u, 2u, electron2, "CI_UNRELAXED", AIM_RDM_COVERAGE_AVAILABLE, "pair tensor present"};
    aim_rdm_coverage cov_b = {1, 2u, 2u, electron2, "CI_UNRELAXED", AIM_RDM_COVERAGE_NOT_EXPORTED, "not exported by the host"};

    /* counts of nothing and of a missing archive */
    CHECKA(aim_rdm_archive_state_count(NULL) == 0u && aim_rdm_archive_record_count(NULL) == 0u &&
           aim_rdm_archive_wfx_link_count(NULL) == 0u && aim_rdm_archive_basis_root_count(NULL) == 0u &&
           aim_rdm_archive_basis_map_count(NULL) == 0u && aim_rdm_archive_coverage_count(NULL) == 0u,
           "the counts of a missing archive are 0");
    CHECKA(aim_rdm_archive_create(&a) == AIM_OK && a != NULL && aim_rdm_archive_state_count(a) == 0u &&
           aim_rdm_archive_record_count(a) == 0u && aim_rdm_archive_wfx_link_count(a) == 0u &&
           aim_rdm_archive_basis_root_count(a) == 0u && aim_rdm_archive_basis_map_count(a) == 0u &&
           aim_rdm_archive_coverage_count(a) == 0u, "a new archive is empty");
    CHECKA(aim_rdm_archive_create(NULL) == AIM_ERR_ARG, "create into no pointer");
    {
        const char *id = (const char *)&a;
        CHECKA(aim_rdm_archive_get_wfx_orbital_basis_id(a, &id) == AIM_ERR_UNSUPPORTED &&
               aim_rdm_archive_get_wfx_orbital_basis_id(NULL, &id) == AIM_ERR_ARG &&
               aim_rdm_archive_get_wfx_orbital_basis_id(a, NULL) == AIM_ERR_ARG,
               "no orbital basis id before one is set: unsupported; a missing argument is refused");
    }

    /* build: two states, a root, a shared map, the two records, the two links, the two coverage statements */
    CHECKA(aim_rdm_archive_add_state(a, &s0) == AIM_OK && aim_rdm_archive_add_state(a, &s1) == AIM_OK &&
           aim_rdm_archive_add_basis_root(a, &root) == AIM_OK && aim_rdm_archive_add_basis_map(a, &map) == AIM_OK &&
           aim_rdm_archive_add_record(a, &r2) == AIM_OK && aim_rdm_archive_add_record(a, &r1) == AIM_OK &&
           aim_rdm_archive_add_wfx_link(a, &prim) == AIM_OK && aim_rdm_archive_add_wfx_link(a, &block) == AIM_OK &&
           aim_rdm_archive_add_coverage(a, &cov_a) == AIM_OK && aim_rdm_archive_add_coverage(a, &cov_b) == AIM_OK,
           "build the archive");
    CHECKA(aim_rdm_archive_state_count(a) == 2u && aim_rdm_archive_record_count(a) == 2u &&
           aim_rdm_archive_wfx_link_count(a) == 2u && aim_rdm_archive_basis_root_count(a) == 1u &&
           aim_rdm_archive_basis_map_count(a) == 1u && aim_rdm_archive_coverage_count(a) == 2u, "counts of the built archive");

    /* the orbital basis id names a map, not a root */
    {
        const char *id = NULL;
        CHECKA(aim_rdm_archive_set_wfx_orbital_basis_id(a, "orthonormal") == AIM_ERR_ARG &&
               aim_rdm_archive_set_wfx_orbital_basis_id(a, "nothing") == AIM_ERR_ARG &&
               aim_rdm_archive_set_wfx_orbital_basis_id(a, "") == AIM_ERR_ARG &&
               aim_rdm_archive_set_wfx_orbital_basis_id(NULL, "active") == AIM_ERR_ARG &&
               aim_rdm_archive_get_wfx_orbital_basis_id(a, &id) == AIM_ERR_UNSUPPORTED,
               "the orbital basis id must be a basis map of the archive");
        CHECKA(aim_rdm_archive_set_wfx_orbital_basis_id(a, "active") == AIM_OK &&
               aim_rdm_archive_get_wfx_orbital_basis_id(a, &id) == AIM_OK && id != NULL && str_is(id, "active"),
               "set and get the orbital basis id");
    }

    /* the borrowed views: out-of-range index, missing arguments, and what was put in */
    aim_rdm_record rec;
    aim_rdm_wfx_link lk;
    aim_rdm_basis_root br;
    aim_rdm_basis_map bm;
    aim_rdm_coverage cv;
    CHECKA(aim_rdm_archive_state_info(a, 2u, &st) == AIM_ERR_RANGE && aim_rdm_archive_state_info(NULL, 0u, &st) == AIM_ERR_ARG &&
           aim_rdm_archive_state_info(a, 0u, NULL) == AIM_ERR_ARG && aim_rdm_archive_record_info(a, 2u, &rec) == AIM_ERR_RANGE &&
           aim_rdm_archive_record_info(NULL, 0u, &rec) == AIM_ERR_ARG && aim_rdm_archive_wfx_link_info(a, 2u, &lk) == AIM_ERR_RANGE &&
           aim_rdm_archive_wfx_link_info(a, 0u, NULL) == AIM_ERR_ARG && aim_rdm_archive_basis_root_info(a, 1u, &br) == AIM_ERR_RANGE &&
           aim_rdm_archive_basis_root_info(NULL, 0u, &br) == AIM_ERR_ARG && aim_rdm_archive_basis_map_info(a, 1u, &bm) == AIM_ERR_RANGE &&
           aim_rdm_archive_basis_map_info(a, 0u, NULL) == AIM_ERR_ARG && aim_rdm_archive_coverage_info(a, 2u, &cv) == AIM_ERR_RANGE &&
           aim_rdm_archive_coverage_info(NULL, 0u, &cv) == AIM_ERR_ARG,
           "info accessors: an index past the count is AIM_ERR_RANGE, a missing archive or output AIM_ERR_ARG");
    CHECKA(aim_rdm_archive_state_info(a, 0u, &st) == AIM_OK && st.state_id == 0 && str_is(st.producer, "unit") &&
           str_is(st.method, "CI") && st.has_native_root && st.native_root == 1 && st.root_resolved &&
           str_is(st.symmetry, "A1") && str_is(st.spin_sector, "singlet") && st.has_multiplicity &&
           st.multiplicity == 1 && str_is(st.label, "ground") && st.has_energy && st.energy == -1.25 && st.solved &&
           st.converged && st.selected, "state 0 as given");
    CHECKA(aim_rdm_archive_state_info(a, 1u, &st) == AIM_OK && st.state_id == 1 && st.has_ensemble_id && st.ensemble_id == 7 &&
           str_is(st.ensemble_label, "avg") && st.has_ensemble_member && st.ensemble_member == 1 &&
           st.has_ensemble_weight && st.ensemble_weight == 0.5 && st.solved && !st.converged && !st.selected, "state 1 as given");
    CHECKA(aim_rdm_archive_record_info(a, 0u, &rec) == AIM_OK && rec.record_id == 9 && rec.rank == 2u && rec.n_axes == 4u &&
           rec.value_count == 16u && rec.dimensions[3] == 2u && str_is(rec.density_kind, "CI_UNRELAXED") &&
           str_is(rec.label, "pair") && memcmp(rec.real_values, pair, sizeof(pair)) == 0 && rec.real_values != pair &&
           rec.has_trace && fabs(rec.trace_real - 2.0) < 1e-14, "record 9 as given, its trace computed, its values stored by the archive");
    CHECKA(aim_rdm_archive_record_info(a, 1u, &rec) == AIM_OK && rec.record_id == 10 && rec.rank == 1u && rec.value_count == 4u &&
           rec.has_trace && fabs(rec.trace_real - 2.0) < 1e-14, "record 10: the trace of the 1-RDM is 2");
    CHECKA(aim_rdm_archive_wfx_link_info(a, 0u, &lk) == AIM_OK && lk.state_id == 0 && lk.record_id == -1 && lk.rank == 1u &&
           lk.wfx_ordinal == 1 && str_is(lk.storage, "PRIMARY_ORBITALS") &&
           aim_rdm_archive_wfx_link_info(a, 1u, &lk) == AIM_OK && lk.record_id == 9 && lk.rank == 2u &&
           str_is(lk.density_kind, "CI_UNRELAXED") && str_is(lk.storage, "RDM_BLOCK"), "the two links as given");
    CHECKA(aim_rdm_archive_basis_root_info(a, 0u, &br) == AIM_OK && str_is(br.basis_id, "orthonormal") && br.n_functions == 2u,
           "the basis root as given");
    CHECKA(aim_rdm_archive_basis_map_info(a, 0u, &bm) == AIM_OK && str_is(bm.basis_id, "active") &&
           str_is(bm.parent_basis_id, "orthonormal") && bm.state_id == -1 && bm.n_parent_functions == 2u &&
           bm.n_functions == 2u && memcmp(bm.coefficients_real, identity, sizeof(identity)) == 0 && bm.coefficients_imag == NULL &&
           bm.active_to_parent != NULL && bm.active_to_parent[1] == 1u, "the basis map as given");
    CHECKA(aim_rdm_archive_coverage_info(a, 0u, &cv) == AIM_OK && cv.state_id == 0 && cv.rank == 2u && cv.species_count == 2u &&
           str_is(cv.species_by_leg[1], "electron") && str_is(cv.status, AIM_RDM_COVERAGE_AVAILABLE) &&
           aim_rdm_archive_coverage_info(a, 1u, &cv) == AIM_OK && cv.state_id == 1 &&
           str_is(cv.status, AIM_RDM_COVERAGE_NOT_EXPORTED) && str_is(cv.reason, "not exported by the host"),
           "the two coverage statements as given");

    /* the deep copies: the same content in memory the archive does not own; a bad index leaves the pointer NULL */
    {
        aim_rdm_state *cs = (aim_rdm_state *)&a;
        aim_rdm_record *cr = (aim_rdm_record *)&a;
        aim_rdm_wfx_link *cl = (aim_rdm_wfx_link *)&a;
        aim_rdm_basis_map *cm = (aim_rdm_basis_map *)&a;
        aim_rdm_coverage *cc = (aim_rdm_coverage *)&a;
        aim_rdm_archive_state_info(a, 0u, &st);
        CHECKA(aim_rdm_archive_state_copy(a, 2u, &cs) == AIM_ERR_RANGE && cs == NULL &&
               aim_rdm_archive_state_copy(NULL, 0u, &cs) == AIM_ERR_ARG && cs == NULL &&
               aim_rdm_archive_state_copy(a, 0u, NULL) == AIM_ERR_ARG, "state copy: bad index, archive or output");
        CHECKA(aim_rdm_archive_state_copy(a, 0u, &cs) == AIM_OK && cs != NULL && cs->state_id == 0 && cs->label != st.label &&
               str_is(cs->label, "ground") && cs->producer != st.producer && str_is(cs->symmetry, "A1") &&
               cs->energy == -1.25, "state copy is deep");
        CHECKA(aim_rdm_archive_record_copy(a, 2u, &cr) == AIM_ERR_RANGE && cr == NULL &&
               aim_rdm_archive_record_copy(NULL, 0u, &cr) == AIM_ERR_ARG && aim_rdm_archive_record_copy(a, 0u, NULL) == AIM_ERR_ARG,
               "record copy: bad index, archive or output");
        CHECKA(aim_rdm_archive_record_copy(a, 0u, &cr) == AIM_OK && cr != NULL && cr->record_id == 9 && cr->real_values != rec.real_values &&
               cr->real_values != NULL && memcmp(cr->real_values, pair, sizeof(pair)) == 0 && cr->dimensions != NULL &&
               cr->dimensions[0] == 2u && cr->species_by_axis[3] != NULL && str_is(cr->species_by_axis[3], "electron") &&
               str_is(cr->index_convention, AIM_RDM_INDEX_CANONICAL_V1), "record copy is deep, tensor included");
        CHECKA(aim_rdm_archive_wfx_link_copy(a, 2u, &cl) == AIM_ERR_RANGE && cl == NULL &&
               aim_rdm_archive_wfx_link_copy(NULL, 0u, &cl) == AIM_ERR_ARG && aim_rdm_archive_wfx_link_copy(a, 0u, NULL) == AIM_ERR_ARG,
               "link copy: bad index, archive or output");
        CHECKA(aim_rdm_archive_wfx_link_copy(a, 1u, &cl) == AIM_OK && cl != NULL && cl->record_id == 9 && cl->density_kind != lk.density_kind &&
               str_is(cl->storage, "RDM_BLOCK"), "link copy is deep");
        CHECKA(aim_rdm_archive_basis_map_copy(a, 1u, &cm) == AIM_ERR_RANGE && cm == NULL &&
               aim_rdm_archive_basis_map_copy(NULL, 0u, &cm) == AIM_ERR_ARG && aim_rdm_archive_basis_map_copy(a, 0u, NULL) == AIM_ERR_ARG,
               "basis map copy: bad index, archive or output");
        CHECKA(aim_rdm_archive_basis_map_copy(a, 0u, &cm) == AIM_OK && cm != NULL && cm->coefficients_real != bm.coefficients_real &&
               memcmp(cm->coefficients_real, identity, sizeof(identity)) == 0 && cm->active_to_parent != bm.active_to_parent &&
               cm->active_to_parent[0] == 0u && str_is(cm->parent_basis_id, "orthonormal"), "basis map copy is deep");
        CHECKA(aim_rdm_archive_coverage_copy(a, 2u, &cc) == AIM_ERR_RANGE && cc == NULL &&
               aim_rdm_archive_coverage_copy(NULL, 0u, &cc) == AIM_ERR_ARG && aim_rdm_archive_coverage_copy(a, 0u, NULL) == AIM_ERR_ARG,
               "coverage copy: bad index, archive or output");
        CHECKA(aim_rdm_archive_coverage_copy(a, 1u, &cc) == AIM_OK && cc != NULL && cc->species_by_leg != cv.species_by_leg &&
               str_is(cc->species_by_leg[0], "electron") && str_is(cc->reason, "not exported by the host"),
               "coverage copy is deep");
        /* the copies outlive the archive that made them; a NULL is no work */
        aim_rdm_archive *dead = NULL;
        CHECKA(aim_rdm_archive_clone(a, &dead) == AIM_OK && dead != NULL, "clone before the destroy of the original");
        aim_rdm_archive_destroy(dead);
        aim_rdm_state_copy_destroy(NULL);
        aim_rdm_record_copy_destroy(NULL);
        aim_rdm_wfx_link_copy_destroy(NULL);
        aim_rdm_basis_map_copy_destroy(NULL);
        aim_rdm_coverage_copy_destroy(NULL);
        aim_rdm_state_copy_destroy(cs);
        aim_rdm_record_copy_destroy(cr);
        aim_rdm_wfx_link_copy_destroy(cl);
        aim_rdm_basis_map_copy_destroy(cm);
        aim_rdm_coverage_copy_destroy(cc);
    }

    /* clone: everything, the orbital basis id too, in storage of its own: the clone is read after the original is gone */
    CHECKA(aim_rdm_archive_clone(NULL, &b) == AIM_ERR_ARG && b == NULL && aim_rdm_archive_clone(a, NULL) == AIM_ERR_ARG,
           "clone: a missing archive or output is refused and leaves the output NULL");
    CHECKA(aim_rdm_archive_clone(a, &b) == AIM_OK && b != NULL && b != a, "clone the archive");
    aim_rdm_archive_destroy(a);
    a = NULL;
    {
        const char *id = NULL;
        CHECKA(aim_rdm_archive_state_count(b) == 2u && aim_rdm_archive_record_count(b) == 2u &&
               aim_rdm_archive_wfx_link_count(b) == 2u && aim_rdm_archive_basis_root_count(b) == 1u &&
               aim_rdm_archive_basis_map_count(b) == 1u && aim_rdm_archive_coverage_count(b) == 2u &&
               aim_rdm_archive_get_wfx_orbital_basis_id(b, &id) == AIM_OK && str_is(id, "active"),
               "the clone has every count and the orbital basis id");
        CHECKA(aim_rdm_archive_record_info(b, 0u, &rec) == AIM_OK && memcmp(rec.real_values, pair, sizeof(pair)) == 0 &&
               aim_rdm_archive_state_info(b, 1u, &st) == AIM_OK && str_is(st.ensemble_label, "avg") &&
               aim_rdm_archive_coverage_info(b, 1u, &cv) == AIM_OK && str_is(cv.reason, "not exported by the host"),
               "the clone is readable after the destroy of the original");
    }

    /* selecting a state keeps the selection single and drops the primary-orbital link of the state that is unselected */
    CHECKA(aim_rdm_archive_select_state(NULL, 1) == AIM_ERR_ARG && aim_rdm_archive_select_state(b, -1) == AIM_ERR_ARG &&
           aim_rdm_archive_select_state(b, 5) == AIM_ERR_UNSUPPORTED, "select: a missing archive, a negative id, a state that does not exist");
    CHECKA(aim_rdm_archive_select_state(b, 1) == AIM_OK && aim_rdm_archive_wfx_link_count(b) == 1u &&
           aim_rdm_archive_state_info(b, 0u, &st) == AIM_OK && !st.selected && aim_rdm_archive_state_info(b, 1u, &st) == AIM_OK &&
           st.selected && aim_rdm_archive_wfx_link_info(b, 0u, &lk) == AIM_OK && str_is(lk.storage, "RDM_BLOCK"),
           "selecting state 1 unselects state 0 and drops its primary-orbital link, and keeps its RDM block link");

    /* additions that are refused, and leave the archive as it was */
    {
        aim_rdm_basis_map m2 = map;
        double bad_c[4] = {1.0, 0.0, NAN, 1.0};
        uint64_t dup[2] = {0u, 0u}, far_idx[2] = {0u, 2u};
        const size_t maps0 = aim_rdm_archive_basis_map_count(b);
        m2.basis_id = "active2";
        m2.parent_basis_id = "nothing";
        CHECKA(aim_rdm_archive_add_basis_map(b, &m2) == AIM_ERR_ARG, "map: unknown parent");
        m2.parent_basis_id = "orthonormal";
        m2.basis_id = "active";
        CHECKA(aim_rdm_archive_add_basis_map(b, &m2) == AIM_ERR_ARG, "map: duplicate id");
        m2.basis_id = "orthonormal";
        CHECKA(aim_rdm_archive_add_basis_map(b, &m2) == AIM_ERR_ARG, "map: an id that is a root");
        m2.basis_id = "active2";
        m2.n_parent_functions = 3u;
        CHECKA(aim_rdm_archive_add_basis_map(b, &m2) == AIM_ERR_ARG, "map: parent size that is not the parent's");
        m2.n_parent_functions = 2u;
        m2.coefficients_real = bad_c;
        CHECKA(aim_rdm_archive_add_basis_map(b, &m2) == AIM_ERR_RANGE, "map: a non-finite coefficient");
        m2.coefficients_real = identity;
        m2.active_to_parent = dup;
        CHECKA(aim_rdm_archive_add_basis_map(b, &m2) == AIM_ERR_ARG, "map: the same parent column twice");
        m2.active_to_parent = far_idx;
        CHECKA(aim_rdm_archive_add_basis_map(b, &m2) == AIM_ERR_ARG, "map: a parent column past the parent");
        m2.active_to_parent = active;
        m2.state_id = 9;
        CHECKA(aim_rdm_archive_add_basis_map(b, &m2) == AIM_ERR_ARG, "map: owned by a state that does not exist");
        m2.state_id = -2;
        CHECKA(aim_rdm_archive_add_basis_map(b, &m2) == AIM_ERR_ARG, "map: a state id below -1");
        m2.state_id = 1;
        CHECKA(aim_rdm_archive_add_basis_map(b, NULL) == AIM_ERR_ARG && aim_rdm_archive_basis_map_count(b) == maps0,
               "map: refusals leave the archive unchanged");
        CHECKA(aim_rdm_archive_add_basis_map(b, &m2) == AIM_OK && aim_rdm_archive_basis_map_count(b) == maps0 + 1u,
               "map: the same map owned by an existing state is accepted");

        const size_t cov0 = aim_rdm_archive_coverage_count(b);
        aim_rdm_coverage c2 = cov_a;
        CHECKA(aim_rdm_archive_add_coverage(b, &c2) == AIM_ERR_ARG, "coverage: the same statement twice");
        c2 = cov_b;
        c2.state_id = 5;
        CHECKA(aim_rdm_archive_add_coverage(b, &c2) == AIM_ERR_ARG, "coverage: a state that does not exist");
        c2 = cov_b;
        c2.density_kind = "ZVEC_RELAXED";
        c2.status = "MAYBE";
        CHECKA(aim_rdm_archive_add_coverage(b, &c2) == AIM_ERR_ARG, "coverage: a status that is not a token");
        c2.status = AIM_RDM_COVERAGE_AVAILABLE;
        CHECKA(aim_rdm_archive_add_coverage(b, &c2) == AIM_ERR_ARG, "coverage: AVAILABLE with no tensor present");
        c2 = cov_b;
        c2.density_kind = "ZVEC_RELAXED";
        c2.species_count = 1u;
        CHECKA(aim_rdm_archive_add_coverage(b, &c2) == AIM_ERR_ARG, "coverage: species legs that are not the rank");
        c2 = cov_b;
        c2.state_id = 0;
        c2.density_kind = "CI_UNRELAXED";
        c2.status = AIM_RDM_COVERAGE_NOT_APPLICABLE;
        CHECKA(aim_rdm_archive_add_coverage(b, &c2) == AIM_ERR_ARG && aim_rdm_archive_coverage_count(b) == cov0,
               "coverage: a statement without a tensor for a tensor that is present; refusals change nothing");
        CHECKA(aim_rdm_archive_add_coverage(b, NULL) == AIM_ERR_ARG && aim_rdm_archive_add_state(b, NULL) == AIM_ERR_ARG &&
               aim_rdm_archive_add_basis_root(b, NULL) == AIM_ERR_ARG && aim_rdm_archive_add_record(b, NULL) == AIM_ERR_ARG &&
               aim_rdm_archive_add_wfx_link(b, NULL) == AIM_ERR_ARG, "every add refuses a missing structure");
    }
    aim_rdm_archive_destroy(b);
    aim_rdm_archive_destroy(NULL);

    /* load: a file with a state catalog gives the archive; a file without one, a missing file and no path are refused */
    {
        char path[512];
        aim_rdm_archive *l = NULL, *copy = NULL;
        snprintf(path, sizeof(path), "%s/rdm_archive_load_%d.wfx", AIM_BINARY_DIR, AIM_TEST_PID());
        CHECKA(write_archive_wfx(path, 1), "write the one-state WFX");
        CHECKA(aim_rdm_archive_load(path, &l) == AIM_OK && l != NULL && aim_rdm_archive_state_count(l) == 1u &&
               aim_rdm_archive_record_count(l) == 0u && aim_rdm_archive_wfx_link_count(l) == 1u &&
               aim_rdm_archive_state_info(l, 0u, &st) == AIM_OK && st.state_id == 42 && st.selected && st.solved && st.converged &&
               str_is(st.producer, "synthetic_test_fixture") && str_is(st.method, "RHF") &&
               str_is(st.label, "He test state") && str_is(st.symmetry, "A1") && st.has_energy && st.energy == -1.0 &&
               aim_rdm_archive_wfx_link_info(l, 0u, &lk) == AIM_OK && lk.state_id == 42 && lk.record_id == -1 && lk.rank == 1u &&
               lk.wfx_ordinal == 1 && str_is(lk.storage, "PRIMARY_ORBITALS"), "load the catalog of the file");
        aim_rdm_archive_destroy(l);
        l = (aim_rdm_archive *)path;
        CHECKA(aim_rdm_archive_load(NULL, &l) == AIM_ERR_ARG && l == NULL && aim_rdm_archive_load("", &l) == AIM_ERR_ARG &&
               aim_rdm_archive_load(path, NULL) == AIM_ERR_ARG, "load: no path or output");
        CHECKA(aim_rdm_archive_load(AIM_BINARY_DIR "/rdm_archive_no_such_file.wfx", &l) == AIM_ERR_IO && l == NULL,
               "load: a file that does not exist is AIM_ERR_IO");
#ifdef AIM_SOURCE_DIR
        CHECKA(aim_rdm_archive_load(AIM_SOURCE_DIR "/tests/data/lih_rhf_631gs.wfx", &l) == AIM_ERR_UNSUPPORTED && l == NULL,
               "load: a WFX with no state catalog has no archive (AIM_ERR_UNSUPPORTED)");
#endif
        /* the wavefunction loaded from the same file hands out the same archive, and a copy of it of its own */
        int32_t wst = AIM_OK;
        aim_wfn *w = aim_wfn_load_wfx(path, &wst);
        CHECKA(w != NULL && wst == AIM_OK, "load the wavefunction of the catalog file");
        CHECKA(aim_wfn_rdm_archive_copy(w, &copy) == AIM_OK && copy != NULL && aim_rdm_archive_state_count(copy) == 1u &&
               aim_rdm_archive_wfx_link_count(copy) == 1u && aim_rdm_archive_state_info(copy, 0u, &st) == AIM_OK && st.state_id == 42,
               "the wavefunction's archive copy has the catalog");
        aim_wfn_destroy(w);
        CHECKA(aim_rdm_archive_state_info(copy, 0u, &st) == AIM_OK && str_is(st.label, "He test state"),
               "the copy is readable after the wavefunction is destroyed");
        aim_rdm_archive_destroy(copy);
        copy = (aim_rdm_archive *)path;
        CHECKA(aim_wfn_rdm_archive_copy(NULL, &copy) == AIM_ERR_ARG && copy == NULL && aim_wfn_rdm_archive_copy(NULL, NULL) == AIM_ERR_ARG,
               "archive copy of no wavefunction");
        {
            const double z[1] = {1.0}, xyz[3] = {0.0, 0.0, 0.0}, expn[1] = {1.0}, occ[1] = {1.0}, cc[1] = {1.0};
            const int32_t at[1] = {0}, ll[1] = {0}, np[1] = {1};
            aim_wfn *plain = aim_wfn_create_gto(1, z, xyz, 1, at, ll, np, expn, cc, 0, 0, 1, occ, cc);
            CHECKA(plain != NULL && aim_wfn_rdm_archive_copy(plain, &copy) == AIM_ERR_UNSUPPORTED && copy == NULL,
                   "a wavefunction built in memory has no archive to copy");
            aim_wfn_destroy(plain);
        }
        remove(path);
        snprintf(path, sizeof(path), "%s/rdm_archive_load_unknown_symmetry_%d.wfx", AIM_BINARY_DIR, AIM_TEST_PID());
        CHECKA(write_archive_wfx(path, 0), "write a resolved native root without a spatial symmetry label");
        w = aim_wfn_load_wfx(path, &wst);
        CHECKA(w != NULL && wst == AIM_OK && aim_wfn_rdm_archive_copy(w, &copy) == AIM_OK && copy != NULL &&
               aim_rdm_archive_state_info(copy, 0u, &st) == AIM_OK && st.has_native_root && st.root_resolved &&
               st.native_root == 0 && st.symmetry == NULL,
               "load a resolved native root when the solver did not assign a spatial symmetry label");
        aim_wfn_destroy(w);
        aim_rdm_archive_destroy(copy);
        remove(path);
    }
    return 1;
}

int main(void)
{
    if (!check_active_pair()) return 1;
    if (!check_exact_pair_rehydration()) return 1;
    aim_rdm_archive *archive = NULL;
    aim_rdm_state state;
    aim_rdm_basis_root root;
    aim_rdm_record record;
    aim_rdm_record stored;
    aim_rdm_record one_body;
    aim_rdm_wfx_link link;
    uint64_t dimensions[4] = {2u, 2u, 2u, 2u};
    uint64_t one_body_dimensions[2] = {2u, 2u};
    const char *species[4] = {"electron", "electron", "electron", "electron"};
    const char *one_body_species[2] = {"electron", "electron"};
    const char *basis[4] = {"orthonormal", "orthonormal", "orthonormal", "orthonormal"};
    const char *one_body_basis[2] = {"orthonormal", "orthonormal"};
    const char *spin[4] = {NULL, NULL, NULL, NULL};
    const char *one_body_spin[2] = {NULL, NULL};
    double tensor[16] = {0.0};
    double one_body_tensor[4] = {1.0, 0.0, 0.0, 1.0};

    tensor[offset4(0u, 1u, 0u, 1u)] = 1.0;
    tensor[offset4(1u, 0u, 1u, 0u)] = 1.0;
    tensor[offset4(0u, 1u, 1u, 0u)] = -1.0;
    tensor[offset4(1u, 0u, 0u, 1u)] = -1.0;

    memset(&state, 0, sizeof(state));
    state.state_id = 0;
    state.solved = 1;
    state.converged = 1;
    state.selected = 1;

    root.basis_id = "orthonormal";
    root.n_functions = 2u;

    memset(&record, 0, sizeof(record));
    record.record_id = 7;
    record.bra_state_id = 0;
    record.ket_state_id = 0;
    record.rank = 2u;
    record.n_axes = 4u;
    record.species_by_axis = species;
    record.basis_by_axis = basis;
    record.spin_component_by_axis = spin;
    record.dimensions = dimensions;
    record.value_count = 16u;
    record.real_values = tensor;
    record.density_kind = "CI_UNRELAXED";
    record.normalization = "particle_counting";
    record.basis_scope = "full";
    record.representation = "real";
    record.index_convention = AIM_RDM_INDEX_CANONICAL_V1;
    record.metric_convention = AIM_RDM_METRIC_ORTHONORMAL_DELTA;
    record.has_expected_trace = 1;
    record.expected_trace_real = 2.0;
    record.trace_tolerance = 1.0e-12;

    if (!expect(aim_rdm_archive_create(&archive) == AIM_OK, "create RDM archive") ||
        !expect(aim_rdm_archive_add_state(archive, &state) == AIM_OK, "add selected state") ||
        !expect(aim_rdm_archive_add_basis_root(archive, &root) == AIM_OK, "add two-function basis")) {
        aim_rdm_archive_destroy(archive);
        return 1;
    }

    record.record_id = -1;
    if (!expect(aim_rdm_archive_add_record(archive, &record) == AIM_ERR_ARG,
                "tensor record IDs cannot use reserved negative sentinels")) {
        aim_rdm_archive_destroy(archive);
        return 1;
    }

    record.record_id = 8;
    record.metric_convention = "externally_verified_nonorthogonal";
    record.has_trace = 1;
    record.trace_real = 2.0;
    record.trace_imag = 0.0;
    record.trace_verified = 1;
    dimensions[3] = 1u;
    record.value_count = 8u;
    if (!expect(aim_rdm_archive_add_record(archive, &record) == AIM_ERR_ARG,
                "every tensor axis extent matches its registered basis")) {
        aim_rdm_archive_destroy(archive);
        return 1;
    }
    record.metric_convention = AIM_RDM_METRIC_ORTHONORMAL_DELTA;
    record.has_trace = 0;
    record.trace_real = 0.0;
    record.trace_imag = 0.0;
    record.trace_verified = 0;
    dimensions[3] = 2u;
    record.value_count = 16u;

    species[2] = "proton";
    if (!expect(aim_rdm_archive_add_record(archive, &record) == AIM_ERR_ARG,
                "each annihilation axis retains its corresponding particle species")) {
        aim_rdm_archive_destroy(archive);
        return 1;
    }
    species[2] = "electron";

    record.record_id = 8;
    record.expected_trace_real = 1.0;
    if (!expect(aim_rdm_archive_add_record(archive, &record) == AIM_ERR_RANGE,
                "reject a rank-2 trace other than the determinant value +2")) {
        aim_rdm_archive_destroy(archive);
        return 1;
    }
    record.expected_trace_real = 2.0;
    record.record_id = 9;
    if (!expect(aim_rdm_archive_add_record(archive, &record) == AIM_OK,
                "canonical rank-2 particle-counting trace is +2") ||
        !expect(aim_rdm_archive_record_info(archive, 0u, &stored) == AIM_OK &&
                stored.has_trace && fabs(stored.trace_real - 2.0) < 1.0e-14,
                "archive records the verified +2 trace")) {
        aim_rdm_archive_destroy(archive);
        return 1;
    }

    one_body = record;
    one_body.record_id = 10;
    one_body.rank = 1u;
    one_body.n_axes = 2u;
    one_body.species_by_axis = one_body_species;
    one_body.basis_by_axis = one_body_basis;
    one_body.spin_component_by_axis = one_body_spin;
    one_body.dimensions = one_body_dimensions;
    one_body.value_count = 4u;
    one_body.real_values = one_body_tensor;
    one_body.density_kind = "PRIMARY_ORBITALS";
    one_body.expected_trace_real = 2.0;
    if (!expect(aim_rdm_archive_add_record(archive, &one_body) == AIM_OK,
                "add rank-1 density record")) {
        aim_rdm_archive_destroy(archive);
        return 1;
    }
    link.state_id = 0;
    link.record_id = 10;
    link.rank = 1u;
    link.wfx_ordinal = 1;
    link.density_kind = "PRIMARY_ORBITALS";
    link.storage = "PRIMARY_ORBITALS";
    if (!expect(aim_rdm_archive_add_wfx_link(archive, &link) == AIM_ERR_ARG,
                "primary-orbital links cannot reference tensor record IDs")) {
        aim_rdm_archive_destroy(archive);
        return 1;
    }
    link.record_id = -1;
    if (!expect(aim_rdm_archive_add_wfx_link(archive, &link) == AIM_OK,
                "selected primary orbital link uses the reserved -1 sentinel")) {
        aim_rdm_archive_destroy(archive);
        return 1;
    }

    aim_rdm_archive_destroy(archive);
    return check_archive_accessors() ? 0 : 1;
}
