/*
 * test_sym_double_group.c -- finite double-group closure and its complex spinor representation
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"
#include "aim/kr_gasscf.h"
#include "aim_sym_double_group.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(c, ...) do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

static void real3_product(const double A[9], const double B[9], double C[9])
{
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            C[3 * i + j] = 0.0;
            for (int k = 0; k < 3; ++k) C[3 * i + j] += A[3 * i + k] * B[3 * k + j];
        }
}

static void complex4_product(const double ar[16], const double ai[16], const double br[16], const double bi[16],
                             double cr[16], double ci[16])
{
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) {
            double re = 0.0, im = 0.0;
            for (int k = 0; k < 4; ++k) {
                const size_t ik = (size_t)i * 4u + (size_t)k;
                const size_t kj = (size_t)k * 4u + (size_t)j;
                re += ar[ik] * br[kj] - ai[ik] * bi[kj];
                im += ar[ik] * bi[kj] + ai[ik] * br[kj];
            }
            cr[(size_t)i * 4u + (size_t)j] = re;
            ci[(size_t)i * 4u + (size_t)j] = im;
        }
}

static void complex4_dagger(const double re[16], const double im[16], double dr[16], double di[16])
{
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) {
            dr[(size_t)i * 4u + (size_t)j] = re[(size_t)j * 4u + (size_t)i];
            di[(size_t)i * 4u + (size_t)j] = -im[(size_t)j * 4u + (size_t)i];
        }
}

static double max_diff(const double *a, const double *b, size_t n)
{
    double out = 0.0;
    for (size_t i = 0; i < n; ++i) out = fmax(out, fabs(a[i] - b[i]));
    return out;
}

static int make_c3v(aim_sym_group *group)
{
    const double h = -0.5, z = sqrt(3.0) / 2.0;
    const double I[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1};
    const double C3[9] = {h, -z, 0, z, h, 0, 0, 0, 1};
    const double S[9] = {1, 0, 0, 0, -1, 0, 0, 0, 1};
    double C3_2[9], C3S[9], C3_2S[9];
    real3_product(C3, C3, C3_2);
    real3_product(C3, S, C3S);
    real3_product(C3_2, S, C3_2S);
    memset(group, 0, sizeof(*group));
    group->n_ops = 6;
    group->geom_tol = 1e-8;
    group->op_tol = 1e-8;
    memcpy(group->schoenflies, "C3v", 4u);
    group->ops = (aim_sym_op *)calloc(6u, sizeof(*group->ops));
    if (!group->ops) return 1;
    const double *R[6] = {I, C3, C3_2, S, C3S, C3_2S};
    for (int k = 0; k < 6; ++k) {
        memcpy(group->ops[k].R, R[k], 9u * sizeof(double));
        group->ops[k].det = k < 3 ? 1.0 : -1.0;
        group->ops[k].is_identity = k == 0;
        group->ops[k].is_mirror = k >= 3;
    }
    return 0;
}

static int make_oh(aim_sym_group *group)
{
    static const int32_t permutation[6][3] = {
        {0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}
    };
    memset(group, 0, sizeof(*group));
    group->n_ops = 48;
    group->geom_tol = 1e-12;
    group->op_tol = 1e-12;
    group->is_centrosym = 1;
    memcpy(group->schoenflies, "Oh", 3u);
    group->ops = (aim_sym_op *)calloc((size_t)group->n_ops, sizeof(*group->ops));
    if (!group->ops) return 1;
    for (int32_t p = 0; p < 6; ++p) {
        int permutation_sign = 1;
        for (int32_t i = 0; i < 3; ++i)
            for (int32_t j = i + 1; j < 3; ++j)
                if (permutation[p][i] > permutation[p][j]) permutation_sign = -permutation_sign;
        for (int32_t sign_mask = 0; sign_mask < 8; ++sign_mask) {
            const int32_t index = 8 * p + sign_mask;
            aim_sym_op *op = &group->ops[index];
            int matrix_sign = permutation_sign;
            for (int32_t row = 0; row < 3; ++row) {
                const int32_t sign = ((sign_mask >> row) & 1) ? -1 : 1;
                op->R[3 * row + permutation[p][row]] = (double)sign;
                matrix_sign *= sign;
            }
            op->det = (double)matrix_sign;
            op->is_identity = index == 0;
        }
    }
    return 0;
}

static int make_ih(aim_sym_group *group)
{
    enum { N_ATOM = 20 };
    const double phi = 0.5 * (1.0 + sqrt(5.0));
    const double scale = 1.35 * phi;
    double xyz[3 * N_ATOM] = {0.0};
    double charge[N_ATOM];
    for (int32_t atom = 0; atom < N_ATOM; ++atom) charge[atom] = 1.0;
    for (int32_t vertex = 0; vertex < 8; ++vertex)
        for (int32_t axis = 0; axis < 3; ++axis)
            xyz[3 * vertex + axis] = (vertex & (1 << axis)) ? scale : -scale;
    for (int32_t axis = 0; axis < 3; ++axis)
        for (int32_t signs = 0; signs < 4; ++signs) {
            double *point = xyz + 3 * (8 + 4 * axis + signs);
            point[(axis + 1) % 3] = (signs & 1) ? scale / phi : -scale / phi;
            point[(axis + 2) % 3] = (signs & 2) ? scale * phi : -scale * phi;
        }
    memset(group, 0, sizeof(*group));
    const int32_t rc = aim_sym_detect_atoms(charge, NULL, NULL, NULL, N_ATOM,
                                             xyz, 1e-8, 1e-10, group);
    return rc == AIM_OK && group->n_ops == 120 && strcmp(group->schoenflies, "Ih") == 0 ? 0 : 1;
}

static int test_oh_real_irrep_catalog(void)
{
    int result = 1;
    aim_sym_group spatial;
    aim_sym_double_group group;
    aim_sym_rep *rep = NULL;
    memset(&spatial, 0, sizeof(spatial));
    memset(&group, 0, sizeof(group));
    if (make_oh(&spatial) != 0) goto done;
    if (aim_sym_double_group_build(&spatial, &group) != AIM_OK ||
        group.n_spatial != 48 || group.n_elements != 96 || group.central_element != 1) goto done;
    if (aim_sym_double_group_real_irreps(&group, 1e-9, &rep) != AIM_OK || !rep) goto done;
    if (aim_sym_rep_n_irrep(rep) != 16) goto done;
    const int32_t expected_by_dimension[9] = {0, 4, 2, 4, 4, 0, 0, 0, 2};
    int32_t observed_by_dimension[9] = {0};
    int32_t central_positive = 0, central_negative = 0;
    double character_coverage = 0.0;
    for (int32_t irrep = 0; irrep < aim_sym_rep_n_irrep(rep); ++irrep) {
        const int32_t dim = aim_sym_rep_irrep_dim(rep, irrep);
        const int32_t schur = aim_sym_rep_irrep_schur_dim(rep, irrep);
        double central_character = 0.0;
        if (dim < 1 || dim > 8 || aim_sym_rep_character(rep, irrep, group.central_element,
                &central_character) != AIM_OK) goto done;
        const int32_t expected_schur = dim <= 3 ? 1 : 4;
        if (schur != expected_schur || fabs(fabs(central_character) - (double)dim) > 1e-8) goto done;
        ++observed_by_dimension[dim];
        if (central_character > 0.0) ++central_positive;
        else ++central_negative;
        character_coverage += (double)dim * (double)dim / (double)schur;
    }
    for (int32_t dim = 1; dim <= 8; ++dim)
        if (observed_by_dimension[dim] != expected_by_dimension[dim]) goto done;
    if (central_positive != 10 || central_negative != 6 || fabs(character_coverage - 96.0) > 1e-8) goto done;
    result = 0;
done:
    aim_sym_rep_destroy(rep);
    aim_sym_double_group_destroy(&group);
    aim_sym_group_free(&spatial);
    return result;
}

static int test_ih_double_group_catalog(void)
{
    int result = 1;
    const char *stage = "icosahedral spatial group";
    aim_sym_group spatial;
    aim_sym_double_group group;
    aim_sym_rep *rep = NULL;
    memset(&spatial, 0, sizeof(spatial));
    memset(&group, 0, sizeof(group));
    if (make_ih(&spatial) != 0) goto done;
    stage = "double-group construction and central multiplication";
    if (aim_sym_double_group_build(&spatial, &group) != AIM_OK ||
        group.n_spatial != 120 || group.n_elements != 240 || group.central_element != 1 ||
        group.product[(size_t)group.central_element * (size_t)group.n_elements +
                      (size_t)group.central_element] != 0) goto done;

    stage = "central element matrix";
    double central_re[16], central_im[16];
    if (aim_sym_double_group_matrix(&group, group.central_element, central_re, central_im) != AIM_OK)
        goto done;
    for (int32_t row = 0; row < 4; ++row)
        for (int32_t col = 0; col < 4; ++col) {
            const size_t k = (size_t)row * 4u + (size_t)col;
            if (fabs(central_re[k] + (row == col ? 1.0 : 0.0)) > 1e-12 ||
                fabs(central_im[k]) > 1e-12) goto done;
        }
    stage = "central sheet products and matrices";
    for (int32_t element = 0; element < group.n_elements; ++element) {
        const int32_t partner = group.product[(size_t)element * (size_t)group.n_elements +
                                                (size_t)group.central_element];
        if (partner < 0 || partner >= group.n_elements ||
            group.product[(size_t)group.central_element * (size_t)group.n_elements +
                          (size_t)element] != partner) goto done;
        for (size_t k = 0u; k < 16u; ++k)
            if (fabs(group.matrix_re[(size_t)partner * 16u + k] +
                     group.matrix_re[(size_t)element * 16u + k]) > 1e-12 ||
                fabs(group.matrix_im[(size_t)partner * 16u + k] +
                     group.matrix_im[(size_t)element * 16u + k]) > 1e-12) goto done;
    }

    stage = "occupied determinant actions";
    const int32_t large_pair[2] = {0, 1}, small_pair[2] = {2, 3};
    for (int32_t element = 0; element < group.n_elements; ++element) {
        const double *matrix_re = group.matrix_re + (size_t)element * 16u;
        const double *matrix_im = group.matrix_im + (size_t)element * 16u;
        double phase_re = 0.0, phase_im = 0.0, residual = INFINITY;
        if (aim_sym_determinant_action(4, matrix_re, matrix_im, 2, large_pair, 1e-10,
                &phase_re, &phase_im, &residual) != AIM_OK ||
            fabs(phase_re - 1.0) > 1e-10 || fabs(phase_im) > 1e-10 || residual > 1e-10) goto done;
        if (aim_sym_determinant_action(4, matrix_re, matrix_im, 2, small_pair, 1e-10,
                &phase_re, &phase_im, &residual) != AIM_OK ||
            fabs(phase_re - 1.0) > 1e-10 || fabs(phase_im) > 1e-10 || residual > 1e-10) goto done;
    }

    stage = "real irrep construction and count";
    const int32_t rep_rc = aim_sym_double_group_real_irreps(&group, 1e-9, &rep);
    if (rep_rc != AIM_OK || !rep) {
        fprintf(stderr, "Ih real irrep construction returned status %d: %s\n",
                (int)rep_rc, aim_last_error_detail());
        goto done;
    }
    const int32_t n_irrep = aim_sym_rep_n_irrep(rep);
    if (n_irrep != 18) {
        fprintf(stderr, "Ih real irrep catalog contains %d irreps; expected 18\n", (int)n_irrep);
        goto done;
    }
    double total_regular_coverage = 0.0, positive_sheet_coverage = 0.0, negative_sheet_coverage = 0.0;
    int32_t irrep_type_count[7] = {0};
    stage = "irrep dimensions, Schur types, and central characters";
    for (int32_t irrep = 0; irrep < aim_sym_rep_n_irrep(rep); ++irrep) {
        const int32_t dimension = aim_sym_rep_irrep_dim(rep, irrep);
        const int32_t schur = aim_sym_rep_irrep_schur_dim(rep, irrep);
        double central_character = 0.0;
        if (dimension == 1 && schur == 1) ++irrep_type_count[0];
        else if (dimension == 3 && schur == 1) ++irrep_type_count[1];
        else if (dimension == 4 && schur == 1) ++irrep_type_count[2];
        else if (dimension == 5 && schur == 1) ++irrep_type_count[3];
        else if (dimension == 4 && schur == 4) ++irrep_type_count[4];
        else if (dimension == 8 && schur == 4) ++irrep_type_count[5];
        else if (dimension == 12 && schur == 4) ++irrep_type_count[6];
        else goto done;
        if (aim_sym_rep_character(rep, irrep, group.central_element, &central_character) != AIM_OK ||
            fabs(fabs(central_character) - (double)dimension) > 1e-8) goto done;
        const double contribution = (double)dimension * (double)dimension / (double)schur;
        const double nearest = nearbyint(contribution);
        if (!isfinite(contribution) || fabs(contribution - nearest) > 1e-10) goto done;
        total_regular_coverage += contribution;
        if (central_character > 0.0) positive_sheet_coverage += contribution;
        else negative_sheet_coverage += contribution;
    }
    stage = "irrep family multiplicities and central sheet coverage";
    if (fabs(total_regular_coverage - 240.0) > 1e-8 ||
        fabs(positive_sheet_coverage - 120.0) > 1e-8 ||
        fabs(negative_sheet_coverage - 120.0) > 1e-8 ||
        irrep_type_count[0] != 2 || irrep_type_count[1] != 4 || irrep_type_count[2] != 2 ||
        irrep_type_count[3] != 2 || irrep_type_count[4] != 4 || irrep_type_count[5] != 2 ||
        irrep_type_count[6] != 2) goto done;
    result = 0;
done:
    if (result != 0) fprintf(stderr, "Ih double-group diagnostic: failed at %s\n", stage);
    aim_sym_rep_destroy(rep);
    aim_sym_double_group_destroy(&group);
    aim_sym_group_free(&spatial);
    return result;
}

static int corepresentation_state_count(int32_t dimension, int32_t schur, int32_t t2)
{
    if (schur == 1 && t2 == -1) return 2 * dimension;
    if (schur == 4 && t2 == -1) return (dimension & 1) == 0 ? dimension / 2 : 0;
    return dimension;
}

static int make_c3v_invariant_kramers_hamiltonian(
    const aim_sym_double_group *group, const double time_re[16], const double time_im[16],
    double h_re[16], double h_im[16], double *copy_gap_out)
{
    if (!group || group->n_elements < 1 || !time_re || !time_im || !h_re || !h_im || !copy_gap_out)
        return 1;
    const double seed_re[16] = {
        0.0, 0.0, 0.0, 0.0,
        0.0, 0.01, 0.0, 0.0,
        0.0, 0.0, 0.04, 0.0,
        0.0, 0.0, 0.0, 0.09
    };
    const double seed_im[16] = {0.0};
    double averaged_re[16] = {0.0}, averaged_im[16] = {0.0};
    double dagger_re[16], dagger_im[16], left_re[16], left_im[16];
    double transformed_re[16], transformed_im[16];
    for (int32_t element = 0; element < group->n_elements; ++element) {
        const double *op_re = group->matrix_re + (size_t)element * 16u;
        const double *op_im = group->matrix_im + (size_t)element * 16u;
        complex4_dagger(op_re, op_im, dagger_re, dagger_im);
        complex4_product(op_re, op_im, seed_re, seed_im, left_re, left_im);
        complex4_product(left_re, left_im, dagger_re, dagger_im, transformed_re, transformed_im);
        for (size_t k = 0u; k < 16u; ++k) {
            averaged_re[k] += transformed_re[k] / (double)group->n_elements;
            averaged_im[k] += transformed_im[k] / (double)group->n_elements;
        }
    }
    complex4_dagger(time_re, time_im, dagger_re, dagger_im);
    double conjugate_re[16], conjugate_im[16];
    for (size_t k = 0u; k < 16u; ++k) {
        conjugate_re[k] = averaged_re[k];
        conjugate_im[k] = -averaged_im[k];
    }
    complex4_product(time_re, time_im, conjugate_re, conjugate_im, left_re, left_im);
    complex4_product(left_re, left_im, dagger_re, dagger_im, transformed_re, transformed_im);
    for (size_t k = 0u; k < 16u; ++k) {
        h_re[k] = 0.5 * (averaged_re[k] + transformed_re[k]);
        h_im[k] = 0.5 * (averaged_im[k] + transformed_im[k]);
    }

    double covariance_defect = 0.0;
    for (int32_t element = 0; element < group->n_elements; ++element) {
        const double *op_re = group->matrix_re + (size_t)element * 16u;
        const double *op_im = group->matrix_im + (size_t)element * 16u;
        complex4_dagger(op_re, op_im, dagger_re, dagger_im);
        complex4_product(op_re, op_im, h_re, h_im, left_re, left_im);
        complex4_product(left_re, left_im, dagger_re, dagger_im, transformed_re, transformed_im);
        covariance_defect = fmax(covariance_defect, max_diff(h_re, transformed_re, 16u));
        covariance_defect = fmax(covariance_defect, max_diff(h_im, transformed_im, 16u));
    }
    complex4_dagger(time_re, time_im, dagger_re, dagger_im);
    for (size_t k = 0u; k < 16u; ++k) {
        conjugate_re[k] = h_re[k];
        conjugate_im[k] = -h_im[k];
    }
    complex4_product(time_re, time_im, conjugate_re, conjugate_im, left_re, left_im);
    complex4_product(left_re, left_im, dagger_re, dagger_im, transformed_re, transformed_im);
    covariance_defect = fmax(covariance_defect, max_diff(h_re, transformed_re, 16u));
    covariance_defect = fmax(covariance_defect, max_diff(h_im, transformed_im, 16u));
    if (!isfinite(covariance_defect) || covariance_defect > 1e-10) return 1;

    double eigenvalues[4], eigen_re[16], eigen_im[16];
    if (aim_hermitian_eig(4, h_re, h_im, eigenvalues, eigen_re, eigen_im) != AIM_OK) return 1;
    const double scale = fmax(1.0, fmax(fabs(eigenvalues[0]), fabs(eigenvalues[3])));
    if (fabs(eigenvalues[1] - eigenvalues[0]) > 1e-10 * scale ||
        fabs(eigenvalues[3] - eigenvalues[2]) > 1e-10 * scale) return 1;
    *copy_gap_out = eigenvalues[2] - eigenvalues[1];
    return isfinite(*copy_gap_out) && *copy_gap_out > 1e-8 * scale ? 0 : 1;
}

static int test_named_kr_corepresentation_solver(
    const aim_sym_double_group *group, const aim_sym_rep *rep,
    const int32_t *time_reverse_partner, const double *time_reverse_phase_re,
    const double *time_reverse_phase_im, int32_t irrep)
{
    const int32_t dimension = aim_sym_rep_irrep_dim(rep, irrep);
    const int32_t schur = aim_sym_rep_irrep_schur_dim(rep, irrep);
    const int32_t state_count = corepresentation_state_count(dimension, schur, -1);
    if (state_count < 2 || (state_count & 1) != 0) return 1;
    char fingerprint[AIM_SYM_REP_FINGERPRINT_CAP];
    char token[AIM_SYM_REP_IDENTITY_CAP];
    int32_t identity_dimension = 0, partner_count = 0;
    if (aim_sym_rep_identity(rep, irrep, fingerprint, sizeof(fingerprint), token, sizeof(token),
            &identity_dimension, &partner_count) != AIM_OK || identity_dimension != dimension ||
        partner_count != dimension) return 1;
    char double_group[32];
    const int group_chars = snprintf(double_group, sizeof(double_group), "AIM-double:%s", "C3v");
    if (group_chars < 0 || (size_t)group_chars >= sizeof(double_group)) return 1;
    const aim_kr_gasscf_corepresentation_request request = {
        .has_bundle_id = 0,
        .bundle_id = -1,
        .double_group = double_group,
        .symmetry_fingerprint = fingerprint,
        .corepresentation = token,
        .real_irrep_dimension = dimension,
        .schur_dimension = schur,
        .central_character = -1,
        .time_reversal_square = -1,
        .state_count = state_count,
        .multiplet_ordinal = 0,
        .raw_weight = 1.0
    };
    aim_gasscf_ensemble_spec *states = NULL;
    if (aim_kr_gasscf_corepresentation_spec_create(1u, &request, &states) != AIM_OK || !states) return 1;
    const aim_kr_gasscf_corepresentation_request inconsistent = {
        .has_bundle_id = 0,
        .bundle_id = -1,
        .double_group = double_group,
        .symmetry_fingerprint = fingerprint,
        .corepresentation = token,
        .real_irrep_dimension = dimension,
        .schur_dimension = schur,
        .central_character = 1,
        .time_reversal_square = -1,
        .state_count = state_count,
        .multiplet_ordinal = 0,
        .raw_weight = 1.0
    };
    aim_gasscf_ensemble_spec *rejected_states = NULL;
    const int32_t mismatch_status = aim_kr_gasscf_corepresentation_spec_create(
        1u, &inconsistent, &rejected_states);
    aim_gasscf_ensemble_spec_destroy(rejected_states);
    if (mismatch_status == AIM_OK || rejected_states != NULL) {
        aim_gasscf_ensemble_spec_destroy(states);
        return 1;
    }

    int32_t pair_first[2], pair_second[2], pair_space[2] = {0, 0};
    int32_t pair = 0;
    for (int32_t p = 0; p < 4; ++p) {
        const int32_t q = time_reverse_partner[p];
        if (q < 0 || q >= 4 || time_reverse_partner[q] != p || q == p) {
            aim_gasscf_ensemble_spec_destroy(states);
            return 1;
        }
        if (q > p) {
            if (pair >= 2) { aim_gasscf_ensemble_spec_destroy(states); return 1; }
            pair_first[pair] = p;
            pair_second[pair] = q;
            ++pair;
        }
    }
    if (pair != 2) { aim_gasscf_ensemble_spec_destroy(states); return 1; }
    double time_re[16] = {0.0}, time_im[16] = {0.0};
    for (int32_t col = 0; col < 4; ++col) {
        const int32_t row = time_reverse_partner[col];
        if (row < 0 || row >= 4) { aim_gasscf_ensemble_spec_destroy(states); return 1; }
        const size_t ix = (size_t)row * 4u + (size_t)col;
        time_re[ix] = time_reverse_phase_re[col];
        time_im[ix] = time_reverse_phase_im[col];
    }
    double h_re[16], h_im[16], copy_gap = 0.0;
    if (make_c3v_invariant_kramers_hamiltonian(group, time_re, time_im,
            h_re, h_im, &copy_gap) != 0 || !(copy_gap > 1e-8)) {
        aim_gasscf_ensemble_spec_destroy(states);
        return 1;
    }
    const double g_re[256] = {0.0}, g_im[256] = {0.0};
    double weights[4] = {0.0};
    for (int32_t root = 0; root < state_count; ++root) weights[root] = 1.0 / (double)state_count;
    const int32_t first_root[1] = {0}, corep_irrep[1] = {irrep}, bundle_roots[1] = {state_count};
    const int64_t ordinal[1] = {0};
    aim_gasscf_kr_operator_spec spec;
    memset(&spec, 0, sizeof(spec));
    spec.n_electrons = 1;
    spec.n_gas = 1;
    spec.gas_norb[0] = 2;
    spec.cum_min[0] = 1;
    spec.cum_max[0] = 1;
    spec.n_states = state_count;
    spec.max_determinants = 8;
    spec.max_iterations = 4;
    spec.max_backtracks = 4;
    spec.grad_tolerance = 1e-9;
    spec.residual_tolerance = 1e-9;
    spec.degeneracy_tolerance = 1e-9;
    spec.numerical_tolerance = 1e-10;
    spec.initial_trust_radius = 0.1;
    spec.n_corepresentations = 1;
    spec.corepresentation_rep = rep;
    spec.corepresentation_irrep = corep_irrep;
    spec.corepresentation_first_root = first_root;
    spec.corepresentation_state_count = bundle_roots;
    spec.corepresentation_ordinal = ordinal;
    uint64_t determinants[8] = {0};
    double orbital_re[16] = {0.0}, orbital_im[16] = {0.0};
    double ci_re[8 * 4] = {0.0}, ci_im[8 * 4] = {0.0};
    int32_t root_partner[4] = {-1, -1, -1, -1};
    double root_phase_re[4] = {0.0}, root_phase_im[4] = {0.0};
    const aim_gasscf_kr_group_action action = {
        group->n_elements, group->product, group->matrix_re, group->matrix_im
    };
    aim_gasscf_kr_operator_report report;
    const int32_t solve_rc = aim_gasscf_kr_solve_operator_group(
        AIM_KR_GASSCF_DC, 1, 4, 1, 1, 1e-12, 1e-10, 0.0, 4,
        time_reverse_partner, time_reverse_phase_re, time_reverse_phase_im,
        2, pair_first, pair_second, pair_space, &action, h_re, h_im, g_re, g_im,
        &spec, weights, determinants, orbital_re, orbital_im, ci_re, ci_im,
        root_partner, root_phase_re, root_phase_im, &report);
    if (solve_rc != AIM_OK || !report.converged || report.n_determinants != 4 ||
        report.n_group_elements != group->n_elements || report.n_states != state_count ||
        report.ci_stiefel_residual_norm > 1e-9) {
        aim_gasscf_ensemble_spec_destroy(states);
        return 1;
    }
    for (int32_t root = 0; root < state_count; ++root)
        if (root_partner[root] < 0 || root_partner[root] >= state_count) {
            aim_gasscf_ensemble_spec_destroy(states);
            return 1;
        }
    spec.corepresentation_state_count = bundle_roots;
    int32_t wrong_count[1] = {state_count + 1};
    spec.corepresentation_state_count = wrong_count;
    const int32_t mismatch_solve_rc = aim_gasscf_kr_solve_operator_group(
        AIM_KR_GASSCF_DC, 1, 4, 1, 1, 1e-12, 1e-10, 0.0, 4,
        time_reverse_partner, time_reverse_phase_re, time_reverse_phase_im,
        2, pair_first, pair_second, pair_space, &action, h_re, h_im, g_re, g_im,
        &spec, weights, determinants, orbital_re, orbital_im, ci_re, ci_im,
        root_partner, root_phase_re, root_phase_im, &report);
    aim_gasscf_ensemble_spec_destroy(states);
    return mismatch_solve_rc == AIM_ERR_UNSUPPORTED ? 0 : 1;
}

static int test_c2_lift(void)
{
    const double E[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1};
    const double C2[9] = {-1, 0, 0, 0, -1, 0, 0, 0, 1};
    aim_sym_group spatial;
    memset(&spatial, 0, sizeof(spatial));
    spatial.n_ops = 2;
    spatial.ops = (aim_sym_op *)calloc(2u, sizeof(*spatial.ops));
    if (!spatial.ops) return 1;
    memcpy(spatial.ops[0].R, E, sizeof(E));
    memcpy(spatial.ops[1].R, C2, sizeof(C2));
    spatial.ops[0].det = spatial.ops[1].det = 1.0;
    spatial.ops[0].is_identity = 1;
    aim_sym_double_group group;
    const int32_t rc = aim_sym_double_group_build(&spatial, &group);
    if (rc != AIM_OK) { aim_sym_group_free(&spatial); return 1; }
    const int32_t c2 = 2;
    const int ok = group.n_elements == 4 &&
        group.product[(size_t)c2 * (size_t)group.n_elements + (size_t)c2] == group.central_element;
    aim_sym_double_group_destroy(&group);
    aim_sym_group_free(&spatial);
    return ok ? 0 : 1;
}

int main(void)
{
    CHECK(test_oh_real_irrep_catalog() == 0,
          "Oh double group has all 16 real irreps with expected Schur dimensions and complete character coverage");
    CHECK(test_ih_double_group_catalog() == 0,
          "Ih double group has all 18 real irreps, both central sheets and complete character coverage");
    CHECK(test_c2_lift() == 0, "a twofold rotation does not square to the central -I");
    aim_sym_group spatial;
    CHECK(make_c3v(&spatial) == 0, "allocate C3v operations");
    aim_sym_double_group group;
    CHECK(aim_sym_double_group_build(&spatial, &group) == AIM_OK, "build the C3v double group");
    aim_sym_rep *double_rep = NULL;
    CHECK(aim_sym_double_group_real_irreps(&group, 1e-10, &double_rep) == AIM_OK && double_rep != NULL,
          "generate the complete real irreps of the faithful realified C3v spinor action");
    CHECK(group.n_spatial == 6 && group.n_elements == 12 && group.central_element == 1,
          "C3v double group size or central element is wrong");
    const int32_t n = group.n_elements;
    CHECK(group.product[1] == group.central_element &&
          group.product[(size_t)group.central_element * (size_t)n + (size_t)group.central_element] == 0,
          "the central sign does not square to the identity");
    for (int32_t a = 0; a < n; ++a) {
        CHECK(group.inverse[a] >= 0, "element %d has no inverse", (int)a);
        for (int32_t b = 0; b < n; ++b) {
            const int32_t ab = group.product[(size_t)a * (size_t)n + (size_t)b];
            CHECK(ab >= 0 && ab < n, "the multiplication table is not closed");
            for (int32_t c = 0; c < n; ++c) {
                const int32_t left = group.product[(size_t)ab * (size_t)n + (size_t)c];
                const int32_t bc = group.product[(size_t)b * (size_t)n + (size_t)c];
                const int32_t right = group.product[(size_t)a * (size_t)n + (size_t)bc];
                CHECK(left == right, "the double-group table is not associative at (%d,%d,%d)", (int)a, (int)b, (int)c);
            }
        }
    }

    /* A C3 generator cubed reaches the nontrivial central sheet. A mirror's proper part is a C2 spin rotation, so the
     * complete four-component mirror matrix also squares to the central -I. */
    const int32_t c3 = 2;
    const int32_t c3_sq = group.product[(size_t)c3 * (size_t)n + (size_t)c3];
    CHECK(group.product[(size_t)c3_sq * (size_t)n + (size_t)c3] == group.central_element,
          "a 2pi spin rotation did not produce the central sign");
    const int32_t mirror = 2 * 3;
    CHECK(group.product[(size_t)mirror * (size_t)n + (size_t)mirror] == group.central_element,
          "the mirror's proper C2 spin lift does not square to -I");

    double max_unitary = 0.0, max_rep = 0.0;
    for (int32_t a = 0; a < n; ++a) {
        double ar[16], ai[16], ad[16], aid[16], p[16], pi[16];
        CHECK(aim_sym_double_group_matrix(&group, a, ar, ai) == AIM_OK, "get element matrix");
        complex4_dagger(ar, ai, ad, aid);
        complex4_product(ad, aid, ar, ai, p, pi);
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) {
                const size_t ij = (size_t)i * 4u + (size_t)j;
                max_unitary = fmax(max_unitary, fabs(p[ij] - (i == j ? 1.0 : 0.0)));
                max_unitary = fmax(max_unitary, fabs(pi[ij]));
            }
        for (int32_t b = 0; b < n; ++b) {
            double br[16], bi[16], qr[16], qi[16], rr[16], ri[16];
            const int32_t ab = group.product[(size_t)a * (size_t)n + (size_t)b];
            CHECK(aim_sym_double_group_matrix(&group, b, br, bi) == AIM_OK &&
                  aim_sym_double_group_matrix(&group, ab, qr, qi) == AIM_OK, "get product matrices");
            complex4_product(ar, ai, br, bi, rr, ri);
            max_rep = fmax(max_rep, max_diff(rr, qr, 16u));
            max_rep = fmax(max_rep, max_diff(ri, qi, 16u));
        }
    }
    CHECK(max_unitary < 1e-13, "4c representation is not unitary: %.3e", max_unitary);
    CHECK(max_rep < 1e-13, "4c matrices do not represent the group table: %.3e", max_rep);

    /* Conjugation by a unitary group matrix preserves a complex Hermitian 1-RDM. */
    double drho[16] = {1.0, 0.2, 0.1, 0.0,
                       0.2, 0.8, 0.0, 0.0,
                       0.1, 0.0, 0.6, 0.15,
                       0.0, 0.0, 0.15, 0.4};
    double irho[16] = {0.0, 0.3, -0.2, 0.0,
                      -0.3, 0.0, 0.0, 0.1,
                       0.2, 0.0, 0.0, -0.25,
                       0.0, -0.1, 0.25, 0.0};
    for (int32_t a = 0; a < n; ++a) {
        double ur[16], ui[16], ud[16], uid[16], tmp[16], itmp[16], rho_out[16], irho_out[16];
        CHECK(aim_sym_double_group_matrix(&group, a, ur, ui) == AIM_OK, "get density transform matrix");
        complex4_dagger(ur, ui, ud, uid);
        complex4_product(ur, ui, drho, irho, tmp, itmp);
        complex4_product(tmp, itmp, ud, uid, rho_out, irho_out);
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) {
                const size_t ij = (size_t)i * 4u + (size_t)j;
                const size_t ji = (size_t)j * 4u + (size_t)i;
                CHECK(fabs(rho_out[ij] - rho_out[ji]) < 1e-13 && fabs(irho_out[ij] + irho_out[ji]) < 1e-13,
                      "unitary action did not preserve Hermiticity");
            }
    }
    for (int i = 0; i < 4; ++i) {
        const size_t ii = (size_t)i * 4u + (size_t)i;
        CHECK(group.matrix_re[(size_t)group.central_element * 16u + ii] == -1.0 &&
              group.matrix_im[(size_t)group.central_element * 16u + ii] == 0.0, "central element is not -I");
    }
    {
        const int32_t occ3[3] = {0, 1, 2}, occ4[4] = {0, 1, 2, 3};
        double phase_re = 0.0, phase_im = 0.0, det_residual = INFINITY;
        const double *cr = group.matrix_re + (size_t)group.central_element * 16u;
        const double *ci = group.matrix_im + (size_t)group.central_element * 16u;
        CHECK(aim_sym_determinant_action(4, cr, ci, 3, occ3, 1e-13, &phase_re, &phase_im, &det_residual) == AIM_OK &&
              fabs(phase_re + 1.0) < 1e-13 && fabs(phase_im) < 1e-13 && det_residual < 1e-13,
              "the central element does not act by (-1)^N on an odd determinant");
        CHECK(aim_sym_determinant_action(4, cr, ci, 4, occ4, 1e-13, &phase_re, &phase_im, &det_residual) == AIM_OK &&
              fabs(phase_re - 1.0) < 1e-13 && fabs(phase_im) < 1e-13,
              "the central element does not act by (+1) on an even determinant");
    }
    {
        const int32_t occ1[1] = {0};
        double phase_re = 0.0, phase_im = 0.0, det_residual = 0.0;
        const double *mr = group.matrix_re + (size_t)mirror * 16u;
        const double *mi = group.matrix_im + (size_t)mirror * 16u;
        CHECK(aim_sym_determinant_action(4, mr, mi, 1, occ1, 1e-12, &phase_re, &phase_im, &det_residual) ==
                  AIM_ERR_UNSUPPORTED && det_residual > 0.9,
              "a spin-polarized determinant was assigned a phase when the mirror mixes its occupied spinor");
    }

    /* Time reversal is a distinct antiunitary map. Check T^2 = -I and T D* T^-1 = D for every spatial spin action. */
    double tr[16], ti[16], td[16], tid[16], t2r[16], t2i[16];
    CHECK(aim_sym_time_reversal_spinor(tr, ti) == AIM_OK, "make antiunitary time reversal");
    complex4_product(tr, ti, tr, ti, t2r, t2i);
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) {
            const size_t ij = (size_t)i * 4u + (size_t)j;
            CHECK(fabs(t2r[ij] - (i == j ? -1.0 : 0.0)) < 1e-15 && fabs(t2i[ij]) < 1e-15,
                  "time reversal does not square to -I");
        }
    complex4_dagger(tr, ti, td, tid);
    for (int32_t a = 0; a < n; ++a) {
        double ar[16], ai[16], aci[16], x[16], xi[16], yr[16], yi[16];
        CHECK(aim_sym_double_group_matrix(&group, a, ar, ai) == AIM_OK, "get time-reversal test matrix");
        for (int i = 0; i < 16; ++i) aci[i] = -ai[i];
        complex4_product(tr, ti, ar, aci, x, xi);
        complex4_product(x, xi, td, tid, yr, yi);
        CHECK(max_diff(yr, ar, 16u) < 1e-13 && max_diff(yi, ai, 16u) < 1e-13,
              "time reversal does not commute antiunitarily with element %d", (int)a);
    }

    /* On the one-electron four-spinor determinant space, generated double-group
     * character projectors must be exact complex orthogonal projectors and
     * commute with the actual antiunitary T map. An odd-electron projected
     * vector and its time reverse form an orthogonal Kramers pair. */
    int32_t determinant_partner[4];
    double determinant_phase_re[4], determinant_phase_im[4];
    for (int32_t col = 0; col < 4; ++col) {
        int32_t found = -1;
        for (int32_t row = 0; row < 4; ++row) {
            const double value = hypot(tr[(size_t)row * 4u + (size_t)col],
                                       ti[(size_t)row * 4u + (size_t)col]);
            if (value > 1e-12) {
                CHECK(found < 0 && fabs(value - 1.0) < 1e-13,
                      "time reversal basis map is not a unit-modulus permutation");
                found = row;
                determinant_phase_re[col] = tr[(size_t)row * 4u + (size_t)col];
                determinant_phase_im[col] = ti[(size_t)row * 4u + (size_t)col];
            }
        }
        CHECK(found >= 0, "time reversal has no determinant image");
        determinant_partner[col] = found;
    }
    const double vector_re[4] = {0.2, -0.3, 0.5, 0.1};
    const double vector_im[4] = {-0.1, 0.4, 0.15, -0.25};
    int32_t kramers_projector_count = 0;
    int32_t selected_corep_irrep = -1;
    int32_t selected_corep_multiplicity = 0;
    for (int32_t irrep = 0; irrep < aim_sym_rep_n_irrep(double_rep); ++irrep) {
        double central_character = 0.0;
        CHECK(aim_sym_rep_character(double_rep, irrep, group.central_element, &central_character) == AIM_OK,
              "read central character of generated double-group irrep");
        if (central_character > -0.5 * (double)aim_sym_rep_irrep_dim(double_rep, irrep)) continue;
        const int32_t state_count = corepresentation_state_count(
            aim_sym_rep_irrep_dim(double_rep, irrep), aim_sym_rep_irrep_schur_dim(double_rep, irrep), -1);
        double projected_re[4], projected_im[4], repeated_re[4], repeated_im[4];
        int32_t projector_rank = 0;
        double projector_defect = INFINITY;
        const int32_t projector_rc = aim_gasscf_kr_group_irrep_projector_apply(
            double_rep, irrep, 4, group.product, group.matrix_re, group.matrix_im,
            -1, determinant_partner, determinant_phase_re, determinant_phase_im, 1,
            vector_re, vector_im, projected_re, projected_im, &projector_rank, 1e-10, &projector_defect);
        if (getenv("AIM_KR_DEBUG_COREP"))
            fprintf(stderr, "C3v corep probe: irrep=%d dimension=%d Schur=%d central=%.0f T2=-1 "
                "state_count=%d projector_status=%d projector_rank=%d defect=%.3e\n",
                (int)irrep, (int)aim_sym_rep_irrep_dim(double_rep, irrep),
                (int)aim_sym_rep_irrep_schur_dim(double_rep, irrep), central_character,
                (int)state_count, (int)projector_rc, (int)projector_rank, projector_defect);
        if (projector_rc == AIM_ERR_UNSUPPORTED) {
            CHECK(projector_rank == 0, "a present spinorial irrep failed its time-reversal/corepresentation certificate");
            continue; /* This spinor representation need not contain every generated irrep. */
        }
        CHECK(projector_rc == AIM_OK && projector_rank > 0 && (projector_rank & 1) == 0 &&
              projector_defect < 1e-8,
              "generated spinor irrep projector is Hermitian, idempotent and Kramers closed (rank %d, %.3e)",
              (int)projector_rank, projector_defect);
        if (selected_corep_irrep < 0 && state_count > 0 && projector_rank >= state_count &&
            (projector_rank % state_count) == 0) {
            selected_corep_irrep = irrep;
            selected_corep_multiplicity = projector_rank / state_count;
        }
        CHECK(aim_gasscf_kr_group_irrep_projector_apply(
            double_rep, irrep, 4, group.product, group.matrix_re, group.matrix_im,
            -1, determinant_partner, determinant_phase_re, determinant_phase_im, 1,
            projected_re, projected_im, repeated_re, repeated_im, &projector_rank, 1e-10, &projector_defect) == AIM_OK,
              "apply generated corepresentation projector twice");
        CHECK(max_diff(projected_re, repeated_re, 4u) < 1e-10 &&
              max_diff(projected_im, repeated_im, 4u) < 1e-10,
              "double-group corepresentation projector is idempotent");
        double time_re[4] = {0.0}, time_im[4] = {0.0};
        for (int32_t det = 0; det < 4; ++det) {
            const int32_t partner = determinant_partner[det];
            time_re[partner] = determinant_phase_re[det] * projected_re[det] +
                               determinant_phase_im[det] * projected_im[det];
            time_im[partner] = determinant_phase_im[det] * projected_re[det] -
                               determinant_phase_re[det] * projected_im[det];
        }
        double paired_re[4], paired_im[4];
        CHECK(aim_gasscf_kr_group_irrep_projector_apply(
            double_rep, irrep, 4, group.product, group.matrix_re, group.matrix_im,
            -1, determinant_partner, determinant_phase_re, determinant_phase_im, 1,
            time_re, time_im, paired_re, paired_im, &projector_rank, 1e-10, &projector_defect) == AIM_OK,
              "projected state’s exact Kramers partner remains in the same generated corepresentation");
        CHECK(max_diff(time_re, paired_re, 4u) < 1e-10 && max_diff(time_im, paired_im, 4u) < 1e-10,
              "Kramers partner is not discarded by the double-group sector projector");
        double overlap_re = 0.0, overlap_im = 0.0;
        for (int32_t det = 0; det < 4; ++det) {
            overlap_re += projected_re[det] * time_re[det] + projected_im[det] * time_im[det];
            overlap_im += projected_re[det] * time_im[det] - projected_im[det] * time_re[det];
        }
        CHECK(hypot(overlap_re, overlap_im) < 1e-10,
              "odd-electron time reversal makes an orthogonal Kramers partner");
        ++kramers_projector_count;
    }
    CHECK(kramers_projector_count > 0,
          "the generated C3v double-group spinor action contains a certified Kramers corepresentation block");
    CHECK(selected_corep_irrep >= 0 && selected_corep_multiplicity == 2,
          "the positive one-electron spinor span contains two exact copies that the invariant Hamiltonian can split");
    CHECK(test_named_kr_corepresentation_solver(&group, double_rep, determinant_partner,
              determinant_phase_re, determinant_phase_im, selected_corep_irrep) == 0,
          "a named exact double-group corepresentation enters the coupled KR solver and inconsistent T/parity identity refuses");

    printf("C3v double group: 12 elements, central sign and C2 lift verified; unitary %.1e, product %.1e, T^2=-I\n",
           max_unitary, max_rep);
    aim_sym_rep_destroy(double_rep);
    aim_sym_double_group_destroy(&group);
    aim_sym_group_free(&spatial);
    return 0;
}
