/*
 * aim_h5_native_mra.c — Native real 3D reconstructed multiwavelet density reader
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_h5_internal.h"
#include "aim_h5_native_mra_internal.h"

#include <fenv.h>
#include <float.h>

#define AIM_NATIVE_MRA_MAX_ORDER 30
#define AIM_NATIVE_MRA_BC_FREE 2

typedef struct aim_native_mra_node {
    int64_t key[4];
    size_t original_index;
    size_t coefficient_row;
    uint8_t has_children;
    uint8_t has_coefficients;
} aim_native_mra_node;

struct aim_native_mra_density {
    int64_t state_id;
    int32_t basis_order;
    int32_t n_centers;
    int64_t n_nodes_i64;
    int64_t n_coeff_nodes_i64;
    size_t n_nodes;
    size_t n_coeff_nodes;
    size_t coeff_block_size;
    double mra_threshold;
    double cell[6];
    int32_t boundary_codes[6];
    double *center_xyz;
    aim_native_mra_node *nodes;
    double *coefficients;
    int32_t orbitals_in_file;
    int64_t orbital_count_in_file;
};

static void aim_native_mra_free_members(aim_native_mra_density *density)
{
    if (!density) return;
    free(density->center_xyz);
    free(density->nodes);
    free(density->coefficients);
    density->center_xyz = NULL;
    density->nodes = NULL;
    density->coefficients = NULL;
}

void aim_native_mra_density_destroy(aim_native_mra_density *density)
{
    if (!density) return;
    aim_native_mra_free_members(density);
    free(density);
}

int32_t aim_native_mra_density_get_info(
    const aim_native_mra_density *density,
    aim_native_mra_density_info *info_out)
{
    if (!density || !info_out) return AIM_ERR_ARG;
    memset(info_out, 0, sizeof(*info_out));
    info_out->state_id = density->state_id;
    info_out->basis_order = density->basis_order;
    info_out->n_centers = density->n_centers;
    info_out->n_nodes = density->n_nodes_i64;
    info_out->n_coeff_nodes = density->n_coeff_nodes_i64;
    info_out->mra_threshold = density->mra_threshold;
    info_out->native_orbitals_in_file = density->orbitals_in_file;
    info_out->native_orbital_count_in_file = density->orbital_count_in_file;
    info_out->pair_density_available = 0;
    info_out->integrals_available = 0;
    info_out->bie_available = 0;
    memcpy(info_out->cell_bohr, density->cell, sizeof(info_out->cell_bohr));
    memcpy(info_out->boundary_condition_codes, density->boundary_codes, sizeof(info_out->boundary_condition_codes));
    return AIM_OK;
}

#ifdef AIM_HAVE_HDF5
static int aim_native_mra_node_compare(const void *left, const void *right)
{
    const aim_native_mra_node *a = (const aim_native_mra_node *)left;
    const aim_native_mra_node *b = (const aim_native_mra_node *)right;
    for (int d = 0; d < 4; ++d) {
        if (a->key[d] < b->key[d]) return -1;
        if (a->key[d] > b->key[d]) return 1;
    }
    return 0;
}
#endif

static size_t aim_native_mra_find_node(
    const aim_native_mra_density *density,
    int64_t level,
    int64_t tx,
    int64_t ty,
    int64_t tz)
{
    size_t lo = 0u;
    size_t hi = density->n_nodes;
    const int64_t key[4] = {level, tx, ty, tz};
    while (lo < hi) {
        const size_t mid = lo + (hi - lo) / 2u;
        int cmp = 0;
        for (int d = 0; d < 4; ++d) {
            if (density->nodes[mid].key[d] < key[d]) { cmp = -1; break; }
            if (density->nodes[mid].key[d] > key[d]) { cmp = 1; break; }
        }
        if (cmp < 0) lo = mid + 1u;
        else if (cmp > 0) hi = mid;
        else return mid;
    }
    return SIZE_MAX;
}

static void aim_native_mra_legendre(
    int32_t order,
    double z,
    double value[AIM_NATIVE_MRA_MAX_ORDER],
    double deriv[AIM_NATIVE_MRA_MAX_ORDER],
    double second[AIM_NATIVE_MRA_MAX_ORDER])
{
    value[0] = 1.0;
    deriv[0] = 0.0;
    second[0] = 0.0;
    if (order > 1) {
        value[1] = z;
        deriv[1] = 1.0;
        second[1] = 0.0;
    }
    for (int32_t n = 1; n + 1 < order; ++n) {
        const double nd = (double)n;
        const double den = nd + 1.0;
        const double a = 2.0 * nd + 1.0;
        value[n + 1] = (a * z * value[n] - nd * value[n - 1]) / den;
        deriv[n + 1] = (a * (value[n] + z * deriv[n]) - nd * deriv[n - 1]) / den;
        second[n + 1] = (a * (2.0 * deriv[n] + z * second[n]) - nd * second[n - 1]) / den;
    }
    for (int32_t n = 0; n < order; ++n) {
        const double normalization = sqrt(2.0 * (double)n + 1.0);
        value[n] *= normalization;
        deriv[n] *= normalization;
        second[n] *= normalization;
    }
}

static int32_t aim_native_mra_eval_leaf(
    const aim_native_mra_density *density,
    const aim_native_mra_node *leaf,
    const double normalized[3],
    int32_t deriv_order,
    aim_native_mra_incident_leaf_jet *jet)
{
    if (!density || !leaf || !normalized || !jet) return AIM_ERR_ARG;
    if (!leaf->has_coefficients || leaf->coefficient_row >= density->n_coeff_nodes) return AIM_ERR_PARSE;
    const int64_t level = leaf->key[0];
    if (level < 0 || level > 52 || density->basis_order < 1 || density->basis_order > AIM_NATIVE_MRA_MAX_ORDER)
        return AIM_ERR_PARSE;
    const double cell_scale = ldexp(1.0, (int)level);
    double basis[3][AIM_NATIVE_MRA_MAX_ORDER];
    double dbasis[3][AIM_NATIVE_MRA_MAX_ORDER];
    double d2basis[3][AIM_NATIVE_MRA_MAX_ORDER];
    for (int d = 0; d < 3; ++d) {
        double u = normalized[d] * cell_scale - (double)leaf->key[d + 1];
        if (u < 0.0 && u >= -64.0 * DBL_EPSILON) u = 0.0;
        if (u > 1.0 && u <= 1.0 + 64.0 * DBL_EPSILON) u = 1.0;
        if (u < 0.0 || u > 1.0) return AIM_ERR_RANGE;
        const double z = 2.0 * u - 1.0;
        const double width = density->cell[2 * d + 1] - density->cell[2 * d];
        const double dz_dx = 2.0 * cell_scale / width;
        const double scale_factor = sqrt(cell_scale / width);
        double p[AIM_NATIVE_MRA_MAX_ORDER];
        double dp[AIM_NATIVE_MRA_MAX_ORDER];
        double ddp[AIM_NATIVE_MRA_MAX_ORDER];
        aim_native_mra_legendre(density->basis_order, z, p, dp, ddp);
        for (int32_t n = 0; n < density->basis_order; ++n) {
            basis[d][n] = scale_factor * p[n];
            dbasis[d][n] = scale_factor * dp[n] * dz_dx;
            d2basis[d][n] = scale_factor * ddp[n] * dz_dx * dz_dx;
        }
    }

    double rho = 0.0;
    double grad[3] = {0.0, 0.0, 0.0};
    double hess[9] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    const double *coeff = density->coefficients + leaf->coefficient_row * density->coeff_block_size;
    const int32_t k = density->basis_order;
    for (int32_t ix = 0; ix < k; ++ix) {
        for (int32_t iy = 0; iy < k; ++iy) {
            for (int32_t iz = 0; iz < k; ++iz) {
                const double c = coeff[((size_t)ix * (size_t)k + (size_t)iy) * (size_t)k + (size_t)iz];
                const double bx = basis[0][ix];
                const double by = basis[1][iy];
                const double bz = basis[2][iz];
                rho += c * bx * by * bz;
                if (deriv_order >= 1) {
                    grad[0] += c * dbasis[0][ix] * by * bz;
                    grad[1] += c * bx * dbasis[1][iy] * bz;
                    grad[2] += c * bx * by * dbasis[2][iz];
                }
                if (deriv_order >= 2) {
                    hess[0] += c * d2basis[0][ix] * by * bz;
                    hess[4] += c * bx * d2basis[1][iy] * bz;
                    hess[8] += c * bx * by * d2basis[2][iz];
                    hess[1] += c * dbasis[0][ix] * dbasis[1][iy] * bz;
                    hess[2] += c * dbasis[0][ix] * by * dbasis[2][iz];
                    hess[5] += c * bx * dbasis[1][iy] * dbasis[2][iz];
                }
            }
        }
    }
    hess[3] = hess[1];
    hess[6] = hess[2];
    hess[7] = hess[5];
    if (!isfinite(rho) || (deriv_order >= 1 && (!isfinite(grad[0]) || !isfinite(grad[1]) || !isfinite(grad[2]))) ||
        (deriv_order >= 2 && (!isfinite(hess[0]) || !isfinite(hess[1]) || !isfinite(hess[2]) ||
                              !isfinite(hess[3]) || !isfinite(hess[4]) || !isfinite(hess[5]) ||
                              !isfinite(hess[6]) || !isfinite(hess[7]) || !isfinite(hess[8])))) return AIM_ERR_RANGE;
    memset(jet, 0, sizeof(*jet));
    memcpy(jet->key, leaf->key, sizeof(jet->key));
    jet->rho = rho;
    if (deriv_order >= 1) memcpy(jet->grad, grad, sizeof(jet->grad));
    if (deriv_order >= 2) memcpy(jet->hess, hess, sizeof(jet->hess));
    return AIM_OK;
}

#ifndef AIM_HOSTED_TU
int32_t aim_native_mra_density_incident_leaf_jets(
    const aim_native_mra_density *density,
    const double xyz_bohr[3],
    int32_t deriv_order,
    int32_t capacity,
    aim_native_mra_incident_leaf_jet *jets_out,
    int32_t *n_jets_out)
{
    if (n_jets_out) *n_jets_out = 0;
    if (!density || !xyz_bohr || !jets_out || !n_jets_out || capacity < 1 || deriv_order < 0 || deriv_order > 2)
        return AIM_ERR_ARG;

    double normalized[3];
    for (int d = 0; d < 3; ++d) {
        if (!isfinite(xyz_bohr[d])) return AIM_ERR_ARG;
        const double lo = density->cell[2 * d];
        const double hi = density->cell[2 * d + 1];
        if (xyz_bohr[d] < lo || xyz_bohr[d] > hi) return AIM_ERR_RANGE;
        normalized[d] = (xyz_bohr[d] - lo) / (hi - lo);
        if (normalized[d] < 0.0) normalized[d] = 0.0;
        if (normalized[d] > 1.0) normalized[d] = 1.0;
    }

    aim_native_mra_incident_leaf_jet found[AIM_NATIVE_MRA_MAX_INCIDENT_LEAVES];
    int32_t count = 0;
    for (size_t i = 0u; i < density->n_nodes; ++i) {
        const aim_native_mra_node *leaf = &density->nodes[i];
        if (!leaf->has_coefficients) continue;
        const int64_t level = leaf->key[0];
        if (level < 0 || level > 52) return AIM_ERR_PARSE;
        int8_t side[3] = {0, 0, 0};
        int contains = 1;
        for (int d = 0; d < 3; ++d) {
            const double scaled = ldexp(normalized[d], (int)level);
            const double lower = (double)leaf->key[d + 1];
            const double upper = lower + 1.0;
            if (scaled < lower || scaled > upper) {
                contains = 0;
                break;
            }
            if (scaled == lower) side[d] = 1;
            else if (scaled == upper) side[d] = -1;
        }
        if (!contains) continue;
        if (count >= AIM_NATIVE_MRA_MAX_INCIDENT_LEAVES) return AIM_ERR_PARSE;
        const int32_t rc = aim_native_mra_eval_leaf(density, leaf, normalized, deriv_order, &found[count]);
        if (rc != AIM_OK) return rc;
        memcpy(found[count].side, side, sizeof(side));
        ++count;
    }
    if (count < 1) return AIM_ERR_PARSE;
    *n_jets_out = count;
    if (count > capacity) return AIM_ERR_RANGE;
    memcpy(jets_out, found, (size_t)count * sizeof(*jets_out));
    return AIM_OK;
}
#endif

#ifndef AIM_HOSTED_TU
/* The stored coefficients are binary64. This private diagnostic uses outward intervals and is available only when the
 * implementation advertises IEC 60559 arithmetic and executes in round-to-nearest mode. The public point evaluator
 * does not depend on this preflight. */
typedef struct aim_native_mra_c2_interval {
    double lo;
    double hi;
} aim_native_mra_c2_interval;

enum { AIM_NATIVE_MRA_C2_MAX_LEVEL = 52 };

static const double aim_native_mra_c2_relative_tolerance = 1.0e-12;
static const double aim_native_mra_c2_absolute_roundoff_multiplier = 64.0;

static aim_native_mra_c2_interval aim_native_mra_c2_iv_zero(void)
{
    const aim_native_mra_c2_interval value = {0.0, 0.0};
    return value;
}

static aim_native_mra_c2_interval aim_native_mra_c2_iv_point(double value)
{
    const aim_native_mra_c2_interval result = {value, value};
    return result;
}

static int aim_native_mra_c2_iv_valid(aim_native_mra_c2_interval value)
{
    return isfinite(value.lo) && isfinite(value.hi) && value.lo <= value.hi;
}

static int aim_native_mra_c2_iv_add(
    aim_native_mra_c2_interval left,
    aim_native_mra_c2_interval right,
    aim_native_mra_c2_interval *result)
{
    if (!result || !aim_native_mra_c2_iv_valid(left) || !aim_native_mra_c2_iv_valid(right)) return 0;
    if (left.lo == 0.0 && left.hi == 0.0) { *result = right; return 1; }
    if (right.lo == 0.0 && right.hi == 0.0) { *result = left; return 1; }
    const double lo = left.lo + right.lo;
    const double hi = left.hi + right.hi;
    if (!isfinite(lo) || !isfinite(hi)) return 0;
    result->lo = nextafter(lo, -INFINITY);
    result->hi = nextafter(hi, INFINITY);
    return aim_native_mra_c2_iv_valid(*result);
}

static int aim_native_mra_c2_iv_neg(
    aim_native_mra_c2_interval value,
    aim_native_mra_c2_interval *result)
{
    if (!result || !aim_native_mra_c2_iv_valid(value)) return 0;
    result->lo = -value.hi;
    result->hi = -value.lo;
    return aim_native_mra_c2_iv_valid(*result);
}

static int aim_native_mra_c2_iv_sub(
    aim_native_mra_c2_interval left,
    aim_native_mra_c2_interval right,
    aim_native_mra_c2_interval *result)
{
    aim_native_mra_c2_interval negated;
    return aim_native_mra_c2_iv_neg(right, &negated) &&
           aim_native_mra_c2_iv_add(left, negated, result);
}

static int aim_native_mra_c2_iv_mul(
    aim_native_mra_c2_interval left,
    aim_native_mra_c2_interval right,
    aim_native_mra_c2_interval *result)
{
    if (!result || !aim_native_mra_c2_iv_valid(left) || !aim_native_mra_c2_iv_valid(right)) return 0;
    if ((left.lo == 0.0 && left.hi == 0.0) || (right.lo == 0.0 && right.hi == 0.0)) {
        *result = aim_native_mra_c2_iv_zero();
        return 1;
    }
    if (left.lo == 1.0 && left.hi == 1.0) { *result = right; return 1; }
    if (right.lo == 1.0 && right.hi == 1.0) { *result = left; return 1; }
    if (left.lo == -1.0 && left.hi == -1.0) return aim_native_mra_c2_iv_neg(right, result);
    if (right.lo == -1.0 && right.hi == -1.0) return aim_native_mra_c2_iv_neg(left, result);
    const double products[4] = {
        left.lo * right.lo, left.lo * right.hi, left.hi * right.lo, left.hi * right.hi
    };
    for (size_t i = 0u; i < 4u; ++i) if (!isfinite(products[i])) return 0;
    double minimum = products[0];
    double maximum = products[0];
    for (size_t i = 1u; i < 4u; ++i) {
        if (products[i] < minimum) minimum = products[i];
        if (products[i] > maximum) maximum = products[i];
    }
    result->lo = nextafter(minimum, -INFINITY);
    result->hi = nextafter(maximum, INFINITY);
    return aim_native_mra_c2_iv_valid(*result);
}

static int aim_native_mra_c2_iv_div_positive(
    aim_native_mra_c2_interval numerator,
    aim_native_mra_c2_interval denominator,
    aim_native_mra_c2_interval *result)
{
    if (!result || !aim_native_mra_c2_iv_valid(numerator) || !aim_native_mra_c2_iv_valid(denominator) ||
        !(denominator.lo > 0.0)) return 0;
    if (numerator.lo == 0.0 && numerator.hi == 0.0) {
        *result = aim_native_mra_c2_iv_zero();
        return 1;
    }
    const double inverse_lo = 1.0 / denominator.hi;
    const double inverse_hi = 1.0 / denominator.lo;
    if (!isfinite(inverse_lo) || !isfinite(inverse_hi)) return 0;
    const aim_native_mra_c2_interval inverse = {
        nextafter(inverse_lo, -INFINITY), nextafter(inverse_hi, INFINITY)
    };
    return aim_native_mra_c2_iv_valid(inverse) && aim_native_mra_c2_iv_mul(numerator, inverse, result);
}

static int aim_native_mra_c2_iv_sqrt(
    aim_native_mra_c2_interval value,
    aim_native_mra_c2_interval *result)
{
    if (!result || !aim_native_mra_c2_iv_valid(value) || value.hi < 0.0) return 0;
    if (value.hi == 0.0) {
        *result = aim_native_mra_c2_iv_zero();
        return 1;
    }
    const double lo = sqrt(value.lo > 0.0 ? value.lo : 0.0);
    const double hi = sqrt(value.hi);
    if (!isfinite(lo) || !isfinite(hi)) return 0;
    result->lo = value.lo > 0.0 ? nextafter(lo, -INFINITY) : 0.0;
    /* Two outward steps also cover a one-ulp libm square-root result. */
    result->hi = nextafter(nextafter(hi, INFINITY), INFINITY);
    return aim_native_mra_c2_iv_valid(*result);
}

static double aim_native_mra_c2_abs_max(aim_native_mra_c2_interval value)
{
    return fmax(fabs(value.lo), fabs(value.hi));
}

static double aim_native_mra_c2_abs_min(aim_native_mra_c2_interval value)
{
    if (value.lo <= 0.0 && value.hi >= 0.0) return 0.0;
    return fmin(fabs(value.lo), fabs(value.hi));
}

static int aim_native_mra_c2_nonnegative_sum_upper(double left, double right, double *sum_out)
{
    if (!sum_out || !isfinite(left) || !isfinite(right) || left < 0.0 || right < 0.0) return 0;
    /* Adding an exact zero to an existing upper bound is exact; preserve all-zero certificates. */
    if (left == 0.0) { *sum_out = right; return 1; }
    if (right == 0.0) { *sum_out = left; return 1; }
    const double sum = left + right;
    if (!isfinite(sum)) return 0;
    *sum_out = nextafter(sum, INFINITY);
    return isfinite(*sum_out);
}

static int aim_native_mra_c2_interval_supported(void)
{
#if (defined(__STDC_IEC_559__) && __STDC_IEC_559__) || \
    (defined(__STDC_IEC_60559_BFP__) && __STDC_IEC_60559_BFP__)
#if defined(DBL_HAS_SUBNORM) && DBL_HAS_SUBNORM == 1
    volatile double minimum_normal = DBL_MIN;
    volatile double one_half = 0.5;
    volatile double subnormal_probe = minimum_normal * one_half;
    volatile double subnormal_sum_probe = subnormal_probe + subnormal_probe;
    return FLT_RADIX == 2 && DBL_MANT_DIG == 53 && FLT_EVAL_METHOD == 0 &&
           subnormal_probe > 0.0 && subnormal_sum_probe == DBL_MIN && fegetround() == FE_TONEAREST;
#else
    return 0;
#endif
#else
    return 0;
#endif
}

static int64_t aim_native_mra_c2_derivative_coefficient(int32_t order, int32_t derivative, int32_t row, int32_t column)
{
    if (derivative == 0) return row == column ? INT64_C(1) : INT64_C(0);
    if (derivative == 1) {
        return row < column && ((column - row) & 1) != 0 ? (int64_t)(2 * row + 1) : INT64_C(0);
    }
    if (derivative == 2) {
        int64_t sum = 0;
        for (int32_t middle = 0; middle < order; ++middle) {
            if (row < middle && column > middle && ((middle - row) & 1) != 0 &&
                ((column - middle) & 1) != 0) sum += (int64_t)(2 * row + 1) * (int64_t)(2 * middle + 1);
        }
        return sum;
    }
    return INT64_C(0);
}

static int aim_native_mra_c2_affine_legendre(
    int32_t order,
    double alpha,
    double beta,
    aim_native_mra_c2_interval transform[AIM_NATIVE_MRA_MAX_ORDER][AIM_NATIVE_MRA_MAX_ORDER])
{
    if (order < 1 || order > AIM_NATIVE_MRA_MAX_ORDER || !isfinite(alpha) || !isfinite(beta)) return 0;
    for (int32_t row = 0; row < AIM_NATIVE_MRA_MAX_ORDER; ++row)
        for (int32_t column = 0; column < AIM_NATIVE_MRA_MAX_ORDER; ++column)
            transform[row][column] = aim_native_mra_c2_iv_zero();
    if (alpha == 0.0 && beta == 1.0) {
        for (int32_t mode = 0; mode < order; ++mode)
            transform[mode][mode] = aim_native_mra_c2_iv_point(1.0);
        return 1;
    }
    transform[0][0] = aim_native_mra_c2_iv_point(1.0);
    if (order == 1) return 1;
    transform[0][1] = aim_native_mra_c2_iv_point(alpha);
    transform[1][1] = aim_native_mra_c2_iv_point(beta);

    for (int32_t degree = 1; degree + 1 < order; ++degree) {
        aim_native_mra_c2_interval z_times[AIM_NATIVE_MRA_MAX_ORDER];
        for (int32_t row = 0; row < AIM_NATIVE_MRA_MAX_ORDER; ++row)
            z_times[row] = aim_native_mra_c2_iv_zero();
        for (int32_t source = 0; source <= degree; ++source) {
            aim_native_mra_c2_interval term;
            const double denominator = (double)(2 * source + 1);
            if (!aim_native_mra_c2_iv_div_positive(
                    aim_native_mra_c2_iv_point((double)(source + 1)),
                    aim_native_mra_c2_iv_point(denominator), &term) ||
                !aim_native_mra_c2_iv_mul(transform[source][degree], term, &term) ||
                !aim_native_mra_c2_iv_add(z_times[source + 1], term, &z_times[source + 1])) return 0;
            if (source > 0) {
                if (!aim_native_mra_c2_iv_div_positive(
                        aim_native_mra_c2_iv_point((double)source),
                        aim_native_mra_c2_iv_point(denominator), &term) ||
                    !aim_native_mra_c2_iv_mul(transform[source][degree], term, &term) ||
                    !aim_native_mra_c2_iv_add(z_times[source - 1], term, &z_times[source - 1])) return 0;
            }
        }
        for (int32_t row = 0; row <= degree + 1; ++row) {
            aim_native_mra_c2_interval alpha_part, beta_part, argument, scaled, previous, numerator;
            if (!aim_native_mra_c2_iv_mul(aim_native_mra_c2_iv_point(alpha), transform[row][degree], &alpha_part) ||
                !aim_native_mra_c2_iv_mul(aim_native_mra_c2_iv_point(beta), z_times[row], &beta_part) ||
                !aim_native_mra_c2_iv_add(alpha_part, beta_part, &argument) ||
                !aim_native_mra_c2_iv_mul(aim_native_mra_c2_iv_point((double)(2 * degree + 1)), argument, &scaled) ||
                !aim_native_mra_c2_iv_mul(aim_native_mra_c2_iv_point((double)degree),
                                          transform[row][degree - 1], &previous) ||
                !aim_native_mra_c2_iv_sub(scaled, previous, &numerator) ||
                !aim_native_mra_c2_iv_div_positive(numerator,
                                                   aim_native_mra_c2_iv_point((double)(degree + 1)),
                                                   &transform[row][degree + 1])) return 0;
        }
    }
    return 1;
}

static int aim_native_mra_c2_subpatch_map(
    const aim_native_mra_node *leaf,
    const aim_native_mra_node *patch,
    int32_t axis,
    double *alpha_out,
    double *beta_out)
{
    if (!leaf || !patch || !alpha_out || !beta_out || axis < 0 || axis > 2) return 0;
    const int64_t leaf_level = leaf->key[0];
    const int64_t patch_level = patch->key[0];
    if (leaf_level > patch_level) return 0;
    const int32_t difference = (int32_t)(patch_level - leaf_level);
    if (difference > AIM_NATIVE_MRA_C2_MAX_LEVEL) return 0;
    const int64_t factor = INT64_C(1) << difference;
    const int64_t coarse_key = leaf->key[axis + 1];
    const int64_t fine_key = patch->key[axis + 1];
    if (coarse_key > INT64_MAX / factor) return 0;
    const int64_t offset = fine_key - coarse_key * factor;
    if (offset < 0 || offset >= factor || offset > (INT64_MAX - 1) / 2) return 0;
    const int64_t numerator = 2 * offset + 1 - factor;
    const double denominator = (double)factor;
    *alpha_out = (double)numerator / denominator;
    *beta_out = 1.0 / denominator;
    return isfinite(*alpha_out) && isfinite(*beta_out) && *beta_out > 0.0;
}

static int aim_native_mra_c2_axis_scale(
    const aim_native_mra_density *density,
    const aim_native_mra_node *leaf,
    int32_t axis,
    int32_t derivative,
    aim_native_mra_c2_interval *scale_out)
{
    if (!density || !leaf || !scale_out || axis < 0 || axis > 2 || derivative < 0 || derivative > 2) return 0;
    const int32_t level = (int32_t)leaf->key[0];
    if (level < 0 || level > AIM_NATIVE_MRA_C2_MAX_LEVEL) return 0;
    const double width = density->cell[2 * axis + 1] - density->cell[2 * axis];
    const double cell_scale = ldexp(1.0, level);
    if (!(width > 0.0) || !isfinite(width) || !isfinite(cell_scale)) return 0;
    aim_native_mra_c2_interval ratio, result;
    if (!aim_native_mra_c2_iv_div_positive(aim_native_mra_c2_iv_point(cell_scale),
                                           aim_native_mra_c2_iv_point(width), &ratio) ||
        !aim_native_mra_c2_iv_sqrt(ratio, &result)) return 0;
    if (derivative > 0) {
        aim_native_mra_c2_interval dz_dx, power;
        if (!aim_native_mra_c2_iv_mul(aim_native_mra_c2_iv_point(2.0), ratio, &dz_dx)) return 0;
        power = aim_native_mra_c2_iv_point(1.0);
        for (int32_t i = 0; i < derivative; ++i)
            if (!aim_native_mra_c2_iv_mul(power, dz_dx, &power)) return 0;
        if (!aim_native_mra_c2_iv_mul(result, power, &result)) return 0;
    }
    *scale_out = result;
    return 1;
}

static int aim_native_mra_c2_tangent_operator(
    const aim_native_mra_density *density,
    const aim_native_mra_node *leaf,
    const aim_native_mra_node *patch,
    int32_t axis,
    int32_t derivative,
    aim_native_mra_c2_interval operator_out[AIM_NATIVE_MRA_MAX_ORDER][AIM_NATIVE_MRA_MAX_ORDER])
{
    if (!density || !leaf || !patch || !operator_out || axis < 0 || axis > 2 || derivative < 0 || derivative > 2)
        return 0;
    const int32_t order = density->basis_order;
    double alpha = 0.0, beta = 1.0;
    if (!aim_native_mra_c2_subpatch_map(leaf, patch, axis, &alpha, &beta)) return 0;
    aim_native_mra_c2_interval affine[AIM_NATIVE_MRA_MAX_ORDER][AIM_NATIVE_MRA_MAX_ORDER];
    aim_native_mra_c2_interval axis_scale;
    if (!aim_native_mra_c2_affine_legendre(order, alpha, beta, affine) ||
        !aim_native_mra_c2_axis_scale(density, leaf, axis, derivative, &axis_scale)) return 0;
    for (int32_t row = 0; row < AIM_NATIVE_MRA_MAX_ORDER; ++row)
        for (int32_t column = 0; column < AIM_NATIVE_MRA_MAX_ORDER; ++column)
            operator_out[row][column] = aim_native_mra_c2_iv_zero();

    for (int32_t mode = 0; mode < order; ++mode) {
        const int64_t normalization_integer = (int64_t)(2 * mode + 1);
        aim_native_mra_c2_interval normalization, prefactor;
        if (!aim_native_mra_c2_iv_sqrt(aim_native_mra_c2_iv_point((double)normalization_integer), &normalization) ||
            !aim_native_mra_c2_iv_mul(axis_scale, normalization, &prefactor)) return 0;
        for (int32_t row = 0; row < order; ++row) {
            aim_native_mra_c2_interval sum = aim_native_mra_c2_iv_zero();
            for (int32_t source_mode = 0; source_mode < order; ++source_mode) {
                const int64_t derivative_coefficient =
                    aim_native_mra_c2_derivative_coefficient(order, derivative, source_mode, mode);
                if (derivative_coefficient == 0) continue;
                aim_native_mra_c2_interval term;
                if (!aim_native_mra_c2_iv_mul(affine[row][source_mode],
                                              aim_native_mra_c2_iv_point((double)derivative_coefficient), &term) ||
                    !aim_native_mra_c2_iv_add(sum, term, &sum)) return 0;
            }
            if (!aim_native_mra_c2_iv_mul(prefactor, sum, &operator_out[row][mode])) return 0;
        }
    }
    return 1;
}

static int64_t aim_native_mra_c2_endpoint_derivative(int32_t mode, int32_t derivative, int32_t endpoint)
{
    int64_t value = 1;
    if (derivative == 0) {
        if (endpoint < 0 && (mode & 1) != 0) return INT64_C(-1);
        return INT64_C(1);
    }
    if (derivative == 1) {
        if (mode == 0) return INT64_C(0);
        value = (int64_t)mode * (int64_t)(mode + 1) / INT64_C(2);
        if (endpoint < 0 && (mode & 1) == 0) value = -value;
        return value;
    }
    if (derivative == 2) {
        if (mode < 2) return INT64_C(0);
        value = (int64_t)(mode - 1) * (int64_t)mode * (int64_t)(mode + 1) * (int64_t)(mode + 2) /
                INT64_C(8);
        if (endpoint < 0 && (mode & 1) != 0) value = -value;
        return value;
    }
    return INT64_C(0);
}

static int aim_native_mra_c2_normal_operator(
    const aim_native_mra_density *density,
    const aim_native_mra_node *leaf,
    int32_t axis,
    int32_t derivative,
    int32_t endpoint,
    aim_native_mra_c2_interval operator_out[AIM_NATIVE_MRA_MAX_ORDER])
{
    if (!density || !leaf || !operator_out || axis < 0 || axis > 2 || derivative < 0 || derivative > 2 ||
        (endpoint != -1 && endpoint != 1)) return 0;
    aim_native_mra_c2_interval axis_scale;
    if (!aim_native_mra_c2_axis_scale(density, leaf, axis, derivative, &axis_scale)) return 0;
    for (int32_t mode = 0; mode < density->basis_order; ++mode) {
        const int64_t endpoint_value = aim_native_mra_c2_endpoint_derivative(mode, derivative, endpoint);
        aim_native_mra_c2_interval normalization;
        if (!aim_native_mra_c2_iv_sqrt(aim_native_mra_c2_iv_point((double)(2 * mode + 1)), &normalization) ||
            !aim_native_mra_c2_iv_mul(axis_scale, normalization, &operator_out[mode]) ||
            !aim_native_mra_c2_iv_mul(operator_out[mode],
                                      aim_native_mra_c2_iv_point((double)endpoint_value),
                                      &operator_out[mode])) return 0;
    }
    for (int32_t mode = density->basis_order; mode < AIM_NATIVE_MRA_MAX_ORDER; ++mode)
        operator_out[mode] = aim_native_mra_c2_iv_zero();
    return 1;
}

static size_t aim_native_mra_c2_coeff_index(int32_t order, const int32_t mode[3])
{
    return ((size_t)mode[0] * (size_t)order + (size_t)mode[1]) * (size_t)order + (size_t)mode[2];
}

static int aim_native_mra_c2_trace_coefficients(
    const aim_native_mra_density *density,
    const aim_native_mra_node *leaf,
    const aim_native_mra_node *patch,
    int32_t normal_axis,
    int32_t normal_endpoint,
    const int32_t derivative[3],
    aim_native_mra_c2_interval *trace)
{
    if (!density || !leaf || !patch || !derivative || !trace || normal_axis < 0 || normal_axis > 2) return 0;
    const int32_t order = density->basis_order;
    const int32_t tangent0 = (normal_axis + 1) % 3;
    const int32_t tangent1 = (normal_axis + 2) % 3;
    aim_native_mra_c2_interval normal[AIM_NATIVE_MRA_MAX_ORDER];
    aim_native_mra_c2_interval transform0[AIM_NATIVE_MRA_MAX_ORDER][AIM_NATIVE_MRA_MAX_ORDER];
    aim_native_mra_c2_interval transform1[AIM_NATIVE_MRA_MAX_ORDER][AIM_NATIVE_MRA_MAX_ORDER];
    aim_native_mra_c2_interval temp[AIM_NATIVE_MRA_MAX_ORDER][AIM_NATIVE_MRA_MAX_ORDER];
    aim_native_mra_c2_interval temp2[AIM_NATIVE_MRA_MAX_ORDER][AIM_NATIVE_MRA_MAX_ORDER];
    if (!aim_native_mra_c2_normal_operator(density, leaf, normal_axis, derivative[normal_axis],
                                           normal_endpoint, normal) ||
        !aim_native_mra_c2_tangent_operator(density, leaf, patch, tangent0, derivative[tangent0], transform0) ||
        !aim_native_mra_c2_tangent_operator(density, leaf, patch, tangent1, derivative[tangent1], transform1)) return 0;
    for (int32_t i = 0; i < order; ++i) for (int32_t j = 0; j < order; ++j) {
        aim_native_mra_c2_interval sum = aim_native_mra_c2_iv_zero();
        for (int32_t n = 0; n < order; ++n) {
            int32_t mode[3] = {0, 0, 0};
            mode[normal_axis] = n;
            mode[tangent0] = i;
            mode[tangent1] = j;
            const size_t coefficient_index = leaf->coefficient_row * density->coeff_block_size +
                                             aim_native_mra_c2_coeff_index(order, mode);
            aim_native_mra_c2_interval term;
            if (!aim_native_mra_c2_iv_mul(aim_native_mra_c2_iv_point(density->coefficients[coefficient_index]),
                                          normal[n], &term) ||
                !aim_native_mra_c2_iv_add(sum, term, &sum)) return 0;
        }
        temp[i][j] = sum;
    }
    for (int32_t i = 0; i < order; ++i) for (int32_t j = 0; j < order; ++j) {
        aim_native_mra_c2_interval sum = aim_native_mra_c2_iv_zero();
        for (int32_t n = 0; n < order; ++n) {
            aim_native_mra_c2_interval term;
            if (!aim_native_mra_c2_iv_mul(transform0[i][n], temp[n][j], &term) ||
                !aim_native_mra_c2_iv_add(sum, term, &sum)) return 0;
        }
        temp2[i][j] = sum;
    }
    for (int32_t i = 0; i < order; ++i) for (int32_t j = 0; j < order; ++j) {
        aim_native_mra_c2_interval sum = aim_native_mra_c2_iv_zero();
        for (int32_t n = 0; n < order; ++n) {
            aim_native_mra_c2_interval term;
            if (!aim_native_mra_c2_iv_mul(temp2[i][n], transform1[j][n], &term) ||
                !aim_native_mra_c2_iv_add(sum, term, &sum)) return 0;
        }
        trace[(size_t)i * AIM_NATIVE_MRA_MAX_ORDER + (size_t)j] = sum;
    }
    for (int32_t i = order; i < AIM_NATIVE_MRA_MAX_ORDER; ++i)
        for (int32_t j = 0; j < AIM_NATIVE_MRA_MAX_ORDER; ++j)
            trace[(size_t)i * AIM_NATIVE_MRA_MAX_ORDER + (size_t)j] = aim_native_mra_c2_iv_zero();
    for (int32_t i = 0; i < order; ++i)
        for (int32_t j = order; j < AIM_NATIVE_MRA_MAX_ORDER; ++j)
            trace[(size_t)i * AIM_NATIVE_MRA_MAX_ORDER + (size_t)j] = aim_native_mra_c2_iv_zero();
    return 1;
}

static int aim_native_mra_c2_trace_l2_bounds(
    int32_t order,
    const aim_native_mra_c2_interval *trace,
    double *lower_out,
    double *upper_out)
{
    if (order < 1 || order > AIM_NATIVE_MRA_MAX_ORDER || !trace || !lower_out || !upper_out) return 0;
    aim_native_mra_c2_interval lower_sum = aim_native_mra_c2_iv_zero();
    aim_native_mra_c2_interval upper_sum = aim_native_mra_c2_iv_zero();
    for (int32_t i = 0; i < order; ++i) for (int32_t j = 0; j < order; ++j) {
        const aim_native_mra_c2_interval coefficient =
            trace[(size_t)i * AIM_NATIVE_MRA_MAX_ORDER + (size_t)j];
        const double min_abs = aim_native_mra_c2_abs_min(coefficient);
        const double max_abs = aim_native_mra_c2_abs_max(coefficient);
        const double denominator = (double)(2 * i + 1) * (double)(2 * j + 1);
        aim_native_mra_c2_interval low_square, high_square, low_term, high_term;
        if (!aim_native_mra_c2_iv_mul(aim_native_mra_c2_iv_point(min_abs),
                                      aim_native_mra_c2_iv_point(min_abs), &low_square) ||
            !aim_native_mra_c2_iv_div_positive(low_square, aim_native_mra_c2_iv_point(denominator), &low_term) ||
            !aim_native_mra_c2_iv_mul(aim_native_mra_c2_iv_point(max_abs),
                                      aim_native_mra_c2_iv_point(max_abs), &high_square) ||
            !aim_native_mra_c2_iv_div_positive(high_square, aim_native_mra_c2_iv_point(denominator), &high_term) ||
            !aim_native_mra_c2_iv_add(lower_sum, low_term, &lower_sum) ||
            !aim_native_mra_c2_iv_add(upper_sum, high_term, &upper_sum)) return 0;
    }
    aim_native_mra_c2_interval low_norm, high_norm;
    if (!aim_native_mra_c2_iv_sqrt(lower_sum, &low_norm) ||
        !aim_native_mra_c2_iv_sqrt(upper_sum, &high_norm)) return 0;
    *lower_out = low_norm.lo;
    *upper_out = high_norm.hi;
    return isfinite(*lower_out) && isfinite(*upper_out) && *lower_out >= 0.0 && *upper_out >= *lower_out;
}

static int aim_native_mra_c2_density_rms(
    const aim_native_mra_density *density,
    double *lower_out,
    double *upper_out)
{
    if (!density || !lower_out || !upper_out || !density->coefficients || density->n_coeff_nodes < 1u) return 0;
    aim_native_mra_c2_interval sum = aim_native_mra_c2_iv_zero();
    for (size_t row = 0u; row < density->n_coeff_nodes; ++row) {
        for (size_t i = 0u; i < density->coeff_block_size; ++i) {
            const aim_native_mra_c2_interval coefficient =
                aim_native_mra_c2_iv_point(density->coefficients[row * density->coeff_block_size + i]);
            aim_native_mra_c2_interval square;
            if (!aim_native_mra_c2_iv_mul(coefficient, coefficient, &square) ||
                !aim_native_mra_c2_iv_add(sum, square, &sum)) return 0;
        }
    }
    aim_native_mra_c2_interval volume = aim_native_mra_c2_iv_point(1.0);
    for (int32_t axis = 0; axis < 3; ++axis) {
        const double width = density->cell[2 * axis + 1] - density->cell[2 * axis];
        if (!(width > 0.0) || !isfinite(width) ||
            !aim_native_mra_c2_iv_mul(volume, aim_native_mra_c2_iv_point(width), &volume)) return 0;
    }
    aim_native_mra_c2_interval mean_square, rms;
    if (!aim_native_mra_c2_iv_div_positive(sum, volume, &mean_square) ||
        !aim_native_mra_c2_iv_sqrt(mean_square, &rms)) return 0;
    *lower_out = rms.lo;
    *upper_out = rms.hi;
    return isfinite(*lower_out) && isfinite(*upper_out) && *lower_out >= 0.0 && *upper_out >= *lower_out;
}

static int aim_native_mra_c2_component_ratio(
    double total_bound,
    double tolerance,
    double *ratio_out)
{
    if (!ratio_out || !isfinite(total_bound) || total_bound < 0.0 || !isfinite(tolerance) || tolerance < 0.0) return 0;
    if (tolerance == 0.0) {
        *ratio_out = total_bound == 0.0 ? 0.0 : DBL_MAX;
        return 1;
    }
    const double ratio = total_bound / tolerance;
    if (!isfinite(ratio)) { *ratio_out = DBL_MAX; return 1; }
    *ratio_out = ratio;
    return 1;
}

typedef struct aim_native_mra_c2_context {
    const aim_native_mra_density *density;
    aim_native_mra_face_c2_report *report;
    double density_rms_lower;
    int failed_component;
} aim_native_mra_c2_context;

static int32_t aim_native_mra_c2_compare_face(
    aim_native_mra_c2_context *context,
    size_t left_index,
    size_t right_index,
    int32_t axis)
{
    if (!context || !context->density || !context->report || left_index >= context->density->n_nodes ||
        right_index >= context->density->n_nodes || axis < 0 || axis > 2) return AIM_ERR_ARG;
    const aim_native_mra_density *density = context->density;
    const aim_native_mra_node *left = &density->nodes[left_index];
    const aim_native_mra_node *right = &density->nodes[right_index];
    const aim_native_mra_node *patch = left->key[0] >= right->key[0] ? left : right;
    const uint64_t order = (uint64_t)density->basis_order;
    if (order == 0u || order > UINT64_MAX / order) return AIM_ERR_RANGE;
    uint64_t order_cubed = order * order;
    if (order_cubed > UINT64_MAX / order) return AIM_ERR_RANGE;
    order_cubed *= order;
    if (context->report->n_face_patches < 0 || order_cubed == 0u) return AIM_ERR_RANGE;
    if (order_cubed > (uint64_t)AIM_NATIVE_MRA_C2_MAX_CUBIC_FACE_WORK ||
        (uint64_t)context->report->n_face_patches + UINT64_C(1) >
            (uint64_t)AIM_NATIVE_MRA_C2_MAX_CUBIC_FACE_WORK / order_cubed) {
        context->report->failure_code = AIM_NATIVE_MRA_C2_FAILURE_WORK_LIMIT;
        return AIM_ERR_RANGE;
    }
    static const int32_t derivative[AIM_NATIVE_MRA_C2_COMPONENTS][3] = {
        {0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {2, 0, 0},
        {1, 1, 0}, {1, 0, 1}, {0, 2, 0}, {0, 1, 1}, {0, 0, 2}
    };
    if (context->report->n_face_patches == INT64_MAX) return AIM_ERR_RANGE;
    ++context->report->n_face_patches;

    for (int32_t component = 0; component < AIM_NATIVE_MRA_C2_COMPONENTS; ++component) {
        aim_native_mra_c2_interval left_trace[AIM_NATIVE_MRA_MAX_ORDER * AIM_NATIVE_MRA_MAX_ORDER];
        aim_native_mra_c2_interval right_trace[AIM_NATIVE_MRA_MAX_ORDER * AIM_NATIVE_MRA_MAX_ORDER];
        if (!aim_native_mra_c2_trace_coefficients(density, left, patch, axis, 1, derivative[component], left_trace) ||
            !aim_native_mra_c2_trace_coefficients(density, right, patch, axis, -1, derivative[component],
                                                  right_trace)) return AIM_ERR_RANGE;
        double left_scale_lower = 0.0, left_scale_upper = 0.0;
        double right_scale_lower = 0.0, right_scale_upper = 0.0;
        if (!aim_native_mra_c2_trace_l2_bounds(density->basis_order, left_trace,
                                               &left_scale_lower, &left_scale_upper) ||
            !aim_native_mra_c2_trace_l2_bounds(density->basis_order, right_trace,
                                               &right_scale_lower, &right_scale_upper)) return AIM_ERR_RANGE;
        double residual_bound = 0.0;
        double roundoff_bound = 0.0;
        for (int32_t i = 0; i < density->basis_order; ++i) for (int32_t j = 0; j < density->basis_order; ++j) {
            aim_native_mra_c2_interval difference;
            const size_t trace_index = (size_t)i * AIM_NATIVE_MRA_MAX_ORDER + (size_t)j;
            if (!aim_native_mra_c2_iv_sub(left_trace[trace_index], right_trace[trace_index], &difference))
                return AIM_ERR_RANGE;
            const double midpoint = difference.lo * 0.5 + difference.hi * 0.5;
            const double low_radius = midpoint - difference.lo;
            const double high_radius = difference.hi - midpoint;
            if (!isfinite(midpoint) || !isfinite(low_radius) || !isfinite(high_radius) ||
                low_radius < 0.0 || high_radius < 0.0) return AIM_ERR_RANGE;
            const double radius_max = fmax(low_radius, high_radius);
            const double radius = radius_max == 0.0 ? 0.0 : nextafter(radius_max, INFINITY);
            double next_residual = 0.0;
            double next_roundoff = 0.0;
            if (!isfinite(radius) || !aim_native_mra_c2_nonnegative_sum_upper(
                                         residual_bound, fabs(midpoint), &next_residual) ||
                !aim_native_mra_c2_nonnegative_sum_upper(roundoff_bound, radius, &next_roundoff))
                return AIM_ERR_RANGE;
            residual_bound = next_residual;
            roundoff_bound = next_roundoff;
        }
        const double trace_scale_lower = fmax(left_scale_lower, right_scale_lower);
        const int32_t derivative_order = derivative[component][0] + derivative[component][1] + derivative[component][2];
        const double reference_length = fmax(density->cell[1] - density->cell[0],
                                             fmax(density->cell[3] - density->cell[2],
                                                  density->cell[5] - density->cell[4]));
        if (!(reference_length > 0.0) || !isfinite(reference_length)) return AIM_ERR_RANGE;
        aim_native_mra_c2_interval absolute_scale =
            aim_native_mra_c2_iv_point(context->density_rms_lower);
        for (int32_t i = 0; i < derivative_order; ++i) {
            if (!aim_native_mra_c2_iv_div_positive(absolute_scale,
                                                   aim_native_mra_c2_iv_point(reference_length),
                                                   &absolute_scale)) return AIM_ERR_RANGE;
        }
        aim_native_mra_c2_interval absolute_tolerance_interval, relative_tolerance_interval, tolerance_interval;
        const double abs_factor = aim_native_mra_c2_absolute_roundoff_multiplier * DBL_EPSILON;
        if (!aim_native_mra_c2_iv_mul(absolute_scale, aim_native_mra_c2_iv_point(abs_factor),
                                      &absolute_tolerance_interval) ||
            !aim_native_mra_c2_iv_mul(aim_native_mra_c2_iv_point(trace_scale_lower),
                                      aim_native_mra_c2_iv_point(aim_native_mra_c2_relative_tolerance),
                                      &relative_tolerance_interval) ||
            !aim_native_mra_c2_iv_add(absolute_tolerance_interval, relative_tolerance_interval,
                                      &tolerance_interval)) return AIM_ERR_RANGE;
        const double absolute_tolerance = absolute_tolerance_interval.lo;
        const double relative_tolerance = relative_tolerance_interval.lo;
        if (!isfinite(absolute_tolerance) || !isfinite(relative_tolerance)) return AIM_ERR_RANGE;
        double total_bound = 0.0;
        if (!aim_native_mra_c2_nonnegative_sum_upper(residual_bound, roundoff_bound, &total_bound))
            return AIM_ERR_RANGE;
        const double tolerance = tolerance_interval.lo;
        double ratio = 0.0;
        if (!aim_native_mra_c2_component_ratio(total_bound, tolerance, &ratio)) return AIM_ERR_RANGE;
        if (context->report->worst_axis[component] < 0 || ratio > context->report->worst_ratio[component]) {
            context->report->worst_trace_scale_lower[component] = trace_scale_lower;
            context->report->worst_absolute_tolerance[component] = absolute_tolerance;
            context->report->worst_relative_tolerance[component] = relative_tolerance;
            context->report->worst_residual_bound[component] = residual_bound;
            context->report->worst_roundoff_bound[component] = roundoff_bound;
            context->report->worst_total_tolerance[component] = tolerance;
            context->report->worst_ratio[component] = ratio;
            context->report->worst_axis[component] = axis;
            memcpy(context->report->left_key[component], left->key, sizeof(left->key));
            memcpy(context->report->right_key[component], right->key, sizeof(right->key));
        }
        if (total_bound > tolerance) context->failed_component = 1;
    }
    return AIM_OK;
}

static int32_t aim_native_mra_c2_walk_boundary_subtree(
    aim_native_mra_c2_context *context,
    size_t source_index,
    size_t neighbor_index,
    int32_t axis)
{
    if (!context || !context->density || source_index >= context->density->n_nodes ||
        neighbor_index >= context->density->n_nodes || axis < 0 || axis > 2) return AIM_ERR_ARG;
    const aim_native_mra_node *neighbor = &context->density->nodes[neighbor_index];
    if (neighbor->has_coefficients) return aim_native_mra_c2_compare_face(context, source_index, neighbor_index, axis);
    if (!neighbor->has_children || neighbor->key[0] >= AIM_NATIVE_MRA_C2_MAX_LEVEL) return AIM_ERR_RANGE;
    const int32_t tangent0 = (axis + 1) % 3;
    const int32_t tangent1 = (axis + 2) % 3;
    for (int32_t bit0 = 0; bit0 <= 1; ++bit0) for (int32_t bit1 = 0; bit1 <= 1; ++bit1) {
        int64_t key[3];
        for (int32_t d = 0; d < 3; ++d) key[d] = 2 * neighbor->key[d + 1];
        key[axis] += 0;
        key[tangent0] += bit0;
        key[tangent1] += bit1;
        const size_t child = aim_native_mra_find_node(
            context->density, neighbor->key[0] + 1, key[0], key[1], key[2]);
        if (child == SIZE_MAX) return AIM_ERR_PARSE;
        const int32_t rc = aim_native_mra_c2_walk_boundary_subtree(context, source_index, child, axis);
        if (rc != AIM_OK) return rc;
    }
    return AIM_OK;
}

static int32_t aim_native_mra_c2_visit_positive_face(
    aim_native_mra_c2_context *context,
    size_t source_index,
    int32_t axis)
{
    if (!context || !context->density || source_index >= context->density->n_nodes || axis < 0 || axis > 2)
        return AIM_ERR_ARG;
    const aim_native_mra_node *source = &context->density->nodes[source_index];
    const int32_t source_level = (int32_t)source->key[0];
    if (source_level < 0 || source_level > AIM_NATIVE_MRA_C2_MAX_LEVEL) return AIM_ERR_RANGE;
    const int64_t limit = INT64_C(1) << source_level;
    if (source->key[axis + 1] + 1 == limit) return AIM_OK; /* The finite cell boundary is not an interior seam. */
    int64_t neighbor_cell[3] = {source->key[1], source->key[2], source->key[3]};
    ++neighbor_cell[axis];
    for (int32_t level = 0; level <= source_level; ++level) {
        const int32_t shift = source_level - level;
        const int64_t tx = neighbor_cell[0] >> shift;
        const int64_t ty = neighbor_cell[1] >> shift;
        const int64_t tz = neighbor_cell[2] >> shift;
        const size_t neighbor_index = aim_native_mra_find_node(context->density, level, tx, ty, tz);
        if (neighbor_index == SIZE_MAX) return AIM_ERR_PARSE;
        const aim_native_mra_node *neighbor = &context->density->nodes[neighbor_index];
        if (neighbor->has_coefficients)
            return aim_native_mra_c2_compare_face(context, source_index, neighbor_index, axis);
        if (level == source_level)
            return aim_native_mra_c2_walk_boundary_subtree(context, source_index, neighbor_index, axis);
    }
    return AIM_ERR_PARSE;
}

int32_t aim_native_mra_density_certify_c2(
    const aim_native_mra_density *density,
    aim_native_mra_face_c2_report *report_out)
{
    if (!density || !report_out) return AIM_ERR_ARG;
    memset(report_out, 0, sizeof(*report_out));
    report_out->failure_code = AIM_NATIVE_MRA_C2_FAILURE_NONE;
    report_out->basis_order = density->basis_order;
    report_out->n_nodes = density->n_nodes_i64;
    report_out->n_coefficient_leaves = density->n_coeff_nodes_i64;
    report_out->relative_tolerance = aim_native_mra_c2_relative_tolerance;
    for (int32_t component = 0; component < AIM_NATIVE_MRA_C2_COMPONENTS; ++component)
        report_out->worst_axis[component] = -1;
    if (!density->nodes || !density->coefficients || density->n_nodes == 0u || density->n_coeff_nodes == 0u ||
        density->basis_order < 1 || density->basis_order > AIM_NATIVE_MRA_MAX_ORDER) {
        report_out->failure_code = AIM_NATIVE_MRA_C2_FAILURE_TREE;
        return AIM_ERR_PARSE;
    }
    if (!aim_native_mra_c2_interval_supported()) {
        report_out->failure_code = AIM_NATIVE_MRA_C2_FAILURE_ARITHMETIC;
        return AIM_ERR_UNSUPPORTED;
    }
    if (!aim_native_mra_c2_density_rms(density, &report_out->density_reference_rms_lower,
                                       &report_out->density_reference_rms_upper)) {
        report_out->failure_code = AIM_NATIVE_MRA_C2_FAILURE_RANGE;
        return AIM_ERR_RANGE;
    }
    if (report_out->density_reference_rms_lower == 0.0 &&
        report_out->density_reference_rms_upper > 0.0) {
        report_out->failure_code = AIM_NATIVE_MRA_C2_FAILURE_RANGE;
        return AIM_ERR_RANGE;
    }
    aim_native_mra_c2_context context = {density, report_out, report_out->density_reference_rms_lower, 0};
    for (size_t i = 0u; i < density->n_nodes; ++i) {
        const aim_native_mra_node *node = &density->nodes[i];
        if (!node->has_coefficients) continue;
        if (node->key[0] < 0 || node->key[0] > AIM_NATIVE_MRA_C2_MAX_LEVEL) {
            report_out->failure_code = AIM_NATIVE_MRA_C2_FAILURE_RANGE;
            return AIM_ERR_RANGE;
        }
        if ((int32_t)node->key[0] > report_out->max_level) report_out->max_level = (int32_t)node->key[0];
        for (int32_t axis = 0; axis < 3; ++axis) {
            const int32_t rc = aim_native_mra_c2_visit_positive_face(&context, i, axis);
            if (rc != AIM_OK) {
                if (report_out->failure_code != AIM_NATIVE_MRA_C2_FAILURE_WORK_LIMIT)
                    report_out->failure_code = rc == AIM_ERR_PARSE ? AIM_NATIVE_MRA_C2_FAILURE_TREE :
                                               AIM_NATIVE_MRA_C2_FAILURE_RANGE;
                return rc;
            }
        }
    }
    if (context.failed_component) {
        report_out->failure_code = AIM_NATIVE_MRA_C2_FAILURE_INTERFACE;
        return AIM_ERR_CONVERGE;
    }
    report_out->certified = 1;
    return AIM_OK;
}
#endif

int32_t aim_native_mra_density_eval_point(
    const aim_native_mra_density *density,
    const double xyz_bohr[3],
    int32_t deriv_order,
    double *rho_out,
    double grad_out[3],
    double hess_out[9])
{
    if (!density || !xyz_bohr || !rho_out || deriv_order < 0 || deriv_order > 2 ||
        (deriv_order >= 1 && !grad_out) || (deriv_order >= 2 && !hess_out)) return AIM_ERR_ARG;
    double normalized[3];
    int64_t target[3] = {0, 0, 0};
    for (int d = 0; d < 3; ++d) {
        if (!isfinite(xyz_bohr[d])) return AIM_ERR_ARG;
        const double lo = density->cell[2 * d];
        const double hi = density->cell[2 * d + 1];
        if (xyz_bohr[d] < lo || xyz_bohr[d] > hi) return AIM_ERR_RANGE;
        normalized[d] = (xyz_bohr[d] - lo) / (hi - lo);
        if (normalized[d] < 0.0) normalized[d] = 0.0;
        if (normalized[d] > 1.0) normalized[d] = 1.0;
    }

    size_t node_index = aim_native_mra_find_node(density, 0, 0, 0, 0);
    if (node_index == SIZE_MAX) return AIM_ERR_PARSE;
    int64_t level = 0;
    for (;;) {
        const aim_native_mra_node *node = &density->nodes[node_index];
        if (!node->has_children) break;
        if (level >= 62) return AIM_ERR_PARSE;
        const int64_t child_level = level + 1;
        const double cells = ldexp(1.0, (int)child_level);
        for (int d = 0; d < 3; ++d) {
            double scaled = normalized[d] * cells;
            int64_t cell_index = (int64_t)floor(scaled);
            const int64_t limit = INT64_C(1) << child_level;
            if (cell_index >= limit) cell_index = limit - 1;
            if (cell_index < 0) cell_index = 0;
            target[d] = cell_index;
        }
        if (target[0] / 2 != node->key[1] || target[1] / 2 != node->key[2] || target[2] / 2 != node->key[3])
            return AIM_ERR_RANGE;
        const int64_t child_tx = target[0];
        const int64_t child_ty = target[1];
        const int64_t child_tz = target[2];
        node_index = aim_native_mra_find_node(density, child_level, child_tx, child_ty, child_tz);
        if (node_index == SIZE_MAX) return AIM_ERR_PARSE;
        level = child_level;
    }

    const aim_native_mra_node *leaf = &density->nodes[node_index];
    aim_native_mra_incident_leaf_jet jet;
    const int32_t jet_rc = aim_native_mra_eval_leaf(density, leaf, normalized, deriv_order, &jet);
    if (jet_rc != AIM_OK) return jet_rc;
    *rho_out = jet.rho;
    if (deriv_order >= 1) memcpy(grad_out, jet.grad, sizeof(jet.grad));
    if (deriv_order >= 2) memcpy(hess_out, jet.hess, sizeof(jet.hess));
    return AIM_OK;
}

static int32_t aim_native_mra_source_eval(
    void *user, const double xyz[3], int32_t deriv_order, double *scratch,
    double *rho, double grad[3], double hess[9])
{
    (void)scratch;
    return aim_native_mra_density_eval_point((const aim_native_mra_density *)user, xyz, deriv_order, rho, grad, hess);
}

int32_t aim_native_mra_density_as_source(
    const aim_native_mra_density *density,
    aim_density_source *source_out)
{
    if (!density || !source_out) return AIM_ERR_ARG;
    memset(source_out, 0, sizeof(*source_out));
    source_out->eval = aim_native_mra_source_eval;
    source_out->user = (void *)density;
    source_out->n_scratch = 0;
    source_out->n_centers = density->n_centers;
    source_out->center_xyz = density->center_xyz;
    return AIM_OK;
}

#ifdef AIM_HAVE_HDF5

static int aim_native_mra_file_type_is(hid_t actual, hid_t expected)
{
    return H5Tequal(actual, expected) > 0;
}

static int aim_native_mra_dataset_exact(
    hid_t loc,
    const char *name,
    hid_t expected_type,
    int expected_rank,
    const hsize_t *expected_dims,
    size_t *count_out)
{
    hid_t did = H5Dopen2(loc, name, H5P_DEFAULT);
    if (did < 0) return 0;
    hid_t type = H5Dget_type(did);
    hid_t space = H5Dget_space(did);
    int ok = 0;
    if (type >= 0 && space >= 0 && aim_native_mra_file_type_is(type, expected_type) &&
        H5Sget_simple_extent_ndims(space) == expected_rank) {
        hsize_t dims[4] = {0, 0, 0, 0};
        hssize_t count = H5Sget_simple_extent_npoints(space);
        if (count >= 0 && (uintmax_t)count <= SIZE_MAX &&
            (expected_rank == 0 || H5Sget_simple_extent_dims(space, dims, NULL) == expected_rank)) {
            ok = 1;
            for (int d = 0; d < expected_rank; ++d)
                if (dims[d] != expected_dims[d]) ok = 0;
            if (ok && count_out) *count_out = (size_t)count;
        }
    }
    if (space >= 0) H5Sclose(space);
    if (type >= 0) H5Tclose(type);
    H5Dclose(did);
    return ok;
}

static int aim_native_mra_read_array(
    hid_t loc,
    const char *name,
    hid_t file_type,
    hid_t memory_type,
    int rank,
    const hsize_t *dims,
    void *out)
{
    if (!out || !aim_native_mra_dataset_exact(loc, name, file_type, rank, dims, NULL)) return 0;
    hid_t did = H5Dopen2(loc, name, H5P_DEFAULT);
    if (did < 0) return 0;
    const herr_t rc = H5Dread(did, memory_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, out);
    H5Dclose(did);
    return rc >= 0;
}

static int aim_native_mra_read_i32(hid_t loc, const char *name, int32_t *out)
{
    if (!aim_native_mra_dataset_exact(loc, name, H5T_STD_I32LE, 0, NULL, NULL)) return 0;
    hid_t did = H5Dopen2(loc, name, H5P_DEFAULT);
    if (did < 0) return 0;
    const herr_t rc = H5Dread(did, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, out);
    H5Dclose(did);
    return rc >= 0;
}

static int aim_native_mra_read_i64(hid_t loc, const char *name, int64_t *out)
{
    if (!aim_native_mra_dataset_exact(loc, name, H5T_STD_I64LE, 0, NULL, NULL)) return 0;
    hid_t did = H5Dopen2(loc, name, H5P_DEFAULT);
    if (did < 0) return 0;
    const herr_t rc = H5Dread(did, H5T_NATIVE_INT64, H5S_ALL, H5S_ALL, H5P_DEFAULT, out);
    H5Dclose(did);
    return rc >= 0;
}

static int aim_native_mra_read_f64(hid_t loc, const char *name, double *out)
{
    if (!aim_native_mra_dataset_exact(loc, name, H5T_IEEE_F64LE, 0, NULL, NULL)) return 0;
    hid_t did = H5Dopen2(loc, name, H5P_DEFAULT);
    if (did < 0) return 0;
    const herr_t rc = H5Dread(did, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, out);
    H5Dclose(did);
    return rc >= 0;
}

static int aim_native_mra_read_i32_attr(hid_t loc, const char *name, int32_t *out)
{
    if (H5Aexists(loc, name) <= 0) return 0;
    hid_t aid = H5Aopen(loc, name, H5P_DEFAULT);
    if (aid < 0) return 0;
    hid_t type = H5Aget_type(aid);
    hid_t space = H5Aget_space(aid);
    int ok = type >= 0 && space >= 0 && aim_native_mra_file_type_is(type, H5T_STD_I32LE) &&
             H5Sget_simple_extent_type(space) == H5S_SCALAR &&
             H5Aread(aid, H5T_NATIVE_INT32, out) >= 0;
    if (space >= 0) H5Sclose(space);
    if (type >= 0) H5Tclose(type);
    H5Aclose(aid);
    return ok;
}

static int aim_native_mra_read_i64_attr(hid_t loc, const char *name, int64_t *out)
{
    if (H5Aexists(loc, name) <= 0) return 0;
    hid_t aid = H5Aopen(loc, name, H5P_DEFAULT);
    if (aid < 0) return 0;
    hid_t type = H5Aget_type(aid);
    hid_t space = H5Aget_space(aid);
    int ok = type >= 0 && space >= 0 && aim_native_mra_file_type_is(type, H5T_STD_I64LE) &&
             H5Sget_simple_extent_type(space) == H5S_SCALAR &&
             H5Aread(aid, H5T_NATIVE_INT64, out) >= 0;
    if (space >= 0) H5Sclose(space);
    if (type >= 0) H5Tclose(type);
    H5Aclose(aid);
    return ok;
}

static int aim_native_mra_read_string(hid_t loc, const char *name, char *out, size_t capacity)
{
    hid_t did = H5Dopen2(loc, name, H5P_DEFAULT);
    if (did < 0) return 0;
    hid_t type = H5Dget_type(did);
    hid_t space = H5Dget_space(did);
    const int ok = type >= 0 && space >= 0 && H5Tget_class(type) == H5T_STRING &&
                   H5Sget_simple_extent_type(space) == H5S_SCALAR &&
                   aim_h5_h5_get_str_scalar(loc, name, out, capacity);
    if (space >= 0) H5Sclose(space);
    if (type >= 0) H5Tclose(type);
    H5Dclose(did);
    return ok;
}

static int aim_native_mra_read_string_attr(hid_t loc, const char *name, char *out, size_t capacity)
{
    if (H5Aexists(loc, name) <= 0) return 0;
    hid_t aid = H5Aopen(loc, name, H5P_DEFAULT);
    if (aid < 0) return 0;
    hid_t type = H5Aget_type(aid);
    hid_t space = H5Aget_space(aid);
    int ok = 0;
    if (type >= 0 && space >= 0 && H5Tget_class(type) == H5T_STRING &&
        H5Sget_simple_extent_type(space) == H5S_SCALAR) {
        ok = aim_h5_h5_get_str_attr(loc, name, out, capacity);
    }
    if (space >= 0) H5Sclose(space);
    if (type >= 0) H5Tclose(type);
    H5Aclose(aid);
    return ok;
}

static int aim_native_mra_string_is(hid_t loc, const char *name, const char *expected)
{
    char value[128];
    return aim_native_mra_read_string(loc, name, value, sizeof(value)) && strcmp(value, expected) == 0;
}

static int aim_native_mra_attr_is(hid_t loc, const char *name, const char *expected)
{
    char value[128];
    return aim_native_mra_read_string_attr(loc, name, value, sizeof(value)) && strcmp(value, expected) == 0;
}

static int aim_native_mra_read_tree(
    hid_t function_group,
    int32_t basis_order,
    int32_t max_refine_level,
    int64_t expected_state_id,
    aim_native_mra_density *density)
{
    int64_t function_state = -1;
    int64_t orbital_index = -2;
    int32_t has_occupation = -1;
    int64_t n_nodes_i64 = 0;
    int64_t n_coeff_i64 = 0;
    if (!aim_native_mra_string_is(function_group, "role", "density") ||
        !aim_native_mra_read_i64(function_group, "state_id", &function_state) ||
        !aim_native_mra_read_i64(function_group, "orbital_index", &orbital_index) ||
        !aim_native_mra_read_i32(function_group, "has_occupation", &has_occupation) ||
        !aim_native_mra_read_i64(function_group, "n_nodes", &n_nodes_i64) ||
        !aim_native_mra_read_i64(function_group, "n_coeff_nodes", &n_coeff_i64)) return AIM_ERR_PARSE;
    if (function_state != expected_state_id || orbital_index != -1 || has_occupation != 0) return AIM_ERR_PARSE;
    if (n_nodes_i64 <= 0 || n_coeff_i64 <= 0 || n_coeff_i64 > n_nodes_i64 ||
        (uint64_t)n_nodes_i64 > (uint64_t)SIZE_MAX || (uint64_t)n_coeff_i64 > (uint64_t)SIZE_MAX ||
        (uint64_t)n_nodes_i64 > (uint64_t)(SIZE_MAX / sizeof(aim_native_mra_node))) return AIM_ERR_RANGE;
    const size_t n_nodes = (size_t)n_nodes_i64;
    const size_t n_coeff = (size_t)n_coeff_i64;
    size_t block_size = 1u;
    for (int d = 0; d < 3; ++d) {
        if (block_size > SIZE_MAX / (size_t)basis_order) return AIM_ERR_RANGE;
        block_size *= (size_t)basis_order;
    }
    if (n_coeff > SIZE_MAX / block_size || n_coeff * block_size > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;

    size_t key_count = 0u;
    size_t flag_count = 0u;
    size_t map_count = 0u;
    size_t coeff_count = 0u;
    size_t coefficient_nodes_seen = 0u;
    const hsize_t key_dims[2] = {(hsize_t)n_nodes, 4u};
    const hsize_t flag_dims[2] = {(hsize_t)n_nodes, 2u};
    const hsize_t map_dims[1] = {(hsize_t)n_coeff};
    const hsize_t coeff_dims[4] = {(hsize_t)n_coeff, (hsize_t)basis_order, (hsize_t)basis_order, (hsize_t)basis_order};
    if (!aim_native_mra_dataset_exact(function_group, "keys", H5T_STD_I64LE, 2, key_dims, &key_count) ||
        !aim_native_mra_dataset_exact(function_group, "node_flags", H5T_STD_U8LE, 2, flag_dims, &flag_count) ||
        !aim_native_mra_dataset_exact(function_group, "coeff_node_index", H5T_STD_I64LE, 1, map_dims, &map_count) ||
        !aim_native_mra_dataset_exact(function_group, "coefficients", H5T_IEEE_F64LE, 4, coeff_dims, &coeff_count)) return AIM_ERR_PARSE;
    if (key_count != n_nodes * 4u || flag_count != n_nodes * 2u || map_count != n_coeff ||
        coeff_count != n_coeff * block_size) return AIM_ERR_PARSE;

    if (n_nodes > SIZE_MAX / (4u * sizeof(int64_t)) || n_nodes > SIZE_MAX / (2u * sizeof(uint8_t))) return AIM_ERR_RANGE;
    int64_t *keys = (int64_t *)malloc(n_nodes * 4u * sizeof(int64_t));
    uint8_t *flags = (uint8_t *)malloc(n_nodes * 2u * sizeof(uint8_t));
    int64_t *map = (int64_t *)malloc(n_coeff * sizeof(int64_t));
    density->nodes = (aim_native_mra_node *)calloc(n_nodes, sizeof(aim_native_mra_node));
    density->coefficients = (double *)malloc(n_coeff * block_size * sizeof(double));
    size_t *original_to_sorted = (size_t *)malloc(n_nodes * sizeof(size_t));
    if (!keys || !flags || !map || !density->nodes || !density->coefficients || !original_to_sorted) {
        free(keys); free(flags); free(map); free(original_to_sorted);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = AIM_ERR_PARSE;
    if (!aim_native_mra_read_array(function_group, "keys", H5T_STD_I64LE, H5T_NATIVE_INT64, 2, key_dims, keys) ||
        !aim_native_mra_read_array(function_group, "node_flags", H5T_STD_U8LE, H5T_NATIVE_UINT8, 2, flag_dims, flags) ||
        !aim_native_mra_read_array(function_group, "coeff_node_index", H5T_STD_I64LE, H5T_NATIVE_INT64, 1, map_dims, map) ||
        !aim_native_mra_read_array(function_group, "coefficients", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 4, coeff_dims,
                                   density->coefficients)) goto done;

    for (size_t i = 0u; i < n_nodes; ++i) {
        aim_native_mra_node *node = &density->nodes[i];
        for (int d = 0; d < 4; ++d) node->key[d] = keys[4u * i + (size_t)d];
        node->original_index = i;
        node->coefficient_row = SIZE_MAX;
        node->has_children = flags[2u * i];
        node->has_coefficients = flags[2u * i + 1u];
        if (node->key[0] < 0 || node->key[0] > 62 || node->key[0] > max_refine_level ||
            node->has_children > 1u || node->has_coefficients > 1u ||
            node->has_children == node->has_coefficients) goto done;
        const int64_t limit = INT64_C(1) << node->key[0];
        for (int d = 1; d < 4; ++d)
            if (node->key[d] < 0 || node->key[d] >= limit) goto done;
    }
    qsort(density->nodes, n_nodes, sizeof(aim_native_mra_node), aim_native_mra_node_compare);
    density->n_nodes = n_nodes;
    for (size_t i = 0u; i < n_nodes; ++i) {
        if (i > 0u && aim_native_mra_node_compare(&density->nodes[i - 1u], &density->nodes[i]) == 0) goto done;
        original_to_sorted[density->nodes[i].original_index] = i;
    }
    if (density->nodes[0].key[0] != 0 || density->nodes[0].key[1] != 0 ||
        density->nodes[0].key[2] != 0 || density->nodes[0].key[3] != 0) goto done;
    for (size_t row = 0u; row < n_coeff; ++row) {
        if (map[row] < 0 || (uint64_t)map[row] >= (uint64_t)n_nodes) goto done;
        aim_native_mra_node *node = &density->nodes[original_to_sorted[(size_t)map[row]]];
        if (node->coefficient_row != SIZE_MAX) goto done;
        node->coefficient_row = row;
    }
    for (size_t i = 0u; i < n_nodes; ++i) {
        aim_native_mra_node *node = &density->nodes[i];
        if ((node->has_coefficients != 0u) != (node->coefficient_row != SIZE_MAX)) goto done;
        if (node->has_coefficients) ++coefficient_nodes_seen;
        if (node->key[0] > 0) {
            const int64_t parent_level = node->key[0] - 1;
            const size_t parent_index = aim_native_mra_find_node(
                density, parent_level, node->key[1] / 2, node->key[2] / 2, node->key[3] / 2);
            if (parent_index == SIZE_MAX || !density->nodes[parent_index].has_children) goto done;
        }
        if (node->has_children) {
            if (node->key[0] >= 62) goto done;
            for (int bx = 0; bx < 2; ++bx) for (int by = 0; by < 2; ++by) for (int bz = 0; bz < 2; ++bz) {
                const size_t child_index = aim_native_mra_find_node(
                    density, node->key[0] + 1, 2 * node->key[1] + bx, 2 * node->key[2] + by,
                    2 * node->key[3] + bz);
                if (child_index == SIZE_MAX) goto done;
            }
        }
    }
    if (coefficient_nodes_seen != n_coeff) goto done;
    for (size_t i = 0u; i < n_coeff * block_size; ++i)
        if (!isfinite(density->coefficients[i])) goto done;

    density->n_nodes = n_nodes;
    density->n_coeff_nodes = n_coeff;
    density->n_nodes_i64 = n_nodes_i64;
    density->n_coeff_nodes_i64 = n_coeff_i64;
    density->coeff_block_size = block_size;
    rc = AIM_OK;
done:
    free(keys);
    free(flags);
    free(map);
    free(original_to_sorted);
    if (rc != AIM_OK) {
        free(density->nodes);
        free(density->coefficients);
        density->nodes = NULL;
        density->coefficients = NULL;
        density->n_nodes = 0u;
    }
    return rc;
}

static int aim_native_mra_selected_state(hid_t rdm_group, int64_t requested_state_id)
{
    hid_t states = H5Gopen2(rdm_group, "state_catalog", H5P_DEFAULT);
    if (states < 0) return AIM_ERR_PARSE;
    hid_t state = -1;
    int32_t rc = AIM_ERR_PARSE;
    int64_t record_count = 0;
    int64_t state_id = -1;
    int32_t selected = -1;
    int32_t solved = -1;
    int32_t converged = -1;
    H5G_info_t group_info;
    int valid = 0;
    if (!aim_native_mra_read_i64_attr(states, "record_count", &record_count) || record_count != 1 ||
        H5Gget_info(states, &group_info) < 0 || group_info.nlinks != 1u) goto done;
    state = H5Gopen2(states, "state_00000000000000000000", H5P_DEFAULT);
    if (state < 0) goto done;
    valid = aim_native_mra_read_i64(state, "state_id", &state_id) &&
            aim_native_mra_read_i32(state, "selected", &selected) &&
            aim_native_mra_read_i32(state, "solved", &solved) &&
            aim_native_mra_read_i32(state, "converged", &converged);
    H5Gclose(state);
    state = -1;
    if (!valid || (selected != 0 && selected != 1) || (solved != 0 && solved != 1) ||
        (converged != 0 && converged != 1)) goto done;
    if (state_id != requested_state_id || selected != 1 || solved != 1 || converged != 1) {
        rc = AIM_ERR_UNSUPPORTED;
        goto done;
    }
    rc = AIM_OK;
done:
    if (state >= 0) H5Gclose(state);
    H5Gclose(states);
    return rc;
}

aim_native_mra_density *aim_h5_load_native_mra_density(
    const char *h5_path,
    int64_t state_id,
    int32_t *status_out)
{
    if (status_out) *status_out = AIM_ERR_ARG;
    if (!h5_path || !*h5_path || state_id < 0) return NULL;

    aim_native_mra_density *density = NULL;
    int32_t rc = AIM_ERR_PARSE;
    hid_t fid = -1, mol = -1, fields = -1;
    hid_t basis = -1, system = -1, rdm = -1, integrals = -1, aim = -1, geometry = -1;
    hid_t orbitals = -1, metadata = -1;
    hid_t mw_basis = -1, native_fields = -1, native_orbitals = -1, native_metadata = -1;
    hid_t density_group = -1;
    int close_mol = 0;
    H5E_auto2_t old_func = NULL;
    void *old_client = NULL;
    int32_t index_base = -1;
    int32_t is_density_source = -1;
    int32_t system_pair_unavailable = -1;
    int32_t rdm_pair_unavailable = -1;
    int32_t no_exchange = -1;
    int32_t has_integrals = -1;
    int32_t has_bie = -1;
    int32_t representation_version = 0;
    int32_t field_schema_version = 0;
    int32_t orbital_schema_version = 0;
    int32_t basis_order = 0;
    int32_t initial_level = 0;
    int32_t max_refine_level = 0;
    int32_t truncate_mode = -1;
    int32_t autorefine = -1;
    int32_t truncate_on_project = -1;
    int32_t orbitals_in_file = 0;
    int32_t n_atoms = 0;
    int64_t orbital_count = -1;
    double threshold = 0.0;
    double cell[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    int32_t boundary_codes[6] = {0, 0, 0, 0, 0, 0};
    hsize_t cell_dims[2] = {3u, 2u};
    hsize_t bc_dims[2] = {3u, 2u};
    hsize_t coord_dims[2] = {0u, 3u};
    char status[64] = {0};
    char orbital_status[64] = {0};
    char unavailable_reason[256] = {0};

    aim_h5_io_lock();
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    fields = aim_h5_open_mol_subgroup_ro_locked(h5_path, "fields", &fid, &mol, &close_mol, &rc);
    if (fields < 0) goto done;
    if (!aim_native_mra_attr_is(fid, "format", "aim_h5") ||
        !aim_native_mra_attr_is(fid, "format_version", "1.0.0") ||
        !aim_native_mra_attr_is(fid, "units", "hartree_atomic_units")) { rc = AIM_ERR_UNSUPPORTED; goto done; }
    if (!aim_native_mra_read_i32_attr(fid, "index_base", &index_base)) { rc = AIM_ERR_PARSE; goto done; }
    if (index_base != 0) { rc = AIM_ERR_UNSUPPORTED; goto done; }

    basis = H5Gopen2(mol, "basis", H5P_DEFAULT);
    system = H5Gopen2(mol, "system", H5P_DEFAULT);
    rdm = H5Gopen2(mol, "rdm", H5P_DEFAULT);
    integrals = H5Gopen2(mol, "integrals", H5P_DEFAULT);
    aim = H5Gopen2(mol, "aim", H5P_DEFAULT);
    geometry = H5Gopen2(mol, "geometry", H5P_DEFAULT);
    orbitals = H5Gopen2(mol, "orbitals", H5P_DEFAULT);
    metadata = H5Gopen2(mol, "metadata", H5P_DEFAULT);
    if (basis < 0 || system < 0 || rdm < 0 || integrals < 0 || aim < 0 || geometry < 0 ||
        orbitals < 0 || metadata < 0) { rc = AIM_ERR_PARSE; goto groups_done; }
    mw_basis = H5Gopen2(basis, "multiwavelet", H5P_DEFAULT);
    native_fields = H5Gopen2(fields, "native_mra", H5P_DEFAULT);
    native_orbitals = H5Gopen2(orbitals, "native_mra", H5P_DEFAULT);
    native_metadata = H5Gopen2(metadata, "native_mra", H5P_DEFAULT);
    if (mw_basis < 0 || native_fields < 0 || native_orbitals < 0 || native_metadata < 0) {
        rc = AIM_ERR_PARSE;
        goto groups_done;
    }

    if (!aim_native_mra_read_i32(system, "is_density_source", &is_density_source) ||
        !aim_native_mra_read_i32(system, "pair_density_unavailable", &system_pair_unavailable) ||
        !aim_native_mra_read_i32(system, "no_exchange", &no_exchange) ||
        !aim_native_mra_read_i32(rdm, "pair_density_unavailable", &rdm_pair_unavailable) ||
        !aim_native_mra_read_i32(integrals, "has_integrals", &has_integrals) ||
        !aim_native_mra_read_i32(aim, "has_bie", &has_bie)) {
        rc = AIM_ERR_PARSE;
        goto groups_done;
    }
    if (is_density_source != 1 || system_pair_unavailable != 1 || rdm_pair_unavailable != 1 ||
        no_exchange != 1 || has_integrals != 0 || has_bie != 0) {
        rc = AIM_ERR_UNSUPPORTED;
        goto groups_done;
    }
    rc = aim_native_mra_selected_state(rdm, state_id);
    if (rc != AIM_OK) goto groups_done;

    if (!aim_native_mra_read_i32(mw_basis, "native_representation_version", &representation_version) ||
        !aim_native_mra_read_i32(native_fields, "schema_version", &field_schema_version) ||
        !aim_native_mra_read_i32(native_orbitals, "schema_version", &orbital_schema_version) ||
        !aim_native_mra_read_i32(mw_basis, "basis_order", &basis_order) ||
        !aim_native_mra_read_i32(mw_basis, "initial_level", &initial_level) ||
        !aim_native_mra_read_i32(mw_basis, "max_refine_level", &max_refine_level) ||
        !aim_native_mra_read_i32(mw_basis, "truncate_mode", &truncate_mode) ||
        !aim_native_mra_read_i32(mw_basis, "autorefine", &autorefine) ||
        !aim_native_mra_read_i32(mw_basis, "truncate_on_project", &truncate_on_project) ||
        !aim_native_mra_read_f64(mw_basis, "mra_threshold", &threshold) ||
        !aim_native_mra_read_i64(native_orbitals, "orbital_count", &orbital_count)) {
        rc = AIM_ERR_PARSE;
        goto groups_done;
    }
    if (representation_version != 1 || field_schema_version != 1 || orbital_schema_version != 1 ||
        !aim_native_mra_string_is(mw_basis, "native_representation", "madness.mra.function") ||
        !aim_native_mra_string_is(mw_basis, "scaling_basis", "normalized_shifted_legendre") ||
        !aim_native_mra_string_is(mw_basis, "coordinate_frame", "madness_oriented_cartesian") ||
        !aim_native_mra_string_is(mw_basis, "coefficient_layout", "C_row_major_xyz_z_fastest") ||
        !aim_native_mra_string_is(mw_basis, "tree_state", "reconstructed") ||
        !aim_native_mra_string_is(native_fields, "representation", "madness.mra.function") ||
        !aim_native_mra_string_is(native_fields, "coordinate_frame", "madness_oriented_cartesian") ||
        !aim_native_mra_string_is(native_orbitals, "representation", "madness.mra.function") ||
        !aim_native_mra_string_is(native_orbitals, "coordinate_frame", "madness_oriented_cartesian") ||
        !aim_native_mra_string_is(native_metadata, "producer", "MADNESS")) {
        rc = AIM_ERR_UNSUPPORTED;
        goto groups_done;
    }
    if (!isfinite(threshold) || threshold <= 0.0 || basis_order < 1 || initial_level < 0 ||
        max_refine_level < initial_level || truncate_mode < 0 || truncate_mode > 3 ||
        (autorefine != 0 && autorefine != 1) || (truncate_on_project != 0 && truncate_on_project != 1) ||
        orbital_count < 0) {
        rc = AIM_ERR_PARSE;
        goto groups_done;
    }
    /* Cell addressing is computed from binary64 source coordinates. Deeper dyadic cells are not reliably
     * distinguishable after normalization and multiplication, even though their integer keys still fit. */
    if (basis_order > AIM_NATIVE_MRA_MAX_ORDER || max_refine_level > 52) {
        rc = AIM_ERR_UNSUPPORTED;
        goto groups_done;
    }
    if (!aim_native_mra_read_string(native_fields, "status", status, sizeof(status))) {
        rc = AIM_ERR_PARSE;
        goto groups_done;
    }
    if (strcmp(status, "available") != 0) {
        if (strcmp(status, "unavailable") != 0 ||
            !aim_native_mra_read_string(native_fields, "unavailable_reason", unavailable_reason,
                                        sizeof(unavailable_reason)) || unavailable_reason[0] == '\0') {
            rc = AIM_ERR_PARSE;
        } else {
            rc = AIM_ERR_UNSUPPORTED;
        }
        goto groups_done;
    }
    if (!aim_native_mra_read_string(native_orbitals, "status", orbital_status, sizeof(orbital_status))) {
        rc = AIM_ERR_PARSE;
        goto groups_done;
    }
    if (strcmp(orbital_status, "available") == 0) {
        if (orbital_count <= 0) { rc = AIM_ERR_PARSE; goto groups_done; }
        orbitals_in_file = 1;
    } else if (strcmp(orbital_status, "unavailable") != 0) {
        rc = AIM_ERR_PARSE;
        goto groups_done;
    }
    if (!orbitals_in_file) {
        unavailable_reason[0] = '\0';
        if (orbital_count != 0 ||
            !aim_native_mra_read_string(native_orbitals, "unavailable_reason", unavailable_reason,
                                        sizeof(unavailable_reason)) || unavailable_reason[0] == '\0') {
            rc = AIM_ERR_PARSE;
            goto groups_done;
        }
    }

    if (!aim_native_mra_string_is(native_metadata, "producer_license", "GPL-2.0-or-later")) {
        rc = AIM_ERR_PARSE;
        goto groups_done;
    }
    if (!aim_native_mra_read_array(mw_basis, "cell_bohr", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 2, cell_dims, cell) ||
        !aim_native_mra_read_array(mw_basis, "boundary_condition_codes", H5T_STD_I32LE, H5T_NATIVE_INT32,
                                   2, bc_dims, boundary_codes)) {
        rc = AIM_ERR_PARSE;
        goto groups_done;
    }
    for (int d = 0; d < 3; ++d) {
        if (!isfinite(cell[2 * d]) || !isfinite(cell[2 * d + 1]) || !(cell[2 * d + 1] > cell[2 * d]) ||
            !isfinite(cell[2 * d + 1] - cell[2 * d])) { rc = AIM_ERR_PARSE; goto groups_done; }
        if (boundary_codes[2 * d] != AIM_NATIVE_MRA_BC_FREE ||
            boundary_codes[2 * d + 1] != AIM_NATIVE_MRA_BC_FREE) {
            rc = AIM_ERR_UNSUPPORTED;
            goto groups_done;
        }
    }
    if (!aim_native_mra_read_i32(geometry, "n_atoms", &n_atoms)) { rc = AIM_ERR_PARSE; goto groups_done; }
    if (n_atoms <= 0 || (size_t)n_atoms > SIZE_MAX / (3u * sizeof(double))) { rc = AIM_ERR_RANGE; goto groups_done; }
    coord_dims[0] = (hsize_t)n_atoms;
    density = (aim_native_mra_density *)calloc(1u, sizeof(*density));
    if (!density) { rc = AIM_ERR_NOMEM; goto groups_done; }
    density->n_centers = n_atoms;
    density->center_xyz = (double *)malloc((size_t)n_atoms * 3u * sizeof(double));
    if (!density->center_xyz) { rc = AIM_ERR_NOMEM; goto groups_done; }
    if (!aim_native_mra_read_array(geometry, "coordinates_bohr", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE,
                                   2, coord_dims, density->center_xyz)) {
        rc = AIM_ERR_PARSE;
        goto groups_done;
    }
    for (int32_t a = 0; a < n_atoms; ++a) for (int d = 0; d < 3; ++d) {
        const double x = density->center_xyz[3 * (size_t)a + (size_t)d];
        if (!isfinite(x) || x < cell[2 * d] || x > cell[2 * d + 1]) { rc = AIM_ERR_PARSE; goto groups_done; }
    }
    density->state_id = state_id;
    density->basis_order = basis_order;
    density->mra_threshold = threshold;
    memcpy(density->cell, cell, sizeof(cell));
    memcpy(density->boundary_codes, boundary_codes, sizeof(boundary_codes));
    density->orbitals_in_file = orbitals_in_file;
    density->orbital_count_in_file = orbital_count;
    density_group = H5Gopen2(native_fields, "density", H5P_DEFAULT);
    if (density_group < 0) { rc = AIM_ERR_PARSE; goto groups_done; }
    rc = aim_native_mra_read_tree(density_group, basis_order, max_refine_level, state_id, density);
    H5Gclose(density_group);
    density_group = -1;

groups_done:
    if (density_group >= 0) H5Gclose(density_group);
    if (metadata >= 0) H5Gclose(metadata);
    if (orbitals >= 0) H5Gclose(orbitals);
    if (geometry >= 0) H5Gclose(geometry);
    if (aim >= 0) H5Gclose(aim);
    if (integrals >= 0) H5Gclose(integrals);
    if (rdm >= 0) H5Gclose(rdm);
    if (system >= 0) H5Gclose(system);
    if (basis >= 0) H5Gclose(basis);
    if (native_metadata >= 0) H5Gclose(native_metadata);
    if (native_orbitals >= 0) H5Gclose(native_orbitals);
    if (native_fields >= 0) H5Gclose(native_fields);
done:
    aim_h5_close_mol_handles(fid, mol, close_mol, fields);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    if (rc != AIM_OK) {
        aim_native_mra_density_destroy(density);
        density = NULL;
    }
    if (status_out) *status_out = rc;
    return density;
}

#else

aim_native_mra_density *aim_h5_load_native_mra_density(
    const char *h5_path,
    int64_t state_id,
    int32_t *status_out)
{
    if (!h5_path || !*h5_path || state_id < 0) {
        if (status_out) *status_out = AIM_ERR_ARG;
        return NULL;
    }
    if (status_out) *status_out = AIM_ERR_UNSUPPORTED;
    return NULL;
}

#endif
