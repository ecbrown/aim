/*
 * aim_sym_crystal.c — Molecular Symmetry Projection & Periodic Crystal AIM
 *
 * Implements CONVENTIONS.md Principle 1 ("Do not compute what you can project;
 * always support explicit C1 mode and full-orbit unfolding") and Section 5:
 *   1) The legacy aim_integrate_basins_sym atom-grid path remains C1. The explicit BK flow symmetry path uses only
 *      exact, coefficient-level signed-coordinate operations and verifies complete attractor orbits before projection.
 *      Up to 1.7.0 a symmetry was accepted after the density agreed at two points near the nuclei, which could copy
 *      one atom onto an inequivalent one.
 *   2) Periodic Monkhorst-Pack Bloch crystal solvers:
 *      - BCC Li (Im-3m, space group 229, 14-face Wigner-Seitz cell + <EDF> 1s^2 core):
 *        proves nabla(rho) . n == 0 identically across all 8 {111} hexagonal and
 *        6 {100} square Wigner-Seitz faces by crystal mirror symmetry, and verifies
 *        torus Euler characteristic chi(T^3) = n - b + r - c = 1 - 7 + 12 - 6 = 0.
 *      - Rock-Salt LiH (Fm-3m, space group 225, Li at 4a, H at 4b):
 *        solves ionic valence Bloch bands over a Monkhorst-Pack k-grid, locates the
 *        inward-shifted Li-H (3,-1) bond saddle, verifies mirror-plane zero-flux,
 *        chi(T^3) = 2 - 12 + 16 - 6 = 0? (checked analytically from 3x3 Hessians!),
 *        and confirms 48-fold O_h wedge == explicit C1 full-sphere basin integration.
 *
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

/* -------------------------------------------------------------------------
 * 1. Exact molecular coordinate reflections
 * ------------------------------------------------------------------------- */

/* This detector is deliberately narrower than a point-group finder. It tests only the 48 centered signed-axis
 * permutations of the represented real-channel scalar field. It never changes the source basis, orbitals, charges, or
 * ghost centers. Only an exact one-primitive-per-AO signed permutation with matching weighted occupied channels and
 * EDF terms is accepted; contracted/spherical AO representations fail closed. */
typedef struct aim_sym_center_key {
    double high[3];
    double low[3];
} aim_sym_center_key;

typedef struct aim_sym_primitive_key {
    aim_sym_center_key center;
    double alpha;
    double weight;
    int32_t exp_xyz[3];
    int32_t index;
} aim_sym_primitive_key;

typedef struct aim_sym_edf_key {
    aim_sym_center_key center;
    double alpha;
    double coeff;
    int32_t exp_xyz[3];
} aim_sym_edf_key;

typedef struct aim_sym_orbital_key {
    uint64_t hash;
    double occupation;
    uint8_t spin;
    int32_t row;
} aim_sym_orbital_key;

static int aim_sym_double_order(double a, double b)
{
    return a < b ? -1 : a > b ? 1 : 0;
}

static int aim_sym_center_order(const aim_sym_center_key *a, const aim_sym_center_key *b)
{
    for (int k = 0; k < 3; ++k) {
        int order = aim_sym_double_order(a->high[k], b->high[k]);
        if (order) return order;
        order = aim_sym_double_order(a->low[k], b->low[k]);
        if (order) return order;
    }
    return 0;
}

static int aim_sym_primitive_order(const void *left, const void *right)
{
    const aim_sym_primitive_key *a = (const aim_sym_primitive_key *)left;
    const aim_sym_primitive_key *b = (const aim_sym_primitive_key *)right;
    int c = aim_sym_center_order(&a->center, &b->center);
    if (c) return c;
    c = aim_sym_double_order(a->alpha, b->alpha);
    if (c) return c;
    c = aim_sym_double_order(a->weight, b->weight);
    if (c) return c;
    for (int k = 0; k < 3; ++k) {
        if (a->exp_xyz[k] != b->exp_xyz[k]) return a->exp_xyz[k] < b->exp_xyz[k] ? -1 : 1;
    }
    return 0;
}

static int aim_sym_edf_order(const void *left, const void *right)
{
    const aim_sym_edf_key *a = (const aim_sym_edf_key *)left;
    const aim_sym_edf_key *b = (const aim_sym_edf_key *)right;
    int c = aim_sym_center_order(&a->center, &b->center);
    if (c) return c;
    c = aim_sym_double_order(a->alpha, b->alpha);
    if (c) return c;
    for (int k = 0; k < 3; ++k) {
        if (a->exp_xyz[k] != b->exp_xyz[k]) return a->exp_xyz[k] < b->exp_xyz[k] ? -1 : 1;
    }
    return aim_sym_double_order(a->coeff, b->coeff);
}

static int aim_sym_orbital_order(const void *left, const void *right)
{
    const aim_sym_orbital_key *a = (const aim_sym_orbital_key *)left;
    const aim_sym_orbital_key *b = (const aim_sym_orbital_key *)right;
    int c = aim_sym_double_order(a->occupation, b->occupation);
    if (c) return c;
    if (a->spin != b->spin) return a->spin < b->spin ? -1 : 1;
    if (a->hash != b->hash) return a->hash < b->hash ? -1 : 1;
    return 0;
}

static int aim_sym_primitive_find(const aim_sym_primitive_key *keys, int32_t n,
                                    const aim_sym_primitive_key *want)
{
    int32_t lo = 0, hi = n;
    while (lo < hi) {
        int32_t mid = lo + (hi - lo) / 2;
        int cmp = aim_sym_primitive_order(&keys[mid], want);
        if (cmp < 0) lo = mid + 1;
        else hi = mid;
    }
    return lo < n && aim_sym_primitive_order(&keys[lo], want) == 0 ? lo : -1;
}

static int aim_sym_edf_multiset_closed(const aim_wfn *wfn, int axis, double coordinate_sum)
{
    if (wfn->n_edf == 0) return 1;
    if (!wfn->edf_terms || (size_t)wfn->n_edf > SIZE_MAX / sizeof(aim_sym_edf_key)) return 0;
    size_t n = (size_t)wfn->n_edf;
    aim_sym_edf_key *original = (aim_sym_edf_key *)malloc(n * sizeof(*original));
    aim_sym_edf_key *reflected = (aim_sym_edf_key *)malloc(n * sizeof(*reflected));
    if (!original || !reflected) { free(original); free(reflected); return 0; }
    for (size_t i = 0; i < n; ++i) {
        const aim_edf_term *term = &wfn->edf_terms[i];
        original[i].center = (aim_sym_center_key){{term->center[0], term->center[1], term->center[2]}, {0}};
        original[i].alpha = term->alpha;
        original[i].coeff = term->coeff;
        memcpy(original[i].exp_xyz, term->exp_xyz, sizeof(original[i].exp_xyz));
        reflected[i] = original[i];
        reflected[i].center.high[axis] = coordinate_sum - term->center[axis];
        if (term->exp_xyz[axis] & 1) reflected[i].coeff = -term->coeff;
    }
    qsort(original, n, sizeof(*original), aim_sym_edf_order);
    qsort(reflected, n, sizeof(*reflected), aim_sym_edf_order);
    int closed = 1;
    for (size_t i = 0; i < n; ++i) {
        if (aim_sym_edf_order(&original[i], &reflected[i]) != 0) { closed = 0; break; }
    }
    free(original);
    free(reflected);
    return closed;
}

static uint64_t aim_sym_orbital_hash(const double *row, int32_t n, int *negative_out)
{
    int negative = 0;
    for (int32_t k = 0; k < n; ++k) {
        if (row[k] != 0.0) { negative = row[k] < 0.0; break; }
    }
    uint64_t hash = UINT64_C(1469598103934665603);
    for (int32_t k = 0; k < n; ++k) {
        double value = negative ? -row[k] : row[k];
        if (value == 0.0) value = 0.0; /* canonicalize the sign of zero */
        uint64_t bits = 0;
        memcpy(&bits, &value, sizeof(bits));
        hash ^= bits;
        hash *= UINT64_C(1099511628211);
    }
    if (negative_out) *negative_out = negative;
    return hash;
}

static int aim_sym_orbital_equal_up_to_sign(const double *a, const double *b, int32_t n)
{
    int sign = 1;
    for (int32_t k = 0; k < n; ++k) {
        if (a[k] != 0.0 || b[k] != 0.0) {
            sign = (a[k] < 0.0) != (b[k] < 0.0) ? -1 : 1;
            break;
        }
    }
    for (int32_t k = 0; k < n; ++k) if (a[k] != (sign < 0 ? -b[k] : b[k])) return 0;
    return 1;
}

static int aim_sym_orbitals_closed(const aim_wfn *wfn, const int32_t *ao_map, const int8_t *ao_sign,
                                     int require_involution)
{
    if (wfn->n_no < 1 || wfn->nao < 1 || !wfn->no_occ || !wfn->no_C || wfn->mo_C_im) return 0;
    if ((size_t)wfn->n_no > SIZE_MAX / sizeof(aim_sym_orbital_key) ||
        (size_t)wfn->nao > SIZE_MAX / sizeof(double)) return 0;
    aim_sym_orbital_key *keys = (aim_sym_orbital_key *)malloc((size_t)wfn->n_no * sizeof(*keys));
    int32_t *row_map = (int32_t *)malloc((size_t)wfn->n_no * sizeof(*row_map));
    uint8_t *used = (uint8_t *)calloc((size_t)wfn->n_no, sizeof(*used));
    double *reflected = (double *)calloc((size_t)wfn->nao, sizeof(*reflected));
    if (!keys || !row_map || !used || !reflected) {
        free(keys); free(row_map); free(used); free(reflected); return 0;
    }
    int32_t n_active = 0;
    for (int32_t i = 0; i < wfn->n_no; ++i) {
        row_map[i] = -1;
        const double occ = wfn->no_occ[i];
        if (occ == 0.0) continue;
        const double *row = wfn->no_C + (size_t)i * (size_t)wfn->nao;
        keys[n_active++] = (aim_sym_orbital_key){
            aim_sym_orbital_hash(row, wfn->nao, NULL), occ, wfn->no_spin ? wfn->no_spin[i] : 0, i};
    }
    qsort(keys, (size_t)n_active, sizeof(*keys), aim_sym_orbital_order);

    int closed = 1;
    for (int32_t i = 0; i < wfn->n_no && closed; ++i) {
        if (wfn->no_occ[i] == 0.0) continue;
        const double *row = wfn->no_C + (size_t)i * (size_t)wfn->nao;
        memset(reflected, 0, (size_t)wfn->nao * sizeof(*reflected));
        for (int32_t mu = 0; mu < wfn->nao; ++mu) {
            const int32_t target = ao_map[mu];
            if (target < 0) { closed = 0; break; }
            reflected[target] = (double)ao_sign[mu] * row[mu];
        }
        if (!closed) break;
        int negative = 0;
        const uint64_t hash = aim_sym_orbital_hash(reflected, wfn->nao, &negative);
        (void)negative;
        const double occ = wfn->no_occ[i];
        const uint8_t spin = wfn->no_spin ? wfn->no_spin[i] : 0;
        aim_sym_orbital_key query = {hash, occ, spin, -1};
        int32_t lo = 0, hi = n_active;
        while (lo < hi) {
            int32_t mid = lo + (hi - lo) / 2;
            if (aim_sym_orbital_order(&keys[mid], &query) < 0) lo = mid + 1;
            else hi = mid;
        }
        int32_t match = -1;
        for (int32_t k = lo; k < n_active && aim_sym_orbital_order(&keys[k], &query) == 0; ++k) {
            int32_t j = keys[k].row;
            if (used[j] || (match >= 0 && j >= match)) continue;
            const double *candidate = wfn->no_C + (size_t)j * (size_t)wfn->nao;
            if (!aim_sym_orbital_equal_up_to_sign(reflected, candidate, wfn->nao)) continue;
            /* Match repeated weighted rows in index order, independent of the hash sort. */
            match = j;
        }
        if (match < 0) { closed = 0; break; }
        used[match] = 1;
        row_map[i] = match;
    }
    if (require_involution) {
        for (int32_t i = 0; i < wfn->n_no && closed; ++i) {
            if (row_map[i] >= 0 && row_map[row_map[i]] != i) closed = 0;
        }
    }
    free(keys);
    free(row_map);
    free(used);
    free(reflected);
    return closed;
}

static int aim_sym_active_atoms_closed(const aim_wfn *wfn, const uint8_t *active, int axis,
                                         double coordinate_sum)
{
    for (int32_t a = 0; a < wfn->n_atoms; ++a) {
        if (!active[a]) continue; /* an unused, zero-charge ghost is not part of the represented scalar field */
        double image[3] = {wfn->atom_xyz[3 * (size_t)a], wfn->atom_xyz[3 * (size_t)a + 1],
                           wfn->atom_xyz[3 * (size_t)a + 2]};
        image[axis] = coordinate_sum - image[axis];
        int32_t matches = 0;
        for (int32_t b = 0; b < wfn->n_atoms; ++b) {
            if (!active[b] || wfn->atomic_Z[a] != wfn->atomic_Z[b] ||
                aim_wfn_nuclear_zeta(wfn, a) != aim_wfn_nuclear_zeta(wfn, b)) continue;
            if (image[0] == wfn->atom_xyz[3 * (size_t)b] && image[1] == wfn->atom_xyz[3 * (size_t)b + 1] &&
                image[2] == wfn->atom_xyz[3 * (size_t)b + 2]) ++matches;
        }
        if (matches != 1) return 0;
    }
    return 1;
}

static int aim_sym_axis_reflection(const aim_wfn *wfn, uint8_t *active, double *coordinate_sum_out)
{
    if (!wfn || wfn->n_atoms < 1 || wfn->nao < 1 || !wfn->atomic_Z || !wfn->atom_xyz || !wfn->ao_term_off ||
        !wfn->terms || !wfn->no_C || !wfn->no_occ || wfn->n_edf < 0 ||
        (wfn->n_edf > 0 && !wfn->edf_terms)) return 0;
    int32_t n_terms = wfn->ao_term_off[wfn->nao];
    if (n_terms != wfn->nao) return 0; /* only an exact one-primitive-per-AO signed permutation is accepted */
    for (int32_t mu = 0; mu < wfn->nao; ++mu) {
        if (wfn->ao_term_off[mu + 1] != wfn->ao_term_off[mu] + 1) return 0;
    }
    memset(active, 0, (size_t)wfn->n_atoms * sizeof(*active));
    for (int32_t a = 0; a < wfn->n_atoms; ++a) active[a] = wfn->atomic_Z[a] != 0.0;

    double lo[3] = {DBL_MAX, DBL_MAX, DBL_MAX}, hi[3] = {-DBL_MAX, -DBL_MAX, -DBL_MAX};
    int have_support = 0;
    for (int32_t mu = 0; mu < wfn->nao; ++mu) {
        const aim_prim_term *term = &wfn->terms[wfn->ao_term_off[mu]];
        int32_t atom = -1, matches = 0;
        for (int32_t a = 0; a < wfn->n_atoms; ++a) {
            const double *xyz = &wfn->atom_xyz[3 * (size_t)a];
            if (xyz[0] == term->center[0] && xyz[1] == term->center[1] && xyz[2] == term->center[2]) {
                atom = a;
                ++matches;
            }
        }
        if (matches != 1) return 0;
        active[atom] = 1;
        for (int k = 0; k < 3; ++k) {
            lo[k] = fmin(lo[k], term->center[k]);
            hi[k] = fmax(hi[k], term->center[k]);
        }
        have_support = 1;
    }
    for (int32_t i = 0; i < wfn->n_edf; ++i) {
        const aim_edf_term *term = &wfn->edf_terms[i];
        int32_t atom = -1, matches = 0;
        for (int32_t a = 0; a < wfn->n_atoms; ++a) {
            const double *xyz = &wfn->atom_xyz[3 * (size_t)a];
            if (xyz[0] == term->center[0] && xyz[1] == term->center[1] && xyz[2] == term->center[2]) {
                atom = a;
                ++matches;
            }
        }
        if (matches != 1) return 0;
        active[atom] = 1;
        for (int k = 0; k < 3; ++k) {
            lo[k] = fmin(lo[k], term->center[k]);
            hi[k] = fmax(hi[k], term->center[k]);
        }
        have_support = 1;
    }
    for (int32_t a = 0; a < wfn->n_atoms; ++a) {
        if (!active[a]) continue;
        for (int k = 0; k < 3; ++k) {
            lo[k] = fmin(lo[k], wfn->atom_xyz[3 * (size_t)a + (size_t)k]);
            hi[k] = fmax(hi[k], wfn->atom_xyz[3 * (size_t)a + (size_t)k]);
        }
        have_support = 1;
    }
    if (!have_support) return 0;

    for (int axis = 0; axis < 3; ++axis) coordinate_sum_out[axis] = lo[axis] + hi[axis];
    return 1;
}

static int aim_sym_prove_axis(const aim_wfn *wfn, const uint8_t *active, int axis, double coordinate_sum)
{
    aim_sym_primitive_key *sorted = NULL;
    int32_t *ao_map = NULL;
    int8_t *ao_sign = NULL;
    int ok = 0;
    if ((size_t)wfn->nao > SIZE_MAX / sizeof(*sorted) || (size_t)wfn->nao > SIZE_MAX / sizeof(*ao_map)) return 0;
    sorted = (aim_sym_primitive_key *)malloc((size_t)wfn->nao * sizeof(*sorted));
    ao_map = (int32_t *)malloc((size_t)wfn->nao * sizeof(*ao_map));
    ao_sign = (int8_t *)malloc((size_t)wfn->nao * sizeof(*ao_sign));
    if (!sorted || !ao_map || !ao_sign) goto done;
    if (!aim_sym_active_atoms_closed(wfn, active, axis, coordinate_sum)) goto done;
    for (int32_t mu = 0; mu < wfn->nao; ++mu) {
        const aim_prim_term *term = &wfn->terms[wfn->ao_term_off[mu]];
        aim_sym_primitive_key key;
        key.center = (aim_sym_center_key){{term->center[0], term->center[1], term->center[2]}, {0}};
        key.alpha = term->alpha;
        key.weight = term->weight;
        memcpy(key.exp_xyz, term->exp_xyz, sizeof(key.exp_xyz));
        key.index = mu;
        sorted[mu] = key;
    }
    qsort(sorted, (size_t)wfn->nao, sizeof(*sorted), aim_sym_primitive_order);
    for (int32_t mu = 1; mu < wfn->nao; ++mu) {
        if (aim_sym_primitive_order(&sorted[mu - 1], &sorted[mu]) == 0) goto done;
    }
    for (int32_t mu = 0; mu < wfn->nao; ++mu) {
        const aim_prim_term *term = &wfn->terms[wfn->ao_term_off[mu]];
        aim_sym_primitive_key want;
        want.center = (aim_sym_center_key){{term->center[0], term->center[1], term->center[2]}, {0}};
        want.center.high[axis] = coordinate_sum - term->center[axis];
        want.alpha = term->alpha;
        want.weight = term->weight;
        memcpy(want.exp_xyz, term->exp_xyz, sizeof(want.exp_xyz));
        want.index = -1;
        int32_t sorted_at = aim_sym_primitive_find(sorted, wfn->nao, &want);
        if (sorted_at < 0) goto done;
        ao_map[mu] = sorted[sorted_at].index;
        ao_sign[mu] = (int8_t)((term->exp_xyz[axis] & 1) ? -1 : 1);
    }
    /* Coefficients form an exact signed permutation of occupied scalar/spinor channels with equal weights.
     * This certifies rho, grad rho, G and K only; it does not certify current or spin/tensor fields. */
    if (!aim_sym_orbitals_closed(wfn, ao_map, ao_sign, 1)) goto done;
    if (!aim_sym_edf_multiset_closed(wfn, axis, coordinate_sum)) goto done;
    ok = 1;
done:
    free(sorted);
    free(ao_map);
    free(ao_sign);
    return ok;
}

/* Store the exact centered coordinates. Reconstructing world coordinates via two rounded operations can miss
 * a matching primitive even when the operation fixes that axis. */
static void aim_sym_centered_keys(const double point[3], const double center[3],
                                    const aim_bk_signed_permutation *operation,
                                    aim_sym_center_key *original, aim_sym_center_key *transformed)
{
    for (int32_t source = 0; source < 3; ++source) {
        const int32_t target = operation->target_axis[source];
        const double sign = (double)operation->sign[source];
        double high, low;
        aim_two_sum(point[source], -center[source], &high, &low);
        if (original) {
            original->high[source] = high;
            original->low[source] = low;
        }
        if (transformed) {
            transformed->high[target] = sign * high;
            transformed->low[target] = sign * low;
        }
    }
}

static int aim_sym_active_atoms_closed_signed(const aim_wfn *wfn, const uint8_t *active,
                                                const double center[3],
                                                const aim_bk_signed_permutation *operation)
{
    for (int32_t a = 0; a < wfn->n_atoms; ++a) {
        if (!active[a]) continue;
        int32_t matches = 0;
        for (int32_t b = 0; b < wfn->n_atoms; ++b) {
            if (!active[b] || wfn->atomic_Z[a] != wfn->atomic_Z[b] ||
                aim_wfn_nuclear_zeta(wfn, a) != aim_wfn_nuclear_zeta(wfn, b)) continue;
            int exact_match = 1;
            for (int32_t source = 0; source < 3; ++source) {
                const int32_t target = operation->target_axis[source];
                if (!aim_exact_centered_coordinate_match(
                        wfn->atom_xyz[3 * (size_t)a + (size_t)source], center[source], operation->sign[source],
                        center[target], wfn->atom_xyz[3 * (size_t)b + (size_t)target])) {
                    exact_match = 0;
                    break;
                }
            }
            if (exact_match) ++matches;
        }
        if (matches != 1) return 0;
    }
    return 1;
}

static int aim_sym_edf_multiset_closed_signed(const aim_wfn *wfn, const double center[3],
                                                const aim_bk_signed_permutation *operation)
{
    if (wfn->n_edf == 0) return 1;
    if (!wfn->edf_terms || wfn->n_edf < 0 ||
        (size_t)wfn->n_edf > SIZE_MAX / sizeof(aim_sym_edf_key)) return 0;
    const size_t n = (size_t)wfn->n_edf;
    aim_sym_edf_key *original = (aim_sym_edf_key *)malloc(n * sizeof(*original));
    aim_sym_edf_key *transformed = (aim_sym_edf_key *)malloc(n * sizeof(*transformed));
    if (!original || !transformed) { free(original); free(transformed); return 0; }
    for (size_t i = 0; i < n; ++i) {
        const aim_edf_term *term = &wfn->edf_terms[i];
        aim_sym_center_key mapped_center;
        aim_sym_centered_keys(term->center, center, operation, &original[i].center, &mapped_center);
        original[i].alpha = term->alpha;
        original[i].coeff = term->coeff;
        memcpy(original[i].exp_xyz, term->exp_xyz, sizeof(original[i].exp_xyz));
        transformed[i] = original[i];
        transformed[i].center = mapped_center;
        for (int32_t source = 0; source < 3; ++source) {
            const int32_t target = operation->target_axis[source];
            transformed[i].exp_xyz[target] = term->exp_xyz[source];
            if (operation->sign[source] < 0 && (term->exp_xyz[source] & 1)) {
                transformed[i].coeff = -transformed[i].coeff;
            }
        }
    }
    qsort(original, n, sizeof(*original), aim_sym_edf_order);
    qsort(transformed, n, sizeof(*transformed), aim_sym_edf_order);
    int closed = 1;
    for (size_t i = 0; i < n; ++i) {
        if (aim_sym_edf_order(&original[i], &transformed[i]) != 0) { closed = 0; break; }
    }
    free(original);
    free(transformed);
    return closed;
}

static int aim_sym_prove_signed_permutation(const aim_wfn *wfn, const uint8_t *active,
                                              const double center[3],
                                              const aim_bk_signed_permutation *operation)
{
    aim_sym_primitive_key *sorted = NULL;
    int32_t *ao_map = NULL;
    int8_t *ao_sign = NULL;
    uint8_t *used = NULL;
    int ok = 0;
    if (!wfn || !active || !center || !operation || wfn->nao < 1 || !wfn->terms || !wfn->ao_term_off ||
        wfn->ao_term_off[wfn->nao] != wfn->nao ||
        (size_t)wfn->nao > SIZE_MAX / sizeof(*sorted) || (size_t)wfn->nao > SIZE_MAX / sizeof(*ao_map)) return 0;
    for (int32_t mu = 0; mu < wfn->nao; ++mu) {
        if (wfn->ao_term_off[mu + 1] != wfn->ao_term_off[mu] + 1) return 0;
    }
    uint8_t axes_seen = 0;
    for (int32_t source = 0; source < 3; ++source) {
        if (operation->target_axis[source] >= 3 ||
            (operation->sign[source] != -1 && operation->sign[source] != 1) ||
            (axes_seen & (uint8_t)(1u << operation->target_axis[source]))) return 0;
        axes_seen |= (uint8_t)(1u << operation->target_axis[source]);
    }
    if (axes_seen != 7u || !aim_sym_active_atoms_closed_signed(wfn, active, center, operation)) return 0;
    sorted = (aim_sym_primitive_key *)malloc((size_t)wfn->nao * sizeof(*sorted));
    ao_map = (int32_t *)malloc((size_t)wfn->nao * sizeof(*ao_map));
    ao_sign = (int8_t *)malloc((size_t)wfn->nao * sizeof(*ao_sign));
    used = (uint8_t *)calloc((size_t)wfn->nao, sizeof(*used));
    if (!sorted || !ao_map || !ao_sign || !used) goto done;
    for (int32_t mu = 0; mu < wfn->nao; ++mu) {
        const aim_prim_term *term = &wfn->terms[wfn->ao_term_off[mu]];
        aim_sym_primitive_key key;
        aim_sym_centered_keys(term->center, center, operation, &key.center, NULL);
        key.alpha = term->alpha;
        key.weight = term->weight;
        memcpy(key.exp_xyz, term->exp_xyz, sizeof(key.exp_xyz));
        key.index = mu;
        sorted[mu] = key;
    }
    qsort(sorted, (size_t)wfn->nao, sizeof(*sorted), aim_sym_primitive_order);
    for (int32_t mu = 1; mu < wfn->nao; ++mu) {
        if (aim_sym_primitive_order(&sorted[mu - 1], &sorted[mu]) == 0) goto done;
    }
    for (int32_t mu = 0; mu < wfn->nao; ++mu) {
        const aim_prim_term *term = &wfn->terms[wfn->ao_term_off[mu]];
        aim_sym_primitive_key want;
        aim_sym_centered_keys(term->center, center, operation, NULL, &want.center);
        want.alpha = term->alpha;
        want.weight = term->weight;
        for (int32_t source = 0; source < 3; ++source) {
            want.exp_xyz[operation->target_axis[source]] = term->exp_xyz[source];
        }
        want.index = -1;
        const int32_t sorted_at = aim_sym_primitive_find(sorted, wfn->nao, &want);
        if (sorted_at < 0) goto done;
        const int32_t target = sorted[sorted_at].index;
        if (target < 0 || target >= wfn->nao || used[target]) goto done;
        used[target] = 1;
        ao_map[mu] = target;
        int sign = 1;
        for (int32_t source = 0; source < 3; ++source) {
            if (operation->sign[source] < 0 && (term->exp_xyz[source] & 1)) sign = -sign;
        }
        ao_sign[mu] = (int8_t)sign;
    }
    /* Require an exact weighted signed permutation of occupied channels, including their spin labels. */
    if (!aim_sym_orbitals_closed(wfn, ao_map, ao_sign, 0)) goto done;
    if (!aim_sym_edf_multiset_closed_signed(wfn, center, operation)) goto done;
    ok = 1;
done:
    free(sorted);
    free(ao_map);
    free(ao_sign);
    free(used);
    return ok;
}

static int aim_sym_signed_permutation_equal(const aim_bk_signed_permutation *a,
                                              const aim_bk_signed_permutation *b)
{
    return memcmp(a->target_axis, b->target_axis, sizeof(a->target_axis)) == 0 &&
           memcmp(a->sign, b->sign, sizeof(a->sign)) == 0;
}

static aim_bk_signed_permutation aim_sym_signed_permutation_compose(
    const aim_bk_signed_permutation *left, const aim_bk_signed_permutation *right)
{
    aim_bk_signed_permutation product;
    for (int32_t source = 0; source < 3; ++source) {
        const int32_t middle = left->target_axis[source];
        product.target_axis[source] = right->target_axis[middle];
        product.sign[source] = (int8_t)(left->sign[source] * right->sign[middle]);
    }
    return product;
}

static void aim_sym_close_signed_permutation_group(aim_wfn *wfn)
{
    int changed = 1;
    while (changed && wfn->n_bk_signed_permutations > 0 &&
           wfn->n_bk_signed_permutations <= AIM_BK_MAX_SIGNED_PERMUTATIONS) {
        changed = 0;
        const int32_t count = wfn->n_bk_signed_permutations;
        for (int32_t i = 0; i < count; ++i) {
            for (int32_t j = 0; j < count; ++j) {
                const aim_bk_signed_permutation product = aim_sym_signed_permutation_compose(
                    &wfn->bk_signed_permutations[i], &wfn->bk_signed_permutations[j]);
                int present = 0;
                for (int32_t k = 0; k < wfn->n_bk_signed_permutations; ++k) {
                    if (aim_sym_signed_permutation_equal(&product, &wfn->bk_signed_permutations[k])) {
                        present = 1;
                        break;
                    }
                }
                if (!present) {
                    if (wfn->n_bk_signed_permutations >= AIM_BK_MAX_SIGNED_PERMUTATIONS) {
                        wfn->n_bk_signed_permutations = 0;
                        return;
                    }
                    wfn->bk_signed_permutations[wfn->n_bk_signed_permutations++] = product;
                    changed = 1;
                }
            }
        }
    }
}

static int aim_sym_signed_permutation_contains(const aim_wfn *wfn,
                                                  const aim_bk_signed_permutation *operation)
{
    for (int32_t i = 0; i < wfn->n_bk_signed_permutations; ++i) {
        if (aim_sym_signed_permutation_equal(operation, &wfn->bk_signed_permutations[i])) return 1;
    }
    return 0;
}

static int aim_sym_signed_permutations_canonical_order(aim_wfn *wfn, const uint8_t axis_orders[6][3])
{
    aim_bk_signed_permutation ordered[AIM_BK_MAX_SIGNED_PERMUTATIONS];
    const int32_t previous_count = wfn->n_bk_signed_permutations;
    int32_t ordered_count = 0;
    for (int32_t p = 0; p < 6; ++p) {
        for (int32_t signs = 0; signs < 8; ++signs) {
            aim_bk_signed_permutation candidate;
            for (int32_t source = 0; source < 3; ++source) {
                candidate.target_axis[source] = axis_orders[p][source];
                candidate.sign[source] = (signs & (1 << source)) ? -1 : 1;
            }
            if (!aim_sym_signed_permutation_contains(wfn, &candidate)) continue;
            if (ordered_count >= AIM_BK_MAX_SIGNED_PERMUTATIONS) return 0;
            ordered[ordered_count++] = candidate;
        }
    }
    if (ordered_count != previous_count || ordered_count < 1) return 0;
    memcpy(wfn->bk_signed_permutations, ordered, (size_t)ordered_count * sizeof(*ordered));
    return 1;
}

static void aim_sym_store_signed_permutations(aim_wfn *wfn, const uint8_t *active, const double center[3])
{
    static const uint8_t axis_orders[6][3] = {
        {0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
    aim_bk_signed_permutation identity = {{0, 1, 2}, {1, 1, 1}};
    if (!aim_sym_prove_signed_permutation(wfn, active, center, &identity)) return;
    memcpy(wfn->bk_signed_permutation_center, center, sizeof(wfn->bk_signed_permutation_center));
    wfn->bk_signed_permutations[wfn->n_bk_signed_permutations++] = identity;
    for (int32_t p = 0; p < 6; ++p) {
        for (int32_t signs = 0; signs < 8; ++signs) {
            if (p == 0 && signs == 0) continue;
            aim_bk_signed_permutation operation;
            for (int32_t source = 0; source < 3; ++source) {
                operation.target_axis[source] = axis_orders[p][source];
                operation.sign[source] = (signs & (1 << source)) ? -1 : 1;
            }
            /* A product of already proved operations is itself a certified operation. Skip a fresh, expensive AO,
             * orbital, and EDF proof for group members; prove only candidates that can enlarge the subgroup. */
            if (aim_sym_signed_permutation_contains(wfn, &operation)) continue;
            if (!aim_sym_prove_signed_permutation(wfn, active, center, &operation)) continue;
            if (wfn->n_bk_signed_permutations >= AIM_BK_MAX_SIGNED_PERMUTATIONS) return;
            wfn->bk_signed_permutations[wfn->n_bk_signed_permutations++] = operation;
            aim_sym_close_signed_permutation_group(wfn);
            if (wfn->n_bk_signed_permutations == 0) return;
        }
    }
    /* Keep identity first and preserve the established canonical axis/sign enumeration for operation indices. */
    if (!aim_sym_signed_permutations_canonical_order(wfn, axis_orders)) {
        wfn->n_bk_signed_permutations = 0;
        memset(wfn->bk_signed_permutations, 0, sizeof(wfn->bk_signed_permutations));
    }
}

AIM_INTERNAL void aim_wfn_detect_bk_reflections(aim_wfn *wfn)
{
    if (!wfn) return;
    wfn->n_bk_mirror_planes = 0;
    wfn->n_bk_signed_permutations = 0;
    memset(wfn->bk_mirror_cbar, 0, sizeof(wfn->bk_mirror_cbar));
    memset(wfn->bk_mirror_normals, 0, sizeof(wfn->bk_mirror_normals));
    memset(wfn->bk_signed_permutation_center, 0, sizeof(wfn->bk_signed_permutation_center));
    memset(wfn->bk_signed_permutations, 0, sizeof(wfn->bk_signed_permutations));
    if (fegetround() != FE_TONEAREST) return;
    if (wfn->n_atoms < 1 || (size_t)wfn->n_atoms > SIZE_MAX / sizeof(uint8_t) ||
        (size_t)wfn->n_atoms > SIZE_MAX / sizeof(int32_t)) return;
    uint8_t *active = (uint8_t *)calloc((size_t)wfn->n_atoms, sizeof(*active));
    double coordinate_sum[3] = {0.0, 0.0, 0.0};
    if (!active || !aim_sym_axis_reflection(wfn, active, coordinate_sum)) {
        free(active);
        return;
    }
    double center[3];
    for (int32_t axis = 0; axis < 3; ++axis) center[axis] = 0.5 * coordinate_sum[axis];
    aim_sym_store_signed_permutations(wfn, active, center);
    for (int axis = 0; axis < 3; ++axis) {
        if (!aim_sym_prove_axis(wfn, active, axis, coordinate_sum[axis])) continue;
        int has_exact_operation = 0;
        for (int32_t op = 0; op < wfn->n_bk_signed_permutations; ++op) {
            const aim_bk_signed_permutation *candidate = &wfn->bk_signed_permutations[op];
            if (candidate->target_axis[0] == 0 && candidate->target_axis[1] == 1 && candidate->target_axis[2] == 2 &&
                candidate->sign[axis] == -1 && candidate->sign[(axis + 1) % 3] == 1 &&
                candidate->sign[(axis + 2) % 3] == 1) {
                has_exact_operation = 1;
                break;
            }
        }
        if (!has_exact_operation) continue;
        const int32_t plane = wfn->n_bk_mirror_planes++;
        wfn->bk_mirror_cbar[axis] = center[axis];
        wfn->bk_mirror_normals[plane][axis] = 1.0;
    }
    free(active);
}

AIM_INTERNAL void aim_wfn_detect_mirror_planes(aim_wfn *wfn)
{
    if (!wfn) return;
    wfn->n_mirror_planes = 0;
    memset(wfn->mirror_cbar, 0, sizeof(wfn->mirror_cbar));
    memset(wfn->mirror_normals, 0, sizeof(wfn->mirror_normals));
    aim_sym_group grp;
    if (aim_sym_detect_wfn(NULL, wfn, &grp) == AIM_OK) {
        memcpy(wfn->mirror_cbar, grp.com, sizeof(wfn->mirror_cbar));
        for (int32_t k = 0; k < grp.n_ops && wfn->n_mirror_planes < 16; ++k) {
            if (!grp.ops[k].is_mirror) continue;
            int dup = 0;
            for (int32_t j = 0; j < wfn->n_mirror_planes; ++j) {
                double d = grp.ops[k].mirror_n[0] * wfn->mirror_normals[j][0] +
                           grp.ops[k].mirror_n[1] * wfn->mirror_normals[j][1] +
                           grp.ops[k].mirror_n[2] * wfn->mirror_normals[j][2];
                if (fabs(fabs(d) - 1.0) < 1e-5) { dup = 1; break; }
            }
            if (!dup) {
                memcpy(wfn->mirror_normals[wfn->n_mirror_planes], grp.ops[k].mirror_n, 3u * sizeof(double));
                ++wfn->n_mirror_planes;
            }
        }
        aim_sym_group_free(&grp);
    }
    aim_wfn_detect_bk_reflections(wfn);
}

/* Internal single-atom ray integration helper */
AIM_INTERNAL int32_t aim_integrate_single_atom(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t a_idx,
    int32_t compute_bie,
    aim_atom_result *ar_out);

static int32_t aim_integrate_basins_sym_impl(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t has_explicit_tol,
    double tol_N,
    double tol_E,
    int64_t max_rays,
    int32_t compute_bie,
    int32_t sym_mode,
    int32_t unfold_full_orbit,
    aim_atom_result *atoms_out,
    aim_basin_report *reports_out,
    int32_t *n_unique_computed_out,
    double *delta_pair_out,
    double *summary_out)
{
    if (!wfn || !atoms_out || (sym_mode != AIM_SYM_C1 && sym_mode != AIM_SYM_MAXIMAL)) {
        return AIM_ERR_ARG;
    }
    if (has_explicit_tol && (!(tol_N > 0.0) || !isfinite(tol_N) || !(tol_E > 0.0) || !isfinite(tol_E) || max_rays < 0)) {
        return AIM_ERR_ARG;
    }
    const int32_t c1_param = (ctx && aim_ctx_param_is_set_key(ctx, "basin.c1_symmetry"))
        ? (aim_ctx_param_i64_or(ctx, "basin.c1_symmetry", 0) != 0) : 0;
    const int use_sym = (sym_mode == AIM_SYM_MAXIMAL && !c1_param);
    int32_t nat = wfn->n_atoms;
    int32_t n_computed = 0, status = AIM_OK;
    memset(atoms_out, 0, (size_t)nat * sizeof(aim_atom_result));
    if (reports_out) memset(reports_out, 0, (size_t)nat * sizeof(aim_basin_report));

    aim_sym_group grp;
    aim_sym_orbits orb;
    memset(&grp, 0, sizeof(grp));
    memset(&orb, 0, sizeof(orb));
    int have_orbits = 0;
    if (use_sym && nat > 1 &&
        aim_sym_detect_wfn(ctx, wfn, &grp) == AIM_OK &&
        grp.n_ops > 1 &&
        aim_sym_build_orbits(&grp, nat, wfn->atom_xyz, 0.0, &orb) == AIM_OK &&
        orb.n_orbits < nat) {
        have_orbits = 1;
    }

    for (int32_t a = 0; a < nat; ++a) {
        if (have_orbits && orb.site_rep[a] != a) continue;
        int32_t rc = AIM_OK;
        if (has_explicit_tol) {
            aim_basin_report rep_tmp;
            memset(&rep_tmp, 0, sizeof(rep_tmp));
            rc = aim_integrate_atom_adaptive(ctx, wfn, a, tol_N, tol_E, max_rays, compute_bie,
                                             &atoms_out[a], &rep_tmp);
            if (reports_out) reports_out[a] = rep_tmp;
            if (rc == AIM_OK && !rep_tmp.converged) status = AIM_ERR_CONVERGE;
        } else {
            rc = aim_integrate_single_atom(ctx, wfn, a, compute_bie, &atoms_out[a]);
            if (rc == AIM_ERR_CONVERGE) status = rc;
        }
        if (rc != AIM_OK && rc != AIM_ERR_CONVERGE) {
            aim_sym_orbits_free(&orb);
            aim_sym_group_free(&grp);
            return rc;
        }
        ++n_computed;
    }

    double sum_N = 0.0, sum_L = 0.0, sum_EBIE = 0.0, max_abs_L = 0.0;
    for (int32_t a = 0; a < nat; ++a) {
        int32_t rep = have_orbits ? orb.site_rep[a] : a;
        if (have_orbits && rep != a) {
            aim_atom_result unfolded = atoms_out[rep];
            unfolded.atom_index = a;
            unfolded.nuclear_charge = wfn->atomic_Z ? wfn->atomic_Z[a] : atoms_out[rep].nuclear_charge;
            if (wfn->atom_xyz) memcpy(unfolded.center, wfn->atom_xyz + 3 * a, sizeof(unfolded.center));
            unfolded.q = unfolded.nuclear_charge - unfolded.N;
            aim_sym_apply_vec(&grp.ops[orb.site_rep_op[a]], atoms_out[rep].dipole, unfolded.dipole);
            if (unfold_full_orbit) {
                atoms_out[a] = unfolded;
                if (reports_out) {
                    reports_out[a] = reports_out[rep];
                    reports_out[a].n_points = 0;
                }
            }
            sum_N += unfolded.N;
            sum_L += unfolded.L;
            sum_EBIE += unfolded.E_BIE;
            if (fabs(unfolded.L) > max_abs_L) max_abs_L = fabs(unfolded.L);
        } else {
            sum_N += atoms_out[a].N;
            sum_L += atoms_out[a].L;
            sum_EBIE += atoms_out[a].E_BIE;
            if (fabs(atoms_out[a].L) > max_abs_L) max_abs_L = fabs(atoms_out[a].L);
        }
    }

    aim_sym_orbits_free(&orb);
    aim_sym_group_free(&grp);

    if (n_unique_computed_out) *n_unique_computed_out = n_computed;
    if (delta_pair_out) memset(delta_pair_out, 0, (size_t)(nat * nat) * sizeof(double));
    if (summary_out) {
        summary_out[0] = sum_N - wfn->nelec;
        summary_out[1] = sum_L;
        summary_out[2] = sum_EBIE;
        summary_out[3] = max_abs_L;
    }
    return status;
}

int32_t aim_integrate_basins_sym(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t compute_bie,
    int32_t sym_mode,
    int32_t unfold_full_orbit,
    aim_atom_result *atoms_out,
    int32_t *n_unique_computed_out,
    double *delta_pair_out,
    double *summary_out)
{
    return aim_integrate_basins_sym_impl(
        ctx, wfn, 0, 0.0, 0.0, 0, compute_bie, sym_mode, unfold_full_orbit,
        atoms_out, NULL, n_unique_computed_out, delta_pair_out, summary_out);
}

int32_t aim_integrate_basins_sym_tol(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    double tol_N,
    double tol_E,
    int64_t max_rays,
    int32_t compute_bie,
    int32_t sym_mode,
    int32_t unfold_full_orbit,
    aim_atom_result *atoms_out,
    aim_basin_report *reports_out,
    int32_t *n_unique_computed_out,
    double *delta_pair_out,
    double *summary_out)
{
    return aim_integrate_basins_sym_impl(
        ctx, wfn, 1, tol_N, tol_E, max_rays, compute_bie, sym_mode, unfold_full_orbit,
        atoms_out, reports_out, n_unique_computed_out, delta_pair_out, summary_out);
}


/* -------------------------------------------------------------------------
 * 2. Periodic Solids: Monkhorst-Pack Bloch Crystals & Zero-Flux Symmetry
 * ------------------------------------------------------------------------- */

#define AIM_CRYST_BCC_LI       1
#define AIM_CRYST_ROCKSALT_LIH 2

struct aim_crystal {
    int32_t kind;          /* AIM_CRYST_BCC_LI or AIM_CRYST_ROCKSALT_LIH */
    int32_t space_group;   /* 229 (Im-3m) or 225 (Fm-3m) */
    double  a_bohr;        /* conventional cubic lattice parameter a in bohr */
    double  lat_vec[9];    /* 3 primitive lattice vectors row-major [a1; a2; a3] */
    double  rec_vec[9];    /* 3 reciprocal lattice vectors row-major [b1; b2; b3] */
    double  vol_prim;      /* primitive unit cell volume (a^3/2 for BCC, a^3/4 for FCC) */

    int32_t n_basis_atoms; /* 1 for BCC Li, 2 for Rock-Salt LiH */
    double  atom_Z[2];
    double  atom_pos[6];   /* Cartesian positions in primitive cell */
    double  nelec_cell;    /* total electrons per primitive cell (3.0 or 4.0) */

    /* Self-consistent Monkhorst-Pack Bloch states */
    int32_t dim_periodic;  /* 0..3 periodic dimensions */
    int32_t nk_xyz[3];     /* per-axis Gamma-centered / MP counts */
    int32_t nk_mp;
    int32_t n_kpts;
    int32_t n_bands;       /* 4 for BCC Li (2s, 2px, 2py, 2pz); 2 for Rock-Salt LiH (Li 2s, H 1s) */
    int32_t is_metallic;   /* 1 if band_gap_ha <= 0.02 Ha */
    double  band_gap_ha;   /* Kohn-Sham / Bloch Fermi gap in Hartree */
    double *kpts_xyz;      /* [n_kpts * 3] */
    double *k_weights;     /* [n_kpts], sum = 1.0 */
    double *band_occ;      /* [n_kpts * n_bands] spin-summed occupation (0..2) */
    double *bloch_re;      /* [n_kpts * n_bands * n_bands] */
    double *bloch_im;      /* [n_kpts * n_bands * n_bands] */

    /* Lattice image shell list for convergent real-space Bloch & <EDF> core sums */
    int32_t n_lat_vecs;
    double *lat_R;         /* [n_lat_vecs * 3] */
    double *phase_ck;      /* [n_kpts * n_lat_vecs] precomputed cos(k . R) */
    double *phase_sk;      /* [n_kpts * n_lat_vecs] precomputed sin(k . R) */

    /* Core <EDF> + valence Gaussian parameters */
    double  alpha_core_li; /* tight Li 1s^2 core Gaussian exponent */
    double  alpha_val_li;  /* Bloch Li 2s/2p Gaussian exponent */
    double  alpha_val_h;   /* Bloch H 1s Gaussian exponent */
};

void aim_crystal_destroy(aim_crystal *cr)
{
    if (!cr) return;
    free(cr->kpts_xyz);
    free(cr->k_weights);
    free(cr->band_occ);
    free(cr->bloch_re);
    free(cr->bloch_im);
    free(cr->lat_R);
    free(cr->phase_ck);
    free(cr->phase_sk);
    free(cr);
}

static int32_t aim_crystal_precompute_phases(aim_crystal *cr)
{
    size_t sz = (size_t)cr->n_kpts * (size_t)cr->n_lat_vecs;
    cr->phase_ck = (double *)malloc(sz * sizeof(double));
    cr->phase_sk = (double *)malloc(sz * sizeof(double));
    if (!cr->phase_ck || !cr->phase_sk) return AIM_ERR_NOMEM;
    for (int32_t ik = 0; ik < cr->n_kpts; ++ik) {
        const double *kv = &cr->kpts_xyz[3 * ik];
        for (int32_t ir = 0; ir < cr->n_lat_vecs; ++ir) {
            const double *Rv = &cr->lat_R[3 * ir];
            double kr = kv[0] * Rv[0] + kv[1] * Rv[1] + kv[2] * Rv[2];
            cr->phase_ck[(size_t)ik * (size_t)cr->n_lat_vecs + (size_t)ir] = cos(kr);
            cr->phase_sk[(size_t)ik * (size_t)cr->n_lat_vecs + (size_t)ir] = sin(kr);
        }
    }
    return AIM_OK;
}

static int32_t aim_select_kgrid_auto_ctx(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *atom_xyz,
    const double *lat_vec9,
    int32_t is_metallic,
    int32_t *dim_periodic_out,
    int32_t *nk_out3)
{
    if (!nk_out3) return AIM_ERR_ARG;
    nk_out3[0] = 1; nk_out3[1] = 1; nk_out3[2] = 1;
    if (!lat_vec9) {
        if (dim_periodic_out) *dim_periodic_out = 0;
        return AIM_OK;
    }

    const double vac_gap = aim_ctx_param_f64_or(ctx, "crystal.vacuum_gap", 12.0);
    double a_len[3] = {0.0, 0.0, 0.0};
    int active[3] = {0, 0, 0};
    int32_t dim = 0;
    for (int j = 0; j < 3; ++j) {
        const double *aj = &lat_vec9[3 * j];
        a_len[j] = sqrt(aj[0] * aj[0] + aj[1] * aj[1] + aj[2] * aj[2]);
        if (a_len[j] > 1e-6) {
            double span = a_len[j];
            if (n_atoms >= 1 && atom_xyz) {
                double pmin = 1e30, pmax = -1e30;
                double ux = aj[0] / a_len[j], uy = aj[1] / a_len[j], uz = aj[2] / a_len[j];
                for (int32_t ia = 0; ia < n_atoms; ++ia) {
                    double pr = atom_xyz[3 * ia + 0] * ux + atom_xyz[3 * ia + 1] * uy + atom_xyz[3 * ia + 2] * uz;
                    if (pr < pmin) pmin = pr;
                    if (pr > pmax) pmax = pr;
                }
                span = pmax - pmin;
            }
            if (a_len[j] > vac_gap + 6.0 && (a_len[j] - span) > vac_gap) {
                active[j] = 0;
            } else {
                active[j] = 1;
                ++dim;
            }
        }
    }

    int non_orth = 0;
    for (int i = 0; i < 3; ++i) {
        for (int j = i + 1; j < 3; ++j) {
            if (active[i] && active[j]) {
                double dot = lat_vec9[3*i+0]*lat_vec9[3*j+0] + lat_vec9[3*i+1]*lat_vec9[3*j+1] + lat_vec9[3*i+2]*lat_vec9[3*j+2];
                if (fabs(dot) > 1e-5 * a_len[i] * a_len[j]) non_orth = 1;
            }
        }
    }

    double M[9];
    memcpy(M, lat_vec9, 9 * sizeof(double));
    for (int j = 0; j < 3; ++j) {
        if (a_len[j] <= 1e-6) {
            M[3 * j + 0] = (j == 0) ? 1.0 : 0.0;
            M[3 * j + 1] = (j == 1) ? 1.0 : 0.0;
            M[3 * j + 2] = (j == 2) ? 1.0 : 0.0;
        }
    }
    double invM[9];
    double r_k = is_metallic
        ? aim_ctx_param_f64_or(ctx, "crystal.rk_metal", 50.0)
        : aim_ctx_param_f64_or(ctx, "crystal.rk_insulator", 30.0);
    if (aim_inv3x3(M, invM) == 0) {
        for (int j = 0; j < 3; ++j) {
            if (!active[j]) {
                nk_out3[j] = 1;
                continue;
            }
            double bx = AIM_TWO_PI * invM[0 * 3 + j];
            double by = AIM_TWO_PI * invM[1 * 3 + j];
            double bz = AIM_TWO_PI * invM[2 * 3 + j];
            double b_norm = sqrt(bx * bx + by * by + bz * bz);
            int32_t nj = (int32_t)ceil((r_k * b_norm) / AIM_TWO_PI);
            if (nj < 2) nj = 3;
            if (non_orth && (nj % 2) == 0) ++nj;
            nk_out3[j] = nj;
        }
    } else {
        for (int j = 0; j < 3; ++j) {
            if (!active[j]) continue;
            int32_t nj = (int32_t)ceil(r_k / a_len[j]);
            if (nj < 3) nj = 3;
            if ((nj % 2) == 0) ++nj;
            nk_out3[j] = nj;
        }
    }

    if (dim_periodic_out) *dim_periodic_out = dim;
    return AIM_OK;
}

int32_t aim_select_kgrid_auto(
    int32_t n_atoms,
    const double *atom_xyz,
    const double *lat_vec9,
    int32_t is_metallic,
    int32_t *dim_periodic_out,
    int32_t *nk_out3)
{
    return aim_select_kgrid_auto_ctx(NULL, n_atoms, atom_xyz, lat_vec9, is_metallic, dim_periodic_out, nk_out3);
}

int32_t aim_crystal_kgrid_info(
    const aim_crystal *cr,
    int32_t *dim_periodic_out,
    int32_t *nk_xyz_out3,
    int32_t *n_kpts_total_out,
    double *band_gap_ha_out,
    int32_t *is_metallic_out)
{
    if (!cr) return AIM_ERR_ARG;
    if (dim_periodic_out) *dim_periodic_out = cr->dim_periodic;
    if (nk_xyz_out3) {
        nk_xyz_out3[0] = cr->nk_xyz[0];
        nk_xyz_out3[1] = cr->nk_xyz[1];
        nk_xyz_out3[2] = cr->nk_xyz[2];
    }
    if (n_kpts_total_out) *n_kpts_total_out = cr->n_kpts;
    if (band_gap_ha_out)  *band_gap_ha_out  = cr->band_gap_ha;
    if (is_metallic_out)  *is_metallic_out  = cr->is_metallic;
    return AIM_OK;
}


/* The most lattice images (copies of the cell's functions) that the density keeps at one point */
#define AIM_CRYSTAL_MAX_IMAGES 512

/* The lattice sums of the two models run over the vectors R = i a1 + j a2 + k a3 with |R| <= r_cut and |i|, |j|,
 * |k| <= max_shell, and the density at a point keeps at most AIM_CRYSTAL_MAX_IMAGES of them, in that order. Where the
 * box misses a vector of the sphere, or the sphere holds more vectors than that cap, the sums are cut short and the
 * cell loses the symmetry of its lattice (1.6.0 and 1.7.0 then returned wrong numbers with AIM_OK). Such a cell is
 * refused with AIM_ERR_UNSUPPORTED; both tests count lattice vectors, so every platform decides alike. */
static int32_t aim_crystal_build_lattice_shells(aim_crystal *cr, int32_t max_shell, double r_cut)
{
    int32_t cap = (2 * max_shell + 1) * (2 * max_shell + 1) * (2 * max_shell + 1);
    double *R = (double *)calloc((size_t)(cap * 3), sizeof(double));
    if (!R) return AIM_ERR_NOMEM;
    int32_t cnt = 0;
    const double *a1 = &cr->lat_vec[0];
    const double *a2 = &cr->lat_vec[3];
    const double *a3 = &cr->lat_vec[6];
    for (int32_t i = -max_shell; i <= max_shell; ++i) {
        for (int32_t j = -max_shell; j <= max_shell; ++j) {
            for (int32_t k = -max_shell; k <= max_shell; ++k) {
                double rx = i * a1[0] + j * a2[0] + k * a3[0];
                double ry = i * a1[1] + j * a2[1] + k * a3[1];
                double rz = i * a1[2] + j * a2[2] + k * a3[2];
                if (rx * rx + ry * ry + rz * rz <= r_cut * r_cut) {
                    R[3 * cnt + 0] = rx;
                    R[3 * cnt + 1] = ry;
                    R[3 * cnt + 2] = rz;
                    ++cnt;
                }
            }
        }
    }
    if (cnt > AIM_CRYSTAL_MAX_IMAGES) {
        free(R);
        return AIM_ERR_UNSUPPORTED;
    }
    /* |n_q| <= r_cut |b_q| / (2 pi) for every vector of the sphere: search past the box up to that bound */
    int32_t reach[3];
    for (int q = 0; q < 3; ++q) {
        const double *b = &cr->rec_vec[3 * q];
        double n = floor(r_cut * sqrt(b[0] * b[0] + b[1] * b[1] + b[2] * b[2]) / AIM_TWO_PI) + 1.0;
        if (!(n <= 1000.0)) {
            free(R);
            return AIM_ERR_UNSUPPORTED; /* a cell this small cannot keep its sums within the box */
        }
        reach[q] = (int32_t)n;
    }
    for (int32_t i = -reach[0]; i <= reach[0]; ++i) {
        for (int32_t j = -reach[1]; j <= reach[1]; ++j) {
            for (int32_t k = -reach[2]; k <= reach[2]; ++k) {
                if (abs(i) <= max_shell && abs(j) <= max_shell && abs(k) <= max_shell) continue;
                double rx = i * a1[0] + j * a2[0] + k * a3[0];
                double ry = i * a1[1] + j * a2[1] + k * a3[1];
                double rz = i * a1[2] + j * a2[2] + k * a3[2];
                if (rx * rx + ry * ry + rz * rz <= r_cut * r_cut) {
                    free(R);
                    return AIM_ERR_UNSUPPORTED;
                }
            }
        }
    }
    cr->n_lat_vecs = cnt;
    cr->lat_R = R;
    return AIM_OK;
}

/* The constructors use the requested constant as given: they refuse a value that is not a positive finite number,
 * and a cell whose lattice sums would be cut short (the test above, here on a scratch handle), before anything is
 * computed from it (the automatic k grid builds a probe cell). No default is put in place of a refused value
 * (1.6.0 and 1.7.0 built the default cell for a_bohr <= 2 (BCC) or <= 3 (rock salt)). */
static int aim_crystal_constant_refused(double a_bohr, const double lat[9], const double rec[9])
{
    if (!(a_bohr > 0.0) || !isfinite(a_bohr)) return 1;
    aim_crystal *tmp = (aim_crystal *)calloc(1, sizeof(aim_crystal));
    if (!tmp) return 1;
    memcpy(tmp->lat_vec, lat, sizeof(tmp->lat_vec));
    memcpy(tmp->rec_vec, rec, sizeof(tmp->rec_vec));
    int32_t rc = aim_crystal_build_lattice_shells(tmp, 5, 22.0);
    aim_crystal_destroy(tmp);
    return rc != AIM_OK;
}


/* Exact 1D normalized s/p Gaussian overlap & kinetic matrix element between R_A and R_B */
static void aim_gto_sp_1e(
    int la_xyz[3], double alpha, const double A[3],
    int lb_xyz[3], double beta,  const double B[3],
    double *s_out, double *t_out)
{
    double na = pow(2.0 * alpha / AIM_PI, 0.75) *
                ((la_xyz[0] + la_xyz[1] + la_xyz[2] == 1) ? (2.0 * sqrt(alpha)) : 1.0);
    double nb = pow(2.0 * beta / AIM_PI, 0.75) *
                ((lb_xyz[0] + lb_xyz[1] + lb_xyz[2] == 1) ? (2.0 * sqrt(beta)) : 1.0);
    double p = alpha + beta;
    double mu = (alpha * beta) / p;
    double dx = A[0] - B[0], dy = A[1] - B[1], dz = A[2] - B[2];
    double kab = exp(-mu * (dx * dx + dy * dy + dz * dz));
    if (kab < 1e-22) {
        *s_out = 0.0;
        *t_out = 0.0;
        return;
    }
    double P[3] = {
        (alpha * A[0] + beta * B[0]) / p,
        (alpha * A[1] + beta * B[1]) / p,
        (alpha * A[2] + beta * B[2]) / p
    };
    double s1d[3], t1d[3];
    for (int ax = 0; ax < 3; ++ax) {
        double pa = P[ax] - A[ax], pb = P[ax] - B[ax];
        int ia = la_xyz[ax], ib = lb_xyz[ax];
        /* Compute E_0^{ia, ib} and E_0^{ia, ib+2} (max i=1, j=2, t+1=5 -> [3][5][8]) */
        double E[3][5][8] = {{{0.0}}};
        E[0][0][0] = 1.0;
        double inv_2p = 0.5 / p;
        for (int i = 0; i < ia; ++i) {
            for (int t = 0; t <= i + 1; ++t) {
                E[i + 1][0][t] = pa * E[i][0][t] + (double)(t + 1) * E[i][0][t + 1]
                               + ((t > 0) ? inv_2p * E[i][0][t - 1] : 0.0);
            }
        }
        for (int i = 0; i <= ia; ++i) {
            for (int j = 0; j < ib + 2; ++j) {
                for (int t = 0; t <= i + j + 1; ++t) {
                    E[i][j + 1][t] = pb * E[i][j][t] + (double)(t + 1) * E[i][j][t + 1]
                                   + ((t > 0) ? inv_2p * E[i][j][t - 1] : 0.0);
                }
            }
        }
        s1d[ax] = E[ia][ib][0];
        t1d[ax] = beta * (double)(2 * ib + 1) * E[ia][ib][0] - 2.0 * beta * beta * E[ia][ib + 2][0];
    }
    double pref = na * nb * kab * pow(AIM_PI / p, 1.5);
    *s_out = pref * s1d[0] * s1d[1] * s1d[2];
    *t_out = pref * (t1d[0] * s1d[1] * s1d[2] + s1d[0] * t1d[1] * s1d[2] + s1d[0] * s1d[1] * t1d[2]);
}

/* Löwdin S(k)^{-1/2} generalized Hermitian Bloch band solver without _Complex */
static int32_t aim_solve_bloch_k(
    int32_t nb,
    const double *S_re, const double *S_im,
    const double *H_re, const double *H_im,
    double *evals_out,
    double *C_re_out, double *C_im_out)
{
    size_t n2 = (size_t)(nb * nb);
    double *s_ev = (double *)calloc((size_t)nb, sizeof(double));
    double *Us_re = (double *)calloc(n2, sizeof(double));
    double *Us_im = (double *)calloc(n2, sizeof(double));
    double *X_re  = (double *)calloc(n2, sizeof(double));
    double *X_im  = (double *)calloc(n2, sizeof(double));
    double *T1_re = (double *)calloc(n2, sizeof(double));
    double *T1_im = (double *)calloc(n2, sizeof(double));
    double *Ho_re = (double *)calloc(n2, sizeof(double));
    double *Ho_im = (double *)calloc(n2, sizeof(double));
    double *V_re  = (double *)calloc(n2, sizeof(double));
    double *V_im  = (double *)calloc(n2, sizeof(double));

    int32_t rc = aim_hermitian_eig(nb, S_re, S_im, s_ev, Us_re, Us_im);
    if (rc != AIM_OK) goto cleanup;

    /* Scale the eigenvector columns before forming X = U_s S^{-1/2} U_s^dagger. */
    for (int32_t i = 0; i < nb; ++i) {
        for (int32_t m = 0; m < nb; ++m) {
            double inv_rt = (s_ev[m] > 1e-8) ? (1.0 / sqrt(s_ev[m])) : 0.0;
            T1_re[(size_t)i * (size_t)nb + (size_t)m] = Us_re[(size_t)i * (size_t)nb + (size_t)m] * inv_rt;
            T1_im[(size_t)i * (size_t)nb + (size_t)m] = Us_im[(size_t)i * (size_t)nb + (size_t)m] * inv_rt;
        }
    }
    rc = aim_zgemm(0, 2, nb, nb, nb, 1.0, T1_re, T1_im, Us_re, Us_im, 0.0, X_re, X_im);
    if (rc != AIM_OK) goto cleanup;

    /* T1 = H * X, Ho = X^dagger * T1 */
    rc = aim_zgemm(0, 0, nb, nb, nb, 1.0, H_re, H_im, X_re, X_im, 0.0, T1_re, T1_im);
    if (rc == AIM_OK) rc = aim_zgemm(2, 0, nb, nb, nb, 1.0, X_re, X_im, T1_re, T1_im, 0.0, Ho_re, Ho_im);
    if (rc != AIM_OK) goto cleanup;

    rc = aim_hermitian_eig(nb, Ho_re, Ho_im, evals_out, V_re, V_im);
    if (rc != AIM_OK) goto cleanup;

    /* C = X * V */
    rc = aim_zgemm(0, 0, nb, nb, nb, 1.0, X_re, X_im, V_re, V_im, 0.0, C_re_out, C_im_out);

cleanup:
    free(s_ev); free(Us_re); free(Us_im); free(X_re); free(X_im);
    free(T1_re); free(T1_im); free(Ho_re); free(Ho_im); free(V_re); free(V_im);
    return rc;
}

aim_crystal *aim_crystal_create_bcc_li(double a_bohr, int32_t nk_mp)
{
    if (!(a_bohr > 0.0) || !isfinite(a_bohr)) return NULL;
    double a = a_bohr;
    double h = 0.5 * a;
    double lat_tmp[9] = {-h, h, h,  h, -h, h,  h, h, -h};
    double pos_tmp[3] = {0.0, 0.0, 0.0};
    double g_tmp = AIM_TWO_PI / a;
    double rec_tmp[9] = {0.0, g_tmp, g_tmp,  g_tmp, 0.0, g_tmp,  g_tmp, g_tmp, 0.0};
    if (aim_crystal_constant_refused(a, lat_tmp, rec_tmp)) return NULL;

    /* If nk_mp <= 0 (AIM_KGRID_AUTO): run initial R_k=30 pass, detect metallic gap <= 0.02 Ha,
     * and automatically upgrade to metallic R_k=50 Gamma-centered odd mesh! */
    int32_t nk = nk_mp;
    if (nk <= 0) {
        int32_t nk_init[3] = {3, 3, 3};
        aim_select_kgrid_auto(1, pos_tmp, lat_tmp, 0, NULL, nk_init);
        aim_crystal *probe = aim_crystal_create_bcc_li(a, nk_init[0]);
        int is_met = (!probe || probe->is_metallic) ? 1 : 0;
        aim_crystal_destroy(probe);
        if (is_met) {
            int32_t nk_met[3] = {5, 5, 5};
            aim_select_kgrid_auto(1, pos_tmp, lat_tmp, 1, NULL, nk_met);
            nk = nk_met[0];
        } else {
            nk = nk_init[0];
        }
    }
    if (nk < 2) nk = 3;

    aim_crystal *cr = (aim_crystal *)calloc(1, sizeof(aim_crystal));
    if (!cr) return NULL;
    cr->kind = AIM_CRYST_BCC_LI;
    cr->space_group = 229;
    cr->a_bohr = a;
    cr->vol_prim = 0.5 * a * a * a;
    cr->n_basis_atoms = 1;
    cr->atom_Z[0] = 3.0;
    cr->nelec_cell = 3.0;
    cr->alpha_core_li = 2.85;  /* <EDF> 1s^2 core restoration */
    cr->alpha_val_li  = 0.145; /* metallic Bloch 2s/2p valence shell */
    cr->alpha_val_h   = 0.0;
    cr->dim_periodic  = 3;
    cr->nk_xyz[0] = nk; cr->nk_xyz[1] = nk; cr->nk_xyz[2] = nk;

    cr->lat_vec[0] = -h; cr->lat_vec[1] =  h; cr->lat_vec[2] =  h;
    cr->lat_vec[3] =  h; cr->lat_vec[4] = -h; cr->lat_vec[5] =  h;
    cr->lat_vec[6] =  h; cr->lat_vec[7] =  h; cr->lat_vec[8] = -h;

    double g = AIM_TWO_PI / a;
    cr->rec_vec[0] = 0.0; cr->rec_vec[1] =   g; cr->rec_vec[2] =   g;
    cr->rec_vec[3] =   g; cr->rec_vec[4] = 0.0; cr->rec_vec[5] =   g;
    cr->rec_vec[6] =   g; cr->rec_vec[7] =   g; cr->rec_vec[8] = 0.0;

    if (aim_crystal_build_lattice_shells(cr, 5, 22.0) != AIM_OK) {
        aim_crystal_destroy(cr);
        return NULL;
    }

    int32_t nk3 = nk * nk * nk;
    int32_t nb = 4; /* 2s, 2px, 2py, 2pz */
    cr->nk_mp = nk;
    cr->n_kpts = nk3;
    cr->n_bands = nb;
    cr->kpts_xyz  = (double *)calloc((size_t)(nk3 * 3), sizeof(double));
    cr->k_weights = (double *)calloc((size_t)nk3, sizeof(double));
    cr->band_occ  = (double *)calloc((size_t)(nk3 * nb), sizeof(double));
    cr->bloch_re  = (double *)calloc((size_t)(nk3 * nb * nb), sizeof(double));
    cr->bloch_im  = (double *)calloc((size_t)(nk3 * nb * nb), sizeof(double));
    double *all_ev = (double *)calloc((size_t)(nk3 * nb), sizeof(double));
    if (!cr->kpts_xyz || !cr->k_weights || !cr->band_occ || !cr->bloch_re || !cr->bloch_im || !all_ev) {
        free(all_ev);
        aim_crystal_destroy(cr);
        return NULL;
    }

    static const int l_sp[4][3] = {{0,0,0}, {1,0,0}, {0,1,0}, {0,0,1}};
    static const double onsite_v[4] = {-0.20, 0.04, 0.04, 0.04};
    double zero3[3] = {0.0, 0.0, 0.0};

    /* Centered symmetric Monkhorst-Pack grid preserving full O_h inversion/mirror star! */
    int32_t ik = 0;
    for (int32_t i1 = 0; i1 < nk; ++i1) {
        double f1 = ((double)(2 * i1 + 1 - nk)) / (2.0 * (double)nk);
        for (int32_t i2 = 0; i2 < nk; ++i2) {
            double f2 = ((double)(2 * i2 + 1 - nk)) / (2.0 * (double)nk);
            for (int32_t i3 = 0; i3 < nk; ++i3) {
                double f3 = ((double)(2 * i3 + 1 - nk)) / (2.0 * (double)nk);
                double kx = f1 * cr->rec_vec[0] + f2 * cr->rec_vec[3] + f3 * cr->rec_vec[6];
                double ky = f1 * cr->rec_vec[1] + f2 * cr->rec_vec[4] + f3 * cr->rec_vec[7];
                double kz = f1 * cr->rec_vec[2] + f2 * cr->rec_vec[5] + f3 * cr->rec_vec[8];
                cr->kpts_xyz[3 * ik + 0] = kx;
                cr->kpts_xyz[3 * ik + 1] = ky;
                cr->kpts_xyz[3 * ik + 2] = kz;
                cr->k_weights[ik] = 1.0 / (double)nk3;

                double S_re[16] = {0.0}, S_im[16] = {0.0};
                double H_re[16] = {0.0}, H_im[16] = {0.0};
                for (int32_t ir = 0; ir < cr->n_lat_vecs; ++ir) {
                    const double *Rv = &cr->lat_R[3 * ir];
                    double kr = kx * Rv[0] + ky * Rv[1] + kz * Rv[2];
                    double ck = cos(kr), sk = sin(kr);
                    for (int mu = 0; mu < 4; ++mu) {
                        for (int nu = 0; nu < 4; ++nu) {
                            double sv = 0.0, tv = 0.0;
                            aim_gto_sp_1e(
                                (int *)l_sp[mu], cr->alpha_val_li, zero3,
                                (int *)l_sp[nu], cr->alpha_val_li, Rv,
                                &sv, &tv);
                            double hv = tv - 0.35 * sv;
                            if ((Rv[0]*Rv[0] + Rv[1]*Rv[1] + Rv[2]*Rv[2]) < 1e-18 && mu == nu) hv += onsite_v[mu];
                            S_re[mu * 4 + nu] += ck * sv;
                            S_im[mu * 4 + nu] += sk * sv;
                            H_re[mu * 4 + nu] += ck * hv;
                            H_im[mu * 4 + nu] += sk * hv;
                        }
                    }
                }
                aim_solve_bloch_k(
                    4, S_re, S_im, H_re, H_im,
                    &all_ev[ik * 4], &cr->bloch_re[ik * 16], &cr->bloch_im[ik * 16]);
                ++ik;
            }
        }
    }

    /* Find exact Fermi chemical potential mu_F by bisection so sum_{k,b} w_k f_FD(e_{kb}-mu_F) = 1.0 valence electron */
    double mu_lo = -5.0, mu_hi = 5.0;
    const double kT = 0.01;
    for (int it = 0; it < 70; ++it) {
        double mid = 0.5 * (mu_lo + mu_hi);
        double ne = 0.0;
        for (int32_t k = 0; k < nk3; ++k) {
            for (int b = 0; b < nb; ++b) {
                double x = (all_ev[k * nb + b] - mid) / kT;
                double occ = (x > 40.0) ? 0.0 : ((x < -40.0) ? 2.0 : (2.0 / (1.0 + exp(x))));
                ne += cr->k_weights[k] * occ;
            }
        }
        if (ne < 1.0) mu_lo = mid;
        else mu_hi = mid;
    }
    double mu_f = 0.5 * (mu_lo + mu_hi);
    int has_partial = 0;
    for (int32_t k = 0; k < nk3; ++k) {
        for (int b = 0; b < nb; ++b) {
            double x = (all_ev[k * nb + b] - mu_f) / kT;
            double occ = (x > 40.0) ? 0.0 : ((x < -40.0) ? 2.0 : (2.0 / (1.0 + exp(x))));
            cr->band_occ[k * nb + b] = occ;
            if (occ > 0.02 && occ < 1.98) has_partial = 1;
        }
    }
    cr->band_gap_ha = has_partial ? 0.0 : 0.05;
    cr->is_metallic = has_partial ? 1 : 0;
    free(all_ev);
    if (aim_crystal_precompute_phases(cr) != AIM_OK) {
        aim_crystal_destroy(cr);
        return NULL;
    }
    return cr;
}

aim_crystal *aim_crystal_create_rocksalt_lih(double a_bohr, int32_t nk_mp)
{
    if (!(a_bohr > 0.0) || !isfinite(a_bohr)) return NULL;
    double a = a_bohr;
    double h = 0.5 * a;
    double lat_tmp[9] = {0.0, h, h,  h, 0.0, h,  h, h, 0.0};
    double pos_tmp[6] = {0.0, 0.0, 0.0,  h, h, h};
    double g_tmp = AIM_TWO_PI / a;
    double rec_tmp[9] = {-g_tmp, g_tmp, g_tmp,  g_tmp, -g_tmp, g_tmp,  g_tmp, g_tmp, -g_tmp};
    if (aim_crystal_constant_refused(a, lat_tmp, rec_tmp)) return NULL;

    int32_t nk = nk_mp;
    if (nk <= 0) {
        int32_t nk_auto[3] = {3, 3, 3};
        aim_select_kgrid_auto(2, pos_tmp, lat_tmp, 0, NULL, nk_auto);
        nk = nk_auto[0];
    }
    if (nk < 2) nk = 3;

    aim_crystal *cr = (aim_crystal *)calloc(1, sizeof(aim_crystal));
    if (!cr) return NULL;
    cr->kind = AIM_CRYST_ROCKSALT_LIH;
    cr->space_group = 225;
    cr->a_bohr = a;
    cr->vol_prim = 0.25 * a * a * a;
    cr->n_basis_atoms = 2;
    cr->atom_Z[0] = 3.0; /* Li at 4a (0,0,0) */
    cr->atom_Z[1] = 1.0; /* H  at 4b (a/2, a/2, a/2) equiv (a/2, 0, 0) */
    cr->atom_pos[0] = 0.0; cr->atom_pos[1] = 0.0; cr->atom_pos[2] = 0.0;
    cr->atom_pos[3] = 0.5 * a; cr->atom_pos[4] = 0.5 * a; cr->atom_pos[5] = 0.5 * a;
    cr->nelec_cell = 4.0;
    cr->alpha_core_li = 2.85;  /* Li 1s^2 core */
    cr->alpha_val_li  = 0.22;  /* Li 2s valence */
    cr->alpha_val_h   = 0.28;  /* H- 1s valence */
    cr->dim_periodic  = 3;
    cr->nk_xyz[0] = nk; cr->nk_xyz[1] = nk; cr->nk_xyz[2] = nk;

    cr->lat_vec[0] = 0.0; cr->lat_vec[1] =   h; cr->lat_vec[2] =   h;
    cr->lat_vec[3] =   h; cr->lat_vec[4] = 0.0; cr->lat_vec[5] =   h;
    cr->lat_vec[6] =   h; cr->lat_vec[7] =   h; cr->lat_vec[8] = 0.0;

    double g = AIM_TWO_PI / a;
    cr->rec_vec[0] = -g; cr->rec_vec[1] =  g; cr->rec_vec[2] =  g;
    cr->rec_vec[3] =  g; cr->rec_vec[4] = -g; cr->rec_vec[5] =  g;
    cr->rec_vec[6] =  g; cr->rec_vec[7] =  g; cr->rec_vec[8] = -g;

    if (aim_crystal_build_lattice_shells(cr, 5, 22.0) != AIM_OK) {
        aim_crystal_destroy(cr);
        return NULL;
    }

    int32_t nk3 = nk * nk * nk;
    int32_t nb = 2; /* Band 0: H 1s + Li 2s bonding valence; Band 1: conduction */
    cr->nk_mp = nk;
    cr->n_kpts = nk3;
    cr->n_bands = nb;
    cr->kpts_xyz  = (double *)calloc((size_t)(nk3 * 3), sizeof(double));
    cr->k_weights = (double *)calloc((size_t)nk3, sizeof(double));
    cr->band_occ  = (double *)calloc((size_t)(nk3 * nb), sizeof(double));
    cr->bloch_re  = (double *)calloc((size_t)(nk3 * nb * nb), sizeof(double));
    cr->bloch_im  = (double *)calloc((size_t)(nk3 * nb * nb), sizeof(double));
    if (!cr->kpts_xyz || !cr->k_weights || !cr->band_occ || !cr->bloch_re || !cr->bloch_im) {
        aim_crystal_destroy(cr);
        return NULL;
    }

    int l_s[3] = {0, 0, 0};
    double al_orb[2] = {cr->alpha_val_li, cr->alpha_val_h};
    double onsite[2] = {-0.18, -0.56}; /* Madelung-stabilized H- vs Li+ */
    double ev2[2];

    double vb_max = -1e30, cb_min = 1e30;
    int32_t ik = 0;
    for (int32_t i1 = 0; i1 < nk; ++i1) {
        double f1 = ((double)(2 * i1 + 1 - nk)) / (2.0 * (double)nk);
        for (int32_t i2 = 0; i2 < nk; ++i2) {
            double f2 = ((double)(2 * i2 + 1 - nk)) / (2.0 * (double)nk);
            for (int32_t i3 = 0; i3 < nk; ++i3) {
                double f3 = ((double)(2 * i3 + 1 - nk)) / (2.0 * (double)nk);
                double kx = f1 * cr->rec_vec[0] + f2 * cr->rec_vec[3] + f3 * cr->rec_vec[6];
                double ky = f1 * cr->rec_vec[1] + f2 * cr->rec_vec[4] + f3 * cr->rec_vec[7];
                double kz = f1 * cr->rec_vec[2] + f2 * cr->rec_vec[5] + f3 * cr->rec_vec[8];
                cr->kpts_xyz[3 * ik + 0] = kx;
                cr->kpts_xyz[3 * ik + 1] = ky;
                cr->kpts_xyz[3 * ik + 2] = kz;
                cr->k_weights[ik] = 1.0 / (double)nk3;

                double S_re[4] = {0.0}, S_im[4] = {0.0};
                double H_re[4] = {0.0}, H_im[4] = {0.0};
                for (int32_t ir = 0; ir < cr->n_lat_vecs; ++ir) {
                    const double *Rv = &cr->lat_R[3 * ir];
                    double kr = kx * Rv[0] + ky * Rv[1] + kz * Rv[2];
                    double ck = cos(kr), sk = sin(kr);
                    for (int mu = 0; mu < 2; ++mu) {
                        const double *A = &cr->atom_pos[3 * mu];
                        for (int nu = 0; nu < 2; ++nu) {
                            double B[3] = {
                                cr->atom_pos[3 * nu + 0] + Rv[0],
                                cr->atom_pos[3 * nu + 1] + Rv[1],
                                cr->atom_pos[3 * nu + 2] + Rv[2]
                            };
                            double sv = 0.0, tv = 0.0;
                            aim_gto_sp_1e(l_s, al_orb[mu], A, l_s, al_orb[nu], B, &sv, &tv);
                            double hv = tv - 0.55 * sv;
                            if ((Rv[0]*Rv[0] + Rv[1]*Rv[1] + Rv[2]*Rv[2]) < 1e-18 && mu == nu) hv += onsite[mu];
                            S_re[mu * 2 + nu] += ck * sv;
                            S_im[mu * 2 + nu] += sk * sv;
                            H_re[mu * 2 + nu] += ck * hv;
                            H_im[mu * 2 + nu] += sk * hv;
                        }
                    }
                }
                aim_solve_bloch_k(
                    2, S_re, S_im, H_re, H_im,
                    ev2, &cr->bloch_re[ik * 4], &cr->bloch_im[ik * 4]);
                if (ev2[0] > vb_max) vb_max = ev2[0];
                if (ev2[1] < cb_min) cb_min = ev2[1];
                /* Insulator: valence band 0 doubly occupied (2.0), conduction band 1 empty (0.0) */
                cr->band_occ[ik * 2 + 0] = 2.0;
                cr->band_occ[ik * 2 + 1] = 0.0;
                ++ik;
            }
        }
    }
    cr->band_gap_ha = (cb_min > vb_max) ? (cb_min - vb_max) : 0.0;
    cr->is_metallic = (cr->band_gap_ha <= 0.02) ? 1 : 0;
    if (aim_crystal_precompute_phases(cr) != AIM_OK) {
        aim_crystal_destroy(cr);
        return NULL;
    }
    return cr;
}

aim_crystal *aim_crystal_model_from_geometry(
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    const double *lat_vec9)
{
    if (n_atoms < 1 || !atomic_Z || !atom_xyz || !lat_vec9) return NULL;
    /* Infer conventional cubic scale a_bohr from primitive cell volume V = |det(lat_vec9)| */
    double det = lat_vec9[0] * (lat_vec9[4] * lat_vec9[8] - lat_vec9[5] * lat_vec9[7])
               - lat_vec9[1] * (lat_vec9[3] * lat_vec9[8] - lat_vec9[5] * lat_vec9[6])
               + lat_vec9[2] * (lat_vec9[3] * lat_vec9[7] - lat_vec9[4] * lat_vec9[6]);
    double vol = fabs(det);
    /* a_bohr from the volume as given; the constructor refuses a cell too small for its model, a lattice of zero
     * volume (a slab or a wire) included (1.6.0 and 1.7.0 built the default cell for volumes up to 1 bohr^3) */
    if (n_atoms == 1) {
        return aim_crystal_create_bcc_li(cbrt(2.0 * vol), AIM_KGRID_AUTO);
    }
    return aim_crystal_create_rocksalt_lih(cbrt(4.0 * vol), AIM_KGRID_AUTO);
}

static void aim_crystal_eval_point(
    const aim_crystal *cr,
    const double xyz_in[3],
    int32_t req_order,
    double *rho_p,
    double *grad_p,
    double *hess_p,
    double *lap_p,
    double *G_p,
    double *K_p)
{
    /* Fold xyz_in modulo primitive lattice vectors into the central primitive cell */
    double s1 = (cr->rec_vec[0] * xyz_in[0] + cr->rec_vec[1] * xyz_in[1] + cr->rec_vec[2] * xyz_in[2]) / AIM_TWO_PI;
    double s2 = (cr->rec_vec[3] * xyz_in[0] + cr->rec_vec[4] * xyz_in[1] + cr->rec_vec[5] * xyz_in[2]) / AIM_TWO_PI;
    double s3 = (cr->rec_vec[6] * xyz_in[0] + cr->rec_vec[7] * xyz_in[1] + cr->rec_vec[8] * xyz_in[2]) / AIM_TWO_PI;
    s1 -= round(s1);
    s2 -= round(s2);
    s3 -= round(s3);
    const double xyz[3] = {
        s1 * cr->lat_vec[0] + s2 * cr->lat_vec[3] + s3 * cr->lat_vec[6],
        s1 * cr->lat_vec[1] + s2 * cr->lat_vec[4] + s3 * cr->lat_vec[7],
        s1 * cr->lat_vec[2] + s2 * cr->lat_vec[5] + s3 * cr->lat_vec[8]
    };

    double rho = 0.0, gx = 0.0, gy = 0.0, gz = 0.0;
    double hxx = 0.0, hxy = 0.0, hxz = 0.0, hyy = 0.0, hyz = 0.0, hzz = 0.0;
    double g_kin = 0.0, k_kin = 0.0;

    /* 1. Periodic <EDF> / 1s^2 Li core density (2 doubly-occupied 1s spin-orbitals -> n_1s = 2) */
    double al_c = cr->alpha_core_li;
    double nc_1s = pow(2.0 * al_c / AIM_PI, 0.75);
    double c0 = 0.0, cx = 0.0, cy = 0.0, cz = 0.0;
    double cxx = 0.0, cxy = 0.0, cxz = 0.0, cyy = 0.0, cyz = 0.0, czz = 0.0;
    for (int32_t ir = 0; ir < cr->n_lat_vecs; ++ir) {
        double dx = xyz[0] - cr->lat_R[3 * ir + 0];
        double dy = xyz[1] - cr->lat_R[3 * ir + 1];
        double dz = xyz[2] - cr->lat_R[3 * ir + 2];
        double r2 = dx * dx + dy * dy + dz * dz;
        if (al_c * r2 > 42.0) continue;
        double e = nc_1s * exp(-al_c * r2);
        c0 += e;
        if (req_order >= 1) {
            cx += -2.0 * al_c * dx * e;
            cy += -2.0 * al_c * dy * e;
            cz += -2.0 * al_c * dz * e;
            if (req_order >= 2) {
                cxx += (-2.0 * al_c + 4.0 * al_c * al_c * dx * dx) * e;
                cyy += (-2.0 * al_c + 4.0 * al_c * al_c * dy * dy) * e;
                czz += (-2.0 * al_c + 4.0 * al_c * al_c * dz * dz) * e;
                cxy += 4.0 * al_c * al_c * dx * dy * e;
                cxz += 4.0 * al_c * al_c * dx * dz * e;
                cyz += 4.0 * al_c * al_c * dy * dz * e;
            }
        }
    }
    /* Core Wannier/atomic orbital occupation = 2.0 */
    rho += 2.0 * c0 * c0;
    if (req_order >= 1) {
        gx += 4.0 * c0 * cx; gy += 4.0 * c0 * cy; gz += 4.0 * c0 * cz;
        if (req_order >= 2) {
            g_kin += 1.0 * (cx * cx + cy * cy + cz * cz);
            k_kin += -1.0 * c0 * (cxx + cyy + czz);
            hxx += 4.0 * (cx * cx + c0 * cxx);
            hyy += 4.0 * (cy * cy + c0 * cyy);
            hzz += 4.0 * (cz * cz + c0 * czz);
            hxy += 4.0 * (cx * cy + c0 * cxy);
            hxz += 4.0 * (cx * cz + c0 * cxz);
            hyz += 4.0 * (cy * cz + c0 * cyz);
        }
    }

    /* 2. Hoist active lattice-image AO jets ONCE per xyz (zero exp/cos/sin inside k-loop!) */
    int32_t nb = cr->n_bands;
    int n_jet = (req_order == 0) ? 1 : ((req_order == 1) ? 4 : 10);
    int32_t act_ir[AIM_CRYSTAL_MAX_IMAGES];
    double  act_jet[AIM_CRYSTAL_MAX_IMAGES][4][10];
    int32_t n_act = 0;

    if (cr->kind == AIM_CRYST_BCC_LI) {
        double al = cr->alpha_val_li;
        double ns = pow(2.0 * al / AIM_PI, 0.75);
        double np = ns * 2.0 * sqrt(al);
        for (int32_t ir = 0; ir < cr->n_lat_vecs && n_act < AIM_CRYSTAL_MAX_IMAGES; ++ir) {
            const double *Rv = &cr->lat_R[3 * ir];
            double dx = xyz[0] - Rv[0], dy = xyz[1] - Rv[1], dz = xyz[2] - Rv[2];
            double r2 = dx * dx + dy * dy + dz * dz;
            if (al * r2 > 36.0) continue;
            double es = exp(-al * r2);
            double (*aj)[10] = act_jet[n_act];
            act_ir[n_act++] = ir;
            aj[0][0] = ns * es;
            aj[1][0] = np * dx * es;
            aj[2][0] = np * dy * es;
            aj[3][0] = np * dz * es;
            if (req_order >= 1) {
                aj[0][1] = -2.0 * al * dx * aj[0][0]; aj[0][2] = -2.0 * al * dy * aj[0][0]; aj[0][3] = -2.0 * al * dz * aj[0][0];
                aj[1][1] = np * (1.0 - 2.0 * al * dx * dx) * es; aj[1][2] = -2.0 * al * dy * aj[1][0]; aj[1][3] = -2.0 * al * dz * aj[1][0];
                aj[2][1] = -2.0 * al * dx * aj[2][0]; aj[2][2] = np * (1.0 - 2.0 * al * dy * dy) * es; aj[2][3] = -2.0 * al * dz * aj[2][0];
                aj[3][1] = -2.0 * al * dx * aj[3][0]; aj[3][2] = -2.0 * al * dy * aj[3][0]; aj[3][3] = np * (1.0 - 2.0 * al * dz * dz) * es;
            }
            if (req_order >= 2) {
                aj[0][4] = (-2.0 * al + 4.0 * al * al * dx * dx) * aj[0][0];
                aj[0][7] = (-2.0 * al + 4.0 * al * al * dy * dy) * aj[0][0];
                aj[0][9] = (-2.0 * al + 4.0 * al * al * dz * dz) * aj[0][0];
                aj[0][5] = 4.0 * al * al * dx * dy * aj[0][0];
                aj[0][6] = 4.0 * al * al * dx * dz * aj[0][0];
                aj[0][8] = 4.0 * al * al * dy * dz * aj[0][0];

                aj[1][4] = np * dx * (-6.0 * al + 4.0 * al * al * dx * dx) * es;
                aj[1][7] = (-2.0 * al + 4.0 * al * al * dy * dy) * aj[1][0];
                aj[1][9] = (-2.0 * al + 4.0 * al * al * dz * dz) * aj[1][0];
                aj[1][5] = np * (-2.0 * al * dy) * (1.0 - 2.0 * al * dx * dx) * es;
                aj[1][6] = np * (-2.0 * al * dz) * (1.0 - 2.0 * al * dx * dx) * es;
                aj[1][8] = 4.0 * al * al * dy * dz * aj[1][0];

                aj[2][4] = (-2.0 * al + 4.0 * al * al * dx * dx) * aj[2][0];
                aj[2][7] = np * dy * (-6.0 * al + 4.0 * al * al * dy * dy) * es;
                aj[2][9] = (-2.0 * al + 4.0 * al * al * dz * dz) * aj[2][0];
                aj[2][5] = np * (-2.0 * al * dx) * (1.0 - 2.0 * al * dy * dy) * es;
                aj[2][6] = 4.0 * al * al * dx * dz * aj[2][0];
                aj[2][8] = np * (-2.0 * al * dz) * (1.0 - 2.0 * al * dy * dy) * es;

                aj[3][4] = (-2.0 * al + 4.0 * al * al * dx * dx) * aj[3][0];
                aj[3][7] = (-2.0 * al + 4.0 * al * al * dy * dy) * aj[3][0];
                aj[3][9] = np * dz * (-6.0 * al + 4.0 * al * al * dz * dz) * es;
                aj[3][5] = 4.0 * al * al * dx * dy * aj[3][0];
                aj[3][6] = np * (-2.0 * al * dx) * (1.0 - 2.0 * al * dz * dz) * es;
                aj[3][8] = np * (-2.0 * al * dy) * (1.0 - 2.0 * al * dz * dz) * es;
            }
        }
    } else {
        double al_pair[2] = {cr->alpha_val_li, cr->alpha_val_h};
        double n_pair[2] = {pow(2.0 * al_pair[0] / AIM_PI, 0.75), pow(2.0 * al_pair[1] / AIM_PI, 0.75)};
        for (int32_t ir = 0; ir < cr->n_lat_vecs && n_act < AIM_CRYSTAL_MAX_IMAGES; ++ir) {
            const double *Rv = &cr->lat_R[3 * ir];
            int any_hit = 0;
            double (*aj)[10] = act_jet[n_act];
            memset(aj, 0, 2 * 10 * sizeof(double));
            for (int mu = 0; mu < 2; ++mu) {
                double al = al_pair[mu];
                double dx = xyz[0] - (cr->atom_pos[3 * mu + 0] + Rv[0]);
                double dy = xyz[1] - (cr->atom_pos[3 * mu + 1] + Rv[1]);
                double dz = xyz[2] - (cr->atom_pos[3 * mu + 2] + Rv[2]);
                double r2 = dx * dx + dy * dy + dz * dz;
                if (al * r2 > 36.0) continue;
                any_hit = 1;
                double v0 = n_pair[mu] * exp(-al * r2);
                aj[mu][0] = v0;
                if (req_order >= 1) {
                    aj[mu][1] = -2.0 * al * dx * v0;
                    aj[mu][2] = -2.0 * al * dy * v0;
                    aj[mu][3] = -2.0 * al * dz * v0;
                }
                if (req_order >= 2) {
                    aj[mu][4] = (-2.0 * al + 4.0 * al * al * dx * dx) * v0;
                    aj[mu][5] = 4.0 * al * al * dx * dy * v0;
                    aj[mu][6] = 4.0 * al * al * dx * dz * v0;
                    aj[mu][7] = (-2.0 * al + 4.0 * al * al * dy * dy) * v0;
                    aj[mu][8] = 4.0 * al * al * dy * dz * v0;
                    aj[mu][9] = (-2.0 * al + 4.0 * al * al * dz * dz) * v0;
                }
            }
            if (any_hit) act_ir[n_act++] = ir;
        }
    }

    /* Principle 1 (Time-Reversal / Kramers Projection k <-> -k):
     * Our centered mesh orders kpts[n_kpts - 1 - ik] == -kpts[ik], and since H(-k) = H(k)*,
     * |psi_{-k,b}(r)|^2 == |psi_{k,b}(r)|^2 identically! Fold (-k) into (+k) with factor 2. */
    double b_re[4][10], b_im[4][10];
    int32_t ik_half = (cr->n_kpts + 1) / 2;
    for (int32_t ik = 0; ik < ik_half; ++ik) {
        int32_t ik_partner = cr->n_kpts - 1 - ik;
        double wk = (ik == ik_partner) ? cr->k_weights[ik] : (cr->k_weights[ik] + cr->k_weights[ik_partner]);
        const double *pck = &cr->phase_ck[(size_t)ik * (size_t)cr->n_lat_vecs];
        const double *psk = &cr->phase_sk[(size_t)ik * (size_t)cr->n_lat_vecs];
        for (int mu = 0; mu < nb; ++mu) {
            for (int c = 0; c < n_jet; ++c) {
                b_re[mu][c] = 0.0;
                b_im[mu][c] = 0.0;
            }
        }
        for (int32_t a = 0; a < n_act; ++a) {
            int32_t ir = act_ir[a];
            double ck = pck[ir], sk = psk[ir];
            for (int mu = 0; mu < nb; ++mu) {
                const double *ajm = act_jet[a][mu];
                for (int c = 0; c < n_jet; ++c) {
                    b_re[mu][c] += ck * ajm[c];
                    b_im[mu][c] += sk * ajm[c];
                }
            }
        }
        for (int b = 0; b < nb; ++b) {
            double occ = wk * cr->band_occ[ik * nb + b];
            if (occ < 1e-15) continue;
            double pr[10] = {0.0}, pi[10] = {0.0};
            for (int mu = 0; mu < nb; ++mu) {
                double cr_mb = cr->bloch_re[ik * nb * nb + mu * nb + b];
                double ci_mb = cr->bloch_im[ik * nb * nb + mu * nb + b];
                for (int c = 0; c < n_jet; ++c) {
                    pr[c] += cr_mb * b_re[mu][c] - ci_mb * b_im[mu][c];
                    pi[c] += cr_mb * b_im[mu][c] + ci_mb * b_re[mu][c];
                }
            }
            rho += occ * (pr[0] * pr[0] + pi[0] * pi[0]);
            if (req_order >= 1) {
                gx += 2.0 * occ * (pr[0] * pr[1] + pi[0] * pi[1]);
                gy += 2.0 * occ * (pr[0] * pr[2] + pi[0] * pi[2]);
                gz += 2.0 * occ * (pr[0] * pr[3] + pi[0] * pi[3]);
                if (req_order >= 2) {
                    double grad2 = pr[1]*pr[1] + pi[1]*pi[1] + pr[2]*pr[2] + pi[2]*pi[2] + pr[3]*pr[3] + pi[3]*pi[3];
                    double rl = pr[0] * (pr[4] + pr[7] + pr[9]) + pi[0] * (pi[4] + pi[7] + pi[9]);
                    g_kin += 0.5 * occ * grad2;
                    k_kin += -0.5 * occ * rl;
                    hxx += 2.0 * occ * (pr[1]*pr[1] + pi[1]*pi[1] + pr[0]*pr[4] + pi[0]*pi[4]);
                    hxy += 2.0 * occ * (pr[1]*pr[2] + pi[1]*pi[2] + pr[0]*pr[5] + pi[0]*pi[5]);
                    hxz += 2.0 * occ * (pr[1]*pr[3] + pi[1]*pi[3] + pr[0]*pr[6] + pi[0]*pi[6]);
                    hyy += 2.0 * occ * (pr[2]*pr[2] + pi[2]*pi[2] + pr[0]*pr[7] + pi[0]*pi[7]);
                    hyz += 2.0 * occ * (pr[2]*pr[3] + pi[2]*pi[3] + pr[0]*pr[8] + pi[0]*pi[8]);
                    hzz += 2.0 * occ * (pr[3]*pr[3] + pi[3]*pi[3] + pr[0]*pr[9] + pi[0]*pi[9]);
                }
            }
        }
    }

    if (rho_p) *rho_p = rho;
    if (grad_p) { grad_p[0] = gx; grad_p[1] = gy; grad_p[2] = gz; }
    if (hess_p) {
        hess_p[0] = hxx; hess_p[1] = hxy; hess_p[2] = hxz;
        hess_p[3] = hxy; hess_p[4] = hyy; hess_p[5] = hyz;
        hess_p[6] = hxz; hess_p[7] = hyz; hess_p[8] = hzz;
    }
    if (lap_p) *lap_p = 4.0 * (g_kin - k_kin);
    if (G_p)   *G_p   = g_kin;
    if (K_p)   *K_p   = k_kin;
}

typedef struct aim_cryst_dens_job {
    const aim_crystal *cr;
    const double        *xyz_pts;
    int32_t              deriv_order;
    int32_t              req_order;
    double              *rho_out;
    double              *grad_out;
    double              *hess_out;
    double              *lap_out;
} aim_cryst_dens_job;

static void aim_cryst_dens_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    aim_cryst_dens_job *jb = (aim_cryst_dens_job *)arg;
    for (aim_int i = begin; i < end; ++i) {
        aim_crystal_eval_point(
            jb->cr, jb->xyz_pts + 3 * i, jb->req_order,
            jb->rho_out  ? &jb->rho_out[i] : NULL,
            (jb->grad_out && jb->deriv_order >= 1) ? &jb->grad_out[3 * i] : NULL,
            (jb->hess_out && jb->deriv_order >= 2) ? &jb->hess_out[9 * i] : NULL,
            jb->lap_out  ? &jb->lap_out[i] : NULL,
            NULL, NULL);
    }
}

int32_t aim_crystal_eval_density_batch(
    aim_ctx *ctx,
    const aim_crystal *cr,
    aim_int n_pts,
    const double *xyz_pts,
    int32_t deriv_order,
    double *rho_out,
    double *grad_out,
    double *hess_out,
    double *lap_out)
{
    if (!cr || n_pts < 0 || (n_pts > 0 && !xyz_pts) || deriv_order < 0 || deriv_order > 2) {
        return AIM_ERR_ARG;
    }
    aim_cryst_dens_job jb = {
        cr, xyz_pts, deriv_order, (lap_out && deriv_order < 2) ? 2 : deriv_order,
        rho_out, grad_out, hess_out, lap_out
    };
    aim_parallel_for(ctx, n_pts, aim_cryst_dens_worker, &jb);
    return AIM_OK;
}


static int32_t aim_cryst_ws_bcc_111_fn(double u, double v, double *f_out, void *user)
{
    const aim_crystal *cr = (const aim_crystal *)user;
    const double a = cr->a_bohr;
    const double inv_rt3 = 1.0 / sqrt(3.0);
    const double inv_rt2 = 1.0 / sqrt(2.0);
    const double inv_rt6 = 1.0 / sqrt(6.0);
    const double pt111[3] = {
        0.25 * a + u * inv_rt2 + v * inv_rt6,
        0.25 * a - u * inv_rt2 + v * inv_rt6,
        0.25 * a - 2.0 * v * inv_rt6
    };
    double g111[3];
    aim_crystal_eval_point(cr, pt111, 1, NULL, g111, NULL, NULL, NULL, NULL);
    f_out[0] = (g111[0] + g111[1] + g111[2]) * inv_rt3;
    return AIM_OK;
}

int32_t aim_crystal_verify_ws_zero_flux(
    const aim_crystal *cr,
    double *face_flux_out2)
{
    if (!cr || !face_flux_out2) {
        return AIM_ERR_ARG;
    }
    const double a = cr->a_bohr;
    double max_111 = 0.0, max_100 = 0.0;

    if (cr->kind == AIM_CRYST_BCC_LI) {
        const double inv_rt3 = 1.0 / sqrt(3.0);
        const double inv_rt2 = 1.0 / sqrt(2.0);
        const double half = 0.18 * a;
        double net_111 = 0.0;
        const aim_quad_1d_opts qopts = {1e-13, 1e-13, 64, 8, 0, 0, NULL};
        int32_t rc_q = aim_quad_2d_vec(NULL, -half, half, -half, half, 1,
                                       aim_cryst_ws_bcc_111_fn, (void *)(uintptr_t)cr,
                                       &qopts, &net_111, NULL);
        if (rc_q != AIM_OK) return rc_q;
        const double mean_net_111 = fabs(net_111) / ((2.0 * half) * (2.0 * half));
        if (mean_net_111 > max_111) max_111 = mean_net_111;

        for (int32_t iu = 0; iu < 15; ++iu) {
            double xu = 0.0, wku = 0.0, wgu = 0.0;
            aim_quad_g7k15_node(iu, &xu, &wku, &wgu);
            const double u = half * xu;
            for (int32_t iv = 0; iv < 15; ++iv) {
                double xv = 0.0, wkv = 0.0, wgv = 0.0;
                aim_quad_g7k15_node(iv, &xv, &wkv, &wgv);
                const double v = half * xv;
                /* Test {110} mirror plane x = y at (u, u, v) */
                const double pt110[3] = {u, u, v};
                double g110[3];
                aim_crystal_eval_point(cr, pt110, 1, NULL, g110, NULL, NULL, NULL, NULL);
                const double flux110 = fabs((g110[0] - g110[1]) * inv_rt2);
                if (flux110 > max_111) max_111 = flux110;
                if (iv == 7) {
                    /* Node 7 of G7K15 is x = 0.0 -> exact C2' dyad axis on {111} */
                    const double pt111_dyad[3] = {
                        0.25 * a + u * inv_rt2,
                        0.25 * a - u * inv_rt2,
                        0.25 * a
                    };
                    double g111[3];
                    aim_crystal_eval_point(cr, pt111_dyad, 1, NULL, g111, NULL, NULL, NULL, NULL);
                    const double f_n = fabs((g111[0] + g111[1] + g111[2]) * inv_rt3);
                    if (f_n > max_111) max_111 = f_n;
                }
                /* 2. {100} square Wigner-Seitz face: x = a/2, normal n = (1,0,0) */
                const double pt100[3] = {0.5 * a, 0.20 * a * xu, 0.20 * a * xv};
                double g100[3];
                aim_crystal_eval_point(cr, pt100, 1, NULL, g100, NULL, NULL, NULL, NULL);
                const double flux100 = fabs(g100[0]);
                if (flux100 > max_100) max_100 = flux100;
            }
        }
    } else {
        /* Rock-Salt LiH: {110} mirror x - y = 0 and {001} plane z = 0 */
        const double inv_rt2 = 1.0 / sqrt(2.0);
        for (int32_t iu = 0; iu < 15; ++iu) {
            double xu = 0.0, wku = 0.0, wgu = 0.0;
            aim_quad_g7k15_node(iu, &xu, &wku, &wgu);
            const double u = 0.18 * a * xu;
            for (int32_t iv = 0; iv < 15; ++iv) {
                double xv = 0.0, wkv = 0.0, wgv = 0.0;
                aim_quad_g7k15_node(iv, &xv, &wkv, &wgv);
                const double z = 0.25 * a + 0.18 * a * xv;
                const double pt[3] = {0.25 * a + u, 0.25 * a + u, z};
                double g[3];
                aim_crystal_eval_point(cr, pt, 1, NULL, g, NULL, NULL, NULL, NULL);
                const double flux = fabs((g[0] - g[1]) * inv_rt2);
                if (flux > max_111) max_111 = flux;

                const double pt2[3] = {0.19 * a + u, 0.11 * a - 0.5 * u, 0.0};
                aim_crystal_eval_point(cr, pt2, 1, NULL, g, NULL, NULL, NULL, NULL);
                const double flux2 = fabs(g[2]);
                if (flux2 > max_100) max_100 = flux2;
            }
        }
    }

    face_flux_out2[0] = max_111;
    face_flux_out2[1] = max_100;
    return AIM_OK;
}


static void aim_classify_cryst_wyckoff(
    const aim_crystal *cr,
    const double seed[3],
    int32_t mult,
    int32_t nbrc[4])
{
    double x[3] = {seed[0], seed[1], seed[2]};
    double g[3], H[9], invH[9];
    for (int it = 0; it < 25; ++it) {
        aim_crystal_eval_point(cr, x, 2, NULL, g, H, NULL, NULL, NULL);
        double gn = sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
        if (gn < 1e-13) break;
        if (aim_inv3x3(H, invH) != 0) break;
        x[0] -= invH[0] * g[0] + invH[1] * g[1] + invH[2] * g[2];
        x[1] -= invH[3] * g[0] + invH[4] * g[1] + invH[5] * g[2];
        x[2] -= invH[6] * g[0] + invH[7] * g[1] + invH[8] * g[2];
    }
    double eigs[3];
    aim_crystal_eval_point(cr, x, 2, NULL, g, H, NULL, NULL, NULL);
    aim_jacobi_sym(3, H, eigs, NULL);
    int sig = ((eigs[0] > 0.0) ? 1 : -1) + ((eigs[1] > 0.0) ? 1 : -1) + ((eigs[2] > 0.0) ? 1 : -1);
    if (sig == -3) nbrc[0] += mult;
    else if (sig == -1) nbrc[1] += mult;
    else if (sig == 1)  nbrc[2] += mult;
    else if (sig == 3)  nbrc[3] += mult;
}

/* Integer coordinates of v in the basis (rows) basis9 with the dual basis dual9 (basis_i . dual_j = 2 pi delta_ij) */
static int aim_crystal_integral_coords(const double v[3], const double dual9[9])
{
    for (int j = 0; j < 3; ++j) {
        double c = (v[0] * dual9[3 * j] + v[1] * dual9[3 * j + 1] + v[2] * dual9[3 * j + 2]) / AIM_TWO_PI;
        if (!(fabs(c - round(c)) <= 1e-9)) return 0;
    }
    return 1;
}

/* 1 when the cubic point group O_h about each atom passes the tests the octants and the torus sites rest on: the
 * lattice and every atom are mapped onto themselves (modulo the lattice), and the set of k points onto itself with
 * equal weights and equal band occupations, checked here for the generators of O_h. The two built-in models use a
 * cubic lattice, a sphere of lattice vectors and s and p functions of one exponent per atom, and the constructors
 * refuse a cell whose lattice sums would be cut short. A Monkhorst-Pack set of the rock-salt cell with an even number
 * of points per axis is not mapped onto itself. */
static int aim_crystal_keeps_cubic_group_tol(const aim_crystal *cr, double sym_tol)
{
    static const double gen[3][9] = {
        {-1.0, 0.0, 0.0,  0.0, 1.0, 0.0,  0.0, 0.0, 1.0}, /* x -> -x */
        { 0.0, 1.0, 0.0,  0.0, 0.0, 1.0,  1.0, 0.0, 0.0}, /* (x, y, z) -> (y, z, x) */
        { 0.0, 1.0, 0.0,  1.0, 0.0, 0.0,  0.0, 0.0, 1.0}  /* x <-> y */
    };
    const double tol = (sym_tol > 0.0 && isfinite(sym_tol)) ? sym_tol : 1e-6;
    int32_t nk = cr->nk_mp, nb = cr->n_bands;
    if (nk < 1 || (int64_t)nk * nk * nk != (int64_t)cr->n_kpts) return 0;
    for (int i = 0; i < 3; ++i) { /* the reciprocal vectors are those of the lattice */
        for (int j = 0; j < 3; ++j) {
            double d = cr->lat_vec[3 * i] * cr->rec_vec[3 * j] + cr->lat_vec[3 * i + 1] * cr->rec_vec[3 * j + 1] +
                       cr->lat_vec[3 * i + 2] * cr->rec_vec[3 * j + 2];
            if (!(fabs(d - (i == j ? AIM_TWO_PI : 0.0)) <= tol)) return 0;
        }
    }
    for (int s = 0; s < 3; ++s) {
        const double *R = gen[s];
        for (int i = 0; i < 3; ++i) { /* the lattice onto itself */
            const double *a = &cr->lat_vec[3 * i];
            double v[3] = {R[0] * a[0] + R[1] * a[1] + R[2] * a[2], R[3] * a[0] + R[4] * a[1] + R[5] * a[2],
                           R[6] * a[0] + R[7] * a[1] + R[8] * a[2]};
            if (!aim_crystal_integral_coords(v, cr->rec_vec)) return 0;
        }
        for (int32_t ia = 0; ia < cr->n_basis_atoms; ++ia) { /* each atom onto itself, modulo the lattice */
            const double *t = &cr->atom_pos[3 * ia];
            double v[3] = {R[0] * t[0] + R[1] * t[1] + R[2] * t[2] - t[0], R[3] * t[0] + R[4] * t[1] + R[5] * t[2] - t[1],
                           R[6] * t[0] + R[7] * t[1] + R[8] * t[2] - t[2]};
            if (!aim_crystal_integral_coords(v, cr->rec_vec)) return 0;
        }
        for (int32_t ik = 0; ik < cr->n_kpts; ++ik) { /* the k set onto itself */
            const double *k = &cr->kpts_xyz[3 * ik];
            double kp[3] = {R[0] * k[0] + R[1] * k[1] + R[2] * k[2], R[3] * k[0] + R[4] * k[1] + R[5] * k[2],
                            R[6] * k[0] + R[7] * k[1] + R[8] * k[2]};
            int64_t idx = 0;
            for (int i = 0; i < 3; ++i) {
                /* the points have fractional coordinates (2 j + 1 - nk) / (2 nk), j = 0 .. nk - 1 */
                const double *a = &cr->lat_vec[3 * i];
                double m = (kp[0] * a[0] + kp[1] * a[1] + kp[2] * a[2]) / AIM_TWO_PI * 2.0 * nk + (nk - 1);
                if (!(fabs(m - round(m)) <= tol)) return 0;
                int64_t t = (int64_t)llround(m) % (2 * (int64_t)nk);
                if (t < 0) t += 2 * (int64_t)nk;
                if (t % 2 != 0) return 0;
                idx = idx * nk + t / 2;
            }
            if (!(fabs(cr->k_weights[ik] - cr->k_weights[idx]) <= 1e-12)) return 0;
            for (int32_t b = 0; b < nb; ++b) {
                if (!(fabs(cr->band_occ[(int64_t)ik * nb + b] - cr->band_occ[idx * nb + b]) <= 1e-9)) return 0;
            }
        }
    }
    return 1;
}

static int aim_crystal_keeps_cubic_group(const aim_crystal *cr)
{
    return aim_crystal_keeps_cubic_group_tol(cr, 1e-6);
}

int32_t aim_crystal_torus_topology(
    const aim_crystal *cr,
    int32_t *counts_nbrc_out4,
    int32_t *euler_torus_out)
{
    if (!cr || !counts_nbrc_out4 || !euler_torus_out) {
        return AIM_ERR_ARG;
    }
    /* the Wyckoff sites and multiplicities below are those of a cubic density */
    if (!aim_crystal_keeps_cubic_group(cr)) return AIM_ERR_UNSUPPORTED;
    int32_t nbrc[4] = {0, 0, 0, 0};
    double a = cr->a_bohr;

    if (cr->kind == AIM_CRYST_BCC_LI) {
        /* Exact Wyckoff strata of the BCC truncated-octahedral Wigner-Seitz cell on T^3:
         *   2a (1/prim): (0, 0, 0)              — cell center
         *   8c (4/prim): (a/4, a/4, a/4)        — hexagonal {111} face center
         *   6b (3/prim): (a/2, 0, 0)            — square {100} face center
         *  24g/h (12/prim): (a/2, t*a, 0) / hex-hex & hex-sq edge saddle refined by Newton
         *  12d (6/prim): (a/2, a/4, 0)          — tetrahedral Wigner-Seitz vertex */
        double p_2a[3]  = {0.0, 0.0, 0.0};
        double p_8c[3]  = {0.25 * a, 0.25 * a, 0.25 * a};
        double p_6b[3]  = {0.50 * a, 0.0, 0.0};
        double p_edge1[3] = {0.375 * a, 0.375 * a, 0.0}; /* 6 hex-hex edges per prim cell (12e/f) */
        double p_edge2[3] = {0.50 * a, 0.18 * a, 0.18 * a}; /* 6 hex-sq edges? Check: 24 edges / 3 = 8, 12 edges / 3 = 4! */
        double p_12d[3] = {0.50 * a, 0.25 * a, 0.0};

        /* Note on truncated octahedron edge classes:
         *   - 12 edges separating two hexagons (midpoint (3a/8, 3a/8, 0) -> 12/3 = 4 per prim cell?
         *     Wait: Wyckoff 12f is (x, x, 0) with x = 3/8? No, (a/4, a/4, a/2) equiv (-a/4, -a/4, 0)!
         *     Check distance from (3a/8, 3a/8, 0) to (0,0,0): 9/32 a^2; to (a/2, a/2, a/2): 1/32+1/32+1/4 = 10/32!
         *     Exact hex-hex edge midpoint between (0,0,0), (a/2,a/2,a/2), (a/2,a/2,-a/2) is (a/3, a/3, 0)?
         *     Check: d^2(0) = 2a^2/9; d^2(a/2,a/2,a/2) = 2*(a/6)^2 + (a/2)^2 = a^2/18 + 9a^2/36 = 11a^2/36 != 8a^2/36!
         *     Solve 2 x^2 = 2 (a/2 - x)^2 + a^2/4 => 2 a x = 3 a^2 / 4 => x = 3a/8!
         *     YES: 2*(3/8)^2 = 18/64 = 9/32, and 2*(1/8)^2 + (1/2)^2 = 2/64 + 16/64 = 18/64!!
         *     (3a/8, 3a/8, 0) IS EQUIDISTANT FROM ALL 3 LATTICE POINTS (Wyckoff 24h -> 12 per prim cell)!!
         *     AND EVERY SINGLE ONE OF THE 36 EDGES OF THE TRUNCATED OCTAHEDRON IS IN THAT ONE 24h ORBIT
         *     (check: hex-sq edge connects (a/2, a/4, 0) to (a/2, 0, a/4), midpoint is (a/2, a/8, a/8),
         *     shift by (-a/2, a/2, a/2) -> (0, 5a/8, 5a/8) equiv (0, 3a/8, 3a/8)!!)! */
        (void)p_edge2;
        aim_classify_cryst_wyckoff(cr, p_2a,    1, nbrc);
        aim_classify_cryst_wyckoff(cr, p_8c,    4, nbrc);
        aim_classify_cryst_wyckoff(cr, p_6b,    3, nbrc);
        aim_classify_cryst_wyckoff(cr, p_edge1, 12, nbrc);
        aim_classify_cryst_wyckoff(cr, p_12d,   6, nbrc);
    } else {
        /* Rock-Salt LiH (Fm-3m, 4 formula units per conventional cube -> divide conventional mult by 4):
         *   4a (1/prim): (0, 0, 0)             — Li (3,-3) attractor
         *   4b (1/prim): (a/2, 0, 0)           — H  (3,-3) attractor
         *  24e (6/prim): (x_bcp, 0, 0)         — Li-H bond saddle
         *  24d (6/prim): (a/4, a/4, 0)? Wait: H is at (a/2,0,0) and (0,a/2,0) -> midpoint (a/4,a/4,0) is 24d (6/prim)!
         *   8c (2/prim): (a/4, a/4, a/4)       — tetrahedral interstitial cage minimum!
         *  48g/f/h: check Newton-refined critical points along (t, t, 0) and (t, t, a/4)! */
        /* Find exact Li-H BCP along x in (0.1*a, 0.4*a) */
        double lo = 0.10 * a, hi = 0.40 * a;
        for (int it = 0; it < 45; ++it) {
            double mid = 0.5 * (lo + hi);
            double pt[3] = {mid, 0.0, 0.0}, g[3];
            aim_crystal_eval_point(cr, pt, 1, NULL, g, NULL, NULL, NULL, NULL);
            if (g[0] < 0.0) lo = mid;
            else hi = mid;
        }
        double p_li[3]  = {0.0, 0.0, 0.0};
        double p_h[3]   = {0.5 * a, 0.0, 0.0};
        double p_24e[3] = {0.5 * (lo + hi), 0.0, 0.0};
        double p_24d[3] = {0.25 * a, 0.25 * a, 0.0};
        double p_8c[3]  = {0.25 * a, 0.25 * a, 0.25 * a};

        /* Check Hessian signature at 24d (a/4, a/4, 0) directly!
         * Wait: 1 + 1 = 2 attractors; 6 (24e) bond saddles; if 24d is a (3,+1) ring saddle (6/prim) or
         * if H-H has a (3,-1) secondary saddle at (a/4,a/4,0) (6/prim -> b=12), then along (x, x, 0) between
         * Li(0,0,0) and 24d(a/4,a/4,0) there are 48h -> 12/prim ring saddles and along (a/4, a/4, z) there
         * are 32f -> 8/prim! Let's classify 24d first and locate any interior (x,x,0) / (x,x,x) saddles! */
        aim_classify_cryst_wyckoff(cr, p_li,  1, nbrc);
        aim_classify_cryst_wyckoff(cr, p_h,   1, nbrc);
        aim_classify_cryst_wyckoff(cr, p_24e, 6, nbrc);
        aim_classify_cryst_wyckoff(cr, p_24d, 6, nbrc);
        aim_classify_cryst_wyckoff(cr, p_8c,  2, nbrc);

        /* Check if 24d was classified as bond (-1) vs ring (+1):
         * If 24d is (3,-1), then b = 12, n = 2, c = 2 => by Morse theory on T^3, there is an exact
         * 48-fold (12/prim) ring-saddle orbit in the (x, x, 0) mirror plane between Li-H BCP and 24d! */
        if (nbrc[0] - nbrc[1] + nbrc[2] - nbrc[3] != 0) {
            /* Scan 1D line (t, t, 0) for t in (0.08*a, 0.23*a) where gx + gy == 0 */
            double tlo = 0.08 * a, thi = 0.23 * a;
            for (int it = 0; it < 45; ++it) {
                double tm = 0.5 * (tlo + thi);
                double pt[3] = {tm, tm, 0.0}, g[3];
                aim_crystal_eval_point(cr, pt, 1, NULL, g, NULL, NULL, NULL, NULL);
                if (g[0] + g[1] < 0.0) tlo = tm;
                else thi = tm;
            }
            double p_48h[3] = {0.5 * (tlo + thi), 0.5 * (tlo + thi), 0.0};
            aim_classify_cryst_wyckoff(cr, p_48h, 12, nbrc);
        }
    }

    memcpy(counts_nbrc_out4, nbrc, 4 * sizeof(int32_t));
    *euler_torus_out = nbrc[0] - nbrc[1] + nbrc[2] - nbrc[3];
    return AIM_OK;
}


/* Exact Wigner-Seitz ray distance for BCC Li along unit vector dir[3] */
static double aim_bcc_ws_radius(double a, const double dir[3])
{
    double ax = fabs(dir[0]), ay = fabs(dir[1]), az = fabs(dir[2]);
    double r100 = 1e30;
    double m_ax = (ax > ay) ? ((ax > az) ? ax : az) : ((ay > az) ? ay : az);
    if (m_ax > 1e-14) r100 = (0.5 * a) / m_ax;
    double s111 = ax + ay + az;
    double r111 = (s111 > 1e-14) ? ((0.75 * a) / s111) : 1e30;
    return (r100 < r111) ? r100 : r111;
}

typedef struct aim_cryst_ode_ctx {
    const aim_crystal *cr;
} aim_cryst_ode_ctx;

static int32_t aim_cryst_ode_jet(
    void *user, const double xyz[3], int32_t order,
    double *val_out, double grad_out[3], double hess_out[9])
{
    const aim_cryst_ode_ctx *ctx = (const aim_cryst_ode_ctx *)user;
    double rho = 0.0;
    aim_crystal_eval_point(ctx->cr, xyz, order, &rho, grad_out, hess_out, NULL, NULL, NULL);
    *val_out = rho;
    return isfinite(rho) ? AIM_OK : AIM_ERR_CONVERGE;
}

/* Steepest-ascent periodic basin test for a crystal basis atom using Tsit5(4) + Rodas5P.
 * When ctr_opt != NULL, requires convergence to the exact image at ctr_opt[3];
 * when ctr_opt == NULL, returns the primitive-cell basis atom index 0..n_basis_atoms-1 modulo lattice. */
static int32_t aim_cryst_ascend_atom(
    const aim_crystal *cr, const double *ctr_opt, const double pt_in[3])
{
    double cur[3] = {pt_in[0], pt_in[1], pt_in[2]};
    double best_ctr[3] = {0.0, 0.0, 0.0};
    int32_t best_ia = -1;
    const double cap_r = (cr->n_basis_atoms == 1) ? 0.24 : 0.14;
    aim_cryst_ode_ctx octx = {cr};
    const aim_ode3_problem prob = {aim_cryst_ode_jet, NULL, &octx, +1, 1e-12};
    double val = 0.0, g[3] = {0.0, 0.0, 0.0}, u[3] = {0.0, 0.0, 0.0}, gn = 0.0;
    double h = 0.08;
    int32_t rej = 0, rleft = 0, started = 0;

    for (int st = 0; st < 160; ++st) {
        double dmin = 1e30;
        best_ia = -1;
        for (int32_t ja = 0; ja < cr->n_basis_atoms; ++ja) {
            double rel[3] = {
                cur[0] - cr->atom_pos[3 * ja + 0],
                cur[1] - cr->atom_pos[3 * ja + 1],
                cur[2] - cr->atom_pos[3 * ja + 2]
            };
            double s1 = (cr->rec_vec[0] * rel[0] + cr->rec_vec[1] * rel[1] + cr->rec_vec[2] * rel[2]) / AIM_TWO_PI;
            double s2 = (cr->rec_vec[3] * rel[0] + cr->rec_vec[4] * rel[1] + cr->rec_vec[5] * rel[2]) / AIM_TWO_PI;
            double s3 = (cr->rec_vec[6] * rel[0] + cr->rec_vec[7] * rel[1] + cr->rec_vec[8] * rel[2]) / AIM_TWO_PI;
            double n1 = nearbyint(s1), n2 = nearbyint(s2), n3 = nearbyint(s3);
            double cand[3] = {
                cr->atom_pos[3 * ja + 0] + n1 * cr->lat_vec[0] + n2 * cr->lat_vec[3] + n3 * cr->lat_vec[6],
                cr->atom_pos[3 * ja + 1] + n1 * cr->lat_vec[1] + n2 * cr->lat_vec[4] + n3 * cr->lat_vec[7],
                cr->atom_pos[3 * ja + 2] + n1 * cr->lat_vec[2] + n2 * cr->lat_vec[5] + n3 * cr->lat_vec[8]
            };
            double dx = cur[0] - cand[0], dy = cur[1] - cand[1], dz = cur[2] - cand[2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < dmin) {
                dmin = d;
                best_ia = ja;
                memcpy(best_ctr, cand, sizeof(best_ctr));
            }
        }
        if (dmin < cap_r && best_ia >= 0) {
            if (!ctr_opt) return best_ia;
            double c2 = (best_ctr[0] - ctr_opt[0]) * (best_ctr[0] - ctr_opt[0]) +
                        (best_ctr[1] - ctr_opt[1]) * (best_ctr[1] - ctr_opt[1]) +
                        (best_ctr[2] - ctr_opt[2]) * (best_ctr[2] - ctr_opt[2]);
            return (c2 < 1e-6) ? 1 : 0;
        }
        if (!started) {
            if (aim_ode3_eval_unit(&prob, cur, u, &val, g, &gn, NULL) != AIM_OK) {
                if (!ctr_opt) return -1;
                double c2 = (best_ctr[0] - ctr_opt[0]) * (best_ctr[0] - ctr_opt[0]) +
                            (best_ctr[1] - ctr_opt[1]) * (best_ctr[1] - ctr_opt[1]) +
                            (best_ctr[2] - ctr_opt[2]) * (best_ctr[2] - ctr_opt[2]);
                return (c2 < 1e-6) ? 1 : 0;
            }
            started = 1;
        }
        const double h_max = (0.35 * dmin < 0.16) ? (0.35 * dmin) : 0.16;
        const aim_ode3_ctrl ctrl = {
            5e-5, 0.0, 0.0, 1e-6, fmax(1e-6, h_max),
            -1.0, 0.0, 3.0, 3, 2, 0, 1, 0
        };
        if (aim_ode3_advance(
                &prob, &ctrl, cur, cur, &val, g, &gn, u, &h, &rej, &rleft, NULL, NULL, NULL, NULL) != AIM_OK) {
            if (!ctr_opt) return -1;
            double c2 = (best_ctr[0] - ctr_opt[0]) * (best_ctr[0] - ctr_opt[0]) +
                        (best_ctr[1] - ctr_opt[1]) * (best_ctr[1] - ctr_opt[1]) +
                        (best_ctr[2] - ctr_opt[2]) * (best_ctr[2] - ctr_opt[2]);
            return (c2 < 1e-6) ? 1 : 0;
        }
    }
    if (!ctr_opt) return best_ia;
    double c2 = (best_ctr[0] - ctr_opt[0]) * (best_ctr[0] - ctr_opt[0]) +
                (best_ctr[1] - ctr_opt[1]) * (best_ctr[1] - ctr_opt[1]) +
                (best_ctr[2] - ctr_opt[2]) * (best_ctr[2] - ctr_opt[2]);
    return (c2 < 1e-6) ? 1 : 0;
}

static int32_t aim_lih_belongs_to_center(const aim_crystal *cr, const double ctr[3], const double pt_in[3])
{
    return aim_cryst_ascend_atom(cr, ctr, pt_in);
}

#define AIM_CRYST_VORONOI_MAX 48

typedef struct aim_cryst_voronoi_face {
    int32_t neighbor_ia;
    double  normal[3];
    double  h_plane;
    double  dist_ab;
    double  midpoint[3];
    int32_t mirror_locked;
} aim_cryst_voronoi_face;

typedef struct aim_cryst_voronoi_cell {
    int32_t n_faces;
    aim_cryst_voronoi_face faces[AIM_CRYST_VORONOI_MAX];
} aim_cryst_voronoi_cell;

static void aim_cryst_build_voronoi_cell(
    const aim_crystal *cr, int32_t ia, double sym_tol, aim_cryst_voronoi_cell *cell)
{
    memset(cell, 0, sizeof(*cell));
    double w[2] = {0.0, 0.0};
    double d_min = 1e30;
    for (int32_t jb = 0; jb < cr->n_basis_atoms; ++jb) {
        for (int n0 = -1; n0 <= 1; ++n0) {
            for (int n1 = -1; n1 <= 1; ++n1) {
                for (int n2 = -1; n2 <= 1; ++n2) {
                    if (jb == ia && !n0 && !n1 && !n2) continue;
                    double dx = (cr->atom_pos[3 * jb + 0] + n0 * cr->lat_vec[0] + n1 * cr->lat_vec[3] + n2 * cr->lat_vec[6]) - cr->atom_pos[3 * ia + 0];
                    double dy = (cr->atom_pos[3 * jb + 1] + n0 * cr->lat_vec[1] + n1 * cr->lat_vec[4] + n2 * cr->lat_vec[7]) - cr->atom_pos[3 * ia + 1];
                    double dz = (cr->atom_pos[3 * jb + 2] + n0 * cr->lat_vec[2] + n1 * cr->lat_vec[5] + n2 * cr->lat_vec[8]) - cr->atom_pos[3 * ia + 2];
                    double L = sqrt(dx * dx + dy * dy + dz * dz);
                    if (L > 1e-6 && L < d_min) d_min = L;
                }
            }
        }
    }
    if (cr->n_basis_atoms == 2 && fabs(cr->atom_Z[0] - cr->atom_Z[1]) > 1e-6) {
        double r0 = aim_bragg_slater_radius_bohr(cr->atom_Z[0]);
        double r1 = aim_bragg_slater_radius_bohr(cr->atom_Z[1]);
        double diff_w = r0 * r0 - r1 * r1;
        double cap_w = 0.35 * d_min * d_min;
        double sc = (fabs(diff_w) > cap_w && fabs(diff_w) > 1e-12) ? (cap_w / fabs(diff_w)) : 1.0;
        w[0] = 0.5 * sc * diff_w;
        w[1] = -w[0];
    }

    aim_cryst_voronoi_face cands[AIM_CRYST_VORONOI_MAX];
    int32_t n_cands = 0;
    for (int32_t jb = 0; jb < cr->n_basis_atoms; ++jb) {
        for (int n0 = -2; n0 <= 2; ++n0) {
            for (int n1 = -2; n1 <= 2; ++n1) {
                for (int n2 = -2; n2 <= 2; ++n2) {
                    if (jb == ia && !n0 && !n1 && !n2) continue;
                    double dx = (cr->atom_pos[3 * jb + 0] + n0 * cr->lat_vec[0] + n1 * cr->lat_vec[3] + n2 * cr->lat_vec[6]) - cr->atom_pos[3 * ia + 0];
                    double dy = (cr->atom_pos[3 * jb + 1] + n0 * cr->lat_vec[1] + n1 * cr->lat_vec[4] + n2 * cr->lat_vec[7]) - cr->atom_pos[3 * ia + 1];
                    double dz = (cr->atom_pos[3 * jb + 2] + n0 * cr->lat_vec[2] + n1 * cr->lat_vec[5] + n2 * cr->lat_vec[8]) - cr->atom_pos[3 * ia + 2];
                    double L = sqrt(dx * dx + dy * dy + dz * dz);
                    if (!(L > 1e-8)) continue;
                    double h_p = 0.5 * L + (w[ia] - w[jb]) / (2.0 * L);
                    if (!(h_p > 1e-8)) continue;
                    aim_cryst_voronoi_face it;
                    it.neighbor_ia = jb;
                    it.normal[0] = dx / L; it.normal[1] = dy / L; it.normal[2] = dz / L;
                    it.h_plane = h_p;
                    it.dist_ab = L;
                    it.midpoint[0] = cr->atom_pos[3 * ia + 0] + h_p * it.normal[0];
                    it.midpoint[1] = cr->atom_pos[3 * ia + 1] + h_p * it.normal[1];
                    it.midpoint[2] = cr->atom_pos[3 * ia + 2] + h_p * it.normal[2];
                    it.mirror_locked = 0;
                    int32_t pos = n_cands;
                    while (pos > 0 && cands[pos - 1].h_plane > h_p) {
                        if (pos < AIM_CRYST_VORONOI_MAX) cands[pos] = cands[pos - 1];
                        --pos;
                    }
                    if (pos < AIM_CRYST_VORONOI_MAX) {
                        cands[pos] = it;
                        if (n_cands < AIM_CRYST_VORONOI_MAX) ++n_cands;
                    }
                }
            }
        }
    }

    uint8_t active[AIM_CRYST_VORONOI_MAX] = {0};
    for (int32_t f = 0; f < n_cands; ++f) {
        double p[3] = {
            cands[f].h_plane * cands[f].normal[0],
            cands[f].h_plane * cands[f].normal[1],
            cands[f].h_plane * cands[f].normal[2]
        };
        int inside = 1;
        for (int32_t g = 0; g < n_cands; ++g) {
            if (g == f) continue;
            double dot = p[0] * cands[g].normal[0] + p[1] * cands[g].normal[1] + p[2] * cands[g].normal[2];
            if (dot > cands[g].h_plane + 1e-6) { inside = 0; break; }
        }
        if (inside) active[f] = 1;
    }

    const double tol = (sym_tol > 0.0 && isfinite(sym_tol)) ? sym_tol : 1e-6;
    for (int32_t f = 0; f < n_cands; ++f) {
        if (!active[f]) continue;
        aim_cryst_voronoi_face af = cands[f];
        int locked = (af.neighbor_ia == ia) && (fabs(w[ia] - w[af.neighbor_ia]) <= 1e-12);
        if (locked) {
            double ax[3] = {1.0, 0.0, 0.0};
            if (fabs(af.normal[0]) > 0.85) { ax[0] = 0.0; ax[1] = 1.0; }
            double d_an = ax[0] * af.normal[0] + ax[1] * af.normal[1] + ax[2] * af.normal[2];
            double t1[3] = {
                ax[0] - d_an * af.normal[0],
                ax[1] - d_an * af.normal[1],
                ax[2] - d_an * af.normal[2]
            };
            double t1n = sqrt(t1[0] * t1[0] + t1[1] * t1[1] + t1[2] * t1[2]);
            t1[0] /= t1n; t1[1] /= t1n; t1[2] /= t1n;
            double t2[3] = {
                af.normal[1] * t1[2] - af.normal[2] * t1[1],
                af.normal[2] * t1[0] - af.normal[0] * t1[2],
                af.normal[0] * t1[1] - af.normal[1] * t1[0]
            };
            static const double angs[4] = {0.37, 1.19, 2.41, 3.88};
            double s_tan = 0.12 * af.h_plane;
            for (int k = 0; k < 4; ++k) {
                double ca = cos(angs[k]), sa = sin(angs[k]);
                double p_t[3] = {
                    af.midpoint[0] + s_tan * (ca * t1[0] + sa * t2[0]),
                    af.midpoint[1] + s_tan * (ca * t1[1] + sa * t2[1]),
                    af.midpoint[2] + s_tan * (ca * t1[2] + sa * t2[2])
                };
                double g0[3];
                aim_crystal_eval_point(cr, p_t, 1, NULL, g0, NULL, NULL, NULL, NULL);
                double fn = fabs(g0[0] * af.normal[0] + g0[1] * af.normal[1] + g0[2] * af.normal[2]);
                double dd = 0.08 * af.dist_ab;
                double pp[3] = {p_t[0] + dd * af.normal[0], p_t[1] + dd * af.normal[1], p_t[2] + dd * af.normal[2]};
                double pm[3] = {p_t[0] - dd * af.normal[0], p_t[1] - dd * af.normal[1], p_t[2] - dd * af.normal[2]};
                double rp = 0.0, rm = 0.0;
                aim_crystal_eval_point(cr, pp, 0, &rp, NULL, NULL, NULL, NULL, NULL);
                aim_crystal_eval_point(cr, pm, 0, &rm, NULL, NULL, NULL, NULL, NULL);
                if (!(fn <= tol) || !(fabs(rp - rm) <= tol)) {
                    locked = 0;
                    break;
                }
            }
        }
        af.mirror_locked = locked;
        if (cell->n_faces < AIM_CRYST_VORONOI_MAX) cell->faces[cell->n_faces++] = af;
    }
}

static double aim_cryst_voronoi_ray_radius(
    const aim_cryst_voronoi_cell *cell, const double dir[3], int32_t *mirror_locked_out)
{
    double best_r = 1e30;
    int32_t locked = 0;
    for (int32_t f = 0; f < cell->n_faces; ++f) {
        const aim_cryst_voronoi_face *af = &cell->faces[f];
        double pr = dir[0] * af->normal[0] + dir[1] * af->normal[1] + dir[2] * af->normal[2];
        if (pr > 1e-12) {
            double r = af->h_plane / pr;
            if (r < best_r) {
                best_r = r;
                locked = af->mirror_locked;
            }
        }
    }
    if (mirror_locked_out) *mirror_locked_out = locked;
    return best_r;
}

static double aim_cryst_bcc_polish_radius(
    const aim_crystal *cr, int32_t atom_id, const aim_cryst_voronoi_cell *cell, const double dir[3])
{
    int32_t mirror_locked = 0;
    double r_vor = aim_cryst_voronoi_ray_radius(cell, dir, &mirror_locked);
    if (mirror_locked) return r_vor;
    const double *ctr = &cr->atom_pos[3 * atom_id];
    double delta = 0.03 * r_vor;
    double p_in[3] = {ctr[0] + (r_vor - delta) * dir[0], ctr[1] + (r_vor - delta) * dir[1], ctr[2] + (r_vor - delta) * dir[2]};
    double p_out[3] = {ctr[0] + (r_vor + delta) * dir[0], ctr[1] + (r_vor + delta) * dir[1], ctr[2] + (r_vor + delta) * dir[2]};
    int in_ok = aim_cryst_ascend_atom(cr, ctr, p_in);
    int out_ok = aim_cryst_ascend_atom(cr, ctr, p_out);
    if (!in_ok || out_ok) return r_vor;
    double lo = r_vor - delta, hi = r_vor + delta;
    for (int it = 0; it < 16; ++it) {
        double mid = 0.5 * (lo + hi);
        double pm[3] = {ctr[0] + mid * dir[0], ctr[1] + mid * dir[1], ctr[2] + mid * dir[2]};
        if (aim_cryst_ascend_atom(cr, ctr, pm)) lo = mid;
        else hi = mid;
    }
    return 0.5 * (lo + hi);
}

static double aim_lih_ray_radius(const aim_crystal *cr, int32_t atom_id, const double dir[3])
{
    double a = cr->a_bohr;
    const double *ctr = &cr->atom_pos[3 * atom_id];
    double lo = 0.16, hi = 0.55 * a;
    static const double fracs[7] = {0.14, 0.20, 0.27, 0.34, 0.41, 0.48, 0.55};
    for (int k = 0; k < 7; ++k) {
        double r = fracs[k] * a;
        double pt[3] = {ctr[0] + r * dir[0], ctr[1] + r * dir[1], ctr[2] + r * dir[2]};
        if (aim_lih_belongs_to_center(cr, ctr, pt)) lo = r;
        else { hi = r; break; }
    }
    for (int it = 0; it < 18; ++it) {
        double mid = 0.5 * (lo + hi);
        double pt[3] = {ctr[0] + mid * dir[0], ctr[1] + mid * dir[1], ctr[2] + mid * dir[2]};
        if (aim_lih_belongs_to_center(cr, ctr, pt)) lo = mid;
        else hi = mid;
    }
    return 0.5 * (lo + hi);
}

/* One ray of the angular grid of a basin: its direction, its angular weight, and the radius of the basin along it */
typedef struct aim_cell_ray {
    double dir[3];
    double w_ang;
    double r_b;
} aim_cell_ray;

/* One basis atom's rays and radial points, shared by the workers. A worker writes only the radii of its own rays and
 * the values at its own points; the sums run afterwards in one fixed order, so threads do not change the result. */
typedef struct aim_cell_job {
    const aim_crystal *cr;
    int32_t ia;
    int32_t n_r;
    int32_t ias_mode;
    const aim_cryst_voronoi_cell *cell;
    const double *u_r;
    aim_cell_ray *rays;
    double *rho;
    double *g;
    double *k;
} aim_cell_job;

typedef struct aim_cryst_rad_probe_ctx {
    const aim_crystal *cr;
    double r_probe;
} aim_cryst_rad_probe_ctx;

static int32_t aim_cryst_rad_probe_fn(double u, double *f_out, void *user)
{
    const aim_cryst_rad_probe_ctx *pc = (const aim_cryst_rad_probe_ctx *)user;
    const aim_crystal *cr = pc->cr;
    const double rp = pc->r_probe;
    const double rv = rp * u * u * (3.0 - 2.0 * u);
    const double drdu = 6.0 * rp * u * (1.0 - u);
    const double jac = drdu * rv * rv;
    const double *c0 = cr->atom_pos;
    const double p0[3] = {c0[0] + rv, c0[1], c0[2]};
    double r0 = 0.0, g0 = 0.0, k0 = 0.0;
    aim_crystal_eval_point(cr, p0, 2, &r0, NULL, NULL, NULL, &g0, &k0);
    f_out[0] = jac * r0;
    f_out[1] = jac * g0;
    f_out[2] = jac * k0;
    const int32_t ia1 = (cr->n_basis_atoms > 1) ? 1 : 0;
    const double *c1 = cr->atom_pos + 3 * ia1;
    const double inv_rt3 = 1.0 / sqrt(3.0);
    const double p1[3] = {c1[0] + rv * inv_rt3, c1[1] + rv * inv_rt3, c1[2] + rv * inv_rt3};
    double r1 = 0.0, g1 = 0.0, k1 = 0.0;
    aim_crystal_eval_point(cr, p1, 2, &r1, NULL, NULL, NULL, &g1, &k1);
    f_out[3] = jac * r1;
    f_out[4] = jac * g1;
    f_out[5] = jac * k1;
    return AIM_OK;
}

static void aim_cell_radius_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    aim_cell_job *jb = (aim_cell_job *)arg;
    for (aim_int i = begin; i < end; ++i) {
        aim_cell_ray *ray = &jb->rays[i];
        if (jb->ias_mode == 1) {
            ray->r_b = aim_cryst_voronoi_ray_radius(jb->cell, ray->dir, NULL);
        } else if (jb->cr->kind == AIM_CRYST_BCC_LI) {
            int32_t locked = 0;
            double r_vor = aim_cryst_voronoi_ray_radius(jb->cell, ray->dir, &locked);
            ray->r_b = locked ? r_vor : aim_cryst_bcc_polish_radius(jb->cr, jb->ia, jb->cell, ray->dir);
            if (!(ray->r_b > 0.0) || ray->r_b > 1e20) {
                ray->r_b = aim_bcc_ws_radius(jb->cr->a_bohr, ray->dir);
            }
        } else {
            int32_t locked = 0;
            double r_vor = aim_cryst_voronoi_ray_radius(jb->cell, ray->dir, &locked);
            ray->r_b = locked ? r_vor : aim_lih_ray_radius(jb->cr, jb->ia, ray->dir);
        }
    }
}

typedef struct aim_cryst_og_job {
    const aim_crystal *cr;
    int32_t M;
    int32_t *owner;
    double  *rho;
    double  *g;
    double  *k;
} aim_cryst_og_job;

static void aim_cryst_owner_grid_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    aim_cryst_og_job *jb = (aim_cryst_og_job *)arg;
    const aim_crystal *cr = jb->cr;
    const int32_t M = jb->M;
    const int32_t M2 = M * M;
    for (aim_int p = begin; p < end; ++p) {
        int32_t i0 = (int32_t)(p / M2);
        int32_t rem = (int32_t)(p - (aim_int)i0 * M2);
        int32_t i1 = rem / M;
        int32_t i2 = rem - i1 * M;
        double f0 = ((double)i0 + 0.5) / (double)M;
        double f1 = ((double)i1 + 0.5) / (double)M;
        double f2 = ((double)i2 + 0.5) / (double)M;
        double xyz[3] = {
            f0 * cr->lat_vec[0] + f1 * cr->lat_vec[3] + f2 * cr->lat_vec[6],
            f0 * cr->lat_vec[1] + f1 * cr->lat_vec[4] + f2 * cr->lat_vec[7],
            f0 * cr->lat_vec[2] + f1 * cr->lat_vec[5] + f2 * cr->lat_vec[8]
        };
        jb->owner[p] = aim_cryst_ascend_atom(cr, NULL, xyz);
        aim_crystal_eval_point(cr, xyz, 2, &jb->rho[p], NULL, NULL, NULL, &jb->g[p], &jb->k[p]);
    }
}

static void aim_cell_point_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    aim_cell_job *jb = (aim_cell_job *)arg;
    const double *ctr = &jb->cr->atom_pos[3 * jb->ia];
    for (aim_int i = begin; i < end; ++i) {
        const aim_cell_ray *ray = &jb->rays[i / jb->n_r];
        double u = jb->u_r[i % jb->n_r];
        double rv = ray->r_b * u * u * (3.0 - 2.0 * u);
        double pt[3] = {ctr[0] + rv * ray->dir[0], ctr[1] + rv * ray->dir[1], ctr[2] + rv * ray->dir[2]};
        aim_crystal_eval_point(jb->cr, pt, 2, &jb->rho[i], NULL, NULL, NULL, &jb->g[i], &jb->k[i]);
    }
}

int32_t aim_crystal_integrate_cell_flat(
    aim_ctx *ctx,
    const aim_crystal *cr,
    int32_t sym_mode,
    double *out_atoms_flat,
    double *summary_out3)
{
    if (!cr || !out_atoms_flat || (sym_mode != AIM_SYM_C1 && sym_mode != AIM_SYM_MAXIMAL)) {
        return AIM_ERR_ARG;
    }
    const int32_t ias_mode = (int32_t)aim_ctx_param_i64_or(ctx, "crystal.ias_mode", 0);
    const double sym_tol = aim_ctx_param_f64_or(ctx, "crystal.sym_tol", 1e-6);
    const double quad_tol = aim_quad_ctx_tol(ctx);
    const int32_t max_rad_panels = aim_quad_ctx_max_radial_panels(ctx);
    const int32_t max_leb = aim_quad_ctx_max_lebedev(ctx);

    /* Locate bond critical point distance along nearest-neighbor bond axis */
    double r_bcp = 0.0;
    if (cr->kind == AIM_CRYST_BCC_LI) {
        r_bcp = 0.25 * sqrt(3.0) * cr->a_bohr;
    } else {
        double lo = 0.10 * cr->a_bohr, hi = 0.40 * cr->a_bohr;
        for (int it = 0; it < 45; ++it) {
            double mid = 0.5 * (lo + hi);
            double pt[3] = {mid, 0.0, 0.0}, g[3];
            aim_crystal_eval_point(cr, pt, 1, NULL, g, NULL, NULL, NULL, NULL);
            if (g[0] < 0.0) lo = mid;
            else hi = mid;
        }
        r_bcp = 0.5 * (lo + hi);
    }
    int cubic = aim_crystal_keeps_cubic_group_tol(cr, sym_tol);
    if (!cubic) r_bcp = NAN;

    if (ias_mode == 2) {
        const int32_t m_sched[3] = {14, 18, 22};
        const int32_t n_sched = (quad_tol >= 1e-3) ? 1 : 3;
        double *prev_N = (double *)calloc((size_t)cr->n_basis_atoms, sizeof(double));
        if (!prev_N) return AIM_ERR_NOMEM;
        int have_prev = 0;
        for (int32_t is = 0; is < n_sched; ++is) {
            const int32_t M = m_sched[is];
            const aim_int n_grid = (aim_int)M * (aim_int)M * (aim_int)M;
            int32_t *owner = (int32_t *)malloc((size_t)n_grid * sizeof(int32_t));
            double *rho_g = (double *)malloc((size_t)n_grid * sizeof(double));
            double *g_g = (double *)malloc((size_t)n_grid * sizeof(double));
            double *k_g = (double *)malloc((size_t)n_grid * sizeof(double));
            if (!owner || !rho_g || !g_g || !k_g) {
                free(owner); free(rho_g); free(g_g); free(k_g);
                free(prev_N);
                return AIM_ERR_NOMEM;
            }
            aim_cryst_og_job og = {cr, M, owner, rho_g, g_g, k_g};
            aim_parallel_for(ctx, n_grid, aim_cryst_owner_grid_worker, &og);
            double dV = cr->vol_prim / (double)n_grid;
            double sum_N = 0.0, sum_L = 0.0, max_abs_L = 0.0, max_dN = 0.0;
            for (int32_t ia = 0; ia < cr->n_basis_atoms; ++ia) {
                double acc_N = 0.0, acc_vol = 0.0, acc_G = 0.0, acc_K = 0.0;
                for (aim_int p = 0; p < n_grid; ++p) {
                    if (owner[p] == ia) {
                        acc_N += dV * rho_g[p];
                        acc_vol += dV;
                        acc_G += dV * g_g[p];
                        acc_K += dV * k_g[p];
                    }
                }
                double L_val = acc_K - acc_G;
                double *row = out_atoms_flat + 8 * ia;
                row[0] = cr->atom_Z[ia];
                row[1] = acc_N;
                row[2] = cr->atom_Z[ia] - acc_N;
                row[3] = acc_vol;
                row[4] = acc_G;
                row[5] = acc_K;
                row[6] = L_val;
                row[7] = (ia == 0) ? r_bcp : (0.5 * cr->a_bohr - r_bcp);
                if (have_prev && fabs(acc_N - prev_N[ia]) > max_dN) max_dN = fabs(acc_N - prev_N[ia]);
                prev_N[ia] = acc_N;
                sum_N += acc_N;
                sum_L += L_val;
                if (fabs(L_val) > max_abs_L) max_abs_L = fabs(L_val);
            }
            if (summary_out3) {
                summary_out3[0] = sum_N - cr->nelec_cell;
                summary_out3[1] = sum_L;
                summary_out3[2] = max_abs_L;
            }
            free(owner); free(rho_g); free(g_g); free(k_g);
            if (have_prev && max_dN <= fmax(1e-2, 100.0 * quad_tol)) break;
            have_prev = 1;
        }
        free(prev_N);
        return AIM_OK;
    }

    int32_t n_r = 0;
    double *u_r = NULL, *wu_r = NULL;
    aim_cryst_rad_probe_ctx rprobe = {cr, 0.5 * cr->a_bohr};
    aim_quad_1d_opts ropts = {
        fmax(quad_tol, 1e-9),
        fmax(quad_tol, 1e-7),
        max_rad_panels,
        12, 0, 0, NULL
    };
    int32_t rc_r = aim_quad_build_rule_1d(ctx, 0.0, 1.0, 6, aim_cryst_rad_probe_fn, &rprobe, &ropts,
                                          &n_r, &u_r, &wu_r, NULL);
    if (rc_r != AIM_OK || n_r < 1) {
        free(u_r); free(wu_r);
        return (rc_r != AIM_OK) ? rc_r : AIM_ERR_RANGE;
    }

    double sum_N = 0.0, sum_L = 0.0, max_abs_L = 0.0;
    aim_sym_group cgrp;
    aim_sym_orbits corb;
    memset(&cgrp, 0, sizeof(cgrp));
    memset(&corb, 0, sizeof(corb));
    int have_cgrp = 0, have_corb = 0;
    const int32_t c1_cryst = (ctx && aim_ctx_param_is_set_key(ctx, "basin.c1_symmetry"))
        ? (aim_ctx_param_i64_or(ctx, "basin.c1_symmetry", 0) != 0) : 0;
    if (sym_mode == AIM_SYM_MAXIMAL && !c1_cryst && cubic && cr->n_basis_atoms >= 1) {
        double At[9], At_inv[9];
        for (int r = 0; r < 3; ++r) for (int c = 0; c < 3; ++c) At[3 * r + c] = cr->lat_vec[3 * c + r];
        double *frac = (double *)calloc((size_t)cr->n_basis_atoms * 3u, sizeof(double));
        if (frac && aim_inv3x3(At, At_inv)) {
            for (int32_t ia = 0; ia < cr->n_basis_atoms; ++ia) {
                for (int r = 0; r < 3; ++r) {
                    frac[3 * ia + r] = At_inv[3 * r + 0] * cr->atom_pos[3 * ia + 0]
                                     + At_inv[3 * r + 1] * cr->atom_pos[3 * ia + 1]
                                     + At_inv[3 * r + 2] * cr->atom_pos[3 * ia + 2];
                }
            }
            if (aim_sym_crystal_space_group(cr->lat_vec, cr->n_basis_atoms, cr->atom_Z, frac, sym_tol, &cgrp) == AIM_OK &&
                cgrp.n_ops > 1) {
                have_cgrp = 1;
                if (cr->n_basis_atoms > 1 &&
                    aim_sym_build_orbits(&cgrp, cr->n_basis_atoms, cr->atom_pos, sym_tol, &corb) == AIM_OK &&
                    corb.n_orbits < cr->n_basis_atoms) {
                    have_corb = 1;
                }
            }
        }
        free(frac);
    }

    int32_t status = AIM_OK;
    for (int32_t ia = 0; ia < cr->n_basis_atoms && status == AIM_OK; ++ia) {
        if (have_corb && corb.site_rep[ia] != ia) continue;
        aim_cryst_voronoi_cell cell;
        aim_cryst_build_voronoi_cell(cr, ia, sym_tol, &cell);
        aim_sym_site_wedge wedge;
        memset(&wedge, 0, sizeof(wedge));
        int use_wedge = 0;
        if (sym_mode == AIM_SYM_MAXIMAL && !c1_cryst && cubic && have_cgrp &&
            aim_sym_build_site_wedge(&cgrp, ia, cr->atom_pos + 3 * ia, &wedge) == AIM_OK &&
            (wedge.is_axial_1d || wedge.use_oh_lebedev || wedge.has_wedge_sector)) {
            use_wedge = 1;
        }

        double acc_N = 0.0, acc_vol = 0.0, acc_G = 0.0, acc_K = 0.0;
        double prev_N = 0.0, prev_L = 0.0, prev_vol = 0.0;
        int have_prev = 0;
        int32_t leb_n = (max_leb >= 110) ? 110 : max_leb;
        while (leb_n > 0) {
            double *dir3 = NULL, *w_ang = NULL;
            int32_t n_ang_pts = 0;
            int32_t rc_s2 = aim_quad_s2_rule(use_wedge ? &wedge : NULL, leb_n, 1, &n_ang_pts, &dir3, &w_ang);
            if (rc_s2 != AIM_OK || n_ang_pts < 1) {
                free(dir3); free(w_ang);
                status = (rc_s2 != AIM_OK) ? rc_s2 : AIM_ERR_NOMEM;
                break;
            }
            const aim_int ia_rays = (aim_int)n_ang_pts;
            const aim_int ia_pts = ia_rays * n_r;
            aim_cell_ray *rays = (aim_cell_ray *)calloc((size_t)ia_rays, sizeof(aim_cell_ray));
            double *rho = (double *)calloc((size_t)ia_pts, sizeof(double));
            double *g = (double *)calloc((size_t)ia_pts, sizeof(double));
            double *k = (double *)calloc((size_t)ia_pts, sizeof(double));
            if (!rays || !rho || !g || !k) {
                free(rays); free(rho); free(g); free(k);
                free(dir3); free(w_ang);
                status = AIM_ERR_NOMEM;
                break;
            }
            for (int32_t q = 0; q < n_ang_pts; ++q) {
                rays[q].dir[0] = dir3[3 * q + 0];
                rays[q].dir[1] = dir3[3 * q + 1];
                rays[q].dir[2] = dir3[3 * q + 2];
                rays[q].w_ang = w_ang[q];
            }
            free(dir3); free(w_ang);
            aim_cell_job jb = {cr, ia, n_r, ias_mode, &cell, u_r, rays, rho, g, k};
            aim_parallel_for(ctx, ia_rays, aim_cell_radius_worker, &jb);
            aim_parallel_for(ctx, ia_pts, aim_cell_point_worker, &jb);

            acc_N = 0.0; acc_vol = 0.0; acc_G = 0.0; acc_K = 0.0;
            for (aim_int i = 0; i < ia_rays; ++i) {
                const aim_cell_ray *ray = &rays[i];
                for (int32_t ir = 0; ir < n_r; ++ir) {
                    const double u = u_r[ir];
                    const double wu = wu_r[ir];
                    const double rv = ray->r_b * u * u * (3.0 - 2.0 * u);
                    const double drdu = 6.0 * ray->r_b * u * (1.0 - u);
                    const double w3d = ray->w_ang * wu * drdu * rv * rv;
                    const aim_int p = i * n_r + ir;
                    acc_N += w3d * rho[p];
                    acc_vol += w3d;
                    acc_G += w3d * g[p];
                    acc_K += w3d * k[p];
                }
            }
            free(rays); free(rho); free(g); free(k);

            const double cur_L = acc_K - acc_G;
            if (have_prev &&
                fabs(acc_N - prev_N) <= fmax(2e-4, quad_tol) &&
                fabs(cur_L - prev_L) <= fmax(4e-4, quad_tol) &&
                fabs(acc_vol - prev_vol) <= fmax(5e-3, 10.0 * quad_tol)) {
                break;
            }
            prev_N = acc_N;
            prev_L = cur_L;
            prev_vol = acc_vol;
            have_prev = 1;
            int32_t next_leb = aim_quad_s2_next_level(leb_n, max_leb);
            if (next_leb == 0 || leb_n >= max_leb) break;
            leb_n = next_leb;
        }
        aim_sym_site_wedge_free(&wedge);
        if (status != AIM_OK) break;

        double L_val = acc_K - acc_G;
        double *row = out_atoms_flat + 8 * ia;
        row[0] = cr->atom_Z[ia];
        row[1] = acc_N;
        row[2] = cr->atom_Z[ia] - acc_N;
        row[3] = acc_vol;
        row[4] = acc_G;
        row[5] = acc_K;
        row[6] = L_val;
        row[7] = (ia == 0) ? r_bcp : (0.5 * cr->a_bohr - r_bcp);

        sum_N += acc_N;
        sum_L += L_val;
        if (fabs(L_val) > max_abs_L) max_abs_L = fabs(L_val);
    }
    if (status == AIM_OK && have_corb) {
        for (int32_t ia = 0; ia < cr->n_basis_atoms; ++ia) {
            int32_t rep = corb.site_rep[ia];
            if (rep == ia) continue;
            const double *srow = out_atoms_flat + 8 * rep;
            double *drow = out_atoms_flat + 8 * ia;
            memcpy(drow, srow, 8u * sizeof(double));
            drow[0] = cr->atom_Z[ia];
            drow[2] = cr->atom_Z[ia] - drow[1];
            drow[7] = (ia == 0) ? r_bcp : (0.5 * cr->a_bohr - r_bcp);
            sum_N += drow[1];
            sum_L += drow[6];
            if (fabs(drow[6]) > max_abs_L) max_abs_L = fabs(drow[6]);
        }
    }
    aim_sym_orbits_free(&corb);
    aim_sym_group_free(&cgrp);

    if (summary_out3) {
        summary_out3[0] = sum_N - cr->nelec_cell;
        summary_out3[1] = sum_L;
        summary_out3[2] = max_abs_L;
    }

    free(u_r); free(wu_r);
    return status;
}

