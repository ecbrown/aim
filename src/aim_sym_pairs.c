/*
 * aim_sym_pairs.c -- pairs of sites (atoms, basins) in orbits under the certified point group
 *
 * Pair terms (couplings, F(A, B), V_xc(A, B)) are scalars or rank-2 tensors of a pair; the group maps a pair onto another
 * pair of the same orbit, so one pair of each orbit is computed and the others are copied (rotated, for a tensor).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

/* perm[g * n_sites + b]: the site that operation g takes site b to, matched within the group's site tolerance; each
 * operation must be a permutation of the sites. AIM_ERR_CONVERGE when one is not. */
AIM_INTERNAL int32_t aim_sym_site_perm(const aim_sym_group *grp, int32_t n_sites, const double *xyz, int32_t *perm)
{
    if (!grp || n_sites <= 0 || !xyz || !perm || grp->n_ops <= 0) return AIM_ERR_ARG;
    const double tol = grp->site_tol > 0.0 ? grp->site_tol : (grp->geom_tol > 0.0 ? 10.0 * grp->geom_tol : 1e-5);
    unsigned char *used = (unsigned char *)malloc((size_t)n_sites);
    if (!used) return AIM_ERR_NOMEM;
    int32_t rc = AIM_OK;
    for (int32_t g = 0; g < grp->n_ops && rc == AIM_OK; ++g) {
        memset(used, 0, (size_t)n_sites);
        for (int32_t b = 0; b < n_sites; ++b) {
            double img[3];
            aim_sym_apply_point(&grp->ops[g], grp->com, xyz + 3 * b, img);
            int32_t best = -1;
            double best_d = tol;
            for (int32_t c = 0; c < n_sites; ++c) {
                const double dx = img[0] - xyz[3 * c], dy = img[1] - xyz[3 * c + 1], dz = img[2] - xyz[3 * c + 2];
                const double d = sqrt(dx * dx + dy * dy + dz * dz);
                if (d <= best_d) { best_d = d; best = c; }
            }
            if (best < 0 || used[best]) { rc = AIM_ERR_CONVERGE; break; }
            used[best] = 1;
            perm[(size_t)g * (size_t)n_sites + (size_t)b] = best;
        }
    }
    free(used);
    return rc;
}

/* The unordered pairs of sites (including a site with itself) in orbits under the group: rep_a/rep_b[a * n + b] is the
 * first pair (lowest a, then b, a <= b) of the orbit of {a, b}, and is_rep[a * n + b] is 1 for that pair itself (for a pair
 * given as (a, b) or (b, a)). A quantity that is a scalar of the pair, symmetric in its two sites, is computed on the
 * representatives and copied to the other members. */
AIM_INTERNAL int32_t aim_sym_pair_map_build(const aim_sym_group *grp, int32_t n_sites, const double *xyz, aim_sym_pair_map *out)
{
    if (!out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    if (!grp || grp->n_ops <= 1 || n_sites <= 0 || !xyz) return AIM_ERR_ARG;
    const size_t nn = (size_t)n_sites * (size_t)n_sites;
    int32_t *perm = (int32_t *)malloc((size_t)grp->n_ops * (size_t)n_sites * sizeof(int32_t));
    out->rep_a = (int32_t *)malloc(nn * sizeof(int32_t));
    out->rep_b = (int32_t *)malloc(nn * sizeof(int32_t));
    out->is_rep = (int32_t *)calloc(nn, sizeof(int32_t));
    int32_t rc = (perm && out->rep_a && out->rep_b && out->is_rep) ? aim_sym_site_perm(grp, n_sites, xyz, perm) : AIM_ERR_NOMEM;
    if (rc != AIM_OK) { free(perm); aim_sym_pair_map_free(out); return rc; }
    out->n_sites = n_sites;
    for (size_t q = 0; q < nn; ++q) { out->rep_a[q] = -1; out->rep_b[q] = -1; }
    for (int32_t a = 0; a < n_sites; ++a) {
        for (int32_t b = a; b < n_sites; ++b) {
            const size_t ab = (size_t)a * (size_t)n_sites + (size_t)b;
            if (out->rep_a[ab] >= 0) continue;
            ++out->n_unique;
            for (int32_t g = 0; g < grp->n_ops; ++g) {
                int32_t ga = perm[(size_t)g * (size_t)n_sites + (size_t)a], gb = perm[(size_t)g * (size_t)n_sites + (size_t)b];
                const int32_t lo = ga < gb ? ga : gb, hi = ga < gb ? gb : ga;
                const size_t k1 = (size_t)lo * (size_t)n_sites + (size_t)hi, k2 = (size_t)hi * (size_t)n_sites + (size_t)lo;
                out->rep_a[k1] = out->rep_a[k2] = a;
                out->rep_b[k1] = out->rep_b[k2] = b;
            }
            out->is_rep[ab] = 1;
        }
    }
    free(perm);
    return AIM_OK;
}

AIM_INTERNAL void aim_sym_pair_map_free(aim_sym_pair_map *pm)
{
    if (!pm) return;
    free(pm->rep_a); free(pm->rep_b); free(pm->is_rep);
    memset(pm, 0, sizeof(*pm));
}

