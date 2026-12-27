/*
 * aim_basin_ray.c — Adaptive Ray Basin Integrator, Attractors & Global Basin Wrappers
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

static int32_t aim_wfn_regional_cost_profile_requested = 0;

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_wfn_regional_cost_profile_set(int32_t enable)
{
    if (enable < 0 || enable > 3) return AIM_ERR_ARG;
    aim_wfn_regional_cost_profile_requested = enable;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_wfn_regional_cost_profile_get(void)
{
    return aim_wfn_regional_cost_profile_requested;
}

AIM_INTERNAL double aim_basin_effective_population_tolerance(const aim_ctx *ctx, double requested_tolerance)
{
    return aim_ctx_param_is_set_key(ctx, "basin.population_tolerance")
        ? aim_ctx_param_f64_or(ctx, "basin.population_tolerance", requested_tolerance)
        : requested_tolerance;
}

AIM_INTERNAL int aim_basin_flow_ray_populations_disagree(const aim_ctx *ctx, double requested_tolerance,
                                                         double flow_population, double ray_population)
{
    const double effective_tolerance = aim_basin_effective_population_tolerance(ctx, requested_tolerance);
    return fabs(flow_population - ray_population) > 2.0 * effective_tolerance;
}

/* The unit of length of the basin integration, bohr: 1 for ordinary molecules. Where two nuclei, or two of the
 * attractors (n_attr may be 0), are closer than 1 bohr it is their distance, so that the lengths built into the
 * integrator shrink with the structure (muonic and other exotic cases, densities scaled down). */
static double aim_basin_unit(const aim_wfn *wfn, int32_t n_attr, const double *attr_xyz)
{
    double d2_min = 1.0;
    for (int32_t a = 0; wfn && a < wfn->n_atoms; ++a) { /* wfn may be NULL: a density source has no atoms of its own */
        for (int32_t b = 0; b < a; ++b) {
            if (!(wfn->atomic_Z[a] > 0.0 && wfn->atomic_Z[b] > 0.0)) continue;
            double dx = wfn->atom_xyz[3 * a] - wfn->atom_xyz[3 * b];
            double dy = wfn->atom_xyz[3 * a + 1] - wfn->atom_xyz[3 * b + 1];
            double dz = wfn->atom_xyz[3 * a + 2] - wfn->atom_xyz[3 * b + 2], d2 = dx * dx + dy * dy + dz * dz;
            if (d2 < d2_min && d2 > 1e-8) d2_min = d2;
        }
    }
    for (int32_t a = 0; a < n_attr; ++a) {
        for (int32_t b = 0; b < a; ++b) {
            double dx = attr_xyz[3 * a] - attr_xyz[3 * b], dy = attr_xyz[3 * a + 1] - attr_xyz[3 * b + 1];
            double dz = attr_xyz[3 * a + 2] - attr_xyz[3 * b + 2], d2 = dx * dx + dy * dy + dz * dz;
            if (d2 < d2_min && d2 > 1e-8) d2_min = d2;
        }
    }
    return d2_min < 1.0 ? sqrt(d2_min) : 1.0;
}

static void aim_eval_extra_edf_pt(
    int32_t n_extra, const aim_edf_term *extra, const double x[3],
    double *rho_io, double g_io[3])
{
    for (int32_t k = 0; k < n_extra; ++k) {
        const aim_edf_term *et = &extra[k];
        double dx = x[0] - et->center[0], dy = x[1] - et->center[1], dz = x[2] - et->center[2];
        double val = et->coeff * exp(-et->alpha * (dx * dx + dy * dy + dz * dz));
        *rho_io += val;
        if (g_io) {
            double c2 = -2.0 * et->alpha * val;
            g_io[0] += c2 * dx;
            g_io[1] += c2 * dy;
            g_io[2] += c2 * dz;
        }
    }
}

/* Locate true (3,-3) electron-density attractors (accounting for inward proton shifts in X-H bonds)
 * with optional ownership-only ECP core guidance and bond-adaptive capture radii. */
static void aim_find_basin_attractors_ext(
    const aim_wfn *wfn,
    int32_t n_extra_edf,
    const aim_edf_term *extra_edf,
    double *att_xyz,
    double *att_cap,
    const uint8_t *only,
    int64_t *n_calls)
{
    int32_t nat = wfn->n_atoms;
    for (int32_t a = 0; a < nat; ++a) {
        att_xyz[3 * a + 0] = wfn->atom_xyz[3 * a + 0];
        att_xyz[3 * a + 1] = wfn->atom_xyz[3 * a + 1];
        att_xyz[3 * a + 2] = wfn->atom_xyz[3 * a + 2];
        att_cap[a] = 0.04;
    }
    if (nat <= 1) return;

    double *scratch = (double *)malloc((size_t)(10 * wfn->nao) * sizeof(double));
    if (!scratch) return;
    double u = aim_basin_unit(wfn, 0, NULL);

    for (int32_t a = 0; a < nat; ++a) {
        if (wfn->atomic_Z[a] <= 0.0) {
            att_cap[a] = 0.0;
            continue;
        }
        if (only && !only[a]) continue; /* the ascent of an atom that is the image of another is that atom's, moved */
        const double *nuc = &wfn->atom_xyz[3 * a];
        double min_nn = 1e30;
        for (int32_t b = 0; b < nat; ++b) {
            if (a == b || wfn->atomic_Z[b] <= 0.0) continue;
            double dx = nuc[0] - wfn->atom_xyz[3 * b + 0];
            double dy = nuc[1] - wfn->atom_xyz[3 * b + 1];
            double dz = nuc[2] - wfn->atom_xyz[3 * b + 2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < min_nn) min_nn = d;
        }
        double leash = 0.20 * min_nn;
        if (leash > 0.25 * u) leash = 0.25 * u;
        if (leash < 0.005 * u) leash = 0.005 * u;

        double cur[3] = {nuc[0], nuc[1], nuc[2]};
        double rho_c = 0.0, g[3] = {0.0};
        aim_eval_density_point_buf(wfn, cur, 1, scratch, &rho_c, g, NULL, NULL, NULL, NULL);
        if (n_calls) ++*n_calls;
        if (n_extra_edf > 0 && extra_edf) aim_eval_extra_edf_pt(n_extra_edf, extra_edf, cur, &rho_c, g);
        double h = (0.25 * leash < 0.015 * u) ? (0.25 * leash) : 0.015 * u;
        for (int it = 0; it < 120; ++it) {
            double gn = sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
            if (gn < 1e-12 || h < 1e-6 * u) break;
            double cand[3] = {cur[0] + h * (g[0] / gn), cur[1] + h * (g[1] / gn), cur[2] + h * (g[2] / gn)};
            double sx = cand[0] - nuc[0], sy = cand[1] - nuc[1], sz = cand[2] - nuc[2];
            if (sx * sx + sy * sy + sz * sz > leash * leash) {
                h *= 0.5;
                continue;
            }
            double rc = 0.0, gc[3] = {0.0};
            aim_eval_density_point_buf(wfn, cand, 1, scratch, &rc, gc, NULL, NULL, NULL, NULL);
            if (n_calls) ++*n_calls;
            if (n_extra_edf > 0 && extra_edf) aim_eval_extra_edf_pt(n_extra_edf, extra_edf, cand, &rc, gc);
            if (rc > rho_c) {
                cur[0] = cand[0]; cur[1] = cand[1]; cur[2] = cand[2];
                rho_c = rc;
                g[0] = gc[0]; g[1] = gc[1]; g[2] = gc[2];
            } else {
                h *= 0.5;
            }
        }
        att_xyz[3 * a + 0] = cur[0];
        att_xyz[3 * a + 1] = cur[1];
        att_xyz[3 * a + 2] = cur[2];
    }

    /* Mirror-plane symmetry of partner attractors: no planes are recorded in 1.7.1, so this loop does not run */
    for (int32_t im = 0; im < wfn->n_mirror_planes; ++im) {
        const double *nm = wfn->mirror_normals[im];
        const double *cb = wfn->mirror_cbar;
        for (int32_t a = 0; a < nat; ++a) {
            double dax = wfn->atom_xyz[3 * a + 0] - cb[0];
            double day = wfn->atom_xyz[3 * a + 1] - cb[1];
            double daz = wfn->atom_xyz[3 * a + 2] - cb[2];
            double proj_n = dax * nm[0] + day * nm[1] + daz * nm[2];
            double rx = cb[0] + dax - 2.0 * proj_n * nm[0];
            double ry = cb[1] + day - 2.0 * proj_n * nm[1];
            double rz = cb[2] + daz - 2.0 * proj_n * nm[2];
            for (int32_t b = a + 1; b < nat; ++b) {
                if (fabs(wfn->atomic_Z[a] - wfn->atomic_Z[b]) > 1e-8) continue;
                double ex = rx - wfn->atom_xyz[3 * b + 0];
                double ey = ry - wfn->atom_xyz[3 * b + 1];
                double ez = rz - wfn->atom_xyz[3 * b + 2];
                if (ex * ex + ey * ey + ez * ez < 1e-12) {
                    double dbx = att_xyz[3 * b + 0] - cb[0];
                    double dby = att_xyz[3 * b + 1] - cb[1];
                    double dbz = att_xyz[3 * b + 2] - cb[2];
                    double pb = dbx * nm[0] + dby * nm[1] + dbz * nm[2];
                    double rbx = cb[0] + dbx - 2.0 * pb * nm[0];
                    double rby = cb[1] + dby - 2.0 * pb * nm[1];
                    double rbz = cb[2] + dbz - 2.0 * pb * nm[2];
                    double mx = 0.5 * (att_xyz[3 * a + 0] + rbx);
                    double my = 0.5 * (att_xyz[3 * a + 1] + rby);
                    double mz = 0.5 * (att_xyz[3 * a + 2] + rbz);
                    att_xyz[3 * a + 0] = mx;
                    att_xyz[3 * a + 1] = my;
                    att_xyz[3 * a + 2] = mz;
                    double pm = (mx - cb[0]) * nm[0] + (my - cb[1]) * nm[1] + (mz - cb[2]) * nm[2];
                    att_xyz[3 * b + 0] = mx - 2.0 * pm * nm[0];
                    att_xyz[3 * b + 1] = my - 2.0 * pm * nm[1];
                    att_xyz[3 * b + 2] = mz - 2.0 * pm * nm[2];
                    break;
                }
            }
        }
    }

    for (int32_t a = 0; a < nat; ++a) {
        if (wfn->atomic_Z[a] <= 0.0) continue;
        double min_nn = 1e30;
        for (int32_t b = 0; b < nat; ++b) {
            if (a == b || wfn->atomic_Z[b] <= 0.0) continue;
            double dx = att_xyz[3 * a + 0] - att_xyz[3 * b + 0];
            double dy = att_xyz[3 * a + 1] - att_xyz[3 * b + 1];
            double dz = att_xyz[3 * a + 2] - att_xyz[3 * b + 2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < min_nn) min_nn = d;
        }
        double r_cap = 0.12 * min_nn;
        if (r_cap > 0.04 * u) r_cap = 0.04 * u;
        if (r_cap < 0.008 * u) r_cap = 0.008 * u;
        att_cap[a] = r_cap;
    }

    free(scratch);
}

AIM_INTERNAL void aim_find_basin_attractors(
    const aim_wfn *wfn,
    double *att_xyz,
    double *att_cap)
{
    aim_find_basin_attractors_ext(wfn, 0, NULL, att_xyz, att_cap, NULL, NULL);
}

AIM_INTERNAL void aim_find_basin_attractors_sel(
    const aim_wfn *wfn,
    const uint8_t *only,
    double *att_xyz,
    double *att_cap,
    int64_t *n_calls)
{
    aim_find_basin_attractors_ext(wfn, 0, NULL, att_xyz, att_cap, only, n_calls);
}

/* ln(rho) and grad(rho)/rho, finite far into the vacuum where rho itself underflows. The scale is the smallest
 * alpha |r - A|^2 among groups used by an exactly nonzero occupied real/imaginary orbital coefficient, also considering
 * half the exponent of every nonzero EDF term. It cancels in the gradient ratio and is subtracted from ln(rho).
 * Returns 0 where the density vanishes (a node). */
/* One Cartesian factor of a primitive Gaussian: v = d^n and dv = n d^(n-1) - 2 alpha d v. The powers are multiplied in
 * the order of the loop "pm = 1; for (i = 1; i < n; ++i) pm *= d; v = pm * d", so the results are that loop's bit for
 * bit, without its trip count that changes from one primitive to the next. */
static inline void aim_cartesian_factor(int n, double alpha, double d, double *v, double *dv)
{
    if (n <= 3) {
        const double p[4] = {1.0, d, d * d, d * d * d};
        double pm = p[n > 0 ? n - 1 : 0];
        *v = p[n];
        *dv = (double)n * pm - 2.0 * alpha * d * *v;
        return;
    }
    double pm = 1.0;
    for (int i = 1; i < n; ++i) pm *= d;
    *v = pm * d;
    *dv = (double)n * pm - 2.0 * alpha * d * *v;
}

AIM_INTERNAL int32_t aim_eval_logdensity_ext(
    const aim_wfn *wfn, const int32_t *group, const int32_t *lead, int32_t n_group,
    const int32_t *orbital_offsets, const aim_logdensity_term *orbital_terms, int32_t all_s,
    int32_t n_extra_edf, const aim_edf_term *extra_edf, const double *x,
    double *scratch, double *ln_rho, double g[3])
{
    int32_t nao = wfn->nao;
    double shift = 1e300;
    double *gauss = scratch + 4 * (size_t)nao; /* one exponential per distinct (centre, exponent) */
    for (int32_t k = 0; k < n_group; ++k) {
        if (lead[k] < 0) {
            gauss[k] = 0.0;
            continue;
        }
        const aim_prim_term *t = &wfn->terms[lead[k]];
        double dx = x[0] - t->center[0], dy = x[1] - t->center[1], dz = x[2] - t->center[2];
        double e = t->alpha * (dx * dx + dy * dy + dz * dz);
        if (e < shift) shift = e;
        gauss[k] = e;
    }
    /* EDFs are added to rho after the AO contraction, so a more diffuse EDF must also
     * participate in the common density scale. Keeping every EDF exponent nonnegative
     * here prevents exp(-ex) from overflowing while retaining signed EDF cancellation. */
    if (wfn->n_edf > 0 || n_extra_edf > 0) {
        for (int32_t k = 0; k < wfn->n_edf; ++k) {
            const aim_edf_term *et = &wfn->edf_terms[k];
            if (et->coeff == 0.0) continue;
            double dx = x[0] - et->center[0], dy = x[1] - et->center[1], dz = x[2] - et->center[2];
            double e = et->alpha * (dx * dx + dy * dy + dz * dz);
            if (0.5 * e < shift) shift = 0.5 * e;
        }
        for (int32_t k = 0; k < n_extra_edf; ++k) {
            const aim_edf_term *et = &extra_edf[k];
            if (et->coeff == 0.0) continue;
            double dx = x[0] - et->center[0], dy = x[1] - et->center[1], dz = x[2] - et->center[2];
            double e = et->alpha * (dx * dx + dy * dy + dz * dz);
            if (0.5 * e < shift) shift = 0.5 * e;
        }
    }
    for (int32_t k = 0; k < n_group; ++k) {
        if (lead[k] < 0) continue;
        double ex = gauss[k] - shift;
        /* The active-group minimum makes ex nonnegative; let exp underflow naturally instead of applying an
         * exponent-only cutoff that could erase a small-coefficient term before cancellation is known. */
        gauss[k] = exp(-ex);
    }
    for (int32_t mu = 0; mu < nao; ++mu) {
        /* Keep the four component sums in registers until the AO row is complete. */
        const int32_t it_beg = wfn->ao_term_off[mu];
        const int32_t it_end = wfn->ao_term_off[mu + 1];
        if (it_end == it_beg + 1 && gauss[group[it_beg]] == 0.0) {
            scratch[0u * (size_t)nao + (size_t)mu] = 0.0;
            scratch[1u * (size_t)nao + (size_t)mu] = 0.0;
            scratch[2u * (size_t)nao + (size_t)mu] = 0.0;
            scratch[3u * (size_t)nao + (size_t)mu] = 0.0;
            continue;
        }
        double a0 = 0.0, a1 = 0.0, a2 = 0.0, a3 = 0.0;
        for (int32_t it = it_beg; it < it_end; ++it) {
            const aim_prim_term *t = &wfn->terms[it];
            double decay = gauss[group[it]];
            if (decay == 0.0) continue;
            double d[3] = {x[0] - t->center[0], x[1] - t->center[1], x[2] - t->center[2]};
            double v[3], dv[3], e = t->weight * decay;
            if (all_s) {
                /* v = 1 for each axis. Retain the Cartesian derivative's subtraction
                 * (including signed zero) and the original product and sum order. */
                a0 += e;
                a1 += e * (0.0 - 2.0 * t->alpha * d[0]);
                a2 += e * (0.0 - 2.0 * t->alpha * d[1]);
                a3 += e * (0.0 - 2.0 * t->alpha * d[2]);
                continue;
            }
            const int32_t lx = t->exp_xyz[0];
            const int32_t ly = t->exp_xyz[1];
            const int32_t lz = t->exp_xyz[2];
            if ((lx | ly | lz) == 0) {
                a0 += e;
                a1 += e * (0.0 - 2.0 * t->alpha * d[0]);
                a2 += e * (0.0 - 2.0 * t->alpha * d[1]);
                a3 += e * (0.0 - 2.0 * t->alpha * d[2]);
                continue;
            }
            if (lx >= 0 && ly >= 0 && lz >= 0 && lx + ly + lz == 1) {
                if (lx == 1) {
                    const double dv0 = 1.0 - 2.0 * t->alpha * d[0] * d[0];
                    const double dv1 = 0.0 - 2.0 * t->alpha * d[1];
                    const double dv2 = 0.0 - 2.0 * t->alpha * d[2];
                    a0 += e * d[0];
                    a1 += e * dv0;
                    a2 += (e * d[0]) * dv1;
                    a3 += (e * d[0]) * dv2;
                } else if (ly == 1) {
                    const double dv0 = 0.0 - 2.0 * t->alpha * d[0];
                    const double dv1 = 1.0 - 2.0 * t->alpha * d[1] * d[1];
                    const double dv2 = 0.0 - 2.0 * t->alpha * d[2];
                    a0 += e * d[1];
                    a1 += (e * dv0) * d[1];
                    a2 += e * dv1;
                    a3 += (e * d[1]) * dv2;
                } else {
                    const double dv0 = 0.0 - 2.0 * t->alpha * d[0];
                    const double dv1 = 0.0 - 2.0 * t->alpha * d[1];
                    const double dv2 = 1.0 - 2.0 * t->alpha * d[2] * d[2];
                    a0 += e * d[2];
                    a1 += (e * dv0) * d[2];
                    a2 += (e * dv1) * d[2];
                    a3 += e * dv2;
                }
                continue;
            }
            for (int k = 0; k < 3; ++k) aim_cartesian_factor(t->exp_xyz[k], t->alpha, d[k], &v[k], &dv[k]);
            a0 += e * v[0] * v[1] * v[2];
            a1 += e * dv[0] * v[1] * v[2];
            a2 += e * v[0] * dv[1] * v[2];
            a3 += e * v[0] * v[1] * dv[2];
        }
        scratch[0u * (size_t)nao + (size_t)mu] = a0;
        scratch[1u * (size_t)nao + (size_t)mu] = a1;
        scratch[2u * (size_t)nao + (size_t)mu] = a2;
        scratch[3u * (size_t)nao + (size_t)mu] = a3;
    }
    double rho = 0.0, gx = 0.0, gy = 0.0, gz = 0.0;
    if (aim_wfn_london_active(wfn)) {
        /* London orbitals: the shifted Gaussian factors in scratch get their phases (the shift is one constant factor of
         * every function, which the derivative rule d(g exp(i k.r)) = (dg + i k g) exp(i k.r) leaves alone), and the
         * orbitals psi_s = sum C chi are complex: rho_s = sum n |psi_s|^2, grad rho_s = 2 sum n Re(psi_s* grad psi_s). */
        const size_t un = (size_t)nao;
        double cstack[2u * 4u * 128u];
        double *cbuf = cstack;
        if (un > 128u) cbuf = (double *)malloc(2u * 4u * un * sizeof(double));
        if (!cbuf || aim_london_apply_jets(wfn, x, 1, scratch, cbuf, cbuf + 4u * un) != AIM_OK) {
            if (cbuf && cbuf != cstack) free(cbuf);
            *ln_rho = NAN;
            g[0] = g[1] = g[2] = NAN;
            return 0;
        }
        const double *a_re = cbuf, *a_im = cbuf + 4u * un;
        enum { AIM_BASIN_LONDON_BATCH = 32 };
        double vr[AIM_BASIN_LONDON_BATCH], vi[AIM_BASIN_LONDON_BATCH];
        double gr[3 * AIM_BASIN_LONDON_BATCH], gi[3 * AIM_BASIN_LONDON_BATCH];
        for (int32_t first = 0; first < wfn->n_no; first += AIM_BASIN_LONDON_BATCH) {
            int32_t count = wfn->n_no - first;
            if (count > AIM_BASIN_LONDON_BATCH) count = AIM_BASIN_LONDON_BATCH;
            const double *cr = wfn->no_C + (size_t)first * un;
            const double *ci = wfn->mo_C_im ? wfn->mo_C_im + (size_t)first * un : NULL;
            aim_london_contract_mo_batch(count, nao, 1, cr, ci, a_re, a_im, vr, vi);
            aim_london_contract_mo_batch(count, nao, 3, cr, ci, a_re + un, a_im + un, gr, gi);
            for (int32_t i = 0; i < count; ++i) {
                const double occ = wfn->no_occ[first + i];
                if (occ == 0.0) continue;
                rho += occ * (vr[i] * vr[i] + vi[i] * vi[i]);
                gx += 2.0 * occ * (vr[i] * gr[3 * i] + vi[i] * gi[3 * i]);
                gy += 2.0 * occ * (vr[i] * gr[3 * i + 1] + vi[i] * gi[3 * i + 1]);
                gz += 2.0 * occ * (vr[i] * gr[3 * i + 2] + vi[i] * gi[3 * i + 2]);
            }
        }
        if (cbuf != cstack) free(cbuf);
    } else if (orbital_offsets) {
        for (int32_t i = 0; i < wfn->n_no; ++i) {
            double occ = wfn->no_occ[i];
            if (occ == 0.0) continue;
            double p[4] = {0.0};
            for (int32_t k = orbital_offsets[i]; k < orbital_offsets[i + 1]; ++k) {
                const aim_logdensity_term *term = &orbital_terms[k];
                const double coefficient = term->coefficient;
                for (int q = 0; q < 4; ++q)
                    p[q] += coefficient * scratch[(size_t)q * (size_t)nao + (size_t)term->ao_index];
            }
            rho += occ * p[0] * p[0];
            gx += 2.0 * occ * p[0] * p[1];
            gy += 2.0 * occ * p[0] * p[2];
            gz += 2.0 * occ * p[0] * p[3];
            if (wfn->mo_C_im) {
                const double *cim = wfn->mo_C_im + (size_t)i * (size_t)nao;
                double pi[4] = {0.0};
                for (int32_t mu = 0; mu < nao; ++mu)
                    for (int q = 0; q < 4; ++q)
                        pi[q] += cim[mu] * scratch[(size_t)q * (size_t)nao + (size_t)mu];
                rho += occ * pi[0] * pi[0];
                gx += 2.0 * occ * pi[0] * pi[1];
                gy += 2.0 * occ * pi[0] * pi[2];
                gz += 2.0 * occ * pi[0] * pi[3];
            }
        }
    } else {
        enum { AIM_BASIN_MO_BATCH = 32, AIM_BASIN_JET_COMPONENTS = 4 };
        double mo_jet[AIM_BASIN_MO_BATCH * AIM_BASIN_JET_COMPONENTS];
        for (int32_t first = 0; first < wfn->n_no; first += AIM_BASIN_MO_BATCH) {
            int32_t count = wfn->n_no - first;
            if (count > AIM_BASIN_MO_BATCH) count = AIM_BASIN_MO_BATCH;
            aim_density_contract_mo_batch(count, nao, AIM_BASIN_JET_COMPONENTS,
                                          wfn->no_C + (size_t)first * (size_t)nao,
                                          scratch, mo_jet);
            for (int32_t i = 0; i < count; ++i) {
                double occ = wfn->no_occ[first + i];
                if (occ == 0.0) continue;
                const double *p = mo_jet + (size_t)i * AIM_BASIN_JET_COMPONENTS;
                rho += occ * p[0] * p[0];
                gx += 2.0 * occ * p[0] * p[1];
                gy += 2.0 * occ * p[0] * p[2];
                gz += 2.0 * occ * p[0] * p[3];
            }
            if (wfn->mo_C_im) {
                aim_density_contract_mo_batch(count, nao, AIM_BASIN_JET_COMPONENTS,
                                              wfn->mo_C_im + (size_t)first * (size_t)nao,
                                              scratch, mo_jet);
                for (int32_t i = 0; i < count; ++i) {
                    double occ = wfn->no_occ[first + i];
                    if (occ == 0.0) continue;
                    const double *p = mo_jet + (size_t)i * AIM_BASIN_JET_COMPONENTS;
                    rho += occ * p[0] * p[0];
                    gx += 2.0 * occ * p[0] * p[1];
                    gy += 2.0 * occ * p[0] * p[2];
                    gz += 2.0 * occ * p[0] * p[3];
                }
            }
        }
    }
    for (int32_t k = 0; k < wfn->n_edf; ++k) {
        const aim_edf_term *et = &wfn->edf_terms[k];
        if (et->coeff == 0.0) continue;
        double d[3] = {x[0] - et->center[0], x[1] - et->center[1], x[2] - et->center[2]};
        double ex = et->alpha * (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]) - 2.0 * shift;
        double decay = exp(-ex);
        if (decay == 0.0) continue;
        double v[3], dv[3], e = et->coeff * decay;
        for (int q = 0; q < 3; ++q) {
            int n = et->exp_xyz[q];
            double pm = 1.0;
            for (int i = 1; i < n; ++i) pm *= d[q];
            v[q] = n ? pm * d[q] : 1.0;
            dv[q] = (n ? (double)n * pm : 0.0) - 2.0 * et->alpha * d[q] * v[q];
        }
        rho += e * v[0] * v[1] * v[2];
        gx += e * dv[0] * v[1] * v[2];
        gy += e * v[0] * dv[1] * v[2];
        gz += e * v[0] * v[1] * dv[2];
    }
    for (int32_t k = 0; k < n_extra_edf; ++k) {
        const aim_edf_term *et = &extra_edf[k];
        if (et->coeff == 0.0) continue;
        double d[3] = {x[0] - et->center[0], x[1] - et->center[1], x[2] - et->center[2]};
        double ex = et->alpha * (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]) - 2.0 * shift;
        double decay = exp(-ex);
        if (decay == 0.0) continue;
        double e = et->coeff * decay;
        double f2a = -2.0 * et->alpha * e;
        rho += e;
        gx += f2a * d[0];
        gy += f2a * d[1];
        gz += f2a * d[2];
    }
    if (!(rho > 0.0)) {
        *ln_rho = -1e300;
        g[0] = g[1] = g[2] = 0.0;
        return 0;
    }
    *ln_rho = log(rho) - 2.0 * shift;
    g[0] = gx / rho; g[1] = gy / rho; g[2] = gz / rho;
    return 1;
}

AIM_INTERNAL int32_t aim_eval_logdensity(const aim_wfn *wfn, const int32_t *group, const int32_t *lead,
                                         int32_t n_group, const int32_t *orbital_offsets,
                                         const aim_logdensity_term *orbital_terms, const double *x,
                                         double *scratch, double *ln_rho, double g[3])
{
    return aim_eval_logdensity_ext(wfn, group, lead, n_group, orbital_offsets, orbital_terms,
                                   0, 0, NULL, x, scratch, ln_rho, g);
}

/* In a shared Gaussian group map, lead[k] is the representative primitive used to set the common log-density scale.
 * Mark a group inactive when every exactly nonzero occupied real/imaginary MO coefficient multiplies only zero-weight
 * terms from it. This is done once by the field builder, never once per owner ODE evaluation. */
AIM_INTERNAL int32_t aim_logdensity_mark_active_groups(
    const aim_wfn *wfn, const int32_t *group, int32_t *lead, int32_t n_group)
{
    if (!wfn || n_group < 0 || (n_group > 0 && (!group || !lead)) || wfn->nao < 0 || wfn->n_no < 0 ||
        !wfn->ao_term_off || (wfn->n_no > 0 && (!wfn->no_C || !wfn->no_occ))) return AIM_ERR_ARG;
    const int32_t n_terms = wfn->ao_term_off[wfn->nao];
    if (n_terms < 0 || (n_terms > 0 && !wfn->terms)) return AIM_ERR_ARG;
    if (n_group == 0) return n_terms == 0 ? AIM_OK : AIM_ERR_ARG;
    for (int32_t k = 0; k < n_group; ++k) lead[k] = -1;
    for (int32_t i = 0; i < wfn->n_no; ++i) {
        if (wfn->no_occ[i] == 0.0) continue;
        const double *real = wfn->no_C + (size_t)i * (size_t)wfn->nao;
        const double *imag = wfn->mo_C_im ? wfn->mo_C_im + (size_t)i * (size_t)wfn->nao : NULL;
        for (int32_t mu = 0; mu < wfn->nao; ++mu) {
            if (real[mu] == 0.0 && (!imag || imag[mu] == 0.0)) continue;
            for (int32_t it = wfn->ao_term_off[mu]; it < wfn->ao_term_off[mu + 1]; ++it) {
                if (wfn->terms[it].weight == 0.0) continue;
                const int32_t k = group[it];
                if (k < 0 || k >= n_group) return AIM_ERR_RANGE;
                if (lead[k] < 0) lead[k] = it;
            }
        }
    }
    return AIM_OK;
}

/* default tolerances per atom of the entry points that take none */
#define AIM_BASIN_TOL_N 5e-5
#define AIM_BASIN_TOL_L 1e-5
#define AIM_BASIN_TOL_E 3e-3
#define AIM_BASIN_MAX_RAYS 400000

/* the density of a wavefunction as the basin integration sees it */
typedef struct aim_wfn_field {
    const aim_wfn *wfn;
    int32_t          a_idx; /* nucleus of the basin, for the BIE field */
    int32_t          compute_bie;
    const aim_energy_table *energy; /* NULL, or the table of the energy density of this wavefunction */
    int32_t         *group; /* [n_terms]: the distinct (centre, exponent) of each term */
    int32_t         *lead;  /* [n_group]: one term of each */
    int32_t          n_group;
    int32_t          all_s;
    int32_t         *orbital_offsets;
    aim_logdensity_term *orbital_terms;
    aim_edf_term    *ecp_core_terms;
    int32_t          n_ecp_core;
    /* the mirror planes of the certified group of the state that guard its ascents (aim_wfn_select_mirror_guards) */
    int32_t          n_mirror_guard;
    int32_t          n_mirror_withdrawn;
    double           mirror_guard_normals[16][3];
    double           mirror_withdrawn_worst; /* the largest normal component of grad ln rho met on a plane that is not a guard (1/bohr) */
} aim_wfn_field;

static void aim_wfn_log_density(const void *user, const double x[3], double *scratch, double *ln_rho, double g[3])
{
    const aim_wfn_field *u = (const aim_wfn_field *)user;
    (void)aim_eval_logdensity_ext(u->wfn, u->group, u->lead, u->n_group, u->orbital_offsets, u->orbital_terms,
                                  u->all_s, u->n_ecp_core, u->ecp_core_terms, x, scratch, ln_rho, g);
}

static int32_t aim_wfn_log_hessian(const void *user, const double x[3], double *scratch, double H[9])
{
    const aim_wfn_field *u = (const aim_wfn_field *)user;
    double rho = 0.0, grad[3], hess[9];
    aim_eval_density_point_buf(u->wfn, x, 2, scratch, &rho, grad, hess, NULL, NULL, NULL);
    if (!(rho > 1e-300) || !isfinite(rho)) return AIM_ERR_RANGE;
    for (int i = 0; i < 3; ++i) {
        const double gi = grad[i] / rho;
        for (int j = 0; j < 3; ++j) H[3 * i + j] = hess[3 * i + j] / rho - gi * (grad[j] / rho);
    }
    return aim_all_finite(H, 9) ? AIM_OK : AIM_ERR_RANGE;
}

static double aim_wfn_density(const void *user, const double x[3], double *scratch)
{
    const aim_wfn_field *u = (const aim_wfn_field *)user;
    double rho = 0.0;
    aim_eval_density_point_buf(u->wfn, x, 0, scratch, &rho, NULL, NULL, NULL, NULL, NULL);
    return rho;
}

static void aim_wfn_sample(const void *user, const double x[3], double *scratch, double out4[4])
{
    const aim_wfn_field *u = (const aim_wfn_field *)user;
    out4[0] = out4[1] = out4[2] = out4[3] = 0.0;
    aim_eval_density_point_buf(u->wfn, x, 2, scratch, &out4[0], NULL, NULL, NULL, &out4[1], &out4[2]);
    if (u->compute_bie && !(u->energy && aim_energy_table_eval(u->energy, x, &out4[3]))) {
        aim_eval_maxwell_point(u->wfn, x, u->a_idx, scratch + 10 * u->wfn->nao,
                                 NULL, NULL, NULL, NULL, &out4[3]);
    }
}

static void aim_wfn_field_free(aim_wfn_field *u)
{
    if (u) {
        free(u->group);
        free(u->orbital_offsets);
        free(u->orbital_terms);
        free(u->ecp_core_terms);
    }
    free(u);
}

/* Ownership-only synthetic Gaussian core guide for hollow ECP valence densities missing <EDF>. */
static void aim_wfn_field_detect_ecp_core(aim_wfn_field *u)
{
    const aim_wfn *wfn = u->wfn;
    if (!wfn || wfn->n_edf > 0 || wfn->n_atoms < 2 || wfn->nao <= 0) return;
    double *scr = (double *)malloc((size_t)(10 * wfn->nao) * sizeof(double));
    if (!scr) return;
    static const double dirs6[6][3] = {
        {1,0,0}, {-1,0,0}, {0,1,0}, {0,-1,0}, {0,0,1}, {0,0,-1}
    };
    aim_edf_term *terms = (aim_edf_term *)calloc((size_t)wfn->n_atoms * 3u, sizeof(aim_edf_term));
    if (!terms) { free(scr); return; }
    int32_t n_terms = 0;
    for (int32_t a = 0; a < wfn->n_atoms; ++a) {
        if (wfn->atomic_Z[a] < 2.0) continue;
        const double *ra = &wfn->atom_xyz[3 * a];
        double rho0 = 0.0, g0[3] = {0.0}, lap0 = 0.0;
        aim_eval_density_point_buf(wfn, ra, 2, scr, &rho0, g0, NULL, &lap0, NULL, NULL);
        if (!(lap0 >= 0.0 || rho0 < 0.05)) continue;
        double r_max = 2.20;
        if (wfn->n_atoms >= 2) {
            double nn = 1e30;
            for (int32_t b = 0; b < wfn->n_atoms; ++b) {
                if (b == a) continue;
                double dx = ra[0] - wfn->atom_xyz[3 * b + 0];
                double dy = ra[1] - wfn->atom_xyz[3 * b + 1];
                double dz = ra[2] - wfn->atom_xyz[3 * b + 2];
                double d = sqrt(dx * dx + dy * dy + dz * dz);
                if (d < nn) nn = d;
            }
            if (0.48 * nn < r_max) r_max = 0.48 * nn;
        }
        if (r_max <= 0.16) continue;
        double best_rho = rho0, best_r = 0.0;
        for (int32_t k = 0; k < 32; ++k) {
            double r = 0.10 + (r_max - 0.10) * (double)k / 31.0;
            double avg = 0.0;
            for (int d = 0; d < 6; ++d) {
                double pt[3] = {ra[0] + r * dirs6[d][0], ra[1] + r * dirs6[d][1], ra[2] + r * dirs6[d][2]};
                double rv = 0.0;
                aim_eval_density_point_buf(wfn, pt, 0, scr, &rv, NULL, NULL, NULL, NULL, NULL);
                avg += rv;
            }
            avg /= 6.0;
            if (avg > best_rho) {
                best_rho = avg;
                best_r = r;
            }
        }
        if (best_r > 0.15 && best_rho > 1.05 * rho0) {
            static const double a_scale[3] = {16.0, 4.5, 1.65};
            static const double c_scale[3] = {20.0, 6.0, 2.2};
            double inv_r2 = 1.0 / (best_r * best_r);
            for (int m = 0; m < 3; ++m) {
                aim_edf_term *et = &terms[n_terms++];
                et->center[0] = ra[0];
                et->center[1] = ra[1];
                et->center[2] = ra[2];
                et->alpha = a_scale[m] * inv_r2;
                et->coeff = c_scale[m] * best_rho;
            }
        }
    }
    if (n_terms > 0) {
        u->ecp_core_terms = terms;
        u->n_ecp_core = n_terms;
    } else {
        free(terms);
    }
    free(scr);
}

/* Real spinor channels and symmetry blocks can hold many exact zeros. Pack
 * each retained coefficient with its AO index, keeping its position in the
 * sum. Use the dense contraction for nearly full matrices. */
static void aim_wfn_field_pack_orbitals(aim_wfn_field *u)
{
    const aim_wfn *wfn = u->wfn;
    if (wfn->mo_C_im || aim_wfn_london_active(wfn)) return;
    size_t total = (size_t)wfn->n_no * (size_t)wfn->nao, count = 0;
    for (size_t k = 0; k < total; ++k) count += wfn->no_C[k] != 0.0;
    if (count > total / 2) return;
    size_t offset_count = (size_t)wfn->n_no + 1u;
    if (count > INT32_MAX || count > SIZE_MAX / sizeof(aim_logdensity_term) ||
        offset_count > SIZE_MAX / sizeof(int32_t)) return;
    int32_t *offsets = malloc(offset_count * sizeof(*offsets));
    aim_logdensity_term *terms = malloc((count ? count : 1u) * sizeof(*terms));
    if (!offsets || !terms) {
        free(offsets);
        free(terms);
        return;
    }
    int32_t used = 0;
    for (int32_t i = 0; i < wfn->n_no; ++i) {
        offsets[i] = used;
        const double *ci = wfn->no_C + (size_t)i * (size_t)wfn->nao;
        for (int32_t mu = 0; mu < wfn->nao; ++mu) {
            if (ci[mu] != 0.0) terms[used++] = (aim_logdensity_term){ci[mu], mu};
        }
    }
    offsets[wfn->n_no] = used;
    u->orbital_offsets = offsets;
    u->orbital_terms = terms;
}

/* A mirror plane of the certified group is a guard of the ascents: a trajectory that would cross it is projected onto it, and its normal
 * gradient is taken for zero there. That holds where the density is symmetric about the plane to rounding, and the certificate of a state
 * does not say so: it holds the density to the tolerance of the declared convergence of the state (aim_sym_tolerances, 1e-8 to 1e-7), and
 * a state that stopped at its criteria is symmetric to a few 1e-9 only (C2H2 in cc-pVDZ, at the end of the declared convergence: the
 * normal component of grad ln rho on the C-C plane 1.9e-9). A probe of the surface search within the shift of the zero-flux surface from
 * the plane, about the normal component over the curvature of ln rho across the plane, is then pushed through it and clamped on it, where
 * the ascent converges in the plane to the saddle and sits in the numerical cycle of the natural-time steps at the tolerance of their
 * error; its ascent does not finish, and the ray is unresolved. A plane is therefore a guard where the normal component of grad ln rho
 * on it is at most AIM_MIRROR_GUARD_TOL at every sample of the plane, a shift of the surface of about 1e-11 bohr at the normal curvatures
 * of 0.1 and above met at the probes, 5e-4 of the 2e-8 bohr bracket of the surface search (aim_ray_bracket_width), so that a probe is
 * within it once in 2000. The densities that the SCF returns cylindrical or symmetric to rounding have 1e-14 to 1e-13 and keep their
 * guards bit for bit. A plane that is not a guard is withdrawn by name: the ascents follow the density, which is the ownership that
 * the density has; fewer than three samples of a plane are not a verification and withdraw it. */
#define AIM_MIRROR_GUARD_TOL 1e-12

static void aim_wfn_select_mirror_guards(const aim_wfn *wfn, aim_wfn_field *u, const aim_basin_field *fd)
{
    u->n_mirror_guard = 0;
    u->n_mirror_withdrawn = 0;
    u->mirror_withdrawn_worst = 0.0;
    const int32_t n_cert = (wfn->n_mirror_planes < 16) ? wfn->n_mirror_planes : 16;
    if (n_cert <= 0 || !fd->log_density) return;
    double *scratch = (double *)malloc((size_t)(fd->n_scratch > 0 ? fd->n_scratch : 1) * sizeof(double));
    static const double radius[4] = {0.3, 0.9, 2.1, 4.3};
    static const double angle[5] = {0.41, 1.57, 2.73, 4.12, 5.51};
    for (int32_t im = 0; im < n_cert; ++im) {
        const double *n = wfn->mirror_normals[im];
        /* an orthonormal frame of the plane */
        double e1[3], e2[3];
        const int pick = (fabs(n[0]) <= fabs(n[1]) && fabs(n[0]) <= fabs(n[2])) ? 0 : ((fabs(n[1]) <= fabs(n[2])) ? 1 : 2);
        double t[3] = {0.0, 0.0, 0.0};
        t[pick] = 1.0;
        e1[0] = t[1] * n[2] - t[2] * n[1];
        e1[1] = t[2] * n[0] - t[0] * n[2];
        e1[2] = t[0] * n[1] - t[1] * n[0];
        const double l1 = sqrt(e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2]);
        int guard = scratch != NULL && l1 > 0.0;
        double worst = 0.0;
        int32_t n_sampled = 0;
        if (guard) {
            for (int q = 0; q < 3; ++q) e1[q] /= l1;
            e2[0] = n[1] * e1[2] - n[2] * e1[1];
            e2[1] = n[2] * e1[0] - n[0] * e1[2];
            e2[2] = n[0] * e1[1] - n[1] * e1[0];
            for (int ir = 0; ir < 4; ++ir) {
                for (int ia = 0; ia < 5; ++ia) {
                    const double ca = cos(angle[ia] + 0.37 * ir), sa = sin(angle[ia] + 0.37 * ir);
                    double x[3], ln_rho = 0.0, g[3] = {0.0, 0.0, 0.0};
                    for (int q = 0; q < 3; ++q) x[q] = wfn->mirror_cbar[q] + radius[ir] * (ca * e1[q] + sa * e2[q]);
                    fd->log_density(fd->user, x, scratch, &ln_rho, g);
                    if (!isfinite(ln_rho) || !isfinite(g[0]) || !isfinite(g[1]) || !isfinite(g[2])) continue;
                    ++n_sampled;
                    const double gn = fabs(n[0] * g[0] + n[1] * g[1] + n[2] * g[2]);
                    if (gn > worst) worst = gn;
                }
            }
            if (n_sampled < 3 || !(worst <= AIM_MIRROR_GUARD_TOL)) guard = 0;
        }
        if (guard) {
            memcpy(u->mirror_guard_normals[u->n_mirror_guard++], n, 3u * sizeof(double));
        } else {
            ++u->n_mirror_withdrawn;
            if (n_sampled < 3) worst = INFINITY;
            if (worst > u->mirror_withdrawn_worst) u->mirror_withdrawn_worst = worst;
        }
    }
    free(scratch);
}

/* the observer of the context is told which certified planes are not guards, once for the field */
static void aim_report_mirror_guards(const aim_ctx *ctx, const aim_wfn_field *u)
{
    if (!ctx || !u || u->n_mirror_withdrawn <= 0) return;
    char detail[300];
    (void)snprintf(detail, sizeof(detail),
                   "%d of the %d mirror planes that the state certifies are not guards of the ascents: the normal component of grad ln rho on "
                   "them is %.2e at the worst of %d samples each, above the %.0e that a guard needs, so that the ascents follow the density",
                   (int)u->n_mirror_withdrawn, (int)(u->n_mirror_guard + u->n_mirror_withdrawn), u->mirror_withdrawn_worst, 20, AIM_MIRROR_GUARD_TOL);
    aim_report_progress(ctx, "basins", 0.0, 0, 0, detail);
}

/* the field of nucleus a_idx with one attractor per nucleus; att[4 nat] holds their positions and capture radii */
static int32_t aim_wfn_basin_field(const aim_wfn *wfn, int32_t a_idx, int32_t compute_bie, double *att,
                                     aim_wfn_field *u, aim_basin_field *fd)
{
    int32_t n_terms = wfn->ao_term_off[wfn->nao];
    u->group = (int32_t *)malloc(2u * (size_t)(n_terms > 0 ? n_terms : 1) * sizeof(int32_t));
    if (!u->group) return AIM_ERR_NOMEM;
    u->lead = u->group + (n_terms > 0 ? n_terms : 1);
    u->n_group = 0;
    u->all_s = 1;
    for (int32_t i = 0; i < n_terms; ++i) {
        const aim_prim_term *t = &wfn->terms[i];
        if (t->exp_xyz[0] != 0 || t->exp_xyz[1] != 0 || t->exp_xyz[2] != 0) u->all_s = 0;
        int32_t k = 0;
        for (; k < u->n_group; ++k) {
            const aim_prim_term *s = &wfn->terms[u->lead[k]];
            if (s->alpha == t->alpha && s->center[0] == t->center[0] && s->center[1] == t->center[1] &&
                s->center[2] == t->center[2]) {
                break;
            }
        }
        if (k == u->n_group) u->lead[u->n_group++] = i;
        u->group[i] = k;
    }
    u->wfn = wfn;
    int32_t support_status = aim_logdensity_mark_active_groups(wfn, u->group, u->lead, u->n_group);
    if (support_status != AIM_OK) return support_status;
    aim_wfn_field_pack_orbitals(u);
    u->a_idx = a_idx;
    u->compute_bie = compute_bie;
    u->ecp_core_terms = NULL;
    u->n_ecp_core = 0;
    aim_wfn_field_detect_ecp_core(u);
    double *att_cap = att + 3 * wfn->n_atoms;
    aim_find_basin_attractors_ext(wfn, u->n_ecp_core, u->ecp_core_terms, att, att_cap, NULL, NULL);
    memset(fd, 0, sizeof(*fd));
    fd->user = u;
    aim_int jet = (aim_int)10 * wfn->nao + 4 * (1 + wfn->n_xc_modes);
    aim_int lnr = (aim_int)4 * wfn->nao + u->n_group;
    fd->n_scratch = jet > lnr ? jet : lnr;
    fd->log_density = aim_wfn_log_density;
    fd->log_hessian = aim_wfn_log_hessian;
    fd->density = aim_wfn_density;
    fd->sample = aim_wfn_sample;
    fd->n_attr = wfn->n_atoms;
    fd->target = a_idx;
    fd->attr_xyz = att;
    fd->attr_cap = att_cap;
    fd->attr_weight = wfn->atomic_Z;
    for (int q = 0; q < 3; ++q) fd->origin[q] = wfn->atom_xyz[3 * a_idx + q];
    fd->origin_Z = wfn->atomic_Z[a_idx];
    fd->compute_bie = compute_bie;
    fd->n_center = wfn->n_atoms;
    fd->center_xyz = wfn->atom_xyz;
    aim_wfn_select_mirror_guards(wfn, u, fd);
    fd->n_mirror = u->n_mirror_guard;
    fd->mirror_normals = &u->mirror_guard_normals[0][0];
    fd->mirror_point = wfn->mirror_cbar;
    return AIM_OK;
}

/* Fits the capture radii of fd (fd->attr_cap == cap) in the unit of length of the case (aim_basin_unit): the number
 * of balls that cannot be verified, or a negative status. A listed attractor that is no maximum counts as one. */
static int32_t aim_basin_fit(const aim_wfn *wfn, aim_basin_field *fd, double *cap)
{
    double unit = aim_basin_unit(wfn, fd->n_attr, fd->attr_xyz);
    if (unit >= 1.0) return aim_basin_fit_capture(fd, cap);
    aim_basin_view *view = aim_basin_view_create(fd, unit);
    if (!view) return AIM_ERR_NOMEM;
    const aim_basin_field *in_unit = aim_basin_view_field(view);
    double *cap_unit = (double *)in_unit->attr_cap;
    int32_t bad = aim_basin_fit_capture(in_unit, cap_unit);
    for (int32_t k = 0; bad >= 0 && k < fd->n_attr; ++k) {
        if (cap_unit[k] != cap[k] / unit) cap[k] = cap_unit[k] * unit; /* a radius that the fit reduced */
    }
    aim_basin_view_destroy(view);
    return bad;
}

/* Integrates the basin of fd->target, or with dir3 one ray of it, in the unit of length of the case. nucleus, where
 * not NULL, is where the rays of the target are to start: it is used only if it ascends to the target, else they
 * start at fd->origin. fd->origin and fd->origin_Z are left as used. */
/* ---- the guide of the ray integrator (1.12.0), aim_ctx_set_basin_guide ---- */
typedef struct aim_guide_user {
    const aim_density_source *src;
} aim_guide_user;

/* a density source as the density of a field: ln rho and grad rho / rho from order 1, rho from order 0 */
static void aim_source_log_density(const void *user, const double x[3], double *scratch, double *ln_rho, double g[3])
{
    const aim_guide_user *u = (const aim_guide_user *)user;
    double rho = 0.0, grad[3] = {0.0, 0.0, 0.0};
    int32_t st = u->src->eval(u->src->user, x, 1, scratch, &rho, grad, NULL);
    if (st != AIM_OK || !(rho > 0.0) || !isfinite(rho) || !isfinite(grad[0]) || !isfinite(grad[1]) ||
        !isfinite(grad[2])) {
        /* a source that fails or is not positive here gives no ascent */
        *ln_rho = -1e300;
        g[0] = g[1] = g[2] = 0.0;
        return;
    }
    *ln_rho = log(rho);
    for (int q = 0; q < 3; ++q) g[q] = grad[q] / rho;
}

static int32_t aim_source_log_hessian(const void *user, const double x[3], double *scratch, double H[9])
{
    const aim_guide_user *u = (const aim_guide_user *)user;
    double rho = 0.0, grad[3], hess[9];
    int32_t rc = u->src->eval(u->src->user, x, 2, scratch, &rho, grad, hess);
    if (rc != AIM_OK) return rc;
    if (!(rho > 1e-300) || !isfinite(rho) || !aim_all_finite(grad, 3) || !aim_all_finite(hess, 9))
        return AIM_ERR_RANGE;
    for (int i = 0; i < 3; ++i) {
        const double gi = grad[i] / rho;
        for (int j = 0; j < 3; ++j) H[3 * i + j] = hess[3 * i + j] / rho - gi * (grad[j] / rho);
    }
    return aim_all_finite(H, 9) ? AIM_OK : AIM_ERR_RANGE;
}

static double aim_source_density(const void *user, const double x[3], double *scratch)
{
    const aim_guide_user *u = (const aim_guide_user *)user;
    double rho = 0.0;
    return u->src->eval(u->src->user, x, 0, scratch, &rho, NULL, NULL) == AIM_OK && isfinite(rho) ? rho : 0.0;
}

/* density only: G, K and V_BIE are not available from a density source and are left at zero */
static void aim_source_sample(const void *user, const double x[3], double *scratch, double out4[4])
{
    out4[0] = aim_source_density(user, x, scratch);
    out4[1] = out4[2] = out4[3] = 0.0;
}

static void aim_guide_log_density(const void *user, const double x[3], double *scratch, double *ln_rho, double g[3])
{
    aim_basin_stats_add(AIM_STAT_GUIDE_CALLS, 1);
    aim_source_log_density(user, x, scratch, ln_rho, g);
}

static int32_t aim_guide_log_hessian(const void *user, const double x[3], double *scratch, double H[9])
{
    aim_basin_stats_add(AIM_STAT_GUIDE_CALLS, 1);
    return aim_source_log_hessian(user, x, scratch, H);
}

static double aim_guide_density(const void *user, const double x[3], double *scratch)
{
    return aim_source_density(user, x, scratch);
}

/* a field that counts the calls of another one (measurements and tests only, aim_basin_stats_enable) */
typedef struct aim_counted_field {
    aim_basin_field base;
} aim_counted_field;

static void aim_counted_log_density(const void *user, const double x[3], double *scratch, double *ln_rho, double g[3])
{
    const aim_counted_field *c = (const aim_counted_field *)user;
    aim_basin_stats_add(AIM_STAT_EXACT_LOGRHO, 1);
    c->base.log_density(c->base.user, x, scratch, ln_rho, g);
}

static int32_t aim_counted_log_hessian(const void *user, const double x[3], double *scratch, double H[9])
{
    const aim_counted_field *c = (const aim_counted_field *)user;
    aim_basin_stats_add(AIM_STAT_EXACT_LOGRHO, 1);
    return c->base.log_hessian(c->base.user, x, scratch, H);
}

static double aim_counted_density(const void *user, const double x[3], double *scratch)
{
    const aim_counted_field *c = (const aim_counted_field *)user;
    aim_basin_stats_add(AIM_STAT_EXACT_DENSITY, 1);
    return c->base.density(c->base.user, x, scratch);
}

static void aim_counted_sample(const void *user, const double x[3], double *scratch, double out4[4])
{
    const aim_counted_field *c = (const aim_counted_field *)user;
    aim_basin_stats_add(AIM_STAT_EXACT_DENSITY, 1);
    c->base.sample(c->base.user, x, scratch, out4);
}

static void aim_apply_ctx_basin_field_params(aim_ctx *ctx, aim_basin_field *fd)
{
    if (!ctx || !fd) return;
    fd->ray_nprobe = (int32_t)aim_ctx_param_i64_or(ctx, "basin.ray_nprobe", 512);
    fd->ray_max_segments = (int32_t)aim_ctx_param_i64_or(ctx, "basin.ray_max_segments", 16);
    if (aim_ctx_param_is_set_key(ctx, "basin.ray_max_depth"))
        fd->ray_max_depth = (int32_t)aim_ctx_param_i64_or(ctx, "basin.ray_max_depth", 14);
    else if (fd->ray_max_depth <= 0)
        fd->ray_max_depth = 14;
    fd->line_npanel = (int32_t)aim_ctx_param_i64_or(ctx, "basin.line_npanel", 64);
    fd->ascent_max_steps = (int32_t)aim_ctx_param_i64_or(ctx, "basin.ascent_max_steps", 6000);
    fd->stiff_max_steps = (int32_t)aim_ctx_param_i64_or(ctx, "basin.stiff_max_steps", 3000);
    /* the BIE stage of a project run has one deadline for all of its fields; a direct call with basin.max_seconds set gets
     * one per field */
    const double budget_s = aim_ctx_param_f64_or(ctx, "basin.max_seconds", 0.0);
    fd->deadline_ns = ctx->bie_deadline_ns > 0 ? ctx->bie_deadline_ns
        : ((budget_s > 0.0 && isfinite(budget_s) && budget_s < 1.0e7) ? aim_sym_now_ns() + (int64_t)(budget_s * 1.0e9) : 0);
    fd->deadline_cut = ctx->bie_deadline_ns > 0 ? &ctx->bie_budget_cut : NULL;
}

static int32_t aim_basin_integrate(aim_ctx *ctx, const aim_wfn *wfn, aim_basin_field *fd,
                                     const double *nucleus, double nucleus_Z, const aim_ray_tol *tol,
                                     int64_t max_rays, const double *dir3,
                                     aim_ray_accum *tot, aim_basin_report *rep)
{
    aim_apply_ctx_basin_field_params(ctx, fd);
    double unit = aim_basin_unit(wfn, fd->n_attr, fd->attr_xyz);
    /* the guide, if the context has one: a field of its own with the same attractors, hung on fd for this call */
    aim_guide_user guide_user;
    aim_basin_field guide_field;
    double *guide_att_xyz = NULL;
    double *guide_att_cap = NULL;
    aim_int saved_n_scratch = fd->n_scratch;
    const aim_basin_field *saved_guide = fd->guide;
    if (ctx && ctx->has_guide) {
        guide_user.src = &ctx->guide;
        if (ctx->guide.n_scratch > fd->n_scratch) fd->n_scratch = ctx->guide.n_scratch;
        guide_field = *fd;
        guide_field.guide = NULL;
        guide_field.phi_fold = 0;
        guide_field.symmetry_certified = 0;
        guide_field.user = &guide_user;
        guide_field.log_density = aim_guide_log_density;
        guide_field.log_hessian = aim_guide_log_hessian;
        guide_field.density = aim_guide_density;
        guide_field.sample = NULL;
        int guide_ok = (fd->n_attr > 0);
        if (guide_ok) {
            guide_att_xyz = (double *)malloc(3u * (size_t)fd->n_attr * sizeof(double));
            guide_att_cap = (double *)malloc((size_t)fd->n_attr * sizeof(double));
            double *g_scr = (double *)malloc((size_t)(ctx->guide.n_scratch > 0 ? ctx->guide.n_scratch : 1) * sizeof(double));
            if (!guide_att_xyz || !guide_att_cap || !g_scr) {
                guide_ok = 0;
            } else {
                const double leash = 0.15 * unit;
                for (int32_t a = 0; a < fd->n_attr && guide_ok; ++a) {
                    const double *orig_a = &fd->attr_xyz[3 * a];
                    const double rho_check = aim_source_density(&guide_user, orig_a, g_scr);
                    if (!(rho_check > 0.0) || !isfinite(rho_check)) {
                        guide_ok = 0;
                        break;
                    }
                    double cur[3] = {orig_a[0], orig_a[1], orig_a[2]};
                    double ln0 = -1e300, gg[3] = {0.0, 0.0, 0.0};
                    aim_source_log_density(&guide_user, cur, g_scr, &ln0, gg);
                    double step_h = 0.25 * leash;
                    if (step_h > 0.015 * unit) step_h = 0.015 * unit;
                    for (int it = 0; it < 30; ++it) {
                        const double gn = sqrt(gg[0] * gg[0] + gg[1] * gg[1] + gg[2] * gg[2]);
                        if (!(gn > 1e-12) || step_h < 1e-5 * unit) break;
                        const double cand[3] = {
                            cur[0] + step_h * (gg[0] / gn),
                            cur[1] + step_h * (gg[1] / gn),
                            cur[2] + step_h * (gg[2] / gn)
                        };
                        const double sx = cand[0] - orig_a[0];
                        const double sy = cand[1] - orig_a[1];
                        const double sz = cand[2] - orig_a[2];
                        if (sx * sx + sy * sy + sz * sz > leash * leash) {
                            step_h *= 0.5;
                            continue;
                        }
                        double lnc = -1e300, gc[3] = {0.0, 0.0, 0.0};
                        aim_source_log_density(&guide_user, cand, g_scr, &lnc, gc);
                        if (isfinite(lnc) && lnc > ln0) {
                            cur[0] = cand[0]; cur[1] = cand[1]; cur[2] = cand[2];
                            ln0 = lnc;
                            gg[0] = gc[0]; gg[1] = gc[1]; gg[2] = gc[2];
                        } else {
                            step_h *= 0.5;
                        }
                    }
                    guide_att_xyz[3 * a + 0] = cur[0];
                    guide_att_xyz[3 * a + 1] = cur[1];
                    guide_att_xyz[3 * a + 2] = cur[2];
                }
                if (guide_ok) {
                    for (int32_t a = 0; a < fd->n_attr; ++a) {
                        double min_nn = 1e30;
                        for (int32_t b = 0; b < fd->n_attr; ++b) {
                            if (b == a) continue;
                            const double dx = guide_att_xyz[3 * a + 0] - guide_att_xyz[3 * b + 0];
                            const double dy = guide_att_xyz[3 * a + 1] - guide_att_xyz[3 * b + 1];
                            const double dz = guide_att_xyz[3 * a + 2] - guide_att_xyz[3 * b + 2];
                            const double d = sqrt(dx * dx + dy * dy + dz * dz);
                            if (d < min_nn) min_nn = d;
                        }
                        double r_cap = (fd->n_attr > 1) ? (0.12 * min_nn) : (0.04 * unit);
                        if (r_cap > 0.04 * unit) r_cap = 0.04 * unit;
                        if (r_cap < 0.008 * unit) r_cap = 0.008 * unit;
                        if (fd->attr_cap && fd->attr_cap[a] > 0.0 && fd->attr_cap[a] < r_cap) {
                            r_cap = fd->attr_cap[a];
                        }
                        guide_att_cap[a] = r_cap;
                    }
                    guide_field.attr_xyz = guide_att_xyz;
                    guide_field.attr_cap = guide_att_cap;
                    fd->guide = &guide_field;
                }
            }
            free(g_scr);
        }
    }
    aim_basin_view *view = NULL;
    aim_basin_field in_unit = *fd;
    if (unit < 1.0) {
        view = aim_basin_view_create(fd, unit);
        if (!view) {
            free(guide_att_xyz);
            free(guide_att_cap);
            fd->guide = saved_guide;
            fd->n_scratch = saved_n_scratch;
            return AIM_ERR_NOMEM;
        }
        in_unit = *aim_basin_view_field(view);
    }
    int32_t status = AIM_OK;
    if (nucleus) {
        double x[3] = {nucleus[0] / unit, nucleus[1] / unit, nucleus[2] / unit};
        double *scratch = (double *)malloc((size_t)fd->n_scratch * sizeof(double));
        if (!scratch) {
            status = AIM_ERR_NOMEM;
        } else if (aim_basin_owner(&in_unit, x, 3e-7, scratch, NULL, NULL, NULL) == fd->target) {
            const double dx = nucleus[0] - fd->origin[0];
            const double dy = nucleus[1] - fd->origin[1];
            const double dz = nucleus[2] - fd->origin[2];
            if (dx * dx + dy * dy + dz * dz > 4e-16) {
                in_unit.phi_fold = 0;
                in_unit.symmetry_certified = 0;
            }
            for (int q = 0; q < 3; ++q) {
                fd->origin[q] = nucleus[q];
                in_unit.origin[q] = x[q];
            }
            fd->origin_Z = nucleus_Z;
            in_unit.origin_Z = nucleus_Z * unit;
        }
        free(scratch);
    }
    aim_counted_field counted;
    if (status == AIM_OK && aim_basin_stats_on()) {
        counted.base = in_unit;
        in_unit.user = &counted;
        in_unit.log_density = aim_counted_log_density;
        in_unit.log_hessian = counted.base.log_hessian ? aim_counted_log_hessian : NULL;
        in_unit.density = aim_counted_density;
        in_unit.sample = aim_counted_sample;
    }
    if (status == AIM_OK) {
        status = dir3 ? aim_basin_ray(&in_unit, tol, dir3, tot)
                      : aim_basin_cubature(ctx, &in_unit, tol, max_rays, tot, rep);
    }
    if (status == AIM_OK && unit < 1.0 && !fd->channels) {
        for (int q = 0; q < 3; ++q) tot->dip[q] *= unit;
        tot->vol *= unit * unit * unit;
    }
    aim_basin_view_destroy(view);
    free(guide_att_xyz);
    free(guide_att_cap);
    fd->guide = saved_guide;
    fd->n_scratch = saved_n_scratch;
    return status;
}

static void aim_atom_from_accum(int32_t index, const double center[3], double Z,
                                  const aim_ray_accum *tot, int32_t compute_bie, aim_atom_result *ar_out)
{
    memset(ar_out, 0, sizeof(*ar_out));
    ar_out->atom_index = index;
    ar_out->nuclear_charge = Z;
    for (int q = 0; q < 3; ++q) ar_out->center[q] = center[q];
    ar_out->N = tot->N;
    ar_out->q = Z - tot->N;
    for (int q = 0; q < 3; ++q) ar_out->dipole[q] = tot->dip[q];
    ar_out->volume = tot->vol;
    ar_out->G = tot->G;
    ar_out->K = tot->K;
    ar_out->L = tot->K - tot->G;
    ar_out->reserved_energy = NAN;
    /* values that were not computed are NaN, never a stand-in: the BIE energies need compute_bie, and AOM
     * localization is populated when aim_compute_aom_localization runs on orbitals */
    ar_out->V_BIE = compute_bie ? tot->V_BIE : NAN;
    ar_out->E_BIE = compute_bie ? tot->G + tot->V_BIE : NAN;
    ar_out->dV_surf = 0.0;
    ar_out->lambda_loc = NAN;
}

static void aim_wfn_scalar_prepare_fold(aim_ctx *ctx, const aim_wfn *wfn, int32_t site, aim_basin_field *fd);

/* What all basins of a molecule can share (basin.shared_setup): the surfaces of its bond critical points and, with compute_bie, one table
 * of the energy density. Neither is needed: where one is refused the integrator bisects, or evaluates the density of energy at every
 * point, and the progress observer is told why. Linear molecules are integrated on meridians, which are few, and take neither. */
typedef struct aim_basin_shared {
    aim_basin_surfaces *surfaces; /* NULL, or of the bond critical points */
    aim_energy_table *energy;     /* NULL, or of the energy density */
    double energy_error;          /* hartree: the estimate of the table for the whole molecule */
} aim_basin_shared;

static void aim_basin_shared_free(aim_basin_shared *p)
{
    aim_basin_surfaces_destroy(p->surfaces);
    aim_energy_table_destroy(p->energy);
}

#define AIM_SHARED_TABLE_SAMPLES 40000000 /* evaluations of the energy density that a table may cost */
#define AIM_SHARED_TABLE_SHARE   300.0    /* the tolerance of one box of the table: this fraction of the tolerance of a basin */
static int32_t aim_basin_shared_prepare(aim_ctx *ctx, const aim_wfn *wfn, const aim_basin_field *field, int32_t n_bond,
                                        const double *bond_xyz, double tol_E, int32_t compute_bie, aim_basin_shared *p)
{
    char detail[224];
    if (!aim_ctx_param_i64_or(ctx, "basin.shared_setup", 1) || wfn->n_atoms < 3) return AIM_OK;
    double axis[3] = {0.0, 0.0, 0.0}, off = 0.0;
    for (int pass = 0; pass < 2; ++pass) {
        for (int32_t a = 1; a < wfn->n_atoms; ++a) {
            double d[3];
            for (int q = 0; q < 3; ++q) d[q] = wfn->atom_xyz[3 * a + q] - wfn->atom_xyz[q];
            const double n = aim_hypot3(d[0], d[1], d[2]);
            if (pass == 0) {
                if (n > aim_hypot3(axis[0], axis[1], axis[2])) memcpy(axis, d, sizeof(axis));
            } else {
                const double along = (d[0] * axis[0] + d[1] * axis[1] + d[2] * axis[2]) /
                    (axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]);
                off = fmax(off, aim_hypot3(d[0] - along * axis[0], d[1] - along * axis[1], d[2] - along * axis[2]));
            }
        }
    }
    if (!(off > 1e-4)) return AIM_OK;
    if (aim_basin_unit(wfn, field->n_attr, field->attr_xyz) == 1.0) {
        const int32_t rc = aim_basin_surfaces_create(ctx, field, n_bond, bond_xyz, &p->surfaces);
        if (rc != AIM_OK) return rc;
        int32_t refused = 0;
        const int32_t used = aim_basin_surfaces_count(p->surfaces, &refused);
        (void)snprintf(detail, sizeof(detail), "surfaces of %d of %d bond critical points prepared; the crossings of the others are bisected",
                       (int)used, (int)n_bond);
        aim_report_progress(ctx, "basins", 0.0, 0, field->n_attr, detail);
    }
    int plain = compute_bie && !wfn->ks_defined && !wfn->wfx_is_spinor;
    for (int32_t a = 0; plain && a < wfn->n_atoms; ++a)
        if (!(wfn->atomic_Z[a] > 0.0) || aim_wfn_is_external_charge(wfn, a)) plain = 0;
    if (plain) {
        aim_energy_table_report r;
        const int32_t rc = aim_energy_table_create(ctx, wfn, tol_E / AIM_SHARED_TABLE_SHARE, AIM_SHARED_TABLE_SAMPLES, &p->energy, &r);
        if (rc == AIM_ERR_NOMEM) return rc;
        p->energy_error = p->energy ? r.error_estimate : 0.0;
        if (p->energy) {
            (void)snprintf(detail, sizeof(detail), "energy density tabulated: %lld boxes, %lld evaluations, estimated error %.1e hartree "
                           "for the molecule", (long long)r.n_boxes, (long long)r.n_samples, r.error_estimate);
        } else {
            (void)snprintf(detail, sizeof(detail), "energy density not tabulated (status %d): it is evaluated at every point", (int)rc);
        }
        aim_report_progress(ctx, "basins", 0.0, 0, field->n_attr, detail);
    }
    return AIM_OK;
}

static int32_t aim_integrate_atom_tol(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t a_idx,
    double tol_N,
    double tol_L,
    double tol_E,
    int64_t max_rays,
    int32_t compute_bie,
    int32_t allow_phi_fold,
    int32_t report_guards,
    const aim_basin_shared *shared, /* NULL, or prepared with the field of this wavefunction */
    aim_atom_result *ar_out,
    aim_basin_report *rep_out)
{
    if (compute_bie && wfn->pair_unavailable) return AIM_ERR_UNSUPPORTED;
    double *att = (double *)malloc(4u * (size_t)(wfn->n_atoms > 0 ? wfn->n_atoms : 1) * sizeof(double));
    aim_wfn_field *u = (aim_wfn_field *)calloc(1, sizeof(aim_wfn_field));
    if (!att || !u) { free(att); free(u); return AIM_ERR_NOMEM; }
    aim_basin_field fd;
    int32_t status = aim_wfn_basin_field(wfn, a_idx, compute_bie, att, u, &fd);
    if (status == AIM_OK && ctx && aim_sym_mode(ctx) != AIM_SYM_MODE_AUTO) {
        fd.n_mirror = 0;
        fd.mirror_normals = NULL;
        fd.mirror_point = NULL;
    } else if (status == AIM_OK && report_guards) {
        aim_report_mirror_guards(ctx, u);
    }
    aim_ray_tol tol = {.N = tol_N, .L = tol_L, .E = tol_E};
    aim_ray_accum tot;
    int32_t bad_balls = 0;
    if (status == AIM_OK) {
        bad_balls = aim_basin_fit(wfn, &fd, att + 3 * wfn->n_atoms);
        if (bad_balls < 0) status = bad_balls;
        if (shared) {
            u->energy = shared->energy;
            fd.surfaces = shared->surfaces;
        }
    }
    if (status == AIM_OK && allow_phi_fold &&
        (!ctx || aim_sym_mode(ctx) == AIM_SYM_MODE_AUTO) && wfn->n_atoms > 1) {
        aim_wfn_scalar_prepare_fold(ctx, wfn, a_idx, &fd);
    }
    if (status == AIM_OK) {
        status = aim_basin_integrate(ctx, wfn, &fd, NULL, 0.0, &tol, max_rays,
                                     NULL, &tot, rep_out);
    }
    if (status == AIM_OK && bad_balls > 0 && rep_out) rep_out->converged = 0;
    if (status == AIM_OK) {
        aim_atom_from_accum(a_idx, &wfn->atom_xyz[3 * a_idx], wfn->atomic_Z[a_idx], &tot, compute_bie, ar_out);
    }
    free(att);
    aim_wfn_field_free(u);
    return status;
}

static void aim_atom_flat(const aim_atom_result *ar, double *row)
{
    row[0]  = ar->N;
    row[1]  = ar->q;
    row[2]  = ar->dipole[0];
    row[3]  = ar->dipole[1];
    row[4]  = ar->dipole[2];
    row[5]  = ar->volume;
    row[6]  = ar->G;
    row[7]  = ar->K;
    row[8]  = ar->L;
    row[9]  = NAN; /* slot reserved; regional virial estimate quarantined to AIM_ENABLE_LEGACY_LITERATURE */
    row[10] = ar->V_BIE;
    row[11] = ar->E_BIE;
    row[12] = ar->dV_surf;
    row[13] = ar->lambda_loc;
}

AIM_INTERNAL int32_t aim_integrate_single_atom(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t a_idx,
    int32_t compute_bie,
    aim_atom_result *ar_out)
{
    aim_basin_report rep;
    const double tol_n = aim_ctx_param_is_set_key(ctx, "basin.population_tolerance")
        ? aim_ctx_param_f64_or(ctx, "basin.population_tolerance", AIM_BASIN_TOL_N) : AIM_BASIN_TOL_N;
    const double tol_l = aim_ctx_param_is_set_key(ctx, "basin.laplacian_tol")
        ? aim_ctx_param_f64_or(ctx, "basin.laplacian_tol", AIM_BASIN_TOL_L) : AIM_BASIN_TOL_L;
    const double tol_e = aim_ctx_param_is_set_key(ctx, "basin.energy_tol")
        ? aim_ctx_param_f64_or(ctx, "basin.energy_tol", AIM_BASIN_TOL_E) : AIM_BASIN_TOL_E;
    const int64_t use_max_rays = aim_ctx_param_is_set_key(ctx, "basin.max_rays")
        ? aim_ctx_param_i64_or(ctx, "basin.max_rays", AIM_BASIN_MAX_RAYS) : AIM_BASIN_MAX_RAYS;
    int32_t rc = aim_integrate_atom_tol(ctx, wfn, a_idx, tol_n, tol_l,
                                        tol_e, use_max_rays, compute_bie, 0, 1, NULL, ar_out, &rep);
    if (rc == AIM_OK && !rep.converged) rc = AIM_ERR_CONVERGE;
    return rc;
}

int32_t aim_integrate_atom_adaptive(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t atom,
    double tol_N,
    double tol_E,
    int64_t max_rays,
    int32_t compute_bie,
    aim_atom_result *atom_out,
    aim_basin_report *report_out)
{
    if (!wfn || !atom_out || atom < 0 || atom >= wfn->n_atoms || !(tol_N > 0.0) ||
        !(tol_E > 0.0) || max_rays < 0) {
        return AIM_ERR_ARG;
    }
    const double use_tol_N = aim_basin_effective_population_tolerance(ctx, tol_N);
    const double use_tol_E = aim_ctx_param_is_set_key(ctx, "basin.energy_tol")
        ? aim_ctx_param_f64_or(ctx, "basin.energy_tol", tol_E) : tol_E;
    const int64_t use_max_rays = aim_ctx_param_is_set_key(ctx, "basin.max_rays")
        ? aim_ctx_param_i64_or(ctx, "basin.max_rays", max_rays) : max_rays;
    double def_tol_L = use_tol_N < AIM_BASIN_TOL_L ? use_tol_N : AIM_BASIN_TOL_L;
    double tol_L = aim_ctx_param_is_set_key(ctx, "basin.laplacian_tol")
        ? aim_ctx_param_f64_or(ctx, "basin.laplacian_tol", def_tol_L) : def_tol_L;
    return aim_integrate_atom_tol(ctx, wfn, atom, use_tol_N, tol_L, use_tol_E, use_max_rays,
                                  compute_bie, 0, 1, NULL, atom_out, report_out);
}

#define AIM_NUCLEAR_MAXIMUM_RADIUS 0.3 /* bohr */
#define AIM_CAPTURE_OF_SADDLE      0.1 /* capture radius over the distance to the nearest non-maximum */

/* the nucleus that a density maximum at x belongs to: the nearest one within the radius, else -1 */
static int32_t aim_nucleus_of_maximum_radius(const aim_wfn *wfn, const double x[3], double capture_bohr)
{
    int32_t best = -1;
    const double rad = (capture_bohr > 0.0) ? capture_bohr : AIM_NUCLEAR_MAXIMUM_RADIUS;
    double d2_best = rad * rad;
    for (int32_t k = 0; k < wfn->n_atoms; ++k) {
        double dx = x[0] - wfn->atom_xyz[3 * k], dy = x[1] - wfn->atom_xyz[3 * k + 1];
        double dz = x[2] - wfn->atom_xyz[3 * k + 2], d2 = dx * dx + dy * dy + dz * dz;
        if (d2 < d2_best) {
            d2_best = d2;
            best = k;
        }
    }
    return best;
}

static int32_t aim_nucleus_of_maximum(const aim_wfn *wfn, const double x[3])
{
    return aim_nucleus_of_maximum_radius(wfn, x, AIM_NUCLEAR_MAXIMUM_RADIUS);
}

typedef struct aim_attractor_partition {
    aim_basin_field field;
    aim_wfn_field *wavefunction;
    double *storage;
    int32_t unverified_balls;
    aim_basin_shared shared;
} aim_attractor_partition;

static void aim_attractor_partition_free(aim_attractor_partition *p)
{
    aim_basin_shared_free(&p->shared);
    free(p->storage);
    aim_wfn_field_free(p->wavefunction);
}

/* The density evaluator and capture balls are shared by all target basins.
 * cap_limit optionally bounds each ball using the critical-point search. */
static int32_t aim_attractor_partition_prepare(
    const aim_wfn *wfn,
    int32_t n_attractors,
    const double *attractor_xyz,
    const double *cap_limit,
    aim_attractor_partition *partition)
{
    /* a non-finite or repeated attractor would stall the ascents or take the whole of space */
    for (int32_t a = 0; a < n_attractors; ++a) {
        for (int q = 0; q < 3; ++q) {
            if (!(fabs(attractor_xyz[3 * a + q]) <= 1e6)) return AIM_ERR_ARG;
        }
        for (int32_t b = 0; b < a; ++b) {
            double dx = attractor_xyz[3 * a] - attractor_xyz[3 * b];
            double dy = attractor_xyz[3 * a + 1] - attractor_xyz[3 * b + 1];
            double dz = attractor_xyz[3 * a + 2] - attractor_xyz[3 * b + 2];
            if (!(dx * dx + dy * dy + dz * dz > 1e-8)) return AIM_ERR_ARG;
        }
    }
    size_t n = (size_t)n_attractors;
    size_t atoms = (size_t)(wfn->n_atoms > 0 ? wfn->n_atoms : 1);
    if (atoms > SIZE_MAX / sizeof(double) / 4u || n > (SIZE_MAX / sizeof(double) - 4u * atoms) / 2u)
        return AIM_ERR_NOMEM;
    double *buf = (double *)malloc((2u * n + 4u * atoms) * sizeof(double));
    aim_wfn_field *u = (aim_wfn_field *)calloc(1, sizeof(*u));
    partition->storage = buf;
    partition->wavefunction = u;
    if (!buf || !u) return AIM_ERR_NOMEM;
    double *cap = buf, *weight = buf + n;
    aim_basin_field fd;
    int32_t status = aim_wfn_basin_field(wfn, 0, 0, buf + 2u * n, u, &fd);
    if (status != AIM_OK) return status;
    /* the list of the caller replaces the one attractor per nucleus; a maximum within 0.3 bohr of a nucleus is
     * that atom's, and its rays start on the nucleus */
    double unit = aim_basin_unit(wfn, n_attractors, attractor_xyz);
    for (int32_t a = 0; a < n_attractors; ++a) {
        const double *x = &attractor_xyz[3 * a];
        double nn = 1e30;
        for (int32_t b = 0; b < n_attractors; ++b) {
            if (b == a) continue;
            double dx = x[0] - attractor_xyz[3 * b], dy = x[1] - attractor_xyz[3 * b + 1];
            double dz = x[2] - attractor_xyz[3 * b + 2], d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < nn) nn = d;
        }
        double r = 0.12 * nn;
        cap[a] = r > 0.04 * unit ? 0.04 * unit : (r < 0.008 * unit ? 0.008 * unit : r);
        if (cap_limit && cap_limit[a] < cap[a]) cap[a] = cap_limit[a];
        int32_t k = aim_nucleus_of_maximum(wfn, x);
        weight[a] = k >= 0 ? wfn->atomic_Z[k] : 1.0;
    }
    fd.n_attr = n_attractors;
    fd.attr_xyz = attractor_xyz;
    fd.attr_cap = cap;
    fd.attr_weight = weight;
    partition->unverified_balls = aim_basin_fit(wfn, &fd, cap);
    partition->field = fd;
    return partition->unverified_balls < 0 ? partition->unverified_balls : AIM_OK;
}

static int32_t aim_integrate_prepared_attractor_ext(
    aim_ctx *ctx, const aim_attractor_partition *partition, int32_t target,
    double tol_N, double tol_E, int64_t max_rays, int32_t compute_bie,
    aim_atom_result *atom_out, aim_basin_report *report_out)
{
    const aim_wfn *wfn = partition->wavefunction->wfn;
    const double capture_bohr = aim_ctx_param_f64_or(ctx, "cp.atom_capture_bohr", AIM_NUCLEAR_MAXIMUM_RADIUS);
    aim_wfn_field u_local = *partition->wavefunction;
    aim_basin_field fd = partition->field;
    if (ctx && aim_sym_mode(ctx) != AIM_SYM_MODE_AUTO) {
        fd.n_mirror = 0;
        fd.mirror_normals = NULL;
        fd.mirror_point = NULL;
    }
    const double *maximum = &fd.attr_xyz[3 * target];
    int32_t nucleus = aim_nucleus_of_maximum_radius(wfn, maximum, capture_bohr);
    int use_bie = compute_bie ? 1 : 0;
    u_local.a_idx = nucleus >= 0 ? nucleus : -1;
    u_local.compute_bie = use_bie;
    u_local.energy = partition->shared.energy;
    fd.surfaces = partition->shared.surfaces;
    fd.user = &u_local;
    fd.compute_bie = use_bie;
    fd.target = target;
    for (int q = 0; q < 3; ++q) fd.origin[q] = maximum[q];
    fd.origin_Z = 0.0;
    const double tol_l = aim_ctx_param_is_set_key(ctx, "basin.laplacian_tol")
        ? aim_ctx_param_f64_or(ctx, "basin.laplacian_tol", tol_N < AIM_BASIN_TOL_L ? tol_N : AIM_BASIN_TOL_L)
        : (tol_N < AIM_BASIN_TOL_L ? tol_N : AIM_BASIN_TOL_L);
    const double use_tol_e = aim_ctx_param_is_set_key(ctx, "basin.energy_tol")
        ? aim_ctx_param_f64_or(ctx, "basin.energy_tol", tol_E) : tol_E;
    aim_ray_tol tol = {.N = tol_N, .L = tol_l, .E = use_tol_e};
    aim_ray_accum tot;
    /* The stabilizer of the nucleus leaves one wedge of azimuths to integrate. The rays start from the nucleus, not from the maximum
     * beside it, so the fold is certified about the nucleus: only where it lies in the ball that is known to belong to the basin. */
    if (nucleus >= 0 && wfn->n_atoms > 1 && fd.attr_cap && (!ctx || aim_sym_mode(ctx) == AIM_SYM_MODE_AUTO)) {
        const double *center = &wfn->atom_xyz[3 * nucleus];
        if (aim_hypot3(center[0] - maximum[0], center[1] - maximum[1], center[2] - maximum[2]) < fd.attr_cap[target]) {
            for (int q = 0; q < 3; ++q) fd.origin[q] = center[q];
            aim_wfn_scalar_prepare_fold(ctx, wfn, nucleus, &fd);
            if (fd.phi_fold <= 1) for (int q = 0; q < 3; ++q) fd.origin[q] = maximum[q];
        }
    }
    int32_t status = aim_basin_integrate(ctx, wfn, &fd, nucleus >= 0 ? &wfn->atom_xyz[3 * nucleus] : NULL,
                                         nucleus >= 0 ? wfn->atomic_Z[nucleus] : 0.0, &tol,
                                         max_rays, NULL, &tot, report_out);
    if (status == AIM_OK) aim_atom_from_accum(target, fd.origin, fd.origin_Z, &tot, use_bie, atom_out);
    if (status == AIM_OK && partition->unverified_balls > 0 && report_out) report_out->converged = 0;
    return status;
}

enum {
    AIM_WFN_REGIONAL_G = 0,
    AIM_WFN_REGIONAL_K,
    AIM_WFN_REGIONAL_V_BIE,
    AIM_WFN_REGIONAL_DIPOLE_X,
    AIM_WFN_REGIONAL_DIPOLE_Y,
    AIM_WFN_REGIONAL_DIPOLE_Z,
    AIM_WFN_REGIONAL_N_CHANNELS
};

enum {
    AIM_WFN_OWNER_N = 0,
    AIM_WFN_OWNER_VOLUME,
    AIM_WFN_OWNER_G,
    AIM_WFN_OWNER_K,
    AIM_WFN_OWNER_V_BIE,
    AIM_WFN_OWNER_DIPOLE_X,
    AIM_WFN_OWNER_DIPOLE_Y,
    AIM_WFN_OWNER_DIPOLE_Z,
    AIM_WFN_OWNER_CHANNELS
};

typedef struct aim_wfn_regional_origin {
    int32_t row;
    int32_t atom;
} aim_wfn_regional_origin;

typedef struct aim_wfn_regional_sampler {
    const aim_wfn *wfn;
    const aim_atom_result *rows;
    const aim_wfn_regional_origin *origins;
    int32_t n_origins;
    int32_t origin_slot;
    aim_int n_scratch;
    double dipole_origin[3];
    int32_t project_dipole;
    double dipole_projector[9];
    const int32_t *owner_to_row;
    int32_t n_owner_attrs;
    int32_t n_output_rows;
    int32_t owner_batch_start;
    int32_t owner_batch_rows;
    int32_t owner_origin_atom;
    int32_t owner_fold; /* angular subgroup H used by the full-theta phi-only chart */
    int32_t owner_action_count; /* certified owner-action subgroup G, containing H when larger than H */
    double owner_action_scale; /* |H| / |G|, the exact coset multiplicity for owner-channel accumulation */
    const int32_t *owner_permutation; /* [owner_action_count * n_owner_attrs] */
    const double *owner_rotation; /* [owner_action_count * 9], world-frame row-major */
    const double *owner_dipole_projector; /* [n_output_rows * 9], row-stabilizer polar-vector projectors */
} aim_wfn_regional_sampler;

typedef struct aim_wfn_regional_workspace {
    double *scratch;
    aim_basin_channel_work work;
} aim_wfn_regional_workspace;

static int32_t aim_wfn_regional_work_increment(int64_t *count)
{
    if (!count || *count < 0 || *count == INT64_MAX) return AIM_ERR_RANGE;
    ++*count;
    return AIM_OK;
}

static int32_t aim_wfn_regional_workspace_create(const void *shared, void **workspace_out)
{
    const aim_wfn_regional_sampler *sampler = (const aim_wfn_regional_sampler *)shared;
    if (!sampler || !workspace_out || sampler->n_scratch <= 0) return AIM_ERR_ARG;
    *workspace_out = NULL;
    aim_wfn_regional_workspace *workspace = (aim_wfn_regional_workspace *)calloc(1, sizeof(*workspace));
    if (!workspace) return AIM_ERR_NOMEM;
    workspace->scratch = (double *)calloc((size_t)sampler->n_scratch, sizeof(*workspace->scratch));
    if (!workspace->scratch) {
        free(workspace);
        return AIM_ERR_NOMEM;
    }
    *workspace_out = workspace;
    return AIM_OK;
}

static void aim_wfn_regional_workspace_destroy(const void *shared, void *workspace_ptr)
{
    (void)shared;
    aim_wfn_regional_workspace *workspace = (aim_wfn_regional_workspace *)workspace_ptr;
    if (!workspace) return;
    free(workspace->scratch);
    free(workspace);
}

static void aim_wfn_regional_workspace_work(
    const void *shared, const void *workspace_ptr, aim_basin_channel_work *work_out)
{
    (void)shared;
    const aim_wfn_regional_workspace *workspace = (const aim_wfn_regional_workspace *)workspace_ptr;
    if (!work_out) return;
    if (workspace) *work_out = workspace->work;
    else memset(work_out, 0, sizeof(*work_out));
}

static double aim_wfn_regional_origin_weight(
    const aim_wfn_regional_sampler *sampler, const double xyz[3])
{
    if (sampler->n_origins <= 1) return 1.0;
    double nearest2 = DBL_MAX;
    for (int32_t i = 0; i < sampler->n_origins; ++i) {
        const double *center = sampler->rows[sampler->origins[i].row].center;
        double r2 = 0.0;
        for (int32_t q = 0; q < 3; ++q) {
            const double d = xyz[q] - center[q];
            r2 += d * d;
        }
        if (r2 == 0.0) return i == sampler->origin_slot ? 1.0 : 0.0;
        if (!isfinite(r2) || r2 < 0.0) return NAN;
        nearest2 = fmin(nearest2, r2);
    }
    double sum = 0.0, selected = 0.0;
    for (int32_t i = 0; i < sampler->n_origins; ++i) {
        const double *center = sampler->rows[sampler->origins[i].row].center;
        double r2 = 0.0;
        for (int32_t q = 0; q < 3; ++q) {
            const double d = xyz[q] - center[q];
            r2 += d * d;
        }
        if (!(r2 > 0.0) || !isfinite(r2)) return NAN;
        const double ratio = nearest2 / r2;
        const double weight = ratio * ratio;
        sum += weight;
        if (i == sampler->origin_slot) selected = weight;
    }
    return sum > 0.0 && isfinite(sum) ? selected / sum : NAN;
}

/* The Maxwell point expression expands to |E_total|^2 minus the individual point-charge self fields, independent of
 * which nucleus is chosen as the puncture. Using the ray origin's nucleus as A makes each singular neighbourhood
 * regular on its own ray family; a non-nuclear origin uses A = -1. The smooth origin weights sum to one. */
static int32_t aim_wfn_regional_sample(
    const void *shared, void *workspace_ptr, const double xyz[3],
    double channel_values[AIM_BASIN_MAX_CHANNELS], double *rho_out)
{
    const aim_wfn_regional_sampler *sampler = (const aim_wfn_regional_sampler *)shared;
    aim_wfn_regional_workspace *workspace = (aim_wfn_regional_workspace *)workspace_ptr;
    if (!sampler || !workspace || !workspace->scratch || !rho_out || !aim_all_finite(xyz, 3) ||
        sampler->origin_slot < 0 || sampler->origin_slot >= sampler->n_origins) return AIM_ERR_ARG;
    if (aim_wfn_regional_work_increment(&workspace->work.n_point_samples) != AIM_OK) return AIM_ERR_RANGE;
    const double weight = aim_wfn_regional_origin_weight(sampler, xyz);
    if (!isfinite(weight) || weight < 0.0 || weight > 1.0) return AIM_ERR_RANGE;
    if (weight == 0.0) {
        *rho_out = 0.0;
        for (int32_t k = 0; k < AIM_WFN_REGIONAL_N_CHANNELS; ++k) channel_values[k] = 0.0;
        return AIM_OK;
    }
    double rho = 0.0, G = 0.0, K = 0.0, V = 0.0;
    if (aim_wfn_regional_work_increment(&workspace->work.n_density_evaluations) != AIM_OK ||
        aim_wfn_regional_work_increment(&workspace->work.n_bie_evaluations) != AIM_OK) return AIM_ERR_RANGE;
    aim_eval_density_point_buf(sampler->wfn, xyz, 2, workspace->scratch, &rho, NULL, NULL, NULL, &G, &K);
    const int32_t atom = sampler->origins[sampler->origin_slot].atom;
    const int32_t rc = aim_eval_maxwell_bie_energy_point(
        sampler->wfn, xyz, atom, workspace->scratch, &V);
    if (rc != AIM_OK || !(rho >= 0.0) || !isfinite(rho) || !isfinite(G) || !isfinite(K) || !isfinite(V))
        return rc == AIM_OK ? AIM_ERR_RANGE : rc;
    *rho_out = weight * rho;
    channel_values[AIM_WFN_REGIONAL_G] = weight * G;
    channel_values[AIM_WFN_REGIONAL_K] = weight * K;
    channel_values[AIM_WFN_REGIONAL_V_BIE] = weight * V;
    double dipole[3];
    for (int32_t q = 0; q < 3; ++q) dipole[q] = -*rho_out * (xyz[q] - sampler->dipole_origin[q]);
    for (int32_t q = 0; q < 3; ++q) {
        double value = dipole[q];
        if (sampler->project_dipole) {
            value = 0.0;
            for (int32_t j = 0; j < 3; ++j) value += sampler->dipole_projector[3 * q + j] * dipole[j];
        }
        channel_values[AIM_WFN_REGIONAL_DIPOLE_X + q] = value;
    }
    return aim_all_finite(channel_values, AIM_WFN_REGIONAL_N_CHANNELS) ? AIM_OK : AIM_ERR_RANGE;
}

static int32_t aim_wfn_regional_sample_owner(
    const void *shared, void *workspace_ptr, int32_t owner, const double xyz[3],
    double channel_values[AIM_BASIN_MAX_CHANNELS], double *rho_out)
{
    const aim_wfn_regional_sampler *sampler = (const aim_wfn_regional_sampler *)shared;
    aim_wfn_regional_workspace *workspace = (aim_wfn_regional_workspace *)workspace_ptr;
    if (!sampler || !workspace || !workspace->scratch || !rho_out || !aim_all_finite(xyz, 3) ||
        sampler->n_owner_attrs <= 0 || sampler->owner_batch_start < 0 || sampler->owner_batch_rows <= 0 ||
        sampler->n_output_rows <= 0 || sampler->owner_batch_start > sampler->n_output_rows ||
        sampler->owner_batch_rows > sampler->n_output_rows - sampler->owner_batch_start ||
        sampler->owner_batch_rows > AIM_BASIN_MAX_CHANNELS / AIM_WFN_OWNER_CHANNELS ||
        sampler->owner_fold <= 0 || sampler->owner_action_count < sampler->owner_fold ||
        !(sampler->owner_action_scale > 0.0) || !isfinite(sampler->owner_action_scale) ||
        !sampler->owner_to_row || !sampler->owner_permutation || !sampler->owner_rotation ||
        !sampler->owner_dipole_projector ||
        (owner < -1 || owner >= sampler->n_owner_attrs)) return AIM_ERR_ARG;
    if (aim_wfn_regional_work_increment(&workspace->work.n_point_samples) != AIM_OK) return AIM_ERR_RANGE;
    const int32_t n_channels = sampler->owner_batch_rows * AIM_WFN_OWNER_CHANNELS;
    for (int32_t ch = 0; ch < n_channels; ++ch) channel_values[ch] = 0.0;
    *rho_out = 0.0;
    if (owner == -1) {
        double rho = NAN;
        if (aim_wfn_regional_work_increment(&workspace->work.n_density_evaluations) != AIM_OK) return AIM_ERR_RANGE;
        aim_eval_density_point_buf(sampler->wfn, xyz, 0, workspace->scratch, &rho, NULL, NULL, NULL, NULL, NULL);
        if (!(rho >= 0.0) || !isfinite(rho)) return AIM_ERR_RANGE;
        *rho_out = sampler->owner_batch_start == 0 ? (double)sampler->owner_fold * rho : 0.0;
        return AIM_OK;
    }

    const int32_t source_row = sampler->owner_to_row[owner];
    if (source_row < 0 || source_row >= sampler->n_output_rows) return AIM_ERR_RANGE;

    int any_active = 0;
    for (int32_t op = 0; op < sampler->owner_action_count; ++op) {
        const int32_t image_owner = sampler->owner_permutation[(size_t)op * (size_t)sampler->n_owner_attrs +
                                                               (size_t)owner];
        if (image_owner < 0 || image_owner >= sampler->n_owner_attrs) return AIM_ERR_RANGE;
        const int32_t row = sampler->owner_to_row[image_owner];
        if (row < 0 || row >= sampler->n_output_rows) return AIM_ERR_RANGE;
        if (row >= sampler->owner_batch_start &&
            row < sampler->owner_batch_start + sampler->owner_batch_rows) any_active = 1;
    }
    if (!any_active) return AIM_OK;

    double rho = 0.0, G = 0.0, K = 0.0, V = 0.0;
    if (aim_wfn_regional_work_increment(&workspace->work.n_density_evaluations) != AIM_OK ||
        aim_wfn_regional_work_increment(&workspace->work.n_bie_evaluations) != AIM_OK) return AIM_ERR_RANGE;
    aim_eval_density_point_buf(sampler->wfn, xyz, 2, workspace->scratch, &rho, NULL, NULL, NULL, &G, &K);
    const int32_t rc = aim_eval_maxwell_bie_energy_point(
        sampler->wfn, xyz, aim_wfn_nearest_point_charge(sampler->wfn, xyz), workspace->scratch, &V);
    if (rc != AIM_OK || !(rho >= 0.0) || !isfinite(rho) || !isfinite(G) || !isfinite(K) || !isfinite(V))
        return rc == AIM_OK ? AIM_ERR_RANGE : rc;

    for (int32_t op = 0; op < sampler->owner_action_count; ++op) {
        const size_t op_offset = (size_t)op * (size_t)sampler->n_owner_attrs;
        const int32_t image_owner = sampler->owner_permutation[op_offset + (size_t)owner];
        const int32_t row = sampler->owner_to_row[image_owner];
        if (row < 0 || row >= sampler->n_output_rows) return AIM_ERR_RANGE;
        if (row < sampler->owner_batch_start || row >= sampler->owner_batch_start + sampler->owner_batch_rows) continue;
        const int32_t block = (row - sampler->owner_batch_start) * AIM_WFN_OWNER_CHANNELS;
        const double scalar_scale = sampler->owner_action_scale;
        channel_values[block + AIM_WFN_OWNER_N] += scalar_scale * rho;
        if (rho >= 0.001) channel_values[block + AIM_WFN_OWNER_VOLUME] += scalar_scale;
        channel_values[block + AIM_WFN_OWNER_G] += scalar_scale * G;
        channel_values[block + AIM_WFN_OWNER_K] += scalar_scale * K;
        channel_values[block + AIM_WFN_OWNER_V_BIE] += scalar_scale * V;
        double dipole[3], image_dipole[3] = {0.0, 0.0, 0.0};
        for (int32_t q = 0; q < 3; ++q) dipole[q] = -rho * (xyz[q] - sampler->rows[source_row].center[q]);
        const double *rotation = &sampler->owner_rotation[(size_t)op * 9u];
        double rotated_dipole[3] = {0.0, 0.0, 0.0};
        for (int32_t q = 0; q < 3; ++q)
            for (int32_t p = 0; p < 3; ++p) rotated_dipole[q] += rotation[3 * q + p] * dipole[p];
        const double *projector = &sampler->owner_dipole_projector[9u * (size_t)row];
        for (int32_t q = 0; q < 3; ++q)
            for (int32_t p = 0; p < 3; ++p) image_dipole[q] += projector[3 * q + p] * rotated_dipole[p];
        for (int32_t q = 0; q < 3; ++q)
            channel_values[block + AIM_WFN_OWNER_DIPOLE_X + q] += scalar_scale * image_dipole[q];
        *rho_out += sampler->owner_action_scale * rho;
    }
    return aim_all_finite(channel_values, n_channels) && isfinite(*rho_out) ? AIM_OK : AIM_ERR_RANGE;
}

static int32_t aim_wfn_regional_owner(
    const aim_basin_field *field, const double xyz[3], double *scratch, int32_t *owner_out)
{
    int unlisted = 0, captured = 0;
    const int32_t owner = aim_basin_owner(field, xyz, 3e-7, scratch, NULL, &unlisted, &captured);
    if (!captured || unlisted || owner < 0 || owner >= field->n_attr) return AIM_ERR_CONVERGE;
    *owner_out = owner;
    return AIM_OK;
}

static void aim_wfn_regional_empty_row(int32_t atom, const aim_wfn *wfn, int32_t has_bie, aim_atom_result *row)
{
    if (atom >= 0) {
        aim_k3_empty_nucleus_row(atom, wfn->atomic_Z[atom], &wfn->atom_xyz[3u * (size_t)atom], has_bie, row);
    } else {
        memset(row, 0, sizeof(*row));
        row->atom_index = -1;
        row->center[0] = row->center[1] = row->center[2] = NAN;
        row->nuclear_charge = row->q = 0.0;
        row->volume = row->G = row->K = row->L = row->lambda_loc = row->reserved_energy = NAN;
        row->V_BIE = row->E_BIE = has_bie ? 0.0 : NAN;
    }
}

static int aim_wfn_regional_op_fixes_point(
    const aim_sym_group *group, const aim_sym_op *op, const double point[3])
{
    double image[3], distance2 = 0.0;
    aim_sym_apply_point(op, group->com, point, image);
    for (int32_t q = 0; q < 3; ++q) {
        const double d = image[q] - point[q];
        distance2 += d * d;
    }
    const double tol = group->site_tol > 0.0 ? group->site_tol : fmax(1e-6, 10.0 * group->geom_tol);
    return isfinite(distance2) && distance2 <= tol * tol;
}

static int aim_wfn_regional_op_preserves_partition(
    const aim_sym_group *group, const aim_basin_field *field, const aim_wfn_regional_sampler *sampler,
    int32_t op_index)
{
    if (!group || !field || !sampler || op_index < 0 || op_index >= group->n_ops) return 0;
    const aim_sym_op *op = &group->ops[op_index];
    double translation2 = 0.0;
    for (int32_t q = 0; q < 3; ++q) translation2 += op->t[q] * op->t[q];
    if (!isfinite(translation2) || translation2 > 1e-20 ||
        !aim_wfn_regional_op_fixes_point(group, op, field->attr_xyz + 3u * (size_t)field->target)) return 0;
    for (int32_t i = 0; i < sampler->n_origins; ++i) {
        const aim_wfn_regional_origin *origin = &sampler->origins[i];
        const aim_atom_result *row = &sampler->rows[origin->row];
        if (!aim_wfn_regional_op_fixes_point(group, op, row->center)) return 0;
        if (origin->atom >= 0 && (group->n_atoms != sampler->wfn->n_atoms || !op->atom_perm ||
                                  op->atom_perm[origin->atom] != origin->atom)) return 0;
    }
    return 1;
}

static int32_t aim_wfn_regional_field_point(
    const aim_wfn_regional_sampler *sampler, const double xyz[3], double *scratch, double values[4])
{
    double rho = NAN, G = NAN, K = NAN, V = NAN;
    aim_eval_density_point_buf(sampler->wfn, xyz, 2, scratch, &rho, NULL, NULL, NULL, &G, &K);
    const int32_t rc = aim_eval_maxwell_bie_energy_point(
        sampler->wfn, xyz, aim_wfn_nearest_point_charge(sampler->wfn, xyz), scratch, &V);
    if (rc != AIM_OK || !(rho >= 0.0) || !isfinite(rho) || !isfinite(G) || !isfinite(K) || !isfinite(V))
        return rc == AIM_OK ? AIM_ERR_RANGE : rc;
    values[0] = rho;
    values[1] = G;
    values[2] = K;
    values[3] = V;
    return AIM_OK;
}

/* The state certificate supplies candidate spatial operations. This local sentinel additionally checks exact scalar
 * regional fields and basin membership before either dipole projection or azimuthal folding is enabled. */
static int aim_wfn_regional_op_sentinel(
    const aim_sym_group *group, const aim_basin_field *field, const aim_wfn_regional_sampler *sampler,
    int32_t op_index, double *scratch)
{
    static const double probes[7][3] = {
        {0.17, 0.08, 0.04}, {-0.11, 0.19, 0.06}, {0.09, -0.07, 0.23},
        {0.71, 0.24, -0.18}, {-0.43, -0.53, 0.42}, {1.17, -0.85, 1.54}, {3.17, 4.71, -2.33}
    };
    const aim_sym_op *op = &group->ops[op_index];
    for (size_t i = 0; i < sizeof(probes) / sizeof(probes[0]); ++i) {
        double x[3], y[3], a[4], b[4];
        for (int32_t q = 0; q < 3; ++q) x[q] = field->origin[q] + probes[i][q];
        aim_sym_apply_point(op, group->com, x, y);
        if (aim_wfn_regional_field_point(sampler, x, scratch, a) != AIM_OK ||
            aim_wfn_regional_field_point(sampler, y, scratch, b) != AIM_OK) return 0;
        for (int32_t k = 0; k < 4; ++k) {
            if (fabs(a[k] - b[k]) > 2e-8 * fmax(1.0, fmax(fabs(a[k]), fabs(b[k])))) return 0;
        }
        if (i < 4) {
            int32_t owner_x = -1, owner_y = -1;
            if (aim_wfn_regional_owner(field, x, scratch, &owner_x) != AIM_OK ||
                aim_wfn_regional_owner(field, y, scratch, &owner_y) != AIM_OK ||
                (owner_x == field->target) != (owner_y == field->target)) return 0;
        }
    }
    return 1;
}

static int aim_wfn_scalar_fixes_point(const aim_sym_group *group, const aim_sym_op *op, const double point[3])
{
    double image[3], r2 = 0.0;
    aim_sym_apply_point(op, group->com, point, image);
    for (int32_t q = 0; q < 3; ++q) {
        const double d = image[q] - point[q];
        r2 += d * d;
    }
    return isfinite(r2) && r2 <= 4e-16;
}

static int aim_wfn_scalar_op_sentinel(
    const aim_sym_group *group, const aim_basin_field *fd, const aim_wfn *wfn,
    int32_t op_index, double *scratch)
{
    static const double probes[7][3] = {
        {0.17, 0.08, 0.04}, {-0.11, 0.19, 0.06}, {0.09, -0.07, 0.23},
        {0.71, 0.24, -0.18}, {-0.43, -0.53, 0.42}, {1.17, -0.85, 1.54},
        {3.17, 4.71, -2.33}
    };
    const aim_sym_op *op = &group->ops[op_index];
    const double unit = aim_basin_unit(wfn, fd->n_attr, fd->attr_xyz);
    const double scale = unit < 1.0 ? unit : 1.0;
    aim_basin_view *view = unit < 1.0 ? aim_basin_view_create(fd, unit) : NULL;
    const aim_basin_field *owner_fd = view ? aim_basin_view_field(view) : fd;
    if (unit < 1.0 && !view) return 0;
    int ok = 1;
    for (size_t i = 0; i < sizeof(probes) / sizeof(probes[0]) && ok; ++i) {
        double x[3], y[3], sa[4] = {0.0}, sb[4] = {0.0};
        for (int32_t q = 0; q < 3; ++q) x[q] = fd->origin[q] + scale * probes[i][q];
        aim_sym_apply_point(op, group->com, x, y);
        aim_wfn_sample(fd->user, x, scratch, sa);
        aim_wfn_sample(fd->user, y, scratch, sb);
        for (int32_t q = 0; q < 4; ++q) {
            if (!isfinite(sa[q]) || !isfinite(sb[q]) ||
                fabs(sa[q] - sb[q]) > 2e-8 * fmax(1.0, fmax(fabs(sa[q]), fabs(sb[q])))) {
                ok = 0;
                break;
            }
        }
        if (!ok) break;
        const double sx[3] = {x[0] / unit, x[1] / unit, x[2] / unit};
        const double sy[3] = {y[0] / unit, y[1] / unit, y[2] / unit};
        int ul_x = 0, cap_x = 0, ul_y = 0, cap_y = 0;
        const int32_t ox = aim_basin_owner(owner_fd, sx, 3e-7, scratch, NULL, &ul_x, &cap_x);
        const int32_t oy = aim_basin_owner(owner_fd, sy, 3e-7, scratch, NULL, &ul_y, &cap_y);
        if (!cap_x || !cap_y || ul_x || ul_y || (ox == fd->target) != (oy == fd->target)) {
            ok = 0;
        }
    }
    aim_basin_view_destroy(view);
    return ok;
}

/* A site whose only symmetry is one mirror plane has the normal of the plane for its pole. The fold in the azimuth needs the pole in
 * the plane: towards the nearest attractor, seen along the plane, with the normal across it, so that the mirror takes phi to -phi and
 * the wedge is half a turn. */
static void aim_wfn_mirror_site_frame(const aim_basin_field *field, const double origin_xyz[3], aim_sym_site_wedge *wedge)
{
    if (wedge->n_fold_phi != 1 || wedge->mirror_phi || !wedge->mirror_z) return;
    double n_mir[3] = {wedge->frame[6], wedge->frame[7], wedge->frame[8]};
    const double n_norm = aim_hypot3(n_mir[0], n_mir[1], n_mir[2]);
    if (n_norm > 0.5) {
        for (int q = 0; q < 3; ++q) n_mir[q] /= n_norm;
        double best_d2 = DBL_MAX;
        double v[3] = {0.0, 0.0, 0.0};
        for (int32_t b = 0; b < field->n_attr; ++b) {
            if (b == field->target) continue;
            const double dx = field->attr_xyz[3 * b + 0] - origin_xyz[0];
            const double dy = field->attr_xyz[3 * b + 1] - origin_xyz[1];
            const double dz = field->attr_xyz[3 * b + 2] - origin_xyz[2];
            const double d2 = dx * dx + dy * dy + dz * dz;
            if (d2 > 1e-12 && d2 < best_d2) {
                const double dot = dx * n_mir[0] + dy * n_mir[1] + dz * n_mir[2];
                const double px = dx - dot * n_mir[0];
                const double py = dy - dot * n_mir[1];
                const double pz = dz - dot * n_mir[2];
                if (aim_hypot3(px, py, pz) > 1e-6) {
                    best_d2 = d2;
                    v[0] = px; v[1] = py; v[2] = pz;
                }
            }
        }
        if (best_d2 == DBL_MAX) {
            const double dot = wedge->frame[0] * n_mir[0] + wedge->frame[1] * n_mir[1] +
                               wedge->frame[2] * n_mir[2];
            v[0] = wedge->frame[0] - dot * n_mir[0];
            v[1] = wedge->frame[1] - dot * n_mir[1];
            v[2] = wedge->frame[2] - dot * n_mir[2];
        }
        const double p_norm = aim_hypot3(v[0], v[1], v[2]);
        if (p_norm > 1e-6) {
            const double pole_cs[3] = {v[0] / p_norm, v[1] / p_norm, v[2] / p_norm};
            const double e2_cs[3] = {n_mir[0], n_mir[1], n_mir[2]};
            const double e1_cs[3] = {
                e2_cs[1] * pole_cs[2] - e2_cs[2] * pole_cs[1],
                e2_cs[2] * pole_cs[0] - e2_cs[0] * pole_cs[2],
                e2_cs[0] * pole_cs[1] - e2_cs[1] * pole_cs[0]
            };
            memcpy(&wedge->frame[0], e1_cs, sizeof(e1_cs));
            memcpy(&wedge->frame[3], e2_cs, sizeof(e2_cs));
            memcpy(&wedge->frame[6], pole_cs, sizeof(pole_cs));
            wedge->mirror_phi = 1;
            wedge->mirror_z = 0;
            wedge->has_wedge_sector = 1;
            wedge->phi_min = 0.0;
            wedge->phi_max = AIM_PI;
        }
    }
}

static int32_t aim_wfn_scalar_prepare_fold_mode(
    const aim_sym_group *group, const aim_wfn *wfn, int32_t site, aim_basin_field *fd, int32_t allow_mirror)
{
    fd->phi_fold = 1;
    fd->symmetry_certified = 0;
    memset(fd->ray_frame, 0, sizeof(fd->ray_frame));
    memset(fd->dipole_projector, 0, sizeof(fd->dipole_projector));
    if (!group || group->n_ops < 2 || group->n_ops > AIM_SYM_MAX_OPS || !group->ops) return 1;
    aim_sym_site_wedge wedge = {0};
    if (aim_sym_build_site_wedge(group, site, fd->origin, &wedge) != AIM_OK) {
        aim_sym_site_wedge_free(&wedge);
        return 1;
    }
    if (allow_mirror) aim_wfn_mirror_site_frame(fd, fd->origin, &wedge);
    const double *e1 = &wedge.frame[0], *e2 = &wedge.frame[3], *pole = &wedge.frame[6];
    const int32_t use_phi_mirror = allow_mirror && wedge.mirror_phi;
    if (use_phi_mirror) {
        const int32_t expected_fold = 2 * wedge.n_fold_phi;
        if (!wedge.has_wedge_sector || expected_fold < 2 || expected_fold > AIM_FLOW_WEDGE_MAX_OPS ||
            fabs(wedge.phi_min) > 2e-8 ||
            fabs((wedge.phi_max - wedge.phi_min) - 2.0 * AIM_PI / (double)expected_fold) > 2e-8) goto done;
    }
    int32_t op_index[AIM_SYM_MAX_OPS], n_ops = 0, n_rot_ops = 0, n_mirror_ops = 0;
    double op_angle[AIM_SYM_MAX_OPS];
    uint8_t op_mirror[AIM_SYM_MAX_OPS];
    uint8_t rot_used[AIM_SYM_MAX_OPS] = {0};
    uint8_t mirror_used[AIM_SYM_MAX_OPS] = {0};
    for (int32_t k = 0; k < wedge.n_stab_ops; ++k) {
        const int32_t i = wedge.stab_op_indices[k];
        const aim_sym_op *op = &group->ops[i];
        double local[9], translation2 = 0.0;
        for (int32_t q = 0; q < 3; ++q) translation2 += op->t[q] * op->t[q];
        if (translation2 > 1e-20) continue;
        const double *frame[3] = {e1, e2, pole};
        for (int32_t a = 0; a < 3; ++a) {
            for (int32_t b = 0; b < 3; ++b) {
                double image[3], dot = 0.0;
                aim_sym_apply_vec(op, frame[b], image);
                for (int32_t q = 0; q < 3; ++q) dot += frame[a][q] * image[q];
                local[3 * a + b] = dot;
            }
        }
        if (fabs(local[2]) > 2e-8 || fabs(local[5]) > 2e-8 || fabs(local[6]) > 2e-8 ||
            fabs(local[7]) > 2e-8 || fabs(local[8] - 1.0) > 2e-8) continue;
        const double det2 = local[0] * local[4] - local[1] * local[3];
        const int32_t is_rotation = op->det > 0.0 && fabs(det2 - 1.0) <= 2e-8 &&
                                    fabs(local[0] - local[4]) <= 2e-8 && fabs(local[1] + local[3]) <= 2e-8;
        const int32_t is_phi_mirror = use_phi_mirror && op->det < 0.0 && fabs(det2 + 1.0) <= 2e-8 &&
                                      fabs(local[0] + local[4]) <= 2e-8 && fabs(local[1] - local[3]) <= 2e-8;
        if (!is_rotation && !is_phi_mirror) continue;
        if (!aim_wfn_scalar_fixes_point(group, op, fd->origin)) continue;
        if (!aim_wfn_scalar_fixes_point(group, op, fd->attr_xyz + 3u * (size_t)fd->target)) continue;
        double angle = atan2(local[3], local[0]);
        if (angle < 0.0) angle += 2.0 * AIM_PI;
        if (n_ops >= AIM_SYM_MAX_OPS || !isfinite(angle)) goto done;
        op_index[n_ops] = i;
        op_angle[n_ops] = angle;
        op_mirror[n_ops] = (uint8_t)(is_phi_mirror != 0);
        ++n_ops;
        if (is_phi_mirror) ++n_mirror_ops;
        else ++n_rot_ops;
    }
    const int32_t n_rot = use_phi_mirror ? wedge.n_fold_phi : n_rot_ops;
    const int32_t fold = n_rot * (use_phi_mirror ? 2 : 1);
    if (fold < 2 || fold > AIM_FLOW_WEDGE_MAX_OPS || n_rot < 1 || n_rot_ops != n_rot ||
        n_mirror_ops != (use_phi_mirror ? n_rot : 0) || n_ops != fold) goto done;
    for (int32_t k = 0; k < n_ops; ++k) {
        const double angle = op_angle[k];
        const int32_t slot = (int32_t)lround(angle * (double)n_rot / (2.0 * AIM_PI)) % n_rot;
        if (slot < 0 || slot >= n_rot ||
            fabs(remainder(angle - 2.0 * AIM_PI * (double)slot / (double)n_rot, 2.0 * AIM_PI)) > 2e-8) goto done;
        if (op_mirror[k]) {
            if (mirror_used[slot]) goto done;
            mirror_used[slot] = 1;
        } else {
            if (rot_used[slot]) goto done;
            rot_used[slot] = 1;
        }
    }
    if (use_phi_mirror && !mirror_used[0]) goto done;
    for (int32_t k = 0; k < n_rot; ++k)
        if (!rot_used[k] || (use_phi_mirror && !mirror_used[k])) goto done;

    double average[9] = {0.0};
    for (int32_t k = 0; k < n_ops; ++k) {
        const double *rotation = group->ops[op_index[k]].R;
        for (int32_t q = 0; q < 9; ++q) average[q] += rotation[q] / (double)fold;
    }
    for (int32_t i = 0; i < 3; ++i) {
        double pole_image = 0.0;
        for (int32_t j = 0; j < 3; ++j) pole_image += average[3 * i + j] * pole[j];
        if (!isfinite(pole_image) || fabs(pole_image - pole[i]) > 2e-8) goto done;
        for (int32_t j = 0; j < 3; ++j) {
            double projected = 0.0;
            for (int32_t q = 0; q < 3; ++q) projected += average[3 * i + q] * average[3 * q + j];
            if (!isfinite(average[3 * i + j]) ||
                fabs(average[3 * i + j] - average[3 * j + i]) > 2e-8 ||
                fabs(projected - average[3 * i + j]) > 2e-8) goto done;
        }
    }
    double *scratch = (double *)malloc((size_t)(fd->n_scratch > 0 ? fd->n_scratch : 1) * sizeof(*scratch));
    if (!scratch) goto done;
    int invariant = 1;
    for (int32_t k = 0; invariant && k < n_ops; ++k) {
        if (!group->ops[op_index[k]].is_identity &&
            !aim_wfn_scalar_op_sentinel(group, fd, wfn, op_index[k], scratch))
            invariant = 0;
    }
    free(scratch);
    if (invariant) {
        fd->phi_fold = fold;
        fd->symmetry_certified = 1;
        memcpy(fd->ray_frame, wedge.frame, sizeof(fd->ray_frame));
        memcpy(fd->dipole_projector, average, sizeof(fd->dipole_projector));
    }
done:
    aim_sym_site_wedge_free(&wedge);
    return fd->phi_fold;
}

static void aim_wfn_scalar_prepare_fold(aim_ctx *ctx, const aim_wfn *wfn, int32_t site, aim_basin_field *fd)
{
    aim_sym_group group;
    memset(&group, 0, sizeof(group));
    if (aim_sym_get_wfn(ctx, wfn, &group) != AIM_OK || group.n_ops < 2) {
        aim_sym_group_free(&group);
        return;
    }
    if (aim_wfn_scalar_prepare_fold_mode(&group, wfn, site, fd, 1) <= 1)
        (void)aim_wfn_scalar_prepare_fold_mode(&group, wfn, site, fd, 0);
    aim_sym_group_free(&group);
}

static int32_t aim_wfn_regional_prepare_fold_mode(
    const aim_sym_group *group, const aim_basin_field *field, aim_wfn_regional_sampler *sampler,
    aim_basin_channel_field *channels, int32_t allow_mirror)
{
    channels->phi_fold = 1;
    channels->symmetry_certified = channels->channels_invariant = 0;
    sampler->project_dipole = 0;
    memset(sampler->dipole_projector, 0, sizeof(sampler->dipole_projector));
    memset(channels->dipole_projector, 0, sizeof(channels->dipole_projector));
    if (!group || group->n_ops < 2 || group->n_ops > AIM_SYM_MAX_OPS || !group->ops) return 1;
    const aim_wfn_regional_origin *origin = &sampler->origins[sampler->origin_slot];
    const double *origin_xyz = sampler->rows[origin->row].center;
    aim_sym_site_wedge wedge = {0};
    if (aim_sym_build_site_wedge(group, origin->atom, origin_xyz, &wedge) != AIM_OK) {
        aim_sym_site_wedge_free(&wedge);
        return 1;
    }
    if (allow_mirror) aim_wfn_mirror_site_frame(field, origin_xyz, &wedge);
    const double *e1 = &wedge.frame[0], *e2 = &wedge.frame[3], *pole = &wedge.frame[6];
    const int32_t use_phi_mirror = allow_mirror && wedge.mirror_phi;
    if (use_phi_mirror) {
        const int32_t expected_fold = 2 * wedge.n_fold_phi;
        if (!wedge.has_wedge_sector || expected_fold < 2 || expected_fold > AIM_FLOW_WEDGE_MAX_OPS ||
            fabs(wedge.phi_min) > 2e-8 ||
            fabs((wedge.phi_max - wedge.phi_min) - 2.0 * AIM_PI / (double)expected_fold) > 2e-8) goto done;
    }
    int32_t op_index[AIM_SYM_MAX_OPS], n_ops = 0, n_rot_ops = 0, n_mirror_ops = 0;
    double op_angle[AIM_SYM_MAX_OPS];
    uint8_t op_mirror[AIM_SYM_MAX_OPS];
    uint8_t rot_used[AIM_SYM_MAX_OPS] = {0};
    uint8_t mirror_used[AIM_SYM_MAX_OPS] = {0};
    for (int32_t k = 0; k < wedge.n_stab_ops; ++k) {
        const int32_t i = wedge.stab_op_indices[k];
        if (!aim_wfn_regional_op_preserves_partition(group, field, sampler, i)) continue;
        const aim_sym_op *op = &group->ops[i];
        double local[9], translation2 = 0.0;
        for (int32_t q = 0; q < 3; ++q) translation2 += op->t[q] * op->t[q];
        if (translation2 > 1e-20) continue;
        const double *frame[3] = {e1, e2, pole};
        for (int32_t a = 0; a < 3; ++a) {
            for (int32_t b = 0; b < 3; ++b) {
                double image[3], dot = 0.0;
                aim_sym_apply_vec(op, frame[b], image);
                for (int32_t q = 0; q < 3; ++q) dot += frame[a][q] * image[q];
                local[3 * a + b] = dot;
            }
        }
        if (fabs(local[2]) > 2e-8 || fabs(local[5]) > 2e-8 || fabs(local[6]) > 2e-8 ||
            fabs(local[7]) > 2e-8 || fabs(local[8] - 1.0) > 2e-8) continue;
        const double det2 = local[0] * local[4] - local[1] * local[3];
        const int32_t is_rotation = op->det > 0.0 && fabs(det2 - 1.0) <= 2e-8 &&
                                    fabs(local[0] - local[4]) <= 2e-8 && fabs(local[1] + local[3]) <= 2e-8;
        const int32_t is_phi_mirror = use_phi_mirror && op->det < 0.0 && fabs(det2 + 1.0) <= 2e-8 &&
                                      fabs(local[0] + local[4]) <= 2e-8 && fabs(local[1] - local[3]) <= 2e-8;
        if (!is_rotation && !is_phi_mirror) continue;
        double angle = atan2(local[3], local[0]);
        if (angle < 0.0) angle += 2.0 * AIM_PI;
        if (n_ops >= AIM_SYM_MAX_OPS || !isfinite(angle)) goto done;
        op_index[n_ops] = i;
        op_angle[n_ops] = angle;
        op_mirror[n_ops] = (uint8_t)(is_phi_mirror != 0);
        ++n_ops;
        if (is_phi_mirror) ++n_mirror_ops;
        else ++n_rot_ops;
    }
    const int32_t n_rot = use_phi_mirror ? wedge.n_fold_phi : n_rot_ops;
    const int32_t fold = n_rot * (use_phi_mirror ? 2 : 1);
    if (fold < 2 || fold > AIM_FLOW_WEDGE_MAX_OPS || n_rot < 1 || n_rot_ops != n_rot ||
        n_mirror_ops != (use_phi_mirror ? n_rot : 0) || n_ops != fold) goto done;
    for (int32_t k = 0; k < n_ops; ++k) {
        const double angle = op_angle[k];
        const int32_t slot = (int32_t)lround(angle * (double)n_rot / (2.0 * AIM_PI)) % n_rot;
        if (slot < 0 || slot >= n_rot ||
            fabs(remainder(angle - 2.0 * AIM_PI * (double)slot / (double)n_rot, 2.0 * AIM_PI)) > 2e-8) goto done;
        if (op_mirror[k]) {
            if (mirror_used[slot]) goto done;
            mirror_used[slot] = 1;
        } else {
            if (rot_used[slot]) goto done;
            rot_used[slot] = 1;
        }
    }
    if (use_phi_mirror && !mirror_used[0]) goto done;
    for (int32_t k = 0; k < n_rot; ++k)
        if (!rot_used[k] || (use_phi_mirror && !mirror_used[k])) goto done;

    double average[9] = {0.0};
    for (int32_t k = 0; k < n_ops; ++k) {
        const double *rotation = group->ops[op_index[k]].R;
        for (int32_t q = 0; q < 9; ++q) average[q] += rotation[q] / (double)fold;
    }
    for (int32_t i = 0; i < 3; ++i) {
        double pole_image = 0.0;
        for (int32_t j = 0; j < 3; ++j) pole_image += average[3 * i + j] * pole[j];
        if (!isfinite(pole_image) || fabs(pole_image - pole[i]) > 2e-8) goto done;
        for (int32_t j = 0; j < 3; ++j) {
            double projected = 0.0;
            for (int32_t q = 0; q < 3; ++q) projected += average[3 * i + q] * average[3 * q + j];
            if (!isfinite(average[3 * i + j]) ||
                fabs(average[3 * i + j] - average[3 * j + i]) > 2e-8 ||
                fabs(projected - average[3 * i + j]) > 2e-8) goto done;
        }
    }
    double *scratch = (double *)malloc((size_t)sampler->n_scratch * sizeof(*scratch));
    if (!scratch) goto done;
    int invariant = 1;
    for (int32_t k = 0; invariant && k < n_ops; ++k) {
        if (!group->ops[op_index[k]].is_identity &&
            !aim_wfn_regional_op_sentinel(group, field, sampler, op_index[k], scratch))
            invariant = 0;
    }
    free(scratch);
    if (invariant) {
        channels->phi_fold = fold;
        channels->symmetry_certified = channels->channels_invariant = 1;
        sampler->project_dipole = 1;
        memcpy(sampler->dipole_projector, average, sizeof(average));
        memcpy(channels->dipole_projector, average, sizeof(average));
        memcpy(channels->ray_frame, wedge.frame, sizeof(channels->ray_frame));
    }
done:
    aim_sym_site_wedge_free(&wedge);
    return channels->phi_fold;
}

static int32_t aim_wfn_regional_prepare_fold(
    const aim_sym_group *group, const aim_basin_field *field, aim_wfn_regional_sampler *sampler,
    aim_basin_channel_field *channels)
{
    const int32_t fold = aim_wfn_regional_prepare_fold_mode(group, field, sampler, channels, 1);
    if (fold > 1) return fold;
    return aim_wfn_regional_prepare_fold_mode(group, field, sampler, channels, 0);
}

/* Build a finite cyclic stabilizer for a shared owner-labelled ray origin. Each operation maps attractor owners and
 * output rows explicitly; this is not the scalar-channel invariance contract used by aim_wfn_regional_prepare_fold. */
static int32_t aim_wfn_regional_prepare_owner_identity(
    const aim_wfn_regional_sampler *sampler, const int32_t *owner_to_row, int32_t n_rows,
    int32_t *fold_out, int32_t **permutation_out, double **rotation_out, double frame_out[9])
{
    if (!sampler || !owner_to_row || sampler->n_owner_attrs <= 0 || !sampler->rows || n_rows <= 0 ||
        !fold_out || !permutation_out || !rotation_out || !frame_out) return AIM_ERR_ARG;
    *fold_out = 0;
    *permutation_out = NULL;
    *rotation_out = NULL;
    memset(frame_out, 0, 9u * sizeof(*frame_out));
    const int32_t nattr = sampler->n_owner_attrs;
    if ((size_t)nattr > SIZE_MAX / sizeof(int32_t)) return AIM_ERR_RANGE;
    int32_t *permutation = (int32_t *)calloc((size_t)nattr, sizeof(*permutation));
    double *rotation = (double *)calloc(9u, sizeof(*rotation));
    if (!permutation || !rotation) {
        free(permutation);
        free(rotation);
        return AIM_ERR_NOMEM;
    }
    for (int32_t owner = 0; owner < nattr; ++owner) {
        const int32_t row = owner_to_row[owner];
        if (row < 0 || row >= n_rows || !isfinite(sampler->rows[row].nuclear_charge) ||
            !aim_all_finite(sampler->rows[row].center, 3)) {
            free(permutation);
            free(rotation);
            return AIM_ERR_CONVERGE;
        }
        permutation[owner] = owner;
    }
    rotation[0] = rotation[4] = rotation[8] = 1.0;
    frame_out[0] = frame_out[4] = frame_out[8] = 1.0;
    *fold_out = 1;
    *permutation_out = permutation;
    *rotation_out = rotation;
    return AIM_OK;
}

static int32_t aim_wfn_regional_prepare_owner_fold(
    const aim_sym_group *group, const aim_basin_field *field, const aim_wfn_regional_sampler *sampler,
    const double *attr_xyz, const int32_t *owner_to_row, int32_t n_rows,
    int32_t *fold_out, int32_t **permutation_out, double **rotation_out, double frame_out[9])
{
    if (!field || !sampler || !attr_xyz || !owner_to_row || sampler->n_owner_attrs <= 0 || n_rows <= 0 ||
        !fold_out || !permutation_out || !rotation_out || !frame_out) return AIM_ERR_ARG;
    *fold_out = 0;
    *permutation_out = NULL;
    *rotation_out = NULL;
    memset(frame_out, 0, 9u * sizeof(*frame_out));
    const int32_t nattr = sampler->n_owner_attrs;
    if (!group || group->n_ops < 2 || !group->ops)
        return aim_wfn_regional_prepare_owner_identity(sampler, owner_to_row, n_rows,
                                                       fold_out, permutation_out, rotation_out, frame_out);

    aim_sym_site_wedge wedge = {0};
    int32_t wedge_status = aim_sym_build_site_wedge(group, -1, field->origin, &wedge);
    if (wedge_status != AIM_OK) {
        aim_sym_site_wedge_free(&wedge);
        if (wedge_status == AIM_ERR_NOMEM) return wedge_status;
        return aim_wfn_regional_prepare_owner_identity(sampler, owner_to_row, n_rows,
                                                       fold_out, permutation_out, rotation_out, frame_out);
    }
    const int32_t n_rot = wedge.n_fold_phi;
    if (n_rot <= 1 || n_rot > AIM_FLOW_WEDGE_MAX_OPS || n_rot > wedge.n_stab_ops ||
        (size_t)n_rot > SIZE_MAX / (size_t)nattr ||
        (size_t)n_rot * (size_t)nattr > SIZE_MAX / sizeof(int32_t) ||
        (size_t)n_rot > SIZE_MAX / (9u * sizeof(double))) {
        aim_sym_site_wedge_free(&wedge);
        return aim_wfn_regional_prepare_owner_identity(sampler, owner_to_row, n_rows,
                                                       fold_out, permutation_out, rotation_out, frame_out);
    }
    int32_t *candidate_perm = (int32_t *)malloc((size_t)n_rot * (size_t)nattr * sizeof(*candidate_perm));
    double *candidate_rot = (double *)malloc((size_t)n_rot * 9u * sizeof(*candidate_rot));
    uint8_t *used_attr = (uint8_t *)malloc((size_t)nattr * sizeof(*used_attr));
    double *scratch = (double *)calloc((size_t)(sampler->n_scratch > 0 ? sampler->n_scratch : 1), sizeof(*scratch));
    if (!candidate_perm || !candidate_rot || !used_attr || !scratch) {
        free(candidate_perm); free(candidate_rot); free(used_attr); free(scratch);
        aim_sym_site_wedge_free(&wedge);
        return AIM_ERR_NOMEM;
    }
    int certified = 1;
    const double tol = group->site_tol > 0.0 ? group->site_tol : fmax(1e-6, 10.0 * group->geom_tol);
    const double *frame[3] = {&wedge.frame[0], &wedge.frame[3], &wedge.frame[6]};
    for (int32_t slot = 0; slot < n_rot && certified; ++slot) {
        const double angle = 2.0 * AIM_PI * (double)slot / (double)n_rot;
        const double c = cos(angle), s = sin(angle);
        int32_t found = -1;
        for (int32_t j = 0; j < wedge.n_stab_ops; ++j) {
            const int32_t op_index = wedge.stab_op_indices[j];
            const aim_sym_op *op = &group->ops[op_index];
            if (op->det <= 0.0 || !aim_wfn_regional_op_fixes_point(group, op, field->origin)) continue;
            if (sampler->owner_origin_atom >= 0 &&
                (group->n_atoms != sampler->wfn->n_atoms || !op->atom_perm ||
                 op->atom_perm[sampler->owner_origin_atom] != sampler->owner_origin_atom)) continue;
            double local[9];
            for (int32_t a = 0; a < 3; ++a) {
                for (int32_t b = 0; b < 3; ++b) {
                    double image[3], dot = 0.0;
                    aim_sym_apply_vec(op, frame[b], image);
                    for (int32_t q = 0; q < 3; ++q) dot += frame[a][q] * image[q];
                    local[3 * a + b] = dot;
                }
            }
            const double expected[9] = {c, -s, 0.0, s, c, 0.0, 0.0, 0.0, 1.0};
            double defect = 0.0;
            for (int32_t q = 0; q < 9; ++q) defect = fmax(defect, fabs(local[q] - expected[q]));
            if (defect <= 2e-8) {
                if (found >= 0) { certified = 0; break; }
                found = op_index;
            }
        }
        if (found < 0) { certified = 0; break; }
        memcpy(candidate_rot + 9u * (size_t)slot, group->ops[found].R, 9u * sizeof(double));
        memset(used_attr, 0, (size_t)nattr * sizeof(*used_attr));
        const aim_sym_op *op = &group->ops[found];
        for (int32_t owner = 0; owner < nattr; ++owner) {
            double image[3];
            aim_sym_apply_point(op, group->com, attr_xyz + 3u * (size_t)owner, image);
            int32_t best_owner = -1;
            double best2 = tol * tol;
            for (int32_t candidate = 0; candidate < nattr; ++candidate) {
                double d2 = 0.0;
                for (int32_t q = 0; q < 3; ++q) {
                    const double d = image[q] - attr_xyz[3u * (size_t)candidate + (size_t)q];
                    d2 += d * d;
                }
                if (d2 < best2) { best2 = d2; best_owner = candidate; }
            }
            if (best_owner < 0 || used_attr[best_owner]) { certified = 0; break; }
            used_attr[best_owner] = 1;
            candidate_perm[(size_t)slot * (size_t)nattr + (size_t)owner] = best_owner;
            const int32_t row = owner_to_row[owner], image_row = owner_to_row[best_owner];
            if (row < 0 || row >= n_rows || image_row < 0 || image_row >= n_rows ||
                fabs(sampler->rows[row].nuclear_charge - sampler->rows[image_row].nuclear_charge) > 1e-10) {
                certified = 0;
                break;
            }
            double row_image[3];
            aim_sym_apply_point(op, group->com, sampler->rows[row].center, row_image);
            double row_d2 = 0.0;
            for (int32_t q = 0; q < 3; ++q) {
                const double d = row_image[q] - sampler->rows[image_row].center[q];
                row_d2 += d * d;
            }
            if (!isfinite(row_d2) || row_d2 > tol * tol) { certified = 0; break; }
        }
        if (!certified) break;

        static const double probes[7][3] = {
            {0.17, 0.08, 0.04}, {-0.11, 0.19, 0.06}, {0.09, -0.07, 0.23},
            {0.71, 0.24, -0.18}, {-0.43, -0.53, 0.42}, {1.17, -0.85, 1.54}, {3.17, 4.71, -2.33}
        };
        for (size_t p = 0; p < sizeof(probes) / sizeof(probes[0]) && certified; ++p) {
            double x[3], y[3], a[4], b[4];
            for (int32_t q = 0; q < 3; ++q) x[q] = field->origin[q] + probes[p][q];
            aim_sym_apply_point(op, group->com, x, y);
            if (aim_wfn_regional_field_point(sampler, x, scratch, a) != AIM_OK ||
                aim_wfn_regional_field_point(sampler, y, scratch, b) != AIM_OK) {
                certified = 0;
                break;
            }
            for (int32_t q = 0; q < 4; ++q) {
                if (fabs(a[q] - b[q]) > 2e-8 * fmax(1.0, fmax(fabs(a[q]), fabs(b[q])))) certified = 0;
            }
            if (p < 4) {
                int32_t owner_x = -1, owner_y = -1;
                if (aim_wfn_regional_owner(field, x, scratch, &owner_x) != AIM_OK ||
                    aim_wfn_regional_owner(field, y, scratch, &owner_y) != AIM_OK ||
                    owner_x < 0 || owner_x >= nattr || owner_y < 0 || owner_y >= nattr ||
                    owner_y != candidate_perm[(size_t)slot * (size_t)nattr +
                                                                                    (size_t)owner_x]) certified = 0;
            }
        }
    }
    free(used_attr);
    free(scratch);
    if (certified) memcpy(frame_out, wedge.frame, 9u * sizeof(*frame_out));
    aim_sym_site_wedge_free(&wedge);
    if (!certified) {
        free(candidate_perm);
        free(candidate_rot);
        return aim_wfn_regional_prepare_owner_identity(sampler, owner_to_row, n_rows,
                                                       fold_out, permutation_out, rotation_out, frame_out);
    }
    *fold_out = n_rot;
    *permutation_out = candidate_perm;
    *rotation_out = candidate_rot;
    return AIM_OK;
}

static int32_t aim_wfn_regional_build_owner_action_table(
    const aim_sym_group *group, const aim_basin_field *field, const aim_wfn_regional_sampler *sampler,
    const double *attr_xyz, const int32_t *owner_to_row, int32_t n_rows, const int32_t *op_indices, int32_t n_ops,
    int32_t **permutation_out, double **rotation_out)
{
    if (!group || !field || !sampler || !attr_xyz || !owner_to_row || !op_indices || n_ops <= 0 ||
        n_ops > AIM_FLOW_WEDGE_MAX_OPS || sampler->n_owner_attrs <= 0 || n_rows <= 0 || !permutation_out || !rotation_out)
        return AIM_ERR_ARG;
    *permutation_out = NULL;
    *rotation_out = NULL;
    const int32_t nattr = sampler->n_owner_attrs;
    if ((size_t)n_ops > SIZE_MAX / (size_t)nattr ||
        (size_t)n_ops * (size_t)nattr > SIZE_MAX / sizeof(int32_t) ||
        (size_t)n_ops > SIZE_MAX / (9u * sizeof(double)) || (size_t)nattr > SIZE_MAX / sizeof(uint8_t) ||
        (size_t)n_rows > SIZE_MAX / sizeof(int32_t) || (size_t)n_rows > SIZE_MAX / sizeof(uint8_t))
        return AIM_ERR_RANGE;
    int32_t *permutation = (int32_t *)malloc((size_t)n_ops * (size_t)nattr * sizeof(*permutation));
    double *rotation = (double *)malloc((size_t)n_ops * 9u * sizeof(*rotation));
    uint8_t *used_attr = (uint8_t *)malloc((size_t)nattr * sizeof(*used_attr));
    uint8_t *used_rows = (uint8_t *)malloc((size_t)n_rows * sizeof(*used_rows));
    int32_t *row_permutation = (int32_t *)malloc((size_t)n_rows * sizeof(*row_permutation));
    double *scratch = (double *)calloc((size_t)(sampler->n_scratch > 0 ? sampler->n_scratch : 1), sizeof(*scratch));
    if (!permutation || !rotation || !used_attr || !used_rows || !row_permutation || !scratch) {
        free(permutation); free(rotation); free(used_attr); free(used_rows); free(row_permutation); free(scratch);
        return AIM_ERR_NOMEM;
    }
    const double tol = group->site_tol > 0.0 ? group->site_tol : fmax(1e-6, 10.0 * group->geom_tol);
    int certified = tol > 0.0 && isfinite(tol) && isfinite(tol * tol) && aim_all_finite(field->origin, 3);
    for (int32_t slot = 0; slot < n_ops && certified; ++slot) {
        const int32_t op_index = op_indices[slot];
        if (op_index < 0 || op_index >= group->n_ops) { certified = 0; break; }
        const aim_sym_op *op = &group->ops[op_index];
        if (!aim_wfn_regional_op_fixes_point(group, op, field->origin) ||
            (sampler->owner_origin_atom >= 0 &&
             (group->n_atoms != sampler->wfn->n_atoms || !op->atom_perm ||
              op->atom_perm[sampler->owner_origin_atom] != sampler->owner_origin_atom))) {
            certified = 0;
            break;
        }
        memcpy(rotation + 9u * (size_t)slot, op->R, 9u * sizeof(*rotation));
        memset(used_rows, 0, (size_t)n_rows * sizeof(*used_rows));
        for (int32_t row = 0; row < n_rows; ++row) {
            if (!isfinite(sampler->rows[row].nuclear_charge) || !aim_all_finite(sampler->rows[row].center, 3)) {
                certified = 0;
                break;
            }
            double image[3];
            aim_sym_apply_point(op, group->com, sampler->rows[row].center, image);
            int32_t best_row = -1;
            double best2 = tol * tol;
            for (int32_t candidate = 0; candidate < n_rows; ++candidate) {
                if (!isfinite(sampler->rows[candidate].nuclear_charge) ||
                    fabs(sampler->rows[row].nuclear_charge - sampler->rows[candidate].nuclear_charge) > 1e-10) continue;
                double d2 = 0.0;
                for (int32_t q = 0; q < 3; ++q) {
                    const double d = image[q] - sampler->rows[candidate].center[q];
                    d2 += d * d;
                }
                if (isfinite(d2) && d2 < best2) { best2 = d2; best_row = candidate; }
            }
            if (best_row < 0 || used_rows[best_row]) { certified = 0; break; }
            used_rows[best_row] = 1;
            row_permutation[row] = best_row;
        }
        if (!certified) break;
        memset(used_attr, 0, (size_t)nattr * sizeof(*used_attr));
        for (int32_t owner = 0; owner < nattr; ++owner) {
            double image[3];
            aim_sym_apply_point(op, group->com, attr_xyz + 3u * (size_t)owner, image);
            int32_t best_owner = -1;
            double best2 = tol * tol;
            for (int32_t candidate = 0; candidate < nattr; ++candidate) {
                double d2 = 0.0;
                for (int32_t q = 0; q < 3; ++q) {
                    const double d = image[q] - attr_xyz[3u * (size_t)candidate + (size_t)q];
                    d2 += d * d;
                }
                if (isfinite(d2) && d2 < best2) { best2 = d2; best_owner = candidate; }
            }
            if (best_owner < 0 || used_attr[best_owner]) { certified = 0; break; }
            used_attr[best_owner] = 1;
            permutation[(size_t)slot * (size_t)nattr + (size_t)owner] = best_owner;
            const int32_t row = owner_to_row[owner], image_row = owner_to_row[best_owner];
            if (row < 0 || row >= n_rows || image_row < 0 || image_row >= n_rows ||
                !isfinite(sampler->rows[row].nuclear_charge) || !isfinite(sampler->rows[image_row].nuclear_charge) ||
                fabs(sampler->rows[row].nuclear_charge - sampler->rows[image_row].nuclear_charge) > 1e-10 ||
                !aim_all_finite(sampler->rows[row].center, 3) || !aim_all_finite(sampler->rows[image_row].center, 3)) {
                certified = 0;
                break;
            }
            if (row_permutation[row] != image_row) { certified = 0; break; }
            double row_image[3], row_error2 = 0.0;
            aim_sym_apply_point(op, group->com, sampler->rows[row].center, row_image);
            for (int32_t q = 0; q < 3; ++q) {
                const double d = row_image[q] - sampler->rows[image_row].center[q];
                row_error2 += d * d;
            }
            if (!isfinite(row_error2) || row_error2 > tol * tol) { certified = 0; break; }
        }
        if (!certified || !aim_wfn_regional_op_sentinel(group, field, sampler, op_index, scratch)) {
            certified = 0;
            break;
        }
        static const double probes[4][3] = {
            {0.17, 0.08, 0.04}, {-0.11, 0.19, 0.06}, {0.09, -0.07, 0.23}, {0.71, 0.24, -0.18}
        };
        for (size_t p = 0; p < sizeof(probes) / sizeof(probes[0]) && certified; ++p) {
            double x[3], y[3];
            for (int32_t q = 0; q < 3; ++q) x[q] = field->origin[q] + probes[p][q];
            aim_sym_apply_point(op, group->com, x, y);
            int32_t owner_x = -1, owner_y = -1;
            if (aim_wfn_regional_owner(field, x, scratch, &owner_x) != AIM_OK ||
                aim_wfn_regional_owner(field, y, scratch, &owner_y) != AIM_OK ||
                owner_x < 0 || owner_x >= nattr || owner_y < 0 || owner_y >= nattr ||
                owner_y != permutation[(size_t)slot * (size_t)nattr + (size_t)owner_x]) certified = 0;
        }
    }
    const double composition_tol = 2e-7;
    for (int32_t left = 0; left < n_ops && certified; ++left) {
        const aim_sym_op *op_left = &group->ops[op_indices[left]];
        for (int32_t right = 0; right < n_ops && certified; ++right) {
            const aim_sym_op *op_right = &group->ops[op_indices[right]];
            double product_R[9], product_t[3];
            for (int32_t row = 0; row < 3; ++row) {
                product_t[row] = op_left->t[row];
                for (int32_t q = 0; q < 3; ++q) product_t[row] += op_left->R[3 * row + q] * op_right->t[q];
                for (int32_t col = 0; col < 3; ++col) {
                    product_R[3 * row + col] = 0.0;
                    for (int32_t q = 0; q < 3; ++q)
                        product_R[3 * row + col] += op_left->R[3 * row + q] * op_right->R[3 * q + col];
                }
            }
            int32_t product_slot = -1;
            for (int32_t candidate = 0; candidate < n_ops && product_slot < 0; ++candidate) {
                const aim_sym_op *op_candidate = &group->ops[op_indices[candidate]];
                double defect = 0.0;
                for (int32_t q = 0; q < 9; ++q) defect = fmax(defect, fabs(product_R[q] - op_candidate->R[q]));
                for (int32_t q = 0; q < 3; ++q) defect = fmax(defect, fabs(product_t[q] - op_candidate->t[q]));
                if (defect <= composition_tol) product_slot = candidate;
            }
            if (product_slot < 0) { certified = 0; break; }
            const size_t left_offset = (size_t)left * (size_t)nattr;
            const size_t right_offset = (size_t)right * (size_t)nattr;
            const size_t product_offset = (size_t)product_slot * (size_t)nattr;
            for (int32_t owner = 0; owner < nattr; ++owner) {
                const int32_t right_owner = permutation[right_offset + (size_t)owner];
                if (right_owner < 0 || right_owner >= nattr ||
                    permutation[product_offset + (size_t)owner] !=
                        permutation[left_offset + (size_t)right_owner]) {
                    certified = 0;
                    break;
                }
            }
        }
    }
    free(used_attr);
    free(used_rows);
    free(row_permutation);
    free(scratch);
    if (!certified) {
        free(permutation); free(rotation);
        return AIM_ERR_CONVERGE;
    }
    *permutation_out = permutation;
    *rotation_out = rotation;
    return AIM_OK;
}

static int aim_wfn_regional_action_contains_rotations(
    const double *action_rotation, int32_t n_action, const double *candidate_rotation, int32_t n_candidate)
{
    if (!action_rotation || n_action <= 0 || !candidate_rotation || n_candidate <= 0) return 0;
    for (int32_t candidate = 0; candidate < n_candidate; ++candidate) {
        int found = 0;
        for (int32_t action = 0; action < n_action && !found; ++action) {
            double defect = 0.0;
            for (int32_t q = 0; q < 9; ++q)
                defect = fmax(defect, fabs(candidate_rotation[9u * (size_t)candidate + (size_t)q] -
                                           action_rotation[9u * (size_t)action + (size_t)q]));
            if (defect <= 2e-8) found = 1;
        }
        if (!found) return 0;
    }
    return 1;
}

static int32_t aim_wfn_regional_build_owner_sing_directions(
    const aim_basin_field *field, const double *attr_xyz, int32_t nattr, double **sing_out,
    int32_t *n_sing_out, double prefer_out[3])
{
    if (!field || !attr_xyz || nattr <= 0 || !sing_out || !n_sing_out || !prefer_out) return AIM_ERR_ARG;
    *sing_out = NULL;
    *n_sing_out = 0;
    prefer_out[0] = prefer_out[1] = prefer_out[2] = 0.0;
    if ((size_t)nattr > SIZE_MAX / (3u * sizeof(double)) || (size_t)nattr > SIZE_MAX / sizeof(double))
        return AIM_ERR_RANGE;
    double *sing = (double *)malloc(3u * (size_t)nattr * sizeof(*sing));
    double *dist2 = (double *)malloc((size_t)nattr * sizeof(*dist2));
    if (!sing || !dist2) { free(sing); free(dist2); return AIM_ERR_NOMEM; }
    int32_t n_sing = 0;
    for (int32_t owner = 0; owner < nattr; ++owner) {
        if (owner == field->target) continue;
        double v[3], r2 = 0.0;
        for (int32_t q = 0; q < 3; ++q) {
            v[q] = attr_xyz[3u * (size_t)owner + (size_t)q] - field->origin[q];
            r2 += v[q] * v[q];
        }
        if (!(r2 > 1e-20) || !isfinite(r2)) continue;
        const double r = sqrt(r2);
        int32_t at = n_sing;
        while (at > 0 && dist2[at - 1] > r2) {
            dist2[at] = dist2[at - 1];
            memcpy(&sing[3u * (size_t)at], &sing[3u * (size_t)(at - 1)], 3u * sizeof(double));
            --at;
        }
        dist2[at] = r2;
        for (int32_t q = 0; q < 3; ++q) sing[3u * (size_t)at + (size_t)q] = v[q] / r;
        ++n_sing;
    }
    if (n_sing > 0) memcpy(prefer_out, sing, 3u * sizeof(double));
    free(dist2);
    *sing_out = sing;
    *n_sing_out = n_sing;
    return AIM_OK;
}

static int32_t aim_wfn_regional_prepare_owner_plan_raw(
    const aim_sym_group *group, const aim_basin_field *field, const aim_wfn_regional_sampler *sampler,
    const double *attr_xyz, const int32_t *owner_to_row, int32_t n_rows, int32_t *fold_out,
    int32_t *action_count_out, int32_t **permutation_out, double **rotation_out, double frame_out[9])
{
    if (!fold_out || !action_count_out || !permutation_out || !rotation_out || !frame_out) return AIM_ERR_ARG;
    *fold_out = 0;
    *action_count_out = 0;
    *permutation_out = NULL;
    *rotation_out = NULL;
    memset(frame_out, 0, 9u * sizeof(*frame_out));
    int32_t fallback_fold = 0;
    int32_t *fallback_permutation = NULL;
    double *fallback_rotation = NULL;
    double fallback_frame[9] = {0.0};
    int32_t status = aim_wfn_regional_prepare_owner_fold(
        group, field, sampler, attr_xyz, owner_to_row, n_rows, &fallback_fold,
        &fallback_permutation, &fallback_rotation, fallback_frame);
    if (status != AIM_OK) return status;
    if (!group || group->n_ops < 2 || !group->ops) {
        *fold_out = fallback_fold;
        *action_count_out = fallback_fold;
        *permutation_out = fallback_permutation;
        *rotation_out = fallback_rotation;
        memcpy(frame_out, fallback_frame, 9u * sizeof(*frame_out));
        return AIM_OK;
    }

    aim_sym_site_wedge wedge = {0};
    status = aim_sym_build_site_wedge(group, -1, field->origin, &wedge);
    if (status != AIM_OK || wedge.n_stab_ops <= 0 || wedge.n_stab_ops > AIM_FLOW_WEDGE_MAX_OPS ||
        !wedge.stab_op_indices) {
        aim_sym_site_wedge_free(&wedge);
        if (status == AIM_ERR_NOMEM) {
            free(fallback_permutation);
            free(fallback_rotation);
            return status;
        }
        *fold_out = fallback_fold;
        *action_count_out = fallback_fold;
        *permutation_out = fallback_permutation;
        *rotation_out = fallback_rotation;
        memcpy(frame_out, fallback_frame, 9u * sizeof(*frame_out));
        return AIM_OK;
    }
    const int32_t full_action_count = wedge.n_stab_ops;
    int32_t *full_permutation = NULL;
    double *full_rotation = NULL;
    const int32_t full_status = aim_wfn_regional_build_owner_action_table(
        group, field, sampler, attr_xyz, owner_to_row, n_rows, wedge.stab_op_indices, wedge.n_stab_ops,
        &full_permutation, &full_rotation);
    if (full_status != AIM_OK ||
        !aim_wfn_regional_action_contains_rotations(full_rotation, wedge.n_stab_ops, fallback_rotation, fallback_fold)) {
        free(full_permutation);
        free(full_rotation);
        aim_sym_site_wedge_free(&wedge);
        if (full_status == AIM_ERR_NOMEM) {
            free(fallback_permutation); free(fallback_rotation);
            return full_status;
        }
        *fold_out = fallback_fold;
        *action_count_out = fallback_fold;
        *permutation_out = fallback_permutation;
        *rotation_out = fallback_rotation;
        memcpy(frame_out, fallback_frame, 9u * sizeof(*frame_out));
        return AIM_OK;
    }

    int32_t selected_fold = fallback_fold;
    double selected_frame[9];
    memcpy(selected_frame, fallback_frame, sizeof(selected_frame));
    double *sing = NULL;
    int32_t n_sing = 0;
    double prefer[3] = {0.0, 0.0, 0.0};
    status = aim_wfn_regional_build_owner_sing_directions(field, attr_xyz, sampler->n_owner_attrs, &sing, &n_sing, prefer);
    if (status == AIM_OK) {
        aim_flow_sector sector;
        status = aim_flow_sector_build(group, wedge.stab_op_indices, wedge.n_stab_ops,
                                       field->origin, n_sing > 0 ? prefer : NULL, sing, n_sing, &sector);
        int32_t phi_fold = 0;
        if (status == AIM_OK && sector.fold >= fallback_fold && sector.n_ops == sector.fold &&
            sector.fold > 0 && sector.fold <= wedge.n_stab_ops &&
            wedge.n_stab_ops % sector.fold == 0 &&
            aim_flow_sector_phi_only_fold(&sector, &phi_fold) == AIM_OK && phi_fold == sector.fold &&
            aim_wfn_regional_action_contains_rotations(full_rotation, wedge.n_stab_ops, sector.ops, sector.n_ops)) {
            int subset_ok = 1;
            for (int32_t op = 0; op < sector.n_ops; ++op) {
                const int32_t pos = sector.stab_pos[op];
                if (pos < 0 || pos >= wedge.n_stab_ops) { subset_ok = 0; break; }
                double defect = 0.0;
                for (int32_t q = 0; q < 9; ++q)
                    defect = fmax(defect, fabs(sector.ops[9u * (size_t)op + (size_t)q] -
                                               full_rotation[9u * (size_t)pos + (size_t)q]));
                if (defect > 2e-8) { subset_ok = 0; break; }
            }
            if (subset_ok) {
                selected_fold = phi_fold;
                memcpy(selected_frame, sector.frame, sizeof(selected_frame));
            }
        }
    }
    free(sing);
    aim_sym_site_wedge_free(&wedge);
    if (status == AIM_ERR_NOMEM) {
        free(full_permutation); free(full_rotation);
        free(fallback_permutation); free(fallback_rotation);
        return status;
    }
    free(fallback_permutation);
    free(fallback_rotation);
    if (selected_fold <= 0 || full_action_count % selected_fold != 0) {
        free(full_permutation);
        free(full_rotation);
        return AIM_ERR_CONVERGE;
    }
    *fold_out = selected_fold;
    *action_count_out = full_action_count;
    *permutation_out = full_permutation;
    *rotation_out = full_rotation;
    memcpy(frame_out, selected_frame, 9u * sizeof(*frame_out));
    return AIM_OK;
}

/* The wedge of a fold is cut in the azimuth of a right-handed ray frame (the cubature refuses any other). A site of high
 * symmetry (the centre of a tetrahedron, whose sector is bounded by two mirror planes) can hand back a left-handed frame, which
 * ended a run in a bare AIM_ERR_ARG; it is now a named refusal. */
static int32_t aim_wfn_regional_prepare_owner_plan(
    const aim_sym_group *group, const aim_basin_field *field, const aim_wfn_regional_sampler *sampler,
    const double *attr_xyz, const int32_t *owner_to_row, int32_t n_rows, int32_t *fold_out,
    int32_t *action_count_out, int32_t **permutation_out, double **rotation_out, double frame_out[9])
{
    const int32_t status = aim_wfn_regional_prepare_owner_plan_raw(
        group, field, sampler, attr_xyz, owner_to_row, n_rows, fold_out, action_count_out, permutation_out, rotation_out,
        frame_out);
    if (status != AIM_OK || !fold_out || !frame_out) return status;
    const double *f = frame_out;
    const double det = f[0] * (f[4] * f[8] - f[5] * f[7]) - f[1] * (f[3] * f[8] - f[5] * f[6]) +
                       f[2] * (f[3] * f[7] - f[4] * f[6]);
    if (*fold_out > 1 && !(fabs(det - 1.0) <= 1e-10)) {
        /* A full-sphere run (fold 1) is correct but takes hours at such a site (the shared origin of the tetrahedron at
         * edge 1.3 bohr was still tracing its owners after ten minutes on four workers), so it is not attempted: the
         * request is refused by name and the caller keeps the populations. */
        free(*permutation_out);
        free(*rotation_out);
        *permutation_out = NULL;
        *rotation_out = NULL;
        aim_error_detail_set("left-handed wedge frame at the shared attractor origin (det %.3f, fold %d)", det, (int)*fold_out);
        return AIM_ERR_UNSUPPORTED;
    }
    return AIM_OK;
}

static int32_t aim_wfn_regional_shared_origin_attr(
    const aim_sym_group *group, const double *attr_xyz, int32_t nattr)
{
    if (!group || group->n_ops < 2 || !group->ops || !aim_all_finite(group->com, 3) ||
        !attr_xyz || nattr <= 0) return -1;
    const double tolerance = group->site_tol > 0.0 ? group->site_tol : fmax(1e-6, 10.0 * group->geom_tol);
    const double tolerance2 = tolerance * tolerance;
    int32_t center_attr = -1;
    double best2 = tolerance2;
    for (int32_t owner = 0; owner < nattr; ++owner) {
        double r2 = 0.0;
        for (int32_t q = 0; q < 3; ++q) {
            const double d = attr_xyz[3u * (size_t)owner + (size_t)q] - group->com[q];
            r2 += d * d;
        }
        if (isfinite(r2) && r2 <= best2) {
            if (r2 < best2 || center_attr < 0) {
                best2 = r2;
                center_attr = owner;
            }
        }
    }
    if (center_attr < 0) return -1;
    aim_sym_site_wedge wedge = {0};
    const int32_t status = aim_sym_build_site_wedge(group, -1, &attr_xyz[3u * (size_t)center_attr], &wedge);
    const int32_t fold = status == AIM_OK ? wedge.n_fold_phi : 0;
    aim_sym_site_wedge_free(&wedge);
    return fold > 1 && fold <= AIM_FLOW_WEDGE_MAX_OPS ? center_attr : -1;
}

static int32_t aim_wfn_regional_robust_owner_origin(const aim_basin_field *field)
{
    if (!field || field->n_attr <= 0 || !field->attr_cap) return -1;
    /* Choose the actual maximum with the largest already verified capture ball. Each strict ray independently
     * verifies that its r=0 endpoint belongs to this owner before integrating any radial nodes. */
    int32_t best_owner = -1;
    double best_cap = 0.0;
    for (int32_t owner = 0; owner < field->n_attr; ++owner) {
        const double cap = field->attr_cap[owner];
        if (isfinite(cap) && cap > best_cap) {
            best_cap = cap;
            best_owner = owner;
        }
    }
    return best_cap > 0.0 ? best_owner : -1;
}

static int aim_wfn_regional_non_bijective_nuclear_attractors(
    int32_t nat, int32_t nattr, const int32_t *primary_nucleus)
{
    if (nat <= 0 || nattr <= 0 || !primary_nucleus || nattr != nat) return 1;
    for (int32_t atom = 0; atom < nat; ++atom) {
        int32_t count = 0;
        for (int32_t owner = 0; owner < nattr; ++owner) {
            if (primary_nucleus[owner] == atom) ++count;
            else if (primary_nucleus[owner] < -1 || primary_nucleus[owner] >= nat) return 1;
        }
        if (count != 1) return 1;
    }
    for (int32_t owner = 0; owner < nattr; ++owner) if (primary_nucleus[owner] < 0) return 1;
    return 0;
}

static int32_t aim_wfn_regional_prepare_owner_dipole_projectors(
    const int32_t *owner_to_row, int32_t nattr, int32_t n_rows, int32_t n_action,
    const int32_t *owner_permutation, const double *owner_rotation, double **projector_out)
{
    if (!owner_to_row || nattr <= 0 || n_rows <= 0 || n_action <= 0 || !owner_permutation || !owner_rotation ||
        !projector_out) return AIM_ERR_ARG;
    *projector_out = NULL;
    if ((size_t)n_rows > SIZE_MAX / (9u * sizeof(double)) ||
        (size_t)n_rows > SIZE_MAX / sizeof(int32_t) ||
        (size_t)nattr > SIZE_MAX / sizeof(uint8_t) ||
        (size_t)n_action > SIZE_MAX / (size_t)nattr ||
        (size_t)n_action * (size_t)nattr > SIZE_MAX / sizeof(int32_t) ||
        (size_t)n_action > SIZE_MAX / (9u * sizeof(double))) return AIM_ERR_RANGE;
    double *projectors = (double *)calloc((size_t)n_rows * 9u, sizeof(*projectors));
    int32_t *counts = (int32_t *)calloc((size_t)n_rows, sizeof(*counts));
    uint8_t *seen_rows = (uint8_t *)malloc((size_t)n_rows * sizeof(*seen_rows));
    if (!projectors || !counts || !seen_rows) {
        free(projectors); free(counts); free(seen_rows);
        return AIM_ERR_NOMEM;
    }
    int32_t certified = 1;
    for (int32_t op = 0; op < n_action && certified; ++op) {
        memset(seen_rows, 0, (size_t)n_rows * sizeof(*seen_rows));
        for (int32_t owner = 0; owner < nattr; ++owner) {
            const int32_t image_owner = owner_permutation[(size_t)op * (size_t)nattr + (size_t)owner];
            if (image_owner < 0 || image_owner >= nattr) { certified = 0; break; }
            const int32_t row = owner_to_row[owner], image_row = owner_to_row[image_owner];
            if (row < 0 || row >= n_rows || image_row < 0 || image_row >= n_rows) { certified = 0; break; }
            if (image_row == row && !seen_rows[row]) {
                if (counts[row] == INT32_MAX) { certified = 0; break; }
                for (int32_t q = 0; q < 9; ++q)
                    projectors[9u * (size_t)row + (size_t)q] += owner_rotation[9u * (size_t)op + (size_t)q];
                ++counts[row];
                seen_rows[row] = 1;
            }
        }
    }
    free(seen_rows);
    if (!certified) { free(counts); free(projectors); return AIM_ERR_CONVERGE; }
    for (int32_t row = 0; row < n_rows; ++row) {
        int32_t active = 0;
        for (int32_t owner = 0; owner < nattr; ++owner) if (owner_to_row[owner] == row) active = 1;
        if (!active) {
            projectors[9u * (size_t)row] = 1.0;
            projectors[9u * (size_t)row + 4u] = 1.0;
            projectors[9u * (size_t)row + 8u] = 1.0;
            continue;
        }
        if (counts[row] <= 0) { free(counts); free(projectors); return AIM_ERR_CONVERGE; }
        double *projector = &projectors[9u * (size_t)row];
        for (int32_t q = 0; q < 9; ++q) projector[q] /= (double)counts[row];
        for (int32_t a = 0; a < 3; ++a) {
            for (int32_t b = 0; b < 3; ++b) {
                double square = 0.0;
                for (int32_t q = 0; q < 3; ++q) square += projector[3 * a + q] * projector[3 * q + b];
                if (!isfinite(projector[3 * a + b]) ||
                    fabs(projector[3 * a + b] - projector[3 * b + a]) > 2e-8 ||
                    fabs(square - projector[3 * a + b]) > 2e-8) {
                    free(counts); free(projectors);
                    return AIM_ERR_CONVERGE;
                }
            }
        }
    }
    free(counts);
    *projector_out = projectors;
    return AIM_OK;
}

static int32_t aim_wfn_regional_add_count(int64_t *total, int64_t value)
{
    if (!total || *total < 0 || value < 0 || value > INT64_MAX - *total) return AIM_ERR_RANGE;
    *total += value;
    return AIM_OK;
}

static int32_t aim_wfn_regional_add_work(aim_ray_work *total, const aim_ray_work *part)
{
    if (!total || !part ||
        aim_wfn_regional_add_count(&total->n_integrated_ray_calls, part->n_integrated_ray_calls) != AIM_OK ||
        aim_wfn_regional_add_count(&total->n_signature_ray_calls, part->n_signature_ray_calls) != AIM_OK ||
        aim_wfn_regional_add_count(&total->n_radial_owner_calls, part->n_radial_owner_calls) != AIM_OK ||
        aim_wfn_regional_add_count(&total->n_radial_owner_failures, part->n_radial_owner_failures) != AIM_OK ||
        aim_wfn_regional_add_count(&total->n_channel_point_samples, part->n_channel_point_samples) != AIM_OK ||
        aim_wfn_regional_add_count(&total->n_density_evaluations, part->n_density_evaluations) != AIM_OK ||
        aim_wfn_regional_add_count(&total->n_bie_evaluations, part->n_bie_evaluations) != AIM_OK) return AIM_ERR_RANGE;
    for (int32_t stage = 0; stage < AIM_RAY_PROBE_STAGE_COUNT; ++stage) {
        if (aim_wfn_regional_add_count(&total->n_owner_probe_calls[stage], part->n_owner_probe_calls[stage]) != AIM_OK ||
            aim_wfn_regional_add_count(&total->n_owner_probe_failures[stage],
                                       part->n_owner_probe_failures[stage]) != AIM_OK ||
            aim_wfn_regional_add_count(&total->n_integrated_owner_probe_calls[stage],
                                       part->n_integrated_owner_probe_calls[stage]) != AIM_OK ||
            aim_wfn_regional_add_count(&total->n_integrated_owner_probe_failures[stage],
                                       part->n_integrated_owner_probe_failures[stage]) != AIM_OK ||
            aim_wfn_regional_add_count(&total->n_signature_owner_probe_calls[stage],
                                       part->n_signature_owner_probe_calls[stage]) != AIM_OK ||
            aim_wfn_regional_add_count(&total->n_signature_owner_probe_failures[stage],
                                       part->n_signature_owner_probe_failures[stage]) != AIM_OK) return AIM_ERR_RANGE;
    }
    return AIM_OK;
}

static int32_t aim_wfn_regional_integrate_shared_owners(
    aim_ctx *ctx, const aim_wfn *wfn, const aim_sym_group *symmetry,
    const aim_basin_field *base_field, const double *attr_xyz, const int32_t *row_of_attr,
    const int32_t *primary_nucleus, int32_t nattr, int32_t n_rows, int32_t origin_owner,
    double region_tol_N, double region_tol_E, int64_t max_rays,
    aim_atom_result *atoms_out, aim_basin_report *reports_out, aim_basin_error *errors_out,
    double *radial_error_E_out, double *angular_error_E_out,
    double *theta_population_error_by_row, double *phi_population_error_by_row,
    aim_ray_accum *diagnostics_out, double *sum_population_out, double *sum_energy_out,
    double *sum_population_error_out, double *sum_energy_error_out, int32_t *n_basins_out)
{
    if (!wfn || !base_field || !attr_xyz || !row_of_attr || !primary_nucleus ||
        nattr <= 0 || n_rows <= 0 || origin_owner < 0 || origin_owner >= nattr ||
        !(region_tol_N > 0.0) || !isfinite(region_tol_N) || !(region_tol_E > 0.0) || !isfinite(region_tol_E) ||
        max_rays < 0 || !atoms_out || !errors_out || !radial_error_E_out || !angular_error_E_out ||
        !theta_population_error_by_row || !phi_population_error_by_row || !diagnostics_out ||
        !sum_population_out || !sum_energy_out || !sum_population_error_out || !sum_energy_error_out ||
        !n_basins_out) return AIM_ERR_ARG;
    const int32_t cost_profile_mode = aim_wfn_regional_cost_profile_requested;

    aim_basin_field field = *base_field;
    field.target = origin_owner;
    memcpy(field.origin, attr_xyz + 3u * (size_t)origin_owner, sizeof(field.origin));
    field.origin_Z = primary_nucleus[origin_owner] >= 0 ? wfn->atomic_Z[primary_nucleus[origin_owner]] : 0.0;
    field.compute_bie = 0;

    aim_wfn_regional_sampler sampler = {0};
    sampler.wfn = wfn;
    sampler.rows = atoms_out;
    sampler.n_scratch = base_field->n_scratch > 0 ? base_field->n_scratch : 1;
    sampler.owner_to_row = row_of_attr;
    sampler.n_owner_attrs = nattr;
    sampler.n_output_rows = n_rows;
    sampler.owner_origin_atom = primary_nucleus[origin_owner];

    int32_t fold = 0;
    int32_t action_count = 0;
    int32_t *owner_permutation = NULL;
    double *owner_rotation = NULL;
    double frame[9] = {0.0};
    int32_t status = aim_wfn_regional_prepare_owner_plan(
        symmetry, &field, &sampler, attr_xyz, row_of_attr, n_rows,
        &fold, &action_count, &owner_permutation, &owner_rotation, frame);
    if (status != AIM_OK) return status;
    if (fold < 1 || action_count < fold || action_count % fold != 0 || !owner_permutation || !owner_rotation) {
        free(owner_permutation);
        free(owner_rotation);
        return AIM_ERR_CONVERGE;
    }
    double *owner_dipole_projector = NULL;
    status = aim_wfn_regional_prepare_owner_dipole_projectors(
        row_of_attr, nattr, n_rows, action_count, owner_permutation, owner_rotation, &owner_dipole_projector);
    if (status != AIM_OK) {
        free(owner_permutation);
        free(owner_rotation);
        return status;
    }
    sampler.owner_fold = fold;
    sampler.owner_action_count = action_count;
    sampler.owner_action_scale = (double)fold / (double)action_count;
    sampler.owner_permutation = owner_permutation;
    sampler.owner_rotation = owner_rotation;
    sampler.owner_dipole_projector = owner_dipole_projector;
    if (cost_profile_mode != 0) {
        fprintf(stderr,
                "shared-owner progress plan: origin=%d sector_fold=%d certified_owner_ops=%d cosets=%d row_scale=%.17g\n",
                (int)origin_owner, (int)fold, (int)action_count, (int)(action_count / fold), sampler.owner_action_scale);
        for (int32_t row = 0; row < n_rows; ++row) {
            int32_t stabilizer_ops = 0;
            for (int32_t op = 0; op < action_count; ++op) {
                int fixes_row = 0;
                for (int32_t owner = 0; owner < nattr && !fixes_row; ++owner) {
                    const int32_t image_owner = owner_permutation[(size_t)op * (size_t)nattr + (size_t)owner];
                    fixes_row = row_of_attr[owner] == row && row_of_attr[image_owner] == row;
                }
                if (fixes_row) ++stabilizer_ops;
            }
            const double *projector = &owner_dipole_projector[9u * (size_t)row];
            fprintf(stderr,
                    "shared-owner progress row=%d stabilizer_ops=%d polar_projector="
                    "(%.6g,%.6g,%.6g;%.6g,%.6g,%.6g;%.6g,%.6g,%.6g)\n",
                    (int)row, (int)stabilizer_ops, projector[0], projector[1], projector[2],
                    projector[3], projector[4], projector[5], projector[6], projector[7], projector[8]);
        }
        fflush(stderr);
    }

    aim_basin_channel_field channels = {0};
    channels.shared = &sampler;
    channels.workspace_create = aim_wfn_regional_workspace_create;
    channels.workspace_destroy = aim_wfn_regional_workspace_destroy;
    channels.workspace_work = aim_wfn_regional_workspace_work;
    channels.sample_owner = aim_wfn_regional_sample_owner;
    channels.phi_fold = fold;
    channels.symmetry_certified = 1;
    channels.channels_invariant = 0; /* the callback expands each image into its mapped row */
    channels.diagnostic_group_width = cost_profile_mode == 3 ? AIM_WFN_OWNER_CHANNELS : 0;
    memcpy(channels.ray_frame, frame, sizeof(frame));
    field.channels = &channels;

    double full_extent = 1.0;
    for (int32_t r = 0; r < n_rows; ++r) {
        for (int32_t a = 0; a < wfn->n_atoms; ++a) {
            double r2 = 0.0;
            for (int32_t q = 0; q < 3; ++q) {
                const double d = atoms_out[r].center[q] - wfn->atom_xyz[3u * (size_t)a + (size_t)q];
                r2 += d * d;
            }
            if (!isfinite(r2) || r2 < 0.0) {
                free(owner_dipole_projector);
                free(owner_permutation);
                free(owner_rotation);
                return AIM_ERR_RANGE;
            }
            full_extent = fmax(full_extent, sqrt(r2));
        }
    }
    const double dipole_tolerance = fmax(1e-12, region_tol_N * full_extent);
    const int32_t max_rows_per_batch = AIM_BASIN_MAX_CHANNELS / AIM_WFN_OWNER_CHANNELS;
    if (max_rows_per_batch <= 0) {
        free(owner_dipole_projector);
        free(owner_permutation);
        free(owner_rotation);
        return AIM_ERR_RANGE;
    }
    double sum_population = 0.0, sum_energy = 0.0;
    double sum_population_error = 0.0, sum_energy_error = 0.0;
    int32_t all_converged = 1;
    int32_t worst_row = -1, worst_channel = -1;
    double worst_ratio = -1.0;
    int64_t total_rays = 0, total_points = 0;
    static const char *const channel_names[AIM_WFN_OWNER_CHANNELS] = {
        "population", "volume", "G", "K", "V_BIE", "dipole_x", "dipole_y", "dipole_z"
    };

    for (int32_t batch_start = 0; batch_start < n_rows;) {
        const int32_t remaining = n_rows - batch_start;
        const int32_t batch_rows = remaining < max_rows_per_batch ? remaining : max_rows_per_batch;
        const int32_t n_channels = batch_rows * AIM_WFN_OWNER_CHANNELS;
        sampler.owner_batch_start = batch_start;
        sampler.owner_batch_rows = batch_rows;
        channels.n_channels = n_channels;

        aim_ray_tol tolerance = {0};
        tolerance.N = region_tol_N * (double)batch_rows;
        tolerance.L = region_tol_E;
        tolerance.E = region_tol_E * (double)batch_rows;
        tolerance.n_channels = n_channels;
        for (int32_t local_row = 0; local_row < batch_rows; ++local_row) {
            const int32_t off = local_row * AIM_WFN_OWNER_CHANNELS;
            tolerance.channel_abs[off + AIM_WFN_OWNER_N] = region_tol_N;
            /* Volume is retained as a finite raw diagnostic, matching the existing route's ungated volume field. */
            tolerance.channel_abs[off + AIM_WFN_OWNER_VOLUME] = DBL_MAX / 16.0;
            tolerance.channel_abs[off + AIM_WFN_OWNER_G] = 0.5 * region_tol_E;
            tolerance.channel_abs[off + AIM_WFN_OWNER_K] = region_tol_E;
            tolerance.channel_abs[off + AIM_WFN_OWNER_V_BIE] = 0.5 * region_tol_E;
            for (int32_t q = 0; q < 3; ++q)
                tolerance.channel_abs[off + AIM_WFN_OWNER_DIPOLE_X + q] = dipole_tolerance;
        }

        if (cost_profile_mode == 1 || cost_profile_mode == 2) {
            aim_wfn_regional_cost_profile_requested = 0;
            double direction[3], norm = 0.0;
            for (int32_t q = 0; q < 3; ++q) {
                direction[q] = frame[q] + 0.371 * frame[3 + q] + 0.211 * frame[6 + q];
                norm += direction[q] * direction[q];
            }
            if (!(norm > 0.0) || !isfinite(norm)) {
                free(owner_dipole_projector);
                free(owner_permutation);
                free(owner_rotation);
                return AIM_ERR_RANGE;
            }
            norm = sqrt(norm);
            for (int32_t q = 0; q < 3; ++q) direction[q] /= norm;
            aim_ray_accum profile = {0};
            aim_basin_report profile_report = {0};
            const double phi = 0.371 * (2.0 * AIM_PI / (double)fold);
            const int32_t profile_status = cost_profile_mode == 1
                ? aim_basin_ray(&field, &tolerance, direction, &profile)
                : aim_basin_cubature_profile_meridian(&field, &tolerance, phi, &profile, &profile_report);
            double row_sum = 0.0;
            char row_summary[384] = {0};
            size_t row_used = 0;
            for (int32_t local_row = 0; local_row < batch_rows; ++local_row) {
                const int32_t off = local_row * AIM_WFN_OWNER_CHANNELS;
                const double value = profile.channel[off + AIM_WFN_OWNER_N];
                row_sum += value;
                const int nwrite = snprintf(row_summary + row_used, sizeof(row_summary) - row_used,
                                            "%s%d:%.6g(%.2g/%.2g)", local_row ? "," : "",
                                            (int)(batch_start + local_row), value,
                                            profile.err_channel[off + AIM_WFN_OWNER_N],
                                            profile.angular_error_channel[off + AIM_WFN_OWNER_N]);
                if (nwrite < 0 || (size_t)nwrite >= sizeof(row_summary) - row_used) {
                    row_summary[sizeof(row_summary) - 1] = '\0';
                    break;
                }
                row_used += (size_t)nwrite;
            }
            int64_t signature_failures = 0, integrated_failures = 0;
            int64_t signature_coarse = profile.work.n_signature_owner_probe_calls[AIM_RAY_PROBE_COARSE];
            int64_t signature_search_settle = profile.work.n_signature_owner_probe_calls[AIM_RAY_PROBE_SEARCH] +
                                               profile.work.n_signature_owner_probe_calls[AIM_RAY_PROBE_SETTLE];
            int64_t signature_complement = profile.work.n_signature_owner_probe_calls[AIM_RAY_PROBE_COMPLEMENT];
            int64_t integrated_coarse = profile.work.n_integrated_owner_probe_calls[AIM_RAY_PROBE_COARSE];
            int64_t integrated_search_settle = profile.work.n_integrated_owner_probe_calls[AIM_RAY_PROBE_SEARCH] +
                                               profile.work.n_integrated_owner_probe_calls[AIM_RAY_PROBE_SETTLE];
            int64_t integrated_complement = profile.work.n_integrated_owner_probe_calls[AIM_RAY_PROBE_COMPLEMENT];
            for (int32_t stage = 0; stage < AIM_RAY_PROBE_STAGE_COUNT; ++stage) {
                signature_failures += profile.work.n_signature_owner_probe_failures[stage];
                integrated_failures += profile.work.n_integrated_owner_probe_failures[stage];
            }
            char probe_summary[128] = {0};
            (void)snprintf(
                probe_summary, sizeof(probe_summary),
                "s%lld,%lld,%lld/i%lld,%lld,%lld/f%lld,%lld",
                (long long)signature_coarse, (long long)signature_search_settle, (long long)signature_complement,
                (long long)integrated_coarse, (long long)integrated_search_settle, (long long)integrated_complement,
                (long long)signature_failures, (long long)integrated_failures);
            aim_error_detail_set(
                "shared-owner %s cost profile (not a basin integral): origin=%d fold=%d rows=%d status=%d "
                "d=(%.3g,%.3g,%.3g) phi=%.3g rowN=[%s] %sN=%.9g delta=%.3g rN=%.2g tN=%.2g "
                "rays=%lld[%lld,%lld] points=%lld unres=%lld/%lld missing=%lld stationary=%lld "
                "work=[probe=%s owner=%lld/%lld sample=%lld rho=%lld bie=%lld]",
                cost_profile_mode == 1 ? "one-ray" : "one-meridian",
                (int)origin_owner, (int)fold, (int)batch_rows, (int)profile_status,
                direction[0], direction[1], direction[2], phi, row_summary,
                cost_profile_mode == 1 ? "ray" : "line", profile.N, row_sum - profile.N,
                profile.err_N, profile_report.angular_error_N,
                (long long)profile_report.n_rays, (long long)profile.work.n_signature_ray_calls,
                (long long)profile.work.n_integrated_ray_calls, (long long)profile_report.n_points,
                (long long)profile.n_unresolved_nodes, (long long)profile.n_unresolved_rays,
                (long long)profile.n_unlisted_max_nodes, (long long)profile.n_stationary_boundary_nodes,
                probe_summary,
                (long long)profile.work.n_radial_owner_calls, (long long)profile.work.n_radial_owner_failures,
                (long long)profile.work.n_channel_point_samples, (long long)profile.work.n_density_evaluations,
                (long long)profile.work.n_bie_evaluations);
            free(owner_dipole_projector);
            free(owner_permutation);
            free(owner_rotation);
            return AIM_ERR_CONVERGE;
        }

        aim_ray_accum total = {0};
        total.n_channels = n_channels;
        aim_basin_report report = {0};
        const int32_t call_status = aim_basin_integrate(ctx, wfn, &field, NULL, 0.0, &tolerance,
                                                         max_rays, NULL, &total, &report);
        if (call_status != AIM_OK && call_status != AIM_ERR_CONVERGE) {
            char detail[384] = {0};
            (void)snprintf(detail, sizeof(detail), "%.*s", (int)(sizeof(detail) - 1u), aim_last_error_detail());
            aim_error_detail_set("shared-owner regional batch %d..%d failed with status %d: %s",
                                 (int)batch_start, (int)(batch_start + batch_rows - 1),
                                 (int)call_status, detail);
            status = call_status;
            break;
        }
        int32_t batch_converged = call_status == AIM_OK && report.converged && total.n_channels == n_channels &&
            total.n_unresolved_nodes == 0 && total.n_unresolved_rays == 0 &&
            total.n_unresolved_signature_rays == 0 && total.n_unlisted_max_nodes == 0 &&
            total.n_coordinate_limit_events == 0 && total.n_surface_break_limits == 0;
        if (total.n_channels != n_channels || report.n_points < 0 || report.n_rays < 0 ||
            report.n_unconverged_panels < 0 || !isfinite(total.N) || !aim_all_finite(total.channel, n_channels) ||
            !aim_all_finite(total.err_channel, n_channels) || !aim_all_finite(total.angular_error_channel, n_channels)) {
            char detail[384] = {0};
            (void)snprintf(detail, sizeof(detail), "%.*s", (int)(sizeof(detail) - 1u), aim_last_error_detail());
            aim_error_detail_set("shared-owner regional batch %d..%d returned no finite channel estimate: %s",
                                 (int)batch_start, (int)(batch_start + batch_rows - 1), detail);
            status = AIM_ERR_CONVERGE;
            all_converged = 0;
            break;
        }

        if (aim_wfn_regional_add_count(&diagnostics_out->n_complement_probe_checks,
                                       total.n_complement_probe_checks) != AIM_OK ||
            aim_wfn_regional_add_count(&diagnostics_out->n_complement_pockets,
                                       total.n_complement_pockets) != AIM_OK ||
            aim_wfn_regional_add_count(&diagnostics_out->n_meridian_signature_checks,
                                       total.n_meridian_signature_checks) != AIM_OK ||
            aim_wfn_regional_add_count(&diagnostics_out->n_meridian_hidden_changes,
                                       total.n_meridian_hidden_changes) != AIM_OK ||
            aim_wfn_regional_add_count(&diagnostics_out->n_unresolved_signature_rays,
                                       total.n_unresolved_signature_rays) != AIM_OK ||
            aim_wfn_regional_add_count(&diagnostics_out->n_stationary_boundary_nodes,
                                       total.n_stationary_boundary_nodes) != AIM_OK ||
            aim_wfn_regional_add_count(&diagnostics_out->n_unresolved_nodes, total.n_unresolved_nodes) != AIM_OK ||
            aim_wfn_regional_add_count(&diagnostics_out->n_unresolved_rays, total.n_unresolved_rays) != AIM_OK ||
            aim_wfn_regional_add_count(&diagnostics_out->n_unresolved_probe_evaluations,
                                       total.n_unresolved_probe_evaluations) != AIM_OK ||
            aim_wfn_regional_add_count(&diagnostics_out->n_unlisted_max_nodes, total.n_unlisted_max_nodes) != AIM_OK ||
            aim_wfn_regional_add_count(&diagnostics_out->n_coordinate_limit_events,
                                       total.n_coordinate_limit_events) != AIM_OK ||
            aim_wfn_regional_add_count(&diagnostics_out->n_surface_break_limits,
                                       total.n_surface_break_limits) != AIM_OK ||
            aim_wfn_regional_add_count(&diagnostics_out->n_points, report.n_points) != AIM_OK ||
            aim_wfn_regional_add_count(&total_rays, report.n_rays) != AIM_OK ||
            aim_wfn_regional_add_count(&total_points, report.n_points) != AIM_OK ||
            aim_wfn_regional_add_work(&diagnostics_out->work, &total.work) != AIM_OK ||
            !isfinite(total.stationary_boundary_weight) || total.stationary_boundary_weight < 0.0 ||
            !isfinite(diagnostics_out->stationary_boundary_weight + total.stationary_boundary_weight)) {
            free(owner_dipole_projector);
            free(owner_permutation);
            free(owner_rotation);
            return AIM_ERR_RANGE;
        }
        diagnostics_out->stationary_boundary_weight += total.stationary_boundary_weight;

        for (int32_t local_row = 0; local_row < batch_rows; ++local_row) {
            const int32_t row = batch_start + local_row;
            const int32_t off = local_row * AIM_WFN_OWNER_CHANNELS;
            int32_t active_row = 0;
            for (int32_t owner = 0; owner < nattr; ++owner) {
                if (row_of_attr[owner] == row) { active_row = 1; break; }
            }
            if (!active_row) continue; /* held nuclear rows remain empty K3 rows */
            int32_t row_converged = total.n_unresolved_nodes == 0 && total.n_unresolved_rays == 0 &&
                total.n_unresolved_signature_rays == 0 && total.n_unlisted_max_nodes == 0 &&
                total.n_coordinate_limit_events == 0 && total.n_surface_break_limits == 0;
            aim_atom_result *result = &atoms_out[row];
            result->N = total.channel[off + AIM_WFN_OWNER_N];
            result->volume = total.channel[off + AIM_WFN_OWNER_VOLUME];
            result->G = total.channel[off + AIM_WFN_OWNER_G];
            result->K = total.channel[off + AIM_WFN_OWNER_K];
            result->L = result->K - result->G;
            result->V_BIE = total.channel[off + AIM_WFN_OWNER_V_BIE];
            result->E_BIE = result->G + result->V_BIE;
            for (int32_t q = 0; q < 3; ++q)
                result->dipole[q] = total.channel[off + AIM_WFN_OWNER_DIPOLE_X + q];
            result->q = result->nuclear_charge - result->N;

            const double error_N = total.err_channel[off + AIM_WFN_OWNER_N];
            const double angular_N = total.angular_error_channel[off + AIM_WFN_OWNER_N];
            const double population_error = error_N + angular_N;
            const double error_L = total.err_channel[off + AIM_WFN_OWNER_G] +
                total.err_channel[off + AIM_WFN_OWNER_K] +
                total.angular_error_channel[off + AIM_WFN_OWNER_G] +
                total.angular_error_channel[off + AIM_WFN_OWNER_K];
            theta_population_error_by_row[row] = total.theta_error_channel[off + AIM_WFN_OWNER_N];
            phi_population_error_by_row[row] = total.phi_error_channel[off + AIM_WFN_OWNER_N];
            errors_out[row].radial_error_N = error_N;
            errors_out[row].radial_error_L = total.err_channel[off + AIM_WFN_OWNER_G] +
                                             total.err_channel[off + AIM_WFN_OWNER_K];
            errors_out[row].n_points = report.n_points;
            errors_out[row].n_unconverged_panels = report.n_unconverged_panels;
            radial_error_E_out[row] = total.err_channel[off + AIM_WFN_OWNER_G] +
                                      total.err_channel[off + AIM_WFN_OWNER_V_BIE];
            angular_error_E_out[row] = total.angular_error_channel[off + AIM_WFN_OWNER_G] +
                                       total.angular_error_channel[off + AIM_WFN_OWNER_V_BIE];

            if (!isfinite(result->N) || !isfinite(result->volume) || !isfinite(result->E_BIE) ||
                !isfinite(population_error) || population_error > region_tol_N ||
                !isfinite(error_L) || error_L > region_tol_E ||
                !isfinite(radial_error_E_out[row]) || !isfinite(angular_error_E_out[row]) ||
                radial_error_E_out[row] + angular_error_E_out[row] > region_tol_E ||
                !isfinite(theta_population_error_by_row[row]) || !isfinite(phi_population_error_by_row[row])) {
                batch_converged = 0;
                row_converged = 0;
            }
            for (int32_t channel = 0; channel < AIM_WFN_OWNER_CHANNELS; ++channel) {
                const int32_t index = off + channel;
                const double error = total.err_channel[index] + total.angular_error_channel[index];
                const double ratio = isfinite(total.channel[index]) && isfinite(error)
                    ? error / tolerance.channel_abs[index] : DBL_MAX;
                if (ratio > worst_ratio) {
                    worst_ratio = ratio;
                    worst_row = row;
                    worst_channel = channel;
                }
                if (!isfinite(total.channel[index]) || !isfinite(error) ||
                    error > tolerance.channel_abs[index]) {
                    batch_converged = 0;
                    row_converged = 0;
                }
            }
            if (reports_out) {
                aim_basin_report *row_report = &reports_out[row];
                memset(row_report, 0, sizeof(*row_report));
                row_report->radial_error_N = error_N;
                row_report->radial_error_L = errors_out[row].radial_error_L;
                row_report->radial_error_E = radial_error_E_out[row];
                row_report->angular_error_N = angular_N;
                row_report->angular_error_E = angular_error_E_out[row];
                row_report->n_rays = report.n_rays;       /* common shared-owner batch work, not divided by rows */
                row_report->n_points = report.n_points;   /* common shared-owner batch work, not divided by rows */
                row_report->n_unconverged_panels = report.n_unconverged_panels;
                row_report->converged = row_converged;
            }
            sum_population += result->N;
            sum_energy += result->E_BIE;
            sum_population_error += population_error;
            sum_energy_error += radial_error_E_out[row] + angular_error_E_out[row];
            if (!isfinite(sum_population) || !isfinite(sum_energy) || !isfinite(sum_population_error) ||
                !isfinite(sum_energy_error)) {
                free(owner_dipole_projector);
                free(owner_permutation);
                free(owner_rotation);
                return AIM_ERR_RANGE;
            }
        }
        if (!batch_converged) all_converged = 0;
        batch_start += batch_rows;
    }

    *sum_population_out = sum_population;
    *sum_energy_out = sum_energy;
    *sum_population_error_out = sum_population_error;
    *sum_energy_error_out = sum_energy_error;
    *n_basins_out = n_rows;
    free(owner_dipole_projector);
    free(owner_permutation);
    free(owner_rotation);
    if (status != AIM_OK && status != AIM_ERR_CONVERGE) return status;
    if (status == AIM_ERR_CONVERGE || !all_converged) {
        if (worst_row >= 0 && worst_channel >= 0)
            aim_error_detail_set("shared-owner regional rows unresolved: fold=%d rows=%d rays=%lld points=%lld worst=%d/%s ratio=%.6g population=%.9g +/- %.6g energy=%.9g +/- %.6g hard=[nodes=%lld,rays=%lld,signature=%lld,unlisted=%lld,coordinate=%lld,breaks=%lld] probes=[radial=%lld/%lld,theta=%lld/%lld] stationary=%lld/%.3g work=[signature=%lld,integrated=%lld,owner_probe=%lld/%lld,%lld/%lld,%lld/%lld,%lld/%lld,radial_owner=%lld/%lld,samples=%lld,rho_eval=%lld,bie_eval=%lld]",
                                 (int)fold, (int)n_rows, (long long)total_rays, (long long)total_points,
                                 (int)worst_row, channel_names[worst_channel], worst_ratio,
                                 sum_population, sum_population_error, sum_energy, sum_energy_error,
                                 (long long)diagnostics_out->n_unresolved_nodes,
                                 (long long)diagnostics_out->n_unresolved_rays,
                                 (long long)diagnostics_out->n_unresolved_signature_rays,
                                 (long long)diagnostics_out->n_unlisted_max_nodes,
                                 (long long)diagnostics_out->n_coordinate_limit_events,
                                 (long long)diagnostics_out->n_surface_break_limits,
                                 (long long)diagnostics_out->n_complement_probe_checks,
                                 (long long)diagnostics_out->n_complement_pockets,
                                 (long long)diagnostics_out->n_meridian_signature_checks,
                                 (long long)diagnostics_out->n_meridian_hidden_changes,
                                 (long long)diagnostics_out->n_stationary_boundary_nodes,
                                 diagnostics_out->stationary_boundary_weight,
                                 (long long)diagnostics_out->work.n_signature_ray_calls,
                                 (long long)diagnostics_out->work.n_integrated_ray_calls,
                                 (long long)diagnostics_out->work.n_owner_probe_calls[AIM_RAY_PROBE_COARSE],
                                 (long long)diagnostics_out->work.n_owner_probe_failures[AIM_RAY_PROBE_COARSE],
                                 (long long)diagnostics_out->work.n_owner_probe_calls[AIM_RAY_PROBE_SEARCH],
                                 (long long)diagnostics_out->work.n_owner_probe_failures[AIM_RAY_PROBE_SEARCH],
                                 (long long)diagnostics_out->work.n_owner_probe_calls[AIM_RAY_PROBE_SETTLE],
                                 (long long)diagnostics_out->work.n_owner_probe_failures[AIM_RAY_PROBE_SETTLE],
                                 (long long)diagnostics_out->work.n_owner_probe_calls[AIM_RAY_PROBE_COMPLEMENT],
                                 (long long)diagnostics_out->work.n_owner_probe_failures[AIM_RAY_PROBE_COMPLEMENT],
                                 (long long)diagnostics_out->work.n_radial_owner_calls,
                                 (long long)diagnostics_out->work.n_radial_owner_failures,
                                 (long long)diagnostics_out->work.n_channel_point_samples,
                                 (long long)diagnostics_out->work.n_density_evaluations,
                                 (long long)diagnostics_out->work.n_bie_evaluations);
        return AIM_ERR_CONVERGE;
    }
    return AIM_OK;
}

/* General scalar canonical regional route. Every listed attractor gets one active basin row. Nuclear attractors are
 * placed on their nuclear row only when that nucleus actually ascends to them; other maxima get NNA rows. A held
 * nucleus remains an empty K3 row and its charge is carried by the verified owner row. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_integrate_wfn_regional_adaptive(
    aim_ctx *ctx, const aim_wfn *wfn, const aim_sym_group *symmetry,
    const aim_cp *cps, const aim_cp_search_report *search,
    double tol_N, double tol_E, int64_t max_rays, int32_t max_basins,
    int32_t tolerance_scope, aim_atom_result *atoms_out, aim_basin_report *reports_out,
    aim_basin_error *errors_out, double *radial_error_E_out,
    double *angular_error_E_out, int32_t *n_basins_out, int32_t *required_rows_out)
{
    if (n_basins_out) *n_basins_out = 0;
    if (required_rows_out) *required_rows_out = 0;
    if (!wfn || !cps || !search || !atoms_out || !errors_out || !radial_error_E_out ||
        !angular_error_E_out || !n_basins_out || wfn->n_atoms <= 0 || max_basins < 1 ||
        (tolerance_scope != AIM_WFN_REGIONAL_TOL_PER_REGION &&
         tolerance_scope != AIM_WFN_REGIONAL_TOL_TOTAL_BUDGET) ||
        !(tol_N > 0.0) || !isfinite(tol_N) || !(tol_E > 0.0) || !isfinite(tol_E) || max_rays < 0)
        return AIM_ERR_ARG;
    double *theta_population_error_by_row = NULL;
    double *phi_population_error_by_row = NULL;
    int32_t *rep = NULL;
    int32_t *rep_op = NULL;
    uint8_t *row_converged = NULL;
    aim_sym_group orb_group = {0};
    aim_sym_orbits orb = {0};
    int have_orb_group = 0;
    if (wfn->pair_unavailable || wfn->wfx_is_spinor || wfn->n_edf != 0 || wfn->xc_trunc_residual != 0.0)
        return AIM_ERR_UNSUPPORTED;
    const double use_tol_N = aim_basin_effective_population_tolerance(ctx, tol_N);
    const double use_tol_E = aim_ctx_param_f64_or(ctx, "basin.energy_tol", tol_E);
    if (!(use_tol_N > 0.0) || !isfinite(use_tol_N) || !(use_tol_E > 0.0) || !isfinite(use_tol_E))
        return AIM_ERR_ARG;
    const int32_t nattr = search->counts_nbrc[0];
    const int32_t incomplete = AIM_CPS_PH_MISMATCH | AIM_CPS_TRUNCATED | AIM_CPS_DEGENERATE_POINTS |
        AIM_CPS_LOCAL_TEST_FAILED | AIM_CPS_STILL_FINDING | AIM_CPS_DENSITY_AT_BOX |
        AIM_CPS_SOURCE_FAILED | AIM_CPS_SEPARATE_REGIONS;
    if (nattr <= 0 || nattr > search->n_written || search->n_written != search->n_found ||
        search->n_degenerate != 0 || (search->status_flags & incomplete) != 0 || search->euler != 1)
        return AIM_ERR_CONVERGE;
    if ((size_t)nattr > SIZE_MAX / (4u * sizeof(double))) return AIM_ERR_RANGE;

    double *storage = (double *)malloc((size_t)4 * (size_t)nattr * sizeof(*storage));
    if (!storage) return AIM_ERR_NOMEM;
    double *attr_xyz = storage;
    double *cap_limit = storage + 3u * (size_t)nattr;
    int32_t n_found = 0;
    for (int32_t j = 0; j < search->n_written; ++j) {
        if (cps[j].type == AIM_CP_ATTRACTOR) {
            if (n_found >= nattr || cps[j].rank != 3 || cps[j].signature != -3 ||
                !cps[j].local_test_passed || !aim_all_finite(cps[j].xyz, 3)) {
                free(storage);
                return AIM_ERR_CONVERGE;
            }
            memcpy(attr_xyz + 3u * (size_t)n_found, cps[j].xyz, 3u * sizeof(double));
            ++n_found;
        } else if (!aim_all_finite(cps[j].xyz, 3)) {
            free(storage);
            return AIM_ERR_CONVERGE;
        }
    }
    if (n_found != nattr) { free(storage); return AIM_ERR_CONVERGE; }
    for (int32_t a = 0; a < nattr; ++a) {
        double nearest_nonmaximum = DBL_MAX;
        for (int32_t j = 0; j < search->n_written; ++j) {
            if (cps[j].type == AIM_CP_ATTRACTOR) continue;
            double r2 = 0.0;
            for (int32_t q = 0; q < 3; ++q) {
                const double d = attr_xyz[3u * (size_t)a + (size_t)q] - cps[j].xyz[q];
                r2 += d * d;
            }
            if (!(r2 > 0.0) || !isfinite(r2)) { free(storage); return AIM_ERR_CONVERGE; }
            nearest_nonmaximum = fmin(nearest_nonmaximum, sqrt(r2));
        }
        cap_limit[a] = nearest_nonmaximum < DBL_MAX ? 0.1 * nearest_nonmaximum : DBL_MAX;
    }

    aim_attractor_partition partition = {0};
    int32_t status = aim_attractor_partition_prepare(wfn, nattr, attr_xyz, cap_limit, &partition);
    if (status != AIM_OK) {
        free(storage);
        aim_attractor_partition_free(&partition);
        return status;
    }
    aim_report_mirror_guards(ctx, partition.wavefunction);
    if (partition.unverified_balls != 0) {
        aim_error_detail_set("scalar regional field has %d unverified attractor capture ball(s)",
                             (int)partition.unverified_balls);
        free(storage);
        aim_attractor_partition_free(&partition);
        return AIM_ERR_CONVERGE;
    }

    const int32_t nat = wfn->n_atoms;
    int32_t *nucleus_owner = (int32_t *)malloc((size_t)nat * sizeof(*nucleus_owner));
    int32_t *row_of_attr = (int32_t *)malloc((size_t)nattr * sizeof(*row_of_attr));
    int32_t *primary_nucleus = (int32_t *)malloc((size_t)nattr * sizeof(*primary_nucleus));
    double *owner_scratch = (double *)calloc((size_t)partition.field.n_scratch, sizeof(*owner_scratch));
    if (!nucleus_owner || !row_of_attr || !primary_nucleus || !owner_scratch) {
        free(nucleus_owner); free(row_of_attr); free(primary_nucleus); free(owner_scratch);
        free(storage);
        aim_attractor_partition_free(&partition);
        return AIM_ERR_NOMEM;
    }
    for (int32_t a = 0; a < nat; ++a) {
        if (!(wfn->atomic_Z[a] > 0.0) ||
            (wfn->center_role && wfn->center_role[a] != AIM_CENTER_NUCLEUS) ||
            aim_wfn_regional_owner(&partition.field, &wfn->atom_xyz[3u * (size_t)a], owner_scratch,
                                   &nucleus_owner[a]) != AIM_OK) {
            aim_error_detail_set("scalar regional nuclear owner is unresolved at nucleus %d", (int)a);
            status = AIM_ERR_CONVERGE;
            goto regional_done;
        }
    }
    const double capture = aim_ctx_param_f64_or(ctx, "cp.atom_capture_bohr", AIM_NUCLEAR_MAXIMUM_RADIUS);
    if (!(capture > 0.0) || !isfinite(capture) || !isfinite(capture * capture)) {
        status = AIM_ERR_ARG;
        goto regional_done;
    }
    for (int32_t k = 0; k < nattr; ++k) {
        int32_t chosen = -1;
        double best = capture * capture;
        for (int32_t a = 0; a < nat; ++a) {
            if (nucleus_owner[a] != k) continue;
            double r2 = 0.0;
            for (int32_t q = 0; q < 3; ++q) {
                const double d = attr_xyz[3u * (size_t)k + (size_t)q] - wfn->atom_xyz[3u * (size_t)a + (size_t)q];
                r2 += d * d;
            }
            if (r2 < best) { best = r2; chosen = a; }
        }
        primary_nucleus[k] = chosen;
        row_of_attr[k] = chosen;
        if (chosen < 0) {
            if (nat > INT32_MAX - k) { status = AIM_ERR_RANGE; goto regional_done; }
            row_of_attr[k] = nat + k; /* compacted below after the nuclear rows */
        }
    }
    int32_t n_nna_rows = 0;
    for (int32_t k = 0; k < nattr; ++k) if (primary_nucleus[k] < 0) ++n_nna_rows;
    if (n_nna_rows > INT32_MAX - nat) { status = AIM_ERR_RANGE; goto regional_done; }
    const int32_t required_rows = nat + n_nna_rows;
    if (required_rows_out) *required_rows_out = required_rows;
    if (required_rows > max_basins) {
        aim_error_detail_set("scalar regional output needs %d rows, max_basins is %d",
                             (int)required_rows, (int)max_basins);
        status = AIM_ERR_RANGE;
        goto regional_done;
    }
    int32_t n_rows = nat;
    for (int32_t a = 0; a < nat; ++a) {
        aim_wfn_regional_empty_row(a, wfn, 1, &atoms_out[a]);
        memset(&errors_out[a], 0, sizeof(errors_out[a]));
        radial_error_E_out[a] = angular_error_E_out[a] = 0.0;
        if (reports_out) {
            memset(&reports_out[a], 0, sizeof(reports_out[a]));
            reports_out[a].converged = 1; /* held rows are intentionally empty and carry no quadrature work */
        }
    }
    for (int32_t k = 0; k < nattr; ++k) {
        if (primary_nucleus[k] >= 0) continue;
        if (n_rows >= max_basins) { status = AIM_ERR_RANGE; goto regional_done; }
        row_of_attr[k] = n_rows;
        aim_wfn_regional_empty_row(-1, wfn, 1, &atoms_out[n_rows]);
        memcpy(atoms_out[n_rows].center, attr_xyz + 3u * (size_t)k, 3u * sizeof(double));
        memset(&errors_out[n_rows], 0, sizeof(errors_out[n_rows]));
        radial_error_E_out[n_rows] = angular_error_E_out[n_rows] = 0.0;
        if (reports_out) memset(&reports_out[n_rows], 0, sizeof(reports_out[n_rows]));
        ++n_rows;
    }
    if (reports_out) {
        for (int32_t k = 0; k < nattr; ++k) reports_out[row_of_attr[k]].converged = 0;
    }
    if ((size_t)n_rows > SIZE_MAX / sizeof(*theta_population_error_by_row) ||
        (size_t)n_rows > SIZE_MAX / sizeof(*phi_population_error_by_row)) {
        status = AIM_ERR_RANGE;
        goto regional_done;
    }
    theta_population_error_by_row = (double *)calloc((size_t)n_rows, sizeof(*theta_population_error_by_row));
    phi_population_error_by_row = (double *)calloc((size_t)n_rows, sizeof(*phi_population_error_by_row));
    if (!theta_population_error_by_row || !phi_population_error_by_row) {
        status = AIM_ERR_NOMEM;
        goto regional_done;
    }
    /* A nucleus that has no nearby owned nuclear maximum is a held centre. Its six surrounding points must agree with
     * the exact owner before its charge is attached to the active nucleus or NNA row. */
    static const double axis[6][3] = {
        {1,0,0}, {-1,0,0}, {0,1,0}, {0,-1,0}, {0,0,1}, {0,0,-1}
    };
    for (int32_t a = 0; a < nat; ++a) {
        int32_t owns_row = 0;
        for (int32_t k = 0; k < nattr; ++k) if (primary_nucleus[k] == a) owns_row = 1;
        if (owns_row) continue;
        for (int32_t q = 0; q < 6; ++q) {
            const double point[3] = {
                wfn->atom_xyz[3u * (size_t)a] + 1e-3 * axis[q][0],
                wfn->atom_xyz[3u * (size_t)a + 1u] + 1e-3 * axis[q][1],
                wfn->atom_xyz[3u * (size_t)a + 2u] + 1e-3 * axis[q][2]
            };
            int32_t nearby = -1;
            if (aim_wfn_regional_owner(&partition.field, point, owner_scratch, &nearby) != AIM_OK ||
                nearby != nucleus_owner[a]) {
                aim_error_detail_set("scalar regional held nucleus %d has unresolved surrounding ownership", (int)a);
                status = AIM_ERR_CONVERGE;
                goto regional_done;
            }
        }
        const int32_t host = row_of_attr[nucleus_owner[a]];
        if (host < 0 || host >= n_rows) { status = AIM_ERR_CONVERGE; goto regional_done; }
        atoms_out[host].nuclear_charge += wfn->atomic_Z[a];
        atoms_out[host].host_basin = 0;
        atoms_out[a].nuclear_charge = atoms_out[a].q = 0.0;
        atoms_out[a].V_BIE = atoms_out[a].E_BIE = 0.0;
        atoms_out[a].host_basin = host + 1;
    }

    const double tolerance_divisor = tolerance_scope == AIM_WFN_REGIONAL_TOL_TOTAL_BUDGET ? (double)nattr : 1.0;
    const double region_tol_N = use_tol_N / tolerance_divisor;
    const double region_tol_E = use_tol_E / tolerance_divisor;
    if (!(region_tol_N > 0.0) || !isfinite(region_tol_N) ||
        !(region_tol_E > 0.0) || !isfinite(region_tol_E)) {
        status = AIM_ERR_ARG;
        goto regional_done;
    }
    double sum_population = 0.0, sum_energy = 0.0;
    double sum_population_error = 0.0, sum_energy_error = 0.0;
    aim_ray_accum diagnostics = {0};
    const int32_t has_nna_rows = n_nna_rows > 0;
    int32_t shared_origin_owner = has_nna_rows
        ? aim_wfn_regional_shared_origin_attr(symmetry, attr_xyz, nattr) : -1;
    const int non_bijective = has_nna_rows &&
        aim_wfn_regional_non_bijective_nuclear_attractors(nat, nattr, primary_nucleus);
    if (has_nna_rows && shared_origin_owner < 0 && non_bijective) {
        shared_origin_owner = aim_wfn_regional_robust_owner_origin(&partition.field);
        if (shared_origin_owner < 0) {
            aim_error_detail_set("scalar regional non-bijective topology has no verified attractor ray origin");
            status = AIM_ERR_CONVERGE;
            goto regional_done;
        }
    }
    if (shared_origin_owner >= 0) {
        status = aim_wfn_regional_integrate_shared_owners(
            ctx, wfn, symmetry, &partition.field, attr_xyz, row_of_attr, primary_nucleus, nattr, n_rows,
            shared_origin_owner, region_tol_N, region_tol_E, max_rays, atoms_out, reports_out, errors_out,
            radial_error_E_out, angular_error_E_out, theta_population_error_by_row,
            phi_population_error_by_row, &diagnostics, &sum_population, &sum_energy,
            &sum_population_error, &sum_energy_error, n_basins_out);
    } else {
        rep = (int32_t *)malloc((size_t)nattr * sizeof(*rep));
        rep_op = (int32_t *)malloc((size_t)nattr * sizeof(*rep_op));
        row_converged = (uint8_t *)calloc((size_t)n_rows, sizeof(*row_converged));
        if (!rep || !rep_op || !row_converged) {
            status = AIM_ERR_NOMEM;
            goto regional_done;
        }
        for (int32_t k = 0; k < nattr; ++k) {
            rep[k] = k;
            rep_op[k] = -1;
        }
        if (symmetry && symmetry->n_ops > 1 && (!ctx || aim_sym_mode(ctx) != AIM_SYM_MODE_OFF) &&
            aim_sym_group_copy(symmetry, &orb_group) == AIM_OK) {
            have_orb_group = 1;
            if (aim_sym_group_filter_sites(ctx, &orb_group, nattr, attr_xyz,
                                           "scalar regional attractors") == AIM_OK &&
                orb_group.n_ops > 1 &&
                aim_sym_build_orbits(&orb_group, nattr, attr_xyz, 0.0, &orb) == AIM_OK &&
                orb.site_rep && orb.site_rep_op) {
                double *sent_scratch = (double *)malloc(
                    (size_t)(partition.field.n_scratch > 0 ? partition.field.n_scratch : 1) * sizeof(*sent_scratch));
                aim_wfn_regional_sampler sent_sampler = {0};
                sent_sampler.wfn = wfn;
                if (sent_scratch) {
                    static const double probes[7][3] = {
                        {0.17, 0.08, 0.04}, {-0.11, 0.19, 0.06}, {0.09, -0.07, 0.23},
                        {0.71, 0.24, -0.18}, {-0.43, -0.53, 0.42}, {1.17, -0.85, 1.54},
                        {3.17, 4.71, -2.33}
                    };
                    for (int32_t k = 0; k < nattr; ++k) {
                        const int32_t r = orb.site_rep[k];
                        const int32_t op_idx = orb.site_rep_op[k];
                        if (r == k || r < 0 || r >= nattr || op_idx < 0 || op_idx >= orb_group.n_ops) continue;
                        const int32_t row_r = row_of_attr[r], row_k = row_of_attr[k];
                        if (row_r == row_k ||
                            atoms_out[row_r].nuclear_charge != atoms_out[row_k].nuclear_charge ||
                            (atoms_out[row_r].atom_index < 0) != (atoms_out[row_k].atom_index < 0)) continue;
                        const aim_sym_op *op = &orb_group.ops[op_idx];
                        if (!op->atom_perm || orb_group.n_atoms != nat) continue;
                        int host_ok = 1;
                        for (int32_t a = 0; a < nat; ++a) {
                            const int32_t b = op->atom_perm[a];
                            if (b < 0 || b >= nat) { host_ok = 0; break; }
                            const int in_r = (a == row_r || atoms_out[a].host_basin == row_r + 1);
                            const int in_k = (b == row_k || atoms_out[b].host_basin == row_k + 1);
                            if (in_r != in_k) { host_ok = 0; break; }
                        }
                        if (!host_ok) continue;
                        int sent_ok = 1;
                        for (size_t pi = 0; pi < sizeof(probes) / sizeof(probes[0]) && sent_ok; ++pi) {
                            double x[3], y[3], va[4], vb[4];
                            for (int32_t q = 0; q < 3; ++q) x[q] = atoms_out[row_r].center[q] + probes[pi][q];
                            aim_sym_apply_point(op, orb_group.com, x, y);
                            if (aim_wfn_regional_field_point(&sent_sampler, x, sent_scratch, va) != AIM_OK ||
                                aim_wfn_regional_field_point(&sent_sampler, y, sent_scratch, vb) != AIM_OK) {
                                sent_ok = 0;
                                break;
                            }
                            for (int32_t q = 0; q < 4; ++q) {
                                if (fabs(va[q] - vb[q]) > 2e-8 * fmax(1.0, fmax(fabs(va[q]), fabs(vb[q])))) {
                                    sent_ok = 0;
                                    break;
                                }
                            }
                            if (!sent_ok) break;
                            int32_t ox = -1, oy = -1;
                            if (aim_wfn_regional_owner(&partition.field, x, sent_scratch, &ox) != AIM_OK ||
                                aim_wfn_regional_owner(&partition.field, y, sent_scratch, &oy) != AIM_OK ||
                                (ox == r) != (oy == k)) {
                                sent_ok = 0;
                            }
                        }
                        if (sent_ok) {
                            rep[k] = r;
                            rep_op[k] = op_idx;
                        }
                    }
                    free(sent_scratch);
                }
            }
        }
    }
    if (shared_origin_owner < 0)
    for (int32_t k = 0; k < nattr; ++k) {
        if (rep[k] != k) continue;
        const int32_t row = row_of_attr[k];
        int32_t n_origins = 1;
        for (int32_t a = 0; a < nat; ++a) if (atoms_out[a].host_basin == row + 1) ++n_origins;
        aim_wfn_regional_origin *origins = (aim_wfn_regional_origin *)malloc((size_t)n_origins * sizeof(*origins));
        if (!origins) { status = AIM_ERR_NOMEM; goto regional_done; }
        origins[0].row = row;
        origins[0].atom = atoms_out[row].atom_index;
        int32_t next = 1;
        for (int32_t a = 0; a < nat; ++a) {
            if (atoms_out[a].host_basin == row + 1) {
                origins[next].row = a;
                origins[next].atom = a;
                ++next;
            }
        }
        if (next != n_origins) { free(origins); status = AIM_ERR_CONVERGE; goto regional_done; }
        aim_wfn_regional_sampler sampler = {0};
        sampler.wfn = wfn;
        sampler.rows = atoms_out;
        sampler.origins = origins;
        sampler.n_origins = n_origins;
        sampler.n_scratch = partition.field.n_scratch > 0 ? partition.field.n_scratch : 1;
        memcpy(sampler.dipole_origin, atoms_out[row].center, sizeof(sampler.dipole_origin));

        aim_basin_channel_field channels = {0};
        channels.shared = &sampler;
        channels.n_channels = AIM_WFN_REGIONAL_N_CHANNELS;
        channels.workspace_create = aim_wfn_regional_workspace_create;
        channels.workspace_destroy = aim_wfn_regional_workspace_destroy;
        channels.workspace_work = aim_wfn_regional_workspace_work;
        channels.sample = aim_wfn_regional_sample;
        aim_basin_field field = partition.field;
        field.channels = &channels;
        field.target = k;
        field.compute_bie = 0; /* the vector sampler carries the exact Maxwell field without the legacy sample callback */
        /* V_BIE already contains the nuclear cross-field energy. No V_nn half or component-sum term is added here. */
        double full_extent = 1.0;
        for (int32_t a = 0; a < nat; ++a) {
            double r2 = 0.0;
            for (int32_t q = 0; q < 3; ++q) {
                const double d = wfn->atom_xyz[3u * (size_t)a + (size_t)q] - atoms_out[row].center[q];
                r2 += d * d;
            }
            full_extent = fmax(full_extent, sqrt(r2));
        }
        aim_ray_tol tolerance = {0};
        tolerance.N = region_tol_N;
        tolerance.L = region_tol_E;
        tolerance.E = region_tol_E;
        tolerance.n_channels = AIM_WFN_REGIONAL_N_CHANNELS;
        tolerance.channel_abs[AIM_WFN_REGIONAL_G] = 0.5 * region_tol_E;
        tolerance.channel_abs[AIM_WFN_REGIONAL_K] = region_tol_E;
        tolerance.channel_abs[AIM_WFN_REGIONAL_V_BIE] = 0.5 * region_tol_E;
        for (int32_t q = 0; q < 3; ++q)
            tolerance.channel_abs[AIM_WFN_REGIONAL_DIPOLE_X + q] = fmax(1e-12, region_tol_N * full_extent);
        aim_ray_tol origin_tol = tolerance;
        origin_tol.N /= n_origins;
        origin_tol.L /= n_origins;
        origin_tol.E /= n_origins;
        for (int32_t ch = 0; ch < AIM_WFN_REGIONAL_N_CHANNELS; ++ch) origin_tol.channel_abs[ch] /= n_origins;
        aim_ray_accum total = {0};
        total.n_channels = AIM_WFN_REGIONAL_N_CHANNELS;
        aim_basin_report report = {0};
        report.converged = 1;
        int32_t region_converged = 1;
        for (int32_t i = 0; i < n_origins; ++i) {
            sampler.origin_slot = i;
            const aim_atom_result *origin = &atoms_out[origins[i].row];
            memcpy(field.origin, origin->center, sizeof(field.origin));
            field.origin_Z = origins[i].atom >= 0 ? wfn->atomic_Z[origins[i].atom] : 0.0;
            (void)aim_wfn_regional_prepare_fold(symmetry, &field, &sampler, &channels);
            aim_ray_accum part = {0};
            aim_basin_report measured = {0};
            const int32_t call_status = aim_basin_integrate(ctx, wfn, &field, NULL, 0.0, &origin_tol,
                                                             max_rays / n_origins, NULL, &part, &measured);
            if (call_status != AIM_OK) {
                char detail[512] = {0};
                (void)snprintf(detail, sizeof(detail), "%s", aim_last_error_detail());
                aim_error_detail_set("scalar regional basin %d origin %d (atom %d) failed with status %d: %s",
                                     (int)row, (int)i, (int)origins[i].atom, (int)call_status, detail);
                free(origins);
                status = call_status;
                goto regional_done;
            }
            /* Local panel-limit warnings remain in the report; the full row's summed embedded errors decide acceptance below. */
            if (part.n_unresolved_nodes || part.n_unresolved_rays ||
                part.n_unresolved_signature_rays ||
                part.n_unlisted_max_nodes || part.n_coordinate_limit_events || part.n_surface_break_limits ||
                part.n_channels != AIM_WFN_REGIONAL_N_CHANNELS) region_converged = 0;
            if (measured.n_points < 0 || measured.n_points > INT64_MAX - report.n_points ||
                measured.n_unconverged_panels < 0 ||
                measured.n_unconverged_panels > INT32_MAX - report.n_unconverged_panels) {
                free(origins); status = AIM_ERR_RANGE; goto regional_done;
            }
            report.n_points += measured.n_points;
            if (measured.n_rays < 0 || measured.n_rays > INT64_MAX - report.n_rays) {
                free(origins); status = AIM_ERR_RANGE; goto regional_done;
            }
            report.n_rays += measured.n_rays;
            if (part.n_unresolved_nodes < 0 || part.n_unresolved_nodes > INT64_MAX - total.n_unresolved_nodes ||
                part.n_unresolved_rays < 0 || part.n_unresolved_rays > INT64_MAX - total.n_unresolved_rays ||
                part.n_unresolved_signature_rays < 0 ||
                part.n_unresolved_signature_rays > INT64_MAX - total.n_unresolved_signature_rays ||
                part.n_unresolved_probe_evaluations < 0 ||
                part.n_unresolved_probe_evaluations > INT64_MAX - total.n_unresolved_probe_evaluations ||
                part.n_unlisted_max_nodes < 0 || part.n_unlisted_max_nodes > INT64_MAX - total.n_unlisted_max_nodes ||
                part.n_coordinate_limit_events < 0 ||
                part.n_coordinate_limit_events > INT64_MAX - total.n_coordinate_limit_events ||
                part.n_surface_break_limits < 0 ||
                part.n_surface_break_limits > INT64_MAX - total.n_surface_break_limits ||
                part.n_complement_probe_checks < 0 ||
                part.n_complement_probe_checks > INT64_MAX - total.n_complement_probe_checks ||
                part.n_complement_pockets < 0 ||
                part.n_complement_pockets > INT64_MAX - total.n_complement_pockets ||
                part.n_meridian_signature_checks < 0 ||
                part.n_meridian_signature_checks > INT64_MAX - total.n_meridian_signature_checks ||
                part.n_meridian_hidden_changes < 0 ||
                part.n_meridian_hidden_changes > INT64_MAX - total.n_meridian_hidden_changes ||
                part.n_stationary_boundary_nodes < 0 ||
                part.n_stationary_boundary_nodes > INT64_MAX - total.n_stationary_boundary_nodes ||
                !isfinite(part.stationary_boundary_weight) || part.stationary_boundary_weight < 0.0 ||
                part.n_unconverged < 0 || part.n_unconverged > INT32_MAX - total.n_unconverged) {
                free(origins); status = AIM_ERR_RANGE; goto regional_done;
            }
            for (int32_t q = 0; q < AIM_RAY_CAUSE_COUNT; ++q) {
                if (part.n_ray_cause[q] < 0 || part.n_ray_cause[q] > INT64_MAX - total.n_ray_cause[q]) {
                    free(origins); status = AIM_ERR_RANGE; goto regional_done;
                }
            }
            report.n_unconverged_panels += measured.n_unconverged_panels;
            report.radial_error_N += measured.radial_error_N;
            report.angular_error_N += measured.angular_error_N;
            total.N += part.N;
            total.err_N += part.err_N;
            total.angular_error_N += part.angular_error_N;
            total.theta_error_N += part.theta_error_N;
            total.phi_error_N += part.phi_error_N;
            total.vol += part.vol;
            total.n_unresolved_nodes += part.n_unresolved_nodes;
            total.n_unresolved_rays += part.n_unresolved_rays;
            total.n_unresolved_signature_rays += part.n_unresolved_signature_rays;
            total.n_unresolved_probe_evaluations += part.n_unresolved_probe_evaluations;
            total.n_unlisted_max_nodes += part.n_unlisted_max_nodes;
            total.n_coordinate_limit_events += part.n_coordinate_limit_events;
            total.n_surface_break_limits += part.n_surface_break_limits;
            total.n_complement_probe_checks += part.n_complement_probe_checks;
            total.n_complement_pockets += part.n_complement_pockets;
            total.n_meridian_signature_checks += part.n_meridian_signature_checks;
            total.n_meridian_hidden_changes += part.n_meridian_hidden_changes;
            total.n_stationary_boundary_nodes += part.n_stationary_boundary_nodes;
            total.stationary_boundary_weight += part.stationary_boundary_weight;
            for (int32_t q = 0; q < AIM_RAY_CAUSE_COUNT; ++q) total.n_ray_cause[q] += part.n_ray_cause[q];
            total.n_unconverged += part.n_unconverged;
            for (int32_t ch = 0; ch < AIM_WFN_REGIONAL_N_CHANNELS; ++ch) {
                total.channel[ch] += part.channel[ch];
                total.err_channel[ch] += part.err_channel[ch];
                total.angular_error_channel[ch] += part.angular_error_channel[ch];
                total.theta_error_channel[ch] += part.theta_error_channel[ch];
                total.phi_error_channel[ch] += part.phi_error_channel[ch];
            }
        }
        free(origins);
        const double population_error = total.err_N + total.angular_error_N;
        theta_population_error_by_row[row] = total.theta_error_N;
        phi_population_error_by_row[row] = total.phi_error_N;
        if (!isfinite(total.N) || !isfinite(population_error) || population_error > region_tol_N ||
            total.n_unresolved_nodes || total.n_unresolved_rays || total.n_unresolved_signature_rays ||
            total.n_unlisted_max_nodes ||
            total.n_coordinate_limit_events || total.n_surface_break_limits ||
            !isfinite(total.stationary_boundary_weight) ||
            (n_origins == 1 && !isfinite(total.vol))) region_converged = 0;
        for (int32_t ch = 0; ch < AIM_WFN_REGIONAL_N_CHANNELS; ++ch) {
            const double error = total.err_channel[ch] + total.angular_error_channel[ch];
            if (!isfinite(total.channel[ch]) || !isfinite(error) || error > tolerance.channel_abs[ch])
                region_converged = 0;
        }
        aim_atom_result *row_result = &atoms_out[row];
        row_result->N = total.N;
        row_result->G = total.channel[AIM_WFN_REGIONAL_G];
        row_result->K = total.channel[AIM_WFN_REGIONAL_K];
        row_result->L = row_result->K - row_result->G;
        row_result->V_BIE = total.channel[AIM_WFN_REGIONAL_V_BIE];
        row_result->E_BIE = row_result->G + row_result->V_BIE;
        for (int32_t q = 0; q < 3; ++q)
            row_result->dipole[q] = total.channel[AIM_WFN_REGIONAL_DIPOLE_X + q];
        row_result->q = row_result->nuclear_charge - row_result->N;
        row_result->volume = n_origins == 1 ? total.vol : NAN;
        errors_out[row].radial_error_N = total.err_N;
        errors_out[row].radial_error_L = total.err_channel[AIM_WFN_REGIONAL_G] + total.err_channel[AIM_WFN_REGIONAL_K];
        errors_out[row].n_points = report.n_points;
        errors_out[row].n_unconverged_panels = report.n_unconverged_panels;
        radial_error_E_out[row] = total.err_channel[AIM_WFN_REGIONAL_G] + total.err_channel[AIM_WFN_REGIONAL_V_BIE];
        angular_error_E_out[row] = total.angular_error_channel[AIM_WFN_REGIONAL_G] +
                                   total.angular_error_channel[AIM_WFN_REGIONAL_V_BIE];
        if (reports_out) {
            aim_basin_report *row_report = &reports_out[row];
            memset(row_report, 0, sizeof(*row_report));
            row_report->radial_error_N = total.err_N;
            row_report->radial_error_L = errors_out[row].radial_error_L;
            row_report->radial_error_E = radial_error_E_out[row];
            row_report->angular_error_N = total.angular_error_N;
            row_report->angular_error_E = angular_error_E_out[row];
            row_report->n_rays = report.n_rays;
            row_report->n_points = report.n_points;
            row_report->n_unconverged_panels = report.n_unconverged_panels;
            row_report->converged = region_converged;
        }
        if (!isfinite(row_result->E_BIE) || !isfinite(radial_error_E_out[row]) ||
            !isfinite(angular_error_E_out[row]) ||
            radial_error_E_out[row] + angular_error_E_out[row] > region_tol_E) region_converged = 0;
        if (reports_out) reports_out[row].converged = region_converged;
        static const char *const channel_names[AIM_WFN_REGIONAL_N_CHANNELS] = {
            "G", "K", "V_BIE", "dipole_x", "dipole_y", "dipole_z"
        };
        int32_t worst_channel = 0;
        double worst_channel_ratio = -1.0;
        for (int32_t ch = 0; ch < AIM_WFN_REGIONAL_N_CHANNELS; ++ch) {
            const double channel_error = total.err_channel[ch] + total.angular_error_channel[ch];
            const double ratio = isfinite(total.channel[ch]) && isfinite(channel_error)
                ? channel_error / tolerance.channel_abs[ch] : DBL_MAX;
            if (ratio > worst_channel_ratio) {
                worst_channel = ch;
                worst_channel_ratio = ratio;
            }
        }
        if (total.n_complement_probe_checks < 0 ||
            total.n_complement_probe_checks > INT64_MAX - diagnostics.n_complement_probe_checks ||
            total.n_complement_pockets < 0 ||
            total.n_complement_pockets > INT64_MAX - diagnostics.n_complement_pockets ||
            total.n_meridian_signature_checks < 0 ||
            total.n_meridian_signature_checks > INT64_MAX - diagnostics.n_meridian_signature_checks ||
            total.n_meridian_hidden_changes < 0 ||
            total.n_meridian_hidden_changes > INT64_MAX - diagnostics.n_meridian_hidden_changes ||
            total.n_unresolved_signature_rays < 0 ||
            total.n_unresolved_signature_rays > INT64_MAX - diagnostics.n_unresolved_signature_rays ||
            total.n_stationary_boundary_nodes < 0 ||
            total.n_stationary_boundary_nodes > INT64_MAX - diagnostics.n_stationary_boundary_nodes ||
            !isfinite(total.stationary_boundary_weight) || total.stationary_boundary_weight < 0.0 ||
            !isfinite(diagnostics.stationary_boundary_weight + total.stationary_boundary_weight)) {
            status = AIM_ERR_RANGE;
            goto regional_done;
        }
        diagnostics.n_complement_probe_checks += total.n_complement_probe_checks;
        diagnostics.n_complement_pockets += total.n_complement_pockets;
        diagnostics.n_meridian_signature_checks += total.n_meridian_signature_checks;
        diagnostics.n_meridian_hidden_changes += total.n_meridian_hidden_changes;
        diagnostics.n_unresolved_signature_rays += total.n_unresolved_signature_rays;
        diagnostics.n_stationary_boundary_nodes += total.n_stationary_boundary_nodes;
        diagnostics.stationary_boundary_weight += total.stationary_boundary_weight;
        sum_population += row_result->N;
        sum_energy += row_result->E_BIE;
        sum_population_error += population_error;
        sum_energy_error += radial_error_E_out[row] + angular_error_E_out[row];
        if (!region_converged) {
            aim_error_detail_set("regional basin %d unresolved: origins=%d radial_depth=%d rays=%lld final_rays=%lld "
                "signature_unresolved=%lld probes=%lld nodes=%lld panels=%d breaks=%lld "
                "causes=[origin=%lld,capture=%lld,unlisted=%lld,scan=%lld,coord=%lld,probe=%lld,cross=%lld,segment=%lld,complement=%lld,ascent=%lld] "
                "complement_checks=%lld pockets=%lld theta_checks=%lld theta_hidden=%lld stationary=%lld/%.3g "
                "population=%.6g/%.6g(radial=%.3g,theta=%.3g,phi=%.3g) channel=%s %.6g/%.6g energy=%.6g/%.6g",
                (int)row, (int)n_origins, (int)field.ray_max_depth,
                (long long)report.n_rays, (long long)total.n_unresolved_rays,
                (long long)total.n_unresolved_signature_rays,
                (long long)total.n_unresolved_probe_evaluations, (long long)total.n_unresolved_nodes,
                (int)report.n_unconverged_panels, (long long)total.n_surface_break_limits,
                (long long)total.n_ray_cause[AIM_RAY_CAUSE_ORIGIN_OWNER],
                (long long)total.n_ray_cause[AIM_RAY_CAUSE_CAPTURE_UNRESOLVED],
                (long long)total.n_ray_cause[AIM_RAY_CAUSE_UNLISTED_MAXIMUM],
                (long long)total.n_ray_cause[AIM_RAY_CAUSE_SCAN_LIMIT],
                (long long)total.n_ray_cause[AIM_RAY_CAUSE_COORDINATE_LIMIT],
                (long long)total.n_ray_cause[AIM_RAY_CAUSE_PROBE_LIST_OVERFLOW],
                (long long)total.n_ray_cause[AIM_RAY_CAUSE_CROSSING_LIMIT],
                (long long)total.n_ray_cause[AIM_RAY_CAUSE_SEGMENT_LIMIT],
                (long long)total.n_ray_cause[AIM_RAY_CAUSE_COMPLEMENT_LIMIT],
                (long long)total.n_ray_cause[AIM_RAY_CAUSE_ASCENT_UNFINISHED],
                (long long)total.n_complement_probe_checks, (long long)total.n_complement_pockets,
                (long long)total.n_meridian_signature_checks, (long long)total.n_meridian_hidden_changes,
                (long long)total.n_stationary_boundary_nodes, total.stationary_boundary_weight,
                population_error, region_tol_N, total.err_N, total.theta_error_N, total.phi_error_N,
                channel_names[worst_channel], total.err_channel[worst_channel] +
                total.angular_error_channel[worst_channel], tolerance.channel_abs[worst_channel],
                radial_error_E_out[row] + angular_error_E_out[row], region_tol_E);
            status = AIM_ERR_CONVERGE;
        }
        if (row_converged) row_converged[row] = (uint8_t)(region_converged != 0);
        *n_basins_out = n_rows;
        if (status != AIM_OK && status != AIM_ERR_CONVERGE) goto regional_done;
    }
    if (shared_origin_owner < 0) {
        for (int32_t k = 0; k < nattr; ++k) {
            if (rep[k] == k) continue;
            const int32_t r = rep[k];
            const int32_t row_r = row_of_attr[r];
            const int32_t row_k = row_of_attr[k];
            const int32_t saved_atom = atoms_out[row_k].atom_index;
            const int32_t saved_host = atoms_out[row_k].host_basin;
            const double saved_Z = atoms_out[row_k].nuclear_charge;
            double saved_center[3];
            memcpy(saved_center, atoms_out[row_k].center, sizeof(saved_center));
            atoms_out[row_k] = atoms_out[row_r];
            atoms_out[row_k].atom_index = saved_atom;
            atoms_out[row_k].host_basin = saved_host;
            atoms_out[row_k].nuclear_charge = saved_Z;
            memcpy(atoms_out[row_k].center, saved_center, sizeof(saved_center));
            atoms_out[row_k].q = saved_Z - atoms_out[row_k].N;
            aim_sym_apply_vec(&orb_group.ops[rep_op[k]], atoms_out[row_r].dipole, atoms_out[row_k].dipole);
            errors_out[row_k] = errors_out[row_r];
            errors_out[row_k].n_points = 0;
            radial_error_E_out[row_k] = radial_error_E_out[row_r];
            angular_error_E_out[row_k] = angular_error_E_out[row_r];
            theta_population_error_by_row[row_k] = theta_population_error_by_row[row_r];
            phi_population_error_by_row[row_k] = phi_population_error_by_row[row_r];
            row_converged[row_k] = row_converged[row_r];
            if (reports_out) {
                reports_out[row_k] = reports_out[row_r];
                reports_out[row_k].n_rays = 0;
                reports_out[row_k].n_points = 0;
            }
            const double pop_err_r = errors_out[row_r].radial_error_N +
                theta_population_error_by_row[row_r] + phi_population_error_by_row[row_r];
            const double pop_err_k = reports_out ? (reports_out[row_r].radial_error_N + reports_out[row_r].angular_error_N)
                                                 : pop_err_r;
            sum_population += atoms_out[row_k].N;
            sum_energy += atoms_out[row_k].E_BIE;
            sum_population_error += pop_err_k;
            sum_energy_error += radial_error_E_out[row_k] + angular_error_E_out[row_k];
            *n_basins_out = n_rows;
        }
    }
    *n_basins_out = n_rows;
    if (status == AIM_OK) {
        for (int32_t r = 0; r < n_rows; ++r) {
            if (atoms_out[r].atom_index >= 0 && atoms_out[r].host_basin == 0)
                atoms_out[r].q = atoms_out[r].nuclear_charge - atoms_out[r].N;
        }
        const double population_residual = sum_population - wfn->nelec;
        const double population_roundoff = 1e-9 + 64.0 * DBL_EPSILON * fmax(1.0, fabs(wfn->nelec));
        if (!isfinite(population_residual) || fabs(population_residual) > sum_population_error + population_roundoff) {
            char rows[256] = {0};
            size_t used = 0;
            for (int32_t r = 0; r < n_rows && r < 5; ++r) {
                const int wrote = snprintf(rows + used, sizeof(rows) - used,
                    "%s%d/%d/%d=%.6g/%.3g/%.3g/%.3g/%d", r ? ";" : "", (int)r,
                    (int)atoms_out[r].atom_index, (int)atoms_out[r].host_basin,
                    atoms_out[r].N, errors_out[r].radial_error_N,
                    theta_population_error_by_row ? theta_population_error_by_row[r] : NAN,
                    phi_population_error_by_row ? phi_population_error_by_row[r] : NAN,
                    (int)errors_out[r].n_unconverged_panels);
                if (wrote < 0 || (size_t)wrote >= sizeof(rows) - used) break;
                used += (size_t)wrote;
            }
            aim_error_detail_set("scalar regional population closure %.9g exceeds summed estimate %.9g; "
                                 "complement_checks=%lld pockets=%lld theta_checks=%lld theta_hidden=%lld "
                                 "signature_unresolved=%lld stationary=%lld/%.3g; "
                                 "rows(row/atom/host=N/radial/theta/phi/panels) %s",
                                 population_residual, sum_population_error,
                                 (long long)diagnostics.n_complement_probe_checks,
                                 (long long)diagnostics.n_complement_pockets,
                                 (long long)diagnostics.n_meridian_signature_checks,
                                 (long long)diagnostics.n_meridian_hidden_changes,
                                 (long long)diagnostics.n_unresolved_signature_rays,
                                 (long long)diagnostics.n_stationary_boundary_nodes,
                                 diagnostics.stationary_boundary_weight,
                                 rows);
            status = AIM_ERR_CONVERGE;
        } else {
            aim_energy_breakdown molecular;
            memset(&molecular, 0, sizeof(molecular));
            const int32_t energy_status = aim_recompute_total_energy(ctx, wfn, NULL, &molecular);
            if (energy_status != AIM_OK) {
                status = energy_status;
            } else {
                const double energy_residual = sum_energy - molecular.e_total;
                const double energy_roundoff = 1e-9 + 64.0 * DBL_EPSILON *
                    fmax(1.0, fmax(fabs(sum_energy), fabs(molecular.e_total)));
                if (!isfinite(energy_residual) || fabs(energy_residual) > sum_energy_error + energy_roundoff) {
                    aim_error_detail_set("scalar regional energy closure %.9g exceeds summed estimate %.9g",
                                         energy_residual, sum_energy_error);
                    status = AIM_ERR_CONVERGE;
                }
            }
        }
    }

regional_done:
    aim_sym_orbits_free(&orb);
    if (have_orb_group) aim_sym_group_free(&orb_group);
    free(rep);
    free(rep_op);
    free(row_converged);
    free(theta_population_error_by_row);
    free(phi_population_error_by_row);
    free(nucleus_owner);
    free(row_of_attr);
    free(primary_nucleus);
    free(owner_scratch);
    free(storage);
    aim_attractor_partition_free(&partition);
    return status;
}

static int32_t aim_integrate_prepared_attractor(
    aim_ctx *ctx, const aim_attractor_partition *partition, int32_t target,
    double tol_N, int64_t max_rays, aim_atom_result *atom_out, aim_basin_report *report_out)
{
    return aim_integrate_prepared_attractor_ext(
        ctx, partition, target, tol_N, AIM_BASIN_TOL_E, max_rays, 0, atom_out, report_out);
}

static int32_t aim_flow_options_from_budget(double tol_N, int64_t max_rays,
                                            aim_basin_flow_options *flow_options)
{
    if (!flow_options || !(tol_N > 0.0) || !isfinite(tol_N) || max_rays < 0)
        return AIM_ERR_ARG;
    int32_t max_patches = 32;
    if (max_rays > 32 * 49) {
        const int64_t refined = 32 + (max_rays - 32 * 49) / (2 * 49);
        max_patches = refined > 4096 ? 4096 : (int32_t)refined;
    }
    *flow_options = (aim_basin_flow_options){1e-12, 2e-8, tol_N, max_patches, 1024};
    return AIM_OK;
}

int32_t aim_integrate_attractor_basin_bie(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_attractors,
    const double *attractor_xyz,
    int32_t target,
    double tol_N,
    double tol_E,
    int64_t max_rays,
    int32_t compute_bie,
    aim_atom_result *atom_out,
    aim_basin_report *report_out)
{
    if (!wfn || !attractor_xyz || !atom_out || n_attractors < 1 || target < 0 || target >= n_attractors ||
        !(tol_N > 0.0) || !(tol_E > 0.0) || max_rays < 0) return AIM_ERR_ARG;
    if (compute_bie && wfn->pair_unavailable) return AIM_ERR_UNSUPPORTED;
    const double use_tol_N = aim_basin_effective_population_tolerance(ctx, tol_N);
    const int64_t use_max_rays = aim_ctx_param_is_set_key(ctx, "basin.max_rays")
        ? aim_ctx_param_i64_or(ctx, "basin.max_rays", max_rays) : max_rays;
    aim_attractor_partition partition = {0};
    int32_t status = aim_attractor_partition_prepare(wfn, n_attractors, attractor_xyz, NULL, &partition);
    if (status == AIM_OK) aim_report_mirror_guards(ctx, partition.wavefunction);
    if (status == AIM_OK) {
        status = aim_integrate_prepared_attractor_ext(ctx, &partition, target, use_tol_N, tol_E,
                                                      use_max_rays, compute_bie, atom_out, report_out);
    }
    aim_attractor_partition_free(&partition);
    return status;
}

int32_t aim_integrate_attractor_basin_ray(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_attractors,
    const double *attractor_xyz,
    int32_t target,
    double tol_N,
    int64_t max_rays,
    aim_atom_result *atom_out,
    aim_basin_report *report_out)
{
    if (!wfn || !attractor_xyz || !atom_out || n_attractors < 1 || target < 0 || target >= n_attractors ||
        !(tol_N > 0.0) || max_rays < 0) return AIM_ERR_ARG;
    aim_attractor_partition partition = {0};
    int32_t status = aim_attractor_partition_prepare(wfn, n_attractors, attractor_xyz, NULL, &partition);
    if (status == AIM_OK) aim_report_mirror_guards(ctx, partition.wavefunction);
    if (status == AIM_OK) {
        status = aim_integrate_prepared_attractor(ctx, &partition, target, tol_N, max_rays,
                                                  atom_out, report_out);
    }
    aim_attractor_partition_free(&partition);
    return status;
}

/* Puts the maxima among the n_cp points in the order of the basins: those of the nuclei in atom order, then the others
 * in the order of the search. Fills the counts of the report; xyz receives 3 coordinates per maximum. Returns the
 * status flags of the nuclear assignment. */
static int32_t aim_order_attractors(const aim_wfn *wfn, const aim_cp *cps, int32_t n_cp, double capture_bohr,
                                      double *xyz, aim_density_basins_report *rep)
{
    int32_t n = 0, flags = 0;
    for (int32_t k = 0; k < wfn->n_atoms; ++k) {
        int32_t here = 0;
        for (int32_t j = 0; j < n_cp; ++j) {
            if (cps[j].type != AIM_CP_ATTRACTOR ||
                aim_nucleus_of_maximum_radius(wfn, cps[j].xyz, capture_bohr) != k) continue;
            memcpy(&xyz[3 * n], cps[j].xyz, 3 * sizeof(double));
            ++n;
            ++here;
        }
        if (here == 0 && wfn->atomic_Z[k] > 0.0) {
            ++rep->n_nuclei_without_attractor;
            flags |= AIM_DBAS_NUCLEUS_WITHOUT_ATTRACTOR;
        }
        if (here > 1) {
            ++rep->n_nuclei_with_several;
            flags |= AIM_DBAS_NUCLEUS_WITH_SEVERAL;
        }
    }
    rep->n_nuclear = n;
    for (int32_t j = 0; j < n_cp; ++j) {
        if (cps[j].type != AIM_CP_ATTRACTOR ||
            aim_nucleus_of_maximum_radius(wfn, cps[j].xyz, capture_bohr) >= 0) continue;
        memcpy(&xyz[3 * n], cps[j].xyz, 3 * sizeof(double));
        ++n;
    }
    rep->n_attractors = n;
    rep->n_non_nuclear = n - rep->n_nuclear;
    return flags;
}

static int32_t aim_integrate_density_basins_regional_bie(
    aim_ctx *ctx, const aim_wfn *wfn, const aim_cp *cps, const aim_cp_search_report *search,
    double tol_N, double tol_E, int64_t max_rays, int32_t max_basins,
    aim_atom_result *basins_out, aim_basin_report *reports_out, double *ordered_xyz,
    aim_density_basins_report *report)
{
    if (!wfn || !cps || !search || !basins_out || !report || !ordered_xyz || max_basins < 1)
        return AIM_ERR_ARG;
    const double capture_bohr = aim_ctx_param_f64_or(ctx, "cp.atom_capture_bohr", AIM_NUCLEAR_MAXIMUM_RADIUS);
    report->status_flags = aim_order_attractors(wfn, cps, search->n_written, capture_bohr, ordered_xyz, report);
    report->search = *search;
    report->n_electrons = wfn->nelec;
    if (search->euler != 1) report->status_flags |= AIM_DBAS_PH_MISMATCH;
    size_t n_rows = (size_t)max_basins;
    if (n_rows > SIZE_MAX / sizeof(aim_basin_error) || n_rows > SIZE_MAX / (2u * sizeof(double)))
        return AIM_ERR_RANGE;
    aim_basin_error *errors = (aim_basin_error *)calloc(n_rows, sizeof(*errors));
    double *energy_errors = (double *)calloc(2u * n_rows, sizeof(*energy_errors));
    aim_basin_report *regional_reports = reports_out;
    int32_t owns_regional_reports = 0;
    if (!regional_reports) {
        if (n_rows > SIZE_MAX / sizeof(*regional_reports)) {
            free(errors);
            free(energy_errors);
            return AIM_ERR_RANGE;
        }
        regional_reports = (aim_basin_report *)calloc(n_rows, sizeof(*regional_reports));
        owns_regional_reports = 1;
    }
    if (!errors || !energy_errors || !regional_reports) {
        free(errors);
        free(energy_errors);
        if (owns_regional_reports) free(regional_reports);
        return AIM_ERR_NOMEM;
    }

    aim_sym_group regional_symmetry = {0};
    const aim_sym_group *symmetry = NULL;
    if (aim_sym_mode(ctx) != AIM_SYM_MODE_OFF) {
        const int32_t symmetry_status = aim_sym_get_wfn(ctx, wfn, &regional_symmetry);
        if (symmetry_status == AIM_OK) {
            if (regional_symmetry.n_ops > 1) symmetry = &regional_symmetry;
        } else if (symmetry_status != AIM_ERR_CONVERGE && symmetry_status != AIM_ERR_UNSUPPORTED) {
            aim_sym_group_free(&regional_symmetry);
            free(errors);
            free(energy_errors);
            if (owns_regional_reports) free(regional_reports);
            return symmetry_status;
        }
    }

    int32_t n_basins = 0, required_rows = 0;
    int32_t status = aim_integrate_wfn_regional_adaptive(
        ctx, wfn, symmetry, cps, search, tol_N, tol_E, max_rays, max_basins,
        AIM_WFN_REGIONAL_TOL_PER_REGION, basins_out, regional_reports, errors,
        energy_errors, energy_errors + n_rows, &n_basins, &required_rows);
    aim_sym_group_free(&regional_symmetry);
    if (status == AIM_ERR_RANGE && required_rows > max_basins) {
        report->status_flags |= AIM_DBAS_NO_ROOM;
        report->n_basins = 0;
    }
    if (status != AIM_OK && status != AIM_ERR_CONVERGE) {
        free(errors);
        free(energy_errors);
        if (owns_regional_reports) free(regional_reports);
        return status;
    }
    if (n_basins < 1 || n_basins > max_basins || (required_rows > 0 && n_basins != required_rows)) {
        report->n_basins = 0;
        free(errors);
        free(energy_errors);
        if (owns_regional_reports) free(regional_reports);
        aim_error_detail_set("scalar regional helper returned %d rows for a required %d-row result",
                             (int)n_basins, (int)required_rows);
        return AIM_ERR_CONVERGE;
    }

    report->n_basins = n_basins;
    report->sum_N = 0.0;
    report->sum_L = 0.0;
    report->max_abs_L = 0.0;
    report->n_unconverged_basins = 0;
    for (int32_t row = 0; row < n_basins; ++row) {
        const aim_atom_result *result = &basins_out[row];
        report->sum_N += result->N;
        report->sum_L += result->L;
        report->max_abs_L = fmax(report->max_abs_L, fabs(result->L));
        if (!regional_reports[row].converged) ++report->n_unconverged_basins;
    }
    report->closure_residual = report->sum_N - wfn->nelec;
    if (report->n_unconverged_basins > 0) report->status_flags |= AIM_DBAS_UNCONVERGED_BASIN;
    if (!isfinite(report->sum_N) || !isfinite(report->sum_L) || !isfinite(report->max_abs_L) ||
        !isfinite(report->closure_residual)) status = AIM_ERR_CONVERGE;
    else if (status == AIM_OK && report->n_unconverged_basins > 0) status = AIM_ERR_CONVERGE;

    free(errors);
    free(energy_errors);
    if (owns_regional_reports) free(regional_reports);
    return status;
}

/* The basins that a certified symmetry operation of the state carries onto one another have one integral. The group is the
 * certificate of the state that aim_integrate_basins uses (aim_sym_get_wfn: it is the identity alone with the symmetry off, or
 * when the state is not certified), restricted to the operations that map the listed attractors onto themselves
 * (aim_sym_group_filter_sites), as in the regional route. rep[k] is the attractor of which basin k is the image under the
 * operation rep_op[k] of the group; both are k and -1 for a basin that is integrated. A basin is taken for an image only where
 * the operation carries the nucleus of the representative's attractor, if it has one, onto the nucleus of the image's, of the
 * same charge, and where, at each of seven probe points about the representative, the exact owner is the representative
 * exactly where the owner of the image point is k and the density, the kinetic integrands and (with the energies) the local
 * potential agree at the point and its image to 2e-8 (the check of the regional route); a basin that fails is integrated like the
 * others, and the progress observer is told why. nuc_rep[k] and nuc_img[k] are the nuclei of the two attractors, or -1. The number
 * of images is returned; with more than none, *group_out holds the group and the caller frees it. */
static int32_t aim_ray_orbit_reuse_plan(
    aim_ctx *ctx, const aim_wfn *wfn, const aim_attractor_partition *partition, int32_t n_attr,
    const double *attr_xyz, double capture_bohr, int32_t compute_bie, int32_t *rep, int32_t *rep_op, int32_t *nuc_rep,
    int32_t *nuc_img, aim_sym_group *group_out)
{
    static const double probes[7][3] = {
        {0.17, 0.08, 0.04}, {-0.11, 0.19, 0.06}, {0.09, -0.07, 0.23},
        {0.71, 0.24, -0.18}, {-0.43, -0.53, 0.42}, {1.17, -0.85, 1.54},
        {3.17, 4.71, -2.33}
    };
    int32_t n_images = 0;
    for (int32_t k = 0; k < n_attr; ++k) {
        rep[k] = k;
        rep_op[k] = -1;
        nuc_rep[k] = nuc_img[k] = -1;
    }
    memset(group_out, 0, sizeof(*group_out));
    if (n_attr < 2 || !wfn || !partition || !attr_xyz) return 0;
    aim_sym_orbits orbits;
    memset(&orbits, 0, sizeof(orbits));
    double *scratch = NULL;
    if (aim_sym_get_wfn(ctx, wfn, group_out) == AIM_OK && group_out->n_ops > 1 &&
        aim_sym_group_filter_sites(ctx, group_out, n_attr, attr_xyz, "ray basin integration") == AIM_OK &&
        group_out->n_ops > 1 &&
        aim_sym_build_orbits(group_out, n_attr, attr_xyz, 0.0, &orbits) == AIM_OK &&
        orbits.site_rep && orbits.site_rep_op && orbits.n_orbits < n_attr) {
        scratch = (double *)calloc((size_t)(partition->field.n_scratch > 0 ? partition->field.n_scratch : 1),
                                   sizeof(*scratch));
    }
    for (int32_t k = 0; scratch && k < n_attr; ++k) {
        const int32_t r = orbits.site_rep[k], op_index = orbits.site_rep_op[k];
        if (r == k || r < 0 || r >= n_attr || op_index < 0 || op_index >= group_out->n_ops) continue;
        const aim_sym_op *op = &group_out->ops[op_index];
        const int32_t nuc_r = aim_nucleus_of_maximum_radius(wfn, &attr_xyz[3 * (size_t)r], capture_bohr);
        const int32_t nuc_k = aim_nucleus_of_maximum_radius(wfn, &attr_xyz[3 * (size_t)k], capture_bohr);
        const char *why = NULL;
        if ((nuc_r >= 0) != (nuc_k >= 0)) {
            why = "only one of the two attractors lies at a nucleus";
        } else if (nuc_r >= 0 && (!op->atom_perm || group_out->n_atoms != wfn->n_atoms || op->atom_perm[nuc_r] != nuc_k ||
                                   !(fabs(wfn->atomic_Z[nuc_r] - wfn->atomic_Z[nuc_k]) < 1e-12))) {
            why = "the operation does not carry the nucleus of the one onto the nucleus of the other, of the same charge";
        }
        aim_wfn_field user_x = *partition->wavefunction, user_y = *partition->wavefunction;
        user_x.compute_bie = user_y.compute_bie = compute_bie ? 1 : 0;
        user_x.a_idx = nuc_r;
        user_y.a_idx = nuc_k;
        for (size_t p = 0; !why && p < sizeof(probes) / sizeof(probes[0]); ++p) {
            double x[3], y[3], sa[4], sb[4];
            int32_t owner_x = -1, owner_y = -1;
            for (int32_t q = 0; q < 3; ++q) x[q] = attr_xyz[3 * (size_t)r + (size_t)q] + probes[p][q];
            aim_sym_apply_point(op, group_out->com, x, y);
            if (aim_wfn_regional_owner(&partition->field, x, scratch, &owner_x) != AIM_OK ||
                aim_wfn_regional_owner(&partition->field, y, scratch, &owner_y) != AIM_OK) {
                why = "the owner of a probe point is not resolved";
                break;
            }
            if ((owner_x == r) != (owner_y == k)) {
                why = "the owner of a probe point and of its image do not correspond";
                break;
            }
            aim_wfn_sample(&user_x, x, scratch, sa);
            aim_wfn_sample(&user_y, y, scratch, sb);
            for (int32_t q = 0; q < (compute_bie ? 4 : 3); ++q) {
                if (!isfinite(sa[q]) || !isfinite(sb[q]) ||
                    fabs(sa[q] - sb[q]) > 2e-8 * fmax(1.0, fmax(fabs(sa[q]), fabs(sb[q])))) {
                    why = "the density or an integrand differs between a probe point and its image";
                    break;
                }
            }
        }
        if (why) {
            char detail[224];
            (void)snprintf(detail, sizeof(detail), "basin %d of %d is integrated, not taken for the image of basin %d: %s", (int)(k + 1),
                           (int)n_attr, (int)(r + 1), why);
            aim_report_progress(ctx, "basins", 0.0, k, n_attr, detail);
            continue;
        }
        rep[k] = r;
        rep_op[k] = op_index;
        nuc_rep[k] = nuc_r;
        nuc_img[k] = nuc_k;
        ++n_images;
    }
    free(scratch);
    aim_sym_orbits_free(&orbits);
    if (n_images == 0) {
        aim_sym_group_free(group_out);
        memset(group_out, 0, sizeof(*group_out));
    }
    return n_images;
}

static int32_t aim_integrate_density_basins_ray_core(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *options,
    double tol_N,
    double tol_E,
    int64_t max_rays,
    int32_t compute_bie,
    int32_t max_basins,
    aim_atom_result *basins_out,
    aim_basin_report *reports_out,
    aim_density_basins_report *report)
{
    if (!wfn || wfn->n_atoms < 1 || !basins_out || !report || max_basins < 1 ||
        !(tol_N > 0.0) || !(tol_E > 0.0) || max_rays < 0) {
        return AIM_ERR_ARG;
    }
    if (compute_bie && wfn->pair_unavailable) return AIM_ERR_UNSUPPORTED;
    const double use_tol_N = aim_basin_effective_population_tolerance(ctx, tol_N);
    const int64_t use_max_rays = aim_ctx_param_is_set_key(ctx, "basin.max_rays")
        ? aim_ctx_param_i64_or(ctx, "basin.max_rays", max_rays) : max_rays;
    const double capture_bohr = aim_ctx_param_f64_or(ctx, "cp.atom_capture_bohr", AIM_NUCLEAR_MAXIMUM_RADIUS);
    memset(report, 0, sizeof(*report));
    report->n_electrons = wfn->nelec;
    int32_t max_cps = 4096 + 64 * wfn->n_atoms;
    if (ctx && aim_ctx_param_is_set_key(ctx, "cp.max_cps")) {
        int32_t pcap = (int32_t)aim_ctx_param_i64_or(ctx, "cp.max_cps", 0);
        if (pcap > 0) max_cps = pcap;
    }
    aim_cp *cps = (aim_cp *)calloc((size_t)max_cps, sizeof(aim_cp));
    double *xyz = (double *)malloc(4u * (size_t)max_cps * sizeof(double));
    if (!cps || !xyz) {
        free(cps);
        free(xyz);
        return AIM_ERR_NOMEM;
    }
    double *limit = xyz + 3 * (size_t)max_cps;
    int32_t search_rc = aim_search_critical_points(ctx, wfn, options, max_cps, cps, &report->search);
    int32_t rc = AIM_OK;
    int32_t regional_supported = compute_bie && !wfn->pair_unavailable && !wfn->wfx_is_spinor &&
        wfn->n_edf == 0 && wfn->xc_trunc_residual == 0.0;
    for (int32_t a = 0; regional_supported && a < wfn->n_atoms; ++a) {
        if (!(wfn->atomic_Z[a] > 0.0) ||
            (wfn->center_role && wfn->center_role[a] != AIM_CENTER_NUCLEUS)) regional_supported = 0;
    }
    const int32_t regional_incomplete = AIM_CPS_PH_MISMATCH | AIM_CPS_TRUNCATED | AIM_CPS_DEGENERATE_POINTS |
        AIM_CPS_LOCAL_TEST_FAILED | AIM_CPS_STILL_FINDING | AIM_CPS_DENSITY_AT_BOX |
        AIM_CPS_SOURCE_FAILED | AIM_CPS_SEPARATE_REGIONS;
    const int32_t regional_search_complete = search_rc == AIM_OK && report->search.counts_nbrc[0] > 0 &&
        report->search.n_written == report->search.n_found && report->search.n_degenerate == 0 &&
        (report->search.status_flags & regional_incomplete) == 0 && report->search.euler == 1;
    int32_t regional_non_bijective = 0;
    if (regional_supported && regional_search_complete) {
        aim_density_basins_report topology_report = {0};
        (void)aim_order_attractors(wfn, cps, report->search.n_written, capture_bohr, xyz, &topology_report);
        regional_non_bijective = topology_report.n_nuclei_without_attractor > 0 ||
            topology_report.n_nuclei_with_several > 0 || topology_report.n_non_nuclear > 0;
    }
    /* Keep the established per-attractor BIE path for an ordinary one-to-one nuclear topology. The canonical regional
     * integrator is needed when owner mapping adds an NNA row or a nucleus is held/has several nearby attractors. */
    if (regional_supported && regional_search_complete && regional_non_bijective) {
        rc = aim_integrate_density_basins_regional_bie(
            ctx, wfn, cps, &report->search, tol_N, tol_E, use_max_rays, max_basins,
            basins_out, reports_out, xyz, report);
        free(cps);
        free(xyz);
        return rc;
    }
    if (search_rc != AIM_OK && search_rc != AIM_ERR_CONVERGE) {
        rc = search_rc; /* includes AIM_ERR_RANGE: a truncated list is not integrated */
    } else {
        report->status_flags = aim_order_attractors(wfn, cps, report->search.n_written, capture_bohr, xyz, report);
        if (report->search.euler != 1) report->status_flags |= AIM_DBAS_PH_MISMATCH;
        if (report->status_flags & (AIM_DBAS_NUCLEUS_WITHOUT_ATTRACTOR | AIM_DBAS_NUCLEUS_WITH_SEVERAL)) {
            rc = AIM_ERR_CONVERGE;
        } else if (report->n_attractors < 1) {
            rc = AIM_ERR_CONVERGE;
        } else if (report->n_attractors > max_basins) {
            report->status_flags |= AIM_DBAS_NO_ROOM;
            rc = AIM_ERR_RANGE;
        }
    }
    /* a capture ball stays well inside the distance from its maximum to the nearest listed saddle or minimum */
    for (int32_t a = 0; rc == AIM_OK && a < report->n_attractors; ++a) {
        double d2_min = 1e30;
        for (int32_t j = 0; j < report->search.n_written; ++j) {
            if (cps[j].type == AIM_CP_ATTRACTOR) continue;
            double dx = cps[j].xyz[0] - xyz[3 * a], dy = cps[j].xyz[1] - xyz[3 * a + 1];
            double dz = cps[j].xyz[2] - xyz[3 * a + 2], d2 = dx * dx + dy * dy + dz * dz;
            if (d2 < d2_min) d2_min = d2;
        }
        limit[a] = AIM_CAPTURE_OF_SADDLE * sqrt(d2_min);
    }
    double *bond_xyz = NULL;
    int32_t n_bond = 0;
    if (rc == AIM_OK) {
        bond_xyz = (double *)malloc((3u * (size_t)report->search.n_written + 1u) * sizeof(double));
        if (!bond_xyz) rc = AIM_ERR_NOMEM;
        for (int32_t j = 0; bond_xyz && j < report->search.n_written; ++j)
            if (cps[j].rank == 3 && cps[j].signature == -1) memcpy(bond_xyz + 3 * (size_t)n_bond++, cps[j].xyz, 3 * sizeof(double));
    }
    free(cps);
    aim_attractor_partition partition = {0};
    if (rc == AIM_OK) {
        rc = aim_attractor_partition_prepare(wfn, report->n_attractors, xyz, limit, &partition);
        if (rc == AIM_OK) aim_report_mirror_guards(ctx, partition.wavefunction);
    }
    double sum_N = 0.0, sum_L = 0.0, max_L = 0.0;
    const int32_t n_attr = report->n_attractors;
    /* Each basin is integrated once for the attractors that a certified symmetry operation of the state exchanges: the others are
     * its images (aim_ray_orbit_reuse_plan). An image row has the representative's values, centred where the integrator centres a
     * basin that owns its nucleus if the representative's row is (its own nucleus and charge), else on its own attractor, with the
     * dipole turned by the operation and taken about its own centre; its report is the representative's with no rays and no
     * points, as a reused row of the regional route, and the progress observer is told which basin each image is. */
    aim_basin_report *basin_reports = rc == AIM_OK ? (aim_basin_report *)calloc((size_t)n_attr, sizeof(*basin_reports)) : NULL;
    int32_t *rep = rc == AIM_OK ? (int32_t *)malloc(4u * (size_t)n_attr * sizeof(*rep)) : NULL;
    int32_t *rep_op = rep ? rep + n_attr : NULL;
    int32_t *nuc_rep = rep ? rep + 2 * (size_t)n_attr : NULL;
    int32_t *nuc_img = rep ? rep + 3 * (size_t)n_attr : NULL;
    aim_sym_group reuse_group;
    memset(&reuse_group, 0, sizeof(reuse_group));
    int32_t n_images = 0;
    if (rc == AIM_OK && (!basin_reports || !rep)) rc = AIM_ERR_NOMEM;
    if (rc == AIM_OK) {
        n_images = aim_ray_orbit_reuse_plan(ctx, wfn, &partition, n_attr, xyz, capture_bohr, compute_bie, rep, rep_op, nuc_rep,
                                            nuc_img, &reuse_group);
    }
    if (rc == AIM_OK) rc = aim_basin_shared_prepare(ctx, wfn, &partition.field, n_bond, bond_xyz, tol_E, compute_bie, &partition.shared);
    free(bond_xyz);
    for (int32_t a = 0; rc == AIM_OK && a < n_attr; ++a) {
        char detail[192];
        if (rep[a] != a) {
            (void)snprintf(detail, sizeof(detail), "basin %d of %d is the image of basin %d under operation %d of the certified group "
                           "(not integrated)", (int)(a + 1), (int)n_attr, (int)(rep[a] + 1), (int)rep_op[a]);
            aim_report_progress(ctx, "basins", (double)(a + 1) / (double)n_attr, a + 1, n_attr, detail);
            continue;
        }
        (void)snprintf(detail, sizeof(detail), "basin %d of %d: integrating", (int)(a + 1), (int)n_attr);
        aim_report_progress(ctx, "basins", (double)a / (double)n_attr, a, n_attr, detail);
        rc = aim_integrate_prepared_attractor_ext(
            ctx, &partition, a, use_tol_N, tol_E, use_max_rays, compute_bie,
            &basins_out[a], &basin_reports[a]);
        if (rc == AIM_OK && reports_out) reports_out[a] = basin_reports[a];
    }
    for (int32_t a = 0; rc == AIM_OK && a < n_attr; ++a) {
        const int32_t r = rep[a];
        if (r == a) continue;
        const aim_atom_result *source = &basins_out[r];
        aim_atom_result *image = &basins_out[a];
        const aim_sym_op *op = &reuse_group.ops[rep_op[a]];
        double mapped[3];
        *image = *source;
        image->atom_index = a;
        /* the row of the representative is centred on its nucleus if the integrator found the nucleus in its basin (the origin of
         * its rays is then that nucleus, bit for bit): the image is centred on the nucleus that the operation gives, with its charge */
        if (nuc_rep[a] >= 0 && source->nuclear_charge == wfn->atomic_Z[nuc_rep[a]] &&
            memcmp(source->center, wfn->atom_xyz + 3 * (size_t)nuc_rep[a], sizeof(source->center)) == 0) {
            memcpy(image->center, wfn->atom_xyz + 3 * (size_t)nuc_img[a], sizeof(image->center));
            image->nuclear_charge = wfn->atomic_Z[nuc_img[a]];
        } else {
            memcpy(image->center, xyz + 3 * (size_t)a, sizeof(image->center));
            image->nuclear_charge = source->nuclear_charge;
        }
        image->q = image->nuclear_charge - image->N;
        /* the dipole -int (r - c) rho of the representative about its centre c turns into R d about the image of c, and moves to
         * the centre of the image row by N times the difference of the two */
        aim_sym_apply_point(op, reuse_group.com, source->center, mapped);
        aim_sym_apply_vec(op, source->dipole, image->dipole);
        for (int32_t q = 0; q < 3; ++q) image->dipole[q] += image->N * (image->center[q] - mapped[q]);
        basin_reports[a] = basin_reports[r];
        basin_reports[a].n_rays = 0;
        basin_reports[a].n_points = 0;
    }
    /* A row of a non-nuclear attractor is marked atom_index -1 (the regional route marks it so, the other structures of the library say
     * so, and the readers of the rows take atom_index >= 0 for a nucleus): the BIE-enabled call does not number it as its attractor.
     * The compute_bie == 0 route keeps its rows (CONVENTIONS.md, Section 5, the standalone scalar ray/BIE row contract). */
    for (int32_t a = report->n_nuclear; rc == AIM_OK && compute_bie && a < n_attr; ++a) basins_out[a].atom_index = -1;
    for (int32_t a = 0; rc == AIM_OK && a < n_attr; ++a) {
        if (reports_out) reports_out[a] = basin_reports[a];
        if (!basin_reports[a].converged || basin_reports[a].n_unconverged_panels > 0) ++report->n_unconverged_basins;
        sum_N += basins_out[a].N;
        sum_L += basins_out[a].L;
        if (fabs(basins_out[a].L) > max_L) max_L = fabs(basins_out[a].L);
        ++report->n_basins;
    }
    if (rc == AIM_OK) {
        char detail[160];
        (void)snprintf(detail, sizeof(detail), "%d basins integrated, %d taken for images of the others under the certified symmetry "
                       "of the state", (int)(n_attr - n_images), (int)n_images);
        aim_report_progress(ctx, "basins", 1.0, n_attr, n_attr, detail);
    }
    free(basin_reports);
    free(rep);
    aim_sym_group_free(&reuse_group);
    aim_attractor_partition_free(&partition);
    free(xyz);
    if (rc != AIM_OK) {
        report->n_basins = 0;
        report->n_unconverged_basins = 0;
        return rc;
    }
    report->sum_N = sum_N;
    report->closure_residual = sum_N - wfn->nelec;
    report->sum_L = sum_L;
    report->max_abs_L = max_L;
    if (report->n_unconverged_basins > 0) report->status_flags |= AIM_DBAS_UNCONVERGED_BASIN;
    return (report->status_flags & (AIM_DBAS_PH_MISMATCH | AIM_DBAS_UNCONVERGED_BASIN)) ? AIM_ERR_CONVERGE
                                                                                             : AIM_OK;
}

int32_t aim_integrate_density_basins_ray(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *options,
    double tol_N,
    int64_t max_rays,
    int32_t max_basins,
    aim_atom_result *basins_out,
    aim_basin_report *reports_out,
    aim_density_basins_report *report)
{
    return aim_integrate_density_basins_ray_core(
        ctx, wfn, options, tol_N, AIM_BASIN_TOL_E, max_rays, 0,
        max_basins, basins_out, reports_out, report);
}

int32_t aim_integrate_density_basins_bie(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *options,
    double tol_N,
    double tol_E,
    int64_t max_rays,
    int32_t compute_bie,
    int32_t max_basins,
    aim_atom_result *basins_out,
    aim_basin_report *reports_out,
    aim_density_basins_report *report)
{
    return aim_integrate_density_basins_ray_core(
        ctx, wfn, options, tol_N, tol_E, max_rays, compute_bie,
        max_basins, basins_out, reports_out, report);
}

static void aim_flow_result_to_atom(const aim_basin_flow_result *flow, aim_atom_result *atom)
{
    memset(atom, 0, sizeof(*atom));
    atom->atom_index = flow->attractor_index;
    atom->nuclear_charge = flow->nuclear_charge;
    memcpy(atom->center, flow->moment_origin_xyz, sizeof(atom->center));
    atom->N = flow->N;
    atom->q = flow->q;
    memcpy(atom->dipole, flow->dipole, sizeof(atom->dipole));
    atom->G = flow->G;
    atom->K = flow->K;
    atom->L = flow->L;
    atom->reserved_energy = NAN;
    atom->volume = NAN;
    atom->V_BIE = NAN;
    atom->E_BIE = NAN;
    atom->dV_surf = NAN;
    atom->lambda_loc = NAN;
}

static void aim_flow_result_to_legacy_report(const aim_basin_flow_result *flow, aim_basin_report *report)
{
    memset(report, 0, sizeof(*report));
    report->radial_error_N = flow->estimated_radial_error[0];
    report->radial_error_L = flow->estimated_radial_error[4] + flow->estimated_radial_error[5];
    report->radial_error_E = NAN;
    report->angular_error_N = flow->estimated_angular_error[0];
    report->angular_error_E = NAN;
    report->n_rays = flow->n_streams;
    report->n_points = 0;
    report->n_unconverged_panels = flow->converged ? 0 : (flow->n_failed_streams > 0 ? flow->n_failed_streams : 1);
    report->converged = flow->converged;
}

int32_t aim_integrate_density_basins(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *options,
    double tol_N,
    int64_t max_rays,
    int32_t max_basins,
    aim_atom_result *basins_out,
    aim_basin_report *reports_out,
    aim_density_basins_report *report)
{
    if (!wfn || wfn->n_atoms < 1 || !basins_out || !report || max_basins < 1 ||
        !(tol_N > 0.0) || max_rays < 0) return AIM_ERR_ARG;
    aim_basin_flow_result *flow = (aim_basin_flow_result *)calloc((size_t)max_basins, sizeof(*flow));
    if (!flow) return AIM_ERR_NOMEM;

    const double use_tol_N = aim_basin_effective_population_tolerance(ctx, tol_N);
    const int64_t use_max_rays = aim_ctx_param_is_set_key(ctx, "basin.max_rays")
        ? aim_ctx_param_i64_or(ctx, "basin.max_rays", max_rays) : max_rays;
    aim_basin_flow_options flow_options;
    const int32_t option_status = aim_flow_options_from_budget(use_tol_N, use_max_rays, &flow_options);
    if (option_status != AIM_OK) { free(flow); return option_status; }
    int32_t status = aim_integrate_density_basins_flow(ctx, wfn, options, &flow_options, max_basins, flow, report);
    const aim_density_basins_report flow_report = *report;
    const int32_t fatal_search_flags = AIM_CPS_PH_MISMATCH | AIM_CPS_TRUNCATED | AIM_CPS_SOURCE_FAILED;
    const int may_fallback = status == AIM_ERR_CONVERGE && report->search.euler == 1 &&
                             (report->search.status_flags & fatal_search_flags) == 0 &&
                             report->status_flags == AIM_DBAS_UNCONVERGED_BASIN && report->n_basins > 0;
    if (may_fallback) {
        const int32_t ray_status = aim_integrate_density_basins_ray(ctx, wfn, options, use_tol_N,
                                                                      use_max_rays, max_basins, basins_out, reports_out,
                                                                      report);
        if (ray_status == AIM_OK) {
            report->search = flow_report.search;
            report->status_flags |= AIM_DBAS_FLOW_FALLBACK;
            status = AIM_OK;
            /* Cross-check: a basin the flow integrated to convergence must agree with the ray result. Each claims tol_N,
             * so populations further apart than 2 tol_N cannot both be right, and neither claim stands: the basin is
             * reported unconverged. Near saddles very close to a maximum both methods have been seen to claim
             * convergence for populations wrong by more than 10%, in opposite directions. */
            int32_t n_disagree = 0;
            for (int32_t a = 0; a < flow_report.n_basins; ++a) {
                if (!flow[a].converged) continue;
                int32_t match = -1;
                double best = 1e-4;
                for (int32_t b = 0; b < report->n_basins; ++b) {
                    const double d = hypot(hypot(flow[a].attractor_xyz[0] - basins_out[b].center[0],
                                                 flow[a].attractor_xyz[1] - basins_out[b].center[1]),
                                           flow[a].attractor_xyz[2] - basins_out[b].center[2]);
                    if (d < best) { best = d; match = b; }
                }
                if (match < 0 || !aim_basin_flow_ray_populations_disagree(ctx, tol_N,
                                                                           flow[a].N, basins_out[match].N)) continue;
                if (reports_out) reports_out[match].converged = 0;
                ++n_disagree;
            }
            if (n_disagree > 0) {
                report->status_flags |= AIM_DBAS_UNCONVERGED_BASIN;
                report->n_unconverged_basins += n_disagree;
                status = AIM_ERR_CONVERGE;
            }
        } else {
            *report = flow_report;
            report->status_flags |= AIM_DBAS_FLOW_FALLBACK;
            for (int32_t a = 0; a < report->n_basins; ++a) {
                aim_flow_result_to_atom(&flow[a], &basins_out[a]);
                if (reports_out) aim_flow_result_to_legacy_report(&flow[a], &reports_out[a]);
            }
            status = ray_status;
        }
    } else {
        for (int32_t a = 0; a < report->n_basins; ++a) {
            aim_flow_result_to_atom(&flow[a], &basins_out[a]);
            if (reports_out) aim_flow_result_to_legacy_report(&flow[a], &reports_out[a]);
        }
    }
    free(flow);
    return status;
}

int32_t aim_integrate_attractor_basin(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_attractors,
    const double *attractor_xyz,
    int32_t target,
    double tol_N,
    int64_t max_rays,
    aim_atom_result *atom_out,
    aim_basin_report *report_out)
{
    if (!wfn || !attractor_xyz || !atom_out || n_attractors < 1 || target < 0 || target >= n_attractors ||
        wfn->n_atoms < 1) return AIM_ERR_ARG;
    aim_basin_flow_options flow_options;
    const int32_t option_status = aim_flow_options_from_budget(tol_N, max_rays, &flow_options);
    if (option_status != AIM_OK) return option_status;
    for (int32_t i = 0; i < n_attractors; ++i) {
        for (int32_t k = 0; k < 3; ++k) {
            const double x = attractor_xyz[3 * (size_t)i + (size_t)k];
            if (!isfinite(x) || fabs(x) > 1e6) return AIM_ERR_ARG;
        }
        for (int32_t j = 0; j < i; ++j) {
            const double dx = attractor_xyz[3 * (size_t)i] - attractor_xyz[3 * (size_t)j];
            const double dy = attractor_xyz[3 * (size_t)i + 1] - attractor_xyz[3 * (size_t)j + 1];
            const double dz = attractor_xyz[3 * (size_t)i + 2] - attractor_xyz[3 * (size_t)j + 2];
            if (hypot(hypot(dx, dy), dz) < 1e-4) return AIM_ERR_ARG;
        }
    }
    aim_atom_result *basins = (aim_atom_result *)calloc((size_t)n_attractors, sizeof(*basins));
    aim_basin_report *reports = (aim_basin_report *)calloc((size_t)n_attractors, sizeof(*reports));
    if (!basins || !reports) { free(basins); free(reports); return AIM_ERR_NOMEM; }
    aim_density_basins_report summary = {0};
    const int32_t status = aim_integrate_density_basins(ctx, wfn, NULL, tol_N, max_rays,
                                                          n_attractors, basins, reports, &summary);
    /* Only AIM_OK and AIM_ERR_CONVERGE carry a populated basin table. In particular, a flow allocation failure
     * returns before writing the report, so do not inspect summary or the allocated-but-unwritten result arrays. */
    if (status != AIM_OK && status != AIM_ERR_CONVERGE) {
        free(basins); free(reports);
        return status == AIM_ERR_RANGE ? AIM_ERR_ARG : status;
    }
    if (summary.n_attractors != n_attractors || summary.n_basins <= 0 || summary.n_basins > n_attractors) {
        free(basins); free(reports);
        return AIM_ERR_ARG;
    }
    const double *requested = &attractor_xyz[3 * (size_t)target];
    int32_t selected = -1;
    double closest = DBL_MAX;
    for (int32_t a = 0; a < summary.n_basins; ++a) {
        const int32_t nucleus = aim_nucleus_of_maximum(wfn, requested);
        if (nucleus >= 0 && basins[a].atom_index == nucleus) {
            selected = a;
            closest = 0.0;
            break;
        }
        const double d = hypot(hypot(basins[a].center[0] - requested[0], basins[a].center[1] - requested[1]),
                               basins[a].center[2] - requested[2]);
        if (d < closest) { closest = d; selected = a; }
    }
    if (selected < 0 || closest > 5e-3) {
        free(basins); free(reports);
        return AIM_ERR_ARG;
    }
    *atom_out = basins[selected];
    atom_out->atom_index = target;
    if (report_out) *report_out = reports[selected];
    free(basins); free(reports);
    return status;
}

static void aim_report_flat(const aim_basin_report *r, double *out9)
{
    out9[0] = r->radial_error_N;
    out9[1] = r->radial_error_L;
    out9[2] = r->radial_error_E;
    out9[3] = r->angular_error_N;
    out9[4] = r->angular_error_E;
    out9[5] = (double)r->n_rays;
    out9[6] = (double)r->n_points;
    out9[7] = (double)r->n_unconverged_panels;
    out9[8] = (double)r->converged;
}

static int32_t aim_integrate_attractor_basin_flat_impl(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_attractors,
    const double *attractor_xyz,
    int32_t target,
    double tol_N,
    int64_t max_rays,
    double *atom_out14,
    double *report_out9,
    int32_t use_ray)
{
    if (!atom_out14 || !report_out9) return AIM_ERR_ARG;
    aim_atom_result ar;
    aim_basin_report r;
    const int32_t rc = use_ray
                           ? aim_integrate_attractor_basin_ray(ctx, wfn, n_attractors, attractor_xyz, target,
                                                                 tol_N, max_rays, &ar, &r)
                           : aim_integrate_attractor_basin(ctx, wfn, n_attractors, attractor_xyz, target,
                                                             tol_N, max_rays, &ar, &r);
    if (rc != AIM_OK) return rc;
    aim_atom_flat(&ar, atom_out14);
    aim_report_flat(&r, report_out9);
    return AIM_OK;
}

int32_t aim_integrate_attractor_basin_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_attractors,
    const double *attractor_xyz,
    int32_t target,
    double tol_N,
    int64_t max_rays,
    double *atom_out14,
    double *report_out9)
{
    return aim_integrate_attractor_basin_flat_impl(ctx, wfn, n_attractors, attractor_xyz, target,
                                                     tol_N, max_rays, atom_out14, report_out9, 0);
}

int32_t aim_integrate_attractor_basin_ray_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_attractors,
    const double *attractor_xyz,
    int32_t target,
    double tol_N,
    int64_t max_rays,
    double *atom_out14,
    double *report_out9)
{
    return aim_integrate_attractor_basin_flat_impl(ctx, wfn, n_attractors, attractor_xyz, target,
                                                     tol_N, max_rays, atom_out14, report_out9, 1);
}

int32_t aim_integrate_density_basins_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    double tol_N,
    int64_t max_rays,
    int32_t max_basins,
    double *basins_out14,
    double *centers_out3,
    double *reports_out9,
    double *summary_out14)
{
    if (max_basins < 1 || !basins_out14 || !centers_out3 || !reports_out9 || !summary_out14) return AIM_ERR_ARG;
    aim_atom_result *ar = (aim_atom_result *)calloc((size_t)max_basins, sizeof(aim_atom_result));
    aim_basin_report *r = (aim_basin_report *)calloc((size_t)max_basins, sizeof(aim_basin_report));
    if (!ar || !r) {
        free(ar);
        free(r);
        return AIM_ERR_NOMEM;
    }
    aim_density_basins_report s;
    memset(&s, 0, sizeof(s));
    int32_t rc = aim_integrate_density_basins(ctx, wfn, NULL, tol_N, max_rays, max_basins, ar, r, &s);
    if (rc != AIM_ERR_ARG) {
        for (int32_t a = 0; a < s.n_basins; ++a) {
            aim_atom_flat(&ar[a], &basins_out14[14 * a]);
            memcpy(&centers_out3[3 * a], ar[a].center, 3 * sizeof(double));
            aim_report_flat(&r[a], &reports_out9[9 * a]);
        }
        double v[14] = {(double)s.status_flags, (double)s.n_attractors, (double)s.n_nuclear, (double)s.n_non_nuclear,
                        (double)s.n_basins, (double)s.n_nuclei_without_attractor, (double)s.n_nuclei_with_several,
                        (double)s.n_unconverged_basins, s.sum_N, s.n_electrons, s.closure_residual, s.sum_L,
                        s.max_abs_L, (double)s.search.status_flags};
        memcpy(summary_out14, v, sizeof(v));
    }
    free(ar);
    free(r);
    return rc;
}

int32_t aim_ray_basin_integrals(
    const aim_wfn *wfn,
    int32_t atom,
    const double *dir3,
    double tol_N,
    double tol_E,
    int32_t compute_bie,
    double *out11)
{
    if (!wfn || !dir3 || !out11 || atom < 0 || atom >= wfn->n_atoms || !(tol_N > 0.0) || !(tol_E > 0.0)) {
        return AIM_ERR_ARG;
    }
    if (compute_bie && wfn->pair_unavailable) return AIM_ERR_UNSUPPORTED;
    double len = dir3[0] * dir3[0] + dir3[1] * dir3[1] + dir3[2] * dir3[2];
    if (!(len > 0.0 && len < 1e12)) return AIM_ERR_ARG;
    double *att = (double *)malloc(4u * (size_t)wfn->n_atoms * sizeof(double));
    aim_wfn_field *u = (aim_wfn_field *)calloc(1, sizeof(aim_wfn_field));
    if (!att || !u) { free(att); free(u); return AIM_ERR_NOMEM; }
    aim_basin_field fd;
    int32_t rc = aim_wfn_basin_field(wfn, atom, compute_bie, att, u, &fd);
    aim_ray_tol tol = {.N = tol_N, .L = tol_N < AIM_BASIN_TOL_L ? tol_N : AIM_BASIN_TOL_L, .E = tol_E};
    aim_ray_accum a;
    memset(&a, 0, sizeof(a));
    if (rc == AIM_OK) {
        int32_t bad_balls = aim_basin_fit(wfn, &fd, att + 3 * wfn->n_atoms);
        if (bad_balls < 0) rc = bad_balls;
    }
    if (rc == AIM_OK) rc = aim_basin_integrate(NULL, wfn, &fd, NULL, 0.0, &tol, 0, dir3, &a, NULL);
    free(att);
    aim_wfn_field_free(u);
    if (rc != AIM_OK) return rc;
    out11[0] = a.N;
    out11[1] = a.dip[0]; out11[2] = a.dip[1]; out11[3] = a.dip[2];
    out11[4] = a.vol;
    out11[5] = a.G;
    out11[6] = a.K;
    out11[7] = a.V_BIE;
    out11[8] = a.err_N;
    out11[9] = a.err_L;
    out11[10] = a.err_V;
    return AIM_OK;
}

int32_t aim_ray_basin_source(
    aim_ctx *ctx,
    const aim_density_source *source,
    int32_t n_attractors,
    const double *attractor_xyz,
    int32_t target,
    const double *dir3,
    double tol_N,
    double *out11)
{
    if (!source || !source->eval || !attractor_xyz || !dir3 || !out11 || n_attractors < 1 || target < 0 ||
        target >= n_attractors || !(tol_N > 0.0) || source->n_scratch < 0) {
        return AIM_ERR_ARG;
    }
    double len = dir3[0] * dir3[0] + dir3[1] * dir3[1] + dir3[2] * dir3[2];
    if (!(len > 0.0 && len < 1e12)) return AIM_ERR_ARG;
    for (int32_t k = 0; k < 3 * n_attractors; ++k) {
        if (!(fabs(attractor_xyz[k]) <= 1e6)) return AIM_ERR_ARG;
    }
    double *att = (double *)malloc(4u * (size_t)n_attractors * sizeof(double));
    if (!att) return AIM_ERR_NOMEM;
    double *cap = att + 3 * n_attractors;
    for (int32_t k = 0; k < 3 * n_attractors; ++k) att[k] = attractor_xyz[k];
    for (int32_t a = 0; a < n_attractors; ++a) {
        double dmin = 1e30;
        for (int32_t b = 0; b < n_attractors; ++b) {
            if (a == b) continue;
            double dx = att[3 * a] - att[3 * b], dy = att[3 * a + 1] - att[3 * b + 1], dz = att[3 * a + 2] - att[3 * b + 2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < dmin) dmin = d;
        }
        double c = 0.12 * dmin;
        cap[a] = n_attractors < 2 ? 0.04 : (c < 0.008 ? 0.008 : (c > 0.04 ? 0.04 : c));
    }
    aim_guide_user su = {source};
    aim_basin_field fd;
    memset(&fd, 0, sizeof(fd));
    fd.user = &su;
    fd.n_scratch = source->n_scratch > 0 ? source->n_scratch : 1;
    fd.log_density = aim_source_log_density;
    fd.log_hessian = aim_source_log_hessian;
    fd.density = aim_source_density;
    fd.sample = aim_source_sample;
    fd.n_attr = n_attractors;
    fd.target = target;
    fd.attr_xyz = att;
    fd.attr_cap = cap;
    for (int q = 0; q < 3; ++q) fd.origin[q] = att[3 * target + q];
    fd.n_center = source->n_centers > 0 && source->center_xyz ? source->n_centers : 0;
    fd.center_xyz = fd.n_center ? source->center_xyz : NULL;
    int32_t rc = AIM_OK;
    int32_t bad_balls = aim_basin_fit(NULL, &fd, cap);
    if (bad_balls < 0) rc = bad_balls;
    aim_ray_tol tol = {.N = tol_N, .L = tol_N < AIM_BASIN_TOL_L ? tol_N : AIM_BASIN_TOL_L, .E = 1.0};
    aim_ray_accum a;
    memset(&a, 0, sizeof(a));
    if (rc == AIM_OK) rc = aim_basin_integrate(ctx, NULL, &fd, NULL, 0.0, &tol, 0, dir3, &a, NULL);
    free(att);
    if (rc != AIM_OK) return rc;
    out11[0] = a.N;
    out11[1] = a.dip[0]; out11[2] = a.dip[1]; out11[3] = a.dip[2];
    out11[4] = a.vol;
    out11[5] = out11[6] = out11[7] = NAN; /* G, K and V_BIE need a wavefunction */
    out11[8] = a.err_N;
    out11[9] = out11[10] = NAN;
    return AIM_OK;
}

int32_t aim_integrate_atom_adaptive_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t atom,
    double tol_N,
    double tol_E,
    int64_t max_rays,
    int32_t compute_bie,
    double *atom_out14,
    double *report_out9)
{
    if (!atom_out14 || !report_out9) return AIM_ERR_ARG;
    aim_atom_result ar;
    aim_basin_report r;
    int32_t rc = aim_integrate_atom_adaptive(ctx, wfn, atom, tol_N, tol_E, max_rays, compute_bie,
                                             &ar, &r);
    if (rc != AIM_OK) return rc;
    aim_atom_flat(&ar, atom_out14);
    aim_report_flat(&r, report_out9);
    return AIM_OK;
}

/* the shared setup for basins that are integrated atom by atom about the nuclei: its bond critical points come from a search of its own */
static int32_t aim_atoms_shared_prepare(aim_ctx *ctx, const aim_wfn *wfn, double tol_E, int32_t compute_bie, aim_basin_shared *shared)
{
    if (!aim_ctx_param_i64_or(ctx, "basin.shared_setup", 1) || wfn->n_atoms < 3 || (compute_bie && wfn->pair_unavailable)) return AIM_OK;
    const int32_t max_cps = 4096 + 64 * wfn->n_atoms;
    aim_cp *cps = (aim_cp *)calloc((size_t)max_cps, sizeof(*cps));
    double *bond = (double *)malloc(3u * (size_t)max_cps * sizeof(double));
    double *att = (double *)malloc(4u * (size_t)wfn->n_atoms * sizeof(double));
    aim_wfn_field *u = (aim_wfn_field *)calloc(1, sizeof(*u));
    int32_t rc = !cps || !bond || !att || !u ? AIM_ERR_NOMEM : AIM_OK, n_bond = 0;
    aim_cp_search_report search;
    memset(&search, 0, sizeof(search));
    if (rc == AIM_OK) {
        /* an incomplete list is no error here: a crossing of a surface that is not listed is bisected */
        const int32_t found = aim_search_critical_points(ctx, wfn, NULL, max_cps, cps, &search);
        if (found == AIM_ERR_NOMEM) rc = found;
        else if (found != AIM_OK && found != AIM_ERR_CONVERGE) search.n_written = 0;
    }
    for (int32_t k = 0; rc == AIM_OK && k < search.n_written; ++k)
        if (cps[k].rank == 3 && cps[k].signature == -1) memcpy(bond + 3 * (size_t)n_bond++, cps[k].xyz, 3 * sizeof(double));
    aim_basin_field fd;
    if (rc == AIM_OK) {
        const int32_t field_rc = aim_wfn_basin_field(wfn, 0, 0, att, u, &fd);
        const int32_t balls = field_rc == AIM_OK ? aim_basin_fit(wfn, &fd, att + 3 * (size_t)wfn->n_atoms) : field_rc;
        if (balls >= 0) rc = aim_basin_shared_prepare(ctx, wfn, &fd, n_bond, bond, tol_E, compute_bie, shared);
        else if (balls == AIM_ERR_NOMEM) rc = balls; /* any other refusal is reported by the integration of the atoms */
    }
    free(cps);
    free(bond);
    free(att);
    aim_wfn_field_free(u);
    return rc;
}

int32_t aim_integrate_basins_tol_estimates(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    double tol_N,
    double tol_L,
    int32_t compute_bie,
    aim_atom_result *atoms_out,
    aim_basin_error *errors_out,
    double *radial_error_E_estimate_out,
    double *angular_error_E_estimate_out)
{
    if (!wfn || !atoms_out || !(tol_N > 0.0) || !(tol_L > 0.0)) return AIM_ERR_ARG;
    int32_t status = AIM_OK;
    aim_report_progress(ctx, "basins", 0.0, 0, wfn->n_atoms, "starting ray integration");
    const double tol_e = aim_ctx_param_is_set_key(ctx, "basin.energy_tol")
        ? aim_ctx_param_f64_or(ctx, "basin.energy_tol", AIM_BASIN_TOL_E) : AIM_BASIN_TOL_E;
    const int64_t use_max_rays = aim_ctx_param_is_set_key(ctx, "basin.max_rays")
        ? aim_ctx_param_i64_or(ctx, "basin.max_rays", AIM_BASIN_MAX_RAYS) : AIM_BASIN_MAX_RAYS;
    const double use_tol_N = aim_basin_effective_population_tolerance(ctx, tol_N);
    const double use_tol_L = aim_ctx_param_is_set_key(ctx, "basin.laplacian_tol")
        ? aim_ctx_param_f64_or(ctx, "basin.laplacian_tol", tol_L) : tol_L;
    aim_sym_group sym_grp;
    aim_sym_orbits sym_orb;
    memset(&sym_grp, 0, sizeof(sym_grp));
    memset(&sym_orb, 0, sizeof(sym_orb));
    int have_orbits = 0;
    if (wfn->n_atoms > 1 &&
        aim_sym_get_wfn(ctx, wfn, &sym_grp) == AIM_OK &&
        sym_grp.n_ops > 1 &&
        aim_sym_build_orbits(&sym_grp, wfn->n_atoms, wfn->atom_xyz, 0.0, &sym_orb) == AIM_OK &&
        sym_orb.n_orbits < wfn->n_atoms) {
        have_orbits = 1;
    }

    aim_basin_shared shared = {0};
    int32_t shared_rc = aim_atoms_shared_prepare(ctx, wfn, tol_e, compute_bie, &shared);
    if (shared_rc != AIM_OK) {
        aim_sym_orbits_free(&sym_orb);
        aim_sym_group_free(&sym_grp);
        return shared_rc;
    }
    int reported_guards = 0;
    for (int32_t a = 0; a < wfn->n_atoms; ++a) {
        if (have_orbits && sym_orb.site_rep[a] != a) continue;
        if (radial_error_E_estimate_out) radial_error_E_estimate_out[a] = NAN;
        if (angular_error_E_estimate_out) angular_error_E_estimate_out[a] = NAN;
        aim_basin_report r;
        int32_t rc = aim_integrate_atom_tol(ctx, wfn, a, use_tol_N, use_tol_L, tol_e,
                                            use_max_rays, compute_bie, 1, !reported_guards, &shared, &atoms_out[a], &r);
        reported_guards = 1;
        if (rc != AIM_OK) {
            aim_basin_shared_free(&shared);
            aim_sym_orbits_free(&sym_orb);
            aim_sym_group_free(&sym_grp);
            return rc;
        }
        if (compute_bie) {
            if (radial_error_E_estimate_out) radial_error_E_estimate_out[a] = r.radial_error_E;
            if (angular_error_E_estimate_out) angular_error_E_estimate_out[a] = r.angular_error_E;
        }
        if (errors_out) {
            errors_out[a].radial_error_N = r.radial_error_N;
            errors_out[a].radial_error_L = r.radial_error_L;
            errors_out[a].n_points = r.n_points;
            errors_out[a].n_unconverged_panels = r.n_unconverged_panels;
        }
        if (!r.converged) status = AIM_ERR_CONVERGE;
        if (ctx && ctx->progress_fn) {
            char dbuf[96];
            (void)snprintf(dbuf, sizeof(dbuf), "atom %d/%d (Z=%.0f)", (int)(a + 1), (int)wfn->n_atoms,
                           wfn->atomic_Z ? wfn->atomic_Z[a] : 0.0);
            aim_report_progress(ctx, "basins", (double)(a + 1) / (double)wfn->n_atoms,
                                a + 1, wfn->n_atoms, dbuf);
        }
    }
    aim_basin_shared_free(&shared);
    if (have_orbits) {
        for (int32_t a = 0; a < wfn->n_atoms; ++a) {
            int32_t rep = sym_orb.site_rep[a];
            if (rep == a) continue;
            atoms_out[a] = atoms_out[rep];
            atoms_out[a].atom_index = a;
            atoms_out[a].nuclear_charge = wfn->atomic_Z ? wfn->atomic_Z[a] : atoms_out[rep].nuclear_charge;
            if (wfn->atom_xyz) memcpy(atoms_out[a].center, wfn->atom_xyz + 3 * a, sizeof(atoms_out[a].center));
            atoms_out[a].q = atoms_out[a].nuclear_charge - atoms_out[a].N;
            aim_sym_apply_vec(&sym_grp.ops[sym_orb.site_rep_op[a]], atoms_out[rep].dipole, atoms_out[a].dipole);
            if (compute_bie) {
                if (radial_error_E_estimate_out) radial_error_E_estimate_out[a] = radial_error_E_estimate_out[rep];
                if (angular_error_E_estimate_out) angular_error_E_estimate_out[a] = angular_error_E_estimate_out[rep];
            }
            if (errors_out) {
                errors_out[a] = errors_out[rep];
                errors_out[a].n_points = 0;
            }
        }
    }
    aim_sym_orbits_free(&sym_orb);
    aim_sym_group_free(&sym_grp);
    return status;
}

int32_t aim_integrate_basins_tol(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    double tol_N,
    double tol_L,
    int32_t compute_bie,
    aim_atom_result *atoms_out,
    aim_basin_error *errors_out)
{
    return aim_integrate_basins_tol_estimates(
        ctx, wfn, tol_N, tol_L, compute_bie,
        atoms_out, errors_out, NULL, NULL);
}

int32_t aim_integrate_basins(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t compute_bie,
    aim_atom_result *atoms_out,
    double *delta_pair_out,
    double *summary_out)
{
    /* AIM_SYM_MAXIMAL: exact O(3) orbit projection with C1 parity opt-in */
    return aim_integrate_basins_sym(
        ctx, wfn, compute_bie,
        AIM_SYM_MAXIMAL, 1, atoms_out, NULL, delta_pair_out, summary_out);
}

int32_t aim_integrate_basins_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t compute_bie,
    double *atoms_flat_out,
    double *summary_out4)
{
    if (!wfn || !atoms_flat_out) return AIM_ERR_ARG;
    aim_atom_result *ar = (aim_atom_result *)calloc((size_t)wfn->n_atoms, sizeof(aim_atom_result));
    if (!ar) return AIM_ERR_NOMEM;
    int32_t rc = aim_integrate_basins(ctx, wfn, compute_bie, ar, NULL, summary_out4);
    if (rc == AIM_OK || rc == AIM_ERR_CONVERGE) {
        for (int32_t a = 0; a < wfn->n_atoms; ++a) aim_atom_flat(&ar[a], atoms_flat_out + 14 * a);
    }
    free(ar);
    return rc;
}
