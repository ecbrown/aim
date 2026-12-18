/*
 * aim_basin_ray.c — Adaptive Ray Basin Integrator, Attractors & Global Basin Wrappers
 *
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

AIM_INTERNAL void aim_gauss_legendre(int n, double *x_out, double *w_out)
{
    int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = cos(AIM_PI * ((double)i + 0.75) / ((double)n + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 30; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * (double)j - 1.0) * z * p2 - ((double)j - 1.0) * p3) / (double)j;
            }
            pp = (double)n * (z * p1 - p2) / (z * z - 1.0);
            double dz = p1 / pp;
            z -= dz;
            if (fabs(dz) < 1e-15) break;
        }
        x_out[i] = -z;
        x_out[n - 1 - i] = z;
        double w = 2.0 / ((1.0 - z * z) * pp * pp);
        w_out[i] = w;
        w_out[n - 1 - i] = w;
    }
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
    double *att_cap)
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
    aim_find_basin_attractors_ext(wfn, 0, NULL, att_xyz, att_cap);
}

/* ln(rho) and grad(rho)/rho, finite far into the vacuum where rho itself underflows: every Gaussian is
 * evaluated with the factor exp(+shift), shift = the smallest alpha |r - A|^2 of any primitive, which cancels in
 * the ratio and is subtracted from the logarithm. Returns 0 where the density vanishes (a node). */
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

static int32_t aim_eval_logdensity_ext(const aim_wfn *wfn, const int32_t *group, const int32_t *lead,
                                       int32_t n_group, const int32_t *orbital_offsets,
                                       const aim_logdensity_term *orbital_terms,
                                       int32_t n_extra_edf, const aim_edf_term *extra_edf,
                                       const double *x, double *scratch, double *ln_rho, double g[3])
{
    int32_t nao = wfn->nao;
    double shift = 1e300;
    double *gauss = scratch + 4 * (size_t)nao; /* one exponential per distinct (centre, exponent) */
    for (int32_t k = 0; k < n_group; ++k) {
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
            double dx = x[0] - et->center[0], dy = x[1] - et->center[1], dz = x[2] - et->center[2];
            double e = et->alpha * (dx * dx + dy * dy + dz * dz);
            if (0.5 * e < shift) shift = 0.5 * e;
        }
        for (int32_t k = 0; k < n_extra_edf; ++k) {
            const aim_edf_term *et = &extra_edf[k];
            double dx = x[0] - et->center[0], dy = x[1] - et->center[1], dz = x[2] - et->center[2];
            double e = et->alpha * (dx * dx + dy * dy + dz * dz);
            if (0.5 * e < shift) shift = 0.5 * e;
        }
    }
    for (int32_t k = 0; k < n_group; ++k) {
        double ex = gauss[k] - shift;
        /* A term below e^-60 (9e-27) of the nearest primitive's factor is dropped: with polynomial factors and
         * coefficients of ordinary size it lies below the last bit of the sum. On the 13 test wavefunctions every basin
         * result (rc, flags, N, G, K, L) is unchanged bit for bit (A/B against the e^-700 cut, 2026-12-11). */
        gauss[k] = ex > 60.0 ? 0.0 : exp(-ex);
    }
    for (int32_t mu = 0; mu < nao; ++mu) {
        /* Keep the four component sums in registers until the AO row is complete. */
        double a0 = 0.0, a1 = 0.0, a2 = 0.0, a3 = 0.0;
        for (int32_t it = wfn->ao_term_off[mu]; it < wfn->ao_term_off[mu + 1]; ++it) {
            const aim_prim_term *t = &wfn->terms[it];
            double decay = gauss[group[it]];
            if (decay == 0.0) continue;
            double d[3] = {x[0] - t->center[0], x[1] - t->center[1], x[2] - t->center[2]};
            double v[3], dv[3], e = t->weight * decay;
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
    if (orbital_offsets) {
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
        double d[3] = {x[0] - et->center[0], x[1] - et->center[1], x[2] - et->center[2]};
        double ex = et->alpha * (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]) - 2.0 * shift;
        if (ex > 700.0) continue;
        double v[3], dv[3], e = et->coeff * exp(-ex);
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
        double d[3] = {x[0] - et->center[0], x[1] - et->center[1], x[2] - et->center[2]};
        double ex = et->alpha * (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]) - 2.0 * shift;
        if (ex > 700.0) continue;
        double e = et->coeff * exp(-ex);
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
                                   0, NULL, x, scratch, ln_rho, g);
}

/* default tolerances per atom of the entry points that take none */
#define AIM_BASIN_TOL_N 5e-5
#define AIM_BASIN_TOL_L 1e-5
#define AIM_BASIN_TOL_E 3e-3
#define AIM_BASIN_MAX_RAYS 400000

/* the density of a wavefunction as the basin integration sees it */
typedef struct aim_wfn_field {
    const aim_wfn *wfn;
    int32_t          a_idx; /* nucleus of the basin, for the IQA field */
    int32_t          compute_iqa;
    int32_t         *group; /* [n_terms]: the distinct (centre, exponent) of each term */
    int32_t         *lead;  /* [n_group]: one term of each */
    int32_t          n_group;
    int32_t         *orbital_offsets;
    aim_logdensity_term *orbital_terms;
    aim_edf_term    *ecp_core_terms;
    int32_t          n_ecp_core;
} aim_wfn_field;

static void aim_wfn_log_density(const void *user, const double x[3], double *scratch, double *ln_rho, double g[3])
{
    const aim_wfn_field *u = (const aim_wfn_field *)user;
    if (u->n_ecp_core == 0) {
        (void)aim_eval_logdensity(u->wfn, u->group, u->lead, u->n_group, u->orbital_offsets, u->orbital_terms,
                                  x, scratch, ln_rho, g);
        return;
    }
    aim_eval_logdensity_ext(u->wfn, u->group, u->lead, u->n_group, u->orbital_offsets, u->orbital_terms,
                              u->n_ecp_core, u->ecp_core_terms, x, scratch, ln_rho, g);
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
    if (u->compute_iqa) {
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
    if (wfn->mo_C_im) return;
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

/* the field of nucleus a_idx with one attractor per nucleus; att[4 nat] holds their positions and capture radii */
static int32_t aim_wfn_basin_field(const aim_wfn *wfn, int32_t a_idx, int32_t compute_iqa, double *att,
                                     aim_wfn_field *u, aim_basin_field *fd)
{
    int32_t n_terms = wfn->ao_term_off[wfn->nao];
    u->group = (int32_t *)malloc(2u * (size_t)(n_terms > 0 ? n_terms : 1) * sizeof(int32_t));
    if (!u->group) return AIM_ERR_NOMEM;
    u->lead = u->group + (n_terms > 0 ? n_terms : 1);
    u->n_group = 0;
    for (int32_t i = 0; i < n_terms; ++i) {
        const aim_prim_term *t = &wfn->terms[i];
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
    aim_wfn_field_pack_orbitals(u);
    u->a_idx = a_idx;
    u->compute_iqa = compute_iqa;
    u->ecp_core_terms = NULL;
    u->n_ecp_core = 0;
    aim_wfn_field_detect_ecp_core(u);
    double *att_cap = att + 3 * wfn->n_atoms;
    aim_find_basin_attractors_ext(wfn, u->n_ecp_core, u->ecp_core_terms, att, att_cap);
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
    fd->compute_iqa = compute_iqa;
    fd->n_center = wfn->n_atoms;
    fd->center_xyz = wfn->atom_xyz;
    fd->n_mirror = wfn->n_mirror_planes;
    fd->mirror_normals = &wfn->mirror_normals[0][0];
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

/* density only: G, K and V_IQA are not available from a density source and are left at zero */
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
    fd->ray_max_depth = (int32_t)aim_ctx_param_i64_or(ctx, "basin.ray_max_depth", 14);
    fd->line_npanel = (int32_t)aim_ctx_param_i64_or(ctx, "basin.line_npanel", 64);
    fd->ascent_max_steps = (int32_t)aim_ctx_param_i64_or(ctx, "basin.ascent_max_steps", 6000);
    fd->stiff_max_steps = (int32_t)aim_ctx_param_i64_or(ctx, "basin.stiff_max_steps", 3000);
}

static int32_t aim_basin_integrate(aim_ctx *ctx, const aim_wfn *wfn, aim_basin_field *fd,
                                     const double *nucleus, double nucleus_Z, const aim_ray_tol *tol,
                                     int32_t n_scan, int32_t n_sectors, int64_t max_rays, const double *dir3,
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
                      : aim_basin_cubature(ctx, &in_unit, tol, n_scan, n_sectors, max_rays, tot, rep);
    }
    if (status == AIM_OK && unit < 1.0) {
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
                                  const aim_ray_accum *tot, int32_t compute_iqa, aim_atom_result *ar_out)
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
    /* values that were not computed are NaN, never a stand-in: the IQA energies need compute_iqa, and AOM
     * localization is populated when aim_compute_aom_localization runs on orbitals */
    ar_out->V_IQA = compute_iqa ? tot->V_IQA : NAN;
    ar_out->E_IQA = compute_iqa ? tot->G + tot->V_IQA : NAN;
    ar_out->dV_surf = 0.0;
    ar_out->lambda_loc = NAN;
}

static int32_t aim_integrate_atom_tol(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t a_idx,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    double tol_L,
    double tol_E,
    int64_t max_rays,
    int32_t compute_iqa,
    aim_atom_result *ar_out,
    aim_basin_report *rep_out)
{
    if (compute_iqa && wfn->pair_unavailable) return AIM_ERR_UNSUPPORTED;
    double *att = (double *)malloc(4u * (size_t)(wfn->n_atoms > 0 ? wfn->n_atoms : 1) * sizeof(double));
    aim_wfn_field *u = (aim_wfn_field *)calloc(1, sizeof(aim_wfn_field));
    if (!att || !u) { free(att); free(u); return AIM_ERR_NOMEM; }
    aim_basin_field fd;
    int32_t status = aim_wfn_basin_field(wfn, a_idx, compute_iqa, att, u, &fd);
    if (status == AIM_OK && ctx && aim_ctx_param_is_set_key(ctx, "basin.c1_symmetry") &&
        aim_ctx_param_i64_or(ctx, "basin.c1_symmetry", 0) != 0) {
        fd.n_mirror = 0;
        fd.mirror_normals = NULL;
        fd.mirror_point = NULL;
    }
    aim_ray_tol tol = {tol_N, tol_L, tol_E};
    aim_ray_accum tot;
    int32_t bad_balls = 0;
    if (status == AIM_OK) {
        bad_balls = aim_basin_fit(wfn, &fd, att + 3 * wfn->n_atoms);
        if (bad_balls < 0) status = bad_balls;
    }
    if (status == AIM_OK) {
        status = aim_basin_integrate(ctx, wfn, &fd, NULL, 0.0, &tol, 1 + (n_theta - 1) / 4, 1 + (n_phi - 1) / 32, max_rays,
                                       NULL, &tot, rep_out);
    }
    if (status == AIM_OK && bad_balls > 0 && rep_out) rep_out->converged = 0;
    if (status == AIM_OK) {
        aim_atom_from_accum(a_idx, &wfn->atom_xyz[3 * a_idx], wfn->atomic_Z[a_idx], &tot, compute_iqa, ar_out);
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
    row[10] = ar->V_IQA;
    row[11] = ar->E_IQA;
    row[12] = ar->dV_surf;
    row[13] = ar->lambda_loc;
}

AIM_INTERNAL int32_t aim_integrate_single_atom(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t a_idx,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    aim_atom_result *ar_out)
{
    (void)n_rad; /* the radial rule is adaptive */
    aim_basin_report rep;
    const double tol_n = aim_ctx_param_is_set_key(ctx, "basin.population_tolerance")
        ? aim_ctx_param_f64_or(ctx, "basin.population_tolerance", AIM_BASIN_TOL_N) : AIM_BASIN_TOL_N;
    const double tol_l = aim_ctx_param_is_set_key(ctx, "basin.laplacian_tol")
        ? aim_ctx_param_f64_or(ctx, "basin.laplacian_tol", AIM_BASIN_TOL_L) : AIM_BASIN_TOL_L;
    const double tol_e = aim_ctx_param_is_set_key(ctx, "basin.energy_tol")
        ? aim_ctx_param_f64_or(ctx, "basin.energy_tol", AIM_BASIN_TOL_E) : AIM_BASIN_TOL_E;
    const int64_t use_max_rays = aim_ctx_param_is_set_key(ctx, "basin.max_rays")
        ? aim_ctx_param_i64_or(ctx, "basin.max_rays", AIM_BASIN_MAX_RAYS) : AIM_BASIN_MAX_RAYS;
    const int32_t use_nt = (n_theta <= 0 || aim_ctx_param_is_set_key(ctx, "basin.ray_ntheta"))
        ? (int32_t)aim_ctx_param_i64_or(ctx, "basin.ray_ntheta", n_theta > 0 ? n_theta : 14) : n_theta;
    const int32_t use_np = (n_phi <= 0 || aim_ctx_param_is_set_key(ctx, "basin.ray_nphi"))
        ? (int32_t)aim_ctx_param_i64_or(ctx, "basin.ray_nphi", n_phi > 0 ? n_phi : 28) : n_phi;
    int32_t rc = aim_integrate_atom_tol(ctx, wfn, a_idx, use_nt, use_np, tol_n, tol_l,
                                          tol_e, use_max_rays, compute_iqa, ar_out, &rep);
    if (rc == AIM_OK && !rep.converged) rc = AIM_ERR_CONVERGE;
    return rc;
}

int32_t aim_integrate_atom_adaptive(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t atom,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    double tol_E,
    int64_t max_rays,
    int32_t compute_iqa,
    aim_atom_result *atom_out,
    aim_basin_report *report_out)
{
    if (!wfn || !atom_out || atom < 0 || atom >= wfn->n_atoms || n_theta < 2 || n_phi < 4 || !(tol_N > 0.0) ||
        !(tol_E > 0.0) || max_rays < 0) {
        return AIM_ERR_ARG;
    }
    const double use_tol_N = aim_ctx_param_is_set_key(ctx, "basin.population_tolerance")
        ? aim_ctx_param_f64_or(ctx, "basin.population_tolerance", tol_N) : tol_N;
    const double use_tol_E = aim_ctx_param_is_set_key(ctx, "basin.energy_tol")
        ? aim_ctx_param_f64_or(ctx, "basin.energy_tol", tol_E) : tol_E;
    const int64_t use_max_rays = aim_ctx_param_is_set_key(ctx, "basin.max_rays")
        ? aim_ctx_param_i64_or(ctx, "basin.max_rays", max_rays) : max_rays;
    const int32_t use_nt = aim_ctx_param_is_set_key(ctx, "basin.ray_ntheta")
        ? (int32_t)aim_ctx_param_i64_or(ctx, "basin.ray_ntheta", n_theta) : n_theta;
    const int32_t use_np = aim_ctx_param_is_set_key(ctx, "basin.ray_nphi")
        ? (int32_t)aim_ctx_param_i64_or(ctx, "basin.ray_nphi", n_phi) : n_phi;
    double def_tol_L = use_tol_N < AIM_BASIN_TOL_L ? use_tol_N : AIM_BASIN_TOL_L;
    double tol_L = aim_ctx_param_is_set_key(ctx, "basin.laplacian_tol")
        ? aim_ctx_param_f64_or(ctx, "basin.laplacian_tol", def_tol_L) : def_tol_L;
    return aim_integrate_atom_tol(ctx, wfn, atom, use_nt, use_np, use_tol_N, tol_L, use_tol_E, use_max_rays,
                                  compute_iqa, atom_out, report_out);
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
} aim_attractor_partition;

static void aim_attractor_partition_free(aim_attractor_partition *p)
{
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
    aim_ctx *ctx, const aim_attractor_partition *partition, int32_t target, int32_t n_theta, int32_t n_phi,
    double tol_N, double tol_E, int64_t max_rays, int32_t compute_iqa,
    aim_atom_result *atom_out, aim_basin_report *report_out)
{
    const aim_wfn *wfn = partition->wavefunction->wfn;
    const double capture_bohr = aim_ctx_param_f64_or(ctx, "cp.atom_capture_bohr", AIM_NUCLEAR_MAXIMUM_RADIUS);
    aim_wfn_field u_local = *partition->wavefunction;
    aim_basin_field fd = partition->field;
    if (ctx && aim_ctx_param_is_set_key(ctx, "basin.c1_symmetry") &&
        aim_ctx_param_i64_or(ctx, "basin.c1_symmetry", 0) != 0) {
        fd.n_mirror = 0;
        fd.mirror_normals = NULL;
        fd.mirror_point = NULL;
    }
    const double *maximum = &fd.attr_xyz[3 * target];
    int32_t nucleus = aim_nucleus_of_maximum_radius(wfn, maximum, capture_bohr);
    int use_iqa = compute_iqa ? 1 : 0;
    u_local.a_idx = nucleus >= 0 ? nucleus : -1;
    u_local.compute_iqa = use_iqa;
    fd.user = &u_local;
    fd.compute_iqa = use_iqa;
    fd.target = target;
    for (int q = 0; q < 3; ++q) fd.origin[q] = maximum[q];
    fd.origin_Z = 0.0;
    const double tol_l = aim_ctx_param_is_set_key(ctx, "basin.laplacian_tol")
        ? aim_ctx_param_f64_or(ctx, "basin.laplacian_tol", tol_N < AIM_BASIN_TOL_L ? tol_N : AIM_BASIN_TOL_L)
        : (tol_N < AIM_BASIN_TOL_L ? tol_N : AIM_BASIN_TOL_L);
    const double use_tol_e = aim_ctx_param_is_set_key(ctx, "basin.energy_tol")
        ? aim_ctx_param_f64_or(ctx, "basin.energy_tol", tol_E) : tol_E;
    aim_ray_tol tol = {tol_N, tol_l, use_tol_e};
    aim_ray_accum tot;
    int32_t status = aim_basin_integrate(ctx, wfn, &fd, nucleus >= 0 ? &wfn->atom_xyz[3 * nucleus] : NULL,
                                         nucleus >= 0 ? wfn->atomic_Z[nucleus] : 0.0, &tol, 1 + (n_theta - 1) / 4,
                                         1 + (n_phi - 1) / 32, max_rays, NULL, &tot, report_out);
    if (status == AIM_OK) aim_atom_from_accum(target, fd.origin, fd.origin_Z, &tot, use_iqa, atom_out);
    if (status == AIM_OK && partition->unverified_balls > 0 && report_out) report_out->converged = 0;
    return status;
}

static int32_t aim_integrate_prepared_attractor(
    aim_ctx *ctx, const aim_attractor_partition *partition, int32_t target, int32_t n_theta, int32_t n_phi,
    double tol_N, int64_t max_rays, aim_atom_result *atom_out, aim_basin_report *report_out)
{
    return aim_integrate_prepared_attractor_ext(
        ctx, partition, target, n_theta, n_phi, tol_N, AIM_BASIN_TOL_E, max_rays, 0, atom_out, report_out);
}

static int32_t aim_flow_options_from_legacy(int32_t n_theta, int32_t n_phi, double tol_N, int64_t max_rays,
                                               aim_basin_flow_options *flow_options)
{
    if (!flow_options || n_theta < 2 || n_phi < 4 || !(tol_N > 0.0) || !isfinite(tol_N) || max_rays < 0)
        return AIM_ERR_ARG;
    int32_t max_patches = 32;
    if (max_rays > 32 * 49) {
        const int64_t refined = 32 + (max_rays - 32 * 49) / (2 * 49);
        max_patches = refined > 4096 ? 4096 : (int32_t)refined;
    }
    *flow_options = (aim_basin_flow_options){1e-12, 2e-8, tol_N, max_patches, 1024};
    return AIM_OK;
}

int32_t aim_integrate_attractor_basin_iqa(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_attractors,
    const double *attractor_xyz,
    int32_t target,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    double tol_E,
    int64_t max_rays,
    int32_t compute_iqa,
    aim_atom_result *atom_out,
    aim_basin_report *report_out)
{
    if (!wfn || !attractor_xyz || !atom_out || n_attractors < 1 || target < 0 || target >= n_attractors ||
        n_theta < 2 || n_phi < 4 || !(tol_N > 0.0) || !(tol_E > 0.0) || max_rays < 0) return AIM_ERR_ARG;
    if (compute_iqa && wfn->pair_unavailable) return AIM_ERR_UNSUPPORTED;
    const int32_t use_nt = aim_ctx_param_is_set_key(ctx, "basin.ray_ntheta")
        ? (int32_t)aim_ctx_param_i64_or(ctx, "basin.ray_ntheta", n_theta) : n_theta;
    const int32_t use_np = aim_ctx_param_is_set_key(ctx, "basin.ray_nphi")
        ? (int32_t)aim_ctx_param_i64_or(ctx, "basin.ray_nphi", n_phi) : n_phi;
    const double use_tol_N = aim_ctx_param_is_set_key(ctx, "basin.population_tolerance")
        ? aim_ctx_param_f64_or(ctx, "basin.population_tolerance", tol_N) : tol_N;
    const int64_t use_max_rays = aim_ctx_param_is_set_key(ctx, "basin.max_rays")
        ? aim_ctx_param_i64_or(ctx, "basin.max_rays", max_rays) : max_rays;
    aim_attractor_partition partition = {0};
    int32_t status = aim_attractor_partition_prepare(wfn, n_attractors, attractor_xyz, NULL, &partition);
    if (status == AIM_OK) {
        status = aim_integrate_prepared_attractor_ext(ctx, &partition, target, use_nt, use_np, use_tol_N, tol_E,
                                                      use_max_rays, compute_iqa, atom_out, report_out);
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
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    int64_t max_rays,
    aim_atom_result *atom_out,
    aim_basin_report *report_out)
{
    if (!wfn || !attractor_xyz || !atom_out || n_attractors < 1 || target < 0 || target >= n_attractors ||
        n_theta < 2 || n_phi < 4 || !(tol_N > 0.0) || max_rays < 0) return AIM_ERR_ARG;
    aim_attractor_partition partition = {0};
    int32_t status = aim_attractor_partition_prepare(wfn, n_attractors, attractor_xyz, NULL, &partition);
    if (status == AIM_OK) {
        status = aim_integrate_prepared_attractor(ctx, &partition, target, n_theta, n_phi, tol_N, max_rays,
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

static int32_t aim_integrate_density_basins_ray_core(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *options,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    double tol_E,
    int64_t max_rays,
    int32_t compute_iqa,
    int32_t max_basins,
    aim_atom_result *basins_out,
    aim_basin_report *reports_out,
    aim_density_basins_report *report)
{
    if (!wfn || wfn->n_atoms < 1 || !basins_out || !report || max_basins < 1 || n_theta < 2 || n_phi < 4 ||
        !(tol_N > 0.0) || !(tol_E > 0.0) || max_rays < 0) {
        return AIM_ERR_ARG;
    }
    if (compute_iqa && wfn->pair_unavailable) return AIM_ERR_UNSUPPORTED;
    const int32_t use_nt = aim_ctx_param_is_set_key(ctx, "basin.ray_ntheta")
        ? (int32_t)aim_ctx_param_i64_or(ctx, "basin.ray_ntheta", n_theta) : n_theta;
    const int32_t use_np = aim_ctx_param_is_set_key(ctx, "basin.ray_nphi")
        ? (int32_t)aim_ctx_param_i64_or(ctx, "basin.ray_nphi", n_phi) : n_phi;
    const double use_tol_N = aim_ctx_param_is_set_key(ctx, "basin.population_tolerance")
        ? aim_ctx_param_f64_or(ctx, "basin.population_tolerance", tol_N) : tol_N;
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
    free(cps);
    aim_attractor_partition partition = {0};
    if (rc == AIM_OK) {
        rc = aim_attractor_partition_prepare(wfn, report->n_attractors, xyz, limit, &partition);
    }
    double sum_N = 0.0, sum_L = 0.0, max_L = 0.0;
    for (int32_t a = 0; rc == AIM_OK && a < report->n_attractors; ++a) {
        aim_basin_report r;
        rc = aim_integrate_prepared_attractor_ext(
            ctx, &partition, a, use_nt, use_np, use_tol_N, tol_E, use_max_rays, compute_iqa,
            &basins_out[a], &r);
        if (rc != AIM_OK) break;
        if (reports_out) reports_out[a] = r;
        if (!r.converged || r.n_unconverged_panels > 0) ++report->n_unconverged_basins;
        sum_N += basins_out[a].N;
        sum_L += basins_out[a].L;
        if (fabs(basins_out[a].L) > max_L) max_L = fabs(basins_out[a].L);
        ++report->n_basins;
    }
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
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    int64_t max_rays,
    int32_t max_basins,
    aim_atom_result *basins_out,
    aim_basin_report *reports_out,
    aim_density_basins_report *report)
{
    return aim_integrate_density_basins_ray_core(
        ctx, wfn, options, n_theta, n_phi, tol_N, AIM_BASIN_TOL_E, max_rays, 0,
        max_basins, basins_out, reports_out, report);
}

int32_t aim_integrate_density_basins_iqa(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *options,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    double tol_E,
    int64_t max_rays,
    int32_t compute_iqa,
    int32_t max_basins,
    aim_atom_result *basins_out,
    aim_basin_report *reports_out,
    aim_density_basins_report *report)
{
    return aim_integrate_density_basins_ray_core(
        ctx, wfn, options, n_theta, n_phi, tol_N, tol_E, max_rays, compute_iqa,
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
    atom->V_IQA = NAN;
    atom->E_IQA = NAN;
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
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    int64_t max_rays,
    int32_t max_basins,
    aim_atom_result *basins_out,
    aim_basin_report *reports_out,
    aim_density_basins_report *report)
{
    if (!wfn || wfn->n_atoms < 1 || !basins_out || !report || max_basins < 1 || n_theta < 2 || n_phi < 4 ||
        !(tol_N > 0.0) || max_rays < 0) return AIM_ERR_ARG;
    aim_basin_flow_result *flow = (aim_basin_flow_result *)calloc((size_t)max_basins, sizeof(*flow));
    if (!flow) return AIM_ERR_NOMEM;

    const int32_t use_nt = aim_ctx_param_is_set_key(ctx, "basin.ray_ntheta")
        ? (int32_t)aim_ctx_param_i64_or(ctx, "basin.ray_ntheta", n_theta) : n_theta;
    const int32_t use_np = aim_ctx_param_is_set_key(ctx, "basin.ray_nphi")
        ? (int32_t)aim_ctx_param_i64_or(ctx, "basin.ray_nphi", n_phi) : n_phi;
    const double use_tol_N = aim_ctx_param_is_set_key(ctx, "basin.population_tolerance")
        ? aim_ctx_param_f64_or(ctx, "basin.population_tolerance", tol_N) : tol_N;
    const int64_t use_max_rays = aim_ctx_param_is_set_key(ctx, "basin.max_rays")
        ? aim_ctx_param_i64_or(ctx, "basin.max_rays", max_rays) : max_rays;
    aim_basin_flow_options flow_options;
    const int32_t option_status = aim_flow_options_from_legacy(use_nt, use_np, use_tol_N, use_max_rays, &flow_options);
    if (option_status != AIM_OK) { free(flow); return option_status; }
    int32_t status = aim_integrate_density_basins_flow(ctx, wfn, options, &flow_options, max_basins, flow, report);
    const aim_density_basins_report flow_report = *report;
    const int32_t fatal_search_flags = AIM_CPS_PH_MISMATCH | AIM_CPS_TRUNCATED | AIM_CPS_SOURCE_FAILED;
    const int may_fallback = status == AIM_ERR_CONVERGE && report->search.euler == 1 &&
                             (report->search.status_flags & fatal_search_flags) == 0 &&
                             report->status_flags == AIM_DBAS_UNCONVERGED_BASIN && report->n_basins > 0;
    if (may_fallback) {
        const int32_t ray_status = aim_integrate_density_basins_ray(ctx, wfn, options, use_nt, use_np, use_tol_N,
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
                if (match < 0 || !(fabs(flow[a].N - basins_out[match].N) > 2.0 * tol_N)) continue;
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
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    int64_t max_rays,
    aim_atom_result *atom_out,
    aim_basin_report *report_out)
{
    if (!wfn || !attractor_xyz || !atom_out || n_attractors < 1 || target < 0 || target >= n_attractors ||
        wfn->n_atoms < 1) return AIM_ERR_ARG;
    aim_basin_flow_options flow_options;
    const int32_t option_status = aim_flow_options_from_legacy(n_theta, n_phi, tol_N, max_rays, &flow_options);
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
    aim_density_basins_report summary;
    const int32_t status = aim_integrate_density_basins(ctx, wfn, NULL, n_theta, n_phi, tol_N, max_rays,
                                                          n_attractors, basins, reports, &summary);
    if (summary.n_attractors != n_attractors || summary.n_basins == 0) {
        free(basins); free(reports);
        return status == AIM_ERR_RANGE ? AIM_ERR_ARG : status;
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
    int32_t n_theta,
    int32_t n_phi,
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
                           ? aim_integrate_attractor_basin_ray(ctx, wfn, n_attractors, attractor_xyz, target, n_theta,
                                                                 n_phi, tol_N, max_rays, &ar, &r)
                           : aim_integrate_attractor_basin(ctx, wfn, n_attractors, attractor_xyz, target, n_theta,
                                                             n_phi, tol_N, max_rays, &ar, &r);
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
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    int64_t max_rays,
    double *atom_out14,
    double *report_out9)
{
    return aim_integrate_attractor_basin_flat_impl(ctx, wfn, n_attractors, attractor_xyz, target, n_theta, n_phi,
                                                     tol_N, max_rays, atom_out14, report_out9, 0);
}

int32_t aim_integrate_attractor_basin_ray_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_attractors,
    const double *attractor_xyz,
    int32_t target,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    int64_t max_rays,
    double *atom_out14,
    double *report_out9)
{
    return aim_integrate_attractor_basin_flat_impl(ctx, wfn, n_attractors, attractor_xyz, target, n_theta, n_phi,
                                                     tol_N, max_rays, atom_out14, report_out9, 1);
}

int32_t aim_integrate_density_basins_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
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
    int32_t rc = aim_integrate_density_basins(ctx, wfn, NULL, n_theta, n_phi, tol_N, max_rays, max_basins, ar, r, &s);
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
    int32_t compute_iqa,
    double *out11)
{
    if (!wfn || !dir3 || !out11 || atom < 0 || atom >= wfn->n_atoms || !(tol_N > 0.0) || !(tol_E > 0.0)) {
        return AIM_ERR_ARG;
    }
    if (compute_iqa && wfn->pair_unavailable) return AIM_ERR_UNSUPPORTED;
    double len = dir3[0] * dir3[0] + dir3[1] * dir3[1] + dir3[2] * dir3[2];
    if (!(len > 0.0 && len < 1e12)) return AIM_ERR_ARG;
    double *att = (double *)malloc(4u * (size_t)wfn->n_atoms * sizeof(double));
    aim_wfn_field *u = (aim_wfn_field *)calloc(1, sizeof(aim_wfn_field));
    if (!att || !u) { free(att); free(u); return AIM_ERR_NOMEM; }
    aim_basin_field fd;
    int32_t rc = aim_wfn_basin_field(wfn, atom, compute_iqa, att, u, &fd);
    aim_ray_tol tol = {tol_N, tol_N < AIM_BASIN_TOL_L ? tol_N : AIM_BASIN_TOL_L, tol_E};
    aim_ray_accum a;
    memset(&a, 0, sizeof(a));
    if (rc == AIM_OK) {
        int32_t bad_balls = aim_basin_fit(wfn, &fd, att + 3 * wfn->n_atoms);
        if (bad_balls < 0) rc = bad_balls;
    }
    if (rc == AIM_OK) rc = aim_basin_integrate(NULL, wfn, &fd, NULL, 0.0, &tol, 0, 0, 0, dir3, &a, NULL);
    free(att);
    aim_wfn_field_free(u);
    if (rc != AIM_OK) return rc;
    out11[0] = a.N;
    out11[1] = a.dip[0]; out11[2] = a.dip[1]; out11[3] = a.dip[2];
    out11[4] = a.vol;
    out11[5] = a.G;
    out11[6] = a.K;
    out11[7] = a.V_IQA;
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
    aim_ray_tol tol = {tol_N, tol_N < AIM_BASIN_TOL_L ? tol_N : AIM_BASIN_TOL_L, 1.0};
    aim_ray_accum a;
    memset(&a, 0, sizeof(a));
    if (rc == AIM_OK) rc = aim_basin_integrate(ctx, NULL, &fd, NULL, 0.0, &tol, 0, 0, 0, dir3, &a, NULL);
    free(att);
    if (rc != AIM_OK) return rc;
    out11[0] = a.N;
    out11[1] = a.dip[0]; out11[2] = a.dip[1]; out11[3] = a.dip[2];
    out11[4] = a.vol;
    out11[5] = out11[6] = out11[7] = NAN; /* G, K and V_IQA need a wavefunction */
    out11[8] = a.err_N;
    out11[9] = out11[10] = NAN;
    return AIM_OK;
}

int32_t aim_integrate_atom_adaptive_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t atom,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    double tol_E,
    int64_t max_rays,
    int32_t compute_iqa,
    double *atom_out14,
    double *report_out9)
{
    if (!atom_out14 || !report_out9) return AIM_ERR_ARG;
    aim_atom_result ar;
    aim_basin_report r;
    int32_t rc = aim_integrate_atom_adaptive(ctx, wfn, atom, n_theta, n_phi, tol_N, tol_E, max_rays, compute_iqa,
                                               &ar, &r);
    if (rc != AIM_OK) return rc;
    aim_atom_flat(&ar, atom_out14);
    aim_report_flat(&r, report_out9);
    return AIM_OK;
}

int32_t aim_integrate_basins_tol_estimates(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    double tol_L,
    int32_t compute_iqa,
    aim_atom_result *atoms_out,
    aim_basin_error *errors_out,
    double *radial_error_E_estimate_out,
    double *angular_error_E_estimate_out)
{
    if (!wfn || !atoms_out || n_theta < 2 || n_phi < 4 || !(tol_N > 0.0) || !(tol_L > 0.0)) return AIM_ERR_ARG;
    int32_t status = AIM_OK;
    aim_report_progress(ctx, "basins", 0.0, 0, wfn->n_atoms, "starting ray integration");
    const double tol_e = aim_ctx_param_is_set_key(ctx, "basin.energy_tol")
        ? aim_ctx_param_f64_or(ctx, "basin.energy_tol", AIM_BASIN_TOL_E) : AIM_BASIN_TOL_E;
    const int64_t use_max_rays = aim_ctx_param_is_set_key(ctx, "basin.max_rays")
        ? aim_ctx_param_i64_or(ctx, "basin.max_rays", AIM_BASIN_MAX_RAYS) : AIM_BASIN_MAX_RAYS;
    const int32_t use_nt = aim_ctx_param_is_set_key(ctx, "basin.ray_ntheta")
        ? (int32_t)aim_ctx_param_i64_or(ctx, "basin.ray_ntheta", n_theta) : n_theta;
    const int32_t use_np = aim_ctx_param_is_set_key(ctx, "basin.ray_nphi")
        ? (int32_t)aim_ctx_param_i64_or(ctx, "basin.ray_nphi", n_phi) : n_phi;
    const double use_tol_N = aim_ctx_param_is_set_key(ctx, "basin.population_tolerance")
        ? aim_ctx_param_f64_or(ctx, "basin.population_tolerance", tol_N) : tol_N;
    const double use_tol_L = aim_ctx_param_is_set_key(ctx, "basin.laplacian_tol")
        ? aim_ctx_param_f64_or(ctx, "basin.laplacian_tol", tol_L) : tol_L;
    const int32_t c1_param = (ctx && aim_ctx_param_is_set_key(ctx, "basin.c1_symmetry"))
        ? (aim_ctx_param_i64_or(ctx, "basin.c1_symmetry", 0) != 0) : 0;
    aim_sym_group sym_grp;
    aim_sym_orbits sym_orb;
    memset(&sym_grp, 0, sizeof(sym_grp));
    memset(&sym_orb, 0, sizeof(sym_orb));
    int have_orbits = 0;
    if (!c1_param && wfn->n_atoms > 1 &&
        aim_sym_detect_wfn(ctx, wfn, &sym_grp) == AIM_OK &&
        sym_grp.n_ops > 1 &&
        aim_sym_build_orbits(&sym_grp, wfn->n_atoms, wfn->atom_xyz, 0.0, &sym_orb) == AIM_OK &&
        sym_orb.n_orbits < wfn->n_atoms) {
        have_orbits = 1;
    }

    for (int32_t a = 0; a < wfn->n_atoms; ++a) {
        if (have_orbits && sym_orb.site_rep[a] != a) continue;
        if (radial_error_E_estimate_out) radial_error_E_estimate_out[a] = NAN;
        if (angular_error_E_estimate_out) angular_error_E_estimate_out[a] = NAN;
        aim_basin_report r;
        int32_t rc = aim_integrate_atom_tol(ctx, wfn, a, use_nt, use_np, use_tol_N, use_tol_L, tol_e,
                                              use_max_rays, compute_iqa, &atoms_out[a], &r);
        if (rc != AIM_OK) {
            aim_sym_orbits_free(&sym_orb);
            aim_sym_group_free(&sym_grp);
            return rc;
        }
        if (compute_iqa) {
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
            if (compute_iqa) {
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
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    double tol_L,
    int32_t compute_iqa,
    aim_atom_result *atoms_out,
    aim_basin_error *errors_out)
{
    return aim_integrate_basins_tol_estimates(
        ctx, wfn, n_theta, n_phi, tol_N, tol_L, compute_iqa,
        atoms_out, errors_out, NULL, NULL);
}

int32_t aim_integrate_basins(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    aim_atom_result *atoms_out,
    double *delta_pair_out,
    double *summary_out)
{
    /* AIM_SYM_MAXIMAL: exact O(3) orbit projection with C1 parity opt-in */
    return aim_integrate_basins_sym(
        ctx, wfn, n_theta, n_phi, n_rad, compute_iqa,
        AIM_SYM_MAXIMAL, 1, atoms_out, NULL, delta_pair_out, summary_out);
}

int32_t aim_integrate_basins_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    double *atoms_flat_out,
    double *summary_out4)
{
    if (!wfn || !atoms_flat_out) return AIM_ERR_ARG;
    aim_atom_result *ar = (aim_atom_result *)calloc((size_t)wfn->n_atoms, sizeof(aim_atom_result));
    if (!ar) return AIM_ERR_NOMEM;
    int32_t rc = aim_integrate_basins(ctx, wfn, n_theta, n_phi, n_rad, compute_iqa, ar, NULL, summary_out4);
    if (rc == AIM_OK || rc == AIM_ERR_CONVERGE) {
        for (int32_t a = 0; a < wfn->n_atoms; ++a) aim_atom_flat(&ar[a], atoms_flat_out + 14 * a);
    }
    free(ar);
    return rc;
}
