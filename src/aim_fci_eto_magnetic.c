/*
 * Spin-averaged, intrinsic magnetic shielding of H2+ and HD+ through
 * order alpha^2, including finite masses. The scalar J=0 ground state
 * and axial-vector J=1 Sternheimer functions use products in the nuclear
 * separation and the two prolate electronic coordinates.
 *
 * K. Pachucki, Phys. Rev. A 108, 062806 (2023), Eqs. (10)-(19).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

enum {
    AIM_MAG_GRID = 28,
    AIM_MAG_MODES = 23,
    AIM_MAG_XI = 12,
    AIM_MAG_ETA = 8,
    AIM_MAG_NB = AIM_MAG_XI * AIM_MAG_ETA
};

typedef struct {
    double mass[3], spin_g[3];
    int32_t nt;
    double *theta, *tw;
    double *angular[2], *angular_dt[2];
} aim_magnetic_quadrature;

typedef struct {
    double electron_rho[3], electron_z[3], tilt[3], radial[3];
} aim_magnetic_gradient;

static int32_t aim_mag_theta_probe(double theta, double *f_out, void *user)
{
    (void)user;
    double ang[AIM_MAG_ETA], dang[AIM_MAG_ETA];
    aim_eto_prolate_angular(AIM_MAG_ETA, 0, theta, ang, dang);
    double st = sin(theta), ct = cos(theta);
    double p_top = ang[AIM_MAG_ETA - 1], p_mid = ang[AIM_MAG_ETA / 2];
    f_out[0] = st * (p_top * p_top + p_mid * p_mid + 0.05 / (1.002 - ct) + 0.05 / (1.002 + ct));
    return AIM_OK;
}

static int32_t aim_mag_u_probe(double u, double *f_out, void *user)
{
    double zeta = *(const double *)user;
    double rad[AIM_MAG_XI], du[AIM_MAG_XI];
    aim_eto_prolate_radial(AIM_MAG_XI, 0, zeta, u, rad, du);
    double su = sinh(u), cu = cosh(u);
    double r_top = rad[AIM_MAG_XI - 1], r_mid = rad[AIM_MAG_XI / 2];
    f_out[0] = su * (cu * cu) * (r_top * r_top + r_mid * r_mid + exp(-30.0 * (cu - 1.0)));
    return AIM_OK;
}

static void aim_mag_quad_free(aim_magnetic_quadrature *quad)
{
    if (!quad) return;
    free(quad->theta);
    free(quad->tw);
    free(quad->angular[0]);
    free(quad->angular[1]);
    free(quad->angular_dt[0]);
    free(quad->angular_dt[1]);
    quad->theta = NULL;
    quad->tw = NULL;
    quad->angular[0] = NULL;
    quad->angular[1] = NULL;
    quad->angular_dt[0] = NULL;
    quad->angular_dt[1] = NULL;
    quad->nt = 0;
}

static int32_t aim_mag_setup(int hd, aim_magnetic_quadrature *quad)
{
    memset(quad, 0, sizeof(*quad));
    const double proton = AIM_M_PROTON_AU, deuteron = AIM_M_DEUTERON_AU;
    quad->mass[0] = proton;
    quad->mass[1] = hd ? deuteron : proton;
    quad->mass[2] = 1.0;
    quad->spin_g[0] = AIM_G_PROTON;
    /* g uses the magneton of the observed particle. The deuteron has
     * spin 1 and its tabulated magnetic moment is in nuclear magnetons. */
    quad->spin_g[1] = hd ? AIM_G_DEUTERON * deuteron / proton : quad->spin_g[0];
    quad->spin_g[2] = 2.0;
    static const double splits[] = {0.025, 0.5 * AIM_PI, AIM_PI - 0.025};
    const aim_quad_1d_opts th_opts = {1e-11, 1e-11, 12, 10, 1, 3, splits};
    int32_t rc = aim_quad_build_rule_1d(
        NULL, 0.0, AIM_PI, 1, aim_mag_theta_probe, NULL, &th_opts,
        &quad->nt, &quad->theta, &quad->tw, NULL);
    if (rc != AIM_OK || quad->nt <= 0) {
        aim_mag_quad_free(quad);
        return (rc == AIM_OK) ? AIM_ERR_CONVERGE : rc;
    }
    const size_t ang_sz = (size_t)quad->nt * (size_t)AIM_MAG_ETA;
    for (int m = 0; m < 2; ++m) {
        quad->angular[m] = (double *)calloc(ang_sz, sizeof(double));
        quad->angular_dt[m] = (double *)calloc(ang_sz, sizeof(double));
        if (!quad->angular[m] || !quad->angular_dt[m]) {
            aim_mag_quad_free(quad);
            return AIM_ERR_NOMEM;
        }
    }
    for (int m = 0; m <= 1; m++)
        for (int32_t i = 0; i < quad->nt; i++) {
            double theta = quad->theta[i];
            double *a = quad->angular[m] + (size_t)i * AIM_MAG_ETA;
            double *dt = quad->angular_dt[m] + (size_t)i * AIM_MAG_ETA;
            aim_eto_prolate_angular(AIM_MAG_ETA, m, theta, a, dt);
            if (m)
                for (int j = 0; j < AIM_MAG_ETA; j++) {
                    dt[j] = cos(theta) * a[j] + sin(theta) * dt[j];
                    a[j] *= sin(theta);
                }
        }
    return AIM_OK;
}

/* Components multiply {b,d_u b,d_theta b}. The physical wavefunction
 * has radial measure R^2 dR and amplitude u(R)/R. Its axial derivative
 * includes -b/R and the derivative of the R-dependent prolate exponent.
 * The scalar and vector sectors transform covariantly under rotations. */
static aim_magnetic_gradient aim_mag_gradient(int m, double R, double zeta, double u, double theta)
{
    double a = 0.5 * R, cu = cosh(u), su = sinh(u), ct = cos(theta), st = sin(theta);
    double rho = a * su * st, z = a * cu * ct, den = a * (cu * cu - ct * ct);
    double radial_scale = 0.5 * (1. + (1. - a) * exp(-a)) / zeta * (cu - 1.) / su;
    aim_magnetic_gradient g = {
        {0, cu * st / den, su * ct / den}, {0, su * ct / den, -cu * st / den}, {0, 0, 0}, {0, 0, 0}};
    for (int h = 0; h < 3; h++) {
        g.tilt[h] = (rho * g.electron_z[h] - z * g.electron_rho[h]) / R;
        g.radial[h] = -(rho * g.electron_rho[h] + z * g.electron_z[h]) / R;
    }
    g.radial[0] = -1. / R - m * radial_scale * cu / su;
    g.radial[1] += radial_scale;
    return g;
}

static const double aim_mag_electronic_gradient[3] = {-.5, -.5, 1.};
static const double aim_mag_nuclear_gradient[3] = {-1., 1., 0.};
static const double aim_mag_charge[3] = {1., 1., -1.};

static void aim_mag_metric(int m, double R, double rho, double z, double weight, double potential,
                           const double mass[3], const aim_magnetic_gradient *g, double metric[10])
{
    double gram[3][3] = {{0}};
    for (int atom = 0; atom < 3; atom++) {
        double e = aim_mag_electronic_gradient[atom], r = aim_mag_nuclear_gradient[atom];
        double f = weight / (2. * mass[atom]);
        double dx[3], dz[3];
        for (int h = 0; h < 3; h++) {
            dx[h] = e * g->electron_rho[h] + r * g->tilt[h];
            dz[h] = e * g->electron_z[h] + r * g->radial[h];
            metric[6 + h] += f * r * dz[h];
        }
        for (int h = 0; h < 3; h++)
            for (int j = h; j < 3; j++)
                gram[h][j] += f * (dx[h] * dx[j] + dz[h] * dz[j]);
        if (m) {
            /* Vector response e_phi b has both in-plane and axial
             * derivatives when the internuclear axis tilts towards y. */
            double a = (-e + r * z / R) / rho, b = -r / R;
            gram[0][0] += f * (a * a + b * b);
        }
        metric[9] += f * r * r;
    }
    metric[0] = gram[0][0] + weight * potential;
    metric[1] = gram[0][1];
    metric[2] = gram[0][2];
    metric[3] = gram[1][1];
    metric[4] = gram[1][2];
    metric[5] = gram[2][2];
}

static double aim_mag_dot3(const double a[3], const double b[3])
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

/* Mixed coefficient of B and the observed spin's magnetic moment before
 * multiplying by alpha^2. All positions are relative to the same center
 * of mass. grad_N is the complete nuclear derivative in Cartesian space. */
static void aim_mag_operators(const aim_magnetic_quadrature *q, double R, double rho, double z, double weight,
                              const aim_magnetic_gradient *g, const double values[4], double direct[3],
                              double fields[4])
{
    double psi = values[0], dx = aim_mag_dot3(g->electron_rho, values),
           dz = aim_mag_dot3(g->electron_z, values);
    double tilt = aim_mag_dot3(g->tilt, values), dr = aim_mag_dot3(g->radial, values) + values[3];
    double grad[3][2], position[3][2] = {{0, -.5 * R}, {0, .5 * R}, {rho, z}}, dip[2] = {0}, D[3][2];
    double M = q->mass[0] + q->mass[1] + 1.;
    for (int i = 0; i < 3; i++) {
        grad[i][0] = aim_mag_electronic_gradient[i] * dx + aim_mag_nuclear_gradient[i] * tilt;
        grad[i][1] = aim_mag_electronic_gradient[i] * dz + aim_mag_nuclear_gradient[i] * dr;
    }
    for (int ax = 0; ax < 2; ax++) {
        double cm = 0;
        for (int i = 0; i < 3; i++)
            cm += q->mass[i] * position[i][ax] / M;
        for (int i = 0; i < 3; i++) {
            position[i][ax] -= cm;
            dip[ax] += aim_mag_charge[i] * position[i][ax];
        }
        for (int i = 0; i < 3; i++)
            D[i][ax] = aim_mag_charge[i] * position[i][ax] + q->mass[i] * dip[ax] / M;
    }
    for (int i = 0; i < 3; i++)
        fields[0] -=
            .5 * aim_mag_charge[i] / q->mass[i] * (position[i][1] * grad[i][0] - position[i][0] * grad[i][1]);
    for (int a = 0; a < 3; a++) {
        double mass = q->mass[a], gspin = q->spin_g[a], h = (gspin - 1.) / (gspin * mass);
        double seagull = 0.;
        for (int b = 0; b < 3; b++)
            if (b != a) {
                double x = position[a][0] - position[b][0], axial = position[a][1] - position[b][1];
                double dist = hypot(x, axial), pref = aim_mag_charge[b] / (dist * dist * dist);
                seagull -=
                    pref *
                    (x * (D[b][0] / q->mass[b] - h * D[a][0]) + axial * (D[b][1] / q->mass[b] - h * D[a][1])) /
                    3.;
                fields[a + 1] += pref * (axial * (grad[b][0] / q->mass[b] - h * grad[a][0]) -
                                         x * (grad[b][1] / q->mass[b] - h * grad[a][1]));
            }
        double velocity =
            (grad[a][0] * grad[a][0] + grad[a][1] * grad[a][1]) * (4. + gspin) / (6. * gspin * mass * mass);
        direct[a] += weight * (psi * psi * seagull + velocity);
    }
}

/* Contract the scalar ground's electronic radial factors at fixed u.
 * Applying the angular values and derivatives to these three rows gives
 * psi, d_u psi, d_theta psi, and the nuclear amplitude derivative. */
static void aim_mag_ground_row(const double *wf, const double *dwf, const double radial[AIM_MAG_XI],
                               const double du[AIM_MAG_XI], double row[3][AIM_MAG_ETA])
{
    for (int p = 0; p < AIM_MAG_XI; p++)
        for (int q = 0; q < AIM_MAG_ETA; q++) {
            int i = p * AIM_MAG_ETA + q;
            row[0][q] += wf[i] * radial[p];
            row[1][q] += wf[i] * du[p];
            row[2][q] += dwf[i] * radial[p];
        }
}

/* Factor D(H - shift S)D; h == NULL requests D S D instead. A rejected
 * pivot leaves the leading Cholesky triangle and the solved pivot row. */
static int32_t aim_mag_factor(int32_t n, const double *h, const double *s, double shift, const double *d,
                              double *l, int32_t *pivot)
{
    for (int32_t i = 0; i < n; ++i) {
        double *row = l + (size_t)i * n;
        for (int32_t j = 0; j <= i; ++j) {
            size_t ij = (size_t)i * n + j;
            double v = h ? h[ij] - shift * s[ij] : s[ij];
            v = (v * d[i]) * d[j];
            if (!isfinite(v))
                return AIM_ERR_RANGE;
            row[j] = v;
        }
    }
    return aim_dpotrf(n, l, pivot);
}

/* A second or later RHS reuses the same shifted factor. */
static void aim_mag_inverse(int32_t n, const double *l, const double *d, const double *rhs, double *x)
{
    for (int32_t i = 0; i < n; ++i) x[i] = d[i] * rhs[i];
    if (aim_dpotrs(n, 1, l, x, x) != AIM_OK) {
        for (int32_t i = 0; i < n; ++i) x[i] = NAN;
        return;
    }
    for (int32_t i = 0; i < n; ++i) x[i] *= d[i];
}

/* A failed pivot gives a negative-curvature direction of H - shift S.
 * This restarts a seed that has accidentally converged to an excited state. */
static void aim_mag_negative_direction(int32_t n, int32_t k, const double *l, const double *d, double *x)
{
    memset(x, 0, (size_t)n * sizeof(*x));
    x[k] = 1.0;
    for (int32_t i = 0; i < k; ++i)
        x[i] = -l[(size_t)k * n + i];
    for (int32_t i = k; i-- > 0;) {
        x[i] /= l[(size_t)i * n + i];
        for (int32_t j = 0; j < i; ++j)
            x[j] -= l[(size_t)i * n + j] * x[i];
    }
    for (int32_t i = 0; i <= k; ++i)
        x[i] *= d[i];
}

static int32_t aim_mag_rayleigh(int32_t n, const double *h, const double *s, const double *d, double *x,
                                double *hx, double *sx, double *energy, double *residual)
{
    double norm = 0.0, e = 0.0;
    if (aim_dgemv(0, n, n, 1.0, h, x, 0.0, hx) != AIM_OK ||
        aim_dgemv(0, n, n, 1.0, s, x, 0.0, sx) != AIM_OK) return AIM_ERR_RANGE;
    for (int32_t i = 0; i < n; ++i) {
        norm += x[i] * sx[i];
        e += x[i] * hx[i];
    }
    if (!(norm > 0.0) || !isfinite(norm))
        return AIM_ERR_CONVERGE;
    e /= norm;
    double r = 0.0, b = 0.0, f = 1.0 / sqrt(norm);
    for (int32_t i = 0; i < n; ++i) {
        r = hypot(r, d[i] * (hx[i] - e * sx[i]));
        b = hypot(b, d[i] * sx[i]);
        x[i] *= f;
        sx[i] *= f;
    }
    *energy = e;
    *residual = r / b;
    return isfinite(*energy) && isfinite(*residual) ? AIM_OK : AIM_ERR_RANGE;
}

static int32_t aim_mag_lowest(int32_t n, const double *h, const double *s, double initial_shift,
                              const double *guess, double tol, double *energy, double *out)
{
    if (n <= 0 || !h || !s || !energy || !out || !isfinite(initial_shift) || !(tol > 0.0) || !isfinite(tol))
        return AIM_ERR_ARG;
    size_t m = (size_t)n;
    if (m > SIZE_MAX / sizeof(double) / m || m > SIZE_MAX / (4 * sizeof(double)))
        return AIM_ERR_RANGE;
    double *l = malloc(m * m * sizeof(*l));
    double *v = malloc(4 * m * sizeof(*v));
    if (!l || !v) {
        free(l);
        free(v);
        return AIM_ERR_NOMEM;
    }
    double *d = v, *x = d + m, *sx = x + m, *hx = sx + m;
    int32_t rc = AIM_ERR_ARG, pivot = 0;
    for (int32_t i = 0; i < n; ++i) {
        double sii = s[(size_t)i * n + i];
        if (!(sii > 0.0) || !isfinite(sii))
            goto done;
        d[i] = 1.0 / sqrt(sii);
        x[i] = guess ? guess[i] : d[i];
        if (!isfinite(x[i]))
            goto done;
        for (int32_t j = 0; j <= i; ++j) {
            size_t ij = (size_t)i * n + j, ji = (size_t)j * n + i;
            if (!isfinite(h[ij]) || !isfinite(s[ij]) || h[ij] != h[ji] || s[ij] != s[ji])
                goto done;
        }
    }
    rc = aim_mag_factor(n, NULL, s, 0.0, d, l, &pivot);
    if (rc != AIM_OK)
        goto done;
    double shift = initial_shift;
    double step = 0.001 * fmax(1.0, fabs(shift));
    for (int k = 0; k < 64; ++k) {
        rc = aim_mag_factor(n, h, s, shift, d, l, &pivot);
        if (rc != AIM_ERR_CONVERGE)
            break;
        aim_mag_negative_direction(n, pivot, l, d, x);
        shift -= step;
        step *= 2.0;
    }
    if (rc != AIM_OK)
        goto done;
    double e = 0.0, r = 0.0;
    for (int sweep = 0; sweep < 40; ++sweep) {
        rc = aim_mag_rayleigh(n, h, s, d, x, hx, sx, &e, &r);
        if (rc != AIM_OK)
            goto done;
        for (int k = 0; k < 12; ++k) {
            if (r <= tol && e >= shift - tol && e - shift <= tol) {
                *energy = e;
                memcpy(out, x, m * sizeof(*out));
                goto done;
            }
            if (r <= tol)
                break;
            aim_mag_inverse(n, l, d, sx, x);
            rc = aim_mag_rayleigh(n, h, s, d, x, hx, sx, &e, &r);
            if (rc != AIM_OK)
                goto done;
        }
        /* Positive definiteness of H - (E - tol/2)S certifies that no
         * omitted lower eigenvalue is farther than tol below the Ritz value.
         * If that shift is above the true bottom, back off inside the bracket. */
        double trial = e - 0.5 * tol;
        if (!(trial > shift))
            continue;
        for (int k = 0; k < 64; ++k) {
            rc = aim_mag_factor(n, h, s, trial, d, l, &pivot);
            if (rc != AIM_ERR_CONVERGE)
                break;
            if (k == 0 && r <= tol)
                aim_mag_negative_direction(n, pivot, l, d, x);
            trial = shift + 0.5 * (trial - shift);
            if (!(trial > shift))
                goto done;
        }
        if (rc != AIM_OK)
            goto done;
        shift = trial;
    }
    rc = AIM_ERR_CONVERGE;
done:
    free(v);
    free(l);
    return rc;
}

/* Transform the local electronic weak forms to sine and cosine moments.
 * Products of two sine functions, or of a sine and its derivative, involve
 * only their frequency sum and difference. The nuclear derivative does
 * not vanish at either Dirichlet wall and uses both half-weight endpoints. */
static int32_t aim_joint_magnetic_matrix(int32_t grid, int32_t modes, int32_t nb, double width,
                                         double inverse_mass_half, const double *local, const double *endpoint,
                                         double *hamiltonian, double *overlap)
{
    if (grid <= 0 || modes <= 0 || nb <= 0 || modes > (INT32_MAX - 1) / 2 || nb > INT32_MAX / nb ||
        modes > INT32_MAX / nb || !local || !endpoint || !hamiltonian) return AIM_ERR_ARG;
    int32_t dim = modes * nb, frequencies = 2 * modes + 1, block = nb * nb;
    if ((size_t)grid > SIZE_MAX / (size_t)block ||
        (size_t)frequencies > SIZE_MAX / (size_t)block ||
        (size_t)frequencies > SIZE_MAX / (size_t)grid) return AIM_ERR_RANGE;
    size_t panel_count = (size_t)grid * (size_t)block;
    size_t moment_count = (size_t)frequencies * block;
    size_t trig_count = (size_t)frequencies * grid;
    if (panel_count > SIZE_MAX / (3u * sizeof(double)) ||
        moment_count > SIZE_MAX / (3u * sizeof(double)) || trig_count > SIZE_MAX / (2u * sizeof(double)))
        return AIM_ERR_RANGE;
    double *moments = malloc(3 * moment_count * sizeof(*moments));
    double *trig = malloc(2 * trig_count * sizeof(*trig));
    double *packed = malloc(3 * panel_count * sizeof(*packed));
    if (!moments || !trig || !packed) {
        free(moments);
        free(trig);
        free(packed);
        return AIM_ERR_NOMEM;
    }
    double *cosine = trig, *sine = trig + trig_count;
    double weight = 1.0 / ((double)grid + 1.0);
    for (int32_t k = 0; k < frequencies; ++k)
        for (int32_t j = 0; j < grid; ++j) {
            double angle = AIM_PI * k * (j + 1.0) * weight;
            cosine[(size_t)k * grid + j] = weight * cos(angle);
            sine[(size_t)k * grid + j] = weight * sin(angle);
        }
    for (int32_t part = 0; part < 3; ++part) {
        double *part_packed = packed + (size_t)part * panel_count;
        for (int32_t j = 0; j < grid; ++j)
            memcpy(part_packed + (size_t)j * block, local + ((size_t)3 * j + part) * block,
                   (size_t)block * sizeof(*packed));
    }
    const double *a_batch[3] = {cosine, sine, cosine};
    const double *b_batch[3] = {packed, packed + panel_count, packed + 2u * panel_count};
    double *c_batch[3] = {moments, moments + moment_count, moments + 2u * moment_count};
    int32_t rc = aim_dgemm_batch(0, 0, frequencies, block, grid, 3, 1.0,
                                 a_batch, b_batch, 0.0, c_batch);
    free(packed);
    free(trig);
    if (rc != AIM_OK) {
        free(moments);
        return rc;
    }
    const double *value = moments, *cross = moments + moment_count, *kinetic = cross + moment_count;
    double omega = AIM_PI / width;
    for (int32_t a = 1; a <= modes; ++a) {
        double qa = a * omega;
        for (int32_t b = 1; b <= a; ++b) {
            double qb = b * omega;
            size_t diff = (size_t)(a - b) * block, sum = (size_t)(a + b) * block;
            double parity = (a + b) % 2 ? -1.0 : 1.0;
            for (int32_t e = 0; e < nb; ++e) {
                int32_t row = (a - 1) * nb + e;
                int32_t count = a == b ? e + 1 : nb;
                for (int32_t f = 0; f < count; ++f) {
                    int32_t col = (b - 1) * nb + f;
                    size_t ef = (size_t)e * nb + f, fe = (size_t)f * nb + e;
                    size_t ij = (size_t)row * dim + col, ji = (size_t)col * dim + row;
                    double dd = kinetic[diff + ef] + kinetic[sum + ef] +
                                weight * (endpoint[ef] + parity * endpoint[block + ef]);
                    double h = value[diff + ef] - value[sum + ef] + qa * qb * dd +
                               qb * (cross[sum + ef] + cross[diff + ef]) +
                               qa * (cross[sum + fe] - cross[diff + fe]);
                    hamiltonian[ij] = hamiltonian[ji] = h;
                    if (overlap) {
                        /* The coefficient of two radial derivatives is
                         * (1/2mu) times the electronic overlap at this R. */
                        double s = (kinetic[diff + ef] - kinetic[sum + ef]) / inverse_mass_half;
                        overlap[ij] = overlap[ji] = s;
                    }
                }
            }
        }
    }
    free(moments);
    return AIM_OK;
}

/* local[j][0..2] holds electronic value/value, value/derivative, and
 * derivative/derivative blocks. source[j][0..3] contains the field source
 * and the moment source of each of the three particles. The scalar solve
 * returns normalized coefficients for the interior discrete radial measure. */
static int32_t aim_joint_magnetic_radial(int32_t grid, int32_t modes, int32_t nb, double width,
                                         double inverse_mass_half, const double *local, const double *endpoint,
                                         const double *source, double *energy, double *wf, double *derivative,
                                         double moments[3], double *fundamental_cm1)
{
    if (!local || !endpoint || !(width > 0.0) || !isfinite(width) || !(inverse_mass_half > 0.0) ||
        !isfinite(inverse_mass_half) || grid < 1 || modes < 1 || modes > grid || nb < 1 ||
        (source ? !moments : (!energy || !wf || !derivative)))
        return AIM_ERR_ARG;
    if (modes > (INT32_MAX - 1) / 2 || nb > INT32_MAX / nb || modes > INT32_MAX / nb)
        return AIM_ERR_RANGE;
    int32_t dim = modes * nb, block = nb * nb, frequencies = 2 * modes + 1;
    const size_t limit = SIZE_MAX / sizeof(double);
    if ((size_t)dim > limit / (size_t)dim || (size_t)dim > limit / 4 ||
        (size_t)grid > limit / 3 / (size_t)block || (size_t)frequencies > limit / 3 / (size_t)block ||
        (size_t)frequencies > limit / 2 / (size_t)grid || (size_t)grid > limit / 4 / (size_t)nb)
        return AIM_ERR_RANGE;
    size_t square = (size_t)dim * dim;
    double *h = malloc(square * sizeof(*h));
    double *s = source ? NULL : malloc(square * sizeof(*s));
    double *x = malloc((source ? (size_t)4 * dim : (size_t)dim) * sizeof(*x));
    double *rhs = source ? calloc((size_t)4 * dim, sizeof(*rhs)) : NULL;
    if (!h || (!source && !s) || !x || (source && !rhs)) {
        free(h);
        free(s);
        free(x);
        free(rhs);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = aim_joint_magnetic_matrix(grid, modes, nb, width, inverse_mass_half, local, endpoint, h, s);
    if (rc != AIM_OK)
        goto done;
    double scale = sqrt(2.0 / ((double)grid + 1.0));
    if (!source) {
        /* Initial spectral shift for the hydrogen molecular ions. The
         * factorization tests the shift against the computed Hamiltonian. */
        rc = aim_mag_lowest(dim, h, s, -0.600, NULL, 1e-10, energy, x);
        if (rc != AIM_OK)
            goto done;
        if (fundamental_cm1) {
            /* Lift the normalized ground state with a rank-one projector in
             * the overlap metric. All states orthogonal to it retain their
             * eigenvalues, so the certified minimum is the first excitation
             * when it lies strictly below the shifted ground state. */
            const double lift_ha = 0.030;
            double *sx = malloc((size_t)dim * sizeof(*sx));
            if (!sx) {
                rc = AIM_ERR_NOMEM;
                goto done;
            }
            rc = aim_dgemv(0, dim, dim, 1.0, s, x, 0.0, sx);
            if (rc == AIM_OK)
                for (int32_t i = 0; i < dim; ++i)
                    for (int32_t j = 0; j <= i; ++j) {
                        size_t ij = (size_t)i * dim + j, ji = (size_t)j * dim + i;
                        double updated = h[ij] + lift_ha * (sx[i] * sx[j]);
                        h[ij] = h[ji] = updated;
                    }
            free(sx);
            if (rc != AIM_OK)
                goto done;
            double first_energy;
            rc = aim_mag_lowest(dim, h, s, *energy, NULL, 1e-10, &first_energy, x);
            if (rc == AIM_OK) {
                double gap = first_energy - *energy;
                if (!(gap > 0.0 && gap < lift_ha - 1e-9))
                    rc = AIM_ERR_CONVERGE;
                else
                    *fundamental_cm1 = gap * AIM_HARTREE_TO_CM1;
            }
            goto done;
        }
        memset(wf, 0, (size_t)grid * nb * sizeof(*wf));
        memset(derivative, 0, (size_t)grid * nb * sizeof(*derivative));
    }
    for (int32_t a = 0; a < modes; ++a) {
        double wave_number = AIM_PI * (a + 1.0) / width;
        for (int32_t j = 0; j < grid; ++j) {
            double angle = AIM_PI * (a + 1.0) * (j + 1.0) / ((double)grid + 1.0);
            double u = scale * sin(angle);
            if (source) {
                for (int32_t p = 0; p < 4; ++p) {
                    const double *src = source + ((size_t)j * 4 + p) * nb;
                    for (int32_t e = 0; e < nb; ++e)
                        rhs[((size_t)a * nb + e) * 4 + p] += u * src[e];
                }
            } else {
                double du = scale * wave_number * cos(angle);
                for (int32_t e = 0; e < nb; ++e) {
                    double c = x[(size_t)a * nb + e];
                    wf[(size_t)j * nb + e] += u * c;
                    derivative[(size_t)j * nb + e] += du * c;
                }
            }
        }
    }
    if (source) {
        rc = aim_cholesky_solve(dim, 4, h, rhs, x);
        if (rc == AIM_OK) {
            double mixed[3] = {0.0, 0.0, 0.0};
            for (int32_t p = 0; p < 3; ++p) {
                double reverse = 0.0, magnitude = 0.0;
                for (int32_t i = 0; i < dim; ++i) {
                    size_t row = (size_t)4 * i;
                    double a = x[row] * rhs[row + p + 1];
                    double b = rhs[row] * x[row + p + 1];
                    mixed[p] += a;
                    reverse += b;
                    magnitude += fabs(a) + fabs(b);
                }
                if (!isfinite(mixed[p]) || !isfinite(reverse) || !isfinite(magnitude))
                    rc = AIM_ERR_RANGE;
                else if (fabs(reverse - mixed[p]) > 1e-10 * (1.0 + magnitude))
                    rc = AIM_ERR_CONVERGE;
            }
            if (rc == AIM_OK)
                memcpy(moments, mixed, sizeof(mixed));
        }
    }
done:
    free(h);
    free(s);
    free(x);
    free(rhs);
    return rc;
}

/* Accumulate the full row-major H00, H01 and H11 blocks for one u node.
 * The caller includes the integration weights in metrics. The basis index
 * is radial*na + angular. Regular vector factors are included by the caller
 * in the separated values, derivatives and metric. */
static void aim_mag_tensor_accumulate(int nx, int na, int32_t nt,
                                      const double *radial_value, const double *radial_du,
                                      const double *angular, const double *angular_dt,
                                      const double *metrics, double *blocks)
{
    double vv[8][8] = {{0}}, uv[8][8] = {{0}}, uu[8][8] = {{0}};
    double vr[8][8] = {{0}}, ur[8][8] = {{0}}, rr[8][8] = {{0}};

    /* H00 contains a symmetric bilinear form of v, du and dt. Collect
     * row and column dt terms here, since dt preserves the radial factor.
     * uv stores the left-du/right-value combination; its transpose gives vu.
     * H01 has a derivative only on the left and need not be symmetric. */
    for (int32_t t = 0; t < nt; ++t) {
        const double *y = angular + (size_t)t * (size_t)na;
        const double *dy = angular_dt + (size_t)t * (size_t)na;
        const double *m = metrics + (size_t)t * 10u;
        for (int a = 0; a < na; ++a) {
            double vv_y = m[0] * y[a] + m[2] * dy[a];
            double vv_dy = m[2] * y[a] + m[5] * dy[a];
            double uv_y = m[1] * y[a], uv_dy = m[4] * y[a], uu_y = m[3] * y[a];
            double vr_y = m[6] * y[a] + m[8] * dy[a], ur_y = m[7] * y[a], rr_y = m[9] * y[a];
            for (int b = 0; b < na; ++b) {
                vv[a][b] += vv_y * y[b] + vv_dy * dy[b];
                uv[a][b] += uv_y * y[b] + uv_dy * dy[b];
                uu[a][b] += uu_y * y[b];
                vr[a][b] += vr_y * y[b];
                ur[a][b] += ur_y * y[b];
                rr[a][b] += rr_y * y[b];
            }
        }
    }

    int n = nx * na;
    double *h00 = blocks, *h01 = h00 + n * n, *h11 = h01 + n * n;
    for (int p = 0; p < nx; ++p) {
        for (int q = 0; q < nx; ++q) {
            double value = radial_value[p] * radial_value[q], du = radial_du[p] * radial_du[q];
            double left = radial_du[p] * radial_value[q], right = radial_value[p] * radial_du[q];
            for (int a = 0; a < na; ++a) {
                int offset = (p * na + a) * n + q * na;
                for (int b = 0; b < na; ++b) {
                    h00[offset + b] += value * vv[a][b] + du * uu[a][b] + left * uv[a][b] + right * uv[b][a];
                    h01[offset + b] += value * vr[a][b] + left * ur[a][b];
                    h11[offset + b] += value * rr[a][b];
                }
            }
        }
    }
}

/* The ten radial panels follow the Coulomb foci in zeta*(xi-1).
 * The two endpoint evaluations supply only the radial kinetic metric. */
static int32_t aim_mag_slice(const aim_magnetic_quadrature *quad, int sector, double R, double energy,
                             const double *wf, const double *dwf, double *local, double *source,
                             double direct[3], int endpoint)
{
    double a = .5 * R, zeta = a * (1. + exp(-a));
    const double t_edges[] = {0.0, 2.0e-4, 0.03, 0.8, 10.0, 70.0};
    double edges[6];
    for (int j = 0; j <= 5; j++)
        edges[j] = 2. * asinh(sqrt(.5 * t_edges[j] / zeta));
    const aim_quad_1d_opts u_opts = {1e-11, 1e-11, 12, 10, 1, 4, edges + 1};
    int32_t n_u = 0;
    double *u = NULL, *uw = NULL;
    int32_t rc = aim_quad_build_rule_1d(
        NULL, edges[0], edges[5], 1, aim_mag_u_probe, &zeta, &u_opts, &n_u, &u, &uw, NULL);
    if (rc != AIM_OK || n_u <= 0) {
        free(u); free(uw);
        return (rc == AIM_OK) ? AIM_ERR_CONVERGE : rc;
    }
    double *metrics = (double *)malloc((size_t)quad->nt * 10u * sizeof(double));
    if (!metrics) {
        free(u); free(uw);
        return AIM_ERR_NOMEM;
    }
    for (int32_t iu = 0; iu < n_u; iu++) {
        double cu = cosh(u[iu]), su = sinh(u[iu]), rad[AIM_MAG_XI], du[AIM_MAG_XI];
        double row[3][AIM_MAG_ETA] = {{0}};
        if (source) {
            aim_eto_prolate_radial(AIM_MAG_XI, 0, zeta, u[iu], rad, du);
            aim_mag_ground_row(wf, dwf, rad, du, row);
        }
        aim_eto_prolate_radial(AIM_MAG_XI, sector, zeta, u[iu], rad, du);
        if (sector)
            for (int p = 0; p < AIM_MAG_XI; p++) {
                du[p] = cu * rad[p] + su * du[p];
                rad[p] *= su;
            }
        memset(metrics, 0, (size_t)quad->nt * 10u * sizeof(double));
        double angular_source[4][AIM_MAG_ETA] = {{0}};
        for (int32_t it = 0; it < quad->nt; it++) {
            double th = quad->theta[it], ct = cos(th), st = sin(th);
            double rho = a * su * st, z = a * cu * ct,
                   weight = 2. * AIM_PI * (a * a * a) * (cu * cu - ct * ct) * su * st * uw[iu] * quad->tw[it];
            double V = 1. / R - 1. / (a * (cu + ct)) - 1. / (a * (cu - ct));
            aim_magnetic_gradient g = aim_mag_gradient(sector, R, zeta, u[iu], th);
            double *mp = metrics + (size_t)it * 10u;
            if (endpoint) {
                mp[9] = weight * (.5 / quad->mass[0] + .5 / quad->mass[1]);
            } else {
                aim_mag_metric(sector, R, rho, z, weight, V - energy, quad->mass, &g, mp);
            }
            if (source) {
                double values[4] = {0}, fields[4] = {0};
                const double *y0 = quad->angular[0] + (size_t)it * AIM_MAG_ETA;
                const double *dy0 = quad->angular_dt[0] + (size_t)it * AIM_MAG_ETA;
                const double *y1 = quad->angular[1] + (size_t)it * AIM_MAG_ETA;
                for (int l = 0; l < AIM_MAG_ETA; l++) {
                    double y = y0[l];
                    values[0] += row[0][l] * y;
                    values[1] += row[1][l] * y;
                    values[2] += row[0][l] * dy0[l];
                    values[3] += row[2][l] * y;
                }
                g = aim_mag_gradient(0, R, zeta, u[iu], th);
                aim_mag_operators(quad, R, rho, z, weight, &g, values, direct, fields);
                for (int field = 0; field < 4; field++)
                    for (int l = 0; l < AIM_MAG_ETA; l++)
                        angular_source[field][l] += weight * fields[field] * y1[l];
            }
        }
        aim_mag_tensor_accumulate(AIM_MAG_XI, AIM_MAG_ETA, quad->nt, rad, du,
                                  quad->angular[sector], quad->angular_dt[sector],
                                  metrics, local);
        if (source)
            for (int f = 0; f < 4; f++)
                for (int p = 0; p < AIM_MAG_XI; p++)
                    for (int l = 0; l < AIM_MAG_ETA; l++)
                        source[f * AIM_MAG_NB + p * AIM_MAG_ETA + l] += rad[p] * angular_source[f][l];
    }
    free(metrics);
    free(u);
    free(uw);
    return AIM_OK;
}

static int32_t aim_eto_joint_pauli(int32_t is_hd_plus, aim_eto_joint3_summary *out, double *fundamental_cm1)
{
    if (!out || (is_hd_plus != 0 && is_hd_plus != 1))
        return AIM_ERR_ARG;
    aim_magnetic_quadrature quad;
    int32_t rc = aim_mag_setup(is_hd_plus, &quad);
    if (rc != AIM_OK)
        return rc;
    const size_t block = AIM_MAG_NB * AIM_MAG_NB, grid_basis = AIM_MAG_GRID * AIM_MAG_NB;
    double *local = calloc(3 * AIM_MAG_GRID * block, sizeof(*local));
    double *endpoint = malloc(2 * block * sizeof(*endpoint));
    double *wf = calloc(grid_basis, sizeof(*wf)), *dwf = calloc(grid_basis, sizeof(*dwf));
    double *source = calloc(4 * grid_basis, sizeof(*source));
    if (!local || !endpoint || !wf || !dwf || !source) {
        free(source);
        free(dwf);
        free(wf);
        free(endpoint);
        free(local);
        aim_mag_quad_free(&quad);
        return AIM_ERR_NOMEM;
    }
    const double lo = .65, width = 4.30, inv_mass = .5 / quad.mass[0] + .5 / quad.mass[1];
    double energy = 0., direct[3] = {0}, response[3] = {0};
    const int last_sector = fundamental_cm1 ? 0 : 1;
    for (int sector = 0; sector <= last_sector && rc == AIM_OK; sector++) {
        for (int e = 0; e < 2 && rc == AIM_OK; e++) {
            memset(local, 0, 3 * block * sizeof(*local));
            rc = aim_mag_slice(&quad, sector, lo + e * width, energy, NULL, NULL, local, NULL, direct, 1);
            memcpy(endpoint + (size_t)e * block, local + 2 * block, block * sizeof(*local));
        }
        memset(local, 0, 3 * AIM_MAG_GRID * block * sizeof(*local));
        for (int j = 0; j < AIM_MAG_GRID && rc == AIM_OK; j++) {
            double R = lo + width * (j + 1.) / (AIM_MAG_GRID + 1.);
            rc = aim_mag_slice(&quad, sector, R, energy, wf + j * AIM_MAG_NB, dwf + j * AIM_MAG_NB,
                               local + (size_t)j * 3 * block, sector ? source + j * 4 * AIM_MAG_NB : NULL,
                               direct, 0);
        }
        if (rc == AIM_OK) {
            rc = aim_joint_magnetic_radial(AIM_MAG_GRID, AIM_MAG_MODES, AIM_MAG_NB, width, inv_mass, local,
                                           endpoint, sector ? source : NULL, &energy, wf, dwf, response,
                                           fundamental_cm1);
        }
    }
    if (rc == AIM_OK && fundamental_cm1)
        out->sigma_pauli_ground_energy_ha = energy;
    if (rc == AIM_OK && !fundamental_cm1) {
        double scale = 1.e6 / (AIM_C_AU * AIM_C_AU);
        double sigma[3];
        for (int a = 0; a < 3; a++) {
            sigma[a] = scale * (direct[a] - 2. * response[a] / 3.);
            if (!isfinite(sigma[a]))
                rc = AIM_ERR_CONVERGE;
        }
        if (rc == AIM_OK) {
            out->sigma_pauli_ppm[0] = sigma[0];
            out->sigma_pauli_ppm[1] = sigma[1];
            out->sigma_pauli_electron_ppm = sigma[2];
            out->sigma_pauli_ground_energy_ha = energy;
            out->sigma_pauli_modes_radial = AIM_MAG_MODES;
            out->sigma_pauli_nxi = AIM_MAG_XI;
            out->sigma_pauli_neta = AIM_MAG_ETA;
        }
    }
    free(source);
    free(dwf);
    free(wf);
    free(endpoint);
    free(local);
    aim_mag_quad_free(&quad);
    return rc;
}

AIM_INTERNAL int32_t aim_eto_joint_pauli_shielding(int32_t is_hd_plus, aim_eto_joint3_summary *out)
{
    /* test entry point; naming it here keeps the static hosted copy warning-free */
    (void)aim_eto_joint_nr_fundamental;
    return aim_eto_joint_pauli(is_hd_plus, out, NULL);
}

AIM_INTERNAL int32_t aim_eto_joint_nr_fundamental(int32_t is_hd_plus, double *ground_ha, double *fundamental_cm1)
{
    if (!ground_ha || !fundamental_cm1) return AIM_ERR_ARG;
    aim_eto_joint3_summary summary;
    memset(&summary, 0, sizeof(summary));
    double fundamental = NAN; /* GCC 16 at -O3 cannot see that an OK status wrote both */
    int32_t rc = aim_eto_joint_pauli(is_hd_plus, &summary, &fundamental);
    if (rc == AIM_OK) {
        *ground_ha = summary.sigma_pauli_ground_energy_ha;
        *fundamental_cm1 = fundamental;
    }
    return rc;
}
