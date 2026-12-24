/*
 * aim_solid_h5.c — Solid-State & Quantum-Chemistry Open-Standard HDF5 Import/Export
 *                  and Periodic 3-Torus AIM Topology / Basin Integrator
 *
 * Supports bidirectional conversion and pure-C17 periodic evaluation for:
 *   - ES-HDF (ESHDF v2.1.0, QMCPACK / pw2qmcpack / PySCF-PBC / GPAW / ABINIT)
 *   - QEH5 (Quantum ESPRESSO native charge-density.hdf5 + data-file-schema.xml)
 *   - TREXIO HDF5 (open standard /nucleus, /cell, /pbc, /electron, /basis, /ao, /mo)
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_h5_internal.h"

#include <float.h>

#if !defined(_WIN32) && !defined(AIM_DISABLE_POSIX)
#  include <sys/stat.h>
#endif

#ifdef AIM_HAVE_HDF5

static double aim_solid_pi(void) { return AIM_PI; }

/* -------------------------------------------------------------------------
 * 1. Pure-C17 Split-Array 1D / 3D Mixed-Radix FFT (Zero _Complex, Zero VLA)
 * ------------------------------------------------------------------------- */

/* The reciprocal-space file formats store a 32-bit count. Bound the
 * flattened grid and the largest Cartesian scratch allocation before use. */
static size_t aim_solid_grid_count(const int32_t m[3])
{
    size_t n = 1;
    for (int d = 0; d < 3; ++d) {
        if (m[d] <= 0 || (size_t)m[d] > (size_t)INT32_MAX / n) return 0;
        n *= (size_t)m[d];
    }
    return n <= SIZE_MAX / (3u * sizeof(double)) ? n : 0;
}

AIM_INTERNAL size_t aim_h5_solid_grid_count(const int32_t m[3])
{
    return aim_solid_grid_count(m);
}

static int aim_solid_fft1d_rec(
    int32_t n, size_t stride, double sign,
    double *re, double *im, double *tmp_re, double *tmp_im)
{
    if (n <= 1) return AIM_OK;
    if (n == 2) {
        double a0r = re[0], a0i = im[0], a1r = re[stride], a1i = im[stride];
        re[0] = a0r + a1r;      im[0] = a0i + a1i;
        re[stride] = a0r - a1r; im[stride] = a0i - a1i;
        return AIM_OK;
    }
    int32_t r = 0;
    if (n % 2 == 0) r = 2;
    else if (n % 3 == 0) r = 3;
    else if (n % 5 == 0) r = 5;

    if (r == 0) {
        const double ang0 = sign * 2.0 * aim_solid_pi() / (double)n;
        for (int32_t k = 0; k < n; ++k) {
            double sr = 0.0, si = 0.0;
            for (int32_t j = 0; j < n; ++j) {
                double ang = ang0 * (double)k * (double)j;
                double cs = cos(ang), sn = sin(ang);
                double xr = re[(size_t)j * (size_t)stride];
                double xi = im[(size_t)j * (size_t)stride];
                sr += xr * cs - xi * sn;
                si += xr * sn + xi * cs;
            }
            tmp_re[k] = sr;
            tmp_im[k] = si;
        }
        for (int32_t k = 0; k < n; ++k) {
            re[(size_t)k * (size_t)stride] = tmp_re[k];
            im[(size_t)k * (size_t)stride] = tmp_im[k];
        }
        return AIM_OK;
    }

    int32_t m = n / r;
    for (int32_t p = 0; p < r; ++p) {
        aim_solid_fft1d_rec(m, stride * r, sign,
                            re + (size_t)p * (size_t)stride,
                            im + (size_t)p * (size_t)stride,
                            tmp_re + (size_t)p * (size_t)m,
                            tmp_im + (size_t)p * (size_t)m);
    }
    for (int32_t j = 0; j < n; ++j) {
        tmp_re[j] = 0.0;
        tmp_im[j] = 0.0;
    }
    const double ang_base = sign * 2.0 * aim_solid_pi() / (double)n;
    const double ang_r = sign * 2.0 * aim_solid_pi() / (double)r;
    for (int32_t q = 0; q < m; ++q) {
        double p_re[5], p_im[5];
        for (int32_t p = 0; p < r; ++p) {
            size_t idx = (size_t)(p + q * r) * (size_t)stride;
            double xr = re[idx], xi = im[idx];
            if (p == 0) {
                p_re[p] = xr; p_im[p] = xi;
            } else {
                double ang = ang_base * (double)q * (double)p;
                double cs = cos(ang), sn = sin(ang);
                p_re[p] = xr * cs - xi * sn;
                p_im[p] = xr * sn + xi * cs;
            }
        }
        for (int32_t u = 0; u < r; ++u) {
            double sr = p_re[0], si = p_im[0];
            for (int32_t p = 1; p < r; ++p) {
                double ang = ang_r * (double)u * (double)p;
                double cs = cos(ang), sn = sin(ang);
                sr += p_re[p] * cs - p_im[p] * sn;
                si += p_re[p] * sn + p_im[p] * cs;
            }
            int32_t k = q + u * m;
            tmp_re[k] = sr;
            tmp_im[k] = si;
        }
    }
    for (int32_t k = 0; k < n; ++k) {
        re[(size_t)k * (size_t)stride] = tmp_re[k];
        im[(size_t)k * (size_t)stride] = tmp_im[k];
    }
    return AIM_OK;
}

static int aim_solid_fft3d(const int32_t dims[3], double sign, double *re, double *im)
{
    int32_t n0 = dims[0], n1 = dims[1], n2 = dims[2];
    if (n0 < 1 || n1 < 1 || n2 < 1 || !re || !im) return AIM_ERR_ARG;
    int32_t nmax = n0 > n1 ? n0 : n1;
    if (n2 > nmax) nmax = n2;
    double *tmp_re = (double *)malloc(2u * (size_t)nmax * sizeof(double));
    double *tmp_im = tmp_re ? (tmp_re + nmax) : NULL;
    if (!tmp_re) return AIM_ERR_NOMEM;

    const int32_t n12 = n1 * n2;
    for (int32_t i0 = 0; i0 < n0; ++i0) {
        for (int32_t i1 = 0; i1 < n1; ++i1) {
            size_t off = (size_t)i0 * (size_t)n12 + (size_t)i1 * (size_t)n2;
            aim_solid_fft1d_rec(n2, 1, sign, re + off, im + off, tmp_re, tmp_im);
        }
        for (int32_t i2 = 0; i2 < n2; ++i2) {
            size_t off = (size_t)i0 * (size_t)n12 + (size_t)i2;
            aim_solid_fft1d_rec(n1, n2, sign, re + off, im + off, tmp_re, tmp_im);
        }
    }
    for (int32_t i1 = 0; i1 < n1; ++i1) {
        for (int32_t i2 = 0; i2 < n2; ++i2) {
            size_t off = (size_t)i1 * (size_t)n2 + (size_t)i2;
            aim_solid_fft1d_rec(n0, n12, sign, re + off, im + off, tmp_re, tmp_im);
        }
    }
    if (sign < 0.0) {
        double inv_tot = 1.0 / ((double)n0 * (double)n1 * (double)n2);
        size_t tot = (size_t)n0 * (size_t)n1 * (size_t)n2;
        for (size_t k = 0; k < tot; ++k) {
            re[k] *= inv_tot;
            im[k] *= inv_tot;
        }
    }
    free(tmp_re);
    return AIM_OK;
}

static int aim_solid_inv3(const double a[9], double inv_a[9], double *det_out)
{
    double c00 = a[4] * a[8] - a[5] * a[7];
    double c01 = a[5] * a[6] - a[3] * a[8];
    double c02 = a[3] * a[7] - a[4] * a[6];
    double det = a[0] * c00 + a[1] * c01 + a[2] * c02;
    if (!isfinite(det) || fabs(det) < 1e-18) return 0;
    double inv = 1.0 / det;
    inv_a[0] = c00 * inv;
    inv_a[1] = (a[2] * a[7] - a[1] * a[8]) * inv;
    inv_a[2] = (a[1] * a[5] - a[2] * a[4]) * inv;
    inv_a[3] = c01 * inv;
    inv_a[4] = (a[0] * a[8] - a[2] * a[6]) * inv;
    inv_a[5] = (a[2] * a[3] - a[0] * a[5]) * inv;
    inv_a[6] = c02 * inv;
    inv_a[7] = (a[1] * a[6] - a[0] * a[7]) * inv;
    inv_a[8] = (a[0] * a[4] - a[1] * a[3]) * inv;
    if (det_out) *det_out = det;
    return 1;
}

AIM_INTERNAL int aim_h5_solid_inv3(const double a[9], double inv_a[9], double *det_out)
{
    return aim_solid_inv3(a, inv_a, det_out);
}

static double aim_solid_wrap01(double x)
{
    double y = x - floor(x);
    if (y >= 1.0) y -= 1.0;
    if (y < 0.0) y += 1.0;
    return y;
}

static int32_t aim_solid_mod(int64_t i, int32_t n)
{
    int32_t r = (int32_t)(i % n);
    return (r < 0) ? (r + n) : r;
}

static int32_t aim_solid_z_from_symbol(const char *sym)
{
    static const char *const elems[119] = {
        "",   "H",  "He", "Li", "Be", "B",  "C",  "N",  "O",  "F",  "Ne",
        "Na", "Mg", "Al", "Si", "P",  "S",  "Cl", "Ar", "K",  "Ca", "Sc",
        "Ti", "V",  "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge",
        "As", "Se", "Br", "Kr", "Rb", "Sr", "Y",  "Zr", "Nb", "Mo", "Tc",
        "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I",  "Xe",
        "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb",
        "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W",  "Re", "Os",
        "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr",
        "Ra", "Ac", "Th", "Pa", "U",  "Np", "Pu", "Am", "Cm", "Bk", "Cf",
        "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt",
        "Ds", "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og"
    };
    if (!sym || !*sym) return 0;
    char norm[8];
    size_t j = 0;
    for (size_t i = 0; sym[i] && j < 4; ++i) {
        if (isalpha((unsigned char)sym[i])) {
            norm[j] = (j == 0) ? (char)toupper((unsigned char)sym[i])
                               : (char)tolower((unsigned char)sym[i]);
            ++j;
        } else if (j > 0) {
            break;
        }
    }
    norm[j] = '\0';
    for (int32_t z = 1; z <= 118; ++z) {
        if (strcmp(norm, elems[z]) == 0) return z;
    }
    return 0;
}

static const char *aim_solid_symbol_from_z(int32_t z)
{
    static const char *const elems[119] = {
        "X",  "H",  "He", "Li", "Be", "B",  "C",  "N",  "O",  "F",  "Ne",
        "Na", "Mg", "Al", "Si", "P",  "S",  "Cl", "Ar", "K",  "Ca", "Sc",
        "Ti", "V",  "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge",
        "As", "Se", "Br", "Kr", "Rb", "Sr", "Y",  "Zr", "Nb", "Mo", "Tc",
        "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I",  "Xe",
        "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb",
        "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W",  "Re", "Os",
        "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr",
        "Ra", "Ac", "Th", "Pa", "U",  "Np", "Pu", "Am", "Cm", "Bk", "Cf",
        "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt",
        "Ds", "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og"
    };
    if (z < 1 || z > 118) return "X";
    return elems[z];
}

#endif /* AIM_HAVE_HDF5 */

#ifndef AIM_HAVE_HDF5

int32_t aim_h5_detect_schema(const char *path, int32_t *schema_out)
{
    if (!path || !*path || !schema_out) return AIM_ERR_ARG;
    *schema_out = AIM_H5_SCHEMA_UNKNOWN;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_import_eshdf(aim_ctx *ctx, const char *eshdf_path, const char *aimh5_out_path)
{
    (void)ctx;
    if (!eshdf_path || !*eshdf_path || !aimh5_out_path || !*aimh5_out_path) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_export_eshdf(aim_ctx *ctx, const char *aimh5_path, const char *eshdf_out_path, const int32_t mesh_opt3[3])
{
    (void)ctx; (void)mesh_opt3;
    if (!aimh5_path || !*aimh5_path || !eshdf_out_path || !*eshdf_out_path) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_import_qeh5(aim_ctx *ctx, const char *qe_path_or_savedir, const char *aimh5_out_path)
{
    (void)ctx;
    if (!qe_path_or_savedir || !*qe_path_or_savedir || !aimh5_out_path || !*aimh5_out_path) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_export_qeh5(aim_ctx *ctx, const char *aimh5_path, const char *qe_out_path, const int32_t mesh_opt3[3])
{
    (void)ctx; (void)mesh_opt3;
    if (!aimh5_path || !*aimh5_path || !qe_out_path || !*qe_out_path) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_import_trexio(aim_ctx *ctx, const char *trexio_path, const char *aimh5_out_path)
{
    (void)ctx;
    if (!trexio_path || !*trexio_path || !aimh5_out_path || !*aimh5_out_path) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_export_trexio(aim_ctx *ctx, const char *aimh5_path, const char *trexio_out_path)
{
    (void)ctx;
    if (!aimh5_path || !*aimh5_path || !trexio_out_path || !*trexio_out_path) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_periodic_grid_info(const char *aimh5_path, int32_t mesh_out3[3], double lattice_bohr_out9[9])
{
    (void)mesh_out3; (void)lattice_bohr_out9;
    if (!aimh5_path || !*aimh5_path) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_periodic_electron_count(
    const char *aimh5_path, double *nelec_out, int32_t *source_reported_out)
{
    if (!aimh5_path || !*aimh5_path || !nelec_out || !source_reported_out) return AIM_ERR_ARG;
    *nelec_out = NAN;
    *source_reported_out = 0;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_eval_periodic_density(
    const char *aimh5_path, aim_int n_pts, const double *xyz_bohr,
    int32_t deriv_order, double *rho_out, double *grad_out, double *hess_out)
{
    (void)n_pts; (void)xyz_bohr; (void)deriv_order; (void)rho_out; (void)grad_out; (void)hess_out;
    if (!aimh5_path || !*aimh5_path) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_grid_route(const char *h5_path, aim_h5_grid_route *out)
{
    if (!h5_path || !*h5_path || !out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    out->nuclear_atom = -1;
    out->nuclear_relative_max = NAN;
    out->nuclear_absolute_max = NAN;
    out->grid_minus_count = NAN;
    return AIM_ERR_UNSUPPORTED;
}

#else

/* -------------------------------------------------------------------------
 * 2. Periodic Tricubic B-Spline Field & 3-Torus Topology / Basin Solver
 * ------------------------------------------------------------------------- */

typedef struct aim_periodic_field {
    int32_t mesh[3];
    double  lat[9];       /* row-major a0, a1, a2 in bohr */
    double  inv_lat[9];   /* A^{-1} */
    double  vol;
    double  nelec;
    double  grid_integral;
    double  max_rho;
    int32_t nelec_source_reported;
    int32_t pseudo_density;
    int32_t field_kind_reported;
    int32_t paw_core_restoration_reported;
    int32_t paw_core_restored;
    int32_t charge_reference_available;
    char charge_model[64];
    size_t  n_atoms;
    double *nuclear_charges;
    double *basin_charge_references;
    double *centers;
    double *rho;          /* [n0*n1*n2] raw grid density */
} aim_periodic_field;

static void aim_periodic_field_free(aim_periodic_field *pf)
{
    if (!pf) return;
    free(pf->rho);
    free(pf->nuclear_charges);
    free(pf->basin_charge_references);
    free(pf->centers);
    memset(pf, 0, sizeof(*pf));
}

static void aim_solid_bspline_weights(double t, double scale, double w0[4], double w1[4], double w2[4])
{
    double u = 1.0 - t;
    w0[0] = (1.0 / 6.0) * u * u * u;
    w0[1] = (2.0 / 3.0) - 0.5 * t * t * (2.0 - t);
    w0[2] = (2.0 / 3.0) - 0.5 * u * u * (2.0 - u);
    w0[3] = (1.0 / 6.0) * t * t * t;
    if (w1) {
        w1[0] = -0.5 * u * u * scale;
        w1[1] = (-2.0 * t + 1.5 * t * t) * scale;
        w1[2] = (2.0 * u - 1.5 * u * u) * scale;
        w1[3] = 0.5 * t * t * scale;
    }
    if (w2) {
        double s2 = scale * scale;
        w2[0] = u * s2;
        w2[1] = (-2.0 + 3.0 * t) * s2;
        w2[2] = (1.0 - 3.0 * t) * s2;
        w2[3] = t * s2;
    }
}

AIM_INTERNAL void aim_h5_solid_bspline_weights(
    double t, double scale, double w0[4], double w1[4], double w2[4])
{
    aim_solid_bspline_weights(t, scale, w0, w1, w2);
}

/* The cubic B-spline of the periodic samples and its derivatives at xyz. The derivatives are summed over the samples themselves, or, with
 * `variation` set, over their differences from the sample at the centre of the 4 x 4 x 4 stencil (the critical-point search sets it;
 * see the comment at the sum). The value is summed over the samples in both. */
static int32_t aim_periodic_field_eval(
    const aim_periodic_field *pf, const double xyz[3], int32_t deriv_order, int variation,
    double *rho_out, double grad_out[3], double hess_out[9])
{
    double frac[3];
    for (int d = 0; d < 3; ++d) {
        double f = xyz[0] * pf->inv_lat[0 * 3 + d] +
                   xyz[1] * pf->inv_lat[1 * 3 + d] +
                   xyz[2] * pf->inv_lat[2 * 3 + d];
        if (!isfinite(f)) return AIM_ERR_RANGE;
        frac[d] = aim_solid_wrap01(f);
    }
    double b0[3][4], b1[3][4], b2[3][4];
    int32_t idx[3][4];
    for (int d = 0; d < 3; ++d) {
        double s = frac[d] * (double)pf->mesh[d];
        int32_t i_base = (int32_t)floor(s);
        double t = s - (double)i_base;
        for (int k = 0; k < 4; ++k) idx[d][k] = aim_solid_mod((int64_t)i_base - 1 + k, pf->mesh[d]);
        aim_solid_bspline_weights(t, (double)pf->mesh[d], b0[d],
                                  (deriv_order >= 1) ? b1[d] : NULL,
                                  (deriv_order >= 2) ? b2[d] : NULL);
    }
    const int32_t n12 = pf->mesh[1] * pf->mesh[2];
    const int32_t n2 = pf->mesh[2];
    /* The weights of a derivative sum to zero along the axes it is taken on, so each derivative is the same sum over the differences of
     * the samples from any one value, here the sample at the centre of the stencil (a difference of two samples is correctly rounded, and
     * exact within a factor of two). The terms are then the variation of the density and not the density, and the rounding error of a
     * derivative follows that variation. Summed over the samples, the gradient at the corner (9,0,0) of the tetragonal cell of c_grid_sym
     * (the density 0.02, its variation 1e-13, the gradient zero by three mirror planes) had a norm of 2.0e-19, above the 4.9e-22 at which
     * the critical-point search accepts a point there (1e-10 of the largest Hessian eigenvalue), and has 9e-29 summed over the differences
     * (CONVENTIONS.md, density grids). Only the search sums over the differences: the flow of basin ownership leaves a separatrix by the
     * rounding noise of the sum over the samples (one of the two nuclei of the cosine case of c_solid_h5, which lie on one, is unmapped
     * when that noise is 25 to 57 times smaller), so that sum is as it was, bit for bit (a difference from 0.0 is the sample). */
    const double c_ref = variation
        ? pf->rho[((size_t)idx[0][1] * (size_t)pf->mesh[1] + (size_t)idx[1][1]) * (size_t)n2 + (size_t)idx[2][1]]
        : 0.0;
    double val = 0.0, g_u[3] = {0.0, 0.0, 0.0};
    double h_u[3][3] = {{0.0}};
    for (int k0 = 0; k0 < 4; ++k0) {
        const double *slice0 = pf->rho + (size_t)idx[0][k0] * (size_t)n12;
        for (int k1 = 0; k1 < 4; ++k1) {
            const double *row1 = slice0 + (size_t)idx[1][k1] * (size_t)n2;
            for (int k2 = 0; k2 < 4; ++k2) {
                const double c = row1[idx[2][k2]];
                const double dc = c - c_ref;
                val += c * b0[0][k0] * b0[1][k1] * b0[2][k2];
                if (deriv_order >= 1) {
                    g_u[0] += dc * b1[0][k0] * b0[1][k1] * b0[2][k2];
                    g_u[1] += dc * b0[0][k0] * b1[1][k1] * b0[2][k2];
                    g_u[2] += dc * b0[0][k0] * b0[1][k1] * b1[2][k2];
                }
                if (deriv_order >= 2) {
                    h_u[0][0] += dc * b2[0][k0] * b0[1][k1] * b0[2][k2];
                    h_u[1][1] += dc * b0[0][k0] * b2[1][k1] * b0[2][k2];
                    h_u[2][2] += dc * b0[0][k0] * b0[1][k1] * b2[2][k2];
                    h_u[0][1] += dc * b1[0][k0] * b1[1][k1] * b0[2][k2];
                    h_u[0][2] += dc * b1[0][k0] * b0[1][k1] * b1[2][k2];
                    h_u[1][2] += dc * b0[0][k0] * b1[1][k1] * b1[2][k2];
                }
            }
        }
    }
    *rho_out = val;
    if (deriv_order >= 1 && grad_out) {
        for (int a = 0; a < 3; ++a) {
            grad_out[a] = pf->inv_lat[a * 3 + 0] * g_u[0] +
                          pf->inv_lat[a * 3 + 1] * g_u[1] +
                          pf->inv_lat[a * 3 + 2] * g_u[2];
        }
    }
    if (deriv_order >= 2 && hess_out) {
        h_u[1][0] = h_u[0][1];
        h_u[2][0] = h_u[0][2];
        h_u[2][1] = h_u[1][2];
        for (int a = 0; a < 3; ++a) {
            for (int b = a; b < 3; ++b) {
                double s = 0.0;
                for (int i = 0; i < 3; ++i) {
                    for (int j = 0; j < 3; ++j) {
                        s += pf->inv_lat[a * 3 + i] * pf->inv_lat[b * 3 + j] * h_u[i][j];
                    }
                }
                hess_out[3 * a + b] = s;
                hess_out[3 * b + a] = s;
            }
        }
    }
    return AIM_OK;
}

static int32_t aim_periodic_field_eval_point(
    const aim_periodic_field *pf, const double xyz[3], int32_t deriv_order,
    double *rho_out, double grad_out[3], double hess_out[9])
{
    return aim_periodic_field_eval(pf, xyz, deriv_order, 0, rho_out, grad_out, hess_out);
}

/* The evaluation of the critical-point search: the derivatives summed over the variation of the samples. */
static int32_t aim_periodic_field_eval_search(
    const aim_periodic_field *pf, const double xyz[3], int32_t deriv_order,
    double *rho_out, double grad_out[3], double hess_out[9])
{
    return aim_periodic_field_eval(pf, xyz, deriv_order, 1, rho_out, grad_out, hess_out);
}

/* The jet that the search refines and certifies a critical point with (aim_cps_refine_certify_source). */
static int32_t aim_solid_density_jet(
    void *user, const double xyz[3], int32_t order, double *scratch,
    double *rho, double grad[3], double hess[9])
{
    (void)scratch;
    return aim_periodic_field_eval_search(user, xyz, order, rho, grad, hess);
}

/* -------------------------------------------------------------------------
 * 3. HDF5 Helpers for ESHDF / QEH5 / TREXIO / Canonical /periodic Storage
 * ------------------------------------------------------------------------- */

static int aim_solid_get_str_any(hid_t loc, const char *name, char *out, size_t cap)
{
    if (aim_h5_h5_get_str_scalar(loc, name, out, cap)) return 1;
    size_t n = 0, stride = 0;
    char *buf = aim_h5_h5_read_str_arr(loc, name, &n, &stride);
    if (buf && n >= 1 && stride > 0) {
        size_t cl = 0;
        while (cl < stride && buf[cl]) ++cl;
        if (cl >= cap) cl = cap - 1u;
        memcpy(out, buf, cl);
        out[cl] = '\0';
        free(buf);
        return 1;
    }
    free(buf);
    return 0;
}

static int aim_solid_atomic_number_from_symbol(const char *text)
{
    static const char *const symbols[] = {
        "", "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne",
        "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca",
        "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
        "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr",
        "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn",
        "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
        "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb",
        "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
        "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th",
        "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm",
        "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds",
        "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og"};
    if (!text || !text[0]) return 0;
    for (int z = 1; z <= 118; ++z) {
        const char *symbol = symbols[z];
        size_t n = strlen(symbol);
        int match = 1;
        for (size_t k = 0; k < n; ++k) {
            char a = text[k];
            char b = symbol[k];
            if (a >= 'a' && a <= 'z') a = (char)(a - 'a' + 'A');
            if (b >= 'a' && b <= 'z') b = (char)(b - 'a' + 'A');
            if (a != b) { match = 0; break; }
        }
        if (!match) continue;
        char next = text[n];
        if (next >= 'A' && next <= 'Z') continue;
        if (next >= 'a' && next <= 'z') continue;
        return z;
    }
    return 0;
}

static int aim_solid_field_is_pseudo(const char *field_kind)
{
    if (!field_kind) return 0;
    char lower[64] = {0};
    size_t n = strlen(field_kind);
    if (n >= sizeof(lower)) n = sizeof(lower) - 1u;
    for (size_t k = 0; k < n; ++k) {
        char c = field_kind[k];
        if (c >= 'A' && c <= 'Z') c = (char)(c - 'A' + 'a');
        lower[k] = c;
    }
    return strstr(lower, "pseudo") != NULL || strstr(lower, "valence") != NULL ||
           strstr(lower, "paw") != NULL;
}

AIM_INTERNAL void aim_h5_solid_load_charge_references_raw(
    hid_t mol, size_t n_atoms, const double *nuclear_charges,
    double **basin_refs_out, int32_t *avail_out, int32_t *pseudo_out,
    int32_t *fk_rep_out, int32_t *paw_rep_out, int32_t *paw_rest_out,
    char charge_model_out[64])
{
    if (!basin_refs_out || !avail_out || !pseudo_out || !fk_rep_out ||
        !paw_rep_out || !paw_rest_out || !charge_model_out) return;
    *basin_refs_out = NULL;
    *avail_out = 0;
    *pseudo_out = 0;
    *fk_rep_out = 0;
    *paw_rep_out = 0;
    *paw_rest_out = 0;
    (void)snprintf(charge_model_out, 64u, "unavailable_geometry_nuclei");
    if (n_atoms == 0 || !nuclear_charges || n_atoms > SIZE_MAX / sizeof(double)) return;
    double *refs = (double *)malloc(n_atoms * sizeof(double));
    if (!refs) return;
    for (size_t a = 0; a < n_atoms; ++a) refs[a] = NAN;
    *basin_refs_out = refs;

    char field_kind[64] = {0};
    hid_t fields = aim_h5_h5_group_open_opt(mol, "fields");
    int32_t fk_rep = fields >= 0 && aim_solid_get_str_any(fields, "field_kind", field_kind, sizeof(field_kind));
    if (fields >= 0) H5Gclose(fields);
    int32_t is_pseudo = aim_solid_field_is_pseudo(field_kind);
    hid_t metadata = aim_h5_h5_group_open_opt(mol, "metadata");
    int32_t paw_restoration = 0;
    int32_t paw_rep = metadata >= 0 &&
        aim_h5_h5_get_i32_scalar(metadata, "paw_core_restoration", &paw_restoration);
    if (metadata >= 0) H5Gclose(metadata);
    int32_t paw_rest = paw_rep && paw_restoration == 1;
    *fk_rep_out = fk_rep;
    *pseudo_out = is_pseudo;
    *paw_rep_out = paw_rep;
    *paw_rest_out = paw_rest;

    if (!is_pseudo) {
        int complete = 1;
        for (size_t a = 0; a < n_atoms; ++a) {
            double z = nuclear_charges[a];
            if (!isfinite(z) || z < 0.0) complete = 0;
            refs[a] = z;
        }
        *avail_out = complete;
        (void)snprintf(charge_model_out, 64u, "%s",
            fk_rep ? "geometry_nuclear_charges" : "geometry_nuclear_charges_field_kind_unreported");
        return;
    }

    if (paw_rep && paw_restoration == 1) {
        int complete = 1;
        for (size_t a = 0; a < n_atoms; ++a) {
            double z = nuclear_charges[a];
            if (!isfinite(z) || z < 0.0) complete = 0;
            refs[a] = z;
        }
        *avail_out = complete;
        (void)snprintf(charge_model_out, 64u, "paw_core_restored_geometry_nuclear_charges");
        return;
    }
    if (paw_rep && paw_restoration != 0) return;

    (void)snprintf(charge_model_out, 64u, "pseudopotential_valence_mapping_unresolved");
    hid_t geometry = aim_h5_h5_group_open_opt(mol, "geometry");
    hid_t basis = aim_h5_h5_group_open_opt(mol, "basis");
    hid_t species = basis >= 0 ? aim_h5_h5_group_open_opt(basis, "upf_species") : -1;
    size_t n_atoms_z = 0, n_valence = 0, n_symbols = 0, symbol_stride = 0;
    double *atomic_numbers = geometry >= 0
        ? aim_h5_h5_read_f64_all(geometry, "atomic_numbers", NULL, NULL, &n_atoms_z) : NULL;
    if ((!atomic_numbers || n_atoms_z != n_atoms) && geometry >= 0) {
        free(atomic_numbers);
        n_atoms_z = n_atoms;
        atomic_numbers = (double *)malloc(n_atoms_z * sizeof(double));
        if (atomic_numbers) memcpy(atomic_numbers, nuclear_charges, n_atoms_z * sizeof(double));
    }
    double *valence = species >= 0
        ? aim_h5_h5_read_f64_all(species, "valence_charges", NULL, NULL, &n_valence) : NULL;
    char *symbols = species >= 0
        ? aim_h5_h5_read_str_arr(species, "species_symbols", &n_symbols, &symbol_stride) : NULL;
    int complete = atomic_numbers && n_atoms_z == n_atoms && valence && symbols &&
                   n_valence > 0 && n_valence == n_symbols && symbol_stride > 0;
    for (size_t a = 0; complete && a < n_atoms; ++a) {
        double z_value = atomic_numbers[a];
        if (!isfinite(z_value) || z_value < 1.0 || z_value > 118.0) {
            complete = 0;
            break;
        }
        int z = (int)llround(z_value);
        if (fabs(z_value - (double)z) > 1e-6) {
            complete = 0;
            break;
        }
        double matched_charge = NAN;
        int matched = 0;
        for (size_t s = 0; s < n_symbols; ++s) {
            const char *symbol = symbols + s * symbol_stride;
            if (aim_solid_atomic_number_from_symbol(symbol) != z) continue;
            if (!isfinite(valence[s]) || valence[s] < 0.0) { complete = 0; break; }
            if (!matched) { matched_charge = valence[s]; matched = 1; }
            else if (fabs(matched_charge - valence[s]) > 1e-10 * fmax(1.0, fabs(matched_charge))) {
                complete = 0;
                break;
            }
        }
        if (complete && matched) refs[a] = matched_charge;
        else complete = 0;
    }
    *avail_out = complete;
    if (complete)
        (void)snprintf(charge_model_out, 64u, "pseudopotential_valence_ionic_charges");
    free(atomic_numbers); free(valence); free(symbols);
    if (species >= 0) H5Gclose(species);
    if (basis >= 0) H5Gclose(basis);
    if (geometry >= 0) H5Gclose(geometry);
}

static void aim_solid_load_charge_references(hid_t mol, aim_periodic_field *pf)
{
    if (!pf) return;
    aim_h5_solid_load_charge_references_raw(
        mol, pf->n_atoms, pf->nuclear_charges,
        &pf->basin_charge_references, &pf->charge_reference_available,
        &pf->pseudo_density, &pf->field_kind_reported,
        &pf->paw_core_restoration_reported, &pf->paw_core_restored,
        pf->charge_model);
}

static int aim_solid_get_f64_attr_arr(hid_t loc, const char *name, double *out, size_t n_expect)
{
    if (H5Aexists(loc, name) <= 0) return 0;
    hid_t aid = H5Aopen(loc, name, H5P_DEFAULT);
    if (aid < 0) return 0;
    hid_t sid = H5Aget_space(aid);
    hssize_t n = (sid >= 0) ? H5Sget_simple_extent_npoints(sid) : -1;
    int ok = 0;
    if (n == (hssize_t)n_expect) {
        ok = (H5Aread(aid, H5T_NATIVE_DOUBLE, out) >= 0);
    }
    if (sid >= 0) H5Sclose(sid);
    H5Aclose(aid);
    return ok;
}

static int aim_solid_put_f64_attr_arr(hid_t loc, const char *name, int rank, const hsize_t *dims, const double *buf)
{
    if (H5Aexists(loc, name) > 0) (void)H5Adelete(loc, name);
    hid_t sid = H5Screate_simple(rank, dims, NULL);
    if (sid < 0) return 0;
    hid_t aid = H5Acreate2(loc, name, H5T_IEEE_F64LE, sid, H5P_DEFAULT, H5P_DEFAULT);
    herr_t st = (aid >= 0) ? H5Awrite(aid, H5T_NATIVE_DOUBLE, buf) : -1;
    if (aid >= 0) H5Aclose(aid);
    H5Sclose(sid);
    return aid >= 0 && st >= 0;
}

static int aim_solid_read_qe_path_pair(const char *path, char **h5_out, char **xml_out)
{
    *h5_out = NULL;
    *xml_out = NULL;
    size_t plen = strlen(path);
    int is_dir = 0;
#if !defined(_WIN32) && !defined(AIM_DISABLE_POSIX)
    struct stat st;
    if (stat(path, &st) == 0 && S_ISDIR(st.st_mode)) is_dir = 1;
#endif
    if (is_dir) {
        size_t cap = plen + 64u;
        char *h5p = (char *)malloc(cap);
        char *xmlp = (char *)malloc(cap);
        if (!h5p || !xmlp) { free(h5p); free(xmlp); return 0; }
        snprintf(h5p, cap, "%s/charge-density.hdf5", path);
        snprintf(xmlp, cap, "%s/data-file-schema.xml", path);
        *h5_out = h5p;
        *xml_out = xmlp;
        return 1;
    }
    *h5_out = (char *)malloc(plen + 1u);
    if (!*h5_out) return 0;
    memcpy(*h5_out, path, plen + 1u);
    const char *slash = strrchr(path, '/');
#if defined(_WIN32)
    const char *bslash = strrchr(path, '\\');
    if (bslash && (!slash || bslash > slash)) slash = bslash;
#endif
    size_t dlen = slash ? (size_t)(slash - path + 1) : 0u;
    *xml_out = (char *)malloc(dlen + 32u);
    if (!*xml_out) { free(*h5_out); *h5_out = NULL; return 0; }
    if (dlen > 0) memcpy(*xml_out, path, dlen);
    memcpy(*xml_out + dlen, "data-file-schema.xml", 21u);
    return 1;
}

/* Element identity, effective ionic charge and spin populations are independent
 * metadata. Density-only files can omit the latter two. */
typedef struct {
    double *charge;
    int32_t alpha, beta;
    int32_t count_reported;
} aim_solid_metadata;

/* Older imports used the same stored scalar for a native electron count and
 * a count inferred from the zero Fourier mode. Explicit spin populations
 * are the only independent count available in these unmarked files. */
static int32_t aim_solid_read_electron_count(hid_t mol, hid_t gp, double *ne, int32_t *reported)
{
    *ne = NAN;
    *reported = 0;
    int has_total = aim_h5_h5_link_exists(gp, "nelec");
    double total = NAN;
    if (has_total && (!aim_h5_h5_get_f64_scalar(gp, "nelec", &total) || !isfinite(total) || total < 0))
        return AIM_ERR_PARSE;
    if (aim_h5_h5_link_exists(mol, "system/n_electrons")) {
        double sys = NAN;
        if (!aim_h5_h5_get_f64_scalar(mol, "system/n_electrons", &sys) || !isfinite(sys) || sys < 0 ||
            (has_total && sys != total)) return AIM_ERR_PARSE;
        total = sys;
    }
    int has_flag = aim_h5_h5_link_exists(gp, "nelec_source_reported");
    int32_t flag = 0;
    if (has_flag && (!aim_h5_h5_get_i32_scalar(gp, "nelec_source_reported", &flag) ||
                     (flag != 0 && flag != 1))) return AIM_ERR_PARSE;
    if (aim_h5_h5_link_exists(mol, "system/n_alpha_electrons") &&
        aim_h5_h5_link_exists(mol, "system/n_beta_electrons")) {
        int32_t a, b;
        if (!aim_h5_h5_get_i32_scalar(mol, "system/n_alpha_electrons", &a) || a < 0 ||
            !aim_h5_h5_get_i32_scalar(mol, "system/n_beta_electrons", &b) || b < 0 ||
            (isfinite(total) && total != (double)a + b) || (has_flag && !flag)) return AIM_ERR_PARSE;
        total = (double)a + b;
        flag = 1;
    }
    if (!isfinite(total)) return flag ? AIM_ERR_PARSE : AIM_ERR_UNSUPPORTED;
    *ne = total;
    *reported = flag;
    return AIM_OK;
}

int32_t aim_h5_read_periodic_electron_count(
    const char *aimh5_path, double *nelec_out, int32_t *source_reported_out)
{
    if (!aimh5_path || !*aimh5_path || !nelec_out || !source_reported_out) return AIM_ERR_ARG;
    *nelec_out = NAN;
    *source_reported_out = 0;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1;
    int close_mol = 0;
    int32_t rc = AIM_ERR_IO;
    hid_t gp = aim_h5_open_mol_subgroup_ro_locked(aimh5_path, "periodic", &fid, &mol, &close_mol, &rc);
    if (gp >= 0) rc = aim_solid_read_electron_count(mol, gp, nelec_out, source_reported_out);
    aim_h5_close_mol_handles(fid, mol, close_mol, gp);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

/* Three decimal numbers, as the QE XML writes the lattice vectors and the atomic positions */
static int aim_solid_read3(const char *p, double *v)
{
    for (int k = 0; k < 3; ++k) {
        char *e = NULL;
        v[k] = aim_wfx_strtod_fortran(p, &e);
        if (e == p || !isfinite(v[k])) return 0;
        p = e;
    }
    return 1;
}

static int aim_solid_geometry_ok(int32_t nat, const double *z, const double *charge, const double *xyz)
{
    if (nat < 0 || (size_t)nat > SIZE_MAX / (3 * sizeof(double))) return 0;
    if (!nat) return 1;
    if (!z || !xyz || !aim_all_finite(xyz, 3u * (size_t)nat)) return 0;
    for (int32_t i = 0; i < nat; ++i) {
        if (!(z[i] >= 0 && z[i] <= 118 && z[i] == floor(z[i]))) return 0;
        if (charge && !(charge[i] >= 0 && charge[i] <= z[i])) return 0;
    }
    return 1;
}

static int aim_solid_write_aimh5_periodic(
    const char *aimh5_out_path, const char *title, const char *source_schema,
    int32_t nat, const double *Z, const double *coords, const aim_solid_metadata *meta,
    const double lat[9], const int32_t mesh[3], double nelec,
    const double *rho_grid, int32_t n_g, const int32_t *gvecs,
    const double *density_g)
{
    if (!aim_solid_geometry_ok(nat, Z, meta->charge, coords) ||
        !isfinite(nelec) || nelec < 0) return AIM_ERR_PARSE;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);

    hid_t fapl = aim_h5_make_fapl(1);
    hid_t fcpl = aim_h5_make_fcpl();
    hid_t fid = (fapl >= 0 && fcpl >= 0) ? H5Fcreate(aimh5_out_path, H5F_ACC_TRUNC, fcpl, fapl) : -1;
    if (fapl >= 0) H5Pclose(fapl);
    if (fcpl >= 0) H5Pclose(fcpl);
    if (fid < 0) {
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return AIM_ERR_IO;
    }

    int ok = aim_h5_h5_put_str_attr(fid, "format", "aim_h5") &&
             aim_h5_h5_put_str_attr(fid, "version", "1.0") &&
             aim_h5_h5_put_str_attr(fid, "source_schema", source_schema ? source_schema : "solid_h5");
    if (ok) ok = (aim_h5_init_project_root_nolock(fid, title ? title : "Periodic Crystal AIM") == AIM_OK);

    hid_t gg = ok ? aim_h5_h5_ensure_group(fid, "geometry") : -1;
    hid_t gs = ok ? aim_h5_h5_ensure_group(fid, "system") : -1;
    hid_t gp = ok ? aim_h5_h5_ensure_group(fid, "periodic") : -1;
    if (gg < 0 || gs < 0 || gp < 0) ok = 0;

    if (ok) {
        hsize_t d_na[1] = {(hsize_t)nat};
        hsize_t d_c[2] = {(hsize_t)nat, 3};
        double zero_z = 0.0, zero_c[3] = {0.0, 0.0, 0.0};
        const double *zp = (nat > 0 && Z) ? Z : &zero_z;
        const double *cp = (nat > 0 && coords) ? coords : zero_c;
        ok = aim_h5_h5_replace_i32_scalar(gg, "n_atoms", nat) &&
             aim_h5_h5_replace_f64_arr(gg, "atomic_numbers", 1, d_na, zp) &&
             aim_h5_h5_replace_f64_arr(gg, "coordinates_bohr", 2, d_c, cp);
        if (ok && meta->charge) ok = aim_h5_h5_replace_f64_arr(gg, "nuclear_charges", 1, d_na, meta->charge);
    }
    if (ok) {
        ok = aim_h5_h5_replace_f64_scalar(gs, "n_electrons", nelec);
        if (ok && meta->alpha >= 0 && meta->beta >= 0)
            ok = aim_h5_h5_replace_i32_scalar(gs, "n_alpha_electrons", meta->alpha) &&
                 aim_h5_h5_replace_i32_scalar(gs, "n_beta_electrons", meta->beta);
    }
    if (ok) {
        hsize_t d_lat[2] = {3, 3};
        hsize_t d_mesh[1] = {3};
        hsize_t d_grid[3] = {(hsize_t)mesh[0], (hsize_t)mesh[1], (hsize_t)mesh[2]};
        ok = aim_h5_h5_replace_str_scalar(gp, "source_schema", source_schema ? source_schema : "solid_h5") &&
             aim_h5_h5_replace_f64_arr(gp, "lattice_vectors_bohr", 2, d_lat, lat) &&
             aim_h5_h5_replace_i32_arr(gp, "mesh", 1, d_mesh, mesh) &&
             aim_h5_h5_replace_f64_scalar(gp, "nelec", nelec) &&
             aim_h5_h5_replace_i32_scalar(gp, "nelec_source_reported", meta->count_reported) &&
             aim_h5_h5_replace_f64_arr(gp, "rho_grid", 3, d_grid, rho_grid);
        if (ok && n_g > 0) {
            hsize_t d_gv[2] = {(hsize_t)n_g, 3};
            hsize_t d_g1[1] = {(hsize_t)n_g};
            double *part = malloc((size_t)n_g * sizeof(*part));
            ok = part && aim_h5_h5_replace_i32_arr(gp, "gvectors", 2, d_gv, gvecs);
            for (size_t component = 0; ok && component < 2; ++component) {
                for (size_t g = 0; g < (size_t)n_g; ++g)
                    part[g] = density_g[2u*g + component];
                ok = aim_h5_h5_replace_f64_arr(gp, component ? "density_g_im" : "density_g_re", 1, d_g1, part);
            }
            free(part);
        }
    }

    if (gg >= 0) H5Gclose(gg);
    if (gs >= 0) H5Gclose(gs);
    if (gp >= 0) H5Gclose(gp);
    H5Fclose(fid);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return ok ? AIM_OK : AIM_ERR_IO;
}

static int aim_solid_fft_from_gvecs(
    const double lat[9], const int32_t mesh[3], double nelec_hint,
    int32_t n_g, const int32_t *gvecs, const double *g_interleaved, int gamma_only,
    double **rho_out, double *nelec_out)
{
    double inv_lat[9], det = 0.0;
    if (!aim_solid_inv3(lat, inv_lat, &det)) return AIM_ERR_RANGE;
    const double vol = fabs(det);
    const size_t tot = aim_solid_grid_count(mesh);
    if (!tot) return AIM_ERR_RANGE;
    double *re = (double *)calloc(tot, sizeof(double));
    double *im = (double *)calloc(tot, sizeof(double));
    if (!re || !im) { free(re); free(im); return AIM_ERR_NOMEM; }

    for (size_t i = 0; i < tot; ++i) re[i] = NAN;
    /* Both QE and ES-HDF store electrons/bohr^3. The zero mode equals
     * the density integral divided by the cell volume. */
    int have_zero = 0;
    double max_rho = 0.0, max_im = 0.0;
    for (int32_t g = 0; g < n_g; ++g) {
        int32_t h0 = gvecs[3 * g + 0], h1 = gvecs[3 * g + 1], h2 = gvecs[3 * g + 2];
        int32_t j0 = aim_solid_mod(h0, mesh[0]);
        int32_t j1 = aim_solid_mod(h1, mesh[1]);
        int32_t j2 = aim_solid_mod(h2, mesh[2]);
        size_t idx = ((size_t)j0 * (size_t)mesh[1] + (size_t)j1) * (size_t)mesh[2] + (size_t)j2;
        double vr = g_interleaved[2 * g + 0];
        double vi = g_interleaved[2 * g + 1];
        if (!isfinite(vr) || !isfinite(vi) || !isnan(re[idx])) {
            free(re); free(im); return AIM_ERR_PARSE;
        }
        if (!h0 && !h1 && !h2) have_zero = 1;
        re[idx] = vr;
        im[idx] = vi;
        if (gamma_only) {
            int32_t k0 = aim_solid_mod(-(int64_t)h0, mesh[0]);
            int32_t k1 = aim_solid_mod(-(int64_t)h1, mesh[1]);
            int32_t k2 = aim_solid_mod(-(int64_t)h2, mesh[2]);
            size_t midx = ((size_t)k0 * (size_t)mesh[1] + (size_t)k1) * (size_t)mesh[2] + (size_t)k2;
            if (midx != idx) {
                if (!isnan(re[midx])) { free(re); free(im); return AIM_ERR_PARSE; }
                re[midx] = vr;
                im[midx] = -vi;
            }
        }
    }

    double integral = re[0] * vol;
    if (!have_zero || !(integral >= 0) || !isfinite(integral)) {
        free(re); free(im); return AIM_ERR_PARSE;
    }
    for (size_t i = 0; i < tot; ++i) if (isnan(re[i])) re[i] = 0.0;
    int rc = aim_solid_fft3d(mesh, +1.0, re, im);
    if (rc != AIM_OK) { free(re); free(im); return rc; }
    for (size_t k = 0; k < tot; ++k) {
        if (!isfinite(re[k]) || !isfinite(im[k])) { free(re); free(im); return AIM_ERR_PARSE; }
        max_rho = fmax(max_rho, fabs(re[k]));
        max_im = fmax(max_im, fabs(im[k]));
    }
    if (max_im > 1e-10 * fmax(1.0, max_rho)) { free(re); free(im); return AIM_ERR_PARSE; }
    *nelec_out = isfinite(nelec_hint) ? nelec_hint : integral;
    free(im);
    *rho_out = re;
    return AIM_OK;
}

static int aim_solid_mesh_from_gvecs(int32_t n_g, const int32_t *gvecs, int32_t mesh[3])
{
    int32_t mmax[3] = {4, 4, 4}, first[3] = {0}, last[3] = {0};
    for (int32_t g = 0; g < n_g; ++g) {
        for (int d = 0; d < 3; ++d) {
            int64_t h = gvecs[3u * (size_t)g + (size_t)d];
            int64_t a = h < 0 ? -h : h;
            if (a >= (INT32_C(1) << 29)) return AIM_ERR_RANGE;
            if (a > mmax[d]) mmax[d] = (int32_t)a;
            if (h < first[d]) first[d] = (int32_t)h;
            if (h > last[d]) last[d] = (int32_t)h;
        }
    }
    /* A complete Cartesian set supplies the FFT mesh even without the QE
     * companion XML, including the single representative of an even Nyquist mode. */
    for (int d = 0; d < 3; ++d) mesh[d] = last[d] - first[d] + 1;
    if (aim_solid_grid_count(mesh) == (size_t)n_g) return AIM_OK;
    for (int d = 0; d < 3; ++d) {
        int32_t need = 2 * mmax[d] + 2;
        if (need < 12) need = 12;
        int32_t p2 = 1;
        while (p2 < need) p2 *= 2;
        mesh[d] = (need <= 48 && p2 - need > need / 3 && (need + (need & 1)) <= p2)
                      ? (need + (need & 1))
                      : p2;
    }
    return AIM_OK;
}

static int aim_solid_extract_periodic_from_aimh5(
    aim_ctx *ctx, const char *aimh5_path, const int32_t mesh_opt3[3],
    int32_t *nat_out, double **Z_out, double **coords_out, aim_solid_metadata *meta,
    double lat_out[9], int32_t mesh_out[3], double *nelec_out, double **rho_out)
{
    *nat_out = 0; *Z_out = NULL; *coords_out = NULL; *rho_out = NULL;
    *meta = (aim_solid_metadata){NULL, -1, -1, 0};

    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    char *fpath = NULL, *mid = NULL;
    int32_t s_rc = aim_h5_split_path_target(aimh5_path, &fpath, &mid);
    hid_t fapl = aim_h5_make_fapl(0);
    hid_t fid = (s_rc == AIM_OK && fpath && fapl >= 0) ? H5Fopen(fpath, H5F_ACC_RDONLY, fapl) : -1;
    if (fapl >= 0) H5Pclose(fapl);
    free(fpath);
    int close_mol = 0; int32_t rrc = AIM_OK;
    hid_t mol = (fid >= 0) ? aim_h5_open_mol_root_ro_nolock(fid, mid, &close_mol, &rrc) : -1;
    free(mid);

    int have_per = 0, geometry_ok = 1, has_periodic = 0;
    if (mol >= 0) {
        hid_t gp = aim_h5_h5_group_open_opt(mol, "periodic");
        hid_t gg = aim_h5_h5_group_open_opt(mol, "geometry");
        hid_t gs = aim_h5_h5_group_open_opt(mol, "system");
        if (gs >= 0) {
            (void)aim_h5_h5_get_i32_scalar(gs, "n_alpha_electrons", &meta->alpha);
            (void)aim_h5_h5_get_i32_scalar(gs, "n_beta_electrons", &meta->beta);
            H5Gclose(gs);
        }
        if (gg >= 0) {
            geometry_ok = aim_h5_h5_get_i32_scalar(gg, "n_atoms", nat_out) && *nat_out >= 0;
            if (geometry_ok && *nat_out > 0) {
                size_t nz = 0, nc = 0, nq = 0, na = (size_t)*nat_out;
                *Z_out = aim_h5_h5_read_f64_all(gg, "atomic_numbers", NULL, NULL, &nz);
                *coords_out = aim_h5_h5_read_f64_all(gg, "coordinates_bohr", NULL, NULL, &nc);
                if (aim_h5_h5_link_exists(gg, "nuclear_charges")) {
                    meta->charge = aim_h5_h5_read_f64_all(gg, "nuclear_charges", NULL, NULL, &nq);
                    geometry_ok = meta->charge && nq == na;
                }
                geometry_ok = geometry_ok && na <= SIZE_MAX / 3 && nz == na &&
                    nc == 3u * na && aim_solid_geometry_ok(*nat_out, *Z_out, meta->charge, *coords_out);
            }
            H5Gclose(gg);
        }
        if (gp >= 0) {
            size_t nl = 0, nm = 0, nr = 0;
            double *lat = aim_h5_h5_read_f64_all(gp, "lattice_vectors_bohr", NULL, NULL, &nl);
            int32_t *ms = aim_h5_h5_read_i32_all(gp, "mesh", NULL, NULL, &nm);
            int grid_rank = 0;
            hsize_t shape[8];
            double *rg = aim_h5_h5_read_f64_all(gp, "rho_grid", &grid_rank, shape, &nr);
            double ne = NAN;
            int32_t count_rc = aim_solid_read_electron_count(mol, gp, &ne, &meta->count_reported);
            double inv[9], det = 0.0;
            has_periodic = 1;
            if (lat && nl == 9 && aim_solid_inv3(lat, inv, &det) && ms && nm == 3 && rg &&
                nr > 0 && nr == aim_solid_grid_count(ms) && grid_rank == 3 &&
                shape[0] == (hsize_t)ms[0] && shape[1] == (hsize_t)ms[1] &&
                shape[2] == (hsize_t)ms[2] && aim_all_finite(rg, nr)) {
                if (count_rc == AIM_ERR_UNSUPPORTED) {
                    double sum = 0.0;
                    for (size_t k = 0; k < nr; ++k) sum += rg[k] / (double)nr;
                    ne = sum * fabs(det);
                }
                if (isfinite(ne) && ne >= 0) {
                    memcpy(lat_out, lat, 9u * sizeof(double));
                    memcpy(mesh_out, ms, 3u * sizeof(int32_t));
                    *rho_out = rg;
                    rg = NULL;
                    *nelec_out = ne;
                    have_per = 1;
                }
            }
            free(lat); free(ms); free(rg);
            H5Gclose(gp);
        }
    }
    if (mol >= 0 && close_mol) H5Gclose(mol);
    if (fid >= 0) H5Fclose(fid);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();

    if (!geometry_ok || (has_periodic && !have_per)) {
        free(*Z_out); *Z_out = NULL;
        free(*coords_out); *coords_out = NULL;
        free(*rho_out); *rho_out = NULL;
        return AIM_ERR_PARSE;
    }
    if (have_per) return AIM_OK;

    /* Fall back to evaluating a molecular aim_wfn onto a periodic bounding cell */
    aim_wfn *wfn = aim_wfn_load_file(aimh5_path, NULL, NULL, NULL, NULL);
    if (!wfn) {
        free(*Z_out); free(*coords_out); *Z_out = NULL; *coords_out = NULL;
        return AIM_ERR_PARSE;
    }
    int32_t nat = aim_wfn_natoms(wfn);
    if (nat != *nat_out || nat <= 0 || !*Z_out || !*coords_out) {
        aim_wfn_destroy(wfn);
        free(*Z_out); free(*coords_out); *Z_out = NULL; *coords_out = NULL;
        return AIM_ERR_PARSE;
    }
    double rmin[3] = {1e30, 1e30, 1e30}, rmax[3] = {-1e30, -1e30, -1e30};
    for (int32_t a = 0; a < nat; ++a) {
        const double *c3 = wfn->atom_xyz + 3 * a;
        for (int d = 0; d < 3; ++d) {
            if (c3[d] < rmin[d]) rmin[d] = c3[d];
            if (c3[d] > rmax[d]) rmax[d] = c3[d];
            (*coords_out)[3 * a + d] = c3[d];
        }
    }
    double box[3];
    for (int d = 0; d < 3; ++d) {
        box[d] = fmax(12.0, (rmax[d] - rmin[d]) + 10.0);
        for (int32_t a = 0; a < nat; ++a) {
            (*coords_out)[3 * a + d] -= (0.5 * (rmin[d] + rmax[d]) - 0.5 * box[d]);
        }
    }
    memset(lat_out, 0, 9u * sizeof(double));
    lat_out[0] = box[0]; lat_out[4] = box[1]; lat_out[8] = box[2];
    for (int d = 0; d < 3; ++d) {
        mesh_out[d] = (mesh_opt3 && mesh_opt3[d] >= 4) ? mesh_opt3[d] : 24;
    }
    size_t tot = aim_solid_grid_count(mesh_out);
    if (!tot) {
        free(*Z_out); *Z_out = NULL;
        free(*coords_out); *coords_out = NULL;
        aim_wfn_destroy(wfn);
        return AIM_ERR_RANGE;
    }
    double *pts = (double *)malloc(3u * tot * sizeof(double));
    double *rg = (double *)calloc(tot, sizeof(double));
    double *rg_img = (double *)malloc(tot * sizeof(double));
    if (!pts || !rg || !rg_img) {
        free(pts); free(rg); free(rg_img); aim_wfn_destroy(wfn);
        free(*Z_out); free(*coords_out); *Z_out = NULL; *coords_out = NULL;
        return AIM_ERR_NOMEM;
    }
    double shift[3] = {0.5 * (rmin[0] + rmax[0]) - 0.5 * box[0],
                       0.5 * (rmin[1] + rmax[1]) - 0.5 * box[1],
                       0.5 * (rmin[2] + rmax[2]) - 0.5 * box[2]};
    int32_t rc = AIM_OK;
    for (int32_t sx = -1; sx <= 1 && rc == AIM_OK; ++sx) {
        for (int32_t sy = -1; sy <= 1 && rc == AIM_OK; ++sy) {
            for (int32_t sz = -1; sz <= 1 && rc == AIM_OK; ++sz) {
                size_t p = 0;
                for (int32_t i0 = 0; i0 < mesh_out[0]; ++i0) {
                    double x = ((double)i0 / (double)mesh_out[0]) * box[0] + shift[0] + (double)sx * box[0];
                    for (int32_t i1 = 0; i1 < mesh_out[1]; ++i1) {
                        double y = ((double)i1 / (double)mesh_out[1]) * box[1] + shift[1] + (double)sy * box[1];
                        for (int32_t i2 = 0; i2 < mesh_out[2]; ++i2) {
                            double z = ((double)i2 / (double)mesh_out[2]) * box[2] + shift[2] + (double)sz * box[2];
                            pts[3u * p + 0u] = x; pts[3u * p + 1u] = y; pts[3u * p + 2u] = z;
                            ++p;
                        }
                    }
                }
                rc = aim_eval_density_batch(ctx, wfn, (aim_int)tot, pts, 0, 0, rg_img, NULL, NULL, NULL, NULL, NULL);
                if (rc == AIM_OK) {
                    for (size_t k = 0; k < tot; ++k) rg[k] += rg_img[k];
                }
            }
        }
    }
    free(pts);
    free(rg_img);
    *nelec_out = aim_wfn_nelec(wfn);
    meta->count_reported = 1;
    aim_wfn_destroy(wfn);
    if (rc == AIM_OK && (!isfinite(*nelec_out) || *nelec_out < 0 || !aim_all_finite(rg, tot)))
        rc = AIM_ERR_RANGE;
    if (rc != AIM_OK) {
        free(rg); free(*Z_out); free(*coords_out); *Z_out = NULL; *coords_out = NULL;
        return rc;
    }
    *rho_out = rg;
    return AIM_OK;
}

int32_t aim_h5_detect_schema(const char *path, int32_t *schema_out)
{
    if (!path || !*path || !schema_out) return AIM_ERR_ARG;
    *schema_out = AIM_H5_SCHEMA_UNKNOWN;

    char *h5p = NULL, *xmlp = NULL;
    if (!aim_solid_read_qe_path_pair(path, &h5p, &xmlp)) return AIM_ERR_NOMEM;
    char *fpath = NULL, *mid = NULL;
    int32_t s_rc = aim_h5_split_path_target(h5p, &fpath, &mid);
    free(mid);
    if (s_rc != AIM_OK || !fpath) {
        free(h5p); free(xmlp); free(fpath);
        return AIM_ERR_NOMEM;
    }
    free(h5p); free(xmlp);

    if (!aim_h5_file_has_magic(fpath)) {
        free(fpath);
        return AIM_OK;
    }

    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fapl = aim_h5_make_fapl(0);
    hid_t fid = (fapl >= 0) ? H5Fopen(fpath, H5F_ACC_RDONLY, fapl) : -1;
    if (fapl >= 0) H5Pclose(fapl);
    free(fpath);
    if (fid >= 0) {
        char fmt[64] = {0};
        if (aim_h5_h5_link_exists(fid, "format") &&
            aim_solid_get_str_any(fid, "format", fmt, sizeof(fmt)) &&
            strncmp(fmt, "ES-HDF", 6) == 0) {
            *schema_out = AIM_H5_SCHEMA_ESHDF;
        } else if (aim_h5_h5_link_exists(fid, "supercell/primitive_vectors") &&
                   aim_h5_h5_link_exists(fid, "electrons/density")) {
            *schema_out = AIM_H5_SCHEMA_ESHDF;
        } else if (aim_h5_h5_link_exists(fid, "MillerIndices") &&
                   aim_h5_h5_link_exists(fid, "rhotot_g")) {
            *schema_out = AIM_H5_SCHEMA_QEH5;
        } else if (H5Aexists(fid, "format") > 0 &&
                   aim_h5_h5_get_str_attr(fid, "format", fmt, sizeof(fmt)) &&
                   aim_h5_format_attr_ok(fmt)) {
            *schema_out = AIM_H5_SCHEMA_AIMH5;
        } else if ((aim_h5_h5_link_exists(fid, "nucleus/nucleus_charge") &&
                    aim_h5_h5_link_exists(fid, "basis/basis_shell_ang_mom")) ||
                   (aim_h5_h5_link_exists(fid, "nucleus/num") &&
                   (aim_h5_h5_link_exists(fid, "basis/shell_num") ||
                    aim_h5_h5_link_exists(fid, "electron/num") ||
                    aim_h5_h5_link_exists(fid, "mo/num")))) {
            *schema_out = AIM_H5_SCHEMA_TREXIO;
        }
        H5Fclose(fid);
    }
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return AIM_OK;
}

int32_t aim_h5_import_eshdf(aim_ctx *ctx, const char *eshdf_path, const char *aimh5_out_path)
{
    (void)ctx;
    if (!eshdf_path || !*eshdf_path || !aimh5_out_path || !*aimh5_out_path) return AIM_ERR_ARG;

    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fapl = aim_h5_make_fapl(0);
    hid_t fid = (fapl >= 0) ? H5Fopen(eshdf_path, H5F_ACC_RDONLY, fapl) : -1;
    if (fapl >= 0) H5Pclose(fapl);
    if (fid < 0) {
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return AIM_ERR_IO;
    }

    int32_t rc = AIM_ERR_PARSE;
    size_t nlat = 0, nat_len = 0, nsids = 0, ngv = 0, nd0 = 0, nd1 = 0, nm = 0;
    double *lat = aim_h5_h5_read_f64_all(fid, "supercell/primitive_vectors", NULL, NULL, &nlat);
    int32_t nat = 0, nsp = 0, nspin = 1, n_g = 0;
    int valid = aim_h5_h5_get_i32_scalar(fid, "atoms/number_of_atoms", &nat) && nat >= 0 &&
                aim_h5_h5_get_i32_scalar(fid, "atoms/number_of_species", &nsp) && nsp >= 0 &&
                (nat == 0 || nsp > 0) && (size_t)nat <= SIZE_MAX / (3 * sizeof(double));
    double *pos = aim_h5_h5_read_f64_all(fid, "atoms/positions", NULL, NULL, &nat_len);
    int32_t *sids = aim_h5_h5_read_i32_all(fid, "atoms/species_ids", NULL, NULL, &nsids);
    double *Z_sp = valid && nsp ? calloc((size_t)nsp, sizeof(*Z_sp)) : NULL;
    double *q_sp = valid && nsp ? calloc((size_t)nsp, sizeof(*q_sp)) : NULL;
    size_t ncharge = 0;
    aim_solid_metadata meta = {NULL, -1, -1, 0};
    if (valid && nsp && (!Z_sp || !q_sp)) { valid = 0; rc = AIM_ERR_NOMEM; }
    for (int32_t i = 0; valid && i < nsp; ++i) {
        char grp[64];
        snprintf(grp, sizeof(grp), "atoms/species_%d", (int)i);
        hid_t sp = aim_h5_h5_group_open_opt(fid, grp);
        valid = sp >= 0 && aim_h5_h5_get_f64_scalar(sp, "atomic_number", Z_sp + i);
        if (valid && aim_h5_h5_link_exists(sp, "valence_charge")) {
            valid = aim_h5_h5_get_f64_scalar(sp, "valence_charge", q_sp + i);
            ++ncharge;
        }
        if (sp >= 0) H5Gclose(sp);
    }
    if (ncharge && ncharge != (size_t)nsp) valid = 0;
    if (valid && nat > 0 && aim_h5_h5_link_exists(fid, "atoms/positions")) {
        int rank = 0;
        hsize_t dims[8];
        valid = aim_h5_h5_get_dset_dims(fid, "atoms/positions", &rank, dims, NULL) &&
                rank == 2 && dims[1] == 3;
    }
    if (nat && (!sids || !pos || nsids != (size_t)nat || nat_len != 3u*(size_t)nat)) valid = 0;
    double nelec = NAN;
    size_t ncount = 0;
    if (aim_h5_h5_link_exists(fid, "electrons/number_of_electrons")) {
        double *counts = aim_h5_h5_read_f64_all(fid, "electrons/number_of_electrons", NULL, NULL, &ncount);
        if (!counts || (ncount != 1 && ncount != 2) || !aim_all_finite(counts, ncount)) valid = 0;
        else if (ncount == 1) { nelec = counts[0]; if (nelec < 0) valid = 0; }
        else {
            for (size_t i = 0; i < 2; ++i)
                if (!(counts[i] >= 0 && counts[i] <= INT32_MAX && counts[i] == floor(counts[i]))) valid = 0;
            if (valid) {
                meta.alpha = (int32_t)counts[0]; meta.beta = (int32_t)counts[1];
                nelec = counts[0] + counts[1];
            }
        }
        free(counts);
        meta.count_reported = isfinite(nelec) != 0;
    }
    if (aim_h5_h5_link_exists(fid, "electrons/number_of_spins") &&
        !aim_h5_h5_get_i32_scalar(fid, "electrons/number_of_spins", &nspin)) valid = 0;
    if (aim_h5_h5_link_exists(fid, "electrons/density/number_of_gvectors") &&
        (!aim_h5_h5_get_i32_scalar(fid, "electrons/density/number_of_gvectors", &n_g) || n_g <= 0)) valid = 0;
    int32_t *gvecs = aim_h5_h5_read_i32_all(fid, "electrons/density/gvectors", NULL, NULL, &ngv);
    int32_t *mesh_rd = aim_h5_h5_read_i32_all(fid, "electrons/density/mesh", NULL, NULL, &nm);
    double *d0 = aim_h5_h5_read_f64_all(fid, "electrons/density/spin_0/density_g", NULL, NULL, &nd0);
    double *d1 = (nspin > 1) ? aim_h5_h5_read_f64_all(fid, "electrons/density/spin_1/density_g", NULL, NULL, &nd1) : NULL;

    int rank = 0;
    hsize_t shape[8];
    if (!aim_h5_h5_get_dset_dims(fid, "electrons/density/gvectors", &rank, shape, NULL) ||
        rank != 2 || shape[1] != 3) valid = 0;
    if (aim_h5_h5_link_exists(fid, "electrons/density/mesh") &&
        (!mesh_rd || nm != 3 || !aim_solid_grid_count(mesh_rd))) valid = 0;
    H5Fclose(fid);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();

    if (valid && lat && nlat == 9 && gvecs && d0 && ngv >= 3 && ngv <= INT32_MAX && (ngv % 3u == 0u)) {
        int32_t ng_use = (int32_t)(ngv / 3u);
        if ((n_g == 0 || n_g == ng_use) && (nspin == 1 || (nspin == 2 && d1 && nd1 == nd0)) && nd0 == (size_t)ng_use * 2u) {
            if (d1 && nd1 == nd0) {
                for (size_t k = 0; k < nd0; ++k) d0[k] += d1[k];
            }
            int32_t mesh[3] = {16, 16, 16};
            if (mesh_rd && nm == 3 && mesh_rd[0] > 0 && mesh_rd[1] > 0 && mesh_rd[2] > 0) {
                memcpy(mesh, mesh_rd, 3u * sizeof(int32_t));
            } else {
                if (aim_solid_mesh_from_gvecs(ng_use, gvecs, mesh) != AIM_OK) mesh[0] = 0;
            }
            double *Z_at = (nat > 0) ? (double *)calloc((size_t)nat, sizeof(double)) : NULL;
            if (nat > 0 && ncharge) meta.charge = calloc((size_t)nat, sizeof(*meta.charge));
            if (nat && (!Z_at || (ncharge && !meta.charge))) { valid = 0; rc = AIM_ERR_NOMEM; }
            for (int32_t a = 0; valid && a < nat; ++a) {
                int32_t sp = sids[a];
                if (sp < 0 || sp >= nsp) { valid = 0; break; }
                Z_at[a] = Z_sp[sp];
                if (meta.charge) meta.charge[a] = q_sp[sp];
            }
            double *rho_grid = NULL, ne_calc = 0.0;
            if (valid) rc = aim_solid_fft_from_gvecs(lat, mesh, nelec, ng_use, gvecs, d0, 0, &rho_grid, &ne_calc);
            if (rc == AIM_OK)
                rc = aim_solid_write_aimh5_periodic(aimh5_out_path, "ES-HDF Import", "ES-HDF",
                    nat, Z_at, pos, &meta, lat, mesh, ne_calc, rho_grid, ng_use, gvecs, d0);
            free(rho_grid);
            free(Z_at);
        }
    }

    free(lat); free(pos); free(sids); free(Z_sp); free(q_sp); free(meta.charge);
    free(gvecs); free(mesh_rd); free(d0); free(d1);
    return rc;
}

int32_t aim_h5_export_eshdf(
    aim_ctx *ctx, const char *aimh5_path, const char *eshdf_out_path, const int32_t mesh_opt3[3])
{
    if (!aimh5_path || !*aimh5_path || !eshdf_out_path || !*eshdf_out_path) return AIM_ERR_ARG;

    int32_t nat = 0, mesh[3] = {16, 16, 16};
    double *Z = NULL, *coords = NULL, *rho = NULL;
    double lat[9], nelec = 0.0;
    aim_solid_metadata meta;
    int32_t rc = aim_solid_extract_periodic_from_aimh5(
        ctx, aimh5_path, mesh_opt3, &nat, &Z, &coords, &meta, lat, mesh, &nelec, &rho);
    if (rc != AIM_OK) { free(meta.charge); return rc; }

    size_t tot = (size_t)mesh[0] * (size_t)mesh[1] * (size_t)mesh[2];
    double *re = (double *)malloc(tot * sizeof(double));
    double *im = (double *)calloc(tot, sizeof(double));
    int32_t *gvecs = (int32_t *)malloc(3u * tot * sizeof(int32_t));
    double *dens_g = (double *)malloc(2u * tot * sizeof(double));
    if (!re || !im || !gvecs || !dens_g) {
        free(re); free(im); free(gvecs); free(dens_g);
        free(Z); free(coords); free(rho); free(meta.charge);
        return AIM_ERR_NOMEM;
    }
    memcpy(re, rho, tot * sizeof(double));
    rc = aim_solid_fft3d(mesh, -1.0, re, im);
    if (rc != AIM_OK) {
        free(re); free(im); free(gvecs); free(dens_g);
        free(Z); free(coords); free(rho); free(meta.charge);
        return rc;
    }
    for (int32_t i0 = 0; i0 < mesh[0]; ++i0) {
        int32_t h0 = (i0 <= mesh[0] / 2) ? i0 : (i0 - mesh[0]);
        for (int32_t i1 = 0; i1 < mesh[1]; ++i1) {
            int32_t h1 = (i1 <= mesh[1] / 2) ? i1 : (i1 - mesh[1]);
            for (int32_t i2 = 0; i2 < mesh[2]; ++i2) {
                int32_t h2 = (i2 <= mesh[2] / 2) ? i2 : (i2 - mesh[2]);
                size_t k = ((size_t)i0 * (size_t)mesh[1] + (size_t)i1) * (size_t)mesh[2] + (size_t)i2;
                gvecs[3u * k + 0u] = h0;
                gvecs[3u * k + 1u] = h1;
                gvecs[3u * k + 2u] = h2;
                dens_g[2u * k + 0u] = re[k];
                dens_g[2u * k + 1u] = im[k];
            }
        }
    }
    free(re); free(im);

    /* Atoms with distinct effective ionic charges are different ES-HDF species. */
    int32_t *sp_atom = (nat > 0) ? (int32_t *)calloc((size_t)nat, sizeof(int32_t)) : NULL;
    int32_t *sids = (nat > 0) ? (int32_t *)calloc((size_t)nat, sizeof(int32_t)) : NULL;
    if (nat > 0 && (!sp_atom || !sids)) {
        free(sp_atom); free(sids); free(gvecs); free(dens_g);
        free(Z); free(coords); free(rho); free(meta.charge);
        return AIM_ERR_NOMEM;
    }
    int32_t nsp = 0;
    for (int32_t a = 0; a < nat; ++a) {
        int32_t found = -1;
        for (int32_t s = 0; s < nsp; ++s) {
            if (Z[sp_atom[s]] == Z[a] && (!meta.charge || meta.charge[sp_atom[s]] == meta.charge[a])) { found = s; break; }
        }
        if (found < 0) {
            found = nsp;
            sp_atom[nsp++] = a;
        }
        sids[a] = found;
    }

    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fapl = aim_h5_make_fapl(1);
    hid_t fcpl = aim_h5_make_fcpl();
    hid_t fid = (fapl >= 0 && fcpl >= 0) ? H5Fcreate(eshdf_out_path, H5F_ACC_TRUNC, fcpl, fapl) : -1;
    if (fapl >= 0) H5Pclose(fapl);
    if (fcpl >= 0) H5Pclose(fcpl);

    int ok = (fid >= 0);
    if (ok) {
        const int32_t ver[3] = {2, 1, 0};
        const int32_t app_ver[3] = {AIM_VERSION_MAJOR, AIM_VERSION_MINOR, AIM_VERSION_PATCH};
        hsize_t d3[1] = {3};
        hid_t g_app = aim_h5_h5_ensure_group(fid, "application");
        hid_t g_sup = aim_h5_h5_ensure_group(fid, "supercell");
        hid_t g_atm = aim_h5_h5_ensure_group(fid, "atoms");
        hid_t g_el  = aim_h5_h5_ensure_group(fid, "electrons");
        if (g_app < 0 || g_sup < 0 || g_atm < 0 || g_el < 0) ok = 0;
        if (ok) {
            ok = aim_h5_h5_put_str_scalar(fid, "format", "ES-HDF") &&
                 aim_h5_h5_put_i32_arr(fid, "version", 1, d3, ver) &&
                 aim_h5_h5_put_str_scalar(g_app, "code", "aim") &&
                 aim_h5_h5_put_i32_arr(g_app, "version", 1, d3, app_ver);
        }
        if (ok) {
            hsize_t d33[2] = {3, 3};
            ok = aim_h5_h5_put_f64_arr(g_sup, "primitive_vectors", 2, d33, lat);
        }
        if (ok) {
            hsize_t d_na[1] = {(hsize_t)nat};
            hsize_t d_p[2]  = {(hsize_t)nat, 3};
            double z0[3] = {0.0, 0.0, 0.0};
            int32_t s0 = 0;
            ok = aim_h5_h5_put_i32_scalar(g_atm, "number_of_atoms", nat) &&
                 aim_h5_h5_put_i32_scalar(g_atm, "number_of_species", nsp) &&
                 aim_h5_h5_put_f64_arr(g_atm, "positions", 2, d_p, nat > 0 ? coords : z0) &&
                 aim_h5_h5_put_i32_arr(g_atm, "species_ids", 1, d_na, nat > 0 ? sids : &s0);
            for (int32_t s = 0; ok && s < nsp; ++s) {
                char spname[32];
                snprintf(spname, sizeof(spname), "species_%d", (int)s);
                hid_t gsp = aim_h5_h5_ensure_group(g_atm, spname);
                if (gsp < 0) { ok = 0; break; }
                int32_t atom = sp_atom[s], number = (int32_t)Z[atom];
                ok = aim_h5_h5_put_i32_scalar(gsp, "atomic_number", number) &&
                     aim_h5_h5_put_str_scalar(gsp, "name", aim_solid_symbol_from_z(number));
                if (ok && meta.charge)
                    ok = aim_h5_h5_put_f64_scalar(gsp, "valence_charge", meta.charge[atom]);
                H5Gclose(gsp);
            }
        }
        if (ok) {
            hid_t gd = aim_h5_h5_ensure_group(g_el, "density");
            hid_t gs0 = (gd >= 0) ? aim_h5_h5_ensure_group(gd, "spin_0") : -1;
            if (gd < 0 || gs0 < 0) ok = 0;
            if (ok) {
                hsize_t d_gv[2] = {tot, 3};
                hsize_t d_dg[2] = {tot, 2};
                ok = aim_h5_h5_put_i32_scalar(g_el, "number_of_spins", 1) &&
                     aim_h5_h5_put_i32_scalar(g_el, "number_of_kpoints", 0) &&
                     aim_h5_h5_put_i32_arr(gd, "mesh", 1, d3, mesh) &&
                     aim_h5_h5_put_i32_scalar(gd, "number_of_gvectors", (int32_t)tot) &&
                     aim_h5_h5_put_i32_arr(gd, "gvectors", 2, d_gv, gvecs) &&
                     aim_h5_h5_put_f64_arr(gs0, "density_g", 2, d_dg, dens_g);
                if (ok && meta.alpha >= 0 && meta.beta >= 0) {
                    int32_t counts[2] = {meta.alpha, meta.beta};
                    const hsize_t d2[1] = {2};
                    ok = aim_h5_h5_put_i32_arr(g_el, "number_of_electrons", 1, d2, counts);
                }
            }
            if (gs0 >= 0) H5Gclose(gs0);
            if (gd >= 0) H5Gclose(gd);
        }
        if (g_el >= 0) H5Gclose(g_el);
        if (g_atm >= 0) H5Gclose(g_atm);
        if (g_sup >= 0) H5Gclose(g_sup);
        if (g_app >= 0) H5Gclose(g_app);
        if (H5Fclose(fid) < 0) ok = 0;
    }
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();

    free(sp_atom); free(sids); free(gvecs); free(dens_g);
    free(Z); free(coords); free(rho); free(meta.charge);
    return ok ? AIM_OK : AIM_ERR_IO;
}

/* Restrict attribute searches to the current XML start tag. QE emits
 * decimal integers with double-quoted attribute values in its schema. */
static int aim_solid_qe_i32_attr(const char *tag, const char *key, int32_t *out)
{
    const char *gt = strchr(tag, '>'), *attr = strstr(tag, key);
    if (!gt || !attr || attr >= gt) return 0;
    const char *start = attr + strlen(key);
    char *end = NULL;
    errno = 0;
    long value = strtol(start, &end, 10);
    if (errno == ERANGE || end <= start || end >= gt || *end != '"' ||
        value < 0 || value > INT32_MAX) return 0;
    *out = (int32_t)value;
    return 1;
}

static int aim_solid_parse_qe_xml(
    const char *xml_path, double lat_io[9], int32_t mesh_io[3],
    int32_t *nat_out, double **Z_out, double **coords_out, double *nelec_out)
{
    FILE *fp = fopen(xml_path, "rb");
    if (!fp) return errno == ENOENT ? AIM_OK : AIM_ERR_IO;
    if (fseek(fp, 0, SEEK_END) != 0) { fclose(fp); return AIM_ERR_IO; }
    long sz = ftell(fp);
    if (sz <= 0 || sz > 64L * 1024L * 1024L) { fclose(fp); return AIM_ERR_RANGE; }
    if (fseek(fp, 0, SEEK_SET) != 0) { fclose(fp); return AIM_ERR_IO; }
    char *buf = malloc((size_t)sz + 1u);
    if (!buf) { fclose(fp); return AIM_ERR_NOMEM; }
    size_t nr = fread(buf, 1, (size_t)sz, fp);
    fclose(fp);
    buf[nr] = '\0';
    int rc = AIM_ERR_PARSE;
    double *Z = NULL, *C = NULL;
    char *output = strstr(buf, "<output>"), *out_end = output ? strstr(output, "</output>") : NULL;
    if (nr != (size_t)sz || !out_end) goto done;
    *out_end = '\0';
    char *structure = strstr(output, "<atomic_structure ");
    const char *fg = strstr(output, "<fft_grid ");
    const char *ne_tag = strstr(output, "<nelec>");
    if (fg && (!aim_solid_qe_i32_attr(fg, " nr1=\"", mesh_io) ||
               !aim_solid_qe_i32_attr(fg, " nr2=\"", mesh_io+1) ||
               !aim_solid_qe_i32_attr(fg, " nr3=\"", mesh_io+2) || !aim_solid_grid_count(mesh_io))) goto done;
    if (ne_tag) {
        double ne;
        if (!aim_h5_block_reals_span(ne_tag, out_end, "nelec", 1, &ne) || ne < 0) goto done;
        *nelec_out = ne;
    }
    if (structure) {
        int32_t nat;
        if (!aim_solid_qe_i32_attr(structure, " nat=\"", &nat) ||
            (size_t)nat > SIZE_MAX / (3u*sizeof(double))) goto done;
        char *struct_end = strstr(structure, "</atomic_structure>");
        if (!struct_end) goto done;
        *struct_end = '\0';
        const char *cell = strstr(structure, "<cell>"), *ap = strstr(structure, "<atomic_positions>");
        const char *ap_end = ap ? strstr(ap, "</atomic_positions>") : NULL;
        if (!cell || !ap_end) goto done;
        const char *tags[3] = {"<a1>", "<a2>", "<a3>"};
        for (size_t r = 0; r < 3; ++r) {
            const char *pos = strstr(cell, tags[r]);
            double *v = lat_io + 3*r;
            if (!pos || !aim_solid_read3(pos+4, v)) goto done;
        }
        if (nat) {
            Z = malloc((size_t)nat*sizeof(*Z));
            C = malloc(3u*(size_t)nat*sizeof(*C));
            if (!Z || !C) { rc = AIM_ERR_NOMEM; goto done; }
        }
        int32_t count = 0;
        const char *atom = ap;
        while ((atom = strstr(atom, "<atom ")) && atom < ap_end) {
            const char *nm = strstr(atom, " name=\""), *gt = strchr(atom, '>');
            if (!nm || !gt || nm >= gt || gt >= ap_end || count >= nat) goto done;
            nm += 7;
            const char *end = strchr(nm, '"');
            char sym[32];
            if (!end || end > gt || end == nm || (size_t)(end-nm) >= sizeof(sym)) goto done;
            memcpy(sym, nm, (size_t)(end-nm)); sym[end-nm] = '\0';
            double *v = C + 3u*(size_t)count;
            Z[count] = (double)aim_solid_z_from_symbol(sym);
            if (Z[count] == 0 || !aim_solid_read3(gt+1, v)) goto done;
            ++count;
            atom = gt+1;
        }
        if (count != nat || !aim_solid_geometry_ok(nat, Z, NULL, C)) goto done;
        *nat_out = nat; *Z_out = Z; *coords_out = C;
        Z = C = NULL;
    }
    rc = AIM_OK;
done:
    free(Z); free(C); free(buf);
    return rc;
}

int32_t aim_h5_import_qeh5(aim_ctx *ctx, const char *qe_path_or_savedir, const char *aimh5_out_path)
{
    (void)ctx;
    if (!qe_path_or_savedir || !*qe_path_or_savedir || !aimh5_out_path || !*aimh5_out_path) {
        return AIM_ERR_ARG;
    }
    char *h5p = NULL, *xmlp = NULL;
    if (!aim_solid_read_qe_path_pair(qe_path_or_savedir, &h5p, &xmlp)) return AIM_ERR_NOMEM;

    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fapl = aim_h5_make_fapl(0);
    hid_t fid = (fapl >= 0) ? H5Fopen(h5p, H5F_ACC_RDONLY, fapl) : -1;
    if (fapl >= 0) H5Pclose(fapl);
    if (fid < 0) {
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        free(h5p); free(xmlp);
        return AIM_ERR_IO;
    }

    char gstr[32] = ".FALSE.";
    int gamma_only = 0;
    if (aim_h5_h5_get_str_attr(fid, "gamma_only", gstr, sizeof(gstr))) {
        if (strstr(gstr, "TRUE") != NULL || strstr(gstr, "true") != NULL) gamma_only = 1;
    }
    size_t nmill = 0, nrho = 0;
    int rank = 0;
    hsize_t shape[8];
    int32_t *mill = aim_h5_h5_read_i32_all(fid, "MillerIndices", &rank, shape, &nmill);
    int valid = mill && rank == 2 && shape[1] == 3;
    if (H5Aexists(fid, "ngm_g") > 0) {
        int32_t ng = 0;
        valid = valid && aim_h5_h5_get_i32_attr(fid, "ngm_g", &ng) && ng >= 1 && (hsize_t)ng == shape[0];
    }
    double *rhotot = aim_h5_h5_read_f64_all(fid, "rhotot_g", NULL, NULL, &nrho);

    double lat[9] = {0.0};
    double bg[9] = {0.0};
    int have_bg = 0;
    if (aim_h5_h5_link_exists(fid, "MillerIndices")) {
        hid_t dm = H5Dopen2(fid, "MillerIndices", H5P_DEFAULT);
        if (dm >= 0) {
            if (aim_solid_get_f64_attr_arr(dm, "bg1", &bg[0], 3) &&
                aim_solid_get_f64_attr_arr(dm, "bg2", &bg[3], 3) &&
                aim_solid_get_f64_attr_arr(dm, "bg3", &bg[6], 3)) {
                double inv_bg[9], det_bg = 0.0;
                if (aim_solid_inv3(bg, inv_bg, &det_bg)) {
                    for (int i = 0; i < 3; ++i) {
                        for (int j = 0; j < 3; ++j) {
                            lat[3 * i + j] = 2.0 * aim_solid_pi() * inv_bg[3 * j + i];
                        }
                    }
                    have_bg = 1;
                }
            }
            H5Dclose(dm);
        }
    }
    H5Fclose(fid);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();

    int32_t rc = AIM_ERR_PARSE;
    if (valid && rhotot && nmill >= 3u && nmill <= INT32_MAX && (nmill % 3u == 0u) && nrho == 2u * (nmill / 3u)) {
        int32_t n_g = (int32_t)(nmill / 3u);
        int32_t mesh[3] = {16, 16, 16};
        if (aim_solid_mesh_from_gvecs(n_g, mill, mesh) != AIM_OK) {
            free(mill); free(rhotot); free(h5p); free(xmlp);
            return AIM_ERR_RANGE;
        }
        int32_t nat = 0;
        double *Z = NULL, *coords = NULL;
        double nelec = NAN;
        double lat_xml[9];
        memcpy(lat_xml, lat, sizeof(lat));
        rc = aim_solid_parse_qe_xml(xmlp, lat_xml, mesh, &nat, &Z, &coords, &nelec);
        if (rc == AIM_OK && have_bg) {
            /* A neighboring XML file must describe the same reciprocal cell. */
            for (int i = 0; i < 9; ++i)
                if (fabs(lat[i]-lat_xml[i]) > 1e-7 * fmax(1.0, fabs(lat[i]))) rc = AIM_ERR_PARSE;
        }
        double *rho_grid = NULL, ne_calc = 0.0;
        if (rc == AIM_OK)
            rc = aim_solid_fft_from_gvecs(lat_xml, mesh, nelec, n_g, mill, rhotot, gamma_only, &rho_grid, &ne_calc);
        if (rc == AIM_OK) {
            const aim_solid_metadata meta = {NULL, -1, -1, isfinite(nelec) != 0};
            rc = aim_solid_write_aimh5_periodic(
                aimh5_out_path, "QEH5 Import", "QEH5",
                nat, Z, coords, &meta, lat_xml, mesh, ne_calc, rho_grid, n_g, mill, rhotot);
            free(rho_grid);
        }
        free(Z); free(coords);
    }

    free(mill); free(rhotot); free(h5p); free(xmlp);
    return rc;
}

int32_t aim_h5_export_qeh5(
    aim_ctx *ctx, const char *aimh5_path, const char *qe_out_path, const int32_t mesh_opt3[3])
{
    if (!aimh5_path || !*aimh5_path || !qe_out_path || !*qe_out_path) return AIM_ERR_ARG;

    int32_t nat = 0, mesh[3] = {16, 16, 16};
    double *Z = NULL, *coords = NULL, *rho = NULL;
    double lat[9], nelec = 0.0;
    aim_solid_metadata meta;
    int32_t rc = aim_solid_extract_periodic_from_aimh5(
        ctx, aimh5_path, mesh_opt3, &nat, &Z, &coords, &meta, lat, mesh, &nelec, &rho);
    if (rc != AIM_OK) { free(meta.charge); return rc; }

    double inv_lat[9], det = 0.0;
    if (!aim_solid_inv3(lat, inv_lat, &det)) {
        free(Z); free(coords); free(rho); free(meta.charge);
        return AIM_ERR_RANGE;
    }
    double bg[3][3];
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            bg[i][j] = 2.0 * aim_solid_pi() * inv_lat[3 * j + i];
        }
    }

    size_t tot = (size_t)mesh[0] * (size_t)mesh[1] * (size_t)mesh[2];
    double *re = (double *)malloc(tot * sizeof(double));
    double *im = (double *)calloc(tot, sizeof(double));
    int32_t *mill = (int32_t *)malloc(3u * tot * sizeof(int32_t));
    double *rhotot_g = (double *)malloc(2u * tot * sizeof(double));
    if (!re || !im || !mill || !rhotot_g) {
        free(re); free(im); free(mill); free(rhotot_g);
        free(Z); free(coords); free(rho); free(meta.charge);
        return AIM_ERR_NOMEM;
    }
    memcpy(re, rho, tot * sizeof(double));
    rc = aim_solid_fft3d(mesh, -1.0, re, im);
    if (rc != AIM_OK) {
        free(re); free(im); free(mill); free(rhotot_g);
        free(Z); free(coords); free(rho); free(meta.charge);
        return rc;
    }
    for (int32_t i0 = 0; i0 < mesh[0]; ++i0) {
        int32_t h0 = (i0 <= mesh[0] / 2) ? i0 : (i0 - mesh[0]);
        for (int32_t i1 = 0; i1 < mesh[1]; ++i1) {
            int32_t h1 = (i1 <= mesh[1] / 2) ? i1 : (i1 - mesh[1]);
            for (int32_t i2 = 0; i2 < mesh[2]; ++i2) {
                int32_t h2 = (i2 <= mesh[2] / 2) ? i2 : (i2 - mesh[2]);
                size_t k = ((size_t)i0 * (size_t)mesh[1] + (size_t)i1) * (size_t)mesh[2] + (size_t)i2;
                mill[3u * k + 0u] = h0; mill[3u * k + 1u] = h1; mill[3u * k + 2u] = h2;
                rhotot_g[2u * k + 0u] = re[k];
                rhotot_g[2u * k + 1u] = im[k];
            }
        }
    }
    free(re); free(im);

    char *h5_target = NULL, *xml_target = NULL;
    int is_dir = 0;
#if !defined(_WIN32) && !defined(AIM_DISABLE_POSIX)
    struct stat st;
    if (stat(qe_out_path, &st) == 0 && S_ISDIR(st.st_mode)) is_dir = 1;
#endif
    size_t qlen = strlen(qe_out_path);
    int save_dir = is_dir || (qlen >= 5 && strcmp(qe_out_path + qlen - 5, ".save") == 0);
    if (save_dir) {
#if !defined(_WIN32) && !defined(AIM_DISABLE_POSIX)
        if (!is_dir) (void)mkdir(qe_out_path, 0777);
#endif
        h5_target = (char *)malloc(qlen + 32u);
        xml_target = (char *)malloc(qlen + 32u);
        if (h5_target && xml_target) {
            snprintf(h5_target, qlen + 32u, "%s/charge-density.hdf5", qe_out_path);
            snprintf(xml_target, qlen + 32u, "%s/data-file-schema.xml", qe_out_path);
        }
    } else {
        h5_target = (char *)malloc(qlen + 1u);
        if (h5_target) memcpy(h5_target, qe_out_path, qlen + 1u);
    }

    int ok = h5_target && (!save_dir || xml_target);
    if (ok) {
        aim_h5_io_lock();
        H5E_auto2_t old_func = NULL; void *old_client = NULL;
        aim_h5_silence_h5_errors_begin(&old_func, &old_client);
        hid_t fapl = aim_h5_make_fapl(1);
        hid_t fcpl = aim_h5_make_fcpl();
        hid_t fid = (fapl >= 0 && fcpl >= 0) ? H5Fcreate(h5_target, H5F_ACC_TRUNC, fcpl, fapl) : -1;
        if (fapl >= 0) H5Pclose(fapl);
        if (fcpl >= 0) H5Pclose(fcpl);
        ok = (fid >= 0);
        if (ok) {
            hsize_t d_m[2] = {tot, 3};
            hsize_t d_r[1] = {2u * tot};
            hsize_t d3[1] = {3};
            ok = aim_h5_h5_put_str_attr(fid, "gamma_only", ".FALSE.") &&
                 aim_h5_h5_put_i32_attr(fid, "ngm_g", (int32_t)tot) &&
                 aim_h5_h5_put_i32_attr(fid, "nspin", 1) &&
                 aim_h5_h5_put_i32_arr(fid, "MillerIndices", 2, d_m, mill) &&
                 aim_h5_h5_put_f64_arr(fid, "rhotot_g", 1, d_r, rhotot_g);
            if (ok) {
                hid_t dm = H5Dopen2(fid, "MillerIndices", H5P_DEFAULT);
                if (dm >= 0) {
                    ok = aim_solid_put_f64_attr_arr(dm, "bg1", 1, d3, bg[0]) &&
                         aim_solid_put_f64_attr_arr(dm, "bg2", 1, d3, bg[1]) &&
                         aim_solid_put_f64_attr_arr(dm, "bg3", 1, d3, bg[2]);
                    H5Dclose(dm);
                } else ok = 0;
            }
            if (H5Fclose(fid) < 0) ok = 0;
        }
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
    }

    if (ok && xml_target) {
        FILE *xf = fopen(xml_target, "wb");
        if (!xf) ok = 0;
        else {
            fprintf(xf,
                    "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"
                    "<qes:espresso xmlns:qes=\"http://www.quantum-espresso.org/ns/qes/qes-1.0\" Units=\"Hartree atomic units\">\n  <output>\n    <atomic_structure nat=\"%d\">\n"
                    "      <atomic_positions>\n", (int)nat);
            for (int32_t a = 0; a < nat; ++a) {
                int32_t za = (int32_t)llround(Z[a]);
                fprintf(xf, "        <atom name=\"%s\" index=\"%d\">%.15g %.15g %.15g</atom>\n",
                        aim_solid_symbol_from_z(za), (int)(a + 1),
                        coords[3 * a + 0], coords[3 * a + 1], coords[3 * a + 2]);
            }
            fprintf(xf,
                    "      </atomic_positions>\n      <cell>\n"
                    "        <a1>%.15g %.15g %.15g</a1>\n"
                    "        <a2>%.15g %.15g %.15g</a2>\n"
                    "        <a3>%.15g %.15g %.15g</a3>\n"
                    "      </cell>\n    </atomic_structure>\n"
                    "    <basis_set>\n      <fft_grid nr1=\"%d\" nr2=\"%d\" nr3=\"%d\"/>\n"
                    "      <ngm>%zu</ngm>\n    </basis_set>\n",
                    lat[0], lat[1], lat[2], lat[3], lat[4], lat[5], lat[6], lat[7], lat[8],
                    (int)mesh[0], (int)mesh[1], (int)mesh[2], tot);
            if (meta.count_reported)
                fprintf(xf, "    <band_structure>\n      <nelec>%.17g</nelec>\n    </band_structure>\n", nelec);
            fputs("  </output>\n</qes:espresso>\n", xf);
            if (ferror(xf)) ok = 0;
            if (fclose(xf) != 0) ok = 0;
        }
    }

    free(h5_target); free(xml_target);
    free(mill); free(rhotot_g);
    free(Z); free(coords); free(rho); free(meta.charge);
    return ok ? AIM_OK : AIM_ERR_IO;
}

static int aim_solid_trexio_dim(hid_t file, const char *group, const char *attr, int32_t *dim)
{
    hid_t g = aim_h5_h5_group_open_opt(file, group);
    if (g < 0) return 0;
    int64_t value = -1;
    int ok = aim_h5_h5_get_i64_attr(g, attr, &value) && value >= 0 && value <= INT32_MAX;
    if (ok) *dim = (int32_t)value;
    H5Gclose(g);
    return ok;
}

/* Reorder TREXIO real spherical harmonics within a shell into aim_wfn_create_gto order:
 * TREXIO l>=2: m = 0, +1, -1, +2, -2, ..., l=1: (z,x,y); libaim l>=2: m=-l..+l, l=1: (x,y,z). */
static void aim_solid_trexio_perm_to_aim(int32_t l, int32_t cart, int32_t *perm_out)
{
    int32_t ncomp = aim_shell_ncomp(l, cart);
    if (cart == 1 || l == 0) {
        for (int32_t i = 0; i < ncomp; ++i) perm_out[i] = i;
        return;
    }
    if (l == 1) {
        /* TREXIO [0:z, 1:x, 2:y] -> libaim [0:x, 1:y, 2:z] */
        perm_out[0] = 1; perm_out[1] = 2; perm_out[2] = 0;
        return;
    }
    for (int32_t dst = 0; dst < ncomp; ++dst) {
        int32_t m = -l + dst;
        int32_t tr_idx = (m == 0) ? 0 : (m > 0 ? (2 * m - 1) : (2 * (-m)));
        perm_out[dst] = tr_idx;
    }
}

int32_t aim_h5_import_trexio(aim_ctx *ctx, const char *trexio_path, const char *aimh5_out_path)
{
    (void)ctx;
    if (!trexio_path || !*trexio_path || !aimh5_out_path || !*aimh5_out_path) return AIM_ERR_ARG;

    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fapl = aim_h5_make_fapl(0);
    hid_t fid = (fapl >= 0) ? H5Fopen(trexio_path, H5F_ACC_RDONLY, fapl) : -1;
    if (fapl >= 0) H5Pclose(fapl);
    if (fid < 0) {
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return AIM_ERR_IO;
    }

    int32_t nat = 0, nsh = 0, nprim = 0, nao = 0, nmo = 0, cart = 0;
    size_t nc_z = 0, nc_xyz = 0, ns_at = 0, ns_l = 0, np_si = 0, np_ex = 0, np_cf = 0;
    size_t na_sh = 0, na_nm = 0, nm_cf = 0, nm_oc = 0;
    int native = aim_h5_h5_link_exists(fid, "basis/basis_shell_ang_mom");
    if (native) (void)aim_solid_trexio_dim(fid, "nucleus", "nucleus_num", &nat);
    else (void)aim_h5_h5_get_i32_scalar(fid, "nucleus/num", &nat);
    if (native) (void)aim_solid_trexio_dim(fid, "basis", "basis_shell_num", &nsh);
    else (void)aim_h5_h5_get_i32_scalar(fid, "basis/shell_num", &nsh);
    if (native) (void)aim_solid_trexio_dim(fid, "basis", "basis_prim_num", &nprim);
    else (void)aim_h5_h5_get_i32_scalar(fid, "basis/prim_num", &nprim);
    if (native) (void)aim_solid_trexio_dim(fid, "ao", "ao_num", &nao);
    else (void)aim_h5_h5_get_i32_scalar(fid, "ao/num", &nao);
    if (native) (void)aim_solid_trexio_dim(fid, "ao", "ao_cartesian", &cart);
    else (void)aim_h5_h5_get_i32_scalar(fid, "ao/cartesian", &cart);
    if (native) (void)aim_solid_trexio_dim(fid, "mo", "mo_num", &nmo);
    else (void)aim_h5_h5_get_i32_scalar(fid, "mo/num", &nmo);

    double *nuc_z = aim_h5_h5_read_f64_all(fid, native ? "nucleus/nucleus_charge" : "nucleus/charge", NULL, NULL, &nc_z);
    double *nuc_xyz = aim_h5_h5_read_f64_all(fid, native ? "nucleus/nucleus_coord" : "nucleus/coord", NULL, NULL, &nc_xyz);
    int32_t *sh_at = aim_h5_h5_read_i32_all(fid, native ? "basis/basis_nucleus_index" : "basis/nucleus_index", NULL, NULL, &ns_at);
    int32_t *sh_l  = aim_h5_h5_read_i32_all(fid, native ? "basis/basis_shell_ang_mom" : "basis/shell_ang_mom", NULL, NULL, &ns_l);
    int32_t *pr_si = aim_h5_h5_read_i32_all(fid, native ? "basis/basis_shell_index" : "basis/shell_index", NULL, NULL, &np_si);
    double *pr_ex  = aim_h5_h5_read_f64_all(fid, native ? "basis/basis_exponent" : "basis/exponent", NULL, NULL, &np_ex);
    double *pr_cf  = aim_h5_h5_read_f64_all(fid, native ? "basis/basis_coefficient" : "basis/coefficient", NULL, NULL, &np_cf);
    int32_t *ao_sh = aim_h5_h5_read_i32_all(fid, native ? "ao/ao_shell" : "ao/shell", NULL, NULL, &na_sh);
    double *ao_nm  = aim_h5_h5_read_f64_all(fid, native ? "ao/ao_normalization" : "ao/normalization", NULL, NULL, &na_nm);
    double *mo_cf  = aim_h5_h5_read_f64_all(fid, native ? "mo/mo_coefficient" : "mo/coefficient", NULL, NULL, &nm_cf);
    if (!mo_cf) mo_cf = aim_h5_h5_read_f64_all(fid, native ? "mo/mo_coefficient_real" : "mo/coefficient_real", NULL, NULL, &nm_cf);
    double *mo_oc  = aim_h5_h5_read_f64_all(fid, native ? "mo/mo_occupation" : "mo/occupation", NULL, NULL, &nm_oc);

    int32_t pbc_flag = 0;
    if (native) (void)aim_solid_trexio_dim(fid, "pbc", "pbc_periodic", &pbc_flag);
    else (void)aim_h5_h5_get_i32_scalar(fid, "pbc/periodic", &pbc_flag);
    double cell_lat[9] = {0.0};
    int have_cell = 0;
    if (pbc_flag) {
        size_t la = 0, lb = 0, lc = 0;
        double *ca = aim_h5_h5_read_f64_all(fid, native ? "cell/cell_a" : "cell/a", NULL, NULL, &la);
        double *cb = aim_h5_h5_read_f64_all(fid, native ? "cell/cell_b" : "cell/b", NULL, NULL, &lb);
        double *cc = aim_h5_h5_read_f64_all(fid, native ? "cell/cell_c" : "cell/c", NULL, NULL, &lc);
        if (ca && cb && cc && la == 3 && lb == 3 && lc == 3) {
            memcpy(&cell_lat[0], ca, 3u * sizeof(double));
            memcpy(&cell_lat[3], cb, 3u * sizeof(double));
            memcpy(&cell_lat[6], cc, 3u * sizeof(double));
            have_cell = 1;
        }
        free(ca); free(cb); free(cc);
    }

    int32_t spin_up = -1, spin_dn = -1;
    size_t spin_len = 0;
    int32_t *spin = aim_h5_h5_read_i32_all(fid, native ? "mo/mo_spin" : "mo/spin", NULL, NULL, &spin_len);
    if (native) {
        (void)aim_solid_trexio_dim(fid, "electron", "electron_up_num", &spin_up);
        (void)aim_solid_trexio_dim(fid, "electron", "electron_dn_num", &spin_dn);
    }
    size_t n_shfac = 0, n_prfac = 0, n_power = 0;
    double *shfac = native ? aim_h5_h5_read_f64_all(fid, "basis/basis_shell_factor", NULL, NULL, &n_shfac) : NULL;
    double *prfac = native ? aim_h5_h5_read_f64_all(fid, "basis/basis_prim_factor", NULL, NULL, &n_prfac) : NULL;
    int32_t *rpower = native ? aim_h5_h5_read_i32_all(fid, "basis/basis_r_power", NULL, NULL, &n_power) : NULL;
    char basis_type[32] = "";
    int real_gaussian = 1;
    if (native) {
        hid_t gb = aim_h5_h5_group_open_opt(fid, "basis");
        real_gaussian = gb >= 0 && aim_h5_h5_get_str_attr(gb, "basis_type", basis_type, sizeof(basis_type)) &&
                        strcmp(basis_type, "Gaussian") == 0 &&
                        !aim_h5_h5_link_exists(fid, "mo/mo_coefficient_im");
        if (gb >= 0) H5Gclose(gb);
    }
    H5Fclose(fid);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();

    int32_t rc = real_gaussian ? AIM_ERR_PARSE : AIM_ERR_UNSUPPORTED;
    if (real_gaussian && nat > 0 && (size_t)nat <= SIZE_MAX / (3u * sizeof(double)) &&
        nsh > 0 && nprim > 0 && nao > 0 && nmo > 0 &&
        (size_t)nmo <= SIZE_MAX / sizeof(double) / (size_t)nao && (cart == 0 || cart == 1) &&
        nuc_z && nuc_xyz && sh_at && sh_l && pr_si && pr_ex && pr_cf && mo_cf && mo_oc &&
        nc_z == (size_t)nat && nc_xyz == 3u * (size_t)nat &&
        ns_at == (size_t)nsh && ns_l == (size_t)nsh &&
        np_si == (size_t)nprim && np_ex == (size_t)nprim && np_cf == (size_t)nprim &&
        nm_cf == (size_t)nmo * (size_t)nao && nm_oc == (size_t)nmo) {
        int32_t *sh_np = (int32_t *)calloc((size_t)nsh, sizeof(int32_t));
        int32_t *sh_off = (int32_t *)calloc((size_t)nsh, sizeof(int32_t));
        double *ex_ord = (double *)malloc((size_t)nprim * sizeof(double));
        double *cf_ord = (double *)malloc((size_t)nprim * sizeof(double));
        double *C_reord = (double *)calloc((size_t)nmo * (size_t)nao, sizeof(double));
        if (!sh_np || !sh_off || !ex_ord || !cf_ord || !C_reord) {
            rc = AIM_ERR_NOMEM;
        } else {
            int layout_ok = (!ao_sh || na_sh == (size_t)nao) && (!ao_nm || na_nm == (size_t)nao);
            layout_ok = layout_ok && (!shfac || n_shfac == (size_t)nsh) &&
                        (!prfac || n_prfac == (size_t)nprim) && (!rpower || n_power == (size_t)nsh);
            if (spin) {
                layout_ok = layout_ok && spin_len == (size_t)nmo;
                for (size_t i = 0; i < spin_len; ++i) if (spin[i] != 0 && spin[i] != 1) layout_ok = 0;
            }
            layout_ok = layout_ok && aim_all_finite(nuc_z, nc_z) && aim_all_finite(nuc_xyz, nc_xyz) &&
                        aim_all_finite(mo_cf, nm_cf) && aim_all_finite(mo_oc, nm_oc) &&
                        aim_all_finite(pr_cf, np_cf) && aim_all_finite(pr_ex, np_ex) &&
                        (!shfac || aim_all_finite(shfac, n_shfac)) && (!prfac || aim_all_finite(prfac, n_prfac)) &&
                        (!ao_nm || aim_all_finite(ao_nm, na_nm));
            int64_t expected_nao = 0;
            int32_t max_sh_nc = 1;
            for (int32_t s = 0; s < nsh; ++s) {
                if (sh_l[s] < 0 || sh_l[s] > AIM_MAX_ANGULAR_MOMENTUM || sh_at[s] < 0 || sh_at[s] >= nat) layout_ok = 0;
                else if (rpower && n_power == (size_t)nsh && rpower[s] != 0) { layout_ok = 0; rc = AIM_ERR_UNSUPPORTED; }
                else {
                    int32_t nc_s = aim_shell_ncomp(sh_l[s], cart ? 1 : 0);
                    expected_nao += nc_s;
                    if (nc_s > max_sh_nc) max_sh_nc = nc_s;
                }
            }
            for (int32_t p = 0; p < nprim; ++p) {
                if (pr_si[p] < 0 || pr_si[p] >= nsh) layout_ok = 0;
            }
            if (!layout_ok || expected_nao != nao) goto trexio_cleanup;
            for (int32_t p = 0; p < nprim; ++p) {
                if (pr_si[p] >= 0 && pr_si[p] < nsh) sh_np[pr_si[p]] += 1;
            }
            int32_t cur = 0;
            for (int32_t s = 0; s < nsh; ++s) { sh_off[s] = cur; cur += sh_np[s]; }
            memset(sh_np, 0, (size_t)nsh * sizeof(int32_t));
            for (int32_t p = 0; p < nprim; ++p) {
                int32_t s = pr_si[p];
                if (s >= 0 && s < nsh) {
                    int32_t dst = sh_off[s] + sh_np[s]++;
                    ex_ord[dst] = pr_ex[p];
                    cf_ord[dst] = pr_cf[p] * (prfac ? prfac[p] : 1.0) * (shfac ? shfac[s] : 1.0);
                }
            }
            /* Map TREXIO AO indices into aim_wfn_create_gto order and normalize against solid harmonics */
            int32_t *sh_tmp = (int32_t *)malloc(5u * (size_t)max_sh_nc * sizeof(int32_t));
            if (!sh_tmp) { rc = AIM_ERR_NOMEM; goto trexio_cleanup; }
            int32_t *perm = sh_tmp;
            int32_t *tr_shell_aos = sh_tmp + (size_t)max_sh_nc;
            int32_t *cart_lx = sh_tmp + 2u * (size_t)max_sh_nc;
            int32_t *cart_ly = sh_tmp + 3u * (size_t)max_sh_nc;
            int32_t *cart_lz = sh_tmp + 4u * (size_t)max_sh_nc;
            int32_t ao_base = 0;
            for (int32_t s = 0; s < nsh; ++s) {
                int32_t l = sh_l[s];
                int32_t nc = aim_shell_ncomp(l, cart ? 1 : 0);
                aim_solid_trexio_perm_to_aim(l, cart ? 1 : 0, perm);
                const double sph_norm_ref = (cart == 0) ? sqrt((2.0 * (double)l + 1.0) / (4.0 * aim_solid_pi()))
                                                        : ((l <= 1) ? sqrt((2.0 * (double)l + 1.0) / (4.0 * aim_solid_pi())) : 1.0);
                int32_t n_found = 0;
                if (ao_sh && na_sh == (size_t)nao) {
                    for (int32_t mu = 0; mu < nao && n_found < nc; ++mu) {
                        if (ao_sh[mu] == s) tr_shell_aos[n_found++] = mu;
                    }
                } else {
                    for (int32_t c = 0; c < nc && ao_base + c < nao; ++c) tr_shell_aos[n_found++] = ao_base + c;
                }
                if (n_found != nc) { free(sh_tmp); goto trexio_cleanup; }
                {
                    if (cart) {
                        int32_t idx_c = 0;
                        for (int32_t ix = l; ix >= 0; --ix) {
                            for (int32_t iy = l - ix; iy >= 0; --iy) {
                                cart_lx[idx_c] = ix;
                                cart_ly[idx_c] = iy;
                                cart_lz[idx_c] = l - ix - iy;
                                ++idx_c;
                            }
                        }
                    }
                    double df_l = aim_dfact_odd(2 * l - 1);
                    for (int32_t c = 0; c < nc; ++c) {
                        int32_t mu_src = tr_shell_aos[perm[c]];
                        int32_t mu_dst = ao_base + c;
                        double ref_nm = sph_norm_ref;
                        if (cart) {
                            double df_c = aim_dfact_odd(2 * cart_lx[c] - 1) *
                                          aim_dfact_odd(2 * cart_ly[c] - 1) *
                                          aim_dfact_odd(2 * cart_lz[c] - 1);
                            ref_nm = (l <= 1) ? sph_norm_ref : sqrt(df_l / df_c);
                        }
                        if (native) {
                            ref_nm = cart ? sqrt(df_l / (aim_dfact_odd(2 * cart_lx[c] - 1) *
                                aim_dfact_odd(2 * cart_ly[c] - 1) * aim_dfact_odd(2 * cart_lz[c] - 1))) : 1.0;
                        }
                        double fac = (ao_nm && na_nm == (size_t)nao && ref_nm > 0.0)
                                         ? (ao_nm[mu_src] / ref_nm)
                                         : (native ? 1.0 / ref_nm : 1.0);
                        for (int32_t i = 0; i < nmo; ++i) {
                            C_reord[(size_t)i * (size_t)nao + (size_t)mu_dst] =
                                mo_cf[(size_t)i * (size_t)nao + (size_t)mu_src] * fac;
                        }
                    }
                }
                ao_base += nc;
            }
            free(sh_tmp);
            aim_wfn *wfn = aim_wfn_create_gto(
                nat, nuc_z, nuc_xyz, nsh, sh_at, sh_l, sh_np, ex_ord, cf_ord,
                cart ? 1 : 0, native ? 0 : 1, nmo, mo_oc, C_reord);
            if (wfn) {
                if ((spin && spin_len == (size_t)nmo) || spin_dn == 0 || spin_up == 0) {
                    wfn->no_spin = (uint8_t *)calloc((size_t)nmo, sizeof(*wfn->no_spin));
                    if (!wfn->no_spin) { aim_wfn_destroy(wfn); rc = AIM_ERR_NOMEM; goto trexio_cleanup; }
                    for (int32_t i = 0; i < nmo; ++i) {
                        if (mo_oc[i] > 1.0) wfn->no_spin[i] = AIM_SPIN_ANY;
                        else if (spin && spin_len == (size_t)nmo) wfn->no_spin[i] = spin[i] == 1 ? AIM_SPIN_BETA : AIM_SPIN_ALPHA;
                        else wfn->no_spin[i] = spin_dn == 0 ? AIM_SPIN_ALPHA : AIM_SPIN_BETA;
                    }
                }
                /* Create single-molecule .aimh5 via temporary WFX round-trip */
                char *tmp_wfx = NULL;
                rc = aim_h5_reserve_sibling(aimh5_out_path, ".wfx", &tmp_wfx);
                if (rc == AIM_OK) rc = aim_wfn_write_wfx3(wfn, tmp_wfx);
                if (rc == AIM_OK) rc = aim_wfx_to_h5(tmp_wfx, aimh5_out_path);
                if (tmp_wfx) { remove(tmp_wfx); free(tmp_wfx); }
                aim_wfn_destroy(wfn);
                if (rc == AIM_OK && have_cell) {
                    aim_h5_io_lock();
                    hid_t wfapl = aim_h5_make_fapl(1);
                    hid_t wfid = (wfapl >= 0) ? H5Fopen(aimh5_out_path, H5F_ACC_RDWR, wfapl) : -1;
                    if (wfapl >= 0) H5Pclose(wfapl);
                    if (wfid >= 0) {
                        hid_t gp = aim_h5_h5_ensure_group(wfid, "periodic");
                        if (gp >= 0) {
                            hsize_t d_lat[2] = {3, 3};
                            (void)aim_h5_h5_replace_f64_arr(gp, "lattice_vectors_bohr", 2, d_lat, cell_lat);
                            (void)aim_h5_h5_replace_str_scalar(gp, "source_schema", "TREXIO");
                            H5Gclose(gp);
                        }
                        H5Fclose(wfid);
                    }
                    aim_h5_io_unlock();
                }
            }
        }
    trexio_cleanup:
        free(sh_np); free(sh_off); free(ex_ord); free(cf_ord); free(C_reord);
    }

    free(shfac); free(prfac); free(rpower); free(spin);
    free(nuc_z); free(nuc_xyz); free(sh_at); free(sh_l); free(pr_si);
    free(pr_ex); free(pr_cf); free(ao_sh); free(ao_nm); free(mo_cf); free(mo_oc);
    return rc;
}

int32_t aim_h5_export_trexio(aim_ctx *ctx, const char *aimh5_path, const char *trexio_out_path)
{
    (void)ctx;
    if (!aimh5_path || !*aimh5_path || !trexio_out_path || !*trexio_out_path) return AIM_ERR_ARG;

    aim_wfn *wfn = aim_wfn_load_file(aimh5_path, NULL, NULL, NULL, NULL);
    if (!wfn) return AIM_ERR_PARSE;
    if (wfn->mo_C_im || wfn->n_edf > 0) { aim_wfn_destroy(wfn); return AIM_ERR_UNSUPPORTED; }

    int32_t nat = aim_wfn_natoms(wfn);
    int32_t nao = aim_wfn_nao(wfn);
    int32_t nmo = wfn->n_no;
    double *nuc_z = (double *)calloc((size_t)nat, sizeof(double));
    double *nuc_xyz = (double *)calloc(3u * (size_t)nat, sizeof(double));
    double *mo_occ = (double *)calloc((size_t)nmo, sizeof(double));
    double *mo_C = (double *)calloc((size_t)nmo * (size_t)nao, sizeof(double));
    int32_t max_sh = (wfn->ao_term_off[nao] > 0) ? wfn->ao_term_off[nao] : 1;
    int32_t *sh_at = (int32_t *)calloc((size_t)max_sh, sizeof(int32_t));
    int32_t *sh_l  = (int32_t *)calloc((size_t)max_sh, sizeof(int32_t));
    int32_t *sh_ao_off = (int32_t *)calloc((size_t)max_sh, sizeof(int32_t));
    double *sh_al = (double *)calloc((size_t)max_sh, sizeof(double));
    if (!nuc_z || !nuc_xyz || !mo_occ || !mo_C || !sh_at || !sh_l || !sh_ao_off || !sh_al) {
        free(nuc_z); free(nuc_xyz); free(mo_occ); free(mo_C);
        free(sh_at); free(sh_l); free(sh_ao_off); free(sh_al);
        aim_wfn_destroy(wfn);
        return AIM_ERR_NOMEM;
    }
    memcpy(nuc_z, wfn->atomic_Z, (size_t)nat * sizeof(double));
    memcpy(nuc_xyz, wfn->atom_xyz, 3u * (size_t)nat * sizeof(double));
    memcpy(mo_occ, wfn->no_occ, (size_t)nmo * sizeof(double));
    memcpy(mo_C, wfn->no_C, (size_t)nmo * (size_t)nao * sizeof(double));

    double vnn = 0.0;
    for (int32_t i = 0; i < nat; ++i) {
        for (int32_t j = i + 1; j < nat; ++j) {
            double dx = nuc_xyz[3 * i + 0] - nuc_xyz[3 * j + 0];
            double dy = nuc_xyz[3 * i + 1] - nuc_xyz[3 * j + 1];
            double dz = nuc_xyz[3 * i + 2] - nuc_xyz[3 * j + 2];
            double r = hypot(hypot(dx, dy), dz);
            if (r > 1e-12) vnn += (nuc_z[i] * nuc_z[j]) / r;
        }
    }

    /* Group primitive Cartesian terms into unique uncontracted Cartesian shells (atom, l, alpha)
     * so TREXIO shell_num / ao_num / mo/coefficient satisfy standard Cartesian shell expansion. */
    int32_t nsh = 0;
    int32_t nao_cart = 0;
    for (int32_t mu = 0; mu < nao; ++mu) {
        for (int32_t t = wfn->ao_term_off[mu]; t < wfn->ao_term_off[mu + 1]; ++t) {
            const aim_prim_term *tm = &wfn->terms[t];
            int32_t l = tm->exp_xyz[0] + tm->exp_xyz[1] + tm->exp_xyz[2];
            int32_t best_a = 0;
            double dmin = 1e30;
            for (int32_t a = 0; a < nat; ++a) {
                double d = hypot(hypot(tm->center[0] - nuc_xyz[3 * a + 0],
                                       tm->center[1] - nuc_xyz[3 * a + 1]),
                                 tm->center[2] - nuc_xyz[3 * a + 2]);
                if (d < dmin) { dmin = d; best_a = a; }
            }
            int32_t found_s = -1;
            for (int32_t s = 0; s < nsh; ++s) {
                if (sh_at[s] == best_a && sh_l[s] == l &&
                    fabs(sh_al[s] - tm->alpha) <= 1e-12 * (1.0 + tm->alpha)) {
                    found_s = s;
                    break;
                }
            }
            if (found_s < 0) {
                sh_at[nsh] = best_a;
                sh_l[nsh] = l;
                sh_al[nsh] = tm->alpha;
                sh_ao_off[nsh] = nao_cart;
                nao_cart += ((l + 1) * (l + 2)) / 2;
                ++nsh;
            }
        }
    }
    if (nsh <= 0 || nao_cart <= 0) {
        free(nuc_z); free(nuc_xyz); free(mo_occ); free(mo_C);
        free(sh_at); free(sh_l); free(sh_ao_off); free(sh_al);
        aim_wfn_destroy(wfn);
        return AIM_ERR_PARSE;
    }

    int32_t p_tot = nsh;
    int32_t *pr_si = (int32_t *)malloc((size_t)p_tot * sizeof(int32_t));
    double *pr_ex = (double *)malloc((size_t)p_tot * sizeof(double));
    double *pr_cf = (double *)malloc((size_t)p_tot * sizeof(double));
    double *pr_fac = (double *)malloc((size_t)p_tot * sizeof(double));
    double *sh_fac = (double *)malloc((size_t)nsh * sizeof(double));
    int32_t *ao_sh = (int32_t *)calloc((size_t)nao_cart, sizeof(int32_t));
    double *ao_nm  = (double *)calloc((size_t)nao_cart, sizeof(double));
    double *mo_C_cart = (double *)calloc((size_t)nmo * (size_t)nao_cart, sizeof(double));
    if (!pr_si || !pr_ex || !pr_cf || !pr_fac || !sh_fac || !ao_sh || !ao_nm || !mo_C_cart) {
        free(pr_si); free(pr_ex); free(pr_cf); free(pr_fac); free(sh_fac);
        free(ao_sh); free(ao_nm); free(mo_C_cart);
        free(nuc_z); free(nuc_xyz); free(mo_occ); free(mo_C);
        free(sh_at); free(sh_l); free(sh_ao_off); free(sh_al);
        aim_wfn_destroy(wfn);
        return AIM_ERR_NOMEM;
    }

    for (int32_t s = 0; s < nsh; ++s) {
        int32_t l = sh_l[s];
        double al = sh_al[s];
        double df_l = aim_dfact_odd(2 * l - 1);
        sh_fac[s] = 1.0;
        pr_si[s] = s;
        pr_ex[s] = al;
        pr_cf[s] = 1.0;
        pr_fac[s] = pow(2.0 * al / aim_solid_pi(), 0.75) * sqrt(pow(4.0 * al, (double)l) / df_l);
        int32_t comp = 0;
        for (int32_t ix = l; ix >= 0; --ix) {
            for (int32_t iy = l - ix; iy >= 0; --iy) {
                int32_t iz = l - ix - iy;
                int32_t c_idx = sh_ao_off[s] + comp;
                ao_sh[c_idx] = s;
                double df_c = aim_dfact_odd(2 * ix - 1) * aim_dfact_odd(2 * iy - 1) * aim_dfact_odd(2 * iz - 1);
                ao_nm[c_idx] = sqrt(df_l / df_c);
                ++comp;
            }
        }
    }

    for (int32_t mu = 0; mu < nao; ++mu) {
        for (int32_t t = wfn->ao_term_off[mu]; t < wfn->ao_term_off[mu + 1]; ++t) {
            const aim_prim_term *tm = &wfn->terms[t];
            int32_t l = tm->exp_xyz[0] + tm->exp_xyz[1] + tm->exp_xyz[2];
            int32_t best_a = 0;
            double dmin = 1e30;
            for (int32_t a = 0; a < nat; ++a) {
                double d = hypot(hypot(tm->center[0] - nuc_xyz[3 * a + 0],
                                       tm->center[1] - nuc_xyz[3 * a + 1]),
                                 tm->center[2] - nuc_xyz[3 * a + 2]);
                if (d < dmin) { dmin = d; best_a = a; }
            }
            int32_t s_match = -1;
            for (int32_t s = 0; s < nsh; ++s) {
                if (sh_at[s] == best_a && sh_l[s] == l &&
                    fabs(sh_al[s] - tm->alpha) <= 1e-12 * (1.0 + tm->alpha)) {
                    s_match = s;
                    break;
                }
            }
            if (s_match < 0) continue;
            int32_t comp = 0, found_c = -1;
            for (int32_t ix = l; ix >= 0 && found_c < 0; --ix) {
                for (int32_t iy = l - ix; iy >= 0; --iy) {
                    int32_t iz = l - ix - iy;
                    if (ix == tm->exp_xyz[0] && iy == tm->exp_xyz[1] && iz == tm->exp_xyz[2]) {
                        found_c = comp;
                        break;
                    }
                    ++comp;
                }
            }
            if (found_c < 0) continue;
            double df_c = aim_dfact_odd(2 * tm->exp_xyz[0] - 1) *
                          aim_dfact_odd(2 * tm->exp_xyz[1] - 1) *
                          aim_dfact_odd(2 * tm->exp_xyz[2] - 1);
            double unit_cart_norm = pow(2.0 * tm->alpha / aim_solid_pi(), 0.75) *
                                    sqrt(pow(4.0 * tm->alpha, (double)l) / df_c);
            double ratio = (fabs(unit_cart_norm) > 0.0) ? (tm->weight / unit_cart_norm) : tm->weight;
            int32_t dst_ao = sh_ao_off[s_match] + found_c;
            for (int32_t i = 0; i < nmo; ++i) {
                mo_C_cart[(size_t)i * (size_t)nao_cart + (size_t)dst_ao] +=
                    mo_C[(size_t)i * (size_t)nao + (size_t)mu] * ratio;
            }
        }
    }

    char *labels = (char *)calloc((size_t)nat * 8u, 1);
    int32_t *mo_spin = (int32_t *)calloc((size_t)nmo, sizeof(int32_t));
    if (!mo_spin) {
        free(labels); free(pr_si); free(pr_ex); free(pr_cf); free(pr_fac); free(sh_fac);
        free(ao_sh); free(ao_nm); free(mo_C_cart); free(nuc_z); free(nuc_xyz);
        free(mo_occ); free(mo_C); free(sh_at); free(sh_l); free(sh_ao_off); free(sh_al);
        aim_wfn_destroy(wfn);
        return AIM_ERR_NOMEM;
    }
    if (labels) {
        for (int32_t a = 0; a < nat; ++a) {
            double z = nuc_z[a];
            const char *symbol = (z >= 1 && z <= 118 && floor(z) == z) ? aim_solid_symbol_from_z((int32_t)z) : "X";
            snprintf(labels + (size_t)a * 8u, 8u, "%s", symbol);
        }
    }

    double ne_up = 0.0, ne_dn = 0.0;
    int known_spin = 1;
    for (int32_t i = 0; i < nmo; ++i) {
        int32_t sp = wfn->no_spin ? (int32_t)wfn->no_spin[i] : AIM_SPIN_ANY;
        if (sp == AIM_SPIN_BETA) {
            mo_spin[i] = 1;
            ne_dn += mo_occ[i];
        } else if (sp == AIM_SPIN_ALPHA) {
            mo_spin[i] = 0;
            ne_up += mo_occ[i];
        } else {
            mo_spin[i] = 0;
            ne_up += 0.5 * mo_occ[i];
            ne_dn += 0.5 * mo_occ[i];
            if (mo_occ[i] != 0.0 && mo_occ[i] != 2.0) known_spin = 0;
        }
    }

    int integer_ne = wfn->nelec >= 0 && wfn->nelec <= INT32_MAX &&
                     fabs(wfn->nelec - round(wfn->nelec)) <= AIM_NELEC_TOL;
    known_spin = known_spin && integer_ne && ne_up >= 0 && ne_up <= INT32_MAX &&
                 ne_dn >= 0 && ne_dn <= INT32_MAX &&
                 fabs(ne_up - round(ne_up)) <= AIM_NELEC_TOL && fabs(ne_dn - round(ne_dn)) <= AIM_NELEC_TOL;

    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fapl = aim_h5_make_fapl(1);
    hid_t fcpl = aim_h5_make_fcpl();
    hid_t fid = (fapl >= 0 && fcpl >= 0) ? H5Fcreate(trexio_out_path, H5F_ACC_TRUNC, fcpl, fapl) : -1;
    if (fapl >= 0) H5Pclose(fapl);
    if (fcpl >= 0) H5Pclose(fcpl);
    int ok = (fid >= 0);
    if (ok) {
        hid_t metadata = aim_h5_h5_ensure_group(fid, "metadata");
        ok = metadata >= 0 && aim_h5_h5_put_str_attr(metadata, "metadata_package_version", "2.6.1");
        if (metadata >= 0) H5Gclose(metadata);
        hid_t g_nuc = aim_h5_h5_ensure_group(fid, "nucleus");
        hid_t g_pbc = aim_h5_h5_ensure_group(fid, "pbc");
        hid_t g_el  = aim_h5_h5_ensure_group(fid, "electron");
        hid_t g_bas = aim_h5_h5_ensure_group(fid, "basis");
        hid_t g_ao  = aim_h5_h5_ensure_group(fid, "ao");
        hid_t g_mo  = aim_h5_h5_ensure_group(fid, "mo");
        if (g_nuc < 0 || g_pbc < 0 || g_el < 0 || g_bas < 0 || g_ao < 0 || g_mo < 0) ok = 0;
        if (ok) {
            hsize_t d_na[1] = {(hsize_t)nat}, d_nc[2] = {(hsize_t)nat, 3};
            hsize_t d_sh[1] = {(hsize_t)nsh}, d_pr[1] = {(hsize_t)p_tot}, d_ao[1] = {(hsize_t)nao_cart};
            hsize_t d_mo[1] = {(hsize_t)nmo}, d_mc[2] = {(hsize_t)nmo, (hsize_t)nao_cart};
            ok = aim_h5_h5_put_i32_attr(g_nuc, "nucleus_num", nat) &&
                 aim_h5_h5_put_f64_arr(g_nuc, "nucleus_charge", 1, d_na, nuc_z) &&
                 aim_h5_h5_put_f64_arr(g_nuc, "nucleus_coord", 2, d_nc, nuc_xyz) &&
                 aim_h5_h5_put_f64_attr(g_nuc, "nucleus_repulsion", vnn) &&
                 (!labels || aim_h5_h5_put_str_arr(g_nuc, "nucleus_label", (size_t)nat, 8u, labels)) &&
                 aim_h5_h5_put_i32_attr(g_pbc, "pbc_periodic", 0) &&
                 (!integer_ne || aim_h5_h5_put_i32_attr(g_el, "electron_num", (int32_t)llround(wfn->nelec))) &&
                 (!known_spin || aim_h5_h5_put_i32_attr(g_el, "electron_up_num", (int32_t)llround(ne_up))) &&
                 (!known_spin || aim_h5_h5_put_i32_attr(g_el, "electron_dn_num", (int32_t)llround(ne_dn))) &&
                 aim_h5_h5_put_str_attr(g_bas, "basis_type", "Gaussian") &&
                 aim_h5_h5_put_i32_attr(g_bas, "basis_shell_num", nsh) &&
                 aim_h5_h5_put_i32_attr(g_bas, "basis_prim_num", p_tot) &&
                 aim_h5_h5_put_i32_arr(g_bas, "basis_nucleus_index", 1, d_sh, sh_at) &&
                 aim_h5_h5_put_i32_arr(g_bas, "basis_shell_ang_mom", 1, d_sh, sh_l) &&
                 aim_h5_h5_put_f64_arr(g_bas, "basis_shell_factor", 1, d_sh, sh_fac) &&
                 aim_h5_h5_put_i32_arr(g_bas, "basis_shell_index", 1, d_pr, pr_si) &&
                 aim_h5_h5_put_f64_arr(g_bas, "basis_exponent", 1, d_pr, pr_ex) &&
                 aim_h5_h5_put_f64_arr(g_bas, "basis_coefficient", 1, d_pr, pr_cf) &&
                 aim_h5_h5_put_f64_arr(g_bas, "basis_prim_factor", 1, d_pr, pr_fac) &&
                 aim_h5_h5_put_i32_attr(g_ao, "ao_cartesian", 1) &&
                 aim_h5_h5_put_i32_attr(g_ao, "ao_num", nao_cart) &&
                 aim_h5_h5_put_i32_arr(g_ao, "ao_shell", 1, d_ao, ao_sh) &&
                 aim_h5_h5_put_f64_arr(g_ao, "ao_normalization", 1, d_ao, ao_nm) &&
                 aim_h5_h5_put_str_attr(g_mo, "mo_type", "Natural") &&
                 aim_h5_h5_put_i32_attr(g_mo, "mo_num", nmo) &&
                 aim_h5_h5_put_f64_arr(g_mo, "mo_coefficient", 2, d_mc, mo_C_cart) &&
                 aim_h5_h5_put_f64_arr(g_mo, "mo_occupation", 1, d_mo, mo_occ) &&
                 (!wfn->no_spin || aim_h5_h5_put_i32_arr(g_mo, "mo_spin", 1, d_mo, mo_spin));
        }
        if (g_mo >= 0) H5Gclose(g_mo);
        if (g_ao >= 0) H5Gclose(g_ao);
        if (g_bas >= 0) H5Gclose(g_bas);
        if (g_el >= 0) H5Gclose(g_el);
        if (g_pbc >= 0) H5Gclose(g_pbc);
        if (g_nuc >= 0) H5Gclose(g_nuc);
        H5Fclose(fid);
    }
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();

    free(labels); free(mo_spin);
    free(pr_si); free(pr_ex); free(pr_cf); free(pr_fac); free(sh_fac);
    free(nuc_z); free(nuc_xyz); free(mo_occ); free(mo_C); free(mo_C_cart);
    free(sh_at); free(sh_l); free(sh_ao_off); free(sh_al); free(ao_sh); free(ao_nm);
    aim_wfn_destroy(wfn);
    return ok ? AIM_OK : AIM_ERR_IO;
}

static int aim_solid_load_periodic_field(const char *aimh5_path, aim_periodic_field *pf)
{
    memset(pf, 0, sizeof(*pf));
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    char *fpath = NULL, *mid = NULL;
    int32_t s_rc = aim_h5_split_path_target(aimh5_path, &fpath, &mid);
    hid_t fapl = aim_h5_make_fapl(0);
    hid_t fid = (s_rc == AIM_OK && fpath && fapl >= 0) ? H5Fopen(fpath, H5F_ACC_RDONLY, fapl) : -1;
    if (fapl >= 0) H5Pclose(fapl);
    free(fpath);
    int close_mol = 0; int32_t rrc = AIM_OK;
    hid_t mol = (fid >= 0) ? aim_h5_open_mol_root_ro_nolock(fid, mid, &close_mol, &rrc) : -1;
    free(mid);

    int ok = 0;
    if (mol >= 0) {
        hid_t geometry = aim_h5_h5_group_open_opt(mol, "geometry");
        if (geometry >= 0) {
            size_t nz = 0, nxyz = 0;
            pf->nuclear_charges = aim_h5_h5_read_f64_all(geometry, "nuclear_charges", NULL, NULL, &nz);
            pf->centers = aim_h5_h5_read_f64_all(geometry, "coordinates_bohr", NULL, NULL, &nxyz);
            if (nz <= SIZE_MAX / 3 && nz * 3 == nxyz && pf->nuclear_charges && pf->centers) pf->n_atoms = nz;
            H5Gclose(geometry);
        }
        aim_solid_load_charge_references(mol, pf);
        hid_t gp = aim_h5_h5_group_open_opt(mol, "periodic");
        if (gp >= 0) {
            size_t nl = 0, nm = 0, nr = 0;
            double *lat = aim_h5_h5_read_f64_all(gp, "lattice_vectors_bohr", NULL, NULL, &nl);
            int32_t *ms = aim_h5_h5_read_i32_all(gp, "mesh", NULL, NULL, &nm);
            int rank = 0; hsize_t shape[8] = {0};
            double *rg = aim_h5_h5_read_f64_all(gp, "rho_grid", &rank, shape, &nr);
            double ne = NAN;
            int have_ne = aim_h5_h5_get_f64_scalar(gp, "nelec", &ne);
            int32_t count_reported = 0;
            if (aim_h5_h5_link_exists(gp, "nelec_source_reported") &&
                (!aim_h5_h5_get_i32_scalar(gp, "nelec_source_reported", &count_reported) ||
                 (count_reported != 0 && count_reported != 1))) {
                count_reported = -1;
            }
            if (lat && nl == 9 && ms && nm == 3 && rg &&
                ms[0] > 0 && ms[1] > 0 && ms[2] > 0 &&
                rank == 3 && shape[0] == (hsize_t)ms[0] && shape[1] == (hsize_t)ms[1] &&
                shape[2] == (hsize_t)ms[2] && nr > 0 && nr == aim_solid_grid_count(ms) &&
                aim_all_finite(rg, nr)) {
                double det = 0.0;
                if (aim_solid_inv3(lat, pf->inv_lat, &det)) {
                    memcpy(pf->lat, lat, 9u * sizeof(double));
                    memcpy(pf->mesh, ms, 3u * sizeof(int32_t));
                    pf->vol = fabs(det);
                    pf->rho = rg;
                    rg = NULL;
                    double s = 0.0, compensation = 0.0;
                    for (size_t k = 0; k < nr; ++k) {
                        double y = pf->rho[k] - compensation;
                        double t = s + y;
                        compensation = (t - s) - y;
                        s = t;
                        pf->max_rho = fmax(pf->max_rho, pf->rho[k]);
                    }
                    pf->grid_integral = s * pf->vol / (double)nr;
                    if (!isfinite(ne)) ne = pf->grid_integral;
                    pf->nelec = ne;
                    pf->nelec_source_reported = count_reported;
                    ok = isfinite(ne) && isfinite(pf->grid_integral) && pf->grid_integral >= 0.0 &&
                         count_reported >= 0 && (count_reported != 1 || have_ne);
                }
            }
            free(lat); free(ms); free(rg);
            H5Gclose(gp);
        }
    }
    if (mol >= 0 && close_mol) H5Gclose(mol);
    if (fid >= 0) H5Fclose(fid);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();

    if (!ok) aim_periodic_field_free(pf);
    return ok ? AIM_OK : AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_periodic_grid_info(
    const char *aimh5_path, int32_t mesh_out3[3], double lattice_bohr_out9[9])
{
    if (!aimh5_path || !*aimh5_path) return AIM_ERR_ARG;
    aim_periodic_field pf;
    int32_t rc = aim_solid_load_periodic_field(aimh5_path, &pf);
    if (rc == AIM_OK) {
        if (mesh_out3) memcpy(mesh_out3, pf.mesh, 3u * sizeof(int32_t));
        if (lattice_bohr_out9) memcpy(lattice_bohr_out9, pf.lat, 9u * sizeof(double));
        aim_periodic_field_free(&pf);
    }
    return rc;
}

int32_t aim_h5_eval_periodic_density(
    const char *aimh5_path, aim_int n_pts, const double *xyz_bohr,
    int32_t deriv_order, double *rho_out, double *grad_out, double *hess_out)
{
    if (!aimh5_path || !*aimh5_path || n_pts < 0 || deriv_order < 0 || deriv_order > 2 ||
        (n_pts > 0 && (!xyz_bohr || !rho_out)) ||
        (n_pts > 0 && deriv_order >= 1 && !grad_out) ||
        (n_pts > 0 && deriv_order >= 2 && !hess_out)) {
        return AIM_ERR_ARG;
    }
    if (n_pts == 0) return AIM_OK;
    if ((uintmax_t)n_pts > SIZE_MAX / (deriv_order == 2 ? 9u : 3u) / sizeof(double)) return AIM_ERR_RANGE;
    aim_periodic_field pf;
    int32_t rc = aim_solid_load_periodic_field(aimh5_path, &pf);
    if (rc != AIM_OK) return rc;
    for (aim_int i = 0; i < n_pts; ++i) {
        rc = aim_periodic_field_eval_point(
            &pf, xyz_bohr + 3u * (size_t)i, deriv_order,
            &rho_out[i],
            grad_out ? (grad_out + 3u * (size_t)i) : NULL,
            hess_out ? (hess_out + 9u * (size_t)i) : NULL);
        if (rc != AIM_OK) break;
    }
    aim_periodic_field_free(&pf);
    return rc;
}

/* Minimum-image periodic Euclidean displacement on 3-torus [0,1)^3 */
static double aim_solid_torus_min_vec(
    const aim_periodic_field *pf, const double a[3], const double b[3], double vec_out[3])
{
    double frac[3], seed_frac[3], seed_cart[3] = {0.0, 0.0, 0.0};
    for (int d = 0; d < 3; ++d) {
        frac[d] = (a[0] - b[0]) * pf->inv_lat[0 * 3 + d] +
                  (a[1] - b[1]) * pf->inv_lat[1 * 3 + d] +
                  (a[2] - b[2]) * pf->inv_lat[2 * 3 + d];
        seed_frac[d] = frac[d] - nearbyint(frac[d]);
    }
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) seed_cart[j] += seed_frac[i] * pf->lat[3 * i + j];
    }
    double best = hypot(hypot(seed_cart[0], seed_cart[1]), seed_cart[2]);
    double best_vec[3] = {seed_cart[0], seed_cart[1], seed_cart[2]};
    int64_t lo[3], hi[3];
    for (int i = 0; i < 3; ++i) {
        double reciprocal_norm = hypot(hypot(pf->inv_lat[0 * 3 + i], pf->inv_lat[1 * 3 + i]),
                                       pf->inv_lat[2 * 3 + i]);
        double bound = best * reciprocal_norm;
        double l = ceil(frac[i] - bound), h = floor(frac[i] + bound);
        if (!isfinite(l) || !isfinite(h) || l < (double)INT64_MIN || h > (double)INT64_MAX) {
            if (vec_out) memcpy(vec_out, best_vec, sizeof(best_vec));
            return best;
        }
        lo[i] = (int64_t)l;
        hi[i] = (int64_t)h;
    }
    for (int64_t n0 = lo[0]; n0 <= hi[0]; ++n0) {
        for (int64_t n1 = lo[1]; n1 <= hi[1]; ++n1) {
            for (int64_t n2 = lo[2]; n2 <= hi[2]; ++n2) {
                double q[3] = {frac[0] - (double)n0, frac[1] - (double)n1, frac[2] - (double)n2};
                double x[3] = {0.0, 0.0, 0.0};
                for (int i = 0; i < 3; ++i)
                    for (int j = 0; j < 3; ++j) x[j] += q[i] * pf->lat[3 * i + j];
                double d = hypot(hypot(x[0], x[1]), x[2]);
                if (d < best) {
                    best = d;
                    best_vec[0] = x[0]; best_vec[1] = x[1]; best_vec[2] = x[2];
                }
                if (n2 == INT64_MAX) break;
            }
            if (n1 == INT64_MAX) break;
        }
        if (n0 == INT64_MAX) break;
    }
    if (vec_out) memcpy(vec_out, best_vec, sizeof(best_vec));
    return best;
}

static double aim_solid_torus_dist(
    const aim_periodic_field *pf, const double a[3], const double b[3])
{
    return aim_solid_torus_min_vec(pf, a, b, NULL);
}

static void aim_solid_wrap_cart(const aim_periodic_field *pf, const double xyz[3], double out[3])
{
    double f[3];
    for (int d = 0; d < 3; ++d) {
        double v = xyz[0] * pf->inv_lat[0 * 3 + d] +
                   xyz[1] * pf->inv_lat[1 * 3 + d] +
                   xyz[2] * pf->inv_lat[2 * 3 + d];
        f[d] = aim_solid_wrap01(v);
    }
    for (int j = 0; j < 3; ++j) {
        out[j] = f[0] * pf->lat[0 * 3 + j] + f[1] * pf->lat[1 * 3 + j] + f[2] * pf->lat[2 * 3 + j];
    }
}

static int aim_solid_newton_cp(
    const aim_periodic_field *pf, const double seed[3], aim_cp *cp_out)
{
    double x[3];
    aim_solid_wrap_cart(pf, seed, x);
    for (int it = 0; it < 100; ++it) {
        double rho = 0.0, g[3], h[9], evals[3], evecs[9];
        if (aim_periodic_field_eval_search(pf, x, 2, &rho, g, h) != AIM_OK) return 0;
        if (aim_dsyev(3, h, evals, evecs) != AIM_OK) return 0;
        double s_max = fmax(fabs(evals[0]), fmax(fabs(evals[1]), fabs(evals[2])));
        double gn = hypot(hypot(g[0], g[1]), g[2]);
        if (!(s_max > 0.0)) {
            if (!(rho >= 1e-10) || gn != 0.0) return 0;
            memset(cp_out, 0, sizeof(*cp_out));
            aim_solid_wrap_cart(pf, x, cp_out->xyz);
            cp_out->rho = rho;
            cp_out->grad_norm = gn;
            cp_out->krawczyk_radius = -1.0;
            cp_out->rank = 0;
            cp_out->signature = 0;
            cp_out->type = AIM_CP_DEGENERATE;
            return 2;
        }
        /* The criterion is relative to the curvature, and a gradient meets it where the rounding error of its evaluation is under it: the
         * sums of aim_periodic_field_eval_search run over the variation of the samples, so that error is about 1e-16 of the variation and
         * the criterion is attainable wherever the Hessian is resolved against it (CONVENTIONS.md, density grids). */
        if (gn <= 1e-10 * s_max) {
            int npos = 0, nneg = 0;
            for (int k = 0; k < 3; ++k) {
                if (evals[k] > 1e-10 * s_max) ++npos;
                else if (evals[k] < -1e-10 * s_max) ++nneg;
            }
            memset(cp_out, 0, sizeof(*cp_out));
            aim_solid_wrap_cart(pf, x, cp_out->xyz);
            cp_out->rho = rho;
            cp_out->grad_norm = gn;
            memcpy(cp_out->hess_eig, evals, sizeof(evals));
            cp_out->laplacian = evals[0] + evals[1] + evals[2];
            cp_out->krawczyk_radius = -1.0;
            cp_out->rank = npos + nneg;
            cp_out->signature = npos - nneg;
            if (cp_out->rank != 3) {
                cp_out->type = AIM_CP_DEGENERATE;
                return 2;
            }
            if (cp_out->signature == -3) cp_out->type = AIM_CP_ATTRACTOR;
            else if (cp_out->signature == -1) cp_out->type = AIM_CP_BOND;
            else if (cp_out->signature == 1) cp_out->type = AIM_CP_RING;
            else cp_out->type = AIM_CP_CAGE;
            return 1;
        }
        double dx[3] = {0.0, 0.0, 0.0};
        for (int k = 0; k < 3; ++k) {
            if (fabs(evals[k]) < 1e-12 * s_max) continue;
            double vdotg = evecs[0 * 3 + k] * g[0] + evecs[1 * 3 + k] * g[1] + evecs[2 * 3 + k] * g[2];
            double step_k = -vdotg / evals[k];
            dx[0] += step_k * evecs[0 * 3 + k];
            dx[1] += step_k * evecs[1 * 3 + k];
            dx[2] += step_k * evecs[2 * 3 + k];
        }
        double sn = hypot(hypot(dx[0], dx[1]), dx[2]);
        if (sn > 0.25) {
            double sc = 0.25 / sn;
            dx[0] *= sc; dx[1] *= sc; dx[2] *= sc;
        }
        x[0] += dx[0]; x[1] += dx[1]; x[2] += dx[2];
        aim_solid_wrap_cart(pf, x, x);
    }
    return 0;
}

enum {
    AIM_PERIODIC_OWNER_OK = 0,
    AIM_PERIODIC_OWNER_SEPARATRIX = 1,
    AIM_PERIODIC_OWNER_STEP_LIMIT = 2,
    AIM_PERIODIC_OWNER_FIELD_FAILURE = 3
};

typedef struct aim_solid_ode_ctx {
    const aim_periodic_field *pf;
    int32_t                   field_error;
} aim_solid_ode_ctx;

static int32_t aim_solid_ode_jet(
    void *user, const double xyz[3], int32_t order,
    double *val_out, double grad_out[3], double hess_out[9])
{
    aim_solid_ode_ctx *ctx = (aim_solid_ode_ctx *)user;
    if (aim_periodic_field_eval_point(ctx->pf, xyz, order, val_out, grad_out, hess_out) != AIM_OK ||
        !isfinite(*val_out)) {
        ctx->field_error = 1;
        return AIM_ERR_RANGE;
    }
    return AIM_OK;
}

/* A quadrature point belongs to an attractor only after its periodic gradient
 * ascent reaches that maximum (or enters a certified monotonic capture ball around it).
 * Adaptive Tsit5(4) + Rodas5P in unwrapped coordinates with torus wrapping after each
 * accepted step prevents crossing nearby separatrices. */
static int32_t aim_solid_basin_owner_cap(
    const aim_periodic_field *pf, const aim_cp *atts, int32_t n_att,
    const double xyz[3], const double *r_cap_opt, int32_t *status_out)
{
    if (status_out) *status_out = AIM_PERIODIC_OWNER_OK;
    double cur[3] = {xyz[0], xyz[1], xyz[2]};
    const double monotone_slack = 128.0 * DBL_EPSILON * fmax(1.0, pf->max_rho);
    aim_solid_ode_ctx octx = {pf, 0};
    const aim_ode3_problem prob = {aim_solid_ode_jet, NULL, &octx, +1, 0.0};
    double rho = 0.0, g[3] = {0.0, 0.0, 0.0}, u[3] = {0.0, 0.0, 0.0}, gn = 0.0;
    double h = 0.08;
    int32_t rej = 0, rleft = 0, started = 0;

    for (int it = 0; it < 4096; ++it) {
        double dmin = HUGE_VAL, dsecond = HUGE_VAL;
        int32_t nearest = -1;
        for (int32_t b = 0; b < n_att; ++b) {
            double d = aim_solid_torus_dist(pf, cur, atts[b].xyz);
            if (d < dmin) { dsecond = dmin; dmin = d; nearest = b; }
            else if (d < dsecond) dsecond = d;
        }
        if (nearest < 0 || !isfinite(dmin) || (n_att > 1 && !isfinite(dsecond))) {
            if (status_out) *status_out = AIM_PERIODIC_OWNER_FIELD_FAILURE;
            return -1;
        }
        double capture = fmin(0.04, fmax(0.008, 0.12 * dsecond));
        if (r_cap_opt && r_cap_opt[nearest] > capture) capture = r_cap_opt[nearest];
        if (dmin <= capture) return nearest;

        if (!started) {
            const int32_t rc0 = aim_ode3_eval_unit(&prob, cur, u, &rho, g, &gn, NULL);
            if (octx.field_error || (rc0 != AIM_OK && rc0 != AIM_ERR_CONVERGE)) {
                if (status_out) *status_out = AIM_PERIODIC_OWNER_FIELD_FAILURE;
                return -1;
            }
            if (rc0 != AIM_OK) {
                if (status_out) *status_out = AIM_PERIODIC_OWNER_SEPARATRIX;
                return -1;
            }
            started = 1;
        }
        double prev[3] = {cur[0], cur[1], cur[2]};
        const aim_ode3_ctrl ctrl = {
            1e-4, 0.0, 0.0, 1e-6, fmax(1e-6, fmin(0.15, 0.35 * dmin)),
            monotone_slack, 0.0, 3.0, 3, 2, 0, 1, 0
        };
        const int32_t rc = aim_ode3_advance(
            &prob, &ctrl, cur, cur, &rho, g, &gn, u, &h, &rej, &rleft, NULL, NULL, NULL, NULL);
        if (octx.field_error || (rc != AIM_OK && rc != AIM_ERR_CONVERGE)) {
            if (status_out) *status_out = AIM_PERIODIC_OWNER_FIELD_FAILURE;
            return -1;
        }
        if (rc != AIM_OK) {
            if (status_out) *status_out = AIM_PERIODIC_OWNER_SEPARATRIX;
            return -1;
        }
        double move = aim_solid_torus_dist(pf, prev, cur);
        if (!(move > 64.0 * DBL_EPSILON * fmax(1.0, hypot(hypot(prev[0], prev[1]), prev[2])))) {
            if (status_out) *status_out = AIM_PERIODIC_OWNER_SEPARATRIX;
            return -1;
        }
        aim_solid_wrap_cart(pf, cur, cur);
    }
    if (status_out) *status_out = AIM_PERIODIC_OWNER_STEP_LIMIT;
    return -1;
}

static int32_t aim_solid_basin_owner(
    const aim_periodic_field *pf, const aim_cp *atts, int32_t n_att,
    const double xyz[3], int32_t *status_out)
{
    return aim_solid_basin_owner_cap(pf, atts, n_att, xyz, NULL, status_out);
}

#define AIM_SOLID_VORONOI_MAX_CANDS 64
#define AIM_SOLID_VORONOI_MAX_FACES 32

typedef struct aim_solid_voronoi_face {
    int32_t neighbor_basin;
    double  normal[3];
    double  h_plane;
    double  dist_ab;
    double  midpoint[3];
    int32_t mirror_locked;
} aim_solid_voronoi_face;

typedef struct aim_solid_voronoi_complex {
    int32_t n_basins;
    int32_t ias_mode;
    double  sym_tol;
    double *power_w;
    double *r_cap;
    int32_t *n_faces;
    aim_solid_voronoi_face *faces; /* [n_basins * AIM_SOLID_VORONOI_MAX_FACES] */
    int32_t total_faces;
    int32_t n_mirror_locked_faces;
    int32_t n_non_mirror_faces;
    int32_t n_polished_faces;
    int32_t all_mirror_single_cell;
    double  max_deformation_bohr;
} aim_solid_voronoi_complex;

static void aim_solid_voronoi_free(aim_solid_voronoi_complex *vor)
{
    if (!vor) return;
    free(vor->power_w);
    free(vor->r_cap);
    free(vor->n_faces);
    free(vor->faces);
    memset(vor, 0, sizeof(*vor));
}

static int32_t aim_solid_voronoi_owner(
    const aim_periodic_field *pf, const aim_cp *atts, int32_t n_att,
    const double *power_w, const double xyz[3])
{
    int32_t best_b = -1;
    double best_score = HUGE_VAL;
    for (int32_t b = 0; b < n_att; ++b) {
        double d = aim_solid_torus_dist(pf, xyz, atts[b].xyz);
        double w = power_w ? power_w[b] : 0.0;
        double score = d * d - w;
        if (score < best_score) {
            best_score = score;
            best_b = b;
        }
    }
    return best_b;
}

static int aim_solid_face_feasible_point(
    int32_t idx, int32_t n_cands, const aim_solid_voronoi_face *cands,
    const double att_xyz[3], double point_out[3])
{
    const aim_solid_voronoi_face *f = &cands[idx];
    double p[3] = {
        f->h_plane * f->normal[0],
        f->h_plane * f->normal[1],
        f->h_plane * f->normal[2]
    };
    const double tol = 1e-7;
    for (int sweep = 0; sweep < 24; ++sweep) {
        int any = 0;
        for (int32_t g = 0; g < n_cands; ++g) {
            if (g == idx) continue;
            const aim_solid_voronoi_face *cg = &cands[g];
            double dot = p[0] * cg->normal[0] + p[1] * cg->normal[1] + p[2] * cg->normal[2];
            double viol = dot - cg->h_plane;
            if (viol > tol) {
                any = 1;
                double nfg = f->normal[0] * cg->normal[0] + f->normal[1] * cg->normal[1] +
                             f->normal[2] * cg->normal[2];
                double u[3] = {
                    cg->normal[0] - nfg * f->normal[0],
                    cg->normal[1] - nfg * f->normal[1],
                    cg->normal[2] - nfg * f->normal[2]
                };
                double u2 = u[0] * u[0] + u[1] * u[1] + u[2] * u[2];
                if (u2 > 1e-12) {
                    double step = viol / u2;
                    p[0] -= step * u[0];
                    p[1] -= step * u[1];
                    p[2] -= step * u[2];
                }
            }
        }
        if (!any) break;
    }
    double df = fabs((p[0] * f->normal[0] + p[1] * f->normal[1] + p[2] * f->normal[2]) - f->h_plane);
    if (df > 1e-6) return 0;
    for (int32_t g = 0; g < n_cands; ++g) {
        const aim_solid_voronoi_face *cg = &cands[g];
        double dot = p[0] * cg->normal[0] + p[1] * cg->normal[1] + p[2] * cg->normal[2];
        if (dot > cg->h_plane + 1e-6) return 0;
    }
    if (point_out) {
        point_out[0] = att_xyz[0] + p[0];
        point_out[1] = att_xyz[1] + p[1];
        point_out[2] = att_xyz[2] + p[2];
    }
    return 1;
}

static int aim_solid_face_is_mirror(
    const aim_periodic_field *pf, const aim_cp *atts, const aim_atom_result *atoms,
    int32_t n_att, int32_t b, int32_t face_idx, int32_t n_cands,
    const aim_solid_voronoi_face *cands, const double *power_w, double sym_tol)
{
    const aim_solid_voronoi_face *f = &cands[face_idx];
    const int32_t nb = f->neighbor_basin;
    if (nb < 0 || nb >= n_att) return 0;
    if (fabs(power_w[b] - power_w[nb]) > 1e-12) return 0;
    if (atoms && isfinite(atoms[b].nuclear_charge) && isfinite(atoms[nb].nuclear_charge) &&
        fabs(atoms[b].nuclear_charge - atoms[nb].nuclear_charge) > 1e-6) {
        return 0;
    }
    const double lat_tol = fmax(1e-7, 10.0 * sym_tol);
    /* 1. Lattice invariance under reflection across face normal n_f */
    for (int i = 0; i < 3; ++i) {
        const double *ai = &pf->lat[3 * i];
        double d = ai[0] * f->normal[0] + ai[1] * f->normal[1] + ai[2] * f->normal[2];
        double ref[3] = {
            ai[0] - 2.0 * d * f->normal[0],
            ai[1] - 2.0 * d * f->normal[1],
            ai[2] - 2.0 * d * f->normal[2]
        };
        for (int q = 0; q < 3; ++q) {
            double fq = ref[0] * pf->inv_lat[0 * 3 + q] +
                        ref[1] * pf->inv_lat[1 * 3 + q] +
                        ref[2] * pf->inv_lat[2 * 3 + q];
            if (fabs(fq - nearbyint(fq)) > lat_tol) return 0;
        }
    }
    /* 2. Attractor set reflection invariance */
    const double att_tol = fmax(1e-3, 10.0 * sym_tol);
    for (int32_t k = 0; k < n_att; ++k) {
        const double *ak = atts[k].xyz;
        double d = (ak[0] - f->midpoint[0]) * f->normal[0] +
                   (ak[1] - f->midpoint[1]) * f->normal[1] +
                   (ak[2] - f->midpoint[2]) * f->normal[2];
        double ref_a[3] = {
            ak[0] - 2.0 * d * f->normal[0],
            ak[1] - 2.0 * d * f->normal[1],
            ak[2] - 2.0 * d * f->normal[2]
        };
        int matched = 0;
        for (int32_t m = 0; m < n_att; ++m) {
            if (fabs(power_w[k] - power_w[m]) > 1e-12) continue;
            if (atoms && isfinite(atoms[k].nuclear_charge) && isfinite(atoms[m].nuclear_charge) &&
                fabs(atoms[k].nuclear_charge - atoms[m].nuclear_charge) > 1e-6) continue;
            if (aim_solid_torus_dist(pf, ref_a, atts[m].xyz) <= att_tol) {
                matched = 1;
                break;
            }
        }
        if (!matched) return 0;
    }
    /* 3. Field reflection & on-plane zero-flux check at generic tangent angles */
    double p_center[3];
    if (!aim_solid_face_feasible_point(face_idx, n_cands, cands, atts[b].xyz, p_center)) return 0;
    double ax[3] = {1.0, 0.0, 0.0};
    if (fabs(f->normal[0]) > 0.85) { ax[0] = 0.0; ax[1] = 1.0; }
    double dot_an = ax[0] * f->normal[0] + ax[1] * f->normal[1] + ax[2] * f->normal[2];
    double t1[3] = {
        ax[0] - dot_an * f->normal[0],
        ax[1] - dot_an * f->normal[1],
        ax[2] - dot_an * f->normal[2]
    };
    double t1n = hypot(hypot(t1[0], t1[1]), t1[2]);
    if (!(t1n > 1e-12)) return 0;
    t1[0] /= t1n; t1[1] /= t1n; t1[2] /= t1n;
    double t2[3] = {
        f->normal[1] * t1[2] - f->normal[2] * t1[1],
        f->normal[2] * t1[0] - f->normal[0] * t1[2],
        f->normal[0] * t1[1] - f->normal[1] * t1[0]
    };
    const double rho_scale = fmax(1.0, pf->max_rho);
    const double flux_tol = sym_tol * rho_scale;
    const double sym_rho_tol = sym_tol * rho_scale;
    const double s_base = fmin(0.14 * f->h_plane, 0.35);
    static const double angs[5] = {0.0, 0.37, 1.19, 2.41, 3.88};
    const double deltas[2] = {0.08 * f->dist_ab, 0.18 * f->dist_ab};
    for (int k = 0; k < 5; ++k) {
        double p_t[3] = {p_center[0], p_center[1], p_center[2]};
        if (k > 0) {
            double s = s_base;
            double ca = cos(angs[k]), sa = sin(angs[k]);
            double dir_t[3] = {
                ca * t1[0] + sa * t2[0],
                ca * t1[1] + sa * t2[1],
                ca * t1[2] + sa * t2[2]
            };
            for (int shrink = 0; shrink < 5; ++shrink) {
                double rel[3] = {
                    (p_center[0] - atts[b].xyz[0]) + s * dir_t[0],
                    (p_center[1] - atts[b].xyz[1]) + s * dir_t[1],
                    (p_center[2] - atts[b].xyz[2]) + s * dir_t[2]
                };
                int ok_in = 1;
                for (int32_t g = 0; g < n_cands; ++g) {
                    if (g == face_idx) continue;
                    double dot = rel[0] * cands[g].normal[0] + rel[1] * cands[g].normal[1] +
                                 rel[2] * cands[g].normal[2];
                    if (dot > cands[g].h_plane + 1e-7) { ok_in = 0; break; }
                }
                if (ok_in) {
                    p_t[0] = p_center[0] + s * dir_t[0];
                    p_t[1] = p_center[1] + s * dir_t[1];
                    p_t[2] = p_center[2] + s * dir_t[2];
                    break;
                }
                s *= 0.5;
            }
        }
        double rho0 = 0.0, g0[3];
        if (aim_periodic_field_eval_point(pf, p_t, 1, &rho0, g0, NULL) != AIM_OK) return 0;
        double fn = g0[0] * f->normal[0] + g0[1] * f->normal[1] + g0[2] * f->normal[2];
        if (!isfinite(fn) || fabs(fn) > flux_tol) return 0;
        for (int id = 0; id < 2; ++id) {
            double pp[3] = {
                p_t[0] + deltas[id] * f->normal[0],
                p_t[1] + deltas[id] * f->normal[1],
                p_t[2] + deltas[id] * f->normal[2]
            };
            double pm[3] = {
                p_t[0] - deltas[id] * f->normal[0],
                p_t[1] - deltas[id] * f->normal[1],
                p_t[2] - deltas[id] * f->normal[2]
            };
            double rp = 0.0, rm = 0.0;
            if (aim_periodic_field_eval_point(pf, pp, 0, &rp, NULL, NULL) != AIM_OK ||
                aim_periodic_field_eval_point(pf, pm, 0, &rm, NULL, NULL) != AIM_OK) return 0;
            if (!isfinite(rp) || !isfinite(rm) || fabs(rp - rm) > sym_rho_tol) return 0;
        }
    }
    return 1;
}

static void aim_solid_probe_directions(double dirs_out[90][3])
{
    int idx = 0;
    for (int s = -1; s <= 1; s += 2) {
        dirs_out[idx][0] = (double)s; dirs_out[idx][1] = 0.0; dirs_out[idx][2] = 0.0; ++idx;
        dirs_out[idx][0] = 0.0; dirs_out[idx][1] = (double)s; dirs_out[idx][2] = 0.0; ++idx;
        dirs_out[idx][0] = 0.0; dirs_out[idx][1] = 0.0; dirs_out[idx][2] = (double)s; ++idx;
    }
    const double inv_rt2 = 1.0 / sqrt(2.0);
    for (int s0 = -1; s0 <= 1; s0 += 2) {
        for (int s1 = -1; s1 <= 1; s1 += 2) {
            dirs_out[idx][0] = s0 * inv_rt2; dirs_out[idx][1] = s1 * inv_rt2; dirs_out[idx][2] = 0.0; ++idx;
            dirs_out[idx][0] = s0 * inv_rt2; dirs_out[idx][1] = 0.0; dirs_out[idx][2] = s1 * inv_rt2; ++idx;
            dirs_out[idx][0] = 0.0; dirs_out[idx][1] = s0 * inv_rt2; dirs_out[idx][2] = s1 * inv_rt2; ++idx;
        }
    }
    const double inv_rt3 = 1.0 / sqrt(3.0);
    for (int sx = -1; sx <= 1; sx += 2) {
        for (int sy = -1; sy <= 1; sy += 2) {
            for (int sz = -1; sz <= 1; sz += 2) {
                dirs_out[idx][0] = sx * inv_rt3;
                dirs_out[idx][1] = sy * inv_rt3;
                dirs_out[idx][2] = sz * inv_rt3;
                ++idx;
            }
        }
    }
    const double ga = 2.39996322972865332;
    for (int i = 0; i < 64; ++i) {
        double z = 1.0 - 2.0 * ((double)i + 0.5) / 64.0;
        double r_xy = sqrt(fmax(0.0, 1.0 - z * z));
        double phi = (double)i * ga;
        dirs_out[idx][0] = r_xy * cos(phi);
        dirs_out[idx][1] = r_xy * sin(phi);
        dirs_out[idx][2] = z;
        ++idx;
    }
}

static int32_t aim_solid_voronoi_build(
    const aim_periodic_field *pf, const aim_cp *atts, const aim_atom_result *atoms,
    int32_t n_bas, int32_t ias_mode, double sym_tol, aim_solid_voronoi_complex *vor, const aim_gsym *sym)
{
    memset(vor, 0, sizeof(*vor));
    if (n_bas <= 0) return AIM_OK;
    if ((size_t)n_bas > SIZE_MAX / (AIM_SOLID_VORONOI_MAX_FACES * sizeof(aim_solid_voronoi_face)))
        return AIM_ERR_RANGE;
    vor->n_basins = n_bas;
    vor->ias_mode = ias_mode;
    vor->sym_tol = sym_tol;
    vor->power_w = (double *)calloc((size_t)n_bas, sizeof(double));
    vor->r_cap = (double *)calloc((size_t)n_bas, sizeof(double));
    vor->n_faces = (int32_t *)calloc((size_t)n_bas, sizeof(int32_t));
    vor->faces = (aim_solid_voronoi_face *)calloc(
        (size_t)n_bas * AIM_SOLID_VORONOI_MAX_FACES, sizeof(aim_solid_voronoi_face));
    double *raw_r = (double *)calloc((size_t)n_bas, sizeof(double));
    if (!vor->power_w || !vor->r_cap || !vor->n_faces || !vor->faces || !raw_r) {
        free(raw_r);
        aim_solid_voronoi_free(vor);
        return AIM_ERR_NOMEM;
    }

    double d_min_att = HUGE_VAL;
    for (int32_t b = 0; b < n_bas; ++b) {
        for (int s0 = -1; s0 <= 1; ++s0) {
            for (int s1 = -1; s1 <= 1; ++s1) {
                for (int s2 = -1; s2 <= 1; ++s2) {
                    if (!s0 && !s1 && !s2) continue;
                    double t[3] = {
                        (double)s0 * pf->lat[0] + (double)s1 * pf->lat[3] + (double)s2 * pf->lat[6],
                        (double)s0 * pf->lat[1] + (double)s1 * pf->lat[4] + (double)s2 * pf->lat[7],
                        (double)s0 * pf->lat[2] + (double)s1 * pf->lat[5] + (double)s2 * pf->lat[8]
                    };
                    double dt = hypot(hypot(t[0], t[1]), t[2]);
                    if (dt > 1e-6 && dt < d_min_att) d_min_att = dt;
                }
            }
        }
        for (int32_t c = b + 1; c < n_bas; ++c) {
            double dc = aim_solid_torus_dist(pf, atts[b].xyz, atts[c].xyz);
            if (dc > 1e-6 && dc < d_min_att) d_min_att = dc;
        }
        double z_b = 0.0;
        if (atoms && isfinite(atoms[b].nuclear_charge) && atoms[b].nuclear_charge >= 0.0) {
            z_b = atoms[b].nuclear_charge;
        } else {
            double best_a = 0.5;
            for (size_t a = 0; a < pf->n_atoms; ++a) {
                double da = aim_solid_torus_dist(pf, atts[b].xyz, pf->centers + 3u * a);
                if (da < best_a && pf->nuclear_charges) {
                    best_a = da;
                    z_b = pf->nuclear_charges[a];
                }
            }
        }
        raw_r[b] = aim_bragg_slater_radius_bohr(z_b);
    }
    if (!isfinite(d_min_att) || !(d_min_att > 0.0)) d_min_att = 1.0;

    int same_r = 1;
    double mean_w = 0.0, w_min = HUGE_VAL, w_max = -HUGE_VAL;
    for (int32_t b = 0; b < n_bas; ++b) {
        double w2 = raw_r[b] * raw_r[b];
        if (fabs(raw_r[b] - raw_r[0]) > 1e-9) same_r = 0;
        mean_w += w2;
        if (w2 < w_min) w_min = w2;
        if (w2 > w_max) w_max = w2;
    }
    mean_w /= (double)n_bas;
    if (!same_r && (w_max - w_min) > 1e-12) {
        double max_allowed_diff = 0.35 * d_min_att * d_min_att;
        double scale_w = fmin(1.0, max_allowed_diff / (w_max - w_min));
        for (int32_t b = 0; b < n_bas; ++b) {
            vor->power_w[b] = scale_w * (raw_r[b] * raw_r[b] - mean_w);
        }
    }
    free(raw_r);

    double cell_diag = 0.0;
    for (int i = 0; i < 3; ++i) {
        cell_diag += hypot(hypot(pf->lat[3 * i + 0], pf->lat[3 * i + 1]), pf->lat[3 * i + 2]);
    }
    double r_bound = 1.25 * cell_diag;
    int32_t sh[3];
    const int32_t max_sh = (n_bas <= 32) ? 4 : 2;
    for (int d = 0; d < 3; ++d) {
        double rec_n = hypot(hypot(pf->inv_lat[0 * 3 + d], pf->inv_lat[1 * 3 + d]), pf->inv_lat[2 * 3 + d]);
        int32_t sd = (int32_t)ceil(r_bound * rec_n);
        if (sd < 2) sd = 2;
        if (sd > max_sh) sd = max_sh;
        sh[d] = sd;
    }

    double probe_dirs[90][3];
    aim_solid_probe_directions(probe_dirs);

    aim_solid_voronoi_face cands[AIM_SOLID_VORONOI_MAX_CANDS];
    uint8_t cand_active[AIM_SOLID_VORONOI_MAX_CANDS];
    for (int32_t b = 0; b < n_bas; ++b) {
        int32_t n_cands = 0;
        for (int32_t nb = 0; nb < n_bas; ++nb) {
            for (int32_t n0 = -sh[0]; n0 <= sh[0]; ++n0) {
                for (int32_t n1 = -sh[1]; n1 <= sh[1]; ++n1) {
                    for (int32_t n2 = -sh[2]; n2 <= sh[2]; ++n2) {
                        if (nb == b && n0 == 0 && n1 == 0 && n2 == 0) continue;
                        double shift[3] = {
                            (double)n0 * pf->lat[0] + (double)n1 * pf->lat[3] + (double)n2 * pf->lat[6],
                            (double)n0 * pf->lat[1] + (double)n1 * pf->lat[4] + (double)n2 * pf->lat[7],
                            (double)n0 * pf->lat[2] + (double)n1 * pf->lat[5] + (double)n2 * pf->lat[8]
                        };
                        double diff[3] = {
                            (atts[nb].xyz[0] + shift[0]) - atts[b].xyz[0],
                            (atts[nb].xyz[1] + shift[1]) - atts[b].xyz[1],
                            (atts[nb].xyz[2] + shift[2]) - atts[b].xyz[2]
                        };
                        double L = hypot(hypot(diff[0], diff[1]), diff[2]);
                        if (!(L > 1e-8)) continue;
                        double h_p = 0.5 * L + (vor->power_w[b] - vor->power_w[nb]) / (2.0 * L);
                        if (!(h_p > 1e-8)) continue;
                        aim_solid_voronoi_face item;
                        item.neighbor_basin = nb;
                        item.normal[0] = diff[0] / L;
                        item.normal[1] = diff[1] / L;
                        item.normal[2] = diff[2] / L;
                        item.h_plane = h_p;
                        item.dist_ab = L;
                        item.midpoint[0] = atts[b].xyz[0] + h_p * item.normal[0];
                        item.midpoint[1] = atts[b].xyz[1] + h_p * item.normal[1];
                        item.midpoint[2] = atts[b].xyz[2] + h_p * item.normal[2];
                        item.mirror_locked = 0;
                        int32_t pos = n_cands;
                        while (pos > 0 && cands[pos - 1].h_plane > h_p) {
                            if (pos < AIM_SOLID_VORONOI_MAX_CANDS) cands[pos] = cands[pos - 1];
                            --pos;
                        }
                        if (pos < AIM_SOLID_VORONOI_MAX_CANDS) {
                            cands[pos] = item;
                            if (n_cands < AIM_SOLID_VORONOI_MAX_CANDS) ++n_cands;
                        }
                    }
                }
            }
        }
        memset(cand_active, 0, sizeof(cand_active));
        double max_hit_r = 0.0;
        for (int ir = 0; ir < 90; ++ir) {
            int32_t win = -1;
            double best_r = HUGE_VAL;
            for (int32_t g = 0; g < n_cands; ++g) {
                double pr = probe_dirs[ir][0] * cands[g].normal[0] +
                            probe_dirs[ir][1] * cands[g].normal[1] +
                            probe_dirs[ir][2] * cands[g].normal[2];
                if (pr > 1e-12) {
                    double rg = cands[g].h_plane / pr;
                    if (rg < best_r) { best_r = rg; win = g; }
                }
            }
            if (win >= 0) {
                cand_active[win] = 1;
                if (best_r > max_hit_r) max_hit_r = best_r;
            }
        }
        for (int32_t f = 0; f < n_cands; ++f) {
            if (cand_active[f]) continue;
            if (max_hit_r > 0.0 && cands[f].h_plane > 2.2 * max_hit_r) continue;
            if (aim_solid_face_feasible_point(f, n_cands, cands, atts[b].xyz, NULL)) {
                cand_active[f] = 1;
            }
        }

        double r_in = d_min_att * 0.45;
        aim_solid_voronoi_face *dst = vor->faces + (size_t)b * AIM_SOLID_VORONOI_MAX_FACES;
        int32_t nf = 0;
        for (int32_t f = 0; f < n_cands; ++f) {
            if (!cand_active[f]) continue;
            if (cands[f].h_plane < r_in) r_in = cands[f].h_plane;
            aim_solid_voronoi_face active_f = cands[f];
            active_f.mirror_locked = aim_solid_face_is_mirror(
                pf, atts, atoms, n_bas, b, f, n_cands, cands, vor->power_w, sym_tol);
            if (nf < AIM_SOLID_VORONOI_MAX_FACES) {
                dst[nf++] = active_f;
                vor->total_faces++;
                if (active_f.mirror_locked) vor->n_mirror_locked_faces++;
                else vor->n_non_mirror_faces++;
            }
        }
        vor->n_faces[b] = nf;

        /* Certify monotonic Lyapunov capture ball B_{r_cap[b]}(atts[b]) */
        double r_safe = 0.0;
        double r_limit = fmin(0.45 * d_min_att, 0.90 * r_in);
        for (int shell = 1; shell <= 12; ++shell) {
            double r_test = r_limit * ((double)shell / 12.0);
            int ok_shell = 1;
            for (int ir = 0; ir < 26; ++ir) {
                double pt[3] = {
                    atts[b].xyz[0] + r_test * probe_dirs[ir][0],
                    atts[b].xyz[1] + r_test * probe_dirs[ir][1],
                    atts[b].xyz[2] + r_test * probe_dirs[ir][2]
                };
                double rho_p = 0.0, g_p[3];
                if (aim_periodic_field_eval_point(pf, pt, 1, &rho_p, g_p, NULL) != AIM_OK ||
                    !(rho_p < atts[b].rho)) {
                    ok_shell = 0;
                    break;
                }
                double rad_g = g_p[0] * probe_dirs[ir][0] + g_p[1] * probe_dirs[ir][1] +
                               g_p[2] * probe_dirs[ir][2];
                if (!(rad_g < -1e-10 * fmax(1.0, pf->max_rho))) {
                    ok_shell = 0;
                    break;
                }
            }
            if (!ok_shell) break;
            r_safe = r_test;
        }
        vor->r_cap[b] = fmin(0.45 * d_min_att, fmax(0.008, 0.85 * r_safe));
    }

    vor->all_mirror_single_cell = (n_bas == 1 && vor->total_faces > 0 &&
                                   vor->n_non_mirror_faces == 0);

    if (ias_mode == AIM_CRYSTAL_IAS_VORONOI_POLISH && vor->n_non_mirror_faces > 0) {
        /* The faces of an attractor that is the image of another (under the operations that take the attractors onto
         * attractors) are the images of the faces of the representative: their bisection is the same, and is not done again
         * (they are counted, and the deformation of the representative's face is theirs). */
        int32_t *rep_of = (int32_t *)malloc((size_t)n_bas * sizeof(int32_t));
        for (int32_t b = 0; rep_of && b < n_bas; ++b) rep_of[b] = -1;
        for (int32_t b = 0; rep_of && sym && b < n_bas; ++b) {
            if (rep_of[b] >= 0) continue;
            rep_of[b] = b;
            for (int32_t op = 1; op < aim_gsym_n_ops(sym); ++op) {
                const int32_t img = aim_gsym_site_image(sym, op, b);
                if (img >= 0 && img < n_bas && rep_of[img] < 0) rep_of[img] = b;
            }
        }
        for (int32_t b = 0; b < n_bas; ++b) {
            const aim_solid_voronoi_face *dst = vor->faces + (size_t)b * AIM_SOLID_VORONOI_MAX_FACES;
            for (int32_t f = 0; f < vor->n_faces[b]; ++f) {
                if (dst[f].mirror_locked) continue;
                vor->n_polished_faces++;
                if (rep_of && sym && rep_of[b] != b) continue;
                if (dst[f].neighbor_basin < b && n_bas > 1 &&
                    !(rep_of && sym && rep_of[dst[f].neighbor_basin] != dst[f].neighbor_basin)) continue;
                double lo = fmax(0.04, 0.25 * dst[f].h_plane);
                double hi = fmin(1.75 * dst[f].h_plane, dst[f].dist_ab - 0.04);
                if (!(hi > lo + 1e-4)) continue;
                double pt_lo[3] = {
                    atts[b].xyz[0] + lo * dst[f].normal[0],
                    atts[b].xyz[1] + lo * dst[f].normal[1],
                    atts[b].xyz[2] + lo * dst[f].normal[2]
                };
                int32_t owner_lo = aim_solid_basin_owner_cap(
                    pf, atts, n_bas, pt_lo, vor->r_cap, NULL);
                if (owner_lo != b) continue;
                int bracketed = 0;
                double b_lo = lo, b_hi = hi;
                for (int sp = 1; sp <= 10; ++sp) {
                    double r_p = lo + (hi - lo) * ((double)sp / 10.0);
                    double pt[3] = {
                        atts[b].xyz[0] + r_p * dst[f].normal[0],
                        atts[b].xyz[1] + r_p * dst[f].normal[1],
                        atts[b].xyz[2] + r_p * dst[f].normal[2]
                    };
                    int32_t st = AIM_PERIODIC_OWNER_OK;
                    int32_t ow = aim_solid_basin_owner_cap(pf, atts, n_bas, pt, vor->r_cap, &st);
                    if (ow == b && st == AIM_PERIODIC_OWNER_OK) {
                        b_lo = r_p;
                    } else if (ow != b) {
                        b_hi = r_p;
                        bracketed = 1;
                        break;
                    }
                }
                if (bracketed && b_hi > b_lo) {
                    for (int bi = 0; bi < 10; ++bi) {
                        double mid = 0.5 * (b_lo + b_hi);
                        double pt[3] = {
                            atts[b].xyz[0] + mid * dst[f].normal[0],
                            atts[b].xyz[1] + mid * dst[f].normal[1],
                            atts[b].xyz[2] + mid * dst[f].normal[2]
                        };
                        int32_t st = AIM_PERIODIC_OWNER_OK;
                        int32_t ow = aim_solid_basin_owner_cap(pf, atts, n_bas, pt, vor->r_cap, &st);
                        if (ow == b && st == AIM_PERIODIC_OWNER_OK) b_lo = mid;
                        else b_hi = mid;
                    }
                    double r_ias = 0.5 * (b_lo + b_hi);
                    double def = fabs(r_ias - dst[f].h_plane);
                    if (def > vor->max_deformation_bohr) vor->max_deformation_bohr = def;
                }
            }
        }
        free(rep_of);
    }
    return AIM_OK;
}

typedef struct aim_periodic_quadrature_sample {
    double rho;
    double w;
    int32_t owner;
    int32_t status;
} aim_periodic_quadrature_sample;

typedef struct aim_periodic_quadrature_job {
    const aim_periodic_field *field;
    const aim_cp *attractors;
    const aim_solid_voronoi_complex *voronoi;
    int32_t n_attractors;
    int32_t ias_mode;
    int32_t mesh[3];
    aim_periodic_quadrature_sample *samples;
    /* with a group (aim_grid_sym.c): rep[q] is the representative of the orbit of sample q, opx[q] the operation that
     * takes it to q; only representatives are classified, the others take the basin of their representative's image */
    const aim_gsym *sym;
    const int64_t *rep;
    const uint8_t *opx;
} aim_periodic_quadrature_job;

/* The position and the weight of sample q: cell (i0, i1, i2) of the mesh and one of the 2 x 2 x 2 Gauss nodes in it. */
static void aim_solid_sample_point(const aim_periodic_quadrature_job *job, size_t q, double xyz[3], double *w_out)
{
    const aim_periodic_field *pf = job->field;
    const size_t n1n2 = (size_t)job->mesh[1] * (size_t)job->mesh[2];
    const size_t cell = q >> 3;
    const int32_t g = (int32_t)(q & 7u);
    const int32_t i0 = (int32_t)(cell / n1n2);
    const size_t rem = cell - (size_t)i0 * n1n2;
    const int32_t i1 = (int32_t)(rem / (size_t)job->mesh[2]);
    const int32_t i2 = (int32_t)(rem - (size_t)i1 * (size_t)job->mesh[2]);
    double gx = 0.0, gy = 0.0, gz = 0.0, wx = 0.0, wy = 0.0, wz = 0.0;
    aim_quad_unit_gauss_node(2, (g >> 2) & 1, &gx, &wx);
    aim_quad_unit_gauss_node(2, (g >> 1) & 1, &gy, &wy);
    aim_quad_unit_gauss_node(2, g & 1, &gz, &wz);
    const double frac[3] = {
        ((double)i0 + gx) / (double)job->mesh[0],
        ((double)i1 + gy) / (double)job->mesh[1],
        ((double)i2 + gz) / (double)job->mesh[2]};
    xyz[0] = xyz[1] = xyz[2] = 0.0;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            xyz[j] += frac[i] * pf->lat[3 * i + j];
    *w_out = wx * wy * wz;
}

/* the density and the basin of one sample (the body of the classification, with the cost in it) */
static void aim_solid_sample_classify(const aim_periodic_quadrature_job *job, size_t q)
{
    const aim_periodic_field *pf = job->field;
    const aim_cp *atts = job->attractors;
    const aim_solid_voronoi_complex *vor = job->voronoi;
    const int32_t n_att = job->n_attractors;
    const int32_t ias_mode = job->ias_mode;
    double xyz[3], w = 0.0;
    aim_solid_sample_point(job, q, xyz, &w);
    aim_periodic_quadrature_sample *sample = &job->samples[q];
    sample->rho = NAN;
    sample->w = w;

    if (ias_mode == AIM_CRYSTAL_IAS_VORONOI_ONLY && vor) {
        sample->owner = aim_solid_voronoi_owner(pf, atts, n_att, vor->power_w, xyz);
        sample->status = (sample->owner >= 0) ? AIM_PERIODIC_OWNER_OK : AIM_PERIODIC_OWNER_FIELD_FAILURE;
        if (aim_periodic_field_eval_point(pf, xyz, 0, &sample->rho, NULL, NULL) != AIM_OK ||
            !isfinite(sample->rho)) {
            sample->rho = NAN;
            sample->owner = -1;
            sample->status = AIM_PERIODIC_OWNER_FIELD_FAILURE;
        }
        return;
    }

    if (ias_mode == AIM_CRYSTAL_IAS_VORONOI_POLISH && vor && vor->all_mirror_single_cell) {
        double g[3] = {0.0, 0.0, 0.0};
        if (aim_periodic_field_eval_point(pf, xyz, 1, &sample->rho, g, NULL) != AIM_OK ||
            !isfinite(sample->rho)) {
            sample->rho = NAN;
            sample->owner = -1;
            sample->status = AIM_PERIODIC_OWNER_FIELD_FAILURE;
            return;
        }
        double d0 = aim_solid_torus_dist(pf, xyz, atts[0].xyz);
        double gnorm = hypot(hypot(g[0], g[1]), g[2]);
        if (d0 <= vor->r_cap[0] || (isfinite(gnorm) && gnorm > 0.0)) {
            sample->owner = 0;
            sample->status = AIM_PERIODIC_OWNER_OK;
        } else {
            sample->owner = aim_solid_basin_owner_cap(pf, atts, n_att, xyz, vor->r_cap, &sample->status);
        }
        return;
    }

    int fast_captured = 0;
    if (ias_mode == AIM_CRYSTAL_IAS_VORONOI_POLISH && vor && vor->r_cap) {
        for (int32_t b = 0; b < n_att; ++b) {
            if (aim_solid_torus_dist(pf, xyz, atts[b].xyz) <= vor->r_cap[b]) {
                sample->owner = b;
                sample->status = AIM_PERIODIC_OWNER_OK;
                fast_captured = 1;
                break;
            }
        }
    }
    if (!fast_captured) {
        const double *caps = (ias_mode == AIM_CRYSTAL_IAS_VORONOI_POLISH && vor) ? vor->r_cap : NULL;
        sample->owner = aim_solid_basin_owner_cap(pf, atts, n_att, xyz, caps, &sample->status);
    }
    if (aim_periodic_field_eval_point(pf, xyz, 0, &sample->rho, NULL, NULL) != AIM_OK ||
        !isfinite(sample->rho)) {
        sample->rho = NAN;
        sample->owner = -1;
        sample->status = AIM_PERIODIC_OWNER_FIELD_FAILURE;
    }
}

static void aim_solid_periodic_quadrature_worker(
    aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    aim_periodic_quadrature_job *job = (aim_periodic_quadrature_job *)arg;
    for (aim_int p = begin; p < end; ++p) {
        if (job->rep && job->rep[p] != (int64_t)p) continue; /* the image of a sample that is classified: filled in later */
        aim_solid_sample_classify(job, (size_t)p);
    }
}

/* The other samples of an orbit: the density is read at the sample (it costs next to nothing), and the basin is the image
 * of the basin of the representative under the operation that takes the representative to it. */
static void aim_solid_periodic_image_worker(
    aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    aim_periodic_quadrature_job *job = (aim_periodic_quadrature_job *)arg;
    for (aim_int p = begin; p < end; ++p) {
        const size_t q = (size_t)p;
        if (job->rep[q] == (int64_t)q) continue;
        double xyz[3], w = 0.0;
        aim_solid_sample_point(job, q, xyz, &w);
        aim_periodic_quadrature_sample *sample = &job->samples[q];
        const aim_periodic_quadrature_sample *src = &job->samples[(size_t)job->rep[q]];
        sample->w = w;
        sample->rho = NAN;
        if (aim_periodic_field_eval_point(job->field, xyz, 0, &sample->rho, NULL, NULL) != AIM_OK ||
            !isfinite(sample->rho)) {
            sample->rho = NAN;
            sample->owner = -1;
            sample->status = AIM_PERIODIC_OWNER_FIELD_FAILURE;
            continue;
        }
        sample->status = src->status;
        sample->owner = (src->owner >= 0) ? aim_gsym_site_image(job->sym, job->opx[q], src->owner) : src->owner;
        if (src->owner >= 0 && sample->owner < 0) sample->status = AIM_PERIODIC_OWNER_FIELD_FAILURE;
    }
}

typedef struct aim_periodic_basin_report {
    int32_t native_count_reported;
    int32_t topology_ok;
    int32_t topology_search_exhaustive;
    int32_t nuclear_map_ok;
    int32_t charge_reference_available;
    int32_t pseudo_density;
    int32_t field_kind_reported;
    int32_t paw_core_restoration_reported;
    int32_t paw_core_restored;
    int32_t converged;
    int32_t ias_mode;
    int32_t research_grade;
    int32_t n_voronoi_faces;
    int32_t n_mirror_locked_faces;
    int32_t n_polished_faces;
    double  sym_tol;
    double  max_ias_voronoi_deformation_bohr;
    char charge_model[64];
    int32_t quadrature_mesh[3];
    int32_t quadrature_levels;
    int64_t n_samples;
    int64_t n_unresolved;
    int64_t n_unresolved_nuclei;
    int64_t n_separatrix;
    int64_t n_step_limit;
    int64_t n_field_failure;
    double native_count;
    double grid_integral;
    double quadrature_integral;
    double population_sum;
    double closure_residual;
    double grid_residual;
    double refinement_error;
    double tolerance;
    aim_gsym_report sym;
} aim_periodic_basin_report;

static const char *aim_solid_ias_mode_name(int32_t ias_mode)
{
    if (ias_mode == AIM_CRYSTAL_IAS_VORONOI_ONLY) return "voronoi_only";
    if (ias_mode == AIM_CRYSTAL_IAS_OWNER_GRID) return "owner_grid";
    return "voronoi_polish";
}

static const char *aim_solid_integration_method_name(int32_t ias_mode)
{
    if (ias_mode == AIM_CRYSTAL_IAS_VORONOI_ONLY) return "periodic_voronoi_polyhedron";
    if (ias_mode == AIM_CRYSTAL_IAS_OWNER_GRID) return "periodic_gradient_flow_adaptive_quad";
    return "periodic_voronoi_mirror_polished";
}

/* The symmetry a grid run used (aim_grid_sym.c), in the result group of the route: what the group of the nuclei gave, what
 * each test left, the tolerance, and the work against the work of the run in C1 (the samples and seeds that were offered). */
AIM_INTERNAL int aim_h5_solid_write_gsym_report(hid_t g, const aim_gsym_report *r)
{
    return aim_h5_h5_replace_str_scalar(g, "symmetry_mode", aim_sym_mode_name(r->mode)) &&
           aim_h5_h5_replace_i32_scalar(g, "symmetry_operations_found", r->n_found) &&
           aim_h5_h5_replace_i32_scalar(g, "symmetry_operations_on_grid", r->n_grid) &&
           aim_h5_h5_replace_i32_scalar(g, "symmetry_operations_certified", r->n_state > 0 ? r->n_state : 1) &&
           aim_h5_h5_replace_i32_scalar(g, "symmetry_operations_used", r->n_used > 0 ? r->n_used : 1) &&
           aim_h5_h5_replace_i32_scalar(g, "symmetry_operations_at_attractors", r->n_sites > 0 ? r->n_sites : 1) &&
           aim_h5_h5_replace_i32_scalar(g, "symmetry_operations_in_quadrature", r->n_quad > 0 ? r->n_quad : 1) &&
           aim_h5_h5_replace_i32_scalar(g, "symmetry_images_verified", r->verified) &&
           aim_h5_h5_replace_str_scalar(g, "symmetry_note", r->note) &&
           aim_h5_h5_replace_f64_scalar(g, "symmetry_density_residual", r->state_residual) &&
           aim_h5_h5_replace_f64_scalar(g, "symmetry_rejected_residual", r->rejected_residual) &&
           aim_h5_h5_replace_f64_scalar(g, "symmetry_state_tolerance", r->state_tol) &&
           aim_h5_h5_replace_i64_scalar(g, "critical_point_seeds_visited", r->seeds_visited) &&
           aim_h5_h5_replace_i64_scalar(g, "critical_point_seeds_searched", r->seeds_run) &&
           aim_h5_h5_replace_i64_scalar(g, "quadrature_samples_all_levels", r->samples_total) &&
           aim_h5_h5_replace_i64_scalar(g, "quadrature_samples_classified_all_levels", r->samples_classified);
}

/* -------------------------------------------------------------------------
 * The route record of a density-grid run (/aim/route).
 *
 * Both density-grid routes remain EXPERIMENTAL. The periodic route returns AIM_ERR_CONVERGE for every input (B18: its
 * critical-point search is a sampled multistart that is never declared exhaustive), and the cubic B-spline of either takes the
 * grid samples as its B-spline coefficients, which filters the density at grid scale and cannot represent a nuclear cusp
 * (B19). A run records that in the file, with the reasons of this run, and the CLI and the JSON print what the file carries.
 * What is measured is the evaluator against the stored samples at the eight nodes around each nucleus; what a grid cannot
 * measure (the cusp and the core of an all-electron density, the error between nodes) is named as not evaluated.
 * ------------------------------------------------------------------------- */

typedef struct aim_route_nuclear {
    size_t  n;
    double *sample, *evaluator, *rel_nearest, *rel_max, *abs_max;   /* [n] each, one allocation behind sample */
    int32_t evaluated;
    int32_t atom;
    double  rel_worst, abs_worst;
} aim_route_nuclear;

static void aim_route_nuclear_free(aim_route_nuclear *nu)
{
    free(nu->sample);
    memset(nu, 0, sizeof(*nu));
}

/* The evaluator at the 8 nodes of the cell that holds each nucleus, against the stored sample of the node. Nothing is
 * assumed about the density: this is how far the density that the route differentiates and integrates is from the data
 * that the host gave it, at the places where it matters most. */
static void aim_route_measure_nuclei(
    const int32_t mesh[3], const double *samples, int periodic, const double origin[3], const double step[9],
    const double inv_step[9], size_t n_atoms, const double *centers, aim_route_eval_fn eval, const void *field,
    aim_route_nuclear *nu)
{
    memset(nu, 0, sizeof(*nu));
    nu->atom = -1;
    nu->rel_worst = NAN;
    nu->abs_worst = NAN;
    if (n_atoms == 0 || n_atoms > SIZE_MAX / (5u * sizeof(double)) || !centers || !samples || !eval) return;
    double *buf = (double *)malloc(5u * n_atoms * sizeof(double));
    if (!buf) return;
    nu->n = n_atoms;
    nu->sample = buf;
    nu->evaluator = buf + n_atoms;
    nu->rel_nearest = buf + 2u * n_atoms;
    nu->rel_max = buf + 3u * n_atoms;
    nu->abs_max = buf + 4u * n_atoms;
    for (size_t k = 0; k < 5u * n_atoms; ++k) buf[k] = NAN;
    double worst_rel = -1.0, worst_abs = -1.0;
    const size_t n12 = (size_t)mesh[1] * (size_t)mesh[2], n2 = (size_t)mesh[2];
    for (size_t a = 0; a < n_atoms; ++a) {
        const double *x = centers + 3u * a;
        double u[3];
        int usable = 1;
        for (int d = 0; d < 3; ++d) {
            u[d] = (x[0] - origin[0]) * inv_step[0 * 3 + d] + (x[1] - origin[1]) * inv_step[1 * 3 + d] +
                   (x[2] - origin[2]) * inv_step[2 * 3 + d];
            if (!isfinite(u[d]) || fabs(u[d]) > 1.0e12) usable = 0;
        }
        if (!usable) continue;
        int64_t base[3], nearest[3];
        for (int d = 0; d < 3; ++d) {
            base[d] = (int64_t)floor(u[d]);
            nearest[d] = (int64_t)floor(u[d] + 0.5);
        }
        double rel_max = -1.0, abs_max = -1.0;
        for (int c = 0; c < 8; ++c) {
            const int64_t i[3] = {base[0] + (c & 1), base[1] + ((c >> 1) & 1), base[2] + ((c >> 2) & 1)};
            int64_t j[3];
            int inside = 1;
            for (int d = 0; d < 3; ++d) {
                if (periodic) {
                    j[d] = i[d] % (int64_t)mesh[d];
                    if (j[d] < 0) j[d] += (int64_t)mesh[d];
                } else {
                    j[d] = i[d];
                    if (i[d] < 0 || i[d] >= (int64_t)mesh[d]) inside = 0;
                }
            }
            if (!inside) continue;
            const double s = samples[(size_t)j[0] * n12 + (size_t)j[1] * n2 + (size_t)j[2]];
            double pos[3];
            for (int k = 0; k < 3; ++k)
                pos[k] = origin[k] + (double)i[0] * step[0 * 3 + k] + (double)i[1] * step[1 * 3 + k] +
                         (double)i[2] * step[2 * 3 + k];
            double ev = NAN;
            if (eval(field, pos, &ev) != AIM_OK || !isfinite(ev)) continue;
            const double diff = ev - s, ad = fabs(diff);
            if (ad > abs_max) abs_max = ad;
            if (s != 0.0 && ad / fabs(s) > rel_max) rel_max = ad / fabs(s);
            if (i[0] == nearest[0] && i[1] == nearest[1] && i[2] == nearest[2]) {
                nu->sample[a] = s;
                nu->evaluator[a] = ev;
                nu->rel_nearest[a] = (s != 0.0) ? diff / fabs(s) : NAN;
            }
        }
        if (abs_max >= 0.0) {
            nu->abs_max[a] = abs_max;
            if (abs_max > worst_abs) worst_abs = abs_max;
            nu->evaluated = 1;
        }
        if (rel_max >= 0.0) {
            nu->rel_max[a] = rel_max;
            if (rel_max > worst_rel) { worst_rel = rel_max; nu->atom = (int32_t)a; }
        }
    }
    if (nu->evaluated) {
        nu->abs_worst = worst_abs;
        nu->rel_worst = worst_rel >= 0.0 ? worst_rel : NAN;
    }
}

/* a text that does not fit its buffer says so; it is never cut silently */
static void aim_route_mark_truncated(char *out, size_t cap)
{
    static const char mark[] = " ... (truncated)";
    if (cap > sizeof(mark)) memcpy(out + cap - sizeof(mark), mark, sizeof(mark));
}

static void aim_route_summary(
    char *out, size_t cap, const char *route, const char *blockers, const char *unmet, const aim_route_nuclear *nu,
    double grid_minus_count, double count_tolerance)
{
    char b19[1024];
    if (nu->evaluated && nu->atom >= 0) {
        const size_t a = (size_t)nu->atom;
        (void)snprintf(b19, sizeof(b19),
                       "measured at the 8 grid nodes around each nucleus, evaluator minus stored sample: up to %.3g%% of the "
                       "sample (%.3e e/bohr^3 absolute); nucleus %d, nearest node: evaluator %.6g against sample %.6g",
                       100.0 * nu->rel_worst, nu->abs_worst, (int)nu->atom, nu->evaluator[a], nu->sample[a]);
    } else if (nu->evaluated) {
        (void)snprintf(b19, sizeof(b19),
                       "measured at the 8 grid nodes around each nucleus, evaluator minus stored sample: up to %.3e e/bohr^3 "
                       "absolute (the samples are zero, no relative figure)", nu->abs_worst);
    } else {
        (void)snprintf(b19, sizeof(b19), "the mismatch of the evaluator with the stored samples at the nuclei was not "
                                         "evaluated (no nucleus with a surrounding grid node)");
    }
    char count[256] = "";
    if (isfinite(grid_minus_count) && isfinite(count_tolerance) && fabs(grid_minus_count) > count_tolerance) {
        (void)snprintf(count, sizeof(count),
                       " The integral of the stored samples differs from the producer's electron count by %+.6g e (closure "
                       "tolerance %.3g e): the grid does not represent the density it was given.", grid_minus_count,
                       count_tolerance);
    }
    const int n_out = snprintf(out, cap,
                   "EXPERIMENTAL in aim %s (route %s, blockers %s): populations and densities from this route are not "
                   "qualified.%s%s%s B19: nuclear-region density from the grid spline is unreliable (the samples are used as "
                   "B-spline coefficients, which low-pass filters the density at grid scale, and a nuclear cusp is not "
                   "representable on a uniform grid); %s. Not evaluated: the cusp and core aliasing of an all-electron "
                   "density, the interpolation error between nodes.%s",
                   AIM_VERSION_STRING, route, blockers, unmet ? " B18: the run cannot return AIM_OK; unmet criteria: " : "", unmet ? unmet : "",
                   unmet ? "." : "", b19, count);
    if (n_out < 0 || (size_t)n_out >= cap) aim_route_mark_truncated(out, cap);
}

AIM_INTERNAL int32_t aim_h5_solid_write_route(
    const char *h5_path, const char *route, const char *unmet,
    const int32_t mesh[3], const double *samples, int periodic, const double origin[3], const double step[9],
    const double inv_step[9], size_t n_atoms, const double *centers, aim_route_eval_fn eval, const void *field,
    double grid_minus_count, double count_tolerance)
{
    if (!h5_path || !*h5_path || !route || !mesh || !origin || !step || !inv_step) return AIM_ERR_ARG;
    const int b18 = unmet != NULL;
    const char *blockers = b18 ? "B18,B19" : "B19";
    aim_route_nuclear nu;
    aim_route_measure_nuclei(mesh, samples, periodic, origin, step, inv_step, n_atoms, centers, eval, field, &nu);
    char summary[4096];
    aim_route_summary(summary, sizeof(summary), route, blockers, unmet, &nu, grid_minus_count, count_tolerance);

    int32_t rc = AIM_OK;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL;
    void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1;
    int close_mol = 0;
    g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    int ok = g_aim >= 0;
    if (ok) {
        aim_h5_h5_delete_if_exists(g_aim, "route");
        hid_t g = aim_h5_h5_group_create(g_aim, "route");
        ok = g >= 0 &&
             aim_h5_h5_put_str_scalar(g, "route", route) &&
             aim_h5_h5_put_str_scalar(g, "status", "experimental") &&
             aim_h5_h5_put_str_scalar(g, "release", AIM_VERSION_STRING) &&
             aim_h5_h5_put_str_scalar(g, "blockers", blockers) &&
             aim_h5_h5_put_i32_scalar(g, "b18", b18) &&
             aim_h5_h5_put_i32_scalar(g, "b19", 1) &&
             aim_h5_h5_put_str_scalar(g, "unmet", unmet ? unmet : "") &&
             aim_h5_h5_put_str_scalar(g, "summary", summary) &&
             aim_h5_h5_put_i32_scalar(g, "nuclear_evaluated", nu.evaluated) &&
             aim_h5_h5_put_i32_scalar(g, "nuclear_atom", nu.atom) &&
             aim_h5_h5_put_f64_scalar(g, "nuclear_relative_max", nu.rel_worst) &&
             aim_h5_h5_put_f64_scalar(g, "nuclear_absolute_max", nu.abs_worst) &&
             aim_h5_h5_put_f64_scalar(g, "grid_minus_count", grid_minus_count);
        if (ok && nu.evaluated) {
            const hsize_t d1[1] = {(hsize_t)nu.n};
            ok = aim_h5_h5_put_f64_arr(g, "nuclear_sample_at_nearest_node", 1, d1, nu.sample) &&
                 aim_h5_h5_put_f64_arr(g, "nuclear_evaluator_at_nearest_node", 1, d1, nu.evaluator) &&
                 aim_h5_h5_put_f64_arr(g, "nuclear_mismatch_relative_nearest_node", 1, d1, nu.rel_nearest) &&
                 aim_h5_h5_put_f64_arr(g, "nuclear_mismatch_relative_max", 1, d1, nu.rel_max) &&
                 aim_h5_h5_put_f64_arr(g, "nuclear_mismatch_absolute_max", 1, d1, nu.abs_max);
        }
        if (g >= 0) H5Gclose(g);
        /* next to the populations: a reader of /aim/basins sees the flag without having to look for /aim/route */
        hid_t gb = aim_h5_h5_group_open_opt(g_aim, "basins");
        if (ok && gb >= 0) {
            char flag[128];
            (void)snprintf(flag, sizeof(flag), "experimental in aim %s (%s): populations are not qualified, see /aim/route",
                           AIM_VERSION_STRING, blockers);
            ok = aim_h5_h5_replace_str_scalar(gb, "route_status", flag);
        }
        if (gb >= 0) H5Gclose(gb);
    }
    if (!ok && rc == AIM_OK) rc = AIM_ERR_IO;
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    aim_route_nuclear_free(&nu);
    return rc;
}

int32_t aim_h5_read_grid_route(const char *h5_path, aim_h5_grid_route *out)
{
    if (!h5_path || !*h5_path || !out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    out->nuclear_atom = -1;
    out->nuclear_relative_max = NAN;
    out->nuclear_absolute_max = NAN;
    out->grid_minus_count = NAN;
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL;
    void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1;
    int close_mol = 0;
    int32_t open_rc = AIM_ERR_IO;
    hid_t g_aim = aim_h5_open_mol_subgroup_ro_locked(h5_path, "aim", &fid, &mol, &close_mol, &open_rc);
    int32_t rc = AIM_ERR_UNSUPPORTED;
    hid_t g = (g_aim >= 0) ? aim_h5_h5_group_open_opt(g_aim, "route") : -1;
    if (g >= 0) {
        const int ok = aim_h5_h5_get_str_scalar(g, "route", out->route, sizeof(out->route)) &&
                       aim_h5_h5_get_str_scalar(g, "status", out->status, sizeof(out->status)) &&
                       aim_h5_h5_get_str_scalar(g, "release", out->release, sizeof(out->release)) &&
                       aim_h5_h5_get_str_scalar(g, "blockers", out->blockers, sizeof(out->blockers)) &&
                       aim_h5_h5_get_str_scalar(g, "summary", out->summary, sizeof(out->summary)) &&
                       aim_h5_h5_get_i32_scalar(g, "b18", &out->b18) &&
                       aim_h5_h5_get_i32_scalar(g, "b19", &out->b19);
        if (ok) {
            (void)aim_h5_h5_get_str_scalar(g, "unmet", out->unmet, sizeof(out->unmet));
            (void)aim_h5_h5_get_i32_scalar(g, "nuclear_evaluated", &out->nuclear_evaluated);
            (void)aim_h5_h5_get_i32_scalar(g, "nuclear_atom", &out->nuclear_atom);
            (void)aim_h5_h5_get_f64_scalar(g, "nuclear_relative_max", &out->nuclear_relative_max);
            (void)aim_h5_h5_get_f64_scalar(g, "nuclear_absolute_max", &out->nuclear_absolute_max);
            (void)aim_h5_h5_get_f64_scalar(g, "grid_minus_count", &out->grid_minus_count);
            out->present = 1;
            rc = AIM_OK;
        } else {
            rc = AIM_ERR_PARSE;
        }
        H5Gclose(g);
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

static int32_t aim_solid_write_periodic_basin_report(
    const char *h5_path, const aim_periodic_basin_report *report)
{
    int32_t rc = AIM_OK;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL;
    void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1, g_basins = -1, g_periodic = -1;
    int close_mol = 0;
    g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (g_aim >= 0) g_basins = aim_h5_h5_group_open_opt(g_aim, "basins");
    if (g_basins >= 0) g_periodic = aim_h5_h5_ensure_group(g_basins, "periodic");
    int ok = g_periodic >= 0;
    if (ok) {
        const hsize_t d3[1] = {3};
        ok = aim_h5_h5_replace_str_scalar(g_periodic, "integration_method",
                                          aim_solid_integration_method_name(report->ias_mode)) &&
             aim_h5_h5_replace_str_scalar(g_periodic, "ias_mode",
                                          aim_solid_ias_mode_name(report->ias_mode)) &&
             aim_h5_h5_replace_i32_scalar(g_periodic, "research_grade", report->research_grade) &&
             aim_h5_h5_replace_i32_scalar(g_periodic, "n_voronoi_faces", report->n_voronoi_faces) &&
             aim_h5_h5_replace_i32_scalar(g_periodic, "n_mirror_locked_faces",
                                          report->n_mirror_locked_faces) &&
             aim_h5_h5_replace_i32_scalar(g_periodic, "n_polished_faces", report->n_polished_faces) &&
             aim_h5_h5_replace_f64_scalar(g_periodic, "sym_tol_bohr", report->sym_tol) &&
             aim_h5_h5_replace_f64_scalar(g_periodic, "max_ias_voronoi_deformation_bohr",
                                          report->max_ias_voronoi_deformation_bohr) &&
             aim_h5_h5_replace_str_scalar(g_periodic, "critical_point_search_scope",
                                          "sampled_periodic_multistart_not_exhaustive") &&
             aim_h5_h5_replace_str_scalar(g_periodic, "energy_status",
                                          "unsupported_density_grid_pair_density_unavailable") &&
             aim_h5_h5_replace_str_scalar(g_periodic, "status",
                                          (report->converged && report->charge_reference_available &&
                                           report->topology_search_exhaustive)
                                              ? "completed" : "completed_with_warning") &&
             aim_h5_h5_replace_i32_scalar(g_periodic, "independent_native_count_available",
                                          report->native_count_reported) &&
             aim_h5_h5_replace_i32_scalar(g_periodic, "topology_count_consistency_ok", report->topology_ok) &&
             aim_h5_h5_replace_i32_scalar(g_periodic, "topology_search_exhaustive",
                                          report->topology_search_exhaustive) &&
             aim_h5_h5_replace_i32_scalar(g_periodic, "nuclear_center_mapping_ok", report->nuclear_map_ok) &&
             aim_h5_h5_replace_i32_scalar(g_periodic, "charge_reference_available",
                                          report->charge_reference_available) &&
             aim_h5_h5_replace_i32_scalar(g_periodic, "pseudo_density", report->pseudo_density) &&
             aim_h5_h5_replace_i32_scalar(g_periodic, "field_kind_reported", report->field_kind_reported) &&
             aim_h5_h5_replace_i32_scalar(g_periodic, "paw_core_restoration_reported",
                                          report->paw_core_restoration_reported) &&
             aim_h5_h5_replace_i32_scalar(g_periodic, "paw_core_restored", report->paw_core_restored) &&
             aim_h5_h5_replace_str_scalar(g_periodic, "charge_model", report->charge_model) &&
             aim_h5_h5_replace_i32_scalar(g_periodic, "quadrature_converged", report->converged) &&
             aim_h5_h5_replace_i32_scalar(g_periodic, "population_rescaling_applied", 0) &&
             aim_h5_h5_replace_i32_arr(g_periodic, "quadrature_mesh", 1, d3, report->quadrature_mesh) &&
             aim_h5_h5_replace_i32_scalar(g_periodic, "quadrature_levels", report->quadrature_levels) &&
             aim_h5_h5_replace_i64_scalar(g_periodic, "n_samples", report->n_samples) &&
             aim_h5_h5_replace_i64_scalar(g_periodic, "n_unresolved", report->n_unresolved) &&
             aim_h5_h5_replace_i64_scalar(g_periodic, "n_unresolved_nuclei", report->n_unresolved_nuclei) &&
             aim_h5_h5_replace_i64_scalar(g_periodic, "n_unresolved_separatrix", report->n_separatrix) &&
             aim_h5_h5_replace_i64_scalar(g_periodic, "n_unresolved_step_limit", report->n_step_limit) &&
             aim_h5_h5_replace_i64_scalar(g_periodic, "n_unresolved_field_failure", report->n_field_failure) &&
             aim_h5_h5_replace_f64_scalar(g_periodic, "reference_electrons", report->native_count) &&
             aim_h5_h5_replace_f64_scalar(g_periodic, "native_grid_integral_electrons", report->grid_integral) &&
             aim_h5_h5_replace_f64_scalar(g_periodic, "quadrature_integral_electrons", report->quadrature_integral) &&
             aim_h5_h5_replace_f64_scalar(g_periodic, "raw_population_sum_electrons", report->population_sum) &&
             aim_h5_h5_replace_f64_scalar(g_periodic, "raw_closure_residual_electrons", report->closure_residual) &&
             aim_h5_h5_replace_f64_scalar(g_periodic, "grid_integral_residual_electrons", report->grid_residual) &&
             aim_h5_h5_replace_f64_scalar(g_periodic, "population_refinement_error_electrons", report->refinement_error) &&
             aim_h5_h5_replace_f64_scalar(g_periodic, "closure_tolerance_electrons", report->tolerance) &&
             aim_h5_solid_write_gsym_report(g_periodic, &report->sym);
    }
    if (!ok && rc == AIM_OK) rc = AIM_ERR_IO;
    if (g_periodic >= 0) H5Gclose(g_periodic);
    if (g_basins >= 0) H5Gclose(g_basins);
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

static int32_t aim_solid_write_degenerate_candidates(
    const char *h5_path, int32_t n_degenerate, const aim_cp *degenerate)
{
    if (!h5_path || n_degenerate < 0 || (n_degenerate > 0 && !degenerate)) return AIM_ERR_ARG;
    double *xyz = NULL, *rho = NULL;
    int32_t *rank = NULL, *signature = NULL;
    if (n_degenerate > 0) {
        size_t n = (size_t)n_degenerate;
        if (n > SIZE_MAX / (3u * sizeof(double))) return AIM_ERR_RANGE;
        xyz = (double *)malloc(n * 3u * sizeof(double));
        rho = (double *)malloc(n * sizeof(double));
        rank = (int32_t *)malloc(n * sizeof(int32_t));
        signature = (int32_t *)malloc(n * sizeof(int32_t));
        if (!xyz || !rho || !rank || !signature) {
            free(xyz); free(rho); free(rank); free(signature);
            return AIM_ERR_NOMEM;
        }
        for (int32_t k = 0; k < n_degenerate; ++k) {
            memcpy(xyz + 3u * (size_t)k, degenerate[k].xyz, 3u * sizeof(double));
            rho[k] = degenerate[k].rho;
            rank[k] = degenerate[k].rank;
            signature[k] = degenerate[k].signature;
        }
    }

    int32_t rc = AIM_OK;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL;
    void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1, g_topology = -1;
    int close_mol = 0;
    g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (g_aim >= 0) g_topology = aim_h5_h5_group_open_opt(g_aim, "topology");
    int ok = g_topology >= 0;
    if (ok) {
        const hsize_t dxyz[2] = {(hsize_t)n_degenerate, 3};
        const hsize_t d1[1] = {(hsize_t)n_degenerate};
        ok = aim_h5_h5_replace_i32_scalar(g_topology, "n_degenerate_candidate_representatives", n_degenerate) &&
             aim_h5_h5_replace_str_scalar(g_topology, "degenerate_candidate_scope",
                                          "sampled_representatives_not_certified");
        if (ok && n_degenerate > 0) {
            ok = aim_h5_h5_replace_f64_arr(g_topology, "degenerate_critical_points_xyz_bohr", 2, dxyz, xyz) &&
                 aim_h5_h5_replace_f64_arr(g_topology, "degenerate_critical_points_density", 1, d1, rho) &&
                 aim_h5_h5_replace_i32_arr(g_topology, "degenerate_critical_points_rank", 1, d1, rank) &&
                 aim_h5_h5_replace_i32_arr(g_topology, "degenerate_critical_points_signature", 1, d1, signature);
        } else if (ok) {
            aim_h5_h5_delete_if_exists(g_topology, "degenerate_critical_points_xyz_bohr");
            aim_h5_h5_delete_if_exists(g_topology, "degenerate_critical_points_density");
            aim_h5_h5_delete_if_exists(g_topology, "degenerate_critical_points_rank");
            aim_h5_h5_delete_if_exists(g_topology, "degenerate_critical_points_signature");
        }
    }
    if (!ok && rc == AIM_OK) rc = AIM_ERR_IO;
    if (g_topology >= 0) H5Gclose(g_topology);
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    free(xyz); free(rho); free(rank); free(signature);
    return rc;
}

AIM_INTERNAL int32_t aim_h5_solid_write_degenerate_candidates(
    const char *h5_path, int32_t n_degenerate, const aim_cp *degenerate)
{
    return aim_solid_write_degenerate_candidates(h5_path, n_degenerate, degenerate);
}

/* A periodic replay replaces the partition represented by /aim. Clear all
 * result groups owned by that partition before publishing its new topology;
 * otherwise a zero-attractor run (or a later write failure) can leave basins
 * and BIE from the previous density beside the new critical points. */
static int32_t aim_solid_invalidate_periodic_results(const char *h5_path)
{
    if (!h5_path || !*h5_path) return AIM_ERR_ARG;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL;
    void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1;
    int close_mol = 0;
    int32_t rc = AIM_OK;
    g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    int ok = g_aim >= 0;
    if (ok) {
        static const char *const result_groups[] = {
            "topology", "basins", "bie", "debug", "diagnostics", "selector",
            "contours", "arrays", "result_v1", "route"};
        for (size_t i = 0; ok && i < sizeof(result_groups) / sizeof(result_groups[0]); ++i) {
            aim_h5_h5_delete_if_exists(g_aim, result_groups[i]);
            ok = H5Lexists(g_aim, result_groups[i], H5P_DEFAULT) == 0;
        }
        ok = ok && aim_h5_h5_replace_i32_scalar(g_aim, "has_topology", 0) &&
             aim_h5_h5_replace_i32_scalar(g_aim, "has_basins", 0) &&
             aim_h5_h5_replace_i32_scalar(g_aim, "has_bie", 0) &&
             aim_h5_h5_replace_i32_scalar(g_aim, "has_debug", 0) &&
             aim_h5_h5_replace_i32_scalar(g_aim, "has_result_v1", 0) &&
             aim_h5_h5_replace_str_scalar(g_aim, "status", "running");
    }
    if (!ok && rc == AIM_OK) rc = AIM_ERR_IO;
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

AIM_INTERNAL int32_t aim_h5_solid_invalidate_results(const char *h5_path)
{
    return aim_solid_invalidate_periodic_results(h5_path);
}

static void aim_solid_kahan_add(double value, double *sum, double *compensation)
{
    double y = value - *compensation;
    double t = *sum + y;
    *compensation = (t - *sum) - y;
    *sum = t;
}

AIM_INTERNAL void aim_h5_solid_kahan_add(double value, double *sum, double *compensation)
{
    aim_solid_kahan_add(value, sum, compensation);
}

static int32_t aim_solid_periodic_integrate_level(
    aim_ctx *ctx, const aim_periodic_field *pf, const aim_cp *attractors,
    const aim_solid_voronoi_complex *vor, int32_t n_attractors, int32_t ias_mode,
    const int32_t mesh[3], double *population_out, double *volume_out,
    int64_t *point_count_out, aim_periodic_basin_report *report, const aim_gsym *sym)
{
    size_t n_cells = 1;
    for (int d = 0; d < 3; ++d) {
        if (mesh[d] <= 0 || (size_t)mesh[d] > SIZE_MAX / n_cells) return AIM_ERR_RANGE;
        n_cells *= (size_t)mesh[d];
    }
    if (n_cells > SIZE_MAX / 8u || n_cells * 8u > SIZE_MAX / sizeof(aim_periodic_quadrature_sample) ||
        n_cells * 8u > (size_t)INT64_MAX || n_cells * 8u > (size_t)INT64_MAX / sizeof(aim_periodic_quadrature_sample))
        return AIM_ERR_RANGE;
    const size_t n_samples = n_cells * 8u;
    aim_periodic_quadrature_sample *samples =
        (aim_periodic_quadrature_sample *)malloc(n_samples * sizeof(*samples));
    double *n_comp = (double *)calloc((size_t)n_attractors, sizeof(double));
    double *v_comp = (double *)calloc((size_t)n_attractors, sizeof(double));
    if (!samples || !n_comp || !v_comp) {
        free(samples); free(n_comp); free(v_comp);
        return AIM_ERR_NOMEM;
    }
    aim_periodic_quadrature_job job = {pf, attractors, vor, n_attractors, ias_mode,
                                       {mesh[0], mesh[1], mesh[2]}, samples, NULL, NULL, NULL};
    /* With a group, the samples that are images of others are not classified: one ascent per orbit */
    int64_t *rep = NULL;
    uint8_t *opx = NULL;
    int64_t n_reps = (int64_t)n_samples;
    if (sym) {
        rep = (int64_t *)malloc(n_samples * sizeof(int64_t));
        opx = (uint8_t *)malloc(n_samples);
        int32_t n_q = 1;
        if (!rep || !opx ||
            aim_gsym_sample_orbits(ctx, sym, mesh, rep, opx, &n_reps, &n_q) != AIM_OK || n_q <= 1) {
            free(rep); free(opx);
            rep = NULL; opx = NULL;
            n_reps = (int64_t)n_samples;
        } else {
            job.sym = sym; job.rep = rep; job.opx = opx;
            report->sym.n_quad = n_q;
        }
    }
    aim_parallel_for(ctx, (aim_int)n_samples, aim_solid_periodic_quadrature_worker, &job);
    if (job.rep) aim_parallel_for(ctx, (aim_int)n_samples, aim_solid_periodic_image_worker, &job);
    free(rep); free(opx);
    report->sym.samples_total += (int64_t)n_samples;
    report->sym.samples_classified += n_reps;
    memset(population_out, 0, (size_t)n_attractors * sizeof(double));
    memset(volume_out, 0, (size_t)n_attractors * sizeof(double));
    memset(point_count_out, 0, (size_t)n_attractors * sizeof(int64_t));
    double sum_total = 0.0, total_comp = 0.0, sum_population = 0.0, population_comp = 0.0;
    double sum_volume = 0.0, volume_comp = 0.0;
    int64_t unresolved = 0, separatrix = 0, step_limit = 0, field_failure = 0;
    const double dV_cell = pf->vol / (double)n_cells;
    for (size_t p = 0; p < n_samples; ++p) {
        const aim_periodic_quadrature_sample *sample = &samples[p];
        if (!isfinite(sample->rho)) {
            ++unresolved;
            ++field_failure;
            continue;
        }
        const double w_pt = dV_cell * sample->w;
        aim_solid_kahan_add(w_pt * sample->rho, &sum_total, &total_comp);
        if (sample->owner >= 0 && sample->owner < n_attractors &&
            sample->status == AIM_PERIODIC_OWNER_OK) {
            const int32_t owner = sample->owner;
            aim_solid_kahan_add(w_pt * sample->rho, &population_out[owner], &n_comp[owner]);
            aim_solid_kahan_add(w_pt, &volume_out[owner], &v_comp[owner]);
            ++point_count_out[owner];
        } else {
            ++unresolved;
            if (sample->status == AIM_PERIODIC_OWNER_SEPARATRIX) ++separatrix;
            else if (sample->status == AIM_PERIODIC_OWNER_STEP_LIMIT) ++step_limit;
            else ++field_failure;
        }
    }
    for (int32_t b = 0; b < n_attractors; ++b)
        aim_solid_kahan_add(population_out[b], &sum_population, &population_comp);
    for (int32_t b = 0; b < n_attractors; ++b)
        aim_solid_kahan_add(volume_out[b], &sum_volume, &volume_comp);
    report->n_samples = (int64_t)n_samples;
    report->n_unresolved = unresolved;
    report->n_separatrix = separatrix;
    report->n_step_limit = step_limit;
    report->n_field_failure = field_failure;
    report->quadrature_integral = sum_total;
    report->population_sum = sum_population;
    if (unresolved == 0 && fabs(sum_volume - pf->vol) > 64.0 * DBL_EPSILON * fmax(1.0, pf->vol)) {
        report->n_unresolved = 1;
        report->n_field_failure = 1;
    }
    free(samples); free(n_comp); free(v_comp);
    return AIM_OK;
}

static int32_t aim_solid_try_cp_seed(
    const aim_periodic_field *pf, const aim_density_source *source, const double seed[3],
    aim_cp *cps, int32_t *n_cps_io, int32_t max_cps,
    aim_cp *degenerate, int32_t *n_deg_io, int32_t max_deg,
    aim_cp_search_report *rep)
{
    aim_cp cand;
    ++rep->n_seeds;
    int found = aim_solid_newton_cp(pf, seed, &cand);
    if (found == 0) {
        ++rep->n_unconverged;
        return AIM_OK;
    }
    if (cand.type == AIM_CP_DEGENERATE) {
        for (int32_t k = 0; k < *n_deg_io; ++k) {
            if (aim_solid_torus_dist(pf, degenerate[k].xyz, cand.xyz) < 1e-3) return AIM_OK;
        }
        if (*n_deg_io >= max_deg) rep->status_flags |= AIM_CPS_TRUNCATED;
        else degenerate[(*n_deg_io)++] = cand;
        return AIM_OK;
    }
    for (int32_t k = 0; k < *n_cps_io; ++k) {
        if (cps[k].type == cand.type &&
            aim_solid_torus_dist(pf, cps[k].xyz, cand.xyz) < 1e-3) {
            return AIM_OK;
        }
    }
    if (*n_cps_io >= max_cps) {
        rep->status_flags |= AIM_CPS_TRUNCATED;
        return AIM_OK;
    }
    aim_cp refined;
    int32_t refine_rc = aim_cps_refine_certify_source(source, cand.xyz, 1e-4, &refined);
    if (refine_rc != AIM_OK && refine_rc != AIM_ERR_CONVERGE) return refine_rc;
    if (refine_rc == AIM_OK || refined.rank < 3 || refined.type == AIM_CP_DEGENERATE) {
        aim_solid_wrap_cart(pf, refined.xyz, refined.xyz);
        cand = refined;
    } else {
        cand.local_test_passed = 0;
        cand.krawczyk_radius = -1.0;
    }
    if (cand.type == AIM_CP_DEGENERATE || cand.rank < 3) {
        for (int32_t k = 0; k < *n_deg_io; ++k) {
            if (aim_solid_torus_dist(pf, degenerate[k].xyz, cand.xyz) < 1e-3) return AIM_OK;
        }
        if (*n_deg_io >= max_deg) rep->status_flags |= AIM_CPS_TRUNCATED;
        else degenerate[(*n_deg_io)++] = cand;
        return AIM_OK;
    }
    /* Refinement can move a candidate across the periodic seam or change its Hessian
     * classification; deduplicate again against refined representatives. */
    for (int32_t k = 0; k < *n_cps_io; ++k) {
        if (cps[k].type == cand.type && cps[k].rank == cand.rank &&
            cps[k].signature == cand.signature &&
            aim_solid_torus_dist(pf, cps[k].xyz, cand.xyz) < 1e-3) {
            return AIM_OK;
        }
    }
    cps[(*n_cps_io)++] = cand;
    return AIM_OK;
}

/* One seed of the critical-point search. With a group, a seed that is the image of one already searched is skipped
 * (the search from it would find the images of what the first one found), and the critical points that a seed finds are
 * completed to their orbits; each image is checked to be a critical point of the field (its gradient vanishes and its
 * density is that of the original), and a failure is reported to the caller, which then searches without the group. */
typedef struct aim_solid_seed_ctx {
    const aim_periodic_field *pf;
    const aim_density_source *source;
    aim_gsym *sym;
    aim_gsym_report *grep;
    aim_cp *cps;
    int32_t *n_cps;
    int32_t max_cps;
    aim_cp *degenerate;
    int32_t *n_deg;
    int32_t max_deg;
    aim_cp_search_report *rep;
} aim_solid_seed_ctx;

static int32_t aim_solid_unfold(aim_solid_seed_ctx *sc, int32_t c0, int32_t d0)
{
    const aim_periodic_field *pf = sc->pf;
    const int32_t n_ops = aim_gsym_n_ops(sc->sym);
    const double rho_tol = 100.0 * sc->grep->state_tol * fmax(1.0, pf->max_rho);
    const double grad_tol = 1e-6 * fmax(1.0, pf->max_rho);
    const int32_t n_new = *sc->n_cps, n_dnew = *sc->n_deg;
    for (int32_t op = 1; op < n_ops; ++op) {
        for (int32_t k = c0; k < n_new; ++k) {
            aim_cp img = sc->cps[k];
            aim_gsym_apply(sc->sym, op, sc->cps[k].xyz, img.xyz);
            int present = 0;
            for (int32_t m = 0; m < *sc->n_cps && !present; ++m) {
                present = (sc->cps[m].type == img.type && aim_solid_torus_dist(pf, sc->cps[m].xyz, img.xyz) < 1e-3);
            }
            if (present) continue;
            double rho = 0.0, g[3] = {0.0, 0.0, 0.0};
            if (aim_periodic_field_eval_point(pf, img.xyz, 1, &rho, g, NULL) != AIM_OK ||
                fabs(rho - sc->cps[k].rho) > rho_tol || hypot(hypot(g[0], g[1]), g[2]) > grad_tol) {
                sc->grep->verified = 0;
                return AIM_OK;
            }
            if (*sc->n_cps >= sc->max_cps) { sc->rep->status_flags |= AIM_CPS_TRUNCATED; return AIM_OK; }
            img.rho = rho;
            sc->cps[(*sc->n_cps)++] = img;
        }
        for (int32_t k = d0; k < n_dnew; ++k) {
            aim_cp img = sc->degenerate[k];
            aim_gsym_apply(sc->sym, op, sc->degenerate[k].xyz, img.xyz);
            int present = 0;
            for (int32_t m = 0; m < *sc->n_deg && !present; ++m) {
                present = (aim_solid_torus_dist(pf, sc->degenerate[m].xyz, img.xyz) < 1e-3);
            }
            if (present) continue;
            if (*sc->n_deg >= sc->max_deg) { sc->rep->status_flags |= AIM_CPS_TRUNCATED; return AIM_OK; }
            sc->degenerate[(*sc->n_deg)++] = img;
        }
    }
    return AIM_OK;
}

static int32_t aim_solid_seed(aim_solid_seed_ctx *sc, const double seed[3])
{
    ++sc->grep->seeds_visited;
    if (sc->sym && aim_gsym_seed_visit(sc->sym, seed)) return AIM_OK;
    ++sc->grep->seeds_run;
    const int32_t c0 = *sc->n_cps, d0 = *sc->n_deg;
    int32_t rc = aim_solid_try_cp_seed(sc->pf, sc->source, seed, sc->cps, sc->n_cps, sc->max_cps, sc->degenerate,
                                       sc->n_deg, sc->max_deg, sc->rep);
    if (rc != AIM_OK || !sc->sym) return rc;
    if (*sc->n_cps > c0 || *sc->n_deg > d0) {
        rc = aim_solid_unfold(sc, c0, d0);
    }
    return rc;
}

/* The four stages of seeds: the nuclei with a few displacements, points between pairs of nuclei, Wyckoff-like fractions
 * of the cell, and a stratified scan of three shifted meshes. */
static int32_t aim_solid_cp_search(
    const aim_periodic_field *pfp, const aim_density_source *source, aim_gsym *sym, aim_gsym_report *grep,
    aim_cp *cps, int32_t *n_cps, int32_t max_cps, aim_cp *degenerate, int32_t *n_deg, int32_t max_deg,
    aim_cp_search_report *rep, int32_t seed_cap)
{
    const aim_periodic_field pf = *pfp;
    aim_solid_seed_ctx sc = {pfp, source, sym, grep, cps, n_cps, max_cps, degenerate, n_deg, max_deg, rep};
    grep->seeds_visited = 0;
    grep->seeds_run = 0;
    if (sym) grep->verified = 1;
    int32_t seed_rc = AIM_OK;

    /* Stage 1: Nuclear centers & near-core axial displacements */
    for (size_t a = 0; a < pf.n_atoms && seed_rc == AIM_OK; ++a) {
        const double *ca = pf.centers + 3u * a;
        static const double nuc_offs[7][3] = {
            {0.0, 0.0, 0.0}, {0.05, 0.0, 0.0}, {-0.05, 0.0, 0.0},
            {0.0, 0.05, 0.0}, {0.0, -0.05, 0.0}, {0.0, 0.0, 0.05}, {0.0, 0.0, -0.05}
        };
        for (int k = 0; k < 7 && seed_rc == AIM_OK; ++k) {
            double s3[3] = {ca[0] + nuc_offs[k][0], ca[1] + nuc_offs[k][1], ca[2] + nuc_offs[k][2]};
            seed_rc = aim_solid_seed(&sc, s3);
        }
    }

    /* Stage 2: Nearest-image pairwise interatomic bond/saddle quartiles */
    size_t n_pair_atoms = pf.n_atoms < 128 ? pf.n_atoms : 128;
    for (size_t a = 0; a < n_pair_atoms && seed_rc == AIM_OK; ++a) {
        const double *ca = pf.centers + 3u * a;
        for (size_t b = a; b < n_pair_atoms && seed_rc == AIM_OK; ++b) {
            const double *cb = pf.centers + 3u * b;
            for (int n0 = -1; n0 <= 1 && seed_rc == AIM_OK; ++n0) {
                for (int n1 = -1; n1 <= 1 && seed_rc == AIM_OK; ++n1) {
                    for (int n2 = -1; n2 <= 1 && seed_rc == AIM_OK; ++n2) {
                        if (a == b && !n0 && !n1 && !n2) continue;
                        double d[3] = {
                            (cb[0] + (double)n0 * pf.lat[0] + (double)n1 * pf.lat[3] + (double)n2 * pf.lat[6]) - ca[0],
                            (cb[1] + (double)n0 * pf.lat[1] + (double)n1 * pf.lat[4] + (double)n2 * pf.lat[7]) - ca[1],
                            (cb[2] + (double)n0 * pf.lat[2] + (double)n1 * pf.lat[5] + (double)n2 * pf.lat[8]) - ca[2]
                        };
                        double dist = hypot(hypot(d[0], d[1]), d[2]);
                        if (dist > 0.2 && dist <= 12.0) {
                            static const double ts[3] = {0.25, 0.50, 0.75};
                            for (int it = 0; it < 3 && seed_rc == AIM_OK; ++it) {
                                double s3[3] = {
                                    ca[0] + ts[it] * d[0],
                                    ca[1] + ts[it] * d[1],
                                    ca[2] + ts[it] * d[2]
                                };
                                seed_rc = aim_solid_seed(&sc, s3);
                            }
                        }
                    }
                }
            }
        }
    }

    /* Stage 3: High-symmetry Wyckoff 4x4x4 & trigonal/diamond fractional seeds */
    for (int f0 = 0; f0 < 4 && seed_rc == AIM_OK; ++f0) {
        for (int f1 = 0; f1 < 4 && seed_rc == AIM_OK; ++f1) {
            for (int f2 = 0; f2 < 4 && seed_rc == AIM_OK; ++f2) {
                double u0 = 0.25 * (double)f0, u1 = 0.25 * (double)f1, u2 = 0.25 * (double)f2;
                double s3[3] = {
                    u0 * pf.lat[0] + u1 * pf.lat[3] + u2 * pf.lat[6],
                    u0 * pf.lat[1] + u1 * pf.lat[4] + u2 * pf.lat[7],
                    u0 * pf.lat[2] + u1 * pf.lat[5] + u2 * pf.lat[8]
                };
                seed_rc = aim_solid_seed(&sc, s3);
            }
        }
    }
    static const double wyckoff_extra[8][3] = {
        {1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0}, {2.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0},
        {1.0 / 3.0, 2.0 / 3.0, 0.0},       {2.0 / 3.0, 1.0 / 3.0, 0.0},
        {1.0 / 3.0, 2.0 / 3.0, 0.5},       {2.0 / 3.0, 1.0 / 3.0, 0.5},
        {0.375,     0.375,     0.375},     {0.625,     0.625,     0.625}
    };
    for (int kw = 0; kw < 8 && seed_rc == AIM_OK; ++kw) {
        double s3[3];
        for (int j = 0; j < 3; ++j)
            s3[j] = wyckoff_extra[kw][0] * pf.lat[j] +
                    wyckoff_extra[kw][1] * pf.lat[3 + j] +
                    wyckoff_extra[kw][2] * pf.lat[6 + j];
        seed_rc = aim_solid_seed(&sc, s3);
    }

    /* Stage 4: Stratified 3-pass scan over the native cell */
    int32_t seed_mesh[3];
    for (int d = 0; d < 3; ++d) seed_mesh[d] = pf.mesh[d] < seed_cap ? pf.mesh[d] : seed_cap;
    static const double offsets[3] = {0.0, 0.5, 0.23};
    for (int pass = 0; pass < 3 && seed_rc == AIM_OK; ++pass) {
        for (int32_t i0 = 0; i0 < seed_mesh[0] && seed_rc == AIM_OK; ++i0) {
            double f0 = ((double)i0 + offsets[pass]) / (double)seed_mesh[0];
            for (int32_t i1 = 0; i1 < seed_mesh[1] && seed_rc == AIM_OK; ++i1) {
                double f1 = ((double)i1 + offsets[pass]) / (double)seed_mesh[1];
                for (int32_t i2 = 0; i2 < seed_mesh[2] && seed_rc == AIM_OK; ++i2) {
                    double f2 = ((double)i2 + offsets[pass]) / (double)seed_mesh[2];
                    double seed[3];
                    for (int j = 0; j < 3; ++j)
                        seed[j] = f0 * pf.lat[3 * 0 + j] + f1 * pf.lat[3 * 1 + j] + f2 * pf.lat[3 * 2 + j];
                    seed_rc = aim_solid_seed(&sc, seed);
                }
            }
        }
    }
    return seed_rc;
}

/* B18: the criteria of this run that stand between it and AIM_OK, each with its value and its limit. The first one is the same for
 * every input: the critical-point search is a sampled multistart, nothing certifies that it found every critical point
 * (n - b + r - c = 0 is necessary, not sufficient), and the run sets the flag to 0 and nowhere to 1. */
static const char *const aim_solid_b18_first =
    "topology_search_exhaustive = 0, fixed in this release (the critical-point search is a sampled multistart and nothing "
    "certifies that it found every critical point)";

static void aim_solid_b18_unmet(
    const aim_periodic_basin_report *r, int32_t n_basins, int all_basins_sampled, int32_t cp_flags, int32_t euler,
    char *out, size_t cap)
{
    aim_h5_sbuf sb = {0};
    aim_h5_sbuf_printf(&sb, "%s", aim_solid_b18_first);
    if (!r->topology_ok)
        aim_h5_sbuf_printf(&sb, "; topology_consistent = 0 (cp status flags 0x%x, n-b+r-c = %d against 0)",
                           (unsigned)cp_flags, (int)euler);
    if (!r->nuclear_map_ok)
        aim_h5_sbuf_printf(&sb, "; nuclear_center_mapping = 0 (%lld nuclei without an attractor)",
                           (long long)r->n_unresolved_nuclei);
    if (r->native_count_reported != 1)
        aim_h5_sbuf_printf(&sb, "; reference_electron_count = not reported by the producer");
    if (r->n_unresolved != 0)
        aim_h5_sbuf_printf(&sb, "; unresolved_samples = %lld (separatrix %lld, step limit %lld, field failure %lld)",
                           (long long)r->n_unresolved, (long long)r->n_separatrix, (long long)r->n_step_limit,
                           (long long)r->n_field_failure);
    if (!all_basins_sampled) aim_h5_sbuf_printf(&sb, "; all_basins_sampled = 0");
    const double per_basin = r->tolerance / (double)(n_basins > 0 ? n_basins : 1);
    if (!isfinite(r->refinement_error)) {
        aim_h5_sbuf_printf(&sb, "; quadrature_refinement = no second level (%d level on a %d x %d x %d mesh)",
                           (int)r->quadrature_levels, (int)r->quadrature_mesh[0], (int)r->quadrature_mesh[1],
                           (int)r->quadrature_mesh[2]);
    } else if (!(r->refinement_error <= per_basin)) {
        aim_h5_sbuf_printf(&sb, "; quadrature_refinement = %.3e e against %.3e e (tolerance / basins; finest mesh "
                                "%d x %d x %d, at most min(grid, 64) per axis)",
                           r->refinement_error, per_basin, (int)r->quadrature_mesh[0], (int)r->quadrature_mesh[1],
                           (int)r->quadrature_mesh[2]);
    }
    if (!(fabs(r->grid_residual) <= r->tolerance))
        aim_h5_sbuf_printf(&sb, "; grid_integral_residual = %.3e e against %.3e e", r->grid_residual, r->tolerance);
    if (!(fabs(r->closure_residual) <= r->tolerance)) {
        if (isfinite(r->closure_residual))
            aim_h5_sbuf_printf(&sb, "; closure_residual = %.3e e against %.3e e", r->closure_residual, r->tolerance);
        else
            aim_h5_sbuf_printf(&sb, "; closure_residual = unavailable (no reference electron count)");
    }
    if (!r->charge_reference_available)
        aim_h5_sbuf_printf(&sb, "; charge_reference_available = 0 (charge model %s)", r->charge_model);
    const int n_out = snprintf(out, cap, "%s", sb.data ? sb.data : aim_solid_b18_first);
    if (n_out < 0 || (size_t)n_out >= cap) aim_route_mark_truncated(out, cap);
    aim_h5_sbuf_free(&sb);
}

static int32_t aim_solid_route_eval(const void *field, const double xyz[3], double *rho)
{
    return aim_periodic_field_eval_point((const aim_periodic_field *)field, xyz, 0, rho, NULL, NULL);
}

/* The route record of the periodic cell: node (i0, i1, i2) sits at i0 a0 / n0 + i1 a1 / n1 + i2 a2 / n2. */
static int32_t aim_solid_write_periodic_route(
    const char *h5_path, const aim_periodic_field *pf, const char *unmet, double count_tolerance)
{
    double step[9], inv_step[9];
    const double origin[3] = {0.0, 0.0, 0.0};
    for (int d = 0; d < 3; ++d) {
        for (int j = 0; j < 3; ++j) {
            step[d * 3 + j] = pf->lat[d * 3 + j] / (double)pf->mesh[d];
            inv_step[j * 3 + d] = pf->inv_lat[j * 3 + d] * (double)pf->mesh[d];
        }
    }
    const double grid_minus_count = pf->nelec_source_reported ? pf->grid_integral - pf->nelec : NAN;
    return aim_h5_solid_write_route(h5_path, "periodic_scalar", unmet, pf->mesh, pf->rho, 1, origin, step, inv_step,
                                    pf->n_atoms, pf->centers, aim_solid_route_eval, pf, grid_minus_count,
                                    count_tolerance);
}

AIM_INTERNAL int32_t aim_h5_run_periodic_project(
    aim_ctx *ctx, const char *h5_path, int32_t *n_cps_out, int32_t *n_atoms_out)
{
    aim_periodic_field pf;
    int32_t rc = aim_solid_load_periodic_field(h5_path, &pf);
    if (rc != AIM_OK) return rc;
    aim_density_source source = {0};
    source.eval = aim_solid_density_jet;
    source.user = &pf;

    int32_t ias_mode = (int32_t)aim_ctx_param_i64_or(
        ctx, "crystal.ias_mode", AIM_CRYSTAL_IAS_VORONOI_POLISH);
    if (ias_mode < AIM_CRYSTAL_IAS_VORONOI_POLISH || ias_mode > AIM_CRYSTAL_IAS_OWNER_GRID)
        ias_mode = AIM_CRYSTAL_IAS_VORONOI_POLISH;
    double sym_tol = aim_ctx_param_f64_or(ctx, "crystal.sym_tol", 1e-6);
    if (!(sym_tol > 0.0) || !isfinite(sym_tol)) sym_tol = 1e-6;

    if (ctx) {
        aim_ctx_set_progress_phase(ctx, 1, 2);
        aim_report_progress(ctx, "topology", 0.0, 0, 1, "periodic T^3 critical points");
    }

    const int32_t max_cps = 4096;
    const int32_t max_degenerate_samples = 256;
    aim_cp *cps = (aim_cp *)calloc((size_t)max_cps, sizeof(aim_cp));
    aim_cp *degenerate = (aim_cp *)calloc((size_t)max_cps, sizeof(aim_cp));
    if (!cps || !degenerate) {
        free(cps); free(degenerate); aim_periodic_field_free(&pf);
        return AIM_ERR_NOMEM;
    }
    int32_t n_cps = 0, n_degenerate = 0;
    aim_cp_search_report rep = {0};
    int32_t seed_rc = AIM_OK;

    /* The symmetry of the grid (aim_grid_sym.c): the space group of the nuclei, cut to the operations that map the data
     * grid onto itself and leave the density array invariant. --symmetry report and off, and --c1, search and integrate
     * the whole cell. */
    aim_gsym_report sym_rep;
    memset(&sym_rep, 0, sizeof(sym_rep));
    aim_gsym *sym = NULL;
    {
        aim_gsym_field gf;
        memset(&gf, 0, sizeof(gf));
        gf.periodic = 1;
        memcpy(gf.mesh, pf.mesh, sizeof(gf.mesh));
        gf.rho = pf.rho;
        memcpy(gf.span, pf.lat, sizeof(gf.span));
        gf.max_rho = pf.max_rho;
        gf.n_atoms = (int32_t)pf.n_atoms;
        gf.atom_xyz = pf.centers;
        gf.atom_charge = pf.nuclear_charges;
        sym = aim_gsym_create(ctx, &gf, &sym_rep);
    }

    int32_t seed_cap = 24;
    if (ctx && aim_ctx_param_is_set_key(ctx, "cp.grid_n")) {
        int64_t gn = aim_ctx_param_i64_or(ctx, "cp.grid_n", 24);
        if (gn >= 4 && gn <= 64) seed_cap = (int32_t)gn;
    }
    seed_rc = aim_solid_cp_search(&pf, &source, sym, &sym_rep, cps, &n_cps, max_cps, degenerate, &n_degenerate,
                                  max_degenerate_samples, &rep, seed_cap);
    if (seed_rc == AIM_OK && sym && sym_rep.verified == 0) {
        /* an image of a critical point was not one: the group does not hold for this density; search again without it */
        snprintf(sym_rep.note, sizeof(sym_rep.note),
                 "the images of the critical points found from representative seeds were not critical points: the "
                 "group was dropped and the cell searched and integrated whole");
        aim_gsym_destroy(sym);
        sym = NULL;
        sym_rep.n_state = 1;
        sym_rep.n_used = 1;
        sym_rep.n_sites = 1;
        sym_rep.n_quad = 1;
        n_cps = 0;
        n_degenerate = 0;
        memset(&rep, 0, sizeof(rep));
        memset(cps, 0, (size_t)max_cps * sizeof(aim_cp));
        memset(degenerate, 0, (size_t)max_cps * sizeof(aim_cp));
        seed_rc = aim_solid_cp_search(&pf, &source, NULL, &sym_rep, cps, &n_cps, max_cps, degenerate, &n_degenerate,
                                      max_degenerate_samples, &rep, seed_cap);
    }
    if (seed_rc != AIM_OK) {
        aim_gsym_destroy(sym);
        free(cps); free(degenerate); aim_periodic_field_free(&pf);
        return seed_rc;
    }

    rep.rounds = 3;
    rep.n_degenerate = n_degenerate;
    rep.n_found = n_cps;
    rep.n_written = n_cps;
    for (int32_t k = 0; k < n_cps; ++k) {
        if (!cps[k].local_test_passed) ++rep.n_local_test_failed;
        if (cps[k].type == AIM_CP_ATTRACTOR) rep.counts_nbrc[0]++;
        else if (cps[k].type == AIM_CP_BOND) rep.counts_nbrc[1]++;
        else if (cps[k].type == AIM_CP_RING) rep.counts_nbrc[2]++;
        else rep.counts_nbrc[3]++;
    }
    rep.euler = rep.counts_nbrc[0] - rep.counts_nbrc[1] + rep.counts_nbrc[2] - rep.counts_nbrc[3];
    if (rep.n_local_test_failed > 0) rep.status_flags |= AIM_CPS_LOCAL_TEST_FAILED;
    if (rep.n_degenerate > 0) rep.status_flags |= AIM_CPS_DEGENERATE_POINTS;
    if (rep.euler != 0) rep.status_flags |= AIM_CPS_PH_MISMATCH;

    if (ctx) {
        aim_report_progress(ctx, "topology", 1.0, 1, 1, "periodic T^3 topology done");
        aim_ctx_set_progress_phase(ctx, 2, 2);
        aim_report_progress(ctx, "basins", 0.0, 0, 1, "integrating periodic T^3 basins");
    }

    int32_t n_att = rep.counts_nbrc[0];
    if (n_att == 0) {
        rc = aim_solid_invalidate_periodic_results(h5_path);
        if (rc == AIM_OK) rc = aim_h5_write_topology(h5_path, n_cps, cps, &rep);
        if (rc == AIM_OK)
            rc = aim_solid_write_degenerate_candidates(h5_path, n_degenerate, degenerate);
        if (rc == AIM_OK) {
            aim_h5_io_lock();
            H5E_auto2_t old_func = NULL; void *old_client = NULL;
            aim_h5_silence_h5_errors_begin(&old_func, &old_client);
            hid_t fid = -1, mol = -1, g_aim = -1; int close_mol = 0; int32_t wrc = AIM_OK;
            g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &wrc);
            if (g_aim < 0) rc = wrc;
            else if (!aim_h5_h5_replace_str_scalar(g_aim, "status", "completed_with_warning")) rc = AIM_ERR_IO;
            aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
            aim_h5_silence_h5_errors_end(old_func, old_client);
            aim_h5_io_unlock();
        }
        if (rc == AIM_OK) {
            /* no basin was integrated: B18 says why there is no AIM_OK, B19 still applies to the field */
            char unmet[1536];
            (void)snprintf(unmet, sizeof(unmet),
                           "%s; attractors = 0 (the search found no maximum: n-b+r-c = %d, cp status flags 0x%x, %d degenerate "
                           "candidates), so no basin was integrated",
                           aim_solid_b18_first, (int)rep.euler, (unsigned)rep.status_flags, (int)rep.n_degenerate);
            rc = aim_solid_write_periodic_route(h5_path, &pf, unmet, fmax(5e-3, 2e-4 * fmax(0.0, pf.nelec)));
        }
        if (n_cps_out) *n_cps_out = n_cps;
        if (n_atoms_out) *n_atoms_out = 0;
        free(cps); free(degenerate);
        aim_periodic_field_free(&pf);
        aim_gsym_destroy(sym);
        return rc != AIM_OK ? rc : AIM_ERR_CONVERGE;
    }
    int32_t n_bas = n_att;
    aim_cp *atts = (aim_cp *)calloc((size_t)n_bas, sizeof(aim_cp));
    aim_atom_result *atoms = (aim_atom_result *)calloc((size_t)n_bas, sizeof(aim_atom_result));
    aim_basin_error *errs = (aim_basin_error *)calloc((size_t)n_bas, sizeof(aim_basin_error));
    if (!atts || !atoms || !errs) {
        free(atts); free(atoms); free(errs); free(cps); free(degenerate);
        aim_periodic_field_free(&pf);
        aim_gsym_destroy(sym);
        return AIM_ERR_NOMEM;
    }
    if (n_att > 0) {
        int32_t idx = 0;
        for (int32_t k = 0; k < n_cps; ++k) {
            if (cps[k].type == AIM_CP_ATTRACTOR) atts[idx++] = cps[k];
        }
    }
    /* the attractors must form complete orbits under the operations that the quadrature uses: those that do not take the
     * attractors onto attractors (a critical point that the dedupe merged differently, a lattice that the grid does not
     * share) are left out */
    if (sym && n_bas > 0) {
        double *axyz = (double *)malloc((size_t)n_bas * 3u * sizeof(double));
        if (axyz) {
            for (int32_t b = 0; b < n_bas; ++b) memcpy(axyz + 3 * b, atts[b].xyz, 3u * sizeof(double));
            sym_rep.n_sites = aim_gsym_set_sites(sym, n_bas, axyz, 1e-4);
            free(axyz);
        } else {
            sym_rep.n_sites = 1;
        }
        if (sym_rep.n_sites < sym_rep.n_state) {
            snprintf(sym_rep.note + strlen(sym_rep.note), sizeof(sym_rep.note) - strlen(sym_rep.note),
                     "%s%d of %d operations take the attractors onto attractors and only those are used in the quadrature",
                     sym_rep.note[0] ? "; " : "", (int)sym_rep.n_sites, (int)sym_rep.n_state);
        }
    }
    for (int32_t b = 0; b < n_bas; ++b) {
        atoms[b].atom_index = b;
        atoms[b].nuclear_charge = pf.n_atoms ? 0.0 : NAN;
        atoms[b].reserved_energy = NAN;
        errs[b].radial_error_N = NAN;
        errs[b].radial_error_L = NAN;
        errs[b].n_unconverged_panels = 0;
        memcpy(atoms[b].center, atts[b].xyz, 3u * sizeof(double));
        atoms[b].dipole[0] = NAN; atoms[b].dipole[1] = NAN; atoms[b].dipole[2] = NAN;
        atoms[b].G = NAN; atoms[b].K = NAN; atoms[b].L = NAN;
        atoms[b].V_BIE = NAN; atoms[b].E_BIE = NAN;
        atoms[b].dV_surf = NAN; atoms[b].lambda_loc = NAN;
    }

    aim_periodic_basin_report basin_report = {0};
    basin_report.native_count_reported = pf.nelec_source_reported;
    basin_report.native_count = pf.nelec_source_reported ? pf.nelec : NAN;
    basin_report.grid_integral = pf.grid_integral;
    basin_report.tolerance = fmax(5e-3, 2e-4 * fmax(0.0, pf.nelec));
    basin_report.topology_ok = (rep.status_flags == 0 && rep.euler == 0 && n_cps > 0);
    basin_report.topology_search_exhaustive = 0;
    basin_report.pseudo_density = pf.pseudo_density;
    basin_report.field_kind_reported = pf.field_kind_reported;
    basin_report.paw_core_restoration_reported = pf.paw_core_restoration_reported;
    basin_report.paw_core_restored = pf.paw_core_restored;
    basin_report.ias_mode = ias_mode;
    basin_report.sym_tol = sym_tol;
    basin_report.sym = sym_rep;
    (void)snprintf(basin_report.charge_model, sizeof(basin_report.charge_model), "%s",
                   pf.charge_model[0] ? pf.charge_model : "unavailable_geometry_nuclei");

    int nuclear_map_ok = 1;
    for (size_t a = 0; a < pf.n_atoms; ++a) {
        int32_t owner_status = AIM_PERIODIC_OWNER_OK;
        int32_t owner = aim_solid_basin_owner(&pf, atts, n_bas, pf.centers + 3u * a, &owner_status);
        if (owner >= 0 && pf.charge_reference_available)
            atoms[owner].nuclear_charge += pf.basin_charge_references[a];
        else {
            if (owner < 0) {
                nuclear_map_ok = 0;
                ++basin_report.n_unresolved_nuclei;
            }
        }
    }
    basin_report.charge_reference_available = pf.charge_reference_available && nuclear_map_ok;
    if (!basin_report.charge_reference_available)
        for (int32_t b = 0; b < n_bas; ++b) atoms[b].nuclear_charge = NAN;
    basin_report.nuclear_map_ok = nuclear_map_ok;

    aim_solid_voronoi_complex vor;
    rc = aim_solid_voronoi_build(&pf, atts, atoms, n_bas, ias_mode, sym_tol, &vor, sym);
    if (rc != AIM_OK) {
        free(atts); free(atoms); free(errs); free(cps); free(degenerate);
        aim_periodic_field_free(&pf);
        aim_gsym_destroy(sym);
        return rc;
    }
    basin_report.n_voronoi_faces = vor.total_faces;
    basin_report.n_mirror_locked_faces = vor.n_mirror_locked_faces;
    basin_report.n_polished_faces = vor.n_polished_faces;
    basin_report.max_ias_voronoi_deformation_bohr = vor.max_deformation_bohr;

    double *current_population = (double *)calloc((size_t)n_bas, sizeof(double));
    double *current_volume = (double *)calloc((size_t)n_bas, sizeof(double));
    double *previous_population = (double *)calloc((size_t)n_bas, sizeof(double));
    int64_t *current_points = (int64_t *)calloc((size_t)n_bas, sizeof(int64_t));
    if (!current_population || !current_volume || !previous_population || !current_points) {
        free(current_population); free(current_volume); free(previous_population); free(current_points);
        aim_solid_voronoi_free(&vor);
        free(atts); free(atoms); free(errs); free(cps); free(degenerate);
        aim_periodic_field_free(&pf);
        aim_gsym_destroy(sym);
        return AIM_ERR_NOMEM;
    }

    int32_t target_mesh[3], level_mesh[3];
    for (int d = 0; d < 3; ++d) {
        target_mesh[d] = pf.mesh[d] < 64 ? pf.mesh[d] : 64;
        level_mesh[d] = target_mesh[d] < 4 ? target_mesh[d] : 4;
    }
    double previous_integral = NAN;
    int have_previous = 0;
    int last_all_sampled = 0;
    for (int level = 0; level < 16; ++level) {
        basin_report.quadrature_levels = level + 1;
        memcpy(basin_report.quadrature_mesh, level_mesh, sizeof(level_mesh));
        basin_report.sym.samples_total = (level == 0) ? 0 : basin_report.sym.samples_total;
        basin_report.sym.samples_classified = (level == 0) ? 0 : basin_report.sym.samples_classified;
        rc = aim_solid_periodic_integrate_level(
            ctx, &pf, atts, &vor, n_bas, ias_mode, level_mesh,
            current_population, current_volume, current_points, &basin_report, sym);
        if (rc != AIM_OK) break;
        basin_report.grid_residual = basin_report.quadrature_integral - pf.grid_integral;
        basin_report.closure_residual = pf.nelec_source_reported
            ? basin_report.population_sum - pf.nelec : NAN;
        basin_report.refinement_error = HUGE_VAL;
        double max_change = 0.0;
        if (have_previous) {
            max_change = fabs(basin_report.quadrature_integral - previous_integral);
            for (int32_t b = 0; b < n_bas; ++b)
                max_change = fmax(max_change, fabs(current_population[b] - previous_population[b]));
            basin_report.refinement_error = max_change;
        }
        int all_basins_sampled = 1;
        for (int32_t b = 0; b < n_bas; ++b)
            if (current_points[b] <= 0 || !(current_population[b] > 0.0)) all_basins_sampled = 0;
        last_all_sampled = all_basins_sampled;
        double per_basin_tolerance = basin_report.tolerance / (double)(n_bas > 0 ? n_bas : 1);
        basin_report.converged = have_previous && basin_report.topology_ok && basin_report.nuclear_map_ok &&
            basin_report.native_count_reported == 1 && basin_report.n_unresolved == 0 &&
            all_basins_sampled && max_change <= per_basin_tolerance &&
            fabs(basin_report.grid_residual) <= basin_report.tolerance &&
            fabs(basin_report.closure_residual) <= basin_report.tolerance;
        for (int32_t b = 0; b < n_bas; ++b) {
            atoms[b].N = current_population[b];
            atoms[b].volume = current_volume[b];
            atoms[b].q = isfinite(atoms[b].nuclear_charge)
                ? atoms[b].nuclear_charge - atoms[b].N : NAN;
            errs[b].n_points = current_points[b];
        }
        if (ctx) aim_report_progress(ctx, "basins", (double)(level + 1) / 16.0,
                                     level + 1, 16, "refining periodic quadrature");
        if (basin_report.converged) break;
        memcpy(previous_population, current_population, (size_t)n_bas * sizeof(double));
        previous_integral = basin_report.quadrature_integral;
        have_previous = 1;
        int changed = 0;
        for (int d = 0; d < 3; ++d) {
            int32_t next = level_mesh[d] > target_mesh[d] / 2
                ? target_mesh[d] : 2 * level_mesh[d];
            if (next > level_mesh[d]) changed = 1;
            level_mesh[d] = next;
        }
        if (!changed) break;
    }

    /* experimental in 0.0.2 (B18, B19): no run claims research grade, whatever the quadrature did; quadrature_converged is its verdict */
    basin_report.research_grade = AIM_GRID_ROUTE_RESEARCH_GRADE;

    const int incomplete = !basin_report.converged || !basin_report.charge_reference_available ||
                           !basin_report.topology_search_exhaustive;
    if (rc == AIM_OK) rc = aim_solid_invalidate_periodic_results(h5_path);
    if (rc == AIM_OK) rc = aim_h5_write_topology(h5_path, n_cps, cps, &rep);
    if (rc == AIM_OK) rc = aim_solid_write_degenerate_candidates(h5_path, n_degenerate, degenerate);
    if (rc == AIM_OK) rc = aim_h5_write_basins(h5_path, n_bas, atoms, errs, 0);
    if (rc == AIM_OK) rc = aim_solid_write_periodic_basin_report(h5_path, &basin_report);
    if (rc == AIM_OK) {
        aim_h5_io_lock();
        H5E_auto2_t old_func = NULL; void *old_client = NULL;
        aim_h5_silence_h5_errors_begin(&old_func, &old_client);
        hid_t fid = -1, mol = -1, g_aim = -1; int close_mol = 0; int32_t wrc = AIM_OK;
        g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &wrc);
        if (g_aim < 0) rc = wrc;
        else if (!aim_h5_h5_replace_i32_scalar(g_aim, "research_grade", basin_report.research_grade) ||
                 !aim_h5_h5_replace_str_scalar(g_aim, "ias_mode", aim_solid_ias_mode_name(ias_mode)) ||
                 !aim_h5_h5_replace_str_scalar(g_aim, "status",
                                               incomplete ? "completed_with_warning" : "completed")) {
            rc = AIM_ERR_IO;
        }
        aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
    }
    if (rc == AIM_OK) {
        char unmet[1536];
        aim_solid_b18_unmet(&basin_report, n_bas, last_all_sampled, rep.status_flags, rep.euler, unmet, sizeof(unmet));
        rc = aim_solid_write_periodic_route(h5_path, &pf, unmet, basin_report.tolerance);
    }
    if (ctx) aim_report_progress(ctx, "basins", 1.0, basin_report.quadrature_levels,
                                 basin_report.quadrature_levels, "periodic T^3 basin replay done");
    if (n_cps_out) *n_cps_out = n_cps;
    if (n_atoms_out) *n_atoms_out = n_bas;

    free(current_population); free(current_volume); free(previous_population); free(current_points);
    aim_solid_voronoi_free(&vor);
    free(atts); free(atoms); free(errs); free(cps); free(degenerate);
    aim_periodic_field_free(&pf);
    aim_gsym_destroy(sym);
    if (rc != AIM_OK) return rc;
    return incomplete ? AIM_ERR_CONVERGE : AIM_OK;
}

#endif /* AIM_HAVE_HDF5 */
