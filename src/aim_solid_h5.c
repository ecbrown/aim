/*
 * aim_solid_h5.c — Solid-State & Quantum-Chemistry Open-Standard HDF5 Import/Export
 *                  and Periodic 3-Torus AIM Topology / Basin Integrator
 *
 * Supports bidirectional conversion and pure-C17 periodic evaluation for:
 *   - ES-HDF (ESHDF v2.1.0, QMCPACK / pw2qmcpack / PySCF-PBC / GPAW / ABINIT)
 *   - QEH5 (Quantum ESPRESSO native charge-density.hdf5 + data-file-schema.xml)
 *   - TREXIO HDF5 (open standard /nucleus, /cell, /pbc, /electron, /basis, /ao, /mo)
 *
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_h5_internal.h"

#if !defined(_WIN32)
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
    size_t  n_atoms;
    double *nuclear_charges;
    double *centers;
    double *rho;          /* [n0*n1*n2] raw grid density */
} aim_periodic_field;

static void aim_periodic_field_free(aim_periodic_field *pf)
{
    if (!pf) return;
    free(pf->rho);
    free(pf->nuclear_charges);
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

static int32_t aim_periodic_field_eval_point(
    const aim_periodic_field *pf, const double xyz[3], int32_t deriv_order,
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
    double val = 0.0, g_u[3] = {0.0, 0.0, 0.0};
    double h_u[3][3] = {{0.0}};
    for (int k0 = 0; k0 < 4; ++k0) {
        const double *slice0 = pf->rho + (size_t)idx[0][k0] * (size_t)n12;
        for (int k1 = 0; k1 < 4; ++k1) {
            const double *row1 = slice0 + (size_t)idx[1][k1] * (size_t)n2;
            for (int k2 = 0; k2 < 4; ++k2) {
                double c = row1[idx[2][k2]];
                val += c * b0[0][k0] * b0[1][k1] * b0[2][k2];
                if (deriv_order >= 1) {
                    g_u[0] += c * b1[0][k0] * b0[1][k1] * b0[2][k2];
                    g_u[1] += c * b0[0][k0] * b1[1][k1] * b0[2][k2];
                    g_u[2] += c * b0[0][k0] * b0[1][k1] * b1[2][k2];
                }
                if (deriv_order >= 2) {
                    h_u[0][0] += c * b2[0][k0] * b0[1][k1] * b0[2][k2];
                    h_u[1][1] += c * b0[0][k0] * b2[1][k1] * b0[2][k2];
                    h_u[2][2] += c * b0[0][k0] * b0[1][k1] * b2[2][k2];
                    h_u[0][1] += c * b1[0][k0] * b1[1][k1] * b0[2][k2];
                    h_u[0][2] += c * b1[0][k0] * b0[1][k1] * b1[2][k2];
                    h_u[1][2] += c * b0[0][k0] * b1[1][k1] * b1[2][k2];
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

static int32_t aim_solid_density_jet(
    void *user, const double xyz[3], int32_t order, double *scratch,
    double *rho, double grad[3], double hess[9])
{
    (void)scratch;
    return aim_periodic_field_eval_point(user, xyz, order, rho, grad, hess);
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
#if !defined(_WIN32)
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
            if (!pos || sscanf(pos+4, "%lf %lf %lf", v, v+1, v+2) != 3) goto done;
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
            if (Z[count] == 0 || sscanf(gt+1, "%lf %lf %lf", v, v+1, v+2) != 3) goto done;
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
#if !defined(_WIN32)
    struct stat st;
    if (stat(qe_out_path, &st) == 0 && S_ISDIR(st.st_mode)) is_dir = 1;
#endif
    size_t qlen = strlen(qe_out_path);
    int save_dir = is_dir || (qlen >= 5 && strcmp(qe_out_path + qlen - 5, ".save") == 0);
    if (save_dir) {
#if !defined(_WIN32)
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
            for (int32_t s = 0; s < nsh; ++s) {
                if (sh_l[s] < 0 || sh_l[s] > 6 || sh_at[s] < 0 || sh_at[s] >= nat) layout_ok = 0;
                else if (rpower && n_power == (size_t)nsh && rpower[s] != 0) { layout_ok = 0; rc = AIM_ERR_UNSUPPORTED; }
                else expected_nao += aim_shell_ncomp(sh_l[s], cart ? 1 : 0);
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
            int32_t ao_base = 0;
            for (int32_t s = 0; s < nsh; ++s) {
                int32_t l = sh_l[s];
                int32_t nc = aim_shell_ncomp(l, cart ? 1 : 0);
                int32_t perm[28];
                aim_solid_trexio_perm_to_aim(l, cart ? 1 : 0, perm);
                const double sph_norm_ref = (cart == 0) ? sqrt((2.0 * (double)l + 1.0) / (4.0 * aim_solid_pi()))
                                                        : ((l <= 1) ? sqrt((2.0 * (double)l + 1.0) / (4.0 * aim_solid_pi())) : 1.0);
                int32_t tr_shell_aos[28];
                int32_t n_found = 0;
                if (ao_sh && na_sh == (size_t)nao) {
                    for (int32_t mu = 0; mu < nao && n_found < nc; ++mu) {
                        if (ao_sh[mu] == s) tr_shell_aos[n_found++] = mu;
                    }
                } else {
                    for (int32_t c = 0; c < nc && ao_base + c < nao; ++c) tr_shell_aos[n_found++] = ao_base + c;
                }
                if (n_found != nc) goto trexio_cleanup;
                {
                    int32_t cart_lx[28], cart_ly[28], cart_lz[28];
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
        hid_t gp = aim_h5_h5_group_open_opt(mol, "periodic");
        if (gp >= 0) {
            size_t nl = 0, nm = 0, nr = 0;
            double *lat = aim_h5_h5_read_f64_all(gp, "lattice_vectors_bohr", NULL, NULL, &nl);
            int32_t *ms = aim_h5_h5_read_i32_all(gp, "mesh", NULL, NULL, &nm);
            int rank = 0; hsize_t shape[8] = {0};
            double *rg = aim_h5_h5_read_f64_all(gp, "rho_grid", &rank, shape, &nr);
            double ne = NAN;
            (void)aim_h5_h5_get_f64_scalar(gp, "nelec", &ne);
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
                    if (!isfinite(ne)) {
                        double s = 0.0;
                        for (size_t k = 0; k < nr; ++k) s += pf->rho[k];
                        ne = s * pf->vol / (double)nr;
                    }
                    pf->nelec = ne;
                    ok = isfinite(ne);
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

/* Minimum-image periodic Euclidean distance on 3-torus [0,1)^3 */
static double aim_solid_torus_dist(
    const aim_periodic_field *pf, const double a[3], const double b[3])
{
    double df[3];
    for (int d = 0; d < 3; ++d) {
        double f = (a[0] - b[0]) * pf->inv_lat[0 * 3 + d] +
                   (a[1] - b[1]) * pf->inv_lat[1 * 3 + d] +
                   (a[2] - b[2]) * pf->inv_lat[2 * 3 + d];
        df[d] = f - floor(f + 0.5);
    }
    double dx[3] = {0.0, 0.0, 0.0};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) dx[j] += df[i] * pf->lat[3 * i + j];
    }
    return hypot(hypot(dx[0], dx[1]), dx[2]);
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
        if (aim_periodic_field_eval_point(pf, x, 2, &rho, g, h) != AIM_OK) return 0;
        if (aim_dsyev(3, h, evals, evecs) != AIM_OK) return 0;
        double s_max = fmax(fabs(evals[0]), fmax(fabs(evals[1]), fabs(evals[2])));
        if (!(s_max > 0.0)) return 0;
        double gn = hypot(hypot(g[0], g[1]), g[2]);
        if (gn <= 1e-10 * s_max) {
            int npos = 0, nneg = 0;
            for (int k = 0; k < 3; ++k) {
                if (evals[k] > 1e-10 * s_max) ++npos;
                else if (evals[k] < -1e-10 * s_max) ++nneg;
            }
            if (npos + nneg != 3) return 0;
            memset(cp_out, 0, sizeof(*cp_out));
            aim_solid_wrap_cart(pf, x, cp_out->xyz);
            cp_out->rho = rho;
            cp_out->grad_norm = gn;
            memcpy(cp_out->hess_eig, evals, sizeof(evals));
            cp_out->laplacian = evals[0] + evals[1] + evals[2];
            cp_out->krawczyk_radius = -1.0;
            cp_out->rank = 3;
            cp_out->signature = npos - nneg;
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

/* Only assign a point after its ascent enters an attractor's capture sphere.
 * Points on separatrices can remain unresolved on a finite grid. */
static int32_t aim_solid_basin_owner(const aim_periodic_field *pf, const aim_cp *atts,
                                     int32_t n_att, const double xyz[3])
{
    if (n_att == 1) return 0;
    double cur[3] = {xyz[0], xyz[1], xyz[2]};
    for (int it = 0; it < 256; ++it) {
        double dmin = HUGE_VAL;
        for (int32_t b = 0; b < n_att; ++b) {
            double d = aim_solid_torus_dist(pf, cur, atts[b].xyz);
            if (d < 0.03) return b;
            dmin = fmin(dmin, d);
        }
        double rho = 0.0, g[3];
        if (aim_periodic_field_eval_point(pf, cur, 1, &rho, g, NULL) != AIM_OK) break;
        double norm = hypot(hypot(g[0], g[1]), g[2]);
        if (!(norm > 0.0) || !isfinite(norm)) break;
        double step = fmin(0.15, 0.35 * dmin);
        for (int j = 0; j < 3; ++j) cur[j] += step * (g[j] / norm);
        aim_solid_wrap_cart(pf, cur, cur);
    }
    return -1;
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

    if (ctx) {
        aim_ctx_set_progress_phase(ctx, 1, 2);
        aim_report_progress(ctx, "topology", 0.0, 0, 1, "periodic T^3 critical points");
    }

    int32_t max_cps = 4096;
    aim_cp *cps = (aim_cp *)calloc((size_t)max_cps, sizeof(aim_cp));
    if (!cps) { aim_periodic_field_free(&pf); return AIM_ERR_NOMEM; }
    int32_t n_cps = 0;
    aim_cp_search_report rep = {0};

    static const double offsets[3] = {0.0, 0.5, 0.23};
    for (int pass = 0; pass < 3; ++pass) {
        int32_t n0 = (pf.mesh[0] > 12) ? 12 : pf.mesh[0];
        int32_t n1 = (pf.mesh[1] > 12) ? 12 : pf.mesh[1];
        int32_t n2 = (pf.mesh[2] > 12) ? 12 : pf.mesh[2];
        for (int32_t i0 = 0; i0 < n0; ++i0) {
            double f0 = ((double)i0 + offsets[pass]) / (double)n0;
            for (int32_t i1 = 0; i1 < n1; ++i1) {
                double f1 = ((double)i1 + offsets[pass]) / (double)n1;
                for (int32_t i2 = 0; i2 < n2; ++i2) {
                    double f2 = ((double)i2 + offsets[pass]) / (double)n2;
                    double seed[3];
                    for (int j = 0; j < 3; ++j) {
                        seed[j] = f0 * pf.lat[0 * 3 + j] + f1 * pf.lat[1 * 3 + j] + f2 * pf.lat[2 * 3 + j];
                    }
                    aim_cp cand;
                    ++rep.n_seeds;
                    if (aim_solid_newton_cp(&pf, seed, &cand)) {
                        int dup = 0;
                        for (int32_t k = 0; k < n_cps; ++k) {
                            if (cps[k].type == cand.type &&
                                aim_solid_torus_dist(&pf, cps[k].xyz, cand.xyz) < 1e-3) {
                                dup = 1;
                                break;
                            }
                        }
                        if (!dup && n_cps < max_cps) {
                            aim_cp refined;
                            rc = aim_cps_refine_certify_source(&source, cand.xyz, 1e-4, &refined);
                            if (rc == AIM_OK) {
                                aim_solid_wrap_cart(&pf, refined.xyz, refined.xyz);
                                cand = refined;
                            } else if (rc != AIM_ERR_CONVERGE) {
                                free(cps);
                                aim_periodic_field_free(&pf);
                                return rc;
                            }
                            if (cand.type == AIM_CP_DEGENERATE) {
                                rep.status_flags |= AIM_CPS_DEGENERATE_POINTS;
                                continue;
                            }
                            cps[n_cps++] = cand;
                        } else if (!dup) rep.status_flags |= AIM_CPS_TRUNCATED;
                    } else ++rep.n_unconverged;
                }
            }
        }
    }

    rep.rounds = 3;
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
    if (rep.euler != 0) rep.status_flags |= AIM_CPS_PH_MISMATCH;

    if (ctx) {
        aim_report_progress(ctx, "topology", 1.0, 1, 1, "periodic T^3 topology done");
        aim_ctx_set_progress_phase(ctx, 2, 2);
        aim_report_progress(ctx, "basins", 0.0, 0, 1, "integrating periodic T^3 basins");
    }

    int32_t n_att = rep.counts_nbrc[0];
    if (n_att == 0) {
        free(cps);
        aim_periodic_field_free(&pf);
        return AIM_ERR_CONVERGE;
    }
    int32_t n_bas = n_att;
    aim_cp *atts = (aim_cp *)calloc((size_t)n_bas, sizeof(aim_cp));
    aim_atom_result *atoms = (aim_atom_result *)calloc((size_t)n_bas, sizeof(aim_atom_result));
    aim_basin_error *errs = (aim_basin_error *)calloc((size_t)n_bas, sizeof(aim_basin_error));
    if (!atts || !atoms || !errs) {
        free(atts); free(atoms); free(errs); free(cps);
        aim_periodic_field_free(&pf);
        return AIM_ERR_NOMEM;
    }
    if (n_att > 0) {
        int32_t idx = 0;
        for (int32_t k = 0; k < n_cps; ++k) {
            if (cps[k].type == AIM_CP_ATTRACTOR) atts[idx++] = cps[k];
        }
    }
    for (int32_t b = 0; b < n_bas; ++b) {
        atoms[b].atom_index = b;
        atoms[b].nuclear_charge = pf.n_atoms ? 0.0 : NAN;
        atoms[b].reserved_energy = NAN;
        errs[b].radial_error_N = NAN;
        errs[b].radial_error_L = NAN;
        memcpy(atoms[b].center, atts[b].xyz, 3u * sizeof(double));
        atoms[b].G = NAN; atoms[b].K = NAN; atoms[b].L = NAN;
        atoms[b].V_IQA = NAN; atoms[b].E_IQA = NAN;
        atoms[b].dV_surf = NAN; atoms[b].lambda_loc = NAN;
    }

    int incomplete = rep.status_flags != 0;
    for (size_t a = 0; a < pf.n_atoms; ++a) {
        int32_t owner = aim_solid_basin_owner(&pf, atts, n_bas, pf.centers + 3u * a);
        if (owner >= 0) atoms[owner].nuclear_charge += pf.nuclear_charges[a];
        else {
            incomplete = 1;
            for (int32_t b = 0; b < n_bas; ++b) atoms[b].nuclear_charge = NAN;
            break;
        }
    }

    /* Integrate periodic unit cell over 3-torus via steepest-ascent basin assignment */
    const int32_t n0 = pf.mesh[0], n1 = pf.mesh[1], n2 = pf.mesh[2];
    const double dV = pf.vol / ((double)n0 * (double)n1 * (double)n2);
    for (int32_t i0 = 0; i0 < n0; ++i0) {
        double f0 = (double)i0 / (double)n0;
        for (int32_t i1 = 0; i1 < n1; ++i1) {
            double f1 = (double)i1 / (double)n1;
            for (int32_t i2 = 0; i2 < n2; ++i2) {
                double f2 = (double)i2 / (double)n2;
                double x[3];
                for (int j = 0; j < 3; ++j) {
                    x[j] = f0 * pf.lat[0 * 3 + j] + f1 * pf.lat[1 * 3 + j] + f2 * pf.lat[2 * 3 + j];
                }
                int32_t owner = aim_solid_basin_owner(&pf, atts, n_bas, x);
                if (owner < 0) { incomplete = 1; continue; }
                double r0 = 0.0;
                if (aim_periodic_field_eval_point(&pf, x, 0, &r0, NULL, NULL) != AIM_OK) {
                    incomplete = 1;
                    continue;
                }
                atoms[owner].N += dV * r0;
                if (r0 >= 0.001) atoms[owner].volume += dV;
                errs[owner].n_points += 1;
            }
        }
    }
    for (int32_t b = 0; b < n_bas; ++b) {
        atoms[b].q = atoms[b].nuclear_charge - atoms[b].N;
    }

    rc = aim_h5_write_topology(h5_path, n_cps, cps, &rep);
    if (rc == AIM_OK) rc = aim_h5_write_basins(h5_path, n_bas, atoms, errs, 0);
    if (rc == AIM_OK) {
        aim_h5_io_lock();
        H5E_auto2_t old_func = NULL; void *old_client = NULL;
        aim_h5_silence_h5_errors_begin(&old_func, &old_client);
        hid_t fid = -1, mol = -1, g_aim = -1; int close_mol = 0; int32_t wrc = AIM_OK;
        g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &wrc);
        if (g_aim < 0) rc = wrc;
        else if (!aim_h5_h5_replace_str_scalar(g_aim, "status", incomplete ? "completed_with_warning" : "completed")) rc = AIM_ERR_IO;
        aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
    }
    if (ctx) aim_report_progress(ctx, "basins", 1.0, 1, 1, "periodic T^3 basins done");
    if (n_cps_out) *n_cps_out = n_cps;
    if (n_atoms_out) *n_atoms_out = n_bas;

    free(atts); free(atoms); free(errs); free(cps);
    aim_periodic_field_free(&pf);
    return rc != AIM_OK ? rc : (incomplete ? AIM_ERR_CONVERGE : AIM_OK);
}

#endif /* AIM_HAVE_HDF5 */
