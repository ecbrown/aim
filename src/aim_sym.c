/*
 * aim_sym.c — Universal Orientation-Independent O(3), Continuous Axial,
 *             and 3D Space-Group Symmetry Detection, Quantum-State Certification,
 *             Orbit/Pair-Orbit Decomposition, and Fundamental-Wedge Projection
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim/basin.h"
#include "aim/export.h"

#include <fenv.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static double sym_dot3(const double a[3], const double b[3])
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

static void sym_cross3(const double a[3], const double b[3], double out[3])
{
    out[0] = a[1] * b[2] - a[2] * b[1];
    out[1] = a[2] * b[0] - a[0] * b[2];
    out[2] = a[0] * b[1] - a[1] * b[0];
}

static double sym_norm3(const double a[3])
{
    return sqrt(sym_dot3(a, a));
}

static int sym_normalize3(double v[3])
{
    double n = sym_norm3(v);
    if (!(n > 1e-14)) return 0;
    v[0] /= n;
    v[1] /= n;
    v[2] /= n;
    return 1;
}

static double sym_det3(const double M[9])
{
    return M[0] * (M[4] * M[8] - M[5] * M[7])
         - M[1] * (M[3] * M[8] - M[5] * M[6])
         + M[2] * (M[3] * M[7] - M[4] * M[6]);
}

static void sym_mul3x3(const double A[9], const double B[9], double C[9])
{
    double T[9];
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            T[3 * i + j] = A[3 * i + 0] * B[0 * 3 + j]
                         + A[3 * i + 1] * B[1 * 3 + j]
                         + A[3 * i + 2] * B[2 * 3 + j];
        }
    }
    memcpy(C, T, sizeof(T));
}

static void sym_mat3_vec(const double M[9], const double v[3], double out[3])
{
    double x = v[0], y = v[1], z = v[2];
    out[0] = M[0] * x + M[1] * y + M[2] * z;
    out[1] = M[3] * x + M[4] * y + M[5] * z;
    out[2] = M[6] * x + M[7] * y + M[8] * z;
}

static double sym_mat3_diff_inf(const double A[9], const double B[9])
{
    double m = 0.0;
    for (int i = 0; i < 9; ++i) {
        double d = fabs(A[i] - B[i]);
        if (d > m) m = d;
    }
    return m;
}

static void sym_polar_orthogonalize(double R[9])
{
    for (int it = 0; it < 12; ++it) {
        double inv[9];
        if (!aim_inv3x3(R, inv)) break;
        double diff = 0.0;
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                double r_next = 0.5 * (R[3 * i + j] + inv[3 * j + i]);
                double d = fabs(r_next - R[3 * i + j]);
                if (d > diff) diff = d;
                R[3 * i + j] = r_next;
            }
        }
        if (diff < 1e-15) break;
    }
}

static void sym_axis_angle_rot(const double axis_u[3], double phi, double R[9])
{
    double x = axis_u[0], y = axis_u[1], z = axis_u[2];
    double c = cos(phi), s = sin(phi), omc = 1.0 - c;
    R[0] = c + x * x * omc;      R[1] = x * y * omc - z * s;  R[2] = x * z * omc + y * s;
    R[3] = y * x * omc + z * s;  R[4] = c + y * y * omc;      R[5] = y * z * omc - x * s;
    R[6] = z * x * omc - y * s;  R[7] = z * y * omc + x * s;  R[8] = c + z * z * omc;
}

static void sym_reflection_mat(const double n_u[3], double R[9])
{
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            R[3 * i + j] = ((i == j) ? 1.0 : 0.0) - 2.0 * n_u[i] * n_u[j];
        }
    }
}

static void sym_orthonormal_basis_from_z(const double z_in[3], double frame[9])
{
    double e3[3] = {z_in[0], z_in[1], z_in[2]};
    if (!sym_normalize3(e3)) {
        e3[0] = 0.0; e3[1] = 0.0; e3[2] = 1.0;
    }
    double trial[3] = {1.0, 0.0, 0.0};
    if (fabs(e3[0]) > 0.85) {
        trial[0] = 0.0; trial[1] = 1.0; trial[2] = 0.0;
    }
    double d = sym_dot3(trial, e3);
    double e1[3] = {
        trial[0] - d * e3[0],
        trial[1] - d * e3[1],
        trial[2] - d * e3[2]
    };
    sym_normalize3(e1);
    double e2[3];
    sym_cross3(e3, e1, e2);
    sym_normalize3(e2);
    frame[0] = e1[0]; frame[1] = e1[1]; frame[2] = e1[2];
    frame[3] = e2[0]; frame[4] = e2[1]; frame[5] = e2[2];
    frame[6] = e3[0]; frame[7] = e3[1]; frame[8] = e3[2];
}

static int32_t sym_z_cheb_probe(double z, double *f_out, void *user)
{
    int32_t L = *(const int32_t *)user;
    double cz = (z < -1.0) ? -1.0 : ((z > 1.0) ? 1.0 : z);
    f_out[0] = cos((double)L * acos(cz));
    return AIM_OK;
}

static int32_t sym_phi_trig_probe(double phi, double *f_out, void *user)
{
    int32_t L = *(const int32_t *)user;
    f_out[0] = cos((double)L * phi);
    return AIM_OK;
}

static int sym_is_signed_perm_mat(const double M[9], double tol)
{
    int row_seen[3] = {0, 0, 0};
    int col_seen[3] = {0, 0, 0};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            double v = fabs(M[3 * i + j]);
            if (v <= tol) continue;
            if (fabs(v - 1.0) > tol) return 0;
            if (row_seen[i] || col_seen[j]) return 0;
            row_seen[i] = 1;
            col_seen[j] = 1;
        }
    }
    return row_seen[0] && row_seen[1] && row_seen[2];
}

static void sym_build_frame_from_axes(
    const double a0[3], const double a1[3], int flip_cross, double U[9])
{
    double e0[3] = {a0[0], a0[1], a0[2]};
    double e1[3] = {a1[0], a1[1], a1[2]};
    sym_normalize3(e0);
    double d = sym_dot3(e1, e0);
    e1[0] -= d * e0[0];
    e1[1] -= d * e0[1];
    e1[2] -= d * e0[2];
    sym_normalize3(e1);
    double e2[3];
    sym_cross3(e0, e1, e2);
    sym_normalize3(e2);
    if (flip_cross) {
        e2[0] = -e2[0]; e2[1] = -e2[1]; e2[2] = -e2[2];
    }
    /* Column matrix [e0 | e1 | e2] */
    U[0] = e0[0]; U[1] = e1[0]; U[2] = e2[0];
    U[3] = e0[1]; U[4] = e1[1]; U[5] = e2[1];
    U[6] = e0[2]; U[7] = e1[2]; U[8] = e2[2];
}

static int sym_classify_mirror(const double R[9], double n_out[3])
{
    double det = sym_det3(R);
    if (fabs(det + 1.0) > 1e-4) return 0;
    double R2[9], I[9] = {1,0,0, 0,1,0, 0,0,1};
    sym_mul3x3(R, R, R2);
    if (sym_mat3_diff_inf(R2, I) > 1e-5) return 0;
    /* An improper involution has eigenvalues (+1,+1,-1), a mirror, with trace +1, or (-1,-1,-1), the inversion,
     * with trace -3. The inversion is not a mirror: it has no normal and fixes no plane. */
    if (fabs(R[0] + R[4] + R[8] - 1.0) > 1e-4) return 0;
    /* Eigenvector for eigenvalue -1 is proportional to column/row of (I - R) / 2 */
    double P[9] = {
        0.5 * (1.0 - R[0]), -0.5 * R[1],        -0.5 * R[2],
       -0.5 * R[3],         0.5 * (1.0 - R[4]), -0.5 * R[5],
       -0.5 * R[6],        -0.5 * R[7],         0.5 * (1.0 - R[8])
    };
    double best_n2 = -1.0;
    int best_col = 0;
    for (int c = 0; c < 3; ++c) {
        double n2 = P[c] * P[c] + P[3 + c] * P[3 + c] + P[6 + c] * P[6 + c];
        if (n2 > best_n2) { best_n2 = n2; best_col = c; }
    }
    if (!(best_n2 > 1e-8)) return 0;
    n_out[0] = P[best_col];
    n_out[1] = P[3 + best_col];
    n_out[2] = P[6 + best_col];
    if (!sym_normalize3(n_out)) return 0;
    /* Canonical sign orientation: first significant component > 0 */
    for (int k = 0; k < 3; ++k) {
        if (fabs(n_out[k]) > 1e-7) {
            if (n_out[k] < 0.0) { n_out[0] = -n_out[0]; n_out[1] = -n_out[1]; n_out[2] = -n_out[2]; }
            break;
        }
    }
    return 1;
}

static int32_t sym_proper_axis_order(const double R[9], double axis_out[3], double *abs_angle_out)
{
    double det = sym_det3(R);
    if (fabs(det - 1.0) > 1e-4) return 0;
    double tr = R[0] + R[4] + R[8];
    double ca = 0.5 * (tr - 1.0);
    if (ca > 1.0) ca = 1.0;
    if (ca < -1.0) ca = -1.0;
    double ang = acos(ca);
    if (abs_angle_out) *abs_angle_out = ang;
    if (ang < 1e-6) return 1;
    int32_t best_n = 0;
    double best_err = 1e-3;
    for (int32_t n = 2; n <= 64; ++n) {
        double target = 2.0 * M_PI / (double)n;
        double diff = fabs(ang - target);
        if (diff < best_err) { best_err = diff; best_n = n; }
    }
    if (axis_out) {
        if (fabs(ang - M_PI) < 1e-4) {
            /* C2 axis: eigenvector with eigenvalue +1 from (I + R)/2 */
            double Q[9] = {
                0.5 * (1.0 + R[0]), 0.5 * R[1],        0.5 * R[2],
                0.5 * R[3],         0.5 * (1.0 + R[4]), 0.5 * R[5],
                0.5 * R[6],         0.5 * R[7],         0.5 * (1.0 + R[8])
            };
            double bn2 = -1.0;
            int bc = 0;
            for (int c = 0; c < 3; ++c) {
                double n2 = Q[c] * Q[c] + Q[3 + c] * Q[3 + c] + Q[6 + c] * Q[6 + c];
                if (n2 > bn2) { bn2 = n2; bc = c; }
            }
            axis_out[0] = Q[bc]; axis_out[1] = Q[3 + bc]; axis_out[2] = Q[6 + bc];
        } else {
            axis_out[0] = R[7] - R[5];
            axis_out[1] = R[2] - R[6];
            axis_out[2] = R[3] - R[1];
        }
        (void)sym_normalize3(axis_out);
    }
    return best_n;
}

typedef struct sym_cand_list {
    double mats[AIM_SYM_MAX_OPS][9];
    int32_t count;
} sym_cand_list;

static void sym_cand_push(sym_cand_list *lst, const double R_in[9])
{
    if (!lst || lst->count >= AIM_SYM_MAX_OPS) return;
    double R[9];
    memcpy(R, R_in, sizeof(R));
    sym_polar_orthogonalize(R);
    double det = sym_det3(R);
    if (fabs(fabs(det) - 1.0) > 1e-4) return;
    for (int32_t k = 0; k < lst->count; ++k) {
        if (sym_mat3_diff_inf(lst->mats[k], R) < 1e-5) return;
    }
    memcpy(lst->mats[lst->count++], R, sizeof(R));
}

/* Verify nuclear configuration + permutation + fields + optional refine */
static int sym_check_geom_op(
    const double *atomic_Z_opt,
    const double *masses_opt,
    const double *efield_opt,
    const double *bfield_opt,
    int32_t n_atoms,
    const double *atom_xyz,
    const double com[3],
    const double R_in[9],
    double geom_tol,
    double state_tol,
    double R_refined[9],
    int32_t *perm_out)
{
    memcpy(R_refined, R_in, 9u * sizeof(double));
    double det = sym_det3(R_refined);
    if (efield_opt) {
        double Re[3];
        sym_mat3_vec(R_refined, efield_opt, Re);
        double ne = sym_norm3(efield_opt);
        double diff = sqrt((Re[0] - efield_opt[0]) * (Re[0] - efield_opt[0]) +
                           (Re[1] - efield_opt[1]) * (Re[1] - efield_opt[1]) +
                           (Re[2] - efield_opt[2]) * (Re[2] - efield_opt[2]));
        if (diff > state_tol * (1.0 + ne)) return 0;
    }
    if (bfield_opt) {
        double Rb[3];
        aim_sym_op tmp_op;
        memset(&tmp_op, 0, sizeof(tmp_op));
        memcpy(tmp_op.R, R_refined, sizeof(tmp_op.R));
        tmp_op.det = det;
        /* Magnetic field B is an axial pseudovector: B -> det(R) * R * B */
        aim_sym_apply_axial_vec(&tmp_op, bfield_opt, Rb);
        double nb = sym_norm3(bfield_opt);
        double diff = sqrt((Rb[0] - bfield_opt[0]) * (Rb[0] - bfield_opt[0]) +
                           (Rb[1] - bfield_opt[1]) * (Rb[1] - bfield_opt[1]) +
                           (Rb[2] - bfield_opt[2]) * (Rb[2] - bfield_opt[2]));
        if (diff > state_tol * (1.0 + nb)) return 0;
    }
    if (n_atoms <= 0 || !atom_xyz) return 1;

    /* Map each atom a to nearest atom b of identical nuclear charge & mass/radius */
    int used[4096];
    int *used_heap = NULL;
    int *used_ptr = used;
    if (n_atoms > 4096) {
        used_heap = (int *)calloc((size_t)n_atoms, sizeof(int));
        if (!used_heap) return 0;
        used_ptr = used_heap;
    } else {
        memset(used, 0, (size_t)n_atoms * sizeof(int));
    }

    double tol = geom_tol > 1e-13 ? geom_tol : 1e-13;
    int ok = 1;
    for (int32_t a = 0; a < n_atoms; ++a) {
        double p[3] = {
            atom_xyz[3 * a + 0] - com[0],
            atom_xyz[3 * a + 1] - com[1],
            atom_xyz[3 * a + 2] - com[2]
        };
        double Rp[3];
        sym_mat3_vec(R_refined, p, Rp);
        double xt[3] = {com[0] + Rp[0], com[1] + Rp[1], com[2] + Rp[2]};
        double best_d2 = DBL_MAX;
        int32_t best_b = -1;
        for (int32_t b = 0; b < n_atoms; ++b) {
            if (used_ptr[b]) continue;
            if (atomic_Z_opt && fabs(atomic_Z_opt[a] - atomic_Z_opt[b]) > 1e-9) continue;
            if (masses_opt && fabs(masses_opt[a] - masses_opt[b]) >
                              1e-9 * (1.0 + fabs(masses_opt[a]) + fabs(masses_opt[b]))) {
                continue;
            }
            double dx = xt[0] - atom_xyz[3 * b + 0];
            double dy = xt[1] - atom_xyz[3 * b + 1];
            double dz = xt[2] - atom_xyz[3 * b + 2];
            double d2 = dx * dx + dy * dy + dz * dz;
            if (d2 < best_d2) { best_d2 = d2; best_b = b; }
        }
        if (best_b < 0 || sqrt(best_d2) > tol * 2.5) {
            ok = 0;
            break;
        }
        used_ptr[best_b] = 1;
        perm_out[a] = best_b;
    }

    /* Polish rotation R via one Kabsch-like normal-equation Newton step on matched pairs if >= 3 atoms */
    if (ok && n_atoms >= 2) {
        double Cmat[9] = {0};
        for (int32_t a = 0; a < n_atoms; ++a) {
            int32_t b = perm_out[a];
            double pa[3] = {atom_xyz[3 * a + 0] - com[0], atom_xyz[3 * a + 1] - com[1], atom_xyz[3 * a + 2] - com[2]};
            double qb[3] = {atom_xyz[3 * b + 0] - com[0], atom_xyz[3 * b + 1] - com[1], atom_xyz[3 * b + 2] - com[2]};
            for (int i = 0; i < 3; ++i) {
                for (int j = 0; j < 3; ++j) {
                    Cmat[3 * i + j] += qb[i] * pa[j];
                }
            }
        }
        /* Blend regularized Cmat + eps*R_refined before polar orthogonalization so rank<3 stays full rank */
        double eps = 1e-6 * (1.0 + fabs(Cmat[0]) + fabs(Cmat[4]) + fabs(Cmat[8]));
        double B[9];
        for (int i = 0; i < 9; ++i) B[i] = Cmat[i] + eps * R_refined[i];
        sym_polar_orthogonalize(B);
        if (sym_mat3_diff_inf(B, R_refined) < 0.05) {
            /* Re-verify RMS distance after polar polish */
            double max_d = 0.0;
            for (int32_t a = 0; a < n_atoms; ++a) {
                int32_t b = perm_out[a];
                double pa[3] = {atom_xyz[3 * a + 0] - com[0], atom_xyz[3 * a + 1] - com[1], atom_xyz[3 * a + 2] - com[2]};
                double Rp[3];
                sym_mat3_vec(B, pa, Rp);
                double dx = (com[0] + Rp[0]) - atom_xyz[3 * b + 0];
                double dy = (com[1] + Rp[1]) - atom_xyz[3 * b + 1];
                double dz = (com[2] + Rp[2]) - atom_xyz[3 * b + 2];
                double d = sqrt(dx * dx + dy * dy + dz * dz);
                if (d > max_d) max_d = d;
            }
            if (max_d <= tol) {
                memcpy(R_refined, B, sizeof(B));
            }
        }
        /* Final strict coordinate tolerance check */
        double max_d = 0.0;
        for (int32_t a = 0; a < n_atoms; ++a) {
            int32_t b = perm_out[a];
            double pa[3] = {atom_xyz[3 * a + 0] - com[0], atom_xyz[3 * a + 1] - com[1], atom_xyz[3 * a + 2] - com[2]};
            double Rp[3];
            sym_mat3_vec(R_refined, pa, Rp);
            double dx = (com[0] + Rp[0]) - atom_xyz[3 * b + 0];
            double dy = (com[1] + Rp[1]) - atom_xyz[3 * b + 1];
            double dz = (com[2] + Rp[2]) - atom_xyz[3 * b + 2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d > max_d) max_d = d;
        }
        if (max_d > tol) ok = 0;
    }

    free(used_heap);
    return ok;
}

/* Order of an element: the smallest k >= 1 with R^k = I, or 0 when no power up to 512 returns to the identity. */
static int32_t sym_element_order(const double R[9])
{
    static const double I9[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1};
    double P[9];
    memcpy(P, R, sizeof(P));
    for (int32_t k = 1; k <= 512; ++k) {
        if (sym_mat3_diff_inf(P, I9) < 1e-4) return k;
        double Q[9];
        sym_mul3x3(P, R, Q);
        memcpy(P, Q, sizeof(P));
    }
    return 0;
}

/* One line of proper rotations about a common axis, as met while the group is classified. */
typedef struct sym_axis_rec {
    double  dir[3];
    int32_t max_order;      /* highest element order about this axis */
    int32_t has_c3, has_c4, has_c5;
} sym_axis_rec;

/* Schoenflies symbol from the group's own invariants: the proper rotation axes with the orders found about them, the
 * number of proper elements, the mirrors with their normals against the principal axis, and the inversion. The
 * operation counts alone do not decide a group: 24 operations with 12 proper rotations are Td, Th, D6h, D6d, C12v or
 * C12h, and 24 proper rotations are O or C24 or D12. The polyhedral groups are told by their distinct C3 axes (four
 * for T, Td, Th, O and Oh; ten for I and Ih), the axial groups by the principal axis and the planes about it. */
AIM_INTERNAL void aim_sym_assign_label(aim_sym_group *grp)
{
    if (!grp) return;
    if (grp->n_ops <= 1) {
        snprintf(grp->schoenflies, sizeof(grp->schoenflies), "C1");
        return;
    }
    if (grp->is_axial_exact && grp->is_linear) {
        snprintf(grp->schoenflies, sizeof(grp->schoenflies), "%s", grp->is_centrosym ? "Dinfh" : "Cinfv");
        return;
    }
    const int32_t n_ops = grp->n_ops;
    sym_axis_rec axes[AIM_SYM_MAX_OPS];
    int32_t n_axes = 0, n_proper = 0, n_mirror = 0, has_inv = 0, max_cn = 1;
    for (int32_t k = 0; k < n_ops; ++k) {
        const aim_sym_op *op = &grp->ops[k];
        if (op->det > 0.0) {
            ++n_proper;
            if (k == 0 || op->is_identity) continue;
            const int32_t ord = sym_element_order(op->R);
            if (ord < 2) continue;
            double ax[3] = {0.0, 0.0, 1.0}, ang = 0.0;
            (void)sym_proper_axis_order(op->R, ax, &ang);
            int32_t j = 0;
            for (; j < n_axes; ++j) {
                if (fabs(sym_dot3(axes[j].dir, ax)) > 0.9999) break;
            }
            if (j == n_axes) {
                if (n_axes >= AIM_SYM_MAX_OPS) continue;
                memset(&axes[n_axes], 0, sizeof(axes[n_axes]));
                memcpy(axes[n_axes].dir, ax, sizeof(ax));
                ++n_axes;
            }
            if (ord > axes[j].max_order) axes[j].max_order = ord;
            if (ord == 3) axes[j].has_c3 = 1;
            if (ord == 4) axes[j].has_c4 = 1;
            if (ord == 5) axes[j].has_c5 = 1;
            if (ord > max_cn) max_cn = ord;
        } else if (op->is_mirror) {
            ++n_mirror;
        } else if (fabs(op->R[0] + op->R[4] + op->R[8] + 3.0) < 1e-4) {
            has_inv = 1;
        }
    }
    int32_t n_ax3 = 0, n_ax4 = 0, n_ax5 = 0;
    for (int32_t j = 0; j < n_axes; ++j) {
        n_ax3 += axes[j].has_c3;
        n_ax4 += axes[j].has_c4;
        n_ax5 += axes[j].has_c5;
    }
    char *lab = grp->schoenflies;
    const size_t cap = sizeof(grp->schoenflies);
    if (n_ax5 >= 6) {
        snprintf(lab, cap, "%s", has_inv ? "Ih" : "I");
        return;
    }
    if (n_ax3 >= 4) {
        if (n_ax4 >= 3) snprintf(lab, cap, "%s", has_inv ? "Oh" : "O");
        else if (has_inv) snprintf(lab, cap, "Th");
        else snprintf(lab, cap, "%s", n_mirror > 0 ? "Td" : "T");
        return;
    }
    if (max_cn == 1) {
        if (n_ops == 2 && has_inv) snprintf(lab, cap, "Ci");
        else if (n_ops == 2 && n_mirror == 1) snprintf(lab, cap, "Cs");
        else snprintf(lab, cap, "G%d", (int)n_ops);
        return;
    }
    /* the principal axis: the axis of the highest order; unique except for D2, D2h and D2d, which need no axis */
    const double *prin = NULL;
    for (int32_t j = 0; j < n_axes; ++j) {
        if (axes[j].max_order == max_cn) { prin = axes[j].dir; break; }
    }
    int32_t n_sh = 0, n_sv = 0;
    if (prin) {
        for (int32_t k = 1; k < n_ops; ++k) {
            if (!grp->ops[k].is_mirror) continue;
            const double d = fabs(sym_dot3(grp->ops[k].mirror_n, prin));
            if (d > 0.9999) ++n_sh;
            else if (d < 1e-3) ++n_sv;
        }
    }
    if (n_proper == 2 * max_cn) {
        /* D_n family: n two-fold axes perpendicular to the principal axis */
        if (n_ops == n_proper) snprintf(lab, cap, "D%d", (int)max_cn);
        else if (max_cn == 2) snprintf(lab, cap, "%s", has_inv ? "D2h" : "D2d");
        else if (n_sh > 0) snprintf(lab, cap, "D%dh", (int)max_cn);
        else snprintf(lab, cap, "D%dd", (int)max_cn);
        return;
    }
    if (n_proper == max_cn) {
        /* cyclic proper subgroup: C_n, C_nh, C_nv or S_2n */
        if (n_ops == n_proper) snprintf(lab, cap, "C%d", (int)max_cn);
        else if (n_sh > 0 && n_sv == 0) snprintf(lab, cap, "C%dh", (int)max_cn);
        else if (n_sv > 0 && n_sh == 0) snprintf(lab, cap, "C%dv", (int)max_cn);
        else if (n_mirror == 0) snprintf(lab, cap, "S%d", (int)n_ops);
        else snprintf(lab, cap, "G%d", (int)n_ops);
        return;
    }
    snprintf(lab, cap, "G%d", (int)n_ops);
}

static int32_t sym_finalize_group_from_candidates(
    const sym_cand_list *cands,
    const double *atomic_Z_opt,
    const double *masses_opt,
    const double *efield_opt,
    const double *bfield_opt,
    int32_t n_atoms,
    const double *atom_xyz,
    const double com[3],
    double geom_tol,
    double state_tol,
    int32_t is_linear,
    int32_t is_axial_exact,
    const double linear_dir[3],
    aim_sym_group *out)
{
    memset(out, 0, sizeof(*out));
    out->n_atoms = n_atoms;
    out->is_linear = is_linear;
    out->is_axial_exact = is_axial_exact;
    memcpy(out->com, com, sizeof(out->com));
    if (linear_dir) memcpy(out->linear_dir, linear_dir, sizeof(out->linear_dir));
    out->geom_tol = geom_tol;
    out->state_tol = state_tol;

    int32_t max_ops = cands->count > 0 ? AIM_SYM_MAX_OPS : 1;
    out->ops = (aim_sym_op *)calloc((size_t)max_ops, sizeof(aim_sym_op));
    out->atom_perm_buf = (n_atoms > 0) ? (int32_t *)calloc((size_t)max_ops * (size_t)n_atoms, sizeof(int32_t)) : NULL;
    if (!out->ops || (n_atoms > 0 && !out->atom_perm_buf)) {
        aim_sym_group_free(out);
        return AIM_ERR_NOMEM;
    }

    /* Seed with identity op 0 */
    double I9[9] = {1,0,0, 0,1,0, 0,0,1};
    memcpy(out->ops[0].R, I9, sizeof(I9));
    out->ops[0].det = 1.0;
    out->ops[0].is_identity = 1;
    out->ops[0].inv_op = 0;
    if (n_atoms > 0) {
        out->ops[0].atom_perm = out->atom_perm_buf;
        for (int32_t a = 0; a < n_atoms; ++a) out->ops[0].atom_perm[a] = a;
    }
    out->n_ops = 1;

    /* Two operations that move every atom by less than the geometric tolerance of each other are one operation at that
     * tolerance. Their matrices differ by about geom_tol over the extent of the molecule, which is below the 1e-5 that
     * tells exact operations apart for the default geom_tol of 1e-7, and is not below it for a loose one: the refined
     * fits of a nearly symmetric geometry (1e-4 bohr off, geom_tol 1e-3) are rotations by 120 degrees and an error of
     * 5e-5, and their products are rotations by that error, which a fixed 1e-5 counts as new operations without end
     * (146 and 256 operations for ammonia). */
    double rmax = 0.0;
    for (int32_t a = 0; a < n_atoms; ++a) {
        const double dx = atom_xyz[3 * a + 0] - com[0], dy = atom_xyz[3 * a + 1] - com[1], dz = atom_xyz[3 * a + 2] - com[2];
        const double r = sqrt(dx * dx + dy * dy + dz * dz);
        if (r > rmax) rmax = r;
    }
    const double dup_tol = fmax(1e-5, 4.0 * geom_tol / fmax(rmax, 1.0));
    out->op_tol = dup_tol;

    int32_t tmp_perm_stack[4096];
    int32_t *tmp_perm = tmp_perm_stack;
    int32_t *tmp_perm_heap = NULL;
    if (n_atoms > 4096) {
        tmp_perm_heap = (int32_t *)calloc((size_t)n_atoms, sizeof(int32_t));
        if (!tmp_perm_heap) { aim_sym_group_free(out); return AIM_ERR_NOMEM; }
        tmp_perm = tmp_perm_heap;
    }

    for (int32_t c = 0; c < cands->count; ++c) {
        double Rref[9];
        if (!sym_check_geom_op(atomic_Z_opt, masses_opt, efield_opt, bfield_opt,
                               n_atoms, atom_xyz, com, cands->mats[c],
                               geom_tol, state_tol, Rref, tmp_perm)) {
            continue;
        }
        int dup = 0;
        for (int32_t k = 0; k < out->n_ops; ++k) {
            if (sym_mat3_diff_inf(out->ops[k].R, Rref) < dup_tol) { dup = 1; break; }
        }
        if (dup) continue;
        if (out->n_ops >= AIM_SYM_MAX_OPS) break;
        aim_sym_op *op = &out->ops[out->n_ops];
        memcpy(op->R, Rref, sizeof(Rref));
        op->det = sym_det3(Rref) >= 0.0 ? 1.0 : -1.0;
        op->is_mirror = sym_classify_mirror(Rref, op->mirror_n);
        if (n_atoms > 0) {
            op->atom_perm = out->atom_perm_buf + (size_t)out->n_ops * (size_t)n_atoms;
            memcpy(op->atom_perm, tmp_perm, (size_t)n_atoms * sizeof(int32_t));
        }
        ++out->n_ops;
    }

    /* Take multiplicative group closure over accepted elements (up to AIM_SYM_MAX_OPS) */
    for (int32_t i = 0; i < out->n_ops; ++i) {
        for (int32_t j = 0; j < out->n_ops; ++j) {
            if (out->n_ops >= AIM_SYM_MAX_OPS) break;
            double P[9];
            sym_mul3x3(out->ops[i].R, out->ops[j].R, P);
            sym_polar_orthogonalize(P);
            int dup = 0;
            for (int32_t k = 0; k < out->n_ops; ++k) {
                if (sym_mat3_diff_inf(out->ops[k].R, P) < dup_tol) { dup = 1; break; }
            }
            if (dup) continue;
            double Rref[9];
            if (!sym_check_geom_op(atomic_Z_opt, masses_opt, efield_opt, bfield_opt,
                                   n_atoms, atom_xyz, com, P,
                                   geom_tol, state_tol, Rref, tmp_perm)) {
                continue;
            }
            aim_sym_op *op = &out->ops[out->n_ops];
            memcpy(op->R, Rref, sizeof(Rref));
            op->det = sym_det3(Rref) >= 0.0 ? 1.0 : -1.0;
            op->is_mirror = sym_classify_mirror(Rref, op->mirror_n);
            if (n_atoms > 0) {
                op->atom_perm = out->atom_perm_buf + (size_t)out->n_ops * (size_t)n_atoms;
                memcpy(op->atom_perm, tmp_perm, (size_t)n_atoms * sizeof(int32_t));
            }
            ++out->n_ops;
        }
        if (out->n_ops >= AIM_SYM_MAX_OPS) break;
    }

    free(tmp_perm_heap);

    /* Link inverses and centrosymmetry */
    double negI[9] = {-1,0,0, 0,-1,0, 0,0,-1};
    out->is_centrosym = 0;
    for (int32_t k = 0; k < out->n_ops; ++k) {
        if (sym_mat3_diff_inf(out->ops[k].R, negI) < 1e-5) out->is_centrosym = 1;
        double Rt[9] = {
            out->ops[k].R[0], out->ops[k].R[3], out->ops[k].R[6],
            out->ops[k].R[1], out->ops[k].R[4], out->ops[k].R[7],
            out->ops[k].R[2], out->ops[k].R[5], out->ops[k].R[8]
        };
        out->ops[k].inv_op = k;
        double best_err = 1e9;
        for (int32_t m = 0; m < out->n_ops; ++m) {
            double err = sym_mat3_diff_inf(out->ops[m].R, Rt);
            if (err < best_err) { best_err = err; out->ops[k].inv_op = m; }
        }
    }

    aim_sym_assign_label(out);
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_sym_detect_atoms(
    const double *atomic_Z_opt,
    const double *masses_opt,
    const double *efield_opt,
    const double *bfield_opt,
    int32_t n_atoms,
    const double *atom_xyz,
    double geom_tol,
    double state_tol,
    aim_sym_group *out)
{
    if (!out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    if (geom_tol <= 0.0 || !isfinite(geom_tol)) geom_tol = 1e-7;
    if (state_tol <= 0.0 || !isfinite(state_tol)) state_tol = 1e-8;

    sym_cand_list *cands = (sym_cand_list *)calloc(1, sizeof(*cands));
    if (!cands) return AIM_ERR_NOMEM;
    double com[3] = {0.0, 0.0, 0.0};
    double I9[9] = {1,0,0, 0,1,0, 0,0,1};
    double negI[9] = {-1,0,0, 0,-1,0, 0,0,-1};
    sym_cand_push(cands, I9);

    if (n_atoms <= 0 || !atom_xyz) {
        int32_t rc = sym_finalize_group_from_candidates(
            cands, atomic_Z_opt, masses_opt, efield_opt, bfield_opt,
            0, NULL, com, geom_tol, state_tol, 0, 0, NULL, out);
        free(cands);
        return rc;
    }

    for (int32_t a = 0; a < n_atoms; ++a) {
        com[0] += atom_xyz[3 * a + 0];
        com[1] += atom_xyz[3 * a + 1];
        com[2] += atom_xyz[3 * a + 2];
    }
    com[0] /= (double)n_atoms;
    com[1] /= (double)n_atoms;
    com[2] /= (double)n_atoms;

    if (n_atoms == 1) {
        double basis[9] = {1,0,0, 0,1,0, 0,0,1};
        double axis_hint[3] = {0.0, 0.0, 0.0};
        int have_axis = 0;
        if (efield_opt && sym_norm3(efield_opt) > 1e-12) {
            memcpy(axis_hint, efield_opt, sizeof(axis_hint));
            have_axis = sym_normalize3(axis_hint);
        } else if (bfield_opt && sym_norm3(bfield_opt) > 1e-12) {
            memcpy(axis_hint, bfield_opt, sizeof(axis_hint));
            have_axis = sym_normalize3(axis_hint);
        }
        if (have_axis) sym_orthonormal_basis_from_z(axis_hint, basis);
        double F[9];
        memcpy(F, basis, sizeof(F));
        /* Full Oh subgroup (48 ops) in rotated frame F^T * P * F */
        for (int p0 = 0; p0 < 3; ++p0) {
            for (int p1 = 0; p1 < 3; ++p1) {
                if (p1 == p0) continue;
                int p2 = 3 - p0 - p1;
                for (int s0 = -1; s0 <= 1; s0 += 2) {
                    for (int s1 = -1; s1 <= 1; s1 += 2) {
                        for (int s2 = -1; s2 <= 1; s2 += 2) {
                            double P[9] = {0};
                            P[0 * 3 + p0] = (double)s0;
                            P[1 * 3 + p1] = (double)s1;
                            P[2 * 3 + p2] = (double)s2;
                            double Ft[9] = {F[0],F[3],F[6], F[1],F[4],F[7], F[2],F[5],F[8]};
                            double tmp[9], Rw[9];
                            sym_mul3x3(P, F, tmp);
                            sym_mul3x3(Ft, tmp, Rw);
                            sym_cand_push(cands, Rw);
                        }
                    }
                }
            }
        }
        int32_t rc = sym_finalize_group_from_candidates(
            cands, atomic_Z_opt, masses_opt, efield_opt, bfield_opt,
            n_atoms, atom_xyz, com, geom_tol, state_tol,
            have_axis ? 1 : 0, have_axis ? 1 : 0, have_axis ? axis_hint : NULL, out);
        free(cands);
        return rc;
    }

    /* Compute inertia/covariance tensor around COM */
    double M[9] = {0};
    double max_r = 0.0;
    for (int32_t a = 0; a < n_atoms; ++a) {
        double dx = atom_xyz[3 * a + 0] - com[0];
        double dy = atom_xyz[3 * a + 1] - com[1];
        double dz = atom_xyz[3 * a + 2] - com[2];
        double r2 = dx * dx + dy * dy + dz * dz;
        if (sqrt(r2) > max_r) max_r = sqrt(r2);
        M[0] += dx * dx; M[1] += dx * dy; M[2] += dx * dz;
        M[3] += dy * dx; M[4] += dy * dy; M[5] += dy * dz;
        M[6] += dz * dx; M[7] += dz * dy; M[8] += dz * dz;
    }
    double evals[3], evecs[9];
    aim_jacobi_sym(3, M, evals, evecs); /* evals ascending: columns evecs[0..2] */
    double scale_eig = evals[2] > 1e-16 ? evals[2] : 1.0;
    int32_t rank = 0;
    for (int k = 0; k < 3; ++k) {
        if (evals[k] > 1e-12 * scale_eig && sqrt(evals[k] / (double)n_atoms) > geom_tol * 2.0) {
            ++rank;
        }
    }

    sym_cand_push(cands, negI);

    if (rank == 1) {
        /* Collinear geometry along dominant eigenvector (col 2) */
        double ax[3] = {evecs[2], evecs[5], evecs[8]};
        sym_normalize3(ax);
        double F[9];
        sym_orthonormal_basis_from_z(ax, F);
        /* Add discrete C4v/D4h/Oh-aligned candidates around molecular axis */
        static const double angles[8] = {0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75};
        double perp_n[3] = {F[0], F[1], F[2]};
        double sig_v[9], sig_h[9];
        sym_reflection_mat(perp_n, sig_v);
        sym_reflection_mat(ax, sig_h);
        for (int a = 0; a < 8; ++a) {
            double Rz[9], Rtmp[9];
            sym_axis_angle_rot(ax, angles[a] * M_PI, Rz);
            sym_cand_push(cands, Rz);
            sym_mul3x3(sig_v, Rz, Rtmp);
            sym_cand_push(cands, Rtmp);
            sym_mul3x3(sig_h, Rz, Rtmp);
            sym_cand_push(cands, Rtmp);
            sym_mul3x3(sig_h, sig_v, Rtmp);
            double Rtmp2[9];
            sym_mul3x3(Rtmp, Rz, Rtmp2);
            sym_cand_push(cands, Rtmp2);
        }
        int32_t rc = sym_finalize_group_from_candidates(
            cands, atomic_Z_opt, masses_opt, efield_opt, bfield_opt,
            n_atoms, atom_xyz, com, geom_tol, state_tol,
            1, 1, ax, out);
        free(cands);
        return rc;
    }

    if (rank == 2) {
        /* Planar molecule: col 0 is normal to molecular plane */
        double plane_n[3] = {evecs[0], evecs[3], evecs[6]};
        sym_normalize3(plane_n);
        double sig_h[9];
        sym_reflection_mat(plane_n, sig_h);
        sym_cand_push(cands, sig_h);

        /* Find smallest-radius non-COM shell of atoms and generate all rotations/mirrors mapping ref->partner */
        int32_t ref_a = -1;
        double min_r = DBL_MAX;
        for (int32_t a = 0; a < n_atoms; ++a) {
            double dx = atom_xyz[3 * a + 0] - com[0];
            double dy = atom_xyz[3 * a + 1] - com[1];
            double dz = atom_xyz[3 * a + 2] - com[2];
            double r = sqrt(dx * dx + dy * dy + dz * dz);
            if (r > geom_tol * 4.0 && r < min_r) { min_r = r; ref_a = a; }
        }
        if (ref_a >= 0) {
            double pa[3] = {atom_xyz[3 * ref_a + 0] - com[0],
                            atom_xyz[3 * ref_a + 1] - com[1],
                            atom_xyz[3 * ref_a + 2] - com[2]};
            double na[3] = {pa[0], pa[1], pa[2]};
            sym_normalize3(na);
            for (int32_t b = 0; b < n_atoms; ++b) {
                if (atomic_Z_opt && fabs(atomic_Z_opt[ref_a] - atomic_Z_opt[b]) > 1e-9) continue;
                double pb[3] = {atom_xyz[3 * b + 0] - com[0],
                                atom_xyz[3 * b + 1] - com[1],
                                atom_xyz[3 * b + 2] - com[2]};
                double rb = sym_norm3(pb);
                if (fabs(rb - min_r) > geom_tol * 4.0) continue;
                double nb[3] = {pb[0], pb[1], pb[2]};
                sym_normalize3(nb);
                double cr[3];
                sym_cross3(na, nb, cr);
                double phi = atan2(sym_dot3(cr, plane_n), sym_dot3(na, nb));
                double Rrot[9], Rtmp[9];
                sym_axis_angle_rot(plane_n, phi, Rrot);
                sym_cand_push(cands, Rrot);
                sym_mul3x3(sig_h, Rrot, Rtmp);
                sym_cand_push(cands, Rtmp);
                /* Mirror bisecting pa and pb (when distinct) or perpendicular to pa (when same) */
                double mvec[3] = {nb[0] - na[0], nb[1] - na[1], nb[2] - na[2]};
                if (!sym_normalize3(mvec)) {
                    sym_cross3(plane_n, na, mvec);
                    sym_normalize3(mvec);
                }
                double Rm[9];
                sym_reflection_mat(mvec, Rm);
                sym_cand_push(cands, Rm);
                sym_mul3x3(sig_h, Rm, Rtmp);
                sym_cand_push(cands, Rtmp);
            }
        }
        int32_t rc = sym_finalize_group_from_candidates(
            cands, atomic_Z_opt, masses_opt, efield_opt, bfield_opt,
            n_atoms, atom_xyz, com, geom_tol, state_tol,
            0, 0, NULL, out);
        free(cands);
        return rc;
    }

    /* Non-planar 3D (rank == 3):
     * 1. Check all 8 signed inertia eigenframe combinations for asymmetric tops;
     * 2. Always include pair bisectors and shell-triple (a0, a1) -> (b0, b1) frames for Oh/Td/Ih/Dnh/Cnv! */
    for (int s0 = -1; s0 <= 1; s0 += 2) {
        for (int s1 = -1; s1 <= 1; s1 += 2) {
            for (int s2 = -1; s2 <= 1; s2 += 2) {
                double E_s[9], Et[9] = {
                    evecs[0], evecs[3], evecs[6],
                    evecs[1], evecs[4], evecs[7],
                    evecs[2], evecs[5], evecs[8]
                };
                for (int r = 0; r < 3; ++r) {
                    E_s[3 * r + 0] = (double)s0 * evecs[3 * r + 0];
                    E_s[3 * r + 1] = (double)s1 * evecs[3 * r + 1];
                    E_s[3 * r + 2] = (double)s2 * evecs[3 * r + 2];
                }
                double R[9];
                sym_mul3x3(E_s, Et, R);
                sym_cand_push(cands, R);
            }
        }
    }

    /* Pick smallest non-COM shell of equivalent (Z, r) atoms to seed anchor pairs (a0, a1) */
    double *radii = (double *)calloc((size_t)n_atoms, sizeof(double));
    if (!radii) { free(cands); return AIM_ERR_NOMEM; }
    for (int32_t a = 0; a < n_atoms; ++a) {
        double p[3] = {atom_xyz[3 * a + 0] - com[0], atom_xyz[3 * a + 1] - com[1], atom_xyz[3 * a + 2] - com[2]};
        radii[a] = sym_norm3(p);
    }
    int32_t best_a0 = -1, best_shell_cnt = n_atoms + 1;
    double best_r0 = DBL_MAX;
    for (int32_t a = 0; a < n_atoms; ++a) {
        if (radii[a] <= geom_tol * 4.0) continue;
        int32_t cnt = 0;
        for (int32_t b = 0; b < n_atoms; ++b) {
            if (atomic_Z_opt && fabs(atomic_Z_opt[a] - atomic_Z_opt[b]) > 1e-9) continue;
            if (fabs(radii[a] - radii[b]) <= geom_tol * 4.0) ++cnt;
        }
        if (cnt < best_shell_cnt || (cnt == best_shell_cnt && radii[a] < best_r0)) {
            best_shell_cnt = cnt;
            best_r0 = radii[a];
            best_a0 = a;
        }
    }
    int32_t best_a1 = -1;
    int32_t best_s1_cnt = n_atoms + 1;
    double best_d01 = DBL_MAX;
    if (best_a0 >= 0) {
        double p0[3] = {atom_xyz[3 * best_a0 + 0] - com[0],
                        atom_xyz[3 * best_a0 + 1] - com[1],
                        atom_xyz[3 * best_a0 + 2] - com[2]};
        for (int32_t a = 0; a < n_atoms; ++a) {
            if (a == best_a0 || radii[a] <= geom_tol * 4.0) continue;
            double p1[3] = {atom_xyz[3 * a + 0] - com[0],
                            atom_xyz[3 * a + 1] - com[1],
                            atom_xyz[3 * a + 2] - com[2]};
            double cr[3];
            sym_cross3(p0, p1, cr);
            if (sym_norm3(cr) <= 0.05 * radii[best_a0] * radii[a]) continue;
            int32_t cnt = 0;
            for (int32_t b = 0; b < n_atoms; ++b) {
                if (atomic_Z_opt && fabs(atomic_Z_opt[a] - atomic_Z_opt[b]) > 1e-9) continue;
                if (fabs(radii[a] - radii[b]) <= geom_tol * 4.0) ++cnt;
            }
            double dist01 = sqrt((p0[0]-p1[0])*(p0[0]-p1[0]) + (p0[1]-p1[1])*(p0[1]-p1[1]) + (p0[2]-p1[2])*(p0[2]-p1[2]));
            if (cnt < best_s1_cnt || (cnt == best_s1_cnt && dist01 < best_d01)) {
                best_s1_cnt = cnt;
                best_d01 = dist01;
                best_a1 = a;
            }
        }
    }

    if (best_a0 >= 0 && best_a1 >= 0) {
        double p0[3] = {atom_xyz[3 * best_a0 + 0] - com[0],
                        atom_xyz[3 * best_a0 + 1] - com[1],
                        atom_xyz[3 * best_a0 + 2] - com[2]};
        double p1[3] = {atom_xyz[3 * best_a1 + 0] - com[0],
                        atom_xyz[3 * best_a1 + 1] - com[1],
                        atom_xyz[3 * best_a1 + 2] - com[2]};
        double dot01 = sym_dot3(p0, p1);
        double U[9], Ut[9];
        sym_build_frame_from_axes(p0, p1, 0, U);
        for (int r = 0; r < 3; ++r) for (int c = 0; c < 3; ++c) Ut[3 * r + c] = U[3 * c + r];

        for (int32_t b0 = 0; b0 < n_atoms; ++b0) {
            if (atomic_Z_opt && fabs(atomic_Z_opt[best_a0] - atomic_Z_opt[b0]) > 1e-9) continue;
            if (fabs(radii[b0] - radii[best_a0]) > geom_tol * 4.0) continue;
            double q0[3] = {atom_xyz[3 * b0 + 0] - com[0],
                            atom_xyz[3 * b0 + 1] - com[1],
                            atom_xyz[3 * b0 + 2] - com[2]};
            for (int32_t b1 = 0; b1 < n_atoms; ++b1) {
                if (b1 == b0) continue;
                if (atomic_Z_opt && fabs(atomic_Z_opt[best_a1] - atomic_Z_opt[b1]) > 1e-9) continue;
                if (fabs(radii[b1] - radii[best_a1]) > geom_tol * 4.0) continue;
                double q1[3] = {atom_xyz[3 * b1 + 0] - com[0],
                                atom_xyz[3 * b1 + 1] - com[1],
                                atom_xyz[3 * b1 + 2] - com[2]};
                double dq = sym_dot3(q0, q1);
                if (fabs(dq - dot01) > (radii[best_a0] + radii[best_a1] + 1.0) * geom_tol * 8.0) continue;
                for (int flp = 0; flp < 2; ++flp) {
                    double W[9], R[9];
                    sym_build_frame_from_axes(q0, q1, flp, W);
                    sym_mul3x3(W, Ut, R);
                    sym_cand_push(cands, R);
                }
            }
        }
    }
    /* Also add pair-bisector reflection candidates for low-symmetry mirror planes on distinct shells */
    for (int32_t a = 0; a < n_atoms && cands->count < AIM_SYM_MAX_OPS; ++a) {
        for (int32_t b = a + 1; b < n_atoms && cands->count < AIM_SYM_MAX_OPS; ++b) {
            if (atomic_Z_opt && fabs(atomic_Z_opt[a] - atomic_Z_opt[b]) > 1e-9) continue;
            if (fabs(radii[a] - radii[b]) > geom_tol * 4.0) continue;
            double diff[3] = {
                atom_xyz[3 * b + 0] - atom_xyz[3 * a + 0],
                atom_xyz[3 * b + 1] - atom_xyz[3 * a + 1],
                atom_xyz[3 * b + 2] - atom_xyz[3 * a + 2]
            };
            if (!sym_normalize3(diff)) continue;
            double Rm[9];
            sym_reflection_mat(diff, Rm);
            sym_cand_push(cands, Rm);
        }
    }
    free(radii);

    int32_t rc = sym_finalize_group_from_candidates(
        cands, atomic_Z_opt, masses_opt, efield_opt, bfield_opt,
        n_atoms, atom_xyz, com, geom_tol, state_tol, 0, 0, NULL, out);
    free(cands);
    return rc;
}

/* ---- Deterministic off-axis asymmetric probe stencil for quantum-state certification ---- */
static void sym_build_probe_stencil(
    const double com[3], int32_t n_atoms, const double *atom_xyz,
    double **pts_out, int32_t *n_pts_out)
{
    /* Golden-angle asymmetric base offsets around COM + ALL atoms so localized cores or distant dimers are checked */
    static const double dirs[6][3] = {
        { 0.71342189,  0.48219531,  0.50824792},
        {-0.54192837,  0.76184215, -0.35484102},
        { 0.31827461, -0.84192734,  0.43572891},
        {-0.82193451, -0.38271492,  0.42189573},
        { 0.41298374,  0.34182756, -0.84426191},
        {-0.27182818, -0.51928374, -0.81021754}
    };
    static const double radii_com[3] = {0.19, 0.73, 1.87};
    static const double radii_at[4]  = {0.03, 0.19, 0.73, 1.87};
    int32_t n_at_probe = n_atoms < 64 ? n_atoms : 64;
    int32_t max_pts = 6 + 4 * n_at_probe + 4;
    double *pts = (double *)calloc((size_t)max_pts * 3u, sizeof(double));
    if (!pts) { *pts_out = NULL; *n_pts_out = 0; return; }
    int32_t idx = 0;
    for (int k = 0; k < 6; ++k) {
        double r = radii_com[k % 3];
        double dn = sym_norm3(dirs[k]);
        pts[3 * idx + 0] = com[0] + (r / dn) * dirs[k][0];
        pts[3 * idx + 1] = com[1] + (r / dn) * dirs[k][1];
        pts[3 * idx + 2] = com[2] + (r / dn) * dirs[k][2];
        ++idx;
    }
    for (int32_t c = 0; c < n_at_probe; ++c) {
        const double *ctr = atom_xyz + 3 * c;
        for (int k = 0; k < 4; ++k) {
            double r = radii_at[k];
            int d_idx = (k + c) % 6;
            double dn = sym_norm3(dirs[d_idx]);
            pts[3 * idx + 0] = ctr[0] + (r / dn) * dirs[d_idx][0];
            pts[3 * idx + 1] = ctr[1] + (r / dn) * dirs[d_idx][1];
            pts[3 * idx + 2] = ctr[2] + (r / dn) * dirs[d_idx][2];
            ++idx;
        }
    }
    *pts_out = pts;
    *n_pts_out = idx;
}

static int sym_wfn_has_spin_channels(const aim_wfn *wfn)
{
    if (!wfn) return 0;
    if (wfn->has_spin_1rdm && wfn->dm_spin_ao && !aim_wfn_london_active(wfn)) return 1;
    if (wfn->no_spin && wfn->no_C && wfn->no_occ && wfn->n_no > 0) {
        for (int32_t i = 0; i < wfn->n_no; ++i) {
            if (wfn->no_spin[i] == AIM_SPIN_ALPHA || wfn->no_spin[i] == AIM_SPIN_BETA) return 1;
        }
    }
    return 0;
}

static double sym_eval_spin_point(const aim_wfn *wfn, const double *ao_val)
{
    const int32_t nao = wfn->nao;
    if (wfn->has_spin_1rdm && wfn->dm_spin_ao) {
        double sp = 0.0;
        for (int32_t mu = 0; mu < nao; ++mu) {
            double row = 0.0;
            const double *drow = wfn->dm_spin_ao + (size_t)mu * (size_t)nao;
            for (int32_t nu = 0; nu < nao; ++nu) row += drow[nu] * ao_val[nu];
            sp += ao_val[mu] * row;
        }
        return sp;
    }
    if (wfn->no_spin && wfn->no_C && wfn->no_occ) {
        double sp = 0.0;
        for (int32_t i = 0; i < wfn->n_no; ++i) {
            double sgn = (wfn->no_spin[i] == AIM_SPIN_ALPHA) ? 1.0
                       : ((wfn->no_spin[i] == AIM_SPIN_BETA) ? -1.0 : 0.0);
            if (sgn == 0.0 || wfn->no_occ[i] == 0.0) continue;
            const double *cre = wfn->no_C + (size_t)i * (size_t)nao;
            const double *cim = wfn->mo_C_im ? (wfn->mo_C_im + (size_t)i * (size_t)nao) : NULL;
            double vr = 0.0, vi = 0.0;
            for (int32_t mu = 0; mu < nao; ++mu) {
                vr += cre[mu] * ao_val[mu];
                if (cim) vi += cim[mu] * ao_val[mu];
            }
            sp += sgn * wfn->no_occ[i] * (vr * vr + vi * vi);
        }
        return sp;
    }
    return 0.0;
}


/* The spin density sum_i sgn_i n_i |psi_i|^2 of London orbitals at xyz: the orbitals are complex with the phased basis
 * functions (aim_london_apply_jets), whatever their coefficients. NAN where it cannot be formed. */
static double sym_eval_spin_point_london(const aim_wfn *wfn, const double xyz[3])
{
    const int32_t nao = wfn->nao;
    const size_t un = (size_t)nao;
    double *buf = (double *)malloc(3u * un * sizeof(double));
    if (!buf) return NAN;
    if (aim_eval_ao_jet_raw(wfn, xyz, 0, buf) != AIM_OK ||
        aim_london_apply_jets(wfn, xyz, 0, buf, buf + un, buf + 2u * un) != AIM_OK) {
        free(buf);
        return NAN;
    }
    double sp = 0.0;
    for (int32_t i = 0; i < wfn->n_no; ++i) {
        const double sgn = (wfn->no_spin && wfn->no_spin[i] == AIM_SPIN_ALPHA) ? 1.0
                         : ((wfn->no_spin && wfn->no_spin[i] == AIM_SPIN_BETA) ? -1.0 : 0.0);
        if (sgn == 0.0 || wfn->no_occ[i] == 0.0) continue;
        const double *cre = wfn->no_C + (size_t)i * un;
        const double *cim = wfn->mo_C_im ? wfn->mo_C_im + (size_t)i * un : NULL;
        double vr = 0.0, vi = 0.0;
        for (int32_t mu = 0; mu < nao; ++mu) {
            vr += cre[mu] * buf[un + (size_t)mu];
            vi += cre[mu] * buf[2u * un + (size_t)mu];
            if (cim) {
                vr -= cim[mu] * buf[2u * un + (size_t)mu];
                vi += cim[mu] * buf[un + (size_t)mu];
            }
        }
        sp += sgn * wfn->no_occ[i] * (vr * vr + vi * vi);
    }
    free(buf);
    return sp;
}

/* c1^T X_m c2 for cumulant mode m, stored densely or as a factorized orbital pair (NAN if neither). */
static double sym_xc_mode_bilinear(const aim_wfn *wfn, int32_t m, const double *c1, const double *c2)
{
    const int32_t nao = wfn->nao;
    const double *va, *vb;
    double fac;
    if (!wfn->xc_ao_mats && aim_wfn_xc_mode_r1(wfn, m, &va, &vb, &fac)) {
        double a1 = 0.0, b1 = 0.0, a2 = 0.0, b2 = 0.0;
        for (int32_t mu = 0; mu < nao; ++mu) {
            a1 += va[mu] * c1[mu];
            b1 += vb[mu] * c1[mu];
            a2 += va[mu] * c2[mu];
            b2 += vb[mu] * c2[mu];
        }
        return 0.5 * fac * (a1 * b2 + b1 * a2);
    }
    if (!wfn->xc_ao_mats) return NAN;
    const double *X = wfn->xc_ao_mats + (size_t)m * (size_t)nao * (size_t)nao;
    double v = 0.0;
    for (int32_t mu = 0; mu < nao; ++mu) {
        double s = 0.0;
        const double *xrow = X + (size_t)mu * (size_t)nao;
        for (int32_t nu = 0; nu < nao; ++nu) s += xrow[nu] * c2[nu];
        v += c1[mu] * s;
    }
    return v;
}

/* The residual of one operation on the state: for every probe the difference of each observable from the image of its
 * reference, over the tolerance that the observable is held to (a bound that scales with the size of the reference). */
typedef struct sym_resid {
    double  rho, grad;   /* worst relative residuals of the density and of its gradient, as they are quoted */
    double  ratio;       /* worst difference over its bound: the operation passes iff ratio <= 1 */
    int32_t obs;         /* AIM_SYM_OBS_* of that worst ratio */
    int32_t gross;       /* a residual a million times its bound ended the evaluation: the numbers are lower bounds */
} sym_resid;

static void sym_resid_init(sym_resid *r)
{
    r->rho = 0.0; r->grad = 0.0; r->ratio = 0.0; r->obs = AIM_SYM_OBS_RHO; r->gross = 0;
}

static void sym_resid_note(sym_resid *r, int32_t obs, double diff, double bound)
{
    const double ratio = isfinite(diff) ? diff / bound : INFINITY;
    if (ratio > r->ratio) { r->ratio = ratio; r->obs = obs; }
    if (ratio > 1e6) r->gross = 1;
}

/* A gross failure stops the evaluation: the report then carries lower bounds. A passing operation, and one that is
 * rejected within a factor 1e6 of its tolerance, is measured on every probe. */
static int sym_verify_wfn_op(
    const aim_wfn *wfn, const double com[3], const double R[9], const int32_t *atom_perm,
    int32_t n_pts, const double *pts, const double *rho_ref, const double *grad_ref,
    const double *hess_ref, const double *G_ref, const double *K_ref,
    const double *spin_ref, const double *curr_ref, const double *ao_ref,
    const double *rho1_pair_ref, const double *xc_pair_ref, double field_tol, double state_tol,
    double *ao_scratch, double *ao_tmp, double *ao_rot, sym_resid *res)
{
    sym_resid local;
    if (!res) res = &local;
    sym_resid_init(res);
    if (wfn->nuclear_vel) {
        for (int32_t a = 0; a < wfn->n_atoms; ++a) {
            int32_t b = atom_perm[a];
            const double *va = wfn->nuclear_vel + 3 * a;
            const double *vb = wfn->nuclear_vel + 3 * b;
            double Rva[3];
            sym_mat3_vec(R, va, Rva);
            double nva = sym_norm3(va);
            double d = sqrt((Rva[0]-vb[0])*(Rva[0]-vb[0]) + (Rva[1]-vb[1])*(Rva[1]-vb[1]) + (Rva[2]-vb[2])*(Rva[2]-vb[2]));
            sym_resid_note(res, AIM_SYM_OBS_FRAME, d, field_tol * (1.0 + nva));
        }
    }
    if (wfn->em_has_vec_potential) {
        double RA[3];
        sym_mat3_vec(R, wfn->em_vec_potential, RA);
        double nA = sym_norm3(wfn->em_vec_potential);
        double d = sqrt((RA[0]-wfn->em_vec_potential[0])*(RA[0]-wfn->em_vec_potential[0]) +
                        (RA[1]-wfn->em_vec_potential[1])*(RA[1]-wfn->em_vec_potential[1]) +
                        (RA[2]-wfn->em_vec_potential[2])*(RA[2]-wfn->em_vec_potential[2]));
        sym_resid_note(res, AIM_SYM_OBS_FRAME, d, field_tol * (1.0 + nA));
    }
    if (wfn->em_has_gauge_origin && !wfn->em_london_giao && sym_norm3(wfn->ext_bfield) > 1e-12) {
        double g0[3] = {wfn->em_gauge_origin[0]-com[0], wfn->em_gauge_origin[1]-com[1], wfn->em_gauge_origin[2]-com[2]};
        double Rg0[3];
        sym_mat3_vec(R, g0, Rg0);
        double d = sqrt((Rg0[0]-g0[0])*(Rg0[0]-g0[0]) + (Rg0[1]-g0[1])*(Rg0[1]-g0[1]) + (Rg0[2]-g0[2])*(Rg0[2]-g0[2]));
        sym_resid_note(res, AIM_SYM_OBS_FRAME, d, field_tol * (1.0 + sym_norm3(g0)));
    }
    if (res->gross) return 0;

    const int32_t nao = wfn->nao;
    /* London orbitals: the one-electron and pair densities are those of real Gaussians, and have no phases to test */
    const int london = aim_wfn_london_active(wfn);
    int32_t n_pair_check = london ? 0 : (n_pts < 12 ? n_pts : 12);
    for (int32_t q = 0; q < n_pts && !res->gross; ++q) {
        const double *x = pts + 3 * q;
        double d_in[3] = {x[0] - com[0], x[1] - com[1], x[2] - com[2]};
        double Rd[3];
        sym_mat3_vec(R, d_in, Rd);
        double xp[3] = {com[0] + Rd[0], com[1] + Rd[1], com[2] + Rd[2]};

        double rho = 0.0, g[3] = {0}, H[9] = {0}, lap = 0.0, Gv = 0.0, Kv = 0.0;
        aim_eval_density_point_buf(wfn, xp, 2, ao_scratch, &rho, g, H, &lap, &Gv, &Kv);
        {
            const double d_rho = fabs(rho - rho_ref[q]);
            const double scale = 1.0 + fabs(rho_ref[q]);
            if (d_rho / scale > res->rho) res->rho = d_rho / scale;
            sym_resid_note(res, AIM_SYM_OBS_RHO, d_rho, state_tol * scale);
        }
        double Rg[3];
        sym_mat3_vec(R, grad_ref + 3 * q, Rg);
        double gn = sym_norm3(grad_ref + 3 * q);
        double gd = sqrt((g[0]-Rg[0])*(g[0]-Rg[0]) + (g[1]-Rg[1])*(g[1]-Rg[1]) + (g[2]-Rg[2])*(g[2]-Rg[2]));
        if (gd / (1.0 + gn) > res->grad) res->grad = gd / (1.0 + gn);
        sym_resid_note(res, AIM_SYM_OBS_GRAD, gd, state_tol * 10.0 * (1.0 + gn));
        double RH[9], HRt[9];
        sym_mul3x3(R, hess_ref + 9 * q, RH);
        double Rt[9] = {R[0],R[3],R[6], R[1],R[4],R[7], R[2],R[5],R[8]};
        sym_mul3x3(RH, Rt, HRt);
        double hscale = 1.0;
        for (int m = 0; m < 9; ++m) hscale += fabs(hess_ref[9 * q + m]);
        sym_resid_note(res, AIM_SYM_OBS_HESS, sym_mat3_diff_inf(H, HRt), state_tol * 100.0 * hscale);
        sym_resid_note(res, AIM_SYM_OBS_G, fabs(Gv - G_ref[q]), state_tol * 10.0 * (1.0 + fabs(G_ref[q])));
        sym_resid_note(res, AIM_SYM_OBS_K, fabs(Kv - K_ref[q]), state_tol * 10.0 * (1.0 + fabs(K_ref[q])));

        if ((wfn->mo_C_im || london) && curr_ref) {
            double r2, g2[3], j2[3] = {0}, divj2 = 0.0;
            if (aim_eval_wfn_current_point(wfn, wfn->em_time_au, xp, ao_scratch, &r2, g2, j2, &divj2) != AIM_OK) {
                res->ratio = INFINITY; res->obs = AIM_SYM_OBS_CURRENT; res->gross = 1;
                return 0;
            }
            double Rj[3];
            sym_mat3_vec(R, curr_ref + 3 * q, Rj);
            double jd = sqrt((j2[0]-Rj[0])*(j2[0]-Rj[0]) + (j2[1]-Rj[1])*(j2[1]-Rj[1]) + (j2[2]-Rj[2])*(j2[2]-Rj[2]));
            sym_resid_note(res, AIM_SYM_OBS_CURRENT, jd, state_tol * 10.0 * (1.0 + sym_norm3(curr_ref + 3 * q)));
        }

        const int check_spin = sym_wfn_has_spin_channels(wfn) && spin_ref != NULL;
        if (london && check_spin) {
            const double sp = sym_eval_spin_point_london(wfn, xp);
            sym_resid_note(res, AIM_SYM_OBS_SPIN, fabs(sp - spin_ref[q]), state_tol * (1.0 + fabs(spin_ref[q])));
        } else if (check_spin || q < n_pair_check) {
            if (aim_eval_ao_jet(wfn, xp, 0, ao_tmp) != AIM_OK) {
                res->ratio = INFINITY; res->obs = AIM_SYM_OBS_RHO; res->gross = 1;
                return 0;
            }
            if (check_spin) {
                double sp = sym_eval_spin_point(wfn, ao_tmp);
                sym_resid_note(res, AIM_SYM_OBS_SPIN, fabs(sp - spin_ref[q]), state_tol * (1.0 + fabs(spin_ref[q])));
            }
            if (q < n_pair_check) {
                memcpy(ao_rot + (size_t)q * (size_t)nao, ao_tmp, (size_t)nao * sizeof(double));
            }
        }
    }
    if (res->gross) return 0;

    /* Check two-point 1-RDM rho1(x, y) and XC/cumulant pair density rho_xc(x, y) invariance */
    if (wfn->dm1_ao && n_pair_check >= 2) {
        for (int32_t q = 0; q < n_pair_check; ++q) {
            int32_t q2 = (q + 5) % n_pair_check;
            const double *c1 = ao_rot + (size_t)q * (size_t)nao;
            const double *c2 = ao_rot + (size_t)q2 * (size_t)nao;
            double rho1_p = 0.0;
            for (int32_t mu = 0; mu < nao; ++mu) {
                double s = 0.0;
                const double *drow = wfn->dm1_ao + (size_t)mu * (size_t)nao;
                for (int32_t nu = 0; nu < nao; ++nu) s += drow[nu] * c2[nu];
                rho1_p += c1[mu] * s;
            }
            sym_resid_note(res, AIM_SYM_OBS_RHO1, fabs(rho1_p - rho1_pair_ref[q]),
                           state_tol * 10.0 * (1.0 + fabs(rho1_pair_ref[q])));

            if (wfn->n_xc_modes > 0 && wfn->xc_lambdas && xc_pair_ref) {
                double xc_p = 0.0;
                for (int32_t m = 0; m < wfn->n_xc_modes; ++m) {
                    double v = sym_xc_mode_bilinear(wfn, m, c1, c2);
                    xc_p += wfn->xc_lambdas[m] * v * v;
                }
                /* modes that the wavefunction does not carry in either form (a density-fitted cartoon) have no pair density to
                 * test: the observable is not measured, and the operation is judged on the others */
                if (isfinite(xc_p) && isfinite(xc_pair_ref[q])) {
                    sym_resid_note(res, AIM_SYM_OBS_PAIR, fabs(xc_p - xc_pair_ref[q]),
                                   state_tol * 10.0 * (1.0 + fabs(xc_pair_ref[q])));
                }
            }
        }
    }
    (void)ao_ref;
    return res->ratio <= 1.0;
}

static void sym_prune_ops_and_reclose(aim_sym_group *grp, const uint8_t *keep_mask)
{
    int32_t w = 0;
    for (int32_t k = 0; k < grp->n_ops; ++k) {
        if (!keep_mask[k] && k != 0) continue;
        if (w != k) {
            grp->ops[w] = grp->ops[k];
            if (grp->n_atoms > 0 && grp->atom_perm_buf) {
                memmove(grp->atom_perm_buf + (size_t)w * (size_t)grp->n_atoms,
                        grp->atom_perm_buf + (size_t)k * (size_t)grp->n_atoms,
                        (size_t)grp->n_atoms * sizeof(int32_t));
                grp->ops[w].atom_perm = grp->atom_perm_buf + (size_t)w * (size_t)grp->n_atoms;
            }
        }
        ++w;
    }
    grp->n_ops = w;
    double negI[9] = {-1,0,0, 0,-1,0, 0,0,-1};
    grp->is_centrosym = 0;
    for (int32_t k = 0; k < grp->n_ops; ++k) {
        if (sym_mat3_diff_inf(grp->ops[k].R, negI) < 1e-5) grp->is_centrosym = 1;
        double Rt[9] = {
            grp->ops[k].R[0], grp->ops[k].R[3], grp->ops[k].R[6],
            grp->ops[k].R[1], grp->ops[k].R[4], grp->ops[k].R[7],
            grp->ops[k].R[2], grp->ops[k].R[5], grp->ops[k].R[8]
        };
        grp->ops[k].inv_op = k;
        double best_err = 1e9;
        for (int32_t m = 0; m < grp->n_ops; ++m) {
            double err = sym_mat3_diff_inf(grp->ops[m].R, Rt);
            if (err < best_err) { best_err = err; grp->ops[k].inv_op = m; }
        }
    }
    aim_sym_assign_label(grp);
}

/* A short name for the report: E, i, sigma, C<n> (n the order of the element), S<n> (the rotoreflection angle 2 pi / n). */
static void sym_op_name(const aim_sym_op *op, char *buf, size_t cap)
{
    if (op->is_identity) { snprintf(buf, cap, "E"); return; }
    const double tr = op->R[0] + op->R[4] + op->R[8];
    if (op->det > 0.0) {
        snprintf(buf, cap, "C%d", (int)sym_element_order(op->R));
        return;
    }
    if (op->is_mirror) { snprintf(buf, cap, "sigma"); return; }
    if (fabs(tr + 3.0) < 1e-4) { snprintf(buf, cap, "i"); return; }
    /* R = -P with P a proper rotation by psi: R is the rotoreflection S(pi - psi) about the same axis */
    const double ca = fmax(-1.0, fmin(1.0, 0.5 * (-tr - 1.0)));
    const double phi = M_PI - acos(ca);
    snprintf(buf, cap, "S%d", phi > 1e-6 ? (int)floor(2.0 * M_PI / phi + 0.5) : 0);
}

AIM_INTERNAL void aim_sym_op_label(const aim_sym_op *op, char *buf, size_t cap)
{
    sym_op_name(op, buf, cap);
}

/* A centre that nothing of the declared state can see: no nuclear charge (a point charge has one), no basis function and no
 * <EDF> term on it, and no velocity. The certificate looks at the other centres only, so an unused ghost does not lower the group
 * of the molecule; a ghost that carries basis functions (a counterpoise ghost) is part of the declared geometry and stays in it,
 * and so does every centre when none of them would. live[a] = 1 for a centre that stays; the return value is how many. */
static int32_t sym_wfn_live_centres(const aim_wfn *wfn, uint8_t *live)
{
    const int32_t nat = wfn->n_atoms;
    int32_t n_live = nat;
    for (int32_t a = 0; a < nat; ++a) live[a] = 1u;
    if (!wfn->atomic_Z || !wfn->atom_xyz) return n_live;
    const int32_t n_terms = wfn->ao_term_off ? wfn->ao_term_off[wfn->nao] : 0;
    const double near_tol = 1e-9;
    for (int32_t a = 0; a < nat; ++a) {
        if (wfn->atomic_Z[a] != 0.0) continue;
        const double *c = wfn->atom_xyz + 3 * (size_t)a;
        int carries = 0;
        if (wfn->nuclear_vel) {
            const double *v = wfn->nuclear_vel + 3 * (size_t)a;
            carries = v[0] != 0.0 || v[1] != 0.0 || v[2] != 0.0;
        }
        for (int32_t t = 0; t < n_terms && !carries; ++t) {
            const double *x = wfn->terms[t].center;
            carries = fabs(x[0] - c[0]) <= near_tol && fabs(x[1] - c[1]) <= near_tol && fabs(x[2] - c[2]) <= near_tol;
        }
        for (int32_t t = 0; t < wfn->n_edf && wfn->edf_terms && !carries; ++t) {
            const double *x = wfn->edf_terms[t].center;
            carries = fabs(x[0] - c[0]) <= near_tol && fabs(x[1] - c[1]) <= near_tol && fabs(x[2] - c[2]) <= near_tol;
        }
        if (!carries) { live[a] = 0u; --n_live; }
    }
    if (n_live < 1) {
        for (int32_t a = 0; a < nat; ++a) live[a] = 1u;
        n_live = nat;
    }
    return n_live;
}

/* The operations were found for the live centres only: give each the permutation of all of them, with an inert centre mapped to
 * itself, so that atom_perm is indexed by the atoms of the wavefunction as everywhere else. */
static int32_t sym_expand_atom_perms(aim_sym_group *grp, int32_t n_atoms, const int32_t *live_index)
{
    const int32_t n_live = grp->n_atoms;
    if (grp->n_ops < 1 || n_live < 1 || n_atoms < n_live) return AIM_ERR_ARG;
    if ((size_t)grp->n_ops > SIZE_MAX / (size_t)n_atoms / sizeof(int32_t)) return AIM_ERR_RANGE;
    int32_t *full = (int32_t *)malloc((size_t)grp->n_ops * (size_t)n_atoms * sizeof(int32_t));
    if (!full) return AIM_ERR_NOMEM;
    for (int32_t k = 0; k < grp->n_ops; ++k) {
        int32_t *row = full + (size_t)k * (size_t)n_atoms;
        for (int32_t a = 0; a < n_atoms; ++a) row[a] = a;
        const int32_t *src = grp->ops[k].atom_perm;
        for (int32_t i = 0; src && i < n_live; ++i) row[live_index[i]] = live_index[src[i]];
    }
    free(grp->atom_perm_buf);
    grp->atom_perm_buf = full;
    for (int32_t k = 0; k < grp->n_ops; ++k) grp->ops[k].atom_perm = full + (size_t)k * (size_t)n_atoms;
    grp->n_atoms = n_atoms;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_sym_certify_wfn(
    const aim_wfn *wfn,
    double geom_tol,
    double field_tol,
    double density_tol,
    aim_sym_group *found_out,
    aim_sym_op_report *reports)
{
    if (!found_out) return AIM_ERR_ARG;
    memset(found_out, 0, sizeof(*found_out));
    if (!wfn) return AIM_ERR_ARG;

    /* the geometry that the group is found for: the live centres, which are all of them unless some centre is inert */
    int32_t n_geo = wfn->n_atoms;
    const double *xyz_geo = wfn->atom_xyz;
    double *xyz_live = NULL;
    uint8_t *live = (uint8_t *)malloc((size_t)(wfn->n_atoms > 0 ? wfn->n_atoms : 1));
    if (!live) return AIM_ERR_NOMEM;
    const int32_t n_live = sym_wfn_live_centres(wfn, live);
    int32_t rc = AIM_OK;
    /* the nuclear Gaussian exponents travel as the per-atom label that a symmetry operation must preserve (the label of the
     * live centres only, in their order, when some centre is inert) */
    if (n_live < wfn->n_atoms) {
        double *z_live = (double *)malloc((size_t)n_live * sizeof(double));
        double *zeta_live = wfn->nuclear_zeta ? (double *)malloc((size_t)n_live * sizeof(double)) : NULL;
        int32_t *live_index = (int32_t *)malloc((size_t)n_live * sizeof(int32_t));
        xyz_live = (double *)malloc(3u * (size_t)n_live * sizeof(double));
        if (!z_live || !live_index || !xyz_live || (wfn->nuclear_zeta && !zeta_live)) {
            free(z_live); free(zeta_live); free(live_index); free(xyz_live); free(live);
            return AIM_ERR_NOMEM;
        }
        int32_t i = 0;
        for (int32_t a = 0; a < wfn->n_atoms; ++a) {
            if (!live[a]) continue;
            z_live[i] = wfn->atomic_Z[a];
            if (zeta_live) zeta_live[i] = wfn->nuclear_zeta[a];
            memcpy(xyz_live + 3 * (size_t)i, wfn->atom_xyz + 3 * (size_t)a, 3u * sizeof(double));
            live_index[i++] = a;
        }
        rc = aim_sym_detect_atoms(z_live, zeta_live, wfn->ext_efield, wfn->ext_bfield, n_live, xyz_live, geom_tol, field_tol, found_out);
        if (rc == AIM_OK) rc = sym_expand_atom_perms(found_out, wfn->n_atoms, live_index);
        if (rc != AIM_OK) aim_sym_group_free(found_out);
        free(z_live);
        free(zeta_live);
        free(live_index);
        n_geo = n_live;
        xyz_geo = xyz_live;
    } else {
        rc = aim_sym_detect_atoms(wfn->atomic_Z, wfn->nuclear_zeta, wfn->ext_efield, wfn->ext_bfield, wfn->n_atoms, wfn->atom_xyz,
                                  geom_tol, field_tol, found_out);
    }
    free(live);
    if (rc != AIM_OK) { free(xyz_live); return rc; }
    const int32_t n_found = found_out->n_ops;
    if (reports) {
        for (int32_t k = 0; k < n_found; ++k) {
            memset(&reports[k], 0, sizeof(reports[k]));
            reports[k].found_index = k;
            reports[k].kept = (k == 0);
            reports[k].worst_obs = AIM_SYM_OBS_RHO;
            sym_op_name(&found_out->ops[k], reports[k].name, sizeof(reports[k].name));
        }
    }
    if (n_found <= 1) { free(xyz_live); return AIM_OK; }
#ifdef FE_TONEAREST
    if (fegetround() != FE_TONEAREST) {
        /* the certificate is not evaluated: nothing is certified but the identity */
        if (reports) {
            for (int32_t k = 1; k < n_found; ++k) { reports[k].ratio = INFINITY; reports[k].lower_bound = 1; }
        }
        found_out->is_linear = 0;
        found_out->is_axial_exact = 0;
        free(xyz_live);
        return AIM_OK;
    }
#endif

    double *pts = NULL;
    int32_t n_pts = 0;
    sym_build_probe_stencil(found_out->com, n_geo, xyz_geo, &pts, &n_pts);
    free(xyz_live);
    if (!pts || n_pts <= 0) { free(pts); aim_sym_group_free(found_out); return AIM_ERR_NOMEM; }

    const int32_t nao = wfn->nao;
    const int have_spin = sym_wfn_has_spin_channels(wfn);
    const int london = aim_wfn_london_active(wfn);
    int32_t n_pair_check = london ? 0 : (n_pts < 12 ? n_pts : 12);
    size_t ao_sc_len = (size_t)(nao > 0 ? nao : 1) * 10u + 256u;
    double *ao_scratch = (double *)calloc(ao_sc_len, sizeof(double));
    double *rho_ref = (double *)calloc((size_t)n_pts, sizeof(double));
    double *grad_ref = (double *)calloc((size_t)n_pts * 3u, sizeof(double));
    double *hess_ref = (double *)calloc((size_t)n_pts * 9u, sizeof(double));
    double *G_ref = (double *)calloc((size_t)n_pts, sizeof(double));
    double *K_ref = (double *)calloc((size_t)n_pts, sizeof(double));
    double *spin_ref = have_spin ? (double *)calloc((size_t)n_pts, sizeof(double)) : NULL;
    double *curr_ref = (wfn->mo_C_im || london) ? (double *)calloc((size_t)n_pts * 3u, sizeof(double)) : NULL;
    const size_t n_pair_alloc = (size_t)(n_pair_check > 0 ? n_pair_check : 1);
    double *ao_ref = (double *)calloc(n_pair_alloc * (size_t)(nao > 0 ? nao : 1), sizeof(double));
    double *ao_rot = (double *)calloc(n_pair_alloc * (size_t)(nao > 0 ? nao : 1), sizeof(double));
    double *ao_tmp = (double *)calloc((size_t)(nao > 0 ? nao : 1), sizeof(double));
    double *rho1_pair_ref = (double *)calloc(n_pair_alloc, sizeof(double));
    double *xc_pair_ref = (wfn->n_xc_modes > 0) ? (double *)calloc(n_pair_alloc, sizeof(double)) : NULL;

    if (!ao_scratch || !rho_ref || !grad_ref || !hess_ref || !G_ref || !K_ref ||
        !ao_ref || !ao_rot || !ao_tmp || !rho1_pair_ref ||
        (have_spin && !spin_ref) ||
        ((wfn->mo_C_im || london) && !curr_ref) || (wfn->n_xc_modes > 0 && !xc_pair_ref)) {
        free(pts); free(ao_scratch); free(rho_ref); free(grad_ref); free(hess_ref);
        free(G_ref); free(K_ref); free(spin_ref); free(curr_ref); free(ao_ref);
        free(ao_rot); free(ao_tmp); free(rho1_pair_ref); free(xc_pair_ref);
        aim_sym_group_free(found_out);
        return AIM_ERR_NOMEM;
    }

    for (int32_t q = 0; q < n_pts; ++q) {
        const double *x = pts + 3 * q;
        double lap = 0.0;
        aim_eval_density_point_buf(wfn, x, 2, ao_scratch,
                                   &rho_ref[q], grad_ref + 3 * q, hess_ref + 9 * q, &lap, &G_ref[q], &K_ref[q]);
        if ((wfn->mo_C_im || london) && curr_ref) {
            double r2, g2[3], divj2;
            (void)aim_eval_wfn_current_point(wfn, wfn->em_time_au, x, ao_scratch, &r2, g2, curr_ref + 3 * q, &divj2);
        }
        if (london && have_spin && spin_ref) {
            spin_ref[q] = sym_eval_spin_point_london(wfn, x);
        } else if (have_spin || q < n_pair_check) {
            if (aim_eval_ao_jet(wfn, x, 0, ao_tmp) == AIM_OK) {
                if (have_spin && spin_ref) spin_ref[q] = sym_eval_spin_point(wfn, ao_tmp);
                if (q < n_pair_check) memcpy(ao_ref + (size_t)q * (size_t)nao, ao_tmp, (size_t)nao * sizeof(double));
            }
        }
    }
    if (wfn->dm1_ao && n_pair_check >= 2) {
        for (int32_t q = 0; q < n_pair_check; ++q) {
            int32_t q2 = (q + 5) % n_pair_check;
            const double *c1 = ao_ref + (size_t)q * (size_t)nao;
            const double *c2 = ao_ref + (size_t)q2 * (size_t)nao;
            double r1 = 0.0;
            for (int32_t mu = 0; mu < nao; ++mu) {
                double s = 0.0;
                const double *drow = wfn->dm1_ao + (size_t)mu * (size_t)nao;
                for (int32_t nu = 0; nu < nao; ++nu) s += drow[nu] * c2[nu];
                r1 += c1[mu] * s;
            }
            rho1_pair_ref[q] = r1;
            if (wfn->n_xc_modes > 0 && wfn->xc_lambdas && xc_pair_ref) {
                double xp = 0.0;
                for (int32_t m = 0; m < wfn->n_xc_modes; ++m) {
                    double v = sym_xc_mode_bilinear(wfn, m, c1, c2);
                    xp += wfn->xc_lambdas[m] * v * v;
                }
                xc_pair_ref[q] = xp;
            }
        }
    }

    for (int32_t k = 1; k < n_found; ++k) {
        sym_resid rs;
        sym_verify_wfn_op(wfn, found_out->com, found_out->ops[k].R, found_out->ops[k].atom_perm,
                          n_pts, pts, rho_ref, grad_ref, hess_ref, G_ref, K_ref,
                          spin_ref, curr_ref, ao_ref, rho1_pair_ref, xc_pair_ref,
                          field_tol, density_tol, ao_scratch, ao_tmp, ao_rot, &rs);
        if (reports) {
            reports[k].kept = (rs.ratio <= 1.0);
            reports[k].near_miss = (rs.ratio > 1.0 && rs.ratio <= 1e3);
            reports[k].lower_bound = rs.gross;
            reports[k].worst_obs = rs.obs;
            reports[k].res_rho = rs.rho;
            reports[k].res_grad = rs.grad;
            reports[k].ratio = rs.ratio;
        }
    }

    /* Certify continuous axial invariance using an irrational angle rotation around linear_dir */
    if (found_out->is_linear && found_out->is_axial_exact) {
        double R_irrat[9];
        sym_axis_angle_rot(found_out->linear_dir, 0.731829405193728, R_irrat);
        int32_t *perm_lin = (wfn->n_atoms > 0) ? (int32_t *)malloc((size_t)wfn->n_atoms * sizeof(int32_t)) : NULL;
        for (int32_t a = 0; a < wfn->n_atoms; ++a) if (perm_lin) perm_lin[a] = a;
        double R_ef[3], R_bf[3];
        sym_mat3_vec(R_irrat, wfn->ext_efield, R_ef);
        sym_mat3_vec(R_irrat, wfn->ext_bfield, R_bf);
        double de = sqrt((R_ef[0]-wfn->ext_efield[0])*(R_ef[0]-wfn->ext_efield[0]) +
                         (R_ef[1]-wfn->ext_efield[1])*(R_ef[1]-wfn->ext_efield[1]) +
                         (R_ef[2]-wfn->ext_efield[2])*(R_ef[2]-wfn->ext_efield[2]));
        double db = sqrt((R_bf[0]-wfn->ext_bfield[0])*(R_bf[0]-wfn->ext_bfield[0]) +
                         (R_bf[1]-wfn->ext_bfield[1])*(R_bf[1]-wfn->ext_bfield[1]) +
                         (R_bf[2]-wfn->ext_bfield[2])*(R_bf[2]-wfn->ext_bfield[2]));
        if (de > field_tol * (1.0 + sym_norm3(wfn->ext_efield)) ||
            db > field_tol * (1.0 + sym_norm3(wfn->ext_bfield)) ||
            !perm_lin ||
            !sym_verify_wfn_op(wfn, found_out->com, R_irrat, perm_lin,
                               n_pts, pts, rho_ref, grad_ref, hess_ref, G_ref, K_ref,
                               spin_ref, curr_ref, ao_ref, rho1_pair_ref, xc_pair_ref,
                               field_tol, density_tol, ao_scratch, ao_tmp, ao_rot, NULL)) {
            found_out->is_axial_exact = 0;
        }
        free(perm_lin);
    }

    free(pts); free(ao_scratch); free(rho_ref); free(grad_ref); free(hess_ref);
    free(G_ref); free(K_ref); free(spin_ref); free(curr_ref); free(ao_ref);
    free(ao_rot); free(ao_tmp); free(rho1_pair_ref); free(xc_pair_ref);
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_sym_detect_wfn(
    const aim_ctx *ctx,
    const aim_wfn *wfn,
    aim_sym_group *out)
{
    if (!out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    if (!wfn) return AIM_ERR_ARG;

    aim_sym_tols tols;
    if (aim_sym_tolerances(ctx, wfn->scf_conv, &tols) != AIM_OK) return AIM_ERR_ARG;
    const double geom_tol = tols.geom_tol, field_tol = tols.field_tol, state_tol = tols.state_tol;
    aim_sym_group found;
    aim_sym_op_report *reports = (aim_sym_op_report *)calloc(AIM_SYM_MAX_OPS, sizeof(*reports));
    if (!reports) return AIM_ERR_NOMEM;
    int32_t rc = aim_sym_certify_wfn(wfn, geom_tol, field_tol, state_tol, &found, reports);
    if (rc == AIM_OK) {
        aim_sym_count_certificate(ctx);
        uint8_t keep[AIM_SYM_MAX_OPS];
        memset(keep, 0, sizeof(keep));
        for (int32_t k = 0; k < found.n_ops; ++k) keep[k] = (uint8_t)(reports[k].kept != 0);
        rc = aim_sym_group_subset(&found, keep, out);
    }
    aim_sym_group_free(&found);
    free(reports);
    return rc;
}

AIM_INTERNAL int32_t aim_sym_detect_source(
    const aim_ctx *ctx,
    const aim_density_source *src,
    aim_sym_group *out)
{
    if (!out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    if (!src || !src->eval) return AIM_ERR_ARG;

    /* The probes of the certificate call the density with a scratch of the n_scratch doubles that the source declares (a
     * count below one is one) and four more. The count is the caller's, and a count whose byte size is not representable
     * is not allocated: it is refused here, as the search refuses it at its own scratch (aim_cps_scratch), before the
     * density is called and before calloc is asked. A product that wraps was left to calloc, which answers NULL in the C
     * library (so that AIM_ERR_NOMEM came out of the check below) and which an address sanitizer reports and stops at. */
    const uint64_t n_declared = src->n_scratch > 0 ? (uint64_t)src->n_scratch : 1u;
    if (n_declared > (uint64_t)(SIZE_MAX / sizeof(double)) - 4u) return AIM_ERR_NOMEM;

    double geom_tol = 1e-7, state_tol = 1e-8;
    if (ctx) {
        (void)aim_ctx_get_param_f64(ctx, "sym.geom_tol", &geom_tol);
        (void)aim_ctx_get_param_f64(ctx, "sym.state_tol", &state_tol);
    }

    /* Probe pseudo-Z around each center at r = 0.08 bohr so chemically distinct atoms never equate! */
    int32_t nc = src->n_centers;
    double *pseudo_Z = (nc > 0) ? (double *)calloc((size_t)nc, sizeof(double)) : NULL;
    double *sc = (double *)calloc((size_t)n_declared + 4u, sizeof(double));
    if ((nc > 0 && !pseudo_Z) || !sc) {
        free(pseudo_Z); free(sc); return AIM_ERR_NOMEM;
    }
    for (int32_t a = 0; a < nc; ++a) {
        double p0[3] = {src->center_xyz[3 * a + 0], src->center_xyz[3 * a + 1], src->center_xyz[3 * a + 2]};
        double rho0 = 0.0;
        if (src->eval(src->user, p0, 0, sc, &rho0, NULL, NULL) == AIM_OK) {
            /* Compress dynamic range slightly via log1p so core cusps differentiate elements cleanly */
            pseudo_Z[a] = floor(1e6 * log1p(fabs(rho0)) + 0.5) * 1e-6;
        }
    }

    /* Check mirror planes supplied on source OR general atoms group */
    int32_t rc = aim_sym_detect_atoms(pseudo_Z, NULL, NULL, NULL, nc, src->center_xyz, geom_tol, state_tol, out);
    free(pseudo_Z);
    if (rc != AIM_OK) { free(sc); return rc; }

    /* Also test explicit mirror planes declared by caller if any */
    if (src->n_mirror_planes > 0 && src->mirror_point && src->mirror_normals && out->n_ops == 1 && nc > 0) {
        sym_cand_list *cands = (sym_cand_list *)calloc(1, sizeof(*cands));
        if (cands) {
            double I9[9] = {1,0,0, 0,1,0, 0,0,1};
            sym_cand_push(cands, I9);
            for (int32_t m = 0; m < src->n_mirror_planes; ++m) {
                double n[3] = {src->mirror_normals[3 * m + 0], src->mirror_normals[3 * m + 1], src->mirror_normals[3 * m + 2]};
                if (sym_normalize3(n)) {
                    double Rm[9];
                    sym_reflection_mat(n, Rm);
                    sym_cand_push(cands, Rm);
                }
            }
            aim_sym_group_free(out);
            (void)sym_finalize_group_from_candidates(cands, NULL, NULL, NULL, NULL,
                                                     nc, src->center_xyz, src->mirror_point,
                                                     geom_tol, state_tol, 0, 0, NULL, out);
            free(cands);
        }
    }

    if (out->n_ops <= 1) { free(sc); return AIM_OK; }
#ifdef FE_TONEAREST
    if (fegetround() != FE_TONEAREST) {
        uint8_t keep_id[AIM_SYM_MAX_OPS] = {1u};
        sym_prune_ops_and_reclose(out, keep_id);
        out->is_linear = 0;
        out->is_axial_exact = 0;
        free(sc);
        return AIM_OK;
    }
#endif

    double *pts = NULL;
    int32_t n_pts = 0;
    sym_build_probe_stencil(out->com, nc, src->center_xyz, &pts, &n_pts);
    double *rho_ref = (double *)calloc((size_t)n_pts, sizeof(double));
    double *grad_ref = (double *)calloc((size_t)n_pts * 3u, sizeof(double));
    uint8_t *keep = (uint8_t *)calloc((size_t)out->n_ops, sizeof(uint8_t));
    if (!pts || !rho_ref || !grad_ref || !keep) {
        free(pts); free(rho_ref); free(grad_ref); free(keep); free(sc);
        aim_sym_group_free(out);
        return AIM_ERR_NOMEM;
    }

    for (int32_t q = 0; q < n_pts; ++q) {
        if (src->eval(src->user, pts + 3 * q, 1, sc, &rho_ref[q], grad_ref + 3 * q, NULL) != AIM_OK) {
            rho_ref[q] = 0.0;
        }
    }
    keep[0] = 1u;
    for (int32_t k = 1; k < out->n_ops; ++k) {
        int ok = 1;
        for (int32_t q = 0; q < n_pts; ++q) {
            const double *x = pts + 3 * q;
            double d_in[3] = {x[0] - out->com[0], x[1] - out->com[1], x[2] - out->com[2]};
            double Rd[3];
            sym_mat3_vec(out->ops[k].R, d_in, Rd);
            double xp[3] = {out->com[0] + Rd[0], out->com[1] + Rd[1], out->com[2] + Rd[2]};
            double rv = 0.0, gv[3] = {0}, Rg[3];
            if (src->eval(src->user, xp, 1, sc, &rv, gv, NULL) != AIM_OK) { ok = 0; break; }
            if (fabs(rv - rho_ref[q]) > state_tol * (1.0 + fabs(rho_ref[q]))) { ok = 0; break; }
            sym_mat3_vec(out->ops[k].R, grad_ref + 3 * q, Rg);
            double gd = sqrt((gv[0]-Rg[0])*(gv[0]-Rg[0]) + (gv[1]-Rg[1])*(gv[1]-Rg[1]) + (gv[2]-Rg[2])*(gv[2]-Rg[2]));
            if (gd > state_tol * 10.0 * (1.0 + sym_norm3(grad_ref + 3 * q))) { ok = 0; break; }
        }
        if (ok) keep[k] = 1u;
    }

    if (out->is_linear && out->is_axial_exact) {
        double R_ir[9];
        sym_axis_angle_rot(out->linear_dir, 0.731829405193728, R_ir);
        for (int32_t q = 0; q < n_pts; ++q) {
            const double *x = pts + 3 * q;
            double d_in[3] = {x[0] - out->com[0], x[1] - out->com[1], x[2] - out->com[2]};
            double Rd[3];
            sym_mat3_vec(R_ir, d_in, Rd);
            double xp[3] = {out->com[0] + Rd[0], out->com[1] + Rd[1], out->com[2] + Rd[2]};
            double rv = 0.0, gv[3] = {0}, Rg[3];
            if (src->eval(src->user, xp, 1, sc, &rv, gv, NULL) != AIM_OK ||
                fabs(rv - rho_ref[q]) > state_tol * (1.0 + fabs(rho_ref[q]))) {
                out->is_axial_exact = 0;
                break;
            }
            sym_mat3_vec(R_ir, grad_ref + 3 * q, Rg);
            double gd = sqrt((gv[0]-Rg[0])*(gv[0]-Rg[0]) + (gv[1]-Rg[1])*(gv[1]-Rg[1]) + (gv[2]-Rg[2])*(gv[2]-Rg[2]));
            if (gd > state_tol * 10.0 * (1.0 + sym_norm3(grad_ref + 3 * q))) {
                out->is_axial_exact = 0;
                break;
            }
        }
    }

    sym_prune_ops_and_reclose(out, keep);
    free(pts); free(rho_ref); free(grad_ref); free(keep); free(sc);
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_sym_detect_4c(
    const aim_ctx *ctx,
    const aim_wfx_4c_density *density,
    aim_sym_group *out)
{
    if (!out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    if (!density) return AIM_ERR_ARG;

    aim_sym_tols tols;
    if (aim_sym_tolerances(ctx, density->scf_conv, &tols) != AIM_OK) return AIM_ERR_ARG;
    const double geom_tol = tols.geom_tol, field_tol = tols.field_tol, state_tol = tols.state_tol;

    int32_t rc = aim_sym_detect_atoms(
        density->atomic_Z, density->nuclear_zeta, density->em_efield, density->em_bfield,
        density->n_atoms, density->atom_xyz, geom_tol, field_tol, out);
    if (rc != AIM_OK || out->n_ops <= 1) return rc;
#ifdef FE_TONEAREST
    if (fegetround() != FE_TONEAREST) {
        uint8_t keep_id[AIM_SYM_MAX_OPS] = {1u};
        sym_prune_ops_and_reclose(out, keep_id);
        out->is_linear = 0;
        out->is_axial_exact = 0;
        return AIM_OK;
    }
#endif

    double *pts = NULL;
    int32_t n_pts = 0;
    sym_build_probe_stencil(out->com, density->n_atoms, density->atom_xyz, &pts, &n_pts);
    int32_t n_pair = n_pts < 12 ? n_pts : 12;

    double *rho_ref = (double *)calloc((size_t)n_pts, sizeof(double));
    double *grad_ref = (double *)calloc((size_t)n_pts * 3u, sizeof(double));
    double *curr_ref = (double *)calloc((size_t)n_pts * 3u, sizeof(double));
    double *divj_ref = (double *)calloc((size_t)n_pts, sizeof(double));
    double *r1_pts = (double *)calloc((size_t)n_pair * 3u, sizeof(double));
    double *r2_pts = (double *)calloc((size_t)n_pair * 3u, sizeof(double));
    double *r1p = (double *)calloc((size_t)n_pair * 3u, sizeof(double));
    double *r2p = (double *)calloc((size_t)n_pair * 3u, sizeof(double));
    double *rho2_ref = (double *)calloc((size_t)n_pair, sizeof(double));
    double *rho2_xc_ref = (double *)calloc((size_t)n_pair, sizeof(double));
    double *rho2_p = (double *)calloc((size_t)n_pair, sizeof(double));
    double *rho2_xc_p = (double *)calloc((size_t)n_pair, sizeof(double));
    uint8_t *keep = (uint8_t *)calloc((size_t)out->n_ops, sizeof(uint8_t));

    if (!pts || !rho_ref || !grad_ref || !curr_ref || !divj_ref ||
        !r1_pts || !r2_pts || !r1p || !r2p || !rho2_ref || !rho2_xc_ref ||
        !rho2_p || !rho2_xc_p || !keep) {
        free(pts); free(rho_ref); free(grad_ref); free(curr_ref); free(divj_ref);
        free(r1_pts); free(r2_pts); free(r1p); free(r2p); free(rho2_ref); free(rho2_xc_ref);
        free(rho2_p); free(rho2_xc_p); free(keep);
        aim_sym_group_free(out);
        return AIM_ERR_NOMEM;
    }

    for (int32_t q = 0; q < n_pts; ++q) {
        double H[9];
        (void)aim_wfx_4c_density_eval_point(density, pts + 3 * q, 2, &rho_ref[q], grad_ref + 3 * q, H);
        (void)aim_wfx_4c_density_eval_current_div(density, pts + 3 * q, curr_ref + 3 * q, &divj_ref[q]);
    }
    int have_pair = (!density->pair_unavailable && density->xc_tier != AIM_XC_UNAVAILABLE && n_pair >= 2);
    if (have_pair) {
        for (int32_t q = 0; q < n_pair; ++q) {
            int32_t q2 = (q + 5) % n_pair;
            memcpy(r1_pts + 3 * q, pts + 3 * q, 3u * sizeof(double));
            memcpy(r2_pts + 3 * q, pts + 3 * q2, 3u * sizeof(double));
        }
        if (aim_wfx_4c_density_eval_pair_density(density, n_pair, r1_pts, r2_pts,
                                                 rho2_ref, NULL, rho2_xc_ref) != AIM_OK) {
            have_pair = 0;
        }
    }

    keep[0] = 1u;
    for (int32_t k = 1; k < out->n_ops; ++k) {
        const double *R = out->ops[k].R;
        int ok = 1;
        if (density->nuclear_vel) {
            for (int32_t a = 0; a < density->n_atoms; ++a) {
                int32_t b = out->ops[k].atom_perm[a];
                const double *va = density->nuclear_vel + 3 * a;
                const double *vb = density->nuclear_vel + 3 * b;
                double Rva[3];
                sym_mat3_vec(R, va, Rva);
                double d = sqrt((Rva[0]-vb[0])*(Rva[0]-vb[0]) + (Rva[1]-vb[1])*(Rva[1]-vb[1]) + (Rva[2]-vb[2])*(Rva[2]-vb[2]));
                if (d > state_tol * (1.0 + sym_norm3(va))) { ok = 0; break; }
            }
        }
        for (int32_t q = 0; ok && q < n_pts; ++q) {
            const double *x = pts + 3 * q;
            double d_in[3] = {x[0] - out->com[0], x[1] - out->com[1], x[2] - out->com[2]};
            double Rd[3];
            sym_mat3_vec(R, d_in, Rd);
            double xp[3] = {out->com[0] + Rd[0], out->com[1] + Rd[1], out->com[2] + Rd[2]};
            double r = 0.0, g[3] = {0}, j[3] = {0}, divj = 0.0, Rg[3], Rj[3];
            if (aim_wfx_4c_density_eval_point(density, xp, 1, &r, g, NULL) != AIM_OK) { ok = 0; break; }
            if (fabs(r - rho_ref[q]) > state_tol * (1.0 + fabs(rho_ref[q]))) { ok = 0; break; }
            sym_mat3_vec(R, grad_ref + 3 * q, Rg);
            double gd = sqrt((g[0]-Rg[0])*(g[0]-Rg[0]) + (g[1]-Rg[1])*(g[1]-Rg[1]) + (g[2]-Rg[2])*(g[2]-Rg[2]));
            if (gd > state_tol * 10.0 * (1.0 + sym_norm3(grad_ref + 3 * q))) { ok = 0; break; }
            if (aim_wfx_4c_density_eval_current_div(density, xp, j, &divj) != AIM_OK) { ok = 0; break; }
            sym_mat3_vec(R, curr_ref + 3 * q, Rj);
            double jd = sqrt((j[0]-Rj[0])*(j[0]-Rj[0]) + (j[1]-Rj[1])*(j[1]-Rj[1]) + (j[2]-Rj[2])*(j[2]-Rj[2]));
            if (jd > state_tol * 10.0 * (1.0 + sym_norm3(curr_ref + 3 * q))) { ok = 0; break; }
        }
        if (ok && have_pair) {
            for (int32_t q = 0; q < n_pair; ++q) {
                double d1[3] = {r1_pts[3*q]-out->com[0], r1_pts[3*q+1]-out->com[1], r1_pts[3*q+2]-out->com[2]};
                double d2[3] = {r2_pts[3*q]-out->com[0], r2_pts[3*q+1]-out->com[1], r2_pts[3*q+2]-out->com[2]};
                double Rd1[3], Rd2[3];
                sym_mat3_vec(R, d1, Rd1);
                sym_mat3_vec(R, d2, Rd2);
                r1p[3*q+0] = out->com[0]+Rd1[0]; r1p[3*q+1] = out->com[1]+Rd1[1]; r1p[3*q+2] = out->com[2]+Rd1[2];
                r2p[3*q+0] = out->com[0]+Rd2[0]; r2p[3*q+1] = out->com[1]+Rd2[1]; r2p[3*q+2] = out->com[2]+Rd2[2];
            }
            if (aim_wfx_4c_density_eval_pair_density(density, n_pair, r1p, r2p, rho2_p, NULL, rho2_xc_p) != AIM_OK) {
                ok = 0;
            } else {
                for (int32_t q = 0; q < n_pair; ++q) {
                    if (fabs(rho2_p[q] - rho2_ref[q]) > state_tol * 10.0 * (1.0 + fabs(rho2_ref[q])) ||
                        fabs(rho2_xc_p[q] - rho2_xc_ref[q]) > state_tol * 10.0 * (1.0 + fabs(rho2_xc_ref[q]))) {
                        ok = 0;
                        break;
                    }
                }
            }
        }
        if (ok) keep[k] = 1u;
    }

    if (out->is_linear && out->is_axial_exact) {
        double R_ir[9];
        sym_axis_angle_rot(out->linear_dir, 0.731829405193728, R_ir);
        for (int32_t q = 0; q < n_pts; ++q) {
            const double *x = pts + 3 * q;
            double d_in[3] = {x[0] - out->com[0], x[1] - out->com[1], x[2] - out->com[2]};
            double Rd[3];
            sym_mat3_vec(R_ir, d_in, Rd);
            double xp[3] = {out->com[0] + Rd[0], out->com[1] + Rd[1], out->com[2] + Rd[2]};
            double r = 0.0, g[3] = {0}, j[3] = {0}, divj = 0.0, Rg[3], Rj[3];
            if (aim_wfx_4c_density_eval_point(density, xp, 1, &r, g, NULL) != AIM_OK ||
                fabs(r - rho_ref[q]) > state_tol * (1.0 + fabs(rho_ref[q]))) {
                out->is_axial_exact = 0; break;
            }
            sym_mat3_vec(R_ir, grad_ref + 3 * q, Rg);
            double gd = sqrt((g[0]-Rg[0])*(g[0]-Rg[0]) + (g[1]-Rg[1])*(g[1]-Rg[1]) + (g[2]-Rg[2])*(g[2]-Rg[2]));
            if (gd > state_tol * 10.0 * (1.0 + sym_norm3(grad_ref + 3 * q))) {
                out->is_axial_exact = 0; break;
            }
            if (aim_wfx_4c_density_eval_current_div(density, xp, j, &divj) != AIM_OK) {
                out->is_axial_exact = 0; break;
            }
            sym_mat3_vec(R_ir, curr_ref + 3 * q, Rj);
            double jd = sqrt((j[0]-Rj[0])*(j[0]-Rj[0]) + (j[1]-Rj[1])*(j[1]-Rj[1]) + (j[2]-Rj[2])*(j[2]-Rj[2]));
            if (jd > state_tol * 10.0 * (1.0 + sym_norm3(curr_ref + 3 * q))) {
                out->is_axial_exact = 0; break;
            }
        }
    }

    sym_prune_ops_and_reclose(out, keep);
    free(pts); free(rho_ref); free(grad_ref); free(curr_ref); free(divj_ref);
    free(r1_pts); free(r2_pts); free(r1p); free(r2p); free(rho2_ref); free(rho2_xc_ref);
    free(rho2_p); free(rho2_xc_p); free(keep);
    return AIM_OK;
}

AIM_INTERNAL void aim_sym_group_free(aim_sym_group *grp)
{
    if (!grp) return;
    free(grp->ops);
    free(grp->atom_perm_buf);
    memset(grp, 0, sizeof(*grp));
}

AIM_INTERNAL int32_t aim_sym_build_orbits(
    const aim_sym_group *grp,
    int32_t n_sites,
    const double *site_xyz,
    double tol,
    aim_sym_orbits *out)
{
    if (!out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    if (n_sites < 0 || (n_sites > 0 && !site_xyz)) return AIM_ERR_ARG;
    if (n_sites == 0) return AIM_OK;
    /* A site is the image of another within `match`. tol <= 0 takes the tolerance of the run's symmetry state
     * (grp->site_tol, aim_sym_tolerances), or 10 x the geometry tolerance when the group has none; an explicit
     * positive tol keeps its old meaning, a radius of 5 x tol. */
    double match;
    if (tol > 0.0) match = 5.0 * tol;
    else if (grp && grp->site_tol > 0.0) match = grp->site_tol;
    else match = (grp && grp->geom_tol > 0.0) ? grp->geom_tol * 10.0 : 1e-5;

    out->n_sites = n_sites;
    out->site_rep = (int32_t *)calloc((size_t)n_sites, sizeof(int32_t));
    out->site_rep_op = (int32_t *)calloc((size_t)n_sites, sizeof(int32_t));
    out->rep_sites = (int32_t *)calloc((size_t)n_sites, sizeof(int32_t));
    out->orbit_mult = (int32_t *)calloc((size_t)n_sites, sizeof(int32_t));
    out->site_orbit_id = (int32_t *)calloc((size_t)n_sites, sizeof(int32_t));
    if (!out->site_rep || !out->site_rep_op || !out->rep_sites || !out->orbit_mult || !out->site_orbit_id) {
        aim_sym_orbits_free(out);
        return AIM_ERR_NOMEM;
    }
    for (int32_t i = 0; i < n_sites; ++i) {
        out->site_rep[i] = -1;
        out->site_orbit_id[i] = -1;
    }

    int32_t n_ops = (grp && grp->n_ops > 0) ? grp->n_ops : 1;
    for (int32_t a = 0; a < n_sites; ++a) {
        if (out->site_rep[a] >= 0) continue;
        int32_t oid = out->n_orbits++;
        out->rep_sites[oid] = a;
        out->site_rep[a] = a;
        out->site_rep_op[a] = 0;
        out->site_orbit_id[a] = oid;
        int32_t mult = 1;
        if (grp && grp->n_ops > 1) {
            for (int32_t g = 1; g < n_ops; ++g) {
                int32_t mapped = -1;
                if (n_sites == grp->n_atoms && grp->ops[g].atom_perm) {
                    if (sym_norm3(grp->ops[g].t) < 1e-12) {
                        const double *ra = site_xyz + 3 * a;
                        const double *rperm = site_xyz + 3 * grp->ops[g].atom_perm[a];
                        double rimg[3];
                        aim_sym_apply_point(&grp->ops[g], grp->com, ra, rimg);
                        double dd = sqrt((rimg[0]-rperm[0])*(rimg[0]-rperm[0]) +
                                         (rimg[1]-rperm[1])*(rimg[1]-rperm[1]) +
                                         (rimg[2]-rperm[2])*(rimg[2]-rperm[2]));
                        if (dd <= match) mapped = grp->ops[g].atom_perm[a];
                    } else {
                        mapped = grp->ops[g].atom_perm[a];
                    }
                }
                if (mapped < 0) {
                    double rimg[3];
                    aim_sym_apply_point(&grp->ops[g], grp->com, site_xyz + 3 * a, rimg);
                    double best_d2 = match * match;
                    for (int32_t b = 0; b < n_sites; ++b) {
                        double dx = rimg[0] - site_xyz[3 * b + 0];
                        double dy = rimg[1] - site_xyz[3 * b + 1];
                        double dz = rimg[2] - site_xyz[3 * b + 2];
                        double d2 = dx * dx + dy * dy + dz * dz;
                        if (d2 <= best_d2) { best_d2 = d2; mapped = b; }
                    }
                }
                if (mapped >= 0 && out->site_rep[mapped] < 0) {
                    out->site_rep[mapped] = a;
                    out->site_rep_op[mapped] = g;
                    out->site_orbit_id[mapped] = oid;
                    ++mult;
                }
            }
        }
        out->orbit_mult[oid] = mult;
    }
    return AIM_OK;
}

AIM_INTERNAL void aim_sym_orbits_free(aim_sym_orbits *orb)
{
    if (!orb) return;
    free(orb->site_rep);
    free(orb->site_rep_op);
    free(orb->rep_sites);
    free(orb->orbit_mult);
    free(orb->site_orbit_id);
    memset(orb, 0, sizeof(*orb));
}

AIM_INTERNAL int32_t aim_sym_build_pair_orbits(
    const aim_sym_group *grp,
    int32_t n_atoms,
    aim_sym_pair_orbits *out)
{
    if (!out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    if (n_atoms <= 0) return AIM_OK;
    size_t nn = (size_t)n_atoms * (size_t)n_atoms;
    out->n_atoms = n_atoms;
    out->pair_rep_a = (int32_t *)malloc(nn * sizeof(int32_t));
    out->pair_rep_b = (int32_t *)malloc(nn * sizeof(int32_t));
    out->pair_rep_op = (int32_t *)calloc(nn, sizeof(int32_t));
    out->pair_swapped = (int32_t *)calloc(nn, sizeof(int32_t));
    size_t npairs = nn / 2u + 1u;
    out->unique_a = (int32_t *)calloc(npairs, sizeof(int32_t));
    out->unique_b = (int32_t *)calloc(npairs, sizeof(int32_t));
    out->unique_mult = (int32_t *)calloc(npairs, sizeof(int32_t));
    if (!out->pair_rep_a || !out->pair_rep_b || !out->pair_rep_op || !out->pair_swapped ||
        !out->unique_a || !out->unique_b || !out->unique_mult) {
        aim_sym_pair_orbits_free(out);
        return AIM_ERR_NOMEM;
    }
    for (size_t i = 0; i < nn; ++i) { out->pair_rep_a[i] = -1; out->pair_rep_b[i] = -1; }

    int32_t n_ops = (grp && grp->n_ops > 0 && grp->n_atoms == n_atoms) ? grp->n_ops : 1;
    for (int32_t i = 0; i < n_atoms; ++i) {
        out->pair_rep_a[(size_t)i * (size_t)n_atoms + (size_t)i] = i;
        out->pair_rep_b[(size_t)i * (size_t)n_atoms + (size_t)i] = i;
        for (int32_t j = i + 1; j < n_atoms; ++j) {
            size_t ij = (size_t)i * (size_t)n_atoms + (size_t)j;
            if (out->pair_rep_a[ij] >= 0) continue;
            int32_t u = out->n_unique++;
            out->unique_a[u] = i;
            out->unique_b[u] = j;
            int32_t mult = 0;
            for (int32_t g = 0; g < n_ops; ++g) {
                int32_t gi = (n_ops > 1 && grp->ops[g].atom_perm) ? grp->ops[g].atom_perm[i] : i;
                int32_t gj = (n_ops > 1 && grp->ops[g].atom_perm) ? grp->ops[g].atom_perm[j] : j;
                int32_t lo = gi < gj ? gi : gj;
                int32_t hi = gi < gj ? gj : gi;
                int32_t sw = (gi > gj) ? 1 : 0;
                size_t kl = (size_t)lo * (size_t)n_atoms + (size_t)hi;
                if (out->pair_rep_a[kl] < 0) {
                    out->pair_rep_a[kl] = i;
                    out->pair_rep_b[kl] = j;
                    out->pair_rep_op[kl] = g;
                    out->pair_swapped[kl] = sw;
                    size_t lk = (size_t)hi * (size_t)n_atoms + (size_t)lo;
                    out->pair_rep_a[lk] = i;
                    out->pair_rep_b[lk] = j;
                    out->pair_rep_op[lk] = g;
                    out->pair_swapped[lk] = 1 - sw;
                    ++mult;
                }
            }
            out->unique_mult[u] = mult;
        }
    }
    return AIM_OK;
}

AIM_INTERNAL void aim_sym_pair_orbits_free(aim_sym_pair_orbits *porb)
{
    if (!porb) return;
    free(porb->pair_rep_a);
    free(porb->pair_rep_b);
    free(porb->pair_rep_op);
    free(porb->pair_swapped);
    free(porb->unique_a);
    free(porb->unique_b);
    free(porb->unique_mult);
    memset(porb, 0, sizeof(*porb));
}

AIM_INTERNAL int32_t aim_sym_pair_is_mirror_equivalent(
    const aim_sym_group *grp,
    const double *atom_xyz,
    int32_t atom_a,
    int32_t atom_b,
    double n_out[3],
    double mid_out[3])
{
    if (!grp || !atom_xyz || atom_a < 0 || atom_b < 0 || atom_a == atom_b) return 0;
    if (atom_a >= grp->n_atoms || atom_b >= grp->n_atoms) return 0;
    for (int32_t k = 1; k < grp->n_ops; ++k) {
        const aim_sym_op *op = &grp->ops[k];
        if (!op->is_mirror || !op->atom_perm) continue;
        if (op->atom_perm[atom_a] != atom_b || op->atom_perm[atom_b] != atom_a) continue;
        double n[3] = {
            atom_xyz[3 * atom_b + 0] - atom_xyz[3 * atom_a + 0],
            atom_xyz[3 * atom_b + 1] - atom_xyz[3 * atom_a + 1],
            atom_xyz[3 * atom_b + 2] - atom_xyz[3 * atom_a + 2]
        };
        if (!sym_normalize3(n)) continue;
        /* Verify plane normal matches op->mirror_n */
        if (fabs(fabs(sym_dot3(n, op->mirror_n)) - 1.0) > 1e-4) continue;
        double mid[3] = {
            0.5 * (atom_xyz[3 * atom_a + 0] + atom_xyz[3 * atom_b + 0]),
            0.5 * (atom_xyz[3 * atom_a + 1] + atom_xyz[3 * atom_b + 1]),
            0.5 * (atom_xyz[3 * atom_a + 2] + atom_xyz[3 * atom_b + 2])
        };
        double dvec[3] = {mid[0] - grp->com[0], mid[1] - grp->com[1], mid[2] - grp->com[2]};
        /* Also ensure plane passes through group pivot com within geom_tol */
        double dcom = sym_dot3(n, dvec);
        if (fabs(dcom) > (grp->geom_tol > 1e-6 ? grp->geom_tol : 1e-6) * 5.0) continue;
        if (n_out) memcpy(n_out, n, sizeof(n));
        if (mid_out) memcpy(mid_out, mid, sizeof(mid));
        return 1;
    }
    return 0;
}

static int sym_test_uniaxial_wedge_disjoint(
    const aim_sym_group *grp, const aim_sym_site_wedge *w)
{
    int n_g = w->n_stab_ops;
    double area = (w->phi_max - w->phi_min) * (w->z_max - w->z_min);
    if (fabs(area * (double)n_g - 4.0 * M_PI) > 1e-6) return 0;

    static const double uz[5] = {0.11, 0.29, 0.53, 0.71, 0.91};
    static const double up[4] = {0.17, 0.41, 0.67, 0.89};
    double ft[9];
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) ft[3 * i + j] = w->frame[3 * j + i];
    for (int iz = 0; iz < 5; ++iz) {
        double z = w->z_min + uz[iz] * (w->z_max - w->z_min);
        double st = sqrt(fmax(0.0, 1.0 - z * z));
        for (int ip = 0; ip < 4; ++ip) {
            double ph = w->phi_min + up[ip] * (w->phi_max - w->phi_min);
            double uloc[3] = {st * cos(ph), st * sin(ph), z};
            double u0[3];
            sym_mat3_vec(ft, uloc, u0);
            for (int k1 = 0; k1 < n_g; ++k1) {
                double p1[3];
                sym_mat3_vec(grp->ops[w->stab_op_indices[k1]].R, u0, p1);
                for (int k2 = k1 + 1; k2 < n_g; ++k2) {
                    double p2[3];
                    sym_mat3_vec(grp->ops[w->stab_op_indices[k2]].R, u0, p2);
                    double d2 = (p1[0]-p2[0])*(p1[0]-p2[0]) + (p1[1]-p2[1])*(p1[1]-p2[1]) + (p1[2]-p2[2])*(p1[2]-p2[2]);
                    if (d2 < 1e-8) return 0;
                }
            }
        }
    }
    return 1;
}

AIM_INTERNAL int32_t aim_sym_build_site_wedge(
    const aim_sym_group *grp,
    int32_t site_idx,
    const double site_xyz[3],
    aim_sym_site_wedge *out)
{
    if (!out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    out->site_index = site_idx;
    out->weight_mult = 1.0;
    out->frame[0] = 1.0; out->frame[4] = 1.0; out->frame[8] = 1.0;
    out->z_min = -1.0; out->z_max = 1.0;
    out->phi_min = 0.0; out->phi_max = 2.0 * M_PI;
    out->n_fold_phi = 1;

    if (!grp || grp->n_ops <= 0) return AIM_OK;
    int32_t *idx_buf = (int32_t *)calloc((size_t)grp->n_ops, sizeof(int32_t));
    if (!idx_buf) return AIM_ERR_NOMEM;

    int32_t n_stab = 0;
    double tol = grp->geom_tol > 1e-7 ? grp->geom_tol : 1e-7;
    for (int32_t k = 0; k < grp->n_ops; ++k) {
        int fixes = 0;
        if (site_idx >= 0 && site_idx < grp->n_atoms && grp->ops[k].atom_perm) {
            fixes = (grp->ops[k].atom_perm[site_idx] == site_idx);
        } else if (site_xyz) {
            double rimg[3];
            aim_sym_apply_point(&grp->ops[k], grp->com, site_xyz, rimg);
            double dd = sqrt((rimg[0]-site_xyz[0])*(rimg[0]-site_xyz[0]) +
                             (rimg[1]-site_xyz[1])*(rimg[1]-site_xyz[1]) +
                             (rimg[2]-site_xyz[2])*(rimg[2]-site_xyz[2]));
            fixes = (dd <= tol * 10.0);
        } else {
            fixes = (k == 0);
        }
        if (fixes) idx_buf[n_stab++] = k;
    }
    out->n_stab_ops = n_stab;
    out->stab_op_indices = idx_buf;

    /* Check axial 1D continuous symmetry when site lies on grp->linear_dir */
    if (grp->is_linear && grp->is_axial_exact && site_xyz) {
        double d[3] = {site_xyz[0] - grp->com[0], site_xyz[1] - grp->com[1], site_xyz[2] - grp->com[2]};
        double par = sym_dot3(d, grp->linear_dir);
        double perp[3] = {
            d[0] - par * grp->linear_dir[0],
            d[1] - par * grp->linear_dir[1],
            d[2] - par * grp->linear_dir[2]
        };
        if (sym_norm3(perp) <= tol * 10.0) {
            sym_orthonormal_basis_from_z(grp->linear_dir, out->frame);
            out->is_axial_1d = 1;
            int has_z_flip = 0;
            for (int32_t s = 0; s < n_stab; ++s) {
                double Rlin[3];
                sym_mat3_vec(grp->ops[idx_buf[s]].R, grp->linear_dir, Rlin);
                if (sym_dot3(Rlin, grp->linear_dir) < -0.999) { has_z_flip = 1; break; }
            }
            out->axial_half_z = has_z_flip;
            out->z_min = has_z_flip ? 0.0 : -1.0;
            out->z_max = 1.0;
            out->weight_mult = has_z_flip ? (4.0 * M_PI) : (2.0 * M_PI);
            return AIM_OK;
        }
    }

    if (n_stab <= 1) return AIM_OK;
    out->weight_mult = (double)n_stab;

    /* Discover adapted local orthonormal frame [e1; e2; e3] from stabilizer generators */
    int32_t max_ord = 1, n_ord3plus = 0;
    double prim_ax[3] = {0.0, 0.0, 1.0};
    double c2_axes[12][3];
    int32_t n_c2_axes = 0;
    double mir_norms[16][3];
    int32_t n_mir = 0;

    for (int32_t s = 0; s < n_stab; ++s) {
        const aim_sym_op *op = &grp->ops[idx_buf[s]];
        if (op->det > 0.0 && !op->is_identity) {
            double ax[3] = {0, 0, 0};
            int32_t ord = sym_proper_axis_order(op->R, ax, NULL);
            if (ord > max_ord) { max_ord = ord; memcpy(prim_ax, ax, sizeof(ax)); }
            if (ord >= 3) ++n_ord3plus;
            if (ord == 2 && n_c2_axes < 12) {
                int dup = 0;
                for (int32_t j = 0; j < n_c2_axes; ++j) if (fabs(sym_dot3(c2_axes[j], ax)) > 0.999) dup = 1;
                if (!dup) memcpy(c2_axes[n_c2_axes++], ax, sizeof(ax));
            }
        } else if (op->is_mirror && n_mir < 16) {
            int dup = 0;
            for (int32_t j = 0; j < n_mir; ++j) if (fabs(sym_dot3(mir_norms[j], op->mirror_n)) > 0.999) dup = 1;
            if (!dup) memcpy(mir_norms[n_mir++], op->mirror_n, 3u * sizeof(double));
        }
    }

    /* Check if there are three mutually orthogonal symmetry axes (cubic Td/Oh or D2h/D2/C2v) */
    double e1[3] = {1,0,0}, e2[3] = {0,1,0}, e3[3] = {0,0,1};
    int built_frame = 0;
    for (int i = 0; i < n_c2_axes && !built_frame; ++i) {
        for (int j = i + 1; j < n_c2_axes && !built_frame; ++j) {
            if (fabs(sym_dot3(c2_axes[i], c2_axes[j])) < 1e-3) {
                memcpy(e1, c2_axes[i], sizeof(e1));
                memcpy(e2, c2_axes[j], sizeof(e2));
                sym_cross3(e1, e2, e3);
                sym_normalize3(e3);
                built_frame = 1;
            }
        }
    }
    if (!built_frame && n_ord3plus > 2 && max_ord >= 3) {
        /* Fallback for Oh with C4 axes: C4^2 gives C2 axes already, or for Ih use C5 axis as e3 */
        sym_orthonormal_basis_from_z(prim_ax, out->frame);
        built_frame = 1;
    } else if (!built_frame && max_ord >= 2) {
        /* Uniaxial or mirror-adapted: e3 = prim_ax, align e1 with a perp mirror normal or perp C2 if any */
        memcpy(e3, prim_ax, sizeof(e3));
        double perp_ref[3] = {0, 0, 0};
        int have_perp = 0;
        for (int32_t m = 0; m < n_mir && !have_perp; ++m) {
            if (fabs(sym_dot3(mir_norms[m], e3)) < 1e-3) { memcpy(perp_ref, mir_norms[m], sizeof(perp_ref)); have_perp = 1; }
        }
        for (int32_t c = 0; c < n_c2_axes && !have_perp; ++c) {
            if (fabs(sym_dot3(c2_axes[c], e3)) < 1e-3) { memcpy(perp_ref, c2_axes[c], sizeof(perp_ref)); have_perp = 1; }
        }
        if (have_perp) {
            /* If perp_ref is mirror normal n, put e2 = n so mirror maps y->-y (phi -> -phi)! */
            memcpy(e2, perp_ref, sizeof(e2));
            sym_cross3(e2, e3, e1);
            sym_normalize3(e1);
            built_frame = 1;
        } else {
            sym_orthonormal_basis_from_z(e3, out->frame);
            built_frame = 1;
        }
    } else if (!built_frame && n_mir > 0) {
        /* Cs or single mirror: put e3 = mirror normal so z -> -z (exact octant mirror fold & Oh permutation!) */
        memcpy(e3, mir_norms[0], sizeof(e3));
        if (n_mir > 1 && fabs(sym_dot3(mir_norms[0], mir_norms[1])) < 1e-3) {
            memcpy(e2, mir_norms[1], sizeof(e2));
            sym_cross3(e2, e3, e1);
            sym_normalize3(e1);
        } else {
            sym_orthonormal_basis_from_z(e3, out->frame);
            memcpy(e1, out->frame + 0, sizeof(e1));
            memcpy(e2, out->frame + 3, sizeof(e2));
        }
        built_frame = 1;
    }

    if (built_frame && (fabs(sym_norm3(e1) - 1.0) < 1e-3)) {
        out->frame[0] = e1[0]; out->frame[1] = e1[1]; out->frame[2] = e1[2];
        out->frame[3] = e2[0]; out->frame[4] = e2[1]; out->frame[5] = e2[2];
        out->frame[6] = e3[0]; out->frame[7] = e3[1]; out->frame[8] = e3[2];
    }

    /* Check whether all G_A matrices in local frame out->frame are exact signed permutations (Oh subset) */
    int all_perm = 1;
    double ft[9];
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) ft[3 * i + j] = out->frame[3 * j + i];
    out->stab_loc_mats = (double *)calloc((size_t)n_stab * 9u, sizeof(double));
    for (int32_t s = 0; s < n_stab; ++s) {
        double tmp[9], Mloc[9];
        sym_mul3x3(grp->ops[idx_buf[s]].R, ft, tmp);
        sym_mul3x3(out->frame, tmp, Mloc);
        if (out->stab_loc_mats) memcpy(out->stab_loc_mats + 9 * s, Mloc, sizeof(Mloc));
        if (!sym_is_signed_perm_mat(Mloc, 1e-5)) { all_perm = 0; }
    }
    out->use_oh_lebedev = all_perm;

    /* Determine whether G_A admits an exact (z, phi) wedge in local frame */
    double e3_world[3] = {out->frame[6], out->frame[7], out->frame[8]};
    int32_t rot_fold = 1, has_z_flip_loc = 0, has_phi_flip = 0;
    for (int32_t s = 0; s < n_stab; ++s) {
        double Rloc[9], tmp[9];
        sym_mul3x3(grp->ops[idx_buf[s]].R, ft, tmp);
        sym_mul3x3(out->frame, tmp, Rloc);
        double det = sym_det3(Rloc);
        /* Pure rotation around local z preserving z */
        if (det > 0.0 && fabs(Rloc[8] - 1.0) < 1e-5 && fabs(Rloc[2]) < 1e-5 && fabs(Rloc[5]) < 1e-5) {
            int32_t ord = sym_proper_axis_order(Rloc, NULL, NULL);
            if (ord > rot_fold) rot_fold = ord;
        }
        if (fabs(Rloc[8] + 1.0) < 1e-5) has_z_flip_loc = 1;
        /* Mirror phi -> -phi (diagonal (1, -1, 1) in Rloc) */
        if (det < 0.0 && fabs(Rloc[0] - 1.0) < 1e-5 && fabs(Rloc[4] + 1.0) < 1e-5 && fabs(Rloc[8] - 1.0) < 1e-5) {
            has_phi_flip = 1;
        }
    }
    (void)e3_world;
    if (!has_phi_flip && has_z_flip_loc && rot_fold == 1 && n_stab == 2) {
        /* Cs horizontal mirror: z in [0, 1], phi in [0, 2*pi) */
        out->z_min = 0.0; out->z_max = 1.0;
        out->phi_min = 0.0; out->phi_max = 2.0 * M_PI;
        out->mirror_z = 1;
        out->has_wedge_sector = sym_test_uniaxial_wedge_disjoint(grp, out);
    } else {
        out->n_fold_phi = rot_fold;
        out->mirror_phi = has_phi_flip;
        out->mirror_z = has_z_flip_loc;
        out->phi_min = 0.0;
        out->phi_max = (2.0 * M_PI) / (double)(rot_fold * (has_phi_flip ? 2 : 1));
        out->z_min = has_z_flip_loc ? 0.0 : -1.0;
        out->z_max = 1.0;
        out->has_wedge_sector = sym_test_uniaxial_wedge_disjoint(grp, out);
    }

    /* Build general Dirichlet/Voronoi half-space clipping planes on S^2 for fallback */
    if (!out->has_wedge_sector && !out->use_oh_lebedev) {
        static const double seed_dirs[4][3] = {
            {0.4139, 0.7281, 0.5463},
            {0.6180, -0.5312, 0.5795},
            {-0.3311, 0.5912, 0.7354},
            {0.2718, 0.3141, 0.9096}
        };
        int chosen = 0;
        double best_min_d = -1.0;
        for (int c = 0; c < 4; ++c) {
            double v[3] = {seed_dirs[c][0], seed_dirs[c][1], seed_dirs[c][2]};
            sym_normalize3(v);
            double md = DBL_MAX;
            for (int32_t s = 1; s < n_stab; ++s) {
                double p[3];
                sym_mat3_vec(grp->ops[idx_buf[s]].R, v, p);
                double d = sqrt((p[0]-v[0])*(p[0]-v[0]) + (p[1]-v[1])*(p[1]-v[1]) + (p[2]-v[2])*(p[2]-v[2]));
                if (d < md) md = d;
            }
            if (md > best_min_d) { best_min_d = md; chosen = c; }
        }
        double v0[3] = {seed_dirs[chosen][0], seed_dirs[chosen][1], seed_dirs[chosen][2]};
        sym_normalize3(v0);
        for (int32_t s = 1; s < n_stab && out->n_clip_planes < 24; ++s) {
            const aim_sym_op *op_inv = &grp->ops[grp->ops[idx_buf[s]].inv_op];
            double Rinv_v0[3];
            sym_mat3_vec(op_inv->R, v0, Rinv_v0);
            double hn[3] = {v0[0] - Rinv_v0[0], v0[1] - Rinv_v0[1], v0[2] - Rinv_v0[2]};
            if (!sym_normalize3(hn)) continue;
            int dup = 0;
            for (int32_t p = 0; p < out->n_clip_planes; ++p) {
                if (sym_dot3(out->clip_normals[p], hn) > 0.9999) { dup = 1; break; }
            }
            if (!dup) {
                memcpy(out->clip_normals[out->n_clip_planes++], hn, sizeof(hn));
            }
        }
    }

    return AIM_OK;
}

AIM_INTERNAL void aim_sym_site_wedge_free(aim_sym_site_wedge *w)
{
    if (!w) return;
    free(w->stab_op_indices);
    free(w->stab_loc_mats);
    memset(w, 0, sizeof(*w));
}

AIM_INTERNAL int32_t aim_sym_reduce_sphere_rule(
    const aim_sym_site_wedge *wedge,
    int32_t n_pts,
    const double *pts_d3,
    const double *wts,
    int32_t *n_red_out,
    double **red_pts_d3_out,
    double **red_wts_out)
{
    if (!n_red_out || !red_pts_d3_out || !red_wts_out) return AIM_ERR_ARG;
    *n_red_out = 0;
    *red_pts_d3_out = NULL;
    *red_wts_out = NULL;
    if (n_pts <= 0 || !pts_d3 || !wts) return AIM_ERR_ARG;

    if (!wedge || (!wedge->is_axial_1d && wedge->n_stab_ops <= 1)) {
        double *rp = (double *)malloc((size_t)n_pts * 3u * sizeof(double));
        double *rw = (double *)malloc((size_t)n_pts * sizeof(double));
        if (!rp || !rw) { free(rp); free(rw); return AIM_ERR_NOMEM; }
        memcpy(rp, pts_d3, (size_t)n_pts * 3u * sizeof(double));
        memcpy(rw, wts, (size_t)n_pts * sizeof(double));
        *n_red_out = n_pts;
        *red_pts_d3_out = rp;
        *red_wts_out = rw;
        return AIM_OK;
    }

    double ft[9];
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) ft[3 * i + j] = wedge->frame[3 * j + i];

    /* Approximate Lmax of an n_pts Lebedev rule ~ sqrt(3 * n_pts) - 1 */
    int32_t est_L = (int32_t)ceil(sqrt(3.0 * (double)n_pts));
    if (est_L < 7) est_L = 7;

    if (wedge->is_axial_1d) {
        int32_t probe_deg = est_L + 4;
        if (wedge->axial_half_z) probe_deg = (probe_deg + 1) / 2 + 2;
        if (probe_deg < 8) probe_deg = 8;
        const aim_quad_1d_opts z_opts = {
            1e-12, 1e-12, 64, 8, (est_L >= 29 ? 1 : 0), 0, NULL
        };
        int32_t nz = 0;
        double *z = NULL, *wz = NULL;
        int32_t rc = aim_quad_build_rule_1d(
            NULL, wedge->z_min, wedge->z_max, 1, sym_z_cheb_probe, &probe_deg,
            &z_opts, &nz, &z, &wz, NULL);
        if (rc != AIM_OK) { free(z); free(wz); return rc; }
        double *rp = (double *)malloc((size_t)nz * 3u * sizeof(double));
        double *rw = (double *)malloc((size_t)nz * sizeof(double));
        if (!rp || !rw) {
            free(z); free(wz); free(rp); free(rw); return AIM_ERR_NOMEM;
        }
        double scale = wedge->axial_half_z ? (4.0 * M_PI) : (2.0 * M_PI);
        for (int32_t i = 0; i < nz; ++i) {
            double st = sqrt(fmax(0.0, 1.0 - z[i] * z[i]));
            double uloc[3] = {st, 0.0, z[i]};
            sym_mat3_vec(ft, uloc, rp + 3 * i);
            rw[i] = wz[i] * scale;
        }
        free(z); free(wz);
        *n_red_out = nz;
        *red_pts_d3_out = rp;
        *red_wts_out = rw;
        return AIM_OK;
    }

    if (wedge->use_oh_lebedev && wedge->stab_loc_mats && wedge->n_stab_ops > 1) {
        /* Exact permutation coalescence of O_h Lebedev grid under local-frame stabilizer M_k */
        int32_t *orb_rep = (int32_t *)malloc((size_t)n_pts * sizeof(int32_t));
        double *orb_w = (double *)calloc((size_t)n_pts, sizeof(double));
        if (orb_rep && orb_w) {
            for (int32_t q = 0; q < n_pts; ++q) orb_rep[q] = -1;
            int perm_ok = 1;
            int32_t n_orb = 0;
            for (int32_t q = 0; q < n_pts && perm_ok; ++q) {
                const double *uq = pts_d3 + 3 * q;
                if (orb_rep[q] < 0) {
                    orb_rep[q] = n_orb++;
                }
                int32_t oid = orb_rep[q];
                orb_w[oid] += wts[q];
                for (int32_t s = 1; s < wedge->n_stab_ops; ++s) {
                    double Mu[3];
                    sym_mat3_vec(wedge->stab_loc_mats + 9 * s, uq, Mu);
                    int32_t match = -1;
                    for (int32_t p = 0; p < n_pts; ++p) {
                        const double *up = pts_d3 + 3 * p;
                        double d2 = (Mu[0]-up[0])*(Mu[0]-up[0]) + (Mu[1]-up[1])*(Mu[1]-up[1]) + (Mu[2]-up[2])*(Mu[2]-up[2]);
                        if (d2 < 1e-14) { match = p; break; }
                    }
                    if (match < 0) { perm_ok = 0; break; }
                    if (orb_rep[match] < 0) orb_rep[match] = oid;
                    else if (orb_rep[match] != oid) { perm_ok = 0; break; }
                }
            }
            if (perm_ok && n_orb > 0) {
                double *rp = (double *)malloc((size_t)n_orb * 3u * sizeof(double));
                double *rw = (double *)malloc((size_t)n_orb * sizeof(double));
                if (rp && rw) {
                    int32_t *emitted = (int32_t *)calloc((size_t)n_orb, sizeof(int32_t));
                    if (emitted) {
                        int32_t widx = 0;
                        for (int32_t q = 0; q < n_pts; ++q) {
                            int32_t oid = orb_rep[q];
                            if (emitted[oid]) continue;
                            emitted[oid] = 1;
                            sym_mat3_vec(ft, pts_d3 + 3 * q, rp + 3 * widx);
                            rw[widx] = orb_w[oid];
                            ++widx;
                        }
                        free(emitted);
                        free(orb_rep);
                        free(orb_w);
                        *n_red_out = widx;
                        *red_pts_d3_out = rp;
                        *red_wts_out = rw;
                        return AIM_OK;
                    }
                }
                free(rp); free(rw);
            }
        }
        free(orb_rep);
        free(orb_w);
    }

    if (wedge->has_wedge_sector) {
        int32_t z_deg = est_L / 2 + 4;
        if (wedge->mirror_z) z_deg = (z_deg + 1) / 2 + 3;
        if (z_deg < 6) z_deg = 6;
        double dphi = wedge->phi_max - wedge->phi_min;
        int32_t phi_deg = (int32_t)ceil((double)(est_L + 4) * dphi / (2.0 * M_PI)) + 2;
        if (phi_deg < 4) phi_deg = 4;
        const aim_quad_1d_opts w_opts = {
            1e-12, 1e-12, 64, 8, (est_L >= 29 ? 1 : 0), 0, NULL
        };
        int32_t nz = 0, n_az = 0;
        double *z = NULL, *wz = NULL, *ph = NULL, *wph = NULL;
        int32_t rc = aim_quad_build_rule_1d(
            NULL, wedge->z_min, wedge->z_max, 1, sym_z_cheb_probe, &z_deg,
            &w_opts, &nz, &z, &wz, NULL);
        if (rc == AIM_OK) {
            rc = aim_quad_build_rule_1d(
                NULL, wedge->phi_min, wedge->phi_max, 1, sym_phi_trig_probe, &phi_deg,
                &w_opts, &n_az, &ph, &wph, NULL);
        }
        if (rc != AIM_OK) {
            free(z); free(wz); free(ph); free(wph);
            return rc;
        }
        int32_t ntot = nz * n_az;
        double *rp = (double *)malloc((size_t)ntot * 3u * sizeof(double));
        double *rw = (double *)malloc((size_t)ntot * sizeof(double));
        if (!rp || !rw) {
            free(z); free(wz); free(ph); free(wph); free(rp); free(rw);
            return AIM_ERR_NOMEM;
        }
        int32_t idx = 0;
        for (int32_t iz = 0; iz < nz; ++iz) {
            double st = sqrt(fmax(0.0, 1.0 - z[iz] * z[iz]));
            for (int32_t ip = 0; ip < n_az; ++ip) {
                double uloc[3] = {st * cos(ph[ip]), st * sin(ph[ip]), z[iz]};
                sym_mat3_vec(ft, uloc, rp + 3 * idx);
                rw[idx] = wz[iz] * wph[ip] * wedge->weight_mult;
                ++idx;
            }
        }
        free(z); free(wz); free(ph); free(wph);
        *n_red_out = ntot;
        *red_pts_d3_out = rp;
        *red_wts_out = rw;
        return AIM_OK;
    }

    if (wedge->n_clip_planes > 0) {
        /* Voronoi fundamental domain filter on dense rotated sphere rule */
        double *rp = (double *)malloc((size_t)n_pts * 3u * sizeof(double));
        double *rw = (double *)malloc((size_t)n_pts * sizeof(double));
        if (!rp || !rw) { free(rp); free(rw); return AIM_ERR_NOMEM; }
        int32_t cnt = 0;
        double sum_w = 0.0;
        for (int32_t q = 0; q < n_pts; ++q) {
            double uw[3];
            sym_mat3_vec(ft, pts_d3 + 3 * q, uw);
            int inside = 1;
            int on_bd = 0;
            for (int32_t p = 0; p < wedge->n_clip_planes; ++p) {
                double d = sym_dot3(uw, wedge->clip_normals[p]);
                if (d < -1e-11) { inside = 0; break; }
                if (fabs(d) <= 1e-11) ++on_bd;
            }
            if (inside && on_bd == 0) {
                memcpy(rp + 3 * cnt, uw, sizeof(uw));
                rw[cnt] = wts[q] * wedge->weight_mult;
                sum_w += rw[cnt];
                ++cnt;
            }
        }
        if (cnt > 0 && fabs(sum_w - 4.0 * M_PI) / (4.0 * M_PI) < 0.05) {
            double renorm = (4.0 * M_PI) / sum_w;
            for (int32_t q = 0; q < cnt; ++q) rw[q] *= renorm;
            *n_red_out = cnt;
            *red_pts_d3_out = rp;
            *red_wts_out = rw;
            return AIM_OK;
        }
        free(rp); free(rw);
    }

    /* Full rotated rule fallback when clipping fraction had insufficient interior resolution */
    double *rp = (double *)malloc((size_t)n_pts * 3u * sizeof(double));
    double *rw = (double *)malloc((size_t)n_pts * sizeof(double));
    if (!rp || !rw) { free(rp); free(rw); return AIM_ERR_NOMEM; }
    for (int32_t q = 0; q < n_pts; ++q) {
        sym_mat3_vec(ft, pts_d3 + 3 * q, rp + 3 * q);
        rw[q] = wts[q];
    }
    *n_red_out = n_pts;
    *red_pts_d3_out = rp;
    *red_wts_out = rw;
    return AIM_OK;
}

AIM_INTERNAL void aim_sym_apply_point(
    const aim_sym_op *op, const double com[3], const double x[3], double out[3])
{
    double d[3] = {x[0] - com[0], x[1] - com[1], x[2] - com[2]};
    double Rd[3];
    sym_mat3_vec(op->R, d, Rd);
    out[0] = com[0] + Rd[0] + op->t[0];
    out[1] = com[1] + Rd[1] + op->t[1];
    out[2] = com[2] + Rd[2] + op->t[2];
}

AIM_INTERNAL void aim_sym_apply_vec(const aim_sym_op *op, const double v[3], double out[3])
{
    sym_mat3_vec(op->R, v, out);
}

AIM_INTERNAL void aim_sym_apply_axial_vec(const aim_sym_op *op, const double v[3], double out[3])
{
    sym_mat3_vec(op->R, v, out);
    if (op->det < 0.0) {
        out[0] = -out[0]; out[1] = -out[1]; out[2] = -out[2];
    }
}

AIM_INTERNAL void aim_sym_apply_tensor2(
    const aim_sym_op *op, int32_t is_pseudotensor, const double T[9], double out[9])
{
    double RT[9], Rt[9] = {
        op->R[0], op->R[3], op->R[6],
        op->R[1], op->R[4], op->R[7],
        op->R[2], op->R[5], op->R[8]
    };
    sym_mul3x3(op->R, T, RT);
    sym_mul3x3(RT, Rt, out);
    if (is_pseudotensor && op->det < 0.0) {
        for (int i = 0; i < 9; ++i) out[i] = -out[i];
    }
}

AIM_INTERNAL void aim_sym_project_point_to_group(
    const aim_sym_group *grp, const double x[3], double out[3])
{
    memcpy(out, x, 3u * sizeof(double));
    if (!grp || grp->n_ops <= 1) return;
    double tol = grp->geom_tol > 1e-7 ? grp->geom_tol * 20.0 : 2e-6;
    if (grp->is_linear && grp->is_axial_exact) {
        double d[3] = {x[0] - grp->com[0], x[1] - grp->com[1], x[2] - grp->com[2]};
        double par = sym_dot3(d, grp->linear_dir);
        double perp[3] = {
            d[0] - par * grp->linear_dir[0],
            d[1] - par * grp->linear_dir[1],
            d[2] - par * grp->linear_dir[2]
        };
        if (sym_norm3(perp) <= tol) {
            out[0] = grp->com[0] + par * grp->linear_dir[0];
            out[1] = grp->com[1] + par * grp->linear_dir[1];
            out[2] = grp->com[2] + par * grp->linear_dir[2];
            if (grp->is_centrosym && fabs(par) <= tol) {
                memcpy(out, grp->com, 3u * sizeof(double));
            }
            return;
        }
    }
    double sum[3] = {0.0, 0.0, 0.0};
    int32_t cnt = 0;
    for (int32_t k = 0; k < grp->n_ops; ++k) {
        if (sym_norm3(grp->ops[k].t) > 1e-12) continue;
        double img[3];
        aim_sym_apply_point(&grp->ops[k], grp->com, x, img);
        double d = sqrt((img[0]-x[0])*(img[0]-x[0]) + (img[1]-x[1])*(img[1]-x[1]) + (img[2]-x[2])*(img[2]-x[2]));
        if (d <= tol) {
            sum[0] += img[0]; sum[1] += img[1]; sum[2] += img[2];
            ++cnt;
        }
    }
    if (cnt > 0) {
        out[0] = sum[0] / (double)cnt;
        out[1] = sum[1] / (double)cnt;
        out[2] = sum[2] / (double)cnt;
    }
}

/* ---- Periodic 3D Space-Group Finder (R, t_cart) for arbitrary unit cell ---- */
AIM_INTERNAL int32_t aim_sym_crystal_space_group(
    const double lattice_bohr[9],
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_frac,
    double geom_tol,
    aim_sym_group *out)
{
    if (!out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    if (!lattice_bohr || n_atoms <= 0 || !atomic_Z || !atom_frac) return AIM_ERR_ARG;
    if (geom_tol <= 0.0) geom_tol = 1e-7;

    /* Row-major A = [a1; a2; a3], metric G = A * A^T, r = A^T f */
    double A[9], G[9], At[9], At_inv[9];
    memcpy(A, lattice_bohr, sizeof(A));
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) {
        At[3 * i + j] = A[3 * j + i];
        G[3 * i + j] = A[3 * i + 0] * A[3 * j + 0] + A[3 * i + 1] * A[3 * j + 1] + A[3 * i + 2] * A[3 * j + 2];
    }
    if (aim_inv3x3(At, At_inv) != 0) return AIM_ERR_ARG; /* aim_inv3x3 returns 0 for an inverse and -1 for a singular matrix */

    /* Find short integer vectors m in [-2, 2]^3 whose norm matches each row vector a_k */
    int cand_v[3][64][3];
    int cand_n[3] = {0, 0, 0};
    double tol_g = geom_tol * 20.0 * (1.0 + sqrt(fabs(G[0]) + fabs(G[4]) + fabs(G[8])));
    for (int i0 = -2; i0 <= 2; ++i0) {
        for (int i1 = -2; i1 <= 2; ++i1) {
            for (int i2 = -2; i2 <= 2; ++i2) {
                if (i0 == 0 && i1 == 0 && i2 == 0) continue;
                int v[3] = {i0, i1, i2};
                double n2 = 0.0;
                for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) n2 += (double)v[a] * G[3 * a + b] * (double)v[b];
                for (int k = 0; k < 3; ++k) {
                    if (fabs(n2 - G[3 * k + k]) <= tol_g && cand_n[k] < 64) {
                        cand_v[k][cand_n[k]][0] = i0;
                        cand_v[k][cand_n[k]][1] = i1;
                        cand_v[k][cand_n[k]][2] = i2;
                        ++cand_n[k];
                    }
                }
            }
        }
    }

    typedef struct sym_sp_pair { double R[9]; double t[3]; int32_t *perm; } sym_sp_pair;
    sym_sp_pair *found = (sym_sp_pair *)calloc(AIM_SYM_MAX_OPS, sizeof(sym_sp_pair));
    int32_t *perm_pool = (int32_t *)calloc((size_t)AIM_SYM_MAX_OPS * (size_t)n_atoms, sizeof(int32_t));
    if (!found || !perm_pool) { free(found); free(perm_pool); return AIM_ERR_NOMEM; }
    int32_t n_found = 0;

    int32_t *used = (int32_t *)calloc((size_t)n_atoms, sizeof(int32_t));
    int32_t *tmp_perm = (int32_t *)calloc((size_t)n_atoms, sizeof(int32_t));
    if (!used || !tmp_perm) { free(found); free(perm_pool); free(used); free(tmp_perm); return AIM_ERR_NOMEM; }

    for (int i0 = 0; i0 < cand_n[0] && n_found < AIM_SYM_MAX_OPS; ++i0) {
        const int *r0 = cand_v[0][i0];
        for (int i1 = 0; i1 < cand_n[1] && n_found < AIM_SYM_MAX_OPS; ++i1) {
            const int *r1 = cand_v[1][i1];
            double g01 = 0.0;
            for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) g01 += (double)r0[a] * G[3 * a + b] * (double)r1[b];
            if (fabs(g01 - G[1]) > tol_g) continue;
            for (int i2 = 0; i2 < cand_n[2] && n_found < AIM_SYM_MAX_OPS; ++i2) {
                const int *r2 = cand_v[2][i2];
                /* Integer matrix M in fractional coords: f' = M^T f (Wait: rows of M = transformed rows of A -> r' = A^T M^T f) */
                double M[9] = {
                    (double)r0[0], (double)r0[1], (double)r0[2],
                    (double)r1[0], (double)r1[1], (double)r1[2],
                    (double)r2[0], (double)r2[1], (double)r2[2]
                };
                if (fabs(fabs(sym_det3(M)) - 1.0) > 1e-6) continue;
                double MGMt[9], tmp[9];
                sym_mul3x3(M, G, tmp);
                double Mt[9] = {M[0],M[3],M[6], M[1],M[4],M[7], M[2],M[5],M[8]};
                sym_mul3x3(tmp, Mt, MGMt);
                if (sym_mat3_diff_inf(MGMt, G) > tol_g) continue;

                /* Cartesian rotation R = A^T M^T A^{-T} */
                double R[9];
                sym_mul3x3(At, Mt, tmp);
                sym_mul3x3(tmp, At_inv, R);
                sym_polar_orthogonalize(R);

                /* Try fractional shifts sending atom 0 -> same-Z atom b */
                double Mf0[3];
                sym_mat3_vec(Mt, atom_frac + 0, Mf0);
                for (int32_t b0 = 0; b0 < n_atoms && n_found < AIM_SYM_MAX_OPS; ++b0) {
                    if (fabs(atomic_Z[0] - atomic_Z[b0]) > 1e-6) continue;
                    double tf[3] = {
                        atom_frac[3 * b0 + 0] - Mf0[0],
                        atom_frac[3 * b0 + 1] - Mf0[1],
                        atom_frac[3 * b0 + 2] - Mf0[2]
                    };
                    for (int k = 0; k < 3; ++k) tf[k] -= floor(tf[k] + 0.5);

                    memset(used, 0, (size_t)n_atoms * sizeof(int32_t));
                    int ok = 1;
                    for (int32_t a = 0; a < n_atoms; ++a) {
                        double Mfa[3];
                        sym_mat3_vec(Mt, atom_frac + 3 * a, Mfa);
                        double fp[3] = {Mfa[0] + tf[0], Mfa[1] + tf[1], Mfa[2] + tf[2]};
                        int32_t best_b = -1;
                        double best_d2 = DBL_MAX;
                        for (int32_t c = 0; c < n_atoms; ++c) {
                            if (used[c] || fabs(atomic_Z[a] - atomic_Z[c]) > 1e-6) continue;
                            double df[3] = {
                                fp[0] - atom_frac[3 * c + 0],
                                fp[1] - atom_frac[3 * c + 1],
                                fp[2] - atom_frac[3 * c + 2]
                            };
                            for (int q = 0; q < 3; ++q) df[q] -= floor(df[q] + 0.5);
                            double dc[3];
                            sym_mat3_vec(At, df, dc);
                            double d2 = sym_dot3(dc, dc);
                            if (d2 < best_d2) { best_d2 = d2; best_b = c; }
                        }
                        if (best_b < 0 || sqrt(best_d2) > geom_tol * 10.0) { ok = 0; break; }
                        used[best_b] = 1;
                        tmp_perm[a] = best_b;
                    }
                    if (!ok) continue;

                    double tc[3];
                    sym_mat3_vec(At, tf, tc);
                    /* Check duplicate (R, tc mod lattice) */
                    int dup = 0;
                    for (int32_t f = 0; f < n_found; ++f) {
                        if (sym_mat3_diff_inf(found[f].R, R) < 1e-5) {
                            double d_cart[3] = {tc[0] - found[f].t[0], tc[1] - found[f].t[1], tc[2] - found[f].t[2]};
                            double d_frac[3];
                            sym_mat3_vec(At_inv, d_cart, d_frac);
                            int same = 1;
                            for (int q = 0; q < 3; ++q) {
                                if (fabs(d_frac[q] - floor(d_frac[q] + 0.5)) > 1e-4) same = 0;
                            }
                            if (same) { dup = 1; break; }
                        }
                    }
                    if (dup) continue;

                    memcpy(found[n_found].R, R, sizeof(R));
                    memcpy(found[n_found].t, tc, sizeof(tc));
                    found[n_found].perm = perm_pool + (size_t)n_found * (size_t)n_atoms;
                    memcpy(found[n_found].perm, tmp_perm, (size_t)n_atoms * sizeof(int32_t));
                    ++n_found;
                }
            }
        }
    }

    free(used); free(tmp_perm);
    if (n_found == 0) {
        double I9[9] = {1,0,0, 0,1,0, 0,0,1};
        memcpy(found[0].R, I9, sizeof(I9));
        for (int32_t a = 0; a < n_atoms; ++a) perm_pool[a] = a;
        n_found = 1;
    }

    /* Reorder so identity is op 0 */
    double I9[9] = {1,0,0, 0,1,0, 0,0,1};
    for (int32_t f = 0; f < n_found; ++f) {
        if (sym_mat3_diff_inf(found[f].R, I9) < 1e-5 && sym_norm3(found[f].t) < 1e-6) {
            if (f != 0) {
                sym_sp_pair s = found[0]; found[0] = found[f]; found[f] = s;
            }
            break;
        }
    }

    out->n_ops = n_found;
    out->n_atoms = n_atoms;
    out->geom_tol = geom_tol;
    /* n_found >= 1 and n_atoms >= 1 here; the unsigned 32-bit conversions give the sizes a range no -O level can lose */
    out->ops = (aim_sym_op *)calloc((size_t)(uint32_t)n_found, sizeof(aim_sym_op));
    out->atom_perm_buf = (int32_t *)calloc((size_t)(uint32_t)n_found * (size_t)(uint32_t)n_atoms, sizeof(int32_t));
    if (!out->ops || !out->atom_perm_buf) {
        free(found); free(perm_pool); aim_sym_group_free(out); return AIM_ERR_NOMEM;
    }
    for (int32_t f = 0; f < n_found; ++f) {
        memcpy(out->ops[f].R, found[f].R, sizeof(found[f].R));
        memcpy(out->ops[f].t, found[f].t, sizeof(found[f].t));
        out->ops[f].det = sym_det3(found[f].R) >= 0.0 ? 1.0 : -1.0;
        out->ops[f].is_identity = (f == 0);
        out->ops[f].is_mirror = sym_classify_mirror(found[f].R, out->ops[f].mirror_n);
        out->ops[f].atom_perm = out->atom_perm_buf + (size_t)f * (size_t)n_atoms;
        if (found[f].perm) memcpy(out->ops[f].atom_perm, found[f].perm, (size_t)n_atoms * sizeof(int32_t));
        else for (int32_t a = 0; a < n_atoms; ++a) out->ops[f].atom_perm[a] = a;
    }
    free(found);
    free(perm_pool);
    aim_sym_assign_label(out);
    return AIM_OK;
}
