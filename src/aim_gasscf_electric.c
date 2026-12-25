/*
 * aim_gasscf_electric.c — Static analytic spin-free multistate response
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim_gasscf_electric.h"

/* Fixed real AO basis, H(F) = H(0) + F.X - F.mu_nuc, X = sum_e r_e.
 * Each accepted root i satisfies its own physical eigenvalue equation.
 * Let Q_i = P_S - c_i c_i^T, L_i = Q_i(H-E_i)Q_i restricted to ran Q_i,
 * B_ik = (dH/dx_k)c_i, b_ia = X_a c_i, g_iak = d<c_i|X_a|c_i>/dx_k.
 * For each field component a solve
 *
 *   L_i dc_i = -Q_i(b_ia + B_i dx)
 *   A dx + sum_i w_i (2 B_i^T dc_i + g_ia) = 0,
 *
 * with A the fixed-CI orbital Hessian in x = sqrt(2) kappa. Eliminating
 * the first line gives the symmetric orbital Schur complement. Individual
 * eigenvector equations fix the rotations of distinct equal-weight roots
 * and retain zero-weight roots without dividing by any weight. Spatial
 * symmetry labels refer to zero field. The response uses every allowed
 * spin-preserving GAS direction, including opposite spatial irreps. */

typedef struct aim_gas_cp_block {
    double *rhs;      /* [n_pair+3][n_det], B then b */
    double *inverse;  /* L^-1 Q on the same rows */
    double *g;        /* [4][n_pair], gradients of three X components then E_i */
    double *dc;       /* [3][n_det], CI derivatives in parallel gauge */
} aim_gas_cp_block;

static double aim_gas_cp_dot(size_t n, const double *a, const double *b)
{
    double value = 0.0;
    for (size_t j = 0; j < n; ++j) value += a[j] * b[j];
    return value;
}

static double aim_gas_cp_max(size_t n, const double *a)
{
    double value = 0.0;
    for (size_t j = 0; j < n; ++j) value = fmax(value, fabs(a[j]));
    return value;
}

/* Signed inverse on physical directions only. Excited states may have
 * negative eigenvalues. An unresolved mode is never damped or discarded. */
static int32_t aim_gas_cp_inverse(int32_t n, const double *A, int32_t nrhs, const double *rhs,
                                  double *solution, double *minimum, int32_t *negative, double *residual)
{
    size_t nn = (size_t)n * (size_t)n, count = (size_t)n * (size_t)nrhs;
    if (!aim_all_finite(A, nn) || !aim_all_finite(rhs, count)) return AIM_ERR_PRECISION;
    double *values = malloc((size_t)n * sizeof(*values));
    double *U = malloc(nn * sizeof(*U));
    double *tmp = malloc(count * sizeof(*tmp));
    int32_t rc = values && U && tmp ? aim_dsyev(n, A, values, U) : AIM_ERR_NOMEM;
    if (rc == AIM_OK) {
        double scale = aim_gas_cp_max((size_t)n, values);
        *minimum = scale;
        *negative = 0;
        for (int32_t i = 0; i < n; ++i) {
            *minimum = fmin(*minimum, fabs(values[i]));
            if (values[i] < 0.0) ++*negative;
        }
        if (!(scale > 0.0 && *minimum > 1e-8 * scale)) rc = AIM_ERR_PRECISION;
    }
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, nrhs, n, n, 1.0, rhs, U, 0.0, tmp);
    if (rc == AIM_OK) {
        for (size_t i = 0; i < count; ++i) tmp[i] /= values[i % (size_t)n];
        rc = aim_dgemm(0, 1, nrhs, n, n, 1.0, tmp, U, 0.0, solution);
    }
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, nrhs, n, n, 1.0, solution, A, 0.0, tmp);
    if (rc == AIM_OK) {
        for (size_t j = 0; j < count; ++j) tmp[j] -= rhs[j];
        const double defect = aim_gas_cp_max(count, tmp);
        if (!aim_all_finite(tmp, count) || defect > 1e-8 * aim_gas_cp_max(count, rhs)) rc = AIM_ERR_PRECISION;
        *residual = fmax(*residual, defect);
    }
    free(values); free(U); free(tmp);
    return rc;
}

/* Form an orthonormal basis Z of the physical CI response space from
 * the exact total-spin projector, removing only the root phase. */
static int32_t aim_gas_cp_ci_inverse(const aim_gas_cp_root *r, int32_t ncol, aim_gas_cp_block *block,
                                      aim_gasscf_electric_state *state, double *worst)
{
    const int32_t nd = r->n_det;
    const size_t n = (size_t)nd, nn = n*n, count = n * (size_t)ncol;
    double *unit = calloc(nn, sizeof(double));
    double *Q = malloc(nn * sizeof(double)), *H = malloc(nn * sizeof(double));
    double *U = malloc(nn * sizeof(double)), *Z = malloc(nn * sizeof(double));
    double *eval = malloc(n * sizeof(double)), *proj = malloc(count * sizeof(double));
    double *work = malloc(count * sizeof(double));
    int32_t rc = AIM_ERR_NOMEM;
    if (!unit || !Q || !H || !U || !Z || !eval || !proj || !work) goto done;
    for (size_t j = 0; j < n; ++j) unit[j*n+j] = 1.0;
    rc = r->spin(r->sector, nd, nd, unit, Q);
    if (rc == AIM_OK) rc = r->hamiltonian(r->sector, nd, nd, unit, H);
    if (rc != AIM_OK) goto done;
    rc = AIM_ERR_PRECISION;
    if (!aim_all_finite(H, nn) || !aim_all_finite(Q, nn) || !aim_all_finite(block->rhs, count) ||
        !(fabs(aim_gas_cp_dot(n, r->ci, r->ci) - 1.0) < 1e-9)) goto done;
    const double scale = aim_gas_cp_max(nn, H);
    double root_defect = 0.0;
    for (size_t j = 0; j < n; ++j) {
        if (fabs(aim_gas_cp_dot(n, Q + j*n, r->ci) - r->ci[j]) > 1e-9) goto done;
        root_defect = fmax(root_defect, fabs(aim_gas_cp_dot(n, H + j*n, r->ci) - r->energy * r->ci[j]));
        for (size_t k = j; k < n; ++k) {
            if (fabs(H[j*n+k] - H[k*n+j]) > 1e-10 * scale ||
                fabs(Q[j*n+k] - Q[k*n+j]) > 1e-10) goto done;
        }
        for (size_t k = 0; k < n; ++k) Q[j*n+k] -= r->ci[j] * r->ci[k];
        H[j*n+j] -= r->energy;
    }
    if (root_defect > 1e-8 * scale) goto done;
    rc = aim_dsyev(nd, Q, eval, U);
    if (rc != AIM_OK) goto done;
    size_t m = 0;
    for (size_t j = 0; j < n; ++j) {
        if (fabs(eval[j]) < 1e-8) continue;
        if (!(fabs(eval[j] - 1.0) < 1e-8)) { rc = AIM_ERR_PRECISION; goto done; }
        ++m;
    }
    state->ci_tangent_dimension = (int32_t)m;
    state->minimum_abs_ci_gap_hartree = NAN;
    if (m > 0) {
        int32_t d = (int32_t)m;
        for (size_t j = 0; j < n; ++j)
            memcpy(Z + j*m, U + j*n + n - m, m * sizeof(double));
        rc = aim_dgemm(0, 0, nd, d, nd, 1.0, H, Z, 0.0, U);
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, d, d, nd, 1.0, Z, U, 0.0, unit);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, ncol, d, nd, 1.0, block->rhs, Z, 0.0, proj);
        if (rc == AIM_OK) rc = aim_gas_cp_inverse(d, unit, ncol, proj, work,
                                                   &state->minimum_abs_ci_gap_hartree,
                                                   &state->negative_ci_gaps, worst);
        if (rc != AIM_OK) goto done;
        if (state->minimum_abs_ci_gap_hartree <= 128.0 * DBL_EPSILON * scale ||
            root_defect > 1e-6 * state->minimum_abs_ci_gap_hartree) { rc = AIM_ERR_PRECISION; goto done; }
        rc = aim_dgemm(0, 1, ncol, nd, d, 1.0, work, Z, 0.0, block->inverse);
        if (rc != AIM_OK) goto done;
    } else memset(block->inverse, 0, count * sizeof(double));

    /* All perturbations are spin scalars. Check the full determinant
     * residual as well, so an accidental irrep truncation cannot pass. */
    rc = aim_dgemm(0, 1, ncol, nd, nd, 1.0, block->inverse, H, 0.0, work);
    if (rc != AIM_OK) goto done;
    for (size_t k = 0; k < (size_t)ncol; ++k) {
        double parallel = aim_gas_cp_dot(n, r->ci, block->rhs + k*n);
        for (size_t j = 0; j < n; ++j)
            work[k*n+j] += parallel * r->ci[j] - block->rhs[k*n+j];
    }
    double error = aim_gas_cp_max(count, work);
    if (!aim_all_finite(work, count) || error > 1e-7 * aim_gas_cp_max(count, block->rhs))
        rc = AIM_ERR_PRECISION;
    *worst = fmax(*worst, error);
done:
    free(unit); free(Q); free(H); free(U); free(Z); free(eval); free(proj); free(work);
    return rc;
}

typedef struct aim_gas_cp_chart {
    size_t n;
    size_t *p, *q;
    size_t total;
    aim_gas_cp_block *blocks;
    double *A;
} aim_gas_cp_chart;

static int32_t aim_gas_cp_orbitals(const aim_gas_cp_view *v, aim_gas_cp_chart *t,
                                     aim_gasscf_electric_report *rep)
{
    const size_t m = (size_t)v->n_mo, n = t->n;
    double *K = calloc(m*m, sizeof(double)), *dF = malloc(m*m * sizeof(double));
    double *action = malloc(t->total * sizeof(double));
    if (!K || !dF || !action) { free(K); free(dF); free(action); return AIM_ERR_NOMEM; }
    int32_t rc = AIM_OK;
    for (size_t k = 0; k < n && rc == AIM_OK; ++k) {
        size_t p = t->p[k], q = t->q[k];
        K[p*m+q] = 1.0 / sqrt(2.0);
        K[q*m+p] = -K[p*m+q];
        rc = v->orbital(v->work, K, dF, action);
        if (rc != AIM_OK) break;
        K[p*m+q] = K[q*m+p] = 0.0;
        if (!aim_all_finite(dF, m*m)) { rc = AIM_ERR_PRECISION; break; }
        for (size_t j = 0; j < n; ++j)
            t->A[j*n+k] = sqrt(2.0) * (dF[t->q[j]*m+t->p[j]] - dF[t->p[j]*m+t->q[j]]);
        size_t offset = 0;
        for (size_t i = 0; i < v->n_states; ++i) {
            size_t nd = (size_t)v->roots[i].n_det;
            memcpy(t->blocks[i].rhs + k*nd, action + offset, nd * sizeof(double));
            offset += nd;
        }
    }
    free(K); free(dF); free(action);
    if (rc != AIM_OK) return rc;
    /* The exponential-coordinate Hessian is the symmetric part of the
     * derivative in the moving frame. The antisymmetric part is controlled
     * by the gradient contracted with the commutator of two rotations. */
    const double asym_tol = 4.0 * rep->orbital_gradient_max + 1e-9 * aim_gas_cp_max(n*n, t->A);
    for (size_t i = 0; i < n; ++i) for (size_t j = 0; j < i; ++j) {
        if (fabs(t->A[i*n+j] - t->A[j*n+i]) > asym_tol) return AIM_ERR_PRECISION;
        t->A[i*n+j] = t->A[j*n+i] = 0.5 * (t->A[i*n+j] + t->A[j*n+i]);
    }
    return AIM_OK;
}

/* (X D)[p,q] for D = diag(2 I_inactive, gamma_active, 0_virtual). */
static double aim_gas_cp_XD(const double *X, const double *gamma, size_t m, size_t ni,
                             size_t na, size_t p, size_t q)
{
    if (q < ni) return 2.0 * X[p*m+q];
    if (q >= ni+na) return 0.0;
    return aim_gas_cp_dot(na, X + p*m + ni, gamma + (q-ni)*na);
}

static int32_t aim_gas_cp_field(const aim_gas_cp_view *v, aim_gas_cp_chart *t,
                                 aim_gasscf_electric_state *states, aim_gasscf_electric_report *rep)
{
    const int32_t nao = v->proto->nao, n_mo = v->n_mo;
    const size_t nn = (size_t)nao * (size_t)nao, m = (size_t)n_mo, n = t->n;
    const size_t ni = (size_t)v->n_inactive, na = (size_t)v->n_active;
    double *ao = malloc(3*nn * sizeof(double)), *tmp = malloc(m*(size_t)nao * sizeof(double));
    double *X = malloc(m*m * sizeof(double));
    double op[AIM_GASSCF_MAX_ACT_ORBITALS * AIM_GASSCF_MAX_ACT_ORBITALS];
    int32_t rc = ao && tmp && X ? aim_md_int1e_multipole(v->proto, NULL, 1, ao, NULL) : AIM_ERR_NOMEM;
    /* dE_core = 4 sum_inactive <d i|F_core|i>. For an ordered cross-space
     * pair only p can be inactive. dH_active includes the change in the
     * core potential, separately from this scalar derivative. */
    if (rc == AIM_OK && ni && n) {
        rc = aim_dgemm(0, 0, n_mo, nao, nao, 1.0, v->C, v->F_core, 0.0, tmp);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_mo, n_mo, nao, 1.0, tmp, v->C, 0.0, X);
    }
    for (size_t k = 0; k < n && rc == AIM_OK; ++k) {
        const size_t p = t->p[k], q = t->q[k];
        const double core = p < ni ? 2.0 * sqrt(2.0) * X[q*m+p] : 0.0;
        double weighted = 0.0;
        for (size_t i = 0; i < v->n_states; ++i) {
            const aim_gas_cp_root *r = v->roots + i;
            const size_t nd = (size_t)r->n_det;
            double g = core + aim_gas_cp_dot(nd, r->ci, t->blocks[i].rhs + k*nd);
            t->blocks[i].g[3*n+k] = g;
            weighted += r->weight * g;
        }
        const double defect = fabs(weighted - sqrt(2.0)*(v->F_gen[q*m+p] - v->F_gen[p*m+q]));
        if (!(defect <= 1e-8)) rc = AIM_ERR_PRECISION;
        rep->max_gradient_defect = fmax(rep->max_gradient_defect, defect);
    }
    for (size_t a = 0; a < 3 && rc == AIM_OK; ++a) {
        rc = aim_dgemm(0, 0, n_mo, nao, nao, 1.0, v->C, ao + a*nn, 0.0, tmp);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_mo, n_mo, nao, 1.0, tmp, v->C, 0.0, X);
        if (rc != AIM_OK) break;
        double mu = 0.0;
        for (size_t j = 0; j < (size_t)v->proto->n_atoms; ++j)
            mu += v->proto->atomic_Z[j] * v->proto->atom_xyz[3*j+a];
        for (size_t j = 0; j < ni; ++j) mu -= 2.0 * X[j*m+j];
        for (size_t j = 0; j < na; ++j) memcpy(op + j*na, X + (j+ni)*m + ni, na * sizeof(double));
        for (size_t i = 0; i < v->n_states && rc == AIM_OK; ++i) {
            const aim_gas_cp_root *r = v->roots + i;
            const size_t nd = (size_t)r->n_det;
            double *b = t->blocks[i].rhs + (n+a)*nd;
            rc = r->one_body(r->sector, op, r->ci, b);
            if (rc != AIM_OK) break;
            double active = aim_gas_cp_dot(na*na, r->gamma, op);
            if (!(fabs(active - aim_gas_cp_dot(nd, r->ci, b)) <= 1e-9 * (1.0 + fabs(active)))) {
                rc = AIM_ERR_PRECISION;
                break;
            }
            states[i].dipole_au[a] = mu - active;
            for (size_t k = 0; k < n; ++k) {
                const size_t p = t->p[k], q = t->q[k];
                t->blocks[i].g[a*n+k] = sqrt(2.0) * (aim_gas_cp_XD(X, r->gamma, m, ni, na, q, p) -
                                                     aim_gas_cp_XD(X, r->gamma, m, ni, na, p, q));
            }
        }
    }
    free(ao); free(tmp); free(X);
    return rc;
}

static int32_t aim_gas_cp_schur(const aim_gas_cp_view *v, const aim_gas_cp_chart *t, double *dx,
                                 aim_gasscf_electric_report *rep)
{
    size_t n = t->n;
    if (!n) return AIM_OK;
    double *S = malloc(n*n * sizeof(double)), *rhs = calloc(3*n, sizeof(double));
    double *gradient = malloc(n * sizeof(double));
    if (!S || !rhs || !gradient) { free(S); free(rhs); free(gradient); return AIM_ERR_NOMEM; }
    memcpy(S, t->A, n*n*sizeof(double));
    double operand_scale = fmax(aim_gas_cp_max(n*n, t->A),
                                aim_gas_cp_max((size_t)v->n_mo*(size_t)v->n_mo, v->F_gen));
    for (size_t i = 0; i < v->n_states; ++i) {
        const aim_gas_cp_block *d = t->blocks + i;
        const double w = v->roots[i].weight;
        const size_t nd = (size_t)v->roots[i].n_det;
        double root_scale = 0.0;
        for (size_t k = 0; k < n; ++k) {
            for (size_t l = 0; l < n; ++l) {
                double term = 2.0 * w * aim_gas_cp_dot(nd, d->rhs+k*nd, d->inverse+l*nd);
                root_scale = fmax(root_scale, fabs(term));
                S[k*n+l] -= term;
            }
        }
        operand_scale += root_scale;
        for (size_t a = 0; a < 3; ++a) {
            /* A successful callback must write all requested entries. The
             * NaN sentinels make that contract explicit despite the indirect
             * call and let us reject any omitted component deterministically. */
            for (size_t k = 0; k < n; ++k) gradient[k] = NAN;
            const double *response = d->inverse + (n+a)*nd;
            if (v->mixed) {
                int32_t rc = v->mixed(v->work, i, response, n, gradient);
                if (rc != AIM_OK) { free(gradient); free(S); free(rhs); return rc; }
            }
            for (size_t k = 0; k < n; ++k) {
                const double mixed = 2.0 * aim_gas_cp_dot(nd, d->rhs+k*nd, response);
                if (v->mixed) {
                    if (!isfinite(gradient[k])) { free(gradient); free(S); free(rhs); return AIM_ERR_PRECISION; }
                    double error = fabs(mixed - gradient[k]);
                    if (!(error <= 1e-8 * (1.0 + fabs(mixed)))) {
                        free(gradient); free(S); free(rhs); return AIM_ERR_PRECISION;
                    }
                    rep->max_mixed_defect = fmax(rep->max_mixed_defect, error);
                }
                rhs[a*n+k] += w * (mixed - d->g[a*n+k]);
            }
        }
    }
    int32_t rc = aim_gas_cp_inverse((int32_t)n, S, 3, rhs, dx,
                                     &rep->minimum_abs_orbital_curvature, &rep->negative_orbital_curvatures,
                                     &rep->max_equation_residual);
    /* Near-complete cancellation can leave an entire nominal Hessian
     * consisting of roundoff, even in a one-dimensional tangent. */
    if (rc == AIM_OK && rep->minimum_abs_orbital_curvature <= 128.0 * DBL_EPSILON * operand_scale)
        rc = AIM_ERR_PRECISION;
    free(gradient); free(S); free(rhs);
    return rc;
}

static int32_t aim_gas_cp_contract(const aim_gas_cp_view *v, const aim_gas_cp_chart *t,
                                    const double *dx, aim_gasscf_electric_state *states,
                                    aim_gasscf_electric_report *rep)
{
    size_t n = t->n;
    for (size_t i = 0; i < v->n_states; ++i) {
        const aim_gas_cp_root *r = v->roots + i;
        const aim_gas_cp_block *d = t->blocks + i;
        const size_t nd = (size_t)r->n_det;
        for (size_t b = 0; b < 3; ++b) {
            double *dc = d->dc + b*nd;
            for (size_t j = 0; j < nd; ++j) {
                dc[j] = -d->inverse[(n+b)*nd+j];
                for (size_t k = 0; k < n; ++k) dc[j] -= d->inverse[k*nd+j] * dx[b*n+k];
            }
            /* Reapply H to the actual combined field and orbital solution.
             * A well-conditioned inverse on each separate column alone
             * need not control the final residual after cancellation. */
            double *lhs = malloc(nd * sizeof(double)), *rhs = malloc(nd * sizeof(double));
            if (!lhs || !rhs) { free(lhs); free(rhs); return AIM_ERR_NOMEM; }
            int32_t rc = r->hamiltonian(r->sector, r->n_det, 1, dc, lhs);
            if (rc != AIM_OK) { free(lhs); free(rhs); return rc; }
            for (size_t j = 0; j < nd; ++j) {
                rhs[j] = d->rhs[(n+b)*nd+j];
                for (size_t k = 0; k < n; ++k) rhs[j] += d->rhs[k*nd+j] * dx[b*n+k];
            }
            double parallel = aim_gas_cp_dot(nd, r->ci, rhs);
            double scale = aim_gas_cp_max(nd, rhs);
            for (size_t j = 0; j < nd; ++j) {
                double err = fabs((lhs[j] - r->energy * dc[j]) + (rhs[j] - parallel * r->ci[j]));
                if (!(err <= 1e-8 * (1.0 + scale))) { free(lhs); free(rhs); return AIM_ERR_PRECISION; }
                rep->max_equation_residual = fmax(rep->max_equation_residual, err);
            }
            free(lhs); free(rhs);
            for (size_t h = 0; h <= i; ++h) {
                const aim_gas_cp_root *s = v->roots + h;
                if (s->two_S != r->two_S) continue;
                if (r->n_det != s->n_det ||
                    fabs(aim_gas_cp_dot(nd, r->ci, s->ci) - (i == h ? 1.0 : 0.0)) > 1e-8 ||
                    fabs(aim_gas_cp_dot(nd, r->ci, t->blocks[h].dc+b*nd) +
                         aim_gas_cp_dot(nd, s->ci, dc)) > 1e-7) return AIM_ERR_PRECISION;
            }
            rep->dipole_au[b] += r->weight * states[i].dipole_au[b];
            states[i].energy_derivative_au[b] = -states[i].dipole_au[b] +
                                                 aim_gas_cp_dot(n, d->g+3*n, dx+b*n);
            if (!isfinite(states[i].energy_derivative_au[b])) return AIM_ERR_PRECISION;
            for (size_t a = 0; a < 3; ++a) {
                double alpha = -aim_gas_cp_dot(n, d->g+a*n, dx+b*n) -
                                2.0 * aim_gas_cp_dot(nd, d->rhs+(n+a)*nd, dc);
                if (!isfinite(alpha)) return AIM_ERR_PRECISION;
                states[i].dipole_derivative_au[3*a+b] = alpha;
                rep->polarizability_au[3*a+b] += r->weight * alpha;
            }
        }
    }
    for (size_t b = 0; b < 3; ++b) for (size_t k = 0; k < n; ++k) {
        double res = aim_gas_cp_dot(n, t->A+k*n, dx+b*n);
        double size = fabs(res);
        for (size_t i = 0; i < v->n_states; ++i) {
            const aim_gas_cp_block *d = t->blocks+i;
            size_t nd = (size_t)v->roots[i].n_det;
            double g = d->g[b*n+k], mixed = 2.0 * aim_gas_cp_dot(nd, d->rhs+k*nd, d->dc+b*nd);
            res += v->roots[i].weight * (g + mixed);
            size += v->roots[i].weight * (fabs(g) + fabs(mixed));
        }
        if (!(fabs(res) <= 1e-8 * (1.0 + size))) return AIM_ERR_PRECISION;
        rep->max_equation_residual = fmax(rep->max_equation_residual, fabs(res));
    }
    for (size_t a = 0; a < 3; ++a) for (size_t b = 0; b < a; ++b)
        rep->max_reciprocity_defect = fmax(rep->max_reciprocity_defect,
            fabs(rep->polarizability_au[3*a+b] - rep->polarizability_au[3*b+a]));
    if (!aim_all_finite(rep->dipole_au, 3) || !aim_all_finite(rep->polarizability_au, 9) ||
        rep->max_reciprocity_defect > 1e-8 * (1.0 + aim_gas_cp_max(9, rep->polarizability_au)))
        return AIM_ERR_PRECISION;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_gas_cp_electric(
    const aim_gas_cp_view *v, aim_gasscf_electric_state *states, aim_gasscf_electric_report *rep)
{
    if (!rep) return AIM_ERR_ARG;
    *rep = (aim_gasscf_electric_report){.status = AIM_ERR_ARG, .minimum_abs_orbital_curvature = NAN};
    if (!v || !states || !v->proto || !v->roots || !v->C || !v->F_gen || !v->space ||
        v->n_states < 1 || v->n_mo < 1 || v->n_mo > v->proto->nao || v->n_inactive < 0 ||
        v->n_active < 1 || v->n_active > AIM_GASSCF_MAX_ACT_ORBITALS ||
        v->n_inactive > v->n_mo - v->n_active || (v->n_inactive && !v->F_core)) return AIM_ERR_ARG;
    rep->n_states = v->n_states;
    const size_t nao = (size_t)v->proto->nao, m = (size_t)v->n_mo;
    if (nao > SIZE_MAX / 3u / nao / sizeof(double) ||
        v->n_states > SIZE_MAX / sizeof(*states) || v->n_states > SIZE_MAX / sizeof(aim_gas_cp_block))
        return rep->status = AIM_ERR_RANGE;
    if (!aim_all_finite(v->F_gen, m*m)) return rep->status = AIM_ERR_PRECISION;
    aim_gas_cp_chart t = {0};
    t.p = malloc(AIM_GAS_CP_DENSE_MAX * sizeof(size_t));
    t.q = malloc(AIM_GAS_CP_DENSE_MAX * sizeof(size_t));
    if (!t.p || !t.q) { free(t.p); free(t.q); return rep->status = AIM_ERR_NOMEM; }
    for (size_t p = 0; p < m; ++p) for (size_t q = p+1; q < m; ++q) {
        double g = sqrt(2.0) * (v->F_gen[q*m+p] - v->F_gen[p*m+q]);
        rep->orbital_gradient_max = fmax(rep->orbital_gradient_max, fabs(g));
        if (v->space[p] == v->space[q]) continue;
        if (t.n == AIM_GAS_CP_DENSE_MAX) { free(t.p); free(t.q); return rep->status = AIM_ERR_UNSUPPORTED; }
        t.p[t.n] = p;
        t.q[t.n++] = q;
    }
    if (t.n && !v->orbital) { free(t.p); free(t.q); return AIM_ERR_ARG; }
    if (rep->orbital_gradient_max > 1e-7) { free(t.p); free(t.q); return rep->status = AIM_ERR_CONVERGE; }
    rep->n_orbital_pairs = (int32_t)t.n;
    const size_t size = t.n > 0 ? t.n : 1;
    double *dx = calloc(3 * size, sizeof(double));
    t.A = malloc(size*size * sizeof(*t.A));
    t.blocks = calloc(v->n_states, sizeof(*t.blocks));
    int32_t rc = dx && t.A && t.blocks ? AIM_OK : AIM_ERR_NOMEM;
    double weights = 0.0;
    for (size_t i = 0; i < v->n_states && rc == AIM_OK; ++i) {
        const aim_gas_cp_root *r = v->roots + i;
        if (r->n_det < 1 || r->n_det > AIM_GAS_CP_DENSE_MAX || !isfinite(r->energy) ||
            !(r->weight >= 0.0 && r->weight <= 1.0) || !r->ci || !r->gamma || !r->spin ||
            !r->one_body || !r->hamiltonian || r->two_S < 0) { rc = AIM_ERR_UNSUPPORTED; break; }
        const size_t nd = (size_t)r->n_det;
        if (nd > SIZE_MAX / sizeof(double) - t.total) { rc = AIM_ERR_RANGE; break; }
        t.total += nd;
        states[i] = (aim_gasscf_electric_state){.state_id = r->state_id, .normalized_weight = r->weight};
        weights += r->weight;
        aim_gas_cp_block *d = t.blocks+i;
        d->g = malloc(4*size * sizeof(double));
        d->rhs = malloc((t.n+3)*nd * sizeof(double));
        d->inverse = malloc((t.n+3)*nd * sizeof(double));
        d->dc = malloc(3*nd * sizeof(double));
        if (!d->g || !d->rhs || !d->inverse || !d->dc) rc = AIM_ERR_NOMEM;
    }
    if (rc == AIM_OK && fabs(weights - 1.0) > 1e-10) rc = AIM_ERR_PRECISION;
    if (rc == AIM_OK && t.n) rc = aim_gas_cp_orbitals(v, &t, rep);
    if (rc == AIM_OK) rc = aim_gas_cp_field(v, &t, states, rep);
    for (size_t i = 0; i < v->n_states && rc == AIM_OK; ++i)
        rc = aim_gas_cp_ci_inverse(v->roots+i, (int32_t)t.n+3, t.blocks+i, states+i, &rep->max_equation_residual);
    if (rc == AIM_OK) rc = aim_gas_cp_schur(v, &t, dx, rep);
    if (rc == AIM_OK) rc = aim_gas_cp_contract(v, &t, dx, states, rep);
    for (size_t i = 0; t.blocks && i < v->n_states; ++i) {
        free(t.blocks[i].g); free(t.blocks[i].rhs); free(t.blocks[i].inverse); free(t.blocks[i].dc);
    }
    free(dx); free(t.p); free(t.q); free(t.A); free(t.blocks);
    rep->status = rc;
    return rc;
}
