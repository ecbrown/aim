/*
 * test_4c_h2_regional.c — 4c H2 field integrals in a symmetry half-space
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_4c_internal.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef AIM_BINARY_DIR
#define AIM_BINARY_DIR "."
#endif

enum {
    REF_N = 0,
    REF_T,
    REF_VNE_ENDPOINT,
    REF_VNE_FIELD,
    REF_C_ENDPOINT,
    REF_C_VOLUME,
    REF_G_ENDPOINT,
    REF_G_VOLUME,
    REF_R_ENDPOINT,
    REF_R_VOLUME,
    REF_B_ENDPOINT,
    REF_B_VOLUME,
    REF_NN_VOLUME,
    REF_COUNT
};

static int g_fail;

#define CHECK(cond, ...)                                                        \
    do {                                                                        \
        if (!(cond)) {                                                          \
            fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__);               \
            fprintf(stderr, __VA_ARGS__);                                       \
            fputc('\n', stderr);                                                \
            g_fail = 1;                                                         \
        }                                                                       \
    } while (0)

typedef struct h2_state {
    const aim_wfx_4c_density *density;
    aim_density_source source;
    aim_4c_bie_engine engine;
    aim_4c_pair_transition_basis basis;
    aim_4c_pair_transition_fields fields;
    aim_kinetic_eval_fn kinetic_eval;
    double *kinetic_scratch;
} h2_state;

static void kahan_add(double x, double *sum, double *correction)
{
    const double y = x - *correction;
    const double t = *sum + y;
    *correction = (t - *sum) - y;
    *sum = t;
}

static int close_scaled(double got, double want, double abs_tol, double rel_tol)
{
    return isfinite(got) && isfinite(want) && fabs(got - want) <= abs_tol + rel_tol * fmax(fabs(got), fabs(want));
}

/* A complete pair of occupied spinors, with the active 1-RDM checked to
 * be the identity, makes each one-body contraction a two-by-two trace. */
static double trace_field(const h2_state *state, int component)
{
    const aim_4c_pair_complex *m = state->fields.values + 4u * (size_t)component;
    if (!close_scaled(m[0].im + m[3].im, 0.0, 1e-12, 0.0)) return NAN;
    return m[0].re + m[3].re;
}

static void h2_free(h2_state *state)
{
    aim_4c_pair_transition_fields_free(&state->fields);
    aim_4c_pair_transition_basis_free(&state->basis);
    aim_4c_bie_engine_free(&state->engine);
    free(state->kinetic_scratch);
}

static int32_t h2_init(h2_state *state, const aim_wfx_4c_density *d)
{
    if (d->n_atoms != 2 || d->real_n_atoms != 2 || !d->atomic_Z || !d->atom_xyz || !d->center_role ||
        d->has_active_2rdm || d->pair_unavailable || d->n_active_spinors != 2 || d->n_prims > 48 ||
        d->xc_tier != AIM_XC_HF_EXCHANGE || strcmp(d->hamiltonian, "4C-DCB") != 0)
        return AIM_ERR_UNSUPPORTED;
    for (int i = 0; i < 2; ++i)
        if (d->center_role[i] != AIM_CENTER_NUCLEUS || d->atomic_Z[i] != 1.0 ||
            (d->nuclear_zeta && d->nuclear_zeta[i] != 0.0)) return AIM_ERR_UNSUPPORTED;
    state->density = d;
    aim_int size = 0;
    int32_t rc = aim_wfx_4c_density_as_source(d, &state->source);
    if (rc == AIM_OK) rc = aim_wfx_4c_density_as_kinetic_source(d, &state->kinetic_eval, &size);
    if (rc != AIM_OK) return rc;
    if (size <= 0 || (uint64_t)size > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    state->kinetic_scratch = (double *)calloc((size_t)size, sizeof(double));
    if (!state->kinetic_scratch) return AIM_ERR_NOMEM;
    rc = aim_4c_bie_engine_build(d, AIM_4C_BIE_COULOMB | AIM_4C_BIE_GAUNT | AIM_4C_BIE_BREIT, &state->engine);
    if (rc != AIM_OK) return rc;
    if (!state->engine.d_dense_re || !state->engine.d_dense_im) return AIM_ERR_UNSUPPORTED;
    for (int i = 0; i < 4; ++i)
        if (state->engine.d_dense_re[i] != (i == 0 || i == 3 ? 1.0 : 0.0) ||
            state->engine.d_dense_im[i] != 0.0) return AIM_ERR_UNSUPPORTED;
    rc = aim_4c_pair_transition_basis_build(d, &state->basis);
    if (rc == AIM_OK) rc = aim_4c_pair_transition_fields_init(2, &state->fields);
    return rc;
}

static int32_t h2_point(h2_state *state, const double xyz[3], double out[REF_COUNT])
{
    const aim_wfx_4c_density *d = state->density;
    aim_4c_pair_field_result pair;
    double unused = NAN;
    int32_t rc = state->kinetic_eval((void *)d, xyz, state->kinetic_scratch, &out[REF_T], &unused);
    if (rc == AIM_OK) rc = aim_4c_pair_transition_fields_at(d, &state->basis, xyz, &state->fields);
    if (rc == AIM_OK) rc = aim_4c_pair_transition_field_contract(&state->engine, &state->fields, &pair);
    if (rc != AIM_OK) return rc;
    out[REF_N] = -trace_field(state, AIM_4C_PAIR_TRANSITION_CHARGE_SOURCE);
    /* Direct cross products omit the nuclear self terms everywhere. */
    double vne = 0.0, nn = 0.0;
    const double dl[3] = {xyz[0], xyz[1], xyz[2] - d->atom_xyz[2]};
    const double dr[3] = {xyz[0], xyz[1], xyz[2] - d->atom_xyz[5]};
    const double il = 1.0 / hypot(hypot(dl[0], dl[1]), dl[2]);
    const double ir = 1.0 / hypot(hypot(dr[0], dr[1]), dr[2]);
    for (int k = 0; k < 3; ++k) {
        const double left = dl[k] * il * il * il, right = dr[k] * ir * ir * ir;
        vne += (left + right) * trace_field(state, AIM_4C_PAIR_TRANSITION_ELECTRIC_X + k);
        nn += left * right;
    }
    out[REF_VNE_ENDPOINT] = -out[REF_N] * (il + ir);
    out[REF_VNE_FIELD] = vne / (4.0 * AIM_PI);
    out[REF_NN_VOLUME] = nn / (4.0 * AIM_PI);
    out[REF_C_ENDPOINT] = pair.coulomb.endpoint;
    out[REF_C_VOLUME] = pair.coulomb.volume;
    out[REF_G_ENDPOINT] = pair.gaunt.endpoint;
    out[REF_G_VOLUME] = pair.gaunt.volume;
    out[REF_R_ENDPOINT] = pair.retardation.endpoint;
    out[REF_R_VOLUME] = pair.retardation.volume;
    out[REF_B_ENDPOINT] = pair.breit.endpoint;
    out[REF_B_VOLUME] = pair.breit.volume;
    for (int i = 0; i < REF_COUNT; ++i) if (!isfinite(out[i])) return AIM_ERR_RANGE;
    return AIM_OK;
}

/* The two-centre diagnostic accepts only a z-aligned, field-free point H2 determinant.
 * The orbital proof includes the small-component parity and the spin lift. With axial
 * s,p primitives, a transition density/current has azimuthal order <= 2. Isotropic
 * convolution preserves this bound, differentiation raises it by at most one, and
 * the Hessian kernel for ell raises it by at most two. Every integrated scalar thus
 * has order <= 6. Invariance under pi/4 suffices for the 2*pi reduction. */
static int verify_h2_geometry(aim_ctx *ctx, h2_state *state)
{
    const aim_wfx_4c_density *d = state->density;
    const double *x = d->atom_xyz;
    if (d->em_london_giao ||
        !close_scaled(d->electron_count, 2.0, 1e-11, 0.0) || !close_scaled(d->rdm_trace, 2.0, 1e-11, 0.0) ||
        x[0] != 0.0 || x[1] != 0.0 || x[3] != 0.0 || x[4] != 0.0 ||
        !(x[2] < 0.0 && x[5] == -x[2] && x[5] < 2.0)) return 0;
    for (int j = 0; j < 3; ++j)
        if (d->em_efield[j] != 0.0 || d->em_bfield[j] != 0.0 || d->em_vec_potential[j] != 0.0) return 0;
    for (int32_t i = 0; i < d->n_prims; ++i) {
        const aim_prim_term *p = &d->terms[i];
        if (p->center[0] != 0.0 || p->center[1] != 0.0 || fabs(p->center[2]) != x[5] ||
            p->exp_xyz[0] + p->exp_xyz[1] + p->exp_xyz[2] > 1) return 0;
    }
    aim_sym_state *sym = NULL;
    int mirror = 0, rotation = 0;
    if (aim_sym_state_build_4c(ctx, d, &sym) != AIM_OK || !sym) return 0;
    if (sym->certificate_kind == AIM_SYM_CERT_ORBITAL) {
        for (int32_t i = 0; i < sym->used.n_ops; ++i) {
            const aim_sym_op *op = &sym->used.ops[i];
            if (op->is_mirror && fabs(fabs(op->mirror_n[2]) - 1.0) < 1e-12) mirror = 1;
            if (op->det > 0.0 && fabs(op->R[8] - 1.0) < 1e-12 &&
                fabs(op->R[0] - sqrt(0.5)) < 1e-12) rotation = 1;
        }
    }
    printf("H2 orbital_certificate=%d operations=%d/%d midpoint_mirror=%d pi_over_four=%d\n",
           sym->certificate_kind == AIM_SYM_CERT_ORBITAL, sym->n_used, sym->n_found, mirror, rotation);
    if (!mirror || !rotation) { aim_sym_state_free(sym); return 0; }
    aim_sym_state_install(ctx, sym);
    const aim_cp_search_options options = {1e-14, 24.0, 6, 0};
    aim_cp cp[16];
    aim_cp_search_report report;
    if (aim_search_critical_points_source(ctx, &state->source, &options, 16, cp, &report) != AIM_OK ||
        report.n_found != 3 || report.n_written != 3 || report.euler != 1 ||
        report.counts_nbrc[0] != 2 || report.counts_nbrc[1] != 1) return 0;
    double left = NAN, right = NAN, bond = NAN;
    for (int i = 0; i < 3; ++i) {
        if (cp[i].rank != 3 || !(hypot(cp[i].xyz[0], cp[i].xyz[1]) < 1e-7)) return 0;
        if (cp[i].type == AIM_CP_BOND && fabs(cp[i].xyz[2]) < 1e-7) bond = cp[i].xyz[2];
        if (cp[i].type == AIM_CP_ATTRACTOR && cp[i].xyz[2] < -1e-6) left = cp[i].xyz[2];
        if (cp[i].type == AIM_CP_ATTRACTOR && cp[i].xyz[2] > 1e-6) right = cp[i].xyz[2];
    }
    if (!(left < bond && bond < right) || fabs(left + right) > 1e-7) return 0;
    printf("H2 observed J0 (n,b,r,c)=(2,1,0,0) z=(%.14g,%.14g,%.14g) bohr\n", left, bond, right);
    /* Check the two ascending bond branches on the symmetry axis. Also probe
     * inward radial flow away from the axis. These are numerical guards for
     * a native state, independent of the analytic synthetic topology below. */
    for (int i = 1; i < 32; ++i) {
        const double f = (double)i / 32.0;
        for (int side = 0; side < 2; ++side) {
            const double z = bond + f * ((side == 0 ? left : right) - bond);
            const double xyz[3] = {0.0, 0.0, z};
            double rho, grad[3];
            if (aim_wfx_4c_density_eval_point(d, xyz, 1, &rho, grad, NULL) != AIM_OK ||
                !(rho > 0.0) || !(grad[2] * (z - bond) > 0.0) ||
                !(hypot(grad[0], grad[1]) < 1e-8 * rho)) return 0;
        }
        const double probe[3] = {0.125 + f, 0.0, 8.0 * f - 4.0};
        double rho, grad[3];
        if (aim_wfx_4c_density_eval_point(d, probe, 1, &rho, grad, NULL) != AIM_OK ||
            !(rho > 0.0) || !(grad[0] < 0.0)) return 0;
    }
    /* A polar Green flux through the fixed plane must vanish. Check the actual
     * contracted channels as well as the defining spatial density gradient. */
    double worst_grad = 0.0, worst_flux = 0.0;
    const double radii[] = {0.0, 0.3, 1.0, 4.0, 16.0};
    for (size_t i = 0; i < sizeof(radii) / sizeof(radii[0]); ++i) {
        const double xyz[3] = {radii[i], 0.0, 0.0};
        double rho, grad[3];
        aim_4c_pair_field_result pair;
        if (aim_wfx_4c_density_eval_point(d, xyz, 1, &rho, grad, NULL) != AIM_OK ||
            aim_4c_pair_transition_fields_at(d, &state->basis, xyz, &state->fields) != AIM_OK ||
            aim_4c_pair_transition_field_contract(&state->engine, &state->fields, &pair) != AIM_OK) return 0;
        const double ez = trace_field(state, AIM_4C_PAIR_TRANSITION_ELECTRIC_X + 2);
        const double ne_flux = 2.0 * ez / hypot(radii[i], x[5]);
        worst_grad = fmax(worst_grad, fabs(grad[2]));
        const double normal[] = {ne_flux, pair.coulomb.flux[2], pair.gaunt.flux[2],
                                 pair.retardation.flux[2], pair.breit.flux[2]};
        if (!close_scaled(grad[2], 0.0, 2e-9, 0.0)) return 0;
        for (size_t j = 0; j < sizeof(normal) / sizeof(normal[0]); ++j) {
            if (!close_scaled(normal[j], 0.0, 2e-9, 0.0)) return 0;
            worst_flux = fmax(worst_flux, fabs(normal[j]));
        }
    }
    printf("H2 sampled midpoint plane max_abs_grad_z=%.3e max_abs_F_z=%.3e\n", worst_grad, worst_flux);
    return 1;
}

/* One representative half-space. The shell origin is the left nucleus, the
 * polar axis points right, and the plane is z = -a + r*mu = 0. Above R = 8 bohr
 * the independent radial variable is 1/r. The open Gauss rule hits neither
 * the own puncture nor infinity. No density threshold enters the integration. */
static int32_t h2_order(h2_state *state, int32_t order, double integral[REF_COUNT], double *exterior_nn)
{
    const double a = state->density->atom_xyz[5];
    const double edges[] = {0.0, a, 2.0 * a, 4.0 * a, 8.0};
    double *nodes = NULL, *weights = NULL;
    int32_t rc = aim_quad_sample_gauss_n(order, &nodes, &weights);
    if (rc != AIM_OK) return rc;
    double corr[REF_COUNT] = {0.0}, tail_corr = 0.0;
    memset(integral, 0, REF_COUNT * sizeof(double));
    *exterior_nn = 0.0;
    for (size_t k = 0; k < sizeof(edges) / sizeof(edges[0]); ++k) {
        const int tail = k + 1u == sizeof(edges) / sizeof(edges[0]);
        const double span = tail ? 1.0 / edges[k] : edges[k + 1u] - edges[k];
        for (int32_t i = 0; i < order; ++i) {
            const double t = 0.5 * (1.0 + nodes[i]) * span;
            const double r = tail ? 1.0 / t : edges[k] + t;
            const double jac = r * r * (tail ? r * r : 1.0);
            const double width = 1.0 + fmin(1.0, a / r);
            const double shell = 0.5 * AIM_PI * width * span * weights[i] * jac;
            for (int32_t j = 0; j < order; ++j) {
                const double mu = 0.5 * width * (1.0 + nodes[j]) - 1.0;
                const double xyz[3] = {r * sqrt(1.0 - mu * mu), 0.0, r * mu - a};
                double point[REF_COUNT];
                rc = h2_point(state, xyz, point);
                if (rc != AIM_OK) goto done;
                const double w = shell * weights[j];
                for (int l = 0; l < REF_COUNT; ++l) kahan_add(w * point[l], &integral[l], &corr[l]);
                if (tail) kahan_add(w * point[REF_NN_VOLUME], exterior_nn, &tail_corr);
            }
        }
    }
done:
    free(nodes);
    free(weights);
    return rc;
}

static int32_t integrate_h2(h2_state *state, double values[REF_COUNT], double errors[REF_COUNT],
                             int32_t *order_out)
{
    double previous[REF_COUNT] = {0.0};
    for (int32_t order = 8; order <= 64; order *= 2) {
        double tail = 0.0;
        const int32_t rc = h2_order(state, order, values, &tail);
        if (rc != AIM_OK) return rc;
        int converged = order > 8;
        for (int j = 0; j < REF_COUNT; ++j) {
            errors[j] = fabs(values[j] - previous[j]);
            previous[j] = values[j];
            const double tol = (j >= REF_G_ENDPOINT && j <= REF_B_VOLUME) ? 2e-11 : 2e-9;
            if (!(errors[j] <= tol * (1.0 + fabs(values[j])))) converged = 0;
        }
        if (converged) {
            /* On a shell centred on the left proton, E_L.rhat = 1/r^2.
             * The integral of E_R.rhat over -1 <= mu <= a/r equals
             * (1-a/r)/r^2 for r >= a. The phi integral leaves a factor 1/2. */
            const double a = state->density->atom_xyz[5];
            const double exact_tail = 0.5 / 8.0 - 0.25 * a / (8.0 * 8.0);
            CHECK(close_scaled(tail, exact_tail, 2e-10, 0.0),
                  "left H2 exterior NN %.16g vs analytic shell integral %.16g", tail, exact_tail);
            printf("H2 representative r>8 Vnn_field=%.15g analytic=%.15g\n", tail, exact_tail);
            *order_out = order;
            return AIM_OK;
        }
    }
    return AIM_ERR_CONVERGE;
}

/* The analytic molecular contractions supply independent targets. The full
 * host manifest only labels its aggregate pair term. */
static int check_references(aim_ctx *ctx, h2_state *state, int host,
                             const double v[REF_COUNT], const double err[REF_COUNT])
{
    const aim_wfx_4c_density *d = state->density;
    double n, t, ne, dipole[3], dc, dcg, dcb;
    if (aim_4c_mol_ref_1e(ctx, d, &n, &t, &ne, dipole) != AIM_OK ||
        aim_4c_mol_ref_energy(ctx, d, AIM_4C_BIE_COULOMB, &dc) != AIM_OK ||
        aim_4c_mol_ref_energy(ctx, d, AIM_4C_BIE_GAUNT, &dcg) != AIM_OK ||
        aim_4c_mol_ref_energy(ctx, d, AIM_4C_BIE_BREIT, &dcb) != AIM_OK) return 0;
    const double nn = 1.0 / (d->atom_xyz[5] - d->atom_xyz[2]);
    const double c = dc - t - ne - nn, g = dcg - dc, r = dcb - dcg, b = dcb - dc;
    const double target[REF_COUNT] = {n, t, ne, ne, c, c, g, g, r, r, b, b, nn};
    const char *const name[REF_COUNT] = {"N", "signed_T", "Vne_electron_endpoint", "Vne_field",
                                          "C_endpoint", "C_volume", "G_endpoint", "G_volume",
                                          "R_endpoint", "R_volume", "Breit_endpoint", "Breit_volume", "Vnn_field"};
    CHECK(close_scaled(n, 2.0, 1e-8, 0.0), "normalized occupied spinors");
    for (int k = 0; k < REF_COUNT; ++k) {
        const int magnetic = k >= REF_G_ENDPOINT && k <= REF_B_VOLUME;
        const double tol = (magnetic ? 1e-10 : 2.5e-8) + 8.0 * err[k];
        printf("H2 left %s=%.15g raw_minus_half_reference=%+.3e order_delta=%.3e\n",
               name[k], v[k], v[k] - 0.5 * target[k], err[k]);
        CHECK(close_scaled(v[k], 0.5 * target[k], tol, 0.0), "regional %s vs independent half-reference", name[k]);
    }
    /* Symmetric NE source includes the reciprocal half at the own puncture. */
    if (aim_4c_pair_transition_fields_at(d, &state->basis, d->atom_xyz, &state->fields) != AIM_OK) return 0;
    const double qne = 0.5 * (v[REF_VNE_ENDPOINT] + trace_field(state, AIM_4C_PAIR_TRANSITION_CHARGE_POTENTIAL));
    CHECK(close_scaled(qne, v[REF_VNE_FIELD], 1e-8, 0.0), "half-electron plus half-puncture Vne vs field");
    CHECK(close_scaled(v[REF_B_VOLUME], v[REF_G_VOLUME] + v[REF_R_VOLUME], 2e-11, 2e-10),
          "direct Breit vs Gaunt plus retardation");
    const double one = v[REF_T] + v[REF_VNE_FIELD];
    const double two = v[REF_C_VOLUME] + v[REF_B_VOLUME];
    const double regional = one + two + v[REF_NN_VOLUME];
    CHECK(close_scaled(2.0 * regional, dcb, 8e-8, 0.0), "symmetry sum vs full DCB molecular reference");
    printf("H2 representative=z<0 partner=mirror multiplicity=2 E_region=%.15g Qne=%.15g "
           "E_region_minus_half_DCB=%+.3e E_sum_minus_DCB=%+.3e\n",
           regional, qne, regional - 0.5 * dcb, 2.0 * regional - dcb);
    if (host) {
        const double totals[4] = {2.0 * one, 2.0 * two, 2.0 * v[REF_NN_VOLUME], 2.0 * regional};
        const char *const terms[4] = {"one_electron", "two_electron", "nuclear_repulsion", "total"};
        int seen[4] = {0, 0, 0, 0};
        for (int32_t i = 0; i < d->n_native_terms; ++i) {
            const char *key = d->native_term_names + (size_t)i * d->native_term_stride;
            const double value = d->native_term_values[i];
            int k = 0;
            while (k < 4 && strcmp(key, terms[k]) != 0) ++k;
            if (k == 4) {
                if (value != 0.0) return 0;
                continue;
            }
            if (seen[k]) return 0;
            seen[k] = 1;
            printf("H2 host %s=%.15g field_minus_host=%+.3e\n", key, value, totals[k] - value);
            CHECK(close_scaled(totals[k], value, 1e-7, 0.0), "integrated %s vs native aggregate", key);
        }
        for (int k = 0; k < 4; ++k) if (!seen[k]) return 0;
    }
    return 1;
}

static void compare_integrals(aim_ctx *ctx, const aim_wfx_4c_density *d, int host)
{
    h2_state state = {0};
    int32_t rc = h2_init(&state, d);
    CHECK(rc == AIM_OK, "requires a tiny two-spinor, point H2, full DCB determinant (%d)", rc);
    if (rc != AIM_OK) goto done;
    if (host) {
        double ref[4];
        const int complete = d->native_op_has_classes && d->native_op_classes[0] == 1 &&
            d->native_op_classes[1] == 1 && d->native_op_classes[2] == 1 && d->native_op_classes[3] == 1 &&
            strcmp(d->native_ss_model, "NONE") == 0 && aim_4c_mol_ref_native_terms(ctx, d, ref) == AIM_OK;
        CHECK(complete, "requires a state-bound full DCB operator and complete manifest");
        if (!complete) goto done;
    }
    printf("H2 input=%s wfx_state=%d density_kind=%s trace=%.15g c_au=%.15g basis_L=%d basis_S=%d\n",
           host ? "ChronusQ" : "synthetic", d->wfx_state, d->density_kind, d->rdm_trace, d->c_light,
           d->n_prim_l, d->n_prim_s);
    if (!verify_h2_geometry(ctx, &state)) {
        CHECK(0, "requires axial orbital certificate, mirror, two maxima and a midpoint bond saddle");
        goto done;
    }
    double values[REF_COUNT], errors[REF_COUNT];
    int32_t order = 0;
    rc = integrate_h2(&state, values, errors, &order);
    CHECK(rc == AIM_OK, "compactified H2 quadrature convergence (%d)", rc);
    if (rc == AIM_OK) {
        printf("H2 order=%d selector=stationary_3D_J0 M1=open kinetic=signed_rest_subtracted_Dirac "
               "K2=open nuclear_model=clamped_point joint=not_applicable worldtube=not_applicable\n", order);
        CHECK(check_references(ctx, &state, host, values, errors), "H2 independent reference evaluation");
    }
done:
    aim_sym_state_clear(ctx);
    h2_free(&state);
}

/* One pair of occupied Kramers spinors with large component sum_i g_i chi and
 * small component i*k sum_i sigma.(x-R_i) g_i chi, g_i=exp(-alpha |x-R_i|^2).
 * The overlap includes both centres and both components. With s^2 = x^2+y^2,
 * D = z-a*tanh(2 alpha a z), rho is proportional to
 *   exp(-2 alpha (s^2+z^2)) cosh(2 alpha a z)^2 [1+k^2(s^2+D^2)].
 * k^2 < 2 alpha and D' <= 1 give strict radial decrease and sign(d_z rho) =
 * -sign(D). Since 2 alpha a^2 > 1, only the midpoint saddle and two axial
 * maxima occur. This exact argument applies to the synthetic fixture only. */
static int write_h2(const char *path)
{
    const double alpha = 1.5, a = 0.8, c = 10.0, k = alpha / c;
    const double overlap = exp(-2.0 * alpha * a * a);
    const double s0 = pow(AIM_PI / (2.0 * alpha), 1.5);
    const double norm = 1.0 / sqrt(2.0 * s0 * ((1.0 + overlap) * (1.0 + k * k * 0.75 / alpha) -
                                           k * k * a * a * overlap));
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    int ok = fprintf(fp,
        "<Number of Nuclei>\n2\n</Number of Nuclei>\n"
        "<Number of Primitives>\n2\n</Number of Primitives>\n"
        "<Number of Electrons>\n2\n</Number of Electrons>\n"
        "<Nuclear Charges>\n1 1\n</Nuclear Charges>\n"
        "<Nuclear Charge Distribution>\nPOINT\n</Nuclear Charge Distribution>\n"
        "<Nuclear Cartesian Coordinates>\n0 0 %.17g\n0 0 %.17g\n</Nuclear Cartesian Coordinates>\n"
        "<Primitive Centers>\n1 2\n</Primitive Centers>\n"
        "<Primitive Types>\n1 1\n</Primitive Types>\n"
        "<Primitive Exponents>\n%.17g %.17g\n</Primitive Exponents>\n"
        "<Relativistic 4c and X2C Spinor Blocks>\n"
        "<Relativistic Hamiltonian>\n4C-DCB\n</Relativistic Hamiltonian>\n"
        "<Speed of Light au>\n%.17g\n</Speed of Light au>\n"
        "<Small Component Primitive Count>\n6\n</Small Component Primitive Count>\n"
        "</Relativistic 4c and X2C Spinor Blocks>\n"
        "<Small Component Primitive Centers>\n1 1 1 2 2 2\n</Small Component Primitive Centers>\n"
        "<Small Component Primitive Types>\n2 3 4 2 3 4\n</Small Component Primitive Types>\n"
        "<Small Component Primitive Exponents>\n%.17g %.17g %.17g %.17g %.17g %.17g\n"
        "</Small Component Primitive Exponents>\n"
        "<Kramers Spinor Count>\n2\n</Kramers Spinor Count>\n"
        "<Quaternion Kramers Spinor Basis>\n",
        -a, a, alpha, alpha, c, alpha, alpha, alpha, alpha, alpha, alpha) > 0;
    for (int spin = 0; spin < 2 && ok; ++spin) {
        const double up = spin == 0 ? norm : 0.0, down = spin == 1 ? norm : 0.0;
        ok = fprintf(fp,
            "<Spinor Number>\n%d\n</Spinor Number>\n 1 %d -0.5 1.0 -1\n"
            "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
            "%.17g 0 %.17g 0\n%.17g 0 %.17g 0\n"
            "</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
            "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n",
            spin + 1, 1 - 2 * spin, up, down, up, down) > 0;
        for (int i = 0; i < 2 && ok; ++i)
            ok = fprintf(fp, "0 %.17g 0 %.17g\n%.17g 0 %.17g 0\n0 %.17g 0 %.17g\n",
                         k * down, k * up, k * down, -k * up, k * up, -k * down) > 0;
        if (ok) ok = fputs("</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n", fp) >= 0;
    }
    if (ok) ok = fputs("</Quaternion Kramers Spinor Basis>\n", fp) >= 0;
    return fclose(fp) == 0 && ok;
}

int main(void)
{
    char path[1024];
    const int n = snprintf(path, sizeof(path), "%s/test_4c_h2_regional.wfx", AIM_BINARY_DIR);
    if (n < 0 || (size_t)n >= sizeof(path) || !write_h2(path)) return 1;
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    int32_t status = AIM_OK;
    aim_wfx_4c_density *d = aim_wfx_4c_density_load_state(path, 1, "DHF", &status);
    (void)remove(path);
    CHECK(ctx && d && status == AIM_OK, "load synthetic H2 determinant (%d)", status);
    if (ctx && d) compare_integrals(ctx, d, 0);
    aim_wfx_4c_density_destroy(d);

    const char *host_path = getenv("AIM_TEST_4C_H2_WFX");
    if (ctx && host_path && host_path[0]) {
        d = aim_wfx_4c_density_load_project_state(host_path, &status);
        CHECK(d && status == AIM_OK, "load selected ChronusQ H2 DCB state (%d)", status);
        if (d) compare_integrals(ctx, d, 1);
        aim_wfx_4c_density_destroy(d);
    } else {
        puts("No external ChronusQ H2 state checked.");
    }
    aim_ctx_destroy(ctx);
    return g_fail ? 1 : 0;
}
