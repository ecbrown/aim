/*
 * test_gasscf_electric.c — Static state and ensemble CP response
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_gasscf_electric.h"
#include "aim_sym_axial.h"

/* Exact controls in two normalized s Gaussians of exponent one on H2+
 * and H2 at R=1 bohr and the same finite basis with three electrons.
 * H2+ has just the g <-> u transition. Its two levels have opposite
 * slopes of the expectation dipole. The singlet and anion exercise
 * spin projection, two-electron derivatives and the inactive core. */
static int native_case(aim_ctx *ctx, const aim_wfn *seed, const aim_axial_orbitals *axial,
                       int32_t active, int split, double upper, double reference, double gap, double curvature)
{
    const int32_t electrons = (int32_t)seed->nelec;
    const int32_t active_e = electrons == 3 ? 1 : electrons;
    aim_gasscf_spec common = {
        .n_gas = 1, .gas_norb = {active}, .cum_min = {active_e}, .cum_max = {active_e},
        .n_inactive = electrons == 3, .grad_tol = 1e-10
    };
    if (split) {
        common.n_gas = 2;
        common.gas_norb[0] = common.gas_norb[1] = 1;
        common.cum_min[0] = 1;
        common.cum_min[1] = common.cum_max[1] = 2;
    }
    aim_gasscf_state_request requests[2] = {0};
    char fingerprint[2][AIM_SYM_REP_FINGERPRINT_CAP], irrep[2][AIM_SYM_REP_IDENTITY_CAP];
    const size_t count = electrons == 1 ? (size_t)active : 1;
    for (size_t i = 0; i < count; ++i) {
        int32_t dimension;
        if (aim_axial_identity(axial, 0, (i || electrons == 3) ? -1 : 1, 1, fingerprint[i], sizeof(fingerprint[i]),
                               irrep[i], sizeof(irrep[i]), &dimension) != AIM_OK || dimension != 1) return 0;
        requests[i] = (aim_gasscf_state_request){
            .has_state_id = 1, .state_id = i == 0 ? 7 : 3, .has_multiplicity = 1, .multiplicity = 3-active_e,
            .symmetry_group = "Dinfh", .symmetry_fingerprint = fingerprint[i], .irrep = irrep[i],
            .irrep_dimension = 1, .irrep_component = 0, .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL,
            .raw_weight = i == 0 ? 3.0 : upper, .selected = i + 1 == count
        };
    }
    aim_gasscf_ensemble_spec *spec = NULL;
    const aim_gasscf_ensemble_options options = {.require_symmetry_restored = 1};
    if (aim_gasscf_ensemble_spec_create(&common, count, requests, &options, &spec) != AIM_OK) return 0;
    aim_gasscf_ensemble_report solve;
    aim_gasscf_electric_state state[2];
    aim_gasscf_electric_report report;
    if (aim_wfn_run_gasscf_ensemble_electric(ctx, seed, spec, count-1, state, &report, &solve) ||
        report.status != AIM_ERR_RANGE || report.n_states != count) {
        aim_gasscf_ensemble_spec_destroy(spec);
        return 0;
    }
    aim_gasscf_ensemble_result *result = aim_wfn_run_gasscf_ensemble_electric(
        ctx, seed, spec, count, state, &report, &solve);
    double center[3], axis[3];
    for (size_t j = 0; j < 3; ++j) {
        axis[j] = seed->atom_xyz[j+3] - seed->atom_xyz[j];
        center[j] = (2-electrons) * 0.5 * (seed->atom_xyz[j+3] + seed->atom_xyz[j]);
    }
    int ok = result && solve.converged && solve.symmetry_restored && report.status == AIM_OK && report.n_states == count &&
             report.n_orbital_pairs == (split || active == 1) && report.max_equation_residual < 1e-9 &&
             report.negative_orbital_curvatures == split &&
             report.max_gradient_defect < 1e-10 && report.max_mixed_defect < 1e-10 &&
             report.max_reciprocity_defect < 1e-10;
    for (size_t i = 0; ok && i < count; ++i) {
        aim_gasscf_ensemble_state_info info;
        ok = aim_gasscf_ensemble_result_state_info(result, i, &info) == AIM_OK &&
             info.state_id == state[i].state_id && info.selected == requests[i].selected &&
             info.resolved_irrep && !strcmp(info.resolved_irrep, irrep[i]) &&
             info.normalized_weight == state[i].normalized_weight &&
             state[i].negative_ci_gaps == (int32_t)i &&
             state[i].ci_tangent_dimension == (split ? 1 : active_e*(active-1)) &&
             (active == 1 ? isnan(state[i].minimum_abs_ci_gap_hartree) :
                 fabs(state[i].minimum_abs_ci_gap_hartree - gap) < 1e-9);
        for (size_t j = 0; ok && j < 3; ++j)
            ok = fabs(state[i].dipole_au[j] - center[j]) < 1e-10 &&
                 fabs(state[i].energy_derivative_au[j] + center[j]) < 1e-10 &&
                 fabs(report.dipole_au[j] - center[j]) < 1e-10;
        for (size_t j = 0; ok && j < 9; ++j) {
            double expected = axis[j/3] * axis[j%3] * (i ? -reference : reference);
            ok = fabs(state[i].dipole_derivative_au[j] - expected) < 1e-9;
        }
    }
    for (size_t j = 0; ok && j < 9; ++j) {
        double expected = axis[j/3] * axis[j%3] * (3.0 - upper) / (3.0 + upper) * reference;
        ok = fabs(report.polarizability_au[j] - expected) < 1e-9;
    }
    if (ok) ok = report.n_orbital_pairs ? fabs(report.minimum_abs_orbital_curvature - curvature) < 1e-9
                                         : isnan(report.minimum_abs_orbital_curvature);
    if (!ok) fprintf(stderr, "native CP N=%d active=%d split=%d upper=%g status=%d %s\n",
                     electrons, active, split, upper, report.status, solve.detail);
    aim_gasscf_ensemble_result_destroy(result);
    aim_gasscf_ensemble_spec_destroy(spec);
    return ok;
}

/* Products of the two normalized s primitives A and B reduce to charge
 * clouds centered at A, B or the midpoint. Their pair integrals are
 * erf(d)/d times the product of their overlaps. */
static int interacting_cases(aim_ctx *ctx, const aim_wfn *seed, const aim_wfn *anion,
                             const aim_axial_orbitals *axial, double s, double h_aa, double h_ab, double z)
{
    const double gg = 1/(2*(1+s)), uu = 1/(2*(1-s));
    const double same = 2/sqrt(AIM_PI), other = erf(1.0);
    const double half = 2*s*erf(0.5), mid = s*s*same;
    const double Jgg = gg*gg*(2*same + 2*other + 8*half + 4*mid);
    const double Juu = uu*uu*(2*same + 2*other - 8*half + 4*mid);
    const double Jgu = gg*uu*(2*same + 2*other - 4*mid);
    const double Kgu = gg*uu*(2*same - 2*other);
    const double hg = (h_aa+h_ab)/(1+s), hu = (h_aa-h_ab)/(1-s);
    /* For a single doubly occupied orbital cos(t)g+sin(t)u, x=sqrt(2)t. */
    const double A = 2*(hu - hg + Jgu - Jgg) + 4*Kgu;
    /* In the full singlet space, g^2 and u^2 mix through Kgu. Only
     * (gu+ug)/sqrt(2) is dipole connected to the lower even root. */
    const double Hgg = 2*hg + Jgg, Huu = 2*hu + Juu;
    const double delta = hypot(Huu - Hgg, 2*Kgu);
    const double gap = hg + hu + Jgu + Kgu - 0.5*(Hgg + Huu - delta);
    const double alpha = 4*z*z*(1 - 2*Kgu/delta)/gap;
    /* A split GAS permits gg and the gu singlet but excludes uu. At the
     * even stationary root gg, L = E_gu - E_gg and B = L + Kgu = A/2.
     * The field drives x and the gu coefficient with the same gradient.
     * Eliminating that coefficient gives S = -A*Kgu/L. The stationary
     * response equals the single-orbital value with zero CI derivative.
     * This tests an indefinite coupled Hessian outside the even sector. */
    const double L = hg + hu + Jgu + Kgu - Hgg;
    /* In the three-electron doublet only the beta electron changes
     * orbital. The two levels share the entire 2*Jgu-Kgu term. */
    const double ion_gap = hu - hg + Juu - Jgg;
    return native_case(ctx, seed, axial, 1, 0, 0.0, 8*z*z/A, NAN, A) &&
           native_case(ctx, seed, axial, 2, 1, 0.0, 8*z*z/A, L, A*Kgu/L) &&
           native_case(ctx, seed, axial, 2, 0, 0.0, alpha, fmin(gap, delta), NAN) &&
           native_case(ctx, anion, axial, 1, 0, 0.0, 2*z*z/ion_gap, NAN, ion_gap);
}

/* Independent derivative fixture for a mixed chart. The zero-field model
 * has E(x,t) = A x^2/2 + b x sin(2t) + gap sin(t)^2, where t is the CI
 * angle. Its field term is F z sin(2t + sqrt(2)x). The Gaussian integrals
 * supply z. This model exercises the CP kernel independently of a GAS solve. */
typedef struct cp_model {
    double A, b, gap;
    double slope;
} cp_model;

static int32_t model_spin(void *context, int32_t n, int32_t nv, const double *in, double *out)
{
    (void)context;
    memcpy(out, in, (size_t)n * (size_t)nv * sizeof(double));
    return AIM_OK;
}

static int32_t model_h(void *context, int32_t n, int32_t nv, const double *in, double *out)
{
    const cp_model *model = context;
    if (n != 2) return AIM_ERR_ARG;
    for (int32_t i = 0; i < nv; ++i) {
        out[2*i] = 0.0;
        out[2*i+1] = model->gap * in[2*i+1];
    }
    return AIM_OK;
}

static int32_t model_x(void *context, const double *op, const double *c, double *out)
{
    (void)context;
    out[0] = op[0]*c[0] + op[1]*c[1];
    out[1] = op[2]*c[0] + op[3]*c[1];
    return AIM_OK;
}

static int32_t model_orbital(void *context, const double *K, double *dF, double *action)
{
    const cp_model *model = context;
    memset(dF, 0, 4*sizeof(double));
    dF[2] = model->A * K[1];
    action[0] = sqrt(2.0) * model->slope * K[1];
    action[1] = sqrt(2.0) * model->b * K[1];
    if (model->slope != 0.0) {
        action[2] = action[1];
        action[3] = -3.0 * action[0];
    }
    return AIM_OK;
}

static int mixed_case(const aim_wfn *seed, const double C[4], double z)
{
    cp_model model = {3.0, 0.25, 2.0, 0.0};
    const double c[] = {1,0}, D[] = {1,0,0,0}, F[] = {0,0,0,0};
    const int32_t space[] = {0,1};
    const aim_gas_cp_root root = {
        .state_id = 5, .weight = 1.0, .two_S = 1, .n_det = 2, .ci = c, .gamma = D,
        .sector = &model, .spin = model_spin, .hamiltonian = model_h, .one_body = model_x
    };
    const aim_gas_cp_view view = {
        .proto = seed, .n_mo = 2, .n_active = 2, .C = C, .space = space, .n_states = 1,
        .roots = &root, .F_gen = F, .work = &model, .orbital = model_orbital
    };
    aim_gasscf_electric_state state;
    aim_gasscf_electric_report report;
    /* Direct inversion of the 2x2 Hessian in (x,t). */
    double expected = z*z*(4*model.gap - 8*sqrt(2.0)*model.b + 4*model.A) /
                      (2*model.gap*model.A - 4*model.b*model.b);
    if (aim_gas_cp_electric(&view, &state, &report) != AIM_OK ||
        !(fabs(state.dipole_derivative_au[8] - expected) < 1e-10)) return 0;
    /* Track both roots with weights 3/4 and 1/4. Add orbital slopes h
     * and -3h so only their weighted sum is stationary. With a common
     * two-state eigenvector angle, every angle derivative of the average
     * carries the weight difference d. The scalar orbital term A is shared. */
    model.slope = 0.5;
    const double c1[] = {0,1}, D1[] = {0,0,0,1};
    aim_gas_cp_root roots[] = {root,root};
    roots[0].weight = 0.75;
    roots[1].weight = 0.25;
    roots[1].state_id = 17;
    roots[1].energy = model.gap;
    roots[1].ci = c1;
    roots[1].gamma = D1;
    aim_gas_cp_view both = view;
    both.n_states = 2;
    both.roots = roots;
    aim_gasscf_electric_state pair[2];
    const double d = 0.5, S = model.A - 2*d*model.b*model.b/model.gap;
    const double dx = d*z*(2*model.b/model.gap - sqrt(2.0))/S;
    const double alpha = 2*z*(z+model.b*dx)/model.gap - sqrt(2.0)*z*dx;
    if (aim_gas_cp_electric(&both, pair, &report) != AIM_OK ||
        !(fabs(report.polarizability_au[8] - d*alpha) < 1e-10) ||
        !(fabs(pair[0].dipole_derivative_au[8] - alpha) < 1e-10) ||
        !(fabs(pair[1].dipole_derivative_au[8] + alpha) < 1e-10) ||
        !(fabs(pair[0].energy_derivative_au[2] - model.slope*dx) < 1e-10) ||
        !(fabs(pair[1].energy_derivative_au[2] + 3*model.slope*dx) < 1e-10)) return 0;
    model.slope = 0.0;
    model.A = 2*model.b*model.b/model.gap;
    if (aim_gas_cp_electric(&view, &state, &report) != AIM_ERR_PRECISION) return 0;
    model.gap = 0.0;
    return aim_gas_cp_electric(&view, &state, &report) == AIM_ERR_PRECISION;
}

int main(void)
{
    const double xyz[] = {0,0,-0.5, 0,0,0.5}, Z[] = {1,1};
    const int32_t atoms[] = {0,1}, l[] = {0,0}, np[] = {1,1};
    const double exps[] = {1,1}, coeff[] = {1,1}, occ[] = {1};
    const double s = exp(-0.5), g = 1/sqrt(2*(1+s)), u = 1/sqrt(2*(1-s));
    const double C[] = {g,g,u,-u};
    const double h_aa = 1.5 - 2*sqrt(2.0/AIM_PI) - erf(sqrt(2.0));
    const double h_ab = s * (1 - 4*erf(1/sqrt(2.0)));
    const double gap = 2*(s*h_aa - h_ab)/(1-s*s);
    const double z = -0.5/sqrt(1-s*s);
    const double reference = 2*z*z/gap;
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, 1);
    aim_wfn *seed = aim_wfn_create_gto(2, Z, xyz, 2, atoms, l, np, exps, coeff, 0, 1, 1, occ, C);
    const double S[] = {1,s,s,1}, h[] = {h_aa,h_ab,h_ab,h_aa};
    aim_axial_orbitals *axial = NULL;
    int ok = ctx && seed && mixed_case(seed, C, z);
    aim_wfn_destroy(seed);
    /* Place the charged system away from the origin and rotate its axis.
     * The dipole becomes the midpoint and all nine derivative entries
     * are probed, including both signs of off-diagonal terms. */
    const double placed[] = {0.5-1.0/7, -0.5-1.5/7, 0.25+3.0/7,
                             0.5+1.0/7, -0.5+1.5/7, 0.25-3.0/7};
    seed = aim_wfn_create_gto(2, Z, placed, 2, atoms, l, np, exps, coeff, 0, 1, 1, occ, C);
    ok = ok && seed &&
             aim_axial_orbitals_create(seed, S, h, 2, C, NULL, 1e-10, &axial) == AIM_OK &&
             native_case(ctx, seed, axial, 1, 0, 0.0, reference, NAN, gap) &&
             native_case(ctx, seed, axial, 2, 0, 0.0, reference, gap, NAN) &&
             native_case(ctx, seed, axial, 2, 0, 1.0, reference, gap, NAN) &&
             native_case(ctx, seed, axial, 2, 0, 3.0, reference, gap, NAN);
    aim_wfn_destroy(seed);
    const double doubly[] = {2}, three[] = {2,1};
    seed = aim_wfn_create_gto(2, Z, placed, 2, atoms, l, np, exps, coeff, 0, 1, 1, doubly, C);
    aim_wfn *anion = aim_wfn_create_gto(2, Z, placed, 2, atoms, l, np, exps, coeff, 0, 1, 2, three, C);
    ok = ok && seed && anion && interacting_cases(ctx, seed, anion, axial, s, h_aa, h_ab, z);
    aim_wfn_destroy(anion);
    aim_axial_orbitals_destroy(axial);
    aim_wfn_destroy(seed);
    aim_ctx_destroy(ctx);
    if (!ok) fprintf(stderr, "GASSCF electric response control failed\n");
    return ok ? 0 : 1;
}
