#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif

/*
 * test_4c_allspace_reference.c — Pointwise and one-center all-space 4c field references
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_4c_internal.h"
#include "aim_test_4c_fixture.h"
#include "aim_test_4c_field_cli.h"
#include "aim_test_4c_he_2e_fixture.h"
#include "aim_test_spinor.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef AIM_BINARY_DIR
#define AIM_BINARY_DIR "."
#endif

enum {
    REF_N = AIM_4C_ALLSPACE_N,
    REF_T = AIM_4C_ALLSPACE_T_DIRAC_SIGNED,
    REF_VNE_ENDPOINT = AIM_4C_ALLSPACE_VNE_ENDPOINT,
    REF_VNE_FIELD = AIM_4C_ALLSPACE_VNE_FIELD,
    REF_C_ENDPOINT = AIM_4C_ALLSPACE_C_ENDPOINT,
    REF_C_VOLUME = AIM_4C_ALLSPACE_C_VOLUME,
    REF_G_ENDPOINT = AIM_4C_ALLSPACE_G_ENDPOINT,
    REF_G_VOLUME = AIM_4C_ALLSPACE_G_VOLUME,
    REF_R_ENDPOINT = AIM_4C_ALLSPACE_R_ENDPOINT,
    REF_R_VOLUME = AIM_4C_ALLSPACE_R_VOLUME,
    REF_B_ENDPOINT = AIM_4C_ALLSPACE_B_ENDPOINT,
    REF_B_VOLUME = AIM_4C_ALLSPACE_B_VOLUME,
    REF_COUNT = AIM_4C_ALLSPACE_N_VALUES
};

static int g_fail;

static int close_scaled(double got, double want, double abs_tol, double rel_tol)
{
    return isfinite(got) && isfinite(want) &&
           fabs(got - want) <= abs_tol + rel_tol * fmax(fabs(got), fabs(want));
}

#define CHECK(cond, ...)                                                        \
    do {                                                                        \
        if (!(cond)) {                                                          \
            fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__);               \
            fprintf(stderr, __VA_ARGS__);                                       \
            fputc('\n', stderr);                                                \
            g_fail = 1;                                                         \
        }                                                                       \
    } while (0)

/* For the balanced one-electron control f = (2a/pi)^(3/4) exp(-a r^2),
 * S = i (a/c) sigma.r f. The derivative part is 3a f^2 and the rest
 * subtraction is -2a^2 r^2 f^2. The signed density changes sign. */
static void check_signed_point(const aim_wfx_4c_density *one, double a)
{
    aim_4c_field_plan plan = {0};
    aim_4c_field_workspace work = {0};
    int32_t rc = aim_4c_field_plan_init(&plan, one);
    if (rc == AIM_OK) rc = aim_4c_field_workspace_init(&work, &plan);
    const double xyz[3] = {1.0, 1.0, 1.0};
    double point[REF_COUNT], nn = NAN;
    if (rc == AIM_OK) rc = aim_4c_field_point(&plan, &work, xyz, point, &nn);
    CHECK(rc == AIM_OK, "one-electron signed point (%d)", rc);
    if (rc == AIM_OK) {
        const double f2 = pow(2.0 * a / AIM_PI, 1.5) * exp(-6.0 * a);
        const double k = a / one->c_light;
        CHECK(close_scaled(point[REF_N], f2 * (1.0 + 3.0 * k * k), 1e-14, 1e-12),
              "density includes the small component");
        CHECK(point[REF_T] < 0.0 && close_scaled(point[REF_T], (3.0 * a - 6.0 * a * a) * f2, 1e-14, 1e-12),
              "signed rest-subtracted kinetic point is negative");
        CHECK(nn == 0.0, "single nucleus has no cross field");
        for (int kch = REF_C_ENDPOINT; kch < REF_COUNT; ++kch)
            CHECK(point[kch] == 0.0, "single electron has zero pair channel %d", kch);
    }
    aim_4c_field_workspace_free(&work);
    aim_4c_field_plan_free(&plan);
}

/* The exact pair density of the field kernel is Gamma = D_pq D_rs - D_ps D_rq + kappa_pqrs, with
 * kappa the loaded active cumulant. A model cumulant on the two occupied spinors of the determinant
 * (kappa_pqrs = kappa_rspq = conj kappa_qpsr, complex entries so that phase and index order matter)
 * must (1) leave every channel bit-for-bit unchanged when it is exactly zero, (2) change the Coulomb,
 * Gaunt and Breit channels, endpoint and volume, when it is not (the retardation channel of this balanced
 * model is zero to rounding either way), and agree in all eight pair channels with the dense signed
 * reference Gamma = D (x) D - exchange + kappa, and (3) be refused, never reduced to its determinant
 * part, when its data are unavailable, in the wrong tier or malformed. */
#define CUM_N 2
#define CUM_IDX(p, q, r, s) ((((p) * CUM_N + (q)) * CUM_N + (r)) * CUM_N + (s))

static void check_active_cumulant(const aim_wfx_4c_density *loaded)
{
    double kre[CUM_N * CUM_N * CUM_N * CUM_N] = {0.0}, kim[CUM_N * CUM_N * CUM_N * CUM_N] = {0.0};
    double zre[CUM_N * CUM_N * CUM_N * CUM_N] = {0.0}, zim[CUM_N * CUM_N * CUM_N * CUM_N] = {0.0};
    int32_t map[CUM_N] = {0, 1};
    kre[CUM_IDX(0, 0, 1, 1)] = kre[CUM_IDX(1, 1, 0, 0)] = 0.031;
    kre[CUM_IDX(0, 1, 1, 0)] = kre[CUM_IDX(1, 0, 0, 1)] = -0.031;
    kre[CUM_IDX(0, 0, 0, 0)] = kre[CUM_IDX(1, 1, 1, 1)] = 0.017;
    kre[CUM_IDX(0, 1, 0, 1)] = 0.013; kim[CUM_IDX(0, 1, 0, 1)] = 0.021;
    kre[CUM_IDX(1, 0, 1, 0)] = 0.013; kim[CUM_IDX(1, 0, 1, 0)] = -0.021;
    kre[CUM_IDX(0, 0, 0, 1)] = kre[CUM_IDX(0, 1, 0, 0)] = 0.011;
    kim[CUM_IDX(0, 0, 0, 1)] = kim[CUM_IDX(0, 1, 0, 0)] = -0.007;
    kre[CUM_IDX(0, 0, 1, 0)] = kre[CUM_IDX(1, 0, 0, 0)] = 0.011;
    kim[CUM_IDX(0, 0, 1, 0)] = kim[CUM_IDX(1, 0, 0, 0)] = 0.007;

    aim_wfx_4c_density zero = *loaded, model = *loaded;
    zero.has_active_2rdm = model.has_active_2rdm = 1;
    zero.xc_tier = model.xc_tier = AIM_XC_EXACT_2RDM;
    zero.n_k2_act = model.n_k2_act = CUM_N;
    zero.rdm2_trace = model.rdm2_trace = loaded->electron_count * (loaded->electron_count - 1.0);
    zero.k2_act_spinors = model.k2_act_spinors = map;
    zero.k2_cum_re = zre; zero.k2_cum_im = zim;
    model.k2_cum_re = kre; model.k2_cum_im = kim;
    CHECK(aim_4c_field_pair_density_supported(loaded) == 1 && aim_4c_field_pair_density_supported(&zero) == 1 &&
          aim_4c_field_pair_density_supported(&model) == 1,
          "determinant, explicit zero cumulant and model cumulant are all supported pair densities");

    aim_4c_field_plan plan_det = {0}, plan_zero = {0}, plan_model = {0};
    aim_4c_field_workspace work_det = {0}, work_zero = {0}, work_model = {0};
    aim_4c_pair_mode_basis basis = {0};
    int32_t rc = aim_4c_field_plan_init(&plan_det, loaded);
    if (rc == AIM_OK) rc = aim_4c_field_plan_init(&plan_zero, &zero);
    if (rc == AIM_OK) rc = aim_4c_field_plan_init(&plan_model, &model);
    if (rc == AIM_OK) rc = aim_4c_field_workspace_init(&work_det, &plan_det);
    if (rc == AIM_OK) rc = aim_4c_field_workspace_init(&work_zero, &plan_zero);
    if (rc == AIM_OK) rc = aim_4c_field_workspace_init(&work_model, &plan_model);
    if (rc == AIM_OK) rc = aim_4c_pair_mode_basis_build(&model, &basis);
    CHECK(rc == AIM_OK && plan_zero.engine.n_k2_nz == 0u && plan_model.engine.n_k2_nz > 0u,
          "plans for the determinant, the zero cumulant and the model cumulant (%d)", rc);
    if (rc == AIM_OK) {
        static const double points[3][3] = {{0.25, 0.1, 0.4}, {-0.6, 0.35, 0.9}, {1.3, -0.8, -0.5}};
        for (int ip = 0; ip < 3; ++ip) {
            double det[REF_COUNT], zer[REF_COUNT], mod[REF_COUNT], nn_det = NAN, nn_zero = NAN, nn_model = NAN;
            aim_4c_pair_field_mode modes[CUM_N * CUM_N];
            aim_4c_pair_field_result pair;
            int32_t prc = aim_4c_field_point(&plan_det, &work_det, points[ip], det, &nn_det);
            if (prc == AIM_OK) prc = aim_4c_field_point(&plan_zero, &work_zero, points[ip], zer, &nn_zero);
            if (prc == AIM_OK) prc = aim_4c_field_point(&plan_model, &work_model, points[ip], mod, &nn_model);
            if (prc == AIM_OK) prc = aim_4c_pair_mode_fields_at(&model, &basis, points[ip], CUM_N * CUM_N, modes);
            if (prc == AIM_OK) prc = aim_4c_pair_field_contract(CUM_N * CUM_N, basis.ordered_pair_weights, modes, &pair);
            CHECK(prc == AIM_OK, "cumulant point %d evaluates (%d)", ip, prc);
            if (prc != AIM_OK) continue;
            CHECK(memcmp(det, zer, sizeof(det)) == 0 && memcmp(&nn_det, &nn_zero, sizeof(nn_det)) == 0,
                  "an explicit zero cumulant reproduces the determinant channels bit for bit at point %d", ip);
            const double expected[] = {pair.coulomb.endpoint, pair.coulomb.volume, pair.gaunt.endpoint,
                pair.gaunt.volume, pair.retardation.endpoint, pair.retardation.volume, pair.breit.endpoint,
                pair.breit.volume};
            for (int k = REF_C_ENDPOINT; k < REF_COUNT; ++k) {
                const double want = expected[k - REF_C_ENDPOINT];
                CHECK(close_scaled(mod[k], want, 2e-13, 2e-12),
                      "model cumulant channel %d at point %d equals the dense signed reference", k, ip);
                /* The balanced model determinant has solenoidal currents, so its retardation channel is zero to
                 * rounding with or without a cumulant; the other six channels must move. */
                if (k != REF_R_ENDPOINT && k != REF_R_VOLUME)
                    CHECK(fabs(mod[k] - det[k]) > 1e-3 * fmax(fabs(mod[k]), fabs(det[k])) && fabs(mod[k] - det[k]) > 1e-12,
                          "model cumulant changes channel %d at point %d (%.6e vs %.6e)", k, ip, mod[k], det[k]);
            }
            for (int k = REF_N; k <= REF_VNE_FIELD; ++k)
                CHECK(mod[k] == det[k], "one-body channel %d is independent of the cumulant at point %d", k, ip);
            CHECK(nn_model == nn_det, "nuclear cross field is independent of the cumulant at point %d", ip);
        }
    }
    aim_4c_pair_mode_basis_free(&basis);
    aim_4c_field_workspace_free(&work_model);
    aim_4c_field_workspace_free(&work_zero);
    aim_4c_field_workspace_free(&work_det);
    aim_4c_field_plan_free(&plan_model);
    aim_4c_field_plan_free(&plan_zero);
    aim_4c_field_plan_free(&plan_det);

    /* Refusals. None of these reduces the state to its determinant part. */
    aim_wfx_4c_density bad = *loaded;
    aim_4c_field_plan plan = {0};
    bad.has_active_2rdm = 1;
    CHECK(aim_4c_field_pair_density_supported(&bad) == 0 && aim_4c_field_plan_init(&plan, &bad) == AIM_ERR_UNSUPPORTED,
          "a declared cumulant without data in the determinant tier");
    aim_4c_field_plan_free(&plan);
    bad = model;
    bad.k2_cum_im = NULL;
    CHECK(aim_4c_field_pair_density_supported(&bad) == 0 && aim_4c_field_plan_init(&plan, &bad) == AIM_ERR_UNSUPPORTED,
          "a cumulant without its imaginary array");
    aim_4c_field_plan_free(&plan);
    bad = model;
    bad.xc_tier = AIM_XC_HF_EXCHANGE;
    CHECK(aim_4c_field_pair_density_supported(&bad) == 0 && aim_4c_field_plan_init(&plan, &bad) == AIM_ERR_UNSUPPORTED,
          "a cumulant in a tier that does not carry it");
    aim_4c_field_plan_free(&plan);
    bad = *loaded;
    bad.xc_tier = AIM_XC_EXACT_2RDM;
    CHECK(aim_4c_field_pair_density_supported(&bad) == 0 && aim_4c_field_plan_init(&plan, &bad) == AIM_ERR_UNSUPPORTED,
          "the exact-2RDM tier without a loaded cumulant");
    aim_4c_field_plan_free(&plan);
    bad = *loaded;
    bad.xc_tier = AIM_XC_NONE;
    CHECK(aim_4c_field_pair_density_supported(&bad) == 0 && aim_4c_field_plan_init(&plan, &bad) == AIM_ERR_UNSUPPORTED,
          "a Hartree-only tier is not an exact pair density for two electrons");
    aim_4c_field_plan_free(&plan);
    bad = *loaded;
    bad.xc_tier = AIM_XC_KS_DFT;
    CHECK(aim_4c_field_pair_density_supported(&bad) == 0 && aim_4c_field_plan_init(&plan, &bad) == AIM_ERR_UNSUPPORTED,
          "a Kohn-Sham tier carries no exact pair density");
    aim_4c_field_plan_free(&plan);
    bad = *loaded;
    bad.k2_act_spinors = map;
    CHECK(aim_4c_field_pair_density_supported(&bad) == 0 && aim_4c_field_plan_init(&plan, &bad) == AIM_ERR_UNSUPPORTED,
          "a determinant that also carries a stray active map is inconsistent");
    aim_4c_field_plan_free(&plan);
    bad = model;
    bad.pair_unavailable = 1;
    CHECK(aim_4c_field_pair_density_supported(&bad) == 0 && aim_4c_field_plan_init(&plan, &bad) == AIM_ERR_UNSUPPORTED,
          "pair data declared unavailable stay unavailable although a cumulant is attached");
    aim_4c_field_plan_free(&plan);
    int32_t repeated[CUM_N] = {1, 1}, outside[CUM_N] = {0, CUM_N};
    bad = model;
    bad.k2_act_spinors = repeated;
    CHECK(aim_4c_field_pair_density_supported(&bad) == 0 && aim_4c_field_plan_init(&plan, &bad) == AIM_ERR_UNSUPPORTED,
          "an active map that repeats a spinor");
    aim_4c_field_plan_free(&plan);
    bad.k2_act_spinors = outside;
    CHECK(aim_4c_field_pair_density_supported(&bad) == 0 && aim_4c_field_plan_init(&plan, &bad) == AIM_ERR_UNSUPPORTED,
          "an active map outside the active spinors");
    aim_4c_field_plan_free(&plan);
    bad = model;
    bad.n_k2_act = CUM_N + 1;
    CHECK(aim_4c_field_pair_density_supported(&bad) == 0 && aim_4c_field_plan_init(&plan, &bad) == AIM_ERR_UNSUPPORTED,
          "more cumulant spinors than active spinors");
    aim_4c_field_plan_free(&plan);
    double nonfinite[CUM_N * CUM_N * CUM_N * CUM_N];
    memcpy(nonfinite, kre, sizeof(nonfinite));
    nonfinite[CUM_IDX(0, 0, 1, 1)] = NAN;
    bad = model;
    bad.k2_cum_re = nonfinite;
    CHECK(aim_4c_field_plan_init(&plan, &bad) == AIM_ERR_PARSE, "a non-finite cumulant entry is refused when the plan is built");
    aim_4c_field_plan_free(&plan);
}
#undef CUM_IDX
#undef CUM_N

static void check_three_center_point(const char *path)
{
    if (aim_test_write_4c_c2v(path, 0) != 0) {
        CHECK(0, "write the three-center Kramers determinant");
        return;
    }
    int32_t rc = AIM_OK;
    aim_wfx_4c_density *loaded = aim_wfx_4c_density_load_state(path, 1, "CI_UNRELAXED", &rc);
    (void)remove(path);
    CHECK(loaded && rc == AIM_OK, "load the three-center Kramers determinant (%d)", rc);
    if (!loaded) return;

    /* Deliberately broad test nuclei make the two kernels distinguishable at ordinary
     * radii. The synthetic determinant has D = I in the occupied Kramers pair. */
    aim_wfx_4c_density d = *loaded;
    double zeta[3] = {0.2, 0.7, 0.0};
    d.nuclear_zeta = zeta;
    aim_4c_field_plan plan = {0};
    aim_4c_field_workspace first = {0}, second = {0};
    aim_4c_pair_mode_basis basis = {0};
    const double x[3] = {0.25, 0.1, 0.4}, far_point[3] = {0.0, 0.0, 40.0};
    double p[REF_COUNT], q[REF_COUNT], nn = NAN, nn2 = NAN;
    aim_4c_pair_field_mode modes[4];
    aim_4c_pair_field_result pair;
    rc = aim_4c_field_plan_init(&plan, &d);
    CHECK(rc == AIM_OK && plan.basis.prepared, "small field plan prepares ordered primitive pairs");
    if (rc == AIM_OK) rc = aim_4c_field_workspace_init(&first, &plan);
    if (rc == AIM_OK) rc = aim_4c_field_workspace_init(&second, &plan);
    if (rc == AIM_OK) rc = aim_4c_field_point(&plan, &first, x, p, &nn);
    if (rc == AIM_OK) rc = aim_4c_pair_mode_basis_build(&d, &basis);
    if (rc == AIM_OK) rc = aim_4c_pair_mode_fields_at(&d, &basis, x, 4, modes);
    if (rc == AIM_OK) rc = aim_4c_pair_field_contract(4, basis.ordered_pair_weights, modes, &pair);
    CHECK(rc == AIM_OK, "three-center field and signed reference modes (%d)", rc);
    if (rc == AIM_OK) {
        double f[3][3], phi = 0.0, cross = 0.0, repulsion = 0.0;
        for (int i = 0; i < 3; ++i) {
            const double *y = d.atom_xyz + 3 * i;
            const double r = hypot(hypot(x[0] - y[0], x[1] - y[1]), x[2] - y[2]);
            const double t = sqrt(zeta[i]) * r;
            const double m = zeta[i] > 0.0 ? erf(t) - 2.0 * t * exp(-t * t) / sqrt(AIM_PI) : 1.0;
            phi += d.atomic_Z[i] * (zeta[i] > 0.0 ? erf(t) : 1.0) / r;
            for (int k = 0; k < 3; ++k) {
                f[i][k] = d.atomic_Z[i] * (x[k] - y[k]) / (r * r * r);
                cross += m * f[i][k] * (modes[0].electric_field[k] + modes[1].electric_field[k]);
            }
        }
        for (int k = 0; k < 3; ++k)
            repulsion += f[0][k] * f[1][k] + f[0][k] * f[2][k] + f[1][k] * f[2][k];
        const double rho = -(modes[0].charge_source + modes[1].charge_source);
        CHECK(close_scaled(p[REF_N], rho, 2e-12, 2e-12) &&
              close_scaled(p[REF_VNE_ENDPOINT], -rho * phi, 2e-12, 2e-12) &&
              close_scaled(p[REF_VNE_FIELD], cross / (4.0 * AIM_PI), 2e-12, 2e-12),
              "Gaussian and point attraction uses the declared source distribution");
        CHECK(close_scaled(nn, repulsion / (4.0 * AIM_PI), 2e-13, 2e-13),
              "point NN volume includes all three distinct pairs, including the H-H cross term");
        const double expected[] = {pair.coulomb.endpoint, pair.coulomb.volume, pair.gaunt.endpoint,
            pair.gaunt.volume, pair.retardation.endpoint, pair.retardation.volume, pair.breit.endpoint,
            pair.breit.volume};
        for (int k = REF_C_ENDPOINT; k < REF_COUNT; ++k)
            CHECK(close_scaled(p[k], expected[k - REF_C_ENDPOINT], 2e-13, 2e-12),
                  "direct three-center point channel %d vs signed dense modes", k);
        CHECK(first.fields.values != second.fields.values && first.fields.correction != second.fields.correction &&
              first.source_scratch != second.source_scratch && first.kinetic_scratch != second.kinetic_scratch,
              "two field workers have disjoint scratch");
        rc = aim_4c_field_point(&plan, &second, far_point, q, &nn2);
        CHECK(rc == AIM_OK && q[REF_N] == 0.0 && q[REF_VNE_FIELD] < 0.0 && q[REF_C_VOLUME] > 0.0 && nn2 > 0.0,
              "nonzero exterior fields survive screened local density (%d)", rc);
        rc = aim_4c_field_point(&plan, &second, x, q, &nn2);
        CHECK(rc == AIM_OK && nn == nn2 && memcmp(p, q, sizeof(p)) == 0, "reused worker reproduces all channels");
        rc = aim_4c_field_point(&plan, &second, d.atom_xyz + 6, q, &nn2);
        CHECK(rc == AIM_ERR_RANGE && nn == nn2 && memcmp(p, q, sizeof(p)) == 0,
              "a nuclear puncture refuses evaluation and preserves the outputs");
    }
    aim_4c_pair_mode_basis_free(&basis);
    aim_4c_field_workspace_free(&second);
    aim_4c_field_workspace_free(&first);
    aim_4c_field_plan_free(&plan);
    d.em_efield[0] = 1e-3;
    CHECK(aim_4c_field_plan_init(&plan, &d) == AIM_ERR_UNSUPPORTED, "applied electric field refused");
    aim_4c_field_plan_free(&plan);
    check_active_cumulant(loaded);
    d = *loaded;
    uint8_t roles[3] = {AIM_CENTER_NUCLEUS, AIM_CENTER_NUCLEUS, AIM_CENTER_EXTERNAL_CHARGE};
    d.center_role = roles;
    CHECK(aim_4c_field_plan_init(&plan, &d) == AIM_ERR_UNSUPPORTED, "external charge refused");
    aim_4c_field_plan_free(&plan);
    d = *loaded;
    d.native_op_has_classes = 1;
    d.native_op_classes[0] = d.native_op_classes[1] = 1;
    d.native_op_classes[2] = d.native_op_classes[3] = 0;
    memcpy(d.native_ss_model, "NONE", sizeof("NONE"));
    CHECK(aim_4c_field_plan_init(&plan, &d) == AIM_ERR_UNSUPPORTED, "missing SS operator class refused");
    aim_4c_field_plan_free(&plan);
    aim_wfx_4c_density_destroy(loaded);
}

static int verify_single_basin(aim_ctx *ctx, const aim_wfx_4c_density *density)
{
    aim_density_source source;
    int32_t rc = aim_wfx_4c_density_as_source(density, &source);
    CHECK(rc == AIM_OK, "construct the J0 spatial density source (%d)", rc);
    if (rc != AIM_OK) return 0;
    const aim_cp_search_options options = {1e-14, 24.0, 6, 0};
    aim_cp cps[64];
    aim_cp_search_report report;
    rc = aim_search_critical_points_source(ctx, &source, &options, 64, cps, &report);
    const int one = rc == AIM_OK && report.n_written == 1 && report.n_found == 1 && report.euler == 1 &&
                    report.counts_nbrc[0] == 1 && report.counts_nbrc[1] == 0 &&
                    report.counts_nbrc[2] == 0 && report.counts_nbrc[3] == 0;
    CHECK(one, "stationary J0 has one isolated attractor and (n,b,r,c)=(1,0,0,0), rc=%d counts=%d,%d,%d,%d",
          rc, report.counts_nbrc[0], report.counts_nbrc[1], report.counts_nbrc[2], report.counts_nbrc[3]);
    return one;
}

static void check_log_density_jet(const aim_wfx_4c_density *density)
{
    if (!density || density->n_active_spinors <= 0) return;
    CHECK(density->prim_cmax && density->prim_log_cmax,
          "loaded 4c density retains both coefficient scales");
    if (!density->prim_cmax || !density->prim_log_cmax) return;
    for (int32_t mu = 0; mu < density->n_prims; ++mu) {
        const double coefficient_scale = density->prim_cmax[mu];
        const double cached_log = density->prim_log_cmax[mu];
        CHECK(isfinite(coefficient_scale), "primitive %d has finite coefficient scale", (int)mu);
        if (coefficient_scale > 0.0) {
            CHECK(isfinite(cached_log) && cached_log == log(coefficient_scale),
                  "primitive %d caches the exact logarithm of its coefficient scale", (int)mu);
        } else {
            CHECK(cached_log == 0.0, "zero-coefficient primitive %d has a finite skipped log slot", (int)mu);
        }
    }
    const size_t scratch_count = (size_t)density->n_active_spinors * 80u;
    double *scratch = (double *)malloc(scratch_count * sizeof(double));
    CHECK(scratch != NULL, "allocate strict 4c log-density jet workspace");
    if (!scratch) return;

    const double near_xyz[3] = {0.37, -0.21, 0.44};
    double rho = NAN, grad[3] = {NAN, NAN, NAN}, hess[9] = {NAN};
    int32_t rc = aim_wfx_4c_density_eval_point(density, near_xyz, 2, &rho, grad, hess);
    CHECK(rc == AIM_OK && rho > 0.0, "ordinary near-field 4c density evaluates for log-jet parity (%d)", rc);
    if (rc == AIM_OK && rho > 0.0) {
        double ln_rho = NAN, grad_ln[3] = {NAN, NAN, NAN}, hess_ln[9] = {NAN};
        rc = aim_wfx_4c_log_density_jet(density, near_xyz, 2, scratch, &ln_rho, grad_ln, hess_ln);
        CHECK(rc == AIM_OK, "strict 4c log-density jet evaluates near the basis centre (%d)", rc);
        if (rc == AIM_OK) {
            CHECK(close_scaled(ln_rho, log(rho), 2e-13, 0.0),
                  "near-field log-density matches the ordinary density evaluation");
            for (int32_t i = 0; i < 3; ++i) {
                const double expected = grad[i] / rho;
                CHECK(close_scaled(grad_ln[i], expected, 2e-12, 0.0),
                      "near-field log-gradient component %d matches ordinary jets", (int)i);
                for (int32_t j = 0; j < 3; ++j) {
                    const double expected_h = hess[3 * i + j] / rho -
                                              (grad[i] / rho) * (grad[j] / rho);
                    CHECK(close_scaled(hess_ln[3 * i + j], expected_h, 3e-11, 0.0),
                          "near-field log-Hessian component %d,%d matches ordinary jets", (int)i, (int)j);
                }
            }
        }
    }

    const double alpha = 0.73;
    const double radius = 40.0;
    const double tail_xyz[3] = {radius, 0.0, 0.0};
    double raw_tail = NAN, raw_grad[3] = {NAN, NAN, NAN}, raw_hess[9] = {NAN};
    rc = aim_wfx_4c_density_eval_point(density, tail_xyz, 2, &raw_tail, raw_grad, raw_hess);
    CHECK(rc == AIM_OK && raw_tail == 0.0,
          "ordinary screened 4c density retains its established zero result in the remote tail (%d, %.3e)",
          rc, raw_tail);
    double tail_ln = NAN, tail_grad[3] = {NAN, NAN, NAN}, tail_hess[9] = {NAN};
    rc = aim_wfx_4c_log_density_jet(density, tail_xyz, 2, scratch, &tail_ln, tail_grad, tail_hess);
    CHECK(rc == AIM_OK, "unscreened scaled log-jet evaluates the remote Gaussian tail (%d)", rc);
    if (rc == AIM_OK) {
        const double b = (alpha / AIM_C_AU) * (alpha / AIM_C_AU);
        const double r2 = radius * radius;
        const double denom = 1.0 + b * r2;
        const double expected_ln = 1.5 * log(2.0 * alpha / AIM_PI) - 2.0 * alpha * r2 + log(denom);
        const double expected_grad[3] = {
            -4.0 * alpha * radius + 2.0 * b * radius / denom, 0.0, 0.0};
        double expected_hess[9] = {0.0};
        for (int32_t i = 0; i < 3; ++i) {
            expected_hess[3 * i + i] = -4.0 * alpha + 2.0 * b / denom;
            for (int32_t j = 0; j < 3; ++j)
                expected_hess[3 * i + j] -=
                    4.0 * b * b * tail_xyz[i] * tail_xyz[j] / (denom * denom);
        }
        CHECK(close_scaled(tail_ln, expected_ln, 2e-11, 0.0),
              "remote log-density matches the independent Gaussian-polynomial formula");
        for (int32_t i = 0; i < 3; ++i) {
            CHECK(close_scaled(tail_grad[i], expected_grad[i], 2e-11, 0.0),
                  "remote log-gradient component %d matches the independent formula", (int)i);
            for (int32_t j = 0; j < 3; ++j)
                CHECK(close_scaled(tail_hess[3 * i + j], expected_hess[3 * i + j], 3e-11, 0.0),
                      "remote log-Hessian component %d,%d matches the independent formula", (int)i, (int)j);
        }
    }

    /* Turning the occupied large s primitive into p_x makes every occupied component vanish at the origin. */
    int32_t node_primitive = -1;
    for (int32_t mu = 0; mu < density->n_prim_l; ++mu) {
        if (density->terms[mu].exp_xyz[0] == 0 && density->terms[mu].exp_xyz[1] == 0 &&
            density->terms[mu].exp_xyz[2] == 0 && density->prim_cmax[mu] > 0.0) {
            node_primitive = mu;
            break;
        }
    }
    CHECK(node_primitive >= 0, "one-electron fixture exposes a nonzero large-component s primitive");
    if (node_primitive >= 0) {
        const int32_t saved_lx = density->terms[node_primitive].exp_xyz[0];
        density->terms[node_primitive].exp_xyz[0] = 1;
        const double node_xyz[3] = {0.0, 0.0, 0.0};
        double node_ln = 31.0, node_grad[3] = {32.0, 33.0, 34.0}, node_hess[9];
        for (int32_t i = 0; i < 9; ++i) node_hess[i] = 35.0 + i;
        rc = aim_wfx_4c_log_density_jet(
            density, node_xyz, 2, scratch, &node_ln, node_grad, node_hess);
        density->terms[node_primitive].exp_xyz[0] = saved_lx;
        CHECK(rc == AIM_ERR_RANGE && node_ln == 31.0 && node_grad[0] == 32.0 && node_grad[2] == 34.0 &&
                  node_hess[0] == 35.0 && node_hess[8] == 43.0,
              "an exact synthetic J0 node is refused without modifying outputs (%d)", rc);
    }

    const double bad_xyz[3] = {NAN, 0.0, 0.0};
    double unchanged_ln = 17.0, unchanged_grad[3] = {18.0, 19.0, 20.0}, unchanged_hess[9];
    for (int32_t i = 0; i < 9; ++i) unchanged_hess[i] = 21.0 + i;
    rc = aim_wfx_4c_log_density_jet(
        density, bad_xyz, 2, scratch, &unchanged_ln, unchanged_grad, unchanged_hess);
    CHECK(rc == AIM_ERR_RANGE && unchanged_ln == 17.0 && unchanged_grad[0] == 18.0 &&
              unchanged_grad[2] == 20.0 && unchanged_hess[0] == 21.0 && unchanged_hess[8] == 29.0,
          "nonfinite input is refused without modifying caller outputs (%d)", rc);
    free(scratch);
}

/* The exact analytic molecular reference refuses a size it will not contract, never replacing the
 * contraction by quadrature, and it names the limit it stopped at. The smallest quartet limit that
 * lets each reference through is found by bisection, so the boundary itself is tested: the
 * reference closes exactly at the limit and is refused one quartet below it. */
static uint64_t reference_quartet_threshold(aim_ctx *ctx, const aim_wfx_4c_density *density, uint32_t op,
                                            double *energy_at_threshold)
{
    uint64_t lo = 1u, hi = UINT64_C(1) << 40;
    double energy = NAN;
    aim_4c_ref_limits limits = {hi, 0u};
    if (aim_4c_mol_ref_energy_limited(ctx, density, op, &limits, &energy) != AIM_OK) return 0u;
    limits.max_quartets = lo;
    if (aim_4c_mol_ref_energy_limited(ctx, density, op, &limits, &energy) == AIM_OK) return 0u;
    while (hi - lo > 1u) {
        const uint64_t mid = lo + (hi - lo) / 2u;
        limits.max_quartets = mid;
        if (aim_4c_mol_ref_energy_limited(ctx, density, op, &limits, &energy) == AIM_OK) hi = mid;
        else lo = mid;
    }
    limits.max_quartets = hi;
    if (aim_4c_mol_ref_energy_limited(ctx, density, op, &limits, energy_at_threshold) != AIM_OK) return 0u;
    return hi;
}

static void check_reference_limits(aim_ctx *ctx, const aim_wfx_4c_density *density, const char *label)
{
    if (density->xc_tier == AIM_XC_NONE) return; /* no pair interaction: nothing to contract */
    static const struct { uint32_t op; const char *name; const char *operator_label; } ops[3] = {
        {AIM_4C_BIE_COULOMB, "DC", "Coulomb molecular"},
        {AIM_4C_BIE_GAUNT, "DCG", "Coulomb+Gaunt molecular"},
        {AIM_4C_BIE_BREIT, "DCB", "Coulomb+Gaunt+retardation molecular"}};
    uint64_t threshold[3] = {0u, 0u, 0u};
    for (int32_t i = 0; i < 3; ++i) {
        double default_energy = NAN, at_threshold = NAN, below = 123.0;
        CHECK(aim_4c_mol_ref_energy(ctx, density, ops[i].op, &default_energy) == AIM_OK && isfinite(default_energy),
              "%s default limits evaluate the %s reference", label, ops[i].name);
        threshold[i] = reference_quartet_threshold(ctx, density, ops[i].op, &at_threshold);
        CHECK(threshold[i] > 1u, "%s %s reference has a finite quartet threshold (%llu)", label, ops[i].name,
              (unsigned long long)threshold[i]);
        if (threshold[i] <= 1u) continue;
        CHECK(fabs(at_threshold - default_energy) <= 1e-12 * fmax(1.0, fabs(default_energy)),
              "%s %s reference at its limit equals the default result (%.16g vs %.16g)", label, ops[i].name,
              at_threshold, default_energy);
        aim_error_detail_clear();
        aim_4c_ref_limits limits = {threshold[i] - 1u, 0u};
        const int32_t rc = aim_4c_mol_ref_energy_limited(ctx, density, ops[i].op, &limits, &below);
        char want[96];
        (void)snprintf(want, sizeof(want), "limit of %llu", (unsigned long long)(threshold[i] - 1u));
        const char *detail = aim_last_error_detail();
        CHECK(rc == AIM_ERR_UNSUPPORTED && isnan(below) && strstr(detail, ops[i].operator_label) != NULL &&
              strstr(detail, "primitive-pair quartets") != NULL && strstr(detail, "more than") != NULL &&
              strstr(detail, want) != NULL,
              "%s %s reference one quartet below its limit is refused and names it (%d): %s", label, ops[i].name,
              (int)rc, detail);
        aim_error_detail_clear();
        limits.max_quartets = 0u;
        limits.max_matrix_bytes = 1u;
        below = 123.0;
        const int32_t mrc = aim_4c_mol_ref_energy_limited(ctx, density, ops[i].op, &limits, &below);
        detail = aim_last_error_detail();
        CHECK(mrc == AIM_ERR_UNSUPPORTED && isnan(below) && strstr(detail, ops[i].operator_label) != NULL &&
              strstr(detail, "pair-density matrix") != NULL && strstr(detail, "limit of") != NULL,
              "%s %s reference above its matrix limit is refused and names it (%d): %s", label, ops[i].name,
              (int)mrc, detail);
    }
    CHECK(threshold[0] <= threshold[1] && threshold[1] <= threshold[2],
          "%s the quartet work grows with the operator: DC %llu <= DCG %llu <= DCB %llu", label,
          (unsigned long long)threshold[0], (unsigned long long)threshold[1], (unsigned long long)threshold[2]);
    printf("%s exact reference quartet limits that admit DC %llu, DCG %llu, DCB %llu\n", label,
           (unsigned long long)threshold[0], (unsigned long long)threshold[1], (unsigned long long)threshold[2]);
}

static int compare_integrals(aim_ctx *ctx, const aim_wfx_4c_density *density, const char *label,
                             int check_native_manifest)
{
    aim_4c_allspace_field_result field;
    memset(&field, 0, sizeof(field));
    int32_t rc = aim_wfx_4c_bie_allspace_field(density, &field);
    CHECK(rc == AIM_OK, "%s all-space pair/kinetic evaluator converges (%d)", label, rc);
    if (rc != AIM_OK) return 0;
    int32_t wfx_state = -1, source_root = -1, source_symmetry = -1;
    char density_kind[64] = {0};
    double electron_count = NAN, rdm_trace = NAN;
    rc = aim_wfx_4c_density_get_state(density, &wfx_state, density_kind, (int32_t)sizeof(density_kind),
                                      &source_root, &source_symmetry, &electron_count, &rdm_trace);
    CHECK(rc == AIM_OK && wfx_state > 0 && density_kind[0] != '\0' &&
          isfinite(electron_count) && isfinite(rdm_trace),
          "%s selected source identity and finite trace are reported (%d)", label, rc);
    if (rc != AIM_OK) return 0;
    printf("%s selected_wfx_state=%d density_kind=%s electrons=%.12g rdm_trace=%.12g "
           "source_root=%d source_symmetry=%d\n",
           label, (int)wfx_state, density_kind, electron_count, rdm_trace, (int)source_root, (int)source_symmetry);
    CHECK(verify_single_basin(ctx, density), "%s project domain is one isolated basin", label);
    const double *values = field.value;
    const double *errors = field.error;

    double ref_n = NAN, ref_t = NAN, ref_vne = NAN, dipole[3] = {NAN, NAN, NAN};
    rc = aim_4c_mol_ref_1e(ctx, density, &ref_n, &ref_t, &ref_vne, dipole);
    CHECK(rc == AIM_OK, "%s independent one-electron whole-space reference (%d)", label, rc);
    double ref_dc = NAN, ref_dcg = NAN, ref_dcb = NAN;
    if (rc == AIM_OK) {
        CHECK(aim_4c_mol_ref_energy(ctx, density, AIM_4C_BIE_COULOMB, &ref_dc) == AIM_OK,
              "%s independent Dirac-Coulomb molecular reference", label);
        CHECK(aim_4c_mol_ref_energy(ctx, density, AIM_4C_BIE_GAUNT, &ref_dcg) == AIM_OK,
              "%s independent Dirac-Coulomb-Gaunt molecular reference", label);
        CHECK(aim_4c_mol_ref_energy(ctx, density, AIM_4C_BIE_BREIT, &ref_dcb) == AIM_OK,
              "%s independent full-Breit molecular reference", label);
    }
    check_reference_limits(ctx, density, label);
    const double ref_ee_c = ref_dc - ref_t - ref_vne;
    const double ref_ee_g = ref_dcg - ref_dc;
    const double ref_ee_r = ref_dcb - ref_dcg;
    const double ref_ee_b = ref_dcb - ref_dc;
    const double targets[REF_COUNT] = {ref_n, ref_t, ref_vne, ref_vne,
                                       ref_ee_c, ref_ee_c, ref_ee_g, ref_ee_g,
                                       ref_ee_r, ref_ee_r, ref_ee_b, ref_ee_b};
    const char *const names[REF_COUNT] = {"N", "signed_T", "Vne_endpoint", "Vne_field",
                                          "C_endpoint", "C_volume", "G_endpoint", "G_volume",
                                          "R_endpoint", "R_volume", "Breit_endpoint", "Breit_volume"};
    for (int32_t k = 0; k < REF_COUNT; ++k) {
        const double tolerance = 5e-8 + 8.0 * errors[k];
        CHECK(close_scaled(values[k], targets[k], tolerance, 0.0),
              "%s %s %.16g vs independent whole-molecule %.16g (quadrature delta %.3e)",
              label, names[k], values[k], targets[k], errors[k]);
    }
    const double field_pair = values[REF_C_VOLUME] + values[REF_B_VOLUME];
    const double full_field_energy = values[REF_T] + values[REF_VNE_FIELD] + field_pair;
    const double full_error = errors[REF_T] + errors[REF_VNE_FIELD] + errors[REF_C_VOLUME] + errors[REF_B_VOLUME];
    CHECK(close_scaled(full_field_energy, ref_dcb, 5e-8 + 8.0 * full_error, 0.0),
          "%s signed T plus all-space Coulomb/direct Breit field volumes closes to independent full-Breit molecular energy",
          label);
    CHECK(close_scaled(values[REF_B_VOLUME], values[REF_G_VOLUME] + values[REF_R_VOLUME], 2e-11, 2e-10),
          "%s direct Breit volume reconciles with its separately accumulated pair channels", label);

    if (check_native_manifest) {
        double native_operator_reference[4] = {NAN, NAN, NAN, NAN};
        CHECK(aim_4c_mol_ref_native_terms(ctx, density, native_operator_reference) == AIM_OK,
              "%s verifies the selected state-bound complete native operator record", label);
        CHECK(density->native_op_has_classes && density->native_op_classes[0] == 1 &&
              density->native_op_classes[1] == 1 && density->native_op_classes[2] == 1 &&
              density->native_op_classes[3] == 1 && strcmp(density->native_ss_model, "NONE") == 0,
              "%s host manifest declares the fully retained DCB pair operator", label);
        double native_one = NAN, native_two = NAN, native_total = NAN;
        int have_one = 0, have_two = 0, have_total = 0;
        for (int32_t i = 0; i < density->n_native_terms; ++i) {
            const char *name = density->native_term_names + (size_t)i * density->native_term_stride;
            if (strcmp(name, "one_electron") == 0) { native_one = density->native_term_values[i]; have_one = 1; }
            else if (strcmp(name, "two_electron") == 0) { native_two = density->native_term_values[i]; have_two = 1; }
            else if (strcmp(name, "total") == 0) { native_total = density->native_term_values[i]; have_total = 1; }
            else if (strcmp(name, "nuclear_repulsion") == 0 && density->native_term_values[i] != 0.0) {
                CHECK(0, "%s one-center host has no nuclear-repulsion contribution", label);
            } else if (strcmp(name, "small_small_model") == 0 && density->native_term_values[i] != 0.0) {
                CHECK(0, "%s host has no separate small-small model contribution", label);
            } else if (strcmp(name, "total") != 0 && strcmp(name, "one_electron") != 0 &&
                       strcmp(name, "two_electron") != 0 && strcmp(name, "nuclear_repulsion") != 0 &&
                       strcmp(name, "small_small_model") != 0 && density->native_term_values[i] != 0.0) {
                CHECK(0, "%s host contains an unevaluated nonzero term %s", label, name);
            }
        }
        CHECK(have_one && have_two && have_total, "%s native manifest has one_electron, two_electron and total", label);
        if (have_one && have_two && have_total) {
            CHECK(close_scaled(values[REF_T] + values[REF_VNE_FIELD], native_one, 8e-8, 0.0),
                  "%s integrated one-electron channel vs host aggregate term", label);
            CHECK(close_scaled(field_pair, native_two, 8e-8, 0.0) &&
                      close_scaled(field_pair, native_operator_reference[2], 8e-8, 0.0),
                  "%s integrated full pair-field aggregate vs host two-electron term", label);
            CHECK(close_scaled(full_field_energy, native_total, 1e-7, 0.0),
                  "%s integrated field energy vs host native total", label);
            printf("%s native aggregate one_electron=%.15g two_electron=%.15g total=%.15g; "
                   "field residual=%.3e (no host Gaunt/retardation split inferred)\n",
                   label, native_one, native_two, native_total, full_field_energy - native_total);
        }
    }
    printf("%s field integrals N=%.15g T_Dirac_signed=%.15g Vne=%.15g Coulomb=%.15g Gaunt=%.15g "
           "retardation=%.15g Breit=%.15g E_field=%.15g E_reference=%.15g delta=%+.3e\n",
           label, values[REF_N], values[REF_T], values[REF_VNE_FIELD], values[REF_C_VOLUME],
           values[REF_G_VOLUME], values[REF_R_VOLUME], values[REF_B_VOLUME], full_field_energy, ref_dcb,
           full_field_energy - ref_dcb);
    printf("%s selector=stationary_3D_J0; M1=open; kinetic=signed_rest_subtracted_Dirac; "
           "active_2rdm_cumulant=%s; regional_kinetic_K2=open; "
           "joint_quantum_nuclear=not_applicable; worldtube=not_applicable\n",
           label, density->has_active_2rdm ? "present" : "absent_determinant_pair_only");
    printf("%s compactified radial order=%d angular points=%d dN=%.3e dT=%.3e dVne=(%.3e,%.3e) "
           "dC=(%.3e,%.3e) dG=(%.3e,%.3e) dR=(%.3e,%.3e) dBreit=(%.3e,%.3e)\n",
           label, (int)field.radial_order, (int)field.angular_points, errors[REF_N], errors[REF_T], errors[REF_VNE_ENDPOINT], errors[REF_VNE_FIELD],
           errors[REF_C_ENDPOINT], errors[REF_C_VOLUME], errors[REF_G_ENDPOINT], errors[REF_G_VOLUME],
           errors[REF_R_ENDPOINT], errors[REF_R_VOLUME], errors[REF_B_ENDPOINT], errors[REF_B_VOLUME]);
    return !g_fail;
}

static aim_wfx_4c_density *load_synthetic_state(const char *path, int two_electron)
{
    int32_t status = AIM_OK;
    aim_wfx_4c_density *density = two_electron
        ? aim_wfx_4c_density_load_state(path, 1, "DHF", &status)
        : aim_wfx_4c_density_load_state(path, 1, "CI_UNRELAXED", &status);
    CHECK(density && status == AIM_OK, "%s synthetic WFX state loads (%d)", two_electron ? "two-electron" : "one-electron", status);
    if (density) {
        CHECK(!density->has_active_2rdm && !density->pair_unavailable,
              "%s fixture is a supported determinant-only pair state", two_electron ? "two-electron" : "one-electron");
    }
    return density;
}

static int project_field_route(aim_ctx *ctx, const char *source_wfx, double expected_energy)
{
    if (!aim_has_hdf5()) {
        puts("4c project route skipped because HDF5 is unavailable");
        return 1;
    }
    char field_h5[1024], component_h5[1024], roundtrip_wfx[1024], roundtrip_h5[1024], bie_off_h5[1024];
    char json[1024], json_h5[1024];
    char cli_out[65536];
    (void)snprintf(field_h5, sizeof(field_h5), "%s/test_4c_field_project.aimh5", AIM_BINARY_DIR);
    (void)snprintf(component_h5, sizeof(component_h5), "%s/test_4c_component_project.aimh5", AIM_BINARY_DIR);
    (void)snprintf(roundtrip_wfx, sizeof(roundtrip_wfx), "%s/test_4c_field_project_rt.wfx", AIM_BINARY_DIR);
    (void)snprintf(roundtrip_h5, sizeof(roundtrip_h5), "%s/test_4c_field_project_rt.aimh5", AIM_BINARY_DIR);
    (void)snprintf(bie_off_h5, sizeof(bie_off_h5), "%s/test_4c_field_project_bie_off.aimh5", AIM_BINARY_DIR);
    (void)snprintf(json, sizeof(json), "%s/test_4c_field_project.json", AIM_BINARY_DIR);
    (void)snprintf(json_h5, sizeof(json_h5), "%s/test_4c_field_project_json.aimh5", AIM_BINARY_DIR);
    (void)remove(field_h5); (void)remove(component_h5); (void)remove(roundtrip_wfx);
    (void)remove(roundtrip_h5); (void)remove(bie_off_h5); (void)remove(json); (void)remove(json_h5);

    int32_t rc = aim_wfx_to_h5(source_wfx, field_h5);
    CHECK(rc == AIM_OK, "import one-electron 4c state for field project route (%d)", rc);
    int32_t n_cps = 0, n_atoms = 0;
    if (rc == AIM_OK) {
        rc = aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0);
        CHECK(rc == AIM_OK, "select automatic four-component partition routing (%d)", rc);
    }
    if (rc == AIM_OK) {
        rc = aim_h5_run_project(ctx, field_h5, AIM_H5_BIE_AUTO, 0, &n_cps, &n_atoms);
        CHECK(rc == AIM_OK && n_cps >= 1 && n_atoms == 1,
              "automatic project entry writes the verified one-basin field route (rc=%d cps=%d atoms=%d)",
              rc, n_cps, n_atoms);
    }
    char partition[64] = {0};
    if (rc == AIM_OK) {
        CHECK(aim_h5_read_bie_partition(field_h5, partition, sizeof(partition), NULL) == AIM_OK &&
                  strcmp(partition, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_FIELD) == 0,
              "automatic project records the canonical one-basin field partition token");
        aim_h5_bie_status_record bie_status;
        CHECK(aim_h5_read_bie_status(field_h5, &bie_status) == AIM_OK &&
                  strcmp(bie_status.status, "available") == 0 && bie_status.recorded == 1 &&
                  bie_status.inferred == 0,
              "automatic four-component field route records BIE availability");
        int32_t rows = 0, has_bie = 0;
        aim_atom_result field_row;
        aim_basin_error field_error;
        memset(&field_row, 0, sizeof(field_row));
        memset(&field_error, 0, sizeof(field_error));
        CHECK(aim_h5_read_basins(field_h5, &rows, &has_bie, 1, &field_row, &field_error) == AIM_OK &&
                  rows == 1 && has_bie == 1 && close_scaled(field_row.E_BIE, expected_energy, 2e-7, 0.0) &&
                  isnan(field_row.G) && isnan(field_row.K) && isfinite(field_row.V_BIE),
              "the field row matches the independent one-electron whole-space operator energy");
        aim_h5_4c_field_record field_record;
        const int32_t field_record_rc = aim_h5_read_4c_field_record(field_h5, &field_record);
        CHECK(field_record_rc == AIM_OK && field_record.operator_flag == AIM_4C_BIE_COULOMB &&
                  strcmp(field_record.kinetic, "signed_rest_subtracted_Dirac") == 0 &&
                  strcmp(field_record.selector_effective_id, "J0_space") == 0 &&
                  strcmp(field_record.selector_representation_id, "dirac_4c") == 0 &&
                  field_record.selector_registry_marks[0] == AIM_MARK_OPEN &&
                  field_record.selector_marks_met == 4 &&
                  strcmp(field_record.density_kind, "CI_UNRELAXED") == 0 &&
                  field_record.selected_wfx_state == 1 && field_record.native_status == 0,
              "field record exposes the bound operator, source state and actual J0 selector marks (%d)",
              field_record_rc);
        if (field_record_rc == AIM_OK) {
            int32_t field_regions = 0;
            aim_h5_4c_adaptive_region field_region;
            CHECK(aim_h5_read_4c_field_regions(field_h5, 0, NULL, &field_regions) == AIM_OK &&
                      field_regions == 1,
                  "query a legacy one-centre field row through the dynamic accessor");
            CHECK(aim_h5_read_4c_field_regions(field_h5, 1, &field_region, &field_regions) == AIM_OK &&
                      field_regions == 1 && field_region.basin_row_index == 0 &&
                      field_region.field.atom_index == 0 && field_region.active_region == 1 &&
                      (field_region.metadata_flags & AIM_H5_4C_FIELD_REGION_HAS_DIPOLE_ORIGIN) != 0 &&
                      (field_region.metadata_flags & AIM_H5_4C_FIELD_REGION_HAS_ANGULAR_ERROR) == 0 &&
                      isnan(field_region.estimator_error[AIM_H5_4C_FIELD_ESTIMATE_ANGULAR][AIM_H5_4C_FIELD_N]),
                  "legacy one-centre rows expose translated dipole origin and unavailable estimator metadata");
            CHECK(close_scaled(field_record.value[AIM_H5_4C_FIELD_N], field_record.reference_N, 2e-8, 0.0) &&
                      close_scaled(field_record.value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED],
                                   field_record.reference_T_dirac, 2e-8, 2e-10) &&
                      close_scaled(field_record.value[AIM_H5_4C_FIELD_VNE_FIELD],
                                   field_record.reference_V_ne, 2e-8, 2e-10) &&
                      close_scaled(field_record.field_E_coulomb, field_row.E_BIE, 2e-8, 2e-10),
                  "field readback preserves raw channels and their independent molecular reference");
            CHECK(isnan(field_record.native_host_terms[0]) && isnan(field_record.native_aim_terms[0]) &&
                      isnan(field_record.native_host_minus_aim[0]),
                  "a one-electron project without a native manifest does not fabricate native terms");
        }
        int32_t aom_groups = -1;
        CHECK(aim_h5_read_aom_status(field_h5, 0, NULL, &aom_groups) == AIM_OK && aom_groups == 0,
              "the field route does not report an AOM quantity that it did not compute");

        int cli_rc = aim_test_4c_verify_audit(field_h5, cli_out, sizeof(cli_out));
        CHECK(cli_rc == 0 && strstr(cli_out, "field_energy_closure=passed") != NULL &&
                  strstr(cli_out, "field_native_status=0") != NULL &&
                  strstr(cli_out, "native_terms=unresolved") != NULL &&
                  strstr(cli_out, "status=partial") != NULL,
              "CLI field audit passes independent closure and reports unavailable native terms as partial (rc=%d): %s",
              cli_rc, cli_out);

        rc = aim_wfx_to_h5(source_wfx, bie_off_h5);
        CHECK(rc == AIM_OK, "import a fresh source for the BIE-off field selector check (%d)", rc);
        if (rc == AIM_OK) {
            rc = aim_ctx_set_param_str(ctx, "basin.bie_partition",
                                       AIM_BIE_PARTITION_PUNCTURED_MAXWELL_FIELD, NULL, 0);
            CHECK(rc == AIM_OK, "select explicit field partition for the BIE-off refusal (%d)", rc);
        }
        if (rc == AIM_OK) {
            rc = aim_h5_run_project(ctx, bie_off_h5, 0, 0, &n_cps, &n_atoms);
            CHECK(rc == AIM_ERR_ARG,
                  "a named field partition cannot be selected when compute_bie is off (%d)", rc);
            aim_h5_4c_field_record no_field_record;
            CHECK(aim_h5_read_bie_partition(bie_off_h5, partition, sizeof(partition), NULL) == AIM_ERR_UNSUPPORTED &&
                      aim_h5_read_4c_field_record(bie_off_h5, &no_field_record) == AIM_ERR_UNSUPPORTED,
                  "the BIE-off refusal does not write an energy token or field diagnostics");
        }

        rc = aim_ctx_set_param_str(ctx, "basin.bie_partition",
                                   AIM_BIE_PARTITION_PUNCTURED_MAXWELL_RAY, NULL, 0);
        CHECK(rc == AIM_OK, "select incompatible scalar partition on an existing 4c project (%d)", rc);
        if (rc == AIM_OK) {
            rc = aim_h5_run_project(ctx, field_h5, AIM_H5_BIE_ON, 0, &n_cps, &n_atoms);
            CHECK(rc == AIM_ERR_UNSUPPORTED, "reject unsupported scalar route before changing field data (%d)", rc);
            CHECK(aim_h5_read_bie_status(field_h5, &bie_status) == AIM_OK &&
                      strcmp(bie_status.status, "available") == 0 && bie_status.recorded == 1 &&
                      bie_status.inferred == 0 &&
                      aim_h5_read_bie_partition(field_h5, partition, sizeof(partition), NULL) == AIM_OK &&
                      strcmp(partition, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_FIELD) == 0,
                  "an incompatible rerun leaves the earlier recorded field result intact");
        }
        (void)aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0);
        rc = aim_h5_to_wfx(field_h5, roundtrip_wfx);
        CHECK(rc == AIM_OK, "write field partition through the WFX summary (%d)", rc);
        if (rc == AIM_OK) rc = aim_wfx_to_h5(roundtrip_wfx, roundtrip_h5);
        CHECK(rc == AIM_OK &&
                  aim_h5_read_bie_partition(roundtrip_h5, partition, sizeof(partition), NULL) == AIM_OK &&
                  strcmp(partition, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_FIELD) == 0,
              "WFX roundtrip retains the field partition token (%d)", rc);
        if (rc == AIM_OK) {
            aim_h5_4c_field_record token_record;
            CHECK(aim_h5_read_4c_field_record(roundtrip_h5, &token_record) == AIM_ERR_UNSUPPORTED,
                  "WFX token roundtrip does not fabricate missing field diagnostics");
        }
        cli_rc = aim_test_4c_verify_audit(roundtrip_wfx, cli_out, sizeof(cli_out));
        CHECK(cli_rc == 0 && strstr(cli_out, "field_diagnostics=unavailable") != NULL &&
                  strstr(cli_out, "field_diagnostics_unavailable") != NULL &&
                  strstr(cli_out, "status=partial") != NULL,
              "CLI WFX token-only audit remains partial without field diagnostics (rc=%d): %s", cli_rc, cli_out);

        rc = aim_json_export_file(field_h5, json);
        CHECK(rc == AIM_OK, "write field partition through the JSON summary (%d)", rc);
        if (rc == AIM_OK) rc = aim_json_import_to_h5(json, json_h5);
        CHECK(rc == AIM_OK &&
                  aim_h5_read_bie_partition(json_h5, partition, sizeof(partition), NULL) == AIM_OK &&
                  strcmp(partition, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_FIELD) == 0,
              "JSON roundtrip retains the field partition token (%d)", rc);
        if (rc == AIM_OK) {
            aim_h5_4c_field_record token_record;
            CHECK(aim_h5_read_4c_field_record(json_h5, &token_record) == AIM_OK &&
                      token_record.operator_flag == field_record.operator_flag &&
                      token_record.value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] ==
                          field_record.value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] &&
                      token_record.error[AIM_H5_4C_FIELD_VNE_FIELD] == field_record.error[AIM_H5_4C_FIELD_VNE_FIELD],
                  "JSON native HDF5 image roundtrip preserves the field diagnostics");
        }
        cli_rc = aim_test_4c_verify_audit(json, cli_out, sizeof(cli_out));
        CHECK(cli_rc == 0 && strstr(cli_out, "field_energy_closure=passed") != NULL &&
                  strstr(cli_out, "field_native_status=0") != NULL &&
                  strstr(cli_out, "status=partial") != NULL,
              "CLI JSON native-image import preserves field diagnostics and stays partial for unavailable native terms (rc=%d): %s",
              cli_rc, cli_out);
    }

    int32_t component_rc = aim_wfx_to_h5(source_wfx, component_h5);
    CHECK(component_rc == AIM_OK, "import a fresh one-electron 4c state for the component-sum route (%d)", component_rc);
    if (component_rc == AIM_OK) {
        component_rc = aim_ctx_set_param_str(ctx, "basin.bie_partition",
                                             AIM_BIE_PARTITION_TOPOLOGICAL_COMPONENT_SUM, NULL, 0);
        CHECK(component_rc == AIM_OK, "select the explicit component-sum route (%d)", component_rc);
    }
    if (component_rc == AIM_OK) {
        component_rc = aim_h5_run_project(ctx, component_h5, 1, 0, &n_cps, &n_atoms);
        CHECK(component_rc == AIM_OK && n_cps >= 1 && n_atoms == 1,
              "explicit component-sum project route remains available (rc=%d atoms=%d)", component_rc, n_atoms);
    }
    if (component_rc == AIM_OK) {
        CHECK(aim_h5_read_bie_partition(component_h5, partition, sizeof(partition), NULL) == AIM_OK &&
                  strcmp(partition, AIM_BIE_PARTITION_TOPOLOGICAL_COMPONENT_SUM) == 0,
              "component project records its own partition token");
        aim_h5_bie_status_record component_status;
        CHECK(aim_h5_read_bie_status(component_h5, &component_status) == AIM_OK &&
                  strcmp(component_status.status, "available") == 0,
              "the explicit component-sum comparison records BIE availability");
        int32_t rows = 0, has_bie = 0;
        aim_atom_result component_row;
        memset(&component_row, 0, sizeof(component_row));
        CHECK(aim_h5_read_basins(component_h5, &rows, &has_bie, 1, &component_row, NULL) == AIM_OK &&
                  rows == 1 && has_bie == 1 && close_scaled(component_row.E_BIE, expected_energy, 2e-7, 0.0),
              "the explicit component-sum route agrees with the one-basin field energy");
    }

    (void)aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0);
    (void)remove(field_h5); (void)remove(component_h5); (void)remove(roundtrip_wfx);
    (void)remove(roundtrip_h5); (void)remove(bie_off_h5); (void)remove(json); (void)remove(json_h5);
    return rc == AIM_OK && component_rc == AIM_OK && !g_fail;
}

static int project_dcb_refusal(aim_ctx *ctx, const char *source_wfx)
{
    if (!aim_has_hdf5()) return 1;
    char h5[1024], auto_on_h5[1024], auto_h5[1024];
    (void)snprintf(h5, sizeof(h5), "%s/test_4c_dcb_field_refusal.aimh5", AIM_BINARY_DIR);
    (void)snprintf(auto_on_h5, sizeof(auto_on_h5), "%s/test_4c_dcb_auto_on_refusal.aimh5", AIM_BINARY_DIR);
    (void)snprintf(auto_h5, sizeof(auto_h5), "%s/test_4c_dcb_auto_unavailable.aimh5", AIM_BINARY_DIR);
    (void)remove(h5); (void)remove(auto_on_h5); (void)remove(auto_h5);
    int32_t rc = aim_wfx_to_h5(source_wfx, h5);
    CHECK(rc == AIM_OK, "import DCB state for the unsupported native-manifest refusal (%d)", rc);
    if (rc == AIM_OK) {
        rc = aim_ctx_set_param_str(ctx, "basin.bie_partition", AIM_BIE_PARTITION_PUNCTURED_MAXWELL_FIELD, NULL, 0);
        CHECK(rc == AIM_OK, "select the field route for the unsupported DCB fixture (%d)", rc);
    }
    int32_t n_cps = 0, n_atoms = 0;
    if (rc == AIM_OK) {
        rc = aim_h5_run_project(ctx, h5, 1, 0, &n_cps, &n_atoms);
        CHECK(rc == AIM_ERR_UNSUPPORTED, "DCB field route refuses a state without a complete bound current manifest (%d)", rc);
        char code[128] = {0}, reason[256] = {0};
        CHECK(aim_h5_read_project_refusal(h5, code, sizeof(code), reason, sizeof(reason), NULL) == AIM_OK &&
                  strcmp(code, "field_dcb_operator_not_state_bound") == 0,
              "unsupported DCB field route records its precise refusal (%s: %s)", code, reason);
    }
    (void)aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0);

    int32_t strict_rc = aim_wfx_to_h5(source_wfx, auto_on_h5);
    CHECK(strict_rc == AIM_OK, "import DCB state for strict AUTO BIE request (%d)", strict_rc);
    if (strict_rc == AIM_OK) {
        strict_rc = aim_h5_run_project(ctx, auto_on_h5, AIM_H5_BIE_ON, 0, &n_cps, &n_atoms);
        CHECK(strict_rc == AIM_ERR_UNSUPPORTED,
              "BIE_ON with automatic partition selection strictly refuses unsupported DCB provenance (%d)", strict_rc);
        aim_h5_bie_status_record bie_status;
        CHECK(aim_h5_read_bie_status(auto_on_h5, &bie_status) == AIM_OK &&
                  strcmp(bie_status.status, "unsupported") == 0 &&
                  strcmp(bie_status.reason, "field_dcb_operator_not_state_bound") == 0,
              "strict automatic DCB refusal records unsupported status and exact reason");
    }

    int32_t auto_rc = aim_wfx_to_h5(source_wfx, auto_h5);
    CHECK(auto_rc == AIM_OK, "import DCB state for automatic field unavailability (%d)", auto_rc);
    if (auto_rc == AIM_OK) {
        auto_rc = aim_h5_run_project(ctx, auto_h5, AIM_H5_BIE_AUTO, 0, &n_cps, &n_atoms);
        CHECK(auto_rc == AIM_OK && n_cps >= 1 && n_atoms == 1,
              "automatic unsupported field route retains the population project without P3 fallback (rc=%d cps=%d atoms=%d)",
              auto_rc, n_cps, n_atoms);
        aim_h5_bie_status_record bie_status;
        CHECK(aim_h5_read_bie_status(auto_h5, &bie_status) == AIM_OK &&
                  strcmp(bie_status.status, "unavailable") == 0 && bie_status.recorded == 1 &&
                  strcmp(bie_status.reason, "field_dcb_operator_not_state_bound") == 0,
              "automatic unsupported field route records its exact metadata reason");
        char partition[64] = {0};
        int32_t rows = 0, has_bie = 1;
        aim_atom_result population_row;
        memset(&population_row, 0, sizeof(population_row));
        CHECK(aim_h5_read_basins(auto_h5, &rows, &has_bie, 1, &population_row, NULL) == AIM_OK &&
                  rows == 1 && has_bie == 0 && isfinite(population_row.N) && isnan(population_row.E_BIE) &&
                  aim_h5_read_bie_partition(auto_h5, partition, sizeof(partition), NULL) == AIM_ERR_UNSUPPORTED,
              "unsupported automatic field routing writes population only and no component-sum energy");
    }
    (void)remove(h5);
    (void)remove(auto_on_h5);
    (void)remove(auto_h5);
    return !g_fail;
}

int main(void)
{
    char path[1024];
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    CHECK(ctx != NULL, "create a serial context");
    if (!ctx) return 1;

    check_three_center_point(AIM_BINARY_DIR "/test_4c_field_c2v.wfx");
    (void)snprintf(path, sizeof(path), "%s/test_4c_allspace_one.wfx", AIM_BINARY_DIR);
    CHECK(aim_test_write_hydrogenic_spinor(path, 0.73, 1, 0.0), "write the existing one-electron spinor generator fixture");
    aim_wfx_4c_density *one = load_synthetic_state(path, 0);
    if (one) {
        check_log_density_jet(one);
        check_signed_point(one, 0.73);
        (void)compare_integrals(ctx, one, "synthetic_1e_point_nucleus", 0);
        aim_wfx_4c_density_destroy(one);
    }
    double one_energy = NAN;
    int32_t one_status = AIM_OK;
    aim_wfx_4c_density *one_for_project = aim_wfx_4c_density_load_state(path, 1, "CI_UNRELAXED", &one_status);
    if (one_for_project) {
        CHECK(aim_4c_mol_ref_energy(ctx, one_for_project, AIM_4C_BIE_COULOMB, &one_energy) == AIM_OK,
              "one-electron project independent operator energy");
        (void)project_field_route(ctx, path, one_energy);
        aim_wfx_4c_density_destroy(one_for_project);
    } else {
        CHECK(0, "load one-electron project state for integration route (%d)", one_status);
    }
    (void)remove(path);

    char wfx[4096];
    const int fixture_ok = aim_test_4c_he_2e_breit_wfx(wfx, sizeof(wfx));
    CHECK(fixture_ok, "format shared two-electron DCB fixture");
    if (fixture_ok) {
        (void)snprintf(path, sizeof(path), "%s/test_4c_allspace_two.wfx", AIM_BINARY_DIR);
        FILE *fp = fopen(path, "wb");
        CHECK(fp != NULL, "open two-electron fixture file");
        if (fp) {
            const size_t n = strlen(wfx);
            const size_t written = fwrite(wfx, 1u, n, fp);
            const int close_status = fclose(fp);
            CHECK(written == n && close_status == 0, "write two-electron fixture file");
            if (written == n && close_status == 0) {
                aim_wfx_4c_density *two = load_synthetic_state(path, 1);
                if (two) {
                    (void)compare_integrals(ctx, two, "synthetic_2e_point_nucleus", 0);
                    aim_wfx_4c_density_destroy(two);
                }
                (void)project_dcb_refusal(ctx, path);
            }
        }
        (void)remove(path);
    }

    const char *host_path = getenv("AIM_TEST_4C_HE_WFX");
    if (host_path && host_path[0]) {
        int32_t status = AIM_OK;
        aim_wfx_4c_density *host = aim_wfx_4c_density_load_project_state(host_path, &status);
        CHECK(host && status == AIM_OK, "optional immutable ChronusQ He WFX loads through project-state selection (%d)", status);
        if (host) {
            CHECK(strcmp(host->hamiltonian, "4C-DCB") == 0, "optional ChronusQ He declares 4C-DCB");
            (void)compare_integrals(ctx, host, "optional_chronusq_he_dcb", 1);
            aim_wfx_4c_density_destroy(host);
        }
    } else {
        puts("optional ChronusQ He diagnostic not requested; no external fixture is required by this test");
    }
    aim_ctx_destroy(ctx);
    if (g_fail) return 1;
    puts("4c all-space field and independent molecular references passed");
    return 0;
}
