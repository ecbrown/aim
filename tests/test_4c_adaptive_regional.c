/*
 * test_4c_adaptive_regional.c -- analytic slab and held-nucleus controls for adaptive four-component fields
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_4c_internal.h"
#include "aim_test_threads.h"
#include "aim_test_4c_chain.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef AIM_BINARY_DIR
#define AIM_BINARY_DIR "."
#endif

static int failed;
#define CHECK(ok, ...) do { if (!(ok)) { \
    fprintf(stderr, "FAIL line %d: ", __LINE__); \
    fprintf(stderr, __VA_ARGS__); fputc('\n', stderr); failed = 1; \
} } while (0)

enum { N = AIM_4C_ALLSPACE_N, T = AIM_4C_ALLSPACE_T_DIRAC_SIGNED,
       NE_Q = AIM_4C_ALLSPACE_VNE_ENDPOINT, NE_U = AIM_4C_ALLSPACE_VNE_FIELD,
       C_U = AIM_4C_ALLSPACE_C_VOLUME, G_U = AIM_4C_ALLSPACE_G_VOLUME,
       R_U = AIM_4C_ALLSPACE_R_VOLUME, B_U = AIM_4C_ALLSPACE_B_VOLUME,
       COUNT = AIM_4C_ALLSPACE_N_VALUES };

static const double population_tol = 2e-5, energy_tol = 2e-3;

static double plane(const chain *c, int i)
{
    if (i < 0) return -INFINITY;
    if (i + 1 >= c->n) return INFINITY;
    double lo = c->z[i] + 0.5, hi = c->z[i + 1] - 0.5;
    for (int it = 0; it < 60; ++it) {
        const double mid = 0.5 * (lo + hi);
        double slope = 0.0;
        for (int j = 0; j < c->n; ++j) {
            const double t = mid - c->z[j];
            slope -= c->w[j] * t * exp(-alpha * t * t);
        }
        if (slope > 0.0) hi = mid;
        else lo = mid;
    }
    return 0.5 * (lo + hi);
}

/* For two point charges on the axis, the integral of E_i.E_j/(4 pi) over
 * a perpendicular plane is zero between the charges. Outside it equals
 * Z_i Z_j/(2z-z_i-z_j)^2. Integrate from minus infinity to the given plane. */
static double nn_below(const chain *c, double z)
{
    double sum = 0.0;
    for (int i = 0; i < c->n; ++i) {
        for (int j = i + 1; j < c->n; ++j) {
            const double a = c->z[i], b = c->z[j], q = c->charge[i] * c->charge[j];
            if (z < a) sum += 0.5 * q / (a + b - 2.0 * z);
            else if (z > b) sum += q / (b - a) - 0.5 * q / (2.0 * z - a - b);
            else sum += 0.5 * q / (b - a);
        }
    }
    return sum;
}

/* The transverse integral cancels in the normalized axial moments. Per spinor the
 * signed Dirac density is (2 c kappa - 2 c^2 kappa^2 s^2) L^2. */
static void slab(const chain *c, int row, double *population, double *kinetic, double *dipole, double *nn)
{
    const double lo = plane(c, row - 1), hi = plane(c, row), beta = 2.0 * alpha;
    double n = 0.0, moment = 0.0;
    for (int i = 0; i < c->n; ++i) {
        for (int j = 0; j < c->n; ++j) {
            const double w = 2.0 * product_weight(c, i, j) / c->overlap;
            const double m = 0.5 * (c->z[i] + c->z[j]);
            const double a = sqrt(beta) * (lo - m), b = sqrt(beta) * (hi - m);
            const double p = 0.5 * (erf(b) - erf(a));
            n += w * p;
            moment += w * ((m - c->z[row]) * p + (exp(-a * a) - exp(-b * b)) / (2.0 * sqrt(AIM_PI * beta)));
        }
    }
    const double ck = light_speed * kappa;
    *population = n;
    *kinetic = n * (2.0 * ck - 2.0 * ck * ck / beta) / (1.0 + kappa * kappa / beta);
    *dipole = -moment;
    *nn = nn_below(c, hi) - nn_below(c, lo);
}

static int closes(double got, double want, double error)
{
    return isfinite(got) && isfinite(want) && isfinite(error) && error >= 0.0 &&
           fabs(got - want) <= 5e-8 + error;
}

static int estimate(double radial, double angular, double combined)
{
    return isfinite(radial) && radial >= 0.0 && isfinite(angular) && angular >= 0.0 &&
           isfinite(combined) && fabs(radial + angular - combined) <= 1e-15;
}

static void check_held_point(const chain *c, const aim_wfx_4c_density *d)
{
    aim_4c_field_plan plan = {0};
    aim_4c_field_workspace work = {0};
    const double z = 0.5 * (c->z[0] + c->z[1]), h = z - c->z[0];
    const double x[3] = {0.125, -0.25, z};
    double value[COUNT], nn;
    int32_t rc = aim_4c_field_plan_init(&plan, d);
    if (rc == AIM_OK) rc = aim_4c_field_workspace_init(&work, &plan);
    if (rc == AIM_OK) rc = aim_4c_field_point(&plan, &work, x, value, &nn);
    CHECK(rc == AIM_OK, "point field on the open internuclear segment (%d)", rc);
    if (rc == AIM_OK) {
        const double expected_nn = -c->charge[0] * c->charge[1] / (4.0 * AIM_PI * h * h * h * h);
        CHECK(fabs(nn - expected_nn) < 1e-13 && value[N] > 0.0 &&
              fabs(value[NE_Q] + value[N] * (c->charge[0] + c->charge[1]) / h) < 1e-13,
              "both positive nuclei contribute with opposing fields at the midpoint");
        for (int j = AIM_4C_ALLSPACE_C_ENDPOINT; j < COUNT; ++j)
            CHECK(value[j] == 0.0, "one electron has zero point pair channel %d", j);
    }
    aim_4c_field_workspace_free(&work);
    aim_4c_field_plan_free(&plan);
}

static void verify_rows(const chain *c, const aim_wfx_4c_density *d, const aim_4c_regional_field_result *result,
                        const double target[COUNT], const double dipole[3], double dcb)
{
    const aim_4c_allspace_field_result *mol = &result->aggregate;
    CHECK(result->regions && result->atoms && result->errors && result->n_rows == c->n && mol->n_regions == c->n,
          "dynamic basin tables contain %d rows", c->n);
    if (failed) return;
    const int rd = AIM_H5_4C_FIELD_ESTIMATE_RADIAL, ang = AIM_H5_4C_FIELD_ESTIMATE_ANGULAR;
    const uint32_t flags = AIM_H5_4C_FIELD_REGION_HAS_BASIN_ROW | AIM_H5_4C_FIELD_REGION_HAS_DIPOLE_ORIGIN |
        AIM_H5_4C_FIELD_REGION_HAS_CONVERGENCE |
        AIM_H5_4C_FIELD_REGION_HAS_RADIAL_ERROR | AIM_H5_4C_FIELD_REGION_HAS_ANGULAR_ERROR;
    double sum[COUNT] = {0}, err[COUNT] = {0}, dip[3] = {0}, dip_err[3] = {0};
    double nn = 0.0, nn_err = 0.0, energy = 0.0;
    int64_t points = 0;
    int copied = 0;
    for (int i = 0; i < c->n; ++i) {
        const aim_h5_4c_adaptive_region *r = &result->regions[i];
        const aim_h5_4c_field_region *f = &r->field;
        const aim_atom_result *atom = &result->atoms[i];
        const double *v = f->value;
        if (c->held && i == 1) {
            CHECK(r->basin_row_index == i && f->atom_index == i && atom->atom_index == i &&
                  !r->active_region && r->host_basin == 1 && atom->host_basin == 1 &&
                  r->convergence_status == AIM_H5_4C_FIELD_REGION_INACTIVE &&
                  !r->n_points && !result->errors[i].n_points && atom->nuclear_charge == 0.0 &&
                  atom->q == 0.0 && atom->N == 0.0 && atom->E_BIE == 0.0 && atom->V_BIE == 0.0 &&
                  f->V_nn_field == 0.0 && f->E_BIE == 0.0 && f->V_BIE == 0.0,
                  "held nucleus retains its index and points to host row 1 without a second integral");
            for (int k = 0; k < COUNT; ++k)
                CHECK(v[k] == 0.0 && f->error[k] == 0.0, "held placeholder has no channel %d", k);
            for (int k = 0; k < 3; ++k)
                CHECK(atom->center[k] == d->atom_xyz[3 * i + k] && r->dipole_origin[k] == atom->center[k] &&
                      f->dipole[k] == 0.0 && atom->dipole[k] == 0.0, "held placeholder origin and dipole[%d]", k);
            continue;
        }
        const double charge = c->charge[i] + (c->held ? c->charge[1] : 0.0);
        double expected_n, expected_t, expected_dip, expected_nn;
        if (c->held) {
            expected_n = target[N];
            expected_t = target[T];
            expected_dip = 0.0;
            expected_nn = c->charge[0] * c->charge[1] / (c->z[1] - c->z[0]);
            for (int k = AIM_4C_ALLSPACE_C_ENDPOINT; k < COUNT; ++k)
                CHECK(v[k] == 0.0, "one-electron basin has zero pair channel %d", k);
        } else slab(c, i, &expected_n, &expected_t, &expected_dip, &expected_nn);
        printf("row=%d rep=%d points=%lld local_panel_limits=%d N=%.12g T=%.12g Vne=%.12g NN=%.12g C=%.12g G=%.12g R=%.12g B=%.12g E=%.12g\n",
               i, r->representative_region_index, (long long)r->n_points, r->n_unconverged, v[N], v[T], v[NE_U],
               f->V_nn_field, v[C_U], v[G_U], v[R_U], v[B_U], f->E_BIE);
        CHECK((r->metadata_flags & flags) == flags && r->active_region && !r->host_basin &&
              r->convergence_status == AIM_H5_4C_FIELD_REGION_CONVERGED && r->n_unconverged >= 0 &&
              r->n_unconverged == result->errors[i].n_unconverged_panels &&
              r->basin_row_index == i && f->atom_index == i && atom->atom_index == i && !atom->host_basin &&
              atom->nuclear_charge == charge && atom->N == v[N] && atom->q == charge - v[N] &&
              atom->V_BIE == f->V_BIE && atom->E_BIE == f->E_BIE && isnan(atom->G) && isnan(atom->K) &&
              isnan(atom->lambda_loc) && result->errors[i].n_points == r->n_points,
              "row %d has a converged physical owner and the raw field values", i);
        const double potential = v[NE_U] + f->V_nn_field + v[C_U] + v[B_U];
        CHECK(fabs(f->V_BIE - potential) < 1e-13 && fabs(f->E_BIE - (v[T] + potential)) < 1e-13 &&
              fabs(v[B_U] - (v[G_U] + v[R_U])) < 1e-12, "row %d uses signed T and direct Breit", i);
        CHECK(closes(v[N], expected_n, f->error[N]) && v[T] * expected_t > 0.0 && closes(v[T], expected_t, f->error[T]) &&
              closes(f->V_nn_field, expected_nn, f->V_nn_error),
              "row %d analytic differences N=%+.3e T=%+.3e NN=%+.3e estimates %.3e %.3e %.3e", i,
              v[N] - expected_n, v[T] - expected_t, f->V_nn_field - expected_nn, f->error[N], f->error[T], f->V_nn_error);
        for (int k = 0; k < COUNT; ++k) {
            CHECK(estimate(r->estimator_error[rd][k], r->estimator_error[ang][k], f->error[k]) &&
                  f->error[k] <= (k == N ? population_tol : energy_tol / 5.0),
                  "row %d channel %d radial and angular estimates", i, k);
            sum[k] += v[k];
            err[k] += f->error[k];
        }
        CHECK(estimate(r->estimator_V_nn_error[rd], r->estimator_V_nn_error[ang], f->V_nn_error) &&
              f->V_nn_error <= energy_tol / 5.0, "row %d NN estimates", i);
        for (int k = 0; k < 3; ++k) {
            const double x = d->atom_xyz[3 * i + k];
            CHECK(x == r->dipole_origin[k] && x == atom->center[k] && atom->dipole[k] == f->dipole[k] &&
                  estimate(r->estimator_dipole_error[rd][k], r->estimator_dipole_error[ang][k], f->dipole_error[k]) &&
                  closes(f->dipole[k], k == 2 ? expected_dip : 0.0, f->dipole_error[k]),
                  "row %d local electronic dipole[%d] %.12g expected %.12g", i, k, f->dipole[k], k == 2 ? expected_dip : 0.0);
            dip[k] += f->dipole[k] - x * v[N];
            dip_err[k] += f->dipole_error[k] + fabs(x) * f->error[N];
        }
        const int rep = r->representative_region_index;
        if (rep == i) {
            CHECK(r->n_points > 0 && r->symmetry_operation_index == -1 &&
                  !(r->metadata_flags & AIM_H5_4C_FIELD_REGION_HAS_SYMMETRY_MAP), "direct quadrature row %d", i);
        } else {
            ++copied;
            CHECK(c->n == 3 && i != 1 && rep == 2 - i && r->n_points == 0 && r->symmetry_operation_index >= 0 &&
                  (r->metadata_flags & AIM_H5_4C_FIELD_REGION_HAS_SYMMETRY_MAP),
                  "only the two end nuclei are partners");
            if (rep >= 0 && rep < c->n) {
                const aim_h5_4c_field_region *src = &result->regions[rep].field;
                CHECK(result->regions[rep].representative_region_index == rep &&
                      f->V_nn_field == src->V_nn_field && f->V_nn_error == src->V_nn_error,
                      "direct partner and its nuclear repulsion");
                for (int k = 0; k < COUNT; ++k)
                    CHECK(v[k] == src->value[k] && f->error[k] == src->error[k],
                          "partner preserves scalar and correlated estimate for channel %d", k);
                for (int k = 0; k < 3; ++k) {
                    double moment = 0.0;
                    for (int j = 0; j < 3; ++j) moment += r->symmetry_R[3 * k + j] * src->dipole[j];
                    CHECK(fabs(moment - f->dipole[k]) < 1e-13, "partner vector is transformed");
                }
            }
        }
        points += r->n_points;
        nn += f->V_nn_field;
        nn_err += f->V_nn_error;
        energy += f->E_BIE;
    }
    CHECK(copied == c->n - 2 && points == mol->n_points, "all direct points counted once");
    printf("certified_folded_origins=%d max_phi_fold=%d actual_points=%lld\n",
           (int)result->n_folded_origins, (int)result->max_phi_fold, (long long)points);
    CHECK(result->n_folded_origins > 0 && result->max_phi_fold > 1,
          "linear synthetic fixture uses a certified finite axial angular sector");
    if (!c->held)
        CHECK(fabs(result->regions[0].field.value[NE_U] - result->regions[0].field.value[NE_Q]) > 1e-4,
              "the first regional field attraction differs from its electronic-source endpoint");
    for (int k = 0; k < COUNT; ++k) {
        CHECK(sum[k] == mol->value[k] && err[k] == mol->error[k] && closes(sum[k], target[k], err[k]),
              "raw channel %d sum=%.14g ref=%.14g diff=%+.3e err=%.3e", k, sum[k], target[k], sum[k] - target[k], err[k]);
    }
    for (int k = 0; k < 3; ++k)
        CHECK(closes(dip[k], dipole[k], dip_err[k]), "translated dipole[%d] diff=%+.3e err=%.3e",
              k, dip[k] - dipole[k], dip_err[k]);
    CHECK(nn == mol->V_nn_field && nn_err == mol->V_nn_error &&
          fabs(mol->reference_V_nn - nn_below(c, INFINITY)) < 1e-13 &&
          closes(nn, mol->reference_V_nn, nn_err), "sum of raw cross fields against point repulsion");
    const double energy_error = err[T] + err[NE_U] + nn_err + err[C_U] + err[B_U];
    const int active = c->n - c->held;
    CHECK(energy_error <= active * energy_tol && err[N] <= active * population_tol && closes(energy, dcb, energy_error),
          "molecular DCB sum diff=%+.3e err=%.3e", energy - dcb, energy_error);
    printf("sum_minus_molecular_DCB=%+.3e estimate=%.3e sum_minus_N=%+.3e estimate=%.3e\n",
           energy - dcb, energy_error, sum[N] - target[N], err[N]);
}

static void exercise(aim_ctx *ctx, const chain *c, const aim_wfx_4c_density *d)
{
    const int active = c->n - c->held;
    aim_density_source source;
    aim_sym_state *sym = NULL;
    int32_t rc = aim_wfx_4c_density_as_source(d, &source);
    if (rc == AIM_OK) rc = aim_sym_state_build_4c(ctx, d, &sym);
    CHECK(rc == AIM_OK && sym && sym->certificate_kind == AIM_SYM_CERT_ORBITAL && sym->n_used > 1,
          "automatic occupied-space symmetry certificate (%d)", rc);
    if (failed) { aim_sym_state_free(sym); return; }
    aim_sym_state_install(ctx, sym);
    aim_cp cp[16];
    aim_cp_search_report search = {0};
    const aim_cp_search_options cp_options = {1e-14, 24.0, 6, 0};
    rc = aim_search_critical_points_source(ctx, &source, &cp_options, 16, cp, &search);
    printf("synthetic_%d_center_DCB symmetry=%s %d/%d CP=(%d,%d,%d,%d) flags=%d\n", c->n,
           sym->used.schoenflies, sym->n_used, sym->n_found, search.counts_nbrc[0], search.counts_nbrc[1],
           search.counts_nbrc[2], search.counts_nbrc[3], search.status_flags);
    CHECK(rc == AIM_OK && search.n_found == 2 * active - 1 && search.n_written == search.n_found &&
          search.counts_nbrc[0] == active && search.counts_nbrc[1] == active - 1 && search.euler == 1 &&
          !search.n_degenerate && !search.n_local_test_failed && !(search.status_flags & ~AIM_CPS_BELOW_FLOOR_ZEROS),
          "complete sampled axial topology (%d)", rc);
    if (failed) return;
    if (c->held) {
        CHECK(cp[0].type == AIM_CP_ATTRACTOR && cp[0].local_test_passed && cp[0].rank == 3 &&
              cp[0].signature == -3, "sole verified nuclear maximum");
        for (int j = 0; j < 3; ++j)
            CHECK(fabs(cp[0].xyz[j] - d->atom_xyz[j]) < 1e-8, "sole maximum is at A, coordinate %d", j);
        check_held_point(c, d);
    }
    for (int i = 0; i + 1 < active; ++i) {
        int found = 0;
        for (int j = 0; j < search.n_written; ++j)
            if (cp[j].type == AIM_CP_BOND && fabs(cp[j].xyz[2] - plane(c, i)) < 1e-7) ++found;
        CHECK(found == 1, "bond saddle locates analytic separator %d", i);
    }
    if (failed) return;
    double n, t, ne, dipole[3], dc, dcg, dcb;
    rc = aim_4c_mol_ref_1e(ctx, d, &n, &t, &ne, dipole);
    if (rc == AIM_OK) rc = aim_4c_mol_ref_energy(ctx, d, AIM_4C_BIE_COULOMB, &dc);
    if (rc == AIM_OK) rc = aim_4c_mol_ref_energy(ctx, d, AIM_4C_BIE_GAUNT, &dcg);
    if (rc == AIM_OK) rc = aim_4c_mol_ref_energy(ctx, d, AIM_4C_BIE_BREIT, &dcb);
    CHECK(rc == AIM_OK && fabs(n - (2 - c->held)) < 1e-11, "normalized determinant (%d)", rc);
    if (rc != AIM_OK || failed) return;
    const double coulomb = dc - t - ne - nn_below(c, INFINITY);
    double target[COUNT] = {n, t, ne, ne, coulomb, coulomb, dcg - dc, dcg - dc,
                            dcb - dcg, dcb - dcg, dcb - dc, dcb - dc};
    if (c->held) {
        double exact_dipole[3];
        const double exact_energy = held_reference(c, &target[T], &target[NE_U], exact_dipole);
        target[N] = 1.0;
        target[NE_Q] = target[NE_U];
        for (int i = AIM_4C_ALLSPACE_C_ENDPOINT; i < COUNT; ++i) target[i] = 0.0;
        CHECK(fabs(t - target[T]) < 1e-11 && fabs(ne - target[NE_Q]) < 1e-11 &&
              fabs(dc - exact_energy) < 1e-11 && fabs(dcg - exact_energy) < 1e-11 &&
              fabs(dcb - exact_energy) < 1e-11, "held analytic molecular T, Vne and DC/DCG/DCB");
        for (int j = 0; j < 3; ++j) {
            CHECK(fabs(dipole[j] - exact_dipole[j]) < 1e-11, "held molecular electronic dipole[%d]", j);
            dipole[j] = exact_dipole[j];
        }
        dcb = exact_energy;
    } else CHECK(t < 0.0 && fabs(dcb - dcg) > 1e-6, "negative signed T and nonzero retardation");
    if (failed) return;
    printf("analytic N=%.12g T=%.12g Vne=%.12g C=%.12g G=%.12g R=%.12g B=%.12g E=%.12g\n",
           target[N], target[T], target[NE_U], target[C_U], target[G_U], target[R_U], target[B_U], dcb);
    aim_4c_regional_field_result result = {0};
    aim_cp_search_report bad = search;
    --bad.n_written;
    rc = aim_wfx_4c_bie_regional_field(ctx, d, cp, &bad, AIM_4C_BIE_BREIT, active * population_tol,
                                        active * energy_tol, 20000, &result);
    CHECK(rc == AIM_ERR_CONVERGE && !result.regions && !result.n_rows, "incomplete search cannot issue regional rows");
    aim_4c_regional_field_result_free(&result);
    if (failed) return;
    fflush(stdout);
    rc = aim_wfx_4c_bie_regional_field(ctx, d, cp, &search, AIM_4C_BIE_BREIT, active * population_tol,
                                        active * energy_tol, 20000, &result);
    CHECK(rc == AIM_OK, "adaptive regional integration (%d): %s", rc, aim_last_error_detail());
    if (rc == AIM_OK) verify_rows(c, d, &result, target, dipole, dcb);
    aim_4c_regional_field_result_free(&result);
}

int main(int argc, char **argv)
{
    if (argc != 2) return 2;
    const char *path;
    chain model;
    if (strcmp(argv[1], "held") == 0) {
        model = held_model();
        path = AIM_BINARY_DIR "/test_4c_adaptive_held.wfx";
    } else if (strcmp(argv[1], "two") == 0) {
        model = (chain){2, 0, {-0.625, 1.375}, {1.0, 2.0}, {1.0, 0.75}, 0.0};
        path = AIM_BINARY_DIR "/test_4c_adaptive_two.wfx";
    } else if (strcmp(argv[1], "three") == 0) {
        model = (chain){3, 0, {-1.625, 0.375, 2.375}, {1.0, 2.0, 1.0}, {0.75, 1.0, 0.75}, 0.0};
        path = AIM_BINARY_DIR "/test_4c_adaptive_three.wfx";
    } else return 2;
    if (!write_chain(path, &model)) { (void)remove(path); return 1; }
    int32_t status = AIM_OK;
    aim_wfx_4c_density *d = aim_wfx_4c_density_load_state(path, 1, "DHF", &status);
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx && d && status == AIM_OK, "create context and load synthetic determinant (%d)", status);
    if (!failed) exercise(ctx, &model, d);
    (void)remove(path);
    if (ctx) aim_sym_state_clear(ctx);
    aim_wfx_4c_density_destroy(d);
    aim_ctx_destroy(ctx);
    if (failed) return 1;
    puts("stationary 3D J0 selector M1=open signed Dirac K2=open clamped point nuclei joint=NA worldtube=NA");
    return 0;
}
