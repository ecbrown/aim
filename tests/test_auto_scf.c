/*
 * test_auto_scf.c -- Auto mode: a geometry-only molecular RHF of H2 (energy between -1.15 and -1.12 hartree) and
 * the local test of its bond critical point.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static char *read_test_file(const char *path, size_t *length_out)
{
    FILE *file = fopen(path, "rb");
    if (!file) return NULL;
    if (fseek(file, 0, SEEK_END) != 0) { fclose(file); return NULL; }
    long length = ftell(file);
    if (length < 0 || fseek(file, 0, SEEK_SET) != 0) { fclose(file); return NULL; }
    char *text = (char *)malloc((size_t)length + 1u);
    if (!text) { fclose(file); return NULL; }
    size_t nread = fread(text, 1, (size_t)length, file);
    fclose(file);
    if (nread != (size_t)length) { free(text); return NULL; }
    text[nread] = '\0';
    if (length_out) *length_out = nread;
    return text;
}

static int write_test_file(const char *path, const char *text, size_t length)
{
    FILE *file = fopen(path, "wb");
    if (!file) return 0;
    int ok = fwrite(text, 1, length, file) == length;
    if (fclose(file) != 0) ok = 0;
    return ok;
}

static char *without_basis_shell_archive(const char *text, size_t length, size_t *length_out)
{
    static const char open_tag[] = "<AIM Basis Shell Record Count>";
    static const char close_tag[] = "</AIM Basis Shell Contraction Coefficients>";
    const char *begin = strstr(text, open_tag);
    const char *close = begin ? strstr(begin, close_tag) : NULL;
    if (!begin || !close) return NULL;
    const char *end = close + sizeof(close_tag) - 1u;
    const size_t prefix = (size_t)(begin - text), suffix = length - (size_t)(end - text);
    char *copy = (char *)malloc(prefix + suffix + 1u);
    if (!copy) return NULL;
    memcpy(copy, text, prefix);
    memcpy(copy + prefix, end, suffix);
    copy[prefix + suffix] = '\0';
    if (length_out) *length_out = prefix + suffix;
    return copy;
}

static int same_basis_shell_archive(const aim_wfn_basis_shells *a, const aim_wfn_basis_shells *b)
{
    if (a->n_shells != b->n_shells || a->n_primitives != b->n_primitives) return 0;
    const size_t ns = (size_t)a->n_shells, np = (size_t)a->n_primitives;
    return memcmp(a->center_index, b->center_index, ns * sizeof(*a->center_index)) == 0 &&
           memcmp(a->angular_momentum, b->angular_momentum, ns * sizeof(*a->angular_momentum)) == 0 &&
           memcmp(a->is_cartesian, b->is_cartesian, ns * sizeof(*a->is_cartesian)) == 0 &&
           memcmp(a->coefficients_are_normalized, b->coefficients_are_normalized,
                  ns * sizeof(*a->coefficients_are_normalized)) == 0 &&
           memcmp(a->primitive_offsets, b->primitive_offsets, (ns + 1u) * sizeof(*a->primitive_offsets)) == 0 &&
           memcmp(a->exponents, b->exponents, np * sizeof(*a->exponents)) == 0 &&
           memcmp(a->contraction_coefficients, b->contraction_coefficients,
                  np * sizeof(*a->contraction_coefficients)) == 0;
}

static int test_wfx_seed_recontraction(aim_ctx *ctx, aim_wfn *seed, double reference_energy)
{
    const char *wfx_path = AIM_BINARY_DIR "/test_auto_scf_basis_archive.wfx";
    const char *missing_path = AIM_BINARY_DIR "/test_auto_scf_missing_basis_archive.wfx";
    const char *operator_path = AIM_BINARY_DIR "/test_auto_scf_unsupported_operator.wfx";
    aim_wfn_basis_shells seed_shells;
    int ok = aim_wfn_get_basis_shells(seed, &seed_shells) == AIM_OK && seed_shells.n_shells > 0;
    if (!ok) {
        fprintf(stderr, "FAIL: native HF seed exposes its contracted basis archive\n");
        return 1;
    }

    char saved_model[sizeof(seed->model)];
    memcpy(saved_model, seed->model, sizeof(saved_model));
    (void)snprintf(seed->model, sizeof(seed->model), "%s", "RHF");
    int32_t status = aim_wfn_write_wfx3(seed, wfx_path);
    memcpy(seed->model, saved_model, sizeof(saved_model));
    aim_wfn *raw = status == AIM_OK ? aim_wfn_load_wfx(wfx_path, &status) : NULL;
    ok = raw && status == AIM_OK && !raw->wfx_basis_archive_missing &&
         raw->n_basis_shells == seed_shells.n_shells && raw->nao > seed->nao;
    if (!ok) fprintf(stderr, "FAIL: WFX reload retains the contracted basis archive (status %d)\n", (int)status);

    aim_scf_solve_report report = {0};
    aim_wfn *refined = ok ? aim_wfn_run_scf(ctx, raw, 0, &report) : NULL;
    aim_wfn_basis_shells refined_shells;
    const int basis_ok = refined && refined->nao == seed->nao &&
                         aim_wfn_get_basis_shells(refined, &refined_shells) == AIM_OK &&
                         same_basis_shell_archive(&seed_shells, &refined_shells);
    const int exact_ok = refined && report.status == AIM_OK && report.converged && report.stationary &&
                         report.iterations == 0 && fabs(report.energy_ha - reference_energy) < 1e-9 &&
                         report.seed_overlap_defect <= 1e-9 &&
                         report.orbital_gradient_max <= AIM_NATIVE_SCF_GRADIENT_TOL &&
                         strcmp(refined->model, "RHF") == 0;
    if (ok && !basis_ok) fprintf(stderr, "FAIL: WFX refinement restores the exact contracted native basis\n");
    if (ok && !exact_ok)
        fprintf(stderr, "FAIL: WFX refinement preserves the same stationary HF determinant (status %d, converged %d, stationary %d, iterations %d, E %.15f, reference %.15f, seed overlap defect %.3g, gradient %.3g, model %s)\n",
                (int)report.status, report.converged, report.stationary, report.iterations,
                report.energy_ha, reference_energy, report.seed_overlap_defect,
                report.orbital_gradient_max, refined ? refined->model : "unavailable");

    const double finite_zeta[2] = {64.0, 96.0};
    aim_scf_solve_report finite_report = {0};
    const int finite_status = raw ? aim_wfn_set_nuclear_gaussian_exponents(raw, finite_zeta) : AIM_ERR_ARG;
    aim_wfn *finite_owned = finite_status == AIM_OK ? aim_wfn_run_scf(ctx, raw, 0, &finite_report) : NULL;
    const int nuclear_model_ok = finite_owned && finite_report.status == AIM_OK && finite_report.stationary &&
                                 finite_owned->nao == seed->nao && finite_owned->nuclear_zeta &&
                                 finite_owned->nuclear_zeta[0] == finite_zeta[0] &&
                                 finite_owned->nuclear_zeta[1] == finite_zeta[1];
    if (ok && !nuclear_model_ok)
        fprintf(stderr, "FAIL: exact basis recontraction preserves the finite nuclear model (status %d)\n",
                (int)(finite_status == AIM_OK ? finite_report.status : finite_status));
    aim_wfn_destroy(finite_owned);

    size_t text_length = 0, missing_length = 0;
    char *text = ok ? read_test_file(wfx_path, &text_length) : NULL;
    char *missing_text = text ? without_basis_shell_archive(text, text_length, &missing_length) : NULL;
    int missing_written = missing_text && write_test_file(missing_path, missing_text, missing_length);
    aim_wfn *missing = missing_written ? aim_wfn_load_wfx(missing_path, &status) : NULL;
    aim_scf_solve_report missing_report = {0};
    aim_wfn *missing_refined = missing ? aim_wfn_run_scf(ctx, missing, 0, &missing_report) : NULL;
    const int missing_ok = missing && missing->wfx_basis_archive_missing && !missing_refined &&
                           missing_report.status == AIM_ERR_UNSUPPORTED;
    if (ok && !missing_ok)
        fprintf(stderr, "FAIL: raw-primitive WFX without its basis archive is refused (status %d)\n",
                (int)missing_report.status);

    memcpy(seed->model, saved_model, sizeof(saved_model));
    (void)snprintf(seed->model, sizeof(seed->model), "%s", "SF-X2C-RHF");
    int32_t operator_status = aim_wfn_write_wfx3(seed, operator_path);
    memcpy(seed->model, saved_model, sizeof(saved_model));
    aim_wfn *unsupported = operator_status == AIM_OK ? aim_wfn_load_wfx(operator_path, &operator_status) : NULL;
    aim_scf_solve_report operator_report = {0};
    aim_wfn *operator_refined = unsupported ? aim_wfn_run_scf(ctx, unsupported, 0, &operator_report) : NULL;
    const int operator_ok = unsupported && !operator_refined && operator_report.status == AIM_ERR_UNSUPPORTED &&
                            strstr(operator_report.detail, "x2c") != NULL;
    if (ok && !operator_ok)
        fprintf(stderr, "FAIL: a scalar WFX declaring an unevaluated X2C operator is refused (status %d)\n",
                (int)operator_report.status);

    free(text);
    free(missing_text);
    aim_wfn_destroy(operator_refined);
    aim_wfn_destroy(unsupported);
    aim_wfn_destroy(missing_refined);
    aim_wfn_destroy(missing);
    aim_wfn_destroy(refined);
    aim_wfn_destroy(raw);
    (void)remove(wfx_path);
    (void)remove(missing_path);
    (void)remove(operator_path);
    return (ok && basis_ok && exact_ok && nuclear_model_ok && missing_ok && operator_ok) ? 0 : 1;
}

static int test_mixed_sp_label_archive(aim_ctx *ctx)
{
    const double z[2] = {1.0, 1.0}, xyz[6] = {0,0,-0.7,0,0,0.7};
    const int32_t center[6] = {0,0,0,1,1,1}, angular[6] = {0,1,2,0,1,2};
    const int32_t group[6] = {0,1,2,3,4,5}, offsets[7] = {0,1,2,3,4,5,6};
    const int32_t norm[6] = {0,0,0,0,0,0}, pure[6] = {0,0,0,0,0,0};
    const int32_t mixed[6] = {1,1,0,1,1,0}, incompatible[6] = {1,1,0,1,1,1};
    const double exponents[6] = {0.8,0.6,0.5,0.8,0.6,0.5}, coefficients[6] = {1,1,1,1,1,1};
    aim_wfn_basis_shells shell = {
        .n_shells=6, .n_primitives=6, .center_index=center, .angular_momentum=angular,
        .is_cartesian=pure, .group_index=group, .coefficients_are_normalized=norm,
        .primitive_offsets=offsets, .exponents=exponents, .contraction_coefficients=coefficients
    };
    double e_pure = NAN, e_mixed = NAN;
    aim_wfn *all_pure = aim_wfn_from_geometry_shells(ctx, 2, z, xyz, 0, 1, &shell, &e_pure);
    shell.is_cartesian = mixed;
    aim_wfn *same = aim_wfn_from_geometry_shells(ctx, 2, z, xyz, 0, 1, &shell, &e_mixed);
    aim_wfn_basis_shells retained;
    int ok = all_pure && same && all_pure->nao == 18 && same->nao == 18 &&
             aim_wfn_get_basis_shells(same, &retained) == AIM_OK && same_basis_shell_archive(&shell, &retained) &&
             fabs(e_pure - e_mixed) < 1e-11;
    if (ok) for (int i = 0; i < 18*18; ++i)
        if (fabs(all_pure->dm1_ao[i] - same->dm1_ao[i]) > 1e-10) ok = 0;
    if (ok && test_wfx_seed_recontraction(ctx, same, e_mixed)) ok = 0;
    shell.is_cartesian = incompatible;
    aim_wfn *different = aim_wfn_from_geometry_shells(ctx, 2, z, xyz, 0, 1, &shell, NULL);
    if (different) ok = 0; /* Genuine d-and-higher mixed forms still require a different constructor. */
    aim_wfn_destroy(different);
    aim_wfn_destroy(same);
    aim_wfn_destroy(all_pure);
    if (!ok) fprintf(stderr, "FAIL: equivalent s/p labels or incompatible d shell refusal\n");
    return ok ? 0 : 1;
}

static int test_seed_refinement(aim_ctx *ctx, aim_wfn *seed, double reference_energy)
{
    if (!seed || seed->n_no < 1 || seed->nao < 2 || !seed->no_C) return 1;
    const size_t ncoeff = (size_t)seed->n_no * (size_t)seed->nao;
    double *saved = (double *)malloc(ncoeff * sizeof(double));
    if (!saved) return 1;
    memcpy(saved, seed->no_C, ncoeff * sizeof(double));

    aim_scf_solve_report exact_report;
    aim_wfn *exact = aim_wfn_run_scf(ctx, seed, 0, &exact_report);
    const int exact_ok = exact && exact_report.status == AIM_OK && exact_report.converged && exact_report.stationary &&
                         exact_report.iterations == 0 &&
                         exact_report.orbital_gradient_max <= AIM_NATIVE_SCF_GRADIENT_TOL &&
                         exact_report.overlap_defect <= 1e-9 && fabs(exact_report.energy_ha - reference_energy) < 1e-9 &&
                         exact_report.hvp_linearity_error <= 1e-10 &&
                         exact_report.hessian_symmetry_error <= 1e-7 &&
                         exact_report.symmetry_builds_reduced > 0 && exact_report.symmetry_builds_full > 0 &&
                         exact_report.symmetry_ops_used > 1 &&
                         exact_report.symmetry_quartets_equivalent > exact_report.symmetry_quartets_computed &&
                         memcmp(saved, seed->no_C, ncoeff * sizeof(double)) == 0 &&
                         exact_report.stability_status != AIM_SCF_STABILITY_UNSTABLE;
    if (!exact_ok) fprintf(stderr, "FAIL: exact imported HF seed was not accepted as stationary (status %d, grad %.3e, linearity %.3e): %s\n",
                           (int)exact_report.status, exact_report.orbital_gradient_max, exact_report.hvp_linearity_error, exact_report.detail);
    aim_wfn_destroy(exact);

    /* A gauge sign change must not change the determinant, energy, or reported stationarity. */
    for (int32_t mu = 0; mu < seed->nao; ++mu) seed->no_C[mu] = -saved[mu];
    aim_scf_solve_report gauge_report;
    aim_wfn *gauge = aim_wfn_run_scf(ctx, seed, 0, &gauge_report);
    const int gauge_ok = gauge && gauge_report.stationary && gauge_report.status == AIM_OK &&
                         gauge_report.iterations == 0 &&
                         fabs(gauge_report.energy_ha - reference_energy) < 1e-9;
    if (!gauge_ok) fprintf(stderr, "FAIL: gauge-rotated imported seed changed the HF stationary state\n");
    aim_wfn_destroy(gauge);
    memcpy(seed->no_C, saved, ncoeff * sizeof(double));

    /* Mix the occupied orbital with an S-orthogonal AO direction by a small angle. */
    const size_t nn = (size_t)seed->nao * (size_t)seed->nao;
    double *S = (double *)calloc(nn, sizeof(double));
    double *T = (double *)calloc(nn, sizeof(double));
    double *V = (double *)calloc(nn, sizeof(double));
    double *virt = (double *)calloc((size_t)seed->nao, sizeof(double));
    double *SC = (double *)calloc((size_t)seed->nao, sizeof(double));
    int perturbed = 0;
    if (S && T && V && virt && SC && aim_md_int1e(seed, S, T, V) == AIM_OK) {
        for (int32_t mu = 0; mu < seed->nao; ++mu) {
            for (int32_t nu = 0; nu < seed->nao; ++nu)
                SC[mu] += S[(size_t)mu * (size_t)seed->nao + (size_t)nu] * saved[nu];
        }
        for (int32_t basis = 0; basis < seed->nao && !perturbed; ++basis) {
            memset(virt, 0, (size_t)seed->nao * sizeof(double));
            virt[basis] = 1.0;
            double projection = SC[basis];
            for (int32_t mu = 0; mu < seed->nao; ++mu) virt[mu] -= projection * saved[mu];
            double norm2 = 0.0;
            for (int32_t mu = 0; mu < seed->nao; ++mu)
                for (int32_t nu = 0; nu < seed->nao; ++nu)
                    norm2 += virt[mu] * S[(size_t)mu * (size_t)seed->nao + (size_t)nu] * virt[nu];
            if (norm2 > 1e-8) {
                const double inv = 1.0 / sqrt(norm2);
                const double theta = 2e-3;
                for (int32_t mu = 0; mu < seed->nao; ++mu)
                    seed->no_C[mu] = cos(theta) * saved[mu] + sin(theta) * inv * virt[mu];
                perturbed = 1;
            }
        }
    }
    aim_scf_solve_report near_report = {0};
    aim_wfn *refined_wfn = perturbed ? aim_wfn_run_scf(ctx, seed, 0, &near_report) : NULL;
    const int near_ok = refined_wfn && near_report.status == AIM_OK && near_report.converged && near_report.stationary &&
                        near_report.iterations > 0 &&
                        near_report.orbital_gradient_max <= AIM_NATIVE_SCF_GRADIENT_TOL &&
                        near_report.overlap_defect <= 1e-9 && fabs(near_report.energy_ha - reference_energy) < 1e-7 &&
                        near_report.hvp_linearity_error <= 1e-10 && near_report.hessian_symmetry_error <= 1e-7;
    if (!near_ok) fprintf(stderr, "FAIL: nearly stationary imported HF seed did not refine (status %d, grad %.3e): %s\n",
                          (int)near_report.status, near_report.orbital_gradient_max, near_report.detail);
    aim_wfn_destroy(refined_wfn);
    memcpy(seed->no_C, saved, ncoeff * sizeof(double));
    free(saved); free(S); free(T); free(V); free(virt); free(SC);
    return (!exact_ok || !gauge_ok || !near_ok) ? 1 : 0;
}

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    {
        const double z_h2[2] = {1.0, 1.0};
        const double xyz_h2[6] = {0.0, 0.0, 0.0,  0.0, 0.0, 1.401};
        double e_auto = 0.0;
        aim_wfn *w_auto = aim_wfn_from_geometry(ctx, 2, z_h2, xyz_h2, 0, 0, &e_auto);
        if (!w_auto || !(e_auto < -1.12 && e_auto > -1.15)) {
            fprintf(stderr, "FAIL: Auto mode H2 RHF expected E in (-1.15,-1.12), got %.6f\n", e_auto);
            return 1;
        }
        if (w_auto->scf_sym.normal_newton_route != 1 ||
            w_auto->scf_sym.normal_newton_core_attempts < 1 ||
            w_auto->scf_sym.normal_newton_fock_attempts < 1 ||
            w_auto->scf_sym.normal_newton_legacy_attempts != 0 ||
            w_auto->scf_sym.normal_newton_root_search_reason != 0 ||
            w_auto->scf_sym.normal_newton_core_iterations < 1 ||
            w_auto->scf_sym.normal_newton_stability != AIM_SCF_STABILITY_STABLE ||
            !(w_auto->scf_sym.normal_newton_hessian_min > 0.0) ||
            !isfinite(w_auto->scf_sym.normal_newton_root_energy_delta) ||
            w_auto->scf_sym.normal_newton_root_density_defect > 10.0 * AIM_NATIVE_SCF_DENSITY_TOL ||
            !isfinite(w_auto->scf_sym.normal_newton_gradient_max) ||
            w_auto->scf_sym.normal_newton_gradient_max > AIM_NATIVE_SCF_GRADIENT_TOL) {
            fprintf(stderr, "FAIL: normal H2 geometry entry did not finish through independent core/Fock Newton "
                    "without legacy search (route %d, core/Fock %d/%d starts, legacy reason/attempts %d/%d, trials %d, gradient %.3e)\n",
                    (int)w_auto->scf_sym.normal_newton_route,
                    (int)w_auto->scf_sym.normal_newton_core_attempts,
                    (int)w_auto->scf_sym.normal_newton_fock_attempts,
                    (int)w_auto->scf_sym.normal_newton_root_search_reason,
                    (int)w_auto->scf_sym.normal_newton_legacy_attempts,
                    (int)w_auto->scf_sym.normal_newton_core_iterations,
                    w_auto->scf_sym.normal_newton_gradient_max);
            aim_wfn_destroy(w_auto);
            aim_ctx_destroy(ctx);
            return 1;
        }
        if (test_seed_refinement(ctx, w_auto, e_auto)) {
            aim_wfn_destroy(w_auto);
            aim_ctx_destroy(ctx);
            return 1;
        }
        if (test_wfx_seed_recontraction(ctx, w_auto, e_auto)) {
            aim_wfn_destroy(w_auto);
            aim_ctx_destroy(ctx);
            return 1;
        }
        aim_cp cp_mid;
        const double seed_mid[3] = {0.0, 0.0, 0.7005};
        aim_refine_and_certify_cp(w_auto, seed_mid, 1e-4, &cp_mid);
        if (!cp_mid.local_test_passed || cp_mid.signature != -1) {
            fprintf(stderr, "FAIL: Auto mode H2 BCP local test failed\n");
            return 1;
        }
        aim_wfn_destroy(w_auto);
    }

    if (test_mixed_sp_label_archive(ctx)) {
        aim_ctx_destroy(ctx);
        return 1;
    }

    /* A stretched symmetric H2 seed exercises a very small orbital gap without an orbital-energy denominator. */
    {
        const double z_h2[2] = {1.0, 1.0};
        const double xyz_h2[6] = {0.0, 0.0, -3.0,  0.0, 0.0, 3.0};
        double e_stretched = 0.0;
        aim_wfn *stretched = aim_wfn_from_geometry(ctx, 2, z_h2, xyz_h2, 0, 1, &e_stretched);
        aim_scf_solve_report report = {0};
        aim_wfn *refined = stretched ? aim_wfn_run_scf(ctx, stretched, 0, &report) : NULL;
        const int near_degenerate_ok = refined && report.status == AIM_OK && report.stationary &&
                                       report.orbital_gradient_max <= AIM_NATIVE_SCF_GRADIENT_TOL &&
                                       report.hvp_linearity_error <= 1e-10 &&
                                       report.hessian_symmetry_error <= 1e-7 &&
                                       report.stability_status != AIM_SCF_STABILITY_UNSTABLE;
        if (!near_degenerate_ok) {
            fprintf(stderr, "FAIL: stretched H2 near-degenerate HF state was not diagnosed/converged (status %d)\n",
                    (int)report.status);
            aim_wfn_destroy(refined);
            aim_wfn_destroy(stretched);
            aim_ctx_destroy(ctx);
            return 1;
        }
        aim_wfn_destroy(refined);
        aim_wfn_destroy(stretched);
    }

    /* Neutral lithium is a compact high-spin ROHF fixture with closed and singly occupied blocks. */
    {
        const double z_li = 3.0;
        const double xyz_li[3] = {0.0, 0.0, 0.0};
        double e_li = 0.0;
        aim_wfn *li = aim_wfn_from_geometry(ctx, 1, &z_li, xyz_li, 0, 2, &e_li);
        aim_scf_solve_report report = {0};
        aim_wfn *refined = li ? aim_wfn_run_scf(ctx, li, 0, &report) : NULL;
        const int normal_rohf_ok = li && li->scf_sym.normal_newton_route != 0 &&
                                   li->scf_sym.normal_newton_core_attempts > 0 &&
                                   isfinite(li->scf_sym.normal_newton_gradient_max) &&
                                   li->scf_sym.normal_newton_gradient_max <= AIM_NATIVE_SCF_GRADIENT_TOL;
        const int rohf_ok = refined && report.status == AIM_OK && report.converged && report.stationary &&
                            report.n_rotations > 0 && report.orbital_gradient_max <= AIM_NATIVE_SCF_GRADIENT_TOL &&
                            report.overlap_defect <= 1e-9 && fabs(report.energy_ha - e_li) < 1e-8 &&
                            report.hvp_linearity_error <= 1e-10 && report.hessian_symmetry_error <= 1e-7 &&
                            report.stability_status != AIM_SCF_STABILITY_UNSTABLE;
        aim_scf_solve_report wrong_target_report = {0};
        aim_wfn *wrong_target = li ? aim_wfn_run_scf(ctx, li, 1, &wrong_target_report) : NULL;
        const int target_ok = !wrong_target && wrong_target_report.status == AIM_ERR_ARG;
        if (!normal_rohf_ok || !rohf_ok || !target_ok) {
            fprintf(stderr, "FAIL: imported high-spin ROHF seed was not stationary (status %d, grad %.3e)\n",
                    (int)report.status, report.orbital_gradient_max);
            aim_wfn_destroy(wrong_target);
            aim_wfn_destroy(refined);
            aim_wfn_destroy(li);
            aim_ctx_destroy(ctx);
            return 1;
        }
        aim_wfn_destroy(wrong_target);
        aim_wfn_destroy(refined);
        aim_wfn_destroy(li);
    }

    /* Translating the nuclei and orbitals by a shifts the total energy in
     * a uniform field by -Q E.a. Compare H and He+ at the same charge sign
     * conventions; each system has exactly one electron. */
    const double origin[3] = {0.0, 0.0, 0.0};
    const double shift[3] = {1.25, -1.75, 0.5};
    const double field[3] = {0.002, -0.003, 0.004};
    double edot = field[0] * shift[0] + field[1] * shift[1] + field[2] * shift[2];
    for (int charge = 0; charge <= 1; ++charge) {
        double z = charge + 1.0, e0, e1;
        aim_wfn *w0 = aim_wfn_from_geometry_field(ctx, 1, &z, origin, charge, 2, field, &e0);
        aim_wfn *w1 = aim_wfn_from_geometry_field(ctx, 1, &z, shift, charge, 2, field, &e1);
        int ok = w0 && w1 && fabs(e1 - e0 + charge * edot) < 1e-10 &&
                 w0->scf_sym.normal_newton_route == 1 && w1->scf_sym.normal_newton_route == 1;
        aim_wfn_destroy(w0);
        aim_wfn_destroy(w1);
        if (!ok) {
            fprintf(stderr, "FAIL: uniform-field translation for charge %d\n", charge);
            aim_ctx_destroy(ctx);
            return 1;
        }
    }

    const double hydrogen = 1.0;
    aim_wfn *odd_auto = aim_wfn_from_geometry(ctx, 1, &hydrogen, origin, 0, 0, NULL);
    aim_wfn *odd_singlet = aim_wfn_from_geometry(ctx, 1, &hydrogen, origin, 0, 1, NULL);
    int spin_ok = odd_auto && !odd_singlet;
    aim_wfn_destroy(odd_auto);
    aim_wfn_destroy(odd_singlet);
    if (!spin_ok) { aim_ctx_destroy(ctx); return 1; }
    const double half_charges[2] = {0.5, 0.5};
    const double x_pair[6] = {-1, 0, 0, 1, 0, 0};
    aim_wfn *fractional = aim_wfn_from_geometry(ctx, 2, half_charges, x_pair, 0, 2, NULL);
    int count_ok = fractional && fabs(aim_wfn_nelec(fractional) - 1.0) < 1e-12;
    aim_wfn_destroy(fractional);
    aim_ctx_destroy(ctx);
    if (!count_ok) { fprintf(stderr, "FAIL: electron count from total nuclear charge\n"); return 1; }
    printf("PASS: Auto mode H2 RHF and its bond critical point\n");
    return 0;
}
