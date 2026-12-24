/*
 * test_auto_scf.c -- Auto mode: a geometry-only molecular RHF of H2 (energy between -1.15 and -1.12 hartree) and
 * the local test of its bond critical point.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"
#include "aim_test_threads.h"

#include <float.h>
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

static int occupied_spin_count(const aim_wfn *wfn, int spin)
{
    int count = 0;
    for (int32_t i = 0; i < wfn->n_no; ++i) {
        const double occ = wfn->no_occ[i];
        const uint8_t label = wfn->no_spin ? wfn->no_spin[i] : AIM_SPIN_ANY;
        if (fabs(occ - 2.0) <= 1e-6 && label == AIM_SPIN_ANY) ++count;
        else if (fabs(occ - 1.0) <= 1e-6 &&
                 ((spin == AIM_SPIN_ALPHA && label != AIM_SPIN_BETA) ||
                  (spin == AIM_SPIN_BETA && label == AIM_SPIN_BETA))) ++count;
    }
    return count;
}

static double occupied_spin_projector_defect(const aim_wfn *reference, const aim_wfn *candidate)
{
    if (!reference || !candidate || reference->nao != candidate->nao ||
        !reference->no_C || !candidate->no_C || !reference->no_occ || !candidate->no_occ) return INFINITY;
    const int32_t nao = reference->nao;
    const size_t nn = (size_t)nao * (size_t)nao;
    double *S = (double *)calloc(nn, sizeof(*S));
    double *T = (double *)calloc(nn, sizeof(*T));
    double *V = (double *)calloc(nn, sizeof(*V));
    double *SC = (double *)calloc(nn, sizeof(*SC));
    if (!S || !T || !V || !SC || aim_md_int1e(reference, S, T, V) != AIM_OK) {
        free(S); free(T); free(V); free(SC);
        return INFINITY;
    }
    double defect = 0.0;
    for (int spin = AIM_SPIN_ALPHA; spin <= AIM_SPIN_BETA; ++spin) {
        const int nref = occupied_spin_count(reference, spin);
        const int ncandidate = occupied_spin_count(candidate, spin);
        if (nref != ncandidate) { defect = INFINITY; break; }
        if (nref == 0) continue;
        memset(SC, 0, nn * sizeof(*SC));
        int candidate_col = 0;
        for (int32_t i = 0; i < candidate->n_no; ++i) {
            const double occ = candidate->no_occ[i];
            const uint8_t label = candidate->no_spin ? candidate->no_spin[i] : AIM_SPIN_ANY;
            const int contains_spin =
                (fabs(occ - 2.0) <= 1e-6 && label == AIM_SPIN_ANY) ||
                (fabs(occ - 1.0) <= 1e-6 &&
                 ((spin == AIM_SPIN_ALPHA && label != AIM_SPIN_BETA) ||
                  (spin == AIM_SPIN_BETA && label == AIM_SPIN_BETA)));
            if (!contains_spin) continue;
            for (int32_t mu = 0; mu < nao; ++mu)
                for (int32_t nu = 0; nu < nao; ++nu)
                    SC[(size_t)mu * (size_t)nao + (size_t)candidate_col] +=
                        S[(size_t)mu * (size_t)nao + (size_t)nu] *
                        candidate->no_C[(size_t)i * (size_t)nao + (size_t)nu];
            ++candidate_col;
        }
        double overlap_norm2 = 0.0;
        for (int32_t i = 0; i < reference->n_no; ++i) {
            const double occ = reference->no_occ[i];
            const uint8_t label = reference->no_spin ? reference->no_spin[i] : AIM_SPIN_ANY;
            const int contains_spin =
                (fabs(occ - 2.0) <= 1e-6 && label == AIM_SPIN_ANY) ||
                (fabs(occ - 1.0) <= 1e-6 &&
                 ((spin == AIM_SPIN_ALPHA && label != AIM_SPIN_BETA) ||
                  (spin == AIM_SPIN_BETA && label == AIM_SPIN_BETA)));
            if (!contains_spin) continue;
            for (int32_t j = 0; j < candidate_col; ++j) {
                double overlap = 0.0;
                for (int32_t mu = 0; mu < nao; ++mu)
                    overlap += reference->no_C[(size_t)i * (size_t)nao + (size_t)mu] *
                               SC[(size_t)mu * (size_t)nao + (size_t)j];
                overlap_norm2 += overlap * overlap;
            }
        }
        defect = fmax(defect, sqrt(fmax(0.0, (double)nref - overlap_norm2)));
    }
    free(S); free(T); free(V); free(SC);
    return defect;
}

static int recompute_uhf_energy(aim_ctx *ctx, const aim_wfn *wfn, int32_t n_alpha, int32_t n_beta,
                                double *energy_out)
{
    if (!ctx || !wfn || !energy_out || wfn->nao < 1 || wfn->n_atoms < 1 ||
        !wfn->no_occ || !wfn->no_C || !wfn->no_spin || !wfn->atomic_Z || !wfn->atom_xyz ||
        wfn->nuclear_zeta || wfn->ext_efield[0] != 0.0 || wfn->ext_efield[1] != 0.0 ||
        wfn->ext_efield[2] != 0.0 || occupied_spin_count(wfn, AIM_SPIN_ALPHA) != n_alpha ||
        occupied_spin_count(wfn, AIM_SPIN_BETA) != n_beta) return 0;
    const size_t nao = (size_t)wfn->nao;
    if (nao > SIZE_MAX / nao || nao * nao > SIZE_MAX / (9u * sizeof(double))) return 0;
    const size_t nn = nao * nao;
    double *work = (double *)calloc(9u * nn, sizeof(*work));
    aim_ints *ints = aim_ints_create(wfn);
    if (!work || !ints) {
        free(work);
        aim_ints_destroy(ints);
        return 0;
    }
    double *S = work;
    double *T = S + nn;
    double *V = T + nn;
    double *D_alpha = V + nn;
    double *D_beta = D_alpha + nn;
    double *J = D_beta + nn;
    double *K = J + 2u * nn;
    int ok = aim_ints_int1e(ints, S, T, V) == AIM_OK;
    for (int32_t p = 0; ok && p < wfn->n_no; ++p) {
        const double occ = wfn->no_occ[p];
        const uint8_t spin = wfn->no_spin[p];
        if (fabs(occ) <= AIM_OCC_TOL) continue;
        if (fabs(occ - 2.0) <= AIM_OCC_TOL && spin == AIM_SPIN_ANY) {
            for (int32_t mu = 0; mu < wfn->nao; ++mu)
                for (int32_t nu = 0; nu < wfn->nao; ++nu) {
                    const double term = wfn->no_C[(size_t)p * nao + (size_t)mu] *
                                        wfn->no_C[(size_t)p * nao + (size_t)nu];
                    D_alpha[(size_t)mu * nao + (size_t)nu] += term;
                    D_beta[(size_t)mu * nao + (size_t)nu] += term;
                }
        } else if (fabs(occ - 1.0) <= AIM_OCC_TOL &&
                   (spin == AIM_SPIN_ALPHA || spin == AIM_SPIN_BETA)) {
            double *D = (spin == AIM_SPIN_ALPHA) ? D_alpha : D_beta;
            for (int32_t mu = 0; mu < wfn->nao; ++mu)
                for (int32_t nu = 0; nu < wfn->nao; ++nu)
                    D[(size_t)mu * nao + (size_t)nu] +=
                        wfn->no_C[(size_t)p * nao + (size_t)mu] *
                        wfn->no_C[(size_t)p * nao + (size_t)nu];
        } else {
            ok = 0;
        }
    }
    if (ok) ok = aim_ints_jk(ctx, ints, 2, D_alpha, 0.0, J, K, NULL) == AIM_OK;
    double energy = 0.0;
    if (ok) {
        for (size_t u = 0; u < nn; ++u) {
            const double H = T[u] + V[u];
            energy += (D_alpha[u] + D_beta[u]) * H;
            energy += 0.5 * D_alpha[u] * (J[u] + J[nn + u] - K[u]);
            energy += 0.5 * D_beta[u] * (J[u] + J[nn + u] - K[nn + u]);
        }
        for (int32_t a = 0; a < wfn->n_atoms; ++a)
            for (int32_t b = a + 1; b < wfn->n_atoms; ++b) {
                const double dx = wfn->atom_xyz[3 * a] - wfn->atom_xyz[3 * b];
                const double dy = wfn->atom_xyz[3 * a + 1] - wfn->atom_xyz[3 * b + 1];
                const double dz = wfn->atom_xyz[3 * a + 2] - wfn->atom_xyz[3 * b + 2];
                const double r = sqrt(dx * dx + dy * dy + dz * dz);
                if (!(r > 0.0) || !isfinite(r)) { ok = 0; break; }
                energy += wfn->atomic_Z[a] * wfn->atomic_Z[b] / r;
            }
    }
    if (ok && isfinite(energy)) *energy_out = energy;
    else ok = 0;
    aim_ints_destroy(ints);
    free(work);
    return ok;
}

static int refresh_seed_determinant_density(aim_wfn *seed)
{
    if (!seed || seed->nao < 1 || seed->n_no < 1 || !seed->no_occ || !seed->no_C || !seed->dm1_ao) return 0;
    const size_t nn = (size_t)seed->nao * (size_t)seed->nao;
    memset(seed->dm1_ao, 0, nn * sizeof(*seed->dm1_ao));
    for (int32_t p = 0; p < seed->n_no; ++p) {
        const double occ = seed->no_occ[p];
        for (int32_t mu = 0; mu < seed->nao; ++mu)
            for (int32_t nu = 0; nu < seed->nao; ++nu)
                seed->dm1_ao[(size_t)mu * (size_t)seed->nao + (size_t)nu] +=
                    occ * seed->no_C[(size_t)p * (size_t)seed->nao + (size_t)mu] *
                          seed->no_C[(size_t)p * (size_t)seed->nao + (size_t)nu];
    }
    const int32_t rc = seed->nelec <= 1.0 + 1e-6
        ? aim_wfn_set_1e_exact_cumulant(seed)
        : aim_wfn_set_rhf_exchange_cumulant(seed);
    return rc == AIM_OK;
}

static int test_stationary_excited_one_electron_seed_refused(aim_ctx *ctx)
{
    const double z = 1.0, xyz[3] = {0.0, 0.0, 0.0};
    const int32_t center[2] = {0, 0}, angular[2] = {0, 0}, group[2] = {0, 1};
    const int32_t offsets[3] = {0, 1, 2}, normalized[2] = {0, 0}, cartesian[2] = {0, 0};
    const double exponents[2] = {1.7, 0.24}, coefficients[2] = {1.0, 1.0};
    const aim_wfn_basis_shells basis = {
        .n_shells=2, .n_primitives=2, .center_index=center, .angular_momentum=angular,
        .is_cartesian=cartesian, .group_index=group, .coefficients_are_normalized=normalized,
        .primitive_offsets=offsets, .exponents=exponents, .contraction_coefficients=coefficients
    };
    aim_wfn *seed = aim_wfn_from_geometry_shells(ctx, 1, &z, xyz, 0, 2, &basis, NULL);
    double S[4] = {0.0}, H[4] = {0.0}, V[4] = {0.0}, sevals[2] = {0.0}, X[4] = {0.0};
    double F[4] = {0.0}, evals[2] = {0.0}, U[4] = {0.0}, excited[2] = {0.0};
    int ok = seed && seed->nao == 2 && seed->n_no == 1 &&
             aim_md_int1e(seed, S, H, V) == AIM_OK && aim_dsyev(2, S, sevals, U) == AIM_OK;
    if (ok) {
        for (int32_t mu = 0; mu < 2; ++mu)
            for (int32_t nu = 0; nu < 2; ++nu) {
                H[(size_t)mu * 2u + (size_t)nu] += V[(size_t)mu * 2u + (size_t)nu];
                X[(size_t)mu * 2u + (size_t)nu] = U[(size_t)mu * 2u + (size_t)nu] / sqrt(sevals[nu]);
            }
        double *work = (double *)calloc(4u, sizeof(*work));
        ok = work && aim_dgemm(0, 0, 2, 2, 2, 1.0, H, X, 0.0, work) == AIM_OK &&
             aim_dgemm(1, 0, 2, 2, 2, 1.0, X, work, 0.0, F) == AIM_OK &&
             aim_dsyev(2, F, evals, U) == AIM_OK;
        free(work);
    }
    if (ok) {
        for (int32_t mu = 0; mu < 2; ++mu)
            for (int32_t k = 0; k < 2; ++k)
                excited[mu] += X[(size_t)mu * 2u + (size_t)k] * U[(size_t)k * 2u + 1u];
        const double gap = evals[1] - evals[0];
        double residual_max = 0.0, norm = 0.0;
        for (int32_t mu = 0; mu < 2; ++mu) {
            double hc = 0.0, sc = 0.0;
            for (int32_t nu = 0; nu < 2; ++nu) {
                hc += H[(size_t)mu * 2u + (size_t)nu] * excited[nu];
                sc += S[(size_t)mu * 2u + (size_t)nu] * excited[nu];
                norm += excited[mu] * S[(size_t)mu * 2u + (size_t)nu] * excited[nu];
            }
            residual_max = fmax(residual_max, fabs(hc - evals[1] * sc));
        }
        ok = gap > 1e-6 && residual_max <= AIM_NATIVE_SCF_GRADIENT_TOL && fabs(norm - 1.0) <= 1e-12;
        if (!ok)
            fprintf(stderr, "FAIL: explicit excited orbital is not a normalized stationary one-electron eigenstate "
                    "(gap %.3e, residual %.3e, norm defect %.3e)\n", gap, residual_max, norm - 1.0);
        memcpy(seed->no_C, excited, sizeof(excited));
        ok = ok && refresh_seed_determinant_density(seed);
        aim_scf_solve_report report = {0};
        aim_wfn *refined = ok ? aim_wfn_run_scf(ctx, seed, 0, &report) : NULL;
        ok = ok && !refined && report.status == AIM_ERR_CONVERGE &&
             strstr(report.detail, "stationary imported HF seed root identity changed") != NULL;
        if (!ok)
            fprintf(stderr, "FAIL: a distinct stationary imported one-electron root was not explicitly refused (status %d): %s\n",
                    (int)report.status, report.detail);
        aim_wfn_destroy(refined);
    }
    if (!ok) fprintf(stderr, "FAIL: could not construct the stationary excited one-electron seed fixture\n");
    aim_wfn_destroy(seed);
    return ok ? 0 : 1;
}

static int test_stationary_unstable_seed_refused(aim_ctx *ctx)
{
    const double z[2] = {1.0, 1.0}, xyz[6] = {0.0, 0.0, -0.7, 0.0, 0.0, 0.7};
    const int32_t center[2] = {0, 1}, angular[2] = {0, 0}, group[2] = {0, 1};
    const int32_t offsets[3] = {0, 1, 2}, normalized[2] = {0, 0}, cartesian[2] = {0, 0};
    const double exponents[2] = {0.9, 0.9}, coefficients[2] = {1.0, 1.0};
    const aim_wfn_basis_shells basis = {
        .n_shells=2, .n_primitives=2, .center_index=center, .angular_momentum=angular,
        .is_cartesian=cartesian, .group_index=group, .coefficients_are_normalized=normalized,
        .primitive_offsets=offsets, .exponents=exponents, .contraction_coefficients=coefficients
    };
    aim_wfn *seed = aim_wfn_from_geometry_shells(ctx, 2, z, xyz, 0, 1, &basis, NULL);
    double *S = seed ? (double *)calloc(4u, sizeof(*S)) : NULL;
    double *T = seed ? (double *)calloc(4u, sizeof(*T)) : NULL;
    double *V = seed ? (double *)calloc(4u, sizeof(*V)) : NULL;
    int ok = seed && seed->nao == 2 && seed->n_no == 1 && seed->no_occ[0] == 2.0 &&
             S && T && V && aim_md_int1e(seed, S, T, V) == AIM_OK;
    if (ok) {
        const double norm2 = S[0] + S[3] - S[1] - S[2];
        ok = norm2 > 0.0 && isfinite(norm2);
        if (ok) {
            const double inv = 1.0 / sqrt(norm2);
            seed->no_C[0] = inv;
            seed->no_C[1] = -inv;
            ok = refresh_seed_determinant_density(seed);
        }
        if (ok) {
            aim_scf_solve_report report = {0};
            aim_wfn *refined = aim_wfn_run_scf(ctx, seed, 0, &report);
            ok = !refined && report.status == AIM_ERR_CONVERGE && report.stationary &&
                 report.orbital_gradient_max <= AIM_NATIVE_SCF_GRADIENT_TOL &&
                 report.stability_status == AIM_SCF_STABILITY_UNSTABLE &&
                 report.hessian_min_eigenvalue < 0.0 &&
                 strstr(report.detail, "root-preserving refinement refused the instability escape") != NULL;
            if (!ok)
                fprintf(stderr, "FAIL: stationary unstable imported HF seed was not explicitly refused "
                        "(status %d, stationary %d, stability %d, lambda %.3e): %s\n",
                        (int)report.status, report.stationary, (int)report.stability_status,
                        report.hessian_min_eigenvalue, report.detail);
            aim_wfn_destroy(refined);
        }
    }
    if (!ok) fprintf(stderr, "FAIL: could not construct the stationary unstable two-electron seed fixture\n");
    free(S); free(T); free(V);
    aim_wfn_destroy(seed);
    return ok ? 0 : 1;
}

static int test_seed_refinement(aim_ctx *ctx, aim_wfn *seed, double reference_energy,
                                int require_symmetry_reduction)
{
    if (!seed || seed->n_no < 1 || seed->nao < 2 || !seed->no_C) return 1;
    const size_t ncoeff = (size_t)seed->n_no * (size_t)seed->nao;
    double *saved = (double *)malloc(ncoeff * sizeof(double));
    if (!saved) return 1;
    memcpy(saved, seed->no_C, ncoeff * sizeof(double));

    aim_scf_solve_report exact_report = {0};
    aim_wfn *exact = aim_wfn_run_scf(ctx, seed, 0, &exact_report);
    const int exact_status_ok = exact && exact_report.status == AIM_OK;
    const int exact_converged_ok = exact_report.converged;
    const int exact_stationary_ok = exact_report.stationary;
    const int exact_iterations_ok = exact_report.iterations == 0;
    const int exact_gradient_ok = exact_report.orbital_gradient_max <= AIM_NATIVE_SCF_GRADIENT_TOL;
    const int exact_overlap_ok = exact_report.overlap_defect <= 1e-9;
    const int exact_energy_ok = fabs(exact_report.energy_ha - reference_energy) < 1e-9;
    const int exact_hvp_ok = exact_report.hvp_linearity_error <= 1e-10;
    const int exact_hessian_ok = exact_report.hessian_symmetry_error <= 1e-7;
    const int exact_seed_unchanged = memcmp(saved, seed->no_C, ncoeff * sizeof(double)) == 0;
    const int exact_stable_ok = exact_report.stability_status != AIM_SCF_STABILITY_UNSTABLE;
    const int exact_state_ok = exact_status_ok && exact_converged_ok && exact_stationary_ok &&
                               exact_iterations_ok && exact_gradient_ok && exact_overlap_ok &&
                               exact_energy_ok && exact_hvp_ok && exact_hessian_ok &&
                               exact_seed_unchanged && exact_stable_ok;
    const int exact_reduced_ok = !require_symmetry_reduction || exact_report.symmetry_builds_reduced > 0;
    const int exact_full_ok = !require_symmetry_reduction || exact_report.symmetry_builds_full > 0;
    const int exact_ops_ok = !require_symmetry_reduction || exact_report.symmetry_ops_used > 1;
    const int exact_quartets_ok = !require_symmetry_reduction ||
                                  exact_report.symmetry_quartets_equivalent >
                                      exact_report.symmetry_quartets_computed;
    const int exact_symmetry_ok = exact_reduced_ok && exact_full_ok && exact_ops_ok && exact_quartets_ok;
    const int exact_ok = exact_state_ok && exact_symmetry_ok;
    if (!exact_ok)
        fprintf(stderr, "FAIL: exact imported HF seed check failed "
                "(checks status/converged/stationary/iterations/gradient/overlap/energy/HVP/Hessian/seed/stability="
                "%d/%d/%d/%d/%d/%d/%d/%d/%d/%d/%d symmetry reduced/full/ops/quartets=%d/%d/%d/%d; "
                "status=%d converged=%d stationary=%d iterations=%d E=%.15f reference=%.15f dE=%.3e "
                "grad=%.3e overlap=%.3e "
                "seed-overlap=%.3e HVP=%.3e Hessian-sym=%.3e Hessian-min=%.3e stability=%d "
                "ops=%d reduced/full=%d/%d quartets=%llu/%llu): %s\n",
                exact_status_ok, exact_converged_ok, exact_stationary_ok, exact_iterations_ok,
                exact_gradient_ok, exact_overlap_ok, exact_energy_ok, exact_hvp_ok, exact_hessian_ok,
                exact_seed_unchanged, exact_stable_ok, exact_reduced_ok, exact_full_ok, exact_ops_ok,
                exact_quartets_ok, (int)exact_report.status, exact_report.converged,
                exact_report.stationary, (int)exact_report.iterations, exact_report.energy_ha,
                reference_energy, exact_report.energy_ha - reference_energy, exact_report.orbital_gradient_max,
                exact_report.overlap_defect, exact_report.seed_overlap_defect,
                exact_report.hvp_linearity_error, exact_report.hessian_symmetry_error,
                exact_report.hessian_min_eigenvalue, (int)exact_report.stability_status,
                (int)exact_report.symmetry_ops_used, (int)exact_report.symmetry_builds_reduced,
                (int)exact_report.symmetry_builds_full,
                (unsigned long long)exact_report.symmetry_quartets_computed,
                (unsigned long long)exact_report.symmetry_quartets_equivalent, exact_report.detail);
    aim_wfn_destroy(exact);

    /* Independent occupied-orbital sign changes must not change either spin projector or the energy. */
    for (int32_t p = 0; p < seed->n_no; ++p) {
        if (seed->no_occ[p] <= 0.0) continue;
        for (int32_t mu = 0; mu < seed->nao; ++mu)
            seed->no_C[(size_t)p * (size_t)seed->nao + (size_t)mu] =
                -saved[(size_t)p * (size_t)seed->nao + (size_t)mu];
    }
    aim_scf_solve_report gauge_report;
    aim_wfn *gauge = aim_wfn_run_scf(ctx, seed, 0, &gauge_report);
    const int gauge_ok = gauge && gauge_report.stationary && gauge_report.status == AIM_OK &&
                         gauge_report.iterations == 0 &&
                         fabs(gauge_report.energy_ha - reference_energy) < 1e-9 &&
                         occupied_spin_projector_defect(seed, gauge) <= 10.0 * AIM_NATIVE_SCF_DENSITY_TOL;
    if (!gauge_ok) fprintf(stderr, "FAIL: gauge-rotated imported seed changed the HF stationary state\n");
    aim_wfn_destroy(gauge);
    memcpy(seed->no_C, saved, ncoeff * sizeof(double));

    /* Make a material occupied-to-virtual rotation after removing all occupied S projections. */
    const size_t nn = (size_t)seed->nao * (size_t)seed->nao;
    double *S = (double *)calloc(nn, sizeof(double));
    double *T = (double *)calloc(nn, sizeof(double));
    double *V = (double *)calloc(nn, sizeof(double));
    double *virt = (double *)calloc((size_t)seed->nao, sizeof(double));
    int32_t target_occ = -1;
    for (int32_t p = 0; p < seed->n_no; ++p)
        if (seed->no_occ[p] > 0.0) { target_occ = p; break; }
    int perturbed = 0;
    if (S && T && V && virt && target_occ >= 0 && aim_md_int1e(seed, S, T, V) == AIM_OK) {
        for (int32_t basis = 0; basis < seed->nao && !perturbed; ++basis) {
            memset(virt, 0, (size_t)seed->nao * sizeof(double));
            virt[basis] = 1.0;
            for (int32_t p = 0; p < seed->n_no; ++p) {
                if (seed->no_occ[p] <= 0.0) continue;
                double projection = 0.0;
                for (int32_t mu = 0; mu < seed->nao; ++mu)
                    for (int32_t nu = 0; nu < seed->nao; ++nu)
                        projection += virt[mu] * S[(size_t)mu * (size_t)seed->nao + (size_t)nu] *
                                      saved[(size_t)p * (size_t)seed->nao + (size_t)nu];
                for (int32_t mu = 0; mu < seed->nao; ++mu)
                    virt[mu] -= projection * saved[(size_t)p * (size_t)seed->nao + (size_t)mu];
            }
            double norm2 = 0.0;
            for (int32_t mu = 0; mu < seed->nao; ++mu)
                for (int32_t nu = 0; nu < seed->nao; ++nu)
                    norm2 += virt[mu] * S[(size_t)mu * (size_t)seed->nao + (size_t)nu] * virt[nu];
            if (norm2 > 1e-8) {
                const double inv = 1.0 / sqrt(norm2);
                const double theta = 0.2;
                for (int32_t mu = 0; mu < seed->nao; ++mu)
                    seed->no_C[(size_t)target_occ * (size_t)seed->nao + (size_t)mu] =
                        cos(theta) * saved[(size_t)target_occ * (size_t)seed->nao + (size_t)mu] +
                        sin(theta) * inv * virt[mu];
                perturbed = 1;
            }
        }
    }
    aim_scf_solve_report near_report = {0};
    aim_wfn *refined_wfn = perturbed ? aim_wfn_run_scf(ctx, seed, 0, &near_report) : NULL;
    if (refined_wfn) memcpy(seed->no_C, saved, ncoeff * sizeof(double));
    const double near_projector_defect = refined_wfn ? occupied_spin_projector_defect(seed, refined_wfn) : INFINITY;
    const int near_ok = refined_wfn && near_report.status == AIM_OK && near_report.converged && near_report.stationary &&
                        near_report.iterations > 0 &&
                        near_report.orbital_gradient_max <= AIM_NATIVE_SCF_GRADIENT_TOL &&
                        near_report.overlap_defect <= 1e-9 && fabs(near_report.energy_ha - reference_energy) < 1e-7 &&
                        near_projector_defect <= 10.0 * AIM_NATIVE_SCF_DENSITY_TOL &&
                        near_report.hvp_linearity_error <= 1e-10 && near_report.hessian_symmetry_error <= 1e-7;
    if (!near_ok) fprintf(stderr, "FAIL: materially perturbed imported HF seed did not refine to the same spin root "
                          "(status %d, grad %.3e, projector defect %.3e): %s\n",
                          (int)near_report.status, near_report.orbital_gradient_max,
                          near_projector_defect, near_report.detail);
    aim_wfn_destroy(refined_wfn);
    memcpy(seed->no_C, saved, ncoeff * sizeof(double));
    free(saved); free(S); free(T); free(V); free(virt);
    return (!exact_ok || !gauge_ok || !near_ok) ? 1 : 0;
}

/* The energy of the closed-shell state w from explicit integrals in C1: E = sum Dh (2 h + 2 J[Dh] - K[Dh]) + the nuclear repulsion, Dh half
 * of the AO density matrix, and the sum of the absolute values of the terms for the rounding unit of the sum. */
static int exact_closed_shell_energy(const aim_wfn *w, double *e_out, double *abs_terms_out)
{
    const size_t nn = (size_t)w->nao * (size_t)w->nao;
    double *S = (double *)calloc(nn, sizeof(double)), *T = (double *)calloc(nn, sizeof(double));
    double *V = (double *)calloc(nn, sizeof(double)), *Dh = (double *)calloc(nn, sizeof(double));
    double *J = (double *)calloc(nn, sizeof(double)), *K = (double *)calloc(nn, sizeof(double));
    aim_ctx *c = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    aim_ints *in = aim_ints_create(w);
    int ok = S && T && V && Dh && J && K && c && in && aim_md_int1e(w, S, T, V) == AIM_OK;
    if (ok) {
        for (size_t i = 0; i < nn; ++i) Dh[i] = 0.5 * w->dm1_ao[i];
        ok = aim_ints_jk(c, in, 1, Dh, 0.0, J, K, NULL) == AIM_OK;
    }
    if (ok) {
        double e = 0.0, vnn = 0.0, abs_terms = 0.0;
        for (size_t i = 0; i < nn; ++i) {
            const double term = Dh[i] * (2.0 * (T[i] + V[i]) + 2.0 * J[i] - K[i]);
            e += term;
            abs_terms += fabs(term);
        }
        for (int32_t a = 0; a < w->n_atoms; ++a)
            for (int32_t b = a + 1; b < w->n_atoms; ++b) {
                const double dx = w->atom_xyz[3 * a] - w->atom_xyz[3 * b], dy = w->atom_xyz[3 * a + 1] - w->atom_xyz[3 * b + 1];
                const double dz = w->atom_xyz[3 * a + 2] - w->atom_xyz[3 * b + 2];
                vnn += w->atomic_Z[a] * w->atomic_Z[b] / sqrt(dx * dx + dy * dy + dz * dz);
            }
        *e_out = e + vnn;
        *abs_terms_out = abs_terms;
    }
    aim_ints_destroy(in);
    aim_ctx_destroy(c);
    free(S); free(T); free(V); free(Dh); free(J); free(K);
    return ok;
}

/* A restart from a converged state is idempotent. aim_wfn_run_scf takes the natural orbitals of a state as its start, in a basis that is
 * not the one the iteration ended in (the occupied orbitals mixed among themselves, the virtual ones completed from the unit vectors),
 * and a state that is stationary and whose rotation estimate is below the criterion stays where it is. The estimate has to be a property
 * of the state: read from the diagonal of the effective Fock matrix in the orbitals of the iterate it was not. The water of test_gaussian_df
 * (rotated, with the symmetry of the run) stopped with its density 6e-7 from the solution under the built-in linear algebra, and every
 * restart moved it by that, the dipole by 6e-7 and then back (1.8e-6 under Accelerate); the same state under oneMKL did not move. */
static int test_restart_is_idempotent(aim_ctx *ctx)
{
    static const double Z[3] = {8.0, 1.0, 1.0};
    static const double x0[9] = {0.0, 0.0, 0.22, 0.0, 1.43, -0.89, 0.0, -1.43, -0.89};
    const double al = 0.73, be = 1.11, ga = -0.54;
    const double ca = cos(al), sa = sin(al), cb = cos(be), sb = sin(be), cg = cos(ga), sg = sin(ga);
    const double R[3][3] = {{ca * cb * cg - sa * sg, -ca * cb * sg - sa * cg, ca * sb},
                            {sa * cb * cg + ca * sg, -sa * cb * sg + ca * cg, sa * sb},
                            {-sb * cg, sb * sg, cb}};
    double x[9];
    for (int a = 0; a < 3; ++a)
        for (int i = 0; i < 3; ++i)
            x[3 * a + i] = R[i][0] * x0[3 * a] + R[i][1] * x0[3 * a + 1] + R[i][2] * x0[3 * a + 2];
    double e_prev = 0.0;
    aim_wfn *w = aim_wfn_from_geometry(ctx, 3, Z, x, 0, 1, &e_prev);
    if (!w) {
        fprintf(stderr, "FAIL: restart idempotence: the SCF of the rotated water returned nothing: %s\n", aim_last_error_detail());
        return 1;
    }
    const size_t nn = (size_t)w->nao * (size_t)w->nao;
    int ok = 1;
    {
        /* the energy that the SCF returns is the variational energy of the density that it returns (the build with the group of the
         * molecule is wrong to the first order of the invariance defect of the density: 2e-9 Ha below it for this state) */
        double e_exact = 0.0, abs_terms = 0.0;
        ok = exact_closed_shell_energy(w, &e_exact, &abs_terms) && fabs(e_prev - e_exact) <= fmax(1e-11, 16.0 * DBL_EPSILON * abs_terms);
        if (!ok)
            fprintf(stderr, "FAIL: the energy of the SCF of the rotated water, %.12f, is not that of its density, %.12f (%.2e apart)\n",
                    e_prev, e_exact, fabs(e_prev - e_exact));
    }
    for (int k = 1; k <= 3 && ok; ++k) {
        aim_scf_solve_report report = {0};
        aim_wfn *next = aim_wfn_run_scf(ctx, w, 0, &report);
        double dd = INFINITY;
        if (next) {
            dd = 0.0;
            for (size_t i = 0; i < nn; ++i) dd = fmax(dd, fabs(next->dm1_ao[i] - w->dm1_ao[i]));
        }
        /* the first restart may refine a state that the criterion left a little short of its solution, by no more than the declared
         * convergence; the states that follow are fixed points */
        const double limit = (k == 1) ? AIM_NATIVE_SCF_DENSITY_TOL : 1e-9;
        double e_exact = 0.0, abs_terms = 0.0;
        ok = next && report.status == AIM_OK && report.converged && report.stationary && dd <= limit &&
             fabs(report.energy_ha - e_prev) <= 1e-9 && exact_closed_shell_energy(next, &e_exact, &abs_terms) &&
             fabs(report.energy_ha - e_exact) <= fmax(1e-11, 16.0 * DBL_EPSILON * abs_terms);
        if (!ok)
            fprintf(stderr, "FAIL: restart idempotence, run %d of run_scf on a converged state: max |dD| %.3e (limit %.1e), dE %.3e, "
                    "reported energy %.2e from that of its density, status %d, converged %d, stationary %d, gradient %.2e\n", k, dd,
                    limit, next ? fabs(report.energy_ha - e_prev) : INFINITY, next ? fabs(report.energy_ha - e_exact) : INFINITY,
                    (int)report.status, (int)report.converged, (int)report.stationary, report.orbital_gradient_max);
        else {
            printf("restart idempotence, run %d of run_scf on a converged state: max |dD| %.2e, dE %.2e Ha, energy %.1e Ha from that of its "
                   "density, gradient %.1e\n", k, dd, fabs(report.energy_ha - e_prev), fabs(report.energy_ha - e_exact),
                   report.orbital_gradient_max);
            e_prev = report.energy_ha;
        }
        aim_wfn_destroy(w);
        w = next;
    }
    aim_wfn_destroy(w);
    return ok ? 0 : 1;
}

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (test_restart_is_idempotent(ctx)) {
        aim_ctx_destroy(ctx);
        return 1;
    }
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
        if (test_seed_refinement(ctx, w_auto, e_auto, 1)) {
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
    if (test_stationary_excited_one_electron_seed_refused(ctx)) {
        aim_ctx_destroy(ctx);
        return 1;
    }
    if (test_stationary_unstable_seed_refused(ctx)) {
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
        int imported_seed_ok = li && !test_seed_refinement(ctx, li, report.energy_ha, 0);
        int spin_flip_ok = 0;
        if (li && li->no_spin) {
            int32_t open_orbital = -1;
            for (int32_t i = 0; i < li->n_no; ++i)
                if (fabs(li->no_occ[i] - 1.0) <= 1e-6) open_orbital = i;
            if (open_orbital >= 0) {
                const uint8_t saved_spin = li->no_spin[open_orbital];
                li->no_spin[open_orbital] = AIM_SPIN_BETA;
                aim_scf_solve_report beta_report = {0};
                aim_wfn *beta_refined = aim_wfn_run_scf(ctx, li, 0, &beta_report);
                spin_flip_ok = beta_refined && beta_report.status == AIM_OK && beta_report.stationary &&
                               beta_report.iterations == 0 && beta_refined->no_spin &&
                               beta_refined->no_spin[open_orbital] == AIM_SPIN_BETA &&
                               fabs(beta_report.energy_ha - e_li) < 1e-8 &&
                               occupied_spin_projector_defect(li, beta_refined) <=
                                   10.0 * AIM_NATIVE_SCF_DENSITY_TOL;
                if (!spin_flip_ok)
                    fprintf(stderr, "FAIL: beta-labelled ROHF seed did not preserve its spin-resolved occupied projectors (status %d): %s\n",
                            (int)beta_report.status, beta_report.detail);
                aim_wfn_destroy(beta_refined);
                li->no_spin[open_orbital] = saved_spin;
            }
        }
        int mixed_spin_refusal_ok = 0;
        if (li && li->no_spin && li->n_no == 2) {
            const double saved_occ[2] = {li->no_occ[0], li->no_occ[1]};
            const uint8_t saved_spin[2] = {li->no_spin[0], li->no_spin[1]};
            const double saved_nelec = li->nelec;
            li->no_occ[0] = 1.0;
            li->no_occ[1] = 1.0;
            li->no_spin[0] = AIM_SPIN_ALPHA;
            li->no_spin[1] = AIM_SPIN_BETA;
            li->nelec = 2.0;
            aim_scf_solve_report mixed_report = {0};
            aim_wfn *mixed_refined = aim_wfn_run_scf(ctx, li, 0, &mixed_report);
            mixed_spin_refusal_ok = !mixed_refined && mixed_report.status == AIM_ERR_UNSUPPORTED &&
                                    strstr(mixed_report.detail, "single high-spin open-shell block") != NULL;
            if (!mixed_spin_refusal_ok)
                fprintf(stderr, "FAIL: mixed-spin UHF-shaped seed was not refused at the ROHF boundary (status %d): %s\n",
                        (int)mixed_report.status, mixed_report.detail);
            aim_wfn_destroy(mixed_refined);
            memcpy(li->no_occ, saved_occ, sizeof(saved_occ));
            memcpy(li->no_spin, saved_spin, sizeof(saved_spin));
            li->nelec = saved_nelec;
        }
        int uhf_state_identity_refusal_ok = 0;
        if (li) {
            const int32_t saved_wfx_state = li->wfx_state;
            const int32_t saved_density_kind = li->wfx_density_kind;
            const aim_wfx_state_identity saved_identity = li->wfx_identity;
            li->wfx_state = 1;
            li->wfx_density_kind = AIM_WFX_CI_UNRELAXED;
            li->wfx_identity.identity_record_present = 1;
            li->wfx_identity.state_id = 17;
            aim_uhf_solve_report state_report = {0};
            aim_wfn *state_refined = aim_wfn_run_uhf(ctx, li, 2, 1, &state_report);
            uhf_state_identity_refusal_ok = !state_refined && state_report.scf.status == AIM_ERR_UNSUPPORTED &&
                strstr(state_report.scf.detail, "state-specific WFX seed") != NULL;
            if (!uhf_state_identity_refusal_ok)
                fprintf(stderr, "FAIL: UHF refuses to reuse a source WFX state identity (status %d): %s\n",
                        (int)state_report.scf.status, state_report.scf.detail);
            aim_wfn_destroy(state_refined);
            li->wfx_state = saved_wfx_state;
            li->wfx_density_kind = saved_density_kind;
            li->wfx_identity = saved_identity;
        }
        double li_energy_independent = NAN;
        const int li_energy_recomputed = li && recompute_uhf_energy(ctx, li, 2, 1,
                                                                      &li_energy_independent);
        aim_uhf_solve_report uhf_report = {0};
        aim_wfn *uhf = li ? aim_wfn_run_uhf(ctx, li, 2, 1, &uhf_report) : NULL;
        double uhf_energy_independent = NAN;
        const int uhf_energy_recomputed = uhf && recompute_uhf_energy(ctx, uhf, 2, 1,
                                                                       &uhf_energy_independent);
        const int uhf_rohf_seed_relaxation_ok = uhf && uhf_report.scf.status == AIM_OK &&
            uhf_report.scf.converged && uhf_report.scf.stationary &&
            uhf_report.scf.iterations > 0 &&
            uhf_report.n_alpha == 2 && uhf_report.n_beta == 1 &&
            uhf_report.alpha_orbital_gradient_max <= AIM_NATIVE_SCF_GRADIENT_TOL &&
            uhf_report.beta_orbital_gradient_max <= AIM_NATIVE_SCF_GRADIENT_TOL &&
            uhf_report.alpha_overlap_defect <= 1e-9 && uhf_report.beta_overlap_defect <= 1e-9 &&
            uhf_report.scf.stability_status != AIM_SCF_STABILITY_UNSTABLE &&
            li_energy_recomputed && fabs(li_energy_independent - e_li) < 1e-8 &&
            uhf_energy_recomputed && fabs(uhf_energy_independent - uhf_report.scf.energy_ha) < 1e-10 &&
            uhf_energy_independent <= li_energy_independent + 1e-8;
        if (!uhf_rohf_seed_relaxation_ok)
            fprintf(stderr, "FAIL: native UHF Li stationary solution/independent AO-energy audit "
                            "(status %d, converged/stationary %d/%d, iterations %d, spins %d/%d, "
                            "gradients %.3e/%.3e, metrics %.3e/%.3e, stability %d, "
                            "reported/independent UHF and reported/independent ROHF energies "
                            "%.15f/%.15f/%.15f/%.15f): %s\n",
                    (int)uhf_report.scf.status, uhf_report.scf.converged, uhf_report.scf.stationary,
                    (int)uhf_report.scf.iterations, (int)uhf_report.n_alpha, (int)uhf_report.n_beta,
                    uhf_report.alpha_orbital_gradient_max, uhf_report.beta_orbital_gradient_max,
                    uhf_report.alpha_overlap_defect, uhf_report.beta_overlap_defect,
                    (int)uhf_report.scf.stability_status, uhf_report.scf.energy_ha,
                    uhf_energy_independent, e_li, li_energy_independent, uhf_report.scf.detail);
        aim_uhf_solve_report reentry_report = {0};
        aim_wfn *reentry = uhf ? aim_wfn_run_uhf(ctx, uhf, 2, 1, &reentry_report) : NULL;
        double reentry_energy_independent = NAN;
        const int reentry_energy_recomputed = reentry && recompute_uhf_energy(ctx, reentry, 2, 1,
                                                                               &reentry_energy_independent);
        const double reentry_projector_defect = reentry ? occupied_spin_projector_defect(uhf, reentry) : INFINITY;
        const int uhf_root_reentry_ok = reentry && reentry_report.scf.status == AIM_OK &&
            reentry_report.scf.converged && reentry_report.scf.stationary &&
            reentry_report.scf.iterations == 0 && reentry_report.n_alpha == 2 && reentry_report.n_beta == 1 &&
            reentry_report.alpha_orbital_gradient_max <= AIM_NATIVE_SCF_GRADIENT_TOL &&
            reentry_report.beta_orbital_gradient_max <= AIM_NATIVE_SCF_GRADIENT_TOL &&
            reentry_report.alpha_overlap_defect <= 1e-9 && reentry_report.beta_overlap_defect <= 1e-9 &&
            reentry_report.scf.stability_status != AIM_SCF_STABILITY_UNSTABLE &&
            fabs(reentry_report.scf.energy_ha - uhf_report.scf.energy_ha) < 1e-8 &&
            reentry_energy_recomputed && fabs(reentry_energy_independent - reentry_report.scf.energy_ha) < 1e-10 &&
            reentry_projector_defect <= 10.0 * AIM_NATIVE_SCF_DENSITY_TOL;
        if (!uhf_root_reentry_ok)
            fprintf(stderr, "FAIL: stationary UHF re-entry preserves both occupied spin projectors "
                            "(status %d, converged/stationary %d/%d, iterations %d, "
                            "energy %.15f vs %.15f, independent %.15f, projector defect %.3e): %s\n",
                    (int)reentry_report.scf.status, reentry_report.scf.converged, reentry_report.scf.stationary,
                    (int)reentry_report.scf.iterations, reentry_report.scf.energy_ha,
                    uhf_report.scf.energy_ha, reentry_energy_independent, reentry_projector_defect,
                    reentry_report.scf.detail);
        aim_wfn_destroy(reentry);
        int uhf_spin_swap_ok = 0;
        if (li && li->no_spin && uhf) {
            int32_t open_orbital = -1;
            for (int32_t i = 0; i < li->n_no; ++i)
                if (fabs(li->no_occ[i] - 1.0) <= 1e-6) open_orbital = i;
            if (open_orbital >= 0) {
                const uint8_t saved_spin = li->no_spin[open_orbital];
                li->no_spin[open_orbital] = AIM_SPIN_BETA;
                aim_uhf_solve_report swapped_report = {0};
                aim_wfn *swapped = aim_wfn_run_uhf(ctx, li, 1, 2, &swapped_report);
                uhf_spin_swap_ok = swapped && swapped_report.scf.status == AIM_OK &&
                    swapped_report.scf.stationary && swapped_report.n_alpha == 1 && swapped_report.n_beta == 2 &&
                    fabs(swapped_report.scf.energy_ha - uhf_report.scf.energy_ha) < 1e-8;
                if (!uhf_spin_swap_ok)
                    fprintf(stderr, "FAIL: explicit UHF spin-swapped Li seed keeps equal zero-field energy (status %d): %s\n",
                            (int)swapped_report.scf.status, swapped_report.scf.detail);
                aim_wfn_destroy(swapped);
                li->no_spin[open_orbital] = saved_spin;
            }
        }
        int uhf_nonstationary_ok = 0;
        if (li && uhf && li->no_C) {
            const size_t ncoeff = (size_t)li->n_no * (size_t)li->nao;
            double *saved = (double *)malloc(ncoeff * sizeof(double));
            const size_t nn = (size_t)li->nao * (size_t)li->nao;
            double *S = (double *)calloc(nn, sizeof(double));
            double *T = (double *)calloc(nn, sizeof(double));
            double *V = (double *)calloc(nn, sizeof(double));
            double *virt = (double *)calloc((size_t)li->nao, sizeof(double));
            int32_t open_orbital = -1;
            if (saved) memcpy(saved, li->no_C, ncoeff * sizeof(double));
            for (int32_t i = 0; i < li->n_no; ++i)
                if (fabs(li->no_occ[i] - 1.0) <= 1e-6) open_orbital = i;
            int perturbed = 0;
            if (saved && S && T && V && virt && open_orbital >= 0 && aim_md_int1e(li, S, T, V) == AIM_OK) {
                for (int32_t basis = 0; basis < li->nao && !perturbed; ++basis) {
                    memset(virt, 0, (size_t)li->nao * sizeof(double));
                    virt[basis] = 1.0;
                    for (int32_t p = 0; p < li->n_no; ++p) {
                        if (li->no_occ[p] <= 0.0) continue;
                        double projection = 0.0;
                        for (int32_t mu = 0; mu < li->nao; ++mu)
                            for (int32_t nu = 0; nu < li->nao; ++nu)
                                projection += virt[mu] * S[(size_t)mu * (size_t)li->nao + (size_t)nu] *
                                    saved[(size_t)p * (size_t)li->nao + (size_t)nu];
                        for (int32_t mu = 0; mu < li->nao; ++mu)
                            virt[mu] -= projection * saved[(size_t)p * (size_t)li->nao + (size_t)mu];
                    }
                    double norm2 = 0.0;
                    for (int32_t mu = 0; mu < li->nao; ++mu)
                        for (int32_t nu = 0; nu < li->nao; ++nu)
                            norm2 += virt[mu] * S[(size_t)mu * (size_t)li->nao + (size_t)nu] * virt[nu];
                    if (norm2 > 1e-8) {
                        const double inv = 1.0 / sqrt(norm2), theta = 0.15;
                        for (int32_t mu = 0; mu < li->nao; ++mu)
                            li->no_C[(size_t)open_orbital * (size_t)li->nao + (size_t)mu] =
                                cos(theta) * saved[(size_t)open_orbital * (size_t)li->nao + (size_t)mu] +
                                sin(theta) * inv * virt[mu];
                        perturbed = 1;
                    }
                }
            }
            aim_uhf_solve_report near_report = {0};
            aim_wfn *near = perturbed ? aim_wfn_run_uhf(ctx, li, 2, 1, &near_report) : NULL;
            double near_energy_independent = NAN;
            const int near_energy_recomputed = near && recompute_uhf_energy(ctx, near, 2, 1,
                                                                             &near_energy_independent);
            uhf_nonstationary_ok = near && near_report.scf.status == AIM_OK && near_report.scf.stationary &&
                near_report.scf.converged && near_report.scf.iterations > 0 &&
                near_report.alpha_orbital_gradient_max <= AIM_NATIVE_SCF_GRADIENT_TOL &&
                near_report.beta_orbital_gradient_max <= AIM_NATIVE_SCF_GRADIENT_TOL &&
                near_report.alpha_overlap_defect <= 1e-9 && near_report.beta_overlap_defect <= 1e-9 &&
                near_report.scf.stability_status != AIM_SCF_STABILITY_UNSTABLE &&
                near_energy_recomputed && fabs(near_energy_independent - near_report.scf.energy_ha) < 1e-10 &&
                fabs(near_energy_independent - uhf_energy_independent) < 1e-7;
            if (!uhf_nonstationary_ok)
                fprintf(stderr, "FAIL: explicit UHF refines a nonstationary spin-block seed "
                                "(status %d, converged/stationary %d/%d, iterations %d, gradients %.3e/%.3e, "
                                "metrics %.3e/%.3e, stability %d, reported/independent/UHF energies %.15f/%.15f/%.15f): %s\n",
                        (int)near_report.scf.status, near_report.scf.converged, near_report.scf.stationary,
                        (int)near_report.scf.iterations, near_report.alpha_orbital_gradient_max,
                        near_report.beta_orbital_gradient_max, near_report.alpha_overlap_defect,
                        near_report.beta_overlap_defect, (int)near_report.scf.stability_status,
                        near_report.scf.energy_ha, near_energy_independent, uhf_energy_independent,
                        near_report.scf.detail);
            aim_wfn_destroy(near);
            if (saved) memcpy(li->no_C, saved, ncoeff * sizeof(double));
            free(saved); free(S); free(T); free(V); free(virt);
        }
        const double h3_z[3] = {1.0, 1.0, 1.0};
        const double h3_xyz[9] = {0.0, 0.0, 0.0, 1.25, 0.0, 0.0, 0.18, 1.13, 0.0};
        aim_uhf_solve_report h3_alpha_report = {0}, h3_beta_report = {0};
        double h3_alpha_energy = NAN, h3_beta_energy = NAN;
        aim_wfn *h3_alpha = aim_wfn_from_geometry_uhf(ctx, 3, h3_z, h3_xyz, 0, 3, 0,
                                                       &h3_alpha_energy, &h3_alpha_report);
        aim_wfn *h3_beta = aim_wfn_from_geometry_uhf(ctx, 3, h3_z, h3_xyz, 0, 0, 3,
                                                      &h3_beta_energy, &h3_beta_report);
        int32_t h3_alpha_singles = 0, h3_beta_singles = 0;
        int h3_spin_labels_ok = h3_alpha && h3_beta && h3_alpha->no_spin && h3_beta->no_spin;
        if (h3_spin_labels_ok) {
            for (int32_t i = 0; i < h3_alpha->n_no; ++i) {
                if (fabs(h3_alpha->no_occ[i] - 1.0) <= AIM_OCC_TOL) {
                    if (h3_alpha->no_spin[i] == AIM_SPIN_ALPHA) ++h3_alpha_singles;
                    else h3_spin_labels_ok = 0;
                }
            }
            for (int32_t i = 0; i < h3_beta->n_no; ++i) {
                if (fabs(h3_beta->no_occ[i] - 1.0) <= AIM_OCC_TOL) {
                    if (h3_beta->no_spin[i] == AIM_SPIN_BETA) ++h3_beta_singles;
                    else h3_spin_labels_ok = 0;
                }
            }
        }
        const int uhf_multiple_open_geometry_ok = h3_spin_labels_ok && h3_alpha_singles == 3 &&
            h3_beta_singles == 3 && h3_alpha_report.scf.status == AIM_OK && h3_beta_report.scf.status == AIM_OK &&
            h3_alpha_report.scf.converged && h3_beta_report.scf.converged &&
            h3_alpha_report.n_alpha == 3 && h3_alpha_report.n_beta == 0 &&
            h3_beta_report.n_alpha == 0 && h3_beta_report.n_beta == 3 &&
            isfinite(h3_alpha_energy) && isfinite(h3_beta_energy) &&
            fabs(h3_alpha_energy - h3_beta_energy) < 1e-8;
        if (!uhf_multiple_open_geometry_ok)
            fprintf(stderr, "FAIL: geometry UHF labels all three open orbitals in the requested spin sector "
                            "(alpha/beta statuses %d/%d, labels %d/%d): %s | %s\n",
                    (int)h3_alpha_report.scf.status, (int)h3_beta_report.scf.status,
                    h3_alpha_singles, h3_beta_singles,
                    h3_alpha_report.scf.detail, h3_beta_report.scf.detail);
        const double h2_stretch_z[2] = {1.0, 1.0};
        const double h2_stretch_xyz[6] = {0.0, 0.0, -2.0, 0.0, 0.0, 2.0};
        double h2_stretch_rhf_energy = NAN, h2_stretch_uhf_energy = NAN;
        aim_wfn *h2_stretch_rhf = aim_wfn_from_geometry(ctx, 2, h2_stretch_z, h2_stretch_xyz,
                                                        0, 1, &h2_stretch_rhf_energy);
        aim_uhf_solve_report h2_stretch_report = {0};
        aim_wfn *h2_stretch_uhf = aim_wfn_from_geometry_uhf(ctx, 2, h2_stretch_z, h2_stretch_xyz,
                                                             0, 1, 1, &h2_stretch_uhf_energy,
                                                             &h2_stretch_report);
        int32_t h2_alpha_orbital = -1, h2_beta_orbital = -1;
        if (h2_stretch_uhf && h2_stretch_uhf->no_spin)
            for (int32_t i = 0; i < h2_stretch_uhf->n_no; ++i) {
                if (fabs(h2_stretch_uhf->no_occ[i] - 1.0) > AIM_OCC_TOL) continue;
                if (h2_stretch_uhf->no_spin[i] == AIM_SPIN_ALPHA) h2_alpha_orbital = i;
                else if (h2_stretch_uhf->no_spin[i] == AIM_SPIN_BETA) h2_beta_orbital = i;
            }
        double h2_spin_projector_difference = 0.0;
        if (h2_alpha_orbital >= 0 && h2_beta_orbital >= 0) {
            const double *ca = h2_stretch_uhf->no_C + (size_t)h2_alpha_orbital * (size_t)h2_stretch_uhf->nao;
            const double *cb = h2_stretch_uhf->no_C + (size_t)h2_beta_orbital * (size_t)h2_stretch_uhf->nao;
            for (int32_t mu = 0; mu < h2_stretch_uhf->nao; ++mu)
                for (int32_t nu = 0; nu < h2_stretch_uhf->nao; ++nu)
                    h2_spin_projector_difference = fmax(h2_spin_projector_difference,
                        fabs(ca[mu] * ca[nu] - cb[mu] * cb[nu]));
        }
        const int uhf_stretched_h2_broken_ok = h2_stretch_rhf && h2_stretch_uhf &&
            h2_stretch_report.scf.status == AIM_OK && h2_stretch_report.scf.converged &&
            h2_stretch_report.scf.stationary &&
            h2_stretch_report.scf.stability_status == AIM_SCF_STABILITY_STABLE &&
            h2_stretch_report.alpha_orbital_gradient_max <= AIM_NATIVE_SCF_GRADIENT_TOL &&
            h2_stretch_report.beta_orbital_gradient_max <= AIM_NATIVE_SCF_GRADIENT_TOL &&
            h2_alpha_orbital >= 0 && h2_beta_orbital >= 0 && h2_spin_projector_difference > 1e-2 &&
            isfinite(h2_stretch_rhf_energy) && isfinite(h2_stretch_uhf_energy) &&
            h2_stretch_uhf_energy < h2_stretch_rhf_energy - 1e-5;
        if (!uhf_stretched_h2_broken_ok)
            fprintf(stderr, "FAIL: stretched H2 reaches a stable spin-broken UHF solution "
                            "(status %d, inertia %d, spin projector delta %.3e, RHF/UHF %.9f/%.9f): %s\n",
                    (int)h2_stretch_report.scf.status, (int)h2_stretch_report.scf.stability_status,
                    h2_spin_projector_difference, h2_stretch_rhf_energy, h2_stretch_uhf_energy,
                    h2_stretch_report.scf.detail);
        if (!normal_rohf_ok || !rohf_ok || !target_ok || !imported_seed_ok ||
            !spin_flip_ok || !mixed_spin_refusal_ok || !uhf_state_identity_refusal_ok || !uhf_rohf_seed_relaxation_ok ||
            !uhf_root_reentry_ok || !uhf_spin_swap_ok || !uhf_nonstationary_ok || !uhf_multiple_open_geometry_ok ||
            !uhf_stretched_h2_broken_ok) {
            fprintf(stderr, "FAIL: native UHF/ROHF gate aggregate (normal_newton=%d, rohf=%d, target=%d, "
                            "imported_seed=%d, spin_flip=%d, mixed_spin=%d, identity_refusal=%d, "
                            "rohf_seed_relaxation=%d, root_reentry=%d, spin_swap=%d, nonstationary=%d, multiple_open=%d, broken_H2=%d; "
                            "ROHF status %d converged/stationary %d/%d grad %.3e metric %.3e E %.15f ref %.15f): %s\n",
                    normal_rohf_ok, rohf_ok, target_ok, imported_seed_ok, spin_flip_ok, mixed_spin_refusal_ok,
                    uhf_state_identity_refusal_ok, uhf_rohf_seed_relaxation_ok, uhf_root_reentry_ok,
                    uhf_spin_swap_ok, uhf_nonstationary_ok,
                    uhf_multiple_open_geometry_ok, uhf_stretched_h2_broken_ok,
                    (int)report.status, report.converged, report.stationary, report.orbital_gradient_max,
                    report.overlap_defect, report.energy_ha, e_li, report.detail);
            aim_wfn_destroy(uhf);
            aim_wfn_destroy(h3_alpha);
            aim_wfn_destroy(h3_beta);
            aim_wfn_destroy(h2_stretch_rhf);
            aim_wfn_destroy(h2_stretch_uhf);
            aim_wfn_destroy(wrong_target);
            aim_wfn_destroy(refined);
            aim_wfn_destroy(li);
            aim_ctx_destroy(ctx);
            return 1;
        }
        aim_wfn_destroy(uhf);
        aim_wfn_destroy(h3_alpha);
        aim_wfn_destroy(h3_beta);
        aim_wfn_destroy(h2_stretch_rhf);
        aim_wfn_destroy(h2_stretch_uhf);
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
