/*
 * aim_fci.c — In-House Pure-C17 Slater-Determinant Full CI (with Barone EPR-II/
 *             EPR-III Steep-Core Basis Library), Multicomponent Tensor-Product
 *             NEO-FCI, & Stark Effect Closure Harness
 *
 * Pure ISO C17: zero VLAs, zero C99 _Complex, zero raw Fortran LAPACK symbols
 * (uses exclusively libaim Tier-1/2/3 aim_dsyev & McMurchie-Davidson integrals),
 * zero mutable global state, WASM-safe.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim_4c_internal.h"
#include "aim/fci.h"
#include "aim_fci_basis.h"

#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define AIM_FCI_PI       3.14159265358979323846

static int aim_fci_streq_ci(const char *a, const char *b)
{
    if (!a || !b) return 0;
    while (*a && *b) {
        if (tolower((unsigned char)*a) != tolower((unsigned char)*b)) return 0;
        ++a; ++b;
    }
    return (*a == '\0' && *b == '\0');
}

/* Convert ascending natural-orbital eigenpairs to the descending occupation
 * order stored in a wavefunction, then apply C_AO = U^T X^T as one GEMM. */
static int32_t aim_fci_no_to_ao(int32_t n, int32_t nao, const double *X,
                                const double *evals, double *U, double *occupations, double *C_ao)
{
    if (n <= 0 || nao <= 0 || !X || !evals || !U || !occupations || !C_ao) return AIM_ERR_ARG;
    for (int32_t i = 0; i < n; ++i) {
        double *row = U + (size_t)i * (size_t)n;
        for (int32_t j = 0; j < n / 2; ++j) {
            double value = row[j];
            row[j] = row[n - 1 - j];
            row[n - 1 - j] = value;
        }
    }
    for (int32_t k = 0; k < n; ++k) {
        double occupation = evals[n - 1 - k];
        occupations[k] = (occupation > 1e-13) ? occupation : 0.0;
    }
    return aim_dgemm(1, 1, n, nao, n, 1.0, U, X, 0.0, C_ao);
}

/* Transform the exact FCI one-particle density into the descending natural-orbital basis. */
static int32_t aim_fci_transform_rdm1(int32_t n, const double *U, const double *gamma,
                                      double *gamma_no)
{
    if (n <= 0 || !U || !gamma || !gamma_no) return AIM_ERR_ARG;
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            double value = 0.0;
            for (int32_t p = 0; p < n; ++p) {
                for (int32_t q = 0; q < n; ++q) {
                    value += U[(size_t)p * (size_t)n + (size_t)i] *
                             gamma[(size_t)p * (size_t)n + (size_t)q] *
                             U[(size_t)q * (size_t)n + (size_t)j];
                }
            }
            gamma_no[(size_t)i * (size_t)n + (size_t)j] = value;
        }
    }
    return AIM_OK;
}

/* Four successive exact one-index contractions avoid an O(n^8) pair-density transform. */
static int32_t aim_fci_transform_rdm2(int32_t n, const double *U, const double *gamma2,
                                      double *gamma2_no)
{
    if (n <= 0 || !U || !gamma2 || !gamma2_no) return AIM_ERR_ARG;
    size_t n_size = (size_t)n;
    if (n_size > SIZE_MAX / n_size) return AIM_ERR_RANGE;
    size_t n2 = n_size * n_size;
    if (n2 > SIZE_MAX / n2 || n2 * n2 > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    size_t n4 = n2 * n2;
    double *stage1 = (double *)malloc(n4 * sizeof(*stage1));
    double *stage2 = (double *)malloc(n4 * sizeof(*stage2));
    double *stage3 = (double *)malloc(n4 * sizeof(*stage3));
    if (!stage1 || !stage2 || !stage3) {
        free(stage1); free(stage2); free(stage3);
        return AIM_ERR_NOMEM;
    }
    for (int32_t i = 0; i < n; ++i)
        for (int32_t q = 0; q < n; ++q)
            for (int32_t r = 0; r < n; ++r)
                for (int32_t s = 0; s < n; ++s) {
                    double value = 0.0;
                    for (int32_t p = 0; p < n; ++p)
                        value += U[(size_t)p * n_size + (size_t)i] *
                                 gamma2[((size_t)p * n_size + (size_t)q) * n2 +
                                        (size_t)r * n_size + (size_t)s];
                    stage1[((size_t)i * n_size + (size_t)q) * n2 +
                           (size_t)r * n_size + (size_t)s] = value;
                }
    for (int32_t i = 0; i < n; ++i)
        for (int32_t j = 0; j < n; ++j)
            for (int32_t r = 0; r < n; ++r)
                for (int32_t s = 0; s < n; ++s) {
                    double value = 0.0;
                    for (int32_t q = 0; q < n; ++q)
                        value += U[(size_t)q * n_size + (size_t)j] *
                                 stage1[((size_t)i * n_size + (size_t)q) * n2 +
                                        (size_t)r * n_size + (size_t)s];
                    stage2[((size_t)i * n_size + (size_t)j) * n2 +
                           (size_t)r * n_size + (size_t)s] = value;
                }
    for (int32_t i = 0; i < n; ++i)
        for (int32_t j = 0; j < n; ++j)
            for (int32_t k = 0; k < n; ++k)
                for (int32_t s = 0; s < n; ++s) {
                    double value = 0.0;
                    for (int32_t r = 0; r < n; ++r)
                        value += U[(size_t)r * n_size + (size_t)k] *
                                 stage2[((size_t)i * n_size + (size_t)j) * n2 +
                                        (size_t)r * n_size + (size_t)s];
                    stage3[((size_t)i * n_size + (size_t)j) * n2 +
                           (size_t)k * n_size + (size_t)s] = value;
                }
    for (int32_t i = 0; i < n; ++i)
        for (int32_t j = 0; j < n; ++j)
            for (int32_t k = 0; k < n; ++k)
                for (int32_t l = 0; l < n; ++l) {
                    double value = 0.0;
                    for (int32_t s = 0; s < n; ++s)
                        value += U[(size_t)s * n_size + (size_t)l] *
                                 stage3[((size_t)i * n_size + (size_t)j) * n2 +
                                        (size_t)k * n_size + (size_t)s];
                    gamma2_no[((size_t)i * n_size + (size_t)j) * n2 +
                              (size_t)k * n_size + (size_t)l] = value;
                }
    free(stage1); free(stage2); free(stage3);
    return AIM_OK;
}

/* Store the exact full-state FCI pair density in the same natural-orbital basis as the WFX payload. */
static int32_t aim_fci_attach_rdm_archive(aim_wfn *wfn, int32_t root, int32_t n_mo,
                                          int32_t n_alpha, int32_t n_beta,
                                          double energy, double e_one, double e_two, double e_core,
                                          const double *no_U, const double *gamma_mo,
                                          const double *g2_chemist)
{
    static const char primitive_basis_id[] = "AIM_FCI_WFX_PRIMITIVES";
    static const char orbital_basis_id[] = "AIM_FCI_NATURAL_ORBITALS";
    static const char electron_species[] = "electron";
    static const char density_kind[] = "CI_UNRELAXED";
    static const char source_order[] = "chemist_spin_summed_spatial_pqrs.v1";
    static const uint64_t source_axis_permutation[4] = {0u, 2u, 1u, 3u};
    const char *const species1[2] = {electron_species, electron_species};
    const char *const species2[4] = {electron_species, electron_species, electron_species, electron_species};
    const char *const spin1[2] = {NULL, NULL};
    const char *const spin2[4] = {NULL, NULL, NULL, NULL};
    const char *const basis1[2] = {orbital_basis_id, orbital_basis_id};
    const char *const basis2[4] = {orbital_basis_id, orbital_basis_id, orbital_basis_id, orbital_basis_id};
    const char *const species_leg1[1] = {electron_species};
    const char *const species_leg2[2] = {electron_species, electron_species};
    uint64_t dimensions1[2] = {0u, 0u};
    uint64_t dimensions2[4] = {0u, 0u, 0u, 0u};
    int32_t *primitive_center = NULL, *primitive_type = NULL, *primitive_lxyz = NULL;
    double *primitive_exponent = NULL, *mo_primitive = NULL;
    double *gamma_no = NULL, *g2_no_chemist = NULL, *g2_no_canonical = NULL, *map_coefficients = NULL;
    aim_rdm_archive *archive = NULL;
    int32_t n_primitive = 0, status = AIM_OK, max_spin = 0, multiplicity = 0;
    size_t n = 0u, n2 = 0u, n4 = 0u, n_raw = 0u;
    double trace1 = 0.0, trace2 = 0.0, spin_projection = 0.0;
    char state_label[96] = {0}, spin_sector[96] = {0}, energy_label[256] = {0};
    aim_rdm_state state = {0};
    aim_rdm_basis_root primitive_root = {0};
    aim_rdm_basis_map orbital_map = {0};
    aim_rdm_record record1 = {0}, record2 = {0};
    aim_rdm_coverage coverage1 = {0}, coverage2 = {0};
    aim_rdm_wfx_link primary = {0};
    if (!wfn || root < 0 || n_mo <= 0 || !no_U || !gamma_mo || !g2_chemist || wfn->rdm_archive)
        return AIM_ERR_ARG;
    n = (size_t)n_mo;
    if (n > SIZE_MAX / n || n * n > SIZE_MAX / (n * n) || n * n * n * n > SIZE_MAX / sizeof(double))
        return AIM_ERR_RANGE;
    n2 = n * n;
    n4 = n2 * n2;
    n_primitive = aim_unfold_raw_primitives_ex(wfn, &primitive_center, &primitive_type,
                                               &primitive_lxyz, &primitive_exponent,
                                               &mo_primitive, NULL);
    if (n_primitive <= 0) { status = (n_primitive < 0) ? n_primitive : AIM_ERR_RANGE; goto done; }
    n_raw = (size_t)n_primitive;
    if (n_raw > SIZE_MAX / n || n_raw * n > SIZE_MAX / sizeof(double)) { status = AIM_ERR_RANGE; goto done; }
    gamma_no = (double *)malloc(n2 * sizeof(*gamma_no));
    g2_no_chemist = (double *)malloc(n4 * sizeof(*g2_no_chemist));
    g2_no_canonical = (double *)malloc(n4 * sizeof(*g2_no_canonical));
    map_coefficients = (double *)malloc(n_raw * n * sizeof(*map_coefficients));
    if (!gamma_no || !g2_no_chemist || !g2_no_canonical || !map_coefficients) {
        status = AIM_ERR_NOMEM;
        goto done;
    }
    status = aim_fci_transform_rdm1(n_mo, no_U, gamma_mo, gamma_no);
    if (status == AIM_OK) status = aim_fci_transform_rdm2(n_mo, no_U, g2_chemist, g2_no_chemist);
    if (status != AIM_OK) goto done;

    for (int32_t p = 0; p < n_mo; ++p) {
        trace1 += gamma_no[(size_t)p * n + (size_t)p];
        for (int32_t r = 0; r < n_mo; ++r)
            trace2 += g2_no_chemist[((size_t)p * n + (size_t)p) * n2 + (size_t)r * n + (size_t)r];
        for (int32_t q = 0; q < n_mo; ++q) {
            double contraction = 0.0;
            for (int32_t r = 0; r < n_mo; ++r)
                contraction += g2_no_chemist[((size_t)p * n + (size_t)q) * n2 +
                                             (size_t)r * n + (size_t)r];
            const double expected = (double)(n_alpha + n_beta - 1) *
                                    gamma_no[(size_t)p * n + (size_t)q];
            if (!(fabs(contraction - expected) <= 1e-8 * fmax(1.0, fabs(expected)))) {
                status = AIM_ERR_CONVERGE;
                goto done;
            }
        }
    }
    if (!(fabs(trace1 - (double)(n_alpha + n_beta)) <= 1e-8) ||
        !(fabs(trace2 - (double)(n_alpha + n_beta) * (double)(n_alpha + n_beta - 1)) <=
          1e-8 * fmax(1.0, (double)(n_alpha + n_beta) * (double)(n_alpha + n_beta - 1)))) {
        status = AIM_ERR_CONVERGE;
        goto done;
    }
    for (int32_t p = 0; p < n_mo; ++p)
        for (int32_t r = 0; r < n_mo; ++r)
            for (int32_t q = 0; q < n_mo; ++q)
                for (int32_t s = 0; s < n_mo; ++s) {
                    size_t canonical = ((size_t)p * n + (size_t)r) * n2 + (size_t)q * n + (size_t)s;
                    size_t chemist = ((size_t)p * n + (size_t)q) * n2 + (size_t)r * n + (size_t)s;
                    g2_no_canonical[canonical] = g2_no_chemist[chemist];
                }
    for (size_t prim = 0u; prim < n_raw; ++prim)
        for (size_t mo = 0u; mo < n; ++mo)
            map_coefficients[prim * n + mo] = mo_primitive[mo * n_raw + prim];

    for (size_t axis = 0u; axis < 2u; ++axis) dimensions1[axis] = (uint64_t)n_mo;
    for (size_t axis = 0u; axis < 4u; ++axis) dimensions2[axis] = (uint64_t)n_mo;
    status = aim_rdm_archive_create(&archive);
    if (status != AIM_OK) goto done;
    max_spin = (n_alpha == 0 || n_beta == 0);
    multiplicity = (n_alpha > n_beta ? n_alpha - n_beta : n_beta - n_alpha) + 1;
    spin_projection = 0.5 * (double)(n_alpha - n_beta);
    (void)snprintf(state_label, sizeof(state_label), "native real FCI root %d", (int)root);
    (void)snprintf(spin_sector, sizeof(spin_sector), "Nalpha=%d Nbeta=%d Ms=%+.1f%s",
                   (int)n_alpha, (int)n_beta, spin_projection, max_spin ? " maximum-spin" : " fixed-Ms");
    (void)snprintf(energy_label, sizeof(energy_label),
                   "exact full-state pair density; E1=%.17g Ha; E2=%.17g Ha; Ecore=%.17g Ha; "
                   "|Econtract-EFCI|=%.17g Ha; contraction sum_r P2[p,q,r,r]=(N-1)P1[p,q] verified",
                   e_one, e_two, e_core, fabs(e_one + e_two + e_core - energy));
    state = (aim_rdm_state){
        .state_id = (int64_t)root, .producer = "aim", .method = "native_real_FCI",
        .has_native_root = 1, .native_root = root, .root_index_base = 0, .root_resolved = 1,
        .spin_sector = spin_sector, .has_multiplicity = max_spin, .multiplicity = max_spin ? multiplicity : 0,
        .has_spin_projection = 1, .spin_projection = spin_projection, .label = state_label,
        .has_energy = 1, .energy = energy, .solved = 1, .converged = 1, .selected = 1
    };
    status = aim_rdm_archive_add_state(archive, &state);
    primitive_root = (aim_rdm_basis_root){primitive_basis_id, (uint64_t)n_primitive};
    orbital_map = (aim_rdm_basis_map){
        .basis_id = orbital_basis_id, .parent_basis_id = primitive_basis_id, .state_id = root,
        .n_parent_functions = (uint64_t)n_primitive, .n_functions = (uint64_t)n_mo,
        .coefficients_real = map_coefficients
    };
    if (status == AIM_OK) status = aim_rdm_archive_add_basis_root(archive, &primitive_root);
    if (status == AIM_OK) status = aim_rdm_archive_add_basis_map(archive, &orbital_map);
    if (status == AIM_OK) status = aim_rdm_archive_set_wfx_orbital_basis_id(archive, orbital_basis_id);
    record1 = (aim_rdm_record){
        .record_id = 1, .bra_state_id = root, .ket_state_id = root, .rank = 1u, .n_axes = 2u,
        .species_by_axis = species1, .basis_by_axis = basis1, .spin_component_by_axis = spin1,
        .dimensions = dimensions1, .value_count = n2, .real_values = gamma_no,
        .density_kind = density_kind, .normalization = "particle_number", .basis_scope = "full",
        .representation = "real_spin_summed_spatial", .index_convention = AIM_RDM_INDEX_CANONICAL_V1,
        .metric_convention = AIM_RDM_METRIC_ORTHONORMAL_DELTA, .label = "exact native FCI spin-summed spatial 1-RDM",
        .has_trace = 1, .trace_real = trace1, .trace_tolerance = 1e-8,
        .has_expected_trace = 1, .expected_trace_real = (double)(n_alpha + n_beta), .trace_verified = 1
    };
    record2 = (aim_rdm_record){
        .record_id = 2, .bra_state_id = root, .ket_state_id = root, .rank = 2u, .n_axes = 4u,
        .species_by_axis = species2, .basis_by_axis = basis2, .spin_component_by_axis = spin2,
        .dimensions = dimensions2, .value_count = n4, .real_values = g2_no_canonical,
        .density_kind = density_kind, .normalization = "particle_number", .basis_scope = "full",
        .representation = "real_spin_summed_spatial", .index_convention = AIM_RDM_INDEX_CANONICAL_V1,
        .source_index_convention = source_order, .source_axis_permutation = source_axis_permutation,
        .metric_convention = AIM_RDM_METRIC_ORTHONORMAL_DELTA, .label = energy_label,
        .has_trace = 1, .trace_real = trace2, .trace_tolerance = 1e-8,
        .has_expected_trace = 1,
        .expected_trace_real = (double)(n_alpha + n_beta) * (double)(n_alpha + n_beta - 1),
        .trace_verified = 1
    };
    if (status == AIM_OK) status = aim_rdm_archive_add_record(archive, &record1);
    if (status == AIM_OK) status = aim_rdm_archive_add_record(archive, &record2);
    coverage1 = (aim_rdm_coverage){root, 1u, 1u, species_leg1, density_kind,
                                   AIM_RDM_COVERAGE_AVAILABLE, NULL};
    coverage2 = (aim_rdm_coverage){root, 2u, 2u, species_leg2, density_kind,
                                   AIM_RDM_COVERAGE_AVAILABLE, NULL};
    if (status == AIM_OK) status = aim_rdm_archive_add_coverage(archive, &coverage1);
    if (status == AIM_OK) status = aim_rdm_archive_add_coverage(archive, &coverage2);
    primary = (aim_rdm_wfx_link){root, -1, 1u, 1, "PRIMARY_ORBITALS", "PRIMARY_ORBITALS"};
    if (status == AIM_OK) status = aim_rdm_archive_add_wfx_link(archive, &primary);
    if (status == AIM_OK) {
        wfn->rdm_archive = archive;
        archive = NULL;
    }
done:
    free(primitive_center); free(primitive_type); free(primitive_lxyz); free(primitive_exponent);
    free(mo_primitive); free(gamma_no); free(g2_no_chemist); free(g2_no_canonical);
    free(map_coefficients); aim_rdm_archive_destroy(archive);
    return status;
}

/* Transform all four AO indices through Level-3 operations. The three large
 * contractions are grouped by a common AO index so a provider with grouped
 * GEMM can schedule each independent panel together. */
static int32_t aim_fci_transform_eri_4idx(int32_t nao, int32_t nmo, const double *X,
                                          const double *eri_ao, double *eri_mo)
{
    if (nao <= 0 || nmo <= 0 || !X || !eri_ao || !eri_mo) return AIM_ERR_ARG;
    size_t n = (size_t)nao, m = (size_t)nmo;
    if (n > SIZE_MAX / n || n * n > SIZE_MAX / n) return AIM_ERR_RANGE;
    size_t n2 = n * n, n3 = n2 * n;
    if (m > SIZE_MAX / m) return AIM_ERR_RANGE;
    size_t m2 = m * m;
    if (n3 > SIZE_MAX / m || n2 > SIZE_MAX / m2 || n > SIZE_MAX / m / m2 ||
        n3 * m > SIZE_MAX / sizeof(double) || n2 * m2 > SIZE_MAX / sizeof(double) ||
        n * m * m2 > SIZE_MAX / sizeof(double) || n > SIZE_MAX / sizeof(double *)) return AIM_ERR_RANGE;
    if (m2 > INT32_MAX) return AIM_ERR_RANGE;

    double *b1 = (double *)malloc(n3 * m * sizeof(double));
    double *b2 = (double *)malloc(n2 * m2 * sizeof(double));
    double *b3 = (double *)malloc(n * m * m2 * sizeof(double));
    const double **a_batch = (const double **)malloc(n * sizeof(*a_batch));
    const double **b_batch = (const double **)malloc(n * sizeof(*b_batch));
    double **c_batch = (double **)malloc(n * sizeof(*c_batch));
    if (!b1 || !b2 || !b3 || !a_batch || !b_batch || !c_batch) {
        free(b1); free(b2); free(b3); free(a_batch); free(b_batch); free(c_batch);
        return AIM_ERR_NOMEM;
    }

    int32_t rc = AIM_OK;
    for (int32_t mu = 0; mu < nao && rc == AIM_OK; ++mu) {
        for (int32_t nu = 0; nu < nao; ++nu) {
            a_batch[nu] = eri_ao + (size_t)mu * n3 + (size_t)nu * n2;
            b_batch[nu] = X;
            c_batch[nu] = b1 + ((size_t)mu * n2 + (size_t)nu * n) * m;
        }
        rc = aim_dgemm_batch(0, 0, nao, nmo, nao, nao, 1.0, a_batch, b_batch, 0.0, c_batch);
    }
    for (int32_t mu = 0; mu < nao && rc == AIM_OK; ++mu) {
        for (int32_t nu = 0; nu < nao; ++nu) {
            a_batch[nu] = X;
            b_batch[nu] = b1 + ((size_t)mu * n2 + (size_t)nu * n) * m;
            c_batch[nu] = b2 + ((size_t)mu * n + (size_t)nu) * m2;
        }
        rc = aim_dgemm_batch(1, 0, nmo, nmo, nao, nao, 1.0, a_batch, b_batch, 0.0, c_batch);
    }
    if (rc == AIM_OK) {
        for (int32_t mu = 0; mu < nao; ++mu) {
            a_batch[mu] = X;
            b_batch[mu] = b2 + (size_t)mu * n * m2;
            c_batch[mu] = b3 + (size_t)mu * m * m2;
        }
        rc = aim_dgemm_batch(1, 0, nmo, (int32_t)m2, nao, nao, 1.0, a_batch, b_batch, 0.0, c_batch);
    }
    for (int32_t q = 0; q < nmo && rc == AIM_OK; ++q) {
        for (int32_t mu = 0; mu < nao; ++mu)
            memcpy(b2 + (size_t)mu * m2, b3 + ((size_t)mu * m + (size_t)q) * m2, m2 * sizeof(double));
        rc = aim_dgemm(1, 0, nmo, (int32_t)m2, nao, 1.0, X, b2, 0.0,
                       eri_mo + (size_t)q * m * m2);
    }
    if (rc == AIM_OK) {
        /* Stage four wrote q,p,rs; restore the public p,q,rs ordering. */
        for (size_t rs = 0; rs < m2; ++rs) {
            for (int32_t p = 0; p < nmo; ++p)
                for (int32_t q = 0; q < nmo; ++q)
                    b2[(size_t)p * m + (size_t)q] = eri_mo[((size_t)q * m + (size_t)p) * m2 + rs];
            for (int32_t p = 0; p < nmo; ++p)
                for (int32_t q = 0; q < nmo; ++q)
                    eri_mo[((size_t)p * m + (size_t)q) * m2 + rs] = b2[(size_t)p * m + (size_t)q];
        }
    }
    free(b1); free(b2); free(b3); free(a_batch); free(b_batch); free(c_batch);
    return rc;
}

static int aim_fci_popcount64(uint64_t x)
{
    int c = 0;
    while (x) {
        x &= (x - 1ULL);
        ++c;
    }
    return c;
}

static int aim_fci_ctz64(uint64_t x)
{
    int n = 0;
    if (!x) return 64;
    while ((x & 1ULL) == 0ULL) {
        x >>= 1;
        ++n;
    }
    return n;
}

static void aim_fci_gen_strings(int n_orb, int n_occ, int max_str, uint64_t *out, int *n_out)
{
    if (n_occ == 0) {
        if (max_str > 0) out[0] = 0ULL;
        *n_out = 1;
        return;
    }
    if (n_occ > n_orb || n_occ < 0 || n_orb > 62) {
        *n_out = 0;
        return;
    }
    uint64_t limit = (1ULL << n_orb);
    uint64_t cur = (1ULL << n_occ) - 1ULL;
    int cnt = 0;
    while (cur < limit && cnt < max_str) {
        out[cnt++] = cur;
        uint64_t t = cur | (cur - 1ULL);
        uint64_t ctz = (uint64_t)aim_fci_ctz64(cur);
        uint64_t low = t + 1ULL;
        uint64_t high = (~t & (0ULL - (~t))) - 1ULL;
        uint64_t next = low | (high >> (ctz + 1ULL));
        if (next <= cur || next >= limit) break;
        if (cnt == max_str) { *n_out = -1; return; }
        cur = next;
    }
    *n_out = cnt;
}

static int aim_fci_phase_before(uint64_t str, int orb)
{
    uint64_t mask = (orb > 0) ? ((1ULL << orb) - 1ULL) : 0ULL;
    return (aim_fci_popcount64(str & mask) & 1) ? -1 : 1;
}

static int aim_fci_diff1_phase(uint64_t sa, uint64_t sb, int *p_out, int *q_out)
{
    uint64_t x = sa ^ sb;
    if (aim_fci_popcount64(x) != 2) return 0;
    uint64_t rem = sa & x;
    uint64_t add = sb & x;
    if (aim_fci_popcount64(rem) != 1 || aim_fci_popcount64(add) != 1) return 0;
    int p = aim_fci_ctz64(rem);
    int q = aim_fci_ctz64(add);
    int ph = aim_fci_phase_before(sa, p);
    uint64_t mid = sa & ~(1ULL << p);
    ph *= aim_fci_phase_before(mid, q);
    *p_out = p;
    *q_out = q;
    return ph;
}

static int aim_fci_diff2_phase(uint64_t sa, uint64_t sb, int *p_out, int *r_out, int *q_out, int *s_out)
{
    uint64_t x = sa ^ sb;
    if (aim_fci_popcount64(x) != 4) return 0;
    uint64_t rem = sa & x;
    uint64_t add = sb & x;
    if (aim_fci_popcount64(rem) != 2 || aim_fci_popcount64(add) != 2) return 0;
    int p = aim_fci_ctz64(rem);
    int r = aim_fci_ctz64(rem & ~(1ULL << p));
    int q = aim_fci_ctz64(add);
    int s = aim_fci_ctz64(add & ~(1ULL << q));
    int ph = aim_fci_phase_before(sa, p);
    uint64_t t1 = sa & ~(1ULL << p);
    ph *= aim_fci_phase_before(t1, r);
    uint64_t t2 = t1 & ~(1ULL << r);
    /* a_q^dagger a_s^dagger a_r a_p acts on the ket from right to left. */
    ph *= aim_fci_phase_before(t2, s);
    uint64_t t3 = t2 | (1ULL << s);
    ph *= aim_fci_phase_before(t3, q);
    *p_out = p; *r_out = r; *q_out = q; *s_out = s;
    return ph;
}

typedef struct aim_fci_shell_list {
    int32_t  n_sh;
    int32_t  nao;
    int32_t *sh_a;
    int32_t *sh_l;
    int32_t *sh_n;
    double  *exps;
    double  *cfs;
    int32_t  ip;
    int32_t  cap_sh;
    int32_t  cap_p;
    int32_t  status;
} aim_fci_shell_list;

static int32_t aim_run_qrel_neo_fci_internal(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *Z,
    const double *masses,
    const double *xyz,
    const aim_fci_config *cfg,
    const aim_wfn *e_seed,
    const aim_fci_shell_list *e_sl,
    const double *X_e,
    int32_t n_mo_e,
    const double *d_mo_e,
    aim_fci_result *out);

/* One electron, classical nuclei, four-component no-pair Dirac problem in the restricted-kinetic-balance spinor span of
 * the electronic basis (defined with the other relativistic code below). */
static int32_t aim_run_clamped_dirac_internal(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *Z,
    const double *masses,
    const double *xyz,
    const aim_fci_config *cfg,
    aim_wfn *seed,
    const double *X_e,
    int32_t n_mo_e,
    const double *T_ao,
    double E_core,
    double V_nn,
    const double d_nuc[3],
    aim_fci_result *out);

/* One electron, classical nuclei, a uniform magnetic field, nonrelativistic: London orbitals (defined with the relativistic
 * code below, which shares the radial and Hermitian helpers). */
static int32_t aim_run_london_nr_internal(
    aim_ctx *ctx, int32_t n_atoms, const double *Z, const double *xyz, const aim_fci_config *cfg, aim_wfn *seed,
    double E_core, double V_nn, const double d_nuc[3], aim_fci_result *out);

/* The spinor state that a clamped Dirac run keeps for aim_fci_write_state_wfx. The amplitudes of root r are those of the
 * four Dirac components (large alpha, large beta, small alpha, small beta) on the unnormalised Cartesian primitives
 * `terms` (weight 1; the normalisation is in the amplitudes, as in the four-component WFX), the state being the
 * spinor of that root and its time-reversed partner. */
struct aim_fci_state4c {
    int32_t n_atoms, n_raw, n_roots;
    double c_au;                 /* speed of light the state was solved with */
    double net_charge;
    double e_field[3], gauge_origin[3];
    double *atomic_Z;            /* [n_atoms] */
    double *atom_xyz;            /* [3 n_atoms], bohr */
    double *nuclear_zeta;        /* [n_atoms] Gaussian nuclear exponents (bohr^-2); 0 = point nucleus */
    int32_t gaussian_nuclei;     /* 1 when at least one nuclear zeta is nonzero */
    aim_prim_term *terms;        /* [n_raw] */
    double *psi_re, *psi_im;     /* [n_roots][n_raw][4] */
    double *energy_ha;           /* [n_roots] total energy of each root (rest energy removed, nuclear repulsion in) */
};

static void aim_fci_state4c_free(aim_fci_state4c *s)
{
    if (!s) return;
    free(s->atomic_Z);
    free(s->atom_xyz);
    free(s->nuclear_zeta);
    free(s->terms);
    free(s->psi_re);
    free(s->psi_im);
    free(s->energy_ha);
    free(s);
}

static int aim_fci_sl_init(aim_fci_shell_list *sl, int32_t cap_sh, int32_t cap_p)
{
    memset(sl, 0, sizeof(*sl));
    sl->sh_a = (int32_t *)calloc((size_t)cap_sh, sizeof(int32_t));
    sl->sh_l = (int32_t *)calloc((size_t)cap_sh, sizeof(int32_t));
    sl->sh_n = (int32_t *)calloc((size_t)cap_sh, sizeof(int32_t));
    sl->exps = (double *)calloc((size_t)cap_p, sizeof(double));
    sl->cfs  = (double *)calloc((size_t)cap_p, sizeof(double));
    if (!sl->sh_a || !sl->sh_l || !sl->sh_n || !sl->exps || !sl->cfs) {
        free(sl->sh_a); free(sl->sh_l); free(sl->sh_n); free(sl->exps); free(sl->cfs);
        memset(sl, 0, sizeof(*sl));
        return 0;
    }
    sl->cap_sh = cap_sh;
    sl->cap_p = cap_p;
    return 1;
}

static void aim_fci_sl_free(aim_fci_shell_list *sl)
{
    free(sl->sh_a); free(sl->sh_l); free(sl->sh_n); free(sl->exps); free(sl->cfs);
    memset(sl, 0, sizeof(*sl));
}

static void aim_fci_sl_add(aim_fci_shell_list *sl, int32_t atom, int32_t l, int32_t np, const double *e, const double *c)
{
    if (sl->status != AIM_OK) return;
    if (sl->n_sh >= sl->cap_sh || np > sl->cap_p - sl->ip || sl->nao > INT32_MAX - (2*l+1)) {
        sl->status = AIM_ERR_RANGE;
        return;
    }
    sl->sh_a[sl->n_sh] = atom;
    sl->sh_l[sl->n_sh] = l;
    sl->sh_n[sl->n_sh] = np;
    for (int32_t k = 0; k < np; ++k) {
        sl->exps[sl->ip] = e[k];
        sl->cfs[sl->ip] = c ? c[k] : 1.0;
        ++sl->ip;
    }
    ++sl->n_sh;
    sl->nao += 2 * l + 1;
}

static int aim_fci_basis_is_dyall_v2z(const char *name)
{
    return name && (aim_fci_streq_ci(name, "dyall-v2z") || aim_fci_streq_ci(name, "dyall.v2z"));
}

/* Dense four-index integral paths retain the pre-Dyall element domain until
 * they have bounded or factorized storage. A one-electron ordinary FCI path
 * does not build an ERI tensor and can still use high-Z Dyall bases. */
static int32_t aim_fci_dense_pair_basis_check(int32_t n_atoms, const double *Z, const char *name,
                                               int32_t needs_dense_pair_tensor)
{
    if (!needs_dense_pair_tensor || !aim_fci_basis_is_dyall_v2z(name)) return AIM_OK;
    for (int32_t atom = 0; atom < n_atoms; ++atom) {
        if (Z[atom] > 10.0) return AIM_ERR_UNSUPPORTED;
    }
    return AIM_OK;
}

/* Bound known AIM-owned dense numeric work arrays before large allocations.
 * This excludes allocator overhead, basis/wavefunction object metadata, and
 * private scratch owned by BLAS/LAPACK or integral backends. */
#define AIM_FCI_DENSE_WORKSPACE_MAX_BYTES ((size_t)512u * 1024u * 1024u)

static int32_t aim_fci_size_mul_checked(size_t a, size_t b, size_t *out)
{
    if (!out || (a != 0u && b > SIZE_MAX / a)) return AIM_ERR_RANGE;
    *out = a * b;
    return AIM_OK;
}

static int32_t aim_fci_size_add_checked(size_t a, size_t b, size_t *out)
{
    if (!out || b > SIZE_MAX - a) return AIM_ERR_RANGE;
    *out = a + b;
    return AIM_OK;
}

static int32_t aim_fci_workspace_add_product(size_t *count, size_t a, size_t b, size_t factor)
{
    size_t term = 0u;
    if (!count || aim_fci_size_mul_checked(a, b, &term) != AIM_OK ||
        aim_fci_size_mul_checked(term, factor, &term) != AIM_OK ||
        aim_fci_size_add_checked(*count, term, count) != AIM_OK) return AIM_ERR_RANGE;
    return AIM_OK;
}

static int32_t aim_fci_workspace_add_bytes(size_t *bytes, size_t count, size_t element_size)
{
    size_t term = 0u;
    if (!bytes || aim_fci_size_mul_checked(count, element_size, &term) != AIM_OK ||
        aim_fci_size_add_checked(*bytes, term, bytes) != AIM_OK) return AIM_ERR_RANGE;
    return AIM_OK;
}

static int32_t aim_fci_workspace_check(size_t double_count, size_t extra_bytes)
{
    size_t bytes = 0u;
    if (aim_fci_size_mul_checked(double_count, sizeof(double), &bytes) != AIM_OK ||
        aim_fci_size_add_checked(bytes, extra_bytes, &bytes) != AIM_OK) return AIM_ERR_RANGE;
    return bytes <= AIM_FCI_DENSE_WORKSPACE_MAX_BYTES ? AIM_OK : AIM_ERR_RANGE;
}

/* nao is the full AO rank and nmo is the metric-retained rank. For an FCI
 * transform, bound both four-index tensors, all three contraction panels,
 * pointer batches, and AO/MO one-body plus overlap work arrays. Passing nmo=0
 * covers callers that only retain one dense AO ERI tensor. */
static int32_t aim_fci_dense_eri_workspace_check(int32_t nao, int32_t nmo)
{
    if (nao <= 0 || nmo < 0 || nmo > nao) return AIM_ERR_ARG;
    const size_t n = (size_t)nao;
    const size_t m = (size_t)nmo;
    size_t n2 = 0u, n3 = 0u, n4 = 0u;
    size_t count = 0u, term = 0u;
    if (aim_fci_size_mul_checked(n, n, &n2) != AIM_OK ||
        aim_fci_size_mul_checked(n2, n, &n3) != AIM_OK ||
        aim_fci_size_mul_checked(n2, n2, &n4) != AIM_OK ||
        aim_fci_size_mul_checked(7u, n2, &term) != AIM_OK ||
        aim_fci_size_add_checked(n4, term, &count) != AIM_OK) return AIM_ERR_RANGE;

    size_t pointer_bytes = 0u;
    if (nmo > 0) {
        size_t m2 = 0u, m3 = 0u, m4 = 0u;
        size_t nm = 0u, n3m = 0u, n2m2 = 0u, nm3 = 0u;
        if (aim_fci_size_mul_checked(m, m, &m2) != AIM_OK ||
            aim_fci_size_mul_checked(m2, m, &m3) != AIM_OK ||
            aim_fci_size_mul_checked(m2, m2, &m4) != AIM_OK ||
            aim_fci_size_mul_checked(n, m, &nm) != AIM_OK ||
            aim_fci_size_mul_checked(n3, m, &n3m) != AIM_OK ||
            aim_fci_size_mul_checked(n2, m2, &n2m2) != AIM_OK ||
            aim_fci_size_mul_checked(n, m3, &nm3) != AIM_OK ||
            aim_fci_size_mul_checked(5u, m2, &term) != AIM_OK ||
            aim_fci_size_add_checked(count, m4, &count) != AIM_OK ||
            aim_fci_size_add_checked(count, n3m, &count) != AIM_OK ||
            aim_fci_size_add_checked(count, n2m2, &count) != AIM_OK ||
            aim_fci_size_add_checked(count, nm3, &count) != AIM_OK ||
            aim_fci_size_add_checked(count, nm, &count) != AIM_OK ||
            aim_fci_size_add_checked(count, term, &count) != AIM_OK ||
            aim_fci_size_mul_checked(3u, n, &term) != AIM_OK ||
            aim_fci_size_mul_checked(term, sizeof(double *), &pointer_bytes) != AIM_OK) return AIM_ERR_RANGE;
    }
    size_t bytes = 0u;
    if (aim_fci_size_mul_checked(count, sizeof(double), &bytes) != AIM_OK ||
        aim_fci_size_add_checked(bytes, pointer_bytes, &bytes) != AIM_OK) return AIM_ERR_RANGE;
    return bytes <= AIM_FCI_DENSE_WORKSPACE_MAX_BYTES ? AIM_OK : AIM_ERR_RANGE;
}

/* NEO-HF keeps the combined AO ERIs and one-body matrices while one 8*n_s^2+n_s
 * sector workspace is live for each species. Count all those arrays before
 * creating the combined wavefunction or allocating the dense tensors. */
static int32_t aim_fci_dense_neo_hf_workspace_check(int32_t n_atoms, int32_t n,
                                                     int32_t n_e, int32_t n_quantum,
                                                     const int32_t *offsets)
{
    if (n_atoms <= 0 || n <= 0 || n_e <= 0 || n_e > n ||
        n_quantum < 1 || n_quantum > 2 || !offsets) return AIM_ERR_ARG;
    size_t n2 = 0u, count = 0u;
    if (aim_fci_size_mul_checked((size_t)n, (size_t)n, &n2) != AIM_OK ||
        aim_fci_workspace_add_product(&count, n2, n2, 1u) != AIM_OK ||
        aim_fci_workspace_add_product(&count, n2, 1u, 3u) != AIM_OK ||
        aim_fci_workspace_add_product(&count, (size_t)n, 1u, 1u) != AIM_OK ||
        aim_fci_workspace_add_product(&count, (size_t)n_atoms, 1u, 1u) != AIM_OK)
        return AIM_ERR_RANGE;

    if (aim_fci_workspace_add_product(&count, (size_t)n_e, (size_t)n_e, 8u) != AIM_OK ||
        aim_fci_workspace_add_product(&count, (size_t)n_e, 1u, 1u) != AIM_OK)
        return AIM_ERR_RANGE;
    for (int32_t iq = 0; iq < n_quantum; ++iq) {
        int32_t first = offsets[iq + 1], end = offsets[iq + 2];
        if (first < 0 || end <= first || end > n) return AIM_ERR_ARG;
        size_t nq = (size_t)(end - first);
        if (aim_fci_workspace_add_product(&count, nq, nq, 8u) != AIM_OK ||
            aim_fci_workspace_add_product(&count, nq, 1u, 1u) != AIM_OK) return AIM_ERR_RANGE;
    }
    return aim_fci_workspace_check(count, 0u);
}

/* This lower bound is available before the combined NEO ERI is formed. It
 * includes the AO/MO buffers already owned by aim_run_fci_with_rspt and the
 * combined NEO one-body and ERI arrays, so the first dense tensor is not
 * allocated until this unavoidable peak fits. */
static int32_t aim_fci_dense_neo_fci_base_workspace_check(int32_t n_total, int32_t n_e,
                                                           int32_t n_mo_e, const int32_t q_nao[2],
                                                           int32_t n_quantum)
{
    if (n_total <= 0 || n_e <= 0 || n_mo_e <= 0 || n_mo_e > n_e || !q_nao ||
        n_quantum < 1 || n_quantum > 2) return AIM_ERR_ARG;
    size_t ne = (size_t)n_e, nm = (size_t)n_mo_e, nt = (size_t)n_total;
    size_t e2 = 0u, m2 = 0u, t2 = 0u, count = 0u;
    if (aim_fci_size_mul_checked(ne, ne, &e2) != AIM_OK ||
        aim_fci_size_mul_checked(nm, nm, &m2) != AIM_OK ||
        aim_fci_size_mul_checked(nt, nt, &t2) != AIM_OK ||
        aim_fci_workspace_add_product(&count, e2, 1u, 6u) != AIM_OK ||
        aim_fci_workspace_add_product(&count, ne, nm, 1u) != AIM_OK ||
        aim_fci_workspace_add_product(&count, m2, 1u, 5u) != AIM_OK ||
        aim_fci_workspace_add_product(&count, t2, 1u, 6u) != AIM_OK ||
        aim_fci_workspace_add_product(&count, t2, t2, 1u) != AIM_OK) return AIM_ERR_RANGE;
    for (int32_t iq = 0; iq < n_quantum; ++iq) {
        if (q_nao[iq] <= 0) return AIM_ERR_ARG;
        size_t qn = (size_t)q_nao[iq];
        if (aim_fci_workspace_add_product(&count, qn, qn, 8u) != AIM_OK ||
            aim_fci_workspace_add_product(&count, qn, 1u, 1u) != AIM_OK) return AIM_ERR_RANGE;
    }
    return aim_fci_workspace_check(count, 0u);
}

/* Bound the complete known NEO-FCI dense-array peak once the exact retained
 * nuclear ranks are available. Include the public FCI caller's live AO/MO
 * matrices, combined AO tensors, NEO subspaces, cross-species tensors, dense
 * CI H/U, and the later ground-state/RSPT work arrays. Returned WFN/MC-state
 * objects and backend-private scratch are outside this workspace contract. */
static int32_t aim_fci_dense_neo_fci_workspace_check(
    int32_t n_total, int32_t n_e, int32_t n_mo_e, const int32_t q_nao[2],
    const int32_t k_q[2], int32_t n_quantum, int32_t requested_roots,
    int include_rspt, int32_t *dim_out)
{
    if (n_total <= 0 || n_e <= 0 || n_mo_e <= 0 || n_mo_e > n_e || !q_nao || !k_q ||
        n_quantum < 1 || n_quantum > 2 || !dim_out || q_nao[0] <= 0 ||
        k_q[0] <= 0 || k_q[0] > q_nao[0] ||
        (n_quantum == 2 && (q_nao[1] <= 0 || k_q[1] <= 0 || k_q[1] > q_nao[1])))
        return AIM_ERR_ARG;

    const size_t ne = (size_t)n_e, nm = (size_t)n_mo_e, nt = (size_t)n_total;
    const size_t k0 = (size_t)k_q[0], k1 = (n_quantum == 2) ? (size_t)k_q[1] : 1u;
    size_t dim = 0u, tmp = 0u;
    if (aim_fci_size_mul_checked(nm, k0, &tmp) != AIM_OK ||
        aim_fci_size_mul_checked(tmp, k1, &dim) != AIM_OK || dim == 0u || dim > 1600u)
        return AIM_ERR_RANGE;

    size_t e2 = 0u, m2 = 0u, t2 = 0u, k02 = 0u, k12 = 0u;
    if (aim_fci_size_mul_checked(ne, ne, &e2) != AIM_OK ||
        aim_fci_size_mul_checked(nm, nm, &m2) != AIM_OK ||
        aim_fci_size_mul_checked(nt, nt, &t2) != AIM_OK ||
        aim_fci_size_mul_checked(k0, k0, &k02) != AIM_OK ||
        aim_fci_size_mul_checked(k1, k1, &k12) != AIM_OK) return AIM_ERR_RANGE;

    size_t count = 0u;
    /* Caller-retained FCI matrices: S/T/V/D3, X, T/h/d. */
    if (aim_fci_workspace_add_product(&count, e2, 1u, 6u) != AIM_OK ||
        aim_fci_workspace_add_product(&count, ne, nm, 1u) != AIM_OK ||
        aim_fci_workspace_add_product(&count, m2, 1u, 5u) != AIM_OK ||
        /* Combined AO S/T/V/D3 and dense ERIs. */
        aim_fci_workspace_add_product(&count, t2, 1u, 6u) != AIM_OK ||
        aim_fci_workspace_add_product(&count, t2, t2, 1u) != AIM_OK)
        return AIM_ERR_RANGE;

    /* The NEO one-body subspaces are allocated at AO-square capacity. Include
     * their overlap diagonalization scratch as well as retained X/h/T/d. */
    for (int32_t iq = 0; iq < n_quantum; ++iq) {
        size_t qn = (size_t)q_nao[iq];
        if (aim_fci_workspace_add_product(&count, qn, qn, 8u) != AIM_OK ||
            aim_fci_workspace_add_product(&count, qn, 1u, 1u) != AIM_OK) return AIM_ERR_RANGE;
    }

    /* One-body conversion scratch, cross-species ERIs and the dense CI solve. */
    if (aim_fci_workspace_add_product(&count, m2, 1u, 1u) != AIM_OK ||
        aim_fci_workspace_add_product(&count, e2, 1u, 2u) != AIM_OK ||
        aim_fci_workspace_add_product(&count, ne, nm, 1u) != AIM_OK ||
        aim_fci_workspace_add_product(&count, m2, k02, 1u) != AIM_OK ||
        (n_quantum == 2 &&
         (aim_fci_workspace_add_product(&count, m2, k12, 1u) != AIM_OK ||
          aim_fci_workspace_add_product(&count, k02, k12, 1u) != AIM_OK)) ||
        aim_fci_workspace_add_product(&count, dim, dim, 2u) != AIM_OK ||
        aim_fci_workspace_add_product(&count, dim, 1u, 1u) != AIM_OK)
        return AIM_ERR_RANGE;

    /* Ground-state one-RDM, natural-orbital conversion and all-state SOS. */
    if (aim_fci_workspace_add_product(&count, m2, 1u, 2u) != AIM_OK ||
        aim_fci_workspace_add_product(&count, k02, 1u, 1u) != AIM_OK ||
        (n_quantum == 2 && aim_fci_workspace_add_product(&count, k12, 1u, 1u) != AIM_OK) ||
        aim_fci_workspace_add_product(&count, nm, 1u, 2u) != AIM_OK ||
        aim_fci_workspace_add_product(&count, ne, nm, 1u) != AIM_OK ||
        aim_fci_workspace_add_product(&count, dim, 1u, 5u) != AIM_OK) return AIM_ERR_RANGE;
    if (include_rspt &&
        (aim_fci_workspace_add_product(&count, e2, 1u, 5u) != AIM_OK ||
         aim_fci_workspace_add_product(&count, dim, 1u, 8u) != AIM_OK)) return AIM_ERR_RANGE;

    int32_t roots = requested_roots;
    if (roots <= 0 || roots > AIM_FCI_MAX_ROOTS) roots = 1;
    if ((size_t)roots > dim) roots = (int32_t)dim;
    size_t extra_bytes = 0u;
    if (aim_fci_workspace_add_bytes(&extra_bytes, (size_t)roots,
                                    sizeof(double) + sizeof(aim_wfn *)) != AIM_OK ||
        aim_fci_workspace_check(count, extra_bytes) != AIM_OK) return AIM_ERR_RANGE;

    *dim_out = (int32_t)dim;
    return AIM_OK;
}

static const aim_fci_basis_range *aim_fci_basis_find(const char *name, double z)
{
    if (!name || !*name) name = "cc-pvdz";
    if (aim_fci_basis_is_dyall_v2z(name)) {
        if (!(z >= 1.0 && z <= 118.0) || z != floor(z)) return NULL;
        const aim_fci_basis_range *range = &aim_fci_dyall_v2z_ranges[(int)z];
        return range->count ? range : NULL;
    }
    if (!(z >= 1.0 && z <= 10.0) || z != floor(z)) return NULL;
    if (aim_fci_streq_ci(name, "6-31g(d,p)")) name = "6-31g**";
    for (size_t i = 0; i < sizeof(aim_fci_bases) / sizeof(aim_fci_bases[0]); ++i) {
        if (aim_fci_streq_ci(name, aim_fci_bases[i].name)) {
            const aim_fci_basis_range *range = &aim_fci_bases[i].element[(int)z];
            return range->count ? range : NULL;
        }
    }
    return NULL;
}

static const aim_fci_basis_shell *aim_fci_basis_shells_for(const char *name)
{
    if (aim_fci_basis_is_dyall_v2z(name)) return aim_fci_dyall_v2z_shells;
    return aim_fci_shells;
}

static int32_t aim_fci_basis_sizes(int32_t n_atoms, const double *Z, const char *basis_name,
                                   int32_t *n_shells_out, int32_t *n_primitives_out)
{
    if (n_atoms < 1 || !Z || !n_shells_out || !n_primitives_out) return AIM_ERR_ARG;
    int64_t n_shells = 0, n_primitives = 0;
    const aim_fci_basis_shell *shells = aim_fci_basis_shells_for(basis_name);
    for (int32_t atom = 0; atom < n_atoms; ++atom) {
        const aim_fci_basis_range *range = aim_fci_basis_find(basis_name, Z[atom]);
        if (!range) return AIM_ERR_UNSUPPORTED;
        for (int32_t i = 0; i < range->count; ++i) {
            const aim_fci_basis_shell *shell = &shells[(size_t)range->first + (size_t)i];
            if (shell->np == 0) return AIM_ERR_RANGE;
            n_primitives += (int64_t)shell->np;
        }
        n_shells += (int64_t)range->count;
        if (n_shells > INT32_MAX || n_primitives > INT32_MAX) return AIM_ERR_RANGE;
    }
    if (n_shells <= 0 || n_primitives <= 0) return AIM_ERR_UNSUPPORTED;
    *n_shells_out = (int32_t)n_shells;
    *n_primitives_out = (int32_t)n_primitives;
    return AIM_OK;
}

/* The named-basis entry with the target as a plain integer: the public entry below passes the two public targets, the internal
 * average-of-configuration reference (aim_wfn_from_geometry_basis_average) passes AIM_SCF_TARGET_AVERAGE_INTERNAL. */
static aim_wfn *aim_geometry_named_basis_impl(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *Z,
    const double *xyz,
    int32_t net_charge,
    int32_t multiplicity,
    int32_t target,
    const char *basis_name,
    const double electric_field_xyz[3],
    double *scf_energy_out)
{
    if (n_atoms < 1 || n_atoms > AIM_MAX_SQUARE / 7 || !Z || !xyz || !basis_name || !*basis_name ||
        (target != AIM_SCF_TARGET_LOWEST && target != AIM_SCF_TARGET_FULL_GROUP && target != AIM_SCF_TARGET_AVERAGE_INTERNAL) ||
        (electric_field_xyz && !aim_all_finite(electric_field_xyz, 3))) {
        aim_error_detail_set("named-basis geometry HF requires a supported SCF target, geometry and explicit basis name");
        return NULL;
    }

    int64_t n_shells64 = 0, n_primitives64 = 0, nao64 = 0;
    const aim_fci_basis_shell *shells = aim_fci_basis_shells_for(basis_name);
    for (int32_t a = 0; a < n_atoms; ++a) {
        const aim_fci_basis_range *range = aim_fci_basis_find(basis_name, Z[a]);
        if (!range) {
            aim_error_detail_set("named Gaussian basis '%s' has no embedded element record for atom %d (Z=%.8g)",
                                 basis_name, (int)a + 1, Z[a]);
            return NULL;
        }
        n_shells64 += range->count;
        for (int32_t i = 0; i < range->count; ++i) {
            const aim_fci_basis_shell *shell = &shells[range->first + (size_t)i];
            n_primitives64 += shell->np;
            nao64 += 2 * (int64_t)shell->l + 1;
        }
        if (n_shells64 > AIM_MAX_SQUARE || n_primitives64 > AIM_MAX_SQUARE || nao64 > AIM_MAX_SQUARE) {
            aim_error_detail_set("named Gaussian basis '%s' exceeds the native analytic HF basis limit", basis_name);
            return NULL;
        }
    }
    if (n_shells64 < 1 || n_primitives64 < 1 || n_shells64 > INT32_MAX || n_primitives64 > INT32_MAX) {
        aim_error_detail_set("named Gaussian basis '%s' has unsupported dimensions", basis_name);
        return NULL;
    }

    const int32_t n_shells = (int32_t)n_shells64;
    const int32_t n_primitives = (int32_t)n_primitives64;
    int32_t *center = (int32_t *)calloc((size_t)n_shells, sizeof(*center));
    int32_t *angular = (int32_t *)calloc((size_t)n_shells, sizeof(*angular));
    int32_t *cart = (int32_t *)calloc((size_t)n_shells, sizeof(*cart));
    int32_t *group = (int32_t *)calloc((size_t)n_shells, sizeof(*group));
    int32_t *normalized = (int32_t *)calloc((size_t)n_shells, sizeof(*normalized));
    int32_t *offsets = (int32_t *)calloc((size_t)n_shells + 1u, sizeof(*offsets));
    double *exponents = (double *)calloc((size_t)n_primitives, sizeof(*exponents));
    double *coefficients = (double *)calloc((size_t)n_primitives, sizeof(*coefficients));
    if (!center || !angular || !cart || !group || !normalized || !offsets || !exponents || !coefficients) {
        free(center); free(angular); free(cart); free(group); free(normalized); free(offsets);
        free(exponents); free(coefficients);
        aim_error_detail_set("could not allocate named Gaussian basis '%s'", basis_name);
        return NULL;
    }

    int32_t shell_index = 0, primitive_index = 0;
    shells = aim_fci_basis_shells_for(basis_name);
    for (int32_t a = 0; a < n_atoms; ++a) {
        const aim_fci_basis_range *range = aim_fci_basis_find(basis_name, Z[a]);
        for (int32_t i = 0; i < range->count; ++i) {
            const aim_fci_basis_shell *shell = &shells[range->first + (size_t)i];
            center[shell_index] = a;
            angular[shell_index] = (int32_t)shell->l;
            cart[shell_index] = 0;
            group[shell_index] = shell_index;
            normalized[shell_index] = 1;
            offsets[shell_index] = primitive_index;
            for (int32_t p = 0; p < (int32_t)shell->np; ++p) {
                exponents[primitive_index] = shell->exp[p];
                coefficients[primitive_index] = shell->coef[p];
                ++primitive_index;
            }
            ++shell_index;
        }
    }
    offsets[n_shells] = n_primitives;
    const aim_wfn_basis_shells basis = {
        n_shells, n_primitives, center, angular, cart, group, normalized, offsets, exponents, coefficients
    };
    aim_wfn *result = aim_wfn_from_geometry_shells_target_impl(
        ctx, n_atoms, Z, xyz, net_charge, multiplicity, target, &basis, electric_field_xyz, scf_energy_out);
    free(center); free(angular); free(cart); free(group); free(normalized); free(offsets);
    free(exponents); free(coefficients);
    return result;
}

aim_wfn *aim_wfn_from_geometry_basis_target_field(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *Z,
    const double *xyz,
    int32_t net_charge,
    int32_t multiplicity,
    aim_scf_state_target target,
    const char *basis_name,
    const double electric_field_xyz[3],
    double *scf_energy_out)
{
    if (target != AIM_SCF_TARGET_LOWEST && target != AIM_SCF_TARGET_FULL_GROUP) {
        aim_error_detail_set("named-basis geometry HF requires a supported SCF target, geometry and explicit basis name");
        return NULL;
    }
    return aim_geometry_named_basis_impl(ctx, n_atoms, Z, xyz, net_charge, multiplicity, (int32_t)target, basis_name,
                                         electric_field_xyz, scf_energy_out);
}

aim_wfn *aim_wfn_from_geometry_basis_average(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *Z,
    const double *xyz,
    int32_t net_charge,
    const char *basis_name,
    double *scf_energy_out)
{
    return aim_geometry_named_basis_impl(ctx, n_atoms, Z, xyz, net_charge, 1, AIM_SCF_TARGET_AVERAGE_INTERNAL, basis_name,
                                         NULL, scf_energy_out);
}

aim_wfn *aim_wfn_from_geometry_basis_field(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *Z,
    const double *xyz,
    int32_t net_charge,
    int32_t multiplicity,
    const char *basis_name,
    const double electric_field_xyz[3],
    double *scf_energy_out)
{
    return aim_wfn_from_geometry_basis_target_field(
        ctx, n_atoms, Z, xyz, net_charge, multiplicity,
        AIM_SCF_TARGET_LOWEST, basis_name, electric_field_xyz, scf_energy_out);
}

aim_wfn *aim_wfn_from_geometry_basis_target(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *Z,
    const double *xyz,
    int32_t net_charge,
    int32_t multiplicity,
    aim_scf_state_target target,
    const char *basis_name,
    double *scf_energy_out)
{
    return aim_wfn_from_geometry_basis_target_field(
        ctx, n_atoms, Z, xyz, net_charge, multiplicity,
        target, basis_name, NULL, scf_energy_out);
}

aim_wfn *aim_wfn_from_geometry_basis(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *Z,
    const double *xyz,
    int32_t net_charge,
    int32_t multiplicity,
    const char *basis_name,
    double *scf_energy_out)
{
    return aim_wfn_from_geometry_basis_field(
        ctx, n_atoms, Z, xyz, net_charge, multiplicity, basis_name, NULL, scf_energy_out);
}

static int32_t aim_fci_add_electronic_shells(aim_fci_shell_list *sl, int32_t n_atoms,
                                              const double *Z, const char *basis_name)
{
    const aim_fci_basis_shell *shells = aim_fci_basis_shells_for(basis_name);
    for (int32_t a = 0; a < n_atoms; ++a) {
        const aim_fci_basis_range *range = aim_fci_basis_find(basis_name, Z[a]);
        if (!range) return AIM_ERR_UNSUPPORTED;
        for (int32_t i = 0; i < range->count; ++i) {
            const aim_fci_basis_shell *shell = &shells[range->first + i];
            aim_fci_sl_add(sl, a, shell->l, shell->np, shell->exp, shell->coef);
        }
    }

    return sl->status;
}

static int aim_fci_neo_basis_ok(const char *name)
{
    return !name || !*name || aim_fci_streq_ci(name, "prot-sp") ||
           aim_fci_streq_ci(name, "prot-sp-iso") || aim_fci_streq_ci(name, "prot-pb4-d") ||
           aim_fci_streq_ci(name, "nakai-3-sp") || aim_fci_streq_ci(name, "nakai-3-s");
}

/* Retain the complete linear combination of Cartesian primitives defining
 * each input AO, including its normalization and any floating centers. */
static aim_wfn *aim_fci_copy_basis(const aim_wfn *basis, const double *Z, const double *xyz,
                                   int32_t n_orb, const double *occ, const double *C)
{
    aim_wfn *w = calloc(1, sizeof(*w));
    if (!w) return NULL;
    int32_t n = basis->nao, nat = basis->n_atoms, nt = basis->ao_term_off[n];
    w->nao = n; w->n_atoms = nat; w->n_no = n_orb; w->cart = basis->cart; w->c_light = AIM_C_AU;
    w->atomic_Z = malloc((size_t)nat * sizeof(*w->atomic_Z));
    w->atom_xyz = malloc((size_t)3*nat * sizeof(*w->atom_xyz));
    w->ao_term_off = malloc(((size_t)n+1) * sizeof(*w->ao_term_off));
    w->terms = malloc((size_t)nt * sizeof(*w->terms));
    w->no_occ = malloc((size_t)n_orb * sizeof(*w->no_occ));
    w->no_C = calloc((size_t)n_orb*n, sizeof(*w->no_C));
    w->dm1_ao = calloc((size_t)n*n, sizeof(*w->dm1_ao));
    if (!w->atomic_Z || !w->atom_xyz || !w->ao_term_off || !w->terms || !w->no_occ || !w->no_C || !w->dm1_ao)
        goto fail;
    memcpy(w->atomic_Z,Z,(size_t)nat*sizeof(*Z));
    memcpy(w->atom_xyz,xyz,(size_t)3*nat*sizeof(*xyz));
    memcpy(w->ao_term_off,basis->ao_term_off,((size_t)n+1)*sizeof(*w->ao_term_off));
    memcpy(w->terms,basis->terms,(size_t)nt*sizeof(*w->terms));
    /* Move atom-centered functions with the corresponding atom. */
    for (int32_t t = 0; t < nt; ++t)
        for (int32_t a = 0; a < nat; ++a) {
            const double *old = basis->atom_xyz+3*a;
            double *ctr = w->terms[t].center;
            if (ctr[0] == old[0] && ctr[1] == old[1] && ctr[2] == old[2]) {
                memcpy(ctr, xyz+3*a, 3*sizeof(*xyz));
                break;
            }
        }
    if (basis->n_basis_shells > 0) {
        aim_wfn_basis_shells shell_view;
        int32_t src = aim_wfn_get_basis_shells(basis, &shell_view);
        if (src != AIM_OK || aim_wfn_set_basis_shells(w, &shell_view) != AIM_OK) goto fail;
    }
    memcpy(w->no_occ,occ,(size_t)n_orb*sizeof(*occ));
    if (C) memcpy(w->no_C,C,(size_t)n_orb*n*sizeof(*C));
    else w->no_C[0] = 1.0;
    if ((size_t)n_orb > SIZE_MAX / (size_t)n / sizeof(double))
        goto fail;
    double *weighted = calloc((size_t)n_orb * (size_t)n, sizeof(*weighted));
    if (!weighted)
        goto fail;
    for (int32_t k = 0; k < n_orb; ++k) {
        w->nelec += occ[k];
        int32_t rc = aim_dcopy(n, w->no_C + (size_t)k * (size_t)n,
                               weighted + (size_t)k * (size_t)n);
        if (rc == AIM_OK) rc = aim_dscal(n, occ[k], weighted + (size_t)k * (size_t)n);
        if (rc != AIM_OK) {
            free(weighted);
            goto fail;
        }
    }
    int32_t rc = aim_dgemm(1, 0, n, n, n_orb, 1.0, w->no_C, weighted, 0.0, w->dm1_ao);
    free(weighted);
    if (rc != AIM_OK) goto fail;
    rc = fabs(w->nelec-1.0) < 1e-12 ? aim_wfn_set_1e_exact_cumulant(w) : aim_wfn_rebuild_hermite(w);
    if (rc == AIM_OK) {
        (void)aim_wfn_build_jet_plan(w);
        return w;
    }
fail:
    aim_wfn_destroy(w);
    return NULL;
}

static aim_wfn *aim_fci_build_basis_shells(
    int32_t n_atoms,
    const double *Z,
    const double *xyz,
    const char *basis_name,
    const aim_wfn *tmpl_opt,
    aim_fci_shell_list *sl_out)
{
    if (tmpl_opt) {
        const double occ = 1.0;
        memset(sl_out, 0, sizeof(*sl_out));
        return aim_fci_copy_basis(tmpl_opt, Z, xyz, 1, &occ, NULL);
    }
    memset(sl_out, 0, sizeof(*sl_out));
    int32_t n_shells = 0, n_primitives = 0;
    if (aim_fci_basis_sizes(n_atoms, Z, basis_name, &n_shells, &n_primitives) != AIM_OK ||
        !aim_fci_sl_init(sl_out, n_shells, n_primitives)) return NULL;
    aim_fci_shell_list *sl = sl_out;

    if (aim_fci_add_electronic_shells(sl, n_atoms, Z, basis_name) != AIM_OK) {
        aim_fci_sl_free(sl);
        return NULL;
    }
    const double occ = 1.0;
    double *coeff = calloc((size_t)sl->nao, sizeof(*coeff));
    if (!coeff) { aim_fci_sl_free(sl); return NULL; }
    coeff[0] = 1.0;
    aim_wfn *w = aim_wfn_create_gto(
        n_atoms, Z, xyz, sl->n_sh, sl->sh_a, sl->sh_l, sl->sh_n, sl->exps, sl->cfs,
        0, 1, 1, &occ, coeff);
    free(coeff);
    if (!w) aim_fci_sl_free(sl);
    return w;
}

AIM_INTERNAL int32_t aim_fci_atomic_basis(int32_t z, const char *name, aim_wfn **out)
{
    if (!out || !name || !*name) return AIM_ERR_ARG;
    if (!aim_fci_basis_find(name, z)) return AIM_ERR_UNSUPPORTED;
    const double charge = z, origin[3] = {0};
    aim_fci_shell_list shells = {0};
    aim_wfn *basis = aim_fci_build_basis_shells(1, &charge, origin, name, NULL, &shells);
    if (!basis) return AIM_ERR_NOMEM;
    aim_fci_sl_free(&shells);
    *out = basis;
    return AIM_OK;
}

static void aim_fci_add_neo_shells(aim_fci_shell_list *sl, int32_t atom, const char *neo_basis, double mass_me)
{
    if (aim_fci_streq_ci(neo_basis, "prot-pb4-d")) {
        static const double s4[4] = {31.997, 16.010, 8.734, 1.957};
        static const double p3[3] = {24.028, 13.795, 9.438};
        static const double d2[2] = {19.016, 10.524};
        for (int k = 0; k < 4; ++k) aim_fci_sl_add(sl, atom, 0, 1, &s4[k], NULL);
        for (int k = 0; k < 3; ++k) aim_fci_sl_add(sl, atom, 1, 1, &p3[k], NULL);
        for (int k = 0; k < 2; ++k) aim_fci_sl_add(sl, atom, 2, 1, &d2[k], NULL);
    } else if (aim_fci_streq_ci(neo_basis, "nakai-3-sp") || aim_fci_streq_ci(neo_basis, "nakai-3-s")) {
        static const double s_h[3] = {4.21590000, 13.33200000, 42.15900000};
        static const double s_d[3] = {8.42532000, 26.64350000, 84.25320000};
        double tmp[3];
        const double *ex = s_h;
        if (fabs(mass_me - AIM_M_DEUTERON_AU) < 200.0) {
            ex = s_d;
        } else if (mass_me > 0.0 && fabs(mass_me - AIM_M_PROTON_AU) > 50.0) {
            double ratio = mass_me / AIM_M_PROTON_AU;
            for (int k = 0; k < 3; ++k) tmp[k] = s_h[k] * ratio;
            ex = tmp;
        }
        for (int k = 0; k < 3; ++k) aim_fci_sl_add(sl, atom, 0, 1, &ex[k], NULL);
        if (aim_fci_streq_ci(neo_basis, "nakai-3-sp")) {
            for (int k = 0; k < 3; ++k) aim_fci_sl_add(sl, atom, 1, 1, &ex[k], NULL);
        }
    } else {
        double scale = (aim_fci_streq_ci(neo_basis, "prot-sp-iso") && mass_me > 0.0)
                     ? (mass_me / AIM_M_PROTON_AU) : 1.0;
        double e = 4.0 * scale;
        aim_fci_sl_add(sl, atom, 0, 1, &e, NULL);
        aim_fci_sl_add(sl, atom, 1, 1, &e, NULL);
    }
}

/* One distinguishable quantum proton and a spin-restricted electronic determinant.
 * Each Fock matrix is the derivative of the same lab-frame Coulomb energy. */
typedef struct aim_neo_rhf_sector {
    int32_t n, rank, occupied;
    double occupation;
    double *storage, *h, *f, *p, *next, *x, *tmp, *ortho, *u, *ev;
} aim_neo_rhf_sector;

static int32_t aim_neo_rhf_sector_init(aim_neo_rhf_sector *s, int32_t n, int32_t occupied,
                                       double occupation, const double *overlap, int32_t stride, int32_t offset)
{
    size_t n2 = (size_t)n*n;
    s->storage = calloc(8*n2 + (size_t)n, sizeof(double));
    if (!s->storage) return AIM_ERR_NOMEM;
    s->n = n; s->occupied = occupied; s->occupation = occupation;
    s->h = s->storage; s->f = s->h+n2; s->p = s->f+n2; s->next = s->p+n2;
    s->x = s->next+n2; s->tmp = s->x+n2; s->ortho = s->tmp+n2; s->u = s->ortho+n2; s->ev = s->u+n2;
    int32_t rc = AIM_OK;
    for (int32_t i = 0; i < n && rc == AIM_OK; ++i)
        rc = aim_dcopy(n, overlap + (size_t)(offset + i) * (size_t)stride + (size_t)offset,
                       s->ortho + (size_t)i * (size_t)n);
    if (rc == AIM_OK) rc = aim_dsyev(n, s->ortho, s->ev, s->u);
    if (rc != AIM_OK) return rc;
    for (int32_t a = 0; a < n; ++a) {
        if (s->ev[a] <= 1e-10*s->ev[n-1]) continue;
        for (int32_t i = 0; i < n; ++i) s->x[(size_t)i*n+s->rank] = s->u[(size_t)i*n+a] / sqrt(s->ev[a]);
        ++s->rank;
    }
    return s->rank >= occupied ? AIM_OK : AIM_ERR_RANGE;
}

static int32_t aim_neo_rhf_density(aim_neo_rhf_sector *s)
{
    int32_t n = s->n, rank = s->rank;
    int32_t rc = AIM_OK;
    for (int32_t i = 0; i < n && rc == AIM_OK; ++i)
        rc = aim_dcopy(rank, s->x + (size_t)i * (size_t)n,
                       s->next + (size_t)i * (size_t)rank);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, n, rank, n, 1.0, s->f, s->next, 0.0, s->tmp);
    if (rc != AIM_OK) return rc;
    rc = aim_dgemm(1, 0, rank, rank, n, 1.0, s->next, s->tmp, 0.0, s->ortho);
    if (rc != AIM_OK) return rc;
    rc = aim_dsyev(rank, s->ortho, s->ev, s->u);
    if (rc != AIM_OK) return rc;
    /* The eigensolver returns a rank x rank row-major matrix. Its first
     * occupied columns are strided by rank, while aim_dgemm accepts only
     * tightly packed operands; pack those columns before multiplying. */
    for (int32_t i = 0; i < rank; ++i)
        for (int32_t j = 0; j < s->occupied; ++j)
            s->tmp[(size_t)i * (size_t)s->occupied + (size_t)j] =
                s->u[(size_t)i * (size_t)rank + (size_t)j];
    rc = aim_dgemm(0, 0, n, s->occupied, rank, 1.0, s->next, s->tmp, 0.0, s->ortho);
    if (rc != AIM_OK) return rc;
    rc = aim_dgemm(0, 1, n, n, s->occupied, s->occupation, s->ortho, s->ortho, 0.0, s->next);
    if (rc != AIM_OK) return rc;
    return AIM_OK;
}

static int32_t aim_neo_rhf_fock(aim_neo_rhf_sector *sectors, int32_t count,
                                const int32_t *offsets, const double *eri, int32_t n)
{
    const size_t n2 = (size_t)n*n;
    for (int32_t a = 0; a < count; ++a) {
        aim_neo_rhf_sector *s = &sectors[a];
        int32_t rc = aim_dcopy(s->n * s->n, s->h, s->f);
        if (rc != AIM_OK) return rc;
    }
    /* An even-electron determinant has same-species Coulomb and exchange.
     * None of the one-particle sectors has an intra-species interaction. */
    aim_neo_rhf_sector *e = &sectors[0];
    if (e->occupation == 2.0) {
        int32_t ne = e->n;
        for (int32_t i = 0; i < ne; ++i)
            for (int32_t j = 0; j < ne; ++j) {
                size_t ij = (size_t)i*ne+j;
                const double *coulomb = eri + ((size_t)i*n+j)*n2;
                for (int32_t k = 0; k < ne; ++k)
                    for (int32_t l = 0; l < ne; ++l) {
                        double exchange = eri[((size_t)i*n+k)*n2+(size_t)j*n+l];
                        e->f[ij] += e->p[(size_t)k*ne+l]*(coulomb[(size_t)k*n+l] - 0.5*exchange);
                    }
            }
    }
    for (int32_t a = 0; a < count; ++a) {
        aim_neo_rhf_sector *u = &sectors[a];
        for (int32_t b = a+1; b < count; ++b) {
            aim_neo_rhf_sector *v = &sectors[b];
            double sign = a == 0 ? -1.0 : 1.0;
            for (int32_t i = 0; i < u->n; ++i)
                for (int32_t j = 0; j < u->n; ++j) {
                    size_t ij = (size_t)i*u->n+j;
                    const double *coulomb = eri + ((size_t)(offsets[a]+i)*n+offsets[a]+j)*n2;
                    for (int32_t k = 0; k < v->n; ++k)
                        for (int32_t l = 0; l < v->n; ++l) {
                            size_t kl = (size_t)k*v->n+l;
                            double pair = sign*coulomb[(size_t)(offsets[b]+k)*n+offsets[b]+l];
                            u->f[ij] += v->p[kl]*pair;
                            v->f[kl] += u->p[ij]*pair;
                        }
                }
        }
    }
    return AIM_OK;
}

int32_t aim_run_neo_hf(aim_ctx *ctx, int32_t n_atoms, const double *charges,
                        const double *xyz, int32_t net_charge, int32_t n_quantum,
                        const int32_t *quantum_atoms, const double *masses, const char *electron_basis,
                        const char *proton_basis, aim_neo_hf_result *out)
{
    if (!out || n_atoms <= 0 || n_atoms > (INT32_MAX-64)/64 || !charges || !xyz ||
        n_quantum < 1 || n_quantum > 2 || !quantum_atoms || !masses || !aim_coords_ok(xyz, (size_t)n_atoms*3)) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    out->energy_ha = NAN;
    /* The nuclear 6d convention retains the trace combination of each d
     * shell. Electronic bases containing only s,p agree in both conventions. */
    int cart = aim_fci_streq_ci(proton_basis, "prot-pb4-d-cart");
    if (cart) proton_basis = "prot-pb4-d";
    if (!aim_fci_neo_basis_ok(proton_basis)) return AIM_ERR_UNSUPPORTED;
    for (int32_t q = 0; q < n_quantum; ++q) {
        int32_t atom = quantum_atoms[q];
        if (atom < 0 || atom >= n_atoms || !(masses[q] > 0.0) || !isfinite(masses[q])) return AIM_ERR_ARG;
        if (charges[atom] != 1.0) return AIM_ERR_UNSUPPORTED;
        if (q && atom == quantum_atoms[0]) return AIM_ERR_ARG;
    }
    int32_t dense_basis_rc = aim_fci_dense_pair_basis_check(n_atoms, charges, electron_basis, 1);
    if (dense_basis_rc != AIM_OK) return dense_basis_rc;
    int64_t nel = -(int64_t)net_charge;
    for (int32_t i = 0; i < n_atoms; ++i) {
        if (!aim_fci_basis_find(electron_basis, charges[i])) return AIM_ERR_UNSUPPORTED;
        nel += (int32_t)charges[i];
    }
    if (nel <= 0 || nel > INT32_MAX || (nel != 1 && (nel & 1))) return AIM_ERR_UNSUPPORTED;
    aim_fci_shell_list basis;
    int32_t base_shells = 0, base_primitives = 0;
    int32_t size_rc = aim_fci_basis_sizes(n_atoms, charges, electron_basis, &base_shells, &base_primitives);
    if (size_rc != AIM_OK) return size_rc;
    if (base_shells > INT32_MAX - 32 || base_primitives > INT32_MAX - 64) return AIM_ERR_RANGE;
    if (!aim_fci_sl_init(&basis, base_shells + 32, base_primitives + 64)) return AIM_ERR_NOMEM;
    int32_t rc = aim_fci_add_electronic_shells(&basis, n_atoms, charges, electron_basis);
    if (cart) for (int32_t shell = 0; shell < basis.n_sh; ++shell) {
        if (basis.sh_l[shell] >= 2) { aim_fci_sl_free(&basis); return AIM_ERR_UNSUPPORTED; }
    }
    int32_t ne = basis.nao;
    int32_t offsets[4] = {0};
    for (int32_t q = 0; q < n_quantum; ++q) {
        offsets[q+1] = basis.nao;
        int32_t first = basis.n_sh;
        aim_fci_add_neo_shells(&basis, quantum_atoms[q], proton_basis, masses[q]);
        if (cart) for (int32_t shell = first; shell < basis.n_sh; ++shell) {
            int32_t l = basis.sh_l[shell];
            basis.nao += (l+1)*(l+2)/2 - (2*l+1);
        }
    }
    if (basis.status != AIM_OK) { int32_t failure = basis.status; aim_fci_sl_free(&basis); return failure; }
    offsets[n_quantum+1] = basis.nao;
    int32_t n = basis.nao, nq = n-ne;
    if (rc != AIM_OK) { aim_fci_sl_free(&basis); return rc; }
    rc = aim_fci_dense_neo_hf_workspace_check(n_atoms, n, ne, n_quantum, offsets);
    if (rc != AIM_OK) { aim_fci_sl_free(&basis); return rc; }
    size_t n2 = (size_t)n*n;
    aim_wfn *combined = NULL;
    aim_ints *ints = NULL;
    double *zcl = NULL, *dummy = NULL, *one = NULL, *eri = NULL;
    aim_neo_rhf_sector sectors[3] = {{0}};
    if (n > AIM_MAX_SQUARE || nel/2 > ne || n2 > SIZE_MAX/sizeof(double)/n2) { rc = AIM_ERR_RANGE; goto cleanup; }
    zcl = malloc((size_t)n_atoms*sizeof(double));
    dummy = calloc((size_t)n, sizeof(double));
    one = calloc(3*n2, sizeof(double));
    eri = calloc(n2*n2, sizeof(double));
    if (!zcl || !dummy || !one || !eri) { rc = AIM_ERR_NOMEM; goto cleanup; }
    memcpy(zcl, charges, (size_t)n_atoms*sizeof(double));
    for (int32_t q = 0; q < n_quantum; ++q) zcl[quantum_atoms[q]] = 0.0;
    double vnn = 0.0;
    for (int32_t i = 0; i < n_atoms; ++i)
        for (int32_t j = 0; j < i; ++j) {
            double r = hypot(hypot(xyz[3*i]-xyz[3*j], xyz[3*i+1]-xyz[3*j+1]), xyz[3*i+2]-xyz[3*j+2]);
            if (r == 0.0) { rc = AIM_ERR_ARG; goto cleanup; }
            vnn += zcl[i]*zcl[j]/r;
        }
    const double occ = 1.0;
    dummy[0] = 1.0;
    combined = aim_wfn_create_gto(n_atoms, zcl, xyz, basis.n_sh, basis.sh_a, basis.sh_l, basis.sh_n,
                                  basis.exps, basis.cfs, cart, 1, 1, &occ, dummy);
    if (!combined || !(ints = aim_ints_create(combined))) { rc = AIM_ERR_NOMEM; goto cleanup; }
    double *kinetic = one+n2, *attraction = kinetic+n2;
    rc = aim_md_int1e(combined, one, kinetic, attraction);
    if (rc == AIM_OK) rc = aim_ints_eri_dense(ctx, ints, 1e-14, eri, NULL);
    if (rc == AIM_OK)
        rc = aim_neo_rhf_sector_init(&sectors[0], ne, nel == 1 ? 1 : (int32_t)(nel/2),
                                     nel == 1 ? 1.0 : 2.0, one, n, 0);
    for (int32_t q = 0; q < n_quantum && rc == AIM_OK; ++q)
        rc = aim_neo_rhf_sector_init(&sectors[q+1], offsets[q+2]-offsets[q+1], 1, 1.0, one, n, offsets[q+1]);
    if (rc != AIM_OK) goto cleanup;
    for (int species = 0; species <= n_quantum; ++species) {
        aim_neo_rhf_sector *s = &sectors[species];
        int32_t off = offsets[species];
        for (int32_t i = 0; i < s->n; ++i)
            for (int32_t j = 0; j < s->n; ++j) {
                size_t ij = (size_t)(off+i)*n+off+j;
                s->h[(size_t)i*s->n+j] = species == 0 ? kinetic[ij]+attraction[ij]
                                                        : kinetic[ij]/masses[species-1]-attraction[ij];
            }
        memcpy(s->f, s->h, (size_t)s->n*s->n*sizeof(double));
        rc = aim_neo_rhf_density(s);
        if (rc != AIM_OK) goto cleanup;
        memcpy(s->p, s->next, (size_t)s->n*s->n*sizeof(double));
    }
    out->electron_nao = ne;
    out->nuclear_nao = nq;
    rc = AIM_ERR_CONVERGE;
    int converged = 0;
    for (int iteration = 1; iteration <= 512; ++iteration) {
        rc = aim_neo_rhf_fock(sectors, n_quantum+1, offsets, eri, n);
        if (rc != AIM_OK) goto cleanup;
        double energy = vnn, residual = 0.0;
        for (int species = 0; species <= n_quantum; ++species) {
            aim_neo_rhf_sector *s = &sectors[species];
            int32_t diag = aim_neo_rhf_density(s);
            if (diag != AIM_OK) { rc = diag; goto cleanup; }
            int32_t n2_s = s->n * s->n;
            double e_h = 0.0, e_f = 0.0;
            rc = aim_ddot(n2_s, s->p, s->h, &e_h);
            if (rc == AIM_OK) rc = aim_ddot(n2_s, s->p, s->f, &e_f);
            if (rc != AIM_OK) goto cleanup;
            energy += 0.5 * (e_h + e_f);
            for (int32_t ij = 0; ij < n2_s; ++ij) {
                residual = fmax(residual, fabs(s->next[ij]-s->p[ij]));
            }
            rc = aim_dscal(n2_s, 0.55, s->p);
            if (rc == AIM_OK) rc = aim_daxpy(n2_s, 0.45, s->next, s->p);
            if (rc != AIM_OK) goto cleanup;
        }
        if (!isfinite(energy) || !isfinite(residual)) break;
        out->iterations = iteration;
        out->max_density_change = residual;
        if (residual < 1e-11) { out->energy_ha = energy; rc = AIM_OK; converged = 1; break; }
    }
    if (!converged) rc = AIM_ERR_CONVERGE;
cleanup:
    for (int32_t species = 0; species <= n_quantum; ++species) free(sectors[species].storage);
    aim_ints_destroy(ints); aim_wfn_destroy(combined);
    free(one); free(eri); free(zcl); free(dummy);
    aim_fci_sl_free(&basis);
    return rc;
}

void aim_fci_config_default(aim_fci_config *cfg)
{
    if (!cfg) return;
    memset(cfg, 0, sizeof(*cfg));
    cfg->basis_name = "cc-pvdz";
    cfg->neo_basis_name = "prot-sp";
    cfg->net_charge = 0;
    cfg->multiplicity = 0;
    cfg->n_roots = 2;
    cfg->c_au = AIM_C_AU;
    cfg->clamped_bo = 1;
    cfg->enable_neo_fci = 0;
    cfg->enable_relativistic = 0;
    cfg->finite_nucleus = 1;
}

static int32_t aim_fci_alloc_roots(aim_fci_result *out, int32_t nr)
{
    if (!out || nr < 0 || nr > AIM_FCI_MAX_ROOTS) return AIM_ERR_ARG;
    free(out->energies_ha);
    free(out->root_wfn);
    out->energies_ha = (nr > 0) ? (double *)calloc((size_t)nr, sizeof(double)) : NULL;
    out->root_wfn = (nr > 0) ? (aim_wfn **)calloc((size_t)nr, sizeof(aim_wfn *)) : NULL;
    if (nr > 0 && (!out->energies_ha || !out->root_wfn)) {
        free(out->energies_ha);
        free(out->root_wfn);
        out->energies_ha = NULL;
        out->root_wfn = NULL;
        out->roots_cap = 0;
        out->n_roots = 0;
        return AIM_ERR_NOMEM;
    }
    out->roots_cap = nr;
    out->n_roots = nr;
    return AIM_OK;
}

void aim_fci_result_free(aim_fci_result *res)
{
    if (!res) return;
    if (res->root_wfn) {
        for (int32_t r = 0; r < res->roots_cap; ++r) {
            if (res->root_wfn[r]) aim_wfn_destroy(res->root_wfn[r]);
        }
        free(res->root_wfn);
    }
    free(res->energies_ha);
    if (res->mc_state) aim_mc_state_destroy(res->mc_state);
    free(res->transition_rdm_01_ao);
    aim_fci_state4c_free(res->state_4c);
    memset(res, 0, sizeof(*res));
}

static double aim_fci_measure_cusp_ratio(const aim_wfn *w, const double *atom_xyz, double Z_A)
{
    if (!w || !atom_xyz || Z_A <= 0.0) return 0.0;
    const double r0 = 0.004;
    double rho_sum = 0.0, dr_sum = 0.0;
    int32_t ok = 0;
    for (int dir = 0; dir < 3; ++dir) {
        for (int sgn = -1; sgn <= 1; sgn += 2) {
            double pt[3] = {atom_xyz[0], atom_xyz[1], atom_xyz[2]};
            pt[dir] += (double)sgn * r0;
            double d[4] = {0.0, 0.0, 0.0, 0.0};
            int32_t rc = aim_eval_density_jet(w, pt, 1, d, NULL, NULL, NULL);
            if (rc == AIM_OK || rc == AIM_ERR_PRECISION) {
                rho_sum += d[0];
                dr_sum += (double)sgn * d[1 + dir];
                ++ok;
            }
        }
    }
    return (ok > 0 && rho_sum > 1e-18) ? ((-dr_sum / (2.0 * rho_sum)) / Z_A) : 0.0;
}

typedef struct aim_fci_rspt_data {
    int32_t nao;
    int32_t n_mo;
    int32_t n_elec;
    double  qe_eff;
    double  kin_scale;
    double  c2_exact[3];
    double  T_c2[3];
    double  m0_z;
    double  c1_z_norm2;
    double  E0_el;
    double *P0_ao;
    double *P1z_ao;
    double *P2z_ao;
    double *P1x_ao;
    double *P2x_ao;
    double *U_ao_mo;
    double *ev_mo;
    double *C0_ao;
    double *C1z_ao;
} aim_fci_rspt_data;

static void aim_fci_rspt_free(aim_fci_rspt_data *r)
{
    if (!r) return;
    free(r->P0_ao); free(r->P1z_ao); free(r->P2z_ao);
    free(r->P1x_ao); free(r->P2x_ao);
    free(r->U_ao_mo); free(r->ev_mo); free(r->C0_ao); free(r->C1z_ao);
    memset(r, 0, sizeof(*r));
}

static int32_t aim_fci_mo_to_ao_mat(
    int32_t nao, int32_t n_mo, const double *X, const double *g_mo, double *P_ao)
{
    double *tmp = (double *)calloc((size_t)nao * (size_t)n_mo, sizeof(double));
    if (!tmp) return AIM_ERR_NOMEM;
    int32_t rc = aim_dgemm(0, 0, nao, n_mo, n_mo, 1.0, X, g_mo, 0.0, tmp);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, nao, nao, n_mo, 1.0, tmp, X, 0.0, P_ao);
    free(tmp);
    return rc;
}

static int32_t aim_neo_apply_op1_vec(
    int32_t n_mo_e, int32_t k0, int32_t k1, int32_t nq_nuc,
    const double *o_e, const double *o_q0, const double *o_q1,
    const double *v, double *out)
{
    int32_t mq = k0 * k1;
    int32_t rc = aim_dgemm(0, 0, n_mo_e, mq, n_mo_e, 1.0, o_e, v, 0.0, out);
    if (rc != AIM_OK) return rc;
    for (int32_t e1 = 0; e1 < n_mo_e; ++e1) {
        for (int32_t a1 = 0; a1 < k0; ++a1) {
            for (int32_t b1 = 0; b1 < k1; ++b1) {
                double sum = 0.0;
                for (int32_t a2 = 0; a2 < k0; ++a2) {
                    sum += o_q0[(size_t)a1 * (size_t)k0 + (size_t)a2] *
                           v[(size_t)((e1 * k0 + a2) * k1 + b1)];
                }
                if (nq_nuc == 2 && o_q1) {
                    for (int32_t b2 = 0; b2 < k1; ++b2) {
                        sum += o_q1[(size_t)b1 * (size_t)k1 + (size_t)b2] *
                               v[(size_t)((e1 * k0 + a1) * k1 + b2)];
                    }
                }
                out[(size_t)((e1 * k0 + a1) * k1 + b1)] += sum;
            }
        }
    }
    return AIM_OK;
}

static void aim_neo_accum_sym_rdm1(
    int32_t n_mo_e, int32_t k0, int32_t k1, int32_t nq_nuc,
    const double *u, const double *v, double scale,
    double *gamma_e, double *gamma_q0, double *gamma_q1)
{
    for (int32_t e1 = 0; e1 < n_mo_e; ++e1) {
        for (int32_t a1 = 0; a1 < k0; ++a1) {
            for (int32_t b1 = 0; b1 < k1; ++b1) {
                int32_t r1 = (e1 * k0 + a1) * k1 + b1;
                double u1 = u[r1], v1 = v[r1];
                if (gamma_e) {
                    for (int32_t e2 = 0; e2 < n_mo_e; ++e2) {
                        int32_t r2 = (e2 * k0 + a1) * k1 + b1;
                        gamma_e[(size_t)e1 * (size_t)n_mo_e + (size_t)e2] +=
                            0.5 * scale * (u1 * v[r2] + v1 * u[r2]);
                    }
                }
                if (gamma_q0) {
                    for (int32_t a2 = 0; a2 < k0; ++a2) {
                        int32_t r2 = (e1 * k0 + a2) * k1 + b1;
                        gamma_q0[(size_t)a1 * (size_t)k0 + (size_t)a2] +=
                            0.5 * scale * (u1 * v[r2] + v1 * u[r2]);
                    }
                }
                if (nq_nuc == 2 && gamma_q1) {
                    for (int32_t b2 = 0; b2 < k1; ++b2) {
                        int32_t r2 = (e1 * k0 + a1) * k1 + b2;
                        gamma_q1[(size_t)b1 * (size_t)k1 + (size_t)b2] +=
                            0.5 * scale * (u1 * v[r2] + v1 * u[r2]);
                    }
                }
            }
        }
    }
}

/* out[(k, x), (l, y)] = sum W1[i][k] W2[a][x] W1[j][l] W2[b][y] G[(i, a), (j, b)] for a tensor of two particles with n1 and n2
 * orbitals: the pair tensor of the orthonormal MO bases in the natural orbitals of the two marginals. */
static int32_t aim_fci_neo_pair_to_no(int32_t n1, int32_t n2, const double *G, const double *W1, const double *W2, double *out)
{
    if (n1 <= 0 || n2 <= 0 || n1 > 8192 || n2 > 8192) return AIM_ERR_RANGE;
    const size_t d = (size_t)n1 * (size_t)n2;
    if (d > ((size_t)1 << 14)) return AIM_ERR_RANGE; /* d^2 doubles: at most 2 GiB, and no wrap of the size on a 32-bit target */
    double *t1 = (double *)malloc(d * d * sizeof(double));
    double *t2 = (double *)malloc(d * d * sizeof(double));
    if (!t1 || !t2) {
        free(t1);
        free(t2);
        return AIM_ERR_NOMEM;
    }
    /* t1[(k,a),(j,b)] = sum_i W1[i][k] G[(i,a),(j,b)] */
    for (int32_t k = 0; k < n1; ++k)
        for (int32_t a = 0; a < n2; ++a)
            for (size_t c = 0; c < d; ++c) {
                double v = 0.0;
                for (int32_t i = 0; i < n1; ++i) v += W1[(size_t)i * (size_t)n1 + (size_t)k] * G[((size_t)i * (size_t)n2 + (size_t)a) * d + c];
                t1[((size_t)k * (size_t)n2 + (size_t)a) * d + c] = v;
            }
    /* t2[(k,x),(j,b)] = sum_a W2[a][x] t1[(k,a),(j,b)] */
    for (int32_t k = 0; k < n1; ++k)
        for (int32_t x = 0; x < n2; ++x)
            for (size_t c = 0; c < d; ++c) {
                double v = 0.0;
                for (int32_t a = 0; a < n2; ++a) v += W2[(size_t)a * (size_t)n2 + (size_t)x] * t1[((size_t)k * (size_t)n2 + (size_t)a) * d + c];
                t2[((size_t)k * (size_t)n2 + (size_t)x) * d + c] = v;
            }
    /* t1[(k,x),(l,b)] = sum_j W1[j][l] t2[(k,x),(j,b)] */
    for (size_t r = 0; r < d; ++r)
        for (int32_t l = 0; l < n1; ++l)
            for (int32_t b = 0; b < n2; ++b) {
                double v = 0.0;
                for (int32_t j = 0; j < n1; ++j) v += W1[(size_t)j * (size_t)n1 + (size_t)l] * t2[r * d + (size_t)j * (size_t)n2 + (size_t)b];
                t1[r * d + (size_t)l * (size_t)n2 + (size_t)b] = v;
            }
    /* out[(k,x),(l,y)] = sum_b W2[b][y] t1[(k,x),(l,b)] */
    for (size_t r = 0; r < d; ++r)
        for (int32_t l = 0; l < n1; ++l)
            for (int32_t y = 0; y < n2; ++y) {
                double v = 0.0;
                for (int32_t b = 0; b < n2; ++b) v += W2[(size_t)b * (size_t)n2 + (size_t)y] * t1[r * d + (size_t)l * (size_t)n2 + (size_t)b];
                out[r * d + (size_t)l * (size_t)n2 + (size_t)y] = v;
            }
    free(t1);
    free(t2);
    return AIM_OK;
}

/* The exact pair sectors of the NEO-FCI ground state c(e, a, b) = U[((e k0 + a) k1 + b) dim]: electron-nucleus for every quantum
 * nucleus and, for two, nucleus-nucleus, as ordered particle-counting tensors in the natural orbitals of the attached marginals
 * (Ue, Uq0, Uq1: the natural orbitals in the orthonormal bases, in the order the marginals use). The setters check the traces and
 * both contractions against the marginals. */
static int32_t aim_fci_neo_attach_pair_rdms(aim_mc_state *mcs, const double *U, int32_t dim, int32_t ne, int32_t k0, int32_t k1,
                                            int32_t nq, const double *Ue, const double *Uq0, const double *Uq1)
{
    if (!mcs || !U || !Ue || !Uq0 || (nq == 2 && !Uq1) || ne <= 0 || k0 <= 0 || k1 <= 0) return AIM_ERR_ARG;
    /* The tensors are dense in the product of the two orbital counts: past 2^14 (2 GiB for a pair) the state keeps its marginals and carries no
     * pair tensor, as before they existed; the canonical basin energies then refuse it by name (mc_bie_pair_sector_absent). */
    if ((size_t)ne * (size_t)k0 > ((size_t)1 << 14) || (nq == 2 && ((size_t)ne * (size_t)k1 > ((size_t)1 << 14) ||
                                                                       (size_t)k0 * (size_t)k1 > ((size_t)1 << 14)))) return AIM_OK;
    #define AIM_NEO_C(e, a, b) U[(size_t)(((e) * k0 + (a)) * k1 + (b)) * (size_t)dim]
    int32_t rc = AIM_OK;
    {
        const size_t d = (size_t)ne * (size_t)k0;
        double *G = (double *)calloc(d * d, sizeof(double));
        double *N = (double *)calloc(d * d, sizeof(double));
        if (!G || !N) rc = AIM_ERR_NOMEM;
        for (int32_t i = 0; i < ne && rc == AIM_OK; ++i)
            for (int32_t a = 0; a < k0; ++a)
                for (int32_t j = 0; j < ne; ++j)
                    for (int32_t b = 0; b < k0; ++b) {
                        double v = 0.0;
                        for (int32_t c = 0; c < k1; ++c) v += AIM_NEO_C(i, a, c) * AIM_NEO_C(j, b, c);
                        G[((size_t)i * (size_t)k0 + (size_t)a) * d + (size_t)j * (size_t)k0 + (size_t)b] = v;
                    }
        if (rc == AIM_OK) rc = aim_fci_neo_pair_to_no(ne, k0, G, Ue, Uq0, N);
        if (rc == AIM_OK) rc = aim_mc_state_set_species_ea_2rdm(mcs, 0, ne, k0, N);
        free(G);
        free(N);
    }
    if (rc == AIM_OK && nq == 2) {
        const size_t d = (size_t)ne * (size_t)k1;
        double *G = (double *)calloc(d * d, sizeof(double));
        double *N = (double *)calloc(d * d, sizeof(double));
        if (!G || !N) rc = AIM_ERR_NOMEM;
        for (int32_t i = 0; i < ne && rc == AIM_OK; ++i)
            for (int32_t c = 0; c < k1; ++c)
                for (int32_t j = 0; j < ne; ++j)
                    for (int32_t dd = 0; dd < k1; ++dd) {
                        double v = 0.0;
                        for (int32_t a = 0; a < k0; ++a) v += AIM_NEO_C(i, a, c) * AIM_NEO_C(j, a, dd);
                        G[((size_t)i * (size_t)k1 + (size_t)c) * d + (size_t)j * (size_t)k1 + (size_t)dd] = v;
                    }
        if (rc == AIM_OK) rc = aim_fci_neo_pair_to_no(ne, k1, G, Ue, Uq1, N);
        if (rc == AIM_OK) rc = aim_mc_state_set_species_ea_2rdm(mcs, 1, ne, k1, N);
        free(G);
        free(N);
        if (rc == AIM_OK) {
            const size_t d2 = (size_t)k0 * (size_t)k1;
            double *H = (double *)calloc(d2 * d2, sizeof(double));
            double *M = (double *)calloc(d2 * d2, sizeof(double));
            if (!H || !M) rc = AIM_ERR_NOMEM;
            for (int32_t a = 0; a < k0 && rc == AIM_OK; ++a)
                for (int32_t c = 0; c < k1; ++c)
                    for (int32_t b = 0; b < k0; ++b)
                        for (int32_t dd = 0; dd < k1; ++dd) {
                            double v = 0.0;
                            for (int32_t i = 0; i < ne; ++i) v += AIM_NEO_C(i, a, c) * AIM_NEO_C(i, b, dd);
                            H[((size_t)a * (size_t)k1 + (size_t)c) * d2 + (size_t)b * (size_t)k1 + (size_t)dd] = v;
                        }
            if (rc == AIM_OK) rc = aim_fci_neo_pair_to_no(k0, k1, H, Uq0, Uq1, M);
            if (rc == AIM_OK) rc = aim_mc_state_set_species_pair_2rdm(mcs, 0, 1, k0, k1, M);
            free(H);
            free(M);
        }
    }
    #undef AIM_NEO_C
    return rc;
}

/* Compute exact tensor-product NEO-FCI for 1 electron + 1 or 2 Z==1 quantum nuclei */
static int32_t aim_run_neo_fci_internal(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *Z,
    const double *masses,
    const double *xyz,
    const aim_fci_config *cfg,
    const aim_wfn *e_seed,
    const aim_fci_shell_list *e_sl,
    const double *X_e,
    int32_t n_mo_e,
    const double *h_mo_e,
    const double *d_mo_e,
    const double *T_mo_e,
    double E_core_bo,
    aim_fci_rspt_data *rspt,
    aim_fci_result *out)
{
    if (!e_sl || e_sl->n_sh <= 0) return AIM_ERR_UNSUPPORTED;
    int32_t q_atoms[2] = {-1, -1}, nq_nuc = 0;
    double m_arr[16];
    double m_nuc_tot = 0.0;
    for (int32_t a = 0; a < n_atoms && a < 16; ++a) {
        m_arr[a] = (masses && masses[a] > 0.0) ? masses[a] : (Z[a] == 1.0 ? AIM_M_PROTON_AU : NAN);
        m_nuc_tot += m_arr[a];
        if (Z[a] == 1.0 && nq_nuc < 2) q_atoms[nq_nuc++] = a;
    }
    if (nq_nuc <= 0) return AIM_ERR_UNSUPPORTED;

    const char *nb_name = (cfg->neo_basis_name && *cfg->neo_basis_name) ? cfg->neo_basis_name : "prot-sp";
    int32_t nao_e = e_seed->nao;

    /* Build combined [electronic AO + quantum nuclear GTOs] template to extract exact mixed ERIs */
    aim_fci_shell_list comb;
    if (!aim_fci_sl_init(&comb, e_sl->n_sh + 32, e_sl->ip + 32)) return AIM_ERR_NOMEM;
    for (int32_t s = 0, off = 0; s < e_sl->n_sh; ++s) {
        int32_t np = e_sl->sh_n[s];
        aim_fci_sl_add(&comb, e_sl->sh_a[s], e_sl->sh_l[s], np,
                       e_sl->exps + off, e_sl->cfs + off);
        off += np;
    }
    int32_t q_nao_off[2] = {0, 0}, q_nao[2] = {0, 0};
    for (int32_t iq = 0; iq < nq_nuc; ++iq) {
        q_nao_off[iq] = comb.nao;
        int32_t start_nao = comb.nao;
        aim_fci_add_neo_shells(&comb, q_atoms[iq], nb_name, m_arr[q_atoms[iq]]);
        q_nao[iq] = comb.nao - start_nao;
    }

    if (comb.status != AIM_OK) { int32_t failure = comb.status; aim_fci_sl_free(&comb); return failure; }
    int32_t tot_nao = comb.nao;
    int32_t workspace_rc = aim_fci_dense_neo_fci_base_workspace_check(
        tot_nao, nao_e, n_mo_e, q_nao, nq_nuc);
    if (workspace_rc != AIM_OK) {
        aim_fci_sl_free(&comb);
        return workspace_rc;
    }
    double *comb_Z = (double *)calloc((size_t)n_atoms, sizeof(double));
    const double occ0 = 1.0;
    double *C0 = calloc((size_t)tot_nao, sizeof(double));
    if (!comb_Z || !C0) {
        free(comb_Z); free(C0);
        aim_fci_sl_free(&comb);
        return AIM_ERR_NOMEM;
    }
    for (int32_t a = 0; a < n_atoms; ++a) comb_Z[a] = (a == q_atoms[0] || a == q_atoms[1]) ? 0.0 : Z[a];
    C0[0] = 1.0;
    aim_wfn *comb_w = aim_wfn_create_gto(
        n_atoms, comb_Z, xyz, comb.n_sh, comb.sh_a, comb.sh_l, comb.sh_n, comb.exps, comb.cfs,
        0, 1, 1, &occ0, C0);
    free(comb_Z); free(C0);
    aim_fci_sl_free(&comb);
    if (!comb_w) return AIM_ERR_NOMEM;

    size_t t2 = (size_t)tot_nao * (size_t)tot_nao;
    double *S_comb = (double *)calloc(t2, sizeof(double));
    double *T_comb = (double *)calloc(t2, sizeof(double));
    double *V_cl = calloc(t2, sizeof(*V_cl));
    double *D3_c = (double *)calloc(3u * t2, sizeof(double));
    aim_ints *ints = aim_ints_create(comb_w);
    size_t t4 = t2 * t2;
    double *eri_c = (double *)calloc(t4, sizeof(double));
    if (!S_comb || !T_comb || !V_cl || !D3_c || !ints || !eri_c) {
        free(V_cl); free(S_comb); free(T_comb); free(D3_c); free(eri_c);
        aim_ints_destroy(ints);
        aim_wfn_destroy(comb_w);
        return AIM_ERR_NOMEM;
    }
    const double *Dx_c = D3_c, *Dy_c = D3_c + t2, *Dz_c = D3_c + 2u * t2;
    int32_t rc = aim_md_int1e(comb_w, S_comb, T_comb, nq_nuc < n_atoms ? V_cl : NULL);
    if (rc == AIM_OK) {
        rc = aim_md_int1e_multipole(comb_w, cfg->gauge_origin_bohr, 1, D3_c, NULL);
    }
    if (rc == AIM_OK) rc = aim_ints_eri_dense(ctx, ints, AIM_INTS_TAU_DEFAULT, eri_c, NULL);
    aim_ints_destroy(ints);
    aim_wfn_destroy(comb_w);
    if (rc != AIM_OK) {
        free(V_cl); free(S_comb); free(T_comb); free(D3_c); free(eri_c);
        return rc;
    }

    /* Classical remaining nuclei (zero when nq_nuc == n_atoms) */
    double M_tot = m_nuc_tot + 1.0;
    double Q_tot = 0.0;
    for (int32_t a = 0; a < n_atoms; ++a) Q_tot += Z[a];
    Q_tot -= 1.0;
    double V_nn_cl = 0.0;
    double class_dip[3] = {0.0, 0.0, 0.0};
    double class_field = 0.0;
    for (int32_t a = 0; a < n_atoms; ++a) {
        if (a == q_atoms[0] || a == q_atoms[1]) continue;
        double qa = cfg->clamped_bo ? Z[a] : Z[a] - m_arr[a] * Q_tot / M_tot;
        for (int ax = 0; ax < 3; ++ax)
            class_dip[ax] += qa * (xyz[3*a + ax] - cfg->gauge_origin_bohr[ax]);
        for (int32_t b = a + 1; b < n_atoms; ++b) {
            if (b == q_atoms[0] || b == q_atoms[1]) continue;
            double dx = xyz[3 * a] - xyz[3 * b], dy = xyz[3 * a + 1] - xyz[3 * b + 1], dz = xyz[3 * a + 2] - xyz[3 * b + 2];
            V_nn_cl += Z[a] * Z[b] / sqrt(dx * dx + dy * dy + dz * dz);
        }
    }
    for (int ax = 0; ax < 3; ++ax) class_field -= cfg->e_field_au[ax] * class_dip[ax];
    (void)E_core_bo;
    (void)h_mo_e;

    /* Orthonormalize each quantum nuclear AO subspace */
    double *X_q[2] = {NULL, NULL};
    double *h_q[2] = {NULL, NULL};
    double *T_q[2] = {NULL, NULL};
    double *d_q[2] = {NULL, NULL};
    int32_t k_q[2] = {0, 0};

    for (int32_t iq = 0; iq < nq_nuc; ++iq) {
        int32_t na = q_nao[iq], off = q_nao_off[iq];
        double *Sq = (double *)calloc((size_t)na * (size_t)na, sizeof(double));
        double *ev = (double *)calloc((size_t)na, sizeof(double));
        double *U  = (double *)calloc((size_t)na * (size_t)na, sizeof(double));
        X_q[iq] = (double *)calloc((size_t)na * (size_t)na, sizeof(double));
        h_q[iq] = (double *)calloc((size_t)na * (size_t)na, sizeof(double));
        T_q[iq] = (double *)calloc((size_t)na * (size_t)na, sizeof(double));
        d_q[iq] = (double *)calloc((size_t)(3 * na * na), sizeof(double));
        if (!Sq || !ev || !U || !X_q[iq] || !h_q[iq] || !T_q[iq] || !d_q[iq]) {
            free(Sq); free(ev); free(U);
            rc = AIM_ERR_NOMEM;
            goto free_subspaces;
        }
        for (int32_t i = 0; i < na; ++i) {
            for (int32_t j = 0; j < na; ++j) Sq[(size_t)i * (size_t)na + (size_t)j] = S_comb[(size_t)(off + i) * (size_t)tot_nao + (size_t)(off + j)];
        }
        rc = aim_dsyev(na, Sq, ev, U);
        if (rc != AIM_OK || !(ev[na-1] > 0.0)) {
            free(Sq); free(ev); free(U);
            if (rc == AIM_OK) rc = AIM_ERR_CONVERGE;
            goto free_subspaces;
        }
        double smax = ev[na - 1];
        int32_t kcnt = 0;
        for (int32_t k = 0; k < na; ++k) if (ev[k] > 1e-8 * smax) ++kcnt;
        if (kcnt <= 0) {
            free(Sq); free(ev); free(U);
            rc = AIM_ERR_CONVERGE;
            goto free_subspaces;
        }
        k_q[iq] = kcnt;
        for (int32_t k = 0, c = 0; k < na; ++k) {
            if (ev[k] <= 1e-8 * smax) continue;
            double inv = 1.0 / sqrt(ev[k]);
            for (int32_t i = 0; i < na; ++i) X_q[iq][(size_t)i * (size_t)kcnt + (size_t)c] = U[(size_t)i * (size_t)na + (size_t)k] * inv;
            ++c;
        }
        double mq = m_arr[q_atoms[iq]];
        double qs_eff = cfg->clamped_bo ? Z[q_atoms[iq]] : (Z[q_atoms[iq]] - (mq / M_tot) * Q_tot);
        /* Field energy is -d.F; V_cl is the potential for unit negative charge. */
        for (int32_t i = 0; i < na; ++i)
            for (int32_t j = 0; j < na; ++j) {
                size_t gi = (size_t)(off + i) * (size_t)tot_nao + (size_t)(off + j);
                Sq[(size_t)i * (size_t)na + (size_t)j] = T_comb[gi] / mq;
            }
        rc = aim_dgemm(0, 0, na, kcnt, na, 1.0, Sq, X_q[iq], 0.0, U);
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, kcnt, kcnt, na, 1.0, X_q[iq], U, 0.0, T_q[iq]);
        for (int32_t i = 0; i < na; ++i)
            for (int32_t j = 0; j < na; ++j) {
                size_t gi = (size_t)(off + i) * (size_t)tot_nao + (size_t)(off + j);
                Sq[(size_t)i * (size_t)na + (size_t)j] = T_comb[gi] / mq - Z[q_atoms[iq]] * V_cl[gi] -
                    qs_eff * (cfg->e_field_au[0] * Dx_c[gi] + cfg->e_field_au[1] * Dy_c[gi] +
                              cfg->e_field_au[2] * Dz_c[gi]);
            }
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, na, kcnt, na, 1.0, Sq, X_q[iq], 0.0, U);
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, kcnt, kcnt, na, 1.0, X_q[iq], U, 0.0, h_q[iq]);
        const double *D_comp[3] = {Dx_c, Dy_c, Dz_c};
        for (int ax = 0; ax < 3 && rc == AIM_OK; ++ax) {
            for (int32_t i = 0; i < na; ++i)
                for (int32_t j = 0; j < na; ++j) {
                    size_t gi = (size_t)(off + i) * (size_t)tot_nao + (size_t)(off + j);
                    Sq[(size_t)i * (size_t)na + (size_t)j] = qs_eff * D_comp[ax][gi];
                }
            rc = aim_dgemm(0, 0, na, kcnt, na, 1.0, Sq, X_q[iq], 0.0, U);
            if (rc == AIM_OK)
                rc = aim_dgemm(1, 0, kcnt, kcnt, na, 1.0, X_q[iq], U, 0.0,
                               d_q[iq] + (size_t)ax * (size_t)kcnt * (size_t)kcnt);
        }
        free(Sq); free(ev); free(U);
        if (rc != AIM_OK) goto free_subspaces;
    }

    int32_t k0 = k_q[0], k1 = (nq_nuc == 2) ? k_q[1] : 1;
    int32_t dim = 0;
    rc = aim_fci_dense_neo_fci_workspace_check(tot_nao, nao_e, n_mo_e, q_nao, k_q,
                                                nq_nuc, cfg->n_roots, rspt != NULL, &dim);
    if (rc != AIM_OK) goto free_subspaces;

    /* Electronic 1-body part without quantized nuclear attractions (only classical attraction if any + kinetic + dipole) */
    double *h_e_noq = (double *)calloc((size_t)n_mo_e * (size_t)n_mo_e, sizeof(double));
    double *vcl_ao = (double *)calloc((size_t)nao_e * (size_t)nao_e, sizeof(double));
    double *vcl_work = (double *)calloc((size_t)nao_e * (size_t)n_mo_e, sizeof(double));
    if (!h_e_noq || !vcl_ao || !vcl_work) {
        free(h_e_noq); free(vcl_ao); free(vcl_work);
        rc = AIM_ERR_NOMEM;
        goto free_subspaces;
    }
    for (int32_t i = 0; i < nao_e; ++i)
        for (int32_t j = 0; j < nao_e; ++j)
            vcl_ao[(size_t)i * (size_t)nao_e + (size_t)j] = V_cl[(size_t)i * (size_t)tot_nao + (size_t)j];
    rc = aim_dgemm(0, 0, nao_e, n_mo_e, nao_e, 1.0, vcl_ao, X_e, 0.0, vcl_work);
    if (rc == AIM_OK) rc = aim_dgemm(1, 0, n_mo_e, n_mo_e, nao_e, 1.0, X_e, vcl_work, 0.0, h_e_noq);
    free(vcl_ao); free(vcl_work);
    if (rc != AIM_OK) {
        free(h_e_noq);
        goto free_subspaces;
    }
    for (int32_t p = 0; p < n_mo_e; ++p) {
        for (int32_t q = 0; q < n_mo_e; ++q) {
            size_t pq = (size_t)p * (size_t)n_mo_e + (size_t)q;
            double ef = cfg->e_field_au[0] * d_mo_e[0 * n_mo_e * n_mo_e + pq]
                      + cfg->e_field_au[1] * d_mo_e[1 * n_mo_e * n_mo_e + pq]
                      + cfg->e_field_au[2] * d_mo_e[2 * n_mo_e * n_mo_e + pq];
            h_e_noq[pq] += T_mo_e[pq] - ef;
        }
    }

    /* Cross-species ERIs in canonical MO bases */
    size_t mee = (size_t)n_mo_e * (size_t)n_mo_e;
    size_t mq0 = (size_t)k0 * (size_t)k0;
    size_t mq1 = (size_t)k1 * (size_t)k1;
    double *V_e0 = (double *)calloc(mee * mq0, sizeof(double));
    double *V_e1 = (nq_nuc == 2) ? (double *)calloc(mee * mq1, sizeof(double)) : NULL;
    double *V_01 = (nq_nuc == 2) ? (double *)calloc(mq0 * mq1, sizeof(double)) : NULL;
    double *tmp_ao = (double *)calloc((size_t)nao_e * (size_t)nao_e, sizeof(double));
    if (!h_e_noq || !V_e0 || (nq_nuc == 2 && (!V_e1 || !V_01)) || !tmp_ao) {
        free(V_cl); free(S_comb); free(T_comb); free(D3_c); free(eri_c);
        free(h_e_noq); free(V_e0); free(V_e1); free(V_01); free(tmp_ao);
        for (int iq = 0; iq < nq_nuc; ++iq) { free(X_q[iq]); free(h_q[iq]); free(T_q[iq]); free(d_q[iq]); }
        return AIM_ERR_NOMEM;
    }

    size_t t3 = (size_t)tot_nao * t2;

    /* Transform (mu nu | alpha beta)_e,q0 -> V_e0[p,q,a,b] = -Z_q0 * (pq|ab) */
    for (int32_t a = 0; a < k0; ++a) {
        for (int32_t b = a; b < k0; ++b) {
            memset(tmp_ao, 0, (size_t)nao_e * (size_t)nao_e * sizeof(double));
            for (int32_t ia = 0; ia < q_nao[0]; ++ia) {
                for (int32_t ib = 0; ib < q_nao[0]; ++ib) {
                    double wq = X_q[0][(size_t)ia * (size_t)k0 + (size_t)a] * X_q[0][(size_t)ib * (size_t)k0 + (size_t)b];
                    if (fabs(wq) < 1e-13) continue;
                    size_t ab_off = (size_t)(q_nao_off[0] + ia) * (size_t)tot_nao + (size_t)(q_nao_off[0] + ib);
                    for (int32_t mu = 0; mu < nao_e; ++mu) {
                        for (int32_t nu = mu; nu < nao_e; ++nu) {
                            double e = eri_c[(size_t)mu * t3 + (size_t)nu * t2 + ab_off];
                            tmp_ao[(size_t)mu * (size_t)nao_e + (size_t)nu] += wq * e;
                            if (mu != nu) tmp_ao[(size_t)nu * (size_t)nao_e + (size_t)mu] += wq * e;
                        }
                    }
                }
            }
            for (int32_t p = 0; p < n_mo_e; ++p) {
                for (int32_t q = p; q < n_mo_e; ++q) {
                    double v = 0.0;
                    for (int32_t mu = 0; mu < nao_e; ++mu) {
                        for (int32_t nu = 0; nu < nao_e; ++nu) {
                            v += X_e[(size_t)mu * (size_t)n_mo_e + (size_t)p] *
                                 tmp_ao[(size_t)mu * (size_t)nao_e + (size_t)nu] *
                                 X_e[(size_t)nu * (size_t)n_mo_e + (size_t)q];
                        }
                    }
                    double val = -Z[q_atoms[0]] * v;
                    V_e0[((size_t)p * (size_t)n_mo_e + (size_t)q) * mq0 + ((size_t)a * (size_t)k0 + (size_t)b)] = val;
                    V_e0[((size_t)q * (size_t)n_mo_e + (size_t)p) * mq0 + ((size_t)a * (size_t)k0 + (size_t)b)] = val;
                    V_e0[((size_t)p * (size_t)n_mo_e + (size_t)q) * mq0 + ((size_t)b * (size_t)k0 + (size_t)a)] = val;
                    V_e0[((size_t)q * (size_t)n_mo_e + (size_t)p) * mq0 + ((size_t)b * (size_t)k0 + (size_t)a)] = val;
                }
            }
        }
    }

    if (nq_nuc == 2) {
        for (int32_t a = 0; a < k1; ++a) {
            for (int32_t b = a; b < k1; ++b) {
                memset(tmp_ao, 0, (size_t)nao_e * (size_t)nao_e * sizeof(double));
                for (int32_t ia = 0; ia < q_nao[1]; ++ia) {
                    for (int32_t ib = 0; ib < q_nao[1]; ++ib) {
                        double wq = X_q[1][(size_t)ia * (size_t)k1 + (size_t)a] * X_q[1][(size_t)ib * (size_t)k1 + (size_t)b];
                        if (fabs(wq) < 1e-13) continue;
                        size_t ab_off = (size_t)(q_nao_off[1] + ia) * (size_t)tot_nao + (size_t)(q_nao_off[1] + ib);
                        for (int32_t mu = 0; mu < nao_e; ++mu) {
                            for (int32_t nu = mu; nu < nao_e; ++nu) {
                                double e = eri_c[(size_t)mu * t3 + (size_t)nu * t2 + ab_off];
                                tmp_ao[(size_t)mu * (size_t)nao_e + (size_t)nu] += wq * e;
                                if (mu != nu) tmp_ao[(size_t)nu * (size_t)nao_e + (size_t)mu] += wq * e;
                            }
                        }
                    }
                }
                for (int32_t p = 0; p < n_mo_e; ++p) {
                    for (int32_t q = p; q < n_mo_e; ++q) {
                        double v = 0.0;
                        for (int32_t mu = 0; mu < nao_e; ++mu) {
                            for (int32_t nu = 0; nu < nao_e; ++nu) {
                                v += X_e[(size_t)mu * (size_t)n_mo_e + (size_t)p] *
                                     tmp_ao[(size_t)mu * (size_t)nao_e + (size_t)nu] *
                                     X_e[(size_t)nu * (size_t)n_mo_e + (size_t)q];
                            }
                        }
                        double val = -Z[q_atoms[1]] * v;
                        V_e1[((size_t)p * (size_t)n_mo_e + (size_t)q) * mq1 + ((size_t)a * (size_t)k1 + (size_t)b)] = val;
                        V_e1[((size_t)q * (size_t)n_mo_e + (size_t)p) * mq1 + ((size_t)a * (size_t)k1 + (size_t)b)] = val;
                        V_e1[((size_t)p * (size_t)n_mo_e + (size_t)q) * mq1 + ((size_t)b * (size_t)k1 + (size_t)a)] = val;
                        V_e1[((size_t)q * (size_t)n_mo_e + (size_t)p) * mq1 + ((size_t)b * (size_t)k1 + (size_t)a)] = val;
                    }
                }
            }
        }
        for (int32_t a = 0; a < k0; ++a) {
            for (int32_t b = a; b < k0; ++b) {
                for (int32_t c = 0; c < k1; ++c) {
                    for (int32_t d = c; d < k1; ++d) {
                        double v = 0.0;
                        for (int32_t ia = 0; ia < q_nao[0]; ++ia) {
                            for (int32_t ib = 0; ib < q_nao[0]; ++ib) {
                                double w0 = X_q[0][(size_t)ia * (size_t)k0 + (size_t)a] * X_q[0][(size_t)ib * (size_t)k0 + (size_t)b];
                                for (int32_t ic = 0; ic < q_nao[1]; ++ic) {
                                    for (int32_t id = 0; id < q_nao[1]; ++id) {
                                        double w1 = X_q[1][(size_t)ic * (size_t)k1 + (size_t)c] * X_q[1][(size_t)id * (size_t)k1 + (size_t)d];
                                        v += w0 * w1 * eri_c[(size_t)(q_nao_off[0] + ia) * t3 +
                                                             (size_t)(q_nao_off[0] + ib) * t2 +
                                                             (size_t)(q_nao_off[1] + ic) * (size_t)tot_nao +
                                                             (size_t)(q_nao_off[1] + id)];
                                    }
                                }
                            }
                        }
                        double val = Z[q_atoms[0]] * Z[q_atoms[1]] * v;
                        V_01[((size_t)a * (size_t)k0 + (size_t)b) * mq1 + ((size_t)c * (size_t)k1 + (size_t)d)] = val;
                        V_01[((size_t)b * (size_t)k0 + (size_t)a) * mq1 + ((size_t)c * (size_t)k1 + (size_t)d)] = val;
                        V_01[((size_t)a * (size_t)k0 + (size_t)b) * mq1 + ((size_t)d * (size_t)k1 + (size_t)c)] = val;
                        V_01[((size_t)b * (size_t)k0 + (size_t)a) * mq1 + ((size_t)d * (size_t)k1 + (size_t)c)] = val;
                    }
                }
            }
        }
    }

    double *H = (double *)calloc((size_t)dim * (size_t)dim, sizeof(double));
    double *ev = (double *)calloc((size_t)dim, sizeof(double));
    double *U  = (double *)calloc((size_t)dim * (size_t)dim, sizeof(double));
    if (!H || !ev || !U) {
        free(H); free(ev); free(U);
        free(V_cl); free(S_comb); free(T_comb); free(D3_c); free(eri_c);
        free(h_e_noq); free(V_e0); free(V_e1); free(V_01); free(tmp_ao);
        for (int iq = 0; iq < nq_nuc; ++iq) { free(X_q[iq]); free(h_q[iq]); free(T_q[iq]); free(d_q[iq]); }
        return AIM_ERR_NOMEM;
    }

    for (int32_t e1 = 0; e1 < n_mo_e; ++e1) {
        for (int32_t a1 = 0; a1 < k0; ++a1) {
            for (int32_t b1 = 0; b1 < k1; ++b1) {
                int32_t r = (e1 * k0 + a1) * k1 + b1;
                for (int32_t e2 = 0; e2 < n_mo_e; ++e2) {
                    for (int32_t a2 = 0; a2 < k0; ++a2) {
                        for (int32_t b2 = 0; b2 < k1; ++b2) {
                            int32_t c = (e2 * k0 + a2) * k1 + b2;
                            if (c < r) continue;
                            double val = 0.0;
                            if (a1 == a2 && b1 == b2) val += h_e_noq[(size_t)e1 * (size_t)n_mo_e + (size_t)e2];
                            if (e1 == e2 && b1 == b2) val += h_q[0][(size_t)a1 * (size_t)k0 + (size_t)a2];
                            if (nq_nuc == 2 && e1 == e2 && a1 == a2) val += h_q[1][(size_t)b1 * (size_t)k1 + (size_t)b2];
                            if (b1 == b2) val += V_e0[((size_t)e1 * (size_t)n_mo_e + (size_t)e2) * mq0 + ((size_t)a1 * (size_t)k0 + (size_t)a2)];
                            if (nq_nuc == 2 && a1 == a2) val += V_e1[((size_t)e1 * (size_t)n_mo_e + (size_t)e2) * mq1 + ((size_t)b1 * (size_t)k1 + (size_t)b2)];
                            if (nq_nuc == 2 && e1 == e2) val += V_01[((size_t)a1 * (size_t)k0 + (size_t)a2) * mq1 + ((size_t)b1 * (size_t)k1 + (size_t)b2)];
                            H[(size_t)r * (size_t)dim + (size_t)c] = H[(size_t)c * (size_t)dim + (size_t)r] = val;
                        }
                    }
                }
            }
        }
    }

    rc = aim_dsyev(dim, H, ev, U);
    if (rc == AIM_OK) {
        out->n_det = dim;
        out->n_quantum_nuclei = nq_nuc;
        out->total_mass_me = M_tot;
        out->nuclear_repulsion_ha = V_nn_cl;
        int32_t nr = (cfg->n_roots > 0 && cfg->n_roots <= AIM_FCI_MAX_ROOTS) ? cfg->n_roots : 1;
        if (nr > dim) nr = dim;
        rc = aim_fci_alloc_roots(out, nr);
        if (rc != AIM_OK) goto free_ci;
        for (int32_t r = 0; r < nr; ++r) out->energies_ha[r] = ev[r] + V_nn_cl + class_field;

        /* Ground-state properties: <T_e>, <T_nuc>, dipole, traced-out 1-RDMs & alpha_SOS */
        double Te = 0.0, Tn = 0.0, dip[3] = {0.0, 0.0, 0.0};
        double *gamma_e = (double *)calloc(mee, sizeof(double));
        double *gamma_q0 = (double *)calloc(mq0, sizeof(double));
        double *gamma_q1 = (nq_nuc == 2) ? (double *)calloc(mq1, sizeof(double)) : NULL;
        if (!gamma_e || !gamma_q0 || (nq_nuc == 2 && !gamma_q1)) {
            free(gamma_e); free(gamma_q0); free(gamma_q1);
            rc = AIM_ERR_NOMEM;
            goto free_ci;
        }
        for (int32_t e1 = 0; e1 < n_mo_e; ++e1) {
            for (int32_t a1 = 0; a1 < k0; ++a1) {
                for (int32_t b1 = 0; b1 < k1; ++b1) {
                    double c1 = U[(size_t)((e1 * k0 + a1) * k1 + b1) * (size_t)dim];
                    for (int32_t e2 = 0; e2 < n_mo_e; ++e2) {
                        double c2 = U[(size_t)((e2 * k0 + a1) * k1 + b1) * (size_t)dim];
                        gamma_e[(size_t)e1 * (size_t)n_mo_e + (size_t)e2] += c1 * c2;
                    }
                    for (int32_t a2 = 0; a2 < k0; ++a2) {
                        double c2 = U[(size_t)((e1 * k0 + a2) * k1 + b1) * (size_t)dim];
                        gamma_q0[(size_t)a1 * (size_t)k0 + (size_t)a2] += c1 * c2;
                    }
                    if (nq_nuc == 2) {
                        for (int32_t b2 = 0; b2 < k1; ++b2) {
                            double c2 = U[(size_t)((e1 * k0 + a1) * k1 + b2) * (size_t)dim];
                            gamma_q1[(size_t)b1 * (size_t)k1 + (size_t)b2] += c1 * c2;
                        }
                    }
                }
            }
        }
        double tn0 = 0.0, tn1 = 0.0;
        if (mee > INT32_MAX || mq0 > INT32_MAX || (nq_nuc == 2 && mq1 > INT32_MAX)) {
            rc = AIM_ERR_RANGE;
            free(gamma_e); free(gamma_q0); free(gamma_q1);
            goto free_ci;
        }
        rc = aim_ddot((int32_t)mee, gamma_e, T_mo_e, &Te);
        if (rc == AIM_OK) rc = aim_ddot((int32_t)mq0, gamma_q0, T_q[0], &tn0);
        if (rc == AIM_OK && nq_nuc == 2) rc = aim_ddot((int32_t)mq1, gamma_q1, T_q[1], &tn1);
        if (rc != AIM_OK) {
            free(gamma_e); free(gamma_q0); free(gamma_q1);
            goto free_ci;
        }
        Tn = tn0 + tn1;
        out->nuclear_species_kinetic_ha[0] = tn0;
        out->nuclear_species_kinetic_ha[1] = tn1;
        for (int ax = 0; ax < 3; ++ax) {
            double s = 0.0;
            rc = aim_ddot((int32_t)mee, gamma_e, d_mo_e + (size_t)ax * mee, &s);
            if (rc == AIM_OK) {
                double qdip = 0.0;
                rc = aim_ddot((int32_t)mq0, gamma_q0, d_q[0] + (size_t)ax * mq0, &qdip);
                s += qdip;
            }
            if (rc == AIM_OK && nq_nuc == 2) {
                double qdip = 0.0;
                rc = aim_ddot((int32_t)mq1, gamma_q1, d_q[1] + (size_t)ax * mq1, &qdip);
                s += qdip;
            }
            if (rc != AIM_OK) {
                free(gamma_e); free(gamma_q0); free(gamma_q1);
                goto free_ci;
            }
            dip[ax] = s + class_dip[ax];
        }
        out->electronic_kinetic_ha = Te;
        out->nuclear_kinetic_ha = Tn;
        out->dipole_au[0] = dip[0]; out->dipole_au[1] = dip[1]; out->dipole_au[2] = dip[2];

        /* Traced electronic 1-RDM in AO basis -> populate root_wfn[0] and aim_mc_state */
        double *occ_s = calloc((size_t)n_mo_e, sizeof(*occ_s));
        double *no_ev = (double *)calloc((size_t)n_mo_e, sizeof(double));
        double *no_U  = (double *)calloc(mee, sizeof(double));
        double *C_mo_e = (double *)calloc((size_t)n_mo_e * (size_t)nao_e, sizeof(double));
        rc = occ_s && no_ev && no_U && C_mo_e ? aim_dsyev(n_mo_e, gamma_e, no_ev, no_U) : AIM_ERR_NOMEM;
        if (rc == AIM_OK) rc = aim_fci_no_to_ao(n_mo_e, nao_e, X_e, no_ev, no_U, occ_s, C_mo_e);
        if (rc == AIM_OK) {
            out->root_wfn[0] = aim_wfn_create_gto(
                n_atoms, Z, xyz, e_sl->n_sh, e_sl->sh_a, e_sl->sh_l, e_sl->sh_n,
                e_sl->exps, e_sl->cfs, 0, 1, n_mo_e, occ_s, C_mo_e);
            if (!out->root_wfn[0]) rc = AIM_ERR_NOMEM;
            else {
                out->cusp_slope_ratio = aim_fci_measure_cusp_ratio(out->root_wfn[0], xyz, Z[0]);
            }
        }
        free(occ_s); free(no_ev); free(C_mo_e);
        double *qU_keep[2] = {NULL, NULL};

        /* Populate aim_mc_state when out->root_wfn[0] is valid */
        if (out->root_wfn[0]) {
            int32_t mc_st = AIM_OK;
            aim_mc_state *mcs = aim_mc_state_create("lab_pinned", AIM_MC_NORM_PARTICLE_COUNTING, &mc_st);
            if (mcs && mc_st == AIM_OK) {
                rc = aim_mc_state_attach_electrons_wfn(mcs, out->root_wfn[0]);
                if (rc == AIM_OK) {
                    for (int32_t iq = 0; iq < nq_nuc && rc == AIM_OK; ++iq) {
                        int32_t a_idx = q_atoms[iq];
                        int32_t na = q_nao[iq], kq = k_q[iq];
                        const char *sym = (fabs(m_arr[a_idx] - AIM_M_DEUTERON_AU) < 200.0) ? "D" : "H";
                        const double *gq = (iq == 0) ? gamma_q0 : gamma_q1;
                        double *Cq_ao = (double *)calloc((size_t)kq * (size_t)na, sizeof(double));
                        double *oq = (double *)calloc((size_t)kq, sizeof(double));
                        double *qe = (double *)calloc((size_t)kq, sizeof(double));
                        double *qU = (double *)calloc((size_t)kq * (size_t)kq, sizeof(double));
                        rc = Cq_ao && oq && qe && qU ? aim_dsyev(kq, gq, qe, qU) : AIM_ERR_NOMEM;
                        if (rc == AIM_OK) rc = aim_fci_no_to_ao(kq, na, X_q[iq], qe, qU, oq, Cq_ao);
                        if (rc == AIM_OK) {
                            /* Unroll spherical AO descriptors into Cartesian primitives using a single-atom aim_wfn */
                            aim_fci_shell_list qsl;
                            int have_shells = aim_fci_sl_init(&qsl, 16, 32);
                            if (have_shells) aim_fci_add_neo_shells(&qsl, 0, nb_name, m_arr[a_idx]);
                            double one_z = 1.0, dummy_o = 1.0;
                            double *dc = (double *)calloc((size_t)na, sizeof(double));
                            if (have_shells && qsl.status != AIM_OK) rc = qsl.status;
                            if (dc && have_shells && rc == AIM_OK) {
                                dc[0] = 1.0;
                                aim_wfn *qw = aim_wfn_create_gto(1, &one_z, xyz + 3 * a_idx, qsl.n_sh, qsl.sh_a, qsl.sh_l, qsl.sh_n, qsl.exps, qsl.cfs, 0, 1, 1, &dummy_o, dc);
                                if (qw && qw->nao >= na) {
                                    int32_t n_pr = qw->ao_term_off[na];
                                    double *c_pos = (double *)calloc((size_t)n_pr * 3u, sizeof(double));
                                    int32_t *ptyp = (int32_t *)calloc((size_t)n_pr, sizeof(int32_t));
                                    double *pexp = (double *)calloc((size_t)n_pr, sizeof(double));
                                    double *Cq_prim = (double *)calloc((size_t)kq * (size_t)n_pr, sizeof(double));
                                    if (c_pos && ptyp && pexp && Cq_prim && n_pr > 0) {
                                        for (int32_t mu = 0; mu < na; ++mu) {
                                            for (int32_t t = qw->ao_term_off[mu]; t < qw->ao_term_off[mu + 1]; ++t) {
                                                const aim_prim_term *trm = &qw->terms[t];
                                                c_pos[3 * t + 0] = trm->center[0];
                                                c_pos[3 * t + 1] = trm->center[1];
                                                c_pos[3 * t + 2] = trm->center[2];
                                                pexp[t] = trm->alpha;
                                                int32_t kt = aim_lxyz_to_keith_type(trm->exp_xyz[0], trm->exp_xyz[1], trm->exp_xyz[2]);
                                                ptyp[t] = (kt > 0) ? kt : 1;
                                                for (int32_t k = 0; k < kq; ++k) {
                                                    Cq_prim[(size_t)k * (size_t)n_pr + (size_t)t] =
                                                        Cq_ao[(size_t)k * (size_t)na + (size_t)mu] * trm->weight;
                                                }
                                            }
                                        }
                                        rc = aim_mc_state_add_species_gto(
                                            mcs, sym, m_arr[a_idx], 1.0, *sym == 'D' ? 1.0 : 0.5,
                                            *sym == 'D' ? AIM_MC_BOSON : AIM_MC_FERMION, 1.0,
                                            n_pr, c_pos, ptyp, pexp, kq, oq, Cq_prim, NULL);
                                    }
                                    free(c_pos); free(ptyp); free(pexp); free(Cq_prim);
                                }
                                if (qw) aim_wfn_destroy(qw);
                            }
                            free(dc);
                            if (have_shells) aim_fci_sl_free(&qsl);
                        }
                        free(Cq_ao); free(oq); free(qe);
                        qU_keep[iq] = qU;
                    }
                    if (rc == AIM_OK && no_U && qU_keep[0] && (nq_nuc == 1 || qU_keep[1]))
                        rc = aim_fci_neo_attach_pair_rdms(mcs, U, dim, n_mo_e, k0, k1, nq_nuc, no_U, qU_keep[0], qU_keep[1]);
                    out->mc_state = mcs;
                } else {
                    aim_mc_state_destroy(mcs);
                }
            } else {
                rc = mc_st == AIM_OK ? AIM_ERR_NOMEM : mc_st;
                aim_mc_state_destroy(mcs);
            }
        }
        free(no_U);
        free(qU_keep[0]);
        free(qU_keep[1]);
        if (rc == AIM_OK) {
            aim_mc_state_info info;
            if (!out->mc_state || aim_mc_state_get_info(out->mc_state, &info) != AIM_OK ||
                info.n_quantum_species != nq_nuc) rc = AIM_ERR_NOMEM;
        }

        /* Exact SOS Polarizability across all NEO-FCI eigenstates */
        {
            size_t mq = (size_t)k0 * (size_t)k1;
            double *psi_e = calloc((size_t)dim, sizeof(*psi_e));
            double *dip_e = calloc((size_t)dim, sizeof(*dip_e));
            double *m_e = calloc(3u * (size_t)dim, sizeof(*m_e));
            if (!psi_e || !dip_e || !m_e) rc = AIM_ERR_NOMEM;
            for (int32_t e = 0; e < n_mo_e && rc == AIM_OK; ++e)
                for (int32_t a = 0; a < k0; ++a)
                    for (int32_t b = 0; b < k1; ++b) {
                        size_t q = (size_t)a * (size_t)k1 + (size_t)b;
                        int32_t row = (e * k0 + a) * k1 + b;
                        psi_e[(size_t)e * mq + q] = U[(size_t)row * (size_t)dim];
                    }
            for (int ax = 0; ax < 3 && rc == AIM_OK; ++ax) {
                rc = aim_dgemm(0, 0, n_mo_e, (int32_t)mq, n_mo_e, 1.0,
                               d_mo_e + (size_t)ax * mee, psi_e, 0.0, dip_e);
                if (rc == AIM_OK)
                    rc = aim_dgemv(1, dim, dim, 1.0, U, dip_e, 0.0,
                                   m_e + (size_t)ax * (size_t)dim);
            }
            for (int32_t k = 1; k < dim && rc == AIM_OK; ++k) {
                double dE = ev[k] - ev[0];
                if (dE < 1e-10) continue;
                double m3[3] = {0.0, 0.0, 0.0};
                for (int ax = 0; ax < 3; ++ax) m3[ax] = m_e[(size_t)ax * (size_t)dim + (size_t)k];
                for (int32_t e1 = 0; e1 < n_mo_e; ++e1) {
                    for (int32_t a1 = 0; a1 < k0; ++a1) {
                        for (int32_t b1 = 0; b1 < k1; ++b1) {
                            int32_t r1 = (e1 * k0 + a1) * k1 + b1;
                            for (int32_t a2 = 0; a2 < k0; ++a2) {
                                double c_0k = U[(size_t)r1 * (size_t)dim] * U[(size_t)((e1 * k0 + a2) * k1 + b1) * (size_t)dim + (size_t)k];
                                for (int ax = 0; ax < 3; ++ax) m3[ax] += c_0k * d_q[0][(size_t)ax * mq0 + (size_t)a1 * (size_t)k0 + (size_t)a2];
                            }
                            if (nq_nuc == 2) {
                                for (int32_t b2 = 0; b2 < k1; ++b2) {
                                    double c_0k = U[(size_t)r1 * (size_t)dim] * U[(size_t)((e1 * k0 + a1) * k1 + b2) * (size_t)dim + (size_t)k];
                                    for (int ax = 0; ax < 3; ++ax) m3[ax] += c_0k * d_q[1][(size_t)ax * mq1 + (size_t)b1 * (size_t)k1 + (size_t)b2];
                                }
                            }
                        }
                    }
                }
                if (k == 1) {
                    out->transition_dipole_01_au[0] = m3[0];
                    out->transition_dipole_01_au[1] = m3[1];
                    out->transition_dipole_01_au[2] = m3[2];
                }
                for (int a = 0; a < 3; ++a) {
                    for (int b = 0; b < 3; ++b) {
                        out->alpha_sos_au[a * 3 + b] += 2.0 * m3[a] * m3[b] / dE;
                    }
                }
            }
            free(psi_e); free(dip_e); free(m_e);
        }

        if (rc == AIM_OK && rspt) {
            size_t nee = (size_t)nao_e * (size_t)nao_e;
            rspt->nao = nao_e;
            rspt->n_mo = n_mo_e;
            rspt->n_elec = 1;
            rspt->c2_exact[0] = rspt->c2_exact[1] = rspt->c2_exact[2] = NAN;
            rspt->T_c2[0] = rspt->T_c2[1] = rspt->T_c2[2] = NAN;
            rspt->E0_el = ev[0];
            rspt->P0_ao = (double *)calloc(nee, sizeof(double));
            rspt->P1z_ao = (double *)calloc(nee, sizeof(double));
            rspt->P2z_ao = (double *)calloc(nee, sizeof(double));
            rspt->P1x_ao = (double *)calloc(nee, sizeof(double));
            rspt->P2x_ao = (double *)calloc(nee, sizeof(double));
            double *c0_vec = (double *)calloc((size_t)dim, sizeof(double));
            double *w_tmp = (double *)calloc((size_t)dim, sizeof(double));
            double *m_k = (double *)calloc((size_t)dim, sizeof(double));
            double *u_k = (double *)calloc((size_t)dim, sizeof(double));
            double *c1_coef = (double *)calloc((size_t)dim, sizeof(double));
            double *c2_coef = (double *)calloc((size_t)dim, sizeof(double));
            double *c1_vec = (double *)calloc((size_t)dim, sizeof(double));
            double *c2_vec = (double *)calloc((size_t)dim, sizeof(double));
            if (!rspt->P0_ao || !rspt->P1z_ao || !rspt->P2z_ao ||
                !rspt->P1x_ao || !rspt->P2x_ao || !c0_vec || !w_tmp ||
                !m_k || !u_k || !c1_coef || !c2_coef || !c1_vec || !c2_vec) {
                rc = AIM_ERR_NOMEM;
            } else {
                for (int32_t r = 0; r < dim; ++r) c0_vec[r] = U[(size_t)r * (size_t)dim];
                memset(gamma_e, 0, mee * sizeof(double));
                aim_neo_accum_sym_rdm1(n_mo_e, k0, k1, nq_nuc, c0_vec, c0_vec, 1.0, gamma_e, NULL, NULL);
                rc = aim_fci_mo_to_ao_mat(nao_e, n_mo_e, X_e, gamma_e, rspt->P0_ao);
                for (int ax = 0; ax <= 2 && rc == AIM_OK; ax += 2) {
                    const double *dq1 = (nq_nuc == 2) ? (d_q[1] + (size_t)ax * mq1) : NULL;
                    rc = aim_neo_apply_op1_vec(n_mo_e, k0, k1, nq_nuc,
                                               d_mo_e + (size_t)ax * mee,
                                               d_q[0] + (size_t)ax * mq0,
                                               dq1, c0_vec, w_tmp);
                    if (rc == AIM_OK) rc = aim_dgemv(1, dim, dim, 1.0, U, w_tmp, 0.0, m_k);
                    if (rc != AIM_OK) break;
                    double c2_sum = 0.0, norm2 = 0.0;
                    int degen = 0;
                    memset(c1_coef, 0, (size_t)dim * sizeof(double));
                    for (int32_t k = 1; k < dim; ++k) {
                        double dE = ev[k] - ev[0];
                        if (dE < 1e-10) {
                            if (fabs(m_k[k]) > 1e-9) { degen = 1; break; }
                            continue;
                        }
                        double c1k = m_k[k] / dE;
                        c1_coef[k] = c1k;
                        norm2 += c1k * c1k;
                        c2_sum -= m_k[k] * c1k;
                    }
                    if (degen) continue;
                    rspt->c2_exact[ax] = c2_sum;
                    rc = aim_dgemv(0, dim, dim, 1.0, U, c1_coef, 0.0, c1_vec);
                    if (rc == AIM_OK)
                        rc = aim_neo_apply_op1_vec(n_mo_e, k0, k1, nq_nuc,
                                                   d_mo_e + (size_t)ax * mee,
                                                   d_q[0] + (size_t)ax * mq0,
                                                   dq1, c1_vec, w_tmp);
                    if (rc == AIM_OK) rc = aim_dgemv(1, dim, dim, 1.0, U, w_tmp, 0.0, u_k);
                    if (rc != AIM_OK) break;
                    c2_coef[0] = -0.5 * norm2;
                    for (int32_t k = 1; k < dim; ++k) {
                        double dE = ev[k] - ev[0];
                        c2_coef[k] = (dE < 1e-10) ? 0.0 : ((u_k[k] - m_k[0] * c1_coef[k]) / dE);
                    }
                    rc = aim_dgemv(0, dim, dim, 1.0, U, c2_coef, 0.0, c2_vec);
                    if (rc != AIM_OK) break;
                    memset(gamma_e, 0, mee * sizeof(double));
                    aim_neo_accum_sym_rdm1(n_mo_e, k0, k1, nq_nuc, c0_vec, c1_vec, 2.0, gamma_e, NULL, NULL);
                    rc = aim_fci_mo_to_ao_mat(nao_e, n_mo_e, X_e, gamma_e,
                                              ax == 2 ? rspt->P1z_ao : rspt->P1x_ao);
                    if (rc != AIM_OK) break;
                    memset(gamma_e, 0, mee * sizeof(double));
                    memset(gamma_q0, 0, mq0 * sizeof(double));
                    if (nq_nuc == 2 && gamma_q1) memset(gamma_q1, 0, mq1 * sizeof(double));
                    aim_neo_accum_sym_rdm1(n_mo_e, k0, k1, nq_nuc, c1_vec, c1_vec, 1.0, gamma_e, gamma_q0, gamma_q1);
                    aim_neo_accum_sym_rdm1(n_mo_e, k0, k1, nq_nuc, c0_vec, c2_vec, 2.0, gamma_e, gamma_q0, gamma_q1);
                    double te2 = 0.0, tq0_2 = 0.0, tq1_2 = 0.0;
                    rc = aim_ddot((int32_t)mee, gamma_e, T_mo_e, &te2);
                    if (rc == AIM_OK) rc = aim_ddot((int32_t)mq0, gamma_q0, T_q[0], &tq0_2);
                    if (rc == AIM_OK && nq_nuc == 2 && gamma_q1)
                        rc = aim_ddot((int32_t)mq1, gamma_q1, T_q[1], &tq1_2);
                    if (rc == AIM_OK) {
                        rspt->T_c2[ax] = te2 + tq0_2 + tq1_2;
                        rc = aim_fci_mo_to_ao_mat(nao_e, n_mo_e, X_e, gamma_e,
                                                  ax == 2 ? rspt->P2z_ao : rspt->P2x_ao);
                    }
                }
            }
            free(c0_vec); free(w_tmp); free(m_k); free(u_k);
            free(c1_coef); free(c2_coef); free(c1_vec); free(c2_vec);
        }

        free(gamma_e); free(gamma_q0); free(gamma_q1);
    }

free_ci:
    free(H); free(ev); free(U);
    free(h_e_noq); free(V_e0); free(V_e1); free(V_01); free(tmp_ao);
free_subspaces:
    free(V_cl); free(S_comb); free(T_comb); free(D3_c); free(eri_c);
    for (int iq = 0; iq < nq_nuc; ++iq) { free(X_q[iq]); free(h_q[iq]); free(T_q[iq]); free(d_q[iq]); }
    return rc;
}

/* Memory cap of the tensor-product NEO routes: every dense array that the route owns, with the iteration's vectors. A
 * product space whose arrays would pass it is refused before anything is allocated (the 4 GB rule of the campaign). */
#define AIM_FCI_NEO_TP_MAX_BYTES (4.0 * 1024.0 * 1024.0 * 1024.0)

/* Exact tensor-product NEO-FCI for one electron and 1 to AIM_FCI_MAX_QUANTUM quantum Z == 1 nuclei, by the matrix-free
 * Davidson iteration of aim_tp_ci.c (CONVENTIONS.md 4.15). The quantum nuclei are distinguishable: a Hartree product of
 * one nuclear Gaussian space per site, no exchange between them (the inter-site overlap bound is reported). It is the
 * route for three or four quantum nuclei, where the dense matrix of the one- and two-nucleus route would not fit, and
 * (neo_solver = 1) a cross-check of that route for one and two. */
static int32_t aim_run_neo_fci_nq_internal(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *Z,
    const double *masses,
    const double *xyz,
    const aim_fci_config *cfg,
    const aim_wfn *e_seed,
    const aim_fci_shell_list *e_sl,
    const double *X_e,
    int32_t n_mo_e,
    const double *d_mo_e,
    const double *T_mo_e,
    aim_fci_result *out)
{
    if (!e_sl || e_sl->n_sh <= 0) return AIM_ERR_UNSUPPORTED;
    int32_t q_atoms[AIM_FCI_MAX_QUANTUM] = {-1, -1, -1, -1}, nq = 0;
    double m_arr[16], m_nuc_tot = 0.0;
    for (int32_t a = 0; a < n_atoms && a < 16; ++a) {
        m_arr[a] = (masses && masses[a] > 0.0) ? masses[a] : (Z[a] == 1.0 ? AIM_M_PROTON_AU : NAN);
        m_nuc_tot += m_arr[a];
        if (Z[a] == 1.0 && nq < AIM_FCI_MAX_QUANTUM) q_atoms[nq++] = a;
    }
    if (nq <= 0) return AIM_ERR_UNSUPPORTED;
    const char *nb_name = (cfg->neo_basis_name && *cfg->neo_basis_name) ? cfg->neo_basis_name : "prot-sp";
    const int32_t nao_e = e_seed->nao;

    aim_fci_shell_list comb;
    if (!aim_fci_sl_init(&comb, e_sl->n_sh + 64, e_sl->ip + 64)) return AIM_ERR_NOMEM;
    for (int32_t s = 0, off = 0; s < e_sl->n_sh; ++s) {
        const int32_t np = e_sl->sh_n[s];
        aim_fci_sl_add(&comb, e_sl->sh_a[s], e_sl->sh_l[s], np, e_sl->exps + off, e_sl->cfs + off);
        off += np;
    }
    int32_t q_nao_off[AIM_FCI_MAX_QUANTUM] = {0}, q_nao[AIM_FCI_MAX_QUANTUM] = {0};
    for (int32_t iq = 0; iq < nq; ++iq) {
        q_nao_off[iq] = comb.nao;
        const int32_t start = comb.nao;
        aim_fci_add_neo_shells(&comb, q_atoms[iq], nb_name, m_arr[q_atoms[iq]]);
        q_nao[iq] = comb.nao - start;
    }
    if (comb.status != AIM_OK) { const int32_t f = comb.status; aim_fci_sl_free(&comb); return f; }
    const int32_t tot_nao = comb.nao;
    {
        /* the product space and the iteration's vectors are known from the basis sizes: refuse before any integral */
        aim_tp_operator probe;
        memset(&probe, 0, sizeof(probe));
        probe.n_species = nq + 1;
        probe.dim_s[0] = n_mo_e;
        for (int32_t iq = 0; iq < nq; ++iq) probe.dim_s[iq + 1] = q_nao[iq];
        const int32_t nr_req = (cfg->n_roots > 0 && cfg->n_roots <= 8) ? cfg->n_roots : 1;
        int64_t pd = 0;
        double pb = 0.0;
        const int32_t prc = aim_tp_dimension(&probe, aim_tp_subspace_size(&probe, nr_req), &pd, &pb);
        if (prc != AIM_OK || pb > AIM_FCI_NEO_TP_MAX_BYTES) {
            aim_error_detail_set("the tensor-product NEO-FCI space has dimension %.4g and needs about %.2f GB for its vectors "
                                 "(cap %.0f GB): refused before any integral is formed",
                                 (double)pd, pb / 1073741824.0, AIM_FCI_NEO_TP_MAX_BYTES / 1073741824.0);
            aim_fci_sl_free(&comb);
            return AIM_ERR_RANGE;
        }
    }
    /* the dense arrays: the combined AO tensors (S, T, V, D3 and the four-index ERI) and the kernels; the iteration's
     * own vectors are counted below once the retained nuclear ranks are known */
    double dense_bytes = 8.0 * (6.0 * (double)tot_nao * tot_nao + (double)tot_nao * tot_nao * tot_nao * tot_nao);
    if (dense_bytes > AIM_FCI_NEO_TP_MAX_BYTES) {
        aim_error_detail_set("the combined electron-and-nuclei integral tensor needs %.2f GB (cap %.0f GB)",
                             dense_bytes / 1073741824.0, AIM_FCI_NEO_TP_MAX_BYTES / 1073741824.0);
        aim_fci_sl_free(&comb);
        return AIM_ERR_RANGE;
    }
    double *comb_Z = (double *)calloc((size_t)n_atoms, sizeof(double));
    double *C0 = (double *)calloc((size_t)tot_nao, sizeof(double));
    if (!comb_Z || !C0) { free(comb_Z); free(C0); aim_fci_sl_free(&comb); return AIM_ERR_NOMEM; }
    for (int32_t a = 0; a < n_atoms; ++a) {
        int is_q = 0;
        for (int32_t iq = 0; iq < nq; ++iq) if (a == q_atoms[iq]) is_q = 1;
        comb_Z[a] = is_q ? 0.0 : Z[a];
    }
    C0[0] = 1.0;
    const double occ0 = 1.0;
    aim_wfn *comb_w = aim_wfn_create_gto(n_atoms, comb_Z, xyz, comb.n_sh, comb.sh_a, comb.sh_l, comb.sh_n, comb.exps,
                                         comb.cfs, 0, 1, 1, &occ0, C0);
    free(comb_Z); free(C0);
    aim_fci_sl_free(&comb);
    if (!comb_w) return AIM_ERR_NOMEM;
    const size_t t2 = (size_t)tot_nao * (size_t)tot_nao, t3 = t2 * (size_t)tot_nao;
    double *S_comb = (double *)calloc(t2, sizeof(double)), *T_comb = (double *)calloc(t2, sizeof(double));
    double *V_cl = (double *)calloc(t2, sizeof(double)), *D3_c = (double *)calloc(3u * t2, sizeof(double));
    double *eri_c = (double *)calloc(t2 * t2, sizeof(double));
    aim_ints *ints = aim_ints_create(comb_w);
    int32_t rc = (S_comb && T_comb && V_cl && D3_c && eri_c && ints) ? AIM_OK : AIM_ERR_NOMEM;
    if (rc == AIM_OK) rc = aim_md_int1e(comb_w, S_comb, T_comb, nq < n_atoms ? V_cl : NULL);
    if (rc == AIM_OK) rc = aim_md_int1e_multipole(comb_w, cfg->gauge_origin_bohr, 1, D3_c, NULL);
    if (rc == AIM_OK) rc = aim_ints_eri_dense(ctx, ints, AIM_INTS_TAU_DEFAULT, eri_c, NULL);
    aim_ints_destroy(ints);
    aim_wfn_destroy(comb_w);

    /* classical nuclei: repulsion and the field on their charge */
    const double M_tot = m_nuc_tot + 1.0;
    double Q_tot = -1.0, V_nn_cl = 0.0, class_dip[3] = {0.0, 0.0, 0.0}, class_field = 0.0;
    for (int32_t a = 0; a < n_atoms; ++a) Q_tot += Z[a];
    int is_quantum[16] = {0};
    for (int32_t iq = 0; iq < nq; ++iq) is_quantum[q_atoms[iq]] = 1;
    for (int32_t a = 0; a < n_atoms; ++a) {
        if (is_quantum[a]) continue;
        const double qa = cfg->clamped_bo ? Z[a] : Z[a] - m_arr[a] * Q_tot / M_tot;
        for (int ax = 0; ax < 3; ++ax) class_dip[ax] += qa * (xyz[3 * a + ax] - cfg->gauge_origin_bohr[ax]);
        for (int32_t b = a + 1; b < n_atoms; ++b) {
            if (is_quantum[b]) continue;
            const double dx = xyz[3 * a] - xyz[3 * b], dy = xyz[3 * a + 1] - xyz[3 * b + 1], dz = xyz[3 * a + 2] - xyz[3 * b + 2];
            V_nn_cl += Z[a] * Z[b] / sqrt(dx * dx + dy * dy + dz * dz);
        }
    }
    for (int ax = 0; ax < 3; ++ax) class_field -= cfg->e_field_au[ax] * class_dip[ax];

    /* per quantum nucleus: the orthonormal subspace and its one-body matrices */
    double *X_q[AIM_FCI_MAX_QUANTUM] = {NULL}, *h_q[AIM_FCI_MAX_QUANTUM] = {NULL}, *T_q[AIM_FCI_MAX_QUANTUM] = {NULL};
    double *d_q[AIM_FCI_MAX_QUANTUM] = {NULL};
    int32_t k_q[AIM_FCI_MAX_QUANTUM] = {0};
    double site_overlap_max = 0.0;
    for (int32_t iq = 0; iq < nq && rc == AIM_OK; ++iq) {
        const int32_t na = q_nao[iq], off = q_nao_off[iq];
        double *Sq = (double *)calloc((size_t)na * (size_t)na, sizeof(double));
        double *ev = (double *)calloc((size_t)na, sizeof(double));
        double *U = (double *)calloc((size_t)na * (size_t)na, sizeof(double));
        X_q[iq] = (double *)calloc((size_t)na * (size_t)na, sizeof(double));
        h_q[iq] = (double *)calloc((size_t)na * (size_t)na, sizeof(double));
        T_q[iq] = (double *)calloc((size_t)na * (size_t)na, sizeof(double));
        d_q[iq] = (double *)calloc(3u * (size_t)na * (size_t)na, sizeof(double));
        if (!Sq || !ev || !U || !X_q[iq] || !h_q[iq] || !T_q[iq] || !d_q[iq]) { free(Sq); free(ev); free(U); rc = AIM_ERR_NOMEM; break; }
        for (int32_t i = 0; i < na; ++i)
            for (int32_t j = 0; j < na; ++j) Sq[(size_t)i * (size_t)na + (size_t)j] = S_comb[(size_t)(off + i) * (size_t)tot_nao + (size_t)(off + j)];
        rc = aim_dsyev(na, Sq, ev, U);
        if (rc != AIM_OK || !(ev[na - 1] > 0.0)) { free(Sq); free(ev); free(U); if (rc == AIM_OK) rc = AIM_ERR_CONVERGE; break; }
        const double smax = ev[na - 1];
        int32_t kc = 0;
        for (int32_t k = 0; k < na; ++k) if (ev[k] > 1e-8 * smax) ++kc;
        k_q[iq] = kc;
        for (int32_t k = 0, c = 0; k < na; ++k) {
            if (ev[k] <= 1e-8 * smax) continue;
            const double inv = 1.0 / sqrt(ev[k]);
            for (int32_t i = 0; i < na; ++i) X_q[iq][(size_t)i * (size_t)kc + (size_t)c] = U[(size_t)i * (size_t)na + (size_t)k] * inv;
            ++c;
        }
        const double mq = m_arr[q_atoms[iq]];
        const double qs_eff = cfg->clamped_bo ? Z[q_atoms[iq]] : (Z[q_atoms[iq]] - (mq / M_tot) * Q_tot);
        for (int32_t i = 0; i < na; ++i)
            for (int32_t j = 0; j < na; ++j) Sq[(size_t)i * (size_t)na + (size_t)j] = T_comb[(size_t)(off + i) * (size_t)tot_nao + (size_t)(off + j)] / mq;
        rc = aim_dgemm(0, 0, na, kc, na, 1.0, Sq, X_q[iq], 0.0, U);
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, kc, kc, na, 1.0, X_q[iq], U, 0.0, T_q[iq]);
        for (int32_t i = 0; i < na; ++i)
            for (int32_t j = 0; j < na; ++j) {
                const size_t gi = (size_t)(off + i) * (size_t)tot_nao + (size_t)(off + j);
                Sq[(size_t)i * (size_t)na + (size_t)j] = T_comb[gi] / mq - Z[q_atoms[iq]] * V_cl[gi] -
                    qs_eff * (cfg->e_field_au[0] * D3_c[gi] + cfg->e_field_au[1] * D3_c[t2 + gi] + cfg->e_field_au[2] * D3_c[2 * t2 + gi]);
            }
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, na, kc, na, 1.0, Sq, X_q[iq], 0.0, U);
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, kc, kc, na, 1.0, X_q[iq], U, 0.0, h_q[iq]);
        for (int ax = 0; ax < 3 && rc == AIM_OK; ++ax) {
            for (int32_t i = 0; i < na; ++i)
                for (int32_t j = 0; j < na; ++j)
                    Sq[(size_t)i * (size_t)na + (size_t)j] = qs_eff * D3_c[(size_t)ax * t2 + (size_t)(off + i) * (size_t)tot_nao + (size_t)(off + j)];
            rc = aim_dgemm(0, 0, na, kc, na, 1.0, Sq, X_q[iq], 0.0, U);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, kc, kc, na, 1.0, X_q[iq], U, 0.0, d_q[iq] + (size_t)ax * (size_t)kc * (size_t)kc);
        }
        free(Sq); free(ev); free(U);
    }
    /* the exchange that a Hartree product leaves out is bounded by the overlap of functions on different sites */
    for (int32_t iq = 0; rc == AIM_OK && iq < nq; ++iq)
        for (int32_t jq = iq + 1; jq < nq; ++jq)
            for (int32_t a = 0; a < q_nao[iq]; ++a)
                for (int32_t b = 0; b < q_nao[jq]; ++b) {
                    const double s = fabs(S_comb[(size_t)(q_nao_off[iq] + a) * (size_t)tot_nao + (size_t)(q_nao_off[jq] + b)]);
                    if (s > site_overlap_max) site_overlap_max = s;
                }

    /* kernels: electron-nucleus V_eq[(p p')(a b)] = -Z <p p'|a b>, nucleus-nucleus V_ij[(a b)(c d)] = Z Z <a b|c d> */
    const size_t mee = (size_t)n_mo_e * (size_t)n_mo_e;
    double *V_eq[AIM_FCI_MAX_QUANTUM] = {NULL};
    double *V_qq[AIM_TP_MAX_PAIRS] = {NULL};
    int32_t pair_i[AIM_TP_MAX_PAIRS], pair_j[AIM_TP_MAX_PAIRS], n_qq = 0;
    double *tmp_ao = (double *)calloc((size_t)nao_e * (size_t)nao_e, sizeof(double));
    double *h_e = (double *)calloc(mee, sizeof(double));
    double *vcl_ao = (double *)calloc((size_t)nao_e * (size_t)nao_e, sizeof(double));
    double *vcl_work = (double *)calloc((size_t)nao_e * (size_t)n_mo_e, sizeof(double));
    if (rc == AIM_OK && (!tmp_ao || !h_e || !vcl_ao || !vcl_work)) rc = AIM_ERR_NOMEM;
    if (rc == AIM_OK) {
        for (int32_t i = 0; i < nao_e; ++i)
            for (int32_t j = 0; j < nao_e; ++j) vcl_ao[(size_t)i * (size_t)nao_e + (size_t)j] = V_cl[(size_t)i * (size_t)tot_nao + (size_t)j];
        rc = aim_dgemm(0, 0, nao_e, n_mo_e, nao_e, 1.0, vcl_ao, X_e, 0.0, vcl_work);
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, n_mo_e, n_mo_e, nao_e, 1.0, X_e, vcl_work, 0.0, h_e);
        for (int32_t p = 0; rc == AIM_OK && p < n_mo_e; ++p)
            for (int32_t q = 0; q < n_mo_e; ++q) {
                const size_t pq = (size_t)p * (size_t)n_mo_e + (size_t)q;
                const double ef = cfg->e_field_au[0] * d_mo_e[pq] + cfg->e_field_au[1] * d_mo_e[mee + pq] + cfg->e_field_au[2] * d_mo_e[2 * mee + pq];
                h_e[pq] += T_mo_e[pq] - ef;
            }
    }
    for (int32_t iq = 0; rc == AIM_OK && iq < nq; ++iq) {
        const int32_t k = k_q[iq];
        const size_t kk = (size_t)k * (size_t)k;
        V_eq[iq] = (double *)calloc(mee * kk, sizeof(double));
        if (!V_eq[iq]) { rc = AIM_ERR_NOMEM; break; }
        for (int32_t a = 0; a < k; ++a)
            for (int32_t b = a; b < k; ++b) {
                memset(tmp_ao, 0, (size_t)nao_e * (size_t)nao_e * sizeof(double));
                for (int32_t ia = 0; ia < q_nao[iq]; ++ia)
                    for (int32_t ib = 0; ib < q_nao[iq]; ++ib) {
                        const double wq = X_q[iq][(size_t)ia * (size_t)k + (size_t)a] * X_q[iq][(size_t)ib * (size_t)k + (size_t)b];
                        if (fabs(wq) < 1e-13) continue;
                        const size_t ab_off = (size_t)(q_nao_off[iq] + ia) * (size_t)tot_nao + (size_t)(q_nao_off[iq] + ib);
                        for (int32_t mu = 0; mu < nao_e; ++mu)
                            for (int32_t nu = mu; nu < nao_e; ++nu) {
                                const double e = eri_c[(size_t)mu * t3 + (size_t)nu * t2 + ab_off];
                                tmp_ao[(size_t)mu * (size_t)nao_e + (size_t)nu] += wq * e;
                                if (mu != nu) tmp_ao[(size_t)nu * (size_t)nao_e + (size_t)mu] += wq * e;
                            }
                    }
                for (int32_t p = 0; p < n_mo_e; ++p)
                    for (int32_t q = p; q < n_mo_e; ++q) {
                        double v = 0.0;
                        for (int32_t mu = 0; mu < nao_e; ++mu)
                            for (int32_t nu = 0; nu < nao_e; ++nu)
                                v += X_e[(size_t)mu * (size_t)n_mo_e + (size_t)p] * tmp_ao[(size_t)mu * (size_t)nao_e + (size_t)nu] *
                                     X_e[(size_t)nu * (size_t)n_mo_e + (size_t)q];
                        const double val = -Z[q_atoms[iq]] * v;
                        V_eq[iq][((size_t)p * (size_t)n_mo_e + (size_t)q) * kk + (size_t)a * (size_t)k + (size_t)b] = val;
                        V_eq[iq][((size_t)q * (size_t)n_mo_e + (size_t)p) * kk + (size_t)a * (size_t)k + (size_t)b] = val;
                        V_eq[iq][((size_t)p * (size_t)n_mo_e + (size_t)q) * kk + (size_t)b * (size_t)k + (size_t)a] = val;
                        V_eq[iq][((size_t)q * (size_t)n_mo_e + (size_t)p) * kk + (size_t)b * (size_t)k + (size_t)a] = val;
                    }
            }
    }
    for (int32_t iq = 0; rc == AIM_OK && iq < nq; ++iq)
        for (int32_t jq = iq + 1; rc == AIM_OK && jq < nq; ++jq) {
            const int32_t ki = k_q[iq], kj = k_q[jq];
            const size_t kkj = (size_t)kj * (size_t)kj;
            double *K = (double *)calloc((size_t)ki * (size_t)ki * kkj, sizeof(double));
            if (!K) { rc = AIM_ERR_NOMEM; break; }
            V_qq[n_qq] = K; pair_i[n_qq] = iq; pair_j[n_qq] = jq; ++n_qq;
            for (int32_t a = 0; a < ki; ++a)
                for (int32_t b = a; b < ki; ++b)
                    for (int32_t c = 0; c < kj; ++c)
                        for (int32_t d = c; d < kj; ++d) {
                            double v = 0.0;
                            for (int32_t ia = 0; ia < q_nao[iq]; ++ia)
                                for (int32_t ib = 0; ib < q_nao[iq]; ++ib) {
                                    const double w0 = X_q[iq][(size_t)ia * (size_t)ki + (size_t)a] * X_q[iq][(size_t)ib * (size_t)ki + (size_t)b];
                                    if (fabs(w0) < 1e-13) continue;
                                    for (int32_t ic = 0; ic < q_nao[jq]; ++ic)
                                        for (int32_t id = 0; id < q_nao[jq]; ++id) {
                                            const double w1 = X_q[jq][(size_t)ic * (size_t)kj + (size_t)c] * X_q[jq][(size_t)id * (size_t)kj + (size_t)d];
                                            v += w0 * w1 * eri_c[(size_t)(q_nao_off[iq] + ia) * t3 + (size_t)(q_nao_off[iq] + ib) * t2 +
                                                                 (size_t)(q_nao_off[jq] + ic) * (size_t)tot_nao + (size_t)(q_nao_off[jq] + id)];
                                        }
                                }
                            const double val = Z[q_atoms[iq]] * Z[q_atoms[jq]] * v;
                            K[((size_t)a * (size_t)ki + (size_t)b) * kkj + (size_t)c * (size_t)kj + (size_t)d] = val;
                            K[((size_t)b * (size_t)ki + (size_t)a) * kkj + (size_t)c * (size_t)kj + (size_t)d] = val;
                            K[((size_t)a * (size_t)ki + (size_t)b) * kkj + (size_t)d * (size_t)kj + (size_t)c] = val;
                            K[((size_t)b * (size_t)ki + (size_t)a) * kkj + (size_t)d * (size_t)kj + (size_t)c] = val;
                        }
        }
    free(eri_c); eri_c = NULL;

    /* the operator, its size and bytes, and the solve */
    aim_tp_operator op;
    memset(&op, 0, sizeof(op));
    op.n_species = nq + 1;
    op.dim_s[0] = n_mo_e;
    op.h_re[0] = h_e;
    for (int32_t iq = 0; iq < nq; ++iq) { op.dim_s[iq + 1] = k_q[iq]; op.h_re[iq + 1] = h_q[iq]; }
    for (int32_t iq = 0; iq < nq; ++iq) {
        op.pair_a[op.n_pairs] = 0; op.pair_b[op.n_pairs] = iq + 1; op.k_re[op.n_pairs] = V_eq[iq]; ++op.n_pairs;
    }
    for (int32_t k = 0; k < n_qq; ++k) {
        op.pair_a[op.n_pairs] = pair_i[k] + 1; op.pair_b[op.n_pairs] = pair_j[k] + 1; op.k_re[op.n_pairs] = V_qq[k]; ++op.n_pairs;
    }
    int64_t dim = 0;
    double bytes = 0.0;
    int32_t nr = (cfg->n_roots > 0 && cfg->n_roots <= 8) ? cfg->n_roots : 1;
    if (rc == AIM_OK) rc = aim_tp_dimension(&op, aim_tp_subspace_size(&op, nr), &dim, &bytes);
    if (rc == AIM_OK && (bytes + 8.0 * (double)(t2 * t2 + 6 * t2) > AIM_FCI_NEO_TP_MAX_BYTES)) {
        aim_error_detail_set("the tensor-product NEO-FCI space of dimension %lld needs about %.2f GB (cap %.0f GB)",
                             (long long)dim, (bytes + 8.0 * (double)(t2 * t2 + 6 * t2)) / 1073741824.0,
                             AIM_FCI_NEO_TP_MAX_BYTES / 1073741824.0);
        rc = AIM_ERR_RANGE;
    }
    if ((int64_t)nr > dim) nr = (int32_t)dim;
    double *vec = NULL, *evals = (double *)calloc((size_t)nr, sizeof(double));
    aim_tp_report rep;
    memset(&rep, 0, sizeof(rep));
    if (rc == AIM_OK) {
        vec = (double *)calloc((size_t)nr * (size_t)dim, sizeof(double));
        if (!vec || !evals) rc = AIM_ERR_NOMEM;
    }
    if (rc == AIM_OK) rc = aim_tp_lowest(&op, nr, 1e-9, 400, evals, vec, NULL, &rep);
    if (rc == AIM_OK) rc = aim_fci_alloc_roots(out, nr);
    if (rc == AIM_OK) {
        out->n_det = (int32_t)(dim > INT32_MAX ? INT32_MAX : dim);
        out->n_quantum_nuclei = nq;
        out->total_mass_me = M_tot;
        out->nuclear_repulsion_ha = V_nn_cl;
        out->nuclear_site_overlap_max = site_overlap_max;
        out->neo_solver_residual = rep.max_residual;
        for (int32_t r = 0; r < nr; ++r) out->energies_ha[r] = evals[r] + V_nn_cl + class_field;
        for (int i = 0; i < 9; ++i) out->alpha_sos_au[i] = NAN;
        for (int i = 0; i < 3; ++i) out->transition_dipole_01_au[i] = NAN;
        out->rel_energy_shift_ha = NAN;
        /* ground-state one-species densities */
        double *g_e = (double *)calloc(mee, sizeof(double)), *g_i = (double *)calloc(mee, sizeof(double));
        if (!g_e || !g_i) rc = AIM_ERR_NOMEM;
        double Te = 0.0, Tn = 0.0, dip[3] = {0.0, 0.0, 0.0};
        double *gq[AIM_FCI_MAX_QUANTUM] = {NULL};
        if (rc == AIM_OK) rc = aim_tp_marginal(&op, 0, vec, NULL, g_e, g_i);
        if (rc == AIM_OK) rc = aim_ddot((int32_t)mee, g_e, T_mo_e, &Te);
        for (int ax = 0; ax < 3 && rc == AIM_OK; ++ax) {
            double s = 0.0;
            rc = aim_ddot((int32_t)mee, g_e, d_mo_e + (size_t)ax * mee, &s);
            dip[ax] = s + class_dip[ax];
        }
        for (int32_t iq = 0; iq < nq && rc == AIM_OK; ++iq) {
            const int32_t k = k_q[iq];
            const size_t kk = (size_t)k * (size_t)k;
            gq[iq] = (double *)calloc(kk, sizeof(double));
            double *gqi = (double *)calloc(kk, sizeof(double));
            if (!gq[iq] || !gqi) { free(gqi); rc = AIM_ERR_NOMEM; break; }
            rc = aim_tp_marginal(&op, iq + 1, vec, NULL, gq[iq], gqi);
            free(gqi);
            double tn = 0.0;
            if (rc == AIM_OK) rc = aim_ddot((int32_t)kk, gq[iq], T_q[iq], &tn);
            Tn += tn;
            out->nuclear_species_kinetic_all_ha[iq] = tn;
            if (iq < 2) out->nuclear_species_kinetic_ha[iq] = tn;
            for (int ax = 0; ax < 3 && rc == AIM_OK; ++ax) {
                double s = 0.0;
                rc = aim_ddot((int32_t)kk, gq[iq], d_q[iq] + (size_t)ax * kk, &s);
                dip[ax] += s;
            }
        }
        out->electronic_kinetic_ha = Te;
        out->nuclear_kinetic_ha = Tn;
        for (int ax = 0; ax < 3; ++ax) out->dipole_au[ax] = dip[ax];
        /* the electronic density as natural orbitals of the traced one-matrix, and the species of the MC state */
        double *occ_s = (double *)calloc((size_t)n_mo_e, sizeof(double)), *no_ev = (double *)calloc((size_t)n_mo_e, sizeof(double));
        double *no_U = (double *)calloc(mee, sizeof(double)), *C_mo_e = (double *)calloc((size_t)n_mo_e * (size_t)nao_e, sizeof(double));
        if (rc == AIM_OK) rc = (occ_s && no_ev && no_U && C_mo_e) ? aim_dsyev(n_mo_e, g_e, no_ev, no_U) : AIM_ERR_NOMEM;
        if (rc == AIM_OK) rc = aim_fci_no_to_ao(n_mo_e, nao_e, X_e, no_ev, no_U, occ_s, C_mo_e);
        if (rc == AIM_OK) {
            out->root_wfn[0] = aim_wfn_create_gto(n_atoms, Z, xyz, e_sl->n_sh, e_sl->sh_a, e_sl->sh_l, e_sl->sh_n,
                                                  e_sl->exps, e_sl->cfs, 0, 1, n_mo_e, occ_s, C_mo_e);
            if (!out->root_wfn[0]) rc = AIM_ERR_NOMEM;
            else out->cusp_slope_ratio = aim_fci_measure_cusp_ratio(out->root_wfn[0], xyz, Z[0]);
        }
        free(occ_s); free(no_ev); free(no_U); free(C_mo_e);
        if (rc == AIM_OK) {
            int32_t mc_st = AIM_OK;
            aim_mc_state *mcs = aim_mc_state_create("lab_pinned", AIM_MC_NORM_PARTICLE_COUNTING, &mc_st);
            rc = (mcs && mc_st == AIM_OK) ? aim_mc_state_attach_electrons_wfn(mcs, out->root_wfn[0]) : (mc_st != AIM_OK ? mc_st : AIM_ERR_NOMEM);
            for (int32_t iq = 0; iq < nq && rc == AIM_OK; ++iq) {
                const int32_t a_idx = q_atoms[iq], na = q_nao[iq], kq = k_q[iq];
                const char *sym = (fabs(m_arr[a_idx] - AIM_M_DEUTERON_AU) < 200.0) ? "D" : "H";
                double *Cq_ao = (double *)calloc((size_t)kq * (size_t)na, sizeof(double)), *oq = (double *)calloc((size_t)kq, sizeof(double));
                double *qe = (double *)calloc((size_t)kq, sizeof(double)), *qU = (double *)calloc((size_t)kq * (size_t)kq, sizeof(double));
                rc = (Cq_ao && oq && qe && qU) ? aim_dsyev(kq, gq[iq], qe, qU) : AIM_ERR_NOMEM;
                if (rc == AIM_OK) rc = aim_fci_no_to_ao(kq, na, X_q[iq], qe, qU, oq, Cq_ao);
                aim_fci_shell_list qsl = {0};
                const int have = rc == AIM_OK && aim_fci_sl_init(&qsl, 16, 32);
                if (have) aim_fci_add_neo_shells(&qsl, 0, nb_name, m_arr[a_idx]);
                double one_z = 1.0, dummy_o = 1.0;
                double *dc = (double *)calloc((size_t)na, sizeof(double));
                aim_wfn *qw = NULL;
                if (have && qsl.status == AIM_OK && dc) {
                    dc[0] = 1.0;
                    qw = aim_wfn_create_gto(1, &one_z, xyz + 3 * a_idx, qsl.n_sh, qsl.sh_a, qsl.sh_l, qsl.sh_n, qsl.exps, qsl.cfs, 0, 1, 1, &dummy_o, dc);
                }
                if (rc == AIM_OK && qw && qw->nao >= na) {
                    const int32_t n_pr = qw->ao_term_off[na];
                    double *c_pos = (double *)calloc((size_t)n_pr * 3u, sizeof(double));
                    int32_t *ptyp = (int32_t *)calloc((size_t)n_pr, sizeof(int32_t));
                    double *pexp = (double *)calloc((size_t)n_pr, sizeof(double));
                    double *Cq_prim = (double *)calloc((size_t)kq * (size_t)n_pr, sizeof(double));
                    if (c_pos && ptyp && pexp && Cq_prim && n_pr > 0) {
                        for (int32_t mu = 0; mu < na; ++mu)
                            for (int32_t t = qw->ao_term_off[mu]; t < qw->ao_term_off[mu + 1]; ++t) {
                                const aim_prim_term *trm = &qw->terms[t];
                                memcpy(c_pos + 3 * t, trm->center, 3 * sizeof(double));
                                pexp[t] = trm->alpha;
                                const int32_t kt = aim_lxyz_to_keith_type(trm->exp_xyz[0], trm->exp_xyz[1], trm->exp_xyz[2]);
                                ptyp[t] = kt > 0 ? kt : 1;
                                for (int32_t k = 0; k < kq; ++k)
                                    Cq_prim[(size_t)k * (size_t)n_pr + (size_t)t] = Cq_ao[(size_t)k * (size_t)na + (size_t)mu] * trm->weight;
                            }
                        /* three or four sites: distinguishable species, a Hartree product (the legacy labels of one and two
                         * are kept for them) */
                        rc = aim_mc_state_add_species_gto(mcs, sym, m_arr[a_idx], 1.0, *sym == 'D' ? 1.0 : 0.5,
                                                          nq <= 2 ? (*sym == 'D' ? AIM_MC_BOSON : AIM_MC_FERMION)
                                                                  : AIM_MC_DISTINGUISHABLE,
                                                          1.0, n_pr, c_pos, ptyp, pexp, kq, oq, Cq_prim, NULL);
                    } else {
                        rc = AIM_ERR_NOMEM;
                    }
                    free(c_pos); free(ptyp); free(pexp); free(Cq_prim);
                } else if (rc == AIM_OK) {
                    rc = AIM_ERR_NOMEM;
                }
                if (qw) aim_wfn_destroy(qw);
                free(dc);
                if (have) aim_fci_sl_free(&qsl);
                free(Cq_ao); free(oq); free(qe); free(qU);
            }
            if (rc == AIM_OK) out->mc_state = mcs;
            else aim_mc_state_destroy(mcs);
        }
        for (int32_t iq = 0; iq < nq; ++iq) free(gq[iq]);
        free(g_e); free(g_i);
    }
    free(vec); free(evals);
    free(tmp_ao); free(h_e); free(vcl_ao); free(vcl_work);
    for (int32_t iq = 0; iq < nq; ++iq) { free(V_eq[iq]); free(X_q[iq]); free(h_q[iq]); free(T_q[iq]); free(d_q[iq]); }
    for (int32_t k = 0; k < n_qq; ++k) free(V_qq[k]);
    free(V_cl); free(S_comb); free(T_comb); free(D3_c); free(eri_c);
    return rc;
}

static void aim_fci_apply_op1_det(
    int32_t n_det, int32_t nb_str, int32_t n_mo,
    const uint64_t *a_str, const uint64_t *b_str,
    const double *o_mo, const double *v, double *out)
{
    memset(out, 0, (size_t)n_det * sizeof(double));
    for (int32_t I = 0; I < n_det; ++I) {
        const double vi = v[I];
        if (fabs(vi) < 1e-18) continue;
        uint64_t a1 = a_str[I / nb_str], b1 = b_str[I % nb_str];
        for (int32_t J = 0; J < n_det; ++J) {
            uint64_t a2 = a_str[J / nb_str], b2 = b_str[J % nb_str];
            double val = 0.0;
            if (I == J) {
                for (int p = 0; p < n_mo; ++p) {
                    int cnt = (int)((a1 >> p) & 1ULL) + (int)((b1 >> p) & 1ULL);
                    if (cnt) val += (double)cnt * o_mo[(size_t)p * (size_t)n_mo + (size_t)p];
                }
            } else {
                int p = 0, q = 0, ph = 0;
                if (b1 == b2) ph = aim_fci_diff1_phase(a1, a2, &p, &q);
                else if (a1 == a2) ph = aim_fci_diff1_phase(b1, b2, &p, &q);
                if (ph != 0) val = (double)ph * o_mo[(size_t)p * (size_t)n_mo + (size_t)q];
            }
            out[J] += val * vi;
        }
    }
}

static void aim_fci_accum_sym_rdm1_det(
    int32_t n_det, int32_t nb_str, int32_t n_mo,
    const uint64_t *a_str, const uint64_t *b_str,
    const double *u, const double *v, double scale, double *gamma_mo)
{
    for (int32_t I = 0; I < n_det; ++I) {
        double uI = u[I], vI = v[I];
        if (fabs(uI) < 1e-18 && fabs(vI) < 1e-18) continue;
        uint64_t a1 = a_str[I / nb_str], b1 = b_str[I % nb_str];
        for (int p = 0; p < n_mo; ++p) {
            int cnt = (int)((a1 >> p) & 1ULL) + (int)((b1 >> p) & 1ULL);
            if (cnt) gamma_mo[(size_t)p * (size_t)n_mo + (size_t)p] += scale * (double)cnt * uI * vI;
        }
        for (int32_t J = I + 1; J < n_det; ++J) {
            double uv = 0.5 * scale * (uI * v[J] + vI * u[J]);
            if (fabs(uv) < 1e-22) continue;
            uint64_t a2 = a_str[J / nb_str], b2 = b_str[J % nb_str];
            int p = 0, q = 0, ph = 0;
            if (b1 == b2) ph = aim_fci_diff1_phase(a1, a2, &p, &q);
            else if (a1 == a2) ph = aim_fci_diff1_phase(b1, b2, &p, &q);
            if (ph != 0) {
                double val = (double)ph * uv;
                gamma_mo[(size_t)p * (size_t)n_mo + (size_t)q] += val;
                gamma_mo[(size_t)q * (size_t)n_mo + (size_t)p] += val;
            }
        }
    }
}

static int32_t aim_run_fci_with_rspt(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *nuclear_masses_me,
    const double *atom_xyz_bohr,
    const aim_fci_config *cfg_in,
    aim_fci_rspt_data *rspt,
    aim_fci_result *out)
{
    if (n_atoms <= 0 || !nuclear_charges || !atom_xyz_bohr || !out) return AIM_ERR_ARG;
    aim_error_detail_clear();
    aim_fci_config cfg;
    if (cfg_in) cfg = *cfg_in;
    else {
        aim_fci_config_default(&cfg);
        if (ctx) {
            if (aim_ctx_param_is_set_key(ctx, "fci.charge"))
                cfg.net_charge = (int32_t)aim_ctx_param_i64_or(ctx, "fci.charge", cfg.net_charge);
            if (aim_ctx_param_is_set_key(ctx, "fci.multiplicity"))
                cfg.multiplicity = (int32_t)aim_ctx_param_i64_or(ctx, "fci.multiplicity", cfg.multiplicity);
            if (aim_ctx_param_is_set_key(ctx, "fci.n_roots"))
                cfg.n_roots = (int32_t)aim_ctx_param_i64_or(ctx, "fci.n_roots", cfg.n_roots);
            if (aim_ctx_param_is_set_key(ctx, "fci.c_au"))
                cfg.c_au = aim_ctx_param_f64_or(ctx, "fci.c_au", cfg.c_au);
            if (aim_ctx_param_is_set_key(ctx, "fci.finite_nucleus"))
                cfg.finite_nucleus = (aim_ctx_param_i64_or(ctx, "fci.finite_nucleus", cfg.finite_nucleus) != 0);
        }
    }
    if (ctx && cfg.n_roots <= 0 && aim_ctx_param_is_set_key(ctx, "fci.n_roots")) {
        cfg.n_roots = (int32_t)aim_ctx_param_i64_or(ctx, "fci.n_roots", 1);
    }

    memset(out, 0, sizeof(*out));
    out->two_rdm_energy_err_ha = NAN;
    out->rel_energy_shift_ha = NAN;
    for (int32_t i = 0; i < 2; ++i) {
        out->nmr_sigma_iso_ppm[i] = NAN;
        out->nmr_sigma_dia_ppm[i] = NAN;
    }
    aim_fci_shell_list sl;
    int32_t n_protons = 0;
    double electrons = -(double)cfg.net_charge;
    if (cfg.multiplicity < 0 || cfg.n_roots < 0 || cfg.n_roots > AIM_FCI_MAX_ROOTS) return AIM_ERR_ARG;
    if (cfg.template_basis_wfn && (cfg.template_basis_wfn->n_atoms != n_atoms || cfg.template_basis_wfn->nao < 1 ||
        cfg.template_basis_wfn->nao > AIM_MAX_SQUARE || !cfg.template_basis_wfn->terms || !cfg.template_basis_wfn->ao_term_off))
        return AIM_ERR_ARG;
    if (n_atoms > INT32_MAX / 64) return AIM_ERR_RANGE;
    if (!aim_coords_ok(atom_xyz_bohr, (size_t)n_atoms * 3) ||
        !aim_all_finite(cfg.e_field_au, 3) || !aim_all_finite(cfg.b_field_au, 3) ||
        !aim_all_finite(cfg.gauge_origin_bohr, 3) || (isnan(cfg.c_au) || cfg.c_au == -INFINITY)) return AIM_ERR_ARG;
    for (int32_t a = 0; a < n_atoms; ++a) {
        double z = nuclear_charges[a];
        if (!isfinite(z) || z < 0.0 || (nuclear_masses_me && isinf(nuclear_masses_me[a]))) return AIM_ERR_ARG;
        if (!cfg.template_basis_wfn && !aim_fci_basis_find(cfg.basis_name, z)) return AIM_ERR_UNSUPPORTED;
        if (!cfg.clamped_bo && z != 1.0 && (!nuclear_masses_me || !(nuclear_masses_me[a] > 0.0))) return AIM_ERR_ARG;
        electrons += z;
        if (z == 1.0) ++n_protons;
        for (int32_t b = 0; b < a; ++b) {
            if (atom_xyz_bohr[3*a] == atom_xyz_bohr[3*b] &&
                atom_xyz_bohr[3*a+1] == atom_xyz_bohr[3*b+1] &&
                atom_xyz_bohr[3*a+2] == atom_xyz_bohr[3*b+2]) return AIM_ERR_ARG;
        }
    }
    if (electrons < 1.0 || electrons > 124.0 || fabs(electrons - round(electrons)) > 1e-8) return AIM_ERR_RANGE;
    if (cfg.enable_neo_fci && (electrons != 1.0 || n_protons < 1 || n_atoms > 16 || cfg.template_basis_wfn))
        return AIM_ERR_UNSUPPORTED;
    /* the first Z == 1 atoms are the quantum nuclei; with the relativistic spinor route (every atom quantum, at most two) the
     * limit is the one of aim_run_qrel_neo_fci_internal. Beyond AIM_FCI_MAX_QUANTUM the extra protons stay classical. */
    if (cfg.enable_neo_fci && n_protons > AIM_FCI_MAX_QUANTUM && cfg.enable_relativistic == AIM_FCI_REL_NONE) {
        aim_error_detail_set("the tensor-product NEO-FCI carries at most %d quantum nuclei (the molecule has %d Z = 1 atoms)",
                             (int)AIM_FCI_MAX_QUANTUM, (int)n_protons);
        return AIM_ERR_UNSUPPORTED;
    }
    /* The multielectron internal kinetic operator also contains pairwise
     * mass polarization. The single-electron reduction does not apply. */
    if (!cfg.clamped_bo && !cfg.enable_neo_fci && electrons != 1.0) return AIM_ERR_UNSUPPORTED;
    /* Relativity without quantum nuclei is the clamped one-electron Dirac problem (the J^0 corner of the theory with
     * every term of the operator on): lab-frame classical nuclei, one electron in the positive-energy RKB spinor span.
     * Each refusal below says what it is and why, so that no unsupported request fails without a name. */
    const int clamped_dirac = cfg.enable_relativistic && !cfg.enable_neo_fci;
    if (clamped_dirac) {
        const char *why = NULL;
        if (cfg.enable_relativistic != AIM_FCI_REL_DIRAC_COULOMB_GAUNT && cfg.enable_relativistic != AIM_FCI_REL_RKB_LL &&
            cfg.enable_relativistic != AIM_FCI_REL_DIRAC_COULOMB_BREIT)
            return AIM_ERR_ARG;
        if (electrons != 1.0)
            why = "relativistic FCI without quantum nuclei is the clamped one-electron Dirac problem; the electron "
                  "count must be one (the many-electron no-pair operator is the KR-GASSCF engine)";
        else if (!cfg.clamped_bo)
            why = "the clamped one-electron Dirac problem has lab-frame nuclei (clamped_bo = 1); centre-of-mass "
                  "effective charges belong to the nonrelativistic reduction";
        else if (cfg.b_field_au[0] != 0.0 || cfg.b_field_au[1] != 0.0 || cfg.b_field_au[2] != 0.0)
            why = "a magnetic field on the Dirac route needs a magnetically balanced small-component basis (London "
                  "orbitals for the large and small components) and four-component London evaluators; neither exists "
                  "(CONVENTIONS.md 4.12, london_spinor_unsupported). The field-free positive-energy projector would "
                  "lose the diamagnetic term, so the request is refused rather than approximated";
        if (why) {
            aim_error_detail_set("%s", why);
            return AIM_ERR_UNSUPPORTED;
        }
    }
    /* A uniform magnetic field on the nonrelativistic route: London orbitals, for the problem that they are implemented for,
     * one electron of lab-frame classical nuclei (the integrals are those of aim_london.c). Everything else is refused by
     * name: the many-electron determinant needs complex orbitals and London two-electron integrals; the quantum species
     * carry the phases of their own charge (CONVENTIONS.md 4.12, london_multicomponent_unsupported). */
    const int field_b = cfg.b_field_au[0] != 0.0 || cfg.b_field_au[1] != 0.0 || cfg.b_field_au[2] != 0.0;
    const int london_one = !cfg.enable_relativistic && !cfg.enable_neo_fci && field_b && electrons == 1.0 && cfg.clamped_bo;
    if (!cfg.enable_relativistic && field_b && !london_one) {
        aim_error_detail_set("%s", cfg.enable_neo_fci
            ? "london_multicomponent_unsupported: the quantum species carry the phases of their own charge, so the "
              "multicomponent NEO-FCI has no London orbitals"
            : (electrons != 1.0
                ? "a magnetic field on a many-electron CI needs complex determinants and London two-electron integrals, "
                  "which are not implemented; the London route is one electron"
                : "the London route has lab-frame classical nuclei (clamped_bo = 1)"));
        return AIM_ERR_UNSUPPORTED;
    }
    if (cfg.enable_neo_fci && !aim_fci_neo_basis_ok(cfg.neo_basis_name)) return AIM_ERR_UNSUPPORTED;
    const int needs_dense_pair_tensor = cfg.enable_neo_fci || (!cfg.template_basis_wfn && electrons > 1.0);
    int32_t dense_basis_rc = aim_fci_dense_pair_basis_check(n_atoms, nuclear_charges, cfg.basis_name,
                                                            needs_dense_pair_tensor);
    if (dense_basis_rc != AIM_OK) return dense_basis_rc;
    aim_wfn *seed = aim_fci_build_basis_shells(n_atoms, nuclear_charges, atom_xyz_bohr, cfg.basis_name, cfg.template_basis_wfn, &sl);
    if (!seed) return AIM_ERR_NOMEM;

    int32_t nao = seed->nao;
    double z_sum = 0.0, m_nuc = 0.0;
    for (int32_t a = 0; a < n_atoms; ++a) {
        z_sum += nuclear_charges[a];
        m_nuc += (nuclear_masses_me && nuclear_masses_me[a] > 0.0)
               ? nuclear_masses_me[a]
               : (nuclear_charges[a] == 1.0 ? AIM_M_PROTON_AU : NAN);
    }
    int32_t n_elec = (int32_t)lround(electrons);
    if (n_elec <= 0) { aim_wfn_destroy(seed); aim_fci_sl_free(&sl); return AIM_ERR_ARG; }
    int32_t mult = (cfg.multiplicity > 0) ? cfg.multiplicity : ((n_elec & 1) ? 2 : 1);
    int32_t n_open = mult - 1;
    if (n_open > n_elec || ((n_elec - n_open) & 1) != 0) {
        aim_wfn_destroy(seed); aim_fci_sl_free(&sl); return AIM_ERR_ARG;
    }
    int32_t n_beta = (n_elec - n_open) / 2;
    int32_t n_alpha = n_beta + n_open;

    double M_tot = m_nuc + (double)n_elec;
    double Q_tot = z_sum - (double)n_elec;
    double qe_eff = cfg.clamped_bo ? -1.0 : (-1.0 - Q_tot / M_tot);
    double kin_scale = (cfg.clamped_bo || cfg.enable_neo_fci) ? 1.0 : (1.0 + 1.0 / m_nuc);

    size_t n2 = (size_t)nao * (size_t)nao;
    double *S_ao = (double *)calloc(n2, sizeof(double));
    double *T_ao = (double *)calloc(n2, sizeof(double));
    double *V_ao = (double *)calloc(n2, sizeof(double));
    double *D3_ao = (double *)calloc(3u * n2, sizeof(double));
    if (!S_ao || !T_ao || !V_ao || !D3_ao) {
        free(S_ao); free(T_ao); free(V_ao); free(D3_ao);
        aim_wfn_destroy(seed);
        aim_fci_sl_free(&sl);
        return AIM_ERR_NOMEM;
    }
    const double *Dx_ao = D3_ao, *Dy_ao = D3_ao + n2, *Dz_ao = D3_ao + 2u * n2;
    int32_t rc = aim_md_int1e(seed, S_ao, T_ao, V_ao);
    if (rc == AIM_OK) {
        rc = aim_md_int1e_multipole(seed, cfg.gauge_origin_bohr, 1, D3_ao, NULL);
    }
    if (rc != AIM_OK) {
        free(S_ao); free(T_ao); free(V_ao); free(D3_ao);
        aim_wfn_destroy(seed);
        aim_fci_sl_free(&sl);
        return rc;
    }

    double *ev_s = (double *)calloc((size_t)nao, sizeof(double));
    double *U_s  = (double *)calloc(n2, sizeof(double));
    if (!ev_s || !U_s) {
        free(ev_s); free(U_s);
        free(S_ao); free(T_ao); free(V_ao); free(D3_ao);
        aim_wfn_destroy(seed);
        aim_fci_sl_free(&sl);
        return AIM_ERR_NOMEM;
    }
    rc = aim_dsyev(nao, S_ao, ev_s, U_s);
    double smax = ev_s[nao - 1];
    int32_t n_mo = 0;
    for (int32_t k = 0; k < nao; ++k) if (ev_s[k] > 1e-8 * smax) ++n_mo;
    if (rc == AIM_OK && (!isfinite(smax) || !(smax > 0.0) || n_mo < n_alpha))
        rc = AIM_ERR_CONVERGE;
    if (rc == AIM_OK && n_elec >= 2) rc = aim_fci_dense_eri_workspace_check(nao, n_mo);
    double *X = (rc == AIM_OK) ? (double *)calloc((size_t)nao * (size_t)n_mo, sizeof(double)) : NULL;
    if (!X || rc != AIM_OK) {
        free(X); free(ev_s); free(U_s);
        free(S_ao); free(T_ao); free(V_ao); free(D3_ao);
        aim_wfn_destroy(seed);
        aim_fci_sl_free(&sl);
        return (rc != AIM_OK) ? rc : AIM_ERR_NOMEM;
    }
    for (int32_t k = 0, c = 0; k < nao; ++k) {
        if (ev_s[k] <= 1e-8 * smax) continue;
        double inv = 1.0 / sqrt(ev_s[k]);
        for (int32_t i = 0; i < nao; ++i) X[(size_t)i * (size_t)n_mo + (size_t)c] = U_s[(size_t)i * (size_t)nao + (size_t)k] * inv;
        ++c;
    }
    free(ev_s); free(U_s);

    size_t m2 = (size_t)n_mo * (size_t)n_mo;
    double *T_mo = (double *)calloc(m2, sizeof(double));
    double *h_mo = (double *)calloc(m2, sizeof(double));
    double *d_mo = (double *)calloc(3u * m2, sizeof(double));
    if (!T_mo || !h_mo || !d_mo) {
        free(T_mo); free(h_mo); free(d_mo); free(X);
        free(S_ao); free(T_ao); free(V_ao); free(D3_ao);
        aim_wfn_destroy(seed);
        aim_fci_sl_free(&sl);
        return AIM_ERR_NOMEM;
    }

    for (int32_t p = 0; p < n_mo; ++p) {
        for (int32_t q = p; q < n_mo; ++q) {
            double t = 0.0, v = 0.0, dx = 0.0, dy = 0.0, dz = 0.0;
            for (int32_t i = 0; i < nao; ++i) {
                double xip = X[(size_t)i * (size_t)n_mo + (size_t)p];
                for (int32_t j = 0; j < nao; ++j) {
                    double fac = xip * X[(size_t)j * (size_t)n_mo + (size_t)q];
                    size_t ij = (size_t)i * (size_t)nao + (size_t)j;
                    t  += fac * kin_scale * T_ao[ij];
                    v  += fac * V_ao[ij];
                    dx += fac * qe_eff * Dx_ao[ij];
                    dy += fac * qe_eff * Dy_ao[ij];
                    dz += fac * qe_eff * Dz_ao[ij];
                }
            }
            size_t pq = (size_t)p * (size_t)n_mo + (size_t)q;
            size_t qp = (size_t)q * (size_t)n_mo + (size_t)p;
            T_mo[pq] = T_mo[qp] = t;
            d_mo[0 * m2 + pq] = d_mo[0 * m2 + qp] = dx;
            d_mo[1 * m2 + pq] = d_mo[1 * m2 + qp] = dy;
            d_mo[2 * m2 + pq] = d_mo[2 * m2 + qp] = dz;
            double hpq = t + v - (cfg.e_field_au[0] * dx + cfg.e_field_au[1] * dy + cfg.e_field_au[2] * dz);
            h_mo[pq] = h_mo[qp] = hpq;
        }
    }

    double V_nn = 0.0, E_nuc_f = 0.0, d_nuc[3] = {0.0, 0.0, 0.0};
    for (int32_t a = 0; a < n_atoms; ++a) {
        double ma = (nuclear_masses_me && nuclear_masses_me[a] > 0.0)
                  ? nuclear_masses_me[a]
                  : (nuclear_charges[a] == 1.0 ? AIM_M_PROTON_AU : NAN);
        double qa_eff = cfg.clamped_bo ? nuclear_charges[a] : (nuclear_charges[a] - (ma / M_tot) * Q_tot);
        double rx = atom_xyz_bohr[3 * a + 0] - cfg.gauge_origin_bohr[0];
        double ry = atom_xyz_bohr[3 * a + 1] - cfg.gauge_origin_bohr[1];
        double rz = atom_xyz_bohr[3 * a + 2] - cfg.gauge_origin_bohr[2];
        d_nuc[0] += qa_eff * rx; d_nuc[1] += qa_eff * ry; d_nuc[2] += qa_eff * rz;
        E_nuc_f -= qa_eff * (cfg.e_field_au[0] * rx + cfg.e_field_au[1] * ry + cfg.e_field_au[2] * rz);
        for (int32_t b = a + 1; b < n_atoms; ++b) {
            double dx = atom_xyz_bohr[3 * a] - atom_xyz_bohr[3 * b];
            double dy = atom_xyz_bohr[3 * a + 1] - atom_xyz_bohr[3 * b + 1];
            double dz = atom_xyz_bohr[3 * a + 2] - atom_xyz_bohr[3 * b + 2];
            V_nn += nuclear_charges[a] * nuclear_charges[b] / sqrt(dx * dx + dy * dy + dz * dz);
        }
    }
    double E_core = V_nn + E_nuc_f;

    out->nao = nao;
    out->n_mo = n_mo;
    out->n_alpha = n_alpha;
    out->n_beta = n_beta;
    out->total_mass_me = M_tot;
    out->net_charge_au = Q_tot;

    if (london_one) {
        rc = aim_run_london_nr_internal(ctx, n_atoms, nuclear_charges, atom_xyz_bohr, &cfg, seed, E_core, V_nn, d_nuc, out);
        if (rc != AIM_OK) aim_fci_result_free(out);
        free(T_mo); free(h_mo); free(d_mo); free(X);
        free(S_ao); free(T_ao); free(V_ao); free(D3_ao);
        aim_wfn_destroy(seed);
        aim_fci_sl_free(&sl);
        return rc;
    }

    if (clamped_dirac) {
        /* The electronic spinor space includes both spin projections. */
        out->n_alpha = -1;
        out->n_beta = -1;
        rc = aim_run_clamped_dirac_internal(
            ctx, n_atoms, nuclear_charges, nuclear_masses_me, atom_xyz_bohr,
            &cfg, seed, X, n_mo, T_ao, E_core, V_nn, d_nuc, out);
        if (rc != AIM_OK) aim_fci_result_free(out);
        free(T_mo); free(h_mo); free(d_mo); free(X);
        free(S_ao); free(T_ao); free(V_ao); free(D3_ao);
        aim_wfn_destroy(seed);
        aim_fci_sl_free(&sl);
        return rc;
    }

    if (cfg.enable_neo_fci && cfg.enable_relativistic && n_elec == 1) {
        /* The electronic spinor space includes both spin projections. */
        out->n_alpha = -1;
        out->n_beta = -1;
        rc = aim_run_qrel_neo_fci_internal(
            ctx, n_atoms, nuclear_charges, nuclear_masses_me, atom_xyz_bohr,
            &cfg, seed, &sl, X, n_mo, d_mo, out);
        if (rc != AIM_OK) aim_fci_result_free(out);
        free(T_mo); free(h_mo); free(d_mo); free(X);
        free(S_ao); free(T_ao); free(V_ao); free(D3_ao);
        aim_wfn_destroy(seed);
        aim_fci_sl_free(&sl);
        return rc;
    }

    if (cfg.enable_neo_fci && n_elec == 1 && !cfg.enable_relativistic &&
        (n_protons > 2 || cfg.neo_solver == 1)) {
        /* three or four quantum nuclei (or the matrix-free cross-check of the dense route) */
        if (rspt) {
            aim_error_detail_set("the Rayleigh-Schrodinger response data are available for one or two quantum nuclei only");
            rc = AIM_ERR_UNSUPPORTED;
        } else {
            rc = aim_run_neo_fci_nq_internal(ctx, n_atoms, nuclear_charges, nuclear_masses_me, atom_xyz_bohr, &cfg, seed,
                                             &sl, X, n_mo, d_mo, T_mo, out);
        }
        if (rc != AIM_OK) aim_fci_result_free(out);
        free(T_mo); free(h_mo); free(d_mo); free(X);
        free(S_ao); free(T_ao); free(V_ao); free(D3_ao);
        aim_wfn_destroy(seed);
        aim_fci_sl_free(&sl);
        return rc;
    }

    if (cfg.enable_neo_fci && n_elec == 1) {
        if (rspt) {
            rspt->qe_eff = qe_eff;
            rspt->kin_scale = kin_scale;
        }
        rc = aim_run_neo_fci_internal(
            ctx, n_atoms, nuclear_charges, nuclear_masses_me, atom_xyz_bohr,
            &cfg, seed, &sl, X, n_mo, h_mo, d_mo, T_mo, E_core, rspt, out);
        if (rc != AIM_OK) {
            aim_fci_result_free(out);
            aim_fci_rspt_free(rspt);
        }
        free(T_mo); free(h_mo); free(d_mo); free(X);
        free(S_ao); free(T_ao); free(V_ao); free(D3_ao);
        aim_wfn_destroy(seed);
        aim_fci_sl_free(&sl);
        return rc;
    }

    /* Reject over-capacity CI spaces before allocating or transforming ERIs. */
    uint64_t a_str[2048], b_str[2048];
    int na_str = 0, nb_str = 0;
    aim_fci_gen_strings(n_mo, n_alpha, 2048, a_str, &na_str);
    aim_fci_gen_strings(n_mo, n_beta, 2048, b_str, &nb_str);
    if (na_str <= 0 || nb_str <= 0 || na_str > 2048 / nb_str ||
        (n_elec > 1 && n2 > SIZE_MAX / sizeof(double) / n2)) {
        free(T_mo); free(h_mo); free(d_mo); free(X);
        free(S_ao); free(T_ao); free(V_ao); free(D3_ao);
        aim_wfn_destroy(seed); aim_fci_sl_free(&sl);
        return AIM_ERR_RANGE;
    }
    int32_t n_det = na_str * nb_str;

    /* Two-electron MO integrals (when n_elec >= 2) */
    double *eri_mo = NULL;
    if (n_elec >= 2) {
        aim_ints *ints = aim_ints_create(seed);
        double *eri_ao = (double *)calloc(n2 * n2, sizeof(double));
        eri_mo = (double *)calloc(m2 * m2, sizeof(double));
        if (!ints || !eri_ao || !eri_mo) {
            aim_ints_destroy(ints); free(eri_ao); free(eri_mo);
            free(T_mo); free(h_mo); free(d_mo); free(X);
            free(S_ao); free(T_ao); free(V_ao); free(D3_ao);
            aim_wfn_destroy(seed);
            aim_fci_sl_free(&sl);
            return AIM_ERR_NOMEM;
        }
        rc = aim_ints_eri_dense(ctx, ints, AIM_INTS_TAU_DEFAULT, eri_ao, NULL);
        aim_ints_destroy(ints);
        if (rc == AIM_OK) {
            rc = aim_fci_transform_eri_4idx(nao, n_mo, X, eri_ao, eri_mo);
        }
        free(eri_ao);
        if (rc != AIM_OK) {
            free(eri_mo);
            free(T_mo); free(h_mo); free(d_mo); free(X);
            free(S_ao); free(T_ao); free(V_ao); free(D3_ao);
            aim_wfn_destroy(seed);
            aim_fci_sl_free(&sl);
            return rc;
        }
    }

    double *H = (double *)calloc((size_t)n_det * (size_t)n_det, sizeof(double));
    double *ev = (double *)calloc((size_t)n_det, sizeof(double));
    double *U  = (double *)calloc((size_t)n_det * (size_t)n_det, sizeof(double));
    if (!H || !ev || !U) {
        free(H); free(ev); free(U); free(eri_mo);
        free(T_mo); free(h_mo); free(d_mo); free(X);
        free(S_ao); free(T_ao); free(V_ao); free(D3_ao);
        aim_wfn_destroy(seed);
        aim_fci_sl_free(&sl);
        return AIM_ERR_NOMEM;
    }

    /* Assemble exact Slater-Condon Hamiltonian */
    for (int32_t I = 0; I < n_det; ++I) {
        int32_t ia1 = I / nb_str, ib1 = I % nb_str;
        uint64_t a1 = a_str[ia1], b1 = b_str[ib1];
        for (int32_t J = I; J < n_det; ++J) {
            int32_t ia2 = J / nb_str, ib2 = J % nb_str;
            uint64_t a2 = a_str[ia2], b2 = b_str[ib2];
            int da = aim_fci_popcount64(a1 ^ a2) / 2;
            int db = aim_fci_popcount64(b1 ^ b2) / 2;
            if (da + db > 2) continue;

            double hij = 0.0;
            if (da == 0 && db == 0) {
                for (int p = 0; p < n_mo; ++p) {
                    if (a1 & (1ULL << p)) hij += h_mo[(size_t)p * (size_t)n_mo + (size_t)p];
                    if (b1 & (1ULL << p)) hij += h_mo[(size_t)p * (size_t)n_mo + (size_t)p];
                }
                if (eri_mo) {
                    for (int p = 0; p < n_mo; ++p) {
                        int pa = (a1 & (1ULL << p)) ? 1 : 0;
                        int pb = (b1 & (1ULL << p)) ? 1 : 0;
                        for (int q = 0; q < n_mo; ++q) {
                            int qa = (a1 & (1ULL << q)) ? 1 : 0;
                            int qb = (b1 & (1ULL << q)) ? 1 : 0;
                            double Jpq = eri_mo[((size_t)p * (size_t)n_mo + (size_t)p) * m2 + ((size_t)q * (size_t)n_mo + (size_t)q)];
                            double Kpq = eri_mo[((size_t)p * (size_t)n_mo + (size_t)q) * m2 + ((size_t)q * (size_t)n_mo + (size_t)p)];
                            if (pa && qa && p < q) hij += Jpq - Kpq;
                            if (pb && qb && p < q) hij += Jpq - Kpq;
                            if (pa && qb) hij += Jpq;
                        }
                    }
                }
            } else if (da == 1 && db == 0) {
                int p = 0, q = 0;
                int ph = aim_fci_diff1_phase(a1, a2, &p, &q);
                double sum = h_mo[(size_t)p * (size_t)n_mo + (size_t)q];
                if (eri_mo) {
                    uint64_t common_a = a1 & a2;
                    for (int r = 0; r < n_mo; ++r) {
                        if (common_a & (1ULL << r)) {
                            sum += eri_mo[((size_t)p * (size_t)n_mo + (size_t)q) * m2 + ((size_t)r * (size_t)n_mo + (size_t)r)]
                                 - eri_mo[((size_t)p * (size_t)n_mo + (size_t)r) * m2 + ((size_t)r * (size_t)n_mo + (size_t)q)];
                        }
                        if (b1 & (1ULL << r)) {
                            sum += eri_mo[((size_t)p * (size_t)n_mo + (size_t)q) * m2 + ((size_t)r * (size_t)n_mo + (size_t)r)];
                        }
                    }
                }
                hij = (double)ph * sum;
            } else if (da == 0 && db == 1) {
                int p = 0, q = 0;
                int ph = aim_fci_diff1_phase(b1, b2, &p, &q);
                double sum = h_mo[(size_t)p * (size_t)n_mo + (size_t)q];
                if (eri_mo) {
                    uint64_t common_b = b1 & b2;
                    for (int r = 0; r < n_mo; ++r) {
                        if (common_b & (1ULL << r)) {
                            sum += eri_mo[((size_t)p * (size_t)n_mo + (size_t)q) * m2 + ((size_t)r * (size_t)n_mo + (size_t)r)]
                                 - eri_mo[((size_t)p * (size_t)n_mo + (size_t)r) * m2 + ((size_t)r * (size_t)n_mo + (size_t)q)];
                        }
                        if (a1 & (1ULL << r)) {
                            sum += eri_mo[((size_t)p * (size_t)n_mo + (size_t)q) * m2 + ((size_t)r * (size_t)n_mo + (size_t)r)];
                        }
                    }
                }
                hij = (double)ph * sum;
            } else if (da == 1 && db == 1 && eri_mo) {
                int p = 0, q = 0, r = 0, s = 0;
                int pha = aim_fci_diff1_phase(a1, a2, &p, &q);
                int phb = aim_fci_diff1_phase(b1, b2, &r, &s);
                hij = (double)(pha * phb) * eri_mo[((size_t)p * (size_t)n_mo + (size_t)q) * m2 + ((size_t)r * (size_t)n_mo + (size_t)s)];
            } else if (da == 2 && db == 0 && eri_mo) {
                int p = 0, r = 0, q = 0, s = 0;
                int ph = aim_fci_diff2_phase(a1, a2, &p, &r, &q, &s);
                hij = (double)ph * (eri_mo[((size_t)p * (size_t)n_mo + (size_t)q) * m2 + ((size_t)r * (size_t)n_mo + (size_t)s)] -
                                    eri_mo[((size_t)p * (size_t)n_mo + (size_t)s) * m2 + ((size_t)r * (size_t)n_mo + (size_t)q)]);
            } else if (da == 0 && db == 2 && eri_mo) {
                int p = 0, r = 0, q = 0, s = 0;
                int ph = aim_fci_diff2_phase(b1, b2, &p, &r, &q, &s);
                hij = (double)ph * (eri_mo[((size_t)p * (size_t)n_mo + (size_t)q) * m2 + ((size_t)r * (size_t)n_mo + (size_t)s)] -
                                    eri_mo[((size_t)p * (size_t)n_mo + (size_t)s) * m2 + ((size_t)r * (size_t)n_mo + (size_t)q)]);
            }
            H[(size_t)I * (size_t)n_det + (size_t)J] = H[(size_t)J * (size_t)n_det + (size_t)I] = hij;
        }
    }

    rc = aim_dsyev(n_det, H, ev, U);
    if (rc == AIM_OK) {
        int32_t nr = (cfg.n_roots > 0 && cfg.n_roots <= AIM_FCI_MAX_ROOTS) ? cfg.n_roots : 1;
        if (nr > n_det) nr = n_det;
        rc = aim_fci_alloc_roots(out, nr);
    }
    if (rc == AIM_OK) {
        int32_t nr = out->n_roots;
        out->n_det = n_det;
        out->nuclear_repulsion_ha = V_nn;
        for (int32_t r = 0; r < nr; ++r) out->energies_ha[r] = ev[r] + E_core;

        /* Helper lambda equivalent: form spatial 1-RDM <root_r | E_pq | root_s> */
        double *gamma_mo = (double *)calloc(m2, sizeof(double));
        double *no_ev = (double *)calloc((size_t)n_mo, sizeof(double));
        double *no_U  = (double *)calloc(m2, sizeof(double));
        double *C_no_ao = (double *)calloc((size_t)n_mo * (size_t)nao, sizeof(double));
        double *occ_s = (double *)calloc((size_t)n_mo, sizeof(double));
        if (gamma_mo && no_ev && no_U && C_no_ao && occ_s) {
            for (int32_t root = 0; root < nr; ++root) {
                memset(gamma_mo, 0, m2 * sizeof(double));
                for (int32_t I = 0; I < n_det; ++I) {
                    double cI = U[(size_t)I * (size_t)n_det + (size_t)root];
                    if (fabs(cI) < 1e-14) continue;
                    int32_t ia1 = I / nb_str, ib1 = I % nb_str;
                    uint64_t a1 = a_str[ia1], b1 = b_str[ib1];
                    for (int p = 0; p < n_mo; ++p) {
                        if (a1 & (1ULL << p)) gamma_mo[(size_t)p * (size_t)n_mo + (size_t)p] += cI * cI;
                        if (b1 & (1ULL << p)) gamma_mo[(size_t)p * (size_t)n_mo + (size_t)p] += cI * cI;
                    }
                    for (int32_t J = 0; J < n_det; ++J) {
                        if (I == J) continue;
                        double cJ = U[(size_t)J * (size_t)n_det + (size_t)root];
                        if (fabs(cJ) < 1e-14) continue;
                        int32_t ia2 = J / nb_str, ib2 = J % nb_str;
                        uint64_t a2 = a_str[ia2], b2 = b_str[ib2];
                        if (b1 == b2) {
                            int p = 0, q = 0;
                            int ph = aim_fci_diff1_phase(a1, a2, &p, &q);
                            if (ph != 0) gamma_mo[(size_t)p * (size_t)n_mo + (size_t)q] += (double)ph * cI * cJ;
                        }
                        if (a1 == a2) {
                            int p = 0, q = 0;
                            int ph = aim_fci_diff1_phase(b1, b2, &p, &q);
                            if (ph != 0) gamma_mo[(size_t)p * (size_t)n_mo + (size_t)q] += (double)ph * cI * cJ;
                        }
                    }
                }
                if (root == 0) {
                    double ke = 0.0, d3[3] = {0.0, 0.0, 0.0};
                    if (m2 > INT32_MAX) rc = AIM_ERR_RANGE;
                    if (rc == AIM_OK) rc = aim_ddot((int32_t)m2, gamma_mo, T_mo, &ke);
                    for (int ax = 0; ax < 3 && rc == AIM_OK; ++ax)
                        rc = aim_ddot((int32_t)m2, gamma_mo, d_mo + (size_t)ax * m2, &d3[ax]);
                    if (rc != AIM_OK) break;
                    out->electronic_kinetic_ha = ke;
                    out->dipole_au[0] = d3[0] + d_nuc[0];
                    out->dipole_au[1] = d3[1] + d_nuc[1];
                    out->dipole_au[2] = d3[2] + d_nuc[2];
                }
                rc = aim_dsyev(n_mo, gamma_mo, no_ev, no_U);
                if (rc != AIM_OK) break;
                rc = aim_fci_no_to_ao(n_mo, nao, X, no_ev, no_U, occ_s, C_no_ao);
                if (rc != AIM_OK) break;
                out->root_wfn[root] = aim_fci_copy_basis(seed, nuclear_charges, atom_xyz_bohr, n_mo, occ_s, C_no_ao);
                if (!out->root_wfn[root]) { rc = AIM_ERR_NOMEM; break; }
                if (n_elec > 1) aim_wfn_mark_pair_unavailable(out->root_wfn[root]);
                if (root == 0 && out->root_wfn[0]) {
                    out->cusp_slope_ratio = aim_fci_measure_cusp_ratio(out->root_wfn[0], atom_xyz_bohr, nuclear_charges[0]);
                }

                /* Build and retain the exact full-state pair density for the small real spatial CI space. */
                if (eri_mo && n_elec >= 2 && n_mo <= 16) {
                    double *g2 = (double *)calloc(m2 * m2, sizeof(double));
                    if (!g2) { rc = AIM_ERR_NOMEM; break; }
                    {
                        /* Spin-summed chemist 2-RDM: Gamma_{pqrs} = <0| E_{pq}E_{rs} - delta_{qr}E_{ps} |0> */
                        /* Compute directly via pairs of determinants */
                        for (int32_t I = 0; I < n_det; ++I) {
                            double cI = U[(size_t)I * (size_t)n_det + root];
                            if (fabs(cI) < 1e-13) continue;
                            uint64_t a1 = a_str[I / nb_str], b1 = b_str[I % nb_str];
                            for (int32_t J = 0; J < n_det; ++J) {
                                double cJ = U[(size_t)J * (size_t)n_det + root];
                                if (fabs(cJ) < 1e-13) continue;
                                uint64_t a2 = a_str[J / nb_str], b2 = b_str[J % nb_str];
                                int da = aim_fci_popcount64(a1 ^ a2) / 2;
                                int db = aim_fci_popcount64(b1 ^ b2) / 2;
                                double w = cI * cJ;
                                if (da == 0 && db == 0) {
                                    for (int p = 0; p < n_mo; ++p) {
                                        int pa = (a1 & (1ULL << p)) ? 1 : 0;
                                        int pb = (b1 & (1ULL << p)) ? 1 : 0;
                                        for (int r = 0; r < n_mo; ++r) {
                                            int ra = (a1 & (1ULL << r)) ? 1 : 0;
                                            int rb = (b1 & (1ULL << r)) ? 1 : 0;
                                            if (pa && ra && p != r) {
                                                g2[((size_t)p * (size_t)n_mo + (size_t)p) * m2 + ((size_t)r * (size_t)n_mo + (size_t)r)] += w;
                                                g2[((size_t)p * (size_t)n_mo + (size_t)r) * m2 + ((size_t)r * (size_t)n_mo + (size_t)p)] -= w;
                                            }
                                            if (pb && rb && p != r) {
                                                g2[((size_t)p * (size_t)n_mo + (size_t)p) * m2 + ((size_t)r * (size_t)n_mo + (size_t)r)] += w;
                                                g2[((size_t)p * (size_t)n_mo + (size_t)r) * m2 + ((size_t)r * (size_t)n_mo + (size_t)p)] -= w;
                                            }
                                            if (pa && rb) {
                                                g2[((size_t)p * (size_t)n_mo + (size_t)p) * m2 + ((size_t)r * (size_t)n_mo + (size_t)r)] += w;
                                                g2[((size_t)r * (size_t)n_mo + (size_t)r) * m2 + ((size_t)p * (size_t)n_mo + (size_t)p)] += w;
                                            }
                                        }
                                    }
                                } else if (da == 1 && db == 0) {
                                    int p = 0, q = 0;
                                    int ph = aim_fci_diff1_phase(a1, a2, &p, &q);
                                    double wp = (double)ph * w;
                                    uint64_t ca = a1 & a2;
                                    for (int r = 0; r < n_mo; ++r) {
                                        if (ca & (1ULL << r)) {
                                            g2[((size_t)p * (size_t)n_mo + (size_t)q) * m2 + ((size_t)r * (size_t)n_mo + (size_t)r)] += wp;
                                            g2[((size_t)r * (size_t)n_mo + (size_t)r) * m2 + ((size_t)p * (size_t)n_mo + (size_t)q)] += wp;
                                            g2[((size_t)p * (size_t)n_mo + (size_t)r) * m2 + ((size_t)r * (size_t)n_mo + (size_t)q)] -= wp;
                                            g2[((size_t)r * (size_t)n_mo + (size_t)q) * m2 + ((size_t)p * (size_t)n_mo + (size_t)r)] -= wp;
                                        }
                                        if (b1 & (1ULL << r)) {
                                            g2[((size_t)p * (size_t)n_mo + (size_t)q) * m2 + ((size_t)r * (size_t)n_mo + (size_t)r)] += wp;
                                            g2[((size_t)r * (size_t)n_mo + (size_t)r) * m2 + ((size_t)p * (size_t)n_mo + (size_t)q)] += wp;
                                        }
                                    }
                                } else if (da == 0 && db == 1) {
                                    int p = 0, q = 0;
                                    int ph = aim_fci_diff1_phase(b1, b2, &p, &q);
                                    double wp = (double)ph * w;
                                    uint64_t cb = b1 & b2;
                                    for (int r = 0; r < n_mo; ++r) {
                                        if (cb & (1ULL << r)) {
                                            g2[((size_t)p * (size_t)n_mo + (size_t)q) * m2 + ((size_t)r * (size_t)n_mo + (size_t)r)] += wp;
                                            g2[((size_t)r * (size_t)n_mo + (size_t)r) * m2 + ((size_t)p * (size_t)n_mo + (size_t)q)] += wp;
                                            g2[((size_t)p * (size_t)n_mo + (size_t)r) * m2 + ((size_t)r * (size_t)n_mo + (size_t)q)] -= wp;
                                            g2[((size_t)r * (size_t)n_mo + (size_t)q) * m2 + ((size_t)p * (size_t)n_mo + (size_t)r)] -= wp;
                                        }
                                        if (a1 & (1ULL << r)) {
                                            g2[((size_t)p * (size_t)n_mo + (size_t)q) * m2 + ((size_t)r * (size_t)n_mo + (size_t)r)] += wp;
                                            g2[((size_t)r * (size_t)n_mo + (size_t)r) * m2 + ((size_t)p * (size_t)n_mo + (size_t)q)] += wp;
                                        }
                                    }
                                } else if (da == 1 && db == 1) {
                                    int p = 0, q = 0, r = 0, s = 0;
                                    int pha = aim_fci_diff1_phase(a1, a2, &p, &q);
                                    int phb = aim_fci_diff1_phase(b1, b2, &r, &s);
                                    double wp = (double)(pha * phb) * w;
                                    g2[((size_t)p * (size_t)n_mo + (size_t)q) * m2 + ((size_t)r * (size_t)n_mo + (size_t)s)] += wp;
                                    g2[((size_t)r * (size_t)n_mo + (size_t)s) * m2 + ((size_t)p * (size_t)n_mo + (size_t)q)] += wp;
                                } else if (da == 2 && db == 0) {
                                    int p = 0, r = 0, q = 0, s = 0;
                                    int ph = aim_fci_diff2_phase(a1, a2, &p, &r, &q, &s);
                                    double wp = (double)ph * w;
                                    g2[((size_t)p * (size_t)n_mo + (size_t)q) * m2 + ((size_t)r * (size_t)n_mo + (size_t)s)] += wp;
                                    g2[((size_t)r * (size_t)n_mo + (size_t)s) * m2 + ((size_t)p * (size_t)n_mo + (size_t)q)] += wp;
                                    g2[((size_t)p * (size_t)n_mo + (size_t)s) * m2 + ((size_t)r * (size_t)n_mo + (size_t)q)] -= wp;
                                    g2[((size_t)r * (size_t)n_mo + (size_t)q) * m2 + ((size_t)p * (size_t)n_mo + (size_t)s)] -= wp;
                                } else if (da == 0 && db == 2) {
                                    int p = 0, r = 0, q = 0, s = 0;
                                    int ph = aim_fci_diff2_phase(b1, b2, &p, &r, &q, &s);
                                    double wp = (double)ph * w;
                                    g2[((size_t)p * (size_t)n_mo + (size_t)q) * m2 + ((size_t)r * (size_t)n_mo + (size_t)s)] += wp;
                                    g2[((size_t)r * (size_t)n_mo + (size_t)s) * m2 + ((size_t)p * (size_t)n_mo + (size_t)q)] += wp;
                                    g2[((size_t)p * (size_t)n_mo + (size_t)s) * m2 + ((size_t)r * (size_t)n_mo + (size_t)q)] -= wp;
                                    g2[((size_t)r * (size_t)n_mo + (size_t)q) * m2 + ((size_t)p * (size_t)n_mo + (size_t)s)] -= wp;
                                }
                            }
                        }
                        double e_1e = 0.0, e_2e = 0.0;
                        size_t m4 = m2 * m2;
                        if (m2 > INT32_MAX || m4 > INT32_MAX) rc = AIM_ERR_RANGE;
                        if (rc == AIM_OK) rc = aim_ddot((int32_t)m2, gamma_mo, h_mo, &e_1e);
                        if (rc == AIM_OK) rc = aim_ddot((int32_t)m4, g2, eri_mo, &e_2e);
                        if (rc != AIM_OK) {
                            free(g2);
                            break;
                        }
                        e_2e *= 0.5;
                        if (root == 0) out->two_rdm_energy_err_ha = fabs((e_1e + e_2e + E_core) - out->energies_ha[0]);
                        /* The setter expects reference orbitals ordered [MO][AO]. */
                        for (int32_t p = 0; p < n_mo; ++p)
                            for (int32_t mu = 0; mu < nao; ++mu)
                                C_no_ao[(size_t)p*nao+mu] = X[(size_t)mu*n_mo+p];
                        rc = aim_wfn_set_active_2rdm(out->root_wfn[root], 0, NULL, n_mo, NULL, C_no_ao, gamma_mo, g2);
                        if (rc == AIM_OK) {
                            rc = aim_fci_attach_rdm_archive(out->root_wfn[root], root, n_mo,
                                                           n_alpha, n_beta, out->energies_ha[root],
                                                           e_1e, e_2e, E_core, no_U, gamma_mo, g2);
                        }
                        free(g2);
                        if (rc != AIM_OK) break;
                    }
                }
            }

            /* Apply each dipole component to the ground state only once.
             * Dotting those three vectors into each CI eigenvector gives the
             * transition amplitudes (and retains the full SOS spectrum). */
            double *mu0 = calloc((size_t)3*n_det, sizeof(*mu0));
            if (!mu0) rc = AIM_ERR_NOMEM;
            memset(gamma_mo, 0, m2*sizeof(*gamma_mo));
            for (int32_t I = 0; I < n_det && rc == AIM_OK; ++I) {
                const double ci = U[(size_t)I*n_det];
                uint64_t a = a_str[I/nb_str], b = b_str[I%nb_str];
                for (int32_t J = 0; J < n_det; ++J) {
                    uint64_t aj = a_str[J/nb_str], bj = b_str[J%nb_str];
                    int p = 0, q = 0;
                    int phase = 0;
                    if (I == J) {
                        for (p = 0; p < n_mo; ++p) {
                            int count = (int)((a>>p)&1u) + (int)((b>>p)&1u);
                            size_t pp = (size_t)p*n_mo+p;
                            for (int ax = 0; ax < 3; ++ax)
                                mu0[(size_t)ax*n_det+J] += ci*count*d_mo[(size_t)ax*m2+pp];
                            if (n_det > 1) gamma_mo[pp] += ci*count*U[(size_t)J*n_det+1];
                        }
                        continue;
                    }
                    if (b == bj) phase = aim_fci_diff1_phase(a, aj, &p, &q);
                    else if (a == aj) phase = aim_fci_diff1_phase(b, bj, &p, &q);
                    if (!phase) continue;
                    size_t pq = (size_t)p*n_mo+q;
                    for (int ax = 0; ax < 3; ++ax)
                        mu0[(size_t)ax*n_det+J] += ci*phase*d_mo[(size_t)ax*m2+pq];
                    gamma_mo[pq] += ci*phase*U[(size_t)J*n_det+1];
                }
            }
            if (rc == AIM_OK && n_det > 1) {
                out->transition_rdm_01_ao = calloc(n2,sizeof(double));
                if (!out->transition_rdm_01_ao) rc = AIM_ERR_NOMEM;
                else {
                    /* C_no_ao is no longer needed after the active 2-RDM setter;
                     * reuse its n_mo*nao storage for this intermediate. */
                    rc = aim_dgemm(0, 0, nao, n_mo, n_mo, 1.0, X, gamma_mo, 0.0, C_no_ao);
                    if (rc == AIM_OK)
                        rc = aim_dgemm(0, 1, nao, nao, n_mo, 1.0, C_no_ao, X, 0.0,
                                       out->transition_rdm_01_ao);
                }
            }
            double *mu_states = NULL;
            if (rc == AIM_OK) {
                if ((size_t)n_det > SIZE_MAX / (3u * sizeof(*mu_states))) rc = AIM_ERR_RANGE;
                else {
                    mu_states = (double *)calloc(3u * (size_t)n_det, sizeof(*mu_states));
                    if (!mu_states) rc = AIM_ERR_NOMEM;
                }
            }
            if (rc == AIM_OK)
                rc = aim_dgemm(0, 0, 3, n_det, n_det, 1.0, mu0, U, 0.0, mu_states);
            for (int32_t k = 1; k < n_det && rc == AIM_OK; ++k) {
                double dE = ev[k]-ev[0];
                double m[3] = {
                    mu_states[(size_t)k],
                    mu_states[(size_t)n_det + (size_t)k],
                    mu_states[2u * (size_t)n_det + (size_t)k]
                };
                if (k == 1) memcpy(out->transition_dipole_01_au,m,sizeof(m));
                if (dE < 1e-10) {
                    /* A dipole-coupled degeneracy needs degenerate response. */
                    if (fabs(m[0])+fabs(m[1])+fabs(m[2]) > 1e-9)
                        for (int ab = 0; ab < 9; ++ab) out->alpha_sos_au[ab] = NAN;
                    continue;
                }
                for (int ax = 0; ax < 3; ++ax)
                    for (int bx = 0; bx < 3; ++bx)
                        out->alpha_sos_au[3*ax+bx] += 2.0*m[ax]*m[bx]/dE;
            }
            if (rc == AIM_OK && rspt) {
                rspt->nao = nao;
                rspt->n_mo = n_mo;
                rspt->n_elec = n_elec;
                rspt->qe_eff = qe_eff;
                rspt->kin_scale = kin_scale;
                rspt->c2_exact[0] = rspt->c2_exact[1] = rspt->c2_exact[2] = NAN;
                rspt->T_c2[0] = rspt->T_c2[1] = rspt->T_c2[2] = NAN;
                rspt->E0_el = ev[0];
                rspt->P0_ao = (double *)calloc(n2, sizeof(double));
                rspt->P1z_ao = (double *)calloc(n2, sizeof(double));
                rspt->P2z_ao = (double *)calloc(n2, sizeof(double));
                rspt->P1x_ao = (double *)calloc(n2, sizeof(double));
                rspt->P2x_ao = (double *)calloc(n2, sizeof(double));
                double *u0_vec = (double *)calloc((size_t)n_det, sizeof(double));
                double *c1_coef = (double *)calloc((size_t)n_det, sizeof(double));
                double *c2_coef = (double *)calloc((size_t)n_det, sizeof(double));
                double *c1_vec = (double *)calloc((size_t)n_det, sizeof(double));
                double *c2_vec = (double *)calloc((size_t)n_det, sizeof(double));
                double *w1_det = (double *)calloc((size_t)n_det, sizeof(double));
                double *u_k = (double *)calloc((size_t)n_det, sizeof(double));
                if (!rspt->P0_ao || !rspt->P1z_ao || !rspt->P2z_ao ||
                    !rspt->P1x_ao || !rspt->P2x_ao || !u0_vec ||
                    !c1_coef || !c2_coef || !c1_vec || !c2_vec || !w1_det || !u_k) {
                    rc = AIM_ERR_NOMEM;
                } else {
                    for (int32_t I = 0; I < n_det; ++I) u0_vec[I] = U[(size_t)I * (size_t)n_det];
                    memset(gamma_mo, 0, m2 * sizeof(double));
                    aim_fci_accum_sym_rdm1_det(n_det, nb_str, n_mo, a_str, b_str, u0_vec, u0_vec, 1.0, gamma_mo);
                    rc = aim_fci_mo_to_ao_mat(nao, n_mo, X, gamma_mo, rspt->P0_ao);
                    for (int ax = 0; ax <= 2 && rc == AIM_OK; ax += 2) {
                        const double *m_k = mu_states + (size_t)ax * (size_t)n_det;
                        double c2_sum = 0.0, norm2 = 0.0;
                        int degen = 0;
                        memset(c1_coef, 0, (size_t)n_det * sizeof(double));
                        for (int32_t k = 1; k < n_det; ++k) {
                            double dE = ev[k] - ev[0];
                            if (dE < 1e-10) {
                                if (fabs(m_k[k]) > 1e-9) { degen = 1; break; }
                                continue;
                            }
                            double c1k = m_k[k] / dE;
                            c1_coef[k] = c1k;
                            norm2 += c1k * c1k;
                            c2_sum -= m_k[k] * c1k;
                        }
                        if (degen) continue;
                        rspt->c2_exact[ax] = c2_sum;
                        rc = aim_dgemv(0, n_det, n_det, 1.0, U, c1_coef, 0.0, c1_vec);
                        if (rc != AIM_OK) break;
                        aim_fci_apply_op1_det(n_det, nb_str, n_mo, a_str, b_str,
                                              d_mo + (size_t)ax * m2, c1_vec, w1_det);
                        rc = aim_dgemv(1, n_det, n_det, 1.0, U, w1_det, 0.0, u_k);
                        if (rc != AIM_OK) break;
                        c2_coef[0] = -0.5 * norm2;
                        for (int32_t k = 1; k < n_det; ++k) {
                            double dE = ev[k] - ev[0];
                            c2_coef[k] = (dE < 1e-10) ? 0.0 : ((u_k[k] - m_k[0] * c1_coef[k]) / dE);
                        }
                        rc = aim_dgemv(0, n_det, n_det, 1.0, U, c2_coef, 0.0, c2_vec);
                        if (rc != AIM_OK) break;
                        memset(gamma_mo, 0, m2 * sizeof(double));
                        aim_fci_accum_sym_rdm1_det(n_det, nb_str, n_mo, a_str, b_str,
                                                   u0_vec, c1_vec, 2.0, gamma_mo);
                        rc = aim_fci_mo_to_ao_mat(nao, n_mo, X, gamma_mo,
                                                  ax == 2 ? rspt->P1z_ao : rspt->P1x_ao);
                        if (rc != AIM_OK) break;
                        memset(gamma_mo, 0, m2 * sizeof(double));
                        aim_fci_accum_sym_rdm1_det(n_det, nb_str, n_mo, a_str, b_str,
                                                   c1_vec, c1_vec, 1.0, gamma_mo);
                        aim_fci_accum_sym_rdm1_det(n_det, nb_str, n_mo, a_str, b_str,
                                                   u0_vec, c2_vec, 2.0, gamma_mo);
                        double t2 = 0.0;
                        rc = aim_ddot((int32_t)m2, gamma_mo, T_mo, &t2);
                        if (rc == AIM_OK) {
                            rspt->T_c2[ax] = t2;
                            rc = aim_fci_mo_to_ao_mat(nao, n_mo, X, gamma_mo,
                                                      ax == 2 ? rspt->P2z_ao : rspt->P2x_ao);
                        }
                        if (rc == AIM_OK && ax == 2 && n_elec == 1 && nb_str == 1 && n_det == n_mo) {
                            rspt->m0_z = m_k[0];
                            rspt->c1_z_norm2 = norm2;
                            rspt->U_ao_mo = (double *)calloc((size_t)nao * (size_t)n_mo, sizeof(double));
                            rspt->ev_mo = (double *)calloc((size_t)n_mo, sizeof(double));
                            rspt->C0_ao = (double *)calloc((size_t)nao, sizeof(double));
                            rspt->C1z_ao = (double *)calloc((size_t)nao, sizeof(double));
                            double *M_mo = (double *)calloc(m2, sizeof(double));
                            double *c1_mo = (double *)calloc((size_t)n_mo, sizeof(double));
                            if (!rspt->U_ao_mo || !rspt->ev_mo || !rspt->C0_ao ||
                                !rspt->C1z_ao || !M_mo || !c1_mo) {
                                rc = AIM_ERR_NOMEM;
                            } else {
                                for (int32_t k = 0; k < n_mo; ++k) rspt->ev_mo[k] = ev[k];
                                for (int32_t I = 0; I < n_det; ++I) {
                                    int32_t mo_p = -1;
                                    for (int32_t p = 0; p < n_mo; ++p) {
                                        if (a_str[I] & (1ULL << p)) { mo_p = p; break; }
                                    }
                                    if (mo_p < 0) { rc = AIM_ERR_CONVERGE; break; }
                                    c1_mo[mo_p] = c1_vec[I];
                                    for (int32_t k = 0; k < n_mo; ++k)
                                        M_mo[(size_t)mo_p * (size_t)n_mo + (size_t)k] =
                                            U[(size_t)I * (size_t)n_det + (size_t)k];
                                }
                                if (rc == AIM_OK)
                                    rc = aim_dgemm(0, 0, nao, n_mo, n_mo, 1.0, X, M_mo, 0.0, rspt->U_ao_mo);
                                if (rc == AIM_OK)
                                    rc = aim_dgemv(0, nao, n_mo, 1.0, X, c1_mo, 0.0, rspt->C1z_ao);
                                if (rc == AIM_OK) {
                                    for (int32_t mu = 0; mu < nao; ++mu)
                                        rspt->C0_ao[mu] = rspt->U_ao_mo[(size_t)mu * (size_t)n_mo];
                                }
                            }
                            free(M_mo); free(c1_mo);
                        }
                    }
                }
                free(u0_vec); free(c1_coef); free(c2_coef);
                free(c1_vec); free(c2_vec); free(w1_det); free(u_k);
            }
            free(mu_states);
            free(mu0);
        } else rc = AIM_ERR_NOMEM;
        free(gamma_mo); free(no_ev); free(no_U); free(C_no_ao); free(occ_s);
    }

    free(H); free(ev); free(U); free(eri_mo);
    free(T_mo); free(h_mo); free(d_mo); free(X);
    free(S_ao); free(T_ao); free(V_ao); free(D3_ao);
    aim_wfn_destroy(seed);
    aim_fci_sl_free(&sl);
    if (rc != AIM_OK) {
        aim_fci_result_free(out);
        aim_fci_rspt_free(rspt);
    }
    return rc;
}

int32_t aim_run_fci(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *nuclear_masses_me,
    const double *atom_xyz_bohr,
    const aim_fci_config *cfg_in,
    aim_fci_result *out)
{
    aim_error_detail_clear(); /* what a refusal below says is the refusal of this call */
    return aim_run_fci_with_rspt(ctx, n_atoms, nuclear_charges, nuclear_masses_me,
                                 atom_xyz_bohr, cfg_in, NULL, out);
}

/* Zero-field analytic RSPT prolate basin integrator & Hylleraas da/dR harness. */
static int32_t aim_stark_eval_mat_jet(
    int32_t nao, int32_t order, const double *ao, const double *P_ao,
    double *ap, double v[4], double *G_out, double *hess_xx_xz_zz)
{
    const int32_t ncomp = AIM_AO_JET_NCOMP(order);
    int32_t rc = aim_dgemm(0, 0, ncomp, nao, nao, 1.0, ao, P_ao, 0.0, ap);
    if (rc != AIM_OK) return rc;
    double val = 0.0;
    for (int32_t mu = 0; mu < nao; ++mu) val += ao[mu] * ap[mu];
    v[0] = val;
    if (G_out) *G_out = 0.0;
    for (int k = 1; k < 4; ++k) {
        const size_t off = (size_t)k * (size_t)nao;
        double gv = 0.0, kv = 0.0;
        for (int32_t mu = 0; mu < nao; ++mu) {
            gv += ao[off + (size_t)mu] * ap[mu];
            if (G_out) kv += ao[off + (size_t)mu] * ap[off + (size_t)mu];
        }
        v[k] = 2.0 * gv;
        if (G_out) *G_out += 0.5 * kv;
    }
    if (hess_xx_xz_zz && order >= 2) {
        const size_t ox = (size_t)nao, oz = 3u * (size_t)nao;
        const size_t oxx = 4u * (size_t)nao, oxz = 6u * (size_t)nao, ozz = 9u * (size_t)nao;
        double hxx = 0.0, hxz = 0.0, hzz = 0.0;
        for (int32_t mu = 0; mu < nao; ++mu) {
            hxx += ao[ox + (size_t)mu] * ap[ox + (size_t)mu] + ao[oxx + (size_t)mu] * ap[mu];
            hxz += ao[ox + (size_t)mu] * ap[oz + (size_t)mu] + ao[oxz + (size_t)mu] * ap[mu];
            hzz += ao[oz + (size_t)mu] * ap[oz + (size_t)mu] + ao[ozz + (size_t)mu] * ap[mu];
        }
        hess_xx_xz_zz[0] = 2.0 * hxx;
        hess_xx_xz_zz[1] = 2.0 * hxz;
        hess_xx_xz_zz[2] = 2.0 * hzz;
    }
    return AIM_OK;
}

/* A density matrix of rank one, P0 = c c^T, is rho = phi^2 with the orbital phi = c . chi, and the first-order response
 * of such a state in a field, P1 = c e^T + e c^T, is rho1 = 2 phi phi1 with phi1 = e . chi. Every ratio that the
 * zero-flux surface needs, d rho / d theta over d rho / du and the field derivative of it, then carries the factor phi
 * in numerator and denominator. Where a diffuse basis makes phi change sign far out, rho and its gradient vanish on the
 * zero surface and the ratio is 0/0 in the density form; the orbital form cancels phi analytically and is regular
 * through a simple zero (CONVENTIONS.md, Principle 5). A density of higher rank has no common factor, and its
 * gradient vanishes only at its critical points, so it keeps the density form. */
typedef struct aim_stark_orbital {
    double *c;            /* [nao], phi = c . chi */
    double *e;            /* [nao], phi1 = e . chi */
    double  sigma;        /* sign of phi at both nuclei, the sign of the region the nuclei lie in */
    int     zero_surface; /* phi has a sign change on a probed ray; the regions beyond it are not atoms */
} aim_stark_orbital;

static void aim_stark_orbital_free(aim_stark_orbital *orb)
{
    if (!orb) return;
    free(orb->c);
    free(orb->e);
    memset(orb, 0, sizeof(*orb));
}

/* phi, grad phi (v[0..3]) and, from an order-2 jet, phi_xx, phi_xz, phi_zz (h[0..2]). */
static void aim_stark_orbital_jet(
    int32_t nao, int order, const double *ao, const double *coef, double v[4], double h[3])
{
    for (int k = 0; k < 4; ++k) {
        const size_t off = (size_t)k * (size_t)nao;
        double s = 0.0;
        for (int32_t mu = 0; mu < nao; ++mu) s += coef[mu] * ao[off + (size_t)mu];
        v[k] = s;
    }
    if (h && order >= 2) {
        const size_t oxx = 4u * (size_t)nao, oxz = 6u * (size_t)nao, ozz = 9u * (size_t)nao;
        double hxx = 0.0, hxz = 0.0, hzz = 0.0;
        for (int32_t mu = 0; mu < nao; ++mu) {
            hxx += coef[mu] * ao[oxx + (size_t)mu];
            hxz += coef[mu] * ao[oxz + (size_t)mu];
            hzz += coef[mu] * ao[ozz + (size_t)mu];
        }
        h[0] = hxx;
        h[1] = hxz;
        h[2] = hzz;
    }
}

static double aim_stark_orbital_value_at(const aim_wfn *w, const double *coef, const double xyz[3], double *ao)
{
    if (aim_eval_ao_jet(w, xyz, 0, ao) != AIM_OK) return NAN;
    double s = 0.0;
    for (int32_t mu = 0; mu < w->nao; ++mu) s += coef[mu] * ao[mu];
    return s;
}

/* Factor (P0, P1) of a one-electron density as above. *found is set only when P0 has rank one and P1 acts inside
 * the span of its orbital, both within rounding, and phi has one sign at the two nuclei; otherwise the density form
 * is used. */
static int32_t aim_stark_orbital_factor(
    const aim_wfn *w, const aim_fci_rspt_data *rspt, aim_stark_orbital *orb, int *found)
{
    *found = 0;
    memset(orb, 0, sizeof(*orb));
    const int32_t nao = w->nao;
    const size_t n = (size_t)nao;
    int32_t jmax = 0;
    double pmax = 0.0, p1max = 0.0;
    for (int32_t i = 0; i < nao; ++i) {
        const double d = rspt->P0_ao[(size_t)i * n + (size_t)i];
        if (d > pmax) { pmax = d; jmax = i; }
    }
    if (!(pmax > 0.0) || !isfinite(pmax)) return AIM_OK;
    double *c = (double *)calloc(n, sizeof(double));
    double *e = (double *)calloc(n, sizeof(double));
    double *p1c = (double *)calloc(n, sizeof(double));
    if (!c || !e || !p1c) { free(c); free(e); free(p1c); return AIM_ERR_NOMEM; }
    const double root = sqrt(pmax);
    for (int32_t i = 0; i < nao; ++i) c[i] = rspt->P0_ao[(size_t)i * n + (size_t)jmax] / root;
    double dev = 0.0;
    for (int32_t i = 0; i < nao && dev <= 1e-10 * pmax; ++i) {
        for (int32_t j = 0; j < nao; ++j) {
            const double r = fabs(rspt->P0_ao[(size_t)i * n + (size_t)j] - c[i] * c[j]);
            if (r > dev) dev = r;
        }
    }
    int ok = (dev <= 1e-10 * pmax);
    if (ok) {
        int32_t rc = aim_dgemv(0, nao, nao, 1.0, rspt->P1z_ao, c, 0.0, p1c);
        if (rc != AIM_OK) { free(c); free(e); free(p1c); return rc; }
        double cc = 0.0, cpc = 0.0;
        for (int32_t i = 0; i < nao; ++i) { cc += c[i] * c[i]; cpc += c[i] * p1c[i]; }
        for (int32_t i = 0; i < nao; ++i) e[i] = (p1c[i] - c[i] * cpc / (2.0 * cc)) / cc;
        for (size_t k = 0; k < n * n; ++k) p1max = fmax(p1max, fabs(rspt->P1z_ao[k]));
        double dev1 = 0.0;
        for (int32_t i = 0; i < nao; ++i) {
            for (int32_t j = 0; j < nao; ++j) {
                const double r = fabs(rspt->P1z_ao[(size_t)i * n + (size_t)j] - (c[i] * e[j] + e[i] * c[j]));
                if (r > dev1) dev1 = r;
            }
        }
        ok = isfinite(dev1) && dev1 <= 1e-8 * fmax(p1max, 1e-300) + 1e-14 * pmax;
    }
    free(p1c);
    if (ok) {
        double *ao = (double *)calloc((size_t)AIM_AO_JET_NCOMP(2) * n, sizeof(double));
        if (!ao) { free(c); free(e); return AIM_ERR_NOMEM; }
        const double phi_lo = aim_stark_orbital_value_at(w, c, &w->atom_xyz[0], ao);
        const double phi_hi = aim_stark_orbital_value_at(w, c, &w->atom_xyz[3], ao);
        free(ao);
        ok = isfinite(phi_lo) && isfinite(phi_hi) && phi_lo != 0.0 && phi_hi != 0.0 &&
             ((phi_lo > 0.0) == (phi_hi > 0.0));
        if (ok) orb->sigma = (phi_lo > 0.0) ? 1.0 : -1.0;
    }
    if (!ok) { free(c); free(e); return AIM_OK; }
    orb->c = c;
    orb->e = e;
    *found = 1;
    return AIM_OK;
}

/* Probe phi on rays of constant eta from the midpoint outward. A ray with one sign change meets one zero surface; the
 * region beyond it is not part of an atom (CONVENTIONS.md, K3). A ray with two or more would need the connectivity of
 * the lobes and is refused with AIM_ERR_UNSUPPORTED rather than classified by sign alone. */
static int32_t aim_stark_orbital_scan(
    const aim_wfn *w, aim_stark_orbital *orb, double a, double mid, double umax, double *ao)
{
    enum { RAYS = 17, STEPS = 800 };
    int max_changes = 0;
    for (int ray = 0; ray < RAYS; ++ray) {
        const double th = AIM_FCI_PI * (double)ray / (double)(RAYS - 1);
        const double st = sin(th), ct = cos(th);
        int changes = 0;
        double last = orb->sigma;
        for (int k = 1; k <= STEPS; ++k) {
            const double u = umax * (double)k / (double)STEPS;
            const double xyz[3] = {w->atom_xyz[0] + a * sinh(u) * st, w->atom_xyz[1], mid + a * cosh(u) * ct};
            const double phi = aim_stark_orbital_value_at(w, orb->c, xyz, ao);
            if (!isfinite(phi)) return AIM_ERR_CONVERGE;
            if (phi == 0.0) continue;
            const double s = (phi > 0.0) ? 1.0 : -1.0;
            if (s != last) { ++changes; last = s; }
        }
        if (changes > max_changes) max_changes = changes;
    }
    if (max_changes >= 2) return AIM_ERR_UNSUPPORTED;
    orb->zero_surface = (max_changes == 1);
    return AIM_OK;
}

#define AIM_STARK_ETA_ROOTS_MAX 16

/* Roots in (-1, 1) of phi(u, eta) = 0 on the ellipse of constant u, by the sign changes of phi at 129 Chebyshev points
 * and bisection on each bracket. They are where the integrand of the atoms (the core) meets that of the regions beyond
 * the zero surfaces, so the quadrature over eta takes them as panel edges and never integrates across a kink. */
static int32_t aim_stark_orbital_eta_roots(
    const aim_wfn *w, const aim_stark_orbital *orb, double a, double mid, double su, double cu,
    double *ao, int32_t *n_out, double roots[AIM_STARK_ETA_ROOTS_MAX])
{
    enum { M = 128 };
    *n_out = 0;
    double eta_prev = -1.0, phi_prev = 0.0;
    for (int k = 0; k <= M; ++k) {
        const double eta = (k == 0) ? -1.0 : ((k == M) ? 1.0 : -cos(AIM_FCI_PI * (double)k / (double)M));
        const double st = sqrt(fmax(0.0, (1.0 - eta) * (1.0 + eta)));
        const double xyz[3] = {w->atom_xyz[0] + a * su * st, w->atom_xyz[1], mid + a * cu * eta};
        const double phi = aim_stark_orbital_value_at(w, orb->c, xyz, ao);
        if (!isfinite(phi)) return AIM_ERR_CONVERGE;
        if (k > 0 && ((phi_prev > 0.0) != (phi > 0.0))) {
            double lo = eta_prev, hi = eta;
            const int up = (phi_prev > 0.0);
            for (int it = 0; it < 200 && hi - lo > 4.0 * DBL_EPSILON; ++it) {
                const double m = 0.5 * (lo + hi);
                const double stm = sqrt(fmax(0.0, (1.0 - m) * (1.0 + m)));
                const double pm[3] = {w->atom_xyz[0] + a * su * stm, w->atom_xyz[1], mid + a * cu * m};
                const double phm = aim_stark_orbital_value_at(w, orb->c, pm, ao);
                if (!isfinite(phm)) return AIM_ERR_CONVERGE;
                if ((phm > 0.0) == up) lo = m; else hi = m;
            }
            if (*n_out >= AIM_STARK_ETA_ROOTS_MAX) return AIM_ERR_UNSUPPORTED;
            roots[(*n_out)++] = 0.5 * (lo + hi);
        }
        eta_prev = eta;
        phi_prev = phi;
    }
    return AIM_OK;
}

typedef struct aim_stark_sep1_ode {
    const aim_wfn           *w;
    const aim_fci_rspt_data *rspt;
    double                   a;
    double                   mid;
    double                  *ao;
    double                  *ap;
    int                      hit_tail;
    const aim_stark_orbital *orb;
} aim_stark_sep1_ode;

/* The separatrix tangent d theta / d u and the field derivative of theta, theta1, in the orbital form: the density is
 * rho = phi^2 and rho1 = 2 phi phi1, so rho_t / rho_u = phi_t / phi_u and
 * d theta1 / du = [(phi_tt - s phi_ut) theta1 + (phi1_t - s phi1_u)] / phi_u. */
static int32_t aim_stark_sep1_rhs_orbital(
    aim_stark_sep1_ode *ctx, double u, double th, double th1, double *dy_out)
{
    const double su = sinh(u), cu = cosh(u), st = sin(th), ct = cos(th);
    const double xyz[3] = {
        ctx->w->atom_xyz[0] + ctx->a * su * st,
        ctx->w->atom_xyz[1],
        ctx->mid + ctx->a * cu * ct
    };
    int32_t rc = aim_eval_ao_jet(ctx->w, xyz, 2, ctx->ao);
    if (rc != AIM_OK) return rc;
    double p0[4], hp[3], p1[4];
    aim_stark_orbital_jet(ctx->w->nao, 2, ctx->ao, ctx->orb->c, p0, hp);
    aim_stark_orbital_jet(ctx->w->nao, 1, ctx->ao, ctx->orb->e, p1, NULL);
    /* The tail cut-off needs the density and its gradient both negligible: next to a simple zero of phi the density
     * is small but the orbital gradient is not, and the surface continues through it. */
    if (p0[0] * p0[0] < 1e-13 && p0[1] * p0[1] + p0[3] * p0[3] < 1e-13) {
        ctx->hit_tail = 1;
        return AIM_ERR_CONVERGE;
    }
    const double xu = cu * st, zu = su * ct;
    const double xt = zu, zt = -xu;
    const double fu0 = xu * p0[1] + zu * p0[3];
    const double ft0 = xt * p0[1] + zt * p0[3];
    if (!(fabs(fu0) > 1e-300) || !isfinite(ft0 / fu0)) return AIM_ERR_CONVERGE;
    const double s0 = ft0 / fu0;
    const double fut0 = cu * ct * p0[1] - su * st * p0[3] +
        ctx->a * (xu * xt * hp[0] + (xu * zt + zu * xt) * hp[1] + zu * zt * hp[2]);
    const double ftt0 = -su * st * p0[1] - cu * ct * p0[3] +
        ctx->a * (xt * xt * hp[0] + 2.0 * xt * zt * hp[1] + zt * zt * hp[2]);
    const double fu1 = xu * p1[1] + zu * p1[3];
    const double ft1 = xt * p1[1] + zt * p1[3];
    const double dth1 = ((ftt0 - s0 * fut0) * th1 + (ft1 - s0 * fu1)) / fu0;
    if (!isfinite(dth1)) return AIM_ERR_CONVERGE;
    dy_out[0] = 1.0;
    dy_out[1] = s0;
    dy_out[2] = dth1;
    return AIM_OK;
}

static int32_t aim_stark_sep1_rhs(void *user, const double *y, double *dy_out, double *aux_out)
{
    (void)aux_out;
    aim_stark_sep1_ode *ctx = (aim_stark_sep1_ode *)user;
    const double u = y[0], th = y[1], th1 = y[2];
    if (!isfinite(u) || !isfinite(th) || !isfinite(th1) || !(th > 0.0 && th < AIM_FCI_PI))
        return AIM_ERR_CONVERGE;
    if (ctx->orb) return aim_stark_sep1_rhs_orbital(ctx, u, th, th1, dy_out);
    const double su = sinh(u), cu = cosh(u), st = sin(th), ct = cos(th);
    const double xyz[3] = {
        ctx->w->atom_xyz[0] + ctx->a * su * st,
        ctx->w->atom_xyz[1],
        ctx->mid + ctx->a * cu * ct
    };
    int32_t rc = aim_eval_ao_jet(ctx->w, xyz, 2, ctx->ao);
    if (rc != AIM_OK) return rc;
    double v0[4], hxz0[3], v1[4];
    rc = aim_stark_eval_mat_jet(ctx->w->nao, 2, ctx->ao, ctx->rspt->P0_ao, ctx->ap, v0, NULL, hxz0);
    if (rc != AIM_OK) return rc;
    rc = aim_stark_eval_mat_jet(ctx->w->nao, 1, ctx->ao, ctx->rspt->P1z_ao, ctx->ap, v1, NULL, NULL);
    if (rc != AIM_OK) return rc;
    if (!(v0[0] >= 1e-13)) {
        ctx->hit_tail = 1;
        return AIM_ERR_CONVERGE;
    }
    const double xu = cu * st, zu = su * ct;
    const double xt = zu, zt = -xu;
    const double fu0 = xu * v0[1] + zu * v0[3];
    const double ft0 = xt * v0[1] + zt * v0[3];
    if (!(fabs(fu0) > 1e-300) || !isfinite(ft0 / fu0)) return AIM_ERR_CONVERGE;
    const double s0 = ft0 / fu0;
    const double fut0 = cu * ct * v0[1] - su * st * v0[3] +
        ctx->a * (xu * xt * hxz0[0] + (xu * zt + zu * xt) * hxz0[1] + zu * zt * hxz0[2]);
    const double ftt0 = -su * st * v0[1] - cu * ct * v0[3] +
        ctx->a * (xt * xt * hxz0[0] + 2.0 * xt * zt * hxz0[1] + zt * zt * hxz0[2]);
    const double fu1 = xu * v1[1] + zu * v1[3];
    const double ft1 = xt * v1[1] + zt * v1[3];
    const double dth1 = ((ftt0 - s0 * fut0) * th1 + (ft1 - s0 * fu1)) / fu0;
    if (!isfinite(dth1)) return AIM_ERR_CONVERGE;
    dy_out[0] = 1.0;
    dy_out[1] = s0;
    dy_out[2] = dth1;
    return AIM_OK;
}

typedef struct aim_stark_rspt_eta_ctx {
    const aim_wfn           *w;
    const aim_fci_rspt_data *rspt;
    double                  *ao;
    double                  *ap;
    double                   a;
    double                   mid;
    double                   Z_lo;
    double                   Z_hi;
    double                   u;
    double                   su;
    double                   cu;
    int                      atom_lo;
    int                      need_lchem;
    int                      nphi;
    const aim_stark_orbital *orb;
} aim_stark_rspt_eta_ctx;

typedef struct aim_stark_rspt_u_state {
    double  ode_y[3];
    double  ode_dy[3];
    double  ode_h;
    int32_t ode_rej;
    int32_t ode_rleft;
    int     ode_init;
    int     hit_tail;
    int     hit_zero;   /* the surface met a zero surface of the orbital at u_zero and ends there */
    double  u_zero;
    double  th0;
    double  th1;
} aim_stark_rspt_u_state;

typedef struct aim_stark_rspt_u_ctx {
    aim_stark_sep1_ode      mctx;
    aim_stark_rspt_eta_ctx  eta_ctx;
    aim_quad_1d_opts        eta_opts;
    aim_stark_rspt_u_state  state;
} aim_stark_rspt_u_ctx;

static int32_t aim_stark_rspt_u_save(void *buf, void *user)
{
    const aim_stark_rspt_u_ctx *u = (const aim_stark_rspt_u_ctx *)user;
    memcpy(buf, &u->state, sizeof(u->state));
    return AIM_OK;
}

static int32_t aim_stark_rspt_u_restore(const void *buf, void *user)
{
    aim_stark_rspt_u_ctx *u = (aim_stark_rspt_u_ctx *)user;
    memcpy(&u->state, buf, sizeof(u->state));
    return AIM_OK;
}

static int32_t aim_stark_rspt_eta_fn(double ct, double *f_out, void *user)
{
    aim_stark_rspt_eta_ctx *c = (aim_stark_rspt_eta_ctx *)user;
    const double *xyz = c->w->atom_xyz;
    double onemct2 = (1.0 - ct) * (1.0 + ct);
    double st = (onemct2 > 0.0) ? sqrt(onemct2) : 0.0;
    double z = c->mid + c->a * c->cu * ct;
    double r = c->a * c->su * st;
    double fac = (2.0 * AIM_FCI_PI / (double)c->nphi)
               * (c->a * c->a * c->a) * c->su * (c->cu * c->cu - ct * ct);
    double V0 = -c->Z_lo / (c->a * (c->cu + ct)) - c->Z_hi / (c->a * (c->cu - ct));
    int ndim = c->need_lchem ? 9 : 6;
    memset(f_out, 0, (size_t)ndim * sizeof(double));
    for (int ip = 0; ip < c->nphi; ++ip) {
        double phi = 2.0 * AIM_FCI_PI * (double)ip / (double)c->nphi;
        double pt[3] = {xyz[0] + r * cos(phi), xyz[1] + r * sin(phi), z};
        int32_t rc = aim_eval_ao_jet(c->w, pt, 1, c->ao);
        if (rc != AIM_OK) return rc;
        double v0[4], G0 = 0.0, v1z[4];
        rc = aim_stark_eval_mat_jet(c->w->nao, 1, c->ao, c->rspt->P0_ao, c->ap,
                                    v0, c->need_lchem ? &G0 : NULL, NULL);
        if (rc == AIM_OK)
            rc = aim_stark_eval_mat_jet(c->w->nao, 1, c->ao, c->rspt->P1z_ao, c->ap,
                                        v1z, NULL, NULL);
        if (rc != AIM_OK) return rc;
        /* Beyond a zero surface of a one-orbital density the point belongs to no atom: it is counted in the outer
         * outputs [3..5], never in the populations of the two atoms [0..2]. */
        double core = 1.0;
        if (c->orb && c->orb->zero_surface) {
            double phi_orb = 0.0;
            for (int32_t mu = 0; mu < c->w->nao; ++mu) phi_orb += c->orb->c[mu] * c->ao[mu];
            core = (c->orb->sigma * phi_orb > 0.0) ? 1.0 : 0.0;
        }
        f_out[0] += fac * v0[0] * core;
        f_out[1] += fac * v1z[0] * core;
        f_out[2] += fac * z * v1z[0] * core;
        f_out[3] += fac * v0[0] * (1.0 - core);
        f_out[4] += fac * v1z[0] * (1.0 - core);
        f_out[5] += fac * z * v1z[0] * (1.0 - core);
        if (c->need_lchem) {
            double v2z[4], G2z = 0.0, v1x[4], v2x[4], G2x = 0.0;
            rc = aim_stark_eval_mat_jet(c->w->nao, 1, c->ao, c->rspt->P2z_ao, c->ap,
                                        v2z, &G2z, NULL);
            if (rc == AIM_OK)
                rc = aim_stark_eval_mat_jet(c->w->nao, 1, c->ao, c->rspt->P1x_ao, c->ap,
                                            v1x, NULL, NULL);
            if (rc == AIM_OK)
                rc = aim_stark_eval_mat_jet(c->w->nao, 1, c->ao, c->rspt->P2x_ao, c->ap,
                                            v2x, &G2x, NULL);
            if (rc != AIM_OK) return rc;
            f_out[6] += fac * (G0 + V0 * v0[0]);
            f_out[7] += fac * (G2z + V0 * v2z[0] - c->rspt->qe_eff * z * v1z[0]);
            f_out[8] += fac * (G2x + V0 * v2x[0] - c->rspt->qe_eff * pt[0] * v1x[0]);
        }
    }
    return AIM_OK;
}

/* Layout of the u integrand and of its integral: the zero-field populations of atom 0 and atom 1 (the regions of the
 * two atoms, bounded by the zero-flux surface and, for a one-orbital density, by its zero surfaces), the field
 * derivatives of the population and of the z moment of each atom, the same three quantities of the regions beyond the
 * zero surfaces, and for the one-electron L_chem closure the energy and the two second-order integrals. */
enum {
    AIM_STARK_U_N0 = 0,
    AIM_STARK_U_N1 = 1,
    AIM_STARK_U_DN0 = 2,
    AIM_STARK_U_MU0 = 3,
    AIM_STARK_U_MU1 = 4,
    AIM_STARK_U_DN1 = 5,
    AIM_STARK_U_NOUT = 6,
    AIM_STARK_U_DNOUT = 7,
    AIM_STARK_U_MUOUT = 8,
    AIM_STARK_U_BASE = 9,
    AIM_STARK_U_E = 9,
    AIM_STARK_U_C2Z = 10,
    AIM_STARK_U_C2X = 11,
    AIM_STARK_U_LCHEM = 12
};

static double aim_stark_hermite3(double ua, double ub, double ya, double yb, double da, double db, double u)
{
    const double h = ub - ua, t = (u - ua) / h, t2 = t * t, t3 = t2 * t;
    return (2.0 * t3 - 3.0 * t2 + 1.0) * ya + (t3 - 2.0 * t2 + t) * h * da +
           (-2.0 * t3 + 3.0 * t2) * yb + (t3 - t2) * h * db;
}

/* The accepted step from (ua, ya) to (ub, yb) ended past a zero of the orbital on the surface. Locate it on the cubic
 * Hermite interpolant of the step (an order-4 dense output built from the stored end values and slopes) and put the
 * state there: the surface ends at that point. */
static int32_t aim_stark_rspt_zero_event(
    aim_stark_rspt_u_ctx *ctx, double ua, const double ya[3], const double da[3])
{
    aim_stark_rspt_u_state *s = &ctx->state;
    const double ub = s->ode_y[0];
    const double yb1 = s->ode_y[1], yb2 = s->ode_y[2];
    const double db1 = s->ode_dy[1], db2 = s->ode_dy[2];
    const aim_stark_sep1_ode *m = &ctx->mctx;
    double lo = ua, hi = ub;
    for (int it = 0; it < 200 && hi - lo > 4.0 * DBL_EPSILON * fmax(1.0, fabs(hi)); ++it) {
        const double mid_u = 0.5 * (lo + hi);
        const double th = aim_stark_hermite3(ua, ub, ya[1], yb1, da[1], db1, mid_u);
        const double xyz[3] = {
            m->w->atom_xyz[0] + m->a * sinh(mid_u) * sin(th), m->w->atom_xyz[1],
            m->mid + m->a * cosh(mid_u) * cos(th)};
        const double phi = aim_stark_orbital_value_at(m->w, m->orb->c, xyz, m->ao);
        if (!isfinite(phi)) return AIM_ERR_CONVERGE;
        if (m->orb->sigma * phi > 0.0) lo = mid_u; else hi = mid_u;
    }
    const double uz = 0.5 * (lo + hi);
    s->ode_y[0] = uz;
    s->ode_y[1] = aim_stark_hermite3(ua, ub, ya[1], yb1, da[1], db1, uz);
    s->ode_y[2] = aim_stark_hermite3(ua, ub, ya[2], yb2, da[2], db2, uz);
    s->hit_zero = 1;
    s->u_zero = uz;
    return AIM_OK;
}

static int32_t aim_stark_rspt_u_fn(double u, double *f_out, void *user)
{
    aim_stark_rspt_u_ctx *ctx = (aim_stark_rspt_u_ctx *)user;
    aim_stark_rspt_u_state *s = &ctx->state;
    int32_t rc = AIM_OK;
    if (!s->hit_tail && !s->hit_zero) {
        if (!s->ode_init) {
            ctx->mctx.hit_tail = 0;
            rc = aim_stark_sep1_rhs(&ctx->mctx, s->ode_y, s->ode_dy, NULL);
            if (ctx->mctx.hit_tail) {
                s->hit_tail = 1;
            } else if (rc != AIM_OK) {
                return rc;
            } else {
                s->ode_init = 1;
            }
        }
        for (int32_t step = 0; !s->hit_tail && s->ode_y[0] < u - 1e-13 * fmax(1.0, u); ++step) {
            if (step >= 20000) return AIM_ERR_CONVERGE;
            const double rem = u - s->ode_y[0];
            const double h_min = fmin(1e-12, 0.25 * rem);
            double h_try = fmin(s->ode_h, rem), acc_h = 0.0;
            const double prev_h = s->ode_h;
            const double ua = s->ode_y[0];
            const double ya[3] = {s->ode_y[0], s->ode_y[1], s->ode_y[2]};
            const double da[3] = {s->ode_dy[0], s->ode_dy[1], s->ode_dy[2]};
            ctx->mctx.hit_tail = 0;
            rc = aim_oden_advance_step(
                3, aim_stark_sep1_rhs, NULL, &ctx->mctx,
                1e-10, 1e-10, h_min, rem, 3, 2.0, 3,
                s->ode_y, s->ode_dy, &h_try, &s->ode_rej, &s->ode_rleft, NULL, &acc_h, NULL);
            if (ctx->mctx.hit_tail) {
                s->hit_tail = 1;
                break;
            }
            if (rc != AIM_OK || !(s->ode_y[1] > 0.0 && s->ode_y[1] < AIM_FCI_PI)) {
                return (rc == AIM_OK) ? AIM_ERR_CONVERGE : rc;
            }
            s->ode_h = (prev_h > rem && fabs(acc_h - rem) <= 1e-14 * fmax(1.0, rem))
                       ? prev_h : h_try;
            /* A zero surface of the orbital ends the zero-flux surface: beyond it no atom has a boundary. */
            if (ctx->mctx.orb && ctx->mctx.orb->zero_surface) {
                const aim_stark_orbital *orb = ctx->mctx.orb;
                const double xyz[3] = {
                    ctx->mctx.w->atom_xyz[0] + ctx->mctx.a * sinh(s->ode_y[0]) * sin(s->ode_y[1]),
                    ctx->mctx.w->atom_xyz[1],
                    ctx->mctx.mid + ctx->mctx.a * cosh(s->ode_y[0]) * cos(s->ode_y[1])};
                const double phi = aim_stark_orbital_value_at(ctx->mctx.w, orb->c, xyz, ctx->mctx.ao);
                if (!isfinite(phi)) return AIM_ERR_CONVERGE;
                if (!(orb->sigma * phi > 0.0)) {
                    rc = aim_stark_rspt_zero_event(ctx, ua, ya, da);
                    if (rc != AIM_OK) return rc;
                    break;
                }
            }
        }
        s->th0 = s->ode_y[1];
        s->th1 = s->ode_y[2];
    }

    const int need_lchem = ctx->eta_ctx.need_lchem;
    const int n_u = need_lchem ? AIM_STARK_U_LCHEM : AIM_STARK_U_BASE;
    const int n_eta = need_lchem ? 9 : 6;
    memset(f_out, 0, (size_t)n_u * sizeof(double));
    ctx->eta_ctx.u = u;
    ctx->eta_ctx.su = sinh(u);
    ctx->eta_ctx.cu = cosh(u);
    const double ct0 = cos(s->th0), st0 = sin(s->th0);
    double pop1_side[2] = {0.0, 0.0}, mom1_side[2] = {0.0, 0.0};
    double pop_out = 0.0, pop1_out = 0.0, mom1_out = 0.0;
    aim_quad_1d_opts eta_opts = ctx->eta_opts;
    double eta_roots[AIM_STARK_ETA_ROOTS_MAX];
    int32_t n_roots = 0;
    if (ctx->eta_ctx.orb && ctx->eta_ctx.orb->zero_surface) {
        rc = aim_stark_orbital_eta_roots(ctx->eta_ctx.w, ctx->eta_ctx.orb, ctx->eta_ctx.a, ctx->eta_ctx.mid,
                                         ctx->eta_ctx.su, ctx->eta_ctx.cu, ctx->eta_ctx.ao, &n_roots, eta_roots);
        if (rc != AIM_OK) return rc;
        eta_opts.n_splits = n_roots;
        eta_opts.splits = n_roots > 0 ? eta_roots : NULL;
    }
    for (int side = 0; side < 2; ++side) {
        double eta0 = side ? ct0 : -1.0;
        double eta1 = side ? 1.0 : ct0;
        int atom = side ? (1 - ctx->eta_ctx.atom_lo) : ctx->eta_ctx.atom_lo;
        double val[9] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        rc = aim_quad_1d_vec(NULL, eta0, eta1, n_eta, aim_stark_rspt_eta_fn, &ctx->eta_ctx,
                             &eta_opts, val, NULL);
        if (rc != AIM_OK) return rc;
        f_out[atom] += val[0];
        pop1_side[atom] += val[1];
        mom1_side[atom] += val[2];
        pop_out += val[3];
        pop1_out += val[4];
        mom1_out += val[5];
        if (need_lchem) {
            f_out[AIM_STARK_U_E] += val[6];
            f_out[AIM_STARK_U_C2Z] += val[7];
            f_out[AIM_STARK_U_C2X] += val[8];
        }
    }

    /* The zero-flux surface moves with the field: the population it hands from one atom to the other is rho0 times
     * the displacement of the surface. It has no boundary beyond the zero surface where it ends. */
    if (!s->hit_zero) {
        const double a = ctx->eta_ctx.a, su = ctx->eta_ctx.su, cu = ctx->eta_ctx.cu;
        const double z_b = ctx->eta_ctx.mid + a * cu * ct0;
        const double pt_b[3] = {
            ctx->eta_ctx.w->atom_xyz[0] + a * su * st0,
            ctx->eta_ctx.w->atom_xyz[1],
            z_b
        };
        const int32_t nao = ctx->eta_ctx.w->nao;
        rc = aim_eval_ao_jet(ctx->eta_ctx.w, pt_b, 0, ctx->eta_ctx.ao);
        if (rc != AIM_OK) return rc;
        rc = aim_dgemv(0, nao, nao, 1.0, ctx->eta_ctx.rspt->P0_ao, ctx->eta_ctx.ao, 0.0, ctx->eta_ctx.ap);
        if (rc != AIM_OK) return rc;
        double bnd_rho0 = 0.0;
        for (int32_t mu = 0; mu < nao; ++mu) bnd_rho0 += ctx->eta_ctx.ao[mu] * ctx->eta_ctx.ap[mu];
        const double eta1_dF = -st0 * s->th1;
        const double fac_2pi = 2.0 * AIM_FCI_PI * (a * a * a) * su * (cu * cu - ct0 * ct0);
        const double bnd_pop = eta1_dF * fac_2pi * bnd_rho0;
        const double bnd_mom = eta1_dF * fac_2pi * z_b * bnd_rho0;
        if (ctx->eta_ctx.atom_lo == 0) {
            pop1_side[0] += bnd_pop;
            pop1_side[1] -= bnd_pop;
            mom1_side[0] += bnd_mom;
            mom1_side[1] -= bnd_mom;
        } else {
            pop1_side[0] -= bnd_pop;
            pop1_side[1] += bnd_pop;
            mom1_side[0] -= bnd_mom;
            mom1_side[1] += bnd_mom;
        }
    }
    f_out[AIM_STARK_U_DN0] = pop1_side[0];
    f_out[AIM_STARK_U_MU0] = mom1_side[0];
    f_out[AIM_STARK_U_MU1] = mom1_side[1];
    f_out[AIM_STARK_U_DN1] = pop1_side[1];
    f_out[AIM_STARK_U_NOUT] = pop_out;
    f_out[AIM_STARK_U_DNOUT] = pop1_out;
    f_out[AIM_STARK_U_MUOUT] = mom1_out;
    return AIM_OK;
}

static int32_t aim_stark_prolate_rspt_basins(
    const aim_wfn *w,
    const aim_fci_config *cfg,
    const aim_fci_rspt_data *rspt,
    aim_stark_closure_report *out)
{
    if (!w || !cfg || !rspt || !out || w->n_atoms != 2 || w->nao <= 0) return AIM_ERR_ARG;
    const double *xyz = w->atom_xyz;
    double a = 0.5 * fabs(xyz[5] - xyz[2]), mid = 0.5 * (xyz[2] + xyz[5]);
    if (!(a > 0.0)) return AIM_ERR_ARG;
    const int atom_lo = (xyz[2] < xyz[5]) ? 0 : 1;
    const int atom_hi = 1 - atom_lo;
    const size_t ncomp2 = (size_t)AIM_AO_JET_NCOMP(2);
    if ((size_t)w->nao > SIZE_MAX / (ncomp2 * sizeof(double))) return AIM_ERR_RANGE;
    double *ao = (double *)calloc(ncomp2 * (size_t)w->nao, sizeof(double));
    double *ap = (double *)calloc(ncomp2 * (size_t)w->nao, sizeof(double));
    if (!ao || !ap) { free(ao); free(ap); return AIM_ERR_NOMEM; }

    int32_t rc = AIM_OK;
    aim_stark_orbital orb;
    memset(&orb, 0, sizeof(orb));
    int have_orb = 0;
    double z_bcp = mid;
    if (cfg->enable_neo_fci || w->atomic_Z[0] != w->atomic_Z[1]) {
        double lo = mid - 0.9 * a, hi = mid + 0.9 * a;
        for (int i = -2; i < 48; ++i) {
            double pt[3] = {xyz[0], xyz[1], (i == -2) ? lo : ((i == -1) ? hi : 0.5 * (lo + hi))};
            double v0[4];
            rc = aim_eval_ao_jet(w, pt, 1, ao);
            if (rc == AIM_OK) rc = aim_stark_eval_mat_jet(w->nao, 1, ao, rspt->P0_ao, ap, v0, NULL, NULL);
            if (rc != AIM_OK) goto done;
            if ((i == -2 && v0[3] >= 0.0) || (i == -1 && v0[3] <= 0.0)) {
                rc = AIM_ERR_CONVERGE;
                goto done;
            }
            if (i >= 0) {
                if (v0[3] > 0.0) hi = pt[2]; else lo = pt[2];
            }
        }
        z_bcp = 0.5 * (lo + hi);
    }
    double th_bcp = acos((z_bcp - mid) / a);
    double pt_bcp[3] = {xyz[0], xyz[1], z_bcp};
    double v0_bcp[4], hxz0_bcp[3], v1z_bcp[4];
    rc = aim_eval_ao_jet(w, pt_bcp, 2, ao);
    if (rc == AIM_OK) rc = aim_stark_eval_mat_jet(w->nao, 2, ao, rspt->P0_ao, ap, v0_bcp, NULL, hxz0_bcp);
    if (rc == AIM_OK) rc = aim_stark_eval_mat_jet(w->nao, 1, ao, rspt->P1z_ao, ap, v1z_bcp, NULL, NULL);
    if (rc != AIM_OK || !(hxz0_bcp[2] > 0.0)) {
        if (rc == AIM_OK) rc = AIM_ERR_CONVERGE;
        goto done;
    }
    out->dz_bcp_dFz = -v1z_bcp[3] / hxz0_bcp[2];
    double st_b = sin(th_bcp);
    double th1_0 = (st_b > 1e-12) ? (-out->dz_bcp_dFz / (a * st_b)) : 0.0;

    double min_exp = w->terms[0].alpha;
    for (int32_t k = 1; k < w->ao_term_off[w->nao]; ++k) min_exp = fmin(min_exp, w->terms[k].alpha);
    double umax = acosh(1.0 + sqrt(55.0 / min_exp) / a);
    const int need_lchem = (!cfg->enable_neo_fci && cfg->clamped_bo && rspt->n_elec == 1);
    const int n_u = need_lchem ? AIM_STARK_U_LCHEM : AIM_STARK_U_BASE;

    /* A one-orbital density takes the orbital form of the surface equations, which is regular through the zero
     * surfaces that a diffuse basis gives the orbital far out (see aim_stark_orbital). The surface ends where it meets
     * one, and what lies beyond is reported as regions of its own, never assigned to an atom. */
    rc = aim_stark_orbital_factor(w, rspt, &orb, &have_orb);
    if (rc != AIM_OK) goto done;
    if (have_orb) {
        rc = aim_stark_orbital_scan(w, &orb, a, mid, umax, ao);
        if (rc != AIM_OK) goto done;
    }

    aim_stark_rspt_u_ctx uctx;
    memset(&uctx, 0, sizeof(uctx));
    uctx.mctx = (aim_stark_sep1_ode){w, rspt, a, mid, ao, ap, 0, have_orb ? &orb : NULL};
    uctx.eta_ctx = (aim_stark_rspt_eta_ctx){
        w, rspt, ao, ap, a, mid, w->atomic_Z[atom_lo], w->atomic_Z[atom_hi],
        0.0, 0.0, 1.0, atom_lo, need_lchem, need_lchem ? 12 : 1, have_orb ? &orb : NULL
    };
    uctx.eta_opts = (aim_quad_1d_opts){1e-11, 1e-11, 128, 12, 0, 0, NULL};
    uctx.state.ode_y[0] = 1e-4;
    uctx.state.ode_y[1] = th_bcp;
    uctx.state.ode_y[2] = th1_0;
    uctx.state.ode_dy[0] = 1.0;
    uctx.state.ode_dy[1] = 0.0;
    uctx.state.ode_dy[2] = 0.0;
    uctx.state.ode_h = 0.005;
    uctx.state.th0 = th_bcp;
    uctx.state.th1 = th1_0;

    const aim_quad_1d_opts u_opts = {1e-11, 1e-11, 256, 36, 0, 0, NULL};
    double u_int[AIM_STARK_U_LCHEM] = {0.0};
    rc = aim_quad_1d_mono(
        NULL, 0.0, umax, n_u,
        sizeof(aim_stark_rspt_u_state), aim_stark_rspt_u_save, aim_stark_rspt_u_restore,
        aim_stark_rspt_u_fn, &uctx, &u_opts, u_int, NULL);
    if (rc != AIM_OK) goto done;
    /* Raw closure of the populations of the regions: the two atoms and what lies beyond the zero surfaces. Nothing is
     * rescaled; a residual above the tolerance is a failure, not a correction. */
    if (fabs((u_int[AIM_STARK_U_N0] + u_int[AIM_STARK_U_N1] + u_int[AIM_STARK_U_NOUT]) - (double)rspt->n_elec) >
        1e-6 * (double)rspt->n_elec) {
        rc = AIM_ERR_CONVERGE;
        goto done;
    }

    out->dN_A_dFz = u_int[AIM_STARK_U_DN0];
    out->N_outer = u_int[AIM_STARK_U_NOUT];
    out->dN_outer_dFz = u_int[AIM_STARK_U_DNOUT];
    out->u_zero_surface = uctx.state.hit_zero ? uctx.state.u_zero : NAN;
    if (cfg->enable_neo_fci) {
        out->alpha_par_aim_sum = NAN;
        out->alpha_par_closure_err = NAN;
        out->alpha_par_ct = NAN;
        out->alpha_par_pol = NAN;
        out->alpha_par_outer = NAN;
    } else {
        const double dmu_A = rspt->qe_eff * u_int[AIM_STARK_U_MU0];
        const double dmu_B = rspt->qe_eff * u_int[AIM_STARK_U_MU1];
        const double dmu_O = rspt->qe_eff * u_int[AIM_STARK_U_MUOUT];
        out->alpha_par_outer = dmu_O;
        out->alpha_par_aim_sum = dmu_A + dmu_B + dmu_O;
        out->alpha_par_closure_err = fabs(out->alpha_par_aim_sum - out->alpha_par_ff);
        const double dqA = rspt->qe_eff * out->dN_A_dFz;
        const double dqB = rspt->qe_eff * u_int[AIM_STARK_U_DN1];
        out->alpha_par_ct = xyz[2] * dqA + xyz[5] * dqB;
        out->alpha_par_pol = out->alpha_par_aim_sum - out->alpha_par_ct;
    }
    if (need_lchem) {
        double v_nn = w->atomic_Z[0] * w->atomic_Z[1] / (2.0 * a);
        out->E_aim_closure_err = fabs((u_int[AIM_STARK_U_E] + v_nn) - out->E0_ha);
        out->c2_par_aim_lchem = u_int[AIM_STARK_U_C2Z];
        out->c2_perp_aim_lchem = u_int[AIM_STARK_U_C2X];
    } else {
        out->E_aim_closure_err = NAN;
        out->c2_par_aim_lchem = NAN;
        out->c2_perp_aim_lchem = NAN;
    }

done:
    aim_stark_orbital_free(&orb);
    free(ao);
    free(ap);
    return rc;
}

static int32_t aim_stark_1e_hylleraas_da_dR(
    const double *Z,
    const double *xyz,
    const char *basis_name,
    const aim_fci_rspt_data *rspt,
    double *da_dR_out)
{
    aim_fci_shell_list sl;
    aim_wfn *seed = aim_fci_build_basis_shells(2, Z, xyz, basis_name, NULL, &sl);
    if (!seed) return AIM_ERR_NOMEM;
    const int32_t nao = seed->nao;
    const int32_t max_t = (nao > 0) ? seed->ao_term_off[nao] : 0;
    const int32_t n_mo = rspt->n_mo;
    const double dz = xyz[5] - xyz[2];
    const double R = fabs(dz);
    const double mid = 0.5 * (xyz[2] + xyz[5]);
    if (max_t <= 0 || !(R > 0.0) || nao > INT32_MAX / 2 || max_t > INT32_MAX / 3) {
        aim_wfn_destroy(seed);
        aim_fci_sl_free(&sl);
        return AIM_ERR_RANGE;
    }
    const double s_atom[2] = {(xyz[2] - mid) / R, (xyz[5] - mid) / R};

    const int32_t cap = 3 * max_t;
    int32_t *ao_atom = (int32_t *)calloc((size_t)nao, sizeof(int32_t));
    int32_t *pctr = (int32_t *)calloc((size_t)cap, sizeof(int32_t));
    int32_t *plx = (int32_t *)calloc((size_t)cap * 3u, sizeof(int32_t));
    double *pex = (double *)calloc((size_t)cap, sizeof(double));
    double *mocc = (double *)calloc((size_t)(2 * nao), sizeof(double));
    if (!ao_atom || !pctr || !plx || !pex || !mocc) {
        free(ao_atom); free(pctr); free(plx); free(pex); free(mocc);
        aim_wfn_destroy(seed); aim_fci_sl_free(&sl);
        return AIM_ERR_NOMEM;
    }
    mocc[0] = 1.0;

    int32_t np = 0;
    for (int32_t mu = 0; mu < nao; ++mu) {
        for (int32_t t = seed->ao_term_off[mu]; t < seed->ao_term_off[mu + 1]; ++t) {
            const aim_prim_term *trm = &seed->terms[t];
            double d0 = (trm->center[0] - xyz[0]) * (trm->center[0] - xyz[0]) +
                        (trm->center[1] - xyz[1]) * (trm->center[1] - xyz[1]) +
                        (trm->center[2] - xyz[2]) * (trm->center[2] - xyz[2]);
            double d1 = (trm->center[0] - xyz[3]) * (trm->center[0] - xyz[3]) +
                        (trm->center[1] - xyz[4]) * (trm->center[1] - xyz[4]) +
                        (trm->center[2] - xyz[5]) * (trm->center[2] - xyz[5]);
            int32_t best_a = (d1 < d0) ? 1 : 0;
            if (t == seed->ao_term_off[mu]) ao_atom[mu] = best_a;
            int32_t lz_arr[3] = {trm->exp_xyz[2], trm->exp_xyz[2] - 1, trm->exp_xyz[2] + 1};
            for (int c = 0; c < 3; ++c) {
                if (lz_arr[c] < 0) continue;
                int found = -1;
                for (int32_t u = 0; u < np; ++u) {
                    if (pctr[u] == best_a && plx[3 * u] == trm->exp_xyz[0] &&
                        plx[3 * u + 1] == trm->exp_xyz[1] && plx[3 * u + 2] == lz_arr[c] &&
                        pex[u] == trm->alpha) {
                        found = u;
                        break;
                    }
                }
                if (found < 0 && np < cap) {
                    pctr[np] = best_a;
                    plx[3 * np + 0] = trm->exp_xyz[0];
                    plx[3 * np + 1] = trm->exp_xyz[1];
                    plx[3 * np + 2] = lz_arr[c];
                    pex[np] = trm->alpha;
                    ++np;
                }
            }
        }
    }

    const int32_t n2a = 2 * nao;
    double *C_all = (double *)calloc((size_t)n2a * (size_t)np, sizeof(double));
    if (!C_all) {
        free(ao_atom); free(pctr); free(plx); free(pex); free(mocc);
        aim_wfn_destroy(seed); aim_fci_sl_free(&sl);
        return AIM_ERR_NOMEM;
    }
    for (int32_t mu = 0; mu < nao; ++mu) {
        for (int32_t t = seed->ao_term_off[mu]; t < seed->ao_term_off[mu + 1]; ++t) {
            const aim_prim_term *trm = &seed->terms[t];
            int32_t best_a = ao_atom[mu];
            int32_t lz_arr[3] = {trm->exp_xyz[2], trm->exp_xyz[2] - 1, trm->exp_xyz[2] + 1};
            double w_arr[3] = {
                trm->weight,
                (double)trm->exp_xyz[2] * trm->weight,
                -2.0 * trm->alpha * trm->weight
            };
            int32_t row_arr[3] = {mu, nao + mu, nao + mu};
            for (int c = 0; c < 3; ++c) {
                if (lz_arr[c] < 0) continue;
                for (int32_t u = 0; u < np; ++u) {
                    if (pctr[u] == best_a && plx[3 * u] == trm->exp_xyz[0] &&
                        plx[3 * u + 1] == trm->exp_xyz[1] && plx[3 * u + 2] == lz_arr[c] &&
                        pex[u] == trm->alpha) {
                        C_all[(size_t)row_arr[c] * (size_t)np + (size_t)u] += w_arr[c];
                        break;
                    }
                }
            }
        }
    }

    aim_wfn *dw = aim_wfn_create_raw_prims(
        2, Z, xyz, np, pctr, NULL, plx, pex, n2a, mocc, C_all, NULL, 0, NULL, NULL, NULL);
    free(pctr); free(plx); free(pex); free(mocc);
    aim_wfn_destroy(seed);
    aim_fci_sl_free(&sl);
    if (!dw) { free(ao_atom); free(C_all); return AIM_ERR_NOMEM; }

    size_t np2 = (size_t)np * (size_t)np;
    size_t ld2 = (size_t)n2a * (size_t)n2a;
    size_t n2 = (size_t)nao * (size_t)nao;
    double *S_p = (double *)calloc(np2, sizeof(double));
    double *T_p = (double *)calloc(np2, sizeof(double));
    double *V0_p = (double *)calloc(np2, sizeof(double));
    double *V1_p = (double *)calloc(np2, sizeof(double));
    double *D3_p = (double *)calloc(3u * np2, sizeof(double));
    double *tmp = (double *)calloc((size_t)n2a * (size_t)np, sizeof(double));
    double *M2 = (double *)calloc(ld2, sizeof(double));
    double *S_ao = (double *)calloc(n2, sizeof(double));
    double *Dz_ao = (double *)calloc(n2, sizeof(double));
    double *S_der = (double *)calloc(n2, sizeof(double));
    double *H_der = (double *)calloc(n2, sizeof(double));
    double *Dz_der = (double *)calloc(n2, sizeof(double));
    double *W_ao = (double *)calloc(n2, sizeof(double));
    double *WC0 = (double *)calloc((size_t)nao, sizeof(double));
    double *SC0 = (double *)calloc((size_t)nao, sizeof(double));
    double *WC1 = (double *)calloc((size_t)nao, sizeof(double));
    double *C0_der = (double *)calloc((size_t)nao, sizeof(double));
    double *D_C0d = (double *)calloc((size_t)nao, sizeof(double));
    double *Dd_C0 = (double *)calloc((size_t)nao, sizeof(double));
    double *m_wk = (double *)calloc((size_t)n_mo, sizeof(double));
    double *coef = (double *)calloc((size_t)n_mo, sizeof(double));
    int32_t rc = AIM_OK;
    if (!S_p || !T_p || !V0_p || !V1_p || !D3_p || !tmp || !M2 ||
        !S_ao || !Dz_ao || !S_der || !H_der || !Dz_der || !W_ao ||
        !WC0 || !SC0 || !WC1 || !C0_der || !D_C0d || !Dd_C0 || !m_wk || !coef) {
        rc = AIM_ERR_NOMEM;
    } else {
        const double g0[3] = {0.0, 0.0, 0.0};
        dw->atomic_Z[0] = Z[0]; dw->atomic_Z[1] = 0.0;
        rc = aim_md_int1e(dw, S_p, T_p, V0_p);
        if (rc == AIM_OK) {
            dw->atomic_Z[0] = 0.0; dw->atomic_Z[1] = Z[1];
            rc = aim_md_int1e(dw, NULL, NULL, V1_p);
        }
        if (rc == AIM_OK) rc = aim_md_int1e_multipole(dw, g0, 1, D3_p, NULL);

        const double *p_mats[5] = {S_p, T_p, V0_p, V1_p, D3_p + 2u * np2};
        for (int m = 0; m < 5 && rc == AIM_OK; ++m) {
            rc = aim_dgemm(0, 0, n2a, np, np, 1.0, C_all, p_mats[m], 0.0, tmp);
            if (rc == AIM_OK) rc = aim_dgemm(0, 1, n2a, n2a, np, 1.0, tmp, C_all, 0.0, M2);
            if (rc != AIM_OK) break;
            for (int32_t mu = 0; mu < nao; ++mu) {
                const double smu = s_atom[ao_atom[mu]];
                for (int32_t nu = 0; nu < nao; ++nu) {
                    const double snu = s_atom[ao_atom[nu]];
                    const size_t mn = (size_t)mu * (size_t)nao + (size_t)nu;
                    const size_t dmn = (size_t)(nao + mu) * (size_t)n2a + (size_t)nu;
                    const size_t dnm = (size_t)(nao + nu) * (size_t)n2a + (size_t)mu;
                    const double m00 = M2[(size_t)mu * (size_t)n2a + (size_t)nu];
                    const double md1 = M2[dmn], md2 = M2[dnm];
                    if (m == 0) {
                        S_ao[mn] = m00;
                        S_der[mn] = -smu * md1 - snu * md2;
                    } else if (m == 1) {
                        H_der[mn] += rspt->kin_scale * (-smu * md1 - snu * md2);
                    } else if (m == 2 || m == 3) {
                        double sc = s_atom[m - 2];
                        H_der[mn] += -(smu - sc) * md1 - (snu - sc) * md2;
                    } else {
                        Dz_ao[mn] = rspt->qe_eff * m00;
                        Dz_der[mn] = rspt->qe_eff * (-smu * md1 - snu * md2);
                    }
                }
            }
        }
        if (rc == AIM_OK) {
            for (size_t idx = 0; idx < n2; ++idx) W_ao[idx] = H_der[idx] - rspt->E0_el * S_der[idx];
            rc = aim_dgemv(0, nao, nao, 1.0, W_ao, rspt->C0_ao, 0.0, WC0);
            if (rc == AIM_OK) rc = aim_dgemv(0, nao, nao, 1.0, S_der, rspt->C0_ao, 0.0, SC0);
            if (rc == AIM_OK) rc = aim_dgemv(0, nao, nao, 1.0, W_ao, rspt->C1z_ao, 0.0, WC1);
            if (rc == AIM_OK) rc = aim_dgemv(1, nao, n_mo, 1.0, rspt->U_ao_mo, WC0, 0.0, m_wk);
            if (rc == AIM_OK) {
                double dE0 = 0.0, c0sc0 = 0.0;
                for (int32_t mu = 0; mu < nao; ++mu) {
                    dE0 += rspt->C0_ao[mu] * WC0[mu];
                    c0sc0 += rspt->C0_ao[mu] * SC0[mu];
                }
                for (int32_t mu = 0; mu < nao; ++mu) C0_der[mu] = -0.5 * c0sc0 * rspt->C0_ao[mu];
                for (int32_t k = 1; k < n_mo; ++k) {
                    double dE = rspt->ev_mo[k] - rspt->E0_el;
                    coef[k] = (dE > 1e-10) ? (-m_wk[k] / dE) : 0.0;
                }
                rc = aim_dgemv(0, nao, n_mo, 1.0, rspt->U_ao_mo, coef, 1.0, C0_der);
                for (size_t idx = 0; idx < n2 && rc == AIM_OK; ++idx)
                    W_ao[idx] = Dz_der[idx] - rspt->m0_z * S_der[idx];
                if (rc == AIM_OK) rc = aim_dgemv(0, nao, nao, 1.0, W_ao, rspt->C0_ao, 0.0, Dd_C0);
                for (size_t idx = 0; idx < n2 && rc == AIM_OK; ++idx)
                    W_ao[idx] = Dz_ao[idx] - rspt->m0_z * S_ao[idx];
                if (rc == AIM_OK) rc = aim_dgemv(0, nao, nao, 1.0, W_ao, C0_der, 0.0, D_C0d);
                if (rc == AIM_OK) {
                    double t1 = 0.0, t2 = 0.0, t3 = 0.0;
                    for (int32_t mu = 0; mu < nao; ++mu) {
                        t1 += rspt->C1z_ao[mu] * WC1[mu];
                        t2 += rspt->C1z_ao[mu] * Dd_C0[mu];
                        t3 += rspt->C1z_ao[mu] * D_C0d[mu];
                    }
                    double dE2_dR = t1 - dE0 * rspt->c1_z_norm2 - 2.0 * t2 - 2.0 * t3;
                    *da_dR_out = -2.0 * dE2_dR;
                }
            }
        }
    }

    aim_wfn_destroy(dw);
    free(ao_atom); free(C_all);
    free(S_p); free(T_p); free(V0_p); free(V1_p); free(D3_p); free(tmp); free(M2);
    free(S_ao); free(Dz_ao); free(S_der); free(H_der); free(Dz_der); free(W_ao);
    free(WC0); free(SC0); free(WC1); free(C0_der); free(D_C0d); free(Dd_C0); free(m_wk); free(coef);
    return rc;
}

int32_t aim_eval_stark_closure(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *nuclear_masses_me,
    const double *atom_xyz_bohr,
    const char *basis_name,
    int32_t clamped_bo,
    int32_t enable_neo_fci,
    aim_stark_closure_report *out)
{
    if (n_atoms <= 0 || !nuclear_charges || !atom_xyz_bohr || !out) return AIM_ERR_ARG;
    if (n_atoms != 2 || atom_xyz_bohr[0] != atom_xyz_bohr[3] || atom_xyz_bohr[1] != atom_xyz_bohr[4])
        return AIM_ERR_UNSUPPORTED;
    memset(out, 0, sizeof(*out));
    out->c2_par_virial_identity = NAN;
    out->u_zero_surface = NAN;
    double dx = atom_xyz_bohr[3] - atom_xyz_bohr[0];
    double dy = atom_xyz_bohr[4] - atom_xyz_bohr[1];
    double dz = atom_xyz_bohr[5] - atom_xyz_bohr[2];
    double R = sqrt(dx * dx + dy * dy + dz * dz);
    out->R_bohr = R;

    aim_fci_config cfg;
    aim_fci_config_default(&cfg);
    cfg.basis_name = basis_name;
    cfg.net_charge = (n_atoms == 2 && nuclear_charges[0] == 1.0 && nuclear_charges[1] == 1.0) ? 1 : 0;
    cfg.multiplicity = 0;
    cfg.n_roots = 1;
    cfg.clamped_bo = clamped_bo;
    cfg.enable_neo_fci = enable_neo_fci;

    aim_fci_result r0 = {0}, rsh = {0};
    aim_fci_rspt_data rspt = {0}, rspt_sh = {0};
    int32_t rc = aim_run_fci_with_rspt(ctx, n_atoms, nuclear_charges, nuclear_masses_me,
                                       atom_xyz_bohr, &cfg, &rspt, &r0);
    if (rc == AIM_OK && !r0.root_wfn[0]) rc = AIM_ERR_CONVERGE;
    if (rc != AIM_OK) goto cleanup;

    out->E0_ha = r0.energies_ha[0];
    out->mu_z0_au = r0.dipole_au[2];
    out->T_elec_ha = r0.electronic_kinetic_ha;
    out->T_nuc_ha = r0.nuclear_kinetic_ha;
    out->cusp_slope_ratio = r0.cusp_slope_ratio;
    out->c2_par_exact = rspt.c2_exact[2];
    out->c2_perp_exact = rspt.c2_exact[0];
    out->alpha_par_ff = -2.0 * out->c2_par_exact;
    out->alpha_perp_ff = -2.0 * out->c2_perp_exact;
    out->alpha_par_sos = r0.alpha_sos_au[8];
    out->alpha_perp_sos = r0.alpha_sos_au[0];
    out->c2_par_bader_negT = -rspt.T_c2[2];
    out->c2_perp_bader_negT = -rspt.T_c2[0];

    rc = aim_stark_prolate_rspt_basins(r0.root_wfn[0], &cfg, &rspt, out);
    if (rc != AIM_OK) goto cleanup;

    /* Check 3D (+7, -5, +10) bohr origin shift invariance */
    {
        double xyz_sh[6] = {
            atom_xyz_bohr[0] + 7.0, atom_xyz_bohr[1] - 5.0, atom_xyz_bohr[2] + 10.0,
            atom_xyz_bohr[3] + 7.0, atom_xyz_bohr[4] - 5.0, atom_xyz_bohr[5] + 10.0
        };
        if (aim_run_fci_with_rspt(ctx, n_atoms, nuclear_charges, nuclear_masses_me,
                                  xyz_sh, &cfg, &rspt_sh, &rsh) == AIM_OK) {
            out->alpha_par_origin_shift_err = fabs((-2.0 * rspt_sh.c2_exact[2]) - out->alpha_par_ff);
        } else {
            rc = AIM_ERR_CONVERGE;
        }
    }

    /* Analytic virial identity S_B = 1.5 alpha_par - 0.5 R d alpha_par / dR */
    if (rc == AIM_OK && !enable_neo_fci && rspt.n_elec == 1 && rspt.C0_ao && rspt.C1z_ao) {
        double da_dR = 0.0;
        rc = aim_stark_1e_hylleraas_da_dR(nuclear_charges, atom_xyz_bohr, basis_name, &rspt, &da_dR);
        if (rc == AIM_OK) out->c2_par_virial_identity = 1.5 * out->alpha_par_ff - 0.5 * R * da_dR;
    }

cleanup:
    aim_fci_rspt_free(&rspt);
    aim_fci_rspt_free(&rspt_sh);
    aim_fci_result_free(&r0);
    aim_fci_result_free(&rsh);
    return rc;
}

/* =========================================================================
 * Full 4-Component Dirac-Coulomb-Gaunt-Maxwell Multicomponent GTO NEO-FCI
 * ========================================================================= */

/* Gaussian product on one axis. Expand about the product center and integrate
 * the even powers with their Gaussian moments. All supported shells fit. */
static double aim_fci_ov4_1d(
    double A, double B, double C, double D,
    int la, int lb, int lc, int ld,
    double al, double be, double ga, double de, double P)
{
    const double Q = (al*A + be*B + ga*C + de*D) / P;
    const double delta[4] = {Q-A, Q-B, Q-C, Q-D};
    const int power[4] = {la, lb, lc, ld};
    double poly[4 * (AIM_MAX_ANGULAR_MOMENTUM + 1) + 1] = {1.0};
    int degree = 0;
    for (int j = 0; j < 4; ++j) {
        for (int n = 0; n < power[j]; ++n) {
            ++degree;
            for (int k = degree; k > 0; --k) {
                poly[k] = delta[j] * poly[k] + poly[k-1];
            }
            poly[0] *= delta[j];
        }
    }
    double moment = sqrt(AIM_FCI_PI / P), sum = poly[0] * moment;
    for (int k = 2; k <= degree; k += 2) {
        moment *= (k - 1) / (2.0 * P);
        sum += poly[k] * moment;
    }
    return sum;
}

static double aim_fci_ao_ov4_sum(const aim_wfn *wfn, int32_t p_ao, int32_t q_ao, int32_t r_ao, int32_t t_ao)
{
    double tot = 0.0;
    for (int32_t ip = wfn->ao_term_off[p_ao]; ip < wfn->ao_term_off[p_ao + 1]; ++ip) {
        const aim_prim_term *tp = &wfn->terms[ip];
        for (int32_t iq = wfn->ao_term_off[q_ao]; iq < wfn->ao_term_off[q_ao + 1]; ++iq) {
            const aim_prim_term *tq = &wfn->terms[iq];
            for (int32_t ir = wfn->ao_term_off[r_ao]; ir < wfn->ao_term_off[r_ao + 1]; ++ir) {
                const aim_prim_term *tr = &wfn->terms[ir];
                for (int32_t it = wfn->ao_term_off[t_ao]; it < wfn->ao_term_off[t_ao + 1]; ++it) {
                    const aim_prim_term *tt = &wfn->terms[it];
                    double al = tp->alpha, be = tq->alpha, ga = tr->alpha, de = tt->alpha;
                    double P = al + be + ga + de;
                    double Qx = (al * tp->center[0] + be * tq->center[0] + ga * tr->center[0] + de * tt->center[0]) / P;
                    double Qy = (al * tp->center[1] + be * tq->center[1] + ga * tr->center[1] + de * tt->center[1]) / P;
                    double Qz = (al * tp->center[2] + be * tq->center[2] + ga * tr->center[2] + de * tt->center[2]) / P;
                    double exponent = 0.0;
                    const aim_prim_term *arr[4] = {tp, tq, tr, tt};
                    for (int m = 0; m < 4; ++m) {
                        double dx = arr[m]->center[0] - Qx;
                        double dy = arr[m]->center[1] - Qy;
                        double dz = arr[m]->center[2] - Qz;
                        exponent += arr[m]->alpha * (dx * dx + dy * dy + dz * dz);
                    }
                    if (exponent > 80.0) continue;
                    double E0 = exp(-exponent);
                    double ox = aim_fci_ov4_1d(tp->center[0], tq->center[0], tr->center[0], tt->center[0],
                                               tp->exp_xyz[0], tq->exp_xyz[0], tr->exp_xyz[0], tt->exp_xyz[0], al, be, ga, de, P);
                    double oy = aim_fci_ov4_1d(tp->center[1], tq->center[1], tr->center[1], tt->center[1],
                                               tp->exp_xyz[1], tq->exp_xyz[1], tr->exp_xyz[1], tt->exp_xyz[1], al, be, ga, de, P);
                    double oz = aim_fci_ov4_1d(tp->center[2], tq->center[2], tr->center[2], tt->center[2],
                                               tp->exp_xyz[2], tq->exp_xyz[2], tr->exp_xyz[2], tt->exp_xyz[2], al, be, ga, de, P);
                    tot += (tp->weight * tq->weight * tr->weight * tt->weight) * E0 * ox * oy * oz;
                }
            }
        }
    }
    return tot;
}

/* Build auxiliary derivative aim_wfn holding (d_x, d_y, d_z) of each AO and evaluate exact <d_i a | V_Z | d_j b> */
static int32_t aim_fci_eval_rkb_pVp(
    const aim_wfn *nuclear_model,
    const aim_wfn *sub_wfn,
    double *v_scal_out,
    double *mso_xyz_out)
{
    if (!nuclear_model || nuclear_model->n_atoms <= 0 || !nuclear_model->atomic_Z || !nuclear_model->atom_xyz || !sub_wfn)
        return AIM_ERR_ARG;
    const int32_t n_atoms = nuclear_model->n_atoms;
    const double *Z_vec = nuclear_model->atomic_Z;
    const double *xyz = nuclear_model->atom_xyz;
    int32_t nao = sub_wfn->nao;
    int32_t max_t = (nao > 0) ? sub_wfn->ao_term_off[nao] : 0;
    if (max_t <= 0) return AIM_ERR_ARG;

    /* Collect unique derivative primitives */
    if (max_t > INT32_MAX / 18 || nao > INT32_MAX / 3)
        return AIM_ERR_RANGE;
    int32_t cap = 6 * max_t;
    int32_t *pctr = (int32_t *)calloc((size_t)cap, sizeof(int32_t));
    int32_t *plx = (int32_t *)calloc((size_t)cap * 3u, sizeof(int32_t));
    double *pex = (double *)calloc((size_t)cap, sizeof(double));
    double *mocc = (double *)calloc((size_t)(3 * nao), sizeof(double));
    int32_t np = 0;
    if (!pctr || !plx || !pex || !mocc) {
        free(pctr); free(plx); free(pex); free(mocc);
        return AIM_ERR_NOMEM;
    }
    mocc[0] = 1.0;

    for (int32_t t = 0; t < max_t; ++t) {
        const aim_prim_term *trm = &sub_wfn->terms[t];
        int32_t best_a = 0;
        double d2m = 1e300;
        for (int32_t a = 0; a < n_atoms; ++a) {
            double dx = trm->center[0] - xyz[3 * a + 0];
            double dy = trm->center[1] - xyz[3 * a + 1];
            double dz = trm->center[2] - xyz[3 * a + 2];
            double d2 = dx * dx + dy * dy + dz * dz;
            if (d2 < d2m) { d2m = d2; best_a = a; }
        }
        for (int d = 0; d < 3; ++d) {
            int32_t l_arr[2][3];
            int cnt = 0;
            if (trm->exp_xyz[d] > 0) {
                memcpy(l_arr[cnt], trm->exp_xyz, sizeof(l_arr[0]));
                l_arr[cnt][d] -= 1;
                ++cnt;
            }
            memcpy(l_arr[cnt], trm->exp_xyz, sizeof(l_arr[0]));
            l_arr[cnt][d] += 1;
            ++cnt;
            for (int c = 0; c < cnt; ++c) {
                int found = -1;
                for (int32_t u = 0; u < np; ++u) {
                    if (pctr[u] == best_a && plx[3 * u + 0] == l_arr[c][0] &&
                        plx[3 * u + 1] == l_arr[c][1] && plx[3 * u + 2] == l_arr[c][2] &&
                        pex[u] == trm->alpha) {
                        found = u;
                        break;
                    }
                }
                if (found < 0 && np < cap) {
                    pctr[np] = best_a;
                    plx[3 * np + 0] = l_arr[c][0];
                    plx[3 * np + 1] = l_arr[c][1];
                    plx[3 * np + 2] = l_arr[c][2];
                    pex[np] = trm->alpha;
                    ++np;
                }
            }
        }
    }

    double *C_der = (double *)calloc((size_t)(3 * nao) * (size_t)np, sizeof(double));
    if (!C_der) {
        free(pctr); free(plx); free(pex); free(mocc);
        return AIM_ERR_NOMEM;
    }
    for (int32_t mu = 0; mu < nao; ++mu) {
        for (int32_t t = sub_wfn->ao_term_off[mu]; t < sub_wfn->ao_term_off[mu + 1]; ++t) {
            const aim_prim_term *trm = &sub_wfn->terms[t];
            int32_t best_a = 0; double d2m = 1e300;
            for (int32_t a = 0; a < n_atoms; ++a) {
                double dx = trm->center[0] - xyz[3 * a + 0], dy = trm->center[1] - xyz[3 * a + 1], dz = trm->center[2] - xyz[3 * a + 2];
                double d2 = dx * dx + dy * dy + dz * dz;
                if (d2 < d2m) { d2m = d2; best_a = a; }
            }
            for (int d = 0; d < 3; ++d) {
                int32_t orb = 3 * mu + d;
                for (int sgn = 0; sgn < 2; ++sgn) {
                    if (sgn == 0 && trm->exp_xyz[d] <= 0) continue;
                    int lc[3] = {trm->exp_xyz[0], trm->exp_xyz[1], trm->exp_xyz[2]};
                    lc[d] += (sgn == 0) ? -1 : +1;
                    double w_add = trm->weight * ((sgn == 0) ? (double)trm->exp_xyz[d] : (-2.0 * trm->alpha));
                    for (int32_t u = 0; u < np; ++u) {
                        if (pctr[u] == best_a && plx[3 * u + 0] == lc[0] &&
                            plx[3 * u + 1] == lc[1] && plx[3 * u + 2] == lc[2] &&
                            pex[u] == trm->alpha) {
                            C_der[(size_t)orb * (size_t)np + (size_t)u] += w_add;
                            break;
                        }
                    }
                }
            }
        }
    }

    aim_wfn *dw = aim_wfn_create_raw_prims(
        n_atoms, Z_vec, xyz, np, pctr, NULL, plx, pex,
        3 * nao, mocc, C_der, NULL, 0, NULL, NULL, NULL);
    free(pctr); free(plx); free(pex); free(mocc);
    if (!dw) { free(C_der); return AIM_ERR_NOMEM; }
    if (nuclear_model->nuclear_zeta) {
        int32_t zrc = aim_wfn_set_nuclear_gaussian_exponents(dw, nuclear_model->nuclear_zeta);
        if (zrc != AIM_OK) {
            aim_wfn_destroy(dw);
            free(C_der);
            return zrc;
        }
    }

    size_t np2 = (size_t)np * (size_t)np;
    size_t n2 = (size_t)nao * (size_t)nao;
    double *V_prim = (double *)calloc(np2, sizeof(double));
    double *tmp = (double *)calloc((size_t)(3 * nao) * (size_t)np, sizeof(double));
    double *V_der = (double *)calloc((size_t)(3 * nao) * (size_t)(3 * nao), sizeof(double));
    int32_t rc = (V_prim && tmp && V_der) ? aim_md_int1e(dw, NULL, NULL, V_prim) : AIM_ERR_NOMEM;
    aim_wfn_destroy(dw);

    if (rc == AIM_OK) {
        rc = aim_dgemm(0, 0, 3 * nao, np, np, 1.0, C_der, V_prim, 0.0, tmp);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, 3 * nao, 3 * nao, np, 1.0, tmp, C_der, 0.0, V_der);
        if (rc == AIM_OK) {
        for (int32_t p = 0; p < 3 * nao; ++p)
            for (int32_t q = p + 1; q < 3 * nao; ++q)
                V_der[(size_t)q * (size_t)(3 * nao) + (size_t)p] = V_der[(size_t)p * (size_t)(3 * nao) + (size_t)q];
        if (v_scal_out) memset(v_scal_out, 0, n2 * sizeof(double));
        if (mso_xyz_out) memset(mso_xyz_out, 0, 3u * n2 * sizeof(double));
        for (int32_t mu = 0; mu < nao; ++mu) {
            for (int32_t nu = 0; nu < nao; ++nu) {
                size_t mn = (size_t)mu * (size_t)nao + (size_t)nu;
                double vs = 0.0;
                for (int d = 0; d < 3; ++d) {
                    vs += V_der[(size_t)(3 * mu + d) * (size_t)(3 * nao) + (size_t)(3 * nu + d)];
                }
                if (v_scal_out) v_scal_out[mn] = vs;
                if (mso_xyz_out) {
                    /* M_{k} = eps_{ijk} <d_i mu | V | d_j nu>:
                     * k=0: <dy|V|dz> - <dz|V|dy>
                     * k=1: <dz|V|dx> - <dx|V|dz>
                     * k=2: <dx|V|dy> - <dy|V|dx> */
                    mso_xyz_out[0 * n2 + mn] =
                        V_der[(size_t)(3 * mu + 1) * (size_t)(3 * nao) + (size_t)(3 * nu + 2)] -
                        V_der[(size_t)(3 * mu + 2) * (size_t)(3 * nao) + (size_t)(3 * nu + 1)];
                    mso_xyz_out[1 * n2 + mn] =
                        V_der[(size_t)(3 * mu + 2) * (size_t)(3 * nao) + (size_t)(3 * nu + 0)] -
                        V_der[(size_t)(3 * mu + 0) * (size_t)(3 * nao) + (size_t)(3 * nu + 2)];
                    mso_xyz_out[2 * n2 + mn] =
                        V_der[(size_t)(3 * mu + 0) * (size_t)(3 * nao) + (size_t)(3 * nu + 1)] -
                        V_der[(size_t)(3 * mu + 1) * (size_t)(3 * nao) + (size_t)(3 * nu + 0)];
                }
            }
        }
        }
    }
    free(C_der); free(V_prim); free(tmp); free(V_der);
    return rc;
}

typedef struct aim_fci_4c_spinors {
    int32_t k_sp, n2c;
    double *evals;
    double negative_energy_max, positive_energy_min, spectral_gap;
    double max_eigen_residual, max_eigen_orthogonality_defect;
    int32_t n_kramers_pairs;
    int32_t *time_reverse_partner;
    double *time_reverse_phase_re, *time_reverse_phase_im;
    /* [2 p + spin, positive-energy orbital] in the canonical spatial basis. */
    double *u_re;
    double *u_im;
    /* The momentum operator sigma.p acting on s supplies the small component. */
    double *s_re, *s_im;
    double *kin_re, *kin_im; /* projected c alpha.p + (beta - 1) m c² */
} aim_fci_4c_spinors;

static void aim_fci_4c_spinors_free(aim_fci_4c_spinors *sp)
{
    free(sp->evals);
    free(sp->u_re);
    free(sp->u_im);
    free(sp->s_re);
    free(sp->s_im);
    free(sp->kin_re);
    free(sp->kin_im);
    free(sp->time_reverse_partner);
    free(sp->time_reverse_phase_re);
    free(sp->time_reverse_phase_im);
    memset(sp, 0, sizeof(*sp));
}

/* Project a real AO operator into the kinetic eigenbasis: O_k = Y^T O Y,
 * with Y stored row-major as [na x k]. */
static int32_t aim_fci_project_operator(int na, int k, const double *Y, const double *O,
                                        double *work, double *O_k)
{
    int32_t rc = aim_dgemm(0, 0, na, k, na, 1.0, O, Y, 0.0, work);
    if (rc == AIM_OK) rc = aim_dgemm(1, 0, k, k, na, 1.0, Y, work, 0.0, O_k);
    return rc;
}

static void aim_fci_complex_dot(int n, const double *ar, const double *ai, const double *br, const double *bi,
                                double *real_out, double *imag_out)
{
    double re = 0.0, im = 0.0;
    for (int i = 0; i < n; ++i) {
        re += ar[i] * br[i] + ai[i] * bi[i];
        im += ar[i] * bi[i] - ai[i] * br[i];
    }
    *real_out = re;
    *imag_out = im;
}

static void aim_fci_kramers_apply(int nl, const double *vr, const double *vi,
                                  double *tr, double *ti)
{
    const int k = nl / 2;
    for (int sector = 0; sector < 2; ++sector)
        for (int p = 0; p < k; ++p) {
            const int a = sector * nl + 2 * p, b = a + 1;
            tr[a] = -vr[b]; ti[a] = vi[b];
            tr[b] = vr[a]; ti[b] = -vi[a];
        }
}

/* Replace arbitrary Hermitian-eigensolver gauges inside degenerate positive
 * eigenspaces with deterministic symplectic pairs. The projected 4c basis is
 * orthonormal and Θ = J K, so each positive eigenspace has even dimension. */
static int32_t aim_fci_canonicalize_positive_kramers(
    int n, int positive_first, int npositive, const double *hr, const double *hi,
    double *energy, double *cr, double *ci, double eig_tol,
    int32_t *partner, double *phase_re, double *phase_im,
    double *residual_out, double *orthogonality_out)
{
    if (n <= 0 || positive_first < 0 || npositive <= 0 || (npositive & 1) != 0 || !hr || !hi || !energy ||
        !cr || !ci || !partner || !phase_re || !phase_im || !(eig_tol > 0.0))
        return AIM_ERR_ARG;
    if ((size_t)n > SIZE_MAX / (size_t)npositive / sizeof(double)) return AIM_ERR_RANGE;
    const size_t count = (size_t)n * (size_t)npositive;
    double *qr = (double *)calloc(count, sizeof(double));
    double *qi = (double *)calloc(count, sizeof(double));
    double *vr = (double *)calloc((size_t)n, sizeof(double));
    double *vi = (double *)calloc((size_t)n, sizeof(double));
    double *br = (double *)calloc((size_t)n, sizeof(double));
    double *bi = (double *)calloc((size_t)n, sizeof(double));
    double *tr = (double *)calloc((size_t)n, sizeof(double));
    double *ti = (double *)calloc((size_t)n, sizeof(double));
    int32_t rc = AIM_ERR_NOMEM;
    if (!qr || !qi || !vr || !vi || !br || !bi || !tr || !ti) goto done;
    rc = AIM_OK;

    double hscale = 1.0;
    for (size_t ij = 0; ij < (size_t)n * (size_t)n; ++ij) {
        const double x = hypot(hr[ij], hi[ij]);
        if (x > hscale) hscale = x;
    }
    const double roundoff_tol = fmax(128.0 * DBL_EPSILON * sqrt((double)n) * hscale,
                                     32.0 * DBL_EPSILON * hscale);
    int out = 0;
    int begin = positive_first;
    while (begin < positive_first + npositive && rc == AIM_OK) {
        int end = begin + 1;
        const double cluster_tol = fmax(roundoff_tol, eig_tol * (1.0 + fabs(energy[begin])));
        while (end < positive_first + npositive && fabs(energy[end] - energy[begin]) <= cluster_tol) ++end;
        const int cluster_n = end - begin;
        if (cluster_n & 1) { rc = AIM_ERR_CONVERGE; break; }
        double cluster_energy = 0.0;
        for (int col = begin; col < end; ++col) cluster_energy += energy[col] / (double)cluster_n;
        const int cluster_out0 = out;
        while (out - cluster_out0 < cluster_n) {
            double best_norm = 0.0;
            for (int col = begin; col < end; ++col) {
                for (int row = 0; row < n; ++row) {
                    vr[row] = cr[(size_t)row * (size_t)n + (size_t)col];
                    vi[row] = ci[(size_t)row * (size_t)n + (size_t)col];
                }
                for (int pass = 0; pass < 2; ++pass)
                    for (int j = cluster_out0; j < out; ++j) {
                        const double *ur = qr + (size_t)j * (size_t)n;
                        const double *ui = qi + (size_t)j * (size_t)n;
                        double dr = 0.0, di = 0.0;
                        aim_fci_complex_dot(n, ur, ui, vr, vi, &dr, &di);
                        for (int row = 0; row < n; ++row) {
                            vr[row] -= ur[row] * dr - ui[row] * di;
                            vi[row] -= ur[row] * di + ui[row] * dr;
                        }
                    }
                double norm2 = 0.0;
                for (int row = 0; row < n; ++row) norm2 += vr[row] * vr[row] + vi[row] * vi[row];
                if (norm2 > best_norm) {
                    best_norm = norm2;
                    memcpy(br, vr, (size_t)n * sizeof(double));
                    memcpy(bi, vi, (size_t)n * sizeof(double));
                }
            }
            if (!(best_norm > 1e-20)) { rc = AIM_ERR_CONVERGE; break; }
            const double inv_norm = 1.0 / sqrt(best_norm);
            for (int row = 0; row < n; ++row) { vr[row] = br[row] * inv_norm; vi[row] = bi[row] * inv_norm; }
            int pivot = 0;
            double pivot_abs = 0.0;
            for (int row = 0; row < n; ++row) {
                const double v = hypot(vr[row], vi[row]);
                if (v > pivot_abs) { pivot_abs = v; pivot = row; }
            }
            if (!(pivot_abs > 0.0)) { rc = AIM_ERR_PRECISION; break; }
            const double pc = vr[pivot] / pivot_abs, ps = vi[pivot] / pivot_abs;
            for (int row = 0; row < n; ++row) {
                const double r = vr[row], x = vi[row];
                vr[row] = pc * r + ps * x;
                vi[row] = pc * x - ps * r;
            }
            aim_fci_kramers_apply(positive_first, vr, vi, tr, ti);
            double self_re = 0.0, self_im = 0.0, partner_norm2 = 0.0;
            aim_fci_complex_dot(n, vr, vi, tr, ti, &self_re, &self_im);
            for (int row = 0; row < n; ++row) partner_norm2 += tr[row] * tr[row] + ti[row] * ti[row];
            if (fabs(self_re) > 1e-9 || fabs(self_im) > 1e-9 || fabs(partner_norm2 - 1.0) > 1e-9) {
                rc = AIM_ERR_PRECISION;
                break;
            }
            for (int row = 0; row < n; ++row) {
                qr[(size_t)out * (size_t)n + (size_t)row] = vr[row];
                qi[(size_t)out * (size_t)n + (size_t)row] = vi[row];
                qr[(size_t)(out + 1) * (size_t)n + (size_t)row] = tr[row];
                qi[(size_t)(out + 1) * (size_t)n + (size_t)row] = ti[row];
            }
            energy[positive_first + out] = cluster_energy;
            energy[positive_first + out + 1] = cluster_energy;
            partner[out] = out + 1;
            partner[out + 1] = out;
            phase_re[out] = 1.0; phase_im[out] = 0.0;
            phase_re[out + 1] = -1.0; phase_im[out + 1] = 0.0;
            out += 2;
        }
        if (rc != AIM_OK) break;
        begin = end;
    }
    if (rc == AIM_OK && out != npositive) rc = AIM_ERR_CONVERGE;
    if (rc == AIM_OK) {
        double max_residual = 0.0, max_orth = 0.0;
        for (int a = 0; a < npositive && rc == AIM_OK; ++a) {
            const double *ar = qr + (size_t)a * (size_t)n, *ai = qi + (size_t)a * (size_t)n;
            double norm2 = 0.0;
            for (int row = 0; row < n; ++row) {
                double sr = 0.0, si = 0.0;
                for (int col = 0; col < n; ++col) {
                    const size_t ij = (size_t)row * (size_t)n + (size_t)col;
                    const double yr = qr[(size_t)a * (size_t)n + (size_t)col];
                    const double yi = qi[(size_t)a * (size_t)n + (size_t)col];
                    sr += hr[ij] * yr - hi[ij] * yi;
                    si += hr[ij] * yi + hi[ij] * yr;
                }
                const double e = energy[positive_first + a];
                const double dr = sr - e * ar[row], di = si - e * ai[row];
                norm2 += dr * dr + di * di;
            }
            const double res = sqrt(norm2);
            if (res > max_residual) max_residual = res;
            if (res > eig_tol * (1.0 + fabs(energy[positive_first + a]))) rc = AIM_ERR_PRECISION;
            for (int b = 0; b <= a; ++b) {
                double dr = 0.0, di = 0.0;
                aim_fci_complex_dot(n, ar, ai, qr + (size_t)b * (size_t)n, qi + (size_t)b * (size_t)n, &dr, &di);
                const double target = (a == b) ? 1.0 : 0.0;
                const double err = hypot(dr - target, di);
                if (err > max_orth) max_orth = err;
            }
        }
        if (residual_out) *residual_out = max_residual;
        if (orthogonality_out) *orthogonality_out = max_orth;
        if (max_orth > eig_tol) rc = AIM_ERR_PRECISION;
        for (int row = 0; row < n && rc == AIM_OK; ++row)
            for (int col = 0; col < npositive; ++col) {
                cr[(size_t)row * (size_t)n + (size_t)(positive_first + col)] = qr[(size_t)col * (size_t)n + (size_t)row];
                ci[(size_t)row * (size_t)n + (size_t)(positive_first + col)] = qi[(size_t)col * (size_t)n + (size_t)row];
            }
    }
done:
    free(qr); free(qi); free(vr); free(vi); free(br); free(bi); free(tr); free(ti);
    return rc;
}

/* A residual and full orthogonality certificate for the returned finite
 * Hermitian eigensystem, including both sides of the positive/negative gap. */
static int32_t aim_fci_check_hermitian_eigensystem(int n, const double *hr, const double *hi,
                                                    const double *energy, const double *cr, const double *ci,
                                                    double eig_tol, double *residual_out,
                                                    double *orthogonality_out)
{
    if (n <= 0 || !hr || !hi || !energy || !cr || !ci || !(eig_tol > 0.0) || !isfinite(eig_tol))
        return AIM_ERR_ARG;
    double max_residual = 0.0, max_orthogonality = 0.0;
    for (int a = 0; a < n; ++a) {
        double residual2 = 0.0;
        for (int row = 0; row < n; ++row) {
            double sr = 0.0, si = 0.0;
            for (int col = 0; col < n; ++col) {
                const size_t ij = (size_t)row * (size_t)n + (size_t)col;
                const size_t vj = (size_t)col * (size_t)n + (size_t)a;
                sr += hr[ij] * cr[vj] - hi[ij] * ci[vj];
                si += hr[ij] * ci[vj] + hi[ij] * cr[vj];
            }
            const size_t va = (size_t)row * (size_t)n + (size_t)a;
            const double dr = sr - energy[a] * cr[va], di = si - energy[a] * ci[va];
            residual2 += dr * dr + di * di;
        }
        const double residual = sqrt(residual2);
        if (residual > max_residual) max_residual = residual;
        if (residual > eig_tol * (1.0 + fabs(energy[a]))) return AIM_ERR_PRECISION;
        for (int b = 0; b <= a; ++b) {
            double re = 0.0, im = 0.0;
            for (int row = 0; row < n; ++row) {
                const size_t va = (size_t)row * (size_t)n + (size_t)a;
                const size_t vb = (size_t)row * (size_t)n + (size_t)b;
                re += cr[va] * cr[vb] + ci[va] * ci[vb];
                im += cr[va] * ci[vb] - ci[va] * cr[vb];
            }
            const double target = a == b ? 1.0 : 0.0;
            const double defect = hypot(re - target, im);
            if (defect > max_orthogonality) max_orthogonality = defect;
        }
    }
    if (residual_out) *residual_out = max_residual;
    if (orthogonality_out) *orthogonality_out = max_orthogonality;
    return max_orthogonality <= eig_tol ? AIM_OK : AIM_ERR_PRECISION;
}

/* Field-free one-particle RKB problem in the eigenbasis of T=p²/(2m).
 * For spin-free species solve one spatial block and copy both spin sectors
 * explicitly. A general eigensolver may rotate degenerate spin states. */
static int32_t aim_fci_solve_4c_species(int na, int k, const double *X, const double *T, const double *V,
                                        const double *pVp, const double *mso, double mass, double c, int is_nr,
                                        int canonical_kramers, double eig_tol, aim_fci_4c_spinors *sp)
{
    if (!sp)
        return AIM_ERR_ARG;
    memset(sp, 0, sizeof(*sp));
    if (!X || !V)
        return AIM_ERR_ARG;
    if (k <= 0 || k > 400 || na < k)
        return AIM_ERR_RANGE;
    if (!(mass > 0.0) || !isfinite(mass) ||
        (!is_nr && (!(c > 0.0) || !isfinite(c))))
        return AIM_ERR_ARG;
    if ((size_t)na > SIZE_MAX / (size_t)na / sizeof(double) ||
        (size_t)na > SIZE_MAX / (size_t)k / sizeof(double))
        return AIM_ERR_RANGE;
    int spins = mso && !is_nr ? 2 : 1, nl = spins * k;
    int n = is_nr ? nl : 2 * nl;
    size_t k2 = (size_t)k * k, n2 = (size_t)n * n, na2 = (size_t)na * na;
    size_t nak = (size_t)na * (size_t)k;
    int n_projected = 1 + (is_nr ? 0 : 1) + (spins == 2 ? 3 : 0);
    if ((size_t)n_projected > SIZE_MAX / k2 / sizeof(double))
        return AIM_ERR_RANGE;
    if (canonical_kramers && (is_nr || spins != 2 || !(eig_tol > 0.0) || !isfinite(eig_tol)))
        return AIM_ERR_UNSUPPORTED;
    sp->k_sp = k;
    sp->n2c = 2 * k;
    sp->n_kramers_pairs = canonical_kramers ? k : 0;
    sp->evals = calloc(2u * k, sizeof(double));
    sp->u_re = calloc(4 * k2, sizeof(double));
    sp->u_im = calloc(4 * k2, sizeof(double));
    sp->s_re = calloc(4 * k2, sizeof(double));
    sp->s_im = calloc(4 * k2, sizeof(double));
    sp->kin_re = calloc(4 * k2, sizeof(double));
    sp->kin_im = calloc(4 * k2, sizeof(double));
    if (canonical_kramers) {
        sp->time_reverse_partner = calloc((size_t)(2 * k), sizeof(int32_t));
        sp->time_reverse_phase_re = calloc((size_t)(2 * k), sizeof(double));
        sp->time_reverse_phase_im = calloc((size_t)(2 * k), sizeof(double));
    }
    double *to = calloc(k2, sizeof(double)), *tau = calloc((size_t)k, sizeof(double));
    double *rotation = calloc(k2, sizeof(double)), *y = calloc(nak, sizeof(double));
    double *project_work = NULL, *projected = NULL;
    double *hr = calloc(n2, sizeof(double)), *hi = calloc(n2, sizeof(double));
    double *cr = calloc(n2, sizeof(double)), *ci = calloc(n2, sizeof(double));
    double *energy = calloc((size_t)n, sizeof(double));
    int32_t rc = AIM_ERR_NOMEM;
    if (!sp->evals || !sp->u_re || !sp->u_im || !sp->s_re || !sp->s_im || !sp->kin_re || !sp->kin_im || !to ||
        !tau || !rotation || !y || !hr || !hi || !cr || !ci || !energy)
        goto cleanup;
    if (canonical_kramers && (!sp->time_reverse_partner || !sp->time_reverse_phase_re || !sp->time_reverse_phase_im))
        goto cleanup;

    if (!T) {
        memset(to, 0, k2 * sizeof(double));
    } else {
        rc = aim_dgemm(0, 0, na, k, na, 1.0, T, X, 0.0, y);
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, k, k, na, 1.0, X, y, 0.0, to);
        if (rc != AIM_OK) goto cleanup;
    }
    rc = aim_dsyev(k, to, tau, rotation);
    if (rc != AIM_OK)
        goto cleanup;
    if (!(tau[0] > 0.0)) {
        rc = AIM_ERR_CONVERGE;
        goto cleanup;
    }
    rc = aim_dgemm(0, 0, na, k, k, 1.0, X, rotation, 0.0, y);
    if (rc != AIM_OK) goto cleanup;

    int free_particle = 1;
    for (size_t ij = 0; ij < na2; ++ij)
        if (V[ij] != 0.0) {
            free_particle = 0;
            break;
        }
    double mc2 = mass * c * c;
    if (free_particle && !pVp && !mso) {
        /* Evaluate sqrt(m²c⁴ + c²p²) - mc² without subtracting rest energies. */
        for (int a = 0; a < k; ++a) {
            double h = is_nr ? 1.0 : sqrt(1.0 + 2.0 * tau[a] / mc2);
            double e = 2.0 * tau[a] / (1.0 + h);
            double large_norm = sqrt(0.5 * (1.0 + 1.0 / h));
            for (int s = 0; s < 2; ++s) {
                int col = s * k + a;
                sp->evals[col] = e;
                sp->kin_re[(size_t)col * sp->n2c + col] = e;
                for (int p = 0; p < k; ++p) {
                    size_t row = (size_t)(2 * p + s) * sp->n2c + col;
                    sp->u_re[row] = large_norm * rotation[(size_t)p * k + a];
                    if (!is_nr)
                        sp->s_re[row] = sp->u_re[row] / (mass * c * (h + 1.0));
                }
            }
        }
        if (!is_nr) {
            const double h0 = sqrt(1.0 + 2.0 * tau[0] / mc2);
            sp->positive_energy_min = 2.0 * tau[0] / (1.0 + h0);
            sp->negative_energy_max = -mc2 * (1.0 + h0);
            sp->spectral_gap = sp->positive_energy_min - sp->negative_energy_max;
        }
        goto cleanup;
    }
    if (!is_nr && !pVp) {
        rc = AIM_ERR_ARG;
        goto cleanup;
    }

    project_work = calloc(nak, sizeof(double));
    projected = calloc((size_t)n_projected * k2, sizeof(double));
    if (!project_work || !projected) {
        rc = AIM_ERR_NOMEM;
        goto cleanup;
    }
    double *vmat = projected;
    double *wmat = is_nr ? NULL : projected + k2;
    double *mso_mat = spins == 2 ? projected + (size_t)(1 + (is_nr ? 0 : 1)) * k2 : NULL;
    rc = aim_fci_project_operator(na, k, y, V, project_work, vmat);
    if (rc != AIM_OK)
        goto cleanup;
    if (!is_nr) {
        rc = aim_fci_project_operator(na, k, y, pVp, project_work, wmat);
        if (rc != AIM_OK)
            goto cleanup;
    }
    if (spins == 2)
        for (int d = 0; d < 3; ++d) {
            rc = aim_fci_project_operator(na, k, y, mso + (size_t)d * na2,
                                          project_work, mso_mat + (size_t)d * k2);
            if (rc != AIM_OK)
                goto cleanup;
        }

    for (int p = 0; p < k; ++p)
        for (int q = 0; q < k; ++q) {
            size_t pq = (size_t)p * k + q;
            double v = vmat[pq];
            double w = wmat ? wmat[pq] : 0.0;
            double fac = 1.0 / (2.0 * mass * sqrt(tau[p] * tau[q]));
            double m[3] = {0, 0, 0};
            if (spins == 2)
                for (int d = 0; d < 3; ++d)
                    m[d] = mso_mat[(size_t)d * k2 + pq];
            for (int s = 0; s < spins; ++s) {
                int i = spins * p + s, j = spins * q + s;
                hr[(size_t)i * n + j] = v + (is_nr && p == q ? tau[p] : 0.0);
                if (is_nr)
                    continue;
                size_t ij = (size_t)(nl + i) * n + nl + j;
                hr[ij] = fac * w - (p == q ? 2.0 * mc2 : 0.0);
                if (p == q)
                    hr[(size_t)i * n + nl + i] = hr[(size_t)(nl + i) * n + i] = sqrt(2.0 * mc2 * tau[p]);
                if (spins == 2) {
                    /* i sigma.M, with M real skew-symmetric. */
                    hi[ij] = fac * (s == 0 ? m[2] : -m[2]);
                    size_t flip = (size_t)(nl + i) * n + nl + 2 * q + 1 - s;
                    hr[flip] = fac * (s == 0 ? m[1] : -m[1]);
                    hi[flip] = fac * m[0];
                }
            }
        }
    rc = spins == 1 ? aim_dsyev(n, hr, energy, cr) : aim_hermitian_eig(n, hr, hi, energy, cr, ci);
    if (rc != AIM_OK)
        goto cleanup;
    if (!is_nr) {
        sp->negative_energy_max = energy[nl - 1];
        sp->positive_energy_min = energy[nl];
        sp->spectral_gap = sp->positive_energy_min - sp->negative_energy_max;
        if (!(sp->spectral_gap > 0.0) || !isfinite(sp->spectral_gap)) {
            rc = AIM_ERR_CONVERGE;
            goto cleanup;
        }
        if (canonical_kramers) {
            rc = aim_fci_canonicalize_positive_kramers(n, nl, nl, hr, hi, energy, cr, ci, eig_tol,
                                                        sp->time_reverse_partner, sp->time_reverse_phase_re,
                                                        sp->time_reverse_phase_im, &sp->max_eigen_residual,
                                                        &sp->max_eigen_orthogonality_defect);
            if (rc != AIM_OK) goto cleanup;
        }
        rc = aim_fci_check_hermitian_eigensystem(n, hr, hi, energy, cr, ci, eig_tol,
                                                  &sp->max_eigen_residual,
                                                  &sp->max_eigen_orthogonality_defect);
        if (rc != AIM_OK) goto cleanup;
        if (!(sp->spectral_gap > 2.0 * sp->max_eigen_residual)) {
            rc = AIM_ERR_PRECISION;
            goto cleanup;
        }
    }
    for (int a = 0; a < nl; ++a) {
        int col = (is_nr ? 0 : nl) + a;
        for (int s = 0; s < 2; ++s) {
            int out = spins == 1 ? s * k + a : a;
            sp->evals[out] = energy[col];
            for (int p = 0; p < k; ++p) {
                size_t idx = (size_t)(2 * p + s) * sp->n2c + out;
                for (int q = 0; q < k; ++q) {
                    size_t iq = (size_t)(spins * q + (spins == 1 ? 0 : s)) * n + col;
                    sp->u_re[idx] += rotation[(size_t)p * k + q] * cr[iq];
                    sp->u_im[idx] += rotation[(size_t)p * k + q] * ci[iq];
                    if (!is_nr) {
                        double fac = rotation[(size_t)p * k + q] / sqrt(2.0 * mass * tau[q]);
                        sp->s_re[idx] += fac * cr[iq + (size_t)nl * n];
                        sp->s_im[idx] += fac * ci[iq + (size_t)nl * n];
                    }
                }
            }
        }
    }
    /* Evaluate the kinetic matrix in normalized kinetic-balance coordinates. */
    for (int a = 0; a < nl; ++a)
        for (int b = 0; b < nl; ++b) {
            double kr = 0.0, ki = 0.0;
            for (int row = 0; row < nl; ++row) {
                size_t ia = (size_t)row * n + (is_nr ? 0 : nl) + a;
                size_t ib = (size_t)row * n + (is_nr ? 0 : nl) + b;
                double scale = tau[row / spins];
                if (is_nr) {
                    kr += scale * (cr[ia] * cr[ib] + ci[ia] * ci[ib]);
                    ki += scale * (cr[ia] * ci[ib] - ci[ia] * cr[ib]);
                } else {
                    size_t sa = ia + (size_t)nl * n, sb = ib + (size_t)nl * n;
                    double coupling = sqrt(2.0 * mc2 * scale);
                    kr += coupling * (cr[ia] * cr[sb] + ci[ia] * ci[sb] + cr[sa] * cr[ib] + ci[sa] * ci[ib]) -
                          2.0 * mc2 * (cr[sa] * cr[sb] + ci[sa] * ci[sb]);
                    ki += coupling * (cr[ia] * ci[sb] - ci[ia] * cr[sb] + cr[sa] * ci[ib] - ci[sa] * cr[ib]) -
                          2.0 * mc2 * (cr[sa] * ci[sb] - ci[sa] * cr[sb]);
                }
            }
            for (int s = 0; s < 3 - spins; ++s) {
                size_t ix = (size_t)(s * k + a) * sp->n2c + s * k + b;
                sp->kin_re[ix] = kr;
                sp->kin_im[ix] = ki;
            }
        }
cleanup:
    free(to);
    free(tau);
    free(rotation);
    free(y);
    free(project_work);
    free(projected);
    free(hr);
    free(hi);
    free(cr);
    free(ci);
    free(energy);
    if (rc != AIM_OK)
        aim_fci_4c_spinors_free(sp);
    return rc;
}

/* Cartesian primitive expansion of a projected RKB orbital. The complex
 * coefficients are indexed by [primitive, Dirac component, orbital]. */
typedef struct aim_fci_rkb_basis {
    int32_t nraw, nspin;
    aim_prim_term *terms;
    double *re, *im;
} aim_fci_rkb_basis;

typedef struct aim_fci_rkb_span_view {
    int32_t nraw, nspin;
    const aim_prim_term *terms;
    const double *re, *im;
} aim_fci_rkb_span_view;

static void aim_fci_rkb_basis_free(aim_fci_rkb_basis *b)
{
    free(b->terms);
    free(b->re);
    free(b->im);
    memset(b, 0, sizeof(*b));
}

static int aim_fci_rkb_raw_index(aim_fci_rkb_basis *b, const aim_prim_term *t, int axis, int increment)
{
    aim_prim_term raw = *t;
    raw.weight = 1.0;
    if (increment != 0)
        raw.exp_xyz[axis] += increment;
    if (raw.exp_xyz[axis] < 0)
        return -1;
    for (int i = 0; i < b->nraw; ++i) {
        const aim_prim_term *q = b->terms + i;
        if (raw.alpha == q->alpha && raw.center[0] == q->center[0] && raw.center[1] == q->center[1] &&
            raw.center[2] == q->center[2] && raw.exp_xyz[0] == q->exp_xyz[0] && raw.exp_xyz[1] == q->exp_xyz[1] &&
            raw.exp_xyz[2] == q->exp_xyz[2])
            return i;
    }
    b->terms[b->nraw] = raw;
    return b->nraw++;
}

static int32_t aim_fci_rkb_basis_init(const aim_wfn *w, int off, int na, const double *X,
                                      const aim_fci_4c_spinors *sp, aim_fci_rkb_basis *out)
{
    memset(out, 0, sizeof(*out));
    if (!w || !X || !sp || off < 0 || na <= 0 || na > w->nao || off > w->nao - na || sp->n2c <= 0 ||
        sp->n2c % 2 != 0 || !sp->u_re || !sp->u_im || !sp->s_re || !sp->s_im)
        return AIM_ERR_ARG;
    int n = sp->n2c, k = n / 2;
    int first = w->ao_term_off[off], nt = w->ao_term_off[off + na] - first;
    if (nt <= 0 || nt > INT32_MAX / 7)
        return AIM_ERR_RANGE;
    out->nspin = n;
    int (*index)[7] = calloc((size_t)nt, sizeof(*index));
    out->terms = calloc((size_t)nt * 7, sizeof(*out->terms));
    if (!index || !out->terms)
        goto nomem;
    for (int t = 0; t < nt; ++t) {
        const aim_prim_term *g = w->terms + first + t;
        index[t][0] = aim_fci_rkb_raw_index(out, g, 0, 0);
        for (int d = 0; d < 3; ++d) {
            index[t][1 + 2 * d] = aim_fci_rkb_raw_index(out, g, d, -1);
            index[t][2 + 2 * d] = aim_fci_rkb_raw_index(out, g, d, 1);
        }
    }
    if ((size_t)n > SIZE_MAX / (4 * sizeof(double)))
        goto nomem;
    out->re = calloc((size_t)out->nraw, (size_t)n * 4 * sizeof(double));
    out->im = calloc((size_t)out->nraw, (size_t)n * 4 * sizeof(double));
    if (!out->re || !out->im)
        goto nomem;
    for (int mu = 0; mu < na; ++mu)
        for (int spin = 0; spin < 2; ++spin) {
            for (int a = 0; a < n; ++a) {
                double lr = 0, li = 0, sr = 0, si = 0;
                for (int p = 0; p < k; ++p) {
                    size_t row = (size_t)(2 * p + spin) * n + a;
                    double x = X[(size_t)mu * k + p];
                    lr += x * sp->u_re[row];
                    li += x * sp->u_im[row];
                    sr += x * sp->s_re[row];
                    si += x * sp->s_im[row];
                }
                for (int t = w->ao_term_off[off + mu]; t < w->ao_term_off[off + mu + 1]; ++t) {
                    const aim_prim_term *g = w->terms + t;
                    const int *idx = index[t - first];
                    size_t dest = ((size_t)idx[0] * 4 + spin) * n + a;
                    out->re[dest] += g->weight * lr;
                    out->im[dest] += g->weight * li;
                    for (int d = 0; d < 3; ++d) {
                        /* -i sigma_x/y/z applied to the input spin component. */
                        int target = d == 2 ? spin : 1 - spin;
                        double sign = spin == 0 ? 1 : -1;
                        double dr = d == 1 ? sign * sr : (d == 2 ? sign * si : si);
                        double di = d == 1 ? sign * si : (d == 2 ? -sign * sr : -sr);
                        for (int raise = 0; raise < 2; ++raise) {
                            int raw = idx[1 + 2 * d + raise];
                            if (raw < 0)
                                continue;
                            double f = g->weight * (raise ? -2 * g->alpha : g->exp_xyz[d]);
                            dest = ((size_t)raw * 4 + 2 + target) * n + a;
                            out->re[dest] += f * dr;
                            out->im[dest] += f * di;
                        }
                    }
                }
            }
        }
    free(index);
    return AIM_OK;
nomem:
    free(index);
    aim_fci_rkb_basis_free(out);
    return AIM_ERR_NOMEM;
}

/* Coefficient of raw_x raw_y in psi_i^dagger O psi_j. An off-diagonal
 * primitive product collects both orders because the Gaussians are real. */
static int32_t aim_fci_rkb_bilinear(const aim_fci_rkb_span_view *b, int x, int y, int op, double *re, double *im)
{
    int n = b->nspin;
    size_t n2 = (size_t)n * n;
    memset(re, 0, n2 * sizeof(*re));
    memset(im, 0, n2 * sizeof(*im));
    for (int ord = 0; ord < (x == y ? 1 : 2); ++ord) {
        int bra = ord ? y : x, ket = ord ? x : y;
        for (int c = 0; c < 4; ++c) {
            /* alpha_x and alpha_y change spin and large/small sector.
             * alpha_z changes sector and applies the diagonal spin sign. */
            int cp = op == 0 ? c : (op == 3 ? (c ^ 2) : (c ^ 3));
            int sign = op == 2 ? ((c & 1) ? 1 : -1) : ((op == 3 && (c & 1)) ? -1 : 1);
            size_t a0 = ((size_t)bra * 4 + c) * n, b0 = ((size_t)ket * 4 + cp) * n;
            const double *ar = b->re + a0, *ai = b->im + a0;
            const double *br = b->re + b0, *bi = b->im + b0;
            int32_t rc;
            if (op == 2) {
                rc = aim_dger(n, n, (double)sign, ai, br, re, n);
                if (rc == AIM_OK) rc = aim_dger(n, n, -(double)sign, ar, bi, re, n);
                if (rc == AIM_OK) rc = aim_dger(n, n, (double)sign, ai, bi, im, n);
                if (rc == AIM_OK) rc = aim_dger(n, n, (double)sign, ar, br, im, n);
            } else {
                rc = aim_dger(n, n, (double)sign, ar, br, re, n);
                if (rc == AIM_OK) rc = aim_dger(n, n, (double)sign, ai, bi, re, n);
                if (rc == AIM_OK) rc = aim_dger(n, n, (double)sign, ar, bi, im, n);
                if (rc == AIM_OK) rc = aim_dger(n, n, -(double)sign, ai, br, im, n);
            }
            if (rc != AIM_OK) return rc;
        }
    }
    return AIM_OK;
}

typedef struct aim_fci_rkb_shell {
    int32_t n, *raw;
    int has_a, has_b;
} aim_fci_rkb_shell;

/* Contract one real integral tile between complex transition densities. All
 * transposes here are ordinary transposes: conjugation was performed in the
 * individual one-particle bilinears. */
static int32_t aim_fci_rkb_contract(int rows, int pairs, int a2, int b2, const double *kernel, const double *ar,
                                    const double *ai, const double *br, const double *bi, double factor,
                                    double *out_r, double *out_i, double *vr, double *vi)
{
    int32_t rc = aim_dgemm(0, 0, rows, b2, pairs, 1, kernel, br, 0, vr);
    if (rc == AIM_OK)
        rc = aim_dgemm(0, 0, rows, b2, pairs, 1, kernel, bi, 0, vi);
    if (rc == AIM_OK)
        rc = aim_dgemm(1, 0, a2, b2, rows, factor, ar, vr, 1, out_r);
    if (rc == AIM_OK)
        rc = aim_dgemm(1, 0, a2, b2, rows, -factor, ai, vi, 1, out_r);
    if (rc == AIM_OK)
        rc = aim_dgemm(1, 0, a2, b2, rows, factor, ar, vi, 1, out_i);
    if (rc == AIM_OK)
        rc = aim_dgemm(1, 0, a2, b2, rows, factor, ai, vr, 1, out_i);
    return rc;
}

/* Field-free, no-pair Dirac-Coulomb-Gaunt pair operator and, when requested,
 * exact Breit retardation in Hartree atomic units. Each species supplies
 * complete positive-energy RKB spinors. The leading electrostatic charge-radius
 * correction multiplies delta(r_a-r_b) by -q_a q_b (2 pi/3)
 * (<r²>_a+<r²>_b). The optional Coulomb and retardation outputs are separate; the
 * retardation, like the Gaunt term, carries the product of the two charges.
 * Output index [i,j,k,l] corresponds to the bra (i,k) and ket (j,l). */
static int32_t aim_fci_rkb_pair(const aim_wfn *geometry, const aim_fci_rkb_span_view *a, const aim_fci_rkb_span_view *b,
                                double charge_product, double rms2_sum, double *h_re, double *h_im, double *coul_re,
                                double *coul_im, double *breit_re, double *breit_im)
{
    static const int hessian_component[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};
    if (!geometry || !a || !b || !h_re || !h_im || (coul_re == NULL) != (coul_im == NULL) ||
        (breit_re == NULL) != (breit_im == NULL) ||
        !isfinite(charge_product) || !isfinite(rms2_sum) || rms2_sum < 0 || a->nraw <= 0 || b->nraw <= 0 ||
        a->nspin <= 0 || b->nspin <= 0)
        return AIM_ERR_ARG;
    if (a->nraw > INT32_MAX - b->nraw || a->nspin > INT32_MAX / a->nspin || b->nspin > INT32_MAX / b->nspin)
        return AIM_ERR_RANGE;
    int a2 = a->nspin * a->nspin, b2 = b->nspin * b->nspin;
    int64_t bp64 = (int64_t)b->nraw * (b->nraw + INT64_C(1)) / 2;
    if (bp64 > INT32_MAX || (size_t)a2 > SIZE_MAX / sizeof(double) / (size_t)b2 ||
        (uint64_t)bp64 > SIZE_MAX / (8 * sizeof(double)) / (size_t)b2)
        return AIM_ERR_RANGE;
    int bp = (int)bp64, raw_n = a->nraw + b->nraw, nshell = 0, maxf = 0;
    size_t out_count = (size_t)a2 * b2, step = (size_t)bp * b2;
    int32_t rc = AIM_ERR_NOMEM;
    const int need_breit = breit_re != NULL;
    aim_wfn raw = {0};
    raw.n_atoms = geometry->n_atoms;
    raw.atomic_Z = geometry->atomic_Z;
    raw.atom_xyz = geometry->atom_xyz;
    raw.nao = raw_n;
    raw.terms = calloc((size_t)raw_n, sizeof(*raw.terms));
    raw.ao_term_off = calloc((size_t)raw_n + 1, sizeof(*raw.ao_term_off));
    aim_ints *in = NULL;
    aim_fci_rkb_shell *shell = NULL;
    double *bd = NULL, *ar = NULL, *ai = NULL, *vr = NULL, *vi = NULL;
    double *eri = NULL, *g = NULL, *delta = NULL;
    double *breit_kernel[6] = {NULL, NULL, NULL, NULL, NULL, NULL};
    if (!raw.terms || !raw.ao_term_off)
        goto done;
    memcpy(raw.terms, a->terms, (size_t)a->nraw * sizeof(*raw.terms));
    memcpy(raw.terms + a->nraw, b->terms, (size_t)b->nraw * sizeof(*raw.terms));
    for (int i = 0; i < raw_n; ++i)
        raw.ao_term_off[i] = i;
    raw.ao_term_off[raw_n] = raw_n;
    in = aim_ints_create(&raw);
    if (!in)
        goto done;
    nshell = aim_ints_nshells(in);
    shell = calloc((size_t)nshell, sizeof(*shell));
    if (!shell)
        goto done;
    for (int s = 0; s < nshell; ++s) {
        rc = aim_ints_shell(in, s, NULL, &shell[s].n, NULL, NULL);
        if (rc != AIM_OK)
            goto done;
        shell[s].raw = calloc((size_t)shell[s].n, sizeof(*shell[s].raw));
        if (!shell[s].raw) {
            rc = AIM_ERR_NOMEM;
            goto done;
        }
        rc = aim_ints_shell(in, s, NULL, NULL, NULL, shell[s].raw);
        if (rc != AIM_OK)
            goto done;
        for (int i = 0; i < shell[s].n; ++i) {
            if (shell[s].raw[i] < a->nraw)
                shell[s].has_a = 1;
            else
                shell[s].has_b = 1;
        }
        if (shell[s].n > maxf)
            maxf = shell[s].n;
    }
    size_t tile = (size_t)maxf * maxf;
    if (tile > INT32_MAX || tile > SIZE_MAX / sizeof(double) / tile ||
        (size_t)bp > SIZE_MAX / sizeof(double) / tile || (size_t)a2 > SIZE_MAX / sizeof(double) / tile ||
        (size_t)b2 > SIZE_MAX / sizeof(double) / tile ||
        (need_breit && (size_t)bp > SIZE_MAX / (6u * sizeof(double)) / tile)) {
        rc = AIM_ERR_RANGE;
        goto done;
    }
    eri = calloc(tile * tile, sizeof(double));
    g = calloc(tile * (size_t)bp, sizeof(double));
    delta = rms2_sum > 0 ? calloc(tile * (size_t)bp, sizeof(double)) : NULL;
    if (need_breit)
        for (int32_t k = 0; k < 6; ++k) breit_kernel[k] = calloc(tile * (size_t)bp, sizeof(double));
    ar = calloc(tile * (size_t)a2, sizeof(double));
    ai = calloc(tile * (size_t)a2, sizeof(double));
    vr = calloc(tile * (size_t)b2, sizeof(double));
    vi = calloc(tile * (size_t)b2, sizeof(double));
    bd = calloc(8 * step, sizeof(double));
    int breit_allocated = 1;
    if (need_breit)
        for (int32_t k = 0; k < 6; ++k) if (!breit_kernel[k]) breit_allocated = 0;
    if (!eri || !g || (rms2_sum > 0 && !delta) || !ar || !ai || !vr || !vi || !bd || !breit_allocated) {
        rc = AIM_ERR_NOMEM;
        goto done;
    }
    for (int x = 0; x < b->nraw; ++x)
        for (int y = 0; y <= x; ++y) {
            size_t row = ((size_t)x * (x + 1) / 2 + y) * b2;
            for (int op = 0; op < 4 && rc == AIM_OK; ++op)
                rc = aim_fci_rkb_bilinear(b, x, y, op, bd + 2 * op * step + row,
                                          bd + (2 * op + 1) * step + row);
            if (rc != AIM_OK) goto done;
        }
    memset(h_re, 0, out_count * sizeof(double));
    memset(h_im, 0, out_count * sizeof(double));
    if (coul_re) {
        memset(coul_re, 0, out_count * sizeof(double));
        memset(coul_im, 0, out_count * sizeof(double));
    }
    if (need_breit) {
        memset(breit_re, 0, out_count * sizeof(double));
        memset(breit_im, 0, out_count * sizeof(double));
    }
    for (int sa = 0; sa < nshell; ++sa)
        for (int sb = 0; sb <= sa; ++sb) {
            const aim_fci_rkb_shell *sx = shell + sa, *sy = shell + sb;
            if (!sx->has_a || !sy->has_a)
                continue;
            int m = sx->n * sy->n;
            memset(g, 0, (size_t)m * bp * sizeof(double));
            if (need_breit)
                for (int32_t k = 0; k < 6; ++k)
                    memset(breit_kernel[k], 0, (size_t)m * bp * sizeof(double));
            if (delta)
                memset(delta, 0, (size_t)m * bp * sizeof(double));
            for (int sc = 0; sc < nshell; ++sc)
                for (int sd = 0; sd <= sc; ++sd) {
                    const aim_fci_rkb_shell *su = shell + sc, *sv = shell + sd;
                    if (!su->has_b || !sv->has_b)
                        continue;
                    rc = aim_ints_eri_shells(in, sa, sb, sc, sd, eri);
                    if (rc != AIM_OK)
                        goto done;
                    for (int ix = 0; ix < sx->n; ++ix)
                        for (int iy = 0; iy < sy->n; ++iy) {
                            int x = sx->raw[ix], y = sy->raw[iy];
                            if (x >= a->nraw || y >= a->nraw || (sa == sb && ix < iy))
                                continue;
                            int row = ix * sy->n + iy;
                            for (int iu = 0; iu < su->n; ++iu)
                                for (int iv = 0; iv < sv->n; ++iv) {
                                    int u = su->raw[iu] - a->nraw, v = sv->raw[iv] - a->nraw;
                                    if (u < 0 || v < 0 || (sc == sd && iu < iv))
                                        continue;
                                    size_t col = u >= v ? (size_t)u * (u + 1) / 2 + v : (size_t)v * (v + 1) / 2 + u;
                                    size_t idx = (size_t)row * bp + col;
                                    g[idx] = eri[((size_t)row * su->n + iu) * sv->n + iv];
                                    if (delta)
                                        delta[idx] = aim_fci_ao_ov4_sum(&raw, x, y, a->nraw + u, a->nraw + v);
                                    if (need_breit) {
                                        double hessian[6];
                                        rc = aim_4c_breit_retardation_primitive_integrals(
                                            a->terms + x, a->terms + y, b->terms + u, b->terms + v, hessian);
                                        if (rc != AIM_OK) goto done;
                                        for (int32_t k = 0; k < 6; ++k) breit_kernel[k][idx] = hessian[k];
                                    }
                                }
                        }
                }
            for (int op = 0; op < 4; ++op) {
                memset(ar, 0, (size_t)m * a2 * sizeof(double));
                memset(ai, 0, (size_t)m * a2 * sizeof(double));
                for (int ix = 0; ix < sx->n; ++ix)
                    for (int iy = 0; iy < sy->n; ++iy) {
                        int x = sx->raw[ix], y = sy->raw[iy];
                        if (x >= a->nraw || y >= a->nraw || (sa == sb && ix < iy))
                            continue;
                        size_t offset = (size_t)(ix * sy->n + iy) * a2;
                        rc = aim_fci_rkb_bilinear(a, x, y, op, ar + offset, ai + offset);
                        if (rc != AIM_OK) goto done;
                    }
                const double *br = bd + 2 * op * step, *bi = br + step;
                rc = aim_fci_rkb_contract(m, bp, a2, b2, g, ar, ai, br, bi,
                                          op == 0 ? charge_product : -charge_product, h_re, h_im, vr, vi);
                if (rc != AIM_OK)
                    goto done;
                if (op == 0 && coul_re) {
                    rc = aim_fci_rkb_contract(m, bp, a2, b2, g, ar, ai, br, bi, 1.0, coul_re, coul_im, vr, vi);
                    if (rc != AIM_OK)
                        goto done;
                }
                if (op == 0 && delta) {
                    double scale = -charge_product * (2.0 * AIM_FCI_PI / 3.0) * rms2_sum;
                    rc = aim_fci_rkb_contract(m, bp, a2, b2, delta, ar, ai, br, bi, scale, h_re, h_im, vr, vi);
                    if (rc != AIM_OK)
                        goto done;
                }
                if (need_breit && op > 0) {
                    for (int op_b = 1; op_b < 4; ++op_b) {
                        const int ax = op - 1, bx = op_b - 1;
                        const int h_idx = hessian_component[ax][bx];
                        const double *br_b = bd + 2 * op_b * step;
                        const double *bi_b = br_b + step;
                        /* the retardation is part of the Breit operator and scales with the product of the charges, as the
                         * Coulomb and Gaunt terms above do (the electron-electron caller passes +1) */
                        rc = aim_fci_rkb_contract(m, bp, a2, b2, breit_kernel[h_idx], ar, ai,
                                                  br_b, bi_b, 0.5 * charge_product, breit_re, breit_im, vr, vi);
                        if (rc != AIM_OK) goto done;
                    }
                }
            }
        }
    rc = AIM_OK;
done:
    free(bd);
    free(ar);
    free(ai);
    free(vr);
    free(vi);
    free(eri);
    free(g);
    free(delta);
    for (int32_t k = 0; k < 6; ++k) free(breit_kernel[k]);
    if (shell)
        for (int i = 0; i < nshell; ++i)
            free(shell[i].raw);
    free(shell);
    aim_ints_destroy(in);
    free(raw.terms);
    free(raw.ao_term_off);
    return rc;
}

static size_t aim_4c_spinor_coef_index(int32_t n_spinors, int32_t primitive, int32_t component, int32_t spinor)
{
    return (((size_t)primitive * 4u + (size_t)component) * (size_t)n_spinors) + (size_t)spinor;
}

static int32_t aim_4c_spinor_span_check_time_reversal(const aim_4c_spinor_span *span)
{
    if (span->n_kramers_pairs == 0) {
        return (!span->time_reverse_partner && !span->time_reverse_phase_re && !span->time_reverse_phase_im)
            ? AIM_OK : AIM_ERR_ARG;
    }
    if (span->n_kramers_pairs < 1 || span->n_kramers_pairs > INT32_MAX / 2 ||
        span->n_spinors != 2 * span->n_kramers_pairs || !span->time_reverse_partner ||
        !span->time_reverse_phase_re || !span->time_reverse_phase_im)
        return AIM_ERR_ARG;
    double scale = 1.0, defect = 0.0;
    for (int32_t p = 0; p < span->n_spinors; ++p) {
        const int32_t q = span->time_reverse_partner[p];
        if (q < 0 || q >= span->n_spinors || span->time_reverse_partner[q] != p) return AIM_ERR_ARG;
        const double pr = span->time_reverse_phase_re[p], pi = span->time_reverse_phase_im[p];
        const double qr = span->time_reverse_phase_re[q], qi = span->time_reverse_phase_im[q];
        if (!isfinite(pr) || !isfinite(pi) || !isfinite(qr) || !isfinite(qi)) return AIM_ERR_ARG;
        const double phase_norm = hypot(pr, pi);
        const double square_re = qr * pr + qi * pi;
        const double square_im = qi * pr - qr * pi;
        if (fabs(phase_norm - 1.0) > 1e-10 || hypot(square_re + 1.0, square_im) > 1e-10)
            return AIM_ERR_PRECISION;
        for (int32_t primitive = 0; primitive < span->n_primitives; ++primitive) {
            const size_t l0 = aim_4c_spinor_coef_index(span->n_spinors, primitive, 0, p);
            const size_t l1 = aim_4c_spinor_coef_index(span->n_spinors, primitive, 1, p);
            const size_t s0 = aim_4c_spinor_coef_index(span->n_spinors, primitive, 2, p);
            const size_t s1 = aim_4c_spinor_coef_index(span->n_spinors, primitive, 3, p);
            const size_t tl0 = aim_4c_spinor_coef_index(span->n_spinors, primitive, 0, q);
            const size_t tl1 = aim_4c_spinor_coef_index(span->n_spinors, primitive, 1, q);
            const size_t ts0 = aim_4c_spinor_coef_index(span->n_spinors, primitive, 2, q);
            const size_t ts1 = aim_4c_spinor_coef_index(span->n_spinors, primitive, 3, q);
            /* The metadata convention is Theta psi_p = phase_p psi_q, so
             * psi_q = conjugate(phase_p) Theta psi_p. */
            const double expected_re[4] = {
                -(pr * span->coefficient_re[l1] - pi * span->coefficient_im[l1]),
                 pr * span->coefficient_re[l0] - pi * span->coefficient_im[l0],
                -(pr * span->coefficient_re[s1] - pi * span->coefficient_im[s1]),
                 pr * span->coefficient_re[s0] - pi * span->coefficient_im[s0]
            };
            const double expected_im[4] = {
                 pr * span->coefficient_im[l1] + pi * span->coefficient_re[l1],
                -pr * span->coefficient_im[l0] - pi * span->coefficient_re[l0],
                 pr * span->coefficient_im[s1] + pi * span->coefficient_re[s1],
                -pr * span->coefficient_im[s0] - pi * span->coefficient_re[s0]
            };
            const size_t target[4] = {tl0, tl1, ts0, ts1};
            for (int32_t c = 0; c < 4; ++c) {
                const double cr = span->coefficient_re[target[c]], ci = span->coefficient_im[target[c]];
                const double err = hypot(cr - expected_re[c], ci - expected_im[c]);
                const double mag = hypot(cr, ci);
                if (mag > scale) scale = mag;
                if (err > defect) defect = err;
            }
        }
    }
    return defect <= 1e-9 * scale ? AIM_OK : AIM_ERR_PRECISION;
}

AIM_INTERNAL int32_t aim_4c_spinor_one_electron(const aim_wfn *molecule, const aim_4c_spinor_span *span,
                                           double *h_re, double *h_im, double *overlap_defect_out)
{
    const int32_t nprim = span->n_primitives, n = span->n_spinors;
    const size_t nprim2 = (size_t)nprim * (size_t)nprim;
    const size_t n2 = (size_t)n * (size_t)n;
    if ((size_t)nprim + 1u > SIZE_MAX / sizeof(int32_t) || nprim2 > SIZE_MAX / (3u * sizeof(double)))
        return AIM_ERR_RANGE;
    int32_t *ao_off = (int32_t *)malloc(((size_t)nprim + 1u) * sizeof(*ao_off));
    double *S = (double *)calloc(nprim2, sizeof(*S));
    double *V = (double *)calloc(nprim2, sizeof(*V));
    double *D = (double *)calloc(3u * nprim2, sizeof(*D));
    if (!ao_off || !S || !V || !D) {
        free(ao_off); free(S); free(V); free(D);
        return AIM_ERR_NOMEM;
    }
    for (int32_t p = 0; p < nprim; ++p) ao_off[p] = p;
    ao_off[nprim] = nprim;
    aim_wfn raw = *molecule;
    raw.nao = nprim;
    raw.ao_term_off = ao_off;
    raw.terms = (aim_prim_term *)span->terms;
    int32_t rc = aim_md_int1e(&raw, S, NULL, V);
    if (rc == AIM_OK) rc = aim_md_int1e_momentum(&raw, NULL, D, NULL);
    if (rc != AIM_OK) {
        free(ao_off); free(S); free(V); free(D);
        return rc;
    }

    memset(h_re, 0, n2 * sizeof(*h_re));
    memset(h_im, 0, n2 * sizeof(*h_im));
    double defect = 0.0;
    for (int32_t p = 0; p < n; ++p) {
        for (int32_t q = 0; q < n; ++q) {
            double sr = 0.0, si = 0.0, hr = 0.0, hi = 0.0;
            for (int32_t mu = 0; mu < nprim; ++mu) {
                for (int32_t nu = 0; nu < nprim; ++nu) {
                    const size_t mn = (size_t)mu * (size_t)nprim + (size_t)nu;
                    for (int32_t c = 0; c < 4; ++c) {
                        const size_t a = aim_4c_spinor_coef_index(n, mu, c, p);
                        const size_t b = aim_4c_spinor_coef_index(n, nu, c, q);
                        const double ar = span->coefficient_re[a], ai = span->coefficient_im[a];
                        const double br = span->coefficient_re[b], bi = span->coefficient_im[b];
                        const double zre = ar * br + ai * bi;
                        const double zim = ar * bi - ai * br;
                        sr += S[mn] * zre;
                        si += S[mn] * zim;
                        hr += V[mn] * zre;
                        hi += V[mn] * zim;
                        if (c >= 2) {
                            hr -= 2.0 * span->c_light * span->c_light * S[mn] * zre;
                            hi -= 2.0 * span->c_light * span->c_light * S[mn] * zim;
                        }
                    }
                    /* c alpha.p = -i c alpha.grad.  Rows/columns use the
                     * explicit L-alpha,L-beta,S-alpha,S-beta representation. */
                    for (int32_t c = 0; c < 4; ++c) {
                        int32_t cp[3];
                        double alpha_re[3] = {0.0, 0.0, 0.0};
                        double alpha_im[3] = {0.0, 0.0, 0.0};
                        if (c == 0) { cp[0] = 3; cp[1] = 3; cp[2] = 2; alpha_re[0] = 1.0; alpha_im[1] = -1.0; alpha_re[2] = 1.0; }
                        else if (c == 1) { cp[0] = 2; cp[1] = 2; cp[2] = 3; alpha_re[0] = 1.0; alpha_im[1] = 1.0; alpha_re[2] = -1.0; }
                        else if (c == 2) { cp[0] = 1; cp[1] = 1; cp[2] = 0; alpha_re[0] = 1.0; alpha_im[1] = -1.0; alpha_re[2] = 1.0; }
                        else { cp[0] = 0; cp[1] = 0; cp[2] = 1; alpha_re[0] = 1.0; alpha_im[1] = 1.0; alpha_re[2] = -1.0; }
                        const size_t a = aim_4c_spinor_coef_index(n, mu, c, p);
                        for (int32_t axis = 0; axis < 3; ++axis) {
                            if (alpha_re[axis] == 0.0 && alpha_im[axis] == 0.0) continue;
                            const size_t b = aim_4c_spinor_coef_index(n, nu, cp[axis], q);
                            const double ar = span->coefficient_re[a], ai = span->coefficient_im[a];
                            const double br = span->coefficient_re[b], bi = span->coefficient_im[b];
                            const double zre = (ar * br + ai * bi) * alpha_re[axis] -
                                               (ar * bi - ai * br) * alpha_im[axis];
                            const double zim = (ar * bi - ai * br) * alpha_re[axis] +
                                               (ar * br + ai * bi) * alpha_im[axis];
                            const double fac = span->c_light * D[(size_t)axis * nprim2 + mn];
                            hr += fac * zim;
                            hi -= fac * zre;
                        }
                    }
                }
            }
            const size_t pq = (size_t)p * (size_t)n + (size_t)q;
            h_re[pq] = hr;
            h_im[pq] = hi;
            const double expected_re = p == q ? 1.0 : 0.0;
            const double e = hypot(sr - expected_re, si);
            if (!isfinite(hr) || !isfinite(hi) || !isfinite(e)) {
                free(ao_off); free(S); free(V); free(D);
                return AIM_ERR_PRECISION;
            }
            if (e > defect) defect = e;
        }
    }
    *overlap_defect_out = defect;
    free(ao_off); free(S); free(V); free(D);
    return AIM_OK;
}

static int32_t aim_4c_spinor_antisymmetrize(int32_t n, const double *direct_re, const double *direct_im,
                                             double *g_re, double *g_im)
{
    const size_t n2 = (size_t)n * (size_t)n;
    const size_t n4 = n2 * n2;
    for (size_t i = 0; i < n4; ++i)
        if (!isfinite(direct_re[i]) || !isfinite(direct_im[i])) return AIM_ERR_PRECISION;
    for (int32_t p = 0; p < n; ++p)
        for (int32_t r = 0; r < n; ++r)
            for (int32_t q = 0; q < n; ++q)
                for (int32_t s = 0; s < n; ++s) {
                    const size_t dst = (((size_t)p * (size_t)n + (size_t)r) * (size_t)n + (size_t)q) * (size_t)n + (size_t)s;
                    const size_t direct = (((size_t)p * (size_t)n + (size_t)q) * (size_t)n + (size_t)r) * (size_t)n + (size_t)s;
                    const size_t exchange = (((size_t)p * (size_t)n + (size_t)s) * (size_t)n + (size_t)r) * (size_t)n + (size_t)q;
                    g_re[dst] = direct_re[direct] - direct_re[exchange];
                    g_im[dst] = direct_im[direct] - direct_im[exchange];
                }
    return AIM_OK;
}

static int32_t aim_4c_spinor_integrals_check_symmetry(int32_t n, const double *h_re, const double *h_im,
                                                       const double *g_re, const double *g_im)
{
    const size_t n2 = (size_t)n * (size_t)n;
    const size_t n4 = n2 * n2;
    double h_scale = 1.0, g_scale = 1.0, h_defect = 0.0, g_defect = 0.0;
    for (size_t i = 0; i < n2; ++i) {
        if (!isfinite(h_re[i]) || !isfinite(h_im[i])) return AIM_ERR_PRECISION;
        const double v = hypot(h_re[i], h_im[i]);
        if (v > h_scale) h_scale = v;
    }
    for (int32_t p = 0; p < n; ++p)
        for (int32_t q = 0; q < n; ++q) {
            const size_t pq = (size_t)p * (size_t)n + (size_t)q;
            const size_t qp = (size_t)q * (size_t)n + (size_t)p;
            const double d = hypot(h_re[pq] - h_re[qp], h_im[pq] + h_im[qp]);
            if (d > h_defect) h_defect = d;
        }
    for (size_t i = 0; i < n4; ++i) {
        if (!isfinite(g_re[i]) || !isfinite(g_im[i])) return AIM_ERR_PRECISION;
        const double v = hypot(g_re[i], g_im[i]);
        if (v > g_scale) g_scale = v;
    }
    for (int32_t p = 0; p < n; ++p)
        for (int32_t r = 0; r < n; ++r)
            for (int32_t q = 0; q < n; ++q)
                for (int32_t s = 0; s < n; ++s) {
                    const size_t prqs = (((size_t)p * (size_t)n + (size_t)r) * (size_t)n + (size_t)q) * (size_t)n + (size_t)s;
                    const size_t rpqs = (((size_t)r * (size_t)n + (size_t)p) * (size_t)n + (size_t)q) * (size_t)n + (size_t)s;
                    const size_t prsq = (((size_t)p * (size_t)n + (size_t)r) * (size_t)n + (size_t)s) * (size_t)n + (size_t)q;
                    const size_t qspr = (((size_t)q * (size_t)n + (size_t)s) * (size_t)n + (size_t)p) * (size_t)n + (size_t)r;
                    const double d1 = hypot(g_re[prqs] + g_re[rpqs], g_im[prqs] + g_im[rpqs]);
                    const double d2 = hypot(g_re[prqs] + g_re[prsq], g_im[prqs] + g_im[prsq]);
                    const double d3 = hypot(g_re[prqs] - g_re[qspr], g_im[prqs] + g_im[qspr]);
                    if (d1 > g_defect) g_defect = d1;
                    if (d2 > g_defect) g_defect = d2;
                    if (d3 > g_defect) g_defect = d3;
                }
    return (h_defect <= 1e-10 * h_scale && g_defect <= 1e-10 * g_scale) ? AIM_OK : AIM_ERR_PRECISION;
}

void aim_4c_spinor_integrals_free(aim_4c_spinor_integrals *integrals)
{
    if (!integrals) return;
    free(integrals->atomic_Z);
    free(integrals->atom_xyz);
    free(integrals->nuclear_zeta);
    free(integrals->time_reverse_partner);
    free(integrals->time_reverse_phase_re);
    free(integrals->time_reverse_phase_im);
    free(integrals->source_spinor_index);
    free(integrals->h_re); free(integrals->h_im);
    free(integrals->g_re); free(integrals->g_im);
    memset(integrals, 0, sizeof(*integrals));
}

int32_t aim_4c_spinor_integrals_build(
    const aim_wfn *molecule,
    const aim_4c_spinor_span *span,
    int32_t operator_kind,
    aim_4c_spinor_integrals *integrals_out)
{
    if (!molecule || !span || !integrals_out || molecule->n_atoms <= 0 || !molecule->atomic_Z ||
        !molecule->atom_xyz || span->n_primitives <= 0 || span->n_spinors <= 0 || !span->terms ||
        !span->coefficient_re || !span->coefficient_im || !isfinite(span->c_light) || !(span->c_light > 0.0) ||
        !isfinite(span->orthonormal_tolerance) || !(span->orthonormal_tolerance > 0.0) ||
        span->positive_energy != 1 || span->fixed_projector != 1 || span->kinetic_balance != AIM_4C_KB_RKB ||
        (operator_kind != AIM_4C_MOL_OPERATOR_DC && operator_kind != AIM_4C_MOL_OPERATOR_DCG &&
         operator_kind != AIM_4C_MOL_OPERATOR_DCB))
        return AIM_ERR_ARG;
    if (molecule->n_edf > 0 || molecule->em_london_giao || molecule->em_has_vec_potential ||
        molecule->em_has_gauge_origin || molecule->ext_efield[0] != 0.0 || molecule->ext_efield[1] != 0.0 ||
        molecule->ext_efield[2] != 0.0 || molecule->ext_bfield[0] != 0.0 || molecule->ext_bfield[1] != 0.0 ||
        molecule->ext_bfield[2] != 0.0)
        return AIM_ERR_UNSUPPORTED;
    if (integrals_out->n_spinors || integrals_out->atomic_Z || integrals_out->atom_xyz || integrals_out->h_re ||
        integrals_out->h_im || integrals_out->g_re || integrals_out->g_im || integrals_out->nuclear_zeta ||
        integrals_out->time_reverse_partner || integrals_out->time_reverse_phase_re || integrals_out->time_reverse_phase_im ||
        integrals_out->source_spinor_index)
        return AIM_ERR_ARG;
    if (molecule->n_atoms > INT32_MAX / 3 ||
        (size_t)molecule->n_atoms > SIZE_MAX / (3u * sizeof(double)) || span->n_primitives == INT32_MAX ||
        (size_t)span->n_primitives > SIZE_MAX / (size_t)span->n_primitives / sizeof(double) ||
        (size_t)span->n_spinors > SIZE_MAX / (size_t)span->n_spinors / sizeof(double))
        return AIM_ERR_RANGE;
    const size_t nprim = (size_t)span->n_primitives, n = (size_t)span->n_spinors;
    if (nprim > SIZE_MAX / 4u / n || nprim * 4u * n > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    const size_t coefficient_count = nprim * 4u * n;
    for (size_t i = 0; i < coefficient_count; ++i)
        if (!isfinite(span->coefficient_re[i]) || !isfinite(span->coefficient_im[i])) return AIM_ERR_ARG;
    for (int32_t a = 0; a < molecule->n_atoms; ++a) {
        if (!isfinite(molecule->atomic_Z[a]) || !isfinite(molecule->atom_xyz[3 * a]) ||
            !isfinite(molecule->atom_xyz[3 * a + 1]) || !isfinite(molecule->atom_xyz[3 * a + 2])) return AIM_ERR_ARG;
        if (molecule->nuclear_zeta && (!isfinite(molecule->nuclear_zeta[a]) || molecule->nuclear_zeta[a] < 0.0))
            return AIM_ERR_ARG;
    }
    for (int32_t primitive = 0; primitive < span->n_primitives; ++primitive) {
        const aim_prim_term *term = span->terms + primitive;
        if (!isfinite(term->alpha) || !(term->alpha > 0.0) || !isfinite(term->weight)) return AIM_ERR_ARG;
        for (int32_t axis = 0; axis < 3; ++axis)
            if (!isfinite(term->center[axis]) || term->exp_xyz[axis] < 0 ||
                term->exp_xyz[axis] > AIM_MAX_ANGULAR_MOMENTUM)
                return AIM_ERR_ARG;
    }
    int32_t rc = aim_4c_spinor_span_check_time_reversal(span);
    if (rc != AIM_OK) return rc;

    const size_t n2 = n * n;
    if (n2 > SIZE_MAX / n2 / sizeof(double)) return AIM_ERR_RANGE;
    const size_t n4 = n2 * n2;
    if (n4 > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    aim_4c_spinor_integrals result;
    memset(&result, 0, sizeof(result));
    result.n_spinors = span->n_spinors;
    result.operator_kind = operator_kind;
    result.fixed_projector_rank = span->n_spinors;
    result.positive_energy_asserted = 1;
    result.kinetic_balance = span->kinetic_balance;
    result.n_atoms = molecule->n_atoms;
    result.n_kramers_pairs = span->n_kramers_pairs;
    result.c_light = span->c_light;
    result.normalization_tolerance = span->orthonormal_tolerance;
    result.atomic_Z = (double *)malloc((size_t)molecule->n_atoms * sizeof(double));
    result.atom_xyz = (double *)malloc(3u * (size_t)molecule->n_atoms * sizeof(double));
    result.nuclear_zeta = (double *)calloc((size_t)molecule->n_atoms, sizeof(double));
    result.h_re = (double *)calloc(n2, sizeof(double));
    result.h_im = (double *)calloc(n2, sizeof(double));
    result.g_re = (double *)calloc(n4, sizeof(double));
    result.g_im = (double *)calloc(n4, sizeof(double));
    double *direct_re = (double *)calloc(n4, sizeof(double));
    double *direct_im = (double *)calloc(n4, sizeof(double));
    double *coul_re = operator_kind == AIM_4C_MOL_OPERATOR_DC ? (double *)calloc(n4, sizeof(double)) : NULL;
    double *coul_im = operator_kind == AIM_4C_MOL_OPERATOR_DC ? (double *)calloc(n4, sizeof(double)) : NULL;
    double *breit_re = operator_kind == AIM_4C_MOL_OPERATOR_DCB ? (double *)calloc(n4, sizeof(double)) : NULL;
    double *breit_im = operator_kind == AIM_4C_MOL_OPERATOR_DCB ? (double *)calloc(n4, sizeof(double)) : NULL;
    int32_t *ao_off = (int32_t *)malloc((nprim + 1u) * sizeof(*ao_off));
    if (!result.atomic_Z || !result.atom_xyz || !result.nuclear_zeta || !result.h_re || !result.h_im || !result.g_re || !result.g_im ||
        !direct_re || !direct_im || (operator_kind == AIM_4C_MOL_OPERATOR_DC && (!coul_re || !coul_im)) ||
        (operator_kind == AIM_4C_MOL_OPERATOR_DCB && (!breit_re || !breit_im)) || !ao_off) {
        free(direct_re); free(direct_im); free(coul_re); free(coul_im); free(breit_re); free(breit_im); free(ao_off);
        aim_4c_spinor_integrals_free(&result);
        return AIM_ERR_NOMEM;
    }
    memcpy(result.atomic_Z, molecule->atomic_Z, (size_t)molecule->n_atoms * sizeof(double));
    memcpy(result.atom_xyz, molecule->atom_xyz, 3u * (size_t)molecule->n_atoms * sizeof(double));
    if (molecule->nuclear_zeta)
        memcpy(result.nuclear_zeta, molecule->nuclear_zeta, (size_t)molecule->n_atoms * sizeof(double));
    for (int32_t a = 0; a < molecule->n_atoms; ++a)
        if (result.nuclear_zeta[a] > 0.0) result.finite_nucleus_mode = 1;
    if (span->n_kramers_pairs > 0) {
        result.time_reverse_partner = (int32_t *)malloc(n * sizeof(int32_t));
        result.time_reverse_phase_re = (double *)malloc(n * sizeof(double));
        result.time_reverse_phase_im = (double *)malloc(n * sizeof(double));
        if (!result.time_reverse_partner || !result.time_reverse_phase_re || !result.time_reverse_phase_im) {
            free(direct_re); free(direct_im); free(coul_re); free(coul_im); free(breit_re); free(breit_im); free(ao_off);
            aim_4c_spinor_integrals_free(&result);
            return AIM_ERR_NOMEM;
        }
        memcpy(result.time_reverse_partner, span->time_reverse_partner, n * sizeof(int32_t));
        memcpy(result.time_reverse_phase_re, span->time_reverse_phase_re, n * sizeof(double));
        memcpy(result.time_reverse_phase_im, span->time_reverse_phase_im, n * sizeof(double));
    }
    if (span->source_spinor_index) {
        result.source_spinor_index = (int32_t *)malloc(n * sizeof(int32_t));
        if (!result.source_spinor_index) {
            free(direct_re); free(direct_im); free(coul_re); free(coul_im); free(breit_re); free(breit_im); free(ao_off);
            aim_4c_spinor_integrals_free(&result);
            return AIM_ERR_NOMEM;
        }
        memcpy(result.source_spinor_index, span->source_spinor_index, n * sizeof(int32_t));
    }
    if (span->span_source) {
        size_t source_len = strlen(span->span_source);
        if (source_len >= sizeof(result.span_source)) {
            free(direct_re); free(direct_im); free(coul_re); free(coul_im); free(breit_re); free(breit_im); free(ao_off);
            aim_4c_spinor_integrals_free(&result);
            return AIM_ERR_RANGE;
        }
        memcpy(result.span_source, span->span_source, source_len + 1u);
    }
    aim_wfn raw = *molecule;
    raw.nao = span->n_primitives;
    raw.terms = (aim_prim_term *)span->terms;
    raw.ao_term_off = ao_off;
    for (int32_t p = 0; p < span->n_primitives; ++p) ao_off[p] = p;
    ao_off[span->n_primitives] = span->n_primitives;

    rc = aim_4c_spinor_one_electron(molecule, span, result.h_re, result.h_im, &result.overlap_defect);
    if (rc == AIM_OK && result.overlap_defect > span->orthonormal_tolerance) rc = AIM_ERR_PRECISION;
    if (rc == AIM_OK) result.normalization_verified = 1;
    const aim_fci_rkb_span_view view = {
        span->n_primitives, span->n_spinors, span->terms, span->coefficient_re, span->coefficient_im
    };
    if (rc == AIM_OK)
        rc = aim_fci_rkb_pair(&raw, &view, &view, 1.0, 0.0, direct_re, direct_im, coul_re, coul_im,
                              breit_re, breit_im);
    if (rc == AIM_OK) {
        if (operator_kind == AIM_4C_MOL_OPERATOR_DCB)
            for (size_t i = 0; i < n4; ++i) {
                direct_re[i] += breit_re[i];
                direct_im[i] += breit_im[i];
            }
        const double *chosen_re = operator_kind == AIM_4C_MOL_OPERATOR_DC ? coul_re : direct_re;
        const double *chosen_im = operator_kind == AIM_4C_MOL_OPERATOR_DC ? coul_im : direct_im;
        rc = aim_4c_spinor_antisymmetrize(span->n_spinors, chosen_re, chosen_im, result.g_re, result.g_im);
    }
    if (rc == AIM_OK)
        rc = aim_4c_spinor_integrals_check_symmetry(span->n_spinors, result.h_re, result.h_im,
                                                    result.g_re, result.g_im);
    free(direct_re); free(direct_im); free(coul_re); free(coul_im); free(breit_re); free(breit_im); free(ao_off);
    if (rc != AIM_OK) {
        aim_4c_spinor_integrals_free(&result);
        return rc;
    }
    *integrals_out = result;
    return AIM_OK;
}

/* Build the same sparse primitive representation consumed by the WFX
 * symmetry helper, from a dense native span. Large and small components may
 * share identical Gaussian terms, so those terms are duplicated by sector. */
static int32_t aim_fci_native_sym_spinor_create(const aim_4c_native_span *native, aim_sym_spinor **out)
{
    if (!out) return AIM_ERR_ARG;
    *out = NULL;
    if (!native || !native->molecule || native->span.n_primitives <= 0 || native->span.n_spinors <= 0 ||
        !native->span.terms || !native->span.coefficient_re || !native->span.coefficient_im)
        return AIM_ERR_ARG;
    const int32_t np = native->span.n_primitives, n = native->span.n_spinors;
    if ((size_t)np > SIZE_MAX / (size_t)n / 4u / sizeof(double) ||
        (size_t)np > SIZE_MAX / (2u * sizeof(int32_t))) return AIM_ERR_RANGE;
    aim_wfx_4c_density d;
    memset(&d, 0, sizeof(d));
    d.n_atoms = native->molecule->n_atoms;
    d.atomic_Z = native->molecule->atomic_Z;
    d.nuclear_zeta = native->molecule->nuclear_zeta;
    d.atom_xyz = native->molecule->atom_xyz;
    d.n_spinors = n;
    d.n_active_spinors = n;
    d.n_prims = 0;
    int32_t *map_l = (int32_t *)malloc((size_t)np * sizeof(int32_t));
    int32_t *map_s = (int32_t *)malloc((size_t)np * sizeof(int32_t));
    int32_t rc = AIM_ERR_NOMEM;
    if (!map_l || !map_s) goto done;
    for (int32_t p = 0; p < np; ++p) {
        map_l[p] = -1;
        map_s[p] = -1;
        int has_l = 0, has_s = 0;
        for (int32_t a = 0; a < n && (!has_l || !has_s); ++a) {
            for (int32_t c = 0; c < 4; ++c) {
                const size_t ix = (((size_t)p * 4u + (size_t)c) * (size_t)n) + (size_t)a;
                const double re = native->span.coefficient_re[ix], im = native->span.coefficient_im[ix];
                if (c < 2 && (re != 0.0 || im != 0.0)) has_l = 1;
                if (c >= 2 && (re != 0.0 || im != 0.0)) has_s = 1;
            }
        }
        if (has_l) ++d.n_prim_l;
        if (has_s) ++d.n_prim_s;
    }
    d.n_prims = d.n_prim_l + d.n_prim_s;
    if (d.n_prim_l <= 0 || d.n_prim_s <= 0 || d.n_prims <= 0 || d.n_prims > INT32_MAX / 2) {
        rc = AIM_ERR_UNSUPPORTED;
        goto done;
    }
    const size_t nprim = (size_t)d.n_prims, nspin = (size_t)n;
    if (nprim > SIZE_MAX / sizeof(*d.terms) || 2u * nprim + 1u > SIZE_MAX / sizeof(*d.nz_c_off) ||
        nspin > SIZE_MAX / nspin / sizeof(double)) { rc = AIM_ERR_RANGE; goto done; }
    d.terms = (aim_prim_term *)malloc(nprim * sizeof(*d.terms));
    d.prim_comp_base = (uint8_t *)calloc(nprim, sizeof(*d.prim_comp_base));
    d.nz_c_off = (size_t *)calloc(2u * nprim + 1u, sizeof(*d.nz_c_off));
    d.active_spinors = (int32_t *)malloc(nspin * sizeof(*d.active_spinors));
    d.d_re = (double *)calloc(nspin * nspin, sizeof(*d.d_re));
    d.d_im = (double *)calloc(nspin * nspin, sizeof(*d.d_im));
    if (!d.terms || !d.prim_comp_base || !d.nz_c_off || !d.active_spinors || !d.d_re || !d.d_im) {
        rc = AIM_ERR_NOMEM;
        goto done;
    }
    int32_t il = 0, is = d.n_prim_l;
    for (int32_t p = 0; p < np; ++p) {
        int has_l = 0, has_s = 0;
        for (int32_t a = 0; a < n && (!has_l || !has_s); ++a)
            for (int32_t c = 0; c < 4; ++c) {
                const size_t ix = (((size_t)p * 4u + (size_t)c) * (size_t)n) + (size_t)a;
                const double re = native->span.coefficient_re[ix], im = native->span.coefficient_im[ix];
                if (c < 2 && (re != 0.0 || im != 0.0)) has_l = 1;
                if (c >= 2 && (re != 0.0 || im != 0.0)) has_s = 1;
            }
        if (has_l) {
            map_l[p] = il;
            d.terms[il] = native->span.terms[p];
            d.prim_comp_base[il++] = 0;
        }
        if (has_s) {
            map_s[p] = is;
            d.terms[is] = native->span.terms[p];
            d.prim_comp_base[is++] = 2;
        }
    }
    size_t nnz = 0;
    for (int32_t p = 0; p < np; ++p) {
        for (int sector = 0; sector < 2; ++sector) {
            const int32_t mu = sector == 0 ? map_l[p] : map_s[p];
            if (mu < 0) continue;
            const int component0 = sector == 0 ? 0 : 2;
            for (int spin = 0; spin < 2; ++spin) {
                for (int32_t a = 0; a < n; ++a) {
                    const size_t ix = (((size_t)p * 4u + (size_t)(component0 + spin)) * nspin) + (size_t)a;
                    if (native->span.coefficient_re[ix] != 0.0 || native->span.coefficient_im[ix] != 0.0) ++nnz;
                }
            }
        }
    }
    if (nnz > SIZE_MAX / sizeof(int32_t) || nnz > SIZE_MAX / sizeof(double)) { rc = AIM_ERR_RANGE; goto done; }
    d.nz_c_ai = (int32_t *)malloc(nnz * sizeof(*d.nz_c_ai));
    d.nz_c_re = (double *)malloc(nnz * sizeof(*d.nz_c_re));
    d.nz_c_im = (double *)malloc(nnz * sizeof(*d.nz_c_im));
    if (nnz && (!d.nz_c_ai || !d.nz_c_re || !d.nz_c_im)) { rc = AIM_ERR_NOMEM; goto done; }
    d.n_nz = nnz;
    for (int32_t a = 0; a < n; ++a) {
        d.active_spinors[a] = a;
        d.d_re[(size_t)a * nspin + (size_t)a] = 1.0;
    }
    size_t cursor = 0;
    for (int32_t mu = 0; mu < d.n_prims; ++mu) {
        int32_t source = -1;
        int component0 = 0;
        for (int32_t p = 0; p < np; ++p) {
            if (map_l[p] == mu) { source = p; component0 = 0; break; }
            if (map_s[p] == mu) { source = p; component0 = 2; break; }
        }
        if (source < 0) { rc = AIM_ERR_PRECISION; goto done; }
        for (int spin = 0; spin < 2; ++spin) {
            const size_t ch = 2u * (size_t)mu + (size_t)spin;
            d.nz_c_off[ch] = cursor;
            for (int32_t a = 0; a < n; ++a) {
                const size_t ix = (((size_t)source * 4u + (size_t)(component0 + spin)) * nspin) + (size_t)a;
                const double re = native->span.coefficient_re[ix], im = native->span.coefficient_im[ix];
                if (re == 0.0 && im == 0.0) continue;
                d.nz_c_ai[cursor] = a;
                d.nz_c_re[cursor] = re;
                d.nz_c_im[cursor] = im;
                ++cursor;
            }
            d.nz_c_off[ch + 1u] = cursor;
        }
    }
    rc = aim_sym_spinor_create(&d, out, NULL, 0);
done:
    free(map_l); free(map_s);
    free(d.terms); free(d.prim_comp_base); free(d.nz_c_off); free(d.nz_c_ai);
    free(d.nz_c_re); free(d.nz_c_im); free(d.active_spinors); free(d.d_re); free(d.d_im);
    return rc;
}

static int32_t aim_fci_native_span_symmetry(const aim_ctx *ctx, aim_4c_native_span *native)
{
    if (!native || !native->molecule) return AIM_ERR_ARG;
    aim_sym_tols tols;
    int32_t rc = aim_sym_tolerances(ctx, NAN, &tols);
    if (rc != AIM_OK) return rc;
    aim_sym_group group;
    memset(&group, 0, sizeof(group));
    rc = aim_sym_detect_atoms(native->molecule->atomic_Z, native->molecule->nuclear_zeta, NULL, NULL,
                              native->molecule->n_atoms, native->molecule->atom_xyz,
                              tols.geom_tol, tols.field_tol, &group);
    /* Record detection independently of the subset used by the span. This
     * preserves the existing span API's fallback for callers that allow it. */
    native->certificate.n_geometry_operations = rc == AIM_OK ? group.n_ops : 0;
    native->certificate.geometry_is_axial = rc == AIM_OK && group.is_axial_exact && group.is_linear;
    native->certificate.n_certified_spatial_operations = 0;
    if (rc != AIM_OK) {
        aim_sym_group_free(&group);
        rc = aim_sym_group_trivial(native->molecule->n_atoms, native->molecule->atom_xyz,
                                   tols.geom_tol, tols.state_tol, tols.site_tol, &group);
        if (rc != AIM_OK) return rc;
    }
    aim_sym_spinor *spinor = NULL;
    rc = aim_fci_native_sym_spinor_create(native, &spinor);
    if (rc == AIM_ERR_NOMEM) { aim_sym_group_free(&group); return rc; }
    if (rc == AIM_OK && spinor && native->certificate.n_geometry_operations == 1)
        native->certificate.n_certified_spatial_operations = 1;
    if (rc == AIM_OK && spinor && group.n_ops > 1) {
        const size_t n2 = (size_t)native->span.n_spinors * (size_t)native->span.n_spinors;
        if (n2 > SIZE_MAX / sizeof(double)) { aim_sym_spinor_destroy(spinor); aim_sym_group_free(&group); return AIM_ERR_RANGE; }
        uint8_t *keep = (uint8_t *)calloc((size_t)group.n_ops, sizeof(*keep));
        double *badness = (double *)calloc((size_t)group.n_ops, sizeof(*badness));
        double *ur = (double *)calloc(n2, sizeof(double)), *ui = (double *)calloc(n2, sizeof(double));
        if (!keep || !badness || !ur || !ui) {
            free(keep); free(badness); free(ur); free(ui); aim_sym_spinor_destroy(spinor); aim_sym_group_free(&group);
            return AIM_ERR_NOMEM;
        }
        for (int32_t op = 0; op < group.n_ops; ++op) {
            aim_sym_spinor_report report;
            const int32_t mrc = aim_sym_spinor_op_matrix(spinor, &group, op, ur, ui, &report);
            if (mrc == AIM_OK) {
                badness[op] = fmax(report.res_leak, fmax(report.res_unitary, report.res_closure));
                keep[op] = (uint8_t)(report.closed && report.res_closure <= tols.geom_tol &&
                                     report.res_leak <= tols.state_tol && report.res_unitary <= tols.state_tol);
            } else {
                if (mrc == AIM_ERR_NOMEM) {
                    free(keep); free(badness); free(ur); free(ui);
                    aim_sym_spinor_destroy(spinor); aim_sym_group_free(&group);
                    return mrc;
                }
                badness[op] = INFINITY;
                keep[op] = 0;
            }
        }
        const int32_t identity_passed = keep[0] != 0;
        keep[0] = 1;
        (void)aim_sym_keep_closure(&group, keep, badness);
        aim_sym_group subset;
        memset(&subset, 0, sizeof(subset));
        rc = aim_sym_group_subset(&group, keep, &subset);
        double worst = 0.0;
        for (int32_t op = 0; op < group.n_ops; ++op) if (!keep[op]) {
            if (!isfinite(badness[op])) { worst = INFINITY; break; }
            if (badness[op] > worst) worst = badness[op];
        }
        if (rc == AIM_OK) {
            aim_sym_group_free(&group);
            group = subset;
            native->certificate.n_certified_spatial_operations = group.n_ops - (identity_passed ? 0 : 1);
        } else {
            aim_sym_group_free(&subset);
        }
        native->certificate.symmetry_leakage = worst;
        free(keep); free(badness); free(ur); free(ui);
        if (rc != AIM_OK) { aim_sym_spinor_destroy(spinor); aim_sym_group_free(&group); return rc; }
    } else if (rc != AIM_OK) {
        /* The basis did not close into complete spinor shells. C1 and its
         * central double cover remain exact and are the applicable group. */
        aim_sym_group_free(&group);
        rc = aim_sym_group_trivial(native->molecule->n_atoms, native->molecule->atom_xyz,
                                   tols.geom_tol, tols.state_tol, tols.site_tol, &group);
        if (rc != AIM_OK) return rc;
        native->certificate.symmetry_leakage = INFINITY;
    }
    if (spinor) aim_sym_spinor_destroy(spinor);
    rc = aim_sym_double_group_build(&group, &native->double_group);
    if (rc != AIM_OK) { aim_sym_group_free(&group); return rc; }
    native->spatial_group = group;
    native->certificate.n_spatial_operations = group.n_ops;
    native->certificate.n_double_group_elements = native->double_group.n_elements;
    return AIM_OK;
}

void aim_4c_native_span_free(aim_4c_native_span *native)
{
    if (!native) return;
    aim_wfn_destroy(native->molecule);
    free(native->terms);
    free(native->coefficient_re); free(native->coefficient_im);
    free(native->orbital_energies_ha);
    free(native->time_reverse_partner);
    free(native->time_reverse_phase_re); free(native->time_reverse_phase_im);
    aim_sym_group_free(&native->spatial_group);
    aim_sym_double_group_destroy(&native->double_group);
    memset(native, 0, sizeof(*native));
}

int32_t aim_4c_native_span_build(
    const aim_ctx *ctx, int32_t n_atoms, const double *nuclear_charges,
    const double *atom_xyz_bohr, const aim_4c_native_span_options *options,
    aim_4c_native_span *span_out)
{
    if (!span_out || !nuclear_charges || !atom_xyz_bohr || n_atoms <= 0 || n_atoms > INT32_MAX / 64)
        return AIM_ERR_ARG;
    if (span_out->molecule || span_out->terms || span_out->coefficient_re || span_out->coefficient_im ||
        span_out->double_group.n_elements || span_out->spatial_group.n_ops)
        return AIM_ERR_ARG;
    const char *basis_name = options && options->basis_name && *options->basis_name ? options->basis_name : "cc-pvdz";
    const double c = options && options->c_light > 0.0 ? options->c_light : AIM_C_AU;
    const double overlap_rel = options && options->overlap_relative_cutoff > 0.0
                             ? options->overlap_relative_cutoff : 1e-12;
    const double eig_tol = options && options->eigensolver_tolerance > 0.0
                         ? options->eigensolver_tolerance : 1e-8;
    if (options && (!isfinite(options->c_light) || !isfinite(options->overlap_relative_cutoff) ||
                    !isfinite(options->eigensolver_tolerance))) return AIM_ERR_ARG;
    if (options && !isfinite(options->gap_minimum)) return AIM_ERR_ARG;
    const double gap_min = options && options->gap_minimum > 0.0 ? options->gap_minimum : 0.0;
    if (!isfinite(c) || !(c > 0.0) || !isfinite(overlap_rel) || !(overlap_rel > 0.0) ||
        overlap_rel >= 1.0 || !isfinite(eig_tol) || !(eig_tol > 0.0) || !isfinite(gap_min))
        return AIM_ERR_ARG;
    if (strlen(basis_name) >= sizeof(span_out->certificate.basis_name)) return AIM_ERR_RANGE;
    for (int32_t a = 0; a < n_atoms; ++a) {
        if (!isfinite(nuclear_charges[a]) || !aim_fci_basis_find(basis_name, nuclear_charges[a]) ||
            !isfinite(atom_xyz_bohr[3 * a]) || !isfinite(atom_xyz_bohr[3 * a + 1]) || !isfinite(atom_xyz_bohr[3 * a + 2]))
            return AIM_ERR_UNSUPPORTED;
        if (options && options->nuclear_zeta &&
            (!isfinite(options->nuclear_zeta[a]) || options->nuclear_zeta[a] < 0.0)) return AIM_ERR_ARG;
        for (int32_t b = 0; b < a; ++b)
            if (atom_xyz_bohr[3 * a] == atom_xyz_bohr[3 * b] &&
                atom_xyz_bohr[3 * a + 1] == atom_xyz_bohr[3 * b + 1] &&
                atom_xyz_bohr[3 * a + 2] == atom_xyz_bohr[3 * b + 2]) return AIM_ERR_ARG;
    }
    aim_4c_native_span native;
    memset(&native, 0, sizeof(native));
    aim_fci_shell_list shell_list;
    memset(&shell_list, 0, sizeof(shell_list));
    native.molecule = aim_fci_build_basis_shells(n_atoms, nuclear_charges, atom_xyz_bohr, basis_name, NULL, &shell_list);
    aim_fci_sl_free(&shell_list);
    if (!native.molecule) return AIM_ERR_NOMEM;
    if (options && options->nuclear_zeta) {
        int32_t zrc = aim_wfn_set_nuclear_gaussian_exponents(native.molecule, options->nuclear_zeta);
        if (zrc != AIM_OK) { aim_4c_native_span_free(&native); return zrc; }
    }
    const int32_t nao = native.molecule->nao;
    if (nao <= 0 || nao > 400) { aim_4c_native_span_free(&native); return AIM_ERR_RANGE; }
    const size_t nao2 = (size_t)nao * (size_t)nao;
    double *S = (double *)calloc(nao2, sizeof(double));
    double *T = (double *)calloc(nao2, sizeof(double));
    double *V = (double *)calloc(nao2, sizeof(double));
    double *pVp = (double *)calloc(nao2, sizeof(double));
    double *mso = (double *)calloc(3u * nao2, sizeof(double));
    double *se = (double *)calloc((size_t)nao, sizeof(double));
    double *su = (double *)calloc(nao2, sizeof(double));
    double *X = NULL;
    aim_fci_4c_spinors spinors;
    memset(&spinors, 0, sizeof(spinors));
    aim_fci_rkb_basis rkb;
    memset(&rkb, 0, sizeof(rkb));
    int32_t rc = AIM_ERR_NOMEM;
    if (!S || !T || !V || !pVp || !mso || !se || !su) goto cleanup;
    rc = aim_md_int1e(native.molecule, S, T, V);
    if (rc == AIM_OK) rc = aim_fci_eval_rkb_pVp(native.molecule, native.molecule, pVp, mso);
    if (rc != AIM_OK) goto cleanup;
    rc = aim_dsyev(nao, S, se, su);
    if (rc != AIM_OK) goto cleanup;
    const double smax = se[nao - 1];
    if (!(smax > 0.0) || !isfinite(smax)) { rc = AIM_ERR_CONVERGE; goto cleanup; }
    const double cutoff = overlap_rel * smax;
    int32_t rank = 0;
    for (int32_t i = 0; i < nao; ++i) {
        if (!isfinite(se[i])) { rc = AIM_ERR_PRECISION; goto cleanup; }
        if (se[i] > cutoff) ++rank;
        else if (se[i] < -cutoff) { rc = AIM_ERR_PRECISION; goto cleanup; }
    }
    if (rank <= 0 || rank > 400 || (size_t)nao > SIZE_MAX / (size_t)rank / sizeof(double)) {
        rc = AIM_ERR_CONVERGE;
        goto cleanup;
    }
    X = (double *)calloc((size_t)nao * (size_t)rank, sizeof(double));
    if (!X) { rc = AIM_ERR_NOMEM; goto cleanup; }
    int32_t col = 0;
    double min_retained = INFINITY;
    for (int32_t i = 0; i < nao; ++i) if (se[i] > cutoff) {
        if (se[i] < min_retained) min_retained = se[i];
        const double inv = 1.0 / sqrt(se[i]);
        for (int32_t mu = 0; mu < nao; ++mu)
            X[(size_t)mu * (size_t)rank + (size_t)col] = su[(size_t)mu * (size_t)nao + (size_t)i] * inv;
        ++col;
    }
    rc = aim_fci_solve_4c_species(nao, rank, X, T, V, pVp, mso, 1.0, c, 0, 1, eig_tol, &spinors);
    if (rc != AIM_OK) goto cleanup;
    if (spinors.n2c != 2 * rank || spinors.n_kramers_pairs != rank || !spinors.time_reverse_partner) {
        rc = AIM_ERR_PRECISION;
        goto cleanup;
    }
    rc = aim_fci_rkb_basis_init(native.molecule, 0, nao, X, &spinors, &rkb);
    if (rc != AIM_OK) goto cleanup;
    const size_t coeff_count = (size_t)rkb.nraw * 4u * (size_t)rkb.nspin;
    if (rkb.nraw <= 0 || rkb.nspin != spinors.n2c || coeff_count > SIZE_MAX / sizeof(double)) {
        rc = AIM_ERR_RANGE;
        goto cleanup;
    }
    native.terms = (aim_prim_term *)malloc((size_t)rkb.nraw * sizeof(*native.terms));
    native.coefficient_re = (double *)malloc(coeff_count * sizeof(double));
    native.coefficient_im = (double *)malloc(coeff_count * sizeof(double));
    native.orbital_energies_ha = (double *)malloc((size_t)spinors.n2c * sizeof(double));
    native.time_reverse_partner = (int32_t *)malloc((size_t)spinors.n2c * sizeof(int32_t));
    native.time_reverse_phase_re = (double *)malloc((size_t)spinors.n2c * sizeof(double));
    native.time_reverse_phase_im = (double *)malloc((size_t)spinors.n2c * sizeof(double));
    if (!native.terms || !native.coefficient_re || !native.coefficient_im || !native.orbital_energies_ha ||
        !native.time_reverse_partner || !native.time_reverse_phase_re || !native.time_reverse_phase_im) {
        rc = AIM_ERR_NOMEM;
        goto cleanup;
    }
    memcpy(native.terms, rkb.terms, (size_t)rkb.nraw * sizeof(*native.terms));
    memcpy(native.coefficient_re, rkb.re, coeff_count * sizeof(double));
    memcpy(native.coefficient_im, rkb.im, coeff_count * sizeof(double));
    memcpy(native.orbital_energies_ha, spinors.evals, (size_t)spinors.n2c * sizeof(double));
    memcpy(native.time_reverse_partner, spinors.time_reverse_partner, (size_t)spinors.n2c * sizeof(int32_t));
    memcpy(native.time_reverse_phase_re, spinors.time_reverse_phase_re, (size_t)spinors.n2c * sizeof(double));
    memcpy(native.time_reverse_phase_im, spinors.time_reverse_phase_im, (size_t)spinors.n2c * sizeof(double));
    native.span.n_primitives = rkb.nraw;
    native.span.n_spinors = spinors.n2c;
    native.span.terms = native.terms;
    native.span.coefficient_re = native.coefficient_re;
    native.span.coefficient_im = native.coefficient_im;
    native.span.positive_energy = 1;
    native.span.fixed_projector = 1;
    native.span.kinetic_balance = AIM_4C_KB_RKB;
    native.span.c_light = c;
    native.span.orthonormal_tolerance = eig_tol;
    native.span.n_kramers_pairs = rank;
    native.span.time_reverse_partner = native.time_reverse_partner;
    native.span.time_reverse_phase_re = native.time_reverse_phase_re;
    native.span.time_reverse_phase_im = native.time_reverse_phase_im;
    native.span.span_source = "AIM native Gaussian RKB positive-energy span";
    double *h_re = (double *)calloc((size_t)spinors.n2c * (size_t)spinors.n2c, sizeof(double));
    double *h_im = (double *)calloc((size_t)spinors.n2c * (size_t)spinors.n2c, sizeof(double));
    if (!h_re || !h_im) { free(h_re); free(h_im); rc = AIM_ERR_NOMEM; goto cleanup; }
    rc = aim_4c_spinor_one_electron(native.molecule, &native.span, h_re, h_im,
                                    &native.certificate.spinor_overlap_defect);
    if (rc == AIM_OK) {
        double parity = 0.0, energy_scale = 1.0;
        for (int32_t a = 0; a < spinors.n2c; ++a)
            if (fabs(native.orbital_energies_ha[a]) > energy_scale)
                energy_scale = fabs(native.orbital_energies_ha[a]);
        for (int32_t a = 0; a < spinors.n2c; ++a)
            for (int32_t b = 0; b < spinors.n2c; ++b) {
                const size_t ab = (size_t)a * (size_t)spinors.n2c + (size_t)b;
                const double target = a == b ? native.orbital_energies_ha[a] : 0.0;
                const double d = hypot(h_re[ab] - target, h_im[ab]);
                if (d > parity) parity = d;
            }
        native.certificate.one_body_parity_defect_ha = parity;
        if (native.certificate.spinor_overlap_defect > eig_tol || parity > eig_tol * energy_scale) rc = AIM_ERR_PRECISION;
    }
    free(h_re); free(h_im);
    if (rc != AIM_OK) goto cleanup;
    native.certificate.n_atoms = n_atoms;
    native.certificate.n_ao = nao;
    native.certificate.overlap_rank = rank;
    native.certificate.n_spinors = spinors.n2c;
    native.certificate.n_kramers_pairs = rank;
    native.certificate.fixed_projector_rank = spinors.n2c;
    native.certificate.kinetic_balance = AIM_4C_KB_RKB;
    native.certificate.normalization_verified = 1;
    native.certificate.c_light = c;
    native.certificate.overlap_cutoff = cutoff;
    native.certificate.overlap_min_retained = min_retained;
    native.certificate.overlap_max = smax;
    native.certificate.negative_energy_max_ha = spinors.negative_energy_max;
    native.certificate.positive_energy_min_ha = spinors.positive_energy_min;
    native.certificate.spectral_gap_ha = spinors.spectral_gap;
    native.certificate.maximum_eigen_residual_ha = spinors.max_eigen_residual;
    native.certificate.maximum_eigen_orthogonality_defect = spinors.max_eigen_orthogonality_defect;
    native.certificate.spectral_gap_lower_bound_ha = spinors.spectral_gap - 2.0 * spinors.max_eigen_residual;
    if (!(native.certificate.spectral_gap_lower_bound_ha > gap_min)) { rc = AIM_ERR_PRECISION; goto cleanup; }
    for (int32_t a = 0; a < n_atoms; ++a)
        if (native.molecule->nuclear_zeta && native.molecule->nuclear_zeta[a] > 0.0)
            native.certificate.finite_nucleus_mode = 1;
    (void)snprintf(native.certificate.basis_name, sizeof(native.certificate.basis_name), "%s", basis_name);
    (void)snprintf(native.certificate.nuclear_model, sizeof(native.certificate.nuclear_model), "%s",
                   native.certificate.finite_nucleus_mode ? "Gaussian charge" : "point charge");
    (void)snprintf(native.certificate.projector_convention, sizeof(native.certificate.projector_convention),
                   "finite-basis spectral P+; fixed no-pair projector");
    (void)snprintf(native.certificate.one_body_operator, sizeof(native.certificate.one_body_operator),
                   "RKB Dirac h = c alpha.p + (beta-1)mc2 + Vne");
    rc = aim_fci_native_span_symmetry(ctx, &native);
cleanup:
    free(S); free(T); free(V); free(pVp); free(mso); free(se); free(su); free(X);
    aim_fci_rkb_basis_free(&rkb);
    aim_fci_4c_spinors_free(&spinors);
    if (rc != AIM_OK) { aim_4c_native_span_free(&native); return rc; }
    *span_out = native;
    return AIM_OK;
}

int32_t aim_4c_native_span_double_group_matrix(
    const aim_4c_native_span *native, int32_t element, double *real_out,
    double *imag_out, double *leakage_out)
{
    if (!native || !native->molecule || !real_out || !imag_out || element < 0 ||
        element >= native->double_group.n_elements || !native->double_group.spatial_index ||
        !native->double_group.central_sign || native->span.n_spinors <= 0)
        return AIM_ERR_ARG;
    const int32_t n = native->span.n_spinors;
    const size_t n2 = (size_t)n * (size_t)n;
    const int32_t spatial = native->double_group.spatial_index[element];
    if (spatial < 0 || spatial >= native->spatial_group.n_ops) return AIM_ERR_PRECISION;
    if (native->spatial_group.n_ops == 1 && spatial == 0) {
        memset(real_out, 0, n2 * sizeof(double));
        memset(imag_out, 0, n2 * sizeof(double));
        const double sign = native->double_group.central_sign[element] < 0 ? -1.0 : 1.0;
        for (int32_t a = 0; a < n; ++a) real_out[(size_t)a * (size_t)n + (size_t)a] = sign;
        if (leakage_out) *leakage_out = 0.0;
        return AIM_OK;
    }
    aim_sym_spinor *spinor = NULL;
    int32_t rc = aim_fci_native_sym_spinor_create(native, &spinor);
    if (rc != AIM_OK) return rc;
    aim_sym_spinor_report report;
    rc = aim_sym_spinor_op_matrix(spinor, &native->spatial_group, spatial, real_out, imag_out, &report);
    if (rc == AIM_OK && native->double_group.central_sign[element] < 0)
        for (size_t i = 0; i < n2; ++i) { real_out[i] = -real_out[i]; imag_out[i] = -imag_out[i]; }
    if (leakage_out) *leakage_out = rc == AIM_OK ? report.res_leak : INFINITY;
    aim_sym_spinor_destroy(spinor);
    return rc;
}

/* Report only independent positive-energy CI roots from the real symmetric
 * embedding. Each complex eigenvector supplies two real eigenvectors. */
static int32_t aim_fci_low_roots(int n, int nr, const double *hr, const double *hi, double *energy, double *cr,
                                 double *ci)
{
    int real = 1;
    for (size_t i = 0; i < (size_t)n * n; ++i)
        if (hi[i] != 0.0) {
            real = 0;
            break;
        }
    int n2 = real ? n : 2 * n;
    size_t size = (size_t)n2 * n2;
    double *h = calloc(size, sizeof(double)), *v = calloc(size, sizeof(double));
    double *ev = calloc((size_t)n2, sizeof(double));
    double *res_re = calloc((size_t)n, sizeof(double)), *res_im = calloc((size_t)n, sizeof(double));
    if (!h || !v || !ev || !res_re || !res_im) {
        free(h);
        free(v);
        free(ev);
        free(res_re);
        free(res_im);
        return AIM_ERR_NOMEM;
    }
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            size_t ij = (size_t)i * n + j;
            h[(size_t)i * n2 + j] = hr[ij];
            if (!real) {
                h[(size_t)(n + i) * n2 + n + j] = hr[ij];
                h[(size_t)i * n2 + n + j] = -hi[ij];
                h[(size_t)(n + i) * n2 + j] = hi[ij];
            }
        }
    int32_t rc = aim_dsyev(n2, h, ev, v);
    free(h);
    int roots = 0;
    if (rc == AIM_OK)
        for (int k = 0; k < n2 && roots < nr; ++k) {
            double *ur = cr + (size_t)roots * n, *ui = ci + (size_t)roots * n;
            for (int i = 0; i < n; ++i) {
                ur[i] = v[(size_t)i * n2 + k];
                ui[i] = real ? 0.0 : v[(size_t)(i + n) * n2 + k];
            }
            for (int pass = 0; pass < 2 && rc == AIM_OK; ++pass)
                for (int r = 0; r < roots && rc == AIM_OK; ++r) {
                    const double *wr = cr + (size_t)r * n, *wi = ci + (size_t)r * n;
                    double ar = 0.0, ai = 0.0, dot = 0.0;
                    rc = aim_ddot(n, wr, ur, &ar);
                    if (rc == AIM_OK) rc = aim_ddot(n, wi, ui, &dot);
                    ar += dot;
                    if (rc == AIM_OK) rc = aim_ddot(n, wr, ui, &ai);
                    if (rc == AIM_OK) rc = aim_ddot(n, wi, ur, &dot);
                    ai -= dot;
                    if (rc == AIM_OK) rc = aim_daxpy(n, -ar, wr, ur);
                    if (rc == AIM_OK) rc = aim_daxpy(n, ai, wi, ur);
                    if (rc == AIM_OK) rc = aim_daxpy(n, -ar, wi, ui);
                    if (rc == AIM_OK) rc = aim_daxpy(n, -ai, wr, ui);
                }
            if (rc != AIM_OK) break;
            double norm_re = 0.0, norm_im = 0.0;
            rc = aim_dnrm2(n, ur, &norm_re);
            if (rc == AIM_OK) rc = aim_dnrm2(n, ui, &norm_im);
            if (rc != AIM_OK) break;
            double norm = hypot(norm_re, norm_im);
            if (norm < 1.0 / (1.0 + n))
                continue;
            rc = aim_dscal(n, 1.0 / norm, ur);
            if (rc == AIM_OK) rc = aim_dscal(n, 1.0 / norm, ui);
            if (rc != AIM_OK) break;
            rc = aim_zgemv(0, n, n, 1.0, hr, hi, ur, ui, 0.0, res_re, res_im);
            if (rc == AIM_OK) rc = aim_daxpy(n, -ev[k], ur, res_re);
            if (rc == AIM_OK) rc = aim_daxpy(n, -ev[k], ui, res_im);
            double residual_re = 0.0, residual_im = 0.0;
            if (rc == AIM_OK) rc = aim_dnrm2(n, res_re, &residual_re);
            if (rc == AIM_OK) rc = aim_dnrm2(n, res_im, &residual_im);
            if (rc != AIM_OK) break;
            double residual = hypot(residual_re, residual_im);
            if (residual > 1e-8 * (1.0 + fabs(ev[k]))) {
                rc = AIM_ERR_CONVERGE;
                break;
            }
            energy[roots++] = ev[k];
        }
    free(ev);
    free(v);
    free(res_re);
    free(res_im);
    return rc == AIM_OK && roots != nr ? AIM_ERR_CONVERGE : rc;
}

static int32_t aim_fci_species_density(const aim_wfn *geom, const aim_fci_rkb_basis *basis,
                                       const aim_fci_4c_spinors *sp, int ns, int stride, int dim, const double *cr,
                                       const double *ci, aim_wfn **out, double *kin, double *small)
{
    int n = basis->nraw, m = basis->nspin;
    int64_t block = (int64_t)ns * (int64_t)stride;
    if (n <= 0 || m <= 0 || ns != m || stride <= 0 || dim <= 0 || block <= 0 || dim % block != 0 || !cr || !ci ||
        !out || !kin || !small) return AIM_ERR_ARG;
    int32_t n_outer = (int32_t)((int64_t)dim / block);
    int64_t n_other_64 = (int64_t)n_outer * stride;
    if (n_outer <= 0 || n_other_64 <= 0 || n_other_64 > INT32_MAX ||
        (size_t)n_other_64 > SIZE_MAX / (size_t)m / sizeof(double)) return AIM_ERR_RANGE;
    int32_t n_other = (int32_t)n_other_64;
    size_t mm = (size_t)m * m;
    size_t rho_count = (size_t)n_other * (size_t)m;
    double *gr = calloc(mm, sizeof(double)), *gi = calloc(mm, sizeof(double));
    double *vr = calloc(mm, sizeof(double)), *vi = calloc(mm, sizeof(double));
    double *ev = calloc((size_t)m, sizeof(double));
    double *overlap = calloc((size_t)n * n, sizeof(double)), *occ = calloc(8u * m, sizeof(double));
    double *coef = calloc(8u * m * n, sizeof(double));
    double *rho_re = calloc(rho_count, sizeof(double)), *rho_im = calloc(rho_count, sizeof(double));
    double *eig_re = calloc((size_t)m, sizeof(double)), *eig_im = calloc((size_t)m, sizeof(double));
    double *basis_re_comp = calloc((size_t)n * (size_t)m, sizeof(double));
    double *basis_im_comp = calloc((size_t)n * (size_t)m, sizeof(double));
    double *overlap_row = calloc((size_t)n, sizeof(double));
    int32_t *off = calloc((size_t)n + 1, sizeof(int32_t)), *center = calloc((size_t)n, sizeof(int32_t));
    int32_t *power = calloc(3u * n, sizeof(int32_t));
    double *expn = calloc((size_t)n, sizeof(double));
    int32_t rc = AIM_ERR_NOMEM;
    *out = NULL;
    if (!gr || !gi || !vr || !vi || !ev || !overlap || !occ || !coef || !rho_re || !rho_im || !eig_re || !eig_im ||
        !basis_re_comp || !basis_im_comp || !overlap_row || !off || !center || !power || !expn)
        goto cleanup;
    /* The CI vector is row-major in the species dimensions. A subsystem
     * index has both an outer block (species before this one) and an inner
     * offset (species after it); stride alone covers only the latter. */
    for (int sub = 0; sub < n_other; ++sub) {
        int32_t outer = sub / stride;
        int32_t inner = sub % stride;
        for (int i = 0; i < m; ++i) {
            size_t index = ((size_t)outer * (size_t)ns + (size_t)i) * (size_t)stride + (size_t)inner;
            rho_re[(size_t)sub * (size_t)m + (size_t)i] = cr[index];
            rho_im[(size_t)sub * (size_t)m + (size_t)i] = ci[index];
        }
    }
    rc = aim_dgemm(1, 0, m, m, n_other, 1.0, rho_re, rho_re, 0.0, gr);
    if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, m, n_other, 1.0, rho_im, rho_im, 1.0, gr);
    if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, m, n_other, 1.0, rho_im, rho_re, 0.0, gi);
    if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, m, n_other, -1.0, rho_re, rho_im, 1.0, gi);
    if (rc != AIM_OK) goto cleanup;
    *kin = 0.0;
    double kin_re = 0.0, kin_im = 0.0;
    rc = aim_ddot((int32_t)mm, gr, sp->kin_re, &kin_re);
    if (rc == AIM_OK) rc = aim_ddot((int32_t)mm, gi, sp->kin_im, &kin_im);
    if (rc != AIM_OK) goto cleanup;
    *kin = kin_re + kin_im;
    rc = aim_hermitian_eig(m, gr, gi, ev, vr, vi);
    if (rc != AIM_OK)
        goto cleanup;
    for (int t = 0; t < n; ++t) {
        const aim_prim_term *term = &basis->terms[t];
        off[t] = t;
        expn[t] = term->alpha;
        memcpy(power + 3 * t, term->exp_xyz, 3 * sizeof(int32_t));
        int a = 0;
        while (a < geom->n_atoms && memcmp(geom->atom_xyz + 3 * a, term->center, 3 * sizeof(double)) != 0)
            ++a;
        if (a == geom->n_atoms) {
            rc = AIM_ERR_ARG;
            goto cleanup;
        }
        center[t] = a;
    }
    off[n] = n;
    aim_wfn raw = *geom;
    raw.nao = n;
    raw.terms = basis->terms;
    raw.ao_term_off = off;
    rc = aim_md_int1e(&raw, overlap, NULL, NULL);
    if (rc != AIM_OK)
        goto cleanup;
    int rows = 0;
    double trace = 0.0;
    *small = 0.0;
    for (int a = m - 1; a >= 0; --a) {
        if (ev[a] < -1e-10) {
            rc = AIM_ERR_PRECISION;
            goto cleanup;
        }
        if (ev[a] <= 0.0)
            continue;
        for (int comp = 0; comp < 4; ++comp)
            for (int imag = 0; imag < 2; ++imag) {
                double *row = coef + (size_t)rows * n;
                for (int j = 0; j < m; ++j) {
                    eig_re[j] = vr[(size_t)j * (size_t)m + (size_t)a];
                    eig_im[j] = vi[(size_t)j * (size_t)m + (size_t)a];
                }
                for (int t = 0; t < n; ++t)
                    for (int j = 0; j < m; ++j) {
                        size_t src = ((size_t)t * 4u + (size_t)comp) * (size_t)m + (size_t)j;
                        size_t dst = (size_t)t * (size_t)m + (size_t)j;
                        basis_re_comp[dst] = basis->re[src];
                        basis_im_comp[dst] = basis->im[src];
                    }
                if (imag) {
                    rc = aim_dgemv(0, n, m, 1.0, basis_re_comp, eig_im, 0.0, row);
                    if (rc == AIM_OK) rc = aim_dgemv(0, n, m, 1.0, basis_im_comp, eig_re, 1.0, row);
                } else {
                    rc = aim_dgemv(0, n, m, 1.0, basis_re_comp, eig_re, 0.0, row);
                    if (rc == AIM_OK) rc = aim_dgemv(0, n, m, -1.0, basis_im_comp, eig_im, 1.0, row);
                }
                if (rc != AIM_OK) goto cleanup;
                rc = aim_dgemv(0, n, n, 1.0, overlap, row, 0.0, overlap_row);
                double norm = 0.0;
                if (rc == AIM_OK) rc = aim_ddot(n, row, overlap_row, &norm);
                if (rc != AIM_OK) goto cleanup;
                if (norm <= 1e-28)
                    continue;
                occ[rows] = ev[a] * norm;
                trace += occ[rows];
                if (comp >= 2)
                    *small += occ[rows];
                double inv = 1.0 / sqrt(norm);
                rc = aim_dscal(n, inv, row);
                if (rc != AIM_OK) goto cleanup;
                ++rows;
            }
    }
    if (!rows || fabs(trace - 1.0) > 1e-8) {
        rc = AIM_ERR_PRECISION;
        goto cleanup;
    }
    *out = aim_wfn_create_raw_prims(geom->n_atoms, geom->atomic_Z, geom->atom_xyz, n, center, NULL, power, expn,
                                    rows, occ, coef, NULL, 0, NULL, NULL, &rc);
    if (!*out && rc == AIM_OK)
        rc = AIM_ERR_NOMEM;
cleanup:
    free(gr);
    free(gi);
    free(vr);
    free(vi);
    free(ev);
    free(overlap);
    free(occ);
    free(coef);
    free(off);
    free(center);
    free(power);
    free(expn);
    free(rho_re);
    free(rho_im);
    free(eig_re);
    free(eig_im);
    free(basis_re_comp);
    free(basis_im_comp);
    free(overlap_row);
    return rc;
}

/* The one-matrix g_ij = <a_j^+ a_i> = sum over the other species' configurations of c_i c_j^* of one species of a product-space CI vector
 * (the layout of aim_fci_species_density: row-major in the species dimensions, an outer block and an inner stride). rho = sum_ij g_ij
 * u_j^+ u_i for the spinors u. */
static void aim_fci_species_one_matrix(int ns, int stride, int dim, const double *cr, const double *ci, double *gr, double *gi)
{
    const int n_other = dim / ns;
    memset(gr, 0, (size_t)ns * (size_t)ns * sizeof(double));
    memset(gi, 0, (size_t)ns * (size_t)ns * sizeof(double));
    for (int sub = 0; sub < n_other; ++sub) {
        const size_t outer = (size_t)(sub / stride), inner = (size_t)(sub % stride);
        for (int i = 0; i < ns; ++i) {
            const size_t ix = (outer * (size_t)ns + (size_t)i) * (size_t)stride + inner;
            for (int j = 0; j < ns; ++j) {
                const size_t jx = (outer * (size_t)ns + (size_t)j) * (size_t)stride + inner;
                gr[(size_t)i * (size_t)ns + (size_t)j] += cr[ix] * cr[jx] + ci[ix] * ci[jx];
                gi[(size_t)i * (size_t)ns + (size_t)j] += ci[ix] * cr[jx] - cr[ix] * ci[jx];
            }
        }
    }
}

/* The electron slot of the multicomponent state of the Dirac-Coulomb-Gaunt route. The electron one-matrix over the positive-energy
 * spinors is the density of a four-component state, large and small components: aim_fci_4c_density_create makes it, the state owns
 * it, and the small-component density, its flux through the basins (AIM_MC_DIAG_SMALL_COMPONENT_FLUX) and the Dirac kinetic energy
 * density are those of the file route. A state whose small components are zero (c >= 1e7: the nonrelativistic limit) has none to
 * evaluate; its slot is the scalar J^0 marginal w, declared J^0 as before, and the flux is refused for it. Any other failure is
 * the failure of the run, not a different representation. */
static int32_t aim_fci_dcg_electron_slot(aim_mc_state *mc, const aim_wfn *w, const aim_wfn *geom,
                                         const aim_fci_rkb_basis *basis, int ns, int stride, int dim, const double *cr,
                                         const double *ci, double c, const aim_fci_config *cfg, double energy)
{
    const size_t m = (size_t)ns;
    double *gr = (double *)calloc(m * m, sizeof(double)), *gi = (double *)calloc(m * m, sizeof(double));
    if (!gr || !gi) {
        free(gr);
        free(gi);
        return AIM_ERR_NOMEM;
    }
    aim_fci_species_one_matrix(ns, stride, dim, cr, ci, gr, gi);
    aim_fci_natural_spinors nat;
    int32_t st = aim_fci_natural_spinors_build(basis->nraw, ns, basis->re, basis->im, gr, gi, 1.0, &nat);
    free(gr);
    free(gi);
    if (st != AIM_OK) return st;
    aim_fci_4c_density_input in;
    memset(&in, 0, sizeof(in));
    in.n_atoms = geom->n_atoms;
    in.atomic_Z = geom->atomic_Z;
    in.atom_xyz = geom->atom_xyz;
    in.n_raw = basis->nraw;
    in.terms = basis->terms;
    in.nat = &nat;
    in.c_light = c;
    in.mass_me = 1.0;
    in.particle_count = 1.0;
    in.hamiltonian = cfg->enable_relativistic == AIM_FCI_REL_DIRAC_COULOMB_BREIT ? "4C-DCB" : "4C-DCG";
    aim_wfx_4c_density *d = aim_fci_4c_density_create(&in, &st);
    aim_fci_natural_spinors_free(&nat);
    if (!d) {
        if (st != AIM_ERR_UNSUPPORTED) return st;
        int32_t rc = aim_mc_state_attach_electrons_wfn(mc, w);
        if (rc == AIM_OK) rc = aim_mc_state_set_electron_field(mc, AIM_MC_ELECTRON_FIELD_J0);
        return rc;
    }
    /* the state carries the field it was solved in and the energy of its eigenvalue */
    d->state_energy = energy;
    for (int k = 0; k < 3; ++k) {
        d->em_efield[k] = cfg->e_field_au[k];
        d->em_gauge_origin[k] = cfg->gauge_origin_bohr[k];
    }
    d->em_has_gauge_origin = (cfg->e_field_au[0] != 0.0 || cfg->e_field_au[1] != 0.0 || cfg->e_field_au[2] != 0.0) ? 1 : 0;
    int32_t rc = aim_mc_state_attach_electrons_4c_owned(mc, d);
    if (rc != AIM_OK) aim_wfx_4c_density_destroy(d);
    return rc;
}

/* y[b][k][a] = sum_j conj(V[j][k]) x[b][j][a]: the amplitudes of a product-space vector in the natural spinors of one species (axis
 * with n_in functions, n_out natural spinors), n_before the product of the dimensions before the axis and n_after after it */
static void aim_fci_rotate_axis(const double *xr, const double *xi, size_t n_before, size_t n_in, size_t n_out, size_t n_after,
                                const double *vr, const double *vi, double *yr, double *yi)
{
    for (size_t b = 0; b < n_before; ++b)
        for (size_t k = 0; k < n_out; ++k)
            for (size_t a = 0; a < n_after; ++a) {
                double sr = 0.0, si = 0.0;
                for (size_t j = 0; j < n_in; ++j) {
                    const size_t ix = (b * n_in + j) * n_after + a;
                    const double wr = vr[j * n_out + k], wi = vi[j * n_out + k];
                    /* conj(V) x */
                    sr += wr * xr[ix] + wi * xi[ix];
                    si += wr * xi[ix] - wi * xr[ix];
                }
                yr[(b * n_out + k) * n_after + a] = sr;
                yi[(b * n_out + k) * n_after + a] = si;
            }
}

/* The Dirac particles of the state of the Dirac-Coulomb-Gaunt route, for the basin interaction energies: the natural spinors of every
 * particle on its raw primitives, the four-component density of every nucleus (its Dirac kinetic energy density and its small-component
 * density), the pair 2-RDM of every two particles in their natural spinors, and the references of the route: the expectation value of
 * each kinetic operator and of each pair operator split into its Coulomb part and the rest (the Gaunt term; the contact term of a finite
 * nuclear charge radius when there is one). One electron and one or two quantum nuclei; with more the state is flagged and nothing is
 * attached. The natural spinors are those of the one-matrices, so every one-matrix is diagonal in them. */
static int32_t aim_fci_dcg_attach_dirac(aim_mc_state *mc, const aim_wfn *geom, int nsp, const aim_fci_rkb_basis *basis,
                                        aim_fci_4c_spinors *const sp[3], const int n[3], const int stride[3], int dim, const double *cr,
                                        const double *ci, double c, const double mass[3], const double charge[3], int pairs,
                                        const int left[3], const int right[3], double *const pr[3], double *const pim[3],
                                        double *const jr[3], double *const ji[3], int unlocated, double energy)
{
    if (nsp < 2 || nsp > 3 || !aim_mc_state_electron_4c(mc)) return AIM_OK;
    aim_fci_natural_spinors nat[3];
    memset(nat, 0, sizeof(nat));
    double kin[3] = {0.0, 0.0, 0.0}, *wr[2] = {NULL, NULL}, *wi[2] = {NULL, NULL};
    double *xr = NULL, *xi = NULL, *gre = NULL, *gim = NULL;
    int32_t rc = AIM_OK;
    for (int i = 0; i < nsp && rc == AIM_OK; ++i) {
        const size_t m = (size_t)n[i];
        double *gr = (double *)calloc(m * m, sizeof(double)), *gi = (double *)calloc(m * m, sizeof(double));
        if (!gr || !gi) {
            free(gr);
            free(gi);
            rc = AIM_ERR_NOMEM;
            break;
        }
        aim_fci_species_one_matrix(n[i], stride[i], dim, cr, ci, gr, gi);
        for (size_t q = 0; q < m * m; ++q) kin[i] += gr[q] * sp[i]->kin_re[q] + gi[q] * sp[i]->kin_im[q];
        rc = aim_fci_natural_spinors_build(basis[i].nraw, n[i], basis[i].re, basis[i].im, gr, gi, 1.0, &nat[i]);
        free(gr);
        free(gi);
    }
    /* the amplitudes in the natural spinors of every particle: C'[a'][b'][c'] = sum conj(V0) conj(V1) conj(V2) C[a][b][c] */
    const size_t nn[3] = {rc == AIM_OK ? (size_t)nat[0].n_nat : 0u, rc == AIM_OK ? (size_t)nat[1].n_nat : 0u,
                          rc == AIM_OK ? (nsp == 3 ? (size_t)nat[2].n_nat : 1u) : 0u};
    const size_t nin[3] = {(size_t)n[0], (size_t)n[1], nsp == 3 ? (size_t)n[2] : 1u};
    size_t big = 0;
    if (rc == AIM_OK) {
        big = (size_t)dim;
        for (int k = 0; k < 3; ++k) {
            const size_t a = nn[k] * nin[(k + 1) % 3] * nin[(k + 2) % 3];
            if (a > big) big = a;
        }
        xr = (double *)malloc(big * sizeof(double));
        xi = (double *)malloc(big * sizeof(double));
        wr[0] = (double *)malloc(big * sizeof(double));
        wi[0] = (double *)malloc(big * sizeof(double));
        wr[1] = (double *)malloc(big * sizeof(double));
        wi[1] = (double *)malloc(big * sizeof(double));
        if (!xr || !xi || !wr[0] || !wi[0] || !wr[1] || !wi[1]) rc = AIM_ERR_NOMEM;
    }
    if (rc == AIM_OK) {
        memcpy(xr, cr, (size_t)dim * sizeof(double));
        memcpy(xi, ci, (size_t)dim * sizeof(double));
        /* axis 0, then 1, then 2 (a single dummy index for the missing third particle) */
        aim_fci_rotate_axis(xr, xi, 1u, nin[0], nn[0], nin[1] * nin[2], nat[0].v_re, nat[0].v_im, wr[0], wi[0]);
        aim_fci_rotate_axis(wr[0], wi[0], nn[0], nin[1], nn[1], nin[2], nat[1].v_re, nat[1].v_im, wr[1], wi[1]);
        if (nsp == 3) aim_fci_rotate_axis(wr[1], wi[1], nn[0] * nn[1], nin[2], nn[2], 1u, nat[2].v_re, nat[2].v_im, xr, xi);
        else { memcpy(xr, wr[1], nn[0] * nn[1] * sizeof(double)); memcpy(xi, wi[1], nn[0] * nn[1] * sizeof(double)); }
    }
    /* the pair 2-RDMs of the natural spinors: Gamma[(a b),(c d)] = sum_rest W[a b rest] conj(W[c d rest]) */
    const size_t sn[3] = {nn[1] * nn[2], nn[2], 1u};
    for (int k = 0; k < pairs && rc == AIM_OK; ++k) {
        const int ax = left[k], ay = right[k], ar = 3 - ax - ay;
        const size_t nx = nn[ax], ny = nn[ay], nr = nn[ar], pd = nx * ny;
        if (pd > 4096u) { rc = AIM_ERR_RANGE; break; }
        gre = (double *)calloc(pd * pd, sizeof(double));
        gim = (double *)calloc(pd * pd, sizeof(double));
        if (!gre || !gim) { rc = AIM_ERR_NOMEM; break; }
        for (size_t a = 0; a < nx; ++a)
            for (size_t b = 0; b < ny; ++b)
                for (size_t cc = 0; cc < nx; ++cc)
                    for (size_t d = 0; d < ny; ++d) {
                        double sr = 0.0, si = 0.0;
                        for (size_t r = 0; r < nr; ++r) {
                            const size_t i1 = a * sn[ax] + b * sn[ay] + r * sn[ar], i2 = cc * sn[ax] + d * sn[ay] + r * sn[ar];
                            sr += xr[i1] * xr[i2] + xi[i1] * xi[i2];
                            si += xi[i1] * xr[i2] - xr[i1] * xi[i2];
                        }
                        gre[((a * ny + b) * nx + cc) * ny + d] = sr;
                        gim[((a * ny + b) * nx + cc) * ny + d] = si;
                    }
        rc = aim_mc_state_set_dirac_pair(mc, ax, ay, (int32_t)nx, (int32_t)ny, gre, gim);
        free(gre);
        free(gim);
        gre = gim = NULL;
    }
    /* the Dirac data of every component: the electrons by their spinors, a nucleus by its spinors and its four-component density */
    for (int i = 0; i < nsp && rc == AIM_OK; ++i) {
        aim_mc_dirac_input din;
        memset(&din, 0, sizeof(din));
        din.n_raw = basis[i].nraw;
        din.n_nat = nat[i].n_nat;
        din.terms = basis[i].terms;
        din.occ = nat[i].occ;
        din.re = nat[i].re;
        din.im = nat[i].im;
        if (i == 0) {
            rc = aim_mc_state_set_dirac_spinors(mc, 0, &din, NULL);
            continue;
        }
        aim_fci_4c_density_input in;
        memset(&in, 0, sizeof(in));
        in.n_atoms = geom->n_atoms;
        in.atomic_Z = geom->atomic_Z;
        in.atom_xyz = geom->atom_xyz;
        in.n_raw = basis[i].nraw;
        in.terms = basis[i].terms;
        in.nat = &nat[i];
        in.c_light = c;
        in.mass_me = mass[i];
        in.particle_count = 1.0;
        in.hamiltonian = (unlocated & 2) ? "4C-DCB" : "4C-DCG";
        aim_wfx_4c_density *d4 = aim_fci_4c_density_create(&in, &rc);
        if (!d4) break;
        rc = aim_mc_state_set_dirac_spinors(mc, i, &din, d4);
        if (rc != AIM_OK) aim_wfx_4c_density_destroy(d4);
    }
    /* the references: the expectation values of the kinetic operators and of the Coulomb and the remaining parts of the pair operators */
    if (rc == AIM_OK) {
        aim_mc_dirac_refs refs;
        memset(&refs, 0, sizeof(refs));
        refs.n_comp = nsp;
        for (int i = 0; i < nsp; ++i) refs.kinetic[i] = kin[i];
        for (int k = 0; k < pairs; ++k) {
            const int a = left[k], b = right[k];
            double total = 0.0, coul = 0.0;
            for (int i = 0; i < dim; ++i) {
                const int ia = (i / stride[a]) % n[a], ib = (i / stride[b]) % n[b];
                for (int ja = 0; ja < n[a]; ++ja)
                    for (int jb = 0; jb < n[b]; ++jb) {
                        const int j = i + (ja - ia) * stride[a] + (jb - ib) * stride[b];
                        const size_t ix = (((size_t)ia * n[a] + ja) * n[b] + ib) * n[b] + jb;
                        const double ar = cr[i] * cr[j] + ci[i] * ci[j], ai = cr[i] * ci[j] - ci[i] * cr[j];
                        total += ar * pr[k][ix] - ai * pim[k][ix];
                        coul += ar * jr[k][ix] - ai * ji[k][ix];
                    }
            }
            coul *= charge[a] * charge[b];
            refs.coulomb[a][b] = coul;
            refs.other[a][b] = total - coul;
        }
        refs.unlocated = unlocated;
        refs.total = energy;
        rc = aim_mc_state_set_dirac_refs(mc, &refs);
    }
    for (int i = 0; i < 3; ++i) aim_fci_natural_spinors_free(&nat[i]);
    free(xr); free(xi); free(wr[0]); free(wi[0]); free(wr[1]); free(wi[1]); free(gre); free(gim);
    return rc;
}

/* Uniform electric perturbation projected onto the same zero-field positive-energy
 * spinors for both field signs. The small components enter in their own metric. */
static int32_t aim_fci_rkb_electric(const aim_wfn *geom, const aim_fci_rkb_basis *b, const double origin[3],
                                    const double field[3], double charge, double *vr, double *vi)
{
    if (field[0] == 0.0 && field[1] == 0.0 && field[2] == 0.0)
        return AIM_OK;
    int n = b->nraw, m = b->nspin;
    int32_t *offset = calloc((size_t)n + 1, sizeof(int32_t));
    size_t nn = (size_t)n * n;
    double *d = calloc(3 * nn, sizeof(double));
    if (!d || !offset) {
        free(offset);
        free(d);
        return AIM_ERR_NOMEM;
    }
    aim_wfn basis = *geom;
    basis.terms = b->terms;
    basis.ao_term_off = offset;
    basis.nao = n;
    for (int i = 0; i <= n; ++i)
        offset[i] = i;
    int32_t rc = aim_md_int1e_multipole(&basis, origin, 1, d, NULL);
    if (rc == AIM_OK)
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                size_t ij = (size_t)i * n + j;
                double val = -charge * (field[0] * d[ij] + field[1] * d[nn + ij] + field[2] * d[2 * nn + ij]);
                if (val == 0.0)
                    continue;
                for (int comp = 0; comp < 4; ++comp) {
                    size_t left = ((size_t)i * 4 + comp) * m, right = ((size_t)j * 4 + comp) * m;
                    for (int a = 0; a < m; ++a) {
                        double ar = val * b->re[left + a], ai = val * b->im[left + a];
                        for (int q = 0; q < m; ++q) {
                            size_t aq = (size_t)a * m + q;
                            vr[aq] += ar * b->re[right + q] + ai * b->im[right + q];
                            vi[aq] += ar * b->im[right + q] - ai * b->re[right + q];
                        }
                    }
                }
            }
    free(offset);
    free(d);
    return rc;
}

/* Rounded masses in electron-mass units still distinguish the proton and
 * deuteron. Other mass models have no supplied charge radius. */
static double aim_fci_hydrogen_radius(double mass)
{
    if (fabs(mass - AIM_M_PROTON_AU) < 2.0) return AIM_R_PROTON_BOHR;
    if (fabs(mass - AIM_M_DEUTERON_AU) < 2.0) return AIM_R_DEUTERON_BOHR;
    return NAN;
}

/* One electron and up to AIM_FCI_MAX_QUANTUM quantum nuclei, every species a set of positive-energy RKB spinors. The product
 * space has the dimension of the product of the spinor counts: a dense Hamiltonian (at most 1600, the original route for one
 * or two nuclei) or the matrix-free Davidson iteration of aim_tp_ci.c (more species, a larger space, or neo_solver = 1). */
static int32_t aim_fci_dirac_coulomb_gaunt(const aim_wfn *geom, int nsp, const int offset[], const int nao[],
                                           const double *x[], aim_fci_4c_spinors *sp[], const double charge[],
                                           const double mass[], const aim_fci_config *cfg, double c,
                                           aim_fci_result *out)
{
    enum { MAXS = AIM_FCI_MAX_QUANTUM + 1, MAXP = MAXS * (MAXS - 1) / 2 };
    if (nsp < 2 || nsp > MAXS)
        return AIM_ERR_RANGE;
    int n[MAXS];
    int64_t dim64 = 1;
    for (int i = 0; i < MAXS; ++i)
        n[i] = i < nsp ? sp[i]->n2c : 1;
    for (int i = 0; i < nsp; ++i) {
        dim64 *= n[i];
        if (dim64 > INT32_MAX)
            return AIM_ERR_RANGE;
    }
    const int use_tp = nsp > 3 || dim64 > 1600 || cfg->neo_solver == 1;
    int dim = (int)dim64;
    int nr = cfg->n_roots > 0 && cfg->n_roots <= AIM_FCI_MAX_ROOTS ? cfg->n_roots : 1;
    if (use_tp && nr > 8)
        nr = 8;
    if (nr > dim)
        nr = dim;
    /* the arrays of the matrix-free route: the kernels, the Davidson vectors; refused before they are allocated */
    if (use_tp) {
        double kernel_bytes = 0.0;
        for (int a = 0; a < nsp; ++a)
            for (int b = a + 1; b < nsp; ++b)
                kernel_bytes += 16.0 * (double)n[a] * n[a] * n[b] * n[b] * (a == 0 ? 2.0 : 1.0);
        aim_tp_operator probe;
        memset(&probe, 0, sizeof(probe));
        probe.n_species = nsp;
        for (int i = 0; i < nsp; ++i)
            probe.dim_s[i] = n[i];
        int64_t pdim = 0;
        double pbytes = 0.0;
        int32_t grc = aim_tp_dimension(&probe, aim_tp_subspace_size(&probe, nr), &pdim, &pbytes);
        if (grc == AIM_OK && pbytes + kernel_bytes > AIM_FCI_NEO_TP_MAX_BYTES)
            grc = AIM_ERR_RANGE;
        if (grc != AIM_OK) {
            aim_error_detail_set("the relativistic tensor-product space of dimension %lld needs about %.2f GB (cap %.0f GB)",
                                 (long long)dim64, (pbytes + kernel_bytes) / 1073741824.0,
                                 AIM_FCI_NEO_TP_MAX_BYTES / 1073741824.0);
            return AIM_ERR_RANGE;
        }
    }
    size_t dd = use_tp ? 0u : (size_t)dim * dim;
    int pairs = nsp * (nsp - 1) / 2, stride[MAXS];
    stride[nsp - 1] = 1;
    for (int i = nsp - 2; i >= 0; --i)
        stride[i] = stride[i + 1] * n[i + 1];
    for (int i = nsp; i < MAXS; ++i)
        stride[i] = 1;
    aim_fci_rkb_basis basis[MAXS];
    memset(basis, 0, sizeof(basis));
    int left[MAXP], right[MAXP];
    for (int a = 0, k = 0; a < nsp; ++a)
        for (int b = a + 1; b < nsp; ++b, ++k) {
            left[k] = a;
            right[k] = b;
        }
    double *er[MAXS] = {NULL}, *ei[MAXS] = {NULL};
    double *pr[MAXP] = {NULL}, *pi[MAXP] = {NULL}, *jr[MAXP] = {NULL}, *ji[MAXP] = {NULL};
    double *br_re[MAXP] = {NULL}, *br_im[MAXP] = {NULL}; /* the retardation of the Breit interaction (DCB only) */
    double *hone_r[MAXS] = {NULL}, *hone_i[MAXS] = {NULL};
    const int breit = cfg->enable_relativistic == AIM_FCI_REL_DIRAC_COULOMB_BREIT;
    double *hr = use_tp ? NULL : calloc(dd, sizeof(double)), *hi = use_tp ? NULL : calloc(dd, sizeof(double));
    double *cr = calloc((size_t)dim * nr, sizeof(double)), *ci = calloc((size_t)dim * nr, sizeof(double));
    int32_t rc = AIM_ERR_NOMEM;
    if ((!use_tp && (!hr || !hi)) || !cr || !ci)
        goto cleanup;
    for (int i = 0; i < nsp; ++i) {
        rc = aim_fci_rkb_basis_init(geom, offset[i], nao[i], x[i], sp[i], &basis[i]);
        if (rc != AIM_OK)
            goto cleanup;
        size_t nm = (size_t)n[i] * n[i];
        er[i] = calloc(nm, sizeof(double));
        ei[i] = calloc(nm, sizeof(double));
        if (!er[i] || !ei[i]) {
            rc = AIM_ERR_NOMEM;
            goto cleanup;
        }
        double qeff = cfg->clamped_bo ? charge[i] : charge[i] - mass[i] * out->net_charge_au / out->total_mass_me;
        rc = aim_fci_rkb_electric(geom, &basis[i], cfg->gauge_origin_bohr, cfg->e_field_au, qeff, er[i], ei[i]);
        if (rc != AIM_OK)
            goto cleanup;
    }
    for (int k = 0; k < pairs; ++k) {
        int a = left[k], b = right[k];
        size_t count = (size_t)n[a] * n[b] * n[a] * n[b];
        pr[k] = calloc(count, sizeof(double));
        pi[k] = calloc(count, sizeof(double));
        jr[k] = calloc(count, sizeof(double)); /* the Coulomb part of every pair operator: its expectation value is a reference of the basin interaction energies */
        ji[k] = calloc(count, sizeof(double));
        if (breit) {
            br_re[k] = calloc(count, sizeof(double));
            br_im[k] = calloc(count, sizeof(double));
        }
        if (!pr[k] || !pi[k] || !jr[k] || !ji[k] || (breit && (!br_re[k] || !br_im[k]))) {
            rc = AIM_ERR_NOMEM;
            goto cleanup;
        }
        double radius2 = 0.0;
        if (cfg->finite_nucleus) {
            for (int i = 0; i < nsp; ++i)
                if (i > 0 && (i == a || i == b)) {
                    double r = aim_fci_hydrogen_radius(mass[i]);
                    radius2 += r * r;
                }
        }
        const aim_fci_rkb_span_view span_a = {
            basis[a].nraw, basis[a].nspin, basis[a].terms, basis[a].re, basis[a].im
        };
        const aim_fci_rkb_span_view span_b = {
            basis[b].nraw, basis[b].nspin, basis[b].terms, basis[b].re, basis[b].im
        };
        rc = aim_fci_rkb_pair(geom, &span_a, &span_b, charge[a] * charge[b], radius2,
                              pr[k], pi[k], jr[k], ji[k], br_re[k], br_im[k]);
        if (rc != AIM_OK)
            goto cleanup;
        if (breit)
            for (size_t ix = 0; ix < count; ++ix) {
                pr[k][ix] += br_re[k][ix]; /* Coulomb + Gaunt + retardation = Coulomb + Breit */
                pi[k][ix] += br_im[k][ix];
            }
    }
    if (!use_tp) for (int i = 0; i < dim; ++i) {
        int row[3] = {i / stride[0], (i / stride[1]) % n[1], i % n[2]};
        for (int j = i; j < dim; ++j) {
            int col[3] = {j / stride[0], (j / stride[1]) % n[1], j % n[2]};
            int same[3] = {row[0] == col[0], row[1] == col[1], row[2] == col[2]};
            double re = 0.0, im = 0.0;
            for (int a = 0; a < nsp; ++a)
                if (same[(a + 1) % 3] && same[(a + 2) % 3]) {
                    size_t ix = (size_t)row[a] * n[a] + col[a];
                    re += sp[a]->kin_re[ix] + er[a][ix];
                    im += sp[a]->kin_im[ix] + ei[a][ix];
                }
            for (int k = 0; k < pairs; ++k) {
                int a = left[k], b = right[k];
                if (!same[3 - a - b])
                    continue;
                size_t ix = (((size_t)row[a] * n[a] + col[a]) * n[b] + row[b]) * n[b] + col[b];
                re += pr[k][ix];
                im += pi[k][ix];
            }
            hr[(size_t)i * dim + j] = hr[(size_t)j * dim + i] = re;
            hi[(size_t)i * dim + j] = im;
            hi[(size_t)j * dim + i] = -im;
        }
    }
    rc = aim_fci_alloc_roots(out, nr);
    if (rc != AIM_OK)
        goto cleanup;
    if (!use_tp) {
        rc = aim_fci_low_roots(dim, nr, hr, hi, out->energies_ha, cr, ci);
    } else {
        /* H = sum_a (kinetic_a + field_a) + sum_{a<b} (Coulomb + Gaunt)_ab, applied without being formed */
        aim_tp_operator op;
        aim_tp_report trep;
        memset(&op, 0, sizeof(op));
        memset(&trep, 0, sizeof(trep));
        op.n_species = nsp;
        for (int a = 0; a < nsp && rc == AIM_OK; ++a) {
            const size_t nm = (size_t)n[a] * n[a];
            hone_r[a] = (double *)malloc(nm * sizeof(double));
            hone_i[a] = (double *)malloc(nm * sizeof(double));
            if (!hone_r[a] || !hone_i[a]) {
                rc = AIM_ERR_NOMEM;
                break;
            }
            for (size_t ij = 0; ij < nm; ++ij) {
                hone_r[a][ij] = sp[a]->kin_re[ij] + er[a][ij];
                hone_i[a][ij] = sp[a]->kin_im[ij] + ei[a][ij];
            }
            op.dim_s[a] = n[a];
            op.h_re[a] = hone_r[a];
            op.h_im[a] = hone_i[a];
        }
        op.n_pairs = pairs;
        for (int k = 0; k < pairs; ++k) {
            op.pair_a[k] = left[k];
            op.pair_b[k] = right[k];
            op.k_re[k] = pr[k];
            op.k_im[k] = pi[k];
        }
        if (rc == AIM_OK)
            rc = aim_tp_lowest(&op, nr, 1e-9, 600, out->energies_ha, cr, ci, &trep);
        out->neo_solver_residual = trep.max_residual;
    }
    if (rc != AIM_OK)
        goto cleanup;
    out->n_det = dim;
    out->n_quantum_nuclei = nsp - 1;
    out->nuclear_repulsion_ha = 0.0;
    out->nuclear_kinetic_ha = 0.0;
    out->small_comp_nuc = 0.0;
    out->small_comp_elec = 0.0;
    double interaction = 0.0;
    for (int k = 0; k < pairs; ++k) {
        int a = left[k], b = right[k];
        double inv = 0.0;
        for (int i = 0; i < dim; ++i) {
            int ia = (i / stride[a]) % n[a], ib = (i / stride[b]) % n[b];
            for (int ja = 0; ja < n[a]; ++ja)
                for (int jb = 0; jb < n[b]; ++jb) {
                    int j = i + (ja - ia) * stride[a] + (jb - ib) * stride[b];
                    size_t ix = (((size_t)ia * n[a] + ja) * n[b] + ib) * n[b] + jb;
                    double ar = cr[i] * cr[j] + ci[i] * ci[j], ai = cr[i] * ci[j] - ci[i] * cr[j];
                    interaction += ar * pr[k][ix] - ai * pi[k][ix];
                    if (a == 0)
                        inv += ar * jr[k][ix] - ai * ji[k][ix];
                }
        }
        if (a == 0 && k < 2)
            out->nmr_sigma_dia_ppm[k] = 1e6 * inv / (3 * c * c);
    }
    out->nmr_sigma_iso_ppm[0] = out->nmr_sigma_iso_ppm[1] = NAN;
    out->rel_energy_shift_ha = NAN;
    for (int i = 0; i < 9; ++i)
        out->alpha_sos_au[i] = NAN;
    for (int i = 0; i < 3; ++i)
        out->transition_dipole_01_au[i] = NAN;
    for (int i = 0; i < nsp; ++i) {
        int roots = i == 0 ? nr : 1;
        for (int r = 0; r < roots; ++r) {
            double kin = 0.0, small = 0.0;
            aim_wfn *w = NULL;
            rc = aim_fci_species_density(geom, &basis[i], sp[i], n[i], stride[i], dim, cr + (size_t)r * dim,
                                         ci + (size_t)r * dim, &w, &kin, &small);
            if (rc != AIM_OK)
                goto cleanup;
            if (i == 0)
                out->root_wfn[r] = w;
            if (r == 0) {
                if (i == 0) {
                    out->small_comp_elec = small;
                    out->electronic_kinetic_ha = kin;
                    out->cusp_slope_ratio = aim_fci_measure_cusp_ratio(w, geom->atom_xyz, geom->atomic_Z[0]);
                    out->mc_state = aim_mc_state_create("lab_pinned", AIM_MC_NORM_PARTICLE_COUNTING, &rc);
                    if (!out->mc_state)
                        goto cleanup;
                    /* the electron marginal of this route is psi^dagger psi of the positive-energy Dirac spinors (large and
                     * small components), and so are the nuclear ones: the state partitions Gamma_MC^rel. The electron
                     * slot is the four-component density of the one-matrix; the nuclear species are Dirac particles too,
                     * and the state says so (the basin interaction energies refuse it by name until their channels are located) */
                    rc = aim_fci_dcg_electron_slot(out->mc_state, w, geom, &basis[0], n[0], stride[0], dim, cr, ci, c, cfg,
                                                   out->energies_ha[0]);
                    if (rc == AIM_OK) rc = aim_mc_state_declare_dirac_species(out->mc_state);
                } else {
                    if (i - 1 < 2)
                        out->nuclear_species_kinetic_ha[i - 1] = kin;
                    if (i - 1 < AIM_FCI_MAX_QUANTUM)
                        out->nuclear_species_kinetic_all_ha[i - 1] = kin;
                    out->nuclear_kinetic_ha += kin;
                    out->small_comp_nuc += small;
                    int32_t *types = calloc((size_t)w->nao, sizeof(int32_t));
                    double *coords = calloc(3u * w->nao, sizeof(double));
                    double *ex = calloc((size_t)w->nao, sizeof(double));
                    if (!types || !coords || !ex)
                        rc = AIM_ERR_NOMEM;
                    if (rc == AIM_OK) {
                        for (int p = 0; p < w->nao; ++p) {
                            const aim_prim_term *t = &w->terms[w->ao_term_off[p]];
                            memcpy(coords + 3 * p, t->center, 3 * sizeof(double));
                            ex[p] = t->alpha;
                            types[p] = aim_lxyz_to_keith_type(t->exp_xyz[0], t->exp_xyz[1], t->exp_xyz[2]);
                        }
                        rc = aim_mc_state_add_species_gto(
                            out->mc_state, fabs(mass[i] - AIM_M_DEUTERON_AU) < 200.0 ? "D" : "H", mass[i], charge[i],
                            0.5, AIM_MC_DISTINGUISHABLE, 1.0, w->nao, coords, types, ex, w->n_no, w->no_occ,
                            w->no_C, NULL);
                    }
                    free(types);
                    free(coords);
                    free(ex);
                }
                if (rc == AIM_OK) {
                    size_t ww = (size_t)w->nao * w->nao;
                    double *mom = calloc(3 * ww, sizeof(double));
                    rc = mom ? aim_md_int1e_multipole(w, cfg->gauge_origin_bohr, 1, mom, NULL) : AIM_ERR_NOMEM;
                    if (rc == AIM_OK)
                        for (int d = 0; d < 3; ++d)
                            for (size_t ij = 0; ij < ww; ++ij) {
                                double qeff = cfg->clamped_bo
                                                  ? charge[i]
                                                  : charge[i] - mass[i] * out->net_charge_au / out->total_mass_me;
                                out->dipole_au[d] += qeff * mom[(size_t)d * ww + ij] * w->dm1_ao[ij];
                            }
                    free(mom);
                }
            }
            if (i != 0)
                aim_wfn_destroy(w);
            if (rc != AIM_OK)
                goto cleanup;
        }
    }
    double reconstructed = out->electronic_kinetic_ha + out->nuclear_kinetic_ha + interaction;
    for (int d = 0; d < 3; ++d)
        reconstructed -= cfg->e_field_au[d] * out->dipole_au[d];
    out->two_rdm_energy_err_ha = fabs(reconstructed - out->energies_ha[0]);
    if (rc == AIM_OK && out->mc_state)
        rc = aim_fci_dcg_attach_dirac(out->mc_state, geom, nsp, basis, sp, n, stride, dim, cr, ci, c, mass, charge, pairs, left, right,
                                      pr, pi, jr, ji, (cfg->finite_nucleus != 0 ? 1 : 0) | (breit ? 2 : 0), out->energies_ha[0]);
cleanup:
    if (rc != AIM_OK)
        aim_fci_result_free(out);
    for (int i = 0; i < MAXS; ++i) {
        free(er[i]);
        free(ei[i]);
        free(hone_r[i]);
        free(hone_i[i]);
        aim_fci_rkb_basis_free(&basis[i]);
    }
    for (int k = 0; k < MAXP; ++k) {
        free(br_re[k]);
        free(br_im[k]);
        free(pr[k]);
        free(pi[k]);
        free(jr[k]);
        free(ji[k]);
    }
    free(hr);
    free(hi);
    free(cr);
    free(ci);
    return rc;
}

/* Transform a two-species scalar operator from the mixed AO product basis to
 * the two canonical orthonormal bases. A null ERI tensor requests delta(r-r'). */
static int32_t aim_fci_pair_kernel(const aim_wfn *w, const double *eri, int off1, int n1, const double *x1, int k1,
                                   int off2, int n2, const double *x2, int k2, double *tmp, double *kernel)
{
    if (!w || n1 <= 0 || k1 <= 0 || n2 <= 0 || k2 <= 0 || !x1 || !x2 || !tmp || !kernel)
        return AIM_ERR_ARG;
    if ((size_t)n1 > SIZE_MAX / (size_t)k1 / sizeof(double) ||
        (size_t)k1 > SIZE_MAX / (size_t)k1 / sizeof(double)) return AIM_ERR_RANGE;
    double *proj = (double *)malloc((size_t)n1 * (size_t)k1 * sizeof(double));
    double *orth = (double *)malloc((size_t)k1 * (size_t)k1 * sizeof(double));
    if (!proj || !orth) {
        free(proj);
        free(orth);
        return AIM_ERR_NOMEM;
    }
    size_t n = (size_t)w->nao, kk = (size_t)k2 * k2;
    int32_t rc = AIM_OK;
    for (int a = 0; a < k2 && rc == AIM_OK; ++a)
        for (int b = a; b < k2 && rc == AIM_OK; ++b) {
            for (int mu = 0; mu < n1; ++mu)
                for (int nu = mu; nu < n1; ++nu) {
                    double value = 0.0;
                    for (int i = 0; i < n2; ++i)
                        for (int j = 0; j < n2; ++j) {
                            double factor = x2[(size_t)i * k2 + a] * x2[(size_t)j * k2 + b];
                            if (factor == 0.0)
                                continue;
                            size_t idx = ((((size_t)(off1 + mu) * n + off1 + nu) * n + off2 + i) * n + off2 + j);
                            value +=
                                factor *
                                (eri ? eri[idx] : aim_fci_ao_ov4_sum(w, off1 + mu, off1 + nu, off2 + i, off2 + j));
                        }
                    tmp[(size_t)mu * n1 + nu] = tmp[(size_t)nu * n1 + mu] = value;
                }
            rc = aim_dgemm(0, 0, n1, k1, n1, 1.0, tmp, x1, 0.0, proj);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, k1, k1, n1, 1.0, x1, proj, 0.0, orth);
            if (rc != AIM_OK) break;
            for (int p = 0; p < k1; ++p)
                for (int q = p; q < k1; ++q) {
                    double value = orth[(size_t)p * (size_t)k1 + (size_t)q];
                    size_t pq = ((size_t)p * k1 + q) * kk, qp = ((size_t)q * k1 + p) * kk;
                    size_t ab = (size_t)a * k2 + b, ba = (size_t)b * k2 + a;
                    kernel[pq + ab] = kernel[pq + ba] = kernel[qp + ab] = kernel[qp + ba] = value;
                }
            if (rc != AIM_OK) break;
        }
    free(proj);
    free(orth);
    return rc;
}

/* Rms charge radius (bohr) of a classical nucleus in the Gaussian charge model of AIM-WFX <Nuclear Gaussian Exponents>:
 * the measured proton and deuteron radii for Z = 1, the Visscher-Dyall estimate for a nucleus whose mass number
 * follows from its mass, and NaN (a point nucleus) when neither applies. */
static double aim_fci_clamped_nuclear_radius(double charge, double mass_me)
{
    if (!(charge > 0.0)) return NAN;
    if (charge == 1.0) {
        const double r = aim_fci_hydrogen_radius(mass_me > 0.0 ? mass_me : AIM_M_PROTON_AU);
        if (isfinite(r)) return r;
    }
    if (!(mass_me > 0.0) || !isfinite(mass_me)) return NAN;
    const double a = round(mass_me / AIM_AMU_AU);
    if (a < charge || a < 1.0) return NAN;
    return (0.836 * cbrt(a) + 0.570) * AIM_FM_TO_BOHR;
}

/* One electron, classical nuclei, a uniform magnetic field, nonrelativistic: the Schrodinger-Pauli problem in the London
 * orbitals chi_mu = g_mu exp(-(i/2)(B x (R_mu - O)).r) of the electronic basis (CONVENTIONS.md Section 4.12). The
 * integrals of the overlap, the kinetic energy of the mechanical momentum (1/2)(-i grad + (1/2) B x (r - O))^2, the nuclear
 * attraction and the position operator are the analytic ones of aim_london.c; the electric field adds F.(r - O) (electron
 * charge -1). The orbital problem is solved in the canonically orthonormalized complex span, and its roots are London
 * orbitals of the state. The electron spin is not in the orbital operator: every root carries the spin Zeeman energy of the
 * lower projection, -g_s |B| / 4 with g_s = 2 (the Pauli g of the Dirac equation), which does not touch the density. */
static int32_t aim_run_london_nr_internal(
    aim_ctx *ctx, int32_t n_atoms, const double *Z, const double *xyz, const aim_fci_config *cfg, aim_wfn *seed,
    double E_core, double V_nn, const double d_nuc[3], aim_fci_result *out)
{
    (void)ctx;
    const int32_t nao = seed->nao;
    if (nao < 1 || nao > 400) return AIM_ERR_RANGE;
    const size_t un = (size_t)nao, n2 = un * un;
    aim_em_field_spec spec;
    memset(&spec, 0, sizeof(spec));
    memcpy(spec.efield, cfg->e_field_au, sizeof(spec.efield));
    memcpy(spec.bfield, cfg->b_field_au, sizeof(spec.bfield));
    memcpy(spec.gauge_origin, cfg->gauge_origin_bohr, sizeof(spec.gauge_origin));
    spec.has_gauge_origin = 1;
    spec.london_giao = 1;
    int32_t rc = aim_wfn_set_em_field(seed, &spec);
    double *sr = (double *)calloc(n2, sizeof(double)), *si = (double *)calloc(n2, sizeof(double));
    double *tr = (double *)calloc(n2, sizeof(double)), *ti = (double *)calloc(n2, sizeof(double));
    double *vr = (double *)calloc(n2, sizeof(double)), *vi = (double *)calloc(n2, sizeof(double));
    double *dr = (double *)calloc(3u * n2, sizeof(double)), *di = (double *)calloc(3u * n2, sizeof(double));
    double *hr = (double *)calloc(n2, sizeof(double)), *hi = (double *)calloc(n2, sizeof(double));
    double *sev = (double *)calloc(un, sizeof(double)), *swr = (double *)calloc(n2, sizeof(double)), *swi = (double *)calloc(n2, sizeof(double));
    double *xr = (double *)calloc(n2, sizeof(double)), *xi = (double *)calloc(n2, sizeof(double));
    double *tmr = (double *)calloc(n2, sizeof(double)), *tmi = (double *)calloc(n2, sizeof(double));
    double *pr = (double *)calloc(n2, sizeof(double)), *pi = (double *)calloc(n2, sizeof(double));
    double *eev = (double *)calloc(un, sizeof(double)), *uwr = (double *)calloc(n2, sizeof(double)), *uwi = (double *)calloc(n2, sizeof(double));
    double *cvr = NULL, *cvi = NULL, *ovr = NULL, *ovi = NULL;
    if (!sr || !si || !tr || !ti || !vr || !vi || !dr || !di || !hr || !hi || !sev || !swr || !swi || !xr || !xi ||
        !tmr || !tmi || !pr || !pi || !eev || !uwr || !uwi) rc = AIM_ERR_NOMEM;
    int32_t m = 0;
    int32_t nr = 0;
    if (rc == AIM_OK) rc = aim_london_overlap(seed, sr, si);
    if (rc == AIM_OK) rc = aim_london_one_electron(ctx, seed, cfg->gauge_origin_bohr, tr, ti, vr, vi, dr, di);
    if (rc == AIM_OK) {
        for (size_t ij = 0; ij < n2; ++ij) {
            double fr = tr[ij] + vr[ij], fi = ti[ij] + vi[ij];
            for (int ax = 0; ax < 3; ++ax) {
                fr += cfg->e_field_au[ax] * dr[(size_t)ax * n2 + ij];
                fi += cfg->e_field_au[ax] * di[(size_t)ax * n2 + ij];
            }
            hr[ij] = fr;
            hi[ij] = fi;
        }
        rc = aim_hermitian_eig(nao, sr, si, sev, swr, swi);
    }
    if (rc == AIM_OK) {
        const double smax = sev[nao - 1];
        if (!(smax > 0.0)) rc = AIM_ERR_CONVERGE;
        for (int32_t k = 0; rc == AIM_OK && k < nao; ++k) {
            if (!(sev[k] > 1e-8 * smax)) continue;
            const double inv = 1.0 / sqrt(sev[k]);
            for (int32_t i = 0; i < nao; ++i) {
                xr[(size_t)i * un + (size_t)m] = swr[(size_t)i * un + (size_t)k] * inv;
                xi[(size_t)i * un + (size_t)m] = swi[(size_t)i * un + (size_t)k] * inv;
            }
            ++m;
        }
        if (m < 1) rc = AIM_ERR_CONVERGE;
    }
    if (rc == AIM_OK) {
        /* tm = H X (nao x m), p = X^dagger tm (m x m) */
        for (int32_t i = 0; i < nao; ++i)
            for (int32_t c = 0; c < m; ++c) {
                double ar = 0.0, ai = 0.0;
                for (int32_t k = 0; k < nao; ++k) {
                    const double hrr = hr[(size_t)i * un + (size_t)k], hii = hi[(size_t)i * un + (size_t)k];
                    const double xrr = xr[(size_t)k * un + (size_t)c], xii = xi[(size_t)k * un + (size_t)c];
                    ar += hrr * xrr - hii * xii;
                    ai += hrr * xii + hii * xrr;
                }
                tmr[(size_t)i * un + (size_t)c] = ar;
                tmi[(size_t)i * un + (size_t)c] = ai;
            }
        for (int32_t a = 0; a < m; ++a)
            for (int32_t c = 0; c < m; ++c) {
                double ar = 0.0, ai = 0.0;
                for (int32_t k = 0; k < nao; ++k) {
                    const double xrr = xr[(size_t)k * un + (size_t)a], xii = -xi[(size_t)k * un + (size_t)a]; /* conj */
                    const double trr = tmr[(size_t)k * un + (size_t)c], tii = tmi[(size_t)k * un + (size_t)c];
                    ar += xrr * trr - xii * tii;
                    ai += xrr * tii + xii * trr;
                }
                pr[(size_t)a * un + (size_t)c] = ar;
                pi[(size_t)a * un + (size_t)c] = ai;
            }
        /* the reduced matrix is m x m: pack it with stride m for the eigensolver */
        for (int32_t a = 0; a < m; ++a)
            for (int32_t c = 0; c < m; ++c) {
                tmr[(size_t)a * (size_t)m + (size_t)c] = 0.5 * (pr[(size_t)a * un + (size_t)c] + pr[(size_t)c * un + (size_t)a]);
                tmi[(size_t)a * (size_t)m + (size_t)c] = 0.5 * (pi[(size_t)a * un + (size_t)c] - pi[(size_t)c * un + (size_t)a]);
            }
        rc = aim_hermitian_eig(m, tmr, tmi, eev, uwr, uwi);
    }
    nr = (cfg->n_roots > 0 && cfg->n_roots <= AIM_FCI_MAX_ROOTS) ? cfg->n_roots : 1;
    if (nr > m) nr = m;
    if (rc == AIM_OK) rc = aim_fci_alloc_roots(out, nr);
    cvr = (double *)calloc((size_t)nr * un, sizeof(double));
    cvi = (double *)calloc((size_t)nr * un, sizeof(double));
    if (rc == AIM_OK && (!cvr || !cvi)) rc = AIM_ERR_NOMEM;
    const double bmag = sqrt(cfg->b_field_au[0] * cfg->b_field_au[0] + cfg->b_field_au[1] * cfg->b_field_au[1] +
                             cfg->b_field_au[2] * cfg->b_field_au[2]);
    if (rc == AIM_OK) {
        out->n_det = m;
        out->n_quantum_nuclei = 0;
        out->nuclear_repulsion_ha = V_nn;
        out->rel_energy_shift_ha = NAN;
        for (int i = 0; i < 9; ++i) out->alpha_sos_au[i] = NAN;
        for (int i = 0; i < 3; ++i) out->transition_dipole_01_au[i] = NAN;
        for (int32_t r = 0; r < nr; ++r) {
            out->energies_ha[r] = eev[r] + E_core - 0.5 * bmag; /* g_s |B| / 4 with g_s = 2 */
            for (int32_t i = 0; i < nao; ++i) {
                double ar = 0.0, ai = 0.0;
                for (int32_t c = 0; c < m; ++c) {
                    const double xrr = xr[(size_t)i * un + (size_t)c], xii = xi[(size_t)i * un + (size_t)c];
                    const double urr = uwr[(size_t)c * (size_t)m + (size_t)r], uii = uwi[(size_t)c * (size_t)m + (size_t)r];
                    ar += xrr * urr - xii * uii;
                    ai += xrr * uii + xii * urr;
                }
                cvr[(size_t)r * un + (size_t)i] = ar;
                cvi[(size_t)r * un + (size_t)i] = ai;
            }
        }
    }
    /* dipole, kinetic energy and the London density of each root */
    for (int32_t r = 0; rc == AIM_OK && r < nr; ++r) {
        const double *cr_ = cvr + (size_t)r * un, *ci_ = cvi + (size_t)r * un;
        const double occ = 1.0;
        aim_wfn *w = aim_fci_copy_basis(seed, Z, xyz, 1, &occ, cr_);
        if (!w) { rc = AIM_ERR_NOMEM; break; }
        out->root_wfn[r] = w;
        w->mo_C_im = (double *)calloc(un, sizeof(double));
        if (!w->mo_C_im) { rc = AIM_ERR_NOMEM; break; }
        memcpy(w->mo_C_im, ci_, un * sizeof(double));
        /* the real part of the density matrix, as the loader of a complex state has it */
        for (size_t i = 0; i < un; ++i)
            for (size_t j = 0; j < un; ++j) w->dm1_ao[i * un + j] = cr_[i] * cr_[j] + ci_[i] * ci_[j];
        rc = aim_wfn_set_em_field(w, &spec);
        if (rc == AIM_OK && r == 0) {
            double kin = 0.0, dip[3] = {0.0, 0.0, 0.0};
            for (size_t i = 0; i < un; ++i)
                for (size_t j = 0; j < un; ++j) {
                    /* Re(c^dagger A c) = sum cr_i (Ar cr_j - Ai ci_j) + ci_i (Ar ci_j + Ai cr_j) */
                    const size_t ij = i * un + j;
                    kin += cr_[i] * (tr[ij] * cr_[j] - ti[ij] * ci_[j]) + ci_[i] * (tr[ij] * ci_[j] + ti[ij] * cr_[j]);
                    for (int ax = 0; ax < 3; ++ax) {
                        const double a_re = dr[(size_t)ax * n2 + ij], a_im = di[(size_t)ax * n2 + ij];
                        dip[ax] += cr_[i] * (a_re * cr_[j] - a_im * ci_[j]) + ci_[i] * (a_re * ci_[j] + a_im * cr_[j]);
                    }
                }
            out->electronic_kinetic_ha = kin;
            for (int ax = 0; ax < 3; ++ax) out->dipole_au[ax] = -dip[ax] + d_nuc[ax];
            out->cusp_slope_ratio = aim_fci_measure_cusp_ratio(w, xyz, Z[0]);
        }
    }
    free(sr); free(si); free(tr); free(ti); free(vr); free(vi); free(dr); free(di); free(hr); free(hi);
    free(sev); free(swr); free(swi); free(xr); free(xi); free(tmr); free(tmi); free(pr); free(pi);
    free(eev); free(uwr); free(uwi); free(cvr); free(cvi); free(ovr); free(ovi);
    (void)n_atoms;
    return rc;
}

/* Amplitudes of the spinor with spinor-basis coefficients (vr, vi) on the raw primitives: [raw][4] complex. */
static void aim_fci_clamped_amplitudes(const aim_fci_rkb_basis *b, int32_t n2c, const double *vr, const double *vi,
                                       double *re, double *im)
{
    for (int32_t t = 0; t < b->nraw; ++t)
        for (int q = 0; q < 4; ++q) {
            double sr = 0.0, si = 0.0;
            const size_t base = ((size_t)t * 4u + (size_t)q) * (size_t)n2c;
            for (int32_t a = 0; a < n2c; ++a) {
                const double br = b->re[base + (size_t)a], bi = b->im[base + (size_t)a];
                sr += vr[a] * br - vi[a] * bi;
                si += vr[a] * bi + vi[a] * br;
            }
            re[(size_t)t * 4u + (size_t)q] = sr;
            im[(size_t)t * 4u + (size_t)q] = si;
        }
}

/* A Kramers doublet has no preferred member: the eigensolver returns an arbitrary one, which breaks every spatial
 * symmetry of the molecule in the spinor certificate of the exported state. The gauge that keeps the largest group is the
 * member of definite spin along a symmetry axis: the eigenvectors of the 2 x 2 matrix of Sigma.n (the four-component spin,
 * large and small components in their own metric) in the doublet. The operator commutes with the rotations about n and
 * with the improper rotations that keep n, so its eigenvectors are their eigenvectors; the member with the positive
 * eigenvalue is taken first. n is the electric field when there is one, else z. Roots (2k, 2k+1) that are degenerate to
 * the tolerance of the eigensolver form a doublet. */
static int32_t aim_fci_clamped_spin_gauge(const aim_wfn *geom, const aim_fci_rkb_basis *b, int32_t n2c, int32_t nr,
                                          const double *energy, const double axis[3], double *cr, double *ci)
{
    const int32_t nraw = b->nraw;
    int32_t *off = (int32_t *)malloc(((size_t)nraw + 1u) * sizeof(int32_t));
    double *ov = (double *)calloc((size_t)nraw * (size_t)nraw, sizeof(double));
    double *ar = (double *)calloc(8u * (size_t)nraw, sizeof(double));
    double *ai = (double *)calloc(8u * (size_t)nraw, sizeof(double));
    int32_t rc = (off && ov && ar && ai) ? AIM_OK : AIM_ERR_NOMEM;
    if (rc == AIM_OK) {
        for (int32_t i = 0; i <= nraw; ++i) off[i] = i;
        aim_wfn raw = *geom;
        raw.nao = nraw;
        raw.terms = b->terms;
        raw.ao_term_off = off;
        rc = aim_md_int1e(&raw, ov, NULL, NULL);
    }
    const double nx = axis[0], ny = axis[1], nz = axis[2];
    for (int32_t k = 0; rc == AIM_OK && k + 1 < nr; k += 2) {
        if (fabs(energy[k + 1] - energy[k]) > 1e-8 * (1.0 + fabs(energy[k]))) continue;
        double *amp_r[2] = {ar, ar + 4u * (size_t)nraw}, *amp_i[2] = {ai, ai + 4u * (size_t)nraw};
        for (int m = 0; m < 2; ++m)
            aim_fci_clamped_amplitudes(b, n2c, cr + (size_t)(k + m) * (size_t)n2c, ci + (size_t)(k + m) * (size_t)n2c,
                                       amp_r[m], amp_i[m]);
        /* M[i][j] = sum_class sum_tu S_tu conj(psi_i,t) (Sigma.n) psi_j,u, with (Sigma.n)_{up,down} = nx - i ny */
        double mr[2][2] = {{0, 0}, {0, 0}}, mi[2][2] = {{0, 0}, {0, 0}};
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 2; ++j)
                for (int cls = 0; cls < 2; ++cls)
                    for (int32_t t = 0; t < nraw; ++t)
                        for (int32_t u = 0; u < nraw; ++u) {
                            const double sv = ov[(size_t)t * (size_t)nraw + (size_t)u];
                            if (sv == 0.0) continue;
                            const size_t qa = (size_t)t * 4u + (size_t)(2 * cls), qb = (size_t)u * 4u + (size_t)(2 * cls);
                            /* conj(a_up) (nz b_up + (nx - i ny) b_dn) + conj(a_dn) ((nx + i ny) b_up - nz b_dn) */
                            const double aur = amp_r[i][qa], aui = amp_i[i][qa], adr = amp_r[i][qa + 1], adi = amp_i[i][qa + 1];
                            const double bur = amp_r[j][qb], bui = amp_i[j][qb], bdr = amp_r[j][qb + 1], bdi = amp_i[j][qb + 1];
                            const double t1r = nz * bur + (nx * bdr + ny * bdi), t1i = nz * bui + (nx * bdi - ny * bdr);
                            const double t2r = (nx * bur - ny * bui) - nz * bdr, t2i = (nx * bui + ny * bur) - nz * bdi;
                            mr[i][j] += sv * (aur * t1r + aui * t1i + adr * t2r + adi * t2i);
                            mi[i][j] += sv * (aur * t1i - aui * t1r + adr * t2i - adi * t2r);
                        }
        /* Hermitian 2 x 2 with a = M00, d = M11, b = M01 */
        const double a = mr[0][0], d = mr[1][1], br = 0.5 * (mr[0][1] + mr[1][0]), bi = 0.5 * (mi[0][1] - mi[1][0]);
        const double half = 0.5 * (a - d), rad = sqrt(half * half + br * br + bi * bi);
        if (!(rad > 1e-10)) continue; /* no spin polarization in the doublet along n: any member is as good as another */
        const double lam = 0.5 * (a + d) + rad;
        /* eigenvector of lam: (b, lam - a); of the other eigenvalue: (-(conj b)?, ...) completed to an orthonormal pair */
        double e0r = br, e0i = bi, e1r = lam - a, e1i = 0.0;
        double nrm = sqrt(e0r * e0r + e0i * e0i + e1r * e1r + e1i * e1i);
        if (!(nrm > 1e-14)) { e0r = 1.0; e0i = 0.0; e1r = 0.0; e1i = 0.0; nrm = 1.0; }
        e0r /= nrm; e0i /= nrm; e1r /= nrm; e1i /= nrm;
        /* second vector orthogonal to the first: (-conj(e1), conj(e0)) */
        const double f0r = -e1r, f0i = e1i, f1r = e0r, f1i = -e0i;
        double *v0r = cr + (size_t)k * (size_t)n2c, *v0i = ci + (size_t)k * (size_t)n2c;
        double *v1r = cr + (size_t)(k + 1) * (size_t)n2c, *v1i = ci + (size_t)(k + 1) * (size_t)n2c;
        for (int32_t x = 0; x < n2c; ++x) {
            const double pr = v0r[x], pi = v0i[x], qr = v1r[x], qi = v1i[x];
            v0r[x] = e0r * pr - e0i * pi + e1r * qr - e1i * qi;
            v0i[x] = e0r * pi + e0i * pr + e1r * qi + e1i * qr;
            v1r[x] = f0r * pr - f0i * pi + f1r * qr - f1i * qi;
            v1i[x] = f0r * pi + f0i * pr + f1r * qi + f1i * qr;
        }
    }
    free(off); free(ov); free(ar); free(ai);
    return rc;
}

/* The one-electron no-pair Dirac problem of lab-frame classical nuclei (CONVENTIONS.md, clamped Dirac route). The span
 * is the complete positive-energy spinor space of the electronic Gaussian basis with restricted kinetic balance and the
 * nuclear potential of the problem (aim_fci_solve_4c_species), so that the field-free operator is diagonal in it. A
 * static electric field enters as the electron's dipole operator on all four Dirac components, projected on the same
 * zero-field spinors for both field signs (aim_fci_rkb_electric), exactly as in the multicomponent route. The roots are
 * the lowest eigenvectors of that matrix; each is a Kramers doublet. */
static int32_t aim_run_clamped_dirac_internal(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *Z,
    const double *masses,
    const double *xyz,
    const aim_fci_config *cfg,
    aim_wfn *seed,
    const double *X_e,
    int32_t n_mo_e,
    const double *T_ao,
    double E_core,
    double V_nn,
    const double d_nuc[3],
    aim_fci_result *out)
{
    const int32_t nao = seed->nao;
    const int is_nr = (isinf(cfg->c_au) || cfg->c_au >= 1e7) ? 1 : 0;
    const double c_au = is_nr ? 1e9 : ((cfg->c_au > 0.0) ? cfg->c_au : AIM_C_AU);
    const int use_fns = (!is_nr && cfg->finite_nucleus != 0) ? 1 : 0;
    if (!is_nr && (!isfinite(c_au) || !(c_au > 0.0))) return AIM_ERR_ARG;
    if (nao <= 0 || n_mo_e <= 0 || n_mo_e > nao || (size_t)nao > SIZE_MAX / (size_t)nao / sizeof(double))
        return AIM_ERR_RANGE;
    /* the spinor space is 2 n_mo; the dense matrices below are (2 n_mo)^2 complex numbers */
    if (n_mo_e > 400) return AIM_ERR_RANGE;
    const size_t n2 = (size_t)nao * (size_t)nao;

    double *zeta = (double *)calloc((size_t)n_atoms, sizeof(double));
    double *V = (double *)calloc(n2, sizeof(double));
    double *Vpvp = (double *)calloc(n2, sizeof(double));
    double *Mso = (double *)calloc(3u * n2, sizeof(double));
    aim_fci_4c_spinors sp;
    aim_fci_rkb_basis basis;
    memset(&sp, 0, sizeof(sp));
    memset(&basis, 0, sizeof(basis));
    double *er = NULL, *ei = NULL, *hr = NULL, *hi = NULL, *energy = NULL, *cr = NULL, *ci = NULL;
    aim_fci_state4c *state = NULL;
    int32_t rc = (zeta && V && Vpvp && Mso) ? AIM_OK : AIM_ERR_NOMEM;

    int any_gaussian = 0;
    if (rc == AIM_OK && use_fns) {
        for (int32_t a = 0; a < n_atoms; ++a) {
            const double r = aim_fci_clamped_nuclear_radius(Z[a], masses ? masses[a] : 0.0);
            if (isfinite(r) && r > 0.0) {
                zeta[a] = 1.5 / (r * r);
                any_gaussian = 1;
            }
        }
        if (any_gaussian) rc = aim_wfn_set_nuclear_gaussian_exponents(seed, zeta);
    }
    /* nuclear attraction of the declared charge model, and the small-component partners of it (sigma.p V sigma.p) */
    if (rc == AIM_OK) rc = aim_md_int1e(seed, NULL, NULL, V);
    if (rc == AIM_OK) rc = aim_fci_eval_rkb_pVp(seed, seed, Vpvp, Mso);
    /* No canonical Kramers pairing of the span: the doublet of the ground state is formed from the root itself (its
     * time-reversed partner, applied to the amplitudes in aim_fci_write_state_wfx). At physical c the 2 m c^2 scale of
     * the Dirac matrix limits the orthogonality of a pairing built from a rounded matrix to about 1e-8, which the
     * pairing's own certificate refuses; the plain eigensystem is orthonormal to rounding. */
    if (rc == AIM_OK)
        rc = aim_fci_solve_4c_species(nao, n_mo_e, X_e, T_ao, V, Vpvp, Mso, 1.0, c_au, is_nr, 0, 1e-8, &sp);
    if (rc == AIM_ERR_PRECISION || rc == AIM_ERR_CONVERGE)
        aim_error_detail_set("the no-pair Dirac eigenproblem at c = %g au lost its residual/orthogonality certificate (1e-8) "
                             "to the rounding of its 2 m c^2 = %.3g Ha rest-energy blocks: the route is validated for "
                             "c <= 1000 au, and c >= 1e7 selects the nonrelativistic limit", c_au, 2.0 * c_au * c_au);
    if (rc == AIM_OK) rc = aim_fci_rkb_basis_init(seed, 0, nao, X_e, &sp, &basis);
    const int32_t n2c = sp.n2c;
    size_t mm = 0u;
    if (rc == AIM_OK) {
        if (n2c < 2 || (size_t)n2c > SIZE_MAX / (size_t)n2c / sizeof(double)) rc = AIM_ERR_RANGE;
        else mm = (size_t)n2c * (size_t)n2c;
    }
    int32_t nr_rep = (cfg->n_roots > 0 && cfg->n_roots <= AIM_FCI_MAX_ROOTS) ? cfg->n_roots : 1;
    /* a Kramers doublet is solved and gauge-fixed whole: an even number of roots, of which nr_rep are reported */
    int32_t nr = is_nr ? nr_rep : ((nr_rep + 1) & ~1);
    if (nr > n2c) nr = n2c;
    if (nr_rep > nr) nr_rep = nr;
    if (rc == AIM_OK) {
        er = (double *)calloc(mm, sizeof(double));
        ei = (double *)calloc(mm, sizeof(double));
        hr = (double *)calloc(mm, sizeof(double));
        hi = (double *)calloc(mm, sizeof(double));
        energy = (double *)calloc((size_t)nr, sizeof(double));
        cr = (double *)calloc((size_t)nr * (size_t)n2c, sizeof(double));
        ci = (double *)calloc((size_t)nr * (size_t)n2c, sizeof(double));
        if (!er || !ei || !hr || !hi || !energy || !cr || !ci) rc = AIM_ERR_NOMEM;
    }
    if (rc == AIM_OK) rc = aim_fci_rkb_electric(seed, &basis, cfg->gauge_origin_bohr, cfg->e_field_au, -1.0, er, ei);
    if (rc == AIM_OK) {
        for (int32_t i = 0; i < n2c; ++i)
            for (int32_t j = 0; j < n2c; ++j) {
                const size_t ij = (size_t)i * (size_t)n2c + (size_t)j;
                hr[ij] = er[ij] + (i == j ? sp.evals[i] : 0.0);
                hi[ij] = ei[ij];
            }
        rc = aim_fci_low_roots(n2c, nr, hr, hi, energy, cr, ci);
    }
    if (rc == AIM_OK && !is_nr && nr >= 2) {
        const double f2 = cfg->e_field_au[0] * cfg->e_field_au[0] + cfg->e_field_au[1] * cfg->e_field_au[1] +
                          cfg->e_field_au[2] * cfg->e_field_au[2];
        double axis[3] = {0.0, 0.0, 1.0};
        if (f2 > 0.0) {
            const double inv = 1.0 / sqrt(f2);
            for (int d = 0; d < 3; ++d) axis[d] = cfg->e_field_au[d] * inv;
        }
        rc = aim_fci_clamped_spin_gauge(seed, &basis, n2c, nr, energy, axis, cr, ci);
    }
    if (rc == AIM_OK) rc = aim_fci_alloc_roots(out, nr_rep);
    if (rc == AIM_OK) {
        out->n_det = n2c;
        out->n_quantum_nuclei = 0;
        out->nuclear_repulsion_ha = V_nn;
        out->rel_energy_shift_ha = NAN;
        for (int i = 0; i < 9; ++i) out->alpha_sos_au[i] = NAN;
        for (int i = 0; i < 3; ++i) out->transition_dipole_01_au[i] = NAN;
        out->nmr_sigma_iso_ppm[0] = out->nmr_sigma_iso_ppm[1] = NAN;
        out->nmr_sigma_dia_ppm[0] = out->nmr_sigma_dia_ppm[1] = NAN;
        for (int32_t r = 0; r < nr_rep; ++r) out->energies_ha[r] = energy[r] + E_core;
    }
    for (int32_t r = 0; rc == AIM_OK && r < nr_rep; ++r) {
        double kin = 0.0, small = 0.0;
        aim_wfn *w = NULL;
        rc = aim_fci_species_density(seed, &basis, &sp, n2c, 1, n2c, cr + (size_t)r * (size_t)n2c,
                                     ci + (size_t)r * (size_t)n2c, &w, &kin, &small);
        if (rc != AIM_OK) break;
        /* the density of a finite-c calculation is a state of that speed of light and of that nuclear charge model */
        if (!is_nr) w->c_light = c_au;
        if (any_gaussian) rc = aim_wfn_set_nuclear_gaussian_exponents(w, zeta);
        out->root_wfn[r] = w;
        if (rc != AIM_OK) break;
        if (r == 0) {
            out->electronic_kinetic_ha = kin;
            out->small_comp_elec = small;
            out->nuclear_kinetic_ha = 0.0;
            out->small_comp_nuc = 0.0;
            out->cusp_slope_ratio = aim_fci_measure_cusp_ratio(w, xyz, Z[0]);
            const size_t ww = (size_t)w->nao * (size_t)w->nao;
            double *mom = (double *)calloc(3u * ww, sizeof(double));
            rc = mom ? aim_md_int1e_multipole(w, cfg->gauge_origin_bohr, 1, mom, NULL) : AIM_ERR_NOMEM;
            if (rc == AIM_OK)
                for (int d = 0; d < 3; ++d) {
                    double s = 0.0;
                    for (size_t ij = 0; ij < ww; ++ij) s += mom[(size_t)d * ww + ij] * w->dm1_ao[ij];
                    out->dipole_au[d] = -s + d_nuc[d];
                }
            free(mom);
        }
    }
    /* What aim_fci_write_state_wfx needs: the amplitudes of each root on the raw primitives. The nonrelativistic limit
     * has no small component, so nothing is kept for it. */
    if (rc == AIM_OK && !is_nr) {
        state = (aim_fci_state4c *)calloc(1u, sizeof(*state));
        if (!state) rc = AIM_ERR_NOMEM;
    }
    if (rc == AIM_OK && state) {
        const size_t nraw = (size_t)basis.nraw;
        state->n_atoms = n_atoms;
        state->n_raw = basis.nraw;
        state->n_roots = nr_rep;
        state->c_au = c_au;
        state->net_charge = out->net_charge_au;
        memcpy(state->e_field, cfg->e_field_au, sizeof(state->e_field));
        memcpy(state->gauge_origin, cfg->gauge_origin_bohr, sizeof(state->gauge_origin));
        state->gaussian_nuclei = any_gaussian;
        state->atomic_Z = (double *)malloc((size_t)n_atoms * sizeof(double));
        state->atom_xyz = (double *)malloc(3u * (size_t)n_atoms * sizeof(double));
        state->nuclear_zeta = (double *)malloc((size_t)n_atoms * sizeof(double));
        state->terms = (aim_prim_term *)malloc(nraw * sizeof(aim_prim_term));
        state->psi_re = (double *)calloc((size_t)nr_rep * nraw * 4u, sizeof(double));
        state->psi_im = (double *)calloc((size_t)nr_rep * nraw * 4u, sizeof(double));
        state->energy_ha = (double *)malloc((size_t)nr_rep * sizeof(double));
        if (!state->atomic_Z || !state->atom_xyz || !state->nuclear_zeta || !state->terms || !state->psi_re ||
            !state->psi_im || !state->energy_ha) {
            rc = AIM_ERR_NOMEM;
        } else {
            memcpy(state->atomic_Z, Z, (size_t)n_atoms * sizeof(double));
            memcpy(state->atom_xyz, xyz, 3u * (size_t)n_atoms * sizeof(double));
            memcpy(state->nuclear_zeta, zeta, (size_t)n_atoms * sizeof(double));
            memcpy(state->terms, basis.terms, nraw * sizeof(aim_prim_term));
            for (int32_t r = 0; r < nr_rep; ++r) {
                state->energy_ha[r] = out->energies_ha[r];
                const double *vr = cr + (size_t)r * (size_t)n2c, *vi = ci + (size_t)r * (size_t)n2c;
                for (size_t t = 0; t < nraw; ++t)
                    for (int q = 0; q < 4; ++q) {
                        double sr = 0.0, si = 0.0;
                        const size_t base = (t * 4u + (size_t)q) * (size_t)n2c;
                        for (int32_t a = 0; a < n2c; ++a) {
                            const double br = basis.re[base + (size_t)a], bi = basis.im[base + (size_t)a];
                            sr += vr[a] * br - vi[a] * bi;
                            si += vr[a] * bi + vi[a] * br;
                        }
                        state->psi_re[((size_t)r * nraw + t) * 4u + (size_t)q] = sr;
                        state->psi_im[((size_t)r * nraw + t) * 4u + (size_t)q] = si;
                    }
            }
        }
    }
    free(zeta); free(V); free(Vpvp); free(Mso);
    free(er); free(ei); free(hr); free(hi); free(energy); free(cr); free(ci);
    aim_fci_rkb_basis_free(&basis);
    aim_fci_4c_spinors_free(&sp);
    if (rc != AIM_OK) {
        aim_fci_state4c_free(state);
        return rc;
    }
    out->state_4c = state;
    /* finite c minus the matched nonrelativistic ground energy of the same geometry, basis and field (a point
     * nucleus on the nonrelativistic side; the finite nuclear size of the finite-c side, if any, is inside the shift) */
    if (is_nr) {
        out->rel_energy_shift_ha = 0.0;
    } else {
        aim_fci_config reference = *cfg;
        reference.enable_relativistic = AIM_FCI_REL_NONE;
        reference.finite_nucleus = 0;
        reference.n_roots = 1;
        aim_fci_result nr_result;
        memset(&nr_result, 0, sizeof(nr_result));
        const int32_t rc_ref = aim_run_fci(ctx, n_atoms, Z, masses, xyz, &reference, &nr_result);
        if (rc_ref == AIM_OK) out->rel_energy_shift_ha = out->energies_ha[0] - nr_result.energies_ha[0];
        aim_fci_result_free(&nr_result);
    }
    return AIM_OK;
}

/* Number of primitives of one Dirac-component class (large: 0, small: 1) that carry any amplitude, and their indices. */
static int32_t aim_fci_state4c_class(const aim_fci_state4c *s, int32_t root, int small, int32_t *index_out)
{
    int32_t n = 0;
    for (int32_t t = 0; t < s->n_raw; ++t) {
        int nonzero = 0;
        for (int q = 2 * small; q < 2 * small + 2; ++q) {
            const size_t k = ((size_t)root * (size_t)s->n_raw + (size_t)t) * 4u + (size_t)q;
            if (s->psi_re[k] != 0.0 || s->psi_im[k] != 0.0) nonzero = 1;
        }
        if (nonzero) index_out[n++] = t;
    }
    return n;
}

int32_t aim_fci_write_state_wfx(const aim_fci_result *res, int32_t root, const char *path)
{
    if (!res || !path || !*path) return AIM_ERR_ARG;
    const aim_fci_state4c *s = res->state_4c;
    if (!s) {
        aim_error_detail_set("this run kept no four-component spinor state: only a clamped one-electron Dirac run at a "
                             "finite speed of light (enable_relativistic, no quantum nuclei, c < 1e7) has one");
        return AIM_ERR_UNSUPPORTED;
    }
    if (root < 0 || root >= s->n_roots) return AIM_ERR_ARG;
    int32_t *large = (int32_t *)malloc((size_t)s->n_raw * sizeof(int32_t));
    int32_t *small = (int32_t *)malloc((size_t)s->n_raw * sizeof(int32_t));
    if (!large || !small) { free(large); free(small); return AIM_ERR_NOMEM; }
    const int32_t n_l = aim_fci_state4c_class(s, root, 0, large);
    const int32_t n_s = aim_fci_state4c_class(s, root, 1, small);
    int32_t rc = (n_l > 0 && n_s > 0) ? AIM_OK : AIM_ERR_UNSUPPORTED;
    int32_t *center = (int32_t *)malloc((size_t)s->n_raw * sizeof(int32_t));
    int32_t *ktype = (int32_t *)malloc((size_t)s->n_raw * sizeof(int32_t));
    if (!center || !ktype) rc = AIM_ERR_NOMEM;
    for (int32_t t = 0; rc == AIM_OK && t < s->n_raw; ++t) {
        const aim_prim_term *term = &s->terms[t];
        center[t] = 0;
        for (int32_t a = 0; a < s->n_atoms; ++a)
            if (term->center[0] == s->atom_xyz[3 * a] && term->center[1] == s->atom_xyz[3 * a + 1] &&
                term->center[2] == s->atom_xyz[3 * a + 2]) {
                center[t] = a + 1;
                break;
            }
        ktype[t] = aim_lxyz_to_keith_type(term->exp_xyz[0], term->exp_xyz[1], term->exp_xyz[2]);
        if (center[t] < 1 || ktype[t] < 1) rc = AIM_ERR_UNSUPPORTED;
    }
    FILE *fp = (rc == AIM_OK) ? fopen(path, "wb") : NULL;
    if (rc == AIM_OK && !fp) rc = AIM_ERR_IO;
    if (rc == AIM_OK) {
        fprintf(fp, "<Title>\n AIM clamped-nuclei one-electron Dirac state (no-pair RKB span), root %d, c = %.12g au\n</Title>\n"
                    "<Keywords>\n GTO\n</Keywords>\n"
                    "<Number of Nuclei>\n %d\n</Number of Nuclei>\n"
                    "<Number of Primitives>\n %d\n</Number of Primitives>\n"
                    "<Number of Electrons>\n 1\n</Number of Electrons>\n"
                    "<Net Charge>\n %.1f\n</Net Charge>\n", (int)root, s->c_au, (int)s->n_atoms, (int)n_l, s->net_charge);
        fputs("<Nuclear Names>\n", fp);
        for (int32_t a = 0; a < s->n_atoms; ++a)
            fprintf(fp, " %s%d", aim_element_symbol((int32_t)lround(s->atomic_Z[a])), (int)(a + 1));
        fputs("\n</Nuclear Names>\n<Atomic Numbers>\n", fp);
        for (int32_t a = 0; a < s->n_atoms; ++a) fprintf(fp, " %d", (int)lround(s->atomic_Z[a]));
        fputs("\n</Atomic Numbers>\n<Nuclear Charges>\n", fp);
        for (int32_t a = 0; a < s->n_atoms; ++a) fprintf(fp, " %.17g", s->atomic_Z[a]);
        fputs("\n</Nuclear Charges>\n<Nuclear Cartesian Coordinates>\n", fp);
        for (int32_t a = 0; a < s->n_atoms; ++a)
            fprintf(fp, " %.17e %.17e %.17e\n", s->atom_xyz[3 * a], s->atom_xyz[3 * a + 1], s->atom_xyz[3 * a + 2]);
        fputs("</Nuclear Cartesian Coordinates>\n<Primitive Centers>\n", fp);
        for (int32_t i = 0; i < n_l; ++i) fprintf(fp, " %d", (int)center[large[i]]);
        fputs("\n</Primitive Centers>\n<Primitive Types>\n", fp);
        for (int32_t i = 0; i < n_l; ++i) fprintf(fp, " %d", (int)ktype[large[i]]);
        fputs("\n</Primitive Types>\n<Primitive Exponents>\n", fp);
        for (int32_t i = 0; i < n_l; ++i) fprintf(fp, " %.17e", s->terms[large[i]].alpha);
        fputs("\n</Primitive Exponents>\n", fp);
        fprintf(fp, "<Relativistic 4c and X2C Spinor Blocks>\n"
                    "<Relativistic Hamiltonian>\n 4C-DC\n</Relativistic Hamiltonian>\n"
                    "<Speed of Light au>\n %.17g\n</Speed of Light au>\n", s->c_au);
        if (s->gaussian_nuclei) {
            fputs("<Nuclear Charge Distribution>\n GAUSSIAN\n</Nuclear Charge Distribution>\n"
                  "<Nuclear Gaussian Exponents>\n", fp);
            for (int32_t a = 0; a < s->n_atoms; ++a) fprintf(fp, " %.17e", s->nuclear_zeta[a]);
            fputs("\n</Nuclear Gaussian Exponents>\n", fp);
        } else {
            fputs("<Nuclear Charge Distribution>\n POINT\n</Nuclear Charge Distribution>\n", fp);
        }
        fprintf(fp, "<Kramers Symmetry Mode>\n KR\n</Kramers Symmetry Mode>\n"
                    "<Small Component Primitive Count>\n %d\n</Small Component Primitive Count>\n"
                    "<Small Component Primitive Centers>\n", (int)n_s);
        for (int32_t i = 0; i < n_s; ++i) fprintf(fp, " %d", (int)center[small[i]]);
        fputs("\n</Small Component Primitive Centers>\n<Small Component Primitive Types>\n", fp);
        for (int32_t i = 0; i < n_s; ++i) fprintf(fp, " %d", (int)ktype[small[i]]);
        fputs("\n</Small Component Primitive Types>\n<Small Component Primitive Exponents>\n", fp);
        for (int32_t i = 0; i < n_s; ++i) fprintf(fp, " %.17e", s->terms[small[i]].alpha);
        fputs("\n</Small Component Primitive Exponents>\n"
              "<Kramers Spinor Count>\n 2\n</Kramers Spinor Count>\n"
              "<Kramers Pair Spinor Count>\n 1\n</Kramers Pair Spinor Count>\n"
              "<Quaternion Kramers Spinor Basis>\n", fp);
        /* Spinor 1 is the root; spinor 2 is its time-reversed partner, (alpha, beta) -> (-conj beta, conj alpha), which is
         * orthogonal to it and has its J^0 (a Kramers pair has pointwise zero overlap density). */
        for (int pair = 0; pair < 2; ++pair) {
            fprintf(fp, "<Spinor Number>\n %d\n</Spinor Number>\n", pair + 1);
            for (int cls = 0; cls < 2; ++cls) {
                const int32_t n = cls ? n_s : n_l;
                const int32_t *list = cls ? small : large;
                fputs(cls ? "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n" : "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n", fp);
                for (int32_t i = 0; i < n; ++i) {
                    const size_t k = ((size_t)root * (size_t)s->n_raw + (size_t)list[i]) * 4u + (size_t)(2 * cls);
                    const double ar = s->psi_re[k], ai = s->psi_im[k], br = s->psi_re[k + 1], bi = s->psi_im[k + 1];
                    if (pair == 0) fprintf(fp, " %.17e %.17e %.17e %.17e\n", ar, ai, br, bi);
                    else fprintf(fp, " %.17e %.17e %.17e %.17e\n", -br, bi, ar, -ai);
                }
                fputs(cls ? "</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n" : "</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n", fp);
            }
        }
        fputs("</Quaternion Kramers Spinor Basis>\n"
              "<Kramers State Specific Spinor 1-RDMs>\n<KRDM Block>\n 1 CI_UNRELAXED 2\n"
              "<Real Part>\n 1.0 0.0 0.0 0.0\n</Real Part>\n<Imag Part>\n 0.0 0.0 0.0 0.0\n</Imag Part>\n</KRDM Block>\n"
              "</Kramers State Specific Spinor 1-RDMs>\n</Relativistic 4c and X2C Spinor Blocks>\n", fp);
        fprintf(fp, "<Energy = T + Vne + Vee + Vnn>\n %.17e\n</Energy = T + Vne + Vee + Vnn>\n", s->energy_ha[root]);
        if (s->e_field[0] != 0.0 || s->e_field[1] != 0.0 || s->e_field[2] != 0.0)
            fprintf(fp, "<External Electromagnetic Fields>\n %.16e %.16e %.16e\n %.16e %.16e %.16e\n"
                        "</External Electromagnetic Fields>\n<Field Gauge Origin>\n %.16e %.16e %.16e\n</Field Gauge Origin>\n",
                    s->e_field[0], s->e_field[1], s->e_field[2], 0.0, 0.0, 0.0,
                    s->gauge_origin[0], s->gauge_origin[1], s->gauge_origin[2]);
        fputs("<End of WFX File>\n", fp);
        const int bad = ferror(fp);
        if (fclose(fp) != 0 || bad) rc = AIM_ERR_IO;
    }
    free(large); free(small); free(center); free(ktype);
    return rc;
}

static int32_t aim_run_qrel_neo_fci_internal(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *Z,
    const double *masses,
    const double *xyz,
    const aim_fci_config *cfg,
    const aim_wfn *e_seed,
    const aim_fci_shell_list *e_sl,
    const double *X_e,
    int32_t n_mo_e,
    const double *d_mo_e,
    aim_fci_result *out)
{
    if (!e_sl || e_sl->n_sh <= 0) return AIM_ERR_UNSUPPORTED;

    if (n_atoms > 16) return AIM_ERR_RANGE;
    if (cfg->enable_relativistic != AIM_FCI_REL_RKB_LL &&
        cfg->enable_relativistic != AIM_FCI_REL_DIRAC_COULOMB_GAUNT &&
        cfg->enable_relativistic != AIM_FCI_REL_DIRAC_COULOMB_BREIT) return AIM_ERR_ARG;
    int32_t q_atoms[AIM_FCI_MAX_QUANTUM] = {-1, -1, -1, -1}, nq_nuc = 0;
    double m_arr[16];
    double m_nuc_tot = 0.0;
    const int32_t max_quantum = cfg->enable_relativistic != AIM_FCI_REL_RKB_LL ? AIM_FCI_MAX_QUANTUM : 2;
    for (int32_t a = 0; a < n_atoms; ++a) {
        m_arr[a] = (masses && isfinite(masses[a]) && masses[a] > 0.0)
                 ? masses[a] : (Z[a] == 1.0 ? AIM_M_PROTON_AU : NAN);
        if (!cfg->clamped_bo && !isfinite(m_arr[a])) return AIM_ERR_ARG;
        m_nuc_tot += m_arr[a];
        if (Z[a] == 1.0) {
            if (nq_nuc == max_quantum) {
                aim_error_detail_set("the relativistic NEO-FCI carries at most %d quantum nuclei on this route "
                                     "(%d for the Dirac-Coulomb-Gaunt spinor route, 2 for the large-component comparator)",
                                     (int)max_quantum, (int)AIM_FCI_MAX_QUANTUM);
                return AIM_ERR_UNSUPPORTED;
            }
            q_atoms[nq_nuc++] = a;
        }
    }
    if (nq_nuc == 0) return AIM_ERR_UNSUPPORTED;
    /* Finite magnetic fields require a magnetically balanced positive-energy basis. */
    if (cfg->b_field_au[0] != 0 || cfg->b_field_au[1] != 0 || cfg->b_field_au[2] != 0)
        return AIM_ERR_UNSUPPORTED;

    int is_nr = (isinf(cfg->c_au) || cfg->c_au >= 1e7) ? 1 : 0;
    int full = cfg->enable_relativistic != AIM_FCI_REL_RKB_LL;
    if (!is_nr && !full && (cfg->e_field_au[0] != 0 || cfg->e_field_au[1] != 0 || cfg->e_field_au[2] != 0))
        return AIM_ERR_UNSUPPORTED;
    if (full && nq_nuc != n_atoms) return AIM_ERR_UNSUPPORTED;
    double c_au = is_nr ? 1e9 : ((cfg->c_au > 0.0) ? cfg->c_au : AIM_C_AU);
    int use_fns = (!is_nr && cfg->finite_nucleus != 0) ? 1 : 0;
    if (use_fns)
        for (int iq = 0; iq < nq_nuc; ++iq)
            if (!isfinite(aim_fci_hydrogen_radius(m_arr[q_atoms[iq]]))) return AIM_ERR_UNSUPPORTED;


    const char *nb_name = (cfg->neo_basis_name && *cfg->neo_basis_name) ? cfg->neo_basis_name : "prot-sp";
    int32_t nao_e = e_seed->nao;

    aim_fci_shell_list comb;
    if (!aim_fci_sl_init(&comb, e_sl->n_sh + 32, e_sl->ip + 32)) return AIM_ERR_NOMEM;
    for (int32_t s = 0, off = 0; s < e_sl->n_sh; ++s) {
        int32_t np = e_sl->sh_n[s];
        aim_fci_sl_add(&comb, e_sl->sh_a[s], e_sl->sh_l[s], np, e_sl->exps + off, e_sl->cfs + off);
        off += np;
    }
    int32_t q_nao_off[AIM_FCI_MAX_QUANTUM] = {0}, q_nao[AIM_FCI_MAX_QUANTUM] = {0};
    for (int32_t iq = 0; iq < nq_nuc; ++iq) {
        q_nao_off[iq] = comb.nao;
        int32_t start_nao = comb.nao;
        aim_fci_add_neo_shells(&comb, q_atoms[iq], nb_name, m_arr[q_atoms[iq]]);
        q_nao[iq] = comb.nao - start_nao;
    }

    if (comb.status != AIM_OK) {
        int32_t failure = comb.status;
        aim_fci_sl_free(&comb);
        return failure;
    }
    int32_t tot_nao = comb.nao;
    if (!full) {
        int32_t workspace_rc = aim_fci_dense_eri_workspace_check(tot_nao, 0);
        if (workspace_rc != AIM_OK) {
            aim_fci_sl_free(&comb);
            return workspace_rc;
        }
    }
    double *seed_coef = calloc((size_t)tot_nao, sizeof(double));
    if (!seed_coef) {
        aim_fci_sl_free(&comb);
        return AIM_ERR_NOMEM;
    }
    seed_coef[0] = 1.0;
    double seed_occ = 1.0;
    aim_wfn *comb_w = aim_wfn_create_gto(
        n_atoms, Z, xyz, comb.n_sh, comb.sh_a, comb.sh_l, comb.sh_n, comb.exps, comb.cfs,
        0, 1, 1, &seed_occ, seed_coef);
    free(seed_coef);
    aim_fci_sl_free(&comb);
    if (!comb_w) return AIM_ERR_NOMEM;

    size_t t2 = (size_t)tot_nao * (size_t)tot_nao;
    if (t2 > SIZE_MAX / sizeof(double) / t2) {
        aim_wfn_destroy(comb_w);
        return AIM_ERR_RANGE;
    }
    size_t t4 = t2 * t2;
    double *S_comb = (double *)calloc(t2, sizeof(double));
    double *T_comb = (double *)calloc(t2, sizeof(double));
    double *D3_c = (double *)calloc(3u * t2, sizeof(double));
    aim_ints *ints = full ? NULL : aim_ints_create(comb_w);
    double *eri_c = full ? NULL : calloc(t4, sizeof(double));
    if (!S_comb || !T_comb || !D3_c || (!full && (!ints || !eri_c))) {
        free(S_comb); free(T_comb); free(D3_c); free(eri_c);
        aim_ints_destroy(ints); aim_wfn_destroy(comb_w);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = aim_md_int1e(comb_w, S_comb, T_comb, NULL);
    if (rc == AIM_OK) rc = aim_md_int1e_multipole(comb_w, cfg->gauge_origin_bohr, 1, D3_c, NULL);
    if (rc == AIM_OK && !full) rc = aim_ints_eri_dense(ctx, ints, AIM_INTS_TAU_DEFAULT, eri_c, NULL);
    aim_ints_destroy(ints);

    /* Exact RKB V_pVp integrals for electron basis against quantum nuclei and classical nuclei */
    double *V_e_ref = (double *)calloc((size_t)nao_e * (size_t)nao_e, sizeof(double));
    double *V_pvp_tot = (double *)calloc((size_t)nao_e * (size_t)nao_e, sizeof(double));
    double *M_so_tot = (double *)calloc(3u * (size_t)nao_e * (size_t)nao_e, sizeof(double));
    double *V_cl_ao = (double *)calloc(t2, sizeof(double));
    double *Z_cl = (double *)calloc((size_t)n_atoms, sizeof(double));
    if (rc == AIM_OK && V_e_ref && V_pvp_tot && M_so_tot && V_cl_ao && Z_cl) {
        rc = aim_md_int1e(e_seed, NULL, NULL, V_e_ref);
        if (rc == AIM_OK) rc = aim_fci_eval_rkb_pVp(e_seed, e_seed, V_pvp_tot, M_so_tot);
        for (int32_t a = 0; a < n_atoms; ++a) {
            int is_q = 0;
            for (int32_t iq = 0; iq < nq_nuc; ++iq) if (a == q_atoms[iq]) is_q = 1;
            Z_cl[a] = is_q ? 0.0 : Z[a];
        }
        if (rc == AIM_OK && nq_nuc < n_atoms) {
            /* Evaluate all classical attraction integrals in a read-only basis view. */
            aim_wfn classical = *comb_w;
            classical.atomic_Z = Z_cl;
            rc = aim_md_int1e(&classical, NULL, NULL, V_cl_ao);
        }
    } else if (rc == AIM_OK) {
        rc = AIM_ERR_NOMEM;
    }

    if (rc != AIM_OK) {
        free(S_comb); free(T_comb); free(D3_c); free(eri_c);
        free(V_e_ref); free(V_pvp_tot); free(M_so_tot); free(V_cl_ao); free(Z_cl);
        aim_wfn_destroy(comb_w);
        return rc;
    }

    /* Classical nuclear repulsion + field */
    double M_tot = m_nuc_tot + 1.0, Q_tot = -1.0, V_nn_cl = 0.0, d_nuc_cl[3] = {0.0};
    for (int32_t a = 0; a < n_atoms; ++a) Q_tot += Z[a];
    for (int32_t a = 0; a < n_atoms; ++a) {
        if (Z_cl[a] == 0.0) continue;
        double ma = m_arr[a];
        double qa_eff = cfg->clamped_bo ? Z[a] : (Z[a] - (ma / M_tot) * Q_tot);
        double rx = xyz[3 * a + 0] - cfg->gauge_origin_bohr[0];
        double ry = xyz[3 * a + 1] - cfg->gauge_origin_bohr[1];
        double rz = xyz[3 * a + 2] - cfg->gauge_origin_bohr[2];
        d_nuc_cl[0] += qa_eff * rx; d_nuc_cl[1] += qa_eff * ry; d_nuc_cl[2] += qa_eff * rz;
        V_nn_cl -= qa_eff * (cfg->e_field_au[0] * rx + cfg->e_field_au[1] * ry + cfg->e_field_au[2] * rz);
        for (int32_t b = a + 1; b < n_atoms; ++b) {
            if (Z_cl[b] == 0.0) continue;
            double dx = xyz[3 * a] - xyz[3 * b], dy = xyz[3 * a + 1] - xyz[3 * b + 1], dz = xyz[3 * a + 2] - xyz[3 * b + 2];
            V_nn_cl += Z_cl[a] * Z_cl[b] / sqrt(dx * dx + dy * dy + dz * dz);
        }
    }

    double qe_eff = cfg->clamped_bo ? -1.0 : (-1.0 - Q_tot / M_tot);


    /* Extract subblocks for electrons and quantum nuclei + solve 1-body 4c RKB Dirac equations */
    size_t nae2 = (size_t)nao_e * (size_t)nao_e;
    double *Te_ao = (double *)calloc(nae2, sizeof(double));
    double *Ve_ao = (double *)calloc(nae2, sizeof(double));
    if (!Te_ao || !Ve_ao) {
        free(Te_ao); free(Ve_ao);
        free(S_comb); free(T_comb); free(D3_c); free(eri_c);
        free(V_e_ref); free(V_pvp_tot); free(M_so_tot); free(V_cl_ao); free(Z_cl);
        aim_wfn_destroy(comb_w);
        return AIM_ERR_NOMEM;
    }
    for (int32_t i = 0; i < nao_e; ++i) {
        for (int32_t j = 0; j < nao_e; ++j) {
            size_t ij = (size_t)i * (size_t)nao_e + (size_t)j;
            size_t gi = (size_t)i * (size_t)tot_nao + (size_t)j;
            Te_ao[ij] = T_comb[gi];
            Ve_ao[ij] = V_e_ref[ij] - (full ? 0.0 : qe_eff) * (cfg->e_field_au[0] * D3_c[0 * t2 + gi] +
                                                cfg->e_field_au[1] * D3_c[1 * t2 + gi] +
                                                cfg->e_field_au[2] * D3_c[2 * t2 + gi]);
        }
    }

    aim_fci_4c_spinors sp_e;
    rc = aim_fci_solve_4c_species(
        nao_e, n_mo_e, X_e, Te_ao, Ve_ao, V_pvp_tot, M_so_tot, 1.0, c_au, is_nr, 0, 1e-8, &sp_e);
    free(Te_ao); free(Ve_ao);

    double *X_q[AIM_FCI_MAX_QUANTUM] = {NULL}, *d_q[AIM_FCI_MAX_QUANTUM] = {NULL};
    int32_t k_q[AIM_FCI_MAX_QUANTUM] = {0};
    aim_fci_4c_spinors sp_q[AIM_FCI_MAX_QUANTUM];
    memset(sp_q, 0, sizeof(sp_q));

    for (int32_t iq = 0; iq < nq_nuc && rc == AIM_OK; ++iq) {
        int32_t na = q_nao[iq], off = q_nao_off[iq];
        size_t nqa2 = (size_t)na * (size_t)na;
        double *Sq = (double *)calloc(nqa2, sizeof(double));
        double *Tq_sub = (double *)calloc(nqa2, sizeof(double));
        double *Vq_sub = (double *)calloc(nqa2, sizeof(double));
        double *ev = (double *)calloc((size_t)na, sizeof(double));
        double *U  = (double *)calloc(nqa2, sizeof(double));
        X_q[iq] = (double *)calloc(nqa2, sizeof(double));
        d_q[iq] = (double *)calloc(3u * nqa2, sizeof(double));
        if (!Sq || !Tq_sub || !Vq_sub || !ev || !U || !X_q[iq] || !d_q[iq]) {
            free(Sq); free(Tq_sub); free(Vq_sub); free(ev); free(U);
            rc = AIM_ERR_NOMEM;
            break;
        }
        double mq = m_arr[q_atoms[iq]];
        double qs_eff = cfg->clamped_bo ? Z[q_atoms[iq]] : (Z[q_atoms[iq]] - (mq / M_tot) * Q_tot);
        for (int32_t i = 0; i < na; ++i) {
            for (int32_t j = 0; j < na; ++j) {
                size_t ij = (size_t)i * (size_t)na + (size_t)j;
                size_t gi = (size_t)(off + i) * (size_t)tot_nao + (size_t)(off + j);
                Sq[ij] = S_comb[gi];
                Tq_sub[ij] = T_comb[gi] / mq;
                Vq_sub[ij] = -Z[q_atoms[iq]] * V_cl_ao[gi] - (full ? 0.0 : qs_eff) * (cfg->e_field_au[0] * D3_c[0 * t2 + gi] +
                                        cfg->e_field_au[1] * D3_c[1 * t2 + gi] +
                                        cfg->e_field_au[2] * D3_c[2 * t2 + gi]);
            }
        }
        rc = aim_dsyev(na, Sq, ev, U);
        if (rc != AIM_OK || !(ev[na - 1] > 0.0)) {
            if (rc == AIM_OK) rc = AIM_ERR_CONVERGE;
            free(Sq); free(Tq_sub); free(Vq_sub); free(ev); free(U);
            break;
        }
        double smax = ev[na - 1];
        int32_t kcnt = 0;
        for (int32_t k = 0; k < na; ++k) if (ev[k] > 1e-8 * smax) ++kcnt;
        k_q[iq] = kcnt;
        for (int32_t k = 0, c = 0; k < na; ++k) {
            if (ev[k] <= 1e-8 * smax) continue;
            double inv = 1.0 / sqrt(ev[k]);
            for (int32_t i = 0; i < na; ++i) X_q[iq][(size_t)i * (size_t)kcnt + (size_t)c] = U[(size_t)i * (size_t)na + (size_t)k] * inv;
            ++c;
        }
        for (int32_t a = 0; a < kcnt; ++a) {
            for (int32_t b = 0; b < kcnt; ++b) {
                double dxs = 0.0, dys = 0.0, dzs = 0.0;
                for (int32_t i = 0; i < na; ++i) {
                    for (int32_t j = 0; j < na; ++j) {
                        double fac = X_q[iq][(size_t)i * (size_t)kcnt + (size_t)a] * X_q[iq][(size_t)j * (size_t)kcnt + (size_t)b];
                        size_t gi = (size_t)(off + i) * (size_t)tot_nao + (size_t)(off + j);
                        dxs += fac * qs_eff * D3_c[0 * t2 + gi];
                        dys += fac * qs_eff * D3_c[1 * t2 + gi];
                        dzs += fac * qs_eff * D3_c[2 * t2 + gi];
                    }
                }
                d_q[iq][0 * kcnt * kcnt + (size_t)a * (size_t)kcnt + (size_t)b] = dxs;
                d_q[iq][1 * kcnt * kcnt + (size_t)a * (size_t)kcnt + (size_t)b] = dys;
                d_q[iq][2 * kcnt * kcnt + (size_t)a * (size_t)kcnt + (size_t)b] = dzs;
            }
        }
        rc = aim_fci_solve_4c_species(
            na, kcnt, X_q[iq], Tq_sub, Vq_sub, NULL, NULL, mq, c_au, is_nr, 0, 1e-8, &sp_q[iq]);
        free(Sq); free(Tq_sub); free(Vq_sub); free(ev); free(U);
    }

    if (full) {
        if (rc == AIM_OK) {
            int offset[AIM_FCI_MAX_QUANTUM + 1] = {0}, nao[AIM_FCI_MAX_QUANTUM + 1] = {0};
            const double *basis_x[AIM_FCI_MAX_QUANTUM + 1] = {X_e};
            aim_fci_4c_spinors *orbitals[AIM_FCI_MAX_QUANTUM + 1] = {&sp_e};
            double charges[AIM_FCI_MAX_QUANTUM + 1] = {-1.0}, masses3[AIM_FCI_MAX_QUANTUM + 1] = {1.0};
            nao[0] = nao_e;
            for (int32_t iq = 0; iq < nq_nuc; ++iq) {
                offset[iq + 1] = q_nao_off[iq];
                nao[iq + 1] = q_nao[iq];
                basis_x[iq + 1] = X_q[iq];
                orbitals[iq + 1] = &sp_q[iq];
                charges[iq + 1] = Z[q_atoms[iq]];
                masses3[iq + 1] = m_arr[q_atoms[iq]];
            }
            aim_fci_config active = *cfg;
            active.finite_nucleus = use_fns;
            rc = aim_fci_dirac_coulomb_gaunt(comb_w, nq_nuc + 1, offset, nao, basis_x, orbitals,
                                             charges, masses3, &active, c_au, out);
            if (rc == AIM_OK && is_nr) out->rel_energy_shift_ha = 0.0;
            if (rc == AIM_OK) {
                /* the exchange that the Hartree product of distinguishable sites leaves out is bounded by the overlap of
                 * the nuclear functions of different sites */
                double site_max = 0.0;
                for (int32_t iq = 0; iq < nq_nuc; ++iq)
                    for (int32_t jq = iq + 1; jq < nq_nuc; ++jq)
                        for (int32_t a = 0; a < q_nao[iq]; ++a)
                            for (int32_t b = 0; b < q_nao[jq]; ++b) {
                                const double sv = fabs(S_comb[(size_t)(q_nao_off[iq] + a) * (size_t)tot_nao + (size_t)(q_nao_off[jq] + b)]);
                                if (sv > site_max) site_max = sv;
                            }
                out->nuclear_site_overlap_max = site_max;
            }
        }
        goto species_cleanup;
    }

    int32_t k0 = k_q[0], k1 = (nq_nuc == 2) ? k_q[1] : 1;
    int32_t n2e = sp_e.n2c;
    size_t mee = (size_t)n_mo_e * (size_t)n_mo_e;
    size_t mq0 = (size_t)k0 * (size_t)k0;
    size_t mq1 = (size_t)k1 * (size_t)k1;

    /* Subtract reference quantum nuclear Coulomb (LL point attraction + RKB SS point attraction) from 1-body electron matrix */
    size_t m2e = (size_t)n2e * (size_t)n2e;
    double *he_re = (double *)calloc(m2e, sizeof(double));
    double *he_im = (double *)calloc(m2e, sizeof(double));
    double *V_qref_mo = (double *)calloc(mee, sizeof(double));
    double *V_e0 = (double *)calloc(mee * mq0, sizeof(double));
    double *V_e1 = (nq_nuc == 2) ? (double *)calloc(mee * mq1, sizeof(double)) : NULL;
    double *V_01 = (nq_nuc == 2) ? (double *)calloc(mq0 * mq1, sizeof(double)) : NULL;
    double *contact[2] = {NULL, NULL};
    if (use_fns) for (int iq = 0; iq < nq_nuc; ++iq) {
        contact[iq] = calloc(mee * (size_t)k_q[iq] * k_q[iq], sizeof(double));
    }
    double *tmp_ao = (double *)calloc(t2, sizeof(double));
    if (rc != AIM_OK || !he_re || !he_im || !V_qref_mo || !V_e0 ||
        (nq_nuc == 2 && (!V_e1 || !V_01)) || !tmp_ao || (use_fns && (!contact[0] || (nq_nuc == 2 && !contact[1])))) {
        free(he_re); free(he_im); free(V_qref_mo);
        free(V_e0); free(V_e1); free(V_01); free(tmp_ao); free(contact[0]); free(contact[1]);
        aim_fci_4c_spinors_free(&sp_e); for (int32_t iq_free = 0; iq_free < AIM_FCI_MAX_QUANTUM; ++iq_free) aim_fci_4c_spinors_free(&sp_q[iq_free]);
        free(S_comb); free(T_comb); free(D3_c); free(eri_c);
        free(V_e_ref); free(V_pvp_tot); free(M_so_tot); free(V_cl_ao); free(Z_cl);
        for (int iq = 0; iq < nq_nuc; ++iq) { free(X_q[iq]); free(d_q[iq]); }
        aim_wfn_destroy(comb_w);
        return (rc != AIM_OK) ? rc : AIM_ERR_NOMEM;
    }

    /* Replace the quantum nuclei's point attraction in the large-component
     * subspace by their Coulomb interaction with the electronic CI density.
     * The small-component reference potential is the mean-field approximation. */
    for (int32_t i = 0; i < nao_e; ++i)
        for (int32_t j = 0; j < nao_e; ++j)
            tmp_ao[(size_t)i * (size_t)nao_e + (size_t)j] =
                V_e_ref[(size_t)i * (size_t)nao_e + (size_t)j] - V_cl_ao[(size_t)i * (size_t)tot_nao + (size_t)j];
    rc = aim_dgemm(0, 0, nao_e, n_mo_e, nao_e, 1.0, tmp_ao, X_e, 0.0, V_pvp_tot);
    if (rc == AIM_OK) rc = aim_dgemm(1, 0, n_mo_e, n_mo_e, nao_e, 1.0, X_e, V_pvp_tot, 0.0, V_qref_mo);
    if (rc != AIM_OK) {
        free(he_re); free(he_im); free(V_qref_mo);
        free(V_e0); free(V_e1); free(V_01); free(tmp_ao); free(contact[0]); free(contact[1]);
        goto species_cleanup;
    }

    size_t spinor_panel_count = (size_t)n_mo_e * (size_t)n2e;
    if (spinor_panel_count > SIZE_MAX / sizeof(double)) {
        rc = AIM_ERR_RANGE;
        free(he_re); free(he_im); free(V_qref_mo);
        free(V_e0); free(V_e1); free(V_01); free(tmp_ao); free(contact[0]); free(contact[1]);
        goto species_cleanup;
    }
    double *u_re = (double *)malloc(spinor_panel_count * sizeof(double));
    double *u_im = (double *)malloc(spinor_panel_count * sizeof(double));
    double *v_re = (double *)malloc(spinor_panel_count * sizeof(double));
    double *v_im = (double *)malloc(spinor_panel_count * sizeof(double));
    if (!u_re || !u_im || !v_re || !v_im) {
        rc = AIM_ERR_NOMEM;
        free(u_re); free(u_im); free(v_re); free(v_im);
        free(he_re); free(he_im); free(V_qref_mo);
        free(V_e0); free(V_e1); free(V_01); free(tmp_ao); free(contact[0]); free(contact[1]);
        goto species_cleanup;
    }
    for (int spin = 0; spin < 2 && rc == AIM_OK; ++spin) {
        for (int32_t p = 0; p < n_mo_e; ++p)
            for (int32_t a = 0; a < n2e; ++a) {
                size_t src = (size_t)(2 * p + spin) * (size_t)n2e + (size_t)a;
                size_t dst = (size_t)p * (size_t)n2e + (size_t)a;
                u_re[dst] = sp_e.u_re[src];
                u_im[dst] = sp_e.u_im[src];
            }
        rc = aim_dgemm(0, 0, n_mo_e, n2e, n_mo_e, 1.0, V_qref_mo, u_re, 0.0, v_re);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_mo_e, n2e, n_mo_e, 1.0, V_qref_mo, u_im, 0.0, v_im);
        if (rc == AIM_OK)
            rc = aim_zgemm(2, 0, n2e, n2e, n_mo_e, 1.0, u_re, u_im, v_re, v_im,
                           (spin == 0) ? 0.0 : 1.0, he_re, he_im);
    }
    free(u_re); free(u_im); free(v_re); free(v_im);
    for (int32_t a = 0; a < n2e && rc == AIM_OK; ++a) {
        rc = aim_dscal(n2e, -1.0, he_re + (size_t)a * (size_t)n2e);
        if (rc == AIM_OK) rc = aim_dscal(n2e, -1.0, he_im + (size_t)a * (size_t)n2e);
    }
    if (rc == AIM_OK)
        for (int32_t a = 0; a < n2e; ++a) he_re[(size_t)a * (size_t)n2e + (size_t)a] += sp_e.evals[a];
    if (rc != AIM_OK) {
        free(he_re); free(he_im); free(V_qref_mo);
        free(V_e0); free(V_e1); free(V_01); free(tmp_ao); free(contact[0]); free(contact[1]);
        goto species_cleanup;
    }

    /* Keep the point Coulomb and finite-size contact operators separate:
     * only the former enters the isotropic diamagnetic expectation. */
    for (int iq = 0; iq < nq_nuc; ++iq) {
        double *point = iq == 0 ? V_e0 : V_e1;
        rc = aim_fci_pair_kernel(comb_w, eri_c, 0, nao_e, X_e, n_mo_e,
                                 q_nao_off[iq], q_nao[iq], X_q[iq], k_q[iq], tmp_ao, point);
        if (rc == AIM_OK && use_fns)
            rc = aim_fci_pair_kernel(comb_w, NULL, 0, nao_e, X_e, n_mo_e,
                                     q_nao_off[iq], q_nao[iq], X_q[iq], k_q[iq], tmp_ao, contact[iq]);
        if (rc != AIM_OK) break;
    }
    if (rc == AIM_OK && nq_nuc == 2)
        rc = aim_fci_pair_kernel(comb_w, eri_c, q_nao_off[0], q_nao[0], X_q[0], k0,
                                 q_nao_off[1], q_nao[1], X_q[1], k1, tmp_ao, V_01);
    if (rc != AIM_OK) {
        free(he_re); free(he_im); free(V_qref_mo);
        free(V_e0); free(V_e1); free(V_01); free(tmp_ao); free(contact[0]); free(contact[1]);
        goto species_cleanup;
    }

    /* Nuclear species pass Mso_ao == NULL so columns 0..k_q[iq]-1 are guaranteed spin-pure spatial eigenstates */
    if ((int64_t)n2e * k0 * k1 > 1600) {
        aim_error_detail_set("the dense large-component comparator (RKB-LL, nuclear spin frozen) holds at most 1600 determinants: %lld "
                             "electronic spinors x nuclear functions (%d x %d x %d) is more; use a smaller electronic or nuclear basis "
                             "(epr-iii with prot-sp-iso is 704) or the Dirac-Coulomb-Gaunt model, whose spaces above 1600 are iterated matrix-free",
                             (long long)n2e * k0 * k1, (int)n2e, (int)k0, (int)k1);
        free(he_re); free(he_im); free(V_qref_mo);
        free(V_e0); free(V_e1); free(V_01); free(tmp_ao); free(contact[0]); free(contact[1]);
        aim_fci_4c_spinors_free(&sp_e); for (int32_t iq_free = 0; iq_free < AIM_FCI_MAX_QUANTUM; ++iq_free) aim_fci_4c_spinors_free(&sp_q[iq_free]);
        free(S_comb); free(T_comb); free(D3_c); free(eri_c);
        free(V_e_ref); free(V_pvp_tot); free(M_so_tot); free(V_cl_ao); free(Z_cl);
        for (int iq = 0; iq < nq_nuc; ++iq) { free(X_q[iq]); free(d_q[iq]); }
        aim_wfn_destroy(comb_w);
        return AIM_ERR_RANGE;
    }

    int32_t dim = n2e * k0 * k1;
    /* Precompute 4c overlap density contractions rho^{(e)}_{ab,pq} and rho^{(q)}_{cd,ij} */
    double *rho_e_re = (double *)calloc(m2e * mee, sizeof(double));
    double *rho_e_im = (double *)calloc(m2e * mee, sizeof(double));
    double *rho_q_re[2] = {(double *)calloc(mq0 * mq0, sizeof(double)),
                           (nq_nuc == 2) ? (double *)calloc(mq1 * mq1, sizeof(double)) : NULL};
    double *H_re = (double *)calloc((size_t)dim * (size_t)dim, sizeof(double));
    double *H_im = (double *)calloc((size_t)dim * (size_t)dim, sizeof(double));
    double *ev   = (double *)calloc((size_t)dim, sizeof(double));
    double *U_re = (double *)calloc((size_t)dim * (size_t)dim, sizeof(double));
    double *U_im = (double *)calloc((size_t)dim * (size_t)dim, sizeof(double));
    if (!rho_e_re || !rho_e_im || !rho_q_re[0] || (nq_nuc == 2 && !rho_q_re[1]) ||
        !H_re || !H_im || !ev || !U_re || !U_im) {
        free(rho_e_re); free(rho_e_im); free(rho_q_re[0]); free(rho_q_re[1]);
        free(H_re); free(H_im); free(ev); free(U_re); free(U_im);
        free(he_re); free(he_im); free(V_qref_mo);
        free(V_e0); free(V_e1); free(V_01); free(tmp_ao); free(contact[0]); free(contact[1]);
        aim_fci_4c_spinors_free(&sp_e); for (int32_t iq_free = 0; iq_free < AIM_FCI_MAX_QUANTUM; ++iq_free) aim_fci_4c_spinors_free(&sp_q[iq_free]);
        free(S_comb); free(T_comb); free(D3_c); free(eri_c);
        free(V_e_ref); free(V_pvp_tot); free(M_so_tot); free(V_cl_ao); free(Z_cl);
        for (int iq = 0; iq < nq_nuc; ++iq) { free(X_q[iq]); free(d_q[iq]); }
        aim_wfn_destroy(comb_w);
        return AIM_ERR_NOMEM;
    }

    for (int32_t a = 0; a < n2e; ++a) {
        for (int32_t b = 0; b < n2e; ++b) {
            size_t ab = (size_t)a * (size_t)n2e + (size_t)b;
            for (int32_t p = 0; p < n_mo_e; ++p) {
                for (int32_t q = 0; q < n_mo_e; ++q) {
                    double rr = 0.0, ri = 0.0;
                    for (int s = 0; s < 2; ++s) {
                        int32_t rp = 2 * p + s, rq = 2 * q + s;
                        double uar = sp_e.u_re[(size_t)rp * (size_t)n2e + (size_t)a];
                        double uai = sp_e.u_im[(size_t)rp * (size_t)n2e + (size_t)a];
                        double ubr = sp_e.u_re[(size_t)rq * (size_t)n2e + (size_t)b];
                        double ubi = sp_e.u_im[(size_t)rq * (size_t)n2e + (size_t)b];
                        rr += uar * ubr + uai * ubi;
                        ri += uar * ubi - uai * ubr;
                    }
                    rho_e_re[ab * mee + ((size_t)p * (size_t)n_mo_e + (size_t)q)] = rr;
                    rho_e_im[ab * mee + ((size_t)p * (size_t)n_mo_e + (size_t)q)] = ri;
                }
            }
        }
    }
    for (int iq = 0; iq < nq_nuc; ++iq) {
        int32_t kq = k_q[iq], n2q = sp_q[iq].n2c;
        size_t mq = (size_t)kq * (size_t)kq;
        for (int32_t a = 0; a < kq; ++a) {
            int32_t sa = a;
            for (int32_t b = 0; b < kq; ++b) {
                int32_t sb = b;
                size_t ab = (size_t)a * (size_t)kq + (size_t)b;
                for (int32_t p = 0; p < kq; ++p) {
                    for (int32_t q = 0; q < kq; ++q) {
                        double rr = 0.0;
                        for (int s = 0; s < 2; ++s) {
                            double uar = sp_q[iq].u_re[(size_t)(2 * p + s) * (size_t)n2q + (size_t)sa];
                            double uai = sp_q[iq].u_im[(size_t)(2 * p + s) * (size_t)n2q + (size_t)sa];
                            double ubr = sp_q[iq].u_re[(size_t)(2 * q + s) * (size_t)n2q + (size_t)sb];
                            double ubi = sp_q[iq].u_im[(size_t)(2 * q + s) * (size_t)n2q + (size_t)sb];
                            rr += uar * ubr + uai * ubi;
                        }
                        rho_q_re[iq][ab * mq + ((size_t)p * (size_t)kq + (size_t)q)] = rr;
                    }
                }
            }
        }
    }

    /* Two-particle operators in the positive-energy spinor basis. */
    double *pair_re[2] = {NULL, NULL}, *pair_im[2] = {NULL, NULL};
    double *coul_re[2] = {NULL, NULL}, *coul_im[2] = {NULL, NULL};
    for (int iq = 0; iq < nq_nuc; ++iq) {
        const size_t mq = (size_t)k_q[iq] * k_q[iq];
        const double *point = iq == 0 ? V_e0 : V_e1;
        double radius = use_fns ? aim_fci_hydrogen_radius(m_arr[q_atoms[iq]]) : 0.0;
        double contact_scale = 2.0 * AIM_FCI_PI * radius * radius / 3.0;
        pair_re[iq] = calloc(m2e * mq, sizeof(double));
        pair_im[iq] = calloc(m2e * mq, sizeof(double));
        coul_re[iq] = calloc(m2e * mq, sizeof(double));
        coul_im[iq] = calloc(m2e * mq, sizeof(double));
        if (!pair_re[iq] || !pair_im[iq] || !coul_re[iq] || !coul_im[iq]) {
            rc = AIM_ERR_NOMEM;
            goto pair_cleanup;
        }
        for (size_t ab = 0; ab < m2e; ++ab) {
            for (size_t cd = 0; cd < mq; ++cd) {
                double vr = 0.0, vi = 0.0, cr = 0.0, ci = 0.0;
                for (size_t pq = 0; pq < mee; ++pq) {
                    double vp = 0.0, cp = 0.0;
                    for (size_t kl = 0; kl < mq; ++kl) {
                        double density = rho_q_re[iq][cd * mq + kl];
                        vp += point[pq * mq + kl] * density;
                        if (use_fns) cp += contact[iq][pq * mq + kl] * density;
                    }
                    vr += rho_e_re[ab * mee + pq] * vp;
                    vi += rho_e_im[ab * mee + pq] * vp;
                    cr += rho_e_re[ab * mee + pq] * cp;
                    ci += rho_e_im[ab * mee + pq] * cp;
                }
                size_t ix = ab * mq + cd;
                coul_re[iq][ix] = vr; coul_im[iq][ix] = vi;
                pair_re[iq][ix] = -Z[q_atoms[iq]] * (vr - contact_scale * cr);
                pair_im[iq][ix] = -Z[q_atoms[iq]] * (vi - contact_scale * ci);
            }
        }
    }

    /* Project the scalar two-body Coulomb interaction onto large components. */
    for (int32_t e1 = 0; e1 < n2e; ++e1) {
        for (int32_t a1 = 0; a1 < k0; ++a1) {
            for (int32_t b1 = 0; b1 < k1; ++b1) {
                int32_t r = (e1 * k0 + a1) * k1 + b1;
                for (int32_t e2 = 0; e2 < n2e; ++e2) {
                    for (int32_t a2 = 0; a2 < k0; ++a2) {
                        for (int32_t b2 = 0; b2 < k1; ++b2) {
                            int32_t c = (e2 * k0 + a2) * k1 + b2;
                            if (c < r) continue;
                            double hr = 0.0, hi = 0.0;
                            if (a1 == a2 && b1 == b2) {
                                hr += he_re[(size_t)e1 * (size_t)n2e + (size_t)e2];
                                hi += he_im[(size_t)e1 * (size_t)n2e + (size_t)e2];
                            }
                            if (e1 == e2 && b1 == b2 && a1 == a2) {
                                hr += sp_q[0].evals[a1];
                            }
                            if (nq_nuc == 2 && e1 == e2 && a1 == a2 && b1 == b2) {
                                hr += sp_q[1].evals[b1];
                            }
                            size_t es = (size_t)e1 * n2e + e2;
                            if (b1 == b2) {
                                size_t ix = es * mq0 + (size_t)a1 * k0 + a2;
                                hr += pair_re[0][ix]; hi += pair_im[0][ix];
                            }
                            if (nq_nuc == 2 && a1 == a2) {
                                size_t ix = es * mq1 + (size_t)b1 * k1 + b2;
                                hr += pair_re[1][ix]; hi += pair_im[1][ix];
                            }
                            /* Coulomb interaction of the two nuclear packets. */
                            if (nq_nuc == 2 && e1 == e2) {
                                const double *rq0 = rho_q_re[0] + ((size_t)a1 * (size_t)k0 + (size_t)a2) * mq0;
                                const double *rq1 = rho_q_re[1] + ((size_t)b1 * (size_t)k1 + (size_t)b2) * mq1;
                                double s = 0.0;
                                for (size_t ab = 0; ab < mq0; ++ab) {
                                    if (fabs(rq0[ab]) < 1e-13) continue;
                                    const double *v01p = V_01 + ab * mq1;
                                    for (size_t cd = 0; cd < mq1; ++cd) s += rq0[ab] * rq1[cd] * v01p[cd];
                                }
                                hr += s;
                            }
                            H_re[(size_t)r * (size_t)dim + (size_t)c] = hr;
                            H_im[(size_t)r * (size_t)dim + (size_t)c] = hi;
                            H_re[(size_t)c * (size_t)dim + (size_t)r] = hr;
                            H_im[(size_t)c * (size_t)dim + (size_t)r] = -hi;
                        }
                    }
                }
            }
        }
    }

    rc = aim_hermitian_eig(dim, H_re, H_im, ev, U_re, U_im);
    if (rc == AIM_OK) {
        out->n_det = dim;
        out->n_quantum_nuclei = nq_nuc;
        out->total_mass_me = M_tot;
        out->nuclear_repulsion_ha = V_nn_cl;
        int32_t nr = (cfg->n_roots > 0 && cfg->n_roots <= AIM_FCI_MAX_ROOTS) ? cfg->n_roots : 1;
        if (nr > dim) nr = dim;
        rc = aim_fci_alloc_roots(out, nr);
        if (rc != AIM_OK) goto pair_cleanup;
        for (int32_t r = 0; r < nr; ++r) out->energies_ha[r] = ev[r] + V_nn_cl;

        /* Traced complex electronic spatial 1-RDM, small component norms, and per-species nuclear kinetic energies */
        double *gamma_e = (double *)calloc(mee, sizeof(double));
        double *gamma_q0 = (double *)calloc(mq0, sizeof(double));
        double *gamma_q1 = (nq_nuc == 2) ? (double *)calloc(mq1, sizeof(double)) : NULL;
        if (!gamma_e || !gamma_q0 || (nq_nuc == 2 && !gamma_q1)) {
            free(gamma_e); free(gamma_q0); free(gamma_q1);
            rc = AIM_ERR_NOMEM;
            goto pair_cleanup;
        }
        double inverse_radius[2] = {0.0, 0.0};
        double Te = 0.0, tn0 = 0.0, tn1 = 0.0;
        for (int32_t e1 = 0; e1 < n2e; ++e1) {
            for (int32_t a1 = 0; a1 < k0; ++a1) {
                for (int32_t b1 = 0; b1 < k1; ++b1) {
                    int32_t r1 = (e1 * k0 + a1) * k1 + b1;
                    double c1r = U_re[(size_t)r1 * (size_t)dim];
                    double c1i = U_im[(size_t)r1 * (size_t)dim];
                    for (int iq = 0; iq < nq_nuc; ++iq) {
                        int nq = k_q[iq], qp = iq == 0 ? a1 : b1;
                        for (int32_t e2 = 0; e2 < n2e; ++e2) {
                            for (int q = 0; q < nq; ++q) {
                                int32_t r2 = (e2 * k0 + (iq == 0 ? q : a1)) * k1 + (iq == 0 ? b1 : q);
                                double cr = U_re[(size_t)r2 * dim], ci = U_im[(size_t)r2 * dim];
                                size_t ix = (((size_t)e1 * n2e + e2) * nq + qp) * nq + q;
                                inverse_radius[iq] += (c1r * cr + c1i * ci) * coul_re[iq][ix]
                                                  - (c1r * ci - c1i * cr) * coul_im[iq][ix];
                            }
                        }
                    }
                    for (int32_t e2 = 0; e2 < n2e; ++e2) {
                        int32_t r2 = (e2 * k0 + a1) * k1 + b1;
                        double c2r = U_re[(size_t)r2 * (size_t)dim];
                        double c2i = U_im[(size_t)r2 * (size_t)dim];
                        double pr = c1r * c2r + c1i * c2i;
                        double pi = c1r * c2i - c1i * c2r;
                        size_t e12 = (size_t)e1 * n2e + e2;
                        Te += pr * sp_e.kin_re[e12] - pi * sp_e.kin_im[e12];
                        const double *re_p = rho_e_re + ((size_t)e1 * (size_t)n2e + (size_t)e2) * mee;
                        const double *re_q = rho_e_im + ((size_t)e1 * (size_t)n2e + (size_t)e2) * mee;
                        for (size_t pq = 0; pq < mee; ++pq) gamma_e[pq] += pr * re_p[pq] - pi * re_q[pq];
                    }
                    for (int32_t a2 = 0; a2 < k0; ++a2) {
                        int32_t r2 = (e1 * k0 + a2) * k1 + b1;
                        double pr = c1r * U_re[(size_t)r2 * (size_t)dim] + c1i * U_im[(size_t)r2 * (size_t)dim];
                        size_t a12 = (size_t)a1 * sp_q[0].n2c + a2;
                        double pi = c1r * U_im[(size_t)r2 * dim] - c1i * U_re[(size_t)r2 * dim];
                        tn0 += pr * sp_q[0].kin_re[a12] - pi * sp_q[0].kin_im[a12];
                        const double *rq0 = rho_q_re[0] + ((size_t)a1 * (size_t)k0 + (size_t)a2) * mq0;
                        for (size_t ij = 0; ij < mq0; ++ij) gamma_q0[ij] += pr * rq0[ij];
                    }
                    if (nq_nuc == 2) {
                        for (int32_t b2 = 0; b2 < k1; ++b2) {
                            int32_t r2 = (e1 * k0 + a1) * k1 + b2;
                            double pr = c1r * U_re[(size_t)r2 * (size_t)dim] + c1i * U_im[(size_t)r2 * (size_t)dim];
                            size_t b12 = (size_t)b1 * sp_q[1].n2c + b2;
                            double pi = c1r * U_im[(size_t)r2 * dim] - c1i * U_re[(size_t)r2 * dim];
                            tn1 += pr * sp_q[1].kin_re[b12] - pi * sp_q[1].kin_im[b12];
                            const double *rq1 = rho_q_re[1] + ((size_t)b1 * (size_t)k1 + (size_t)b2) * mq1;
                            for (size_t ij = 0; ij < mq1; ++ij) gamma_q1[ij] += pr * rq1[ij];
                        }
                    }
                }
            }
        }
        /* The normalized no-pair spinors obey P_small = I - P_large.
         * Tracing the full CI 1-RDM includes orbital coherences. */
        double large_e = 0.0, large_n = 0.0;
        for (int i = 0; i < n_mo_e; ++i) large_e += gamma_e[(size_t)i * n_mo_e + i];
        for (int i = 0; i < k0; ++i) large_n += gamma_q0[(size_t)i * k0 + i];
        if (nq_nuc == 2)
            for (int i = 0; i < k1; ++i) large_n += gamma_q1[(size_t)i * k1 + i];
        out->small_comp_elec = is_nr ? 0.0 : 1.0 - large_e;
        out->small_comp_nuc = is_nr ? 0.0 : nq_nuc - large_n;
        double magnetic_c = is_nr ? AIM_C_AU : c_au;
        for (int iq = 0; iq < nq_nuc; ++iq)
            out->nmr_sigma_dia_ppm[iq] = 1e6 * inverse_radius[iq] / (3.0 * magnetic_c * magnetic_c);

        out->electronic_kinetic_ha = Te;
        out->nuclear_species_kinetic_ha[0] = tn0;
        out->nuclear_species_kinetic_ha[1] = tn1;
        out->nuclear_kinetic_ha = tn0 + tn1;

        double dip[3] = {0.0, 0.0, 0.0};
        for (int ax = 0; ax < 3; ++ax) {
            double s = 0.0;
            for (size_t pq = 0; pq < mee; ++pq) s += gamma_e[pq] * d_mo_e[(size_t)ax * mee + pq];
            for (size_t ij = 0; ij < mq0; ++ij) s += gamma_q0[ij] * d_q[0][(size_t)ax * mq0 + ij];
            if (nq_nuc == 2) for (size_t ij = 0; ij < mq1; ++ij) s += gamma_q1[ij] * d_q[1][(size_t)ax * mq1 + ij];
            dip[ax] = s + d_nuc_cl[ax];
        }
        out->dipole_au[0] = dip[0]; out->dipole_au[1] = dip[1]; out->dipole_au[2] = dip[2];

        /* Populate root_wfn[0] from traced electronic 1-RDM */
        double *no_ev = (double *)calloc((size_t)n_mo_e, sizeof(double));
        double *no_U  = (double *)calloc(mee, sizeof(double));
        double *C_mo_e = (double *)calloc((size_t)n_mo_e * (size_t)nao_e, sizeof(double));
        double *occ_s = calloc((size_t)n_mo_e, sizeof(double));
        if (!no_ev || !no_U || !C_mo_e || !occ_s) rc = AIM_ERR_NOMEM;
        if (rc == AIM_OK) rc = aim_dsyev(n_mo_e, gamma_e, no_ev, no_U);
        if (rc == AIM_OK) rc = aim_fci_no_to_ao(n_mo_e, nao_e, X_e, no_ev, no_U, occ_s, C_mo_e);
        if (rc == AIM_OK) {
            out->root_wfn[0] = aim_wfn_create_gto(
                n_atoms, Z, xyz, e_sl->n_sh, e_sl->sh_a, e_sl->sh_l, e_sl->sh_n,
                e_sl->exps, e_sl->cfs, 0, 1, n_mo_e, occ_s, C_mo_e);
            if (out->root_wfn[0]) {
                /* the density of a finite-c calculation is a state of that speed of light */
                if (!is_nr) out->root_wfn[0]->c_light = c_au;
                out->cusp_slope_ratio = aim_fci_measure_cusp_ratio(out->root_wfn[0], xyz, Z[0]);
            } else rc = AIM_ERR_NOMEM;
        }
        free(occ_s);
        free(no_ev); free(no_U); free(C_mo_e);

        /* Total shielding needs the field derivative of the induced current.
         * A density-only isotropic kernel cannot supply that response. */
        out->nmr_sigma_iso_ppm[0] = out->nmr_sigma_iso_ppm[1] = NAN;
        out->rel_energy_shift_ha = is_nr ? 0.0 : NAN;
        for (int i = 0; i < 9; ++i) out->alpha_sos_au[i] = NAN;
        for (int i = 0; i < 3; ++i) out->transition_dipole_01_au[i] = NAN;
        free(gamma_e); free(gamma_q0); free(gamma_q1);
    }

pair_cleanup:
    for (int iq = 0; iq < nq_nuc; ++iq) {
        free(pair_re[iq]); free(pair_im[iq]); free(coul_re[iq]); free(coul_im[iq]);
    }
    free(rho_e_re); free(rho_e_im); free(rho_q_re[0]); free(rho_q_re[1]);
    free(H_re); free(H_im); free(ev); free(U_re); free(U_im);
    free(he_re); free(he_im); free(V_qref_mo);
    free(V_e0); free(V_e1); free(V_01); free(tmp_ao); free(contact[0]); free(contact[1]);
species_cleanup:
    aim_fci_4c_spinors_free(&sp_e); for (int32_t iq_free = 0; iq_free < AIM_FCI_MAX_QUANTUM; ++iq_free) aim_fci_4c_spinors_free(&sp_q[iq_free]);
    free(S_comb); free(T_comb); free(D3_c); free(eri_c);
    free(V_e_ref); free(V_pvp_tot); free(M_so_tot); free(V_cl_ao); free(Z_cl);
    for (int iq = 0; iq < nq_nuc; ++iq) { free(X_q[iq]); free(d_q[iq]); }
    aim_wfn_destroy(comb_w);
    if (rc == AIM_OK && !is_nr) {
        aim_fci_config reference = *cfg;
        reference.enable_relativistic = AIM_FCI_REL_NONE;
        reference.finite_nucleus = 0;
        reference.n_roots = 1;
        aim_fci_result nr_result = {0};
        rc = aim_run_fci(ctx, n_atoms, Z, masses, xyz, &reference, &nr_result);
        if (rc == AIM_OK)
            out->rel_energy_shift_ha = out->energies_ha[0] - nr_result.energies_ha[0];
        aim_fci_result_free(&nr_result);
    }
    return rc;
}

static void aim_fci_series_topology(aim_h2p_series_rung *rg, const aim_eto_series_topology *t)
{
    memcpy(rg->space_cp_nbrc, t->counts, sizeof(t->counts));
    rg->spacetime_stationary_rank4 = t->stationary_rank;
    rg->spacetime_event_rank4 = t->event_rank;
    rg->spacetime_event_sig4 = t->event_sig;
    rg->spacetime_event_txyz[0] = t->event_t;
    rg->spacetime_event_txyz[1] = rg->spacetime_event_txyz[2] = t->event_rank < 0 ? NAN : 0.0;
    rg->spacetime_event_txyz[3] = t->event_z;
    rg->spacetime_gap_ha = t->gap;
}

static int32_t aim_fci_series_clamped(
    aim_ctx *ctx, aim_eto_dm_config cfg, int rel,
    aim_h2p_series_rung *rg)
{
    aim_eto_dm_result zero;
    cfg.m_max = 1;
    int32_t rc = aim_run_eto_dirac_maxwell(ctx, &cfg, &zero);
    if (rc != AIM_OK) return rc;

    snprintf(rg->label, sizeof(rg->label), "%s", rel ? "Clamped electronic Dirac ETO" : "Clamped electronic Schrodinger ETO");
    snprintf(rg->expectation_definition, sizeof(rg->expectation_definition),
             "Electronic 3D expectation at fixed nuclei R_cl=%.6g bohr", cfg.R_bohr);
    rg->E0_ha = zero.E_total_ha;
    rg->T_elec_ha = zero.T_beta_ha;
    rg->small_comp_elec = zero.small_fraction;
    rg->exp_R_bohr = cfg.R_bohr;
    rg->exp_inv_R_au = 1.0 / cfg.R_bohr;
    rg->exp_ze_rel_bohr = -zero.dipole_au[2]; /* equal charges, midpoint origin */
    double cm = (0.5 * cfg.R_bohr * (cfg.mass_B_me - cfg.mass_A_me) + rg->exp_ze_rel_bohr)
                / (cfg.mass_A_me + cfg.mass_B_me + 1.0);
    rg->exp_z_A_bohr = -0.5 * cfg.R_bohr - cm;
    rg->exp_z_B_bohr = +0.5 * cfg.R_bohr - cm;
    rg->mu_z_cm_au = zero.dipole_au[2] - cm; /* net ion charge is +1 */
    rg->N_A = rg->comp_line_N_A = zero.N_A;
    rg->N_B = rg->comp_line_N_B = zero.N_B;
    rg->delta_N_BA = rg->comp_line_delta_N_BA = zero.N_B - zero.N_A;
    rg->z_bcp_bohr = rg->comp_line_z_bcp_bohr = zero.z_bcp_bohr;
    rg->cusp_slope_ratio_A = zero.cusp_slope_ratio_A;
    rg->lchem_energy_closure_err = zero.E_aim_closure_err;
    rg->matrix_energy_closure_err_ha = NAN;
    rg->nmr_sigma_A_ppm = zero.sigma_iso_A_ppm;
    rg->nmr_sigma_B_ppm = zero.sigma_iso_B_ppm;
    rg->nmr_sigma_clamped_A_ppm = zero.sigma_iso_A_ppm;
    rg->nmr_sigma_clamped_B_ppm = zero.sigma_iso_B_ppm;
    rg->nmr_sigma_dia_A_ppm = rg->nmr_sigma_dia_B_ppm = NAN;
    aim_eto_series_topology topo;
    rc = aim_eto_clamped_series_topology(&cfg, &topo);
    if (rc != AIM_OK) return rc;
    aim_fci_series_topology(rg, &topo);

    aim_eto_stark_result sr0, sr2;
    cfg.m_max = 1;
    cfg.gauge_origin_bohr[0] = cfg.gauge_origin_bohr[1] = cfg.gauge_origin_bohr[2] = 0.0;
    rc = aim_eto_eval_stark_response(ctx, &cfg, 0, &sr0);
    if (rc != AIM_OK) return rc;
    rg->stark_c2_exact_perp = sr0.c2_exact_ha;
    rg->stark_c2_model_perp = sr0.c2_model_ha;
    rg->alpha_perp_au = sr0.alpha_au;

    cfg.m_max = 0;
    rc = aim_eto_eval_stark_response(ctx, &cfg, 2, &sr2);
    if (rc != AIM_OK) return rc;
    rg->stark_c2_exact_par = sr2.c2_exact_ha;
    rg->regional_c2_par[0] = sr2.regional_c2_ha[0];
    rg->regional_c2_par[1] = sr2.regional_c2_ha[1];
    rg->stark_c2_model_par = sr2.c2_model_ha;
    rg->kinetic_c2_par = sr2.kinetic_c2_ha;
    rg->alpha_par_au = sr2.alpha_au;
    rg->lchem_energy_closure_err = isfinite(sr2.lchem_energy_closure_err)
        ? fmax(zero.E_aim_closure_err, sr2.lchem_energy_closure_err)
        : NAN;
    rg->origin_shift_10bohr_err = sr2.origin_shift_10bohr_err;
    return AIM_OK;
}

static void aim_fci_series_joint(const aim_eto_joint3_summary *j, int rel,
                                 aim_h2p_series_rung *rg)
{
    rg->is_joint_manifold = 1;
    snprintf(rg->label, sizeof(rg->label), "%s", rel ? "Radial DVR, Dirac electronic channels" : "Radial DVR, Schrodinger electronic channels");
    snprintf(rg->expectation_definition, sizeof(rg->expectation_definition),
             "Body-fixed J=0, two electronic channels with nonrelativistic radial nuclear motion");
    rg->E0_ha = j->E0_ha;
    rg->nu01_cm1 = j->nu01_cm1;
    rg->T_elec_ha = j->T_elec_ha;
    rg->T_nuc_A_ha = j->T_nuc_A_ha;
    rg->T_nuc_B_ha = j->T_nuc_B_ha;
    rg->small_comp_elec = j->small_comp_elec;
    rg->exp_z_A_bohr = j->exp_z_A_bohr;
    rg->exp_z_B_bohr = j->exp_z_B_bohr;
    rg->exp_R_bohr = j->exp_R_bohr;
    rg->exp_inv_R_au = j->exp_inv_R_au;
    rg->exp_ze_rel_bohr = j->exp_ze_rel_bohr;
    rg->joint_R_star_bohr = j->joint_R_star_bohr;
    rg->joint_ze_rel_star_bohr = j->joint_ze_rel_star_bohr;
    rg->joint_hess_rank = j->joint_hess_rank;
    rg->joint_hess_sig = j->joint_hess_sig;
    rg->joint_N_A = j->joint_N_A;
    rg->joint_N_B = j->joint_N_B;
    rg->joint_delta_N_BA = j->joint_N_B - j->joint_N_A;
    rg->comp_line_N_A = j->comp_line_N_A;
    rg->comp_line_N_B = j->comp_line_N_B;
    rg->comp_line_delta_N_BA = j->comp_line_N_B - j->comp_line_N_A;
    rg->comp_line_z_bcp_bohr = j->comp_line_z_bcp_bohr;
    rg->N_A = j->N_A;
    rg->N_B = j->N_B;
    rg->delta_N_BA = j->N_B - j->N_A;
    rg->z_bcp_bohr = j->z_bcp_bohr;
    rg->mu_z_cm_au = j->mu_z_cm_au;
    rg->cusp_slope_ratio_A = j->cusp_slope_ratio_A;
    rg->alpha_par_au = j->alpha_par_au;
    rg->alpha_perp_au = j->alpha_perp_au;
    rg->stark_c2_exact_par = -0.5 * j->alpha_par_au;
    rg->stark_c2_exact_perp = -0.5 * j->alpha_perp_au;
    rg->regional_c2_par[0] = j->regional_c2_par_ha[0];
    rg->regional_c2_par[1] = j->regional_c2_par_ha[1];
    rg->stark_c2_model_par = rg->regional_c2_par[0] + rg->regional_c2_par[1];
    rg->stark_c2_model_perp = NAN;
    rg->kinetic_c2_par = NAN;
    rg->origin_shift_10bohr_err = j->origin_shift_10bohr_err;
    rg->matrix_energy_closure_err_ha = j->matrix_energy_closure_err_ha;
    rg->lchem_energy_closure_err = j->regional_energy_closure_err_ha;
    rg->nmr_sigma_A_ppm = rg->nmr_sigma_B_ppm = NAN;
    rg->nmr_sigma_clamped_A_ppm = j->sigma_A_ppm;
    rg->nmr_sigma_clamped_B_ppm = j->sigma_B_ppm;
    rg->nmr_sigma_dia_A_ppm = j->sigma_dia_A_ppm;
    rg->nmr_sigma_dia_B_ppm = j->sigma_dia_B_ppm;
    aim_fci_series_topology(rg, &j->marginal_topology);
}

static aim_ctx *aim_fci_clone_serial_ctx(const aim_ctx *parent)
{
    aim_ctx *sub = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    if (!sub || !parent) return sub;
    sub->df_mode = parent->df_mode;
    sub->df_mode_explicit = parent->df_mode_explicit;
    sub->df_options = parent->df_options;
    sub->has_df_options = parent->has_df_options;
    const int32_t idx_threads = aim_param_find("exec.threads");
    const int32_t idx_backend = aim_param_find("exec.backend");
    const int32_t n = (parent->n_params < sub->n_params) ? parent->n_params : sub->n_params;
    if (parent->params && sub->params) {
        for (int32_t k = 0; k < n; ++k) {
            if (k == idx_threads || k == idx_backend) continue;
            sub->params[k] = parent->params[k];
        }
    }
    return sub;
}

typedef struct aim_h2p_series_job {
    int32_t is_hd_plus;
    double R_cl;
    double mA;
    double mB;
    const char *eb;
    const char *nb;
    aim_ctx *sub_ctx[7];
    int32_t status[7];
    double gto_nr_E0;
    double gto_4c_E0;
    aim_h2p_series_rung rungs[4];
    aim_eto_joint3_summary magnetic;
} aim_h2p_series_job;

static void aim_h2p_series_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    aim_h2p_series_job *job = (aim_h2p_series_job *)arg;
    const double Z[2] = {1.0, 1.0};
    const double m_vec[2] = {job->mA, job->mB};
    const double xyz[6] = {0.0, 0.0, -0.5 * job->R_cl, 0.0, 0.0, +0.5 * job->R_cl};
    /* Heavy jobs run first so dynamic chunk-1 scheduling avoids a long tail. */
    for (aim_int idx = begin; idx < end; ++idx) {
        if (idx == 0) {
            aim_fci_config fc;
            aim_fci_config_default(&fc);
            fc.basis_name = job->eb;
            fc.neo_basis_name = job->nb;
            fc.net_charge = 1;
            fc.multiplicity = 2;
            fc.clamped_bo = 0;
            fc.enable_neo_fci = 1;
            fc.enable_relativistic = AIM_FCI_REL_DIRAC_COULOMB_GAUNT;
            fc.c_au = AIM_C_AU;
            fc.finite_nucleus = 1;
            aim_fci_result rn = {0};
            int32_t rc = aim_run_fci(job->sub_ctx[0], 2, Z, m_vec, xyz, &fc, &rn);
            if (rc == AIM_OK) {
                job->gto_4c_E0 = rn.energies_ha[0];
                aim_fci_result_free(&rn);
            }
            job->status[0] = rc;
        } else if (idx == 1) {
            job->status[1] = aim_eto_joint_pauli_shielding(job->is_hd_plus ? 1 : 0, &job->magnetic);
        } else if (idx == 2 || idx == 3) {
            const int r = (idx == 2) ? 3 : 2;
            const int rel = (r == AIM_H2P_RUNG_AIM_QUANTUM_REL);
            const double c = rel ? AIM_C_AU : 1e9;
            aim_eto_joint3_summary j;
            memset(&j, 0, sizeof(j));
            int32_t rc = aim_eto_solve_joint_3body(job->sub_ctx[idx], job->is_hd_plus, job->R_cl, c, rel, 1, &j);
            if (rc == AIM_OK) aim_fci_series_joint(&j, rel, &job->rungs[r]);
            job->status[idx] = rc;
        } else if (idx == 4 || idx == 5) {
            const int r = (idx == 4) ? 1 : 0;
            const int rel = (r == AIM_H2P_RUNG_AIM_ETO);
            aim_eto_dm_config cfg;
            aim_eto_dm_config_default(&cfg);
            cfg.R_bohr = job->R_cl;
            cfg.Z_A = cfg.Z_B = 1.0;
            cfg.mass_A_me = job->mA;
            cfg.mass_B_me = job->mB;
            cfg.c_au = rel ? AIM_C_AU : 1e9;
            cfg.finite_nucleus = rel;
            cfg.clamped_bo = 1;
            cfg.n_xi = 9;
            cfg.n_eta = 6;
            aim_h2p_series_rung *rg = &job->rungs[r];
            int32_t rc = aim_fci_series_clamped(job->sub_ctx[idx], cfg, rel, rg);
            rg->nu01_cm1 = NAN;
            rg->joint_R_star_bohr = rg->joint_ze_rel_star_bohr = NAN;
            rg->joint_N_A = rg->joint_N_B = rg->joint_delta_N_BA = NAN;
            rg->joint_hess_rank = -1;
            job->status[idx] = rc;
        } else if (idx == 6) {
            aim_fci_config fc;
            aim_fci_config_default(&fc);
            fc.basis_name = job->eb;
            fc.neo_basis_name = job->nb;
            fc.net_charge = 1;
            fc.multiplicity = 2;
            fc.clamped_bo = 0;
            fc.enable_neo_fci = 1;
            fc.enable_relativistic = 0;
            aim_fci_result rn = {0};
            int32_t rc = aim_run_fci(job->sub_ctx[6], 2, Z, m_vec, xyz, &fc, &rn);
            if (rc == AIM_OK) {
                job->gto_nr_E0 = rn.energies_ha[0];
                aim_fci_result_free(&rn);
            }
            job->status[6] = rc;
        }
    }
}

int32_t aim_eval_h2p_hd_series(
    aim_ctx *ctx,
    int32_t is_hd_plus,
    double R_bohr,
    const char *e_basis_name,
    const char *neo_basis_name,
    aim_h2p_series_report *out)
{
    if (!out || !isfinite(R_bohr)) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    if (R_bohr < 0.0) return AIM_ERR_RANGE;
    double R_cl = R_bohr == 0.0 ? 2.0 : R_bohr;
    const char *eb = (e_basis_name && *e_basis_name) ? e_basis_name : "cc-pvdz";
    const char *nb = (neo_basis_name && *neo_basis_name) ? neo_basis_name : "prot-sp-iso";
    double mA = AIM_M_PROTON_AU;
    double mB = is_hd_plus ? AIM_M_DEUTERON_AU : AIM_M_PROTON_AU;

    out->is_hd_plus = is_hd_plus ? 1 : 0;
    out->R_bohr = R_cl;
    out->classical_R_bohr = R_cl;
    out->classical_nuclei_z_bohr[0] = -0.5 * R_cl;
    out->classical_nuclei_z_bohr[1] = +0.5 * R_cl;
    out->sigma_pauli_ppm[0] = out->sigma_pauli_ppm[1] = NAN;
    out->sigma_pauli_electron_ppm = out->sigma_pauli_ground_energy_ha = NAN;

    /* Dissociation spectroscopy relative to H(1s)+p or D(1s)+p:
     * Balakrishnan et al., PRL 68, 2149 (1992), D0(H2+) = 21379.36(8);
     * OSA Annual Meeting MTT.5 (1993), D0(HD+) = 21516.0(1) cm^-1.
     * Combine with the NIST ASD atomic ionization energy to set E=0 at
     * separated elementary particles. R is a nonrelativistic expectation,
     * Hijikata, Nakashima and Nakatsuji, JCP 130, 024102 (2009), Table V.
     * Experimental N=0 vibrational intervals: PRL 132, 073001 (2024)
     * and JCP 133, 111102 (2010), Table III. */
    const double cm1_per_ha = AIM_HARTREE_TO_CM1;
    const double ev_per_ha = AIM_HARTREE_TO_EV;
    out->D0_exp_cm1 = is_hd_plus ? 21516.0 : 21379.36;
    const double atom_ie_ev = is_hd_plus ? 13.602134636569 : 13.598434599702;
    out->E_exp_ha = -atom_ie_ev / ev_per_ha - out->D0_exp_cm1 / cm1_per_ha;
    out->R_exp_bohr = is_hd_plus ? 2.054803238 : 2.063913867;
    out->nu01_exp_cm1 = is_hd_plus ? 1912.99455 : 2191.126614;

    aim_h2p_series_job *job = (aim_h2p_series_job *)calloc(1u, sizeof(*job));
    if (!job) return AIM_ERR_NOMEM;
    job->is_hd_plus = is_hd_plus;
    job->R_cl = R_cl;
    job->mA = mA;
    job->mB = mB;
    job->eb = eb;
    job->nb = nb;
    for (int r = 0; r < 4; ++r) {
        aim_h2p_series_rung *rg = &job->rungs[r];
        rg->rung_id = r;
        for (int i = 0; i < 4; ++i) {
            rg->space_cp_nbrc[i] = -1;
            rg->spacetime_event_txyz[i] = NAN;
        }
        rg->spacetime_stationary_rank4 = -1;
        rg->spacetime_event_rank4 = -1;
        rg->spacetime_event_sig4 = 0;
    }
    for (int k = 0; k < 7; ++k) {
        job->sub_ctx[k] = aim_fci_clone_serial_ctx(ctx);
        if (!job->sub_ctx[k]) {
            for (int j = 0; j < k; ++j) aim_ctx_destroy(job->sub_ctx[j]);
            free(job);
            return AIM_ERR_NOMEM;
        }
    }
    aim_parallel_for(ctx, 7, aim_h2p_series_worker, job);
    for (int k = 0; k < 7; ++k) aim_ctx_destroy(job->sub_ctx[k]);

    static const int check_order[7] = {6, 0, 5, 4, 3, 2, 1};
    for (int k = 0; k < 7; ++k) {
        if (job->status[check_order[k]] != AIM_OK) {
            int32_t rc = job->status[check_order[k]];
            free(job);
            return rc;
        }
    }
    out->gto_neo_fci_nr_E0_ha = job->gto_nr_E0;
    out->gto_neo_fci_4c_E0_ha = job->gto_4c_E0;
    for (int r = 0; r < 4; ++r) {
        out->rungs[r] = job->rungs[r];
        aim_h2p_series_rung *rg = &out->rungs[r];
        int rel = (r == AIM_H2P_RUNG_AIM_ETO || r == AIM_H2P_RUNG_AIM_QUANTUM_REL);
        rg->rel_shift_ha = rel ? rg->E0_ha - out->rungs[r - 1].E0_ha : 0.0;
        rg->abs_err_vs_exp_ha = fabs(rg->E0_ha - out->E_exp_ha);
        rg->abs_err_vs_exp_cm1 = rg->abs_err_vs_exp_ha * cm1_per_ha;
    }
    memcpy(out->sigma_pauli_ppm, job->magnetic.sigma_pauli_ppm, sizeof(out->sigma_pauli_ppm));
    out->sigma_pauli_electron_ppm = job->magnetic.sigma_pauli_electron_ppm;
    out->sigma_pauli_ground_energy_ha = job->magnetic.sigma_pauli_ground_energy_ha;
    out->sigma_pauli_modes_radial = job->magnetic.sigma_pauli_modes_radial;
    out->sigma_pauli_nxi = job->magnetic.sigma_pauli_nxi;
    out->sigma_pauli_neta = job->magnetic.sigma_pauli_neta;
    free(job);
    return AIM_OK;
}
