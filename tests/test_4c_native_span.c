/*
 * test_4c_native_span.c — Native positive-energy molecular RKB span controls
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * Small point and Gaussian-nucleus H, He, and H2+ spans are checked against
 * the independent molecular four-component one- and two-electron reference.
 */

#include "aim_4c_internal.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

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

static void check_dyall_v2z_registry(void)
{
    aim_wfn *hydrogen = NULL, *oganesson = NULL, *unsupported = NULL;
    const int32_t h_rc = aim_fci_atomic_basis(1, "Dyall-v2z", &hydrogen);
    const int32_t og_rc = aim_fci_atomic_basis(118, "dyall.v2z", &oganesson);
    const int32_t unsupported_rc = aim_fci_atomic_basis(119, "dyall-v2z", &unsupported);
    CHECK(h_rc == AIM_OK && hydrogen != NULL, "Dyall v2z H basis admission returns status %d", (int)h_rc);
    CHECK(og_rc == AIM_OK && oganesson != NULL, "Dyall v2z Og basis admission returns status %d", (int)og_rc);
    CHECK(unsupported_rc == AIM_ERR_UNSUPPORTED && unsupported == NULL,
          "Dyall v2z refuses elements beyond Og (status %d)", (int)unsupported_rc);
    if (hydrogen) {
        aim_wfn_basis_shells basis = {0};
        CHECK(aim_wfn_get_basis_shells(hydrogen, &basis) == AIM_OK && basis.n_shells == 7 &&
              basis.n_primitives == 7 && hydrogen->nao == 9,
              "Dyall v2z H metadata is shells=%d primitives=%d nao=%d",
              basis.n_shells, basis.n_primitives, hydrogen->nao);
        if (basis.n_shells == 7 && basis.n_primitives == 7) {
            int32_t n_s = 0, n_p = 0;
            for (int32_t shell = 0; shell < basis.n_shells; ++shell) {
                CHECK(basis.primitive_offsets[shell + 1] - basis.primitive_offsets[shell] == 1 &&
                      basis.contraction_coefficients[basis.primitive_offsets[shell]] == 1.0,
                      "Dyall v2z H shell %d is an uncontracted unit-coefficient primitive", (int)shell);
                n_s += basis.angular_momentum[shell] == 0;
                n_p += basis.angular_momentum[shell] == 1;
            }
            CHECK(n_s == 6 && n_p == 1 && fabs(basis.exponents[0] - 8.29687389e1) < 1e-13 &&
                  fabs(basis.exponents[6] - 5.02448897e-1) < 1e-14,
                  "Dyall v2z H shell sequence/exponents differ from source");
        }
        aim_wfn_destroy(hydrogen);
    }
    if (oganesson) {
        aim_wfn_basis_shells basis = {0};
        CHECK(aim_wfn_get_basis_shells(oganesson, &basis) == AIM_OK && basis.n_shells == 76 &&
              basis.n_primitives == 76 && oganesson->nao == 250,
              "Dyall v2z Og metadata is shells=%d primitives=%d nao=%d",
              basis.n_shells, basis.n_primitives, oganesson->nao);
        if (basis.n_shells == 76 && basis.n_primitives == 76) {
            int32_t counts[4] = {0, 0, 0, 0};
            for (int32_t shell = 0; shell < basis.n_shells; ++shell) {
                int32_t l = basis.angular_momentum[shell];
                CHECK(l >= 0 && l <= 3 && basis.primitive_offsets[shell + 1] - basis.primitive_offsets[shell] == 1 &&
                      basis.contraction_coefficients[basis.primitive_offsets[shell]] == 1.0,
                      "Dyall v2z Og shell %d is a valid uncontracted s-f shell", (int)shell);
                if (l >= 0 && l <= 3) ++counts[l];
            }
            CHECK(counts[0] == 26 && counts[1] == 23 && counts[2] == 17 && counts[3] == 10 &&
                  fabs(basis.exponents[0] - 5.24543434e7) < 1e-6 &&
                  fabs(basis.exponents[75] - 1.27846072) < 1e-13,
                  "Dyall v2z Og shell counts/exponents differ from source");
        }
        aim_wfn_destroy(oganesson);
    }
}

static void check_dyall_v2z_neo_dense_refusal(void)
{
    static const double charges[2] = {118.0, 1.0};
    static const double xyz[6] = {0.0, 0.0, -2.0, 0.0, 0.0, 2.0};
    static const double neo_mass[1] = {AIM_M_PROTON_AU};
    static const double fci_masses[2] = {294.0 * AIM_M_PROTON_AU, AIM_M_PROTON_AU};
    static const int32_t quantum_h = 1;
    aim_neo_hf_result neo_hf = {0};
    const int32_t neo_hf_rc = aim_run_neo_hf(NULL, 2, charges, xyz, 118, 1, &quantum_h, neo_mass,
                                               "Dyall-v2z", "prot-sp", &neo_hf);
    CHECK(neo_hf_rc == AIM_ERR_UNSUPPORTED && isnan(neo_hf.energy_ha) && neo_hf.electron_nao == 0,
          "high-Z Dyall v2z NEO-HF refuses before dense pair-integral construction (status %d)",
          (int)neo_hf_rc);

    aim_fci_config cfg;
    aim_fci_config_default(&cfg);
    cfg.basis_name = "dyall.v2z";
    cfg.neo_basis_name = "prot-sp";
    cfg.net_charge = 118;
    cfg.multiplicity = 2;
    cfg.n_roots = 1;
    cfg.enable_neo_fci = 1;
    aim_fci_result fci = {0};
    const int32_t fci_rc = aim_run_fci(NULL, 2, charges, fci_masses, xyz, &cfg, &fci);
    CHECK(fci_rc == AIM_ERR_UNSUPPORTED && fci.root_wfn == NULL && fci.n_roots == 0,
          "high-Z Dyall v2z NEO-FCI refuses before dense mixed-integral construction (status %d)",
          (int)fci_rc);
    aim_fci_result_free(&fci);

    cfg.net_charge = 117;
    cfg.enable_neo_fci = 0;
    fci = (aim_fci_result){0};
    const int32_t dense_fci_rc = aim_run_fci(NULL, 2, charges, fci_masses, xyz, &cfg, &fci);
    CHECK(dense_fci_rc == AIM_ERR_UNSUPPORTED && fci.root_wfn == NULL && fci.n_roots == 0,
          "high-Z Dyall v2z multielectron FCI refuses before dense AO ERI allocation (status %d)",
          (int)dense_fci_rc);
    aim_fci_result_free(&fci);
}

static void check_fci_dense_eri_workspace_budget(void)
{
    static const double charge[1] = {118.0};
    static const double xyz[3] = {0.0, 0.0, 0.0};
    aim_wfn *oganesson = NULL;
    const int32_t basis_rc = aim_fci_atomic_basis(118, "dyall-v2z", &oganesson);
    CHECK(basis_rc == AIM_OK && oganesson != NULL && oganesson->nao == 250,
          "Og Dyall v2z template is admitted with 250 AOs (status %d)", (int)basis_rc);
    if (oganesson) {
        aim_fci_config cfg;
        aim_fci_config_default(&cfg);
        cfg.basis_name = "dyall-v2z";
        cfg.template_basis_wfn = oganesson;
        cfg.net_charge = 116;
        cfg.n_roots = 1;
        aim_fci_result result = {0};
        const int32_t rc = aim_run_fci(NULL, 1, charge, NULL, xyz, &cfg, &result);
        CHECK(rc == AIM_ERR_RANGE && result.root_wfn == NULL && result.n_roots == 0,
              "large Og template refuses from checked dense workspace size before n^4 allocation (status %d)",
              (int)rc);
        aim_fci_result_free(&result);
        aim_wfn_destroy(oganesson);
    }

    static const int32_t shell_atom = 0, shell_l = 0, shell_nprim = 1;
    static const double exponent = 1.0, coefficient = 1.0, occupation = 1.0, orbital = 1.0;
    aim_wfn *small_template = aim_wfn_create_gto(1, charge, xyz, 1, &shell_atom, &shell_l,
                                                  &shell_nprim, &exponent, &coefficient,
                                                  0, 1, 1, &occupation, &orbital);
    CHECK(small_template != NULL, "small custom Og template can be constructed");
    if (small_template) {
        aim_fci_config cfg;
        aim_fci_config_default(&cfg);
        cfg.basis_name = "dyall-v2z";
        cfg.template_basis_wfn = small_template;
        cfg.net_charge = 116;
        cfg.n_roots = 1;
        aim_fci_result result = {0};
        const int32_t rc = aim_run_fci(NULL, 1, charge, NULL, xyz, &cfg, &result);
        CHECK(rc == AIM_OK && result.root_wfn != NULL && result.n_roots == 1 &&
              result.energies_ha != NULL && isfinite(result.energies_ha[0]),
              "small high-Z custom template passes the dimension-based dense preflight (status %d)",
              (int)rc);
        aim_fci_result_free(&result);
        aim_wfn_destroy(small_template);
    }
}

typedef struct native_ref_primitive {
    aim_prim_term term;
    int32_t source;
    uint8_t component_base;
} native_ref_primitive;

static int primitive_before(const native_ref_primitive *a, const native_ref_primitive *b)
{
    for (int d = 0; d < 3; ++d) {
        if (a->term.center[d] < b->term.center[d]) return 1;
        if (a->term.center[d] > b->term.center[d]) return 0;
    }
    if (a->term.alpha < b->term.alpha) return 1;
    if (a->term.alpha > b->term.alpha) return 0;
    if (a->component_base < b->component_base) return 1;
    if (a->component_base > b->component_base) return 0;
    for (int d = 0; d < 3; ++d) {
        if (a->term.exp_xyz[d] < b->term.exp_xyz[d]) return 1;
        if (a->term.exp_xyz[d] > b->term.exp_xyz[d]) return 0;
    }
    return a->source < b->source;
}

static int primitive_same_shell(const aim_prim_term *a, const aim_prim_term *b)
{
    return a->alpha == b->alpha && a->center[0] == b->center[0] && a->center[1] == b->center[1] &&
           a->center[2] == b->center[2];
}

static void native_ref_density_free(aim_wfx_4c_density *d)
{
    if (!d) return;
    free(d->terms); free(d->prim_comp_base); free(d->shell_off);
    free(d->active_spinors); free(d->d_re); free(d->d_im);
    free(d->nz_c_off); free(d->nz_c_ai); free(d->nz_c_re); free(d->nz_c_im);
    free(d->nz_ai_p); free(d->nz_ai_q); free(d->nz_re); free(d->nz_im);
    memset(d, 0, sizeof(*d));
}

static int native_ref_density_create(const aim_4c_native_span *native, int32_t n_occupied,
                                     aim_wfx_4c_density *d)
{
    if (!native || !d || n_occupied < 1 || n_occupied > native->span.n_spinors) return 0;
    memset(d, 0, sizeof(*d));
    const int32_t n = native->span.n_spinors, np = native->span.n_primitives;
    if (np <= 0 || n <= 0 || (size_t)np > SIZE_MAX / 2u / sizeof(native_ref_primitive)) return 0;
    native_ref_primitive *rows = (native_ref_primitive *)malloc(2u * (size_t)np * sizeof(*rows));
    if (!rows) return 0;
    int32_t nr = 0, nl = 0, ns = 0;
    for (int32_t p = 0; p < np; ++p) {
        int has_l = 0, has_s = 0;
        for (int32_t a = 0; a < n; ++a)
            for (int32_t c = 0; c < 4; ++c) {
                const size_t ix = (((size_t)p * 4u + (size_t)c) * (size_t)n) + (size_t)a;
                if (native->coefficient_re[ix] != 0.0 || native->coefficient_im[ix] != 0.0) {
                    if (c < 2) has_l = 1; else has_s = 1;
                }
            }
        if (has_l) {
            rows[nr].term = native->terms[p]; rows[nr].source = p; rows[nr].component_base = 0;
            ++nr; ++nl;
        }
        if (has_s) {
            rows[nr].term = native->terms[p]; rows[nr].source = p; rows[nr].component_base = 2;
            ++nr; ++ns;
        }
    }
    for (int32_t i = 1; i < nr; ++i) {
        native_ref_primitive item = rows[i];
        int32_t j = i;
        while (j > 0 && primitive_before(&item, &rows[j - 1])) { rows[j] = rows[j - 1]; --j; }
        rows[j] = item;
    }
    if (nr <= 0 || nl <= 0 || ns <= 0 || (size_t)nr > SIZE_MAX / 2u / sizeof(size_t) ||
        (size_t)n > SIZE_MAX / (size_t)n / sizeof(double)) {
        free(rows); return 0;
    }
    d->n_atoms = native->molecule->n_atoms;
    d->real_n_atoms = d->n_atoms;
    d->n_prims = nr; d->n_prim_l = nl; d->n_prim_s = ns;
    d->n_spinors = n; d->n_active_spinors = n;
    d->atomic_Z = native->molecule->atomic_Z;
    d->nuclear_zeta = native->molecule->nuclear_zeta;
    d->atom_xyz = native->molecule->atom_xyz;
    d->c_light = native->span.c_light;
    d->electron_count = (double)n_occupied; d->rdm_trace = (double)n_occupied;
    d->xc_tier = n_occupied > 1 ? AIM_XC_HF_EXCHANGE : AIM_XC_NONE;
    d->terms = (aim_prim_term *)malloc((size_t)nr * sizeof(*d->terms));
    d->prim_comp_base = (uint8_t *)malloc((size_t)nr * sizeof(*d->prim_comp_base));
    d->shell_off = (size_t *)calloc((size_t)nr + 1u, sizeof(*d->shell_off));
    d->active_spinors = (int32_t *)malloc((size_t)n * sizeof(*d->active_spinors));
    d->d_re = (double *)calloc((size_t)n * (size_t)n, sizeof(*d->d_re));
    d->d_im = (double *)calloc((size_t)n * (size_t)n, sizeof(*d->d_im));
    d->nz_c_off = (size_t *)calloc(2u * (size_t)nr + 1u, sizeof(*d->nz_c_off));
    d->nz_ai_p = (int32_t *)malloc((size_t)n_occupied * sizeof(*d->nz_ai_p));
    d->nz_ai_q = (int32_t *)malloc((size_t)n_occupied * sizeof(*d->nz_ai_q));
    d->nz_re = (double *)malloc((size_t)n_occupied * sizeof(*d->nz_re));
    d->nz_im = (double *)calloc((size_t)n_occupied, sizeof(*d->nz_im));
    if (!d->terms || !d->prim_comp_base || !d->shell_off || !d->active_spinors || !d->d_re || !d->d_im ||
        !d->nz_c_off || !d->nz_ai_p || !d->nz_ai_q || !d->nz_re || !d->nz_im) {
        native_ref_density_free(d); free(rows); return 0;
    }
    int32_t n_shells = 0;
    d->shell_off[0] = 0;
    for (int32_t i = 0; i < nr; ++i) {
        d->terms[i] = rows[i].term;
        d->prim_comp_base[i] = rows[i].component_base;
        if (i > 0 && !primitive_same_shell(&rows[i - 1].term, &rows[i].term))
            d->shell_off[++n_shells] = (size_t)i;
    }
    d->shell_off[++n_shells] = (size_t)nr;
    d->n_shells = n_shells;
    for (int32_t a = 0; a < n; ++a) d->active_spinors[a] = a;
    for (int32_t a = 0; a < n_occupied; ++a) {
        d->d_re[(size_t)a * (size_t)n + (size_t)a] = 1.0;
        d->nz_ai_p[a] = a; d->nz_ai_q[a] = a; d->nz_re[a] = 1.0;
    }
    d->n_nz = (size_t)n_occupied;
    size_t nnz = 0;
    for (int32_t mu = 0; mu < nr; ++mu)
        for (int spin = 0; spin < 2; ++spin)
            for (int32_t a = 0; a < n; ++a) {
                const int32_t p = rows[mu].source, c = rows[mu].component_base + spin;
                const size_t ix = (((size_t)p * 4u + (size_t)c) * (size_t)n) + (size_t)a;
                if (native->coefficient_re[ix] != 0.0 || native->coefficient_im[ix] != 0.0) ++nnz;
            }
    if (nnz > SIZE_MAX / sizeof(int32_t) || nnz > SIZE_MAX / sizeof(double)) {
        native_ref_density_free(d); free(rows); return 0;
    }
    d->nz_c_ai = (int32_t *)malloc(nnz * sizeof(*d->nz_c_ai));
    d->nz_c_re = (double *)malloc(nnz * sizeof(*d->nz_c_re));
    d->nz_c_im = (double *)malloc(nnz * sizeof(*d->nz_c_im));
    if (nnz && (!d->nz_c_ai || !d->nz_c_re || !d->nz_c_im)) {
        native_ref_density_free(d); free(rows); return 0;
    }
    size_t cursor = 0;
    for (int32_t mu = 0; mu < nr; ++mu)
        for (int spin = 0; spin < 2; ++spin) {
            const size_t ch = 2u * (size_t)mu + (size_t)spin;
            d->nz_c_off[ch] = cursor;
            const int32_t p = rows[mu].source, c = rows[mu].component_base + spin;
            for (int32_t a = 0; a < n; ++a) {
                const size_t ix = (((size_t)p * 4u + (size_t)c) * (size_t)n) + (size_t)a;
                const double re = native->coefficient_re[ix], im = native->coefficient_im[ix];
                if (re == 0.0 && im == 0.0) continue;
                d->nz_c_ai[cursor] = a; d->nz_c_re[cursor] = re; d->nz_c_im[cursor] = im; ++cursor;
            }
            d->nz_c_off[ch + 1u] = cursor;
        }
    d->n_nz = (size_t)n_occupied;
    free(rows);
    if (cursor != nnz) { native_ref_density_free(d); return 0; }
    return 1;
}

static int close_scaled(double got, double want, double atol, double rtol)
{
    return isfinite(got) && isfinite(want) && fabs(got - want) <= atol + rtol * fmax(fabs(got), fabs(want));
}

static int check_kramers(const aim_4c_native_span *native)
{
    const aim_4c_spinor_span *span = &native->span;
    const int32_t n = span->n_spinors;
    if (n <= 0 || span->n_kramers_pairs != n / 2 || !span->time_reverse_partner ||
        !span->time_reverse_phase_re || !span->time_reverse_phase_im ||
        !span->coefficient_re || !span->coefficient_im) return 0;
    for (int32_t a = 0; a < n; ++a) {
        const int32_t b = span->time_reverse_partner[a];
        if (b < 0 || b >= n || span->time_reverse_partner[b] != a) return 0;
        const double pr = span->time_reverse_phase_re[a], pi = span->time_reverse_phase_im[a];
        const double qr = span->time_reverse_phase_re[b], qi = span->time_reverse_phase_im[b];
        if (fabs(pr * qr - pi * qi + 1.0) > 1e-12 || fabs(pr * qi + pi * qr) > 1e-12) return 0;
        for (int32_t p = 0; p < span->n_primitives; ++p)
            for (int32_t c = 0; c < 4; c += 2) {
                const size_t ia = (((size_t)p * 4u + (size_t)c) * (size_t)n) + (size_t)a;
                const size_t ib = (((size_t)p * 4u + (size_t)c) * (size_t)n) + (size_t)b;
                const size_t ja = ia + (size_t)n, jb = ib + (size_t)n;
                const double tr = -span->coefficient_re[ja], ti = span->coefficient_im[ja];
                const double sr = span->coefficient_re[ia], si = -span->coefficient_im[ia];
                const double er0 = pr * span->coefficient_re[ib] - pi * span->coefficient_im[ib];
                const double ei0 = pr * span->coefficient_im[ib] + pi * span->coefficient_re[ib];
                const double er1 = pr * span->coefficient_re[jb] - pi * span->coefficient_im[jb];
                const double ei1 = pr * span->coefficient_im[jb] + pi * span->coefficient_re[jb];
                if (hypot(tr - er0, ti - ei0) > 1e-9 || hypot(sr - er1, si - ei1) > 1e-9) return 0;
            }
    }
    return 1;
}

static double determinant_two_body(const aim_4c_spinor_integrals *op, const aim_wfx_4c_density *d)
{
    const int32_t n = op->n_spinors;
    double energy = 0.0;
    for (int32_t p = 0; p < n; ++p)
        for (int32_t r = 0; r < n; ++r)
            for (int32_t q = 0; q < n; ++q)
                for (int32_t s = 0; s < n; ++s) {
                    const size_t gix = (((size_t)p * (size_t)n + (size_t)r) * (size_t)n + (size_t)q) * (size_t)n + (size_t)s;
                    const double gamma = d->d_re[(size_t)p * (size_t)n + (size_t)q] *
                                         d->d_re[(size_t)r * (size_t)n + (size_t)s] -
                                         d->d_re[(size_t)p * (size_t)n + (size_t)s] *
                                         d->d_re[(size_t)r * (size_t)n + (size_t)q];
                    energy += 0.25 * (op->g_re[gix] * gamma - op->g_im[gix] * 0.0);
                }
    return energy;
}

static int run_case(const char *label, int32_t n_atoms, const double *Z, const double *xyz,
                    const double *zeta, int32_t n_occupied, int check_pair, double *energy_out)
{
    aim_4c_native_span_options options;
    memset(&options, 0, sizeof(options));
    options.basis_name = "sto-3g";
    options.nuclear_zeta = zeta;
    options.c_light = AIM_C_AU;
    options.overlap_relative_cutoff = 1e-12;
    options.eigensolver_tolerance = 1e-8;
    aim_4c_native_span native;
    memset(&native, 0, sizeof(native));
    const int32_t rc = aim_4c_native_span_build(NULL, n_atoms, Z, xyz, &options, &native);
    CHECK(rc == AIM_OK, "%s native RKB build status=%d", label, rc);
    if (rc != AIM_OK) return 0;
    CHECK(native.certificate.normalization_verified && native.certificate.fixed_projector_rank == native.span.n_spinors &&
          native.span.n_spinors == 2 * native.certificate.overlap_rank && native.certificate.spectral_gap_lower_bound_ha > 0.0,
          "%s complete positive-energy fixed projector and certified spectral gap", label);
    CHECK(native.certificate.kinetic_balance == AIM_4C_KB_RKB && check_kramers(&native),
          "%s RKB normalization and canonical Kramers map/phases", label);
    CHECK(native.certificate.finite_nucleus_mode == (zeta != NULL), "%s explicit nuclear model provenance", label);
    /* The unperturbed atom and homonuclear axis have finite Oh and D8h
     * control groups. Continuous angular labels require separate proofs. */
    const int32_t geometry_ops = n_atoms == 1 ? 48 : 32;
    CHECK(native.certificate.n_geometry_operations == geometry_ops &&
          native.certificate.geometry_is_axial == (n_atoms == 2),
          "%s finite geometry count and axial provenance", label);
    const int32_t full = native.certificate.n_certified_spatial_operations == geometry_ops &&
                         native.spatial_group.n_ops == geometry_ops;
    CHECK(aim_gasscf_kr_native_group_check(&native) == (full ? AIM_OK : AIM_ERR_UNSUPPORTED),
          "%s KR requires all %d operations, span certified %d", label, geometry_ops,
          native.certificate.n_certified_spatial_operations);
    aim_4c_native_span incomplete = native;
    incomplete.certificate.n_certified_spatial_operations = geometry_ops - 1;
    CHECK(aim_gasscf_kr_native_group_check(&incomplete) == AIM_ERR_UNSUPPORTED,
          "%s a dropped operation cannot certify the full KR group", label);
    incomplete.certificate.n_geometry_operations = 0;
    incomplete.certificate.n_certified_spatial_operations = 0;
    CHECK(aim_gasscf_kr_native_group_check(&incomplete) == AIM_ERR_UNSUPPORTED,
          "%s unknown geometry cannot certify a fallback identity", label);
    /* The public pair count is intentionally wrong, so this checks the
     * diagnostics on an early refusal without constructing a second ERI. */
    if (!zeta) {
        const int32_t spaces[3] = {0, 0, 0};
        aim_kr_gasscf_spec spec = {0};
        spec.operator_kind = AIM_KR_GASSCF_DC;
        spec.n_electrons = 2;
        spec.n_kramers_pairs = n_atoms + 1;
        spec.pair_space = spaces;
        spec.n_gas = 1;
        spec.gas_norb[0] = n_atoms + 1;
        spec.cum_min[0] = spec.cum_max[0] = 2;
        spec.basis_name = "sto-3g";
        spec.max_determinants = 16;
        const aim_gasscf_state_request request = {
            .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL, .ordinal = 0,
            .ordinal_index_base = 0, .raw_weight = 1.0
        };
        aim_gasscf_ensemble_spec *states = NULL;
        aim_kr_gasscf_report report = {0};
        const int32_t init = aim_gasscf_ensemble_spec_create(NULL, 1u, &request, NULL, &states);
        aim_kr_gasscf_result *result = init == AIM_OK
            ? aim_kr_gasscf_from_geometry(NULL, n_atoms, Z, xyz, &spec, states, &report) : NULL;
        CHECK(init == AIM_OK && !result && !report.ensemble.symmetry_restored &&
              report.ensemble.status == (full ? AIM_ERR_ARG : AIM_ERR_UNSUPPORTED) &&
              report.n_geometry_operations == geometry_ops &&
              report.n_certified_spatial_operations == native.certificate.n_certified_spatial_operations &&
              report.symmetry_scope == (n_atoms == 1 ? AIM_KR_GASSCF_ATOMIC_FINITE_SUBGROUP :
                                                       AIM_KR_GASSCF_AXIAL_FINITE_SUBGROUP),
              "%s KR refusal retains geometry count and finite subgroup scope", label);
        aim_kr_gasscf_result_destroy(result);
        aim_gasscf_ensemble_spec_destroy(states);
    }
    if (native.double_group.n_elements >= 2) {
        const int32_t n = native.span.n_spinors;
        const size_t n2 = (size_t)n * (size_t)n;
        double *ur = (double *)calloc(n2, sizeof(double)), *ui = (double *)calloc(n2, sizeof(double));
        CHECK(ur && ui, "%s allocate representation scratch", label);
        if (ur && ui) {
            const int32_t irc = aim_4c_native_span_double_group_matrix(&native, 0, ur, ui, NULL);
            int identity = irc == AIM_OK;
            for (int32_t a = 0; identity && a < n; ++a)
                for (int32_t b = 0; b < n; ++b) {
                    const size_t ab = (size_t)a * (size_t)n + (size_t)b;
                    if (!close_scaled(ur[ab], a == b ? 1.0 : 0.0, 1e-8, 1e-8) || fabs(ui[ab]) > 1e-8) identity = 0;
                }
            CHECK(identity, "%s identity double-group action", label);
            CHECK(aim_4c_native_span_double_group_matrix(&native, native.double_group.central_element, ur, ui, NULL) == AIM_OK,
                  "%s central double-group action", label);
            for (int32_t a = 0; a < n; ++a)
                for (int32_t b = 0; b < n; ++b) {
                    const size_t ab = (size_t)a * (size_t)n + (size_t)b;
                    CHECK(close_scaled(ur[ab], a == b ? -1.0 : 0.0, 1e-10, 1e-10) && fabs(ui[ab]) <= 1e-10,
                          "%s central element is -I", label);
                }
        }
        free(ur); free(ui);
    } else CHECK(0, "%s finite double group includes its central sheet", label);

    aim_wfx_4c_density density;
    const int density_ok = native_ref_density_create(&native, n_occupied, &density);
    CHECK(density_ok, "%s make independent-reference determinant", label);
    if (!density_ok) { aim_4c_native_span_free(&native); return 0; }
    const int32_t n = native.span.n_spinors;
    double *hr = (double *)calloc((size_t)n * (size_t)n, sizeof(double));
    double *hi = (double *)calloc((size_t)n * (size_t)n, sizeof(double));
    double defect = INFINITY;
    const int32_t hrc = hr && hi ? aim_4c_spinor_one_electron(native.molecule, &native.span, hr, hi, &defect) : AIM_ERR_NOMEM;
    CHECK(hrc == AIM_OK && defect <= 1e-8, "%s independent span overlap check", label);
    double h_energy = 0.0;
    if (hrc == AIM_OK)
        for (int32_t a = 0; a < n_occupied; ++a) h_energy += hr[(size_t)a * (size_t)n + (size_t)a];
    double ref_n = 0.0, ref_t = 0.0, ref_vne = 0.0, dipole[3] = {0.0, 0.0, 0.0};
    const int32_t r1 = aim_4c_mol_ref_1e(NULL, &density, &ref_n, &ref_t, &ref_vne, dipole);
    CHECK(hrc == AIM_OK && r1 == AIM_OK && close_scaled(ref_n, (double)n_occupied, 2e-9, 2e-9) &&
          close_scaled(h_energy, ref_t + ref_vne, 2e-8, 2e-9),
          "%s native h trace %.15g vs independent molecular 1e reference %.15g", label, h_energy, ref_t + ref_vne);
    *energy_out = h_energy;

    if (check_pair && hrc == AIM_OK) {
        const int32_t kinds[3] = {AIM_4C_MOL_OPERATOR_DC, AIM_4C_MOL_OPERATOR_DCG, AIM_4C_MOL_OPERATOR_DCB};
        const uint32_t refs[3] = {AIM_4C_BIE_COULOMB, AIM_4C_BIE_GAUNT, AIM_4C_BIE_BREIT};
        for (int k = 0; k < 3; ++k) {
            aim_4c_spinor_integrals op;
            memset(&op, 0, sizeof(op));
            const int32_t irc = aim_4c_spinor_integrals_build(native.molecule, &native.span, kinds[k], &op);
            double reference = NAN;
            const int32_t r2 = irc == AIM_OK ? aim_4c_mol_ref_energy(NULL, &density, refs[k], &reference) : irc;
            const double total = irc == AIM_OK ? h_energy + determinant_two_body(&op, &density) : NAN;
            CHECK(irc == AIM_OK && r2 == AIM_OK && close_scaled(total, reference, 5e-8, 5e-9),
                  "%s exact operator %d determinant %.15g vs independent molecular reference %.15g",
                  label, kinds[k], total, reference);
            aim_4c_spinor_integrals_free(&op);
        }
    }
    free(hr); free(hi);
    native_ref_density_free(&density);
    aim_4c_native_span_free(&native);
    return 1;
}

int main(void)
{
    static const double z_h[1] = {1.0}, z_he[1] = {2.0}, z_h2p[2] = {1.0, 1.0};
    static const double xyz_atom[3] = {0.0, 0.0, 0.0};
    static const double xyz_h2p[6] = {0.0, 0.0, -0.7, 0.0, 0.0, 0.7};
    static const double zeta_h[1] = {2.0}, zeta_he[1] = {4.0}, zeta_h2p[2] = {2.0, 2.0};
    double point = NAN, finite = NAN;
    check_dyall_v2z_registry();
    check_dyall_v2z_neo_dense_refusal();
    check_fci_dense_eri_workspace_budget();
    CHECK(run_case("H point", 1, z_h, xyz_atom, NULL, 1, 0, &point), "H point control");
    CHECK(run_case("H Gaussian", 1, z_h, xyz_atom, zeta_h, 1, 0, &finite), "H finite Gaussian control");
    CHECK(fabs(point - finite) > 1e-10, "H finite Gaussian nucleus changes the one-body energy");
    CHECK(run_case("He point", 1, z_he, xyz_atom, NULL, 2, 1, &point), "He point DC/DCG/DCB control");
    CHECK(run_case("He Gaussian", 1, z_he, xyz_atom, zeta_he, 2, 1, &finite), "He finite Gaussian DC/DCG/DCB control");
    CHECK(fabs(point - finite) > 1e-10, "He finite Gaussian nucleus changes the one-body energy");
    CHECK(run_case("H2+ point", 2, z_h2p, xyz_h2p, NULL, 1, 0, &point), "H2+ point control");
    CHECK(run_case("H2+ Gaussian", 2, z_h2p, xyz_h2p, zeta_h2p, 1, 0, &finite), "H2+ finite Gaussian control");
    CHECK(fabs(point - finite) > 1e-10, "H2+ finite Gaussian nuclei change the one-body energy");
    return g_fail ? 1 : 0;
}
