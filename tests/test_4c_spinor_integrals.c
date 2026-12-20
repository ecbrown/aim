/*
 * test_4c_spinor_integrals.c — Native DC/DCG spinor operator matrix parity
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * The two-centre fixture is a synthetic Kramers determinant. The matrix
 * contractions below are compared with AIM's independent molecular WFX
 * reference, without assigning the fixture a native host identity.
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

static int close_scaled(double got, double want, double atol, double rtol)
{
    return isfinite(got) && isfinite(want) && fabs(got - want) <= atol + rtol * fmax(fabs(got), fabs(want));
}

static int make_span(const aim_wfx_4c_density *d, double **re_out, double **im_out, aim_4c_spinor_span *span)
{
    if (!d || !re_out || !im_out || !span || d->n_prims <= 0 || d->n_active_spinors <= 0 ||
        !d->terms || !d->prim_comp_base || !d->nz_c_off || !d->nz_c_ai || !d->nz_c_re || !d->nz_c_im ||
        !d->active_spinors)
        return 0;
    const size_t n = (size_t)d->n_active_spinors;
    const size_t nprim = (size_t)d->n_prims;
    if (nprim > SIZE_MAX / 4u / n || nprim * 4u * n > SIZE_MAX / sizeof(double)) return 0;
    const size_t count = nprim * 4u * n;
    double *re = (double *)calloc(count, sizeof(double));
    double *im = (double *)calloc(count, sizeof(double));
    if (!re || !im) {
        free(re); free(im);
        return 0;
    }
    for (int32_t mu = 0; mu < d->n_prims; ++mu) {
        const int32_t component = d->prim_comp_base[mu] == 0u ? 0 : 2;
        for (int32_t spin = 0; spin < 2; ++spin) {
            const size_t row = (size_t)mu * 2u + (size_t)spin;
            for (size_t k = d->nz_c_off[row]; k < d->nz_c_off[row + 1u]; ++k) {
                const int32_t orbital = d->nz_c_ai[k];
                if (orbital < 0 || orbital >= d->n_active_spinors) {
                    free(re); free(im);
                    return 0;
                }
                const size_t dst = ((size_t)mu * 4u + (size_t)(component + spin)) * n + (size_t)orbital;
                re[dst] = d->nz_c_re[k];
                im[dst] = d->nz_c_im[k];
            }
        }
    }
    memset(span, 0, sizeof(*span));
    span->n_primitives = d->n_prims;
    span->n_spinors = d->n_active_spinors;
    span->terms = d->terms;
    span->coefficient_re = re;
    span->coefficient_im = im;
    span->positive_energy = 1;
    span->fixed_projector = 1;
    span->kinetic_balance = AIM_4C_KB_RKB;
    span->c_light = d->c_light;
    span->orthonormal_tolerance = 2e-8;
    span->n_kramers_pairs = d->n_active_spinors / 2;
    *re_out = re;
    *im_out = im;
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
                    const size_t prqs = (((size_t)p * (size_t)n + (size_t)r) * (size_t)n + (size_t)q) * (size_t)n + (size_t)s;
                    const size_t pq = (size_t)p * (size_t)n + (size_t)q;
                    const size_t rs = (size_t)r * (size_t)n + (size_t)s;
                    const size_t ps = (size_t)p * (size_t)n + (size_t)s;
                    const size_t rq = (size_t)r * (size_t)n + (size_t)q;
                    const double gamma_re = d->d_re[pq] * d->d_re[rs] - d->d_im[pq] * d->d_im[rs] -
                                            d->d_re[ps] * d->d_re[rq] + d->d_im[ps] * d->d_im[rq];
                    const double gamma_im = d->d_re[pq] * d->d_im[rs] + d->d_im[pq] * d->d_re[rs] -
                                            d->d_re[ps] * d->d_im[rq] - d->d_im[ps] * d->d_re[rq];
                    energy += 0.25 * (op->g_re[prqs] * gamma_re - op->g_im[prqs] * gamma_im);
                }
    return energy;
}

static double determinant_one_body(const aim_4c_spinor_integrals *op, const aim_wfx_4c_density *d)
{
    const int32_t n = op->n_spinors;
    double energy = 0.0;
    for (int32_t p = 0; p < n; ++p)
        for (int32_t q = 0; q < n; ++q) {
            const size_t pq = (size_t)p * (size_t)n + (size_t)q;
            const size_t qp = (size_t)q * (size_t)n + (size_t)p;
            energy += d->d_re[pq] * op->h_re[qp] - d->d_im[pq] * op->h_im[qp];
        }
    return energy;
}

static double nuclear_repulsion(const aim_wfx_4c_density *d)
{
    double value = 0.0;
    for (int32_t a = 0; a < d->n_atoms; ++a)
        for (int32_t b = 0; b < a; ++b) {
            const double dx = d->atom_xyz[3 * a] - d->atom_xyz[3 * b];
            const double dy = d->atom_xyz[3 * a + 1] - d->atom_xyz[3 * b + 1];
            const double dz = d->atom_xyz[3 * a + 2] - d->atom_xyz[3 * b + 2];
            value += d->atomic_Z[a] * d->atomic_Z[b] / hypot(hypot(dx, dy), dz);
        }
    return value;
}

int main(void)
{
    int32_t status = AIM_OK;
    aim_wfx_4c_density *d = aim_wfx_4c_density_load_state(
        AIM_SOURCE_DIR "/tests/data/tilted_gaussian_pair_4c.wfx", 1, "CI_UNRELAXED", &status);
    CHECK(d && status == AIM_OK, "load synthetic four-component determinant fixture: status=%d", status);
    if (!d) return 1;
    CHECK(d->n_active_spinors == 2 && fabs(d->electron_count - 2.0) < 1e-12,
          "two occupied Kramers spinors, n=%d N=%.15g", d->n_active_spinors, d->electron_count);
    if (d->n_active_spinors != 2) {
        aim_wfx_4c_density_destroy(d);
        return 1;
    }

    double *span_re = NULL, *span_im = NULL;
    aim_4c_spinor_span span;
    CHECK(make_span(d, &span_re, &span_im, &span), "materialize split-complex spinor span");
    if (!span_re || !span_im) {
        aim_wfx_4c_density_destroy(d);
        return 1;
    }
    const int32_t partner[2] = {1, 0};
    const double phase_re[2] = {1.0, -1.0};
    const double phase_im[2] = {0.0, 0.0};
    span.time_reverse_partner = partner;
    span.time_reverse_phase_re = phase_re;
    span.time_reverse_phase_im = phase_im;
    span.source_spinor_index = d->active_spinors;
    span.span_source = "synthetic Kramers determinant fixture";

    aim_wfn molecule;
    memset(&molecule, 0, sizeof(molecule));
    molecule.n_atoms = d->n_atoms;
    molecule.atomic_Z = d->atomic_Z;
    molecule.nuclear_zeta = d->nuclear_zeta;
    molecule.atom_xyz = d->atom_xyz;

    aim_4c_spinor_integrals dc, dcg, dcb;
    memset(&dc, 0, sizeof(dc)); memset(&dcg, 0, sizeof(dcg)); memset(&dcb, 0, sizeof(dcb));
    CHECK(aim_4c_spinor_integrals_build(&molecule, &span, AIM_4C_MOL_OPERATOR_DC, &dc) == AIM_OK,
          "build exact no-pair DC matrix in the supplied span");
    CHECK(aim_4c_spinor_integrals_build(&molecule, &span, AIM_4C_MOL_OPERATOR_DCG, &dcg) == AIM_OK,
          "build exact no-pair DCG matrix in the supplied span");
    CHECK(aim_4c_spinor_integrals_build(&molecule, &span, AIM_4C_MOL_OPERATOR_DCB, &dcb) == AIM_OK,
          "build exact no-pair DCB matrix in the supplied span");

    if (dc.h_re && dc.g_re && dcg.h_re && dcg.g_re && dcb.h_re && dcb.g_re) {
        CHECK(dc.fixed_projector_rank == 2 && dc.positive_energy_asserted && dc.normalization_verified &&
              dc.kinetic_balance == AIM_4C_KB_RKB && dc.n_kramers_pairs == 1 &&
              dc.time_reverse_partner[0] == 1 && dc.time_reverse_partner[1] == 0,
              "record fixed positive-energy RKB projector, normalization, and Kramers map");
        CHECK(dc.source_spinor_index && dc.source_spinor_index[0] == d->active_spinors[0] &&
              dc.source_spinor_index[1] == d->active_spinors[1],
              "preserve original WFX spinor indices in the local operator-column order");
        CHECK(determinant_one_body(&dc, d) == determinant_one_body(&dcg, d),
              "DC and DCG share exactly the same one-electron operator");

        /* Independent one-electron molecular reference on a one-electron
         * determinant in the same synthetic spinor span. */
        aim_wfx_4c_density one = *d;
        one.nz_ai_p = (int32_t *)calloc(1u, sizeof(int32_t));
        one.nz_ai_q = (int32_t *)calloc(1u, sizeof(int32_t));
        one.nz_re = (double *)calloc(1u, sizeof(double));
        one.nz_im = (double *)calloc(1u, sizeof(double));
        one.n_nz = 1u;
        one.electron_count = 1.0;
        one.rdm_trace = 1.0;
        if (one.nz_ai_p && one.nz_ai_q && one.nz_re && one.nz_im) {
            one.nz_ai_p[0] = 0; one.nz_ai_q[0] = 0; one.nz_re[0] = 1.0;
            double ref_n = 0.0, ref_t = 0.0, ref_vne = 0.0, dipole[3] = {0.0, 0.0, 0.0};
            CHECK(aim_4c_mol_ref_1e(NULL, &one, &ref_n, &ref_t, &ref_vne, dipole) == AIM_OK &&
                  close_scaled(dc.h_re[0], ref_t + ref_vne, 2e-8, 2e-9),
                  "one-electron h00 %.15g vs molecular reference %.15g", dc.h_re[0], ref_t + ref_vne);
        } else {
            CHECK(0, "allocate one-electron determinant RDM");
        }
        free(one.nz_ai_p); free(one.nz_ai_q); free(one.nz_re); free(one.nz_im);

        const double vnn = nuclear_repulsion(d);
        double ref_dc = 0.0, ref_dcg = 0.0, ref_dcb = 0.0;
        const int32_t rdc = aim_4c_mol_ref_energy(NULL, d, AIM_4C_BIE_COULOMB, &ref_dc);
        const int32_t rdcg = aim_4c_mol_ref_energy(NULL, d, AIM_4C_BIE_GAUNT, &ref_dcg);
        const int32_t rdcb = aim_4c_mol_ref_energy(NULL, d, AIM_4C_BIE_BREIT, &ref_dcb);
        const double e_dc = determinant_one_body(&dc, d) + determinant_two_body(&dc, d);
        const double e_dcg = determinant_one_body(&dcg, d) + determinant_two_body(&dcg, d);
        const double e_dcb = determinant_one_body(&dcb, d) + determinant_two_body(&dcb, d);
        CHECK(rdc == AIM_OK && close_scaled(e_dc, ref_dc - vnn, 3e-8, 3e-9),
              "two-electron determinant DC %.15g vs molecular reference %.15g", e_dc, ref_dc - vnn);
        CHECK(rdcg == AIM_OK && close_scaled(e_dcg, ref_dcg - vnn, 3e-8, 3e-9),
              "two-electron determinant DCG %.15g vs molecular reference %.15g", e_dcg, ref_dcg - vnn);
        CHECK(rdcb == AIM_OK && close_scaled(e_dcb, ref_dcb - vnn, 3e-8, 3e-9),
              "two-electron determinant DCB %.15g vs molecular reference %.15g", e_dcb, ref_dcb - vnn);

        /* A complex unitary rotation removes the explicit Kramers metadata
         * while preserving the positive-energy two-spinor subspace and its
         * closed-shell determinant. This exercises the split-complex DCB
         * tensor and its antisymmetrized 1/4 contraction. */
        const size_t coefficient_count = (size_t)span.n_primitives * 4u * (size_t)span.n_spinors;
        double *rot_re = (double *)calloc(coefficient_count, sizeof(double));
        double *rot_im = (double *)calloc(coefficient_count, sizeof(double));
        CHECK(rot_re && rot_im, "allocate complex-rotated spinor coefficients");
        if (rot_re && rot_im) {
            const double inv_sqrt2 = 1.0 / sqrt(2.0);
            for (int32_t primitive = 0; primitive < span.n_primitives; ++primitive)
                for (int32_t component = 0; component < 4; ++component) {
                    const size_t c0 = ((size_t)primitive * 4u + (size_t)component) * 2u;
                    const double a_re = span.coefficient_re[c0], a_im = span.coefficient_im[c0];
                    const double b_re = span.coefficient_re[c0 + 1u], b_im = span.coefficient_im[c0 + 1u];
                    rot_re[c0] = inv_sqrt2 * (a_re - b_im);
                    rot_im[c0] = inv_sqrt2 * (a_im + b_re);
                    rot_re[c0 + 1u] = inv_sqrt2 * (b_re - a_im);
                    rot_im[c0 + 1u] = inv_sqrt2 * (b_im + a_re);
                }
            aim_4c_spinor_span rotated = span;
            aim_4c_spinor_integrals rotated_dcb;
            memset(&rotated_dcb, 0, sizeof(rotated_dcb));
            rotated.coefficient_re = rot_re;
            rotated.coefficient_im = rot_im;
            rotated.n_kramers_pairs = 0;
            rotated.time_reverse_partner = NULL;
            rotated.time_reverse_phase_re = NULL;
            rotated.time_reverse_phase_im = NULL;
            rotated.source_spinor_index = NULL;
            rotated.span_source = "complex unitary rotation of synthetic determinant fixture";
            CHECK(aim_4c_spinor_integrals_build(&molecule, &rotated, AIM_4C_MOL_OPERATOR_DCB,
                                                 &rotated_dcb) == AIM_OK,
                  "build DCB in an arbitrary complex-rotated positive-energy span");
            if (rotated_dcb.h_re && rotated_dcb.g_re) {
                const double rotated_energy = determinant_one_body(&rotated_dcb, d) +
                                              determinant_two_body(&rotated_dcb, d);
                CHECK(close_scaled(rotated_energy, ref_dcb - vnn, 3e-8, 3e-9),
                      "complex-rotated DCB determinant %.15g vs molecular reference %.15g",
                      rotated_energy, ref_dcb - vnn);
            }
            aim_4c_spinor_integrals_free(&rotated_dcb);
        }
        free(rot_re); free(rot_im);
    }

    aim_4c_spinor_integrals_free(&dc);
    aim_4c_spinor_integrals_free(&dcg);
    aim_4c_spinor_integrals_free(&dcb);
    free(span_re); free(span_im);
    aim_wfx_4c_density_destroy(d);
    if (g_fail) return 1;
    puts("PASS: exact DC/DCG/DCB spinor operator matrices contract to the independent molecular reference");
    return 0;
}
