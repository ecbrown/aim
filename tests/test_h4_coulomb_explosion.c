/*
 * test_h4_coulomb_explosion.c — Compact H4 Coulomb-explosion research family
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_skip.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

static const char h4_source_path[] = "docs/h4-explode/scene-tetra.json";
static const char h4_source_url[] = "https://ericcbrown.com/QTAIM/h4-explode/scene-tetra.json";
static const char h4_source_sha256[] = "9b8848065277174b5f567b1e8d6dccc6170b35fe95c2e4c5d8867dd41f7f927a";
static const char h4_source_level[] =
    "one-electron Td-projected Slater basis (1s..5f on each proton, multi-start optimized) + "
    "1D Td breathing wavepacket (split-operator, h = 0.0125 bohr) + Born-Huang density with "
    "kink-rule swept-cusp quadrature + Breit-Pauli and DIRAC (.ONESYS)";

typedef struct h4_spatial_reference {
    double edge_bohr;
    int32_t n, b, r, c;
} h4_spatial_reference;

typedef struct h4_event_reference {
    const char *axis;
    double time_au;
    int32_t multiplicity;
    int32_t transverse_singular_negative;
    int32_t expected_rank;
    int32_t expected_signature;
    double zt[4];
    double finite_eigenvalues[2];
} h4_event_reference;

static const h4_spatial_reference h4_spatial[] = {
    {0.5, 1, 0, 0, 0},
    {2.0, 5, 4, 0, 0},
    {8.0, 4, 6, 4, 1},
};

/* The smooth centre event has two finite transverse curvatures and the mixed (z,t) block.
 * Vertex events below have a finite (z,t) block but two transverse -infinity cusp limits. */
static const double h4_smooth_center_hessian[16] = {
    -7.109049576996654, 0.0, 0.0, 0.0,
    0.0, -7.109049576996645, 0.0, 0.0,
    0.0, 0.0, -7.109049576996645, -2.886333315028250e-34,
    0.0, 0.0, -2.886333315028250e-34, -0.009450639540913543,
};

static const h4_event_reference h4_events[] = {
    {"centre", 0.0, 1, 0, 4, -4,
     {-7.109049576996645, -2.886333315028250e-34, -2.886333315028250e-34, -0.009450639540913543},
     {-7.109049576996645, -0.009450639540913543}},
    {"vertex", 93.09608755428849, 4, 2, 4, -2,
     {-0.4224288567207799, 0.014469711193649561, 0.014469711193649561, -0.0004802429390127202},
     {-0.42292447844887593, 0.000015378789083363566}},
    {"vertex", 166.2929727281521, 4, 2, 4, -4,
     {-0.2661875023531258, 0.009124777679330901, 0.009124777679330901, -0.00031633731421435433},
     {-0.2665002994391431, -0.0000035402281970604876}},
};

static int failures;

static void check(int ok, const char *what)
{
    if (!ok) {
        fprintf(stderr, "FAIL: %s\n", what);
        ++failures;
    }
}

static int close_relative(double a, double b, double tol)
{
    return isfinite(a) && isfinite(b) && fabs(a - b) <= tol * fmax(1.0, fmax(fabs(a), fabs(b)));
}

static int check_spatial_reference(void)
{
    int distinct = 0;
    for (size_t i = 0; i < sizeof(h4_spatial) / sizeof(h4_spatial[0]); ++i) {
        const h4_spatial_reference *ref = &h4_spatial[i];
        const int32_t chi = ref->n - ref->b + ref->r - ref->c;
        char label[128];
        (void)snprintf(label, sizeof(label), "reference topology at a=%.2f obeys Euler closure", ref->edge_bohr);
        check(chi == 1, label);
        int is_new = 1;
        for (size_t j = 0; j < i; ++j)
            if (ref->n == h4_spatial[j].n && ref->b == h4_spatial[j].b &&
                ref->r == h4_spatial[j].r && ref->c == h4_spatial[j].c)
                is_new = 0;
        distinct += is_new;
        printf("reference spatial topology a=%.2f bohr: (n,b,r,c)=(%d,%d,%d,%d), chi=%d\n",
               ref->edge_bohr, (int)ref->n, (int)ref->b, (int)ref->r, (int)ref->c, (int)chi);
    }
    check(distinct == 3, "source fixture retains three distinct spatial topology regimes");
    return distinct;
}

static void check_event_reference(void)
{
    int32_t total_events = 0;
    int32_t centre_orbits = 0, vertex_orbits = 0;
    int32_t inertia[4] = {0, 0, 0, 0};
    int32_t rc = aim_symmetric_inertia(4, h4_smooth_center_hessian, NULL, 0.0, inertia);
    check(rc == AIM_OK && inertia[0] == 0 && inertia[1] == 4 && inertia[2] == 0 && inertia[3] == 0,
          "finite smooth t=0 centre Hessian has four decided negative directions");
    const int32_t smooth_rank = inertia[0] + inertia[1];
    const int32_t smooth_signature = inertia[0] - inertia[1];
    check(smooth_rank == h4_events[0].expected_rank && smooth_signature == h4_events[0].expected_signature,
          "AIM 4x4 inertia agrees with the finite smooth centre event reference");
    int32_t rank_sig[2] = {0, 0};
    rc = aim_spacetime_sylvester_4d(h4_smooth_center_hessian, 0.0, rank_sig);
    check(rc == AIM_OK && rank_sig[0] == smooth_rank && rank_sig[1] == smooth_signature,
          "AIM spacetime Sylvester wrapper agrees with the direct 4x4 inertia");
    printf("event orbit centre t=0 au: finite 4x4 Hessian inertia=(%d positive,%d negative), type=(%d,%+d)\n",
           (int)inertia[0], (int)inertia[1], (int)smooth_rank, (int)smooth_signature);

    for (size_t i = 0; i < sizeof(h4_events) / sizeof(h4_events[0]); ++i) {
        const h4_event_reference *event = &h4_events[i];
        total_events += event->multiplicity;
        if (event->transverse_singular_negative == 0) {
            ++centre_orbits;
            continue;
        }
        ++vertex_orbits;
        int32_t finite[4] = {0, 0, 0, 0};
        rc = aim_symmetric_inertia(2, event->zt, NULL, 0.0, finite);
        check(rc == AIM_OK && finite[2] == 0 && finite[3] == 0,
              "finite longitudinal/time block has decided 2x2 inertia");
        const int32_t limit_positive = finite[0];
        const int32_t limit_negative = finite[1] + event->transverse_singular_negative;
        const int32_t limit_rank = limit_positive + limit_negative;
        const int32_t limit_signature = limit_positive - limit_negative;
        check(limit_rank == event->expected_rank && limit_signature == event->expected_signature,
              "finite longitudinal/time inertia plus two singular negative cusp limits gives source classification");

        const double trace = event->zt[0] + event->zt[3];
        const double gap = sqrt((event->zt[0] - event->zt[3]) * (event->zt[0] - event->zt[3]) +
                                4.0 * event->zt[1] * event->zt[2]);
        const double eig_lo = 0.5 * (trace - gap);
        const double eig_hi = 0.5 * (trace + gap);
        check(close_relative(eig_lo, event->finite_eigenvalues[0], 2e-12) &&
                  close_relative(eig_hi, event->finite_eigenvalues[1], 2e-12),
              "mixed longitudinal/time block eigenvalues match the compact source reference");
        printf("event orbit %s t=%.12g au multiplicity=%d: finite z/t inertia=(%d positive,%d negative); "
               "transverse=(-inf,-inf), singular limiting inertia=(%d positive,%d negative), type=(%d,%+d)\n",
               event->axis, event->time_au, (int)event->multiplicity, (int)finite[0], (int)finite[1],
               (int)limit_positive, (int)limit_negative, (int)limit_rank, (int)limit_signature);
    }
    check(centre_orbits == 1 && vertex_orbits == 2 && total_events == 9,
          "reference has three event orbits and nine symmetry-related events");
    printf("reference spacetime census: %d event orbits, %d events (one centre + two fourfold vertex orbits)\n",
           (int)(centre_orbits + vertex_orbits), (int)total_events);
}

static void make_tetrahedron(double edge, double xyz[12])
{
    const double s = edge / (2.0 * sqrt(2.0));
    const double vertices[12] = {s, s, s, s, -s, -s, -s, s, -s, -s, -s, s};
    memcpy(xyz, vertices, sizeof(vertices));
}

static void check_tetrahedral_density_orbit(const aim_wfn *wfn, double edge)
{
    static const int32_t permutation[6][3] = {
        {0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0},
    };
    const double s = edge / (2.0 * sqrt(2.0));
    const double probe[3] = {1.13 * s, 0.91 * s, 1.07 * s};
    double reference = NAN, worst_relative = 0.0;
    int32_t operations = 0;
    for (int32_t p = 0; p < 6; ++p) {
        for (int32_t mask = 0; mask < 8; ++mask) {
            const double sign[3] = {(mask & 1) ? -1.0 : 1.0,
                                    (mask & 2) ? -1.0 : 1.0,
                                    (mask & 4) ? -1.0 : 1.0};
            if (sign[0] * sign[1] * sign[2] != 1.0) continue;
            double xyz[3] = {sign[0] * probe[permutation[p][0]],
                             sign[1] * probe[permutation[p][1]],
                             sign[2] * probe[permutation[p][2]]};
            double density[1] = {0.0};
            int32_t imprecise = 0;
            const int32_t rc = aim_eval_density_jet(wfn, xyz, 0, density, NULL, NULL, &imprecise);
            check(rc == AIM_OK && imprecise == 0 && density[0] > 0.0 && isfinite(density[0]),
                  "native tetrahedral symmetry orbit density evaluates precisely");
            if (operations == 0) reference = density[0];
            const double relative = fabs(density[0] - reference) / fmax(fabs(reference), 1e-300);
            worst_relative = fmax(worst_relative, relative);
            ++operations;
        }
    }
    check(operations == 24, "complete 24-element tetrahedral point group was sampled");
    check(worst_relative <= 2e-9, "native one-electron density is invariant over the full Td orbit");
    printf("native clamped density edge=%.2f bohr: 24 Td-related probes, maximum relative density spread %.3e\n",
           edge, worst_relative);
}

static void check_native_center(aim_ctx *ctx, double edge, int32_t expected_signature, const char *label)
{
    const double nuclear_charge[4] = {1.0, 1.0, 1.0, 1.0};
    const double centre[3] = {0.0, 0.0, 0.0};
    double xyz[12];
    make_tetrahedron(edge, xyz);
    aim_wfn *wfn = aim_wfn_from_geometry(ctx, 4, nuclear_charge, xyz, 3, 2, NULL);
    char message[160];
    (void)snprintf(message, sizeof(message), "%s native one-electron tetrahedral wavefunction builds", label);
    check(wfn != NULL, message);
    if (!wfn) return;

    double density_jet[AIM_AO_JET_NCOMP(2)] = {0.0};
    double density_bound[AIM_AO_JET_NCOMP(2)] = {0.0};
    int32_t imprecise = 0;
    int32_t rc = aim_eval_density_jet(wfn, centre, 2, density_jet, density_bound, NULL, &imprecise);
    check((rc == AIM_OK || rc == AIM_ERR_PRECISION) && (imprecise & 0x5) == 0,
          "native centre density and second derivatives remain precise");
    if ((rc != AIM_OK && rc != AIM_ERR_PRECISION) || (imprecise & 0x5) != 0) {
        aim_wfn_destroy(wfn);
        return;
    }
    const int32_t ix[9] = {
        AIM_AO_JET_INDEX(2, 0, 0), AIM_AO_JET_INDEX(1, 1, 0), AIM_AO_JET_INDEX(1, 0, 1),
        AIM_AO_JET_INDEX(1, 1, 0), AIM_AO_JET_INDEX(0, 2, 0), AIM_AO_JET_INDEX(0, 1, 1),
        AIM_AO_JET_INDEX(1, 0, 1), AIM_AO_JET_INDEX(0, 1, 1), AIM_AO_JET_INDEX(0, 0, 2),
    };
    double hessian[9], error[9], hscale = 0.0, asymmetry = 0.0;
    for (int32_t i = 0; i < 9; ++i) {
        hessian[i] = density_jet[ix[i]];
        error[i] = density_bound[ix[i]];
        if (i == 0 || i == 4 || i == 8) hscale = fmax(hscale, fabs(hessian[i]));
    }
    for (int32_t i = 0; i < 3; ++i) {
        for (int32_t j = 0; j < 3; ++j) {
            const double want = (i == j) ? hessian[0] : 0.0;
            asymmetry = fmax(asymmetry, fabs(hessian[3 * i + j] - want));
        }
    }
    check(hscale > 0.0 && asymmetry <= 2e-8 * hscale,
          "native centre Hessian is isotropic under the tetrahedral A1 density");
    int32_t inertia[4] = {0, 0, 0, 0};
    rc = aim_symmetric_inertia(3, hessian, error, 0.0, inertia);
    const int32_t rank = inertia[0] + inertia[1];
    const int32_t signature = inertia[0] - inertia[1];
    check(rc == AIM_OK && rank == 3 && inertia[2] == 0 && inertia[3] == 0 &&
              signature == expected_signature,
          "native compact/expanded centre curvature has the expected full-rank signature");
    printf("native code-test basis centre edge=%.2f bohr: rho=%.9g, inertia=(%d positive,%d negative), "
           "type=(%d,%+d), reference=%s\n",
           edge, density_jet[0], (int)inertia[0], (int)inertia[1], (int)rank, (int)signature, label);
    check_tetrahedral_density_orbit(wfn, edge);
    aim_wfn_destroy(wfn);
}

static void check_h4_two_electron_rdm(const aim_wfn *wfn, double energy_ha,
                                      double energy_closure_ha, int32_t expected_mo)
{
    aim_rdm_archive *archive = NULL;
    aim_rdm_state state = {0};
    aim_rdm_record one = {0}, pair = {0};
    int ok = 1;
    if (!wfn || aim_wfn_rdm_archive_copy(wfn, &archive) != AIM_OK || !archive) {
        check(0, "H4^2+ singlet exports its exact native FCI RDM archive");
        aim_rdm_archive_destroy(archive);
        return;
    }
    check(aim_rdm_archive_state_count(archive) == 1u && aim_rdm_archive_record_count(archive) == 2u,
          "H4^2+ singlet archive has one resolved state and rank-1/rank-2 records");
    if (aim_rdm_archive_state_count(archive) != 1u || aim_rdm_archive_record_count(archive) != 2u) {
        aim_rdm_archive_destroy(archive);
        return;
    }
    if (aim_rdm_archive_state_info(archive, 0u, &state) != AIM_OK ||
        aim_rdm_archive_record_info(archive, 0u, &one) != AIM_OK ||
        aim_rdm_archive_record_info(archive, 1u, &pair) != AIM_OK) {
        check(0, "H4^2+ singlet RDM archive metadata is readable");
        aim_rdm_archive_destroy(archive);
        return;
    }
    ok = state.state_id == 0 && state.selected && state.solved && state.converged &&
         state.has_energy && fabs(state.energy - energy_ha) < 1e-12 && state.has_spin_projection &&
         fabs(state.spin_projection) < 1e-12 && !state.has_multiplicity &&
         state.method && strcmp(state.method, "native_real_FCI") == 0;
    check(ok, "H4^2+ archive preserves the selected native M_S=0 FCI state identity");

    ok = one.rank == 1u && one.n_axes == 2u && pair.rank == 2u && pair.n_axes == 4u &&
         one.dimensions && pair.dimensions &&
         one.value_count == (size_t)expected_mo * (size_t)expected_mo &&
         pair.value_count == one.value_count * one.value_count && one.real_values && pair.real_values &&
         one.has_trace && pair.has_trace && one.trace_verified && pair.trace_verified &&
         fabs(one.trace_real - 2.0) < 1e-8 && fabs(one.trace_imag) < 1e-12 &&
         fabs(pair.trace_real - 2.0) < 1e-8 && fabs(pair.trace_imag) < 1e-12 &&
         pair.source_index_convention &&
         strcmp(pair.source_index_convention, "chemist_spin_summed_spatial_pqrs.v1") == 0 &&
         pair.source_axis_permutation && pair.source_axis_permutation[0] == 0u &&
         pair.source_axis_permutation[1] == 2u && pair.source_axis_permutation[2] == 1u &&
         pair.source_axis_permutation[3] == 3u;
    for (size_t axis = 0u; ok && axis < 2u; ++axis)
        ok = one.dimensions[axis] == (uint64_t)expected_mo;
    for (size_t axis = 0u; ok && axis < 4u; ++axis)
        ok = pair.dimensions[axis] == (uint64_t)expected_mo;
    check(ok, "H4^2+ singlet stores dense spatial RDMs with the declared chemist-to-canonical axis map");
    if (!ok) {
        aim_rdm_archive_destroy(archive);
        return;
    }

    double purity = 0.0;
    double worst_contraction = 0.0;
    double raw_trace_one = 0.0;
    double raw_trace_pair = 0.0;
    double maximum_imaginary_value = 0.0;
    int tensors_finite = 1;
    const size_t n = (size_t)expected_mo;
    for (size_t i = 0u; i < one.value_count; ++i) {
        if (!isfinite(one.real_values[i]) || (one.imag_values && !isfinite(one.imag_values[i]))) tensors_finite = 0;
        if (one.imag_values && isfinite(one.imag_values[i]))
            maximum_imaginary_value = fmax(maximum_imaginary_value, fabs(one.imag_values[i]));
    }
    for (size_t i = 0u; i < pair.value_count; ++i) {
        if (!isfinite(pair.real_values[i]) || (pair.imag_values && !isfinite(pair.imag_values[i]))) tensors_finite = 0;
        if (pair.imag_values && isfinite(pair.imag_values[i]))
            maximum_imaginary_value = fmax(maximum_imaginary_value, fabs(pair.imag_values[i]));
    }
    for (size_t p = 0u; p < n; ++p) {
        for (size_t q = 0u; q < n; ++q) {
            purity += one.real_values[p * n + q] * one.real_values[q * n + p];
            if (p == q) raw_trace_one += one.real_values[p * n + q];
            double contraction = 0.0;
            for (size_t r = 0u; r < n; ++r) {
                const size_t index = ((p * n + r) * n + q) * n + r;
                contraction += pair.real_values[index];
            }
            const double expected = one.real_values[p * n + q];
            if (p == q) raw_trace_pair += contraction;
            worst_contraction = fmax(worst_contraction,
                                     fabs(contraction - expected) / fmax(1.0, fabs(expected)));
        }
    }
    check(worst_contraction <= 1e-8,
          "H4^2+ spin-summed 2-RDM contracts to (N-1) times its 1-RDM");
    check(fabs(raw_trace_one - 2.0) <= 1e-8 && fabs(raw_trace_pair - 2.0) <= 1e-8,
          "H4^2+ raw tensor values have traces N and N(N-1)");
    check(tensors_finite, "H4^2+ native 1-/2-RDM entries are finite");
    check(maximum_imaginary_value <= 1e-14,
          "real scalar FCI control exports a real 1-/2-RDM");
    check(purity < 4.0 - 1e-6,
          "H4^2+ singlet 1-RDM is non-idempotent and records genuine finite-space correlation");

    double e_one = NAN, e_two = NAN, e_core = NAN, archived_error = NAN;
    const int terms = pair.label
        ? sscanf(pair.label,
                 "exact full-state pair density; E1=%lf Ha; E2=%lf Ha; Ecore=%lf Ha; |Econtract-EFCI|=%lf Ha",
                 &e_one, &e_two, &e_core, &archived_error)
        : 0;
    check(terms == 4 && isfinite(e_one) && isfinite(e_two) && isfinite(e_core) &&
              isfinite(archived_error) && archived_error <= 1e-11 &&
              fabs((e_one + e_two + e_core) - energy_ha) <= 1e-11 &&
              isfinite(energy_closure_ha) && energy_closure_ha <= 1e-11,
          "H4^2+ 1-/2-RDM energy terms close independently to the native FCI eigenvalue");
    printf("H4^2+ exact singlet RDM: trace(P1)=%.12g trace(P2)=%.12g, max contraction residual=%.3e, "
           "purity=%.12g, energy closure=%.3e Ha\n",
           raw_trace_one, raw_trace_pair, worst_contraction, purity, energy_closure_ha);
    aim_rdm_archive_destroy(archive);
}

static void check_h4_correlated_stage(aim_ctx *ctx)
{
    static const double singlet_reference_ha = -0.8965752331241776;
    static const double triplet_reference_ha = -0.31121731625978555;
    static const double reference_tolerance_ha = 5e-9;
    /* These normalized-primitive STO-3G values match the independent PySCF/ChronusQ H4 controls exactly. */
    static const double sto3g_exponents[12] = {
        3.42525091, 0.62391373, 0.16885540,
        3.42525091, 0.62391373, 0.16885540,
        3.42525091, 0.62391373, 0.16885540,
        3.42525091, 0.62391373, 0.16885540,
    };
    static const double sto3g_coefficients[12] = {
        0.15432897, 0.53532814, 0.44463454,
        0.15432897, 0.53532814, 0.44463454,
        0.15432897, 0.53532814, 0.44463454,
        0.15432897, 0.53532814, 0.44463454,
    };
    static const int32_t shell_atom[4] = {0, 1, 2, 3};
    static const int32_t shell_l[4] = {0, 0, 0, 0};
    static const int32_t shell_nprim[4] = {3, 3, 3, 3};
    static const double zero_occupation[1] = {0.0};
    static const double template_orbital[4] = {1.0, 0.0, 0.0, 0.0};
    const double nuclear_charge[4] = {1.0, 1.0, 1.0, 1.0};
    double xyz[12];
    make_tetrahedron(2.0, xyz);

    aim_wfn *basis_template = aim_wfn_create_gto(
        4, nuclear_charge, xyz, 4, shell_atom, shell_l, shell_nprim,
        sto3g_exponents, sto3g_coefficients, 0, 1, 1, zero_occupation, template_orbital);
    check(basis_template != NULL, "matched four-center STO-3G template basis constructs");
    if (!basis_template) return;

    aim_fci_config cfg;
    aim_fci_config_default(&cfg);
    cfg.basis_name = "sto-3g";
    cfg.template_basis_wfn = basis_template;
    cfg.net_charge = 2;
    /* FCI's multiplicity selector chooses the fixed M_S determinant sector. The ordering against M_S=1 below
     * identifies total S=0 without interpreting that selector as a total-spin label. */
    cfg.multiplicity = 1;
    cfg.n_roots = 2;
    aim_fci_result singlet = {0};
    const int32_t singlet_rc = aim_run_fci(ctx, 4, nuclear_charge, NULL, xyz, &cfg, &singlet);
    check(singlet_rc == AIM_OK, "native H4^2+ STO-3G M_S=0 full-space FCI runs");
    if (singlet_rc != AIM_OK) {
        aim_fci_result_free(&singlet);
        aim_wfn_destroy(basis_template);
        return;
    }
    check(singlet.n_mo == 4 && singlet.n_alpha == 1 && singlet.n_beta == 1 &&
              singlet.n_det == 16 && singlet.n_roots == 2 && singlet.energies_ha &&
              singlet.root_wfn && singlet.root_wfn[0],
          "H4^2+ singlet control spans all four STO-3G orbitals and 16 M_S=0 determinants");
    if (!singlet.energies_ha || !singlet.root_wfn || !singlet.root_wfn[0] || singlet.n_mo != 4) {
        aim_fci_result_free(&singlet);
        aim_wfn_destroy(basis_template);
        return;
    }
    check(fabs(singlet.energies_ha[0] - singlet_reference_ha) <= reference_tolerance_ha,
          "H4^2+ native singlet energy matches the independent finite STO-3G PySCF/ChronusQ reference");
    check(isfinite(singlet.energies_ha[1]) && singlet.energies_ha[1] > singlet.energies_ha[0],
          "H4^2+ M_S=0 FCI roots have ordered energies");
    check_h4_two_electron_rdm(singlet.root_wfn[0], singlet.energies_ha[0],
                              singlet.two_rdm_energy_err_ha, singlet.n_mo);
    check_tetrahedral_density_orbit(singlet.root_wfn[0], 2.0);
    printf("H4^2+ identification: singlet ground by complete M_S-sector ordering; its scalar charge density agrees over "
           "a 24-operation Td probe orbit (sample-level A1 witness). FCI diagonalized every determinant in each requested "
           "M_S sector.\n");

    cfg.multiplicity = 3;
    cfg.n_roots = 1;
    aim_fci_result triplet = {0};
    const int32_t triplet_rc = aim_run_fci(ctx, 4, nuclear_charge, NULL, xyz, &cfg, &triplet);
    check(triplet_rc == AIM_OK, "native H4^2+ M_S=1 maximum-spin FCI control runs");
    if (triplet_rc == AIM_OK) {
        check(triplet.n_mo == 4 && triplet.n_alpha == 2 && triplet.n_beta == 0 && triplet.n_det == 6 &&
                  triplet.energies_ha && isfinite(triplet.energies_ha[0]),
              "H4^2+ triplet control spans all four STO-3G orbitals and six M_S=1 determinants");
        if (triplet.energies_ha && isfinite(triplet.energies_ha[0])) {
            const double spin_gap = triplet.energies_ha[0] - singlet.energies_ha[0];
            check(spin_gap > 1e-8,
                  "the complete M_S=0 ground sector lies below the lowest M_S=1 triplet, proving a singlet ground state");
            check(fabs(triplet.energies_ha[0] - triplet_reference_ha) <= reference_tolerance_ha,
                  "H4^2+ native triplet energy matches the independent finite STO-3G PySCF/ChronusQ reference");
            printf("H4^2+ a=2 bohr STO-3G FCI: E(MS=0)=%.15f Ha, E(MS=1)=%.15f Ha, "
                   "spin-sector gap=%.6f Ha; independent finite-space references %.15f / %.15f Ha\n",
                   singlet.energies_ha[0], triplet.energies_ha[0], spin_gap,
                   singlet_reference_ha, triplet_reference_ha);
        }
    }
    aim_fci_result_free(&triplet);
    aim_fci_result_free(&singlet);
    aim_wfn_destroy(basis_template);
}

int main(void)
{
    if (aim_test_experimental_skipped("H4^3+ Coulomb-explosion anchor; set AIM_RUN_EXPERIMENTAL=1 to run"))
        return aim_test_status(0);

    printf("H4 Coulomb-explosion experimental family: H4^3+ source anchor plus a clamped H4^2+ correlated stage\n");
    printf("The H4^3+ source topology remains the primary near-exact anchor; the H4^2+ result is a compact finite-space control.\n");
    printf("source: %s\nurl: %s\nsha256: %s\nlevel: %s\n",
           h4_source_path, h4_source_url, h4_source_sha256, h4_source_level);
    printf("verify from a QTAIM checkout with: sha256sum %s\n", h4_source_path);
    (void)check_spatial_reference();
    check_event_reference();

    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx) {
        fprintf(stderr, "FAIL: cannot create the configured AIM worker pool for native one-electron center checks\n");
        return 1;
    }
    printf("native control scope: code-test Gaussian basis, one electron (H4^3+, doublet), Td-invariant clamped density; "
           "qualitative center curvature only, not the research Slater basis or full spatial topology\n");
    check_native_center(ctx, 0.9, -3, "compact reference NNA");
    check_native_center(ctx, 6.5, 3, "expanded reference cage");
    check_h4_correlated_stage(ctx);
    aim_ctx_destroy(ctx);

    printf("scope: H4^2+ is a static clamped two-electron FCI control, not a nuclear-explosion or dynamics calculation. "
           "A next H4^3+ quantum step is a symmetry-resolved breathing packet with a 4x4 electron-spacetime marginal, "
           "complemented by planar H3 and flat H4 controls. The full H4^2+ six-body ECG target has 15 internal spatial "
           "coordinates plus shared time (a 16x16 joint Hessian), with mixed-state, Jahn-Teller, and isotope sectors to "
           "resolve. The H4^3+ Born-Huang wavepacket, swept-cusp field, and all five 4D signatures are not reproduced here.\n");
    if (failures) fprintf(stderr, "FAIL: %d H4 Coulomb-explosion family checks failed\n", failures);
    else printf("PASS: H4^3+ source anchor, native center controls, and H4^2+ correlated stage\n");
    return failures ? 1 : 0;
}
