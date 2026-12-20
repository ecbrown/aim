/*
 * test_h4_coulomb_explosion.c — Compact H4^3+ space/spacetime research anchor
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

int main(void)
{
    if (aim_test_experimental_skipped("H4^3+ Coulomb-explosion anchor; set AIM_RUN_EXPERIMENTAL=1 to run"))
        return aim_test_status(0);

    printf("H4^3+ experimental anchor; compact reference only, no full nuclear-wavepacket reproduction\n");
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
    aim_ctx_destroy(ctx);

    printf("scope: validates compact source Hessian/orbit records and a native clamped center control; it does not "
           "reproduce the Born-Huang Coulomb-explosion wavepacket, swept-cusp field, or all five 4D signatures.\n");
    if (failures) fprintf(stderr, "FAIL: %d H4^3+ anchor checks failed\n", failures);
    else printf("PASS: H4^3+ source anchor and native clamped center controls\n");
    return failures ? 1 : 0;
}
