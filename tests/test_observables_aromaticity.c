/*
 * test_observables_aromaticity.c — Complete Pointwise Field Observatory, Exact AOM
 *                                  Localization/Delocalization Sum Rules, & AIM Energy-Tied
 *                                  Pyridine and Ring-Size Aromaticity Tests
 *
 * The [4], [6] and [8]annulenes are not here: their states are the complete pi space by GASSCF (the diradicals have no
 * closed-shell determinant of their symmetric geometry, and the lowest RHF determinant of the bond-alternated rings is a
 * broken-symmetry one), tested with their correlated AOM indices in tests/test_annulene_gasscf.c.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int expect(int cond, const char *msg)
{
    if (!cond) {
        fprintf(stderr, "FAIL: %s\n", msg);
        return 0;
    }
    return 1;
}

static void build_ring_annulene(
    int n_ring, double r1, double r2, double z_alt, double r_ch,
    double *Z_out, double *xyz_out)
{
    const int tot = 2 * n_ring;
    const double dtheta = (2.0 * 3.14159265358979323846) / (double)n_ring;
    /* Alternating radii when r1 != r2 represent bond alternation on polygon */
    double radius = 0.5 * (r1 + r2) / (2.0 * sin(0.5 * dtheta));
    double alt = (r2 - r1) / (r1 + r2);
    for (int k = 0; k < n_ring; ++k) {
        double th = (double)k * dtheta + ((k & 1) ? (-0.28 * alt * dtheta) : (0.28 * alt * dtheta));
        double z = (k & 1) ? z_alt : -z_alt;
        Z_out[k] = 6.0;
        xyz_out[3 * k + 0] = radius * cos(th);
        xyz_out[3 * k + 1] = radius * sin(th);
        xyz_out[3 * k + 2] = z;

        int hk = n_ring + k;
        Z_out[hk] = 1.0;
        double rh = radius + r_ch;
        xyz_out[3 * hk + 0] = rh * cos(th);
        xyz_out[3 * hk + 1] = rh * sin(th);
        xyz_out[3 * hk + 2] = 1.35 * z;
    }
    (void)tot;
}

/* Pyridine at its gas-phase experimental C2v structure (the microwave structure of Mata, Quintana and Sorensen, J. Mol. Struct. 42, 1
 * (1977), "Revised molecular structure of pyridine"): N-C2 1.338, C2-C3 1.394, C3-C4 1.392 Angstrom, the angles C6-N-C2 116.9 and N-C2-C3 123.8
 * degrees; the angles at C3 and C4 follow from the closure of the ring (118.61 and 118.28 degrees against 118.5 and 118.4 measured);
 * C-H 1.08 Angstrom on the exterior bisector of each CCC angle. Atom 0 is the nitrogen, 1 to 5 are C2 to C6, 6 to 10 their hydrogens; the
 * C2 axis is y (it runs through N and C4) and the molecule is in the xy plane. The atoms on the left of the axis are the exact mirror
 * images of those on the right. Z [11] and xyz [33], in bohr. */
static void build_pyridine_c2v(double *Z, double *xyz)
{
    const double pi = 3.14159265358979323846, d1 = 1.338, d2 = 1.394, d3 = 1.392, ch = 1.08;
    const double t1 = 0.5 * 116.9 * pi / 180.0, a2 = 123.8 * pi / 180.0;
    double p[6][2], h[6][2];
    p[0][0] = 0.0;               p[0][1] = 0.0;                 /* N */
    p[1][0] = d1 * sin(t1);      p[1][1] = -d1 * cos(t1);       /* C2 */
    const double dir = atan2(cos(t1), -sin(t1)) + a2;           /* the direction C2 -> N, turned by the angle at C2 */
    p[2][0] = p[1][0] + d2 * cos(dir);
    p[2][1] = p[1][1] + d2 * sin(dir);                          /* C3 */
    p[3][0] = 0.0;               p[3][1] = p[2][1] - sqrt(d3 * d3 - p[2][0] * p[2][0]);   /* C4 on the axis */
    p[4][0] = -p[2][0];          p[4][1] = p[2][1];             /* C5 */
    p[5][0] = -p[1][0];          p[5][1] = p[1][1];             /* C6 */
    for (int k = 1; k <= 3; ++k) {                              /* the hydrogens of C2, C3 and C4 (C5 and C6 are their mirror images) */
        const int a = (k + 5) % 6, b = (k + 1) % 6;
        double sx = 0.0, sy = 0.0;
        const int nb[2] = {a, b};
        for (int m = 0; m < 2; ++m) {
            const double vx = p[nb[m]][0] - p[k][0], vy = p[nb[m]][1] - p[k][1], l = sqrt(vx * vx + vy * vy);
            sx -= vx / l;
            sy -= vy / l;
        }
        const double l = sqrt(sx * sx + sy * sy);
        h[k][0] = (k == 3) ? 0.0 : p[k][0] + ch * sx / l;
        h[k][1] = p[k][1] + ch * sy / l;
    }
    h[4][0] = -h[2][0]; h[4][1] = h[2][1];
    h[5][0] = -h[1][0]; h[5][1] = h[1][1];
    for (int k = 0; k < 6; ++k) {
        Z[k] = (k == 0) ? 7.0 : 6.0;
        xyz[3 * k + 0] = p[k][0] * AIM_ANGSTROM_TO_BOHR;
        xyz[3 * k + 1] = p[k][1] * AIM_ANGSTROM_TO_BOHR;
        xyz[3 * k + 2] = 0.0;
    }
    for (int k = 1; k < 6; ++k) {
        Z[5 + k] = 1.0;
        xyz[3 * (5 + k) + 0] = h[k][0] * AIM_ANGSTROM_TO_BOHR;
        xyz[3 * (5 + k) + 1] = h[k][1] * AIM_ANGSTROM_TO_BOHR;
        xyz[3 * (5 + k) + 2] = 0.0;
    }
}

/* 1 when every operation of C2v (the C2 turn about y, the mirror x -> -x, the mirror z -> -z) maps the nuclei onto nuclei of the same
 * element within tol bohr */
static int c2v_frame(int n, const double *Z, const double *xyz, double tol)
{
    static const double op[3][3] = {{-1.0, 1.0, -1.0}, {-1.0, 1.0, 1.0}, {1.0, 1.0, -1.0}};
    for (int o = 0; o < 3; ++o) {
        for (int i = 0; i < n; ++i) {
            int found = 0;
            for (int j = 0; j < n && !found; ++j) {
                if (Z[j] != Z[i]) continue;
                double d = 0.0;
                for (int c = 0; c < 3; ++c) d = fmax(d, fabs(op[o][c] * xyz[3 * i + c] - xyz[3 * j + c]));
                found = d < tol;
            }
            if (!found) return 0;
        }
    }
    return 1;
}

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!expect(ctx != NULL, "create context")) return 1;

    /* 1. Verify full pointwise observatory & Ehrenfest force F_a = -d_b sigma_{ab} on LiH */
    {
        const double z_lih[2] = {3.0, 1.0};
        const double xyz_lih[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 3.01};
        double e_lih = 0.0;
        aim_wfn *wfn = aim_wfn_from_geometry(ctx, 2, z_lih, xyz_lih, 0, 0, &e_lih);
        if (!expect(wfn != NULL, "LiH geometry RHF")) return 1;

        const double pt[3] = {0.22, -0.15, 1.45};
        aim_point_observables ob;
        if (!expect(aim_eval_observables_batch(ctx, wfn, 1, pt, 1, &ob) == AIM_OK,
                    "eval_observables_batch with ESP")) {
            return 1;
        }

        if (!expect(fabs(ob.L_bader - (-0.25 * ob.laplacian)) < 1e-11, "L = K - G == -0.25 lap(rho)") ||
            !expect(fabs(ob.stress_trace - (-ob.G - ob.K)) < 1e-11, "Tr(sigma) == -G - K") ||
            !expect(fabs(ob.stress_trace - (0.25 * ob.laplacian - 2.0 * ob.G)) < 1e-11, "Tr(sigma) == v_virial") ||
            !expect(ob.elf >= 0.0 && ob.elf <= 1.0 && ob.lol >= 0.0 && ob.lol <= 1.0 &&
                    ob.dori >= 0.0 && ob.dori <= 1.0 && ob.rdg >= 0.0, "dimensionless indicators in [0,1]") ||
            !expect(isfinite(ob.esp) && isfinite(ob.H_cremer_kraka), "finite ESP and H_CK")) {
            return 1;
        }

        /* Finite-difference verification of Ehrenfest force F_a = -sum_b d_b sigma_{ab} */
        const double eps = 1e-5;
        double fd_pts[18];
        for (int b = 0; b < 3; ++b) {
            for (int k = 0; k < 3; ++k) {
                fd_pts[3 * (2 * b + 0) + k] = pt[k] + ((k == b) ? eps : 0.0);
                fd_pts[3 * (2 * b + 1) + k] = pt[k] - ((k == b) ? eps : 0.0);
            }
        }
        aim_point_observables ob_fd[6];
        if (!expect(aim_eval_observables_batch(ctx, wfn, 6, fd_pts, 0, ob_fd) == AIM_OK, "FD obs")) return 1;
        for (int a = 0; a < 3; ++a) {
            double neg_div = 0.0;
            for (int b = 0; b < 3; ++b) {
                double d_sig = (ob_fd[2 * b + 0].stress[3 * a + b] - ob_fd[2 * b + 1].stress[3 * a + b]) / (2.0 * eps);
                neg_div -= d_sig;
            }
            if (!expect(fabs(ob.F_ehrenfest[a] - neg_div) < 1e-8,
                        "analytic Ehrenfest force matches -div(stress)")) {
                return 1;
            }
        }

        /* Exact AOM localization/delocalization sum rule: lambda(A) + 0.5 sum_{B!=A} delta(A,B) == N(A) */
        aim_aom_atom_result coarse[2], fine[2];
        if (!expect(aim_ctx_set_param_f64(ctx, "quad.tol", 1e-3) == AIM_OK &&
                    aim_compute_aom_localization(ctx, wfn, 2, NULL, coarse, NULL, NULL, NULL) == AIM_OK &&
                    aim_ctx_set_param_f64(ctx, "quad.tol", 1e-7) == AIM_OK &&
                    aim_compute_aom_localization(ctx, wfn, 2, NULL, fine, NULL, NULL, NULL) == AIM_OK &&
                    aim_ctx_set_param_f64(ctx, "quad.tol", 1e-6) == AIM_OK,
                    "AOM localization on LiH at two adaptive quadrature tolerances")) return 1;
        for (int a = 0; a < 2; ++a) {
            if (!expect(fabs(fine[a].sum_rule_residual) < 1e-6 &&
                        fabs(fine[a].sum_rule_residual) < 0.01 * fabs(coarse[a].sum_rule_residual),
                        "unadjusted LiH localization sum converges on grid refinement")) return 1;
        }
        if (!expect(fine[0].r_bonded > 0.0 && fine[1].r_bonded > 0.0 &&
                    fabs(fine[0].r_bonded + fine[1].r_bonded - 3.01) < 1e-6,
                    "the two LiH bonded radii reach the same on-axis BCP")) return 1;
        aim_wfn_destroy(wfn);
    }
    {
        const double z = 1.0, center[3] = {0.0, 0.0, 0.0};
        const int32_t atom = 0, l = 0, np = 1;
        const double alpha = 1.0, coeff = 1.0, occ = 1.0;
        aim_wfn *he = aim_wfn_create_gto(1, &z, center, 1, &atom, &l, &np, &alpha, &coeff,
                                         0, 1, 1, &occ, &coeff);
        aim_aom_atom_result basin;
        if (!expect(he && aim_compute_aom_localization(ctx, he, 1, NULL, &basin, NULL, NULL, NULL) == AIM_OK &&
                    fabs(basin.N - 1.0) < 1e-10 && fabs(basin.sum_rule_residual) < 1e-10,
                    "normalized single-center Gaussian saturates the localization sum rule")) return 1;
        const int32_t edf_atom = 0, edf_type = 1;
        const double edf_exponent = 1.0, edf_coefficient = 0.1;
        aim_ehrenfest_force_basin force;
        aim_ehrenfest_force_report force_report;
        if (!expect(aim_wfn_set_edf_primitives(he, 1, &edf_atom, &edf_type, &edf_exponent,
                                               &edf_coefficient) == AIM_OK &&
                    aim_diagnostic_ehrenfest_force_wfn(ctx, he, NULL, NULL, 1,
                                                       &force, &force_report) == AIM_ERR_UNSUPPORTED,
                    "EDF density without orbital kinetic stress is explicitly unsupported")) return 1;
        aim_wfn_destroy(he);
        /* A pure p state has two density maxima away from the single
         * nuclear site. A one-atom result cannot represent these basins. */
        const int32_t p_shell = 1;
        const double pz[3] = {0.0,0.0,1.0};
        aim_wfn *node = aim_wfn_create_gto(1, &z, center, 1, &atom, &p_shell, &np, &alpha, &coeff,
                                           1, 1, 1, &occ, pz);
        if (!expect(node && aim_compute_aom_localization(ctx, node, 1, NULL, &basin, NULL, NULL, NULL)
                         == AIM_ERR_CONVERGE, "a node at a listed nucleus cannot serve as a density attractor")) return 1;
        aim_wfn_destroy(node);
    }
    {
        /* Equally populated gerade and ungerade orbitals made from two
         * unit-exponent Gaussians. The mixed state has one electron with
         * basin probabilities 1/2, so there are no electron pairs. */
        const int32_t atoms[2] = {0,1}, l[2] = {0,0}, np[2] = {1,1};
        const double xyz[6] = {0,0,-3,0,0,3}, unit[2] = {1,1}, occ[2] = {.5,.5};
        double overlap = exp(-18.0), g = 1.0/sqrt(2.0*(1.0+overlap)), u = 1.0/sqrt(2.0*(1.0-overlap));
        double orbitals[4] = {g,g,u,-u};
        aim_wfn *mixed = aim_wfn_create_gto(2, unit, xyz, 2, atoms, l, np, unit, unit, 0, 1, 2, occ, orbitals);
        aim_aom_atom_result basins[2];
        double delta[4], vxc[4];
        if (!expect(mixed && aim_wfn_set_1e_exact_cumulant(mixed) == AIM_OK &&
                    aim_compute_aom_localization(ctx, mixed, 2, NULL, basins, NULL, delta, vxc) == AIM_OK &&
                    fabs(basins[0].N-.5) < 1e-5 && fabs(basins[0].lambda_loc-.25) < 1e-5 &&
                    fabs(delta[1]-.5) < 1e-5 && fabs(vxc[1]+.25/6.) < 1e-4,
                    "one-electron ensemble has exact number variance and interbasin Hartree cancellation")) return 1;
        aim_wfn_destroy(mixed);
    }

    /* Integrate the scalar Ehrenfest force over the two rho basins of a
     * symmetric one-electron Gaussian pair. The plane z=0 is an exact rho
     * zero-flux boundary; its independently integrated Bader stress traction
     * checks the regional force sign as well as the whole-space zero law. */
    {
        const double z_pair[2] = {1.0, 1.0};
        const double xyz_pair[6] = {0.0, 0.0, -1.0, 0.0, 0.0, 1.0};
        const int32_t shell_atom[2] = {0, 1}, shell_l[2] = {0, 0}, shell_nprim[2] = {1, 1};
        const double exponents[2] = {1.0, 1.0}, primitive_coeff[2] = {1.0, 1.0};
        const double overlap = exp(-2.0);
        const double gerade = 1.0 / sqrt(2.0 * (1.0 + overlap));
        const double ungerade = 1.0 / sqrt(2.0 * (1.0 - overlap));
        const double occupations[2] = {0.5, 0.5};
        const double orbitals[4] = {gerade, gerade, ungerade, -ungerade};
        aim_wfn *pair = aim_wfn_create_gto(2, z_pair, xyz_pair, 2, shell_atom, shell_l, shell_nprim,
                                           exponents, primitive_coeff, 0, 1, 2, occupations, orbitals);
        if (!expect(pair != NULL, "construct symmetric one-electron Gaussian pair")) return 1;

        aim_ehrenfest_force_basin force_basins[2];
        aim_ehrenfest_force_report force_report;
        int32_t frc = aim_diagnostic_ehrenfest_force_wfn(ctx, pair, NULL, NULL, 2,
                                                         force_basins, &force_report);
        if (!expect(frc == AIM_OK && force_report.n_basins == 2,
                    "integrate Ehrenfest force on both scalar rho basins")) return 1;
        if (!expect(force_basins[0].atom_index == 0 && force_basins[1].atom_index == 1 &&
                    fabs(force_basins[0].attractor_xyz[2] + 1.0) < 0.01 &&
                    fabs(force_basins[0].attractor_xyz[2] + force_basins[1].attractor_xyz[2]) < 1e-6 &&
                    force_basins[0].converged && force_basins[1].converged &&
                    force_basins[0].n_quadrature_points > 0 && force_basins[1].n_quadrature_points > 0,
                    "force records follow converged BK basin ordering")) return 1;
        if (!expect(force_report.stress_convention == AIM_DIAGNOSTIC_FORCE_STRESS_BADER_1990_EQ_6_26 &&
                    force_report.boundary_convention == AIM_DIAGNOSTIC_FORCE_BOUNDARY_INSTANTANEOUS_RHO_ZERO_FLUX &&
                    force_report.balance_law == AIM_DIAGNOSTIC_FORCE_BALANCE_WHOLE_SPACE_STRESS_DECAY &&
                    force_report.frame_convention == AIM_DIAGNOSTIC_FORCE_FRAME_WFN_CARTESIAN_SNAPSHOT &&
                    force_report.independent_molecular_balance_available &&
                    !force_report.force_quadrature_error_available &&
                    !force_report.moving_boundary_terms_available,
                    "force report states stress, boundary, frame and error conventions")) return 1;
        if (!expect(fabs(force_report.electron_population_residual) < 1e-4 &&
                    fabs(force_report.balance_residual_au[0]) < 1e-3 &&
                    fabs(force_report.balance_residual_au[1]) < 1e-3 &&
                    fabs(force_report.balance_residual_au[2]) < 1e-3 &&
                    fabs(force_basins[0].force_au[2]) > 1e-2,
                    "raw regional forces satisfy independent whole-space balance without vanishing individually"))
            return 1;

        enum { SURFACE_NSEG = 64, SURFACE_NPTS = (SURFACE_NSEG + 1) * (SURFACE_NSEG + 1) };
        const double surface_h = 16.0 / (double)SURFACE_NSEG;
        double surface_xyz[3 * SURFACE_NPTS];
        aim_point_observables *surface_points = (aim_point_observables *)calloc(SURFACE_NPTS, sizeof(*surface_points));
        if (!expect(surface_points != NULL, "allocate independent plane-traction samples")) return 1;
        for (int iy = 0; iy <= SURFACE_NSEG; ++iy) {
            const double y = -8.0 + surface_h * (double)iy;
            for (int ix = 0; ix <= SURFACE_NSEG; ++ix) {
                const double x = -8.0 + surface_h * (double)ix;
                const size_t p = (size_t)iy * (SURFACE_NSEG + 1u) + (size_t)ix;
                surface_xyz[3u * p + 0u] = x;
                surface_xyz[3u * p + 1u] = y;
                surface_xyz[3u * p + 2u] = 0.0;
            }
        }
        if (!expect(aim_eval_observables_batch(ctx, pair, SURFACE_NPTS, surface_xyz, 0, surface_points) == AIM_OK,
                    "evaluate independent stress traction on the symmetry plane")) return 1;
        double sigma_zz_integral = 0.0;
        for (int iy = 0; iy <= SURFACE_NSEG; ++iy) {
            const double wy = (iy == 0 || iy == SURFACE_NSEG) ? 1.0 / 3.0 : ((iy & 1) ? 4.0 / 3.0 : 2.0 / 3.0);
            for (int ix = 0; ix <= SURFACE_NSEG; ++ix) {
                const double wx = (ix == 0 || ix == SURFACE_NSEG) ? 1.0 / 3.0 : ((ix & 1) ? 4.0 / 3.0 : 2.0 / 3.0);
                const size_t p = (size_t)iy * (SURFACE_NSEG + 1u) + (size_t)ix;
                sigma_zz_integral += (surface_h * surface_h * wx * wy) * surface_points[p].stress[8];
            }
        }
        free(surface_points);
        if (!expect(fabs(force_basins[0].force_au[2] + sigma_zz_integral) < 1e-2,
                    "lower-basin force matches independently integrated outward stress traction")) return 1;

        aim_em_field_spec em;
        memset(&em, 0, sizeof(em));
        em.efield[0] = 0.01;
        if (!expect(aim_wfn_set_em_field(pair, &em) == AIM_OK &&
                    aim_diagnostic_ehrenfest_force_wfn(ctx, pair, NULL, NULL, 2,
                                                       force_basins, &force_report) == AIM_ERR_UNSUPPORTED,
                    "external electromagnetic stress is explicitly unsupported")) return 1;
        aim_wfn_destroy(pair);
    }

    /* 2. Pyridine at its experimental C2v structure, the closed-shell RHF determinant of a molecule without a degenerate frontier shell (a
     * nondegenerate HOMO above a gap), in STO-3G: its lowest RHF state carries no broken-symmetry or saddle flag (the certification of
     * the native SCF compares the density with the group of the nuclei), agrees with the RHF of PySCF (-243.6373685156 Ha, stable in its
     * internal stability analysis), and keeps the determinant formula of the ring indices.
     * Until 1.1.1 this test took pyridine in the compact code-test basis from build_ring_annulene(6, 1, 2.61, 2.64, ...), which applied a
     * Kekule alternation of the chords around the ring starting at the nitrogen: its two N-C bonds differed (one short, one long), the C2
     * axis through the nitrogen was lost, the certified group of the frame was Cs, and its hydrogens were radial. At the C2v structure
     * the compact basis (125 functions) gives -235.7098 Ha, 7.9 Ha above STO-3G (35 functions), and a state that the certification
     * flags as symmetry-broken (the density is invariant under 1 of the 4 operations of C2v, defect 0.43); the compact basis is a
     * code-test basis (aim_wfn_from_geometry) and the flag is the certification at work: CONVENTIONS.md, Section 9, the annulene-states
     * item. The frame is checked to have the four operations of C2v before anything is solved. */
    double z_pyr[11], x_pyr[33];
    build_pyridine_c2v(z_pyr, x_pyr);
    if (!expect(c2v_frame(11, z_pyr, x_pyr, 1e-9), "the nuclei of pyridine have the operations of C2v (C2 about the N-C4 axis, the mirror of the ring and the mirror perpendicular to it)")) return 1;
    double e_pyr = 0.0;
    aim_wfn *w_pyr = aim_wfn_from_geometry_basis_target(ctx, 11, z_pyr, x_pyr, 0, 1, AIM_SCF_TARGET_LOWEST, "sto-3g", &e_pyr);
    if (!expect(w_pyr != NULL, "pyridine C5H5N RHF in STO-3G")) return 1;
    printf("pyridine RHF/STO-3G at the C2v structure: E = %.10f Ha (PySCF -243.6373685156), %d basis functions, flag [%s]\n", e_pyr, (int)aim_wfn_nao(w_pyr),
           aim_wfn_scf_flag(w_pyr));
    if (!expect(aim_wfn_scf_flag(w_pyr)[0] == '\0', "the RHF state of pyridine carries no broken-symmetry or saddle flag")) return 1;
    if (!expect(fabs(e_pyr - (-243.6373685156)) < 1e-6, "the RHF energy of pyridine in STO-3G is that of PySCF")) return 1;
    aim_ring_aromaticity r_pyr[4] = {0};
    int32_t nr_pyr = 0;
    if (!expect(aim_compute_aromaticity(ctx, w_pyr, 4, r_pyr, &nr_pyr) == AIM_OK && nr_pyr == 1 &&
                r_pyr[0].n_members == 6 && r_pyr[0].E_arom_total < -0.01,
                "pyridine 6-ring energy-tied aromaticity resolved")) {
        aim_ring_aromaticity_free(4, r_pyr);
        return 1;
    }
    aim_ring_aromaticity_free(4, r_pyr);
    aim_wfn_destroy(w_pyr);

    /* Dynamic >12 ring support via obs.max_ring_size: [14]annulene D14h (28 atoms), an idealized ring-size code-path check, not chemistry. */
    double z14[28], x14[84];
    build_ring_annulene(14, 2.636, 2.636, 0.0, 2.05, z14, x14);
    double e14 = 0.0;
    aim_wfn *w_14 = aim_wfn_from_geometry(ctx, 28, z14, x14, 0, 0, &e14);
    if (!expect(w_14 != NULL, "[14]annulene D14h RHF")) return 1;
    aim_ring_aromaticity r14[4] = {0};
    int32_t nr_14 = 0;
    if (!expect(aim_compute_aromaticity(ctx, w_14, 4, r14, &nr_14) == AIM_ERR_CONVERGE,
                "[14]annulene exceeds default obs.max_ring_size=12")) {
        aim_ring_aromaticity_free(4, r14);
        aim_wfn_destroy(w_14);
        return 1;
    }
    aim_ring_aromaticity_free(4, r14);
    if (!expect(aim_ctx_set_param_i64(ctx, "obs.max_ring_size", 16) == AIM_OK,
                "raise obs.max_ring_size to 16") ||
        !expect(aim_compute_aromaticity(ctx, w_14, 4, r14, &nr_14) == AIM_OK &&
                nr_14 == 1 && r14[0].n_members == 14 && r14[0].member_cap == 14 &&
                r14[0].I_ring_norm > 0.1 && r14[0].E_arom_total < -0.01,
                "[14]annulene 14-member ring resolved dynamically")) {
        aim_ring_aromaticity_free(4, r14);
        aim_wfn_destroy(w_14);
        return 1;
    }
    aim_ring_aromaticity_free(4, r14);
    aim_wfn_destroy(w_14);

    aim_ctx_destroy(ctx);
    printf("PASS: Observatory (stress/Ehrenfest/ELF/DORI/ESP), AOM sum rules, and pyridine + ring-size aromaticity verified.\n");
    return 0;
}
