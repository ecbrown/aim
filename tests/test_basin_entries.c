/*
 * test_basin_entries.c - the whole-molecule and per-attractor basin entry points that carry the punctured-Maxwell BIE
 * (aim_integrate_attractor_basin_bie, aim_integrate_density_basins_bie) and the symmetry-aware tolerance entry point
 * (aim_integrate_basins_sym_tol), against the integrations the other tests already trust.
 *
 *  - On a compact stretched LiH (3 basis functions, the wavefunction of c_legacy_wall) the per-attractor and the
 *    whole-molecule BIE integrations give, basin by basin, the numbers of aim_integrate_atom_adaptive, the basin
 *    populations sum to the four electrons, and the regional energies sum to the molecular energy of
 *    aim_recompute_total_energy within the regional-energy tolerance.
 *  - A wavefunction without a pair density refuses the BIE and still gives its populations.
 *  - On an RHF H2 the symmetry-aware integration with MAXIMAL symmetry computes one atom and unfolds the other, and
 *    agrees with the C1 integration of both.
 *  - On the same RHF H2 aim_integrate_density_basins_bie integrates one atom and carries the other over by the operation of the
 *    certified group (a report with no rays and no points), with the numbers of the integration of both with the symmetry off to
 *    the quadrature; the equivalent atoms of H2 and H3+ hold equal shares of the electrons.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"
#include "basins_k3_fixtures.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

static int expect(int cond, const char *msg)
{
    if (!cond) fprintf(stderr, "FAIL: %s\n", msg);
    return cond;
}

/* The 3-function LiH of c_legacy_wall at 3.6 bohr: two orthonormal occupied orbitals on s functions of exponents 7.9
 * (Li) and 0.55, 0.42 (H, Li). With the RHF exchange cumulant it has a pair density; without, the default of the
 * constructor, the BIE of it is still defined for the closed-shell determinant. */
static aim_wfn *make_lih(void)
{
    const double z[2] = {3.0, 1.0};
    const double xyz[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 3.6};
    const int32_t sh_atom[3] = {0, 0, 1}, sh_l[3] = {0, 0, 0}, sh_n[3] = {1, 1, 1};
    const double exps[3] = {7.90, 0.55, 0.42}, cfs[3] = {1.0, 1.0, 1.0}, occ[2] = {2.0, 2.0};
    const double raw[6] = {0.99, 0.08, 0.02, -0.18, 0.42, 0.86};
    aim_wfn *w0 = aim_wfn_create_gto(2, z, xyz, 3, sh_atom, sh_l, sh_n, exps, cfs, 0, 1, 2, occ, raw);
    double S[9], C[6];
    if (!w0 || aim_md_int1e(w0, S, NULL, NULL) != AIM_OK) {
        aim_wfn_destroy(w0);
        return NULL;
    }
    aim_wfn_destroy(w0);
    memcpy(C, raw, sizeof(C));
    for (int m = 0; m < 2; ++m) { /* Schmidt, then normalize, in the overlap metric */
        if (m == 1) {
            double ov = 0.0;
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j) ov += C[i] * S[3 * i + j] * C[3 + j];
            for (int i = 0; i < 3; ++i) C[3 + i] -= ov * C[i];
        }
        double n2 = 0.0;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) n2 += C[3 * m + i] * S[3 * i + j] * C[3 * m + j];
        for (int i = 0; i < 3; ++i) C[3 * m + i] /= sqrt(n2);
    }
    aim_wfn *w = aim_wfn_create_gto(2, z, xyz, 3, sh_atom, sh_l, sh_n, exps, cfs, 0, 1, 2, occ, C);
    if (w && aim_wfn_set_rhf_exchange_cumulant(w) != AIM_OK) {
        aim_wfn_destroy(w);
        return NULL;
    }
    return w;
}

/* Helium as one doubly occupied s Gaussian, built from raw primitives with check_unit_mos = 0: a handle with two
 * electrons that starts without a pair density (its XC tier is unavailable until a matching 2-RDM is attached), so the
 * BIE is refused and the populations are not. */
static aim_wfn *make_he_without_pair_density(void)
{
    const double z[1] = {2.0}, xyz[3] = {0.0, 0.0, 0.0};
    const int32_t centers[1] = {0}, powers[3] = {0, 0, 0};
    const double exponents[1] = {1.0}, occupations[1] = {2.0};
    const double coeff[1] = {pow(2.0 / 3.14159265358979323846, 0.75)};
    double ortho = 0.0;
    int32_t repaired = 0, st = AIM_OK;
    return aim_wfn_create_raw_prims(1, z, xyz, 1, centers, NULL, powers, exponents, 1, occupations, coeff, NULL, 0, &ortho,
                                    &repaired, &st);
}

/* Reuse the established shoulder-pair state: three nuclei, two maxima, and a held proton in the first basin. */
static aim_wfn *make_held_shoulder_pair(void)
{
    char path[1024];
    (void)snprintf(path, sizeof(path), "%s/test_basin_entries_held_pair.wfx", AIM_BINARY_DIR);
    (void)remove(path);
    if (!k3_write_shoulder_pair(path)) return NULL;
    int32_t format = 0, status = AIM_ERR_ARG;
    aim_wfn *w = aim_wfn_load_file(path, &format, NULL, NULL, &status);
    (void)remove(path);
    if (status != AIM_OK) { aim_wfn_destroy(w); return NULL; }
    return w;
}

/* A basin of the attractor and density entry points is integrated over the wedge of azimuths that the symmetry of its site leaves; the atom
 * integration, and any run with the symmetry off, over the whole circle. The two trace different rays and agree to the quadrature, not to
 * rounding: 1e-7, far below the tolerances asked for. */
#define TOL_FOLD 1e-7

static int test_attractor_and_density_bie(aim_ctx *ctx)
{
    const double tol_n = 5e-3, tol_e = 1e-2;
    const int64_t max_rays = 200;
    const double att[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 3.6};
    aim_wfn *w = make_lih();
    if (!expect(w != NULL, "build the compact LiH")) return 0;
    int ok = 0;
    aim_atom_result ref[2], one, basins[4];
    aim_basin_report rep1, reps[4];
    aim_density_basins_report drep;
    memset(&rep1, 0, sizeof(rep1));

    /* aim_integrate_attractor_basin_bie: refusals */
    if (!expect(aim_integrate_attractor_basin_bie(ctx, NULL, 2, att, 0, tol_n, tol_e, max_rays, 1, &one, &rep1) == AIM_ERR_ARG &&
                aim_integrate_attractor_basin_bie(ctx, w, 2, NULL, 0, tol_n, tol_e, max_rays, 1, &one, &rep1) == AIM_ERR_ARG &&
                aim_integrate_attractor_basin_bie(ctx, w, 2, att, 0, tol_n, tol_e, max_rays, 1, NULL, &rep1) == AIM_ERR_ARG &&
                aim_integrate_attractor_basin_bie(ctx, w, 0, att, 0, tol_n, tol_e, max_rays, 1, &one, &rep1) == AIM_ERR_ARG &&
                aim_integrate_attractor_basin_bie(ctx, w, 2, att, -1, tol_n, tol_e, max_rays, 1, &one, &rep1) == AIM_ERR_ARG &&
                aim_integrate_attractor_basin_bie(ctx, w, 2, att, 2, tol_n, tol_e, max_rays, 1, &one, &rep1) == AIM_ERR_ARG &&
                aim_integrate_attractor_basin_bie(ctx, w, 2, att, 0, 0.0, tol_e, max_rays, 1, &one, &rep1) == AIM_ERR_ARG &&
                aim_integrate_attractor_basin_bie(ctx, w, 2, att, 0, tol_n, 0.0, max_rays, 1, &one, &rep1) == AIM_ERR_ARG &&
                aim_integrate_attractor_basin_bie(ctx, w, 2, att, 0, tol_n, tol_e, -1, 1, &one, &rep1) == AIM_ERR_ARG,
                "attractor BIE: missing arguments, a target outside the list and a tolerance that is not positive are refused"))
        goto done;
    if (!expect(aim_integrate_density_basins_bie(ctx, NULL, NULL, tol_n, tol_e, max_rays, 1, 4, basins, reps, &drep) == AIM_ERR_ARG &&
                aim_integrate_density_basins_bie(ctx, w, NULL, tol_n, tol_e, max_rays, 1, 4, NULL, reps, &drep) == AIM_ERR_ARG &&
                aim_integrate_density_basins_bie(ctx, w, NULL, tol_n, tol_e, max_rays, 1, 4, basins, reps, NULL) == AIM_ERR_ARG &&
                aim_integrate_density_basins_bie(ctx, w, NULL, tol_n, tol_e, max_rays, 1, 0, basins, reps, &drep) == AIM_ERR_ARG &&
                aim_integrate_density_basins_bie(ctx, w, NULL, 0.0, tol_e, max_rays, 1, 4, basins, reps, &drep) == AIM_ERR_ARG &&
                aim_integrate_density_basins_bie(ctx, w, NULL, tol_n, -1.0, max_rays, 1, 4, basins, reps, &drep) == AIM_ERR_ARG,
                "density BIE: missing arguments, no room for a basin and a tolerance that is not positive are refused"))
        goto done;

    /* the reference: the atoms of aim_integrate_atom_adaptive at the same tolerances */
    for (int a = 0; a < 2; ++a) {
        if (!expect(aim_integrate_atom_adaptive(ctx, w, a, tol_n, tol_e, max_rays, 1, &ref[a], NULL) == AIM_OK,
                    "reference atom integration")) goto done;
    }

    /* a target of the list gives the basin of that attractor, with its BIE */
    for (int a = 0; a < 2; ++a) {
        memset(&one, 0, sizeof(one));
        if (!expect(aim_integrate_attractor_basin_bie(ctx, w, 2, att, a, tol_n, tol_e, max_rays, 1, &one, &rep1) == AIM_OK &&
                    rep1.converged && rep1.n_rays > 0,
                    "attractor BIE of each nucleus converges")) goto done;
        if (!expect(fabs(one.N - ref[a].N) < TOL_FOLD && fabs(one.E_BIE - ref[a].E_BIE) < TOL_FOLD &&
                    fabs(one.V_BIE - ref[a].V_BIE) < TOL_FOLD && fabs(one.G - ref[a].G) < TOL_FOLD,
                    "attractor BIE gives the N, G, V_BIE and E_BIE of the atom of the same basin")) {
            fprintf(stderr, "      attractor %d: N %.12f vs %.12f, E_BIE %.12f vs %.12f\n", a, one.N, ref[a].N, one.E_BIE,
                    ref[a].E_BIE);
            goto done;
        }
        /* compute_bie = 0 leaves the energy undefined, and the population alone is the same */
        aim_atom_result nobie;
        memset(&nobie, 0, sizeof(nobie));
        if (!expect(aim_integrate_attractor_basin_bie(ctx, w, 2, att, a, tol_n, tol_e, max_rays, 0, &nobie, NULL) == AIM_OK &&
                    isnan(nobie.E_BIE) && fabs(nobie.N - ref[a].N) < TOL_FOLD,
                    "without compute_bie the energy is NaN and the population is that of the BIE run")) goto done;
    }

    /* the whole molecule: both nuclear attractors, in atom order, closing on the electron count and the energy */
    memset(&drep, 0, sizeof(drep));
    if (!expect(aim_integrate_density_basins_bie(ctx, w, NULL, tol_n, tol_e, max_rays, 1, 2, basins, reps, &drep) == AIM_OK &&
                drep.n_attractors == 2 && drep.n_nuclear == 2 && drep.n_non_nuclear == 0 && drep.n_basins == 2 &&
                drep.n_unconverged_basins == 0 && drep.status_flags == 0 && drep.search.euler == 1,
                "density BIE: exact two-row capacity for two nuclear basins, converged, Poincare-Hopf 1")) goto done;
    double sum_n = 0.0, sum_e = 0.0;
    for (int a = 0; a < 2; ++a) {
        if (!expect(basins[a].atom_index == a && fabs(basins[a].nuclear_charge - (a == 0 ? 3.0 : 1.0)) < 1e-12 &&
                    fabs(basins[a].N - ref[a].N) < TOL_FOLD && fabs(basins[a].E_BIE - ref[a].E_BIE) < TOL_FOLD && reps[a].converged,
                    "density BIE: basin a is the basin of atom a, with the numbers of the atom integration")) goto done;
        sum_n += basins[a].N;
        sum_e += basins[a].E_BIE;
    }
    aim_energy_breakdown mol;
    if (!expect(aim_recompute_total_energy(ctx, w, NULL, &mol) == AIM_OK && isfinite(mol.e_total), "molecular total energy")) goto done;
    if (!expect(fabs(drep.sum_N - sum_n) < 1e-12 && fabs(drep.closure_residual - (sum_n - 4.0)) < 1e-12 &&
                fabs(sum_n - 4.0) < 1e-2 && fabs(drep.n_electrons - 4.0) < 1e-12,
                "the populations of the basins sum to the four electrons, and the report says so")) goto done;
    /* the regional energies sum to the molecular energy, to the tolerance asked of each of the two basins */
    if (!expect(fabs(sum_e - mol.e_total) < 2.0 * tol_e, "the regional energies sum to the molecular energy within 2 tol_E")) {
        fprintf(stderr, "      sum of E_BIE %.9f, molecular %.9f, tol_E %.1e\n", sum_e, mol.e_total, tol_e);
        goto done;
    }
    /* no room for the second basin: refused, with the reason in the report */
    memset(&drep, 0, sizeof(drep));
    if (!expect(aim_integrate_density_basins_bie(ctx, w, NULL, tol_n, tol_e, max_rays, 1, 1, basins, reps, &drep) == AIM_ERR_RANGE &&
                (drep.status_flags & AIM_DBAS_NO_ROOM) && drep.n_basins == 0 && drep.n_attractors == 2,
                "one basin of room for two attractors is AIM_ERR_RANGE with AIM_DBAS_NO_ROOM")) goto done;
    ok = 1;
done:
    aim_wfn_destroy(w);
    return ok;
}

static int test_without_pair_density(aim_ctx *ctx)
{
    const double origin[3] = {0.0, 0.0, 0.0};
    aim_wfn *w = make_he_without_pair_density();
    int ok = 0;
    aim_atom_result atom, basin[1];
    aim_density_basins_report drep;
    aim_basin_report rep;
    if (!expect(w != NULL, "build the helium without a pair density")) return 0;
    /* the BIE needs the pair density: refused, by both entry points, before any integration */
    if (!expect(aim_integrate_attractor_basin_bie(ctx, w, 1, origin, 0, 1e-2, 1e-2, 200, 1, &atom, &rep) == AIM_ERR_UNSUPPORTED &&
                aim_integrate_density_basins_bie(ctx, w, NULL, 1e-2, 1e-2, 200, 1, 2, basin, NULL, &drep) == AIM_ERR_UNSUPPORTED,
                "compute_bie on a wavefunction without a pair density is AIM_ERR_UNSUPPORTED")) goto done;
    /* the populations are defined */
    memset(&atom, 0, sizeof(atom));
    if (!expect(aim_integrate_attractor_basin_bie(ctx, w, 1, origin, 0, 5e-3, 1e-2, 200, 0, &atom, &rep) == AIM_OK &&
                fabs(atom.N - 2.0) < 5e-3 && isnan(atom.E_BIE),
                "the population of the helium atom is 2 without a BIE")) goto done;
    memset(&drep, 0, sizeof(drep));
    if (!expect(aim_integrate_density_basins_bie(ctx, w, NULL, 5e-3, 1e-2, 200, 0, 2, basin, NULL, &drep) == AIM_OK &&
                drep.n_attractors == 1 && drep.n_nuclear == 1 && fabs(drep.sum_N - 2.0) < 5e-3 &&
                fabs(basin[0].N - 2.0) < 5e-3,
                "the whole-molecule run without a BIE finds the one basin and its two electrons")) goto done;
    ok = 1;
done:
    aim_wfn_destroy(w);
    return ok;
}

static int test_held_nucleus_capacity(aim_ctx *ctx)
{
    aim_wfn *w = make_held_shoulder_pair();
    aim_atom_result basins[3];
    aim_basin_report reports[3];
    aim_density_basins_report drep;
    if (!expect(w != NULL, "build the established three-centre held-nucleus fixture")) return 0;
    int ok = 0;
    /* The context's documented 400000 default overrides the direct max_rays argument; match the established H5 held case. */
    if (!expect(aim_ctx_set_param_i64(ctx, "basin.max_rays", 512) == AIM_OK,
                "set the bounded held-basin ray budget")) goto done;
    memset(&drep, 0, sizeof(drep));
    basins[0].N = -17.0;
    reports[0].n_rays = -19;
    const int32_t capacity_status = aim_integrate_density_basins_bie(ctx, w, NULL, 1e-2, 1e-2, 200, 1, 2,
                                                                     basins, reports, &drep);
    if (capacity_status != AIM_ERR_RANGE || !(drep.status_flags & AIM_DBAS_NO_ROOM)) {
        fprintf(stderr, "held capacity status=%d flags=%d rows=%d attractors=%d search_flags=%u found=%d written=%d "
                        "unconverged=%d euler=%d\n",
                (int)capacity_status, (int)drep.status_flags, (int)drep.n_basins, (int)drep.n_attractors,
                (unsigned)drep.search.status_flags, (int)drep.search.n_found, (int)drep.search.n_written,
                (int)drep.search.n_unconverged, (int)drep.search.euler);
    }
    if (!expect(capacity_status == AIM_ERR_RANGE &&
                (drep.status_flags & AIM_DBAS_NO_ROOM) && drep.n_basins == 0 && drep.n_attractors == 2 &&
                drep.n_nuclear == 2 && drep.n_nuclei_without_attractor == 1 &&
                basins[0].N == -17.0 && reports[0].n_rays == -19,
                "two rows are insufficient for the held three-centre result and leave outputs untouched")) goto done;
    /* This held-nucleus field exercises a near-axis saddle trace whose rejected Rodas trial can overshoot the
     * coordinate box. The smaller retry must finish ownership so the public rows remain converged. */
    memset(&drep, 0, sizeof(drep));
    const int32_t full_status = aim_integrate_density_basins_bie(ctx, w, NULL, 1e-2, 1e-2, 512, 1, 3,
                                                                  basins, reports, &drep);
    {
        fprintf(stderr,
                "held full status=%d detail=%s flags=%d rows=%d unconverged=%d sum_N=%.12g closure=%.3g "
                "N=[%.12g,%.12g,%.12g] charges=[%.8g,%.8g,%.8g] "
                "reports=[%d:%lld:%.3g:%.3g:%d,%d:%lld:%.3g:%.3g:%d,%d:%lld:%.3g:%.3g:%d]\n",
                (int)full_status, full_status == AIM_OK ? "" : aim_last_error_detail(),
                (int)drep.status_flags, (int)drep.n_basins,
                (int)drep.n_unconverged_basins, drep.sum_N, drep.closure_residual,
                basins[0].N, basins[1].N, basins[2].N, basins[0].nuclear_charge, basins[1].nuclear_charge,
                basins[2].nuclear_charge, reports[0].converged, (long long)reports[0].n_rays,
                reports[0].radial_error_N, reports[0].angular_error_N, reports[0].n_unconverged_panels,
                reports[1].converged, (long long)reports[1].n_rays, reports[1].radial_error_N,
                reports[1].angular_error_N, reports[1].n_unconverged_panels,
                reports[2].converged, (long long)reports[2].n_rays, reports[2].radial_error_N,
                reports[2].angular_error_N, reports[2].n_unconverged_panels);
    }
    if (!expect(full_status == AIM_OK &&
                drep.n_attractors == 2 && drep.n_nuclear == 2 && drep.n_non_nuclear == 0 && drep.n_basins == 3 &&
                drep.n_unconverged_basins == 0 &&
                drep.n_nuclei_without_attractor == 1 &&
                drep.status_flags == AIM_DBAS_NUCLEUS_WITHOUT_ATTRACTOR &&
                basins[0].atom_index == 0 && basins[0].host_basin == 0 &&
                fabs(basins[0].nuclear_charge - 3.0) < 1e-12 && fabs(basins[0].N - 2.0) < 1e-2 &&
                basins[1].atom_index == 1 && basins[1].host_basin == 1 && basins[1].nuclear_charge == 0.0 &&
                basins[1].N == 0.0 && basins[1].q == 0.0 && basins[2].atom_index == 2 &&
                basins[2].host_basin == 0 && fabs(basins[2].nuclear_charge - 2.0) < 1e-12 && basins[2].N > 0.0 &&
                fabs(basins[0].N + basins[1].N + basins[2].N - 4.0) < 1e-2 &&
                fabs(drep.sum_N - 4.0) < 1e-2 && fabs(drep.closure_residual - (drep.sum_N - 4.0)) < 1e-12 &&
                reports[0].converged && reports[0].n_rays > 0 && reports[1].converged && reports[1].n_rays == 0 &&
                reports[2].converged && reports[2].n_rays > 0,
                "three rows preserve the held charge, owner mapping, raw N=4 closure, and work counts"))
        goto done;
    aim_energy_breakdown molecular = {0};
    const int32_t energy_status = aim_recompute_total_energy(ctx, w, NULL, &molecular);
    const double sum_E = basins[0].E_BIE + basins[1].E_BIE + basins[2].E_BIE;
    fprintf(stderr, "held direct raw E_BIE=%.12g molecular=%.12g residual=%+.6g\n",
            sum_E, molecular.e_total, sum_E - molecular.e_total);
    if (!expect(energy_status == AIM_OK && basins[1].E_BIE == 0.0 &&
                fabs(sum_E - molecular.e_total) <= 2e-2,
                "held direct API preserves molecular energy within the sum of the two regional budgets")) goto done;
    ok = 1;
done:
    (void)aim_ctx_set_param_i64(ctx, "basin.max_rays", 400000);
    aim_wfn_destroy(w);
    return ok;
}

static int test_sym_tol(aim_ctx *ctx)
{
    const double Z[2] = {1.0, 1.0};
    const double xyz[6] = {0.0, 0.0, -0.7, 0.0, 0.0, 0.7};
    const double tol_n = 5e-3, tol_e = 1e-2;
    double e_scf = 0.0;
    aim_ctx *serial = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    aim_wfn *w = serial ? aim_wfn_from_geometry(serial, 2, Z, xyz, 0, 1, &e_scf) : NULL;
    aim_ctx_destroy(serial);
    int ok = 0;
    aim_atom_result sym[2], c1[2], none[2];
    aim_basin_report rep_sym[2], rep_c1[2];
    double sum_sym[4], sum_c1[4], delta[4];
    int32_t n_sym = -1, n_c1 = -1, n_none = -1;
    if (!expect(w != NULL && fabs(aim_wfn_nelec(w) - 2.0) < 1e-12, "RHF H2")) goto done;

    if (!expect(aim_integrate_basins_sym_tol(ctx, NULL, tol_n, tol_e, 0, 1, AIM_SYM_MAXIMAL, 1, sym, NULL, NULL, NULL, NULL) == AIM_ERR_ARG &&
                aim_integrate_basins_sym_tol(ctx, w, tol_n, tol_e, 0, 1, AIM_SYM_MAXIMAL, 1, NULL, NULL, NULL, NULL, NULL) == AIM_ERR_ARG &&
                aim_integrate_basins_sym_tol(ctx, w, 0.0, tol_e, 0, 1, AIM_SYM_MAXIMAL, 1, sym, NULL, NULL, NULL, NULL) == AIM_ERR_ARG &&
                aim_integrate_basins_sym_tol(ctx, w, tol_n, 0.0, 0, 1, AIM_SYM_MAXIMAL, 1, sym, NULL, NULL, NULL, NULL) == AIM_ERR_ARG &&
                aim_integrate_basins_sym_tol(ctx, w, tol_n, tol_e, -1, 1, AIM_SYM_MAXIMAL, 1, sym, NULL, NULL, NULL, NULL) == AIM_ERR_ARG &&
                aim_integrate_basins_sym_tol(ctx, w, tol_n, tol_e, 0, 1, 7, 1, sym, NULL, NULL, NULL, NULL) == AIM_ERR_ARG,
                "sym_tol: a missing wavefunction or result, a tolerance that is not positive, a mode that does not exist")) goto done;

    memset(delta, 0, sizeof(delta));
    if (!expect(aim_integrate_basins_sym_tol(ctx, w, tol_n, tol_e, 0, 1, AIM_SYM_MAXIMAL, 1, sym, rep_sym, &n_sym, delta, sum_sym) == AIM_OK &&
                aim_integrate_basins_sym_tol(ctx, w, tol_n, tol_e, 0, 1, AIM_SYM_C1, 1, c1, rep_c1, &n_c1, NULL, sum_c1) == AIM_OK,
                "sym_tol with MAXIMAL symmetry and with C1")) goto done;
    if (!expect(n_sym == 1 && n_c1 == 2, "MAXIMAL integrates one of the two equivalent atoms, C1 integrates both")) {
        fprintf(stderr, "      n_unique_computed: MAXIMAL %d, C1 %d\n", (int)n_sym, (int)n_c1);
        goto done;
    }
    for (int a = 0; a < 2; ++a) {
        if (!expect(sym[a].atom_index == a && c1[a].atom_index == a && fabs(sym[a].N - c1[a].N) < 1e-9 &&
                    fabs(sym[a].E_BIE - c1[a].E_BIE) < 1e-9 && fabs(sym[a].G - c1[a].G) < 1e-9 &&
                    fabs(sym[a].dipole[2] - c1[a].dipole[2]) < 1e-9 && rep_sym[a].converged && rep_c1[a].converged,
                    "the unfolded atom has the numbers of its independent C1 integration")) goto done;
    }
    if (!expect(fabs(sym[0].dipole[2] + sym[1].dipole[2]) < 1e-9 && fabs(sym[0].center[2] + 0.7) < 1e-12 &&
                fabs(sym[1].center[2] - 0.7) < 1e-12 && fabs(sym[1].q - (1.0 - sym[1].N)) < 1e-12,
                "the unfolded partner is at its own site, with the dipole reflected and the charge q = Z - N")) goto done;
    /* the summary: sum N - n_electrons, sum L, sum E_BIE, max |L|; the population closes and the energy is the molecular one */
    aim_energy_breakdown mol;
    if (!expect(fabs(sum_sym[0]) < tol_n && fabs(sum_sym[0] - sum_c1[0]) < 1e-9 && fabs(sum_sym[2] - sum_c1[2]) < 1e-9 &&
                fabs(sum_sym[2] - (sym[0].E_BIE + sym[1].E_BIE)) < 1e-12 && fabs(sum_sym[1]) < 1e-5 &&
                aim_recompute_total_energy(ctx, w, NULL, &mol) == AIM_OK && fabs(sum_sym[2] - mol.e_total) < 3e-3,
                "the summary closes: population, Lagrangian and the molecular energy to 3e-3 Ha")) {
        fprintf(stderr, "      summary %.3e %.3e %.9f %.3e, molecular %.9f\n", sum_sym[0], sum_sym[1], sum_sym[2], sum_sym[3], mol.e_total);
        goto done;
    }
    /* without the unfolding the partner is left empty, and the summary still counts it */
    memset(none, 0x7f, sizeof(none));
    if (!expect(aim_integrate_basins_sym_tol(ctx, w, tol_n, tol_e, 0, 1, AIM_SYM_MAXIMAL, 0, none, NULL, &n_none, NULL, sum_c1) == AIM_OK &&
                n_none == 1 && none[1].N == 0.0 && none[1].E_BIE == 0.0 && fabs(none[0].N - sym[0].N) < 1e-12 &&
                fabs(sum_c1[0] - sum_sym[0]) < 1e-12 && fabs(sum_c1[2] - sum_sym[2]) < 1e-12,
                "without unfold_full_orbit the equivalent atom is not filled in, and the summary counts it")) goto done;
    ok = 1;
done:
    aim_wfn_destroy(w);
    (void)e_scf;
    return ok;
}

/* The ray route of aim_integrate_density_basins_bie integrates one attractor of each orbit of the group that the state certifies and
 * carries the others over by an operation of the group: the row of an image is that of its representative, with the
 * work of its report at zero, its own centre and the dipole that the operation gives, and with the symmetry off (the identity
 * alone) every attractor is integrated. Two states: RHF H2 (an orbit of two, a reflection) and RHF H3+ (an orbit of three, the
 * rotations of D3h and so a dipole that turns in a plane). */
static int ray_orbit_reuse_case(aim_ctx *ctx, const char *name, int32_t n_atoms, const double *Z, const double *xyz, int32_t charge,
                                int32_t n_images_expected, double tol_n, double tol_e, double tol_laplacian, double agree)
{
    const int64_t max_rays = 400000;
    enum { MAXA = 4 };
    aim_ctx *serial = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    aim_wfn *w = serial ? aim_wfn_from_geometry(serial, n_atoms, Z, xyz, charge, 1, NULL) : NULL;
    aim_ctx_destroy(serial);
    aim_ctx *plain = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    char err[160] = "";
    int ok = 0;
    aim_atom_result reused[MAXA], whole[MAXA];
    aim_basin_report rep_reused[MAXA], rep_whole[MAXA];
    aim_density_basins_report drep_reused, drep_whole;
    memset(reused, 0, sizeof(reused));
    memset(whole, 0, sizeof(whole));
    memset(rep_reused, 0, sizeof(rep_reused));
    memset(rep_whole, 0, sizeof(rep_whole));
    if (!expect(w != NULL && plain != NULL && n_atoms <= MAXA &&
                aim_ctx_set_param_str(plain, "sym.mode", "off", err, sizeof(err)) == AIM_OK &&
                (!(tol_laplacian > 0.0) || (aim_ctx_set_param_f64(plain, "basin.laplacian_tol", tol_laplacian) == AIM_OK &&
                                            aim_ctx_set_param_f64(ctx, "basin.laplacian_tol", tol_laplacian) == AIM_OK)),
                "an RHF state and a context with the symmetry off")) goto done;
    if (!expect(aim_integrate_density_basins_bie(ctx, w, NULL, tol_n, tol_e, max_rays, 1, MAXA, reused, rep_reused,
                                                 &drep_reused) == AIM_OK &&
                aim_integrate_density_basins_bie(plain, w, NULL, tol_n, tol_e, max_rays, 1, MAXA, whole, rep_whole,
                                                 &drep_whole) == AIM_OK &&
                drep_reused.n_basins == n_atoms && drep_whole.n_basins == n_atoms && drep_reused.n_unconverged_basins == 0 &&
                drep_whole.n_unconverged_basins == 0,
                "density BIE with the certified symmetry and with it off, both converged")) goto done;
    int32_t n_with_work = 0, n_whole_with_work = 0;
    for (int32_t a = 0; a < n_atoms; ++a) {
        if (rep_reused[a].n_points > 0 && rep_reused[a].n_rays > 0) ++n_with_work;
        if (rep_whole[a].n_points > 0 && rep_whole[a].n_rays > 0) ++n_whole_with_work;
        if (!expect(rep_reused[a].converged, "every row of the reused run is converged")) goto done;
    }
    if (!expect(rep_reused[0].n_points > 0 &&
                (n_images_expected < 0 ? n_atoms - n_with_work >= 1 : n_atoms - n_with_work == n_images_expected) &&
                n_whole_with_work == n_atoms,
                "an orbit is integrated once and the others are images with no work; with the symmetry off every atom is integrated")) {
        fprintf(stderr, "      %s: atoms with work: reused %d of %d (images expected %d, -1: at least one), whole %d\n", name,
                (int)n_with_work, (int)n_atoms, (int)n_images_expected, (int)n_whole_with_work);
        goto done;
    }
    /* no tolerance governs the volume: it follows the boundary and is held ten times looser, relative */
    for (int32_t a = 0; a < n_atoms; ++a) {
        const aim_atom_result *x = &reused[a], *y = &whole[a];
        if (!expect(x->atom_index == a && y->atom_index == a && fabs(x->nuclear_charge - y->nuclear_charge) < 1e-12 &&
                    fabs(x->N - y->N) < agree && fabs(x->G - y->G) < agree && fabs(x->K - y->K) < agree &&
                    fabs(x->L - y->L) < agree && fabs(x->V_BIE - y->V_BIE) < agree && fabs(x->E_BIE - y->E_BIE) < agree &&
                    fabs(x->volume - y->volume) < 10.0 * agree * y->volume && fabs(x->q - y->q) < agree &&
                    fabs(x->q - (x->nuclear_charge - x->N)) < 1e-12 &&
                    fabs(x->center[0] - y->center[0]) < 1e-9 && fabs(x->center[1] - y->center[1]) < 1e-9 &&
                    fabs(x->center[2] - y->center[2]) < 1e-9 && fabs(x->dipole[0] - y->dipole[0]) < agree &&
                    fabs(x->dipole[1] - y->dipole[1]) < agree && fabs(x->dipole[2] - y->dipole[2]) < agree,
                    "the image row has the numbers, the centre and the turned dipole of the row integrated without symmetry")) {
            fprintf(stderr, "      %s atom %d: N %.12f vs %.12f, E_BIE %.12f vs %.12f, center (%.9f %.9f %.9f) vs (%.9f %.9f %.9f),\n"
                            "      dipole (%.9f %.9f %.9f) vs (%.9f %.9f %.9f),\n"
                            "      G %.9f vs %.9f, K %.9f vs %.9f, V_BIE %.9f vs %.9f, volume %.6f vs %.6f\n",
                    name, (int)a, x->N, y->N, x->E_BIE, y->E_BIE, x->center[0],
                    x->center[1], x->center[2], y->center[0], y->center[1], y->center[2], x->dipole[0], x->dipole[1], x->dipole[2],
                    y->dipole[0], y->dipole[1], y->dipole[2], x->G, y->G, x->K, y->K, x->V_BIE, y->V_BIE, x->volume, y->volume);
            goto done;
        }
    }
    /* An image is its representative turned by an operation: the same numbers to rounding, a dipole of the same length and the same
     * component along the line to the centre of the molecule. The atoms of one orbit share the electrons equally, which the wedge must
     * meet much more closely than the tolerance that was asked for. */
    for (int32_t a = 0; a < n_atoms; ++a) {
        if (rep_reused[a].n_points > 0) continue;
        int found = 0;
        for (int32_t b = 0; b < n_atoms && !found; ++b) {
            const aim_atom_result *x = &reused[a], *y = &reused[b];
            if (!(rep_reused[b].n_points > 0)) continue;
            double xx = 0.0, yy = 0.0, xc = 0.0, yc = 0.0;
            for (int q = 0; q < 3; ++q) {
                xx += x->dipole[q] * x->dipole[q]; yy += y->dipole[q] * y->dipole[q];
                xc += x->dipole[q] * x->center[q]; yc += y->dipole[q] * y->center[q];
            }
            found = fabs(x->N - y->N) < 1e-12 && fabs(x->E_BIE - y->E_BIE) < 1e-12 && fabs(sqrt(xx) - sqrt(yy)) < 1e-6 &&
                    fabs(xc - yc) < 1e-6;
        }
        if (!expect(found, "an image row is a row that was integrated, turned by an operation of the group")) goto done;
    }
    const double electrons = aim_wfn_nelec(w);
    for (int32_t a = 0; a < n_atoms; ++a) {
        if (!expect(fabs(reused[a].N - electrons / n_atoms) < 1e-6, "equivalent atoms hold equal shares of the electrons")) {
            fprintf(stderr, "      %s atom %d: N %.12f, share %.12f (whole circle %.12f)\n", name, (int)a, reused[a].N,
                    electrons / n_atoms, whole[a].N);
            goto done;
        }
    }
    if (!expect(fabs(drep_reused.sum_N - drep_whole.sum_N) < agree &&
                fabs(drep_reused.closure_residual - drep_whole.closure_residual) < agree &&
                fabs(drep_reused.sum_L - drep_whole.sum_L) < agree,
                "the sums of the report are those of the integration of the whole")) goto done;
    ok = 1;
done:
    if (tol_laplacian > 0.0) (void)aim_ctx_set_param_f64(ctx, "basin.laplacian_tol", 0.0);
    aim_wfn_destroy(w);
    aim_ctx_destroy(plain);
    return ok;
}

static int test_ray_orbit_reuse(aim_ctx *ctx)
{
    const double zh2[2] = {1.0, 1.0};
    const double xyz_h2[6] = {0.0, 0.0, -0.7, 0.0, 0.0, 0.7};
    /* H3+ at 2.475 bohr: an equilateral triangle in the xy plane (circumradius 2.475/sqrt(3)), where the compact basis has the three
     * nuclear attractors, the three bond points and the ring point of the molecule (at 1.65 bohr it has a fourth attractor at the
     * centre). The coordinates carry the full D3h (rounded to 1e-6 the triangle is only C2v to the symmetry tolerance): one atom is
     * integrated and two are images, the dipoles of which turn in the plane. The tolerances are loose, one round of the integrator,
     * because it is the rows that are compared: the whole circle is then 6e-5 electrons off the exact 2/3. */
    const double zh3[3] = {1.0, 1.0, 1.0};
    const double xyz_h3[9] = {0.0, 1.428941916244324, 0.0, -1.2375, -0.714470958122162, 0.0, 1.2375, -0.714470958122162, 0.0};
    return ray_orbit_reuse_case(ctx, "H2", 2, zh2, xyz_h2, 0, 1, 5e-3, 1e-2, 0.0, 1e-7) &&
           ray_orbit_reuse_case(ctx, "H3+", 3, zh3, xyz_h3, 1, 2, 5e-2, 1e-1, 0.5, 1e-3);
}

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    int rc = 1;
    if (!expect(ctx != NULL, "context")) return 1;
    if (!test_attractor_and_density_bie(ctx)) goto done;
    if (!test_without_pair_density(ctx)) goto done;
    if (!test_held_nucleus_capacity(ctx)) goto done;
    if (!test_sym_tol(ctx)) goto done;
    if (!test_ray_orbit_reuse(ctx)) goto done;
    printf("PASS: BIE basin entry points and the symmetry-aware tolerance entry point agree with the atom integrations\n");
    rc = 0;
done:
    aim_ctx_destroy(ctx);
    return rc;
}
