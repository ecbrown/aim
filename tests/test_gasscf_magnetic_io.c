/*
 * test_gasscf_magnetic_io.c — /response/magnetic in aim_h5, and the command line of the magnetic GASSCF response
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * H2 CAS(2,2) (the lowest state of the compact basis is the Sigma+ ground state, with no symmetry doubt). The first-order
 * density and the basin tables that aim_eval_magnetic_response derives from it are written to an aim_h5 file, read back into a
 * wavefunction that was loaded from the same file and compared bit for bit; the loaded wavefunction then reproduces the induced
 * current, shielding and current-moment magnetizability (London) without the GASSCF run. The command line (aim magnetic --gasscf ... --h5) is run on the
 * same molecule and must give the same state, the same shieldings and a file that reads back to the same response.
 */

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif

#include "aim.h"
#include "aim_internal.h"
#include "aim_test_skip.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#  define popen _popen
#  define pclose _pclose
#endif

static int g_fail = 0;

#define CHECK(cond, ...)                                          \
    do {                                                          \
        if (!(cond)) {                                            \
            fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__);  \
            fprintf(stderr, __VA_ARGS__);                         \
            fputc('\n', stderr);                                  \
            g_fail = 1;                                           \
        }                                                         \
    } while (0)

#ifndef AIM_BINARY_DIR
#  define AIM_BINARY_DIR "."
#endif

static const double kZ[2] = {1.0, 1.0}, kXyz[6] = {0.0, 0.0, -0.7, 0.0, 0.0, 0.7};

static aim_gasscf_ensemble_spec *h2_spec(void)
{
    aim_gasscf_spec common = {.n_gas = 1, .gas_norb = {2}, .cum_min = {2}, .cum_max = {2}, .n_inactive = 0, .grad_tol = 1e-8, .max_iterations = 200};
    aim_gasscf_state_request req = {.has_multiplicity = 1, .multiplicity = 1, .irrep_component = -1,
        .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL, .ordinal = 0, .ordinal_index_base = 0, .raw_weight = 1.0, .selected = 1};
    aim_gasscf_ensemble_spec *spec = NULL;
    const aim_gasscf_ensemble_options eo = {.require_symmetry_restored = 0};
    return aim_gasscf_ensemble_spec_create(&common, 1, &req, &eo, &spec) == AIM_OK ? spec : NULL;
}

static int bitwise_equal(const double *a, const double *b, size_t n)
{
    return memcmp(a, b, n * sizeof(double)) == 0;
}

/* london = 1: the first-order density in the extended London basis (m = 4 n_AO); london = 0: one gauge origin, the AO basis (m = n_AO) */
static int round_trip(aim_ctx *ctx, const char *h5, int london)
{
    aim_wfn *seed = aim_wfn_from_geometry(ctx, 2, kZ, kXyz, 0, 0, NULL);
    aim_gasscf_ensemble_spec *spec = seed ? h2_spec() : NULL;
    if (!spec) { fprintf(stderr, "no seed or specification\n"); aim_wfn_destroy(seed); return 0; }
    aim_gasscf_magnetic_options opt;
    aim_gasscf_magnetic_options_default(&opt);
    opt.london = london;
    aim_gasscf_magnetic_report mrep;
    aim_gasscf_ensemble_report solve;
    aim_gasscf_ensemble_result *res = aim_wfn_run_gasscf_ensemble_magnetic(ctx, seed, spec, &opt, &mrep, &solve);
    const aim_wfn *agg = res ? aim_gasscf_ensemble_result_aggregate_wfn(res) : NULL;
    CHECK(agg && agg->mag_response, "the response was not attached (%s)", mrep.detail);
    if (!agg || !agg->mag_response) { aim_gasscf_ensemble_result_destroy(res); aim_gasscf_ensemble_spec_destroy(spec); aim_wfn_destroy(seed); return 0; }
    aim_magnetic_atom_result at[2], at2[2];
    aim_magnetic_response_report rep, rep2;
    double matrix[4], matrix2[4];
    memset(at, 0, sizeof(at)); memset(at2, 0, sizeof(at2));
    CHECK(aim_eval_magnetic_response(ctx, agg, at, matrix, &rep) == AIM_OK, "consumer on the attached response");
    if (!aim_has_hdf5()) {
        aim_test_skip("HDF5 is not built: no aim_h5 round trip");
        aim_gasscf_ensemble_result_destroy(res); aim_gasscf_ensemble_spec_destroy(spec); aim_wfn_destroy(seed);
        return 1;
    }
    remove(h5);
    CHECK(aim_h5_project_create(h5, "magnetic response round trip") == AIM_OK, "project create");
    CHECK(aim_h5_add_wfn_molecule(h5, "state", agg, "H2 CAS(2,2)") == AIM_OK, "add molecule");
    CHECK(aim_h5_write_magnetic_response(h5, agg, 2, at, matrix, &rep) == AIM_OK, "write the response");
    /* a second write replaces the first, and a response without tables is a valid record */
    CHECK(aim_h5_write_magnetic_response(h5, agg, 0, NULL, NULL, NULL) == AIM_OK, "write the density alone");
    {
        aim_wfn *none = aim_h5_load_molecule(h5, "state", NULL, NULL);
        int32_t nat = -1;
        CHECK(none && aim_h5_read_magnetic_response(h5, none, 2, at2, matrix2, &nat, &rep2) == AIM_OK && nat == 0 && none->mag_response,
              "a record with the density alone reads back with no tables");
        aim_wfn_destroy(none);
    }
    CHECK(aim_h5_write_magnetic_response(h5, agg, 2, at, matrix, &rep) == AIM_OK, "write the response again");
    aim_wfn *loaded = aim_h5_load_molecule(h5, "state", NULL, NULL);
    int32_t n_atoms = -1;
    CHECK(loaded && !loaded->mag_response, "the loaded wavefunction carries no response before the read");
    int32_t read_rc = loaded ? aim_h5_read_magnetic_response(h5, loaded, 2, at2, matrix2, &n_atoms, &rep2) : AIM_ERR_ARG;
    CHECK(read_rc == AIM_OK && n_atoms == 2, "read back: status %d (n_atoms %d) %s", (int)read_rc, (int)n_atoms, aim_last_error_detail());
    if (loaded && loaded->mag_response) {
        const aim_mag_response *a = agg->mag_response, *b = loaded->mag_response;
        const size_t m = (size_t)((a->london ? 4 : 1) * a->nao);
        CHECK(a->london == london, "the option london = %d was not honoured (response has %d)", london, (int)a->london);
        CHECK(a->nao == b->nao && a->london == b->london && a->kind == b->kind && a->n_pair == b->n_pair &&
              a->n_negative == b->n_negative && a->diagnostics == b->diagnostics, "integer fields");
        CHECK(a->c_au == b->c_au && bitwise_equal(a->gauge_origin, b->gauge_origin, 3) && bitwise_equal(a->chi, b->chi, 9) &&
              a->min_curvature == b->min_curvature && a->max_equation_residual == b->max_equation_residual, "real fields");
        CHECK(bitwise_equal(a->D1, b->D1, 3u * m * m), "the first-order density is not bitwise the one written");
        int tables = bitwise_equal(matrix, matrix2, 4);
        for (int k = 0; k < 2; ++k)
            tables = tables && at[k].atom_index == at2[k].atom_index && at[k].nmr_sigma_iso_ppm == at2[k].nmr_sigma_iso_ppm &&
                     at[k].chi_iso_local_au == at2[k].chi_iso_local_au && at[k].chi_zz_flux_au == at2[k].chi_zz_flux_au &&
                     at[k].nmr_sigma_intra_basin_ppm == at2[k].nmr_sigma_intra_basin_ppm &&
                     at[k].nmr_sigma_neighbor_flux_ppm == at2[k].nmr_sigma_neighbor_flux_ppm;
        CHECK(tables, "the basin tables are not bitwise those written");
        CHECK(rep2.chi_iso_mol_au == rep.chi_iso_mol_au && rep2.closure_error_chi == rep.closure_error_chi &&
              rep2.n_negative_rotation_curvatures == rep.n_negative_rotation_curvatures && rep2.n_atoms == 2, "the report");
        /* the loaded state, with the response read from the file, gives the current moment and the shieldings without the run */
        aim_magnetic_atom_result at3[2];
        aim_magnetic_response_report rep3;
        memset(at3, 0, sizeof(at3));
        CHECK(aim_eval_magnetic_response(ctx, loaded, at3, NULL, &rep3) == AIM_OK, "consumer on the loaded state");
        double worst = fabs(rep3.chi_iso_mol_au - rep.chi_iso_mol_au);
        for (int k = 0; k < 2; ++k) worst = fmax(worst, fabs(at3[k].nmr_sigma_iso_ppm - at[k].nmr_sigma_iso_ppm));
        printf("round trip (%s): D1 (%zu numbers) bitwise equal, tables equal; the loaded state gives chi_iso %.6e and sigma %.4f ppm "
               "(difference from the run %.1e)\n", london ? "London orbitals" : "one gauge origin", 3u * m * m,
               rep3.chi_iso_mol_au * AIM_C_AU * AIM_C_AU, at3[0].nmr_sigma_iso_ppm, worst);
        CHECK(worst < 1e-9, "the loaded state differs from the run by %.2e", worst);
    }
    /* refusals: another basis, and a file with no record */
    {
        const double Zl[2] = {3.0, 1.0}, xl[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 3.01};
        aim_wfn *lih = aim_wfn_from_geometry(ctx, 2, Zl, xl, 0, 0, NULL);
        CHECK(lih && aim_h5_read_magnetic_response(h5, lih, 0, NULL, NULL, NULL, NULL) == AIM_ERR_RANGE,
              "a response of another basis is refused");
        aim_wfn_destroy(lih);
        char other[1200];
        snprintf(other, sizeof(other), "%s.empty.aimh5", h5);
        remove(other);
        CHECK(aim_h5_project_create(other, "no response") == AIM_OK && aim_h5_add_wfn_molecule(other, "state", seed, "RHF") == AIM_OK,
              "second file");
        CHECK(aim_h5_read_magnetic_response(other, NULL, 0, NULL, NULL, NULL, NULL) == AIM_ERR_UNSUPPORTED,
              "a file without a record says so");
        CHECK(aim_h5_write_magnetic_response(other, seed, 0, NULL, NULL, NULL) == AIM_ERR_ARG, "a wavefunction without a response is refused");
        remove(other);
    }
    /* shifted moment_origin != gauge_origin (london=1), geometry mismatch, spin mismatch, tol=0, and outside_min_gap */
    if (london == 1) {
        aim_gasscf_magnetic_options o2;
        aim_gasscf_magnetic_options_default(&o2);
        o2.london = 1;
        o2.use_gauge_origin = 1;
        o2.gauge_origin[0] = 0.2; o2.gauge_origin[1] = -0.3; o2.gauge_origin[2] = 0.5;
        o2.degeneracy_tolerance = 0.0;
        aim_gasscf_magnetic_report mr2;
        aim_gasscf_ensemble_report sr2;
        aim_gasscf_ensemble_result *r2 = aim_wfn_run_gasscf_ensemble_magnetic(ctx, seed, spec, &o2, &mr2, &sr2);
        const aim_wfn *a2 = r2 ? aim_gasscf_ensemble_result_aggregate_wfn(r2) : NULL;
        CHECK(a2 && a2->mag_response, "shifted origin + tol=0 run succeeded (%s)", mr2.detail);
        if (a2 && a2->mag_response) {
            CHECK(a2->mag_response->gauge_origin[0] == 0.2 && fabs(a2->mag_response->moment_origin[0]) < 1e-12,
                  "london=1 keeps moment_origin at R_charge while gauge_origin is O");
            CHECK(aim_h5_write_magnetic_response(h5, a2, 0, NULL, NULL, NULL) == AIM_OK, "write shifted-origin response");
            aim_wfn *l2 = aim_h5_load_molecule(h5, "state", NULL, NULL);
            CHECK(l2 && aim_h5_read_magnetic_response(h5, l2, 0, NULL, NULL, NULL, NULL) == AIM_OK &&
                  bitwise_equal(a2->mag_response->moment_origin, l2->mag_response->moment_origin, 3) &&
                  bitwise_equal(a2->mag_response->gauge_origin, l2->mag_response->gauge_origin, 3),
                  "moment_origin_bohr round-trips distinctly from gauge_origin_bohr");
            if (l2) {
                /* spin mismatch refusal */
                l2->has_spin_1rdm = 1;
                l2->spin_two_S = 2;
                CHECK(aim_h5_read_magnetic_response(h5, l2, 0, NULL, NULL, NULL, NULL) == AIM_ERR_RANGE &&
                      strncmp(aim_last_error_detail(), "magnetic_response_spin_mismatch", 31) == 0,
                      "spin mismatch refused (%s)", aim_last_error_detail());
                l2->has_spin_1rdm = 0;
                l2->spin_two_S = 0;
                /* geometry mismatch refusal: rigid translation keeps AO centers locked to nuclei */
                const int32_t n_terms = l2->ao_term_off[l2->nao];
                for (int32_t a = 0; a < l2->n_atoms; ++a) l2->atom_xyz[3 * a + 2] += 0.01;
                for (int32_t t = 0; t < n_terms; ++t) l2->terms[t].center[2] += 0.01;
                CHECK(aim_h5_read_magnetic_response(h5, l2, 0, NULL, NULL, NULL, NULL) == AIM_ERR_RANGE &&
                      strncmp(aim_last_error_detail(), "magnetic_response_geometry_mismatch", 35) == 0,
                      "geometry mismatch refused (%s)", aim_last_error_detail());
                for (int32_t a = 0; a < l2->n_atoms; ++a) l2->atom_xyz[3 * a + 2] -= 0.01;
                for (int32_t t = 0; t < n_terms; ++t) l2->terms[t].center[2] -= 0.01;
            }
            aim_wfn_destroy(l2);
        }
        aim_gasscf_ensemble_result_destroy(r2);
    }
    /* open-shell S > 0 sets orbital_only == 1 and max_two_spin_S == 2 */
    if (london == 1) {
        aim_gasscf_spec common = {.n_gas = 1, .gas_norb = {2}, .cum_min = {2}, .cum_max = {2}, .n_inactive = 0, .grad_tol = 1e-8, .max_iterations = 200};
        aim_gasscf_state_request req = {.has_multiplicity = 1, .multiplicity = 3, .irrep_component = -1,
            .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL, .ordinal = 0, .ordinal_index_base = 0, .raw_weight = 1.0, .selected = 1};
        aim_gasscf_ensemble_spec *tspec = NULL;
        const aim_gasscf_ensemble_options eo = {.require_symmetry_restored = 0};
        if (aim_gasscf_ensemble_spec_create(&common, 1, &req, &eo, &tspec) == AIM_OK) {
            aim_gasscf_magnetic_options topt;
            aim_gasscf_magnetic_options_default(&topt);
            aim_gasscf_magnetic_report tmrep;
            aim_gasscf_ensemble_report tsolve;
            aim_gasscf_ensemble_result *tres = aim_wfn_run_gasscf_ensemble_magnetic(ctx, seed, tspec, &topt, &tmrep, &tsolve);
            if (tres) {
                const aim_wfn *tagg = aim_gasscf_ensemble_result_aggregate_wfn(tres);
                CHECK(tmrep.orbital_only == 1 && tmrep.max_two_spin_S == 2 && tagg && tagg->mag_response &&
                      tagg->mag_response->orbital_only == 1 && tagg->mag_response->two_spin_S == 2,
                      "triplet sets orbital_only=1 and two_spin_S=2");
                aim_gasscf_ensemble_result_destroy(tres);
            } else {
                fprintf(stderr, "NOTE: H2 triplet CAS(2,2) skipped (%s | %s)\n", tmrep.detail, tsolve.detail);
            }
            aim_gasscf_ensemble_spec_destroy(tspec);
        }
    }
    /* degenerate multiplet member refuses individual evaluation while ensemble aggregate succeeds */
    if (london == 1) {
        const double Zh3[3] = {1.0, 1.0, 1.0};
        const double Xh3[9] = {0.0, 1.0, 0.0, -0.8660254037844386, -0.5, 0.0, 0.8660254037844386, -0.5, 0.0};
        aim_wfn *sh3 = aim_wfn_from_geometry(ctx, 3, Zh3, Xh3, 1, 0, NULL);
        if (sh3) {
            aim_gasscf_spec common = {.n_gas = 1, .gas_norb = {3}, .cum_min = {2}, .cum_max = {2}, .n_inactive = 0, .grad_tol = 1e-8, .max_iterations = 300};
            aim_gasscf_state_request reqs[3] = {
                {.has_multiplicity = 1, .multiplicity = 1, .irrep_component = -1, .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL, .ordinal = 0, .ordinal_index_base = 0, .raw_weight = 0.4, .selected = 1},
                {.has_multiplicity = 1, .multiplicity = 1, .irrep_component = -1, .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL, .ordinal = 1, .ordinal_index_base = 0, .raw_weight = 0.3, .selected = 1},
                {.has_multiplicity = 1, .multiplicity = 1, .irrep_component = -1, .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL, .ordinal = 2, .ordinal_index_base = 0, .raw_weight = 0.3, .selected = 1},
            };
            aim_gasscf_ensemble_spec *h3spec = NULL;
            const aim_gasscf_ensemble_options eo = {.require_symmetry_restored = 0};
            if (aim_gasscf_ensemble_spec_create(&common, 3, reqs, &eo, &h3spec) == AIM_OK) {
                aim_gasscf_magnetic_options h3opt;
                aim_gasscf_magnetic_options_default(&h3opt);
                aim_gasscf_magnetic_report h3mr;
                aim_gasscf_ensemble_report h3sr;
                aim_gasscf_ensemble_result *h3res = aim_wfn_run_gasscf_ensemble_magnetic(ctx, sh3, h3spec, &h3opt, &h3mr, &h3sr);
                CHECK(h3res != NULL && h3mr.n_multiplets >= 1, "H3+ E' multiplet solved (n_multiplets=%d, %s | %s)",
                      (int)h3mr.n_multiplets, h3mr.detail, h3sr.detail);
                if (h3res) {
                    const aim_wfn *m1 = aim_gasscf_ensemble_result_state_wfn(h3res, 1);
                    const aim_wfn *agg3 = aim_gasscf_ensemble_result_aggregate_wfn(h3res);
                    aim_magnetic_atom_result at3[3];
                    aim_magnetic_response_report rp3;
                    memset(at3, 0, sizeof(at3));
                    CHECK(m1 && !m1->mag_response && m1->mag_multiplet_size == 2, "multiplet member carries no individual response");
                    CHECK(m1 && aim_eval_magnetic_response(ctx, m1, at3, NULL, &rp3) == AIM_ERR_UNSUPPORTED &&
                          strncmp(aim_last_error_detail(), "degenerate_root_individual_response", 35) == 0,
                          "individual eval on multiplet member refused (%s)", aim_last_error_detail());
                    CHECK(agg3 && agg3->mag_response && aim_eval_magnetic_response(ctx, agg3, at3, NULL, &rp3) == AIM_OK,
                          "ensemble aggregate eval on H3+ multiplet succeeds");
                    aim_gasscf_ensemble_result_destroy(h3res);
                }
                aim_gasscf_ensemble_spec_destroy(h3spec);
            }
            aim_wfn_destroy(sh3);
        }
    }
    aim_wfn_destroy(loaded);
    aim_gasscf_ensemble_result_destroy(res);
    aim_gasscf_ensemble_spec_destroy(spec);
    aim_wfn_destroy(seed);
    return !g_fail;
}

#ifdef AIM_CLI_BIN_PATH
/* the command line of the same state */
static int cli_run(const char *h5)
{
    char xyz[1100], cmd[4096], line[1024];
    snprintf(xyz, sizeof(xyz), "%.1000s/magnetic_h2.xyz", AIM_BINARY_DIR);
    FILE *f = fopen(xyz, "w");
    if (!f) { fprintf(stderr, "cannot write %s\n", xyz); return 0; }
    fprintf(f, "2\nH2 compact basis\nH 0.0 0.0 -0.370424047632\nH 0.0 0.0 0.370424047632\n");
    fclose(f);
    remove(h5);
    snprintf(cmd, sizeof(cmd), "\"%.1000s\" magnetic --gasscf --inactive 0 --gas 2:2:2 --grad-tol 1e-8 --aimh5 \"%.1000s\" \"%.1000s\" 2>&1",
             AIM_CLI_BIN_PATH, h5, xyz);
    FILE *p = popen(cmd, "r");
    if (!p) { fprintf(stderr, "cannot run the command line\n"); return 0; }
    double energy = NAN, sigma[2] = {NAN, NAN}, chi_iso = NAN;
    int n_pairs = -1, london = -1, h5_line = 0, atoms = 0;
    while (fgets(line, sizeof(line), p)) {
        if (!strncmp(line, "GASSCF_MAGNETIC", 15)) {
            const char *e = strstr(line, " E="), *np = strstr(line, "n_pairs="), *lo = strstr(line, "london=");
            if (e) energy = atof(e + 3);
            if (np) n_pairs = atoi(np + 8);
            if (lo) london = atoi(lo + 7);
        } else if (!strncmp(line, "GIAO_GASSCF_CURRENT_MOMENT", 26)) {
            const char *c = strstr(line, "chi_current_moment_iso=");
            if (c) chi_iso = atof(c + 23);
            CHECK(strstr(line, "current-moment magnetizability (London)") != NULL, "the line does not name the quantity");
        } else if (!strncmp(line, "  atom ", 7) && atoms < 2) {
            const char *s = strstr(line, "nmr_sigma_iso=");
            if (s) sigma[atoms++] = atof(s + 14);
        } else if (!strncmp(line, "MAGNETIC_RESPONSE_H5", 20)) h5_line = 1;
    }
    const int status = pclose(p);
    CHECK(status == 0, "command line exit status %d", status);
    CHECK(fabs(energy - (-1.151083718169)) < 1e-8, "energy %.12f", energy);
    CHECK(n_pairs == 24 && london == 1, "pairs %d london %d", n_pairs, london);
    CHECK(fabs(sigma[0] - 26.9314) < 2e-3 && fabs(sigma[1] - 26.9314) < 2e-3, "shieldings %.4f %.4f (Dalton MCSCF 26.9314)", sigma[0], sigma[1]);
    CHECK(isfinite(chi_iso), "chi_iso");
    CHECK(h5_line, "the command line did not report the file");
    printf("command line: E %.12f, %d pairs, sigma %.4f %.4f ppm, chi_iso %.6e (Gaussian au)\n", energy, n_pairs, sigma[0], sigma[1], chi_iso);
    if (!aim_has_hdf5()) return !g_fail;
    aim_wfn *w = aim_h5_load_molecule(h5, "state", NULL, NULL);
    aim_magnetic_atom_result at[2];
    aim_magnetic_response_report rep;
    int32_t n = -1;
    CHECK(w && aim_h5_read_magnetic_response(h5, w, 2, at, NULL, &n, &rep) == AIM_OK && n == 2, "the file of the command line reads back");
    CHECK(w && w->mag_response && fabs(at[0].nmr_sigma_iso_ppm - sigma[0]) < 2e-4, "the stored shielding equals the printed one");
    aim_wfn_destroy(w);
    return !g_fail;
}
#endif

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx) return 2;
    char h5[1100];
    snprintf(h5, sizeof(h5), "%.1000s/magnetic_roundtrip.aimh5", AIM_BINARY_DIR);
    int ok = round_trip(ctx, h5, 1);
    ok = round_trip(ctx, h5, 0) && ok;
#ifdef AIM_CLI_BIN_PATH
    {
        char h5c[1100];
        snprintf(h5c, sizeof(h5c), "%.1000s/magnetic_cli.aimh5", AIM_BINARY_DIR);
        ok = cli_run(h5c) && ok;
        remove(h5c);
    }
#else
    aim_test_skip("the command line binary is not part of this build");
#endif
    remove(h5);
    aim_ctx_destroy(ctx);
    if (!ok || g_fail) fprintf(stderr, "magnetic response persistence and command line test failed\n");
    return aim_test_status((ok && !g_fail) ? 0 : 1);
}
