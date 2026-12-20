/*
 * test_sym_state.c -- the symmetry state of a run: one certificate, its residuals, the tolerance and where it came from
 *
 *   1. one certificate per run. A scalar run used to certify the group five times (critical points, paths, flow, BIE,
 *      AOM) with a tolerance of its own each; it makes one and every stage takes its group from it. The context counts
 *      the certificates it evaluates; a run of water makes exactly one, and /aim/symmetry of the file records it.
 *   2. benzene. The native RHF density is D6h to rounding (it starts with the degenerate pair that the cutoff of the core
 *      Hamiltonian splits occupied whole and stops on the rotation of its occupied space): all 24 operations are certified
 *      by the orbitals at the declared tolerance and at the default 1e-8. A density that is symmetric only to the
 *      convergence of its SCF is the same benzene with the two members of its HOMO pair occupied 2 -+ 3e-7: the orbital
 *      certificate measures the commutator of U with the occupations (the leakage of the occupied space, the sine of the
 *      largest principal angle, is zero: the pair spans it), 6e-7 times the mixing for the operations that take a member
 *      into a mixture and 1e-12 for the ones that keep it. The state declares its SCF convergence, so the certificate is
 *      held to ten times it; without the declaration (the default 1e-8) those operations are rejected, each with its
 *      residual, and the report says that they are within a factor 1e3 of the tolerance; --sym-state-tol 5e-6 certifies
 *      all 24 again. The sampling stencil, run on the same state, finds the same operations exact and the same ones off.
 *      Nothing is symmetrized.
 *      factor, so the state says so in one sentence (the two groups, the largest residual, that no convergence is
 *      declared, the --sym-state-tol that certifies the larger group, found by certifying again), and /aim/symmetry
 *      and the JSON carry it; a declared state, a tolerance the user set, and a density that misses by more than a
 *      factor of 100 each give the notice that fits or none.
 *   3. the mode: report certifies and reports and hands every stage the trivial group; off evaluates no certificate.
 *   4. the declaration travels: WFX, AIM-H5 and the native SCF carry the convergence.
 *   5. one site off its image costs the operations that need it, not the group: ammonia with one hydrogen moved by
 *      1e-4 bohr in its own mirror plane. Certified at 1e-3 the group is C3v; at a site tolerance of 1e-6 the
 *      attractors close only under {E, sigma_v}, which the flow then uses (three representatives, not four and not
 *      two), the state records that it was reduced, and the populations are those of the C1 run.
 *   6. a Gaussian density-fitted cartoon has no pair density to test (its XC modes are not carried in a form the test reads):
 *      the certificate judges it on rho and its gradient, and the cartoon of water is C2v, as the density it fits.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define CHECK(c, ...) \
    do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

#ifdef AIM_HAVE_HDF5
static int file_contains(const char *path, const char *needle)
{
    FILE *f = fopen(path, "rb");
    if (!f) return 0;
    const size_t nl = strlen(needle);
    char *buf = (char *)malloc(1u << 20);
    size_t keep = 0, got;
    int found = 0;
    while (buf && !found && (got = fread(buf + keep, 1, (1u << 20) - keep, f)) > 0) {
        const size_t n = keep + got;
        for (size_t i = 0; i + nl <= n && !found; ++i) found = memcmp(buf + i, needle, nl) == 0;
        keep = nl > 1 && n >= nl - 1 ? nl - 1 : 0;
        if (keep) memmove(buf, buf + n - keep, keep);
    }
    free(buf);
    fclose(f);
    return found;
}
#endif

static void ring(double *xyz, int32_t *n, double *Z, double z, int n_fold, double r)
{
    for (int k = 0; k < n_fold; ++k) {
        const double a = 2.0 * 3.14159265358979323846 * (double)k / (double)n_fold;
        Z[*n] = z;
        xyz[3 * *n + 0] = r * cos(a);
        xyz[3 * *n + 1] = r * sin(a);
        xyz[3 * *n + 2] = 0.0;
        ++*n;
    }
}

int main(void)
{
    char wfx[512], h5[512];
    snprintf(wfx, sizeof(wfx), "%s", AIM_BINARY_DIR "/test_sym_state_water.wfx");
    snprintf(h5, sizeof(h5), "%s", AIM_BINARY_DIR "/test_sym_state_water.aimh5");

#ifdef AIM_HAVE_HDF5
    /* --- water: one certificate per run, the declaration through WFX and H5 ------------------------------------ */
    {
        aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        CHECK(ctx != NULL, "context");
        const double Z[3] = {8.0, 1.0, 1.0};
        const double xyz[9] = {0.0, 0.0, 0.22, 1.43, 0.0, -0.89, -1.43, 0.0, -0.89};
        double e = 0.0;
        aim_wfn *w = aim_wfn_from_geometry(ctx, 3, Z, xyz, 0, 1, &e);
        CHECK(w != NULL, "native RHF water");
        CHECK(w->scf_conv == AIM_NATIVE_SCF_DENSITY_TOL, "native RHF declares its convergence: %.3e", w->scf_conv);
        CHECK(aim_wfn_write_wfx3(w, wfx) == AIM_OK, "write WFX");
        aim_wfn *w2 = aim_wfn_load_wfx(wfx, NULL);
        CHECK(w2 && w2->scf_conv == w->scf_conv, "the declaration survives the WFX round trip: %.3e", w2 ? w2->scf_conv : -1.0);
        aim_wfn_destroy(w2);
        CHECK(aim_wfx_to_h5(wfx, h5) == AIM_OK, "WFX to AIM-H5");
        int32_t st = 0, fmt = 0, rep = 0;
        double oe = 0.0;
        aim_wfn *w3 = aim_wfn_load_file(h5, &fmt, &oe, &rep, &st);
        CHECK(w3 && w3->scf_conv == w->scf_conv, "the declaration survives AIM-H5: %.3e", w3 ? w3->scf_conv : -1.0);
        aim_wfn_destroy(w3);
        aim_wfn_destroy(w);

        aim_ctx *run = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        CHECK(run != NULL && aim_sym_certificate_count(run) == 0, "fresh context counts nothing");
        CHECK(aim_ctx_set_param_f64(run, "basin.population_tolerance", 1e-2) == AIM_OK, "coarse tolerance");
        CHECK(aim_ctx_set_param_str(run, "basin.bie_partition", "topological_component_sum", NULL, 0) == AIM_OK,
              "select the component sum for the polyatomic symmetry run");
        aim_h5_project_options po;
        memset(&po, 0, sizeof(po));
        po.compute_bie = AIM_H5_BIE_ON;
        po.scale_factor = 0.5;
        int32_t ncp = 0, nat = 0;
        int32_t rc = aim_h5_run_project_ext(run, h5, &po, &ncp, &nat);
        CHECK(rc == AIM_OK || rc == AIM_ERR_CONVERGE, "project run: rc %d", (int)rc);
        /* where the time after the basins went: the stages of the AOM and the integrals are in the file */
        CHECK(aim_sym_stage_ns(run, AIM_SYM_STAGE_AOM) > 0 && aim_sym_work_count(run, AIM_SYM_WORK_AOM_PSI) > 0 &&
                  file_contains(h5, "aom_ownership_and_orbitals_sec") && file_contains(h5, "integrals_1e_sec"),
              "/aim/debug/stage_times of the run (AOM %.3f s, integrals %.3f s)", 1e-9 * (double)aim_sym_stage_ns(run, AIM_SYM_STAGE_AOM),
              1e-9 * (double)aim_sym_stage_ns(run, AIM_SYM_STAGE_INTS));
        const int64_t n_cert = aim_sym_certificate_count(run);
        CHECK(n_cert == 1, "a run evaluates exactly one symmetry certificate; it evaluated %lld", (long long)n_cert);
        aim_h5_symmetry_report sr;
        CHECK(aim_h5_read_symmetry(h5, &sr) == AIM_OK, "read /aim/symmetry");
        printf("water: %s\n", sr.summary);
        CHECK(sr.mode == AIM_SYM_MODE_AUTO && sr.certificate_evaluations == 1 && sr.n_found == 4 && sr.n_used == 4 &&
                  sr.n_rejected == 0 && strcmp(sr.label_used, "C2v") == 0 && sr.certificate_kind == AIM_SYM_CERT_ORBITAL &&
                  sr.sentinel == 0 && sr.residuals_measured == 1 && sr.state_tol_source == AIM_SYM_TOL_DECLARED &&
                  fabs(sr.state_tol - 1e-6) < 1e-12 && fabs(sr.declared_scf_convergence - 1e-7) < 1e-15,
              "report: mode %d, %d certificates, %d of %d operations %s, tolerance source %d, state tol %.3e",
              (int)sr.mode, (int)sr.certificate_evaluations, (int)sr.n_used, (int)sr.n_found, sr.label_used,
              (int)sr.state_tol_source, sr.state_tol);
        aim_h5_symmetry_op ops[8];
        int32_t n_ops = 0;
        CHECK(aim_h5_read_symmetry_ops(h5, 8, ops, &n_ops) == AIM_OK && n_ops == 4, "operations of the report");
        for (int32_t k = 0; k < n_ops; ++k) {
            CHECK(ops[k].kept == 1 && ops[k].residual_ratio <= 1.0 && ops[k].near_miss == 0 && ops[k].residual_leak < 1e-9 &&
                      ops[k].residual_unitary < 1e-9 && ops[k].residual_rho == 0.0,
                  "water op %s: leakage %.2e", ops[k].name, ops[k].residual_leak);
        }
        aim_ctx_destroy(run);

        /* the mode: report certifies and computes in C1; off evaluates no certificate */
        for (int mode = 1; mode <= 2; ++mode) {
            char h5m[512];
            snprintf(h5m, sizeof(h5m), "%s_mode%d.aimh5", AIM_BINARY_DIR "/test_sym_state_water", mode);
            CHECK(aim_wfx_to_h5(wfx, h5m) == AIM_OK, "WFX to AIM-H5 (mode %d)", mode);
            aim_ctx *mc = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
            CHECK(mc && aim_ctx_set_param_str(mc, "sym.mode", mode == 1 ? "report" : "off", NULL, 0) == AIM_OK, "mode");
            aim_h5_project_options pg;
            memset(&pg, 0, sizeof(pg));
            pg.graph_only = 1;
            rc = aim_h5_run_project_ext(mc, h5m, &pg, &ncp, &nat);
            CHECK(rc == AIM_OK || rc == AIM_ERR_CONVERGE, "graph run (mode %d): rc %d", mode, (int)rc);
            CHECK(aim_h5_read_symmetry(h5m, &sr) == AIM_OK, "read /aim/symmetry (mode %d)", mode);
            printf("water, mode %d: %s\n", mode, sr.summary);
            CHECK(sr.mode == mode, "mode recorded: %d", (int)sr.mode);
            if (mode == 1) {
                CHECK(sr.certificate_evaluations == 1 && sr.n_used == 4 && aim_sym_certificate_count(mc) == 1,
                      "report mode certifies once (%lld) and keeps the certified group in the report", (long long)sr.certificate_evaluations);
            } else {
                CHECK(sr.certificate_evaluations == 0 && aim_sym_certificate_count(mc) == 0 && sr.n_used == 1,
                      "off mode evaluates no certificate (%lld)", (long long)sr.certificate_evaluations);
            }
            aim_ctx_destroy(mc);
        }
        /* the group a stage is given */
        {
            aim_wfn *wm = aim_wfn_load_file(h5, &fmt, &oe, &rep, &st);
            CHECK(wm != NULL, "reload water");
            static const char *const modes[3] = {"auto", "report", "off"};
            static const int32_t expect[3] = {4, 1, 1};
            for (int m = 0; m < 3; ++m) {
                aim_ctx *c3 = aim_ctx_create(AIM_EXEC_SERIAL, 1);
                CHECK(c3 && aim_ctx_set_param_str(c3, "sym.mode", modes[m], NULL, 0) == AIM_OK, "mode param");
                aim_sym_group g;
                CHECK(aim_sym_get_wfn(c3, wm, &g) == AIM_OK && g.n_ops == expect[m],
                      "a stage in mode %s is given %d operations (expected %d)", modes[m], (int)g.n_ops, (int)expect[m]);
                aim_sym_group_free(&g);
                CHECK(aim_sym_certificate_count(c3) == (m == 0 ? 1 : 0), "certificates in mode %s: %lld", modes[m],
                      (long long)aim_sym_certificate_count(c3));
                aim_ctx_destroy(c3);
            }
            /* --c1 is the alias of off */
            aim_ctx *c4 = aim_ctx_create(AIM_EXEC_SERIAL, 1);
            CHECK(c4 && aim_ctx_set_param_str(c4, "basin.c1_symmetry", "on", NULL, 0) == AIM_OK, "c1");
            CHECK(aim_sym_mode(c4) == AIM_SYM_MODE_OFF, "--c1 is --symmetry off");
            aim_ctx_destroy(c4);
            aim_wfn_destroy(wm);
        }
        aim_ctx_destroy(ctx);
    }
    printf("ok: one certificate per run, the modes, the declaration\n");
    fflush(stdout);
#else
    printf("skip: no HDF5, the run drivers and /aim/symmetry are not built\n");
#endif

    /* --- benzene ----------------------------------------------------------------------------------------------- */
    {
        aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        CHECK(ctx != NULL, "context");
        double Z[12], xyz[36];
        int32_t n = 0;
        ring(xyz, &n, Z, 6.0, 6, 2.64);
        ring(xyz, &n, Z, 1.0, 6, 4.69);
        time_t t0 = time(NULL);
        double e = 0.0;
        aim_wfn *w = aim_wfn_from_geometry(ctx, n, Z, xyz, 0, 1, &e);
        CHECK(w != NULL, "native RHF benzene");
        printf("benzene RHF: %ld s, declared SCF convergence %.1e\n", (long)(time(NULL) - t0), w->scf_conv);

        /* the native RHF starts with the degenerate pair that the cutoff of the core Hamiltonian splits occupied whole, and stops on
         * the rotation of its occupied space (the density), not on a gradient: its density is D6h to rounding, and the orbital
         * certificate keeps the 24 operations at the declared tolerance and at the default */
        aim_sym_state *st = NULL;
        CHECK(aim_sym_state_build_wfn(ctx, w, &st) == AIM_OK && st, "state of benzene");
        printf("benzene, declared: %s\n", st->summary);
        CHECK(st->notice[0] == '\0' && st->notice_n_window == 0 && st->notice_tol == 0.0, "a state that is certified for its whole frame has no notice");
        CHECK(st->certificate_kind == AIM_SYM_CERT_ORBITAL && st->n_found == 24 && strcmp(st->found.schoenflies, "D6h") == 0 &&
                  st->tols.state_tol_source == AIM_SYM_TOL_DECLARED && fabs(st->tols.state_tol - 1e-6) < 1e-12 && st->n_used == 24 &&
                  st->n_rejected == 0,
              "declared: certificate %d, %d found, symbol %s, state tol %.2e, %d used, %d rejected", (int)st->certificate_kind,
              (int)st->n_found, st->found.schoenflies, st->tols.state_tol, (int)st->n_used, (int)st->n_rejected);
        double scf_leak = 0.0;
        for (int32_t k = 1; k < st->n_found; ++k) scf_leak = fmax(scf_leak, fmax(st->ops[k].res_leak, st->ops[k].res_occupation));
        CHECK(scf_leak < 1e-9, "the leakage of the occupied space of the converged benzene is %.3e: the SCF density is symmetric to rounding", scf_leak);
        aim_sym_state_free(st);
        const double scf_conv = w->scf_conv;
        w->scf_conv = 0.0;
        st = NULL;
        CHECK(aim_sym_state_build_wfn(ctx, w, &st) == AIM_OK && st, "state of benzene without declaration");
        CHECK(st->tols.state_tol_source == AIM_SYM_TOL_DEFAULT && fabs(st->tols.state_tol - 1e-8) < 1e-20 && st->n_used == 24 && st->n_rejected == 0,
              "undeclared (1e-8): %d of 24 used, %d rejected", (int)st->n_used, (int)st->n_rejected);
        aim_sym_state_free(st);
        w->scf_conv = scf_conv;
        printf("benzene: the converged density is D6h to %.1e: 24 of 24 operations at the declared tolerance and at 1e-8\n", scf_leak);

        aim_wfn_destroy(w);

        /* A density that is symmetric only to 1e-7 or so, the size that an SCF stopped on a gradient used to leave: the same benzene
         * with one carbon moved by 1e-6 bohr, within a geometry tolerance of 2e-6 (so that the 24 operations are still found). The
         * integrals are not invariant to 1e-10 under the operations that move it, the SCF builds with the others, and the density
         * is symmetric to the displacement. The orbital certificate measures how far the image of the occupied space under each
         * operation leaves it (the sine of the largest principal angle, first order like a density residual): exact for the
         * operations that keep the displaced atom where it is, of the size of the displacement for the others. */
        CHECK(aim_ctx_set_param_f64(ctx, "sym.geom_tol", 2e-6) == AIM_OK, "geometry tolerance 2e-6");
        xyz[0] += 1e-6;
        w = aim_wfn_from_geometry(ctx, n, Z, xyz, 0, 1, &e);
        CHECK(w != NULL, "native RHF benzene, one carbon off by 1e-6 bohr");
        printf("benzene with one carbon off by 1e-6 bohr: declared SCF convergence %.1e\n", w->scf_conv);
        /* the declaration: held to ten times the SCF convergence */
        st = NULL;
        CHECK(aim_sym_state_build_wfn(ctx, w, &st) == AIM_OK && st, "state of displaced benzene");
        printf("displaced benzene, declared: %s\n", st->summary);
        CHECK(st->certificate_kind == AIM_SYM_CERT_ORBITAL && st->n_found == 24 && strcmp(st->found.schoenflies, "D6h") == 0 &&
                  st->tols.state_tol_source == AIM_SYM_TOL_DECLARED && fabs(st->tols.state_tol - 1e-6) < 1e-12,
              "declared: certificate %d, %d found, symbol %s, state tol %.2e", (int)st->certificate_kind, (int)st->n_found,
              st->found.schoenflies, st->tols.state_tol);
        /* the residual of each operation: exact for the ones that map each member of the pair onto itself (the subgroup the
         * pair is diagonal in), of the size of the splitting for the others; all of them are used exactly when none exceeds
         * the tolerance */
        double max_leak = 0.0;
        int n_exact = 0;
        char exact[24];
        memset(exact, 0, sizeof(exact));
        for (int32_t k = 1; k < st->n_found; ++k) {
            const double res = fmax(st->ops[k].res_leak, st->ops[k].res_occupation);
            if (res > max_leak) max_leak = res;
            if (res < 1e-10) { ++n_exact; exact[k] = 1; }
            /* the basis is mapped onto itself only to the displacement, so U is unitary to the displacement, not to its square */
            CHECK(st->ops[k].res_rho == 0.0 && st->ops[k].res_unitary <= 10.0 * st->ops[k].res_leak + 1e-13,
                  "op %d: max |U^T U - 1| %.2e against the leakage %.2e", (int)k, st->ops[k].res_unitary,
                  st->ops[k].res_leak);
        }
        CHECK(n_exact >= 1 && n_exact < 23 && max_leak > 1e-8 && max_leak < 1e-5,
              "displaced benzene: %d operations exact (those that keep the displaced atom where it is), worst residual of the others %.3e", n_exact, max_leak);
        CHECK((st->n_used == 24) == (max_leak <= st->tols.state_tol),
              "declared: %d of 24 used with a worst residual of %.2e against %.1e", (int)st->n_used, max_leak, st->tols.state_tol);
        const double max_leak_declared = max_leak;
        aim_sym_state_free(st);

        /* no declaration: the default tolerance rejects what the density is not symmetric to at 1e-8 */
        w->scf_conv = 0.0;
        st = NULL;
        CHECK(aim_sym_state_build_wfn(ctx, w, &st) == AIM_OK && st, "state of displaced benzene without declaration");
        printf("displaced benzene, undeclared: %s\n", st->summary);
        CHECK(st->tols.state_tol_source == AIM_SYM_TOL_DEFAULT && fabs(st->tols.state_tol - 1e-8) < 1e-20 &&
                  st->n_found == 24 && st->n_rejected > 0 && st->n_used + st->n_rejected == 24 && st->n_used >= 1 + n_exact &&
                  strcmp(st->found.schoenflies, "D6h") == 0,
              "undeclared: %d of %d used, %d rejected, tolerance %.1e, group %s", (int)st->n_used, (int)st->n_found,
              (int)st->n_rejected, st->tols.state_tol, st->used.schoenflies);
        CHECK(st->n_near_miss == st->n_rejected && st->worst_rejected_ratio > 1.0 && st->worst_rejected_ratio < 1e3,
              "every rejected operation is a near miss of the tolerance: %d of %d, worst ratio %.3g",
              (int)st->n_near_miss, (int)st->n_rejected, st->worst_rejected_ratio);
        int n_listed = 0;
        for (int32_t k = 1; k < st->n_found; ++k) {
            if (st->ops[k].kept) {
                CHECK(fmax(st->ops[k].res_leak, st->ops[k].res_occupation) <= st->tols.state_tol, "operation %d (%s) is used with a residual of %.2e", (int)k,
                      st->ops[k].name, fmax(st->ops[k].res_leak, st->ops[k].res_occupation));
                continue;
            }
            ++n_listed;
            CHECK(fmax(st->ops[k].res_leak, st->ops[k].res_occupation) > 1e-8 && st->ops[k].ratio > 1.0 && st->ops[k].name[0] != '\0' && !exact[k],
                  "rejected operation %d (%s) carries its residual", (int)k, st->ops[k].name);
        }
        CHECK(n_listed == st->n_rejected, "the rejected operations are listed");
        CHECK(fmax(st->worst_rejected_leak, st->worst_rejected_occupation) > 1e-8 &&
                  fmax(st->worst_rejected_leak, st->worst_rejected_occupation) <= max_leak_declared * 3.0 + 1e-6 &&
                  strstr(st->summary, "certifies D6h (24 operations)") != NULL,
              "the worst rejected residual %.3e (the run before: %.3e) and the report's suggestion",
              fmax(st->worst_rejected_leak, st->worst_rejected_occupation), max_leak_declared);
        const int32_t n_rejected_default = st->n_rejected;

        /* the notice: it names the two groups, the largest residual, the missing declaration and the option; the option
         * certifies the group the notice says, and the run keeps the group it certified */
        printf("benzene, notice: %s\n", st->notice);
        CHECK(st->notice[0] != '\0' && st->notice_n_window >= 1 && st->notice_n_window <= st->n_rejected,
              "notice for %d rejected operations within a factor 100 (worst ratio %.3g)", (int)st->notice_n_window,
              st->worst_rejected_ratio);
        CHECK(fabs(st->notice_ratio - st->worst_rejected_ratio) <= 1e-12 * st->worst_rejected_ratio,
              "the notice's ratio %.6g is the worst rejected ratio %.6g (every rejected operation is within a factor 100)",
              st->notice_ratio, st->worst_rejected_ratio);
        CHECK(strstr(st->notice, "group D6h (24 operations)") != NULL && strstr(st->notice, st->used.schoenflies) != NULL &&
                  strstr(st->notice, "the host declares no SCF convergence") != NULL && strstr(st->notice, "--sym-state-tol") != NULL &&
                  strstr(st->notice, "certifies D6h (24 operations)") != NULL,
              "the notice names the frame group, the certified group, the missing declaration and the option:\n%s", st->notice);
        CHECK(st->notice_n_used == 24 && strcmp(st->notice_group, "D6h") == 0 && st->notice_tol > st->tols.state_tol * st->notice_ratio &&
                  st->notice_tol <= AIM_SYM_NOTICE_RATIO * st->tols.state_tol,
              "the tolerance of the notice (%.2e) admits the worst residual (%.2e x %.3g) within a factor of %.0f of the tolerance",
              st->notice_tol, st->tols.state_tol, st->notice_ratio, AIM_SYM_NOTICE_RATIO);
        CHECK(strstr(st->summary, "certifies D6h (24 operations)") != NULL, "the summary line carries the checked option");
        {
            char want[32];
            snprintf(want, sizeof(want), "%.1e", st->notice_tol);
            CHECK(strstr(st->notice, want) != NULL, "the notice prints the tolerance %s", want);
        }
        const double notice_tol = st->notice_tol;
        aim_sym_state_free(st);

        /* the sampling stencil, run on the same state at the same tolerance, finds the same operations exact (those that keep the
         * displaced atom where it is) and the others off: its density residuals are a factor of a few below the leakage, which is
         * the sine of an angle between subspaces rather than a density difference */
        {
            aim_sym_group found;
            aim_sym_op_report *rs = (aim_sym_op_report *)calloc(AIM_SYM_MAX_OPS, sizeof(*rs));
            CHECK(rs != NULL, "memory");
            CHECK(aim_sym_certify_wfn(w, 2e-6, 1e-8, 1e-8, &found, rs) == AIM_OK && found.n_ops == 24, "sampling certificate");
            int n_samp_rejected = 0;
            for (int32_t k = 1; k < found.n_ops; ++k) {
                const int samp_exact = rs[k].res_rho < 1e-10 && rs[k].ratio <= 1.0;
                CHECK(samp_exact == (exact[k] != 0), "operation %d (%s): exact for the stencil %d, for the orbitals %d", (int)k,
                      rs[k].name, (int)samp_exact, (int)exact[k]);
                if (rs[k].ratio > 1.0) ++n_samp_rejected;
            }
            printf("displaced benzene: the sampling stencil rejects %d of 23 at 1e-8, the orbital certificate %d\n", n_samp_rejected,
                   (int)n_rejected_default);
            aim_sym_group_free(&found);
            free(rs);
        }

        /* the proof: the option of the notice, set, certifies the group it names and then there is nothing to notice */
        CHECK(aim_ctx_set_param_f64(ctx, "sym.state_tol", notice_tol) == AIM_OK, "the tolerance of the notice");
        st = NULL;
        CHECK(aim_sym_state_build_wfn(ctx, w, &st) == AIM_OK && st, "state at the tolerance of the notice");
        CHECK(st->n_used == 24 && strcmp(st->used.schoenflies, "D6h") == 0 && st->n_rejected == 0 && st->notice[0] == '\0',
              "--sym-state-tol %.1e gives %s with %d of 24 operations and no notice", notice_tol, st->used.schoenflies,
              (int)st->n_used);
        aim_sym_state_free(st);

        /* a tolerance the user set that the density misses by a small factor: the notice says it was set */
        CHECK(aim_ctx_set_param_f64(ctx, "sym.state_tol", 2e-8) == AIM_OK, "--sym-state-tol 2e-8");
        st = NULL;
        CHECK(aim_sym_state_build_wfn(ctx, w, &st) == AIM_OK && st, "state at 2e-8");
        CHECK(st->n_used < 24 && st->notice[0] != '\0' && strstr(st->notice, "set by --sym-state-tol") != NULL &&
                  strstr(st->notice, "declares no SCF") == NULL,
              "a user's tolerance is named as such (%d of 24 used):\n%s", (int)st->n_used, st->notice);
        aim_sym_state_free(st);

        /* a density that misses by more than a factor of 100 is not a near miss of a convergence: no notice, and the
         * summary has no suggestion either */
        CHECK(aim_ctx_set_param_f64(ctx, "sym.state_tol", 1e-10) == AIM_OK, "--sym-state-tol 1e-10");
        st = NULL;
        CHECK(aim_sym_state_build_wfn(ctx, w, &st) == AIM_OK && st, "state at 1e-10");
        CHECK(st->n_rejected > 0 && st->notice[0] == '\0' && st->notice_n_window == 0 && strstr(st->summary, "certifies") == NULL,
              "a miss by up to a factor %.3g of the tolerance is not noticed", st->worst_rejected_ratio);
        aim_sym_state_free(st);

        /* a declaration that is tighter than the density: the notice quotes it */
        aim_ctx *dctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        CHECK(dctx != NULL && aim_ctx_set_param_f64(dctx, "sym.geom_tol", 2e-6) == AIM_OK, "context (the geometry tolerance of the displaced atom)");
        w->scf_conv = 2e-9;
        st = NULL;
        CHECK(aim_sym_state_build_wfn(dctx, w, &st) == AIM_OK && st, "state with a declared convergence of 2e-9");
        CHECK(st->tols.state_tol_source == AIM_SYM_TOL_DECLARED && st->n_used < 24 && st->notice[0] != '\0' &&
                  strstr(st->notice, "ten times the SCF convergence 2.0e-09 that the state declares") != NULL,
              "a declaration is quoted (%d of 24 used):\n%s", (int)st->n_used, st->notice);
        aim_sym_state_free(st);
        aim_ctx_destroy(dctx);
        w->scf_conv = 0.0;

        /* a report run computes in C1 whatever it certifies: the notice does not say that the run would use the group */
        aim_ctx *rctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        CHECK(rctx != NULL && aim_ctx_set_param_str(rctx, "sym.mode", "report", NULL, 0) == AIM_OK &&
                  aim_ctx_set_param_f64(rctx, "sym.geom_tol", 2e-6) == AIM_OK, "report context");
        st = NULL;
        CHECK(aim_sym_state_build_wfn(rctx, w, &st) == AIM_OK && st, "state in report mode");
        CHECK(st->notice[0] != '\0' && strstr(st->notice, "certifies D6h (24 operations)") != NULL &&
                  strstr(st->notice, "the run then uses") == NULL,
              "the notice of a report run does not promise the group:\n%s", st->notice);
        aim_sym_state_free(st);
        aim_ctx_destroy(rctx);

        /* the user's tolerance overrides the declaration and the default; 5e-6 is above the residual of every operation
         * (the report's own suggestion would be the largest residual over the tolerance, times 1.01) */
        CHECK(aim_ctx_set_param_f64(ctx, "sym.state_tol", 5e-6) == AIM_OK, "--sym-state-tol 5e-6");
        st = NULL;
        CHECK(aim_sym_state_build_wfn(ctx, w, &st) == AIM_OK && st, "state of benzene at 5e-6");
        printf("displaced benzene, 5e-6: %s\n", st->summary);
        CHECK(st->n_used == 24 && st->tols.state_tol_source == AIM_SYM_TOL_USER && n_rejected_default > 0,
              "--sym-state-tol 5e-6 certifies all 24 (used %d; %d were rejected at the default)", (int)st->n_used,
              (int)n_rejected_default);
        aim_sym_state_free(st);
#ifdef AIM_HAVE_HDF5
        /* the record: a run on the benzene without its declaration writes the notice into /aim/symmetry, the JSON of that
         * file shows it, and the file read back from the JSON has it */
        {
            char bwfx[512], bh5[512], bjson[512], bh5b[512];
            snprintf(bwfx, sizeof(bwfx), "%s", AIM_BINARY_DIR "/test_sym_state_benzene.wfx");
            snprintf(bh5, sizeof(bh5), "%s", AIM_BINARY_DIR "/test_sym_state_benzene.aimh5");
            snprintf(bjson, sizeof(bjson), "%s", AIM_BINARY_DIR "/test_sym_state_benzene.json");
            snprintf(bh5b, sizeof(bh5b), "%s", AIM_BINARY_DIR "/test_sym_state_benzene_again.aimh5");
            CHECK(aim_wfn_write_wfx3(w, bwfx) == AIM_OK && aim_wfx_to_h5(bwfx, bh5) == AIM_OK, "benzene without its declaration, as a file");
            aim_ctx *run = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
            CHECK(run != NULL && aim_ctx_set_param_f64(run, "sym.geom_tol", 2e-6) == AIM_OK, "context (the geometry tolerance of the displaced atom)");
            aim_h5_project_options po;
            memset(&po, 0, sizeof(po));
            po.graph_only = 1;
            int32_t ncp = 0, nat = 0;
            const int32_t rc = aim_h5_run_project_ext(run, bh5, &po, &ncp, &nat);
            CHECK(rc == AIM_OK || rc == AIM_ERR_CONVERGE, "graph run of benzene: rc %d", (int)rc);
            aim_ctx_destroy(run);
            aim_h5_symmetry_report sr;
            CHECK(aim_h5_read_symmetry(bh5, &sr) == AIM_OK, "read /aim/symmetry of benzene");
            printf("benzene, /aim/symmetry: %s\n  notice: %s\n", sr.summary, sr.notice);
            CHECK(sr.n_found == 24 && sr.n_used < 24 && sr.state_tol_source == AIM_SYM_TOL_DEFAULT && sr.notice_n_window >= 1 &&
                      sr.notice_n_used == 24 && strcmp(sr.notice_group, "D6h") == 0 && sr.notice_tol > sr.state_tol &&
                      strstr(sr.notice, "group D6h (24 operations)") != NULL &&
                      strstr(sr.notice, "the host declares no SCF convergence") != NULL &&
                      strstr(sr.summary, "certifies D6h (24 operations)") != NULL,
                  "the file records the notice: %d of %d used, %d near, group %s:\n%s", (int)sr.n_used, (int)sr.n_found,
                  (int)sr.notice_n_window, sr.notice_group, sr.notice);
            CHECK(aim_json_export_file(bh5, bjson) == AIM_OK, "JSON of the file");
            static char text[1 << 18];
            FILE *fp = fopen(bjson, "rb");
            CHECK(fp != NULL, "open the JSON");
            const size_t got = fread(text, 1u, sizeof(text) - 1u, fp);
            text[got] = '\0';
            fclose(fp);
            CHECK(strstr(text, "\"symmetry\": {") != NULL && strstr(text, "\"frame_group\": \"D6h\"") != NULL &&
                      strstr(text, "\"notice\": {\"text\": \"the nuclear frame has group D6h (24 operations)") != NULL &&
                      strstr(text, "\"sym_state_tol\": ") != NULL && strstr(text, "\"group\": \"D6h\"") != NULL,
                  "the JSON carries the symmetry section and its notice");
            CHECK(aim_json_import_to_h5(bjson, bh5b) == AIM_OK, "the file back from the JSON");
            aim_h5_symmetry_report sr2;
            CHECK(aim_h5_read_symmetry(bh5b, &sr2) == AIM_OK && strcmp(sr2.notice, sr.notice) == 0 &&
                      sr2.notice_n_used == sr.notice_n_used && sr2.notice_tol == sr.notice_tol,
                  "the notice survives the JSON round trip");
        }
#endif
        aim_wfn_destroy(w);
        aim_ctx_destroy(ctx);
    }
    printf("ok: benzene\n");

    /* --- ammonia, one hydrogen 1e-4 bohr off its C3 image ------------------------------------------------------ */
    {
        aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        CHECK(ctx != NULL, "context");
        const double Z[4] = {7.0, 1.0, 1.0, 1.0};
        const double rho_h = 1.7730, z_h = -0.7156;
        double xyz[12] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        for (int k = 0; k < 3; ++k) {
            const double a = 2.0 * 3.14159265358979323846 * (double)k / 3.0;
            xyz[3 * (k + 1) + 0] = rho_h * cos(a) + (k == 0 ? 1e-4 : 0.0);
            xyz[3 * (k + 1) + 1] = rho_h * sin(a);
            xyz[3 * (k + 1) + 2] = z_h;
        }
        double e = 0.0;
        aim_wfn *w = aim_wfn_from_geometry(ctx, 4, Z, xyz, 0, 1, &e);
        CHECK(w != NULL, "native RHF ammonia");
        const aim_basin_flow_options fo = {1e-10, 2e-5, 1e-2, 128, 96};
        aim_basin_flow_result ref[8], res[8];
        aim_density_basins_report rrep, rpt;
        int32_t n_ref = -1, n_unique = -1;
        int32_t rc = aim_integrate_density_basins_flow_sym(ctx, w, NULL, &fo, AIM_SYM_C1, 8, ref, &rrep, &n_ref);
        CHECK(rc == AIM_OK || rc == AIM_ERR_CONVERGE, "C1 reference: rc %d", (int)rc);
        CHECK(rrep.n_basins == 4 && n_ref == 4, "C1 integrates every basin: %d basins, %d computed", (int)rrep.n_basins, (int)n_ref);
        int64_t streams_c1 = 0;
        for (int a = 0; a < 4; ++a) streams_c1 += ref[a].n_streams;

        /* the default tolerances see the displacement: the nuclei are Cs, and the group is {E, sigma_v} */
        rc = aim_integrate_density_basins_flow_sym(ctx, w, NULL, &fo, AIM_SYM_MAXIMAL, 8, res, &rpt, &n_unique);
        CHECK(rc == AIM_OK || rc == AIM_ERR_CONVERGE, "default tolerances: rc %d", (int)rc);
        CHECK(n_unique == 3, "default tolerances: Cs, 3 representatives expected, %d computed", (int)n_unique);

        /* a loose certificate admits C3v, a tight site tolerance does not */
        CHECK(aim_ctx_set_param_f64(ctx, "sym.geom_tol", 1e-3) == AIM_OK, "geom_tol");
        CHECK(aim_ctx_set_param_f64(ctx, "sym.state_tol", 1e-3) == AIM_OK, "state_tol");
        aim_sym_group g;
        CHECK(aim_sym_get_wfn(ctx, w, &g) == AIM_OK && g.n_ops == 6 && strcmp(g.schoenflies, "C3v") == 0,
              "certified at 1e-3: C3v with 6 operations, got %s with %d", g.schoenflies, (int)g.n_ops);
        aim_sym_group_free(&g);
        CHECK(aim_ctx_set_param_f64(ctx, "sym.site_tol", 1e-6) == AIM_OK, "site_tol");
        /* the search of the critical points restricts itself to the group only when it is asked to (cp.seed_thinning, off by default in
         * 0.0.2); without it the stage has no group, and records no site note */
        CHECK(aim_ctx_set_param_i64(ctx, "cp.seed_thinning", 1) == AIM_OK, "cp.seed_thinning");
#ifdef AIM_HAVE_HDF5
        aim_sym_state *st = NULL;
        CHECK(aim_sym_state_build_wfn(ctx, w, &st) == AIM_OK && st && st->n_used == 6, "state at 1e-3");
        aim_sym_state_install(ctx, st);
#endif
        n_unique = -1;
        rc = aim_integrate_density_basins_flow_sym(ctx, w, NULL, &fo, AIM_SYM_MAXIMAL, 8, res, &rpt, &n_unique);
        CHECK(rc == AIM_OK || rc == AIM_ERR_CONVERGE, "site tolerance 1e-6: rc %d", (int)rc);
        CHECK(n_unique == 3, "site tolerance 1e-6: {E, sigma_v} leaves 3 representatives, %d computed", (int)n_unique);
#ifdef AIM_HAVE_HDF5
        {
            int32_t n_cp = 0, n_flow = 0;
            for (int32_t i = 0; ctx->sym_state && i < ctx->sym_state->n_site_notes; ++i) {
                const aim_sym_site_note *nt = &ctx->sym_state->site_notes[i];
                if (nt->n_before != 6 || nt->n_after != 2 || !(nt->worst_dev > 1e-5)) continue;
                if (strcmp(nt->stage, "critical-point search") == 0) ++n_cp;
                if (strcmp(nt->stage, "flow attractors") == 0) ++n_flow;
            }
            CHECK(n_cp == 1 && n_flow == 1, "the state records that the stages used 2 of 6 operations (%d, %d)", (int)n_cp,
                  (int)n_flow);
            printf("ammonia, site tolerance 1e-6: %s\n", ctx->sym_state->summary);
            CHECK(strstr(ctx->sym_state->summary, "2 of 6 operations") != NULL, "the summary says so");
        }
#endif
        int64_t streams_sym = 0;
        for (int a = 0; a < 4; ++a) {
            streams_sym += res[a].n_streams;
            CHECK(fabs(res[a].N - ref[a].N) < 4e-2 && fabs(res[a].G - ref[a].G) < 5e-2 && fabs(res[a].K - ref[a].K) < 5e-2,
                  "basin %d: N %.5f vs %.5f (C1)", a, res[a].N, ref[a].N);
        }
        CHECK(streams_sym < streams_c1, "the subgroup saves integrations: %lld streams vs %lld", (long long)streams_sym,
              (long long)streams_c1);

        /* the site tolerance follows the state tolerance when it is not set: the full C3v is used */
        CHECK(aim_ctx_set_param_f64(ctx, "sym.site_tol", 0.0) == AIM_OK, "site_tol derived");
#ifdef AIM_HAVE_HDF5
        aim_sym_state_clear(ctx);
        st = NULL;
        CHECK(aim_sym_state_build_wfn(ctx, w, &st) == AIM_OK && st, "state at 1e-3, derived site tolerance");
        CHECK(st->tols.site_tol > 1e-3, "derived site tolerance %.2e", st->tols.site_tol);
        aim_sym_state_install(ctx, st);
#endif
        n_unique = -1;
        rc = aim_integrate_density_basins_flow_sym(ctx, w, NULL, &fo, AIM_SYM_MAXIMAL, 8, res, &rpt, &n_unique);
        CHECK(rc == AIM_OK || rc == AIM_ERR_CONVERGE, "derived site tolerance: rc %d", (int)rc);
        CHECK(n_unique == 2, "derived site tolerance: C3v leaves 2 representatives, %d computed", (int)n_unique);
        for (int a = 0; a < 4; ++a) {
            CHECK(fabs(res[a].N - ref[a].N) < 4e-2 && fabs(res[a].G - ref[a].G) < 5e-2,
                  "basin %d with C3v: N %.5f vs %.5f (C1)", a, res[a].N, ref[a].N);
        }
#ifdef AIM_HAVE_HDF5
        aim_sym_state_clear(ctx);
#endif
        aim_wfn_destroy(w);
        aim_ctx_destroy(ctx);
    }
    printf("ok: one site off its image\n");
    {
        aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        CHECK(ctx != NULL, "context");
        const double Z[3] = {8.0, 1.0, 1.0};
        const double xyz[9] = {0.0, 0.0, 0.22, 0.0, 1.43, -0.89, 0.0, -1.43, -0.89};
        double e = 0.0;
        aim_wfn *w = aim_wfn_from_geometry(ctx, 3, Z, xyz, 0, 1, &e);
        CHECK(w != NULL, "native RHF water");
        aim_gaussian_df_report rep;
        int32_t st = 0;
        aim_gaussian_df *gdf = aim_gaussian_df_build_wfn(ctx, w, NULL, NULL, &rep, &st);
        CHECK(gdf != NULL && st == AIM_OK, "the density fit of water");
        const aim_wfn *cw = aim_gaussian_df_cartoon_wfn(gdf);
        CHECK(cw != NULL, "the cartoon");
        aim_sym_group g;
        CHECK(aim_sym_get_wfn(ctx, cw, &g) == AIM_OK && g.n_ops == 4 && strcmp(g.schoenflies, "C2v") == 0,
              "the cartoon of water is certified C2v with 4 operations, got %s with %d", g.schoenflies, (int)g.n_ops);
        aim_sym_group_free(&g);
        aim_gaussian_df_destroy(gdf);
        aim_wfn_destroy(w);
        aim_ctx_destroy(ctx);
    }
    printf("ok: the density-fitted cartoon of water is certified C2v\n");
    printf("PASS: symmetry state\n");
    return 0;
}
