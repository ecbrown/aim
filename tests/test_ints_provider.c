/*
 * test_ints_provider.c — an external integral provider (shared library given as argv[1]) held to the same
 * element-wise gate as the internal engine, which is the reference; threaded results bitwise equal to serial.
 * Copyright (C) 2026 Eric C. Brown
 */
#include "ints_reference.h"
#include "aim_test_threads.h"

#define GATE 1e-11

static int n_fail = 0;

static void check(const char *what, double err, double tol)
{
    printf("  %-52s %.3e (gate %.0e)%s\n", what, err, tol, (err <= tol) ? "" : "  FAIL");
    if (!(err <= tol)) ++n_fail;
}

static double max_ref_err(const double *got, const double *want, size_t n)
{
    double m = 0.0;
    for (size_t i = 0; i < n; ++i) {
        double e = ref_err(got[i], want[i]);
        if (!(e <= m)) m = e;
    }
    return m;
}

static void compare_1e(const aim_ints *in, const aim_ints *ex)
{
    size_t n = (size_t)aim_ints_nao(in), nn = n * n;
    double *A = (double *)malloc(6 * nn * sizeof(double));
    if (aim_ints_int1e(in, A, A + nn, A + 2 * nn) != AIM_OK ||
        aim_ints_int1e(ex, A + 3 * nn, A + 4 * nn, A + 5 * nn) != AIM_OK) {
        fprintf(stderr, "FAIL: int1e\n");
        exit(2);
    }
    check("S, T, V against the internal engine", max_ref_err(A + 3 * nn, A, 3 * nn), GATE);
    free(A);
}

static void test_reference_cases(const char *path, const aim_ints_provider *prov)
{
    FILE *fh = fopen(path, "r");
    if (!fh) { fprintf(stderr, "FAIL: cannot open %s\n", path); exit(2); }
    static ref_case c;
    static ref_quartet q;
    while (ref_read_case(fh, &c)) {
        aim_wfn *w = ref_wfn(&c);
        aim_ints *in = aim_ints_create(w);
        int32_t rc = 0;
        aim_ints *ex = aim_ints_create_with_provider(w, prov, &rc);
        if (!in || !ex) { fprintf(stderr, "FAIL: handles (%d)\n", (int)rc); exit(2); }
        printf("%s (%s)\n", c.name, aim_ints_provider_name(ex));
        compare_1e(in, ex);
        double e_int = 0.0, e_ref = 0.0;
        int off[REF_MAX_SHELLS + 1] = {0};
        for (int s = 0; s < c.nshell; ++s) off[s + 1] = off[s] + ref_shell_nfunc(&c, s);
        for (int iq = 0; iq < c.nquartet; ++iq) {
            ref_read_quartet(fh, &q);
            int s[4];
            for (int a = 0; a < 4; ++a) {
                s[a] = -1;
                for (int32_t k = 0; k < aim_ints_nshells(in); ++k) {
                    int32_t nf = 0, ao[64];
                    aim_ints_shell(in, k, NULL, &nf, NULL, ao);
                    if (ao[0] == off[q.sh[a]] && nf == ref_shell_nfunc(&c, q.sh[a])) s[a] = k;
                }
                if (s[a] < 0) { fprintf(stderr, "FAIL: shell map\n"); exit(2); }
            }
            double *A = (double *)malloc(2 * (size_t)q.size * sizeof(double)), *B = A + q.size;
            if (aim_ints_eri_shells(in, s[0], s[1], s[2], s[3], A) != AIM_OK ||
                aim_ints_eri_shells(ex, s[0], s[1], s[2], s[3], B) != AIM_OK) {
                fprintf(stderr, "FAIL: quartet\n");
                exit(2);
            }
            e_int = fmax(e_int, max_ref_err(B, A, (size_t)q.size));
            for (int m = 0; m < q.nsample; ++m) e_ref = fmax(e_ref, ref_err(B[q.idx[m]], q.val[m]));
            free(A);
        }
        check("ERI quartets, every element, against internal", e_int, GATE);
        check("ERI samples against the stored reference", e_ref, GATE);
        aim_ints_destroy(in);
        aim_ints_destroy(ex);
        aim_wfn_destroy(w);
        free(c.S); free(c.T); free(c.V);
    }
    fclose(fh);
}

static void compare_builds(aim_wfn *w, const aim_ints_provider *prov, const char *tag)
{
    aim_ints *in = aim_ints_create(w), *ex = aim_ints_create_with_provider(w, prov, NULL);
    if (!in || !ex) { fprintf(stderr, "FAIL: handles %s\n", tag); exit(2); }
    size_t n = (size_t)aim_wfn_nao(w), nn = n * n, n4 = nn * nn;
    printf("%s: nao %d, %d shells\n", tag, (int)n, (int)aim_ints_nshells(ex));
    compare_1e(in, ex);
    double *E = (double *)malloc(3 * n4 * sizeof(double)), *E1 = E + n4, *E6 = E + 2 * n4;
    double *D = (double *)malloc(10 * nn * sizeof(double));
    double *J = D + 2 * nn, *K = D + 4 * nn, *J6 = D + 6 * nn, *K6 = D + 8 * nn;
    aim_ints_stats st;
    aim_ints_eri_dense(NULL, in, 0.0, E, &st);
    check("statistics name the internal engine", strcmp(st.provider, "internal") ? 1 : 0, 0);
    aim_ints_eri_dense(NULL, ex, 0.0, E1, &st);
    check("statistics name the provider", strncmp(st.provider, prov->name, strlen(prov->name)) ? 1 : 0, 0);
    check("dense ERI against internal", max_ref_err(E1, E, n4), GATE);
    for (size_t d = 0; d < 2; ++d)
        for (size_t i = 0; i < n; ++i)
            for (size_t j = 0; j < n; ++j)
                D[d * nn + i * n + j] = cos(0.7 * (double)i + 1.3 * (double)j + (double)d) /
                                        (1.0 + fabs((double)i - (double)j));
    aim_ints_jk(NULL, in, 2, D, 0.0, J, K, NULL);
    aim_ints_jk(NULL, ex, 2, D, 0.0, J6, K6, NULL);
    check("J, K against internal", fmax(max_ref_err(J6, J, 2 * nn), max_ref_err(K6, K, 2 * nn)), GATE);
    aim_energy_breakdown e_in, e_ex;
    int32_t rc_in = aim_recompute_total_energy(NULL, w, in, &e_in);
    int32_t rc_ex = aim_recompute_total_energy(NULL, w, ex, &e_ex);
    check("energy recompute status against internal", rc_in == rc_ex ? 0.0 : 1.0, 0.0);
    check("energy recompute records provider", strncmp(e_ex.provider, prov->name, strlen(prov->name)) ? 1.0 : 0.0, 0.0);
    if (rc_in == AIM_OK && rc_ex == AIM_OK) {
        const double e_terms[6] = {e_in.e_kinetic, e_in.e_Vnuc, e_in.e_coulomb_J,
                                   e_in.e_xc_or_K, e_in.e_Vnn, e_in.e_total};
        const double p_terms[6] = {e_ex.e_kinetic, e_ex.e_Vnuc, e_ex.e_coulomb_J,
                                   e_ex.e_xc_or_K, e_ex.e_Vnn, e_ex.e_total};
        check("high-level energy terms against internal", max_ref_err(p_terms, e_terms, 6), GATE);
    }
    aim_ints_eri_dense(NULL, ex, 1e-10, E6, &st);
    double e = 0.0;
    for (size_t i = 0; i < n4; ++i) e = fmax(e, fabs(E6[i] - E1[i]));
    check("shell screening at tau = 1e-10", e, 2e-10);
    aim_ints_jk(NULL, ex, 2, D, AIM_INTS_TAU_DEFAULT, J, K, NULL);
    const int backend[2] = {AIM_EXEC_OPENMP, AIM_EXEC_OSTHREAD};
    for (int b = 0; b < 2; ++b) {
        aim_ctx *ctx = aim_ctx_create(backend[b], AIM_TEST_THREAD_COUNT);
        aim_ints_eri_dense(ctx, ex, 0.0, E6, NULL);
        aim_ints_jk(ctx, ex, 2, D, AIM_INTS_TAU_DEFAULT, J6, K6, NULL);
        int diff = memcmp(E1, E6, n4 * sizeof(double)) || memcmp(J, J6, 2 * nn * sizeof(double)) ||
                   memcmp(K, K6, 2 * nn * sizeof(double));
        check(b ? "all OS threads, bitwise equal to serial" : "all OpenMP threads, bitwise equal to serial", diff, 0);
        aim_ctx_destroy(ctx);
    }
    double *V = (double *)malloc(nn * sizeof(double));
    check("internal-only 2c integrals refuse the handle", aim_ints_2c(ex, V) == AIM_ERR_ARG ? 0 : 1, 0);
    check("internal-only 3c integrals refuse the handle", aim_ints_3c(NULL, ex, in, V) == AIM_ERR_ARG ? 0 : 1, 0);
    check("internal-only density fitting refuses the handle",
          aim_df_create(NULL, ex, in, 1e-10, NULL) == NULL ? 0 : 1, 0);
    double F[1] = {0.0};
    check("internal Boys table refuses the handle", aim_ints_boys(ex, 0, 0.5, F) == AIM_ERR_UNSUPPORTED ? 0 : 1, 0);
    free(V); free(E); free(D);
    aim_ints_destroy(in);
    aim_ints_destroy(ex);
}

/* single Cartesian primitives as the raw-primitive loaders produce them, with a fractional nuclear charge */
static aim_wfn *raw_molecule(void)
{
    double Z[2] = {5.5, 0.9}, X[6] = {0.0, 0.0, 0.0, 0.9, -1.1, 0.7};
    int32_t cen[9] = {0, 0, 0, 0, 0, 1, 1, 1, 1};
    int32_t lxyz[27] = {0, 0, 0,  1, 0, 0,  0, 0, 1,  1, 1, 0,  0, 0, 3,  0, 0, 0,  0, 1, 0,  2, 0, 0,  0, 0, 0};
    double e[9] = {7.0, 1.3, 1.3, 0.9, 1.1, 0.8, 0.6, 1.7, 0.25}, occ[1] = {2.0}, C[9] = {1.0};
    return aim_wfn_create_raw_prims(2, Z, X, 9, cen, NULL, lxyz, e, 1, occ, C, NULL, 0, NULL, NULL, NULL);
}

/* l = 7 and 8, which only raw primitives can express; they are left unoccupied because the density code of the
 * wavefunction constructor is limited to l <= 6 */
static aim_wfn *raw_high_l(void)
{
    double Z[2] = {3.0, 1.0}, X[6] = {0.0, 0.0, 0.0, 0.9, -1.1, 0.7};
    int32_t cen[6] = {0, 0, 1, 1, 0, 1};
    int32_t lxyz[18] = {8, 0, 0,  3, 3, 2,  0, 7, 0,  4, 0, 3,  0, 0, 0,  2, 2, 4};
    double e[6] = {1.3, 0.9, 1.1, 0.7, 0.8, 1.0}, occ[1] = {2.0}, C[6] = {0.0, 0.0, 0.0, 0.0, 1.0, 0.0};
    return aim_wfn_create_raw_prims(2, Z, X, 6, cen, NULL, lxyz, e, 1, occ, C, NULL, 0, NULL, NULL, NULL);
}

static aim_wfn *raw_too_many_primitives(void)
{
    double Z[1] = {1.0}, X[3] = {0.0, 0.0, 0.0}, exponent[65], coefficient[65];
    int32_t shell_atom[1] = {0}, shell_l[1] = {0}, shell_nprim[1] = {65};
    double occ[1] = {2.0}, C[1] = {1.0};
    for (int32_t k = 0; k < 65; ++k) {
        exponent[k] = 0.5 + 0.1 * (double)k;
        coefficient[k] = 1.0 / (double)(k + 1);
    }
    return aim_wfn_create_gto(1, Z, X, 1, shell_atom, shell_l, shell_nprim, exponent, coefficient,
                              1, 1, 1, occ, C);
}

static aim_wfn *raw_too_high_angular_momentum(void)
{
    double Z[1] = {1.0}, X[3] = {0.0, 0.0, 0.0}, exponent[1] = {0.7};
    int32_t center[1] = {0}, lxyz[3] = {9, 0, 0};
    double occ[1] = {2.0}, C[1] = {1.0};
    return aim_wfn_create_raw_prims(1, Z, X, 1, center, NULL, lxyz, exponent, 1, occ, C,
                                    NULL, 0, NULL, NULL, NULL);
}

static void test_gaussian_nucleus_refusal(const aim_ints_provider *prov)
{
    aim_wfn *w = raw_molecule();
    const double zeta[2] = {25.0, 0.0};
    if (!w || aim_wfn_set_nuclear_gaussian_exponents(w, zeta) != AIM_OK) {
        fprintf(stderr, "FAIL: build Gaussian-nucleus provider refusal case\n");
        exit(2);
    }
    int32_t rc = AIM_OK;
    aim_ints *external = aim_ints_create_with_provider(w, prov, &rc);
    check("Gaussian nuclear model is refused", external == NULL && rc == AIM_ERR_UNSUPPORTED ? 0.0 : 1.0, 0.0);
    aim_ints_destroy(external);

    aim_ints *native = aim_ints_create(w);
    double S[81], T[81], V[81];
    check("native engine remains available for Gaussian nuclei",
          native && aim_ints_int1e(native, S, T, V) == AIM_OK ? 0.0 : 1.0, 0.0);
    aim_ints_destroy(native);
    aim_wfn_destroy(w);
}

static void test_primitive_limit_refusal(const aim_ints_provider *prov)
{
    aim_wfn *w = raw_too_many_primitives();
    if (!w) {
        fprintf(stderr, "FAIL: build libcint primitive-limit case\n");
        exit(2);
    }
    int32_t rc = AIM_OK;
    aim_ints *external = aim_ints_create_with_provider(w, prov, &rc);
    check("contraction above libcint primitive limit is refused",
          external == NULL && rc == AIM_ERR_RANGE ? 0.0 : 1.0, 0.0);
    aim_ints_destroy(external);
    aim_wfn_destroy(w);
}

static void test_angular_momentum_limit_refusal(const aim_ints_provider *prov)
{
    aim_wfn *w = raw_too_high_angular_momentum();
    if (!w) {
        fprintf(stderr, "FAIL: build libcint angular-momentum-limit case\n");
        exit(2);
    }
    int32_t rc = AIM_OK;
    aim_ints *external = aim_ints_create_with_provider(w, prov, &rc);
    check("shell above libcint adapter l limit is refused",
          external == NULL && rc == AIM_ERR_RANGE ? 0.0 : 1.0, 0.0);
    aim_ints_destroy(external);
    aim_wfn_destroy(w);
}

int main(int argc, char **argv)
{
    if (argc < 2) { fprintf(stderr, "usage: %s provider-library\n", argv[0]); return 2; }
    aim_ints_provider prov;
    int32_t rc = 0;
    aim_ints_provider_dso *dso = aim_ints_provider_load(argv[1], NULL, &prov, &rc);
    if (!dso) { fprintf(stderr, "FAIL: cannot load %s (%d)\n", argv[1], (int)rc); return 2; }
    printf("provider: %s %s\n", prov.name, prov.version);
    test_reference_cases(AIM_SOURCE_DIR "/tests/data/ints_reference.txt", &prov);
    for (int cart = 0; cart < 2; ++cart) {
        aim_wfn *w = test_molecule(cart, 3);
        compare_builds(w, &prov, cart ? "test molecule, Cartesian" : "test molecule, spherical");
        aim_wfn_destroy(w);
    }
    aim_wfn *w = raw_molecule();
    if (!w) { fprintf(stderr, "FAIL: raw wfn\n"); return 2; }
    compare_builds(w, &prov, "raw Cartesian primitives, fractional charges");
    aim_wfn_destroy(w);
    w = raw_high_l();
    if (!w) { fprintf(stderr, "FAIL: raw l = 8 wfn\n"); return 2; }
    compare_builds(w, &prov, "raw primitives l = 0, 7, 8");
    aim_wfn_destroy(w);
    test_gaussian_nucleus_refusal(&prov);
    test_primitive_limit_refusal(&prov);
    test_angular_momentum_limit_refusal(&prov);

    /* The seed-refinement route must carry one explicit provider handle through S/H and every J/K build. */
    {
        aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        const double z[2] = {1.0, 1.0};
        const double xyz[6] = {0.0, 0.0, -0.7005, 0.0, 0.0, 0.7005};
        aim_wfn *seed = aim_wfn_from_geometry(ctx, 2, z, xyz, 0, 1, NULL);
        aim_scf_solve_report native_report = {0}, external_report = {0};
        aim_wfn *native = seed ? aim_wfn_run_scf(ctx, seed, 0, &native_report) : NULL;
        aim_wfn *external = seed ? aim_wfn_run_scf_with_provider(ctx, seed, 0, &prov, &external_report) : NULL;
        const int provider_ok = native && external && native_report.stationary && external_report.stationary &&
                                native_report.status == AIM_OK && external_report.status == AIM_OK &&
                                fabs(native_report.energy_ha - external_report.energy_ha) < 1e-9 &&
                                strncmp(external_report.integral_provider, prov.name, strlen(prov.name)) == 0 &&
                                external_report.hvp_linearity_error <= 1e-10 &&
                                external_report.hessian_symmetry_error <= 1e-7;
        if (!provider_ok) {
            fprintf(stderr, "FAIL: provider-backed HF refinement parity (native %.12g, provider %.12g, provider %s)\n",
                    native_report.energy_ha, external_report.energy_ha, external_report.integral_provider);
            ++n_fail;
        }
        aim_wfn_destroy(external);
        aim_wfn_destroy(native);
        aim_wfn_destroy(seed);
        aim_ctx_destroy(ctx);
    }
    aim_ints_provider_unload(dso);
    printf(n_fail ? "test_ints_provider: %d FAILURES\n" : "test_ints_provider: all gates passed\n", n_fail);
    return n_fail ? 1 : 0;
}
