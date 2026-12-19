/*
 * test_ints.c — native integrals engine against stored libcint reference data and its own invariants.
 * Gate: |got - ref| <= 1e-11 max(1, |ref|).
 * Copyright (C) 2026 Eric C. Brown
 */
#include "ints_reference.h"
#include "aim_test_threads.h"

#define GATE 1e-11

static int n_fail = 0;

static void check(const char *what, double err, double tol)
{
    printf("  %-44s %.3e (gate %.0e)%s\n", what, err, tol, (err <= tol) ? "" : "  FAIL");
    if (!(err <= tol)) ++n_fail;
}

static int find_shell(const aim_ints *in, int32_t first_ao, int nfunc)
{
    for (int32_t s = 0; s < aim_ints_nshells(in); ++s) {
        int32_t nf = 0, ao[64];
        aim_ints_shell(in, s, NULL, &nf, NULL, ao);
        if (nf == nfunc && ao[0] == first_ao && ao[nf - 1] == first_ao + nfunc - 1) return s;
    }
    return -1;
}

static void test_reference(const char *path)
{
    FILE *fh = fopen(path, "r");
    if (!fh) { fprintf(stderr, "FAIL: cannot open %s\n", path); exit(2); }
    static ref_case c;
    static ref_quartet q;
    int n_cases = 0;
    while (ref_read_case(fh, &c)) {
        ++n_cases;
        aim_wfn *w = ref_wfn(&c);
        int n = c.nao;
        if (!w || aim_wfn_nao(w) != n) { fprintf(stderr, "FAIL: wfn %s\n", c.name); exit(2); }
        double *M = (double *)malloc(3 * (size_t)n * n * sizeof(double));
        if (aim_md_int1e(w, M, M + n * n, M + 2 * n * n) != AIM_OK) { fprintf(stderr, "FAIL: 1e\n"); exit(2); }
        const double *ref[3] = {c.S, c.T, c.V};
        const char *tag[3] = {"S", "T", "V"};
        printf("%s: nao %d, %d shell quartets\n", c.name, n, c.nquartet);
        for (int m = 0; m < 3; ++m) {
            double e = 0.0;
            int k = 0;
            for (int i = 0; i < n; ++i) {
                for (int j = i; j < n; ++j, ++k) {
                    e = fmax(e, ref_err(M[m * n * n + i * n + j], ref[m][k]));
                    e = fmax(e, ref_err(M[m * n * n + j * n + i], ref[m][k]));
                }
            }
            check(tag[m], e, GATE);
        }
        aim_ints *in = aim_ints_create(w);
        if (!in) { fprintf(stderr, "FAIL: ints handle\n"); exit(2); }
        int off[REF_MAX_SHELLS + 1] = {0};
        for (int s = 0; s < c.nshell; ++s) off[s + 1] = off[s] + ref_shell_nfunc(&c, s);
        double emax = 0.0;
        int worst[4] = {0};
        long count = 0;
        for (int iq = 0; iq < c.nquartet; ++iq) {
            ref_read_quartet(fh, &q);
            int s[4];
            for (int a = 0; a < 4; ++a) {
                s[a] = find_shell(in, off[q.sh[a]], ref_shell_nfunc(&c, q.sh[a]));
                if (s[a] < 0) { fprintf(stderr, "FAIL: shell map\n"); exit(2); }
            }
            double *blk = (double *)malloc((size_t)q.size * sizeof(double));
            if (aim_ints_eri_shells(in, s[0], s[1], s[2], s[3], blk) != AIM_OK) {
                fprintf(stderr, "FAIL: quartet\n");
                exit(2);
            }
            for (int m = 0; m < q.nsample; ++m, ++count) {
                double e = ref_err(blk[q.idx[m]], q.val[m]);
                if (!(e <= emax)) {
                    emax = e;
                    memcpy(worst, q.sh, sizeof(worst));
                }
            }
            free(blk);
        }
        char label[96];
        snprintf(label, sizeof(label), "ERI %ld samples, worst (%d %d|%d %d)", count, worst[0], worst[1], worst[2],
                 worst[3]);
        check(label, emax, GATE);
        aim_ints_destroy(in);
        aim_wfn_destroy(w);
        free(M); free(c.S); free(c.T); free(c.V);
    }
    fclose(fh);
    if (n_cases != 5) { fprintf(stderr, "FAIL: expected 5 reference cases, read %d\n", n_cases); exit(2); }
}

static void test_dense_screening_threads(void)
{
    aim_wfn *w = test_molecule(0, 4);
    aim_ints *in = aim_ints_create(w);
    size_t n = (size_t)aim_wfn_nao(w), n4 = n * n * n * n;
    double *E0 = (double *)malloc(n4 * sizeof(double)), *E1 = (double *)malloc(n4 * sizeof(double));
    aim_ints_stats st;
    printf("screening and threads: nao %d\n", (int)n);
    if (aim_ints_eri_dense(NULL, in, 0.0, E0, &st) != AIM_OK || st.n_screened != 0 || st.n_prim_screened != 0) {
        check("tau = 0 screens nothing", 1.0, 0.0);
    }
    double sym = 0.0;
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j)
            for (size_t k = 0; k < n; ++k)
                for (size_t l = 0; l < n; ++l) {
                    double v = E0[((i * n + j) * n + k) * n + l];
                    sym = fmax(sym, fabs(v - E0[((k * n + l) * n + i) * n + j]));
                    sym = fmax(sym, fabs(v - E0[((j * n + i) * n + k) * n + l]));
                }
    check("8-fold symmetry (exact)", sym, 0.0);
    const double taus[3] = {1e-13, 1e-10, 1e-7};
    for (int t = 0; t < 3; ++t) {
        aim_ints_eri_dense(NULL, in, taus[t], E1, &st);
        char label[96];
        snprintf(label, sizeof(label), "tau %.0e: %lld/%lld quartets, %lld prim skipped", taus[t],
                 (long long)st.n_screened, (long long)st.n_quartets, (long long)st.n_prim_screened);
        check(label, max_abs_diff(E0, E1, n4), 2.0 * taus[t] + 1e-14);
    }
    /* every element obeys the shell Cauchy-Schwarz bound */
    int ns = aim_ints_nshells(in);
    double *Q = (double *)malloc((size_t)ns * ns * sizeof(double));
    aim_ints_schwarz(in, Q);
    double over = 0.0;
    for (int a = 0; a < ns; ++a)
        for (int b = 0; b < ns; ++b)
            for (int c = 0; c < ns; ++c)
                for (int d = 0; d < ns; ++d) {
                    int32_t na, nb, nc, nd, ia[64], ib[64], ic[64], id[64];
                    aim_ints_shell(in, a, NULL, &na, NULL, ia);
                    aim_ints_shell(in, b, NULL, &nb, NULL, ib);
                    aim_ints_shell(in, c, NULL, &nc, NULL, ic);
                    aim_ints_shell(in, d, NULL, &nd, NULL, id);
                    double bound = Q[a * ns + b] * Q[c * ns + d];
                    for (int i = 0; i < na; ++i)
                        for (int j = 0; j < nb; ++j)
                            for (int k = 0; k < nc; ++k)
                                for (int l = 0; l < nd; ++l)
                                    over = fmax(over, fabs(E0[(((size_t)ia[i] * n + ib[j]) * n + ic[k]) * n + id[l]]) -
                                                          bound);
                }
    check("Cauchy-Schwarz violation", over, 1e-13);
    const int backend[2] = {AIM_EXEC_OPENMP, AIM_EXEC_OSTHREAD};
    for (int b = 0; b < 2; ++b) {
        aim_ctx *ctx = aim_ctx_create(backend[b], AIM_TEST_THREAD_COUNT);
        memset(E1, 0xff, n4 * sizeof(double));
        aim_ints_eri_dense(ctx, in, 0.0, E1, NULL);
        check(b ? "all OS threads, bitwise" : "all OpenMP threads, bitwise",
              memcmp(E0, E1, n4 * sizeof(double)) ? 1.0 : 0.0, 0.0);
        aim_ctx_destroy(ctx);
    }
    free(Q); free(E0); free(E1);
    aim_ints_destroy(in);
    aim_wfn_destroy(w);
}

static void test_jk_dense(void)
{
    for (int cart = 0; cart < 2; ++cart) {
        aim_wfn *w = test_molecule(cart, 3);
        aim_ints *in = aim_ints_create(w);
        size_t n = (size_t)aim_wfn_nao(w), nn = n * n, n4 = nn * nn;
        double *E = (double *)malloc(n4 * sizeof(double));
        double *D = (double *)malloc(2 * nn * sizeof(double));
        double *M = (double *)calloc(8 * 2 * nn, sizeof(double));
        double *J0 = M, *K0 = M + 2 * nn, *J = M + 4 * nn, *K = M + 6 * nn, *J6 = M + 8 * nn, *K6 = M + 10 * nn;
        double *Jr = M + 12 * nn, *Kr = M + 14 * nn;
        for (size_t d = 0; d < 2; ++d)
            for (size_t i = 0; i < n; ++i)
                for (size_t j = 0; j < n; ++j) {
                    double r = fabs((double)i - (double)j);
                    /* non-symmetric, decaying so that density screening acts */
                    D[d * nn + i * n + j] = cos(0.7 * (double)i + 1.3 * (double)j + (double)d) * exp(-0.4 * r) *
                                            ((d && i > n / 2) ? 1e-8 : 1.0);
                }
        aim_ints_eri_dense(NULL, in, 0.0, E, NULL);
        for (size_t d = 0; d < 2; ++d)
            for (size_t m = 0; m < n; ++m)
                for (size_t q = 0; q < n; ++q)
                    for (size_t k = 0; k < n; ++k)
                        for (size_t l = 0; l < n; ++l) {
                            Jr[d * nn + m * n + q] += E[((m * n + q) * n + k) * n + l] * D[d * nn + k * n + l];
                            Kr[d * nn + m * n + q] += E[((m * n + k) * n + q) * n + l] * D[d * nn + k * n + l];
                        }
        printf("direct J/K: %s nao %d, two non-symmetric densities\n", cart ? "Cartesian" : "spherical", (int)n);
        aim_ints_stats st;
        if (aim_ints_jk(NULL, in, 2, D, 0.0, J0, K0, &st) != AIM_OK || st.n_screened) check("jk", 1.0, 0.0);
        check("J(tau=0) - dense contraction", max_abs_diff(J0, Jr, 2 * nn), 1e-11);
        check("K(tau=0) - dense contraction", max_abs_diff(K0, Kr, 2 * nn), 1e-11);
        const double taus[2] = {1e-13, 1e-9};
        for (int t = 0; t < 2; ++t) {
            aim_ints_jk(NULL, in, 2, D, taus[t], J, K, &st);
            char label[96];
            snprintf(label, sizeof(label), "J tau %.0e (%lld/%lld skipped)", taus[t], (long long)st.n_screened,
                     (long long)st.n_quartets);
            check(label, max_abs_diff(J, J0, 2 * nn), 100.0 * taus[t] + 1e-13);
            check("K at the same tau", max_abs_diff(K, K0, 2 * nn), 100.0 * taus[t] + 1e-13);
        }
        aim_ints_jk(NULL, in, 2, D, AIM_INTS_TAU_DEFAULT, J, K, NULL);
        const int backend[2] = {AIM_EXEC_OPENMP, AIM_EXEC_OSTHREAD};
        for (int b = 0; b < 2; ++b) {
            for (int q = 0; q < 2; ++q) {
                const int nt = q ? AIM_TEST_THREAD_COUNT : AIM_TEST_THREAD_COUNT_ALT;
                aim_ctx *ctx = aim_ctx_create(backend[b], nt);
                aim_ints_jk(ctx, in, 2, D, AIM_INTS_TAU_DEFAULT, J6, K6, NULL);
                char label[96];
                snprintf(label, sizeof(label), "%d %s threads, bitwise", nt, b ? "OS" : "OpenMP");
                check(label, (memcmp(J, J6, 2 * nn * sizeof(double)) || memcmp(K, K6, 2 * nn * sizeof(double))) ? 1 : 0,
                      0.0);
                aim_ctx_destroy(ctx);
            }
        }
        /* one-sided requests give the same numbers at tau = 0 */
        aim_ints_jk(NULL, in, 2, D, 0.0, J, NULL, NULL);
        aim_ints_jk(NULL, in, 2, D, 0.0, NULL, K, NULL);
        check("J alone, K alone", fmax(max_abs_diff(J, J0, 2 * nn), max_abs_diff(K, K0, 2 * nn)), 0.0);
        /* the shorter path taken for exactly symmetric densities */
        for (size_t d = 0; d < 2; ++d)
            for (size_t i = 0; i < n; ++i)
                for (size_t j = 0; j < i; ++j) D[d * nn + j * n + i] = D[d * nn + i * n + j];
        memset(Jr, 0, 4 * nn * sizeof(double));
        for (size_t d = 0; d < 2; ++d)
            for (size_t m = 0; m < n; ++m)
                for (size_t q = 0; q < n; ++q)
                    for (size_t k = 0; k < n; ++k)
                        for (size_t l = 0; l < n; ++l) {
                            Jr[d * nn + m * n + q] += E[((m * n + q) * n + k) * n + l] * D[d * nn + k * n + l];
                            Kr[d * nn + m * n + q] += E[((m * n + k) * n + q) * n + l] * D[d * nn + k * n + l];
                        }
        aim_ints_jk(NULL, in, 2, D, 0.0, J, K, NULL);
        check("symmetric D: J - dense contraction", max_abs_diff(J, Jr, 2 * nn), 1e-11);
        check("symmetric D: K - dense contraction", max_abs_diff(K, Kr, 2 * nn), 1e-11);
        aim_ctx *c6 = aim_ctx_create(AIM_EXEC_OPENMP, AIM_TEST_THREAD_COUNT);
        aim_ints_jk(c6, in, 2, D, 0.0, J6, K6, NULL);
        check("symmetric D: all threads, bitwise",
              (memcmp(J, J6, 2 * nn * sizeof(double)) || memcmp(K, K6, 2 * nn * sizeof(double))) ? 1 : 0, 0.0);
        aim_ctx_destroy(c6);
        free(E); free(D); free(M);
        aim_ints_destroy(in);
        aim_wfn_destroy(w);
    }
}

static void test_scf_reference(const char *ladder_path, const char *path)
{
    FILE *fh = fopen(path, "rb"); /* ftell and fseek below: unreliable in the text mode of MSVC on LF files */
    if (!fh) { fprintf(stderr, "FAIL: cannot open %s\n", path); exit(2); }
    char word[64], name[64];
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OPENMP, AIM_TEST_THREAD_COUNT);
    int n_scf = 0;
    printf("Auto mode RHF/ROHF against PySCF in the same basis\n");
    long mark;
    while ((mark = ftell(fh)) >= 0 && ref_word(fh, word) && strcmp(word, "scf") == 0) {
        ref_word(fh, name);
        int charge = (int)ref_num(fh), mult = (int)ref_num(fh), na = (int)ref_num(fh);
        double e_ref = ref_num(fh), Z[4], X[12], e = 0.0;
        for (int a = 0; a < na; ++a) {
            char tag[64];
            ref_word(fh, tag);
            Z[a] = ref_num(fh);
            for (int k = 0; k < 3; ++k) X[3 * a + k] = ref_num(fh);
        }
        aim_wfn *w = aim_wfn_from_geometry(ctx, na, Z, X, charge, mult, &e);
        char label[96];
        snprintf(label, sizeof(label), "%s (2S+1 = %d) E = %.10f", name, mult, e);
        check(label, w ? fabs(e - e_ref) : 1.0, 1e-9);
        aim_wfn_destroy(w);
        ++n_scf;
    }
    if (n_scf != 8 || fseek(fh, mark, SEEK_SET) != 0) { fprintf(stderr, "FAIL: expected 8 SCF references\n"); exit(2); }
    /* J and K of the first (s..i) reference basis with two analytic non-symmetric densities */
    FILE *lf = fopen(ladder_path, "r");
    static ref_case c;
    if (!lf || !ref_read_case(lf, &c)) { fprintf(stderr, "FAIL: ladder case\n"); exit(2); }
    fclose(lf);
    aim_wfn *w = ref_wfn(&c);
    aim_ints *in = aim_ints_create(w);
    int n = c.nao;
    size_t nn = (size_t)n * n;
    double *D = (double *)malloc(6 * nn * sizeof(double)), *J = D + 2 * nn, *K = D + 4 * nn;
    for (int k = 0; k < 2; ++k)
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                D[k * nn + i * n + j] = cos(0.7 * i + 1.3 * j + k) / (1.0 + 0.05 * abs(i - j));
    if (aim_ints_jk(ctx, in, 2, D, 0.0, J, K, NULL) != AIM_OK) { fprintf(stderr, "FAIL: jk\n"); exit(2); }
    double ej = 0.0, ek = 0.0;
    for (int k = 0; k < 2; ++k) {
        double *rj = ref_block(fh, "J", (int)nn), *rk = ref_block(fh, "K", (int)nn);
        for (size_t i = 0; i < nn; ++i) {
            ej = fmax(ej, ref_err(J[k * nn + i], rj[i]));
            ek = fmax(ek, ref_err(K[k * nn + i], rk[i]));
        }
        free(rj); free(rk);
    }
    check("J of the s..i basis vs libcint", ej, GATE);
    check("K of the s..i basis vs libcint", ek, GATE);
    free(D); free(c.S); free(c.T); free(c.V);
    aim_ints_destroy(in);
    aim_wfn_destroy(w);
    aim_ctx_destroy(ctx);
    fclose(fh);
}

static void test_df_reference(const char *ladder_path, const char *path)
{
    FILE *fh = fopen(path, "r"), *lf = fopen(ladder_path, "r");
    static ref_case c, x;
    if (!fh || !lf || !ref_read_case(lf, &c)) { fprintf(stderr, "FAIL: DF reference\n"); exit(2); }
    fclose(lf);
    x = c;
    char word[64];
    ref_word(fh, word);
    x.nshell = (int)ref_num(fh);
    x.nao = (int)ref_num(fh);
    int ip = 0;
    for (int s = 0; s < x.nshell; ++s) {
        ref_word(fh, word);
        x.sh_atom[s] = (int32_t)ref_num(fh);
        x.sh_l[s] = (int32_t)ref_num(fh);
        x.sh_np[s] = (int32_t)ref_num(fh);
        for (int p = 0; p < x.sh_np[s]; ++p, ++ip) {
            x.exps[ip] = ref_num(fh);
            x.cfs[ip] = ref_num(fh);
        }
    }
    aim_wfn *w = ref_wfn(&c), *wa = ref_wfn(&x);
    aim_ints *in = aim_ints_create(w), *aux = aim_ints_create(wa);
    size_t n = (size_t)c.nao, na = (size_t)x.nao;
    double *V = (double *)malloc(na * na * sizeof(double)), *T = (double *)malloc(n * n * na * sizeof(double));
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OPENMP, AIM_TEST_THREAD_COUNT);
    if (!aux || aim_ints_2c(aux, V) != AIM_OK || aim_ints_3c(ctx, in, aux, T) != AIM_OK) {
        fprintf(stderr, "FAIL: 2c/3c\n");
        exit(2);
    }
    printf("two- and three-centre integrals vs libcint: nao %d, naux %d\n", c.nao, x.nao);
    double *rv = ref_block(fh, "V", (int)(na * (na + 1) / 2)), e = 0.0;
    for (size_t i = 0, k = 0; i < na; ++i)
        for (size_t j = i; j < na; ++j, ++k) e = fmax(e, ref_err(V[i * na + j], rv[k]));
    check("(P|Q)", e, GATE);
    ref_word(fh, word);
    int ns = (int)ref_num(fh);
    e = 0.0;
    for (int k = 0; k < ns; ++k) {
        long idx = (long)ref_num(fh);
        double v = ref_num(fh);
        e = fmax(e, ref_err(T[idx], v));
    }
    check("(mn|P)", e, GATE);
    fclose(fh);
    free(rv); free(V); free(T); free(c.S); free(c.T); free(c.V);
    aim_ctx_destroy(ctx);
    aim_ints_destroy(in); aim_ints_destroy(aux);
    aim_wfn_destroy(w); aim_wfn_destroy(wa);
}

/* even-tempered auxiliary shells on the centres of test_molecule(0, 3); copies > 1 repeats every shell */
static aim_wfn *aux_molecule(int n_per_l, int lmax, double ratio, int copies)
{
    double Z[4] = {8, 1, 1, 1};
    double X[12] = {0.0, 0.0, 0.0, 1.43, 1.1, 0.0, -1.43, 1.1, 0.2, 5.72, 1.47, 0.4};
    static int32_t sa[512], sl[512], sn[512];
    static double e[512], cf[512];
    int ns = 0, nao = 0;
    for (int a = 0; a < 4; ++a)
        for (int l = 0; l <= ((a == 0) ? lmax : lmax - 2); ++l) {
            /* s exponents reach the 2 x 130 of the oxygen core products; higher l need less */
            int count = (l == 0) ? n_per_l : (l == 1 ? n_per_l - 2 : n_per_l - 4);
            if (a != 0) count = count / 2 + 1;
            for (int k = 0; k < count; ++k)
                for (int r = 0; r < copies; ++r) {
                    sa[ns] = a; sl[ns] = l; sn[ns] = 1; cf[ns] = 1.0;
                    e[ns] = ((a == 0) ? 0.3 : 0.25) * pow(ratio, k);
                    nao += 2 * l + 1;
                    ++ns;
                }
        }
    double occ[1] = {2.0};
    double *C = (double *)calloc((size_t)nao, sizeof(double));
    C[0] = 1.0;
    aim_wfn *w = aim_wfn_create_gto(4, Z, X, ns, sa, sl, sn, e, cf, 0, 1, 1, occ, C);
    free(C);
    return w;
}

static void test_density_fitting(void)
{
    aim_wfn *w = test_molecule(0, 3);
    aim_ints *in = aim_ints_create(w);
    size_t n = (size_t)aim_wfn_nao(w), nn = n * n;
    double *E = (double *)malloc(nn * nn * sizeof(double)), *M = (double *)calloc(8 * nn, sizeof(double));
    double *D = M, *J = M + nn, *K = M + 2 * nn, *Jr = M + 3 * nn, *Kr = M + 4 * nn, *res = M + 5 * nn;
    double *J6 = M + 6 * nn, *K6 = M + 7 * nn;
    aim_ints_eri_dense(NULL, in, 0.0, E, NULL);
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) D[i * n + j] = cos(0.7 * (double)i + 1.3 * (double)j) * exp(-0.3 * fabs((double)i - (double)j));
    for (size_t m = 0; m < n; ++m)
        for (size_t q = 0; q < n; ++q)
            for (size_t k = 0; k < n; ++k)
                for (size_t l = 0; l < n; ++l) {
                    Jr[m * n + q] += E[((m * n + q) * n + k) * n + l] * D[k * n + l];
                    Kr[m * n + q] += E[((m * n + k) * n + q) * n + l] * D[k * n + l];
                }
    double prev = 1e300;
    printf("density fitting, nao %d\n", (int)n);
    for (int step = 0; step < 3; ++step) {
        aim_wfn *wa = aux_molecule(7 + 2 * step, 4 + step, (step == 0) ? 3.4 : (step == 1 ? 2.45 : 2.05), 1);
        aim_ints *aux = aim_ints_create(wa);
        aim_df_report rep;
        aim_df *df = aim_df_create(NULL, in, aux, AIM_DF_LINDEP_DEFAULT, &rep);
        if (!df || aim_df_jk(NULL, df, 1, D, J, K) != AIM_OK) { fprintf(stderr, "FAIL: df\n"); exit(2); }
        aim_df_residual(df, res);
        printf("  naux %d (fit %d): max residual %.3e, min %.1e, max |dJ| %.3e, max |dK| %.3e\n", rep.n_aux, rep.n_fit,
               rep.max_residual, rep.min_residual, max_abs_diff(J, Jr, nn), max_abs_diff(K, Kr, nn));
        /* the reported residual bounds the error of every integral */
        double over = 0.0;
        for (size_t k = 0; k < n; ++k)
            for (size_t l = 0; l < n; ++l) {
                /* the fitted integrals (ab|kl) are J of the unit density at (k, l) */
                memset(J6, 0, nn * sizeof(double));
                J6[k * n + l] = 1.0;
                aim_df_jk(NULL, df, 1, J6, K6, NULL);
                for (size_t i = 0; i < nn; ++i)
                    over = fmax(over, fabs(K6[i] - E[(i * n + k) * n + l]) -
                                          sqrt(fmax(res[i], 0.0) * fmax(res[k * n + l], 0.0)));
            }
        check("error of any integral beyond the residual bound", over, 1e-9);
        check("residual not negative beyond rounding", -rep.min_residual, 1e-9);
        check("residual shrinks as the auxiliary basis grows", rep.max_residual - prev, 0.0);
        prev = rep.max_residual;
        aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OPENMP, AIM_TEST_THREAD_COUNT);
        aim_df *df6 = aim_df_create(ctx, in, aux, AIM_DF_LINDEP_DEFAULT, NULL);
        aim_df_jk(ctx, df6, 1, D, J6, K6);
        check("all threads, bitwise", (memcmp(J, J6, nn * sizeof(double)) || memcmp(K, K6, nn * sizeof(double))) ? 1 : 0,
              0.0);
        aim_df_destroy(df6);
        aim_ctx_destroy(ctx);
        if (step == 0) {
            /* every shell twice: the copies must be reported as dependent and change nothing */
            aim_wfn *w2 = aux_molecule(7, 4, 3.4, 2);
            aim_ints *aux2 = aim_ints_create(w2);
            aim_df_report rep2;
            aim_df *df2 = aim_df_create(NULL, in, aux2, 1e-10, &rep2);
            if (!df2) { fprintf(stderr, "FAIL: dependent df\n"); exit(2); }
            printf("  duplicated auxiliary basis: %d supplied, %d kept, largest dropped pivot %.1e\n", rep2.n_aux,
                   rep2.n_fit, rep2.largest_dropped_pivot);
            check("duplicates dropped", (double)abs(rep2.n_fit - rep.n_fit), 0.0);
            aim_df_jk(NULL, df2, 1, D, J6, K6);
            check("same J and K", fmax(max_abs_diff(J, J6, nn), max_abs_diff(K, K6, nn)), 1e-8);
            aim_df_destroy(df2);
            aim_ints_destroy(aux2);
            aim_wfn_destroy(w2);
        }
        aim_df_destroy(df);
        aim_ints_destroy(aux);
        aim_wfn_destroy(wa);
    }
    free(E); free(M);
    aim_ints_destroy(in);
    aim_wfn_destroy(w);
}

static long double boys_reference(int m, long double T)
{
    long double denom = 2 * m + 1, term = 1.0L / denom, sum = term;
    for (int k = 1; k < 2000; ++k) {
        denom += 2;
        term *= 2 * T / denom;
        sum += term;
        if (term <= 1e-21L * sum && denom > 2 * T) break;
    }
    return expl(-T) * sum;
}

static void test_boys(void)
{
    double Z[1] = {1.0}, X[3] = {0.0, 0.0, 0.0}, e[1] = {1.0}, cf[1] = {1.0}, occ[1] = {2.0}, C[13] = {1.0};
    int32_t sa[1] = {0}, sl[1] = {6}, sn[1] = {1};
    aim_wfn *w = aim_wfn_create_gto(1, Z, X, 1, sa, sl, sn, e, cf, 0, 1, 1, occ, C);
    aim_ints *in = aim_ints_create(w);
    double F[25], err = 0.0, at = 0.0;
    long n = 0;
    for (int i = 0; i <= 20000; ++i) {
        /* fine sweep over the table, its half-way points, the switch at 36 and the asymptotic region */
        double T = (i < 16000) ? i * 0.0025 + ((i % 7) ? 0.0 : 1e-9) : 40.0 + (i - 16000) * 0.15;
        if (i == 20000) T = 1.0e4;
        if (aim_ints_boys(in, 24, T, F) != AIM_OK) { err = 1.0; break; }
        for (int m = 0; m <= 24; m += (i % 3) ? 4 : 1, ++n) {
            double ref;
            if (T < 600.0) {
                ref = (double)boys_reference(m, (long double)T);
            } else { /* exp(-T) is zero here */
                ref = 0.5 * sqrt(3.14159265358979323846 / T);
                for (int k = 1; k <= m; ++k) ref *= (2 * k - 1) / (2.0 * T);
            }
            double d = fabs(F[m] - ref) / ref;
            if (d > err) { err = d; at = T; }
        }
        for (int mm = 0; mm < 24 && i % 97 == 0; ++mm) {
            double G[25];
            aim_ints_boys(in, mm, T, G);
            double d = fabs(G[mm] - F[mm]) / F[mm];
            if (d > err) { err = d; at = T; }
        }
    }
    printf("Boys function, %ld values m <= 24 (worst at T = %g)\n", n, at);
    check("relative error", err, 1e-14);
    aim_ints_destroy(in);
    aim_wfn_destroy(w);
}

/* the provider interface without any external library: rejections and error propagation */
static void *stub_create(int32_t ns, const aim_ints_shell_view *v, int32_t na, const double *Z, const double *X,
                         int32_t *status)
{
    (void)ns; (void)v; (void)na; (void)Z; (void)X;
    static const int token = 1;
    *status = AIM_OK;
    return (void *)&token;
}
static void stub_destroy(void *s) { (void)s; }
static int32_t stub_1e(const void *s, int32_t a, int32_t b, double *S, double *T, double *V)
{
    (void)s; (void)a; (void)b; (void)S; (void)T; (void)V;
    return AIM_ERR_RANGE;
}
static int32_t stub_eri(const void *s, int32_t a, int32_t b, int32_t c, int32_t d, double *out)
{
    (void)s; (void)a; (void)b; (void)c; (void)d; (void)out;
    return AIM_ERR_RANGE;
}

static void test_provider_interface(void)
{
    aim_wfn *w = test_molecule(0, 1);
    aim_ints_provider p = {AIM_INTS_PROVIDER_ABI, "stub", "0", stub_create, stub_destroy, stub_1e, stub_eri};
    int32_t rc = 0;
    printf("provider interface\n");
    aim_ints *in = aim_ints_create_with_provider(w, &p, &rc);
    check("a failing provider fails creation with its code", (!in && rc == AIM_ERR_RANGE) ? 0 : 1, 0);
    p.abi_version = 99;
    in = aim_ints_create_with_provider(w, &p, &rc);
    check("unknown ABI version rejected", (!in && rc == AIM_ERR_ARG) ? 0 : 1, 0);
    aim_ints_provider q;
    check("missing library reported", (!aim_ints_provider_load("/nonexistent/provider.so", NULL, &q, &rc) &&
                                       rc == AIM_ERR_IO) ? 0 : 1, 0);
    in = aim_ints_create(w);
    check("default handle is the internal engine", strcmp(aim_ints_provider_name(in), "internal") ? 1 : 0, 0);
    aim_ints_destroy(in);
    aim_wfn_destroy(w);
}

int main(void)
{
    test_provider_interface();
    test_boys();
    test_reference(AIM_SOURCE_DIR "/tests/data/ints_reference.txt");
    test_dense_screening_threads();
    test_jk_dense();
    test_scf_reference(AIM_SOURCE_DIR "/tests/data/ints_reference.txt",
                       AIM_SOURCE_DIR "/tests/data/ints_scf_reference.txt");
    test_df_reference(AIM_SOURCE_DIR "/tests/data/ints_reference.txt",
                      AIM_SOURCE_DIR "/tests/data/ints_df_reference.txt");
    test_density_fitting();
    printf(n_fail ? "test_ints: %d FAILURES\n" : "test_ints: all gates passed\n", n_fail);
    return n_fail ? 1 : 0;
}
