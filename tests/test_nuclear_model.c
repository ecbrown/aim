/*
 * test_nuclear_model.c -- the nuclear charge model of the one-component (nonrelativistic) route
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * DIRAC solves its nonrelativistic limit (.LEVY-LEBLOND) with Gaussian nuclei and states them in the export:
 * <Nuclear Charge Distribution> GAUSSIAN with one <Nuclear Gaussian Exponents> entry per centre. The
 * one-component route read neither tag, so its nuclear attraction was that of point charges: for ethanol (two C and
 * one O) the one-electron energy was 1.7e-5 hartree too high against the host's own term, and a regional (basin)
 * energy used the point nuclear potential as well. A nucleus with exponent zeta carries the charge density
 * (zeta/pi)^(3/2) exp(-zeta r^2) and the potential Z erf(sqrt(zeta) r)/r.
 *
 * Independent closed forms (nothing here calls the library's own nuclear-model helpers): for a normalised s Gaussian
 * exp(-a |r - R|^2) the electron density is a normalised Gaussian of exponent 2a, and the interaction of two
 * normalised Gaussian charge densities of exponents p and q at distance R is erf(sqrt(p q / (p + q)) R) / R. So
 *   <V_ne> = -Z erf(sqrt(mu) R) / R,  mu = 2 a zeta / (2 a + zeta)  (point nucleus: zeta -> infinity, mu = 2 a),
 * with the limit -Z (2/sqrt(pi)) sqrt(mu) at R = 0. The potential of the Gaussian nucleus at distance r is
 * Z erf(x)/r and its field Z m(x)/r^2 with m(x) = erf(x) - (2/sqrt(pi)) x exp(-x^2), x = sqrt(zeta) r.
 */

#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int g_fail = 0;

#define CHECK(cond, ...)                                       \
    do {                                                       \
        if (!(cond)) {                                         \
            fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__); \
            fprintf(stderr, __VA_ARGS__);                      \
            fputc('\n', stderr);                               \
            g_fail = 1;                                        \
        }                                                      \
    } while (0)

static const double k_pi = 3.14159265358979323846;

static double vne_closed(double Z, double a, double zeta, double R)
{
    const double mu = zeta > 0.0 ? 2.0 * a * zeta / (2.0 * a + zeta) : 2.0 * a;
    if (R < 1e-12) return -Z * (2.0 / sqrt(k_pi)) * sqrt(mu);
    return -Z * erf(sqrt(mu) * R) / R;
}

/* Nucleus (charge Z) at the origin with a tight s function of its own, and a ghost centre at (0, 0, R) that carries
 * one normalised s function of exponent a: the orbital, with the given occupation. R = 0 puts the orbital on the
 * nucleus (a single centre). */
static aim_wfn *build_pair(double Z, double a, double R, double occupation)
{
    const double charges[2] = {Z, 0.0};
    const double xyz[6] = {0.0, 0.0, 0.0, 0.0, 0.0, R};
    const int32_t shell_atom[2] = {0, 1};
    const int32_t shell_l[2] = {0, 0};
    const int32_t shell_nprim[2] = {1, 1};
    const double exps[2] = {3.0, a};
    const double coefs[2] = {1.0, 1.0};
    const double occ[1] = {occupation};
    if (R == 0.0) {
        const double c1[1] = {Z};
        const double x1[3] = {0.0, 0.0, 0.0};
        const int32_t sa[1] = {0}, sl[1] = {0}, sn[1] = {1};
        const double e1[1] = {a}, k1[1] = {1.0}, c[1] = {1.0};
        return aim_wfn_create_gto(1, c1, x1, 1, sa, sl, sn, e1, k1, 0, 1, 1, occ, c);
    }
    const double mo[2] = {0.0, 1.0};
    return aim_wfn_create_gto(2, charges, xyz, 2, shell_atom, shell_l, shell_nprim, exps, coefs, 0, 1, 1, occ, mo);
}

static int close_to(double got, double want, double abs_tol, double rel_tol)
{
    return isfinite(got) && fabs(got - want) <= abs_tol + rel_tol * fabs(want);
}

/* Nuclear attraction integral of the orbital against the closed form, for a point nucleus and Gaussian ones */
static void test_attraction_closed_form(void)
{
    static const double zetas[] = {0.0, 1.0, 25.0, 800.0, 6.80775e8, 2.12482e9};
    static const double alphas[] = {0.3, 2.0, 40.0};
    static const double dists[] = {0.0, 0.7, 3.2};
    for (size_t iz = 0; iz < sizeof(zetas) / sizeof(zetas[0]); ++iz) {
        for (size_t ia = 0; ia < sizeof(alphas) / sizeof(alphas[0]); ++ia) {
            for (size_t ir = 0; ir < sizeof(dists) / sizeof(dists[0]); ++ir) {
                const double Z = 6.0, a = alphas[ia], R = dists[ir], zeta = zetas[iz];
                aim_wfn *w = build_pair(Z, a, R, 1.0);
                CHECK(w != NULL, "build the orbital pair (a=%g, R=%g)", a, R);
                if (!w) continue;
                const double zeta_pair[2] = {zeta, 0.0};
                const double zeta_one[1] = {zeta};
                CHECK(aim_wfn_set_nuclear_gaussian_exponents(w, R == 0.0 ? zeta_one : zeta_pair) == AIM_OK,
                      "set the nuclear exponent");
                const int32_t nao = aim_wfn_nao(w);
                double S[4] = {0}, T[4] = {0}, V[4] = {0};
                CHECK(aim_md_int1e(w, S, T, V) == AIM_OK, "one-electron integrals");
                const int32_t mu = nao - 1; /* the orbital sits on the last shell */
                const double s = S[(size_t)mu * (size_t)nao + (size_t)mu];
                const double v = V[(size_t)mu * (size_t)nao + (size_t)mu];
                const double want = vne_closed(Z, a, zeta, R);
                CHECK(close_to(s, 1.0, 1e-13, 0.0), "orbital norm %.15f (a=%g, R=%g)", s, a, R);
                /* The Boys-function tables reach 1e-15 relative; the closed form is erf of a double. */
                CHECK(close_to(v, want, 1e-13, 2e-13),
                       "V_ne %.15e against closed form %.15e (zeta=%g, a=%g, R=%g)", v, want, zeta, a, R);
                aim_wfn_destroy(w);
            }
        }
    }
}

/* The total energy of a one-electron Gaussian: T = 3a/2, V as above, and no pair energy */
static void test_total_energy_shift(void)
{
    const double Z = 6.0, a = 2.0;
    for (int model = 0; model < 3; ++model) {
        static const double zetas[3] = {0.0, 50.0, 6.80775e8};
        const double zeta = zetas[model];
        aim_wfn *w = build_pair(Z, a, 0.0, 1.0);
        CHECK(w != NULL, "build the one-centre orbital");
        if (!w) return;
        CHECK(aim_wfn_set_1e_exact_cumulant(w) == AIM_OK, "one-electron cumulant");
        CHECK(aim_wfn_set_nuclear_gaussian_exponents(w, &zeta) == AIM_OK, "set the nuclear exponent");
        aim_energy_breakdown e;
        CHECK(aim_recompute_total_energy(NULL, w, NULL, &e) == AIM_OK, "molecular energy");
        const double e_want = 1.5 * a + vne_closed(Z, a, zeta, 0.0);
        CHECK(close_to(e.e_total, e_want, 1e-12, 1e-13), "E %.15f against %.15f (zeta=%g)", e.e_total, e_want, zeta);
        CHECK(close_to(e.e_Vnuc, vne_closed(Z, a, zeta, 0.0), 1e-12, 1e-13), "V_ne %.15f (zeta=%g)", e.e_Vnuc, zeta);
        double zeta_back = -1.0;
        int32_t n_back = 0;
        CHECK(aim_wfn_get_nuclear_gaussian_exponents(w, 1, &zeta_back, &n_back) == AIM_OK && n_back == 1 &&
                  zeta_back == zeta, "the declared exponent reads back (%g)", zeta_back);
        /* a cached integral handle of the point-nucleus model does not serve the Gaussian one */
        if (model > 0) {
            aim_wfn *p = build_pair(Z, a, 0.0, 1.0);
            aim_ints *h = p ? aim_ints_create(p) : NULL;
            CHECK(h != NULL, "integral handle of the point model");
            if (h) {
                aim_energy_breakdown unused;
                CHECK(aim_recompute_total_energy(NULL, w, h, &unused) == AIM_ERR_ARG,
                      "a point-model integral handle is refused for a Gaussian-nucleus wavefunction");
                aim_ints_destroy(h);
            }
            aim_wfn_destroy(p);
        }
        aim_wfn_destroy(w);
    }
    /* Invalid exponents leave the model unchanged */
    aim_wfn *w = build_pair(Z, a, 0.0, 1.0);
    const double good = 5.0, bad_neg = -1.0, bad_nan = NAN;
    CHECK(w && aim_wfn_set_nuclear_gaussian_exponents(w, &good) == AIM_OK, "valid exponent");
    CHECK(w && aim_wfn_set_nuclear_gaussian_exponents(w, &bad_neg) == AIM_ERR_ARG, "negative exponent refused");
    CHECK(w && aim_wfn_set_nuclear_gaussian_exponents(w, &bad_nan) == AIM_ERR_ARG, "NaN exponent refused");
    double back = 0.0;
    CHECK(w && aim_wfn_get_nuclear_gaussian_exponents(w, 1, &back, NULL) == AIM_OK && back == good,
          "a refused call changes nothing");
    CHECK(w && aim_wfn_set_nuclear_gaussian_exponents(w, NULL) == AIM_OK &&
              aim_wfn_get_nuclear_gaussian_exponents(w, 1, &back, NULL) == AIM_OK && back == 0.0,
          "NULL restores point nuclei");
    aim_wfn_destroy(w);
}

/* The regional (Maxwell) nuclear potential and field follow the same model: phi_tot - phi_e and E_tot - E_e */
static void test_regional_nuclear_field(void)
{
    const double Z = 6.0, a = 2.0;
    static const double zetas[] = {0.0, 25.0, 6.80775e8};
    for (size_t iz = 0; iz < sizeof(zetas) / sizeof(zetas[0]); ++iz) {
        const double zeta = zetas[iz];
        aim_wfn *w = build_pair(Z, a, 0.0, 1.0);
        CHECK(w && aim_wfn_set_1e_exact_cumulant(w) == AIM_OK && aim_wfn_set_nuclear_gaussian_exponents(w, &zeta) == AIM_OK,
              "one-electron handle with a nuclear model");
        if (!w) return;
        /* distances in units of the nuclear width 1/sqrt(zeta); a point nucleus is probed at the same radii as 25 */
        const double width = 1.0 / sqrt(zeta > 0.0 ? zeta : 25.0);
        static const double x_over[] = {0.5, 1.0, 2.0, 5.0};
        for (size_t ix = 0; ix < sizeof(x_over) / sizeof(x_over[0]); ++ix) {
            const double r = x_over[ix] * width;
            const double pt[3] = {0.3 * r, -0.4 * r, 0.866025403784438646 * r}; /* unit vector (0.3, -0.4, sqrt(0.75)) */
            const double len = sqrt(pt[0] * pt[0] + pt[1] * pt[1] + pt[2] * pt[2]);
            double phi_tot = 0, phi_e = 0, E_tot[3] = {0}, E_e[3] = {0};
            CHECK(aim_eval_maxwell_fields_batch(NULL, w, 1, pt, -1, &phi_tot, E_tot, &phi_e, E_e, NULL) == AIM_OK,
                  "Maxwell fields");
            const double phi_nuc = phi_tot - phi_e;
            const double x = sqrt(zeta > 0.0 ? zeta : 1.0) * len;
            const double phi_want = zeta > 0.0 ? Z * erf(x) / len : Z / len;
            const double m = zeta > 0.0 ? erf(x) - (2.0 / sqrt(k_pi)) * x * exp(-x * x) : 1.0;
            const double f_want = Z * m / (len * len * len);
            CHECK(close_to(phi_nuc, phi_want, 1e-13, 1e-12), "nuclear potential %.15e against %.15e (zeta=%g, x=%g)",
                  phi_nuc, phi_want, zeta, x);
            for (int d = 0; d < 3; ++d) {
                const double e_want = f_want * pt[d];
                CHECK(close_to(E_tot[d] - E_e[d], e_want, 1e-12, 1e-12),
                       "nuclear field %.15e against %.15e (zeta=%g, x=%g, axis %d)", E_tot[d] - E_e[d], e_want, zeta, x, d);
            }
        }
        aim_wfn_destroy(w);
    }
}

static char *read_text(const char *path)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return NULL;
    char *buf = (char *)calloc(1u << 22, 1);
    size_t n = buf ? fread(buf, 1, (1u << 22) - 1, fp) : 0;
    fclose(fp);
    if (!buf || n == 0) { free(buf); return NULL; }
    return buf;
}

static int write_text(const char *path, const char *text)
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    fputs(text, fp);
    return fclose(fp) == 0;
}

/* The declared model survives an AIM-WFX and an AIM-H5 round trip, and a malformed declaration is refused */
static void test_round_trip_and_loader(void)
{
    const char *wfx = AIM_BINARY_DIR "/test_nuclear_model.wfx";
    const char *h5 = AIM_BINARY_DIR "/test_nuclear_model.aimh5";
    const char *bad = AIM_BINARY_DIR "/test_nuclear_model_bad.wfx";
    const double zeta[2] = {6.80775e8, 0.0};
    aim_wfn *w = build_pair(6.0, 2.0, 1.3, 1.0);
    CHECK(w && aim_wfn_set_nuclear_gaussian_exponents(w, zeta) == AIM_OK, "build a wavefunction with a nuclear model");
    if (!w) return;
    CHECK(aim_wfn_write_wfx3(w, wfx) == AIM_OK, "write AIM-WFX-3.0");

    int32_t st = AIM_OK;
    aim_wfn *r = aim_wfn_load_file(wfx, NULL, NULL, NULL, &st);
    double back[2] = {-1.0, -1.0};
    int32_t n = 0;
    CHECK(r && aim_wfn_get_nuclear_gaussian_exponents(r, 2, back, &n) == AIM_OK && n == 2 && back[0] == zeta[0] &&
              back[1] == 0.0, "WFX round trip keeps the exponents (%.17g, %.17g)", back[0], back[1]);
    aim_wfn_destroy(r);

    int32_t rc = aim_convert_container(wfx, h5);
    if (rc == AIM_OK) {
        aim_wfn *rh = aim_wfn_load_file(h5, NULL, NULL, NULL, &st);
        back[0] = back[1] = -1.0;
        CHECK(rh && aim_wfn_get_nuclear_gaussian_exponents(rh, 2, back, &n) == AIM_OK && back[0] == zeta[0] &&
                  back[1] == 0.0, "AIM-H5 round trip keeps the exponents (%.17g, %.17g), status %d", back[0], back[1], (int)st);
        aim_wfn_destroy(rh);
        /* and back to a WFX that still carries them */
        const char *wfx2 = AIM_BINARY_DIR "/test_nuclear_model_back.wfx";
        CHECK(aim_convert_container(h5, wfx2) == AIM_OK, "AIM-H5 to WFX");
        char *text = read_text(wfx2);
        CHECK(text && strstr(text, "<Nuclear Gaussian Exponents>") && strstr(text, "GAUSSIAN"),
              "the converted WFX states the nuclear model");
        free(text);
        remove(wfx2);
    } else {
        CHECK(rc == AIM_ERR_UNSUPPORTED, "container conversion status %d", (int)rc);
    }
    remove(h5);

    /* Malformed declarations are refused, never read as point nuclei */
    char *text = read_text(wfx);
    CHECK(text != NULL, "read back the WFX text");
    if (text) {
        char *edited = (char *)calloc(strlen(text) + 256, 1);
        const char *g = strstr(text, "GAUSSIAN");
        CHECK(g != NULL, "the written WFX states GAUSSIAN");
        if (edited && g) {
            /* POINT with a positive exponent */
            memcpy(edited, text, (size_t)(g - text));
            strcat(edited, "POINT");
            strcat(edited, g + strlen("GAUSSIAN"));
            CHECK(write_text(bad, edited), "write edited WFX");
            CHECK(aim_wfn_load_file(bad, NULL, NULL, NULL, &st) == NULL && st == AIM_ERR_PARSE,
                  "a POINT distribution with a positive exponent is refused (status %d)", (int)st);
            /* GAUSSIAN without exponents */
            const char *eo = strstr(text, "<Nuclear Gaussian Exponents>");
            const char *ec = strstr(text, "</Nuclear Gaussian Exponents>");
            CHECK(eo && ec, "exponent block present");
            if (eo && ec) {
                memset(edited, 0, strlen(text) + 256);
                memcpy(edited, text, (size_t)(eo - text));
                strcat(edited, ec + strlen("</Nuclear Gaussian Exponents>"));
                CHECK(write_text(bad, edited), "write edited WFX");
                CHECK(aim_wfn_load_file(bad, NULL, NULL, NULL, &st) == NULL && st == AIM_ERR_PARSE,
                      "GAUSSIAN without exponents is refused (status %d)", (int)st);
                /* a negative exponent */
                memset(edited, 0, strlen(text) + 256);
                memcpy(edited, text, (size_t)(eo - text));
                strcat(edited, "<Nuclear Gaussian Exponents>\n -1.0 0.0\n");
                strcat(edited, ec);
                CHECK(write_text(bad, edited), "write edited WFX");
                CHECK(aim_wfn_load_file(bad, NULL, NULL, NULL, &st) == NULL && st == AIM_ERR_PARSE,
                      "a negative exponent is refused (status %d)", (int)st);
            }
        }
        free(edited);
        free(text);
    }
    remove(bad);
    remove(wfx);
    aim_wfn_destroy(w);
}

/* The provider ABI cannot carry a Gaussian nucleus, so a handle with one is refused rather than served point V_ne */
static void *dummy_create(int32_t n_shells, const aim_ints_shell_view *shells, int32_t n_atoms, const double *z,
                          const double *xyz, int32_t *status)
{
    (void)n_shells; (void)shells; (void)n_atoms; (void)z; (void)xyz;
    *status = AIM_ERR_ARG;
    return NULL;
}
static void dummy_destroy(void *state) { (void)state; }
static int32_t dummy_pair_1e(const void *s, int32_t a, int32_t b, double *S, double *T, double *V)
{
    (void)s; (void)a; (void)b; (void)S; (void)T; (void)V;
    return AIM_ERR_UNSUPPORTED;
}
static int32_t dummy_eri(const void *s, int32_t a, int32_t b, int32_t c, int32_t d, double *out)
{
    (void)s; (void)a; (void)b; (void)c; (void)d; (void)out;
    return AIM_ERR_UNSUPPORTED;
}

static void test_provider_refused(void)
{
    aim_ints_provider p;
    memset(&p, 0, sizeof(p));
    p.abi_version = AIM_INTS_PROVIDER_ABI;
    p.name = "dummy";
    p.version = "0";
    p.create = dummy_create;
    p.destroy = dummy_destroy;
    p.pair_1e = dummy_pair_1e;
    p.eri_shells = dummy_eri;
    const double zeta = 6.80775e8;
    aim_wfn *gauss = build_pair(6.0, 2.0, 0.0, 1.0);
    aim_wfn *point = build_pair(6.0, 2.0, 0.0, 1.0);
    CHECK(gauss && point && aim_wfn_set_nuclear_gaussian_exponents(gauss, &zeta) == AIM_OK, "build the pair of models");
    int32_t st = AIM_OK;
    CHECK(gauss && aim_ints_create_with_provider(gauss, &p, &st) == NULL && st == AIM_ERR_UNSUPPORTED,
          "a provider handle for Gaussian nuclei is refused (status %d)", (int)st);
    st = AIM_OK;
    CHECK(point && aim_ints_create_with_provider(point, &p, &st) == NULL && st == AIM_ERR_ARG,
          "the point model reaches the provider (status %d)", (int)st);
    aim_wfn_destroy(gauss);
    aim_wfn_destroy(point);
}

/* Regional (basin) energies follow the nuclear model: one atom is one basin, so the basin energy of the Maxwell
 * partition must close on the molecular energy of the same Hamiltonian, whatever the nuclear model. The shift
 * between the two models (3.2e-3 hartree at zeta = 4000) is far above the closure residual. */
static void test_regional_energy_closure(void)
{
    const double Z[1] = {2.0}, xyz[3] = {0.0, 0.0, 0.0}, expo[1] = {1.6}, coef[1] = {1.0}, occ[1] = {2.0}, mo[1] = {1.0};
    const int32_t shell_atom[1] = {0}, shell_l[1] = {0}, shell_nprim[1] = {1};
    static const double zetas[] = {0.0, 4000.0, 6.80775e8};
    double e_point = 0.0;
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    for (size_t iz = 0; ctx && iz < sizeof(zetas) / sizeof(zetas[0]); ++iz) {
        aim_wfn *w = aim_wfn_create_gto(1, Z, xyz, 1, shell_atom, shell_l, shell_nprim, expo, coef, 0, 1, 1, occ, mo);
        CHECK(w && aim_wfn_set_rhf_exchange_cumulant(w) == AIM_OK, "closed-shell atom");
        if (!w) continue;
        CHECK(aim_wfn_set_nuclear_gaussian_exponents(w, &zetas[iz]) == AIM_OK, "set the nuclear exponent");
        aim_energy_breakdown eb;
        CHECK(aim_recompute_total_energy(NULL, w, NULL, &eb) == AIM_OK, "molecular energy");
        aim_atom_result ar;
        aim_basin_report rep;
        int32_t rc = aim_integrate_atom_adaptive(ctx, w, 0, 5e-5, 3e-3, 400000, 1, &ar, &rep);
        CHECK(rc == AIM_OK || rc == AIM_ERR_CONVERGE, "basin integration status %d", (int)rc);
        CHECK(fabs(ar.N - 2.0) < 1e-6, "population %.9f", ar.N);
        CHECK(fabs(ar.E_BIE - eb.e_total) < 5e-9,
              "basin energy %.12f against molecular %.12f (zeta=%g)", ar.E_BIE, eb.e_total, zetas[iz]);
        if (iz == 0) e_point = eb.e_total;
        if (zetas[iz] == 4000.0) {
            CHECK(eb.e_total - e_point > 3.0e-3 && eb.e_total - e_point < 3.5e-3,
                  "finite-size shift %.6e of the molecular energy", eb.e_total - e_point);
        }
        aim_wfn_destroy(w);
    }
    aim_ctx_destroy(ctx);
}

/* Two centres whose nuclei differ in extent are not equivalent, whatever their densities: the symmetry
 * certificate keeps them apart (one orbit for equal exponents, two for unequal ones). */
static void test_symmetry_certificate(void)
{
    const char *path = AIM_SOURCE_DIR "/tests/data/he2_8bohr_631g.wfx";
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    static const double zetas[3][2] = {{0.0, 0.0}, {4000.0, 4000.0}, {4000.0, 4001.0}};
    static const int32_t orbits[3] = {1, 1, 2};
    for (int v = 0; ctx && v < 3; ++v) {
        aim_wfn *w = aim_wfn_load_file(path, NULL, NULL, NULL, NULL);
        CHECK(w != NULL, "load the He2 fixture");
        if (!w) continue;
        CHECK(aim_wfn_set_nuclear_gaussian_exponents(w, zetas[v]) == AIM_OK, "set the exponents");
        aim_atom_result atoms[4];
        int32_t n = -1;
        double sums[4];
        int32_t rc = aim_integrate_basins_sym(ctx, w, 0, AIM_SYM_MAXIMAL, 1, atoms, &n, NULL, sums);
        CHECK(rc == AIM_OK || rc == AIM_ERR_CONVERGE, "symmetric integration status %d", (int)rc);
        CHECK(n == orbits[v], "%d symmetry orbits for exponents (%g, %g); expected %d", (int)n, zetas[v][0], zetas[v][1],
              (int)orbits[v]);
        aim_wfn_destroy(w);
    }
    aim_ctx_destroy(ctx);
}

int main(void)
{
    test_attraction_closed_form();
    test_total_energy_shift();
    test_regional_nuclear_field();
    test_regional_energy_closure();
    test_symmetry_certificate();
    test_round_trip_and_loader();
    test_provider_refused();
    if (g_fail) return 1;
    printf("PASS: nuclear charge model of the one-component route\n");
    return 0;
}
