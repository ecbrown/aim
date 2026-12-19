/*
 * test_external_charges.c -- external point charges in the energy accounting
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * An embedding calculation (DIRAC .NUCLEUS O.PC -0.6, H.PC 0.3 with NOBASIS) places point charges that carry no
 * basis function. DIRAC's nuclear repulsion counts the nuclei with each other and with the point charges but not the
 * point charges with each other (herrdn.F, GETPOT: "pc-pc interaction energy will be ignored"), and neither do PySCF
 * QM/MM or Gaussian. AIM counted every pair, so for methanol with nine solvent point charges its nuclear repulsion
 * was 0.50146 hartree below the host's (the pair energy of those charges is negative: O-H attraction dominates).
 * The maintainer's rule (2026-12-18): molecular and basin energies leave the point-charge/point-charge repulsion out,
 * as the host does, and report it apart as external_charge_self_energy so that no term disappears.
 *
 * A centre is an external point charge when its charge is nonzero and no basis function (large or small component)
 * and no <EDF> primitive is centred on it. Neither names (O.7 is a ghost, O.10 a charge) nor the atomic number decide
 * it: an ECP atom carries an effective charge below its atomic number and has basis functions. All numbers below
 * are closed forms computed here from the geometry, independently of the library.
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

static double dist(const double *x, int a, int b)
{
    return sqrt((x[3 * a] - x[3 * b]) * (x[3 * a] - x[3 * b]) + (x[3 * a + 1] - x[3 * b + 1]) * (x[3 * a + 1] - x[3 * b + 1]) +
                (x[3 * a + 2] - x[3 * b + 2]) * (x[3 * a + 2] - x[3 * b + 2]));
}

/* One nucleus with a closed-shell s orbital (exponent a) at the origin, a ghost with its own s shell, and three
 * centres that carry charge and no function. With_functions_on_charges gives the three charges a shell as well. */
enum { N_CENTRES = 5 };
static const double k_charge[N_CENTRES] = {2.0, 0.0, -0.6, 0.3, 0.3};
static const double k_xyz[3 * N_CENTRES] = {
    0.0, 0.0, 0.0,   1.4, 0.2, -0.3,   0.4, 3.1, 1.0,   0.9, 3.6, 1.3,   -0.5, 3.3, 0.7};

static aim_wfn *build_charges(double a, int with_functions_on_charges, const double *charge)
{
    int32_t shell_atom[N_CENTRES], shell_l[N_CENTRES] = {0, 0, 0, 0, 0}, shell_nprim[N_CENTRES] = {1, 1, 1, 1, 1};
    double exps[N_CENTRES], coefs[N_CENTRES] = {1.0, 1.0, 1.0, 1.0, 1.0};
    int32_t n_shells = 0;
    /* with_functions_on_charges: 0 the nucleus and the ghost carry a shell, 1 every centre does, 2 the nucleus alone */
    const int32_t sites = with_functions_on_charges == 1 ? N_CENTRES : (with_functions_on_charges == 2 ? 1 : 2);
    for (int32_t c = 0; c < sites; ++c) {
        shell_atom[n_shells] = c;
        exps[n_shells] = (c == 0) ? a : 0.9 + 0.1 * (double)c;
        ++n_shells;
    }
    const double occ[1] = {2.0};
    double mo[N_CENTRES] = {1.0, 0.0, 0.0, 0.0, 0.0};
    aim_wfn *w = aim_wfn_create_gto(N_CENTRES, charge, k_xyz, n_shells, shell_atom, shell_l, shell_nprim, exps, coefs,
                                    0, 1, 1, occ, mo);
    if (w && aim_wfn_set_rhf_exchange_cumulant(w) != AIM_OK) {
        aim_wfn_destroy(w);
        return NULL;
    }
    return w;
}

static aim_wfn *build(double a, int with_functions_on_charges)
{
    return build_charges(a, with_functions_on_charges, k_charge);
}

static int close_to(double got, double want, double abs_tol)
{
    return isfinite(got) && fabs(got - want) <= abs_tol;
}

static void test_roles_and_energy(void)
{
    const double a = 1.6;
    /* independent closed forms */
    double v_nuc_charges = 0.0, e_kept = 0.0, e_self = 0.0;
    for (int c = 2; c < N_CENTRES; ++c) {
        const double R = dist(k_xyz, 0, c);
        v_nuc_charges += -2.0 * k_charge[c] * erf(sqrt(2.0 * a) * R) / R; /* two electrons in a Gaussian cloud of exponent 2a */
        e_kept += k_charge[0] * k_charge[c] / R;
    }
    for (int k = 2; k < N_CENTRES; ++k) {
        for (int l = k + 1; l < N_CENTRES; ++l) e_self += k_charge[k] * k_charge[l] / dist(k_xyz, k, l);
    }
    const double v_nuc_nucleus = -2.0 * k_charge[0] * (2.0 / sqrt(k_pi)) * sqrt(2.0 * a);

    aim_wfn *w = build(a, 0);
    CHECK(w != NULL, "build the embedded system");
    if (!w) return;
    static const int32_t want_role[N_CENTRES] = {AIM_CENTER_NUCLEUS, AIM_CENTER_GHOST, AIM_CENTER_EXTERNAL_CHARGE,
                                                 AIM_CENTER_EXTERNAL_CHARGE, AIM_CENTER_EXTERNAL_CHARGE};
    for (int c = 0; c < N_CENTRES; ++c) {
        CHECK(aim_wfn_center_role(w, c) == want_role[c], "role of centre %d is %d, expected %d", c,
              (int)aim_wfn_center_role(w, c), (int)want_role[c]);
    }
    CHECK(aim_wfn_center_role(w, N_CENTRES) < 0 && aim_wfn_center_role(NULL, 0) < 0, "bad index or handle");

    aim_energy_breakdown e;
    CHECK(aim_recompute_total_energy(NULL, w, NULL, &e) == AIM_OK, "molecular energy");
    CHECK(close_to(e.e_Vnn, e_kept, 1e-13), "nuclear repulsion %.15f against %.15f", e.e_Vnn, e_kept);
    CHECK(close_to(e.e_external_charge_self, e_self, 1e-13) && e.n_external_charges == 3,
          "external-charge self energy %.15f against %.15f (%d charges)", e.e_external_charge_self, e_self,
          (int)e.n_external_charges);
    CHECK(e_self < -0.05, "the test charges attract (%.6f), so the excluded term is not small", e_self);
    CHECK(close_to(e.e_Vnuc, v_nuc_nucleus + v_nuc_charges, 1e-12),
          "electron attraction %.15f against %.15f: the charges attract the electrons", e.e_Vnuc, v_nuc_nucleus + v_nuc_charges);
    CHECK(close_to(e.e_total, e.e_1e + e.e_2e + e.e_Vnn, 1e-13), "the total leaves the external-charge repulsion out");
    double self = 0.0;
    int32_t n = 0;
    CHECK(aim_wfn_external_charge_self_energy(w, &self, &n) == AIM_OK && n == 3 && close_to(self, e_self, 1e-13),
          "accessor %.15f (%d)", self, (int)n);

    /* Round trips keep the roles: they follow from the basis functions the file carries, not from a flag */
    const char *wfx = AIM_BINARY_DIR "/test_external_charges.wfx";
    const char *h5 = AIM_BINARY_DIR "/test_external_charges.aimh5";
    CHECK(aim_wfn_write_wfx3(w, wfx) == AIM_OK, "write WFX");
    int32_t st = AIM_OK;
    aim_wfn *r = aim_wfn_load_file(wfx, NULL, NULL, NULL, &st);
    CHECK(r != NULL, "reload WFX, status %d", (int)st);
    if (r) {
        for (int c = 0; c < N_CENTRES; ++c) {
            CHECK(aim_wfn_center_role(r, c) == want_role[c], "WFX round trip, centre %d", c);
        }
        aim_energy_breakdown er;
        CHECK(aim_recompute_total_energy(NULL, r, NULL, &er) == AIM_OK && close_to(er.e_Vnn, e_kept, 1e-13) &&
                  close_to(er.e_external_charge_self, e_self, 1e-13), "WFX round trip energies");
        aim_wfn_destroy(r);
    }
    if (aim_convert_container(wfx, h5) == AIM_OK) {
        aim_wfn *rh = aim_wfn_load_file(h5, NULL, NULL, NULL, &st);
        CHECK(rh != NULL, "reload AIM-H5, status %d", (int)st);
        if (rh) {
            for (int c = 0; c < N_CENTRES; ++c) CHECK(aim_wfn_center_role(rh, c) == want_role[c], "AIM-H5 round trip, centre %d", c);
            aim_wfn_destroy(rh);
        }
        remove(h5);
    }
    remove(wfx);
    aim_wfn_destroy(w);

    /* The same charges with a function each are nuclei: every pair counts and nothing is set aside */
    aim_wfn *nuclei = build(a, 1);
    CHECK(nuclei != NULL, "build the all-nuclei control");
    if (nuclei) {
        double all_pairs = e_kept + e_self;
        CHECK(aim_wfn_center_role(nuclei, 2) == AIM_CENTER_NUCLEUS && aim_wfn_center_role(nuclei, 1) == AIM_CENTER_GHOST,
              "charges with functions are nuclei");
        aim_energy_breakdown en;
        CHECK(aim_recompute_total_energy(NULL, nuclei, NULL, &en) == AIM_OK && close_to(en.e_Vnn, all_pairs, 1e-13) &&
                  en.e_external_charge_self == 0.0 && en.n_external_charges == 0,
              "with functions on the charges V_nn %.15f against all pairs %.15f", en.e_Vnn, all_pairs);
        aim_wfn_destroy(nuclei);
    }
}

/* The basin energies leave the same repulsion out. One nucleus is one basin, so its energy (the Maxwell partition
 * integrated over all space, the external charges included in the field) must close on the molecular energy. The
 * charges here are negative: a positive charge is a centre of the partition that takes its own region, and the
 * single-basin closure no longer holds. Like charges repel (+0.3 hartree here), so the omitted term has the other sign. */
static void test_basin_energy_excludes_it(void)
{
    static const double like[N_CENTRES] = {2.0, 0.0, -0.6, -0.5, -0.4};
    /* the partition integrates a ghost that carries a function poorly, with or without charges, so the nucleus carries
     * the only shell here */
    aim_wfn *w = build_charges(1.6, 2, like);
    CHECK(w != NULL, "build");
    if (!w) return;
    aim_energy_breakdown e;
    CHECK(aim_recompute_total_energy(NULL, w, NULL, &e) == AIM_OK, "molecular energy");
    CHECK(e.n_external_charges == 3 && e.e_external_charge_self > 0.2, "like charges repel by %.6f", e.e_external_charge_self);
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    aim_atom_result ar;
    aim_basin_report rep;
    int32_t rc = aim_integrate_atom_adaptive(ctx, w, 0, 5e-5, 3e-3, 400000, 1, &ar, &rep);
    CHECK(rc == AIM_OK || rc == AIM_ERR_CONVERGE, "basin integration status %d", (int)rc);
    CHECK(fabs(ar.N - 2.0) < 1e-5, "population %.8f", ar.N);
    /* the closure residual is the quadrature error; the omitted term would be +0.3 hartree of it */
    CHECK(fabs(ar.E_BIE - e.e_total) < 5e-5, "basin energy %.10f against molecular %.10f (omitted term %.6f)", ar.E_BIE,
          e.e_total, e.e_external_charge_self);
    aim_ctx_destroy(ctx);
    aim_wfn_destroy(w);
}

/* Four-component route: the same rule for a density whose centres lack both large and small functions */
static char *read_text(const char *path)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return NULL;
    char *buf = (char *)calloc(1u << 20, 1);
    size_t n = buf ? fread(buf, 1, (1u << 20) - 1, fp) : 0;
    fclose(fp);
    if (!buf || n == 0) { free(buf); return NULL; }
    return buf;
}

static char *replace_once(char *text, const char *from, const char *to)
{
    char *at = strstr(text, from);
    if (!at) return NULL;
    char *out = (char *)calloc(strlen(text) + strlen(to) + 16, 1);
    if (!out) return NULL;
    memcpy(out, text, (size_t)(at - text));
    strcat(out, to);
    strcat(out, at + strlen(from));
    return out;
}

static void test_four_component(void)
{
    char *text = read_text(AIM_SOURCE_DIR "/tests/data/tilted_gaussian_pair_4c.wfx");
    CHECK(text != NULL, "read the four-component fixture");
    if (!text) return;
    /* append two external point charges to the two hydrogen nuclei */
    static const double q[2] = {-0.6, 0.3};
    static const double x[6] = {0.5, 2.9, 1.1, -0.4, 3.3, 0.8};
    const double h[6] = {0.0, 0.0, 0.0, 0.055193870543573664, 0.04139540290768024, 0.04049762057862227};
    char block_charges[128], block_coords[512];
    snprintf(block_charges, sizeof(block_charges), "<Nuclear Charges>\n1 1 %.17g %.17g\n</Nuclear Charges>", q[0], q[1]);
    snprintf(block_coords, sizeof(block_coords),
             "<Nuclear Cartesian Coordinates>\n0 0 0\n0.055193870543573664 0.04139540290768024 0.04049762057862227\n"
             "%.17g %.17g %.17g\n%.17g %.17g %.17g\n</Nuclear Cartesian Coordinates>",
             x[0], x[1], x[2], x[3], x[4], x[5]);
    char *t1 = replace_once(text, "<Number of Nuclei>\n2\n", "<Number of Nuclei>\n4\n");
    char *t2 = t1 ? replace_once(t1, "<Nuclear Names>\nH1 H2\n", "<Nuclear Names>\nH1 H2 O.3 H.4\n") : NULL;
    char *t3 = t2 ? replace_once(t2, "<Atomic Numbers>\n1 1\n", "<Atomic Numbers>\n1 1 8 1\n") : NULL;
    char *t4 = t3 ? replace_once(t3, "<Nuclear Charges>\n1 1\n</Nuclear Charges>", block_charges) : NULL;
    char *t5 = t4 ? replace_once(t4, "<Nuclear Cartesian Coordinates>\n0 0 0\n0.055193870543573664 0.04139540290768024 "
                                    "0.04049762057862227\n</Nuclear Cartesian Coordinates>", block_coords) : NULL;
    CHECK(t5 != NULL, "edit the fixture");
    if (t5) {
        const char *path = AIM_BINARY_DIR "/test_external_charges_4c.wfx";
        FILE *fp = fopen(path, "wb");
        CHECK(fp != NULL, "write the edited fixture");
        if (fp) {
            fputs(t5, fp);
            fclose(fp);
            int32_t st = AIM_OK;
            aim_wfx_4c_density *d = aim_wfx_4c_density_load_state(path, 1, "CI_UNRELAXED", &st);
            CHECK(d != NULL, "load the four-component density with charges, status %d", (int)st);
            if (d) {
                double pos[12] = {h[0], h[1], h[2], h[3], h[4], h[5], x[0], x[1], x[2], x[3], x[4], x[5]};
                const double z[4] = {1.0, 1.0, q[0], q[1]};
                double kept = 0.0;
                for (int a = 0; a < 4; ++a) {
                    for (int b = a + 1; b < 4; ++b) {
                        if (a >= 2 && b >= 2) continue; /* two external charges */
                        kept += z[a] * z[b] / dist(pos, a, b);
                    }
                }
                const double self = q[0] * q[1] / dist(pos, 2, 3);
                double terms[4] = {0}, e_self = 0.0;
                int32_t n = 0;
                /* the fixture records no integral classes, so the call may refuse the two-electron term after it has
                 * filled the one-electron and nuclear terms */
                int32_t trc = aim_4c_mol_ref_native_terms(NULL, d, terms);
                CHECK((trc == AIM_OK || trc == AIM_ERR_UNSUPPORTED) && close_to(terms[1], kept, 1e-13),
                      "four-component nuclear repulsion %.15f against %.15f (status %d)", terms[1], kept, (int)trc);
                CHECK(aim_wfx_4c_density_external_charge_self_energy(d, &e_self, &n) == AIM_OK && n == 2 &&
                          close_to(e_self, self, 1e-13), "four-component self energy %.15f against %.15f (%d)", e_self,
                      self, (int)n);
                aim_wfx_4c_density_destroy(d);
            }
            remove(path);
        }
    }
    free(text); free(t1); free(t2); free(t3); free(t4); free(t5);
}

int main(void)
{
    test_roles_and_energy();
    test_basin_energy_excludes_it();
    test_four_component();
    if (g_fail) return 1;
    printf("PASS: external point charges\n");
    return 0;
}
