/*
 * test_ks_partition.c — the basin energy partition of a Kohn-Sham state, closed against the host's own energy terms
 *
 * A Kohn-Sham state has no physical pair density. A host that writes its functional definition (CONVENTIONS.md 4.11.14,
 * HOST_SYNC_SPEC.md, "Kohn-Sham exchange-correlation definition") lets aim partition E = T_s + V_ne + J + alpha E_x^det +
 * E_xc^sl + V_nn as a labelled model: the exchange of the determinant scaled by the exact-exchange coefficient and the
 * semilocal energy density of the functional, integrated over each basin. The fixtures are ChronusQ exports (the host's
 * own WFX files, with its `<AIM Native Energy Terms>`), so every comparison below is against the number the host printed.
 *
 *   definition      the record survives WFX -> AIM-H5 -> WFX -> AIM-H5 bit for bit; the refusals name their reason (range
 *                   separation, an unimplemented leaf, a kernel without a libxc number, a noncollinear form, the other
 *                   manifest convention, an unknown key, another version, a quantum species, a declared one-electron
 *                   operator that is not the nonrelativistic one); a malformed record refuses the file; the component-sum
 *                   partition is refused for the model
 *   <case>          b3lyp_water, lsda_water, pbe0_water (closed shell), ublyp_atom, ublyp_oh, ub3lyp_oh (unrestricted):
 *                   the molecular terms of aim (one_electron, nuclear_repulsion, two_electron, and the semilocal energy
 *                   by the central adaptive multicentre rule of src/aim_quad.c) against the host's manifest, the sum over
 *                   the basins of E_BIE against the molecular total, and the partition label; where the case asks for it
 *                   (b3lyp_water, ublyp_atom, ublyp_oh: it costs a second basin run) also the semilocal energy of each
 *                   basin, which adds up to the molecular quadrature's and to the host's number. The case line prints
 *                   every number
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

#if defined(_WIN32)
#  include <process.h>
#  define AIM_TEST_PID() ((int)_getpid())
#else
#  include <unistd.h>
#  define AIM_TEST_PID() ((int)getpid())
#endif

static int g_failures = 0;
#define CHECK(cond, msg) \
    do { if (!(cond)) { fprintf(stderr, "FAIL [%s:%d]: %s\n", __FILE__, __LINE__, (msg)); ++g_failures; } } while (0)

static void scratch(char *out, size_t cap, const char *name)
{
    (void)snprintf(out, cap, "%s/ksp_%d_%s", AIM_BINARY_DIR, AIM_TEST_PID(), name);
}

static char *read_text(const char *path, size_t *len_out)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return NULL;
    fseek(fp, 0, SEEK_END);
    const long n = ftell(fp);
    fseek(fp, 0, SEEK_SET);
    char *buf = (char *)malloc((size_t)n + 1u);
    if (!buf) { fclose(fp); return NULL; }
    const size_t got = fread(buf, 1u, (size_t)n, fp);
    buf[got] = '\0';
    fclose(fp);
    if (len_out) *len_out = got;
    return buf;
}

static int write_text(const char *path, const char *text)
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    const int ok = fputs(text, fp) >= 0;
    return (fclose(fp) == 0) && ok;
}

/* text with the first occurrence of `from` replaced by `to`; NULL when it is absent */
static char *replaced(const char *text, const char *from, const char *to)
{
    const char *at = strstr(text, from);
    if (!at) return NULL;
    const size_t head = (size_t)(at - text), fl = strlen(from), tl = strlen(to), rest = strlen(at + fl);
    char *out = (char *)malloc(head + tl + rest + 1u);
    if (!out) return NULL;
    memcpy(out, text, head);
    memcpy(out + head, to, tl);
    memcpy(out + head + tl, at + fl, rest + 1u);
    return out;
}

static void fixture(char *out, size_t cap, const char *name)
{
    (void)snprintf(out, cap, "%s/tests/data/%s", AIM_SOURCE_DIR, name);
}

/* ------------------------------------------------------------------ definition */

static int loads_with_reason(const char *text, const char *tag, const char *want_reason, int want_model)
{
    char path[1024];
    scratch(path, sizeof(path), tag);
    if (!write_text(path, text)) return 0;
    int32_t st = AIM_OK;
    aim_wfn *w = aim_wfn_load_file(path, NULL, NULL, NULL, &st);
    (void)remove(path);
    if (!w) return 0;
    char reason[64] = "";
    const int32_t un = aim_wfn_pair_density_unavailable(w, reason, sizeof(reason));
    aim_ks_xc_definition d;
    const int model = aim_wfn_ks_definition(w, &d) == AIM_OK;
    const int ok = want_model ? (un == 0 && model) : (un == 1 && !model && strcmp(reason, want_reason) == 0);
    if (!ok) fprintf(stderr, "  %s: unavailable=%d reason=\"%s\" model=%d (wanted %s)\n", tag, (int)un, reason, model,
                     want_model ? "the model" : want_reason);
    aim_wfn_destroy(w);
    return ok;
}

static void test_definition(void)
{
    char wfx[1024], h5[1024], again_wfx[1024], again_h5[1024];
    fixture(wfx, sizeof(wfx), "ks_rb3lyp_h2o_sto3g.wfx");
    size_t len = 0;
    char *text = read_text(wfx, &len);
    CHECK(text != NULL, "read the RB3LYP fixture");
    if (!text) return;
    CHECK(strstr(text, "<AIM Exchange-Correlation Functional Definition>") != NULL &&
          strstr(text, "<AIM Pair Density Unavailable>") != NULL,
          "the host wrote the definition and still states that the pair density is unavailable");

    /* the model as loaded */
    int32_t st = AIM_OK;
    aim_wfn *w = aim_wfn_load_file(wfx, NULL, NULL, NULL, &st);
    CHECK(w != NULL, "load the host's RB3LYP export");
    aim_ks_xc_definition d;
    memset(&d, 0, sizeof(d));
    CHECK(w && aim_wfn_ks_definition(w, &d) == AIM_OK && d.version == 1 && d.n_components == 4 && d.noncollinear == 0 &&
          d.exchange_in_two_electron == 1 && fabs(d.exact_exchange[0] - 0.2) < 1e-15 && d.exact_exchange[1] == 0.0 &&
          d.exact_exchange[2] == 0.0 && d.component_number[0] == 1 && d.component_number[1] == 106 &&
          d.component_number[2] == 8 && d.component_number[3] == 131 && strcmp(d.name, "B3LYP") == 0 &&
          strncmp(d.evaluator, "libxc", 5) == 0,
          "the record is read: B3LYP = LDA_X + B88 + VWN_RPA + LYP, alpha = 0.2, no range separation");
    int32_t tier = -1;
    double residual = 1.0, lambda_c = 1.0;
    CHECK(w && aim_wfn_xc_info(w, &tier, &residual, &lambda_c) == AIM_OK && tier == AIM_XC_KS_DFT,
          "the pair density is the Kohn-Sham model (tier KS_DFT), never an exact 2-RDM or Hartree-Fock");
    if (w) aim_wfn_destroy(w);

    /* WFX -> AIM-H5 -> WFX -> AIM-H5: the same record, field by field */
    if (aim_has_hdf5()) {
        scratch(h5, sizeof(h5), "def.aimh5");
        scratch(again_wfx, sizeof(again_wfx), "def_again.wfx");
        scratch(again_h5, sizeof(again_h5), "def_again.aimh5");
        (void)remove(h5); (void)remove(again_wfx); (void)remove(again_h5);
        aim_ks_xc_definition a, b;
        memset(&a, 0, sizeof(a));
        memset(&b, 0, sizeof(b));
        CHECK(aim_wfx_to_h5(wfx, h5) == AIM_OK && aim_h5_read_xc_definition(h5, &a) == AIM_OK &&
              aim_h5_to_wfx(h5, again_wfx) == AIM_OK && aim_wfx_to_h5(again_wfx, again_h5) == AIM_OK &&
              aim_h5_read_xc_definition(again_h5, &b) == AIM_OK,
              "WFX, AIM-H5, WFX and AIM-H5 again, each step reads the definition");
        CHECK(memcmp(&a, &b, sizeof(a)) == 0 && a.n_components == 4 && strcmp(a.name, "B3LYP") == 0 &&
              a.component_coefficient[1] > 0.71999 && a.component_coefficient[1] < 0.72001,
              "the definition survives the round trip to the last bit");
        aim_wfn *from_h5 = aim_wfn_load_file(h5, NULL, NULL, NULL, &st);
        CHECK(from_h5 && aim_wfn_ks_definition(from_h5, &b) == AIM_OK && b.n_components == 4 &&
              aim_wfn_xc_info(from_h5, &tier, &residual, &lambda_c) == AIM_OK && tier == AIM_XC_KS_DFT,
              "a handle loaded from the container is the same model");
        if (from_h5) aim_wfn_destroy(from_h5);
        (void)remove(again_wfx); (void)remove(again_h5);
        /* a refused partition is refused on every route, and the container says why */
        aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
        int32_t n_cps = 0, n_rows = 0;
        CHECK(ctx && aim_ctx_set_param_str(ctx, "basin.bie_partition", "topological_component_sum", NULL, 0) == AIM_OK,
              "select the component-sum partition");
        if (ctx) {
            const int32_t rc = aim_h5_run_project(ctx, h5, AIM_H5_BIE_ON, 1, &n_cps, &n_rows);
            aim_h5_bie_status_record rec;
            memset(&rec, 0, sizeof(rec));
            CHECK(rc == AIM_ERR_UNSUPPORTED && aim_h5_read_bie_status(h5, &rec) == AIM_OK &&
                  strcmp(rec.status, "unsupported") == 0 && strcmp(rec.reason, "ks_component_sum_partition_unsupported") == 0,
                  "the component-sum partition is refused for the model, by name, and the container records it");
            aim_ctx_destroy(ctx);
        }
        (void)remove(h5);
    } else {
        fprintf(stderr, "SKIP: no HDF5, the container round trip is not tested\n");
    }

    /* the refusals, each by name; the same file loads as the model when nothing is changed */
    CHECK(loads_with_reason(text, "same.wfx", "", 1), "the unchanged file is the model");
    char *bad;
    bad = replaced(text, "EXACT_EXCHANGE 2.00000000000000011e-01 0.00000000000000000e+00 0.00000000000000000e+00",
                   "EXACT_EXCHANGE 6.5e-01 -4.6e-01 3.3e-01");
    CHECK(bad && loads_with_reason(bad, "rsh.wfx", "ks_range_separated_exchange_not_implemented", 0),
          "a range-separated exchange operator is refused by name");
    free(bad);
    bad = replaced(text, "COMPONENT 131 ", "COMPONENT 428 ");
    CHECK(bad && loads_with_reason(bad, "leaf.wfx", "ks_component_428_not_implemented", 0),
          "a leaf functional that aim does not evaluate is refused by its number");
    free(bad);
    bad = replaced(text, "COMPONENT 131 ", "COMPONENT 0 ");
    CHECK(bad && loads_with_reason(bad, "kernel.wfx", "ks_component_0_not_implemented", 0),
          "a host kernel without a libxc number is refused as component 0");
    free(bad);
    bad = replaced(text, "SPIN_FORM collinear", "SPIN_FORM noncollinear");
    CHECK(bad && loads_with_reason(bad, "ncol.wfx", "ks_noncollinear_spinor_functional_unsupported", 0),
          "a noncollinear functional is refused by name");
    free(bad);
    bad = replaced(text, "EXCHANGE_IN_TWO_ELECTRON 1", "EXCHANGE_IN_TWO_ELECTRON 0");
    CHECK(bad && loads_with_reason(bad, "conv.wfx", "ks_manifest_exchange_convention_unsupported", 0),
          "the other manifest convention is refused by name");
    free(bad);
    bad = replaced(text, " VERSION 1\n", " VERSION 2\n");
    CHECK(bad && loads_with_reason(bad, "ver.wfx", "ks_definition_version_unsupported", 0),
          "another version is refused by name");
    free(bad);
    bad = replaced(text, " VERSION 1\n", " VERSION 1\n PARAMETER 0.25\n");
    CHECK(bad && loads_with_reason(bad, "key.wfx", "ks_definition_unknown_key", 0),
          "a key that a later producer adds is refused by name and the file still loads");
    free(bad);
    bad = replaced(text, "<End of WFX File>",
                   "<Non-BO Quantum Species>\n 1\n</Non-BO Quantum Species>\n<End of WFX File>");
    CHECK(bad && loads_with_reason(bad, "neo.wfx", "ks_multicomponent_neo_unsupported", 0),
          "a state with quantum species is refused as multicomponent");
    free(bad);
    bad = replaced(text, "<End of WFX File>",
                   "<Relativistic Hamiltonian>\n SF-X2C\n</Relativistic Hamiltonian>\n<End of WFX File>");
    CHECK(bad && loads_with_reason(bad, "x2c.wfx", "ks_one_electron_operator_not_evaluated", 0),
          "a state whose declared one-electron operator is not the nonrelativistic one is refused by name");
    free(bad);

    /* a malformed record refuses the file whole: the loader names the line */
    bad = replaced(text, "COMPONENT 106 ", "COMPONENT 106 x");
    if (bad) {
        char path[1024];
        scratch(path, sizeof(path), "malformed.wfx");
        CHECK(write_text(path, bad), "write the malformed record");
        st = AIM_OK;
        aim_wfn *m = aim_wfn_load_file(path, NULL, NULL, NULL, &st);
        CHECK(m == NULL && st == AIM_ERR_PARSE && strstr(aim_last_error_detail(), "COMPONENT") != NULL,
              "a coefficient that is not a number refuses the file with the line named");
        if (m) aim_wfn_destroy(m);
        (void)remove(path);
        free(bad);
    } else {
        CHECK(0, "the fixture has the component line the malformed variant edits");
    }
    bad = replaced(text, " SPIN_FORM collinear\n", "");
    if (bad) {
        char path[1024];
        scratch(path, sizeof(path), "missing.wfx");
        CHECK(write_text(path, bad), "write the incomplete record");
        st = AIM_OK;
        aim_wfn *m = aim_wfn_load_file(path, NULL, NULL, NULL, &st);
        CHECK(m == NULL && st == AIM_ERR_PARSE && strstr(aim_last_error_detail(), "SPIN_FORM") != NULL,
              "a missing required key refuses the file, naming it");
        if (m) aim_wfn_destroy(m);
        (void)remove(path);
        free(bad);
    }
    free(text);
}

/* ------------------------------------------------------------------- the cases */

typedef struct ks_case {
    const char *tag;
    const char *file;
    const char *name;       /* the functional the host names */
    double alpha;           /* its exact-exchange coefficient */
    int32_t n_components;
    int32_t n_basins;       /* basin rows aim must return */
    int32_t basin_xc;       /* 1: also integrate the semilocal energy over each basin (the cost of a second basin run) */
} ks_case;

static const ks_case CASES[] = {
    {"b3lyp_water", "ks_rb3lyp_h2o_sto3g.wfx", "B3LYP", 0.20, 4, 3, 1},
    {"lsda_water", "ks_rlsda_h2o_sto3g.wfx", "LSDA", 0.0, 2, 3, 0},
    {"pbe0_water", "ks_rpbe0_h2o_sto3g.wfx", "PBE0", 0.25, 2, 3, 0},
    {"ublyp_atom", "ks_ublyp_na_sto3g.wfx", "BLYP", 0.0, 2, 1, 1},
    {"ublyp_oh", "ks_ublyp_oh_sto3g.wfx", "BLYP", 0.0, 2, 2, 1},
    {"ub3lyp_oh", "ks_ub3lyp_oh_sto3g.wfx", "B3LYP", 0.20, 4, 2, 0},
};

static double manifest_term(const aim_native_energy_terms *m, const char *name)
{
    for (int32_t k = 0; k < m->n_terms; ++k) if (strcmp(m->names[k], name) == 0) return m->values[k];
    return NAN;
}

static void run_case(const ks_case *c)
{
    if (!aim_has_hdf5()) { printf("ks_partition %s: HDF5 is not available; nothing to test\n", c->tag); return; }
    char wfx[1024], h5[1024];
    fixture(wfx, sizeof(wfx), c->file);
    scratch(h5, sizeof(h5), c->file);
    (void)remove(h5);
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OPENMP, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    if (!ctx) return;
    CHECK(aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0) == AIM_OK &&
          aim_ctx_set_param_f64(ctx, "basin.population_tolerance", 1e-4) == AIM_OK &&
          aim_ctx_set_param_f64(ctx, "basin.energy_tol", 3e-3) == AIM_OK, "tolerances of the default run");

    /* the model and its molecular terms against the host's manifest */
    int32_t st = AIM_OK;
    aim_wfn *w = aim_wfn_load_file(wfx, NULL, NULL, NULL, &st);
    aim_ks_xc_definition d;
    CHECK(w && aim_wfn_ks_definition(w, &d) == AIM_OK && strcmp(d.name, c->name) == 0 &&
          d.n_components == c->n_components && fabs(d.exact_exchange[0] - c->alpha) < 1e-12,
          "the definition of the host's functional is read");
    aim_energy_breakdown eb;
    CHECK(w && aim_recompute_total_energy(ctx, w, NULL, &eb) == AIM_OK, "the molecular terms of the model");
    CHECK(aim_wfx_to_h5(wfx, h5) == AIM_OK, "convert the host's export");
    aim_native_energy_terms man;
    CHECK(aim_h5_read_native_energy_terms(h5, &man) == AIM_OK, "the host's manifest");
    const double host_xc = manifest_term(&man, "exchange_correlation"), host_2e = manifest_term(&man, "two_electron");
    const double host_total = manifest_term(&man, "total");
    const double terms[4] = {eb.e_1e, eb.e_Vnn, eb.e_2e, 0.0};
    const double limit = aim_ks_xc_limit(eb.e_xc_semilocal_error);
    aim_native_terms_audit audit;
    CHECK(aim_h5_audit_native_terms_ks(h5, terms, eb.e_xc_semilocal, limit, NULL, &audit) == AIM_OK &&
          audit.status == AIM_NATIVE_TERMS_PASSED && audit.reason[0] == '\0' && audit.unevaluated[0] == '\0',
          "every host term is compared and passes, the exchange-correlation term among them");
    CHECK(fabs(audit.residual[0]) < 1e-6 && fabs(audit.residual[1]) < 1e-6 && fabs(audit.residual[2]) < 1e-6,
          "one_electron, nuclear_repulsion and two_electron (J and the exact exchange) agree to 1e-6 hartree");
    CHECK(isfinite(audit.xc_residual) && fabs(audit.xc_residual) <= audit.xc_limit && audit.xc_limit == limit,
          "exchange_correlation agrees within the limit of its quadrature");
    CHECK(fabs(eb.e_total - host_total) <= limit, "the model's total energy is the host's total, within the same limit");
    printf("ks_partition %s: functional %s alpha=%.3f; dE(one_electron)=%+.2e dE(nuclear_repulsion)=%+.2e "
           "dE(two_electron)=%+.2e dE(exchange_correlation)=%+.3e [E_xc aim %.10f host %.10f, aim quadrature error %.1e, "
           "limit %.1e]; total aim %.10f host %.10f dE=%+.3e\n",
           c->tag, c->name, c->alpha, audit.residual[0], audit.residual[1], audit.residual[2], audit.xc_residual,
           eb.e_xc_semilocal, host_xc, eb.e_xc_semilocal_error, limit, eb.e_total, host_total, eb.e_total - host_total);
    (void)host_2e;
    aim_native_energy_terms_free(&man);

    /* the partition: the rays integrate the semilocal energy density with every other channel */
    int32_t n_cps = 0, n_rows = 0;
    const int32_t rc = aim_h5_run_project(ctx, h5, AIM_H5_BIE_AUTO, 1, &n_cps, &n_rows);
    CHECK(rc == AIM_OK || rc == AIM_ERR_CONVERGE, "the project run returns");
    char part[64] = "";
    int32_t inferred = -1;
    CHECK(aim_h5_read_bie_partition(h5, part, sizeof(part), &inferred) == AIM_OK &&
          strcmp(part, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_RAY) == 0 && inferred == 0,
          "the rows are the canonical punctured-Maxwell partition");
    aim_h5_bie_status_record rec;
    memset(&rec, 0, sizeof(rec));
    CHECK(aim_h5_read_bie_status(h5, &rec) == AIM_OK && strcmp(rec.status, "available") == 0, "BIE is available");
    aim_atom_result rows[8];
    int32_t count = 0, has_bie = 0;
    memset(rows, 0, sizeof(rows));
    CHECK(aim_h5_read_basins(h5, &count, &has_bie, 8, rows, NULL) == AIM_OK && count == c->n_basins && has_bie == 1,
          "the basin table has the rows of the molecule, with energies");
    double sum_N = 0.0, sum_E = 0.0;
    for (int32_t i = 0; i < count; ++i) { sum_N += rows[i].N; sum_E += rows[i].E_BIE; }
    const double tol_E = (double)(count > 0 ? count : 1) * 3e-3;
    CHECK(fabs(sum_E - eb.e_total) <= tol_E, "the sum of the basin energies closes against the model's molecular total");
    printf("ks_partition %s: %d basins, sum N = %.6f, sum E_BIE = %.8f, molecular %.8f, host %.8f; "
           "regional minus molecular %+.3e, regional minus host %+.3e (tolerance %.1e)\n",
           c->tag, (int)count, sum_N, sum_E, eb.e_total, host_total, sum_E - eb.e_total, sum_E - host_total, tol_E);
    /* the semilocal energy of each basin, by the basin integrator: their sum is the molecule's, with the quadrature that no
     * basin enters, and the host's number, within the limits of the quadratures; the integrator's own population error
     * is a few 1e-7 electrons, and the semilocal energy density is as smooth as the density */
    if (c->basin_xc) {
        double basin_xc[8] = {0.0};
        double basin_sum = NAN;
        const int32_t nat = w ? aim_wfn_natoms(w) : 0;
        const int32_t brc = (w && nat >= 1 && nat <= 8) ? aim_ks_basin_xc_energies(ctx, w, nat, basin_xc, &basin_sum) : AIM_ERR_ARG;
        CHECK(brc == AIM_OK || brc == AIM_ERR_CONVERGE, "the semilocal energy of every basin");
        CHECK(fabs(basin_sum - eb.e_xc_semilocal) <= 1e-4, "the basins' semilocal energies add up to the molecular quadrature's");
        CHECK(fabs(basin_sum - host_xc) <= limit + 1e-4, "the basins' semilocal energies add up to the host's exchange_correlation");
        printf("ks_partition %s: semilocal energy by basin", c->tag);
        for (int32_t i = 0; i < nat && i < 8; ++i) printf(" %.8f", basin_xc[i]);
        printf("; sum %.8f, molecular quadrature %.8f (%+.2e), host %.8f (%+.2e)\n", basin_sum, eb.e_xc_semilocal,
               basin_sum - eb.e_xc_semilocal, host_xc, basin_sum - host_xc);
    }
    if (w) aim_wfn_destroy(w);
    aim_ctx_destroy(ctx);
    (void)remove(h5);
}

int main(int argc, char **argv)
{
    const char *sel = argc > 1 ? argv[1] : "all";
    int ran = 0;
    if (strcmp(sel, "all") == 0 || strcmp(sel, "definition") == 0) { test_definition(); ++ran; }
    for (size_t i = 0; i < sizeof(CASES) / sizeof(CASES[0]); ++i) {
        if (strcmp(sel, "all") == 0 || strcmp(sel, CASES[i].tag) == 0) { run_case(&CASES[i]); ++ran; }
    }
    if (!ran) {
        fprintf(stderr, "usage: %s [all|definition|b3lyp_water|lsda_water|pbe0_water|ublyp_atom|ublyp_oh|ub3lyp_oh]\n", argv[0]);
        return 2;
    }
    if (g_failures) {
        fprintf(stderr, "%d check(s) failed\n", g_failures);
        return 1;
    }
    printf("ks_partition: all checks passed\n");
    return 0;
}
