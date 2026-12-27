/*
 * test_mc_bie.c - canonical basin interaction energies of the multicomponent selector fields (aim_mc_integrate_bie)
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * The row of a basin is the gradient-form kinetic energy of every species plus the field energy of the slice located in the basin
 * (partition punctured_maxwell_mc_field). The sum over the basins must be the energy of the state, term by term, against references
 * that do not use the field densities: the energy of the electron wavefunction from aim_recompute_total_energy with the nuclei that
 * quantum species replace at zero charge, the primitive-basis kinetic and nuclear-attraction matrices of each species, and the
 * pair sectors as sum Gamma^AO (mu nu|lam sig) over the shell quartets of the composite basis. Cases (argument):
 *   single_component  one component, classical nuclei: the multicomponent route against the canonical scalar ray route, basin by basin
 *   product_ll        tests/data/neo_h2_ll.wfx, a nuclear-electronic Hartree-Fock state (the file declares the product), Gamma_MC
 *   neo_fci           HD+ and H2+ NEO-FCI (exact electron-nucleus and nucleus-nucleus tensors), both nuclei quantum, against the
 *                     eigenvalue of the FCI as well
 *   clamped           the quantum proton of neo_h2_ll replaced by a very heavy tight one: the row of the electron field of the same
 *                     wavefunction with a Gaussian classical nucleus
 *   synthetic         one electron and three quantum species in a correlated joint state (the general-species-count control)
 *   refusals          the named refusals: nothing is substituted
 *   four_component    tests/data/neo_h2_4c.wfx (DIRAC-NEO, Dirac-Coulomb electrons, quantum proton), Gamma_MC^rel, against the host's total;
 *                     the operator is declared (the export has no operator record) and a declaration that the host total refutes is refused
 *   four_component_speed  its c = 16 and c = 8 siblings, the relativistic shift of the rows
 *   references_dcb    the DCB water of ChronusQ: the analytic Dirac-Coulomb-Breit energy against the host's total, and a refused wrong operator
 * Every residual is raw: a sum over the basins minus its reference, never rescaled.
 */
#include "aim.h"
#include "aim_test_skip.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int g_fail = 0;
#define CHECK(ok, ...)                                         \
    do {                                                       \
        if (!(ok)) {                                           \
            fprintf(stderr, "FAIL line %d: ", __LINE__);       \
            fprintf(stderr, __VA_ARGS__);                      \
            fputc('\n', stderr);                               \
            g_fail = 1;                                        \
        }                                                      \
    } while (0)

typedef struct bie_run {
    aim_mc_bie_basin basins[AIM_MC_BIE_MAX_BASINS];
    aim_mc_bie_report rep;
    int32_t rc;
} bie_run;

static void fixture_path(char *buf, size_t cap, const char *name)
{
    (void)snprintf(buf, cap, "%s/tests/data/%s", AIM_SOURCE_DIR, name);
}

static void print_run(const char *title, const bie_run *r)
{
    const aim_mc_bie_report *p = &r->rep;
    printf("BIE %s partition=%s field=%s form=%s species=%d classical=%d basins=%d unconverged=%d points=%lld\n", title, p->partition,
           p->field_label, p->kinetic_form, (int)p->n_species, (int)p->n_classical, (int)p->n_basins, (int)p->n_unconverged_basins,
           (long long)p->n_points);
    for (int32_t b = 0; b < p->n_basins; ++b) {
        const aim_mc_bie_basin *x = &r->basins[b];
        printf("  basin %d attractor=(%.6f,%.6f,%.6f) origin=%d converged=%d zero_flux=%d Gamma_N=%.9f T_G=%.9f T_K=%.9f\n", (int)b + 1,
               x->attractor_xyz[0], x->attractor_xyz[1], x->attractor_xyz[2], (int)x->classical_origin, (int)x->converged,
               (int)x->zero_flux, x->Gamma_N, x->T_G, x->T_K);
        printf("    V_cc=%.9f V_ec=%.9f V_ee=%.9f V_sc=%.9f V_es=%.9f V_ss=%.9f V_BIE=%.9f E_BIE=%.9f +/- %.1e\n", x->V_cc, x->V_ec,
               x->V_ee, x->V_sc, x->V_es, x->V_ss, x->V_BIE, x->E_BIE, x->error_E);
        for (int32_t k = 0; k < x->n_species; ++k)
            printf("    %s N=%.9f G=%.9f K=%.9f L=%+.3e\n", x->species[k].symbol, x->species[k].N_s, x->species[k].G_s,
                   x->species[k].K_s, x->species[k].L_s);
    }
    printf("  sum E_BIE=%.12f reference=%.12f residual=%+.3e (estimate %.1e)  host=%.12f residual=%+.3e\n", p->sum_E_BIE, p->ref_E_total,
           p->closure_residual_E, p->sum_error_E, p->host_energy_ha, p->host_residual_E);
    printf("  sectors (sum - reference): cc=%+.2e ec=%+.2e ee=%+.2e sc=%+.2e es=%+.2e ss=%+.2e  T=%+.2e  max|T_G-T_K|=%.2e\n",
           p->closure_residual_V[0], p->closure_residual_V[1], p->closure_residual_V[2], p->closure_residual_V[3],
           p->closure_residual_V[4], p->closure_residual_V[5], p->closure_residual_T, p->max_abs_T_form_difference);
    fflush(stdout);
}

/* a context for the canonical scalar ray route at a tolerance that makes its rows comparable: its defaults (5e-5 electrons, 3e-3 hartree)
 * leave 1e-4 to 4e-4 hartree on a row, more than the closure of the route under test */
static aim_ctx *tight_scalar_context(void)
{
    aim_ctx *c = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (c) {
        (void)aim_ctx_set_param_f64(c, "basin.energy_tol", 2e-5);
        (void)aim_ctx_set_param_f64(c, "basin.population_tolerance", 2e-6);
    }
    return c;
}

static int run_bie(aim_ctx *ctx, const aim_mc_state *mc, const aim_mc_bie_options *opt, bie_run *r)
{
    memset(r, 0, sizeof(*r));
    r->rc = aim_mc_integrate_bie(ctx, mc, opt, AIM_MC_BIE_MAX_BASINS, r->basins, &r->rep);
    return r->rc == AIM_OK;
}

/* The bounds of a closure come from the method, not from a residual measured on one fixture, one platform or one thread count. The ray
 * cubature reports an error estimate for every row (aim_mc_bie_basin.error_E, radial plus angular, summed over the basins in
 * aim_mc_bie_report.sum_error_E) and for the population of every basin (error_N). The estimate counts the sampling errors that the
 * cubature can see; it is not a bound, so a factor stands between it and the assertion. A sum of the rows (the energy, one field term, the
 * kinetic energy) must agree with its analytic reference to BIE_ESTIMATE_FACTOR times the estimate of the sum of the rows, plus
 * BIE_REFERENCE_FLOOR, the accuracy of the references (contractions of exact integrals, 1e-9 hartree). The estimate of the sum of the rows
 * is the sum of the non-negative errors of the channels, so it is at least the error of each channel that it counts, and it bounds every
 * field term the same way. The ratio of a residual to the estimate is printed for every run (the BIE-RATIO lines). Over the fixtures of this
 * file and of tests/test_fci_neo_4c.c, on Linux x86-64 and on macOS arm64, at two threads (the cubature gives the same rows on both), the
 * largest ratio is 4.4, the electron-nucleus field term of H2+ NEO-FCI, whose far-field error the estimate does not see; the energy
 * of H2+ closes to 2.2 times the estimate, HD+ to 1.4 (field term 2.9), and the other fixtures to 0.08 times it or less (CONVENTIONS.md,
 * Section 3). The factor is a little over twice the largest ratio. */
#define BIE_ESTIMATE_FACTOR 10.0
#define BIE_REFERENCE_FLOOR 1e-9
/* the budget of the tight scalar ray context below (basin.energy_tol), the documented error of the canonical rows that a row is compared with */
#define BIE_SCALAR_BUDGET 2e-5

static double closure_bound(const aim_mc_bie_report *p) { return BIE_ESTIMATE_FACTOR * p->sum_error_E + BIE_REFERENCE_FLOOR; }

static double basin_population_error(const bie_run *r)
{
    double e = 0.0;
    for (int32_t b = 0; b < r->rep.n_basins; ++b) e += r->basins[b].error_N;
    return e;
}

/* the common checks of a state that closes: every basin converged, the populations, the energy and every sector against its reference */
static void check_closure(const char *name, const bie_run *r, double n_total)
{
    const aim_mc_bie_report *p = &r->rep;
    CHECK(r->rc == AIM_OK && p->status == AIM_OK, "%s: aim_mc_integrate_bie rc=%d status=%d refusal=%s: %s", name, (int)r->rc,
          (int)p->status, p->refusal_code, aim_last_error_detail());
    if (r->rc != AIM_OK) return;
    CHECK(strcmp(p->partition, "punctured_maxwell_mc_field") == 0 && strcmp(p->kinetic_form, "gradient") == 0,
          "%s: the partition and the kinetic form are named", name);
    CHECK(p->n_unconverged_basins == 0, "%s: every basin converged", name);
    CHECK(isfinite(p->ref_E_total) && isfinite(p->closure_residual_E), "%s: the analytic references were evaluated", name);
    const double bound = closure_bound(p), est = fmax(p->sum_error_E, 1e-300);
    double worst_field = 0.0;
    for (int v = 0; v < 6; ++v)
        if (isfinite(p->closure_residual_V[v])) worst_field = fmax(worst_field, fabs(p->closure_residual_V[v]));
    const double pop_error = basin_population_error(r), pop_bound = BIE_ESTIMATE_FACTOR * pop_error + 1e-9;
    const double pop_residual = fabs(p->sum_N_species[0] - n_total);
    printf("BIE-RATIO %s: |residual| / estimate: energy %.3f, worst field term %.3f, kinetic %.3f, kinetic forms %.3f, population %.3f (limit %.1f; estimate %.2e hartree, %.2e electrons)\n",
           name, fabs(p->closure_residual_E) / est, worst_field / est, fabs(p->closure_residual_T) / est,
           p->max_abs_T_form_difference / est, pop_residual / fmax(pop_error, 1e-300), BIE_ESTIMATE_FACTOR, p->sum_error_E, pop_error);
    CHECK(fabs(p->closure_residual_E) <= bound,
          "%s: sum of the basin energies minus the analytic energy %+.3e exceeds %.1f times the estimate %.1e", name,
          p->closure_residual_E, BIE_ESTIMATE_FACTOR, p->sum_error_E);
    for (int v = 0; v < 6; ++v)
        CHECK(!isfinite(p->closure_residual_V[v]) || fabs(p->closure_residual_V[v]) <= bound,
              "%s: field term %d: sum minus reference %+.3e exceeds %.1f times the estimate %.1e", name, v, p->closure_residual_V[v],
              BIE_ESTIMATE_FACTOR, p->sum_error_E);
    CHECK(fabs(p->closure_residual_T) <= bound, "%s: kinetic energy: sum minus reference %+.3e exceeds %.1f times the estimate %.1e", name,
          p->closure_residual_T, BIE_ESTIMATE_FACTOR, p->sum_error_E);
    CHECK(pop_residual <= pop_bound, "%s: electron population sums to %.9f, not %.9f (estimate %.1e)", name, p->sum_N_species[0], n_total,
          pop_error);
    /* the kinetic sum rule on every basin: sum over the species of (G_s - K_s) is a quarter of the flux of the selector field */
    CHECK(p->max_abs_T_form_difference <= bound, "%s: the two kinetic forms differ by %.2e on a basin (%.1f times the estimate %.1e)", name,
          p->max_abs_T_form_difference, BIE_ESTIMATE_FACTOR, p->sum_error_E);
}

/* ------------------------------------------------------------------------------------------------------------------ */

static int case_product_ll(aim_ctx *ctx)
{
    char path[1024];
    fixture_path(path, sizeof(path), "neo_h2_ll.wfx");
    int32_t rc = AIM_OK;
    aim_mc_state *mc = aim_mc_state_load_file(path, &rc);
    CHECK(mc != NULL && rc == AIM_OK, "load neo_h2_ll.wfx (rc=%d): %s", (int)rc, aim_last_error_detail());
    if (!mc) return 1;
    bie_run r;
    aim_mc_bie_options opt;
    aim_mc_bie_options_default(&opt);
    opt.energy_tolerance = 1e-2;
    opt.population_tolerance = 1e-3;
    opt.host_energy_ha = -1.012692974130; /* the E(total) of the DIRAC NEO-HF Levy-Leblond run, from the title of the file */
    opt.has_host_energy = 1;
    run_bie(ctx, mc, &opt, &r);
    print_run("neo_h2_ll (NEO-HF, Gamma_MC)", &r);
    check_closure("neo_h2_ll", &r, 2.0);
    CHECK(r.rep.product_declared == 1 && strcmp(r.rep.field_label, "gamma_mc") == 0, "the file declares a Hartree product and the field is gamma_mc");
    CHECK(isfinite(r.rep.host_residual_ref) && fabs(r.rep.host_residual_ref) < 1e-9,
          "the analytic energy of the state is the energy DIRAC reports (%.3e)", r.rep.host_residual_ref);
    aim_mc_state_destroy(mc);
    return g_fail;
}

/* ------------------------------------------------------------------------------------------------------------------ */

/* HeH+ as one component: a closed-shell determinant, classical nuclei. The multicomponent route with no quantum species is the
 * canonical scalar ray route: the same basins and the same rows, basin by basin. */
static const double k_heh_z[2] = {2.0, 1.0};
static const double k_heh_xyz[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 1.46};
static const int32_t k_heh_sh_atom[3] = {0, 0, 1}, k_heh_sh_l[3] = {0, 0, 0}, k_heh_sh_n[3] = {1, 1, 1};
static const double k_heh_exps[3] = {3.2, 0.7, 1.0}, k_heh_cfs[3] = {1.0, 1.0, 1.0};

static aim_wfn *make_heh_plus(void)
{
    static const double occ[1] = {2.0};
    double raw[3] = {0.7, 0.1, 0.7};
    aim_wfn *w0 = aim_wfn_create_gto(2, k_heh_z, k_heh_xyz, 3, k_heh_sh_atom, k_heh_sh_l, k_heh_sh_n, k_heh_exps, k_heh_cfs, 0, 1, 1, occ, raw);
    if (!w0) return NULL;
    double S[9];
    if (aim_md_int1e(w0, S, NULL, NULL) != AIM_OK) {
        aim_wfn_destroy(w0);
        return NULL;
    }
    aim_wfn_destroy(w0);
    double n2 = 0.0;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) n2 += raw[i] * S[3 * i + j] * raw[j];
    for (int i = 0; i < 3; ++i) raw[i] /= sqrt(n2);
    aim_wfn *w = aim_wfn_create_gto(2, k_heh_z, k_heh_xyz, 3, k_heh_sh_atom, k_heh_sh_l, k_heh_sh_n, k_heh_exps, k_heh_cfs, 0, 1, 1, occ, raw);
    if (w && aim_wfn_set_rhf_exchange_cumulant(w) != AIM_OK) {
        aim_wfn_destroy(w);
        return NULL;
    }
    return w;
}

static int case_single_component(aim_ctx *ctx)
{
    aim_wfn *w = make_heh_plus();
    CHECK(w != NULL, "create the model HeH+ determinant");
    if (!w) return 1;
    int32_t rc = AIM_OK;
    aim_mc_state *mc = aim_mc_state_create("lab_pinned", AIM_MC_NORM_PARTICLE_COUNTING, &rc);
    CHECK(mc && rc == AIM_OK && aim_mc_state_attach_electrons_wfn(mc, w) == AIM_OK, "a state of one component: the electrons");
    if (!mc) return 1;
    bie_run r;
    aim_mc_bie_options opt;
    aim_mc_bie_options_default(&opt);
    opt.energy_tolerance = 1e-2;
    opt.population_tolerance = 1e-3;
    run_bie(ctx, mc, &opt, &r);
    print_run("HeH+ determinant, one component", &r);
    check_closure("HeH+", &r, 2.0);
    /* the canonical scalar ray route of the same wavefunction */
    aim_atom_result atoms[2];
    double summary[16];
    memset(atoms, 0, sizeof(atoms));
    aim_ctx *tight = tight_scalar_context();
    const int32_t src = tight ? aim_integrate_basins(tight, w, 1, atoms, NULL, summary) : AIM_ERR_NOMEM;
    CHECK(src == AIM_OK || src == AIM_ERR_CONVERGE, "the scalar ray route of HeH+ (rc=%d)", (int)src);
    if (src == AIM_OK || src == AIM_ERR_CONVERGE) {
        double worst = 0.0;
        for (int32_t b = 0; b < r.rep.n_basins; ++b) {
            const aim_mc_bie_basin *x = &r.basins[b];
            const int32_t atom = x->classical_origin;
            CHECK(atom >= 0 && atom < 2, "basin %d starts at a classical charge", (int)b);
            if (atom < 0 || atom > 1) continue;
            const double d = fabs(x->E_BIE - atoms[atom].E_BIE);
            printf("  scalar ray route atom %d: E_BIE=%.9f G=%.9f V_BIE=%.9f   multicomponent: E_BIE=%.9f T_G=%.9f V_BIE=%.9f  |diff|=%.2e (estimate %.1e)\n",
                   (int)atom, atoms[atom].E_BIE, atoms[atom].G, atoms[atom].V_BIE, x->E_BIE, x->T_G, x->V_BIE, d, x->error_E);
            worst = fmax(worst, d / (x->error_E + BIE_SCALAR_BUDGET));
        }
        printf("BIE-RATIO HeH+ rows against the scalar ray route: worst |diff| / (estimate + budget) %.3f (limit %.1f)\n", worst, BIE_ESTIMATE_FACTOR);
        CHECK(worst <= BIE_ESTIMATE_FACTOR, "the multicomponent route reproduces the canonical scalar row of every basin (worst %.3f of the estimate)", worst);
    }
    if (tight) aim_ctx_destroy(tight);
    aim_mc_state_destroy(mc);
    aim_wfn_destroy(w);
    return g_fail;
}

/* ------------------------------------------------------------------------------------------------------------------ */

static aim_fci_result neo_fci_state(aim_ctx *ctx, int isotopes, int32_t *rc)
{
    const double Z[2] = {1.0, 1.0};
    const double m_hd[2] = {AIM_M_PROTON_AU, AIM_M_DEUTERON_AU};
    const double m_hh[2] = {AIM_M_PROTON_AU, AIM_M_PROTON_AU};
    const double xyz[6] = {0.0, 0.0, -1.0, 0.0, 0.0, 1.0};
    aim_fci_config cfg;
    aim_fci_config_default(&cfg);
    cfg.basis_name = "sto-3g";
    cfg.neo_basis_name = "prot-sp";
    cfg.net_charge = 1;
    cfg.multiplicity = 2;
    cfg.n_roots = 1;
    cfg.clamped_bo = 1;
    cfg.enable_neo_fci = 1;
    cfg.enable_relativistic = AIM_FCI_REL_NONE;
    aim_fci_result res;
    memset(&res, 0, sizeof(res));
    *rc = aim_run_fci(ctx, 2, Z, isotopes ? m_hd : m_hh, xyz, &cfg, &res);
    return res;
}

static int case_neo_fci(aim_ctx *ctx)
{
    for (int iso = 1; iso >= 0; --iso) {
        int32_t rc = AIM_OK;
        aim_fci_result res = neo_fci_state(ctx, iso, &rc);
        CHECK(rc == AIM_OK && res.mc_state != NULL, "%s NEO-FCI (rc=%d)", iso ? "HD+" : "H2+", (int)rc);
        if (rc != AIM_OK || !res.mc_state) {
            aim_fci_result_free(&res);
            continue;
        }
        bie_run r;
        aim_mc_bie_options opt;
        aim_mc_bie_options_default(&opt);
        opt.energy_tolerance = 1e-2;
        opt.population_tolerance = 1e-3;
        opt.host_energy_ha = res.energies_ha[0];
        opt.has_host_energy = 1;
        run_bie(ctx, res.mc_state, &opt, &r);
        print_run(iso ? "HD+ NEO-FCI, both nuclei quantum" : "H2+ NEO-FCI, both nuclei quantum", &r);
        check_closure(iso ? "HD+" : "H2+", &r, 1.0);
        CHECK(r.rep.n_classical == 0 && r.rep.n_species == 3, "both nuclei are quantum: no classical charge, three components");
        CHECK(isfinite(r.rep.host_residual_ref) && fabs(r.rep.host_residual_ref) < 1e-8,
              "the analytic reference reproduces the FCI eigenvalue (%.3e)", r.rep.host_residual_ref);
        CHECK(isfinite(r.rep.host_residual_E) && fabs(r.rep.host_residual_E) <= closure_bound(&r.rep),
              "the sum of the basin energies reproduces the FCI eigenvalue (%.3e; estimate %.1e)", r.rep.host_residual_E, r.rep.sum_error_E);
        aim_fci_result_free(&res);
    }
    return g_fail;
}

/* ------------------------------------------------------------------------------------------------------------------ */

/* The clamped limit: the quantum proton of neo_h2_ll replaced by a very heavy one with a tight Gaussian density. The multicomponent
 * field then tends to the density of the electrons, and the rows to the rows of the electron field with the Gaussian classical charge
 * of the same shape (the scalar ray route of the same wavefunction, one nucleus a point and one a Gaussian of exponent zeta = 2 a). */
static int case_clamped(aim_ctx *ctx)
{
    char path[1024];
    fixture_path(path, sizeof(path), "neo_h2_ll.wfx");
    int32_t rc = AIM_OK;
    aim_wfn *w = aim_wfn_load_wfx(path, &rc);
    CHECK(w != NULL && rc == AIM_OK, "load the electrons of neo_h2_ll.wfx");
    if (!w) return 1;
    const double a = 40.0, mass = 1e10; /* the density has exponent 2a; a^2 / m = 1.6e-7: the maximum of the field stays that of the electrons */
    const double center[3] = {0.0, 0.0, 1.39839733317175874};
    const int32_t types[1] = {1};
    const double occ[1] = {1.0}, coeff[1] = {pow(2.0 * a / 3.14159265358979323846, 0.75)};
    aim_mc_state *mc = aim_mc_state_create("lab_pinned", AIM_MC_NORM_PARTICLE_COUNTING, &rc);
    CHECK(mc && rc == AIM_OK && aim_mc_state_attach_electrons_wfn(mc, w) == AIM_OK &&
              aim_mc_state_add_species_gto(mc, "X", mass, 1.0, 0.5, AIM_MC_FERMION, 1.0, 1, center, types, &a, 1, occ, coeff, NULL) == AIM_OK &&
              aim_mc_state_declare_hartree_product(mc, 1) == AIM_OK,
          "the state: the electrons of neo_h2_ll and a heavy tight species at the second nucleus");
    if (!mc) return 1;
    bie_run r;
    aim_mc_bie_options opt;
    aim_mc_bie_options_default(&opt);
    opt.energy_tolerance = 1e-2;
    opt.population_tolerance = 1e-3;
    run_bie(ctx, mc, &opt, &r);
    print_run("clamped limit: heavy tight species at H2", &r);
    check_closure("clamped", &r, 2.0);
    /* the electron field of the same wavefunction, the second nucleus a Gaussian charge of exponent 2 a */
    aim_wfn *ref = aim_wfn_load_wfx(path, &rc);
    CHECK(ref != NULL, "load the electrons again for the scalar route");
    if (ref) {
        double zeta[2] = {0.0, 2.0 * a};
        CHECK(aim_wfn_set_nuclear_gaussian_exponents(ref, zeta) == AIM_OK, "the second nucleus a Gaussian charge");
        aim_atom_result atoms[2];
        double summary[16];
        memset(atoms, 0, sizeof(atoms));
        aim_ctx *tight = tight_scalar_context();
        const int32_t src = tight ? aim_integrate_basins(tight, ref, 1, atoms, NULL, summary) : AIM_ERR_NOMEM;
        CHECK(src == AIM_OK || src == AIM_ERR_CONVERGE, "the scalar ray route with a Gaussian nucleus (rc=%d)", (int)src);
        if (src == AIM_OK || src == AIM_ERR_CONVERGE) {
            double worst = 0.0;
            for (int32_t b = 0; b < r.rep.n_basins; ++b) {
                const aim_mc_bie_basin *x = &r.basins[b];
                const int32_t atom = x->classical_origin >= 0 ? 0 : 1;
                const double d = fabs(x->E_BIE - atoms[atom].E_BIE);
                printf("  scalar ray route atom %d: E_BIE=%.9f   clamped species: E_BIE=%.9f  |diff|=%.2e (estimate %.1e)\n", (int)atom, atoms[atom].E_BIE,
                       x->E_BIE, d, x->error_E);
                worst = fmax(worst, d / (x->error_E + BIE_SCALAR_BUDGET));
            }
            printf("BIE-RATIO clamped rows against the scalar ray route: worst |diff| / (estimate + budget) %.3f (limit %.1f)\n", worst, BIE_ESTIMATE_FACTOR);
            CHECK(worst <= BIE_ESTIMATE_FACTOR, "the clamped limit reproduces the row of the electron field with the Gaussian charge (worst %.3f of the estimate)", worst);
        }
        if (tight) aim_ctx_destroy(tight);
        aim_wfn_destroy(ref);
    }
    aim_mc_state_destroy(mc);
    aim_wfn_destroy(w);
    return g_fail;
}

/* ------------------------------------------------------------------------------------------------------------------ */

/* One electron and three quantum protons in a correlated joint state, the general-species-count control. The joint state is
 * c0 |0,0,0,0> + c1 |1,1,1,1> over the orbitals of the four particles, so every pair tensor is diagonal and has a cumulant. */
static int case_synthetic(aim_ctx *ctx)
{
    const double c0sq = 0.82, c1sq = 0.18;
    const double site[3][3] = {{0.0, 0.0, -1.1}, {0.0, 0.0, 1.1}, {0.0, 1.9, 0.0}};
    const double masses[3] = {AIM_M_PROTON_AU, AIM_M_DEUTERON_AU, 5497.9 /* a third mass of the synthetic state, not a constant of the library */};
    const double z_nuc[3] = {1.0, 1.0, 1.0};
    double xyz[9];
    for (int s = 0; s < 3; ++s)
        for (int d = 0; d < 3; ++d) xyz[3 * s + d] = site[s][d];
    /* the electron: three s shells (one per nucleus), two orthonormal natural orbitals of fixed combinations */
    const int32_t sh_atom[3] = {0, 1, 2}, sh_l[3] = {0, 0, 0}, sh_n[3] = {1, 1, 1};
    const double exps[3] = {0.8, 0.8, 0.8}, cfs[3] = {1.0, 1.0, 1.0};
    const double occ_dummy[1] = {1.0};
    double v[2][3] = {{1.0, 1.0, 1.0}, {1.0, -1.0, 0.0}};
    aim_wfn *w0 = aim_wfn_create_gto(3, z_nuc, xyz, 3, sh_atom, sh_l, sh_n, exps, cfs, 0, 1, 1, occ_dummy, v[0]);
    CHECK(w0 != NULL, "the electron basis");
    if (!w0) return 1;
    double S[9];
    CHECK(aim_md_int1e(w0, S, NULL, NULL) == AIM_OK, "the overlap of the electron basis");
    aim_wfn_destroy(w0);
    /* Gram-Schmidt in the metric S */
    double no[2][3];
    double n1 = 0.0;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) n1 += v[0][i] * S[3 * i + j] * v[0][j];
    for (int i = 0; i < 3; ++i) no[0][i] = v[0][i] / sqrt(n1);
    double proj = 0.0;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) proj += no[0][i] * S[3 * i + j] * v[1][j];
    double u[3], n2 = 0.0;
    for (int i = 0; i < 3; ++i) u[i] = v[1][i] - proj * no[0][i];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) n2 += u[i] * S[3 * i + j] * u[j];
    for (int i = 0; i < 3; ++i) no[1][i] = u[i] / sqrt(n2);
    const double occ_e[2] = {c0sq, c1sq};
    aim_wfn *ew = aim_wfn_create_gto(3, z_nuc, xyz, 3, sh_atom, sh_l, sh_n, exps, cfs, 0, 1, 2, occ_e, &no[0][0]);
    CHECK(ew != NULL && aim_wfn_set_1e_exact_cumulant(ew) == AIM_OK, "the one-electron wavefunction with its exact cumulant");
    if (!ew) return 1;
    int32_t rc = AIM_OK;
    aim_mc_state *mc = aim_mc_state_create("lab_pinned", AIM_MC_NORM_PARTICLE_COUNTING, &rc);
    CHECK(mc && aim_mc_state_attach_electrons_wfn(mc, ew) == AIM_OK, "the electrons are attached");
    if (!mc) return 1;
    /* the species: s and p_z of exponent 6 at each site, orthonormal by symmetry */
    const double a = 6.0;
    const double Ns = pow(2.0 * a / 3.14159265358979323846, 0.75), Np = pow(128.0 * a * a * a * a * a / (3.14159265358979323846 * 3.14159265358979323846 * 3.14159265358979323846), 0.25);
    const char *names[3] = {"A", "B", "C"};
    for (int s = 0; s < 3; ++s) {
        double cxyz[6] = {site[s][0], site[s][1], site[s][2], site[s][0], site[s][1], site[s][2]};
        const int32_t t[2] = {1, 4};
        const double ex[2] = {a, a};
        const double occ[2] = {c0sq, c1sq};
        const double C[4] = {Ns, 0.0, 0.0, Np};
        CHECK(aim_mc_state_add_species_gto(mc, names[s], masses[s], 1.0, 0.5, AIM_MC_DISTINGUISHABLE, 1.0, 2, cxyz, t, ex, 2, occ, C, NULL) == AIM_OK,
              "species %s", names[s]);
    }
    /* the pair tensors of the joint state: Gamma[k,k,k,k] = c_k^2 (4 x 4 matrix with entries at 0 and 15) */
    double G[16] = {0.0};
    G[0] = c0sq;
    G[15] = c1sq;
    for (int s = 0; s < 3; ++s) CHECK(aim_mc_state_set_species_ea_2rdm(mc, s, 2, 2, G) == AIM_OK, "the electron-species tensor of %s", names[s]);
    for (int s = 0; s < 3; ++s)
        for (int t = s + 1; t < 3; ++t) CHECK(aim_mc_state_set_species_pair_2rdm(mc, s, t, 2, 2, G) == AIM_OK, "the species tensor of %s-%s", names[s], names[t]);
    bie_run r;
    aim_mc_bie_options opt;
    aim_mc_bie_options_default(&opt);
    opt.energy_tolerance = 1e-2;
    opt.population_tolerance = 1e-3;
    run_bie(ctx, mc, &opt, &r);
    print_run("synthetic: one electron, three quantum protons, GHZ-like joint state", &r);
    check_closure("synthetic", &r, 1.0);
    CHECK(r.rep.n_species == 4 && r.rep.n_classical == 0, "four components and no classical charge");
    aim_mc_state_destroy(mc);
    aim_wfn_destroy(ew);
    return g_fail;
}

/* ------------------------------------------------------------------------------------------------------------------ */

static void expect_refusal(const char *name, aim_ctx *ctx, const aim_mc_state *mc, const aim_mc_bie_options *opt, const char *code)
{
    bie_run r;
    run_bie(ctx, mc, opt, &r);
    CHECK(r.rc == AIM_ERR_UNSUPPORTED && r.rep.status == AIM_ERR_UNSUPPORTED && strcmp(r.rep.refusal_code, code) == 0,
          "%s: refused as %s (rc=%d, code '%s')", name, code, (int)r.rc, r.rep.refusal_code);
    CHECK(r.rep.n_basins == 0, "%s: nothing is computed after a refusal", name);
    printf("refusal %s -> %s: %s\n", name, r.rep.refusal_code, r.rep.refusal_reason);
}

/* Copy tests/data/<src_name> to <dst_path> replacing the first occurrence of <needle> with <replacement>. */
static int write_patched_fixture(const char *src_name, const char *dst_path, const char *needle, const char *replacement)
{
    char path[1024];
    fixture_path(path, sizeof(path), src_name);
    FILE *fi = fopen(path, "rb");
    if (!fi) return 0;
    if (fseek(fi, 0, SEEK_END) != 0) { fclose(fi); return 0; }
    const long sz = ftell(fi);
    if (sz <= 0 || fseek(fi, 0, SEEK_SET) != 0) { fclose(fi); return 0; }
    char *buf = (char *)malloc((size_t)sz + 1u);
    if (!buf) { fclose(fi); return 0; }
    const size_t nr = fread(buf, 1u, (size_t)sz, fi);
    fclose(fi);
    buf[nr] = '\0';
    const char *hit = strstr(buf, needle);
    if (!hit) { free(buf); return 0; }
    FILE *fo = fopen(dst_path, "wb");
    if (!fo) { free(buf); return 0; }
    const size_t pre = (size_t)(hit - buf);
    const int ok = (fwrite(buf, 1u, pre, fo) == pre) &&
                   (fwrite(replacement, 1u, strlen(replacement), fo) == strlen(replacement)) &&
                   (fwrite(hit + strlen(needle), 1u, nr - pre - strlen(needle), fo) == nr - pre - strlen(needle));
    fclose(fo);
    free(buf);
    return ok;
}

static int case_refusals(aim_ctx *ctx)
{
    aim_mc_bie_options opt;
    aim_mc_bie_options_default(&opt);
    char path[1024];
    int32_t rc = AIM_OK;
    /* a pair sector without a tensor and no declared product: the H-D sector of the two-species fixture */
    fixture_path(path, sizeof(path), "hdp_mc_species.wfx");
    aim_mc_state *hdp = aim_mc_state_load_file(path, &rc);
    CHECK(hdp != NULL, "load hdp_mc_species.wfx");
    if (hdp) {
        expect_refusal("hdp without the H-D tensor", ctx, hdp, &opt, "mc_bie_pair_sector_absent");
        aim_mc_state_destroy(hdp);
    }
    /* two identical particles in one species */
    fixture_path(path, sizeof(path), "neo_h2_ll.wfx");
    aim_mc_state *two = aim_mc_state_load_file(path, &rc);
    CHECK(two != NULL, "load neo_h2_ll.wfx");
    if (two) {
        const double ctr[3] = {0.0, 0.0, 1.4}, a = 4.0;
        const int32_t types[1] = {1};
        const double occ[1] = {2.0}, coeff[1] = {pow(2.0 * a / 3.14159265358979323846, 0.75)};
        CHECK(aim_mc_state_remove_species(two) == AIM_OK &&
                  aim_mc_state_add_species_gto(two, "H", AIM_M_PROTON_AU, 1.0, 0.5, AIM_MC_FERMION, 2.0, 1, ctr, types, &a, 1, occ, coeff, NULL) == AIM_OK,
              "two particles in one species");
        expect_refusal("two identical particles in one species", ctx, two, &opt, "mc_bie_same_species_pair_absent");
        aim_mc_state_destroy(two);
    }
    /* the electrons without any species are the state of one component: it must run, not be refused (checked by single_component);
     * a state with no electron wavefunction is refused */
    aim_mc_state *none = aim_mc_state_create("lab_pinned", AIM_MC_NORM_PARTICLE_COUNTING, &rc);
    if (none) {
        const double ctr[3] = {0.0, 0.0, 0.0}, a = 4.0;
        const int32_t types[1] = {1};
        const double occ[1] = {1.0}, coeff[1] = {pow(2.0 * a / 3.14159265358979323846, 0.75)};
        CHECK(aim_mc_state_add_species_gto(none, "H", AIM_M_PROTON_AU, 1.0, 0.5, AIM_MC_FERMION, 1.0, 1, ctr, types, &a, 1, occ, coeff, NULL) == AIM_OK, "a species alone");
        expect_refusal("species without electrons", ctx, none, &opt, "mc_bie_electron_slot_absent");
        aim_mc_state_destroy(none);
    }
    /* the two-component picture: the X2C state of the DIRAC-NEO driver */
    fixture_path(path, sizeof(path), "neo_h2_x2c.wfx");
    aim_mc_state *x2c = aim_mc_state_load_file(path, &rc);
    CHECK(x2c != NULL, "load neo_h2_x2c.wfx");
    if (x2c) {
        expect_refusal("X2C electrons", ctx, x2c, &opt, "mc_bie_refused_two_component_picture");
        aim_mc_state_destroy(x2c);
    }
    /* the declarations the caller makes: an operator for nonrelativistic electrons, a net charge that the charges do not add up to, a table of
     * one basin for two */
    fixture_path(path, sizeof(path), "neo_h2_ll.wfx");
    aim_mc_state *ll = aim_mc_state_load_file(path, &rc);
    CHECK(ll != NULL, "load neo_h2_ll.wfx for the declarations");
    if (ll) {
        aim_mc_bie_options o2 = opt;
        o2.operator_declaration = AIM_4C_BIE_COULOMB;
        expect_refusal("an operator declared for nonrelativistic electrons", ctx, ll, &o2, "mc_bie_operator_declaration_inapplicable");
        o2 = opt;
        o2.has_net_charge = 1;
        o2.net_charge = 3.0;
        expect_refusal("a net charge the charges do not add up to", ctx, ll, &o2, "mc_bie_classical_assignment_ambiguous");
        o2 = opt;
        o2.skip_reference = 1;
        aim_mc_bie_basin one[1];
        aim_mc_bie_report rp;
        const int32_t brc = aim_mc_integrate_bie(ctx, ll, &o2, 1, one, &rp);
        CHECK(brc == AIM_ERR_UNSUPPORTED && strcmp(rp.refusal_code, "mc_bie_basin_count") == 0, "a table of one basin for two attractors: rc=%d code '%s'", (int)brc,
              rp.refusal_code);
        aim_mc_state_destroy(ll);
    }
    /* a four-component state of two electrons: the label of the file is not its operator, so it is refused until declared; an operator that is not
     * one of the three is an argument error, not a refusal */
    fixture_path(path, sizeof(path), "neo_h2_4c.wfx");
    aim_mc_state *dc = aim_mc_state_load_file(path, &rc);
    CHECK(dc != NULL, "load neo_h2_4c.wfx for the declarations");
    if (dc) {
        expect_refusal("a four-component state without a declared operator", ctx, dc, &opt, "mc_bie_native_operator_absent");
        aim_mc_bie_options o2 = opt;
        o2.operator_declaration = 7u;
        bie_run r;
        run_bie(ctx, dc, &o2, &r);
        CHECK(r.rc == AIM_ERR_ARG, "an operator that is none of DC, DCG and DCB is an argument error (rc=%d)", (int)r.rc);
        aim_mc_state_destroy(dc);
    }
    /* a static electric field on the electrons: neither the rows nor the references would hold its term, and the sum would look closed */
    {
        aim_wfn *hw = make_heh_plus();
        CHECK(hw != NULL, "the HeH+ determinant for the field");
        if (hw) {
            aim_em_field_spec em;
            memset(&em, 0, sizeof(em));
            em.efield[2] = 0.01;
            CHECK(aim_wfn_set_em_field(hw, &em) == AIM_OK, "a static electric field on the wavefunction");
            aim_mc_state *hs = aim_mc_state_create("lab_pinned", AIM_MC_NORM_PARTICLE_COUNTING, &rc);
            CHECK(hs && aim_mc_state_attach_electrons_wfn(hs, hw) == AIM_OK, "the electrons are attached");
            if (hs) {
                expect_refusal("a static electric field", ctx, hs, &opt, "mc_bie_refused_external_field");
                aim_mc_state_destroy(hs);
            }
            aim_wfn_destroy(hw);
        }
    }
    /* a Kohn-Sham multicomponent state */
    fixture_path(path, sizeof(path), "ks_neo_rb3lyp_h2o_sto3g.wfx");
    aim_mc_state *ks = aim_mc_state_load_file(path, &rc);
    if (ks) {
        expect_refusal("Kohn-Sham NEO", ctx, ks, &opt, "mc_bie_refused_ks_multicomponent");
        aim_mc_state_destroy(ks);
    } else {
        aim_test_skip("the Kohn-Sham NEO fixture does not load as a multicomponent state");
    }
    /* the relativistic NEO-FCI at the nonrelativistic limit: the Dirac-Coulomb-Gaunt state whose small components are zero holds no spinors
     * of its particles, so that the Dirac route of the basin interaction energies (c_fci_neo_4c_bie_*) has nothing to partition */
    {
        int32_t frc = AIM_OK;
        const double Z[2] = {1.0, 1.0}, m[2] = {AIM_M_PROTON_AU, AIM_M_DEUTERON_AU};
        const double xyz[6] = {0.0, 0.0, -1.0, 0.0, 0.0, 1.0};
        aim_fci_config cfg;
        aim_fci_config_default(&cfg);
        cfg.basis_name = "sto-3g";
        cfg.neo_basis_name = "nakai-3-s";
        cfg.net_charge = 1;
        cfg.multiplicity = 2;
        cfg.n_roots = 1;
        cfg.clamped_bo = 1;
        cfg.enable_neo_fci = 1;
        cfg.enable_relativistic = AIM_FCI_REL_DIRAC_COULOMB_GAUNT;
        cfg.finite_nucleus = 0;
        cfg.c_au = 1e9;
        aim_fci_result res;
        memset(&res, 0, sizeof(res));
        frc = aim_run_fci(ctx, 2, Z, m, xyz, &cfg, &res);
        CHECK(frc == AIM_OK && res.mc_state != NULL, "the relativistic NEO-FCI state at the nonrelativistic limit");
        if (frc == AIM_OK && res.mc_state) expect_refusal("Dirac state without small components", ctx, res.mc_state, &opt, "mc_bie_refused_dirac_species");
        aim_fci_result_free(&res);
    }
    /* the electrons as the J0 marginal of a model without its spinors, declared by the caller on a scalar wavefunction: not a
     * density of the operator the host solved */
    {
        const double Z[2] = {1.0, 1.0}, m[2] = {AIM_M_PROTON_AU, AIM_M_DEUTERON_AU};
        const double xyz[6] = {0.0, 0.0, -1.0, 0.0, 0.0, 1.0};
        aim_fci_config cfg;
        aim_fci_config_default(&cfg);
        cfg.basis_name = "sto-3g";
        cfg.neo_basis_name = "nakai-3-s";
        cfg.net_charge = 1;
        cfg.multiplicity = 2;
        cfg.n_roots = 1;
        cfg.clamped_bo = 1;
        cfg.enable_neo_fci = 1;
        aim_fci_result res;
        memset(&res, 0, sizeof(res));
        const int32_t frc = aim_run_fci(ctx, 2, Z, m, xyz, &cfg, &res);
        CHECK(frc == AIM_OK && res.mc_state != NULL, "the nonrelativistic NEO-FCI state");
        if (frc == AIM_OK && res.mc_state) {
            CHECK(aim_mc_state_set_electron_field(res.mc_state, AIM_MC_ELECTRON_FIELD_J0) == AIM_OK, "declare the J0 picture of the scalar electrons");
            expect_refusal("J0 declared on scalar electrons", ctx, res.mc_state, &opt, "mc_bie_refused_electron_callback_density");
        }
        aim_fci_result_free(&res);
    }
    /* Stream 4 checks: muon classical replacement, compressed bond non-refusal, displaced unmatched species with undeclared net charge,
     * NaN net_charge when undeclared, noninteger particle count, nonfinite host_energy_ha, supercritical point nucleus, scalar DKH2. */
    {
        fixture_path(path, sizeof(path), "neo_h2_ll.wfx");
        aim_wfn *ew = aim_wfn_load_wfx(path, &rc);
        CHECK(ew != NULL && rc == AIM_OK, "load neo_h2_ll.wfx electrons for Stream 4 checks");
        if (ew) {
            const double a = 4.0, ctr_on[3] = {0.0, 0.0, 1.39839733317175874}, ctr_off[3] = {0.0, 0.0, 1.50};
            const int32_t types[1] = {1};
            const double occ1[1] = {1.0}, coeff[1] = {pow(2.0 * a / 3.14159265358979323846, 0.75)};
            /* 1. Positive muon replaces matching classical centre; undeclared net_charge reports NaN. */
            aim_mc_state *mu = aim_mc_state_create("lab_pinned", AIM_MC_NORM_PARTICLE_COUNTING, &rc);
            if (mu && aim_mc_state_attach_electrons_wfn(mu, ew) == AIM_OK &&
                aim_mc_state_add_species_gto(mu, "mu+", AIM_M_MUON_AU, 1.0, 0.5, AIM_MC_FERMION, 1.0, 1, ctr_on, types, &a, 1, occ1, coeff, NULL) == AIM_OK &&
                aim_mc_state_declare_hartree_product(mu, 1) == AIM_OK) {
                aim_mc_bie_options ro = opt;
                ro.references_only = 1;
                bie_run r;
                run_bie(ctx, mu, &ro, &r);
                CHECK(r.rc == AIM_OK && r.rep.n_classical == 1 && isnan(r.rep.net_charge),
                      "muon replaces classical proton (rc=%d, n_classical=%d, net_charge=%g, code='%s')",
                      (int)r.rc, (int)r.rep.n_classical, r.rep.net_charge, r.rep.refusal_code);
            } else {
                CHECK(0, "build muon Stream 4 fixture");
            }
            if (mu) aim_mc_state_destroy(mu);
            /* 2. Displaced heavy positive species with no declared net charge is refused as ambiguous. */
            aim_mc_state *disp = aim_mc_state_create("lab_pinned", AIM_MC_NORM_PARTICLE_COUNTING, &rc);
            if (disp && aim_mc_state_attach_electrons_wfn(disp, ew) == AIM_OK &&
                aim_mc_state_add_species_gto(disp, "H", AIM_M_PROTON_AU, 1.0, 0.5, AIM_MC_FERMION, 1.0, 1, ctr_off, types, &a, 1, occ1, coeff, NULL) == AIM_OK &&
                aim_mc_state_declare_hartree_product(disp, 1) == AIM_OK) {
                aim_mc_bie_options ro = opt;
                ro.references_only = 1;
                expect_refusal("displaced positive species without net charge", ctx, disp, &ro, "mc_bie_classical_assignment_ambiguous");
            } else {
                CHECK(0, "build displaced species fixture");
            }
            if (disp) aim_mc_state_destroy(disp);
            /* 3. Fractional particle count (< 1) gets mc_bie_noninteger_particle_count. */
            aim_mc_state *frac = aim_mc_state_create("lab_pinned", AIM_MC_NORM_PARTICLE_COUNTING, &rc);
            const double occ_half[1] = {0.5};
            if (frac && aim_mc_state_attach_electrons_wfn(frac, ew) == AIM_OK &&
                aim_mc_state_add_species_gto(frac, "H", AIM_M_PROTON_AU, 1.0, 0.5, AIM_MC_FERMION, 0.5, 1, ctr_on, types, &a, 1, occ_half, coeff, NULL) == AIM_OK &&
                aim_mc_state_declare_hartree_product(frac, 1) == AIM_OK) {
                expect_refusal("fractional particle count", ctx, frac, &opt, "mc_bie_noninteger_particle_count");
            } else {
                CHECK(0, "build fractional particle fixture");
            }
            if (frac) aim_mc_state_destroy(frac);
            /* 4. Nonfinite host_energy_ha returns AIM_ERR_ARG. */
            aim_mc_state *nan_h = aim_mc_state_create("lab_pinned", AIM_MC_NORM_PARTICLE_COUNTING, &rc);
            if (nan_h && aim_mc_state_attach_electrons_wfn(nan_h, ew) == AIM_OK) {
                aim_mc_bie_options ro = opt;
                ro.references_only = 1;
                ro.has_host_energy = 1;
                ro.host_energy_ha = NAN;
                bie_run r;
                run_bie(ctx, nan_h, &ro, &r);
                CHECK(r.rc == AIM_ERR_ARG && r.rep.status == AIM_ERR_ARG,
                      "nonfinite host_energy_ha returns AIM_ERR_ARG (rc=%d)", (int)r.rc);
            } else {
                CHECK(0, "build nan host energy fixture");
            }
            if (nan_h) aim_mc_state_destroy(nan_h);
            aim_wfn_destroy(ew);
        }
        /* 5. Compressed internuclear bond (R = 0.45 bohr) is not falsely refused as ambiguous. */
        {
            const double z2[2] = {1.0, 1.0}, xyz2[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.45};
            const int32_t sa[2] = {0, 1}, sl[2] = {0, 0}, sn[2] = {1, 1};
            const double ex[2] = {1.2, 1.2}, cf[2] = {1.0, 1.0}, occ2[1] = {2.0};
            double raw[2] = {1.0, 1.0};
            aim_wfn *w0 = aim_wfn_create_gto(2, z2, xyz2, 2, sa, sl, sn, ex, cf, 0, 1, 1, occ2, raw);
            double S4[4] = {0.0};
            if (w0 && aim_md_int1e(w0, S4, NULL, NULL) == AIM_OK) {
                aim_wfn_destroy(w0);
                const double nrm = sqrt(S4[0] + S4[1] + S4[2] + S4[3]);
                raw[0] /= nrm;
                raw[1] /= nrm;
                aim_wfn *wc = aim_wfn_create_gto(2, z2, xyz2, 2, sa, sl, sn, ex, cf, 0, 1, 1, occ2, raw);
                if (wc && aim_wfn_set_rhf_exchange_cumulant(wc) == AIM_OK) {
                    const double a = 6.0, c1[3] = {0.0, 0.0, 0.45};
                    const int32_t t1[1] = {1};
                    const double o1[1] = {1.0}, co1[1] = {pow(2.0 * a / 3.14159265358979323846, 0.75)};
                    aim_mc_state *cm = aim_mc_state_create("lab_pinned", AIM_MC_NORM_PARTICLE_COUNTING, &rc);
                    if (cm && aim_mc_state_attach_electrons_wfn(cm, wc) == AIM_OK &&
                        aim_mc_state_add_species_gto(cm, "H", AIM_M_PROTON_AU, 1.0, 0.5, AIM_MC_FERMION, 1.0, 1, c1, t1, &a, 1, o1, co1, NULL) == AIM_OK &&
                        aim_mc_state_declare_hartree_product(cm, 1) == AIM_OK) {
                        aim_mc_bie_options ro = opt;
                        ro.references_only = 1;
                        ro.has_net_charge = 1;
                        ro.net_charge = 0.0;
                        bie_run r;
                        run_bie(ctx, cm, &ro, &r);
                        CHECK(r.rc == AIM_OK && r.rep.n_classical == 1,
                              "compressed R=0.45 bohr bond accepted (rc=%d, n_classical=%d, code='%s')",
                              (int)r.rc, (int)r.rep.n_classical, r.rep.refusal_code);
                    } else {
                        CHECK(0, "build compressed-bond fixture");
                    }
                    if (cm) aim_mc_state_destroy(cm);
                }
                if (wc) aim_wfn_destroy(wc);
            } else {
                if (w0) aim_wfn_destroy(w0);
                CHECK(0, "create compressed-bond baseline wfn");
            }
        }
        /* 6. Supercritical point nucleus (c = 1.1 so Z = 1 >= sqrt(3)/2 * c) is refused under references_only. */
        {
            const char *tmp_sc = "tmp_mc_bie_supercrit.wfx";
            if (write_patched_fixture("neo_h2_4c.wfx", tmp_sc,
                                      "4C-DC   1.370359991770000E+02", "4C-DC   1.100000000000000E+00")) {
                aim_mc_state *sc = aim_mc_state_load_file(tmp_sc, &rc);
                (void)remove(tmp_sc);
                CHECK(sc != NULL && rc == AIM_OK, "load supercritical point-nucleus test copy");
                if (sc) {
                    aim_mc_bie_options ro = opt;
                    ro.operator_declaration = AIM_4C_BIE_COULOMB;
                    ro.references_only = 1;
                    expect_refusal("supercritical point nucleus Z >= (sqrt(3)/2) c", ctx, sc, &ro, "mc_bie_supercritical_point_nucleus");
                    aim_mc_state_destroy(sc);
                }
            } else {
                (void)remove(tmp_sc);
                CHECK(0, "write supercritical point-nucleus test copy");
            }
        }
        /* 7. Scalar wavefunction carrying <Relativistic Hamiltonian> DKH2 is refused by name. */
        {
            const char *tmp_dkh = "tmp_mc_bie_dkh2.wfx";
            if (write_patched_fixture("neo_h2_ll.wfx", tmp_dkh,
                                      "<Model>\n NEO-HF LEVY-LEBLOND\n</Model>",
                                      "<Model>\n NEO-HF DKH2\n</Model>\n<Relativistic Hamiltonian>\n DKH2\n</Relativistic Hamiltonian>")) {
                aim_mc_state *dk = aim_mc_state_load_file(tmp_dkh, &rc);
                (void)remove(tmp_dkh);
                if (dk) {
                    aim_mc_bie_options ro = opt;
                    ro.references_only = 1;
                    expect_refusal("scalar DKH2 Hamiltonian", ctx, dk, &ro, "mc_bie_refused_two_component_picture");
                    aim_mc_state_destroy(dk);
                } else {
                    aim_test_skip("loader rejected synthetic scalar DKH2 WFX copy before BIE check");
                }
            } else {
                (void)remove(tmp_dkh);
                CHECK(0, "write scalar DKH2 test copy");
            }
        }
    }
    return g_fail;
}

/* ------------------------------------------------------------------------------------------------------------------ */

/* Gamma_MC^rel: Dirac-Coulomb electrons (the DIRAC-NEO driver) with one quantum proton and one classical nucleus. The export carries no
 * operator record (NEO jobs skip the property module), so the BIE is refused until the caller declares the operator, and then it
 * must reproduce the host's total. With the Levy-Leblond state of the same case the totals differ by the relativistic shift. */
static int case_four_component(aim_ctx *ctx)
{
    char path[1024];
    int32_t rc = AIM_OK;
    fixture_path(path, sizeof(path), "neo_h2_4c.wfx");
    aim_mc_state *mc = aim_mc_state_load_file(path, &rc);
    CHECK(mc != NULL && rc == AIM_OK, "load neo_h2_4c.wfx (rc=%d): %s", (int)rc, aim_last_error_detail());
    if (!mc) return 1;
    aim_mc_bie_options opt;
    aim_mc_bie_options_default(&opt);
    expect_refusal("DIRAC-NEO 4C-DC without the operator record", ctx, mc, &opt, "mc_bie_native_operator_absent");
    /* a wrong declaration is refused by the host total: the DCB operator is not the one DIRAC solved */
    {
        aim_mc_bie_options wrong = opt;
        wrong.operator_declaration = AIM_4C_BIE_BREIT;
        wrong.host_energy_ha = -1.012707775520;
        wrong.has_host_energy = 1;
        wrong.energy_tolerance = 1e-1;
        wrong.population_tolerance = 1e-2;
        bie_run r;
        run_bie(ctx, mc, &wrong, &r);
        printf("declared DCB against the DC total of the host: rc=%d code=%s\n", (int)r.rc, r.rep.refusal_code);
        CHECK(r.rc == AIM_ERR_UNSUPPORTED && strcmp(r.rep.refusal_code, "mc_bie_operator_not_reproduced") == 0,
              "a declared operator that does not reproduce the host total is refused (code '%s')", r.rep.refusal_code);
    }
    /* the declared Dirac-Coulomb operator, with the host's total (the E(total) of the title of the file) */
    opt.operator_declaration = AIM_4C_BIE_COULOMB;
    opt.host_energy_ha = -1.012707775520;
    opt.has_host_energy = 1;
    opt.energy_tolerance = 3e-2;
    opt.population_tolerance = 3e-3;
    bie_run r;
    run_bie(ctx, mc, &opt, &r);
    print_run("neo_h2_4c (NEO-HF, Dirac-Coulomb electrons, Gamma_MC^rel)", &r);
    check_closure("neo_h2_4c", &r, 2.0);
    CHECK(strcmp(r.rep.field_label, "gamma_mc_rel") == 0 && strcmp(r.rep.operator_name, "DC") == 0 &&
              strcmp(r.rep.operator_provenance, "declared_by_caller") == 0,
          "the field is gamma_mc_rel and the operator is the declared DC (%s, %s)", r.rep.operator_name, r.rep.operator_provenance);
    CHECK(isfinite(r.rep.host_residual_ref) && fabs(r.rep.host_residual_ref) < 1e-6,
          "the analytic Dirac-Coulomb energy of the state is the energy DIRAC reports (%.3e)", r.rep.host_residual_ref);
    aim_mc_state_destroy(mc);
    return g_fail;
}

/* The same state at c = 16 and c = 8 (DIRAC-NEO exports of the same H2): the rows move with the speed of light, and the declared
 * Dirac-Coulomb operator reproduces the host's total of each export. */
static int case_four_component_speed(aim_ctx *ctx)
{
    static const struct { const char *file; double host; } k_states[2] = {
        {"neo_h2_4c_c16.wfx", -1.013776557733},
        {"neo_h2_4c_c8.wfx", -1.017001150554}
    };
    for (int i = 0; i < 2; ++i) {
        char path[1024];
        int32_t rc = AIM_OK;
        fixture_path(path, sizeof(path), k_states[i].file);
        aim_mc_state *mc = aim_mc_state_load_file(path, &rc);
        CHECK(mc != NULL && rc == AIM_OK, "load %s (rc=%d): %s", k_states[i].file, (int)rc, aim_last_error_detail());
        if (!mc) continue;
        aim_mc_bie_options opt;
        aim_mc_bie_options_default(&opt);
        opt.operator_declaration = AIM_4C_BIE_COULOMB;
        opt.host_energy_ha = k_states[i].host;
        opt.has_host_energy = 1;
        opt.energy_tolerance = 3e-2;
        opt.population_tolerance = 3e-3;
        bie_run r;
        run_bie(ctx, mc, &opt, &r);
        print_run(k_states[i].file, &r);
        check_closure(k_states[i].file, &r, 2.0);
        CHECK(isfinite(r.rep.host_residual_ref) && fabs(r.rep.host_residual_ref) < 1e-6,
              "%s: the analytic Dirac-Coulomb energy of the state is the energy DIRAC reports (%.3e)", k_states[i].file, r.rep.host_residual_ref);
        aim_mc_state_destroy(mc);
    }
    return g_fail;
}


/* ------------------------------------------------------------------------------------------------------------------ */

/* The analytic references of a four-component state with the Gaunt and Breit channels: the DCB water of ChronusQ (a state of electrons
 * only, ten of them), with the host's total from its record. The references come first, so that a declaration the host's total refutes
 * is refused before anything is integrated, and the integration of this state is not asked for (references_only). */
static int case_references_dcb(aim_ctx *ctx)
{
    char path[1024];
    int32_t rc = AIM_OK;
    fixture_path(path, sizeof(path), "h2o_4c_dcb_sto3g.wfx");
    aim_wfx_4c_density *d4 = aim_wfx_4c_density_load_project_state(path, &rc);
    CHECK(d4 != NULL && rc == AIM_OK, "load h2o_4c_dcb_sto3g.wfx (rc=%d): %s", (int)rc, aim_last_error_detail());
    if (!d4) return 1;
    aim_mc_state *mc = aim_mc_state_create("lab_pinned", AIM_MC_NORM_PARTICLE_COUNTING, &rc);
    CHECK(mc && rc == AIM_OK && aim_mc_state_attach_electrons_4c(mc, d4) == AIM_OK, "a state of the four-component electrons alone");
    if (!mc) {
        aim_wfx_4c_density_destroy(d4);
        return 1;
    }
    const double host = -7.49980374439819144e+01; /* STATE_ENERGY_HARTREE of the file's operator metadata */
    aim_mc_bie_options opt;
    aim_mc_bie_options_default(&opt);
    expect_refusal("ten four-component electrons without a declaration", ctx, mc, &opt, "mc_bie_native_operator_absent");
    opt.host_energy_ha = host;
    opt.has_host_energy = 1;
    opt.operator_declaration = AIM_4C_BIE_COULOMB;
    expect_refusal("Dirac-Coulomb declared against a Dirac-Coulomb-Breit total", ctx, mc, &opt, "mc_bie_operator_not_reproduced");
    opt.operator_declaration = AIM_4C_BIE_BREIT;
    opt.references_only = 1;
    bie_run r;
    run_bie(ctx, mc, &opt, &r);
    printf("DCB declared, references only: rc=%d status=%d code '%s' reference %.12f host %.12f difference %+.3e\n", (int)r.rc, (int)r.rep.status,
           r.rep.refusal_code, r.rep.ref_E_total, host, r.rep.host_residual_ref);
    printf("  T %.9f V_ec %.9f V_ee %.9f V_cc %.9f\n", r.rep.ref_T_species[0], r.rep.ref_V_ec, r.rep.ref_V_ee, r.rep.ref_V_cc);
    CHECK(r.rc == AIM_OK && r.rep.n_basins == 0 && r.rep.refusal_code[0] == '\0' && isfinite(r.rep.ref_E_total),
          "the declared Dirac-Coulomb-Breit operator is not refused and nothing is integrated (rc=%d, code '%s')", (int)r.rc, r.rep.refusal_code);
    CHECK(isfinite(r.rep.host_residual_ref) && fabs(r.rep.host_residual_ref) < 1e-6,
          "the analytic Dirac-Coulomb-Breit energy of the state is the host's total (%.3e)", r.rep.host_residual_ref);
    CHECK(strcmp(r.rep.operator_name, "DCB") == 0 && strcmp(r.rep.operator_provenance, "declared_by_caller") == 0, "the operator is the declared DCB (%s, %s)",
          r.rep.operator_name, r.rep.operator_provenance);
    aim_mc_state_destroy(mc);
    aim_wfx_4c_density_destroy(d4);
    return g_fail;
}

/* Two or more identical quantum particles of one species. (1) Two positrons in the orbital of the two electrons of the HeH+ model:
 * their pair density is the electrons', so V_ss is the V_ee of the electron route, basin by basin. (2) Two positrons in one s
 * Gaussian of exponent a: V_ss = 2 sqrt(a / pi). (3) Correlated pairs over two orbitals, a singlet (c0^2 |00> - c1^2 |11>) and a
 * triplet, and a species of three bosons, against the integral references. */
static int case_identical(aim_ctx *ctx)
{
    const double pi = 3.14159265358979323846;
    aim_mc_bie_options opt;
    aim_mc_bie_options_default(&opt);
    opt.energy_tolerance = 1e-2;
    opt.population_tolerance = 1e-3;
    opt.declare_hartree_product = 1; /* the electron-species pairs; never the identical particles */
    aim_wfn *w = make_heh_plus();
    CHECK(w != NULL, "the electrons");
    if (!w) return 1;
    int32_t rc = AIM_OK;
    /* the orbital of make_heh_plus on primitives, with its overlaps in closed form */
    double cp[3];
    {
        double raw[3] = {0.7, 0.1, 0.7}, n2 = 0.0;
        const double *z = k_heh_xyz;
        double N[3];
        for (int i = 0; i < 3; ++i) N[i] = pow(2.0 * k_heh_exps[i] / pi, 0.75);
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                const double p = k_heh_exps[i] + k_heh_exps[j], dz = z[3 * k_heh_sh_atom[i] + 2] - z[3 * k_heh_sh_atom[j] + 2];
                n2 += raw[i] * raw[j] * N[i] * N[j] * pow(pi / p, 1.5) * exp(-k_heh_exps[i] * k_heh_exps[j] / p * dz * dz);
            }
        for (int i = 0; i < 3; ++i) cp[i] = raw[i] * N[i] / sqrt(n2);
    }
    double cxyz[9];
    for (int i = 0; i < 3; ++i)
        for (int d = 0; d < 3; ++d) cxyz[3 * i + d] = k_heh_xyz[3 * k_heh_sh_atom[i] + d];
    const int32_t s3[3] = {1, 1, 1};
    const double occ2[1] = {2.0}, two[1] = {2.0};
    {
        aim_mc_state *mc = aim_mc_state_create("lab_pinned", AIM_MC_NORM_PARTICLE_COUNTING, &rc);
        CHECK(mc && aim_mc_state_attach_electrons_wfn(mc, w) == AIM_OK &&
                  aim_mc_state_add_species_gto(mc, "e+", 1.0, 1.0, 0.5, AIM_MC_FERMION, 2.0, 3, cxyz, s3, k_heh_exps, 1, occ2, cp, NULL) == AIM_OK,
              "two positrons in the orbital of the electrons");
        const double bad[1] = {1.0};
        CHECK(aim_mc_state_set_species_pair_2rdm(mc, 0, 0, 1, 1, bad) == AIM_ERR_UNSUPPORTED, "a pair tensor of the wrong trace is refused");
        expect_refusal("two positrons without their pair density", ctx, mc, &opt, "mc_bie_same_species_pair_absent");
        CHECK(aim_mc_state_set_species_pair_2rdm(mc, 0, 0, 1, 1, two) == AIM_OK, "the pair density of the two positrons");
        bie_run r;
        run_bie(ctx, mc, &opt, &r);
        print_run("two electrons and two positrons in one orbital", &r);
        check_closure("mirror", &r, 2.0);
        CHECK(fabs(r.rep.ref_V_ss - r.rep.ref_V_ee) < 1e-10, "V_ss of the positrons is V_ee of the electrons in the references (%.3e)", r.rep.ref_V_ss - r.rep.ref_V_ee);
        for (int32_t b = 0; b < r.rep.n_basins; ++b)
            CHECK(fabs(r.basins[b].V_ss - r.basins[b].V_ee) < 1e-9, "basin %d: V_ss %.12f, V_ee %.12f", (int)b, r.basins[b].V_ss, r.basins[b].V_ee);
        aim_mc_state_destroy(mc);
    }
    for (int kind = 0; kind < 4; ++kind) {
        /* 0: a pair in one Gaussian; 1: a correlated singlet; 2: a triplet; 3: three bosons in one Gaussian */
        const double a = kind == 2 ? 0.15 : 0.9, c0sq = 0.82, c1sq = 0.18, N_s = kind == 3 ? 3.0 : 2.0; /* the triplet diffuse: each nucleus keeps its basin */
        const int32_t n_orb = (kind == 1 || kind == 2) ? 2 : 1, t[2] = {1, 4};
        const double x2[6] = {0.0, 0.0, 1.46, 0.0, 0.0, 1.46}, ex[2] = {a, a};
        const double C[4] = {pow(2.0 * a / pi, 0.75), 0.0, 0.0, pow(128.0 * a * a * a * a * a / (pi * pi * pi), 0.25)};
        double occ[2] = {N_s, 0.0}, G[16] = {0.0};
        if (kind == 0) G[0] = 2.0;
        if (kind == 3) G[0] = 6.0;
        if (kind == 1) {
            occ[0] = 2.0 * c0sq;
            occ[1] = 2.0 * c1sq;
            G[0] = 2.0 * c0sq;                              /* [0,0,0,0] */
            G[15] = 2.0 * c1sq;                             /* [1,1,1,1] */
            G[3] = G[12] = -2.0 * sqrt(c0sq * c1sq);        /* [0,0,1,1] and its adjoint */
        }
        if (kind == 2) {
            occ[0] = occ[1] = 1.0;
            G[1 * 4 + 1] = G[2 * 4 + 2] = 1.0;              /* [0,1,0,1], [1,0,1,0] */
            G[1 * 4 + 2] = G[2 * 4 + 1] = -1.0;             /* the exchange */
        }
        aim_mc_state *mc = aim_mc_state_create("lab_pinned", AIM_MC_NORM_PARTICLE_COUNTING, &rc);
        CHECK(mc && aim_mc_state_attach_electrons_wfn(mc, w) == AIM_OK &&
                  aim_mc_state_add_species_gto(mc, "x+", 1.0, 1.0, kind == 3 ? 0.0 : 0.5, kind == 3 ? AIM_MC_BOSON : AIM_MC_FERMION, N_s, n_orb, x2, t, ex,
                                               n_orb, occ, C, NULL) == AIM_OK, "species of kind %d", kind);
        if (kind == 1) {
            double bad[16];
            memcpy(bad, G, sizeof(bad));
            bad[1 * 4 + 1] += 0.1; /* [0,1,0,1] without [1,0,1,0] */
            CHECK(aim_mc_state_set_species_pair_2rdm(mc, 0, 0, 2, 2, bad) == AIM_ERR_UNSUPPORTED, "a tensor without the symmetry of identical particles is refused");
        }
        CHECK(aim_mc_state_set_species_pair_2rdm(mc, 0, 0, n_orb, n_orb, G) == AIM_OK, "the pair density of kind %d", kind);
        bie_run r;
        run_bie(ctx, mc, &opt, &r);
        print_run(kind == 0 ? "two positrons in one Gaussian" : kind == 1 ? "a correlated singlet pair" : kind == 2 ? "a triplet pair" : "three bosons", &r);
        check_closure("identical particles", &r, 2.0);
        if (kind == 0 || kind == 3) {
            const double exact = 0.5 * N_s * (N_s - 1.0) * 2.0 * sqrt(a / pi);
            CHECK(fabs(r.rep.ref_V_ss - exact) < 1e-11, "V_ss reference %.12f, closed form %.12f", r.rep.ref_V_ss, exact);
        }
        CHECK(fabs(r.rep.sum_V_ss - r.rep.ref_V_ss) < 1e-3, "V_ss of the basins %.9f, reference %.9f", r.rep.sum_V_ss, r.rep.ref_V_ss);
        aim_mc_state_destroy(mc);
    }
    aim_wfn_destroy(w);
    return g_fail;
}

/* The file route: openLOWDIN's RHF state of two hydride ions and two positrons of parallel spin, 6.4 bohr apart. The pair density of the
 * positrons comes from the RDM archive of the file. The electrons are closed shells, whose pair density follows from their orbitals: their
 * active block is set aside, because this export names them "E-" and does not bind it. The energy is openLOWDIN's own. */
static int case_positron_file(aim_ctx *ctx)
{
    char path[1024];
    int32_t rc = AIM_OK, na = 0, nb = 0;
    size_t nv = 0u;
    char patched[64]; /* the modular and the hosted test may run together */
    (void)snprintf(patched, sizeof(patched), "tmp_mc_bie_psh2_%p.wfx", (void *)ctx);
    fixture_path(path, sizeof(path), "psh2_dimer_openlowdin.wfx");
    aim_mc_state *mc = aim_mc_state_load_file(path, &rc);
    CHECK(mc != NULL, "load psh2_dimer_openlowdin.wfx (rc=%d)", (int)rc);
    if (!mc) return 1;
    double G[16] = {0.0};
    CHECK(aim_mc_state_get_species_pair_2rdm(mc, 0, 0, &na, &nb, 16u, G, &nv) == AIM_OK && na == 2 && nb == 2 && nv == 16u,
          "the pair density of the two positrons is read from the archive");
    CHECK(fabs(G[1 * 4 + 1] - 1.0) < 1e-12 && fabs(G[1 * 4 + 2] + 1.0) < 1e-12 && fabs(G[0]) < 1e-12, "a triplet: direct 1, exchange -1");
    aim_mc_state_destroy(mc);
    /* the archive's basis root no longer has the orbitals of the species: the record is not attached */
    CHECK(write_patched_fixture("psh2_dimer_openlowdin.wfx", patched, "openLOWDIN:species:E+:natural_orbitals", "openLOWDIN:species:E+:another_basis"), "write the altered file");
    mc = aim_mc_state_load_file(patched, &rc);
    CHECK(!mc || aim_mc_state_get_species_pair_2rdm(mc, 0, 0, &na, &nb, 0u, NULL, &nv) == AIM_ERR_UNSUPPORTED, "a record in an undeclared basis is not used");
    if (mc) aim_mc_state_destroy(mc);
    CHECK(write_patched_fixture("psh2_dimer_openlowdin.wfx", patched, "<Active 2-RDMs>", "<Set Aside 2-RDMs>"), "set the active block of the electrons aside");
    mc = aim_mc_state_load_file(patched, &rc);
    CHECK(mc != NULL, "load the file without the active block (rc=%d)", (int)rc);
    if (mc) {
        bie_run r;
        aim_mc_bie_options opt;
        aim_mc_bie_options_default(&opt);
        opt.energy_tolerance = 1e-2;
        opt.population_tolerance = 1e-3;
        opt.declare_hartree_product = 1;
        run_bie(ctx, mc, &opt, &r);
        print_run("openLOWDIN: two hydride ions and two positrons", &r);
        check_closure("two positrons", &r, 4.0);
        CHECK(fabs(r.rep.ref_E_total - (-1.317482045251)) < 1e-9, "the energy of the state %.12f is openLOWDIN's -1.317482045251", r.rep.ref_E_total);
        aim_mc_state_destroy(mc);
    }
    remove(patched);
    return g_fail;
}

int main(int argc, char **argv)
{
    const char *what = argc > 1 ? argv[1] : "all";
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx) {
        fprintf(stderr, "FAIL: context\n");
        return 1;
    }
    const int all = strcmp(what, "all") == 0;
    if (all || strcmp(what, "refusals") == 0) case_refusals(ctx);
    if (all || strcmp(what, "product_ll") == 0) case_product_ll(ctx);
    if (all || strcmp(what, "single_component") == 0) case_single_component(ctx);
    if (all || strcmp(what, "identical") == 0) case_identical(ctx);
    if (all || strcmp(what, "positron_file") == 0) case_positron_file(ctx);
    if (all || strcmp(what, "neo_fci") == 0) case_neo_fci(ctx);
    if (all || strcmp(what, "clamped") == 0) case_clamped(ctx);
    if (all || strcmp(what, "synthetic") == 0) case_synthetic(ctx);
    if (all || strcmp(what, "four_component") == 0) case_four_component(ctx);
    if (all || strcmp(what, "four_component_speed") == 0) case_four_component_speed(ctx);
    if (all || strcmp(what, "references_dcb") == 0) case_references_dcb(ctx);
    aim_ctx_destroy(ctx);
    if (!g_fail) printf("PASS: canonical basin interaction energies of the multicomponent selector fields (%s)\n", what);
    return aim_test_status(g_fail);
}
