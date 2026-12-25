/*
 * test_legacy_mc_iqa.c — Shahbazian's MC-IQA as a walled-off literature comparator (aim_legacy_reconcile_mc_iqa)
 *
 * Cases (argv[1]):
 *   refusals          the wall, the relativistic refusals by name, the absent pair sectors
 *   neo_fci           AIM's own NEO-FCI of HD+ with the exact electron-nucleus and nucleus-nucleus pair tensors
 *   neo_hf            the Hartree-product HD+ fixture of tests/data (distinguishable nuclei, rho_c,kl = 0)
 *   neo_hf_ll         the DIRAC-NEO H2 fixture of tests/data (a classical proton beside a quantum one, two electrons in one determinant)
 *   kinetic_forms     two light species whose densities the Gamma_MC zero-flux surface cuts: both forms of every species kinetic energy
 *   single_component  one component (the electrons of HeH+, classical nuclei): the limit that must reproduce the Oviedo
 *                     comparator, with the exchange of its determinant, against the canonical basin interaction energies
 *
 * Every case checks the sum closure of the comparator against the independent total energy of the state and reports the
 * residual; none rescales anything. With AIM_MC_IQA_RESULTS_DIR set, each state writes its comparison table as JSON and as the
 * AIM-H5 group of the legacy writer in that directory, with the provenance of the state. AIM_MC_IQA_PAIR_TOL sets the
 * population tolerance of the pair cloud (default 1e-4).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"
#include "aim_test_skip.h"
#include "../manual/aim_manual_sha256.h"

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

static int g_fail = 0;

static int expect(int cond, const char *msg)
{
    if (!cond) {
        fprintf(stderr, "FAIL: %s\n", msg);
        ++g_fail;
    }
    return cond;
}

#ifdef AIM_ENABLE_LEGACY_LITERATURE

static double pair_tolerance(void)
{
    const char *t = getenv("AIM_MC_IQA_PAIR_TOL");
    if (t && *t) {
        const double v = atof(t);
        if (v > 0.0) return v;
    }
    return 1e-4;
}

static double closure_gate(void)
{
    /* the pair sums are as good as the quadrature of the pair cloud: a few 1e-5 of the pair energies at a population tolerance of 1e-4, a few 1e-3 at 1e-3 */
    return pair_tolerance() <= 2e-4 ? 4e-4 : 2.5e-3;
}

static void results_path(char *out, size_t cap, const char *stem, const char *ext)
{
    const char *dir = getenv("AIM_MC_IQA_RESULTS_DIR");
    if (dir && *dir) snprintf(out, cap, "%s/%s.%s", dir, stem, ext);
    else snprintf(out, cap, "%s/legacy_mc_iqa_%s_%d.%s", AIM_BINARY_DIR, stem, AIM_TEST_PID(), ext);
}

/* the descriptor file of an in-process state: its exact configuration in key = value text, whose SHA-256 identifies the state */
static int write_descriptor(const char *stem, const char *text, char *path_out, size_t cap, char sha_out[65])
{
    results_path(path_out, cap, stem, "state.txt");
    FILE *fp = fopen(path_out, "wb");
    if (!fp) return 0;
    fputs(text, fp);
    fclose(fp);
    return aim_sha256_file_hex(path_out, sha_out) == 0;
}

/* the descriptor stays beside the tables when the caller asked for them (AIM_MC_IQA_RESULTS_DIR), else it goes with the run */
static void drop_descriptor(const char *path)
{
    if (!getenv("AIM_MC_IQA_RESULTS_DIR") && path && *path) remove(path);
}

static void print_table(const char *title, const aim_legacy_mc_iqa_result *r)
{
    printf("== %s: %d basins, %d components, %d sectors, pair cloud %lld points (order %d, theta %.2f)\n", title, (int)r->n_basins, (int)r->n_components,
           (int)r->n_sectors, (long long)r->pair_cloud_points, (int)r->pair_multipole_order, r->pair_opening_angle);
    for (int c = 0; c < r->n_components; ++c) {
        const aim_legacy_mc_iqa_component *C = &r->components[c];
        printf("   component %-3s N=%.0f  sum N %.9f  T_lap %.10f  T_grad %.10f  T_ref %.10f  [%s]\n", C->symbol, C->n_particles, C->N_sum,
               C->T_laplacian_sum_ha, C->T_gradient_sum_ha, C->T_reference_ha, C->statistics_used);
    }
    for (int s = 0; s < r->n_sectors; ++s) {
        const aim_legacy_mc_iqa_sector *S = &r->sectors[s];
        printf("   sector %-6s source %d  V_cl %+.9f  V_xc %+.9f  sum %+.9f  analytic %+.9f  diff %+.2e\n", S->label, (int)S->pair_source, S->V_cl_ha,
               S->V_xc_ha, S->V_cl_ha + S->V_xc_ha, S->V_reference_ha, S->V_cl_ha + S->V_xc_ha - S->V_reference_ha);
    }
    for (int b = 0; b < r->n_basins; ++b) {
        const aim_legacy_mc_iqa_basin *B = &r->basins[b];
        printf("   basin %d at (%.4f %.4f %.4f): E_intra %+.9f  E_effective %+.9f  E_BIE %+.9f  difference %+.2e  T_gradient - T_laplacian (per component):", b,
               B->attractor_xyz[0], B->attractor_xyz[1], B->attractor_xyz[2], B->E_intra_ha, B->E_effective_ha, B->E_bie_ha, B->E_effective_minus_bie_ha);
        for (int c = 0; c < r->n_components; ++c) printf(" %.3e", B->T_form_difference[c]);
        printf("\n");
    }
    for (int p = 0; p < r->n_basins; ++p)
        for (int q = 0; q < r->n_basins; ++q) {
            const aim_legacy_mc_iqa_pair *P = &r->pairs[p * r->n_basins + q];
            printf("   pair (%d,%d): V_ext %+.7f V_nuc %+.7f | V_cl intra %+.7f inter %+.7f | V_xc intra %+.7f inter %+.7f | V_elec %+.7f V_xc %+.7f E_inter %+.7f\n", p, q,
                   P->V_ext_ha, P->V_nuclear_ha, P->V_cl_intra_component_ha, P->V_cl_inter_component_ha, P->V_xc_intra_component_ha,
                   P->V_xc_inter_component_ha, P->V_elec_ha, P->V_xc_ha, P->E_inter_ha);
        }
    printf("   E_total %.10f  E_reference %.10f (%s)  closure %+.3e  [one-body %+.2e, pairs %+.2e]  T sum rule max %.2e\n",
           r->E_total_ha, r->E_reference_ha, r->reference_source, r->closure_residual_ha, r->one_body_closure_residual_ha, r->pair_closure_residual_ha,
           r->T_sum_rule_max_abs_residual_ha);
    printf("   canonical %s [%s]: E_BIE total %.10f  its reference %.10f  its closure %+.3e (estimate %.1e)  sum_p (E_eff - E_BIE) %+.2e\n", r->bie_partition,
           r->bie_status_code[0] ? r->bie_status_code : "ran on the same basins", r->E_bie_total_ha, r->bie_reference_ha, r->bie_closure_residual_ha,
           r->bie_estimate_ha, r->bie_sum_difference_ha);
}

/* the tables as published artifacts: JSON and the legacy AIM-H5 group; the H5 needs a project with the electronic wavefunction */
static void export_tables(const char *stem, const aim_legacy_mc_iqa_result *r, const aim_wfn *wfn_for_h5, const char *title)
{
    char jp[1024], hp[1024];
    results_path(jp, sizeof(jp), stem, "json");
    expect(aim_legacy_mc_iqa_write_json(0, jp, r) == AIM_ERR_LEGACY_WALLED, "the JSON writer needs the opt-in");
    expect(aim_legacy_mc_iqa_write_json(1, jp, r) == AIM_OK, "write the JSON table");
    FILE *fp = fopen(jp, "rb");
    char buf[4096] = {0};
    size_t n = fp ? fread(buf, 1, sizeof(buf) - 1, fp) : 0;
    if (fp) fclose(fp);
    expect(n > 100 && strstr(buf, "\"schema\": \"aim.legacy.shahbazian_mc_iqa.v1\"") != NULL && strstr(buf, "\"file_sha256\"") != NULL,
           "the JSON table carries its schema and the provenance fields");
    if (aim_has_hdf5() && wfn_for_h5) {
        results_path(hp, sizeof(hp), stem, "aimh5");
        remove(hp);
        expect(aim_h5_project_create(hp, title) == AIM_OK && aim_h5_add_wfn_molecule(hp, "electrons", wfn_for_h5, title) == AIM_OK, "create the AIM-H5 project");
        expect(aim_legacy_write_mc_iqa_h5(0, hp, r) == AIM_ERR_LEGACY_WALLED, "the H5 writer needs the opt-in");
        expect(aim_legacy_write_mc_iqa_h5(1, hp, r) == AIM_OK, "write /aim/legacy_literature/shahbazian_mc_iqa");
        if (!getenv("AIM_MC_IQA_RESULTS_DIR")) remove(hp);
    }
    if (!getenv("AIM_MC_IQA_RESULTS_DIR")) remove(jp);
}

/* checks that every state of the comparator must pass */
static void check_common(const aim_legacy_mc_iqa_result *r, double gate)
{
    expect(r->status == AIM_OK, "the comparator ran");
    expect(r->n_basins >= 1 && r->basins && r->pairs, "the result holds the basin and pair tables");
    expect(strcmp(r->selector, "gamma_MC") == 0 && strcmp(r->partition_space, "gamma_MC_3d_marginal") == 0, "the partition is labelled: the 3D marginal field gamma_MC");
    /* exact sum closure of the definition: the basin sums of E_effective and of E_intra + E_inter are the same number */
    double s_eff = 0.0, s_int = 0.0, s_row = 0.0;
    for (int b = 0; b < r->n_basins; ++b) {
        s_eff += r->basins[b].E_effective_ha;
        s_int += r->basins[b].E_intra_ha;
        s_row += r->basins[b].E_inter_row_ha;
    }
    expect(fabs((s_int + s_row) - r->E_total_ha) < 1e-12 && fabs(s_eff - r->E_total_ha) < 1e-11,
           "sum_p E_intra + sum_{p != q} E_inter equals sum_p E_effective, the directed rows and the half-sums of the same integrals");
    /* the independent total */
    expect(isfinite(r->E_reference_ha) && isfinite(r->closure_residual_ha), "an independent total energy exists for the state");
    expect(fabs(r->closure_residual_ha) <= gate, "the closure residual of the comparator against the total energy of the state is within the gate");
    /* the one-body part: the kinetic and external terms on the quadrature of the flow against the analytic molecular values */
    expect(!isfinite(r->one_body_closure_residual_ha) || fabs(r->one_body_closure_residual_ha) < 2e-4, "the one-body terms close to their analytic values");
    /* kinetic forms: the Gamma_MC zero flux makes the sum over the components of the two forms agree on every basin */
    expect(r->T_sum_rule_max_abs_residual_ha < 5e-6, "the sum over the components of T(gradient) - T(Laplacian) vanishes on every basin (zero flux of Gamma_MC)");
    for (int b = 0; b < r->n_basins; ++b) {
        double dsum = 0.0;
        for (int c = 0; c < r->n_components; ++c) dsum += r->basins[b].T_form_difference[c];
        expect(fabs(dsum - r->basins[b].T_sum_rule_residual_ha) < 1e-12, "the per-component form differences add up to the basin's sum-rule residual");
    }
    for (int c = 0; c < r->n_components; ++c)
        expect(fabs(r->population_residual[c]) < 2e-4, "the raw population of every component over the basins is its particle count (never rescaled)");
}

/* The canonical basin interaction energies of the same basins (punctured_maxwell_mc_field): the two partitions add up to one energy. Each total
 * closes against its own analytic energy with its own residual (never rescaled), the difference of the totals is the sum of the differences of
 * the rows, and a row of one is never taken for a row of the other. */
static void check_canonical_bie(const aim_legacy_mc_iqa_result *r, double gate)
{
    expect(strcmp(r->bie_partition, "punctured_maxwell_mc_field") == 0, "the canonical partition is named");
    expect(r->bie_status_code[0] == '\0', "the canonical basin interaction energies ran on the same basins");
    if (r->bie_status_code[0] != '\0') {
        fprintf(stderr, "  bie_status_code '%s'\n", r->bie_status_code);
        return;
    }
    double sd = 0.0;
    for (int b = 0; b < r->n_basins; ++b) {
        expect(r->basins[b].bie_basin_index >= 0 && isfinite(r->basins[b].E_bie_ha) && isfinite(r->basins[b].E_effective_minus_bie_ha),
               "every basin has a canonical row, matched by its attractor");
        sd += r->basins[b].E_effective_minus_bie_ha;
    }
    expect(fabs(sd - r->bie_sum_difference_ha) < 1e-12, "the differences of the rows add up to the difference of the totals");
    expect(r->bie_n_unconverged == 0, "every canonical basin converged");
    expect(isfinite(r->bie_closure_residual_ha) && fabs(r->bie_closure_residual_ha) < 5e-5, "the canonical total closes against its own analytic energy");
    expect(fabs(r->bie_sum_difference_ha) <= gate + 5e-5, "the two partitions add up to the same energy, to the sum of their two residuals");
}

static void fill_options(aim_legacy_mc_iqa_options *o, aim_basin_flow_options *pair_flow)
{
    memset(o, 0, sizeof(*o));
    pair_flow->density_cutoff = 0.0;
    pair_flow->flow_step_tolerance = 0.0;
    pair_flow->population_tolerance = pair_tolerance();
    pair_flow->max_angular_patches = 0;
    pair_flow->max_radial_panels = 0;
    o->pair_flow_options = pair_flow;
}

static int32_t unit_density_eval(void *user, const double xyz[3], int32_t deriv_order, double *scratch, double *rho, double grad[3], double hess[9])
{
    (void)user; (void)scratch;
    const double r2 = xyz[0] * xyz[0] + xyz[1] * xyz[1] + xyz[2] * xyz[2];
    const double e = exp(-r2);
    *rho = e;
    if (deriv_order >= 1 && grad) {
        grad[0] = -2.0 * xyz[0] * e; grad[1] = -2.0 * xyz[1] * e; grad[2] = -2.0 * xyz[2] * e;
    }
    if (deriv_order >= 2 && hess) {
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) hess[3 * i + j] = (4.0 * xyz[i] * xyz[j] - (i == j ? 2.0 : 0.0)) * e;
    }
    return AIM_OK;
}

static int32_t unit_density_kinetic(void *user, const double xyz[3], double *scratch, double *G, double *K)
{
    (void)user; (void)xyz; (void)scratch;
    *G = 0.0;
    *K = 0.0;
    return AIM_OK;
}

static int build_light_species_wfx(char *buf, size_t capacity);
static aim_wfn *make_heh_plus(double c_out[3]);

static int test_refusals(aim_ctx *ctx)
{
    int32_t st = AIM_OK;
    aim_legacy_mc_iqa_result r;
    aim_legacy_mc_iqa_options o;
    aim_basin_flow_options pf;
    fill_options(&o, &pf);

    aim_mc_state *mc = aim_mc_state_load_file(AIM_SOURCE_DIR "/tests/data/hdp_mc_species.wfx", &st);
    if (!expect(mc != NULL && st == AIM_OK, "load the HD+ fixture")) return 1;
    expect(aim_legacy_reconcile_mc_iqa(0, ctx, mc, &o, &r) == AIM_ERR_LEGACY_WALLED, "the comparator is refused without the explicit opt-in");
    expect(aim_legacy_reconcile_mc_iqa(1, ctx, NULL, &o, &r) == AIM_ERR_ARG, "a NULL state is an argument error");

    /* a relativistic field: named refusals, nothing is evaluated */
    o.field = AIM_LEGACY_MC_IQA_FIELD_J0;
    st = aim_legacy_reconcile_mc_iqa(1, ctx, mc, &o, &r);
    expect(st == AIM_ERR_UNSUPPORTED && strcmp(r.refusal_code, "mc_iqa_refused_relativistic_j0") == 0 && r.basins == NULL, "the Dirac density J^0 is refused by name");
    printf("   refusal: %s: %s\n", r.refusal_code, r.refusal_reason);
    aim_legacy_mc_iqa_result_free(&r);
    o.field = AIM_LEGACY_MC_IQA_FIELD_GAMMA_MC_REL;
    st = aim_legacy_reconcile_mc_iqa(1, ctx, mc, &o, &r);
    expect(st == AIM_ERR_UNSUPPORTED && strcmp(r.refusal_code, "mc_iqa_refused_relativistic_gamma_mc_rel") == 0, "Gamma_MC^rel = sum_s (m_e/m_s) J^0_s is refused by name");
    printf("   refusal: %s: %s\n", r.refusal_code, r.refusal_reason);
    aim_legacy_mc_iqa_result_free(&r);
    o.field = AIM_LEGACY_MC_IQA_FIELD_GAMMA_MC;

    /* a pair sector the state does not carry is data that is absent, never a product of the 1-RDMs */
    st = aim_legacy_reconcile_mc_iqa(1, ctx, mc, &o, &r);
    expect(st == AIM_ERR_UNSUPPORTED && strcmp(r.refusal_code, "mc_iqa_pair_sector_absent") == 0 && strstr(r.refusal_reason, "e.D") != NULL,
           "the electron-deuteron sector, which the fixture has no tensor for, is refused unless the caller declares a Hartree product");
    printf("   refusal: %s: %s\n", r.refusal_code, r.refusal_reason);
    aim_legacy_mc_iqa_result_free(&r);
    aim_mc_state_destroy(mc);

    /* a relativistic electronic state: a declared relativistic Hamiltonian is a refusal by name */
    aim_wfn *rel = aim_wfn_load_wfx(AIM_SOURCE_DIR "/tests/data/heh_dirac_ll_rhf.wfx", &st);
    if (expect(rel != NULL, "load the Levy-Leblond HeH+ state")) {
        int32_t rc = AIM_OK;
        aim_mc_state *mr = aim_mc_state_create("body_frame", AIM_MC_NORM_PARTICLE_COUNTING, &rc);
        expect(mr && rc == AIM_OK && aim_mc_state_attach_electrons_wfn(mr, rel) == AIM_OK, "attach the relativistic electrons");
        st = aim_legacy_reconcile_mc_iqa(1, ctx, mr, &o, &r);
        expect(st == AIM_ERR_UNSUPPORTED && strcmp(r.refusal_code, "mc_iqa_refused_relativistic_state") == 0,
               "an electronic state with a declared relativistic Hamiltonian is refused by name");
        printf("   refusal: %s: %s\n", r.refusal_code, r.refusal_reason);
        aim_legacy_mc_iqa_result_free(&r);
        aim_mc_state_destroy(mr);
        aim_wfn_destroy(rel);
    }

    /* an electron density that is a callback (a four-component Dirac density is one) has no orbitals to take pair densities from */
    {
        int32_t rc = AIM_OK;
        aim_mc_state *mcb = aim_mc_state_create("body_frame", AIM_MC_NORM_PARTICLE_COUNTING, &rc);
        static const double centers[3] = {0.0, 0.0, 0.0};
        aim_density_source src = {unit_density_eval, NULL, 4, 1, 0, 0, 0, centers, NULL, NULL, NULL};
        expect(mcb && rc == AIM_OK, "create an empty state");
        if (mcb && aim_mc_state_attach_electrons_source(mcb, &src, unit_density_kinetic, NULL, 4, 1.0) == AIM_OK) {
            st = aim_legacy_reconcile_mc_iqa(1, ctx, mcb, &o, &r);
            expect(st == AIM_ERR_UNSUPPORTED && strcmp(r.refusal_code, "mc_iqa_refused_electron_callback_density") == 0,
                   "an electron density supplied as a callback (a Dirac J^0) is refused by name");
            printf("   refusal: %s\n", r.refusal_code);
            aim_legacy_mc_iqa_result_free(&r);
        } else {
            expect(0, "attach a callback electron source");
        }
        aim_mc_state_destroy(mcb);
    }

    /* the same-component pair density of two electrons that are not a determinant with its exchange is absent data too */
    {
        const double z[1] = {2.0}, xyz[3] = {0.0, 0.0, 0.0};
        const int32_t sh_atom[1] = {0}, sh_l[1] = {0}, sh_n[1] = {1};
        const double exps[1] = {1.5}, cfs[1] = {1.0}, occ[1] = {2.0}, c[1] = {1.0};
        aim_wfn *he = aim_wfn_create_gto(1, z, xyz, 1, sh_atom, sh_l, sh_n, exps, cfs, 0, 1, 1, occ, c);
        int32_t rc = AIM_OK;
        aim_mc_state *me = aim_mc_state_create("body_frame", AIM_MC_NORM_PARTICLE_COUNTING, &rc);
        if (expect(he != NULL && me != NULL, "create a helium-like wavefunction without a cumulant") &&
            expect(aim_mc_state_attach_electrons_wfn(me, he) == AIM_OK, "attach it")) {
            st = aim_legacy_reconcile_mc_iqa(1, ctx, me, &o, &r);
            expect(st == AIM_ERR_UNSUPPORTED && strcmp(r.refusal_code, "mc_iqa_same_component_pair_sector_absent") == 0,
                   "two electrons without a pair density (Hartree only) are refused: nothing is assumed about their exchange");
            printf("   refusal: %s: %s\n", r.refusal_code, r.refusal_reason);
            aim_legacy_mc_iqa_result_free(&r);
        }
        aim_mc_state_destroy(me);
        aim_wfn_destroy(he);
    }
    /* a model state whose nuclei keep their charge in the electronic part of the file while light species stand for the same nuclei: a species lighter
     * than 10 m_e replaces no nucleus, the charges would be counted twice, and the net charge the file declares says so */
    {
        char text[16384];
        aim_legacy_mc_iqa_options o2;
        aim_basin_flow_options pf2;
        fill_options(&o2, &pf2);
        o2.declare_hartree_product = 1;
        char *p = NULL;
        if (expect(build_light_species_wfx(text, sizeof(text)), "build the light-species state")) p = strstr(text, "<Nuclear Charges>\n 0.0\n 0.0\n");
        if (expect(p != NULL, "the nuclear charges of the light-species state")) {
            memcpy(p, "<Nuclear Charges>\n 1.0\n 1.0\n", strlen("<Nuclear Charges>\n 1.0\n 1.0\n"));
            int32_t lst = AIM_OK;
            aim_mc_state *ml = aim_mc_state_load_buffer(text, strlen(text), &lst);
            if (expect(ml != NULL && lst == AIM_OK, "load the state with the nuclei counted twice")) {
                st = aim_legacy_reconcile_mc_iqa(1, ctx, ml, &o2, &r);
                expect(st == AIM_ERR_UNSUPPORTED && strcmp(r.refusal_code, "mc_iqa_classical_assignment_ambiguous") == 0,
                       "charges that do not add up to the net charge of the file are refused by name, not summed twice");
                printf("   refusal: %s: %s\n", r.refusal_code, r.refusal_reason);
                aim_legacy_mc_iqa_result_free(&r);
                aim_mc_state_destroy(ml);
            }
        }
    }
    /* Stream 5 checks: legacy_opt_in == 0 and NULL state initialize result safely for free. */
    {
        aim_legacy_mc_iqa_result rw;
        memset(&rw, 0x5A, sizeof(rw));
        expect(aim_legacy_reconcile_mc_iqa(0, ctx, NULL, &o, &rw) == AIM_ERR_LEGACY_WALLED && rw.basins == NULL &&
               rw.status == AIM_ERR_LEGACY_WALLED && isnan(rw.E_total_ha),
               "legacy_opt_in == 0 initializes result safely");
        aim_legacy_mc_iqa_result_free(&rw);
        memset(&rw, 0x5A, sizeof(rw));
        expect(aim_legacy_reconcile_mc_iqa(1, ctx, NULL, &o, &rw) == AIM_ERR_ARG && rw.basins == NULL &&
               rw.status == AIM_ERR_ARG && isnan(rw.E_total_ha),
               "NULL state initializes result safely");
        aim_legacy_mc_iqa_result_free(&rw);
    }
    /* Invalid and coincident caller-supplied classical charges. */
    {
        aim_mc_state *hdp = aim_mc_state_load_file(AIM_SOURCE_DIR "/tests/data/hdp_mc_species.wfx", &st);
        if (expect(hdp != NULL && st == AIM_OK, "load HD+ for classical-charge checks")) {
            aim_legacy_mc_iqa_options oc;
            aim_basin_flow_options pfc;
            fill_options(&oc, &pfc);
            oc.declare_hartree_product = 1;
            oc.n_classical = -1;
            expect(aim_legacy_reconcile_mc_iqa(1, ctx, hdp, &oc, &r) == AIM_ERR_ARG && r.basins == NULL,
                   "negative n_classical returns AIM_ERR_ARG");
            aim_legacy_mc_iqa_result_free(&r);
            oc.n_classical = 1;
            oc.classical_charge = NULL;
            oc.classical_xyz = NULL;
            expect(aim_legacy_reconcile_mc_iqa(1, ctx, hdp, &oc, &r) == AIM_ERR_ARG && r.basins == NULL,
                   "n_classical > 0 with NULL pointers returns AIM_ERR_ARG");
            aim_legacy_mc_iqa_result_free(&r);
            const double cz[2] = {1.0, 1.0}, cxyz[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
            oc.n_classical = 2;
            oc.classical_charge = cz;
            oc.classical_xyz = cxyz;
            st = aim_legacy_reconcile_mc_iqa(1, ctx, hdp, &oc, &r);
            expect(st == AIM_ERR_UNSUPPORTED && strcmp(r.refusal_code, "mc_iqa_classical_charges_coincident") == 0,
                   "coincident nonzero classical charges refused by name");
            aim_legacy_mc_iqa_result_free(&r);
            aim_mc_state_destroy(hdp);
        }
    }
    /* KS multicomponent state and external static electric field are refused by name. */
    {
        aim_mc_state *ks = aim_mc_state_load_file(AIM_SOURCE_DIR "/tests/data/ks_neo_rb3lyp_h2o_sto3g.wfx", &st);
        if (ks) {
            st = aim_legacy_reconcile_mc_iqa(1, ctx, ks, &o, &r);
            expect(st == AIM_ERR_UNSUPPORTED && strcmp(r.refusal_code, "mc_iqa_refused_ks_multicomponent") == 0,
                   "KS multicomponent state refused by name");
            aim_legacy_mc_iqa_result_free(&r);
            aim_mc_state_destroy(ks);
        }
        const double z[1] = {1.0}, xyz[3] = {0.0, 0.0, 0.0};
        const int32_t sh_atom[1] = {0}, sh_l[1] = {0}, sh_n[1] = {1};
        const double exps[1] = {1.0}, cfs[1] = {1.0}, occ1[1] = {1.0}, c1[1] = {1.0};
        aim_wfn *ef = aim_wfn_create_gto(1, z, xyz, 1, sh_atom, sh_l, sh_n, exps, cfs, 0, 1, 1, occ1, c1);
        aim_em_field_spec em;
        memset(&em, 0, sizeof(em));
        em.efield[2] = 0.01;
        int32_t rc = AIM_OK;
        aim_mc_state *mf = aim_mc_state_create("body_frame", AIM_MC_NORM_PARTICLE_COUNTING, &rc);
        if (expect(ef && mf && aim_wfn_set_em_field(ef, &em) == AIM_OK && aim_mc_state_attach_electrons_wfn(mf, ef) == AIM_OK,
                   "attach static-field wavefunction")) {
            st = aim_legacy_reconcile_mc_iqa(1, ctx, mf, &o, &r);
            expect(st == AIM_ERR_UNSUPPORTED && strcmp(r.refusal_code, "mc_iqa_refused_external_field") == 0,
                   "static electric field refused by name");
            aim_legacy_mc_iqa_result_free(&r);
        }
        aim_mc_state_destroy(mf);
        aim_wfn_destroy(ef);
    }
    /* Species-order permutation invariance: [e, H, D] vs [e, D, H] produce identical E_inter_ha and E_inter_row_ha. */
    {
        const double Z2[2] = {1.0, 1.0}, xyz2[6] = {0.0, 0.0, -1.0, 0.0, 0.0, 1.2};
        const int32_t sa[2] = {0, 1}, sl[2] = {0, 0}, sn[2] = {1, 1};
        const double ex[2] = {0.65, 0.65}, cf[2] = {1.0, 1.0}, occ_e[1] = {1.0};
        double v_raw[2] = {1.0, 0.85};
        aim_wfn *w0 = aim_wfn_create_gto(2, Z2, xyz2, 2, sa, sl, sn, ex, cf, 0, 1, 1, occ_e, v_raw);
        double S[4] = {0.0};
        if (expect(w0 && aim_md_int1e(w0, S, NULL, NULL) == AIM_OK, "build overlap for permutation check")) {
            aim_wfn_destroy(w0);
            const double nrm = sqrt(v_raw[0] * v_raw[0] * S[0] + 2.0 * v_raw[0] * v_raw[1] * S[1] + v_raw[1] * v_raw[1] * S[3]);
            v_raw[0] /= nrm;
            v_raw[1] /= nrm;
            aim_wfn *we = aim_wfn_create_gto(2, Z2, xyz2, 2, sa, sl, sn, ex, cf, 0, 1, 1, occ_e, v_raw);
            if (expect(we != NULL, "create electron wfn for permutation check")) {
                const double pi = 3.14159265358979323846;
                const double aH = 8.0, aD = 12.0;
                const double cH = pow(2.0 * aH / pi, 0.75), cD = pow(2.0 * aD / pi, 0.75);
                const double pH[3] = {0.0, 0.0, -1.0}, pD[3] = {0.0, 0.0, 1.2};
                const int32_t t1[1] = {1};
                const double o1[1] = {1.0};
                int32_t rc1 = AIM_OK, rc2 = AIM_OK;
                aim_mc_state *m_hd = aim_mc_state_create("lab_pinned", AIM_MC_NORM_PARTICLE_COUNTING, &rc1);
                aim_mc_state *m_dh = aim_mc_state_create("lab_pinned", AIM_MC_NORM_PARTICLE_COUNTING, &rc2);
                if (expect(m_hd && m_dh &&
                           aim_mc_state_attach_electrons_wfn(m_hd, we) == AIM_OK &&
                           aim_mc_state_add_species_gto(m_hd, "H", AIM_M_PROTON_AU, 1.0, 0.5, AIM_MC_FERMION, 1.0, 1, pH, t1, &aH, 1, o1, &cH, NULL) == AIM_OK &&
                           aim_mc_state_add_species_gto(m_hd, "D", AIM_M_DEUTERON_AU, 1.0, 1.0, AIM_MC_BOSON, 1.0, 1, pD, t1, &aD, 1, o1, &cD, NULL) == AIM_OK &&
                           aim_mc_state_declare_hartree_product(m_hd, 1) == AIM_OK &&
                           aim_mc_state_attach_electrons_wfn(m_dh, we) == AIM_OK &&
                           aim_mc_state_add_species_gto(m_dh, "D", AIM_M_DEUTERON_AU, 1.0, 1.0, AIM_MC_BOSON, 1.0, 1, pD, t1, &aD, 1, o1, &cD, NULL) == AIM_OK &&
                           aim_mc_state_add_species_gto(m_dh, "H", AIM_M_PROTON_AU, 1.0, 0.5, AIM_MC_FERMION, 1.0, 1, pH, t1, &aH, 1, o1, &cH, NULL) == AIM_OK &&
                           aim_mc_state_declare_hartree_product(m_dh, 1) == AIM_OK,
                           "build [e,H,D] and [e,D,H] states")) {
                    aim_legacy_mc_iqa_options op;
                    aim_basin_flow_options f_fast = {0.0, 0.0, 5e-3, 0, 0};
                    aim_basin_flow_options pfp;
                    fill_options(&op, &pfp);
                    op.flow_options = &f_fast;
                    pfp.population_tolerance = 2e-3;
                    op.skip_bie = 1;
                    op.declare_hartree_product = 1;
                    aim_legacy_mc_iqa_result r_hd, r_dh;
                    const int32_t s1 = aim_legacy_reconcile_mc_iqa(1, ctx, m_hd, &op, &r_hd);
                    const int32_t s2 = aim_legacy_reconcile_mc_iqa(1, ctx, m_dh, &op, &r_dh);
                    expect(s1 == AIM_OK && s2 == AIM_OK && r_hd.n_basins == 2 && r_dh.n_basins == 2, "permutation runs completed");
                    if (s1 == AIM_OK && s2 == AIM_OK && r_hd.n_basins == 2 && r_dh.n_basins == 2) {
                        expect(fabs(r_hd.pairs[1].V_cl_inter_component_ha - r_hd.pairs[2].V_cl_inter_component_ha) < 1e-14,
                               "inter-component pair block is symmetric");
                        int map[2] = {-1, -1};
                        for (int p = 0; p < 2; ++p)
                            for (int q = 0; q < 2; ++q) {
                                double d2 = 0.0;
                                for (int d = 0; d < 3; ++d) d2 += pow(r_hd.basins[p].attractor_xyz[d] - r_dh.basins[q].attractor_xyz[d], 2.0);
                                if (d2 < 1e-8) map[p] = q;
                            }
                        expect(map[0] >= 0 && map[1] >= 0 && map[0] != map[1], "permutation attractors match");
                        if (map[0] >= 0 && map[1] >= 0 && map[0] != map[1]) {
                            for (int p = 0; p < 2; ++p) {
                                const double dr = r_hd.basins[p].E_inter_row_ha - r_dh.basins[map[p]].E_inter_row_ha;
                                expect(fabs(dr) < 1e-4, "E_inter_row_ha invariant under species permutation");
                                for (int q = 0; q < 2; ++q) {
                                    const double dp = r_hd.pairs[p * 2 + q].E_inter_ha - r_dh.pairs[map[p] * 2 + map[q]].E_inter_ha;
                                    expect(fabs(dp) < 1e-4, "E_inter_ha(p, q) invariant under species permutation");
                                }
                            }
                        }
                    }
                    aim_legacy_mc_iqa_result_free(&r_hd);
                    aim_legacy_mc_iqa_result_free(&r_dh);
                }
                aim_mc_state_destroy(m_hd);
                aim_mc_state_destroy(m_dh);
                aim_wfn_destroy(we);
            }
        } else if (w0) {
            aim_wfn_destroy(w0);
        }
    }
    /* Unconverged canonical BIE (ray_max_depth=2, line_npanel=8) sets mc_iqa_bie_unconverged with NaN canonical columns. */
    {
        double c_heh[3] = {0.0, 0.0, 0.0};
        aim_wfn *hw = make_heh_plus(c_heh);
        int32_t rc = AIM_OK;
        aim_mc_state *mna = hw ? aim_mc_state_create("body_frame", AIM_MC_NORM_PARTICLE_COUNTING, &rc) : NULL;
        aim_ctx *c_bie = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        if (expect(hw != NULL && mna != NULL && rc == AIM_OK && c_bie != NULL &&
                   aim_mc_state_attach_electrons_wfn(mna, hw) == AIM_OK &&
                   aim_ctx_set_param_i64(c_bie, "basin.ray_max_depth", 2) == AIM_OK &&
                   aim_ctx_set_param_i64(c_bie, "basin.line_npanel", 8) == AIM_OK,
                   "prepare capped-ray context and HeH+ for unconverged-BIE check")) {
            aim_legacy_mc_iqa_options ou;
            aim_basin_flow_options f_fast = {0.0, 0.0, 5e-3, 0, 0};
            aim_basin_flow_options pfu;
            aim_mc_bie_options bou;
            fill_options(&ou, &pfu);
            ou.flow_options = &f_fast;
            pfu.population_tolerance = 5e-3;
            aim_mc_bie_options_default(&bou);
            bou.max_rays = 1;
            bou.energy_tolerance = 1e-6;
            bou.population_tolerance = 1e-6;
            bou.skip_reference = 1;
            ou.bie_options = &bou;
            st = aim_legacy_reconcile_mc_iqa(1, c_bie, mna, &ou, &r);
            expect(st == AIM_OK && strcmp(r.bie_status_code, "mc_iqa_bie_unconverged") == 0 && r.bie_n_unconverged > 0 &&
                   isnan(r.E_bie_total_ha) && isnan(r.bie_closure_residual_ha) && isnan(r.bie_sum_difference_ha) &&
                   r.basins && isnan(r.basins[0].E_bie_ha),
                   "unconverged canonical BIE sets mc_iqa_bie_unconverged and keeps canonical columns NaN");
            aim_legacy_mc_iqa_result_free(&r);
        }
        if (c_bie) aim_ctx_destroy(c_bie);
        aim_mc_state_destroy(mna);
        aim_wfn_destroy(hw);
    }
    /* Unconverged pair cloud (explicit context caps disable retry) returns AIM_ERR_CONVERGE with NaN closure residuals. */
    {
        aim_mc_state *hdp = aim_mc_state_load_file(AIM_SOURCE_DIR "/tests/data/hdp_mc_species.wfx", &st);
        aim_ctx *c_cap = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        if (expect(hdp != NULL && st == AIM_OK && c_cap != NULL &&
                   aim_ctx_set_param_i64(c_cap, "basin.max_angular_patches", 4) == AIM_OK &&
                   aim_ctx_set_param_i64(c_cap, "basin.max_radial_panels", 4) == AIM_OK,
                   "prepare capped context and HD+ for unconverged pair-cloud check")) {
            aim_legacy_mc_iqa_options ou;
            aim_basin_flow_options f_loose = {0.0, 0.0, 10.0, 4, 4};
            aim_basin_flow_options pfu;
            fill_options(&ou, &pfu);
            ou.flow_options = &f_loose;
            ou.declare_hartree_product = 1;
            ou.skip_bie = 1;
            pfu.population_tolerance = 1e-12;
            pfu.max_angular_patches = 4;
            pfu.max_radial_panels = 4;
            st = aim_legacy_reconcile_mc_iqa(1, c_cap, hdp, &ou, &r);
            expect(st == AIM_ERR_CONVERGE && r.status == AIM_ERR_CONVERGE &&
                   isnan(r.closure_residual_ha) && isnan(r.one_body_closure_residual_ha) && isnan(r.pair_closure_residual_ha),
                   "unconverged pair cloud returns AIM_ERR_CONVERGE with NaN residuals");
            aim_legacy_mc_iqa_result_free(&r);
        }
        if (c_cap) aim_ctx_destroy(c_cap);
        aim_mc_state_destroy(hdp);
    }
    return g_fail;
}

static int test_neo_fci(aim_ctx *ctx)
{
    const double Z[2] = {1.0, 1.0};
    const double m[2] = {AIM_M_PROTON_AU, AIM_M_DEUTERON_AU};
    const double xyz[6] = {0.0, 0.0, -1.0, 0.0, 0.0, 1.0};
    aim_fci_config cfg;
    aim_fci_config_default(&cfg);
    cfg.basis_name = "sto-3g";
    cfg.neo_basis_name = "prot-sp";
    cfg.net_charge = 1;
    cfg.multiplicity = 2;
    cfg.n_roots = 1;
    cfg.clamped_bo = 0;
    cfg.enable_neo_fci = 1;
    aim_fci_result res;
    memset(&res, 0, sizeof(res));
    if (!expect(aim_run_fci(ctx, 2, Z, m, xyz, &cfg, &res) == AIM_OK && res.mc_state && res.energies_ha, "run the NEO-FCI of HD+ (H and D quantum, lab-pinned)")) return 1;
    const double E0 = res.energies_ha[0];

    /* the exact pair sectors of the ground state are attached to the marginal species */
    aim_mc_species_info si;
    size_t nv = 0;
    int32_t na = 0, nb = 0;
    size_t nv_h = 0, nv_d = 0, nv_hd = 0;
    expect(aim_mc_state_get_species_ea_2rdm(res.mc_state, 0, &si, 0u, NULL, &nv_h) == AIM_OK && aim_mc_state_get_species_ea_2rdm(res.mc_state, 1, &si, 0u, NULL, &nv_d) == AIM_OK &&
           aim_mc_state_get_species_pair_2rdm(res.mc_state, 0, 1, &na, &nb, 0u, NULL, &nv_hd) == AIM_OK && nv_h > 0u && nv_d > 0u && nv_hd == (size_t)na * (size_t)nb * (size_t)na * (size_t)nb,
           "the NEO-FCI state carries the electron-H, electron-D and H-D pair tensors");
    (void)nv;

    char desc_text[1024], desc_path[1024], sha[65] = {0};
    snprintf(desc_text, sizeof(desc_text),
             "state = HD+ NEO-FCI ground state\nprogram = aim_run_fci\nelectron_basis = sto-3g\nnuclear_basis = prot-sp\nZ = 1 1\nmass_me = %.12f %.12f\n"
             "xyz_bohr = 0 0 -1 0 0 1\nnet_charge = 1\nmultiplicity = 2\nclamped_bo = 0\nenable_neo_fci = 1\nE0_ha = %.12f\nTe_ha = %.12f\nTn_ha = %.12f %.12f\n",
             m[0], m[1], E0, res.electronic_kinetic_ha, res.nuclear_species_kinetic_ha[0], res.nuclear_species_kinetic_ha[1]);
    expect(write_descriptor("neo_fci_hdplus", desc_text, desc_path, sizeof(desc_path), sha), "write the state descriptor");

    aim_legacy_mc_iqa_options o;
    aim_basin_flow_options pf;
    fill_options(&o, &pf);
    o.has_reference_energy = 1;
    o.reference_energy_ha = E0;
    o.provenance_program = "aim (aim_run_fci)";
    o.provenance_method = "NEO-FCI, exact tensor product of one electron and two distinguishable quantum nuclei (H, D), sto-3g electrons, prot-sp nuclei, nonrelativistic Coulomb, lab-pinned body frame";
    o.provenance_file = desc_path;
    o.provenance_sha256 = sha;
    aim_legacy_mc_iqa_result r;
    int32_t rc = aim_legacy_reconcile_mc_iqa(1, ctx, res.mc_state, &o, &r);
    expect(rc == AIM_OK, "the comparator runs on the NEO-FCI state");
    if (rc != AIM_OK) {
        fprintf(stderr, "refusal %s: %s\n", r.refusal_code, r.refusal_reason);
        aim_legacy_mc_iqa_result_free(&r);
        aim_fci_result_free(&res);
        return 1;
    }
    print_table("HD+ NEO-FCI", &r);
    check_common(&r, closure_gate());

    expect(r.n_basins == 2 && r.n_components == 3 && r.n_sectors == 6, "two basins, three components (e, H, D), six sectors");
    expect(strcmp(r.components[0].symbol, "e") == 0 && strcmp(r.components[1].symbol, "H") == 0 && strcmp(r.components[2].symbol, "D") == 0, "the components are e, H, D");
    expect(r.components[1].statistics_declared == AIM_MC_FERMION && r.components[2].statistics_declared == AIM_MC_BOSON, "the declared statistics are recorded per component (H fermion, D boson)");
    expect(strstr(r.components[1].statistics_used, "one particle") != NULL && strstr(r.components[2].statistics_used, "BOSON") != NULL, "the exchange structure used is recorded per component");
    /* exact pair densities: the three inter-component sectors are exact tensors with a nonzero correlation part */
    int n_tensor = 0;
    for (int s = 0; s < r.n_sectors; ++s) {
        const aim_legacy_mc_iqa_sector *S = &r.sectors[s];
        if (S->k != S->l) {
            n_tensor += (S->pair_source == AIM_LEGACY_MC_IQA_PAIR_EXACT_TENSOR);
            expect(S->V_xc_ha < -1e-4, "the correlation part rho_c,kl of an exact pair density between the components is nonzero (it lowers the energy)");
        } else {
            expect(S->pair_source == AIM_LEGACY_MC_IQA_PAIR_ZERO_BY_COUNT && fabs(S->V_cl_ha + S->V_xc_ha) < 1e-11,
                   "a one-particle component has rho^(2)_kk = 0: classical self-interaction and xc cancel exactly");
        }
    }
    expect(n_tensor == 3, "the electron-H, electron-D and H-D sectors use the exact tensors of the NEO-FCI state");
    /* the analytic molecular sectors rebuild the energy of the CI eigenvalue to rounding: the tensors are the state's own */
    expect(fabs(r.E_reference_analytic_ha - E0) < 1e-8, "the analytic molecular sum of the one-body and exact pair integrals equals the NEO-FCI eigenvalue");
    /* the canonical basin interaction energies of the same basins: the totals agree, the rows differ by the surface term of the two assignments */
    check_canonical_bie(&r, closure_gate());
    /* the same basins as AIM's own Gamma_MC integration */
    aim_mc_basin_result mb[8];
    aim_mc_report mrep;
    int32_t brc = aim_mc_integrate_basins(ctx, res.mc_state, NULL, NULL, 8, mb, &mrep);
    expect(brc == AIM_OK && mrep.n_basins == r.n_basins, "aim_mc_integrate_basins finds the same number of basins");
    for (int b = 0; b < r.n_basins && b < mrep.n_basins; ++b) {
        double d2 = 0.0;
        for (int d = 0; d < 3; ++d) d2 += (mb[b].attractor_xyz[d] - r.basins[b].attractor_xyz[d]) * (mb[b].attractor_xyz[d] - r.basins[b].attractor_xyz[d]);
        expect(d2 < 1e-12, "the attractor of every basin is the one aim_mc_integrate_basins uses");
        for (int c = 0; c < r.n_components; ++c)
            expect(fabs(mb[b].species[c].N_s - r.basins[b].N[c]) < 2e-4 + 1e-4 * fabs(r.basins[b].N[c]) &&
                   fabs(mb[b].species[c].G_s - r.basins[b].T_gradient[c]) < 5e-5 && fabs(mb[b].species[c].K_s - r.basins[b].T_laplacian[c]) < 5e-5,
                   "the populations and both kinetic forms of every component agree with AIM's multicomponent basin integrals");
    }
    export_tables("neo_fci_hdplus", &r, res.root_wfn[0], "HD+ NEO-FCI");
    drop_descriptor(desc_path);
    aim_legacy_mc_iqa_result_free(&r);
    aim_fci_result_free(&res);
    return g_fail;
}

static double gaussian_pair(double p, double q, double R)
{
    const double pi = 3.14159265358979323846;
    const double k = sqrt(p * q / (p + q));
    return pow(pi / p, 1.5) * pow(pi / q, 1.5) * (R < 1e-12 ? 2.0 * k / sqrt(pi) : erf(k * R) / R);
}

static int test_neo_hf(aim_ctx *ctx)
{
    const char *path = AIM_SOURCE_DIR "/tests/data/hdp_mc_species.wfx";
    int32_t st = AIM_OK;
    aim_mc_state *mc = aim_mc_state_load_file(path, &st);
    if (!expect(mc != NULL && st == AIM_OK, "load the HD+ Hartree-product fixture")) return 1;
    char sha[65] = {0};
    expect(aim_sha256_file_hex(path, sha) == 0, "SHA-256 of the fixture");
    aim_legacy_mc_iqa_options o;
    aim_basin_flow_options pf;
    fill_options(&o, &pf);
    o.declare_hartree_product = 1;
    o.provenance_program = "AIM test fixture (a model state, not a host calculation)";
    o.provenance_method = "NEO-HF-like Hartree product: one electron orbital and one orbital per distinguishable quantum nucleus (H, D); the pair sectors without data are declared products";
    o.provenance_file = "tests/data/hdp_mc_species.wfx";
    o.provenance_sha256 = sha;
    aim_legacy_mc_iqa_result r;
    int32_t rc = aim_legacy_reconcile_mc_iqa(1, ctx, mc, &o, &r);
    expect(rc == AIM_OK, "the comparator runs on the Hartree-product state");
    if (rc != AIM_OK) {
        fprintf(stderr, "refusal %s: %s\n", r.refusal_code, r.refusal_reason);
        aim_legacy_mc_iqa_result_free(&r);
        aim_mc_state_destroy(mc);
        return 1;
    }
    print_table("HD+ Hartree product (NEO-HF)", &r);
    check_common(&r, closure_gate());
    /* closed forms of the fixture's Gaussians: the pair energy of two s Gaussians exp(-p |r - A|^2), exp(-q |r - B|^2) is
     * (pi/p)^(3/2) (pi/q)^(3/2) erf(sqrt(p q / (p + q)) R) / R, and 2 sqrt(p q / (p + q) / pi) times the prefactor at R = 0 */
    {
        const double pi = 3.14159265358979323846;
        const double c0 = 3.2340430079785204e-01, pe = 0.65, cH = 3.3902176649900611e+00 * 3.3902176649900611e+00, aH = 8.0, cD = 2.1115047051914178e+01, aD = 12.0;
        const double pr[3] = {c0 * c0, c0 * c0, 2.0 * c0 * c0 * exp(-pe * 2.0)}, xc[3] = {-1.0, 1.0, 0.0};
        double eH = 0.0, eD = 0.0;
        for (int i = 0; i < 3; ++i) {
            eH += pr[i] * cH * gaussian_pair(2.0 * pe, 2.0 * aH, fabs(xc[i] + 1.0));
            eD += pr[i] * cD * gaussian_pair(2.0 * pe, 2.0 * aD, fabs(xc[i] - 1.0));
        }
        eH = -eH;
        eD = -eD;
        const double hd = cH * cD * gaussian_pair(2.0 * aH, 2.0 * aD, 2.0);
        (void)pi;
        int found = 0;
        for (int s = 0; s < r.n_sectors; ++s) {
            const aim_legacy_mc_iqa_sector *S = &r.sectors[s];
            if (strcmp(S->label, "e.H") == 0) { expect(fabs(S->V_reference_ha - eH) < 1e-9, "analytic e-H pair energy equals the closed form of the fixture"); ++found; }
            if (strcmp(S->label, "e.D") == 0) { expect(fabs(S->V_reference_ha - eD) < 1e-9, "analytic e-D pair energy equals the closed form of the fixture"); ++found; }
            if (strcmp(S->label, "H.D") == 0) { expect(fabs(S->V_reference_ha - hd) < 1e-9, "analytic H-D pair energy equals the closed form of the fixture"); ++found; }
        }
        expect(found == 3, "the three inter-component sectors of the fixture are present");
    }
    for (int s = 0; s < r.n_sectors; ++s) {
        const aim_legacy_mc_iqa_sector *S = &r.sectors[s];
        if (S->k == S->l) expect(S->pair_source == AIM_LEGACY_MC_IQA_PAIR_ZERO_BY_COUNT, "a one-particle component has no same-component exchange: rho_xc = -rho rho");
        else {
            /* distinguishable Hartree-product nuclei: rho_c,kl = 0 between the components */
            expect(fabs(S->V_xc_ha) < 1e-8, "a Hartree product has rho_c,kl = 0: the inter-component correlation part vanishes");
            expect(S->pair_source == AIM_LEGACY_MC_IQA_PAIR_HARTREE_PRODUCT || (strcmp(S->label, "e.H") == 0 && S->pair_source == AIM_LEGACY_MC_IQA_PAIR_EXACT_TENSOR),
                   "the product is declared where the file has no tensor and taken from the file's own product tensor where it has one");
        }
    }
    expect(strstr(r.components[2].statistics_used, "BOSON") != NULL, "the deuteron's declared boson statistics is recorded");
    check_canonical_bie(&r, closure_gate());
    aim_wfn *ew = aim_wfn_load_wfx(path, &st);
    export_tables("neo_hf_hdplus_product", &r, ew, "HD+ Hartree product");
    if (ew) aim_wfn_destroy(ew);
    aim_legacy_mc_iqa_result_free(&r);
    aim_mc_state_destroy(mc);
    return g_fail;
}

/* The DIRAC-NEO H2 of the repository (Levy-Leblond electrons, two of them in one determinant, one quantum proton and one classical): a state with a classical
 * charge beside a quantum species, whose product the file declares (<Model> NEO-HF). Its total is the host's. */
static int test_neo_hf_ll(aim_ctx *ctx)
{
    const char *path = AIM_SOURCE_DIR "/tests/data/neo_h2_ll.wfx";
    int32_t st = AIM_OK;
    aim_mc_state *mc = aim_mc_state_load_file(path, &st);
    if (!expect(mc != NULL && st == AIM_OK, "load the DIRAC-NEO H2 fixture")) return 1;
    char sha[65] = {0};
    expect(aim_sha256_file_hex(path, sha) == 0, "SHA-256 of the fixture");
    aim_legacy_mc_iqa_options o;
    aim_basin_flow_options pf;
    fill_options(&o, &pf);
    o.has_reference_energy = 1;
    o.reference_energy_ha = -1.012692974130; /* E(total) of DIRAC, the title of the file */
    o.provenance_program = "DIRAC-NEO (tests/data/neo_h2_ll.wfx)";
    o.provenance_method = "NEO-HF, Levy-Leblond electrons, one quantum and one classical proton; the electron-proton sector is the product the file declares";
    o.provenance_file = "tests/data/neo_h2_ll.wfx";
    o.provenance_sha256 = sha;
    aim_legacy_mc_iqa_result r;
    int32_t rc = aim_legacy_reconcile_mc_iqa(1, ctx, mc, &o, &r);
    expect(rc == AIM_OK, "the comparator runs on the DIRAC-NEO H2");
    if (rc != AIM_OK) {
        fprintf(stderr, "refusal %s: %s\n", r.refusal_code, r.refusal_reason);
        aim_legacy_mc_iqa_result_free(&r);
        aim_mc_state_destroy(mc);
        return 1;
    }
    print_table("DIRAC-NEO H2 (NEO-HF, Levy-Leblond electrons)", &r);
    check_common(&r, closure_gate());
    expect(r.n_components == 2 && r.n_basins == 2 && r.n_classical == 1, "two components, two basins, one classical proton");
    expect(strstr(r.components[0].statistics_used, "determinant") != NULL, "the exchange of the two electrons is that of their determinant");
    expect(fabs(r.E_reference_analytic_ha - o.reference_energy_ha) < 1e-6, "the analytic molecular sum of the module is the energy DIRAC reports");
    check_canonical_bie(&r, closure_gate());
    aim_wfn *ew = aim_wfn_load_wfx(path, &st);
    export_tables("neo_hf_h2_dirac_neo", &r, ew, "DIRAC-NEO H2 (NEO-HF)");
    if (ew) aim_wfn_destroy(ew);
    aim_legacy_mc_iqa_result_free(&r);
    aim_mc_state_destroy(mc);
    return g_fail;
}

/* The electron orbital of the HD+ fixture with two light quantum species (masses 5 and 8): a Gamma_MC whose zero-flux surface cuts the
 * densities of the light species, so that the two forms of their kinetic energies differ by a visible amount. */
/* The two nuclei carry no charge in the electronic part of the file (their charge is the species'): the light species are the nuclei, and the state has no
 * classical point charge. A species lighter than 10 m_e replaces no nucleus of a file, so the charges of the nuclei would be counted twice. */
static int build_light_species_wfx(char *buf, size_t capacity)
{
    const double pi = 3.14159265358979323846;
    const double a1 = 1.5, a2 = 2.5;
    const double c1 = pow(2.0 * a1 / pi, 0.75), c2 = pow(2.0 * a2 / pi, 0.75);
    int n = snprintf(buf, capacity,
        "<Title>\n light-species Gamma_MC test state\n</Title>\n<Keywords>\n GTO\n</Keywords>\n"
        "<Number of Nuclei>\n 2\n</Number of Nuclei>\n<Number of Primitives>\n 2\n</Number of Primitives>\n"
        "<Number of Occupied Molecular Orbitals>\n 1\n</Number of Occupied Molecular Orbitals>\n<Number of Perturbations>\n 0\n</Number of Perturbations>\n"
        "<Net Charge>\n 1.0\n</Net Charge>\n<Number of Electrons>\n 1\n</Number of Electrons>\n<Number of Alpha Electrons>\n 1\n</Number of Alpha Electrons>\n"
        "<Number of Beta Electrons>\n 0\n</Number of Beta Electrons>\n<Electronic Spin Multiplicity>\n 2\n</Electronic Spin Multiplicity>\n"
        "<Nuclear Names>\n H1\n H2\n</Nuclear Names>\n<Atomic Numbers>\n 1\n 1\n</Atomic Numbers>\n<Nuclear Charges>\n 0.0\n 0.0\n</Nuclear Charges>\n"
        "<Nuclear Cartesian Coordinates>\n -1.0 0.0 0.0\n  1.0 0.0 0.0\n</Nuclear Cartesian Coordinates>\n"
        "<Primitive Centers>\n 1 2\n</Primitive Centers>\n<Primitive Types>\n 1 1\n</Primitive Types>\n"
        "<Primitive Exponents>\n 6.5000000000000002e-01 6.5000000000000002e-01\n</Primitive Exponents>\n"
        "<Molecular Orbital Occupation Numbers>\n 1.0\n</Molecular Orbital Occupation Numbers>\n<Molecular Orbital Energies>\n -5.0e-01\n</Molecular Orbital Energies>\n"
        "<Molecular Orbital Spin Types>\n Alpha\n</Molecular Orbital Spin Types>\n"
        "<Molecular Orbital Primitive Coefficients>\n<MO Number>\n 1\n</MO Number>\n 3.2340430079785204e-01 3.2340430079785204e-01\n</Molecular Orbital Primitive Coefficients>\n"
        "<Non-BO Quantum Species>\n<Number of Quantum Species>\n 2\n</Number of Quantum Species>\n<Coordinate Frame>\n body_frame\n</Coordinate Frame>\n"
        "<RDM Normalization>\n PARTICLE_COUNTING\n</RDM Normalization>\n"
        "<Quantum Species>\n<Species Symbol>\n mA\n</Species Symbol>\n<Species Mass Me>\n 5.0\n</Species Mass Me>\n<Species Charge>\n 1.0\n</Species Charge>\n"
        "<Species Spin>\n 0.5\n</Species Spin>\n<Species Statistics>\n DISTINGUISHABLE\n</Species Statistics>\n<Species Particle Count>\n 1.0\n</Species Particle Count>\n"
        "<Species Number of Primitives>\n 1\n</Species Number of Primitives>\n<Species Primitive Centers>\n -1.0 0.0 0.0\n</Species Primitive Centers>\n"
        "<Species Primitive Types>\n 1\n</Species Primitive Types>\n<Species Primitive Exponents>\n %.16e\n</Species Primitive Exponents>\n"
        "<Species Natural Orbitals Count>\n 1\n</Species Natural Orbitals Count>\n<Species Natural Orbital Occupations>\n 1.0\n</Species Natural Orbital Occupations>\n"
        "<Species Natural Orbital Coefficients>\n %.16e\n</Species Natural Orbital Coefficients>\n</Quantum Species>\n"
        "<Quantum Species>\n<Species Symbol>\n mB\n</Species Symbol>\n<Species Mass Me>\n 8.0\n</Species Mass Me>\n<Species Charge>\n 1.0\n</Species Charge>\n"
        "<Species Spin>\n 0.5\n</Species Spin>\n<Species Statistics>\n DISTINGUISHABLE\n</Species Statistics>\n<Species Particle Count>\n 1.0\n</Species Particle Count>\n"
        "<Species Number of Primitives>\n 1\n</Species Number of Primitives>\n<Species Primitive Centers>\n 1.0 0.0 0.0\n</Species Primitive Centers>\n"
        "<Species Primitive Types>\n 1\n</Species Primitive Types>\n<Species Primitive Exponents>\n %.16e\n</Species Primitive Exponents>\n"
        "<Species Natural Orbitals Count>\n 1\n</Species Natural Orbitals Count>\n<Species Natural Orbital Occupations>\n 1.0\n</Species Natural Orbital Occupations>\n"
        "<Species Natural Orbital Coefficients>\n %.16e\n</Species Natural Orbital Coefficients>\n</Quantum Species>\n"
        "</Non-BO Quantum Species>\n<End of WFX File>\n", a1, c1, a2, c2);
    return n > 0 && (size_t)n < capacity;
}

static int test_kinetic_forms(aim_ctx *ctx)
{
    char text[8192];
    if (!expect(build_light_species_wfx(text, sizeof(text)), "build the light-species state")) return 1;
    int32_t st = AIM_OK;
    aim_mc_state *mc = aim_mc_state_load_buffer(text, strlen(text), &st);
    if (!expect(mc != NULL && st == AIM_OK, "load the light-species state")) return 1;
    char desc_path[1024], sha[65] = {0};
    expect(write_descriptor("kinetic_forms_light_species", text, desc_path, sizeof(desc_path), sha), "write the state descriptor (the WFX text of the state)");
    aim_legacy_mc_iqa_options o;
    aim_basin_flow_options pf;
    fill_options(&o, &pf);
    pf.population_tolerance = 1e-3; /* the kinetic forms are one-body integrals: the pair cloud may be coarse here */
    o.declare_hartree_product = 1;
    o.provenance_program = "AIM test state (model, written by the test)";
    o.provenance_method = "Hartree product of one electron orbital and two light distinguishable species (masses 5 and 8 m_e); pair sectors declared products";
    o.provenance_file = desc_path;
    o.provenance_sha256 = sha;
    aim_legacy_mc_iqa_result r;
    int32_t rc = aim_legacy_reconcile_mc_iqa(1, ctx, mc, &o, &r);
    expect(rc == AIM_OK, "the comparator runs on the light-species state");
    if (rc != AIM_OK) {
        fprintf(stderr, "refusal %s: %s\n", r.refusal_code, r.refusal_reason);
        aim_legacy_mc_iqa_result_free(&r);
        aim_mc_state_destroy(mc);
        return 1;
    }
    print_table("light species (kinetic forms)", &r);
    check_common(&r, 2.5e-3);
    expect(r.n_basins == 2 && r.n_components == 3, "two basins, three components");
    double max_form = 0.0;
    for (int c = 0; c < r.n_components; ++c) {
        double over_basins = 0.0;
        for (int b = 0; b < r.n_basins; ++b) {
            over_basins += r.basins[b].T_form_difference[c];
            if (fabs(r.basins[b].T_form_difference[c]) > max_form) max_form = fabs(r.basins[b].T_form_difference[c]);
        }
        /* the integral of the Laplacian of a density over the whole space vanishes: a component's two forms agree in the sum over the basins */
        expect(fabs(over_basins) < 2e-6, "a component's two kinetic forms agree in the sum over all the basins (the integral of its Laplacian vanishes)");
        printf("   component %s: T_gradient - T_laplacian per basin = %+.6e %+.6e (sum over the basins %+.2e)\n", r.components[c].symbol, r.basins[0].T_form_difference[c],
               r.basins[1].T_form_difference[c], over_basins);
    }
    expect(max_form > 1e-5, "the per-component forms differ on a basin where the zero-flux surface cuts the density of a light species");
    for (int b = 0; b < r.n_basins; ++b)
        expect(fabs(r.basins[b].T_sum_rule_residual_ha) < 2e-6, "but their sum over the components agrees on every basin: the zero flux of Gamma_MC");
    int32_t st_ew = AIM_OK;
    aim_wfn *ew = desc_path[0] ? aim_wfn_load_wfx(desc_path, &st_ew) : NULL; /* the electron orbital of the descriptor, the project's molecule for the AIM-H5 table */
    export_tables("kinetic_forms_light_species", &r, ew, "light species");
    if (ew) aim_wfn_destroy(ew);
    drop_descriptor(desc_path);
    aim_legacy_mc_iqa_result_free(&r);
    aim_mc_state_destroy(mc);
    return g_fail;
}

/* a single component: the two electrons of a model HeH+ in one doubly occupied orbital (a single determinant), classical nuclei */
static const double k_heh_z[2] = {2.0, 1.0};
static const double k_heh_xyz[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 1.46};
static const int32_t k_heh_sh_atom[3] = {0, 0, 1}, k_heh_sh_l[3] = {0, 0, 0}, k_heh_sh_n[3] = {1, 1, 1};
static const double k_heh_exps[3] = {3.2, 0.7, 1.0}, k_heh_cfs[3] = {1.0, 1.0, 1.0};

static aim_wfn *make_heh_plus(double c_out[3])
{
    static const double occ[1] = {2.0};
    double raw[3] = {0.7, 0.1, 0.7};
    aim_wfn *w0 = aim_wfn_create_gto(2, k_heh_z, k_heh_xyz, 3, k_heh_sh_atom, k_heh_sh_l, k_heh_sh_n, k_heh_exps, k_heh_cfs, 0, 1, 1, occ, raw);
    if (!w0) return NULL;
    double S[9];
    if (aim_md_int1e(w0, S, NULL, NULL) != AIM_OK) { aim_wfn_destroy(w0); return NULL; }
    aim_wfn_destroy(w0);
    double n2 = 0.0;
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) n2 += raw[i] * S[3 * i + j] * raw[j];
    for (int i = 0; i < 3; ++i) { raw[i] /= sqrt(n2); c_out[i] = raw[i]; }
    aim_wfn *w = aim_wfn_create_gto(2, k_heh_z, k_heh_xyz, 3, k_heh_sh_atom, k_heh_sh_l, k_heh_sh_n, k_heh_exps, k_heh_cfs, 0, 1, 1, occ, raw);
    if (w && aim_wfn_set_rhf_exchange_cumulant(w) != AIM_OK) { aim_wfn_destroy(w); return NULL; }
    return w;
}

/* the energy of the determinant by AIM's own one- and two-electron integrals: 2 <c|h|c> + (cc|cc) + Z_a Z_b / R */
static double heh_determinant_energy(aim_ctx *ctx, const aim_wfn *w, const double c[3])
{
    double S[9], T[9], V[9];
    double *eri = (double *)calloc(81, sizeof(double));
    aim_ints *ints = aim_ints_create(w);
    double e = NAN;
    if (eri && ints && aim_md_int1e(w, S, T, V) == AIM_OK && aim_ints_eri_dense(ctx, ints, AIM_INTS_TAU_DEFAULT, eri, NULL) == AIM_OK) {
        double h = 0.0, g = 0.0;
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) h += c[i] * c[j] * (T[3 * i + j] + V[3 * i + j]);
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) for (int k = 0; k < 3; ++k) for (int l = 0; l < 3; ++l)
            g += c[i] * c[j] * c[k] * c[l] * eri[((i * 3 + j) * 3 + k) * 3 + l];
        e = 2.0 * h + g + k_heh_z[0] * k_heh_z[1] / fabs(k_heh_xyz[5] - k_heh_xyz[2]);
    }
    aim_ints_destroy(ints);
    free(eri);
    return e;
}

static int test_single_component(aim_ctx *ctx)
{
    double c[3] = {0, 0, 0};
    aim_wfn *w = make_heh_plus(c);
    if (!expect(w != NULL, "create the model HeH+ determinant")) return 1;
    int32_t rc = AIM_OK;
    aim_mc_state *mc = aim_mc_state_create("body_frame", AIM_MC_NORM_PARTICLE_COUNTING, &rc);
    if (!expect(mc && rc == AIM_OK && aim_mc_state_attach_electrons_wfn(mc, w) == AIM_OK, "a state of one component: the electrons")) return 1;
    const double E_det = heh_determinant_energy(ctx, w, c);
    expect(isfinite(E_det), "the energy of the determinant from AIM's own integrals");

    char desc_text[1024], desc_path[1024], sha[65] = {0};
    snprintf(desc_text, sizeof(desc_text),
             "state = model HeH+ closed-shell single determinant\nprogram = aim_wfn_create_gto\nZ = 2 1\nxyz_bohr = 0 0 0 0 0 1.46\nshell_exponents = 3.2 0.7 1.0 (s, atoms 0 0 1)\n"
             "orbital = one doubly occupied orbital, coefficients %.12f %.12f %.12f\nE_det_ha = %.12f\n", c[0], c[1], c[2], E_det);
    expect(write_descriptor("single_component_heh_plus", desc_text, desc_path, sizeof(desc_path), sha), "write the state descriptor");

    /* AIM's own canonical basin interaction energies (punctured Maxwell) of the same two basins, nuclear basins in atom order */
    aim_atom_result atoms[2];
    memset(atoms, 0, sizeof(atoms));
    for (int a = 0; a < 2; ++a) {
        const int32_t arc = aim_integrate_atom_adaptive(ctx, w, a, 5e-3, 1e-2, 200, 1, &atoms[a], NULL);
        expect(arc == AIM_OK || arc == AIM_ERR_CONVERGE, "the canonical basin interaction energy of each nucleus");
    }
    const double bie_rows[2] = {atoms[0].E_BIE, atoms[1].E_BIE};

    aim_legacy_mc_iqa_options o;
    aim_basin_flow_options pf;
    fill_options(&o, &pf);
    o.has_reference_energy = 1;
    o.reference_energy_ha = E_det;
    o.n_bie = 2;
    o.bie_energy_ha = bie_rows;
    o.provenance_program = "aim (aim_wfn_create_gto, in-process)";
    o.provenance_method = "closed-shell single determinant (one doubly occupied orbital) of a model HeH+, the electrons as the only component, classical point nuclei";
    o.provenance_file = desc_path;
    o.provenance_sha256 = sha;
    aim_legacy_mc_iqa_result r;
    rc = aim_legacy_reconcile_mc_iqa(1, ctx, mc, &o, &r);
    expect(rc == AIM_OK, "the comparator runs on a single component");
    if (rc != AIM_OK) {
        fprintf(stderr, "status %d refusal %s: %s\n", (int)rc, r.refusal_code, r.refusal_reason);
        if (r.basins) print_table("HeH+ single component (not converged)", &r);
        aim_legacy_mc_iqa_result_free(&r);
        return 1;
    }
    print_table("HeH+ single component", &r);
    check_common(&r, closure_gate());
    expect(r.n_components == 1 && r.n_basins == 2 && r.n_classical == 2, "one component, two basins, the two nuclei as classical point charges");
    expect(strstr(r.components[0].statistics_used, "determinant") != NULL, "the exchange used is that of the determinant of the occupied orbital");
    expect(fabs(r.E_reference_analytic_ha - E_det) < 1e-8, "the analytic molecular sum of the module equals the energy of the determinant from AIM's own integrals");
    /* the exchange of a single doubly occupied orbital: rho_xc = -rho rho / 2, so V_xc = -V_cl / 2 in every block */
    for (int p = 0; p < 2; ++p)
        for (int q = 0; q < 2; ++q) {
            const aim_legacy_mc_iqa_pair *P = &r.pairs[p * 2 + q];
            expect(fabs(P->V_xc_ha + 0.5 * P->V_cl_intra_component_ha) < 1e-6 * (1.0 + fabs(P->V_cl_intra_component_ha)), "a single doubly occupied orbital: V_xc(p,q) = -V_cl(p,q) / 2");
        }
    /* the limit is the Oviedo comparator: feed the same E_intra and E_inter into aim_legacy_reconcile_oviedo */
    double e_intra[2], e_inter[4];
    for (int p = 0; p < 2; ++p) {
        e_intra[p] = r.basins[p].E_intra_ha;
        for (int q = 0; q < 2; ++q) e_inter[2 * p + q] = (p == q) ? 0.0 : r.pairs[p * 2 + q].E_inter_symmetric_ha;
    }
    aim_legacy_oviedo_reconcile ov[2];
    expect(aim_legacy_reconcile_oviedo(1, 2, atoms, e_intra, e_inter, ov) == AIM_OK, "the existing Oviedo comparator accepts the MC-IQA tables of the single component");
    double s_eff = 0.0, s_bie = 0.0;
    for (int a = 0; a < 2; ++a) {
        expect(fabs(ov[a].E_self_oviedo - r.basins[a].E_intra_ha) < 1e-13 && fabs(ov[a].E_eff_oviedo - r.basins[a].E_effective_ha) < 1e-12,
               "the single-component MC-IQA reproduces the Oviedo E_self and E_eff = E_self + 1/2 sum V_inter exactly");
        printf("   basin %d: E_eff (Oviedo comparator) %+.9f  canonical BIE %+.9f  dV_surf %+.3e\n", a, ov[a].E_eff_oviedo, ov[a].E_bie_canonical, ov[a].dV_maxwell_surface);
        expect(fabs(r.basins[a].E_bie_supplied_ha - atoms[a].E_BIE) < 1e-15 && fabs(r.basins[a].E_effective_minus_bie_supplied_ha - ov[a].dV_maxwell_surface) < 1e-12,
               "the comparator's own canonical-BIE column and difference are those of aim_legacy_reconcile_oviedo");
        s_eff += ov[a].E_eff_oviedo;
        s_bie += atoms[a].E_BIE;
    }
    /* the canonical rows come from aim_integrate_atom_adaptive at the loose tolerances of the legacy-wall test: their total is good to a few 1e-3 */
    expect(fabs(s_eff - s_bie) < 4e-3, "the molecular total of the Oviedo half-sums matches the canonical BIE total on the same basins");
    expect(fabs(s_bie - E_det) < 4e-3, "the canonical BIE total of the same basins is the energy of the determinant");
    /* the canonical rows of aim_mc_integrate_bie on the same two basins: the same rows as aim_integrate_atom_adaptive (which ran at the loose tolerances
     * above), and the same surface term dV_surf of the Oviedo comparator */
    check_canonical_bie(&r, closure_gate());
    for (int a = 0; a < 2; ++a) {
        expect(r.basins[a].bie_basin_index >= 0 && fabs(r.basins[a].E_bie_ha - atoms[a].E_BIE) < 4e-3,
               "the canonical row of aim_mc_integrate_bie is that of aim_integrate_atom_adaptive on the same basin, to the loose tolerance of the latter");
        expect(fabs(r.basins[a].E_effective_minus_bie_ha - ov[a].dV_maxwell_surface) < 4e-3,
               "E_effective - E_BIE of the canonical route is the surface term dV_surf of the Oviedo comparator");
        printf("   basin %d: E_eff - E_BIE (aim_mc_integrate_bie) %+.9f  dV_surf (Oviedo comparator) %+.9f\n", a, r.basins[a].E_effective_minus_bie_ha,
               ov[a].dV_maxwell_surface);
    }
    printf("   sum E_eff %+.9f, sum canonical BIE %+.9f, E_det %+.9f\n", s_eff, s_bie, E_det);
    export_tables("single_component_heh_plus", &r, w, "HeH+ single component");
    drop_descriptor(desc_path);
    aim_legacy_mc_iqa_result_free(&r);
    aim_mc_state_destroy(mc);
    aim_wfn_destroy(w);
    return g_fail;
}

#endif /* AIM_ENABLE_LEGACY_LITERATURE */

int main(int argc, char **argv)
{
#ifndef AIM_ENABLE_LEGACY_LITERATURE
    (void)argc; (void)argv;
    const int rc_wall = expect(aim_has_legacy_literature() == 0, "legacy wall disabled") ? 0 : 1;
    aim_test_skip("MC-IQA comparator not built: AIM_ENABLE_LEGACY_LITERATURE is OFF (configure with -DAIM_ENABLE_LEGACY_LITERATURE=ON)");
    return aim_test_status(rc_wall);
#else
    const char *which = argc > 1 ? argv[1] : "all";
    if (!expect(aim_has_legacy_literature() == 1, "the opt-in literature comparison build must expose its API")) return 1;
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!expect(ctx != NULL, "create the context")) return 1;
    const int all = strcmp(which, "all") == 0;
    if (all || strcmp(which, "refusals") == 0) test_refusals(ctx);
    if (all || strcmp(which, "neo_fci") == 0) test_neo_fci(ctx);
    if (all || strcmp(which, "neo_hf") == 0) test_neo_hf(ctx);
    if (all || strcmp(which, "neo_hf_ll") == 0) test_neo_hf_ll(ctx);
    if (all || strcmp(which, "single_component") == 0) test_single_component(ctx);
    if (all || strcmp(which, "kinetic_forms") == 0) test_kinetic_forms(ctx);
    aim_ctx_destroy(ctx);
    if (g_fail) {
        fprintf(stderr, "%d check(s) failed\n", g_fail);
        return 1;
    }
    printf("PASS: legacy MC-IQA comparator (%s)\n", which);
    return 0;
#endif
}
