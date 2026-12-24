/*
 * test_theory_cell.c -- the theory stamp: the cell of a state and the chain of limits that reach it, from records only
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * CONVENTIONS.md 4.13. A state is stamped from the records its host wrote, and a coordinate that no record states is
 * "unrecorded". The cases:
 *   - fixtures of every kind that tests/data holds: a bare scalar export, Kohn-Sham with the functional definition, Kohn-Sham
 *     declared unavailable, an ECP, a four-component DCB state, an X2C state, a multicomponent state with quantum nuclei;
 *   - hand-written record sets for what no fixture reaches in this base: the coupled-cluster density kinds, a
 *     four-component state with quantum species (the Gamma_MC^rel corner), the cumulant, London orbitals, a scaled c, the
 *     time coordinate, the approximation of the two-electron operator;
 *   - the rules that never read a label (a DCB label without the retardation record does not state Breit), that never
 *     read a converter default, and that never claim a Gamma_MC^rel basin (partition is the field that the run used);
 *   - /aim/theory_cell written and read back, and, with the command-line program, the lines of aim inspect and
 *     aim verify --audit and the group that aim run writes.
 */

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif

#include "aim.h"
#include "aim_test_skip.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef AIM_CLI_BIN_PATH
#  ifdef _WIN32
#    define popen _popen
#    define pclose _pclose
#  endif
#endif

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

#define DATA AIM_SOURCE_DIR "/tests/data/"

static void path_in_build(char *out, size_t cap, const char *name)
{
    snprintf(out, cap, "%s/test_theory_cell_%s", AIM_BINARY_DIR, name);
}

/* the stamp of a fixture, through the container that its conversion makes; AIM_ERR_UNSUPPORTED without HDF5 */
static int32_t stamp_of(const char *fixture, const char *tag, aim_theory_cell *cell)
{
    char h5[1024];
    path_in_build(h5, sizeof(h5), tag);
    strncat(h5, ".aimh5", sizeof(h5) - strlen(h5) - 1u);
    remove(h5);
    char src[1024];
    snprintf(src, sizeof(src), "%s%s", DATA, fixture);
    int32_t rc = aim_convert_container(src, h5);
    if (rc == AIM_OK) rc = aim_h5_theory_cell(h5, cell);
    remove(h5);
    return rc;
}

/* the stamp of a fixture whose text is changed first: each `from[k]` is replaced by `to[k]` once (a NULL `from[k]` puts `to[k]`
 * before <End of WFX File>, or at the end of a file that has none), and the result is stamped through its container. A change
 * that does not apply is a failure of the test. Returns the status of the container's conversion or stamp. */
static int32_t stamp_of_variant(const char *fixture, int n_changes, const char *const *from, const char *const *to, const char *tag,
                                aim_theory_cell *cell)
{
    char src[1024], wfx[1024], h5[1024];
    snprintf(src, sizeof(src), "%s%s", DATA, fixture);
    path_in_build(wfx, sizeof(wfx), tag);
    strncat(wfx, ".wfx", sizeof(wfx) - strlen(wfx) - 1u);
    path_in_build(h5, sizeof(h5), tag);
    strncat(h5, ".aimh5", sizeof(h5) - strlen(h5) - 1u);
    FILE *in = fopen(src, "rb");
    if (!in) return AIM_ERR_IO;
    fseek(in, 0, SEEK_END);
    long size = ftell(in);
    fseek(in, 0, SEEK_SET);
    size_t cap = (size_t)size + 1u;
    for (int k = 0; k < n_changes; ++k) cap += strlen(to[k]);
    char *text = (char *)calloc(cap + 1u, 1u);
    if (!text || fread(text, 1u, (size_t)size, in) != (size_t)size) {
        fclose(in);
        free(text);
        return AIM_ERR_IO;
    }
    fclose(in);
    for (int k = 0; k < n_changes; ++k) {
        char *at = from[k] ? strstr(text, from[k]) : strstr(text, "<End of WFX File>");
        if (!at && !from[k]) at = text + strlen(text);
        CHECK(at != NULL, "the change %d of %s applies", k, fixture);
        if (!at) continue;
        const size_t cut = from[k] ? strlen(from[k]) : 0u;
        memmove(at + strlen(to[k]), at + cut, strlen(at + cut) + 1u);
        memcpy(at, to[k], strlen(to[k]));
    }
    FILE *out = fopen(wfx, "wb");
    int wrote = out && fwrite(text, 1u, strlen(text), out) == strlen(text);
    if (out) fclose(out);
    free(text);
    if (!wrote) return AIM_ERR_IO;
    remove(h5);
    int32_t rc = aim_convert_container(wfx, h5);
    if (rc == AIM_OK) rc = aim_h5_theory_cell(h5, cell);
    remove(h5);
    remove(wfx);
    return rc;
}

#define IS(field, text) (strcmp((field), (text)) == 0)
#define HAS(field, text) (strstr((field), (text)) != NULL)

/* the records of a nonrelativistic state of two electrons that has been read and states nothing else */
static void blank(aim_theory_records *r)
{
    memset(r, 0, sizeof(*r));
    r->readable = 1;
    r->has_four_component_flag = 1;
    r->has_spinor_flag = 1;
    r->n_electrons = 2;
    r->c_au = AIM_C_AU;
    r->c_declared = -1;
    r->native4c_gaunt = -1;
    r->native4c_retardation = -1;
    r->rank2_reconstruction = -1;
    r->active_orbitals = -1;
    r->full_orbitals = -1;
    r->active_electrons = -1;
    for (int k = 0; k < AIM_THEORY_SPECIES_MAX; ++k) {
        r->species_orbitals[k] = r->species_active_orbitals[k] = -1;
        r->species_particles[k] = r->species_active_particles[k] = -1;
    }
}

/* the record of the active space of quantum species k: orbitals, active orbitals, particles, active particles */
static void species_space(aim_theory_records *r, int k, int orbitals, int active_orbitals, int particles, int active_particles)
{
    r->species_orbitals[k] = orbitals;
    r->species_active_orbitals[k] = active_orbitals;
    r->species_particles[k] = particles;
    r->species_active_particles[k] = active_particles;
}

static void blank_4c(aim_theory_records *r)
{
    blank(r);
    r->is_four_component = 1;
    r->is_spinor = 1;
}

static aim_theory_cell classify(const aim_theory_records *r)
{
    aim_theory_cell c;
    memset(&c, 0, sizeof(c));
    CHECK(aim_theory_cell_classify(r, &c) == AIM_OK, "the evidence is classified");
    return c;
}

static void test_records_of_every_corner(void)
{
    aim_theory_records r;
    aim_theory_cell c;

    /* the nonrelativistic corner, stating nothing: unrecorded where nothing is stated, never a default */
    blank(&r);
    c = classify(&r);
    CHECK(IS(c.corner, "rho") && IS(c.picture, "nonrel"), "corner %s picture %s", c.corner, c.picture);
    CHECK(IS(c.pair_density, "unrecorded") && IS(c.method, "unrecorded"), "pair %s method %s", c.pair_density, c.method);
    CHECK(HAS(c.unrecorded, "coulomb") && HAS(c.unrecorded, "finite_nucleus") && HAS(c.unrecorded, "static_E") &&
          HAS(c.unrecorded, "static_B") && HAS(c.unrecorded, "ri_cholesky") && HAS(c.unrecorded, "qed_vp") &&
          HAS(c.unrecorded, "qed_se"), "unrecorded: %s", c.unrecorded);
    CHECK(!HAS(c.unrecorded, "gaunt") && !HAS(c.unrecorded, "breit") && !HAS(c.unrecorded, "ssss"),
          "the relativistic operators do not exist in the nonrelativistic picture: %s", c.unrecorded);
    CHECK(IS(c.terms, "none") && IS(c.time, "stationary") && IS(c.partition, "unrun") && IS(c.bie, "unrun"),
          "terms %s time %s partition %s bie %s", c.terms, c.time, c.partition, c.bie);
    CHECK(IS(c.chain_nuclei, "clamped(m->inf)") && IS(c.chain_c, "inf(nonrel)") && IS(c.chain_picture, "nonrel") &&
          IS(c.chain_ops, "unrecorded") && IS(c.chain_twoe, "unrecorded") && IS(c.chain_qed, "unrecorded") &&
          IS(c.chain_pair, "unrecorded") && IS(c.chain_time, "stationary"),
          "chain %s %s %s %s %s %s %s %s", c.chain_nuclei, c.chain_c, c.chain_picture, c.chain_ops, c.chain_twoe,
          c.chain_qed, c.chain_pair, c.chain_time);

    /* nothing was read */
    memset(&r, 0, sizeof(r));
    c = classify(&r);
    CHECK(IS(c.corner, "unrecorded") && IS(c.picture, "unrecorded") && IS(c.species, "unrecorded") &&
          HAS(c.unrecorded, "picture") && HAS(c.unrecorded, "species"), "an unreadable container: %s %s", c.corner, c.unrecorded);

    /* a four-component state: a DCB label does not state Breit, the GT bit states Gaunt, a zero SS bit states (SS|SS) off */
    blank_4c(&r);
    snprintf(r.hamiltonian, sizeof(r.hamiltonian), "4C-DCB");
    r.has_integral_classes = 1;
    r.integral_classes[0] = 1; r.integral_classes[1] = 1; r.integral_classes[2] = 0; r.integral_classes[3] = 1;
    c = classify(&r);
    CHECK(IS(c.corner, "j0") && IS(c.picture, "dirac_4c"), "corner %s picture %s", c.corner, c.picture);
    CHECK(HAS(c.terms, "coulomb") && HAS(c.terms, "gaunt") && !HAS(c.terms, "breit") && !HAS(c.terms, "ssss"),
          "terms %s: the label states nothing, the classes state Gaunt and no (SS|SS)", c.terms);
    CHECK(HAS(c.unrecorded, "breit") && !HAS(c.unrecorded, "ssss") && !HAS(c.unrecorded, "gaunt"),
          "Breit is unrecorded without the retardation record; (SS|SS) is recorded off: %s", c.unrecorded);
    CHECK(IS(c.chain_ops, "coulomb+gaunt?") && IS(c.chain_picture, "dirac_4c") && IS(c.chain_c, "physical"),
          "chain ops %s picture %s c %s", c.chain_ops, c.chain_picture, c.chain_c);
    r.native4c_gaunt = 1;
    r.native4c_retardation = 1;
    r.integral_classes[2] = 1;
    c = classify(&r);
    CHECK(HAS(c.terms, "breit") && HAS(c.terms, "ssss") && !HAS(c.unrecorded, "breit") && IS(c.chain_ops, "coulomb+gaunt+breit+ssss"),
          "the retardation record states Breit: terms %s ops %s", c.terms, c.chain_ops);

    /* no Gaunt, no Breit: the instantaneous Breit operator contains the Gaunt operator */
    blank_4c(&r);
    r.has_integral_classes = 1;
    r.integral_classes[0] = 1; r.integral_classes[1] = 1;
    c = classify(&r);
    CHECK(!HAS(c.terms, "gaunt") && !HAS(c.terms, "breit") && !HAS(c.unrecorded, "gaunt") && !HAS(c.unrecorded, "breit") &&
          IS(c.chain_ops, "coulomb"), "Dirac-Coulomb: terms %s unrecorded %s ops %s", c.terms, c.unrecorded, c.chain_ops);

    /* the corner follows the picture and the species: the four corners of the 2 x 2 table */
    blank_4c(&r);
    r.n_species = 1;
    snprintf(r.species_symbol[0], sizeof(r.species_symbol[0]), "p");
    r.species_mass_me[0] = 1836.15267;
    snprintf(r.species_statistics[0], sizeof(r.species_statistics[0]), "FERMION");
    c = classify(&r);
    CHECK(IS(c.corner, "gamma_mc_rel") && IS(c.picture, "dirac_4c"), "corner %s picture %s", c.corner, c.picture);
    CHECK(IS(c.species, "e:1:fermion,p:1836.153:fermion") && IS(c.chain_nuclei, "quantum(p)"), "species %s nuclei %s",
          c.species, c.chain_nuclei);
    /* the stamp designates Gamma_MC^rel and never claims that it was computed: a run that used J0_space says so */
    r.has_run = 1;
    snprintf(r.selector, sizeof(r.selector), "J0_space");
    snprintf(r.run_status, sizeof(r.run_status), "completed");
    snprintf(r.bie_status, sizeof(r.bie_status), "available");
    c = classify(&r);
    CHECK(IS(c.corner, "gamma_mc_rel") && IS(c.partition, "j0") && IS(c.bie, "available"),
          "designated %s, partitioned on %s, bie %s", c.corner, c.partition, c.bie);
    blank(&r);
    r.n_species = 2;
    snprintf(r.species_symbol[0], sizeof(r.species_symbol[0]), "H");
    snprintf(r.species_symbol[1], sizeof(r.species_symbol[1]), "D");
    r.species_mass_me[0] = 1836.15; r.species_mass_me[1] = 3670.48;
    snprintf(r.species_statistics[0], sizeof(r.species_statistics[0]), "FERMION");
    snprintf(r.species_statistics[1], sizeof(r.species_statistics[1]), "BOSON");
    r.has_run = 1;
    snprintf(r.selector, sizeof(r.selector), "rho");
    snprintf(r.run_status, sizeof(r.run_status), "completed");
    c = classify(&r);
    CHECK(IS(c.corner, "gamma_mc") && IS(c.partition, "rho") && IS(c.chain_nuclei, "quantum(H+D)") && HAS(c.species, "D:3670.48:boson"),
          "a state with quantum nuclei partitioned on rho: corner %s partition %s nuclei %s species %s", c.corner, c.partition,
          c.chain_nuclei, c.species);
    CHECK(IS(c.bie, "unrecorded"), "a run with no basin-energy status: %s", c.bie);
    r.run_status[0] = '\0';
    snprintf(r.run_status, sizeof(r.run_status), "refused");
    c = classify(&r);
    CHECK(IS(c.partition, "refused"), "a refused run: %s", c.partition);

    /* two-component pictures */
    blank(&r);
    r.is_spinor = 1;
    c = classify(&r);
    CHECK(IS(c.picture, "pauli_2c") && IS(c.corner, "rho") && IS(c.chain_c, "unrecorded") && HAS(c.unrecorded, "gaunt"),
          "a two-component spinor file: picture %s c %s", c.picture, c.chain_c);
    snprintf(r.hamiltonian, sizeof(r.hamiltonian), "2C-X2C");
    c = classify(&r);
    CHECK(IS(c.picture, "x2c_2c") && IS(c.chain_picture, "x2c_2c(O(a2Z2))") && IS(c.evidence, "picture:label") && IS(c.corner, "rho"),
          "X2C by its label: picture %s evidence %s corner %s", c.picture, c.evidence, c.corner);
    r.has_one_electron_operator = 1;
    r.x2c_bare_coulomb = 1;
    snprintf(r.nuclear_model, sizeof(r.nuclear_model), "GAUSSIAN");
    r.c_au = 137.035999;
    r.c_declared = 1;
    c = classify(&r);
    CHECK(IS(c.picture, "x2c_2c") && IS(c.evidence, "records") && HAS(c.terms, "coulomb") && HAS(c.terms, "finite_nucleus:gaussian") &&
          !HAS(c.unrecorded, "gaunt") && !HAS(c.unrecorded, "breit") && !HAS(c.unrecorded, "ssss") && IS(c.chain_c, "physical"),
          "X2C by its record: terms %s unrecorded %s c %s", c.terms, c.unrecorded, c.chain_c);
    blank(&r);
    snprintf(r.hamiltonian, sizeof(r.hamiltonian), "DKH2");
    c = classify(&r);
    CHECK(IS(c.picture, "other") && IS(c.chain_picture, "other(dkh)"), "a DKH label is outside the vocabulary: %s %s", c.picture,
          c.chain_picture);

    /* c: physical, scaled, undeclared, nonrelativistic */
    blank_4c(&r);
    r.c_au = 10.0;
    r.c_declared = 1;
    c = classify(&r);
    CHECK(IS(c.chain_c, "10(scaled)"), "scaled c: %s", c.chain_c);
    r.c_declared = 0;
    c = classify(&r);
    CHECK(IS(c.chain_c, "unrecorded"), "a c that the host never declared is not a record: %s", c.chain_c);
}

static void test_pair_density(void)
{
    aim_theory_records r;
    aim_theory_cell c;

    /* the coupled-cluster density kinds of the host: the one-particle density and nothing else */
    blank(&r);
    snprintf(r.rank1_kind, sizeof(r.rank1_kind), "CC_LAMBDA_UNRELAXED");
    snprintf(r.rank2_status, sizeof(r.rank2_status), "UNAVAILABLE");
    c = classify(&r);
    CHECK(IS(c.pair_density, "cc_1rdm_only") && IS(c.chain_pair, "cc_1rdm_only"), "CC_LAMBDA_UNRELAXED: %s %s", c.pair_density,
          c.chain_pair);
    snprintf(r.rank1_kind, sizeof(r.rank1_kind), "EOM_CC_UNRELAXED");
    r.rank2_status[0] = '\0';
    c = classify(&r);
    CHECK(IS(c.pair_density, "cc_1rdm_only"), "EOM_CC_UNRELAXED with no pair coverage at all: %s", c.pair_density);

    /* the pair of a coupled-cluster state that its host wrote, of the kind of its one-particle density (CONVENTIONS.md 4.9): the
     * Hermitian part of the unrelaxed Lagrangian density, a class of its own that no CI label and no space size decides */
    blank(&r);
    snprintf(r.model, sizeof(r.model), "CCSD");
    snprintf(r.rank1_kind, sizeof(r.rank1_kind), "CC_LAMBDA_UNRELAXED");
    snprintf(r.rank2_status, sizeof(r.rank2_status), "AVAILABLE");
    snprintf(r.rank2_kind, sizeof(r.rank2_kind), "CC_LAMBDA_UNRELAXED");
    c = classify(&r);
    CHECK(IS(c.pair_density, "cc_unrelaxed_pair:cc_lambda") && IS(c.chain_pair, "cc_pair") && IS(c.evidence, "records") && IS(c.method, "CCSD"),
          "the CC pair of a ground state: %s %s %s", c.pair_density, c.chain_pair, c.evidence);
    snprintf(r.rank1_kind, sizeof(r.rank1_kind), "EOM_CC_UNRELAXED");
    snprintf(r.rank2_kind, sizeof(r.rank2_kind), "EOM_CC_UNRELAXED");
    r.active_orbitals = 6;
    r.full_orbitals = 6;
    c = classify(&r);
    CHECK(IS(c.pair_density, "cc_unrelaxed_pair:eom_cc") && IS(c.chain_pair, "cc_pair"), "the CC pair of an EOM root, whatever the sizes say: %s", c.pair_density);
    snprintf(r.rank2_kind, sizeof(r.rank2_kind), "CI_UNRELAXED");
    r.active_orbitals = -1;
    r.full_orbitals = -1;
    c = classify(&r);
    CHECK(IS(c.pair_density, "unrecorded"), "a CI pair beside a coupled-cluster one-particle density is not the pair of that state: %s", c.pair_density);
    snprintf(r.rank2_kind, sizeof(r.rank2_kind), "EOM_CC_UNRELAXED");
    snprintf(r.rank2_status, sizeof(r.rank2_status), "UNAVAILABLE");
    c = classify(&r);
    CHECK(IS(c.pair_density, "cc_1rdm_only"), "the pair that its host could not form: %s", c.pair_density);

    /* an exported pair density of the selected state, in the scalar and the four-component picture: a CI in an active space
     * that the records state to be less than the whole space (4 of 6 orbitals) */
    blank(&r);
    snprintf(r.rank1_kind, sizeof(r.rank1_kind), "CI_UNRELAXED");
    snprintf(r.rank2_status, sizeof(r.rank2_status), "AVAILABLE");
    r.active_orbitals = 4;
    r.full_orbitals = 6;
    c = classify(&r);
    CHECK(IS(c.pair_density, "exact_active_2rdm") && IS(c.chain_pair, "active_2rdm"), "scalar: %s %s", c.pair_density, c.chain_pair);
    blank_4c(&r);
    snprintf(r.rank2_status, sizeof(r.rank2_status), "AVAILABLE");
    r.active_orbitals = 4;
    r.full_orbitals = 6;
    c = classify(&r);
    CHECK(IS(c.pair_density, "correlated_4c_cumulant") && IS(c.chain_pair, "cumulant"), "four-component: %s %s", c.pair_density,
          c.chain_pair);
    snprintf(r.rank2_status, sizeof(r.rank2_status), "ACTIVE_SPACE_ONLY");
    r.rank2_reconstruction = 0;
    c = classify(&r);
    CHECK(IS(c.pair_density, "none:active_space_only") && IS(c.chain_pair, "none"),
          "an active space with no full-space reconstruction defines no basin energies: %s", c.pair_density);
    r.rank2_reconstruction = 1;
    c = classify(&r);
    CHECK(IS(c.pair_density, "correlated_4c_cumulant:reconstructed"), "with the reconstruction recorded: %s", c.pair_density);
    r.rank2_reconstruction = -1;
    c = classify(&r);
    CHECK(IS(c.pair_density, "correlated_4c_cumulant:active_space"), "with no record of the reconstruction: %s", c.pair_density);

    /* the host exports the pair density of a determinant under the density kind that says so: a record, not a label */
    blank(&r);
    snprintf(r.rank1_kind, sizeof(r.rank1_kind), "HF_DETERMINANT");
    snprintf(r.rank2_status, sizeof(r.rank2_status), "AVAILABLE");
    snprintf(r.rank2_kind, sizeof(r.rank2_kind), "HF_DETERMINANT");
    snprintf(r.model, sizeof(r.model), "MP2");
    c = classify(&r);
    CHECK(IS(c.pair_density, "exact_determinant:hf_determinant") && IS(c.evidence, "records") && IS(c.chain_pair, "exact_det"),
          "an HF_DETERMINANT pair tensor: %s %s", c.pair_density, c.evidence);

    /* what the host declares, and what a record says that a determinant is not */
    blank(&r);
    r.pair_unavailable = 1;
    c = classify(&r);
    CHECK(IS(c.pair_density, "none:declared_by_host"), "%s", c.pair_density);
    snprintf(r.xc_functional, sizeof(r.xc_functional), "PBE0");
    c = classify(&r);
    CHECK(IS(c.pair_density, "none:exchange_correlation_functional"), "%s", c.pair_density);
    blank(&r);
    r.has_core_potential = 1;
    snprintf(r.model, sizeof(r.model), "RHF");
    c = classify(&r);
    CHECK(IS(c.pair_density, "none:effective_core_potential"), "an ECP is no determinant even when the label says RHF: %s", c.pair_density);
    blank(&r);
    r.has_xc_definition = 1;
    snprintf(r.xc_name, sizeof(r.xc_name), "B3LYP");
    c = classify(&r);
    CHECK(IS(c.pair_density, "model:b3lyp") && IS(c.chain_pair, "model_ks"), "the labelled Kohn-Sham model: %s %s", c.pair_density,
          c.chain_pair);

    /* a determinant: one electron, or a Hartree-Fock family label (which is a label, and says so) */
    blank(&r);
    r.n_electrons = 1;
    c = classify(&r);
    CHECK(IS(c.pair_density, "exact_determinant:one_electron") && IS(c.evidence, "records"), "%s %s", c.pair_density, c.evidence);
    blank(&r);
    snprintf(r.model, sizeof(r.model), "R-RHF");
    c = classify(&r);
    CHECK(IS(c.pair_density, "exact_determinant:label") && HAS(c.evidence, "pair_density:label") && IS(c.chain_pair, "exact_det"),
          "%s %s", c.pair_density, c.evidence);
    snprintf(r.model, sizeof(r.model), "R-RB3LYP");
    c = classify(&r);
    CHECK(IS(c.pair_density, "unrecorded"), "a functional name is no statement about the pair density: %s", c.pair_density);
}

/* The full CI of a basis against a CI in an active space (CONVENTIONS.md 4.13.2): exact_fci only when the records state that
 * the active space is the whole orbital space with every electron active, and the label is a complete-active-space or FCI
 * label. A CAS, RAS or GAS state of a smaller active space stays an active-space pair density, and a state whose records
 * do not say is unrecorded, never guessed. */
static void test_full_ci_and_active_space(void)
{
    aim_theory_records r;
    aim_theory_cell c;

    blank_4c(&r);
    snprintf(r.model, sizeof(r.model), "CASSCF");
    snprintf(r.rank2_status, sizeof(r.rank2_status), "ACTIVE_SPACE_ONLY");
    r.active_orbitals = 6;
    r.full_orbitals = 6;
    c = classify(&r);
    CHECK(IS(c.pair_density, "exact_fci") && IS(c.method, "FCI:CASSCF") && IS(c.chain_pair, "exact_fci") && HAS(c.evidence, "pair_density:label"),
          "the whole space of six spinors in a CASSCF label is the full CI: %s %s %s", c.pair_density, c.method, c.chain_pair);
    snprintf(r.model, sizeof(r.model), "FCI");
    c = classify(&r);
    CHECK(IS(c.pair_density, "exact_fci") && IS(c.method, "FCI"), "a label that is FCI: %s %s", c.pair_density, c.method);
    snprintf(r.method, sizeof(r.method), "SA-CASCI");
    c = classify(&r);
    CHECK(IS(c.pair_density, "exact_fci") && IS(c.method, "FCI:SA-CASCI"), "the state catalog's label before the model's: %s", c.method);
    r.method[0] = '\0';

    /* an active space that is less than the whole space is a CAS state, never FCI */
    snprintf(r.model, sizeof(r.model), "CASSCF");
    r.active_orbitals = 4;
    c = classify(&r);
    CHECK(IS(c.pair_density, "correlated_4c_cumulant:active_space") && IS(c.method, "CASSCF") && IS(c.chain_pair, "cumulant") &&
          strstr(c.pair_density, "fci") == NULL, "four of six spinors: %s %s", c.pair_density, c.method);
    blank(&r);
    snprintf(r.model, sizeof(r.model), "CASSCF");
    snprintf(r.rank2_status, sizeof(r.rank2_status), "ACTIVE_SPACE_ONLY");
    r.active_orbitals = 7;
    r.full_orbitals = 10;
    c = classify(&r);
    CHECK(IS(c.pair_density, "exact_active_2rdm:active_space") && IS(c.chain_pair, "active_2rdm"), "scalar CAS of 7 orbitals in 10: %s", c.pair_density);

    /* the whole space, but fewer electrons are active than the state has: not a full CI */
    blank_4c(&r);
    snprintf(r.model, sizeof(r.model), "CASSCF");
    snprintf(r.rank2_status, sizeof(r.rank2_status), "AVAILABLE");
    r.n_electrons = 4;
    r.active_orbitals = 6;
    r.full_orbitals = 6;
    r.active_electrons = 2;
    c = classify(&r);
    CHECK(IS(c.pair_density, "correlated_4c_cumulant") && strstr(c.pair_density, "fci") == NULL, "two of four electrons active: %s", c.pair_density);
    r.active_electrons = 4;
    c = classify(&r);
    CHECK(IS(c.pair_density, "exact_fci"), "every electron active: %s", c.pair_density);

    /* no record of the sizes: unrecorded, and listed as such */
    r.active_orbitals = -1;
    r.full_orbitals = -1;
    r.active_electrons = -1;
    c = classify(&r);
    CHECK(IS(c.pair_density, "unrecorded") && HAS(c.unrecorded, "pair_density") && IS(c.chain_pair, "unrecorded"), "sizes not recorded: %s | %s",
          c.pair_density, c.unrecorded);
    /* the whole space, but a label that does not say the expansion is complete */
    r.active_orbitals = 6;
    r.full_orbitals = 6;
    snprintf(r.model, sizeof(r.model), "RASSCF");
    c = classify(&r);
    CHECK(IS(c.pair_density, "unrecorded") && IS(c.method, "RASSCF"), "a restricted-active-space label does not establish the full CI: %s %s", c.pair_density, c.method);
    snprintf(r.model, sizeof(r.model), "CI");
    c = classify(&r);
    CHECK(IS(c.pair_density, "unrecorded"), "a bare CI label does not either: %s", c.pair_density);

    /* a label that names a solver which approximates the complete expansion of its space is not a complete expansion */
    blank_4c(&r);
    snprintf(r.rank2_status, sizeof(r.rank2_status), "ACTIVE_SPACE_ONLY");
    r.active_orbitals = 6;
    r.full_orbitals = 6;
    {
        static const char *const approx[] = {"DMRG-CASCI", "FCIQMC-FCI", "v2RDM-CASSCF", "SHCI-FCI", "MPS-CASSCF"};
        for (size_t k = 0; k < sizeof(approx) / sizeof(approx[0]); ++k) {
            snprintf(r.model, sizeof(r.model), "%s", approx[k]);
            c = classify(&r);
            CHECK(IS(c.pair_density, "unrecorded"), "the label %s does not say that the expansion is complete: %s", approx[k], c.pair_density);
        }
        snprintf(r.model, sizeof(r.model), "SA-CASSCF");
        c = classify(&r);
        CHECK(IS(c.pair_density, "exact_fci"), "a state-averaged CASSCF of the whole space still is: %s", c.pair_density);
    }

    /* one electron: the pair density is zero in every case, and the full CI is named when the records say so */
    blank_4c(&r);
    r.n_electrons = 1;
    snprintf(r.model, sizeof(r.model), "CASSCF");
    r.active_orbitals = 6;
    r.full_orbitals = 6;
    c = classify(&r);
    CHECK(IS(c.pair_density, "exact_fci") && IS(c.method, "FCI:CASSCF"), "one electron in all six spinors: %s %s", c.pair_density, c.method);
    r.active_orbitals = 3;
    c = classify(&r);
    CHECK(IS(c.pair_density, "exact_determinant:one_electron") && IS(c.method, "CASSCF"), "one electron in three of six: %s %s", c.pair_density, c.method);
    r.active_orbitals = -1;
    r.full_orbitals = -1;
    c = classify(&r);
    CHECK(IS(c.pair_density, "exact_determinant:one_electron"), "one electron, nothing recorded about the space: %s", c.pair_density);

    /* quantum nuclei: the CI runs over the electronic space and the space of every species, so the electronic space alone is not
     * the whole space (the NEO-CASCI of HD+ over all electronic spinors, one electron and two quantum nuclei). The full CI needs
     * the record of the active space of every species (/system/species_active_spaces), and a species with none leaves the
     * state unrecorded: absence is not agreement. */
    blank(&r);
    r.is_spinor = 1;
    r.n_electrons = 1;
    r.n_species = 2;
    snprintf(r.species_symbol[0], sizeof(r.species_symbol[0]), "QP0");
    snprintf(r.species_symbol[1], sizeof(r.species_symbol[1]), "D_QP1");
    r.species_mass_me[0] = 1836.153; r.species_mass_me[1] = 3670.483;
    snprintf(r.model, sizeof(r.model), "NEO-CASSCF");
    snprintf(r.rank2_status, sizeof(r.rank2_status), "ACTIVE_SPACE_ONLY");
    r.active_orbitals = 20;
    r.full_orbitals = 20;
    c = classify(&r);
    CHECK(IS(c.pair_density, "unrecorded") && IS(c.corner, "gamma_mc") && IS(c.method, "NEO-CASSCF") && HAS(c.unrecorded, "pair_density"),
          "the electronic space of a NEO state is not enough for the full CI: %s %s", c.pair_density, c.method);
    species_space(&r, 0, 4, 4, 1, 1);
    c = classify(&r);
    CHECK(IS(c.pair_density, "unrecorded"), "the record of one of two species is not the record of both: %s", c.pair_density);
    species_space(&r, 1, 4, 4, 1, 1);
    c = classify(&r);
    CHECK(IS(c.pair_density, "exact_fci") && IS(c.method, "FCI:NEO-CASSCF") && IS(c.chain_pair, "exact_fci") && HAS(c.evidence, "pair_density:label") &&
          IS(c.corner, "gamma_mc"),
          "every species records its whole space with every particle active: %s %s %s", c.pair_density, c.method, c.chain_pair);
    species_space(&r, 1, 4, 3, 1, 1);
    c = classify(&r);
    CHECK(IS(c.pair_density, "exact_active_2rdm:active_space") && IS(c.method, "NEO-CASSCF"), "three of four orbitals of one species: %s %s", c.pair_density, c.method);
    species_space(&r, 1, 4, 4, 1, 0);
    c = classify(&r);
    CHECK(IS(c.pair_density, "exact_active_2rdm:active_space"), "a particle of a species that is not active: %s", c.pair_density);
    species_space(&r, 1, 4, 4, 1, 1);
    r.active_orbitals = 12;
    c = classify(&r);
    CHECK(IS(c.pair_density, "exact_active_2rdm:active_space"), "the species are whole, the electronic space is not: %s", c.pair_density);
    r.active_orbitals = 20;
    snprintf(r.model, sizeof(r.model), "NEO-HF");
    c = classify(&r);
    CHECK(IS(c.pair_density, "unrecorded"), "whole spaces and a label that does not say the expansion is complete: %s", c.pair_density);
    snprintf(r.model, sizeof(r.model), "NEO-CASSCF");
    r.active_electrons = 1;
    c = classify(&r);
    CHECK(IS(c.pair_density, "exact_fci"), "the one electron of the state is active: %s", c.pair_density);
    r.active_electrons = 0;
    c = classify(&r);
    CHECK(IS(c.pair_density, "exact_active_2rdm:active_space"), "the electron is not active: %s", c.pair_density);
    r.active_electrons = -1;

    /* a state that exports the electron-nucleus pair 2-RDM: the full CI of every space is exact_fci with the qualifier of the
     * block; with a space that is less, or with no record of a species, it is the pair of the space it covers */
    r.species_mixed_pair = 1;
    r.rank2_status[0] = '\0';
    c = classify(&r);
    CHECK(IS(c.pair_density, "exact_fci:species_mixed") && IS(c.chain_pair, "exact_fci") && IS(c.method, "FCI:NEO-CASSCF"),
          "the full CI with the electron-nucleus pair: %s %s", c.pair_density, c.method);
    species_space(&r, 1, 4, 2, 1, 1);
    c = classify(&r);
    CHECK(IS(c.pair_density, "exact_active_2rdm:species_mixed"), "a space of a species that is less: %s", c.pair_density);
    species_space(&r, 1, -1, -1, -1, -1);
    c = classify(&r);
    CHECK(IS(c.pair_density, "exact_active_2rdm:species_mixed"), "a species with no record: %s", c.pair_density);
    species_space(&r, 1, 4, 4, 1, 1);

    /* the electrons have no record of their own in the container when only the maps say so: the electronic space is whole by
     * them, and the species by their records. The reverse, a whole space of the maps and a record that says less, is less. */
    blank(&r);
    r.is_spinor = 1;
    r.n_electrons = 1;
    r.n_species = 1;
    snprintf(r.species_symbol[0], sizeof(r.species_symbol[0]), "H");
    r.species_mass_me[0] = 1836.153;
    snprintf(r.model, sizeof(r.model), "NEO-FCI");
    snprintf(r.rank2_status, sizeof(r.rank2_status), "AVAILABLE");
    r.active_orbitals = 8;
    r.full_orbitals = 8;
    species_space(&r, 0, 6, 6, 1, 1);
    c = classify(&r);
    CHECK(IS(c.pair_density, "exact_fci") && IS(c.method, "FCI:NEO-FCI"), "one species, all whole: %s %s", c.pair_density, c.method);
    r.n_species = 9; /* a count beyond the records that the container can hold: a species that is there with no record */
    c = classify(&r);
    CHECK(IS(c.pair_density, "unrecorded"), "more species than the evidence holds: %s", c.pair_density);
}

static void test_terms_time_and_fields(void)
{
    aim_theory_records r;
    aim_theory_cell c;

    /* the static fields: the record of the frame, never the default zero arrays */
    blank(&r);
    r.has_field_record = 1;
    r.bfield_norm = 0.5;
    r.london_giao = 1;
    c = classify(&r);
    CHECK(HAS(c.terms, "static_B:london") && !HAS(c.terms, "static_E") && !HAS(c.unrecorded, "static_E") && !HAS(c.unrecorded, "static_B"),
          "a field record with B and London orbitals, E recorded zero: terms %s unrecorded %s", c.terms, c.unrecorded);
    r.london_giao = 0;
    r.efield_norm = 0.01;
    c = classify(&r);
    CHECK(HAS(c.terms, "static_B:plain") && HAS(c.terms, "static_E"), "terms %s", c.terms);
    r.has_field_record = 0;
    c = classify(&r);
    CHECK(HAS(c.unrecorded, "static_E") && HAS(c.unrecorded, "static_B") && !HAS(c.terms, "static"),
          "no field record: the zero arrays of a converter state nothing: %s", c.unrecorded);

    /* the approximation of the two-electron operator, only as declared */
    blank(&r);
    r.has_two_electron_approximation = 1;
    snprintf(r.approximation_method, sizeof(r.approximation_method), "CHOLESKY");
    c = classify(&r);
    CHECK(HAS(c.terms, "ri_cholesky:cholesky") && IS(c.chain_twoe, "cholesky") && !HAS(c.unrecorded, "ri_cholesky"), "terms %s twoe %s",
          c.terms, c.chain_twoe);
    snprintf(r.approximation_method, sizeof(r.approximation_method), "PARI");
    c = classify(&r);
    CHECK(IS(c.chain_twoe, "ri"), "twoe %s", c.chain_twoe);
    r.approximation_method[0] = '\0';
    c = classify(&r);
    CHECK(IS(c.chain_twoe, "declared"), "a declaration with no method is still a declaration: %s", c.chain_twoe);

    /* the nuclear model */
    blank(&r);
    snprintf(r.nuclear_model, sizeof(r.nuclear_model), "POINT");
    c = classify(&r);
    CHECK(!HAS(c.terms, "finite_nucleus") && !HAS(c.unrecorded, "finite_nucleus"), "point nuclei recorded: %s | %s", c.terms, c.unrecorded);

    /* time: velocities make a trajectory frame, a time record a slice of real time, nothing a stationary state */
    blank(&r);
    r.has_velocities = 1;
    c = classify(&r);
    CHECK(IS(c.time, "trajectory_frame") && IS(c.chain_time, "trajectory"), "%s %s", c.time, c.chain_time);
    r.has_velocities = 0;
    r.has_frames = 1;
    c = classify(&r);
    CHECK(IS(c.time, "real_time_slice") && IS(c.chain_time, "rt_slice"), "%s %s", c.time, c.chain_time);
    r.has_frames = 0;
    r.time_step_index = 20;
    c = classify(&r);
    CHECK(IS(c.time, "real_time_slice"), "%s", c.time);

    /* the basis, the producer and the line */
    blank(&r);
    r.has_gaussian_basis = 1;
    r.n_primitives = 27;
    snprintf(r.producer, sizeof(r.producer), "ChronusQ");
    c = classify(&r);
    CHECK(IS(c.chain_basis, "finite(unrecorded)") && IS(c.producer, "ChronusQ"), "basis %s producer %s", c.chain_basis, c.producer);
    char line[2048], small[16];
    CHECK(aim_theory_cell_format(&c, line, sizeof(line)) == AIM_OK && strncmp(line, "THEORY_CELL corner=rho picture=nonrel ", 38) == 0 &&
          HAS(line, " unrecorded=") && HAS(line, " partition=unrun bie=unrun producer=ChronusQ"), "the line: %s", line);
    CHECK(strchr(line, '\n') == NULL, "the line is one line");
    CHECK(aim_theory_cell_format(&c, small, sizeof(small)) == AIM_ERR_RANGE && strlen(small) < sizeof(small), "a line that does not fit is cut and reported");
    CHECK(aim_theory_chain_format(&c, line, sizeof(line)) == AIM_OK && strncmp(line, "THEORY_CHAIN nuclei=clamped(m->inf) c=inf(nonrel) ", 49) == 0,
          "the chain line: %s", line);
    CHECK(aim_theory_cell_classify(NULL, &c) == AIM_ERR_ARG && aim_theory_cell_classify(&r, NULL) == AIM_ERR_ARG, "null arguments");
}

static void test_fixtures(void)
{
    aim_theory_cell c;
    int32_t rc = stamp_of("h2o_rhf_631gs.wfx", "bare", &c);
    if (rc == AIM_ERR_UNSUPPORTED) {
        aim_test_skip("no HDF5 in this build: the container route is not exercised");
        return;
    }
    CHECK(rc == AIM_OK, "a bare scalar export: status %d: %s", (int)rc, aim_last_error_detail());
    CHECK(IS(c.corner, "rho") && IS(c.picture, "nonrel") && IS(c.pair_density, "unrecorded") && IS(c.method, "unrecorded") &&
          IS(c.producer, "unrecorded") && IS(c.terms, "none") && IS(c.species, "e:1:fermion") && IS(c.time, "stationary"),
          "a bare export records nothing, and the converter's own name is not a host: %s %s %s %s %s", c.corner, c.picture,
          c.pair_density, c.method, c.producer);
    CHECK(IS(c.unrecorded, "pair_density,method,coulomb,finite_nucleus,qed_vp,qed_se,static_E,static_B,ri_cholesky") && c.n_unrecorded == 9,
          "unrecorded %s (%d)", c.unrecorded, (int)c.n_unrecorded);

    rc = stamp_of("ks_rb3lyp_h2o_sto3g.wfx", "ks", &c);
    CHECK(rc == AIM_OK, "Kohn-Sham with its functional definition: %d", (int)rc);
    CHECK(IS(c.corner, "rho") && IS(c.picture, "nonrel") && IS(c.pair_density, "model:b3lyp") && IS(c.method, "R-RB3LYP") &&
          IS(c.producer, "ChronusQ") && IS(c.terms, "coulomb") && IS(c.chain_pair, "model_ks"),
          "%s %s %s %s %s terms %s", c.corner, c.picture, c.pair_density, c.method, c.producer, c.terms);

    rc = stamp_of("heh_lsdalton_ks_lda.wfx", "lsdalton", &c);
    CHECK(rc == AIM_OK && IS(c.pair_density, "none:exchange_correlation_functional") && IS(c.method, "UKS_LDA"),
          "Kohn-Sham with a functional label and no definition: %d %s %s", (int)rc, c.pair_density, c.method);

    rc = stamp_of("nah_ecp_pyscf.wfx", "ecp", &c);
    CHECK(rc == AIM_OK && IS(c.pair_density, "none:effective_core_potential") && IS(c.producer, "PYSCF"), "an ECP: %d %s %s", (int)rc,
          c.pair_density, c.producer);

    rc = stamp_of("h2o_4c_dcb_sto3g.wfx", "dcb", &c);
    CHECK(rc == AIM_OK, "a four-component DCB state: %d", (int)rc);
    CHECK(IS(c.corner, "j0") && IS(c.picture, "dirac_4c") && IS(c.terms, "coulomb,gaunt,breit,ssss,finite_nucleus:gaussian") &&
          IS(c.unrecorded, "qed_vp,qed_se,static_E,static_B,ri_cholesky") && IS(c.producer, "ChronusQ"),
          "the DCB state: %s %s | %s | %s", c.corner, c.picture, c.terms, c.unrecorded);
    CHECK(IS(c.chain_ops, "coulomb+gaunt+breit+ssss") && IS(c.chain_c, "physical") && IS(c.chain_picture, "dirac_4c") &&
          IS(c.chain_basis, "finite(unrecorded)"), "chain %s %s %s %s", c.chain_ops, c.chain_c, c.chain_picture, c.chain_basis);

    rc = stamp_of("hehp_x2c_onee_alh.wfx", "x2c", &c);
    CHECK(rc == AIM_OK && IS(c.corner, "rho") && IS(c.picture, "x2c_2c") && IS(c.evidence, "pair_density:label") &&
          IS(c.chain_picture, "x2c_2c(O(a2Z2))") && IS(c.chain_c, "physical") && HAS(c.terms, "finite_nucleus:gaussian"),
          "an X2C state is in the 2c picture and its corner is rho, not j0: %d %s %s %s", (int)rc, c.corner, c.picture, c.evidence);

    /* the real exports of ChronusQ: a one-electron DCB state of U91+ whose CAS is the whole space of its six spinors (the full
     * matrix of the full CI), and a two-component CASSCF of Be in 7 of its 10 spinors */
    rc = stamp_of("fci_u91p_dcb_fullmatrix.wfx", "fci", &c);
    CHECK(rc == AIM_OK && IS(c.corner, "j0") && IS(c.picture, "dirac_4c") && IS(c.pair_density, "exact_fci") && IS(c.method, "FCI:CASSCF") &&
          IS(c.chain_pair, "exact_fci") && IS(c.producer, "ChronusQ"),
          "the full CI of a one-electron DCB state: %d %s %s %s", (int)rc, c.pair_density, c.method, c.chain_pair);
    rc = stamp_of("cas_be_2c_swap_sto3g.wfx", "cas", &c);
    CHECK(rc == AIM_OK && IS(c.picture, "pauli_2c") && IS(c.pair_density, "exact_active_2rdm:reconstructed") && IS(c.method, "CASSCF") &&
          IS(c.chain_pair, "active_2rdm") && strstr(c.pair_density, "fci") == NULL && !HAS(c.method, "FCI"),
          "an active-space CASSCF is never the full CI, and its host's record says the rest of the space is reconstructed: %d %s %s %s",
          (int)rc, c.picture, c.pair_density, c.method);
    /* the flag of that record (<AIM Active 2-RDM Provenance>, carried by the import to AIM-H5), and its absence */
    {
        const char *flag_from[1] = {"<full_space_reconstruction_supported>\n 1\n"};
        const char *flag_to[1] = {"<full_space_reconstruction_supported>\n 0\n"};
        rc = stamp_of_variant("cas_be_2c_swap_sto3g.wfx", 1, flag_from, flag_to, "cas_flag0", &c);
        CHECK(rc == AIM_OK && IS(c.pair_density, "none:active_space_only") && IS(c.chain_pair, "none"),
              "the host states that the reconstruction is not established: %d %s", (int)rc, c.pair_density);
        const char *gone_from[2] = {"<AIM Active 2-RDM Provenance>", "</AIM Active 2-RDM Provenance>"};
        const char *gone_to[2] = {"<AIM Active 2-RDM Notes>", "</AIM Active 2-RDM Notes>"};
        rc = stamp_of_variant("cas_be_2c_swap_sto3g.wfx", 2, gone_from, gone_to, "cas_norecord", &c);
        CHECK(rc == AIM_OK && IS(c.pair_density, "exact_active_2rdm:active_space"),
              "without the record the reconstruction is not recorded, and is not a 0: %d %s", (int)rc, c.pair_density);
    }

    /* the coupled-cluster states of the host: the pair when it wrote one, the one-particle density alone when it did not */
    rc = stamp_of("cc_rhf_h2_631g_ccsd_pair.wfx", "ccpair", &c);
    CHECK(rc == AIM_OK && IS(c.picture, "nonrel") && IS(c.pair_density, "cc_unrelaxed_pair:cc_lambda") && IS(c.chain_pair, "cc_pair") &&
          IS(c.method, "CCSD") && !HAS(c.unrecorded, "pair_density"),
          "a restricted CCSD state with its pair: %d %s %s %s", (int)rc, c.picture, c.pair_density, c.unrecorded);
    rc = stamp_of("cc_rhf_h2_631g_eomccsd_pair.wfx", "eompair", &c);
    CHECK(rc == AIM_OK && IS(c.pair_density, "cc_unrelaxed_pair:eom_cc") && IS(c.method, "EOM-CCSD"), "an EOM-CCSD root with its pair: %d %s %s", (int)rc,
          c.pair_density, c.method);
    rc = stamp_of("cc_ghf_h2_631g_ccsd_pair.wfx", "ghfpair", &c);
    CHECK(rc == AIM_OK && IS(c.picture, "pauli_2c") && IS(c.pair_density, "cc_unrelaxed_pair:cc_lambda"), "a generalized CCSD state with its pair: %d %s %s", (int)rc,
          c.picture, c.pair_density);
    rc = stamp_of("cc_rhf_h2o_sto3g_ccsd.wfx", "ccnopair", &c);
    CHECK(rc == AIM_OK && IS(c.pair_density, "cc_1rdm_only") && IS(c.chain_pair, "cc_1rdm_only"), "a CCSD state whose host wrote no pair: %d %s", (int)rc, c.pair_density);

    rc = stamp_of("hdp_mc_species.wfx", "neo", &c);
    CHECK(rc == AIM_OK && IS(c.corner, "gamma_mc") && IS(c.picture, "nonrel") && IS(c.chain_nuclei, "quantum(H+D)") &&
          IS(c.species, "e:1:fermion,H:1836.153:fermion,D:3670.483:boson") && IS(c.pair_density, "exact_active_2rdm:species_mixed"),
          "a state with quantum nuclei: %d %s %s %s", (int)rc, c.corner, c.species, c.pair_density);

    /* the same state with a label and the record of the active space of the electrons and of each species (HOST_SYNC_SPEC.md):
     * one electron in its 2 primitives, one nucleus H in 1 and one nucleus D in 1 */
    {
#define SPACE_RECORD(sym, orb, aorb, par, apar)                                                                        \
    "<AIM Species Active Space Record>\n<AIM Species Symbol>\n " sym "\n</AIM Species Symbol>\n"                      \
    "<AIM Species Orbitals>\n " orb "\n</AIM Species Orbitals>\n"                                                    \
    "<AIM Species Active Orbitals>\n " aorb "\n</AIM Species Active Orbitals>\n"                                     \
    "<AIM Species Particles>\n " par "\n</AIM Species Particles>\n"                                                  \
    "<AIM Species Active Particles>\n " apar "\n</AIM Species Active Particles>\n</AIM Species Active Space Record>\n"
        const char *model[1] = {"<Model>\n NEO-FCI\n</Model>\n"};
        const char *no_from[1] = {NULL};
        char both[1600], less[1600], gone[1600];
        snprintf(both, sizeof(both), "%s<AIM Species Active Spaces>\n%s%s%s</AIM Species Active Spaces>\n", model[0],
                 SPACE_RECORD("electron", "2", "2", "1", "1"), SPACE_RECORD("H", "1", "1", "1", "1"), SPACE_RECORD("D", "1", "1", "1", "1"));
        snprintf(less, sizeof(less), "%s<AIM Species Active Spaces>\n%s%s%s</AIM Species Active Spaces>\n", model[0],
                 SPACE_RECORD("electron", "2", "2", "1", "1"), SPACE_RECORD("H", "1", "1", "1", "1"), SPACE_RECORD("D", "1", "0", "1", "0"));
        snprintf(gone, sizeof(gone), "%s<AIM Species Active Spaces>\n%s%s</AIM Species Active Spaces>\n", model[0],
                 SPACE_RECORD("electron", "2", "2", "1", "1"), SPACE_RECORD("H", "1", "1", "1", "1"));
        const char *to_both[1] = {both}, *to_less[1] = {less}, *to_gone[1] = {gone}, *to_label[1] = {model[0]};
        rc = stamp_of_variant("hdp_mc_species.wfx", 1, no_from, to_both, "neo_full", &c);
        CHECK(rc == AIM_OK && IS(c.pair_density, "exact_fci:species_mixed") && IS(c.method, "FCI:NEO-FCI") && IS(c.chain_pair, "exact_fci") &&
              IS(c.chain_nuclei, "quantum(H+D)") && HAS(c.evidence, "pair_density:label"),
              "NEO-FCI of HD+ with every space whole: %d %s %s %s", (int)rc, c.pair_density, c.method, c.chain_pair);
        rc = stamp_of_variant("hdp_mc_species.wfx", 1, no_from, to_less, "neo_less", &c);
        CHECK(rc == AIM_OK && IS(c.pair_density, "exact_active_2rdm:species_mixed") && IS(c.method, "NEO-FCI"),
              "a species whose active space is empty is a CI in a part of the space: %d %s %s", (int)rc, c.pair_density, c.method);
        rc = stamp_of_variant("hdp_mc_species.wfx", 1, no_from, to_gone, "neo_gone", &c);
        CHECK(rc == AIM_OK && IS(c.pair_density, "exact_active_2rdm:species_mixed"),
              "a species with no record leaves the state at the pair of the space it covers: %d %s", (int)rc, c.pair_density);
        rc = stamp_of_variant("hdp_mc_species.wfx", 1, no_from, to_label, "neo_label", &c);
        CHECK(rc == AIM_OK && IS(c.pair_density, "exact_active_2rdm:species_mixed") && IS(c.method, "NEO-FCI"),
              "a label alone is not the record of the spaces: %d %s", (int)rc, c.pair_density);
        /* a species whose symbol is longer than the 15 characters that the stamp keeps still has its record: the symbol is read in full */
        {
            const char *long_from[2] = {"<Species Symbol>\n H\n</Species Symbol>", NULL};
            char long_record[1700];
            snprintf(long_record, sizeof(long_record), "%s<AIM Species Active Spaces>\n%s%s%s</AIM Species Active Spaces>\n", model[0],
                     SPACE_RECORD("electron", "2", "2", "1", "1"), SPACE_RECORD("PROTON_OF_THE_HD_CATION", "1", "1", "1", "1"),
                     SPACE_RECORD("D", "1", "1", "1", "1"));
            const char *long_to[2] = {"<Species Symbol>\n PROTON_OF_THE_HD_CATION\n</Species Symbol>", long_record};
            rc = stamp_of_variant("hdp_mc_species.wfx", 2, long_from, long_to, "neo_long", &c);
            CHECK(rc == AIM_OK && IS(c.pair_density, "exact_fci:species_mixed"),
                  "a species with a symbol of 23 characters: %d %s", (int)rc, c.pair_density);
        }
#undef SPACE_RECORD
    }
}

/* The stamp is a label: reading the records of a container leaves the words of the refusal that the caller has yet to print (the
 * parsers that it runs clear them), which is what `aim run` of a state that it refused prints after the stamp is written. */
static void test_refusal_words_survive_the_stamp(void)
{
    char good[1024];
    path_in_build(good, sizeof(good), "words.aimh5");
    remove(good);
    if (aim_convert_container(DATA "hehp_x2c_onee_alh.wfx", good) != AIM_OK) {
        aim_test_skip("the X2C fixture is not converted: no HDF5 in this build");
        return;
    }
    /* a refusal with words: a provenance record whose flag is 2 */
    aim_theory_cell c;
    const char *from[1] = {"<full_space_reconstruction_supported>\n 1\n"};
    const char *to[1] = {"<full_space_reconstruction_supported>\n 2\n"};
    CHECK(stamp_of_variant("cas_be_2c_swap_sto3g.wfx", 1, from, to, "words_bad", &c) != AIM_OK, "the record with a flag of 2 is refused");
    char before[512];
    snprintf(before, sizeof(before), "%s", aim_last_error_detail());
    CHECK(before[0] != '\0', "the refusal has words");
    aim_theory_records records;
    CHECK(aim_h5_read_theory_records(good, &records) == AIM_OK && records.readable, "the records of a container with an X2C operator record are read");
    CHECK(strcmp(aim_last_error_detail(), before) == 0, "and the words of the refusal are what they were: \"%s\" against \"%s\"", aim_last_error_detail(), before);
    remove(good);
}

/* A state with a London flag and a field is stamped from the field record, and the same state without the record is not */
static void test_london_records(void)
{
    char src[1024], dst[1024], h5[1024];
    snprintf(src, sizeof(src), "%sh2o_rhf_631gs.wfx", DATA);
    FILE *in = fopen(src, "rb");
    if (!in) {
        aim_test_skip("tests/data/h2o_rhf_631gs.wfx is not there");
        return;
    }
    char *text = (char *)calloc(1u << 21, 1u);
    const size_t n = text ? fread(text, 1u, (1u << 21) - 1u, in) : 0u;
    fclose(in);
    CHECK(text != NULL && n > 0u, "the fixture is read");
    if (!text || n == 0u) {
        free(text);
        return;
    }
    path_in_build(dst, sizeof(dst), "london.wfx");
    path_in_build(h5, sizeof(h5), "london.aimh5");
    remove(h5);
    FILE *out = fopen(dst, "wb");
    CHECK(out != NULL, "the variant is written");
    if (out) {
        fputs(text, out);
        fputs("<External Electromagnetic Fields>\n 0.0 0.0 0.0\n 0.0 0.0 1.0\n</External Electromagnetic Fields>\n"
              "<London GIAO Flag>\n 1\n</London GIAO Flag>\n", out);
        fclose(out);
        aim_theory_cell c;
        int32_t rc = aim_convert_container(dst, h5);
        if (rc == AIM_ERR_UNSUPPORTED) {
            aim_test_skip("no HDF5 in this build: the London variant is not stamped");
        } else {
            CHECK(rc == AIM_OK && aim_h5_theory_cell(h5, &c) == AIM_OK, "the variant converts: %d", (int)rc);
            CHECK(IS(c.terms, "static_B:london") && !HAS(c.unrecorded, "static_E") && !HAS(c.unrecorded, "static_B"),
                  "a field record with B and London orbitals: terms %s unrecorded %s", c.terms, c.unrecorded);
        }
        remove(dst);
        remove(h5);
    }
    free(text);
}

/* A host writes "none" where it has no functional, and free text in the version record where it writes no WFX: neither is a
 * record of a Kohn-Sham functional or of a producer */
static void test_none_functional_and_free_text_version(void)
{
    aim_theory_records r;
    aim_theory_cell c;
    blank(&r);
    snprintf(r.model, sizeof(r.model), "HF");
    snprintf(r.xc_functional, sizeof(r.xc_functional), "none");
    r.pair_unavailable = 1;
    c = classify(&r);
    CHECK(IS(c.pair_density, "none:declared_by_host"),
          "a Hartree-Fock state with the functional none and a pair density declared unavailable: %s", c.pair_density);
    r.pair_unavailable = 0;
    c = classify(&r);
    CHECK(IS(c.pair_density, "exact_determinant:label"), "the functional none is not a functional: %s", c.pair_density);
    snprintf(r.xc_functional, sizeof(r.xc_functional), " None ");
    c = classify(&r);
    CHECK(IS(c.pair_density, "exact_determinant:label"), "the functional None with blanks is not a functional: %s", c.pair_density);
    snprintf(r.xc_functional, sizeof(r.xc_functional), "B3LYP");
    c = classify(&r);
    CHECK(IS(c.pair_density, "none:exchange_correlation_functional"), "a named functional still is one: %s", c.pair_density);

    char src[1024], dst[1024], h5[1024];
    snprintf(src, sizeof(src), "%sh2o_rhf_631gs.wfx", DATA);
    FILE *in = fopen(src, "rb");
    if (!in) {
        aim_test_skip("tests/data/h2o_rhf_631gs.wfx is not there");
        return;
    }
    char *text = (char *)calloc(1u << 21, 1u);
    const size_t n = text ? fread(text, 1u, (1u << 21) - 1u, in) : 0u;
    fclose(in);
    static const char tag[] = "<AIM Extended WFX Version>";
    char *rec = (n > 0u) ? strstr(text, tag) : NULL;
    CHECK(rec != NULL, "the fixture has a version record");
    if (rec) {
        char *line = rec + sizeof(tag) - 1u;
        if (*line == '\n') ++line;
        char *end = strchr(line, '\n');
        CHECK(end != NULL, "the version record has a line");
        static const struct {
            const char *body;
            const char *producer;
        } cases[] = {
            {"none: direct MRA density source, no WFX", "unrecorded"},
            {"AIM-WFX-3.0  TestHost", "TestHost"},
            {"AIM-WFX-3.0  libaim", "unrecorded"},
            {"3.0", "unrecorded"},
        };
        for (size_t k = 0u; end && k < sizeof(cases) / sizeof(cases[0]); ++k) {
            path_in_build(dst, sizeof(dst), "version.wfx");
            path_in_build(h5, sizeof(h5), "version.aimh5");
            remove(h5);
            FILE *out = fopen(dst, "wb");
            CHECK(out != NULL, "the variant is written");
            if (!out) break;
            fwrite(text, 1u, (size_t)(line - text), out);
            fprintf(out, " %s", cases[k].body);
            fputs(end, out);
            fclose(out);
            const int32_t rc = aim_convert_container(dst, h5);
            if (rc == AIM_ERR_UNSUPPORTED) {
                aim_test_skip("no HDF5 in this build: the version variants are not stamped");
                remove(dst);
                break;
            }
            CHECK(rc == AIM_OK && aim_h5_theory_cell(h5, &c) == AIM_OK, "the variant converts: %d", (int)rc);
            CHECK(IS(c.producer, cases[k].producer), "the version record \"%s\" names the producer %s, not %s", cases[k].body,
                  cases[k].producer, c.producer);
            remove(dst);
            remove(h5);
        }
    }
    free(text);
}

/* The time of a state from a WFX: the importer keeps a <Time> record beside the field record, the count of a frame list as
 * wfx_frame_count, and the velocities of the <Nuclear Velocities> record as /geometry/nuclear_velocities_au. A host's AIM-H5
 * states the same in /trajectory and /geometry, and the stamp of the one export must not be more silent than that of the other. */
static void test_time_of_the_wfx_route(void)
{
    char src[1024];
    snprintf(src, sizeof(src), "%sh2o_rhf_631gs.wfx", DATA);
    FILE *in = fopen(src, "rb");
    if (!in) {
        aim_test_skip("tests/data/h2o_rhf_631gs.wfx is not there");
        return;
    }
    char *text = (char *)calloc(1u << 21, 1u);
    const size_t n = text ? fread(text, 1u, (1u << 21) - 1u, in) : 0u;
    fclose(in);
    CHECK(text != NULL && n > 0u, "the fixture is read");
    if (!text || n == 0u) {
        free(text);
        return;
    }
    static const char end_tag[] = "<End of WFX File>";
    char *end = strstr(text, end_tag);
    CHECK(end != NULL, "the fixture ends with its end tag");
    if (end) {
        const size_t body_len = (size_t)(end - text);
        static const struct {
            const char *what;
            const char *time;
        } cases[] = {
            {"a time record", "real_time_slice"},
            {"nuclear velocities", "trajectory_frame"},
            {"a list of two frames", "real_time_slice"},
            {"nothing", "stationary"},
        };
        for (size_t k = 0u; k < sizeof(cases) / sizeof(cases[0]); ++k) {
            char dst[1024], h5[1024];
            path_in_build(dst, sizeof(dst), "time.wfx");
            path_in_build(h5, sizeof(h5), "time.aimh5");
            remove(h5);
            FILE *out = fopen(dst, "wb");
            CHECK(out != NULL, "the variant is written");
            if (!out) break;
            if (k == 2u) {
                fputs("<Time-Dependent Wavefunction Frames>\n<Number of Frames>\n 2\n</Number of Frames>\n", out);
                for (int f = 0; f < 2; ++f) {
                    fprintf(out, "<Frame>\n<AIM Full Frame>\n 1\n</AIM Full Frame>\n<Time Step Index>\n %d\n</Time Step Index>\n"
                                 "<Time Units>\n AU\n</Time Units>\n<Time>\n %.1f\n</Time>\n", f, 0.5 * (double)f);
                    fwrite(text, 1u, body_len, out);
                    fputs("</Frame>\n", out);
                }
                fputs("</Time-Dependent Wavefunction Frames>\n", out);
            } else {
                fwrite(text, 1u, body_len, out);
                if (k == 0u) fputs("<Time Units>\n AU\n</Time Units>\n<Time Step Index>\n 24\n</Time Step Index>\n<Time>\n 1.2e+01\n</Time>\n", out);
                if (k == 1u)
                    fputs("<Nuclear Velocities>\n 1.0e-04 0.0 0.0\n 0.0 2.0e-04 0.0\n 0.0 0.0 3.0e-04\n</Nuclear Velocities>\n", out);
            }
            fputs(end_tag, out);
            fputc('\n', out);
            fclose(out);
            aim_theory_cell c;
            const int32_t rc = aim_convert_container(dst, h5);
            if (rc == AIM_ERR_UNSUPPORTED) {
                aim_test_skip("no HDF5 in this build: the time variants are not stamped");
                remove(dst);
                break;
            }
            CHECK(rc == AIM_OK && aim_h5_theory_cell(h5, &c) == AIM_OK, "the variant with %s converts: %d", cases[k].what, (int)rc);
            CHECK(IS(c.time, cases[k].time), "a WFX with %s stamps time %s, not %s", cases[k].what, cases[k].time, c.time);
            remove(dst);
            remove(h5);
        }
    }
    free(text);
}

/* /aim/theory_cell: written, read back, replaced */
static void test_group_round_trip(void)
{
    char h5[1024], src[1024];
    path_in_build(h5, sizeof(h5), "group.aimh5");
    snprintf(src, sizeof(src), "%sks_rb3lyp_h2o_sto3g.wfx", DATA);
    remove(h5);
    int32_t rc = aim_convert_container(src, h5);
    if (rc == AIM_ERR_UNSUPPORTED) {
        aim_test_skip("no HDF5 in this build: /aim/theory_cell is not written");
        return;
    }
    CHECK(rc == AIM_OK, "convert: %d", (int)rc);
    aim_theory_cell now, stored;
    CHECK(aim_h5_read_theory_cell(h5, &stored) == AIM_ERR_UNSUPPORTED, "a container that no run touched has no group");
    CHECK(aim_h5_write_theory_cell(h5) == AIM_OK, "write the group");
    CHECK(aim_h5_theory_cell(h5, &now) == AIM_OK && aim_h5_read_theory_cell(h5, &stored) == AIM_OK, "read it back");
    char a[2048], b[2048], ca[2048], cb[2048];
    CHECK(aim_theory_cell_format(&now, a, sizeof(a)) == AIM_OK && aim_theory_cell_format(&stored, b, sizeof(b)) == AIM_OK && strcmp(a, b) == 0,
          "the stored cell is the cell now:\n%s\n%s", a, b);
    CHECK(aim_theory_chain_format(&now, ca, sizeof(ca)) == AIM_OK && aim_theory_chain_format(&stored, cb, sizeof(cb)) == AIM_OK && strcmp(ca, cb) == 0,
          "the stored chain is the chain now:\n%s\n%s", ca, cb);
    CHECK(stored.version == 1 && stored.n_unrecorded == now.n_unrecorded && IS(stored.evidence, now.evidence), "version, count and evidence");
    CHECK(aim_h5_write_theory_cell(h5) == AIM_OK && aim_h5_read_theory_cell(h5, &stored) == AIM_OK, "a second write replaces the group");
    CHECK(aim_h5_theory_cell("/nonexistent/none.aimh5", &now) != AIM_OK, "a missing file is an error");
    CHECK(aim_h5_theory_cell(NULL, &now) == AIM_ERR_ARG, "a null path");
    remove(h5);
}

#ifdef AIM_CLI_BIN_PATH
/* One command, its output, and its exit status */
static char *run_command(const char *cmd, int *status_out)
{
    FILE *fp = popen(cmd, "r");
    if (!fp) return NULL;
    size_t cap = 1u << 16, n = 0;
    char *out = (char *)calloc(cap, 1);
    while (out) {
        const size_t got = fread(out + n, 1, cap - n - 1u, fp);
        n += got;
        if (got == 0) break;
        if (n + 1u >= cap) {
            char *bigger = (char *)realloc(out, cap * 2u);
            if (!bigger) break;
            out = bigger;
            memset(out + cap, 0, cap);
            cap *= 2u;
        }
    }
    const int st = pclose(fp);
    if (status_out) *status_out = st;
    return out;
}

static int count_lines_with(const char *text, const char *needle)
{
    int count = 0;
    for (const char *p = text; p && (p = strstr(p, needle)) != NULL; p += strlen(needle)) ++count;
    return count;
}

/* aim inspect, aim run and aim verify --audit print the stamp, and the run writes the same stamp into its container */
static void test_command_line(void)
{
    char cmd[4096], h5[1024], wfx[1024];
    snprintf(wfx, sizeof(wfx), "%sh2o_rhf_631gs.wfx", DATA);
    snprintf(cmd, sizeof(cmd), "\"%s\" inspect \"%s\" 2>&1", AIM_CLI_BIN_PATH, wfx);
    char *out = run_command(cmd, NULL);
    CHECK(out != NULL && strstr(out, "INSPECT ") != NULL, "inspect still prints its own line: %s", out ? out : "(none)");
    CHECK(out != NULL && count_lines_with(out, "  THEORY_CELL corner=rho picture=nonrel ") == 1 &&
          count_lines_with(out, "  THEORY_CHAIN nuclei=clamped(m->inf) c=inf(nonrel) ") == 1,
          "inspect prints one THEORY_CELL and one THEORY_CHAIN line: %s", out ? out : "(none)");
    CHECK(out != NULL && strstr(out, "INSPECT ") != NULL && strstr(out, "THEORY_CELL") != NULL &&
          strstr(out, "INSPECT ") < strstr(out, "THEORY_CELL"), "after its own line");
    free(out);

    /* the stamp alone, from the records, with no wavefunction loaded */
    snprintf(cmd, sizeof(cmd), "\"%s\" inspect --stamp \"%s\" 2>&1", AIM_CLI_BIN_PATH, wfx);
    out = run_command(cmd, NULL);
    CHECK(out != NULL && strstr(out, "INSPECT ") == NULL && count_lines_with(out, "  THEORY_CELL corner=rho picture=nonrel ") == 1 &&
          count_lines_with(out, "  THEORY_CHAIN ") == 1, "inspect --stamp prints the two lines alone: %s", out ? out : "(none)");
    free(out);
    snprintf(cmd, sizeof(cmd), "\"%s\" inspect --stamp \"%s/test_theory_cell_missing.wfx\" 2>&1", AIM_CLI_BIN_PATH, AIM_BINARY_DIR);
    out = run_command(cmd, NULL);
    CHECK(out != NULL && strstr(out, "THEORY_CELL unreadable") != NULL, "a file that is not there: %s", out ? out : "(none)");
    free(out);

    /* a state with quantum nuclei, run: the run partitions on rho and the stamp says so */
    snprintf(wfx, sizeof(wfx), "%shdp_mc_species.wfx", DATA);
    path_in_build(h5, sizeof(h5), "cli.aimh5");
    remove(h5);
    snprintf(cmd, sizeof(cmd), "\"%s\" run \"%s\" --aimh5 \"%s\" --bie off --cpus 2 -q 2>&1", AIM_CLI_BIN_PATH, wfx, h5);
    int st = 0;
    out = run_command(cmd, &st);
    free(out);
    snprintf(cmd, sizeof(cmd), "\"%s\" verify --audit \"%s\" 2>&1", AIM_CLI_BIN_PATH, h5);
    out = run_command(cmd, NULL);
    CHECK(out != NULL && count_lines_with(out, "THEORY_CELL ") == 1 && count_lines_with(out, "THEORY_CHAIN ") == 1,
          "verify --audit prints one THEORY_CELL and one THEORY_CHAIN line: %s", out ? out : "(none)");
    CHECK(out != NULL && strstr(out, "THEORY_CELL corner=gamma_mc picture=nonrel ") != NULL &&
          strstr(out, " partition=rho bie=not_requested ") != NULL,
          "designated gamma_mc, partitioned on rho: %s", out ? out : "(none)");
    CHECK(out != NULL && strstr(out, "quantum(H+D)") != NULL, "the chain names the quantum nuclei");
    free(out);
    aim_theory_cell now, stored;
    CHECK(aim_h5_read_theory_cell(h5, &stored) == AIM_OK, "aim run wrote /aim/theory_cell");
    CHECK(aim_h5_theory_cell(h5, &now) == AIM_OK && IS(stored.corner, now.corner) && IS(stored.terms, now.terms) &&
          IS(stored.partition, "rho") && IS(stored.partition, now.partition) && IS(stored.chain_ops, now.chain_ops) &&
          IS(stored.chain_nuclei, "quantum(H+D)"), "the stored stamp is the stamp of the container now: partition %s", stored.partition);
    remove(h5);
}
#endif

int main(void)
{
    FILE *probe = fopen(DATA "h2o_rhf_631gs.wfx", "rb");
    if (!probe) {
        aim_test_skip("tests/data is not there");
        return aim_test_status(0);
    }
    fclose(probe);
    test_records_of_every_corner();
    test_pair_density();
    test_full_ci_and_active_space();
    test_terms_time_and_fields();
    test_fixtures();
    test_london_records();
    test_none_functional_and_free_text_version();
    test_time_of_the_wfx_route();
    test_group_round_trip();
    test_refusal_words_survive_the_stamp();
#ifdef AIM_CLI_BIN_PATH
    if (aim_has_hdf5()) test_command_line();
#endif
    if (g_fail) return 1;
    printf("PASS: the theory stamp and its chain are read from records, with unrecorded where a host is silent\n");
    return aim_test_status(0);
}
