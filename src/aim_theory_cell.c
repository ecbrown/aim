/*
 * aim_theory_cell.c -- the theory stamp: the cell of a state in the coordinate space of the theory, and the chain of limits
 * and approximations by which the state is reached from the full theory
 *
 * A state is stamped from the records its host wrote and from nothing else (CONVENTIONS.md 4.13, and the rule of 4.11 that
 * absence is not agreement). aim_h5_read_theory_records reads the evidence from a container, presence first and never a
 * converter default; aim_theory_cell_classify turns it into the stamp and the chain and is a pure function of it;
 * aim_h5_write_theory_cell stores both for a run as /aim/theory_cell. A coordinate or term that no record states is
 * "unrecorded" or is listed in `unrecorded`: it is never taken from a Hamiltonian label (terms), an energy, or an orbital
 * occupation.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_h5_internal.h"
#ifdef AIM_HAVE_HDF5
#  include "aim_wfx_internal.h"
#endif

#include <ctype.h>

/* ------------------------------------------------------------------------------------------------------------------ */
/* Text helpers (file-local names carry the aim_tc_ prefix: the hosted copy is one translation unit)                    */
/* ------------------------------------------------------------------------------------------------------------------ */

static void aim_tc_set(char *dst, size_t cap, const char *src)
{
    if (!dst || cap == 0u) return;
    const size_t len = src ? strlen(src) : 0u;
    const size_t keep = len < cap ? len : cap - 1u;
    if (keep) memcpy(dst, src, keep);
    dst[keep] = '\0';
}

/* a token of the THEORY_CELL line: no blank, comma or '=' (blank runs and those characters become '_') */
static void aim_tc_token(char *dst, size_t cap, const char *src)
{
    if (!dst || cap == 0u) return;
    size_t k = 0u;
    for (const char *p = src ? src : ""; *p && k + 1u < cap; ++p) {
        const unsigned char c = (unsigned char)*p;
        dst[k++] = (isspace(c) || c == ',' || c == '=') ? '_' : (char)c;
    }
    dst[k] = '\0';
}

static void aim_tc_lower(char *dst, size_t cap, const char *src)
{
    if (!dst || cap == 0u) return;
    size_t k = 0u;
    for (const char *p = src ? src : ""; *p && k + 1u < cap; ++p) dst[k++] = (char)tolower((unsigned char)*p);
    dst[k] = '\0';
}

/* case-insensitive test that `word` occurs in `s` */
static int aim_tc_has_word(const char *s, const char *word)
{
    if (!s || !word || !*word) return 0;
    const size_t n = strlen(word);
    for (; *s; ++s) {
        size_t k = 0u;
        while (k < n && s[k] && toupper((unsigned char)s[k]) == toupper((unsigned char)word[k])) ++k;
        if (k == n) return 1;
    }
    return 0;
}

/* a word of the Hartree-Fock family among the alphanumeric tokens of a method label: R-RHF, 4C-HF, C-GHF + NEO, X2C-HF */
static int aim_tc_hf_label(const char *label)
{
    static const char *const family[] = {"HF", "RHF", "UHF", "ROHF", "GHF", "DHF"};
    if (!label) return 0;
    const char *p = label;
    while (*p) {
        while (*p && !isalnum((unsigned char)*p)) ++p;
        const char *start = p;
        while (*p && isalnum((unsigned char)*p)) ++p;
        const size_t n = (size_t)(p - start);
        if (n == 0u || n >= 16u) continue;
        char tok[16];
        for (size_t k = 0u; k < n; ++k) tok[k] = (char)toupper((unsigned char)start[k]);
        tok[n] = '\0';
        for (size_t f = 0u; f < sizeof(family) / sizeof(family[0]); ++f) {
            if (strcmp(tok, family[f]) == 0) return 1;
        }
    }
    return 0;
}

/* a method label whose CI is complete in its space: FCI, CASSCF or CASCI among its alphanumeric tokens (SA-CASSCF, NEO-CASCI).
 * RASSCF, GASSCF and a bare "CI" truncate the expansion or do not say, so they are not on the list. */
static int aim_tc_complete_ci_label(const char *label)
{
    static const char *const family[] = {"FCI", "CASSCF", "CASCI"};
    /* the solvers that approximate the complete expansion of a space (density-matrix renormalization group, quantum Monte Carlo, the
     * variational 2-RDM, selected CI): a label with one of these among its tokens does not say that the expansion is complete */
    static const char *const approximate[] = {"DMRG", "MPS", "QMC", "FCIQMC", "AFQMC", "VMC", "DMC", "V2RDM", "SCI", "HCI", "SHCI", "CIPSI"};
    if (!label) return 0;
    for (const char *q = label; *q;) {
        while (*q && !isalnum((unsigned char)*q)) ++q;
        const char *start = q;
        while (*q && isalnum((unsigned char)*q)) ++q;
        const size_t n = (size_t)(q - start);
        if (n == 0u || n >= 8u) continue;
        char tok[8];
        for (size_t k = 0u; k < n; ++k) tok[k] = (char)toupper((unsigned char)start[k]);
        tok[n] = '\0';
        for (size_t f = 0u; f < sizeof(approximate) / sizeof(approximate[0]); ++f) {
            if (strcmp(tok, approximate[f]) == 0) return 0;
        }
    }
    const char *p = label;
    while (*p) {
        while (*p && !isalnum((unsigned char)*p)) ++p;
        const char *start = p;
        while (*p && isalnum((unsigned char)*p)) ++p;
        const size_t n = (size_t)(p - start);
        if (n == 0u || n >= 8u) continue;
        char tok[8];
        for (size_t k = 0u; k < n; ++k) tok[k] = (char)toupper((unsigned char)start[k]);
        tok[n] = '\0';
        for (size_t f = 0u; f < sizeof(family) / sizeof(family[0]); ++f) {
            if (strcmp(tok, family[f]) == 0) return 1;
        }
    }
    return 0;
}

/* the label of a Kohn-Sham model: RKS, UKS, ROKS, GKS, DKS, KS or DFT among its alphanumeric tokens (the rule of the loader) */
static int aim_tc_ks_label(const char *label)
{
    static const char *const family[] = {"RKS", "UKS", "ROKS", "GKS", "DKS", "KS", "DFT"};
    if (!label) return 0;
    const char *p = label;
    while (*p) {
        while (*p && !isalnum((unsigned char)*p)) ++p;
        const char *start = p;
        while (*p && isalnum((unsigned char)*p)) ++p;
        const size_t n = (size_t)(p - start);
        if (n == 0u || n >= 8u) continue;
        char tok[8];
        for (size_t k = 0u; k < n; ++k) tok[k] = (char)toupper((unsigned char)start[k]);
        tok[n] = '\0';
        for (size_t f = 0u; f < sizeof(family) / sizeof(family[0]); ++f) {
            if (strcmp(tok, family[f]) == 0) return 1;
        }
    }
    return 0;
}

/* the functional label of Hartree-Fock: HF, HARTREE-FOCK, or HF(1.000000) */
/* the spellings that a host writes where it has no functional: no record of one */
static int aim_tc_no_functional(const char *text)
{
    while (*text && isspace((unsigned char)*text)) ++text;
    size_t n = strlen(text);
    while (n > 0u && isspace((unsigned char)text[n - 1u])) --n;
    if (n == 0u) return 1;
    char low[8];
    if (n >= sizeof(low)) return 0;
    for (size_t k = 0u; k < n; ++k) low[k] = (char)tolower((unsigned char)text[k]);
    low[n] = '\0';
    return strcmp(low, "none") == 0 || strcmp(low, "n/a") == 0 || strcmp(low, "na") == 0 || strcmp(low, "null") == 0 ||
           strcmp(low, "-") == 0;
}

static int aim_tc_hf_functional(const char *text)
{
    while (*text && isspace((unsigned char)*text)) ++text;
    size_t n = strlen(text);
    while (n > 0u && isspace((unsigned char)text[n - 1u])) --n;
    if ((n == 2u && strncmp(text, "HF", 2u) == 0) || (n == 12u && strncmp(text, "HARTREE-FOCK", 12u) == 0) ||
        (n == 12u && strncmp(text, "HARTREE_FOCK", 12u) == 0)) return 1;
    if (n > 3u && (text[0] == 'H' || text[0] == 'h') && (text[1] == 'F' || text[1] == 'f') && text[2] == '(' && text[n - 1u] == ')') {
        char *e = NULL;
        const double f = strtod(text + 3, &e);
        return e != text + 3 && e == text + n - 1u && fabs(f - 1.0) <= 1e-6;
    }
    return 0;
}

/* append `item` to a comma list when it fits (every list here is far longer than its longest legal content) */
static void aim_tc_append(char *list, size_t cap, const char *item)
{
    const size_t used = strlen(list), len = strlen(item);
    if (used + len + (used ? 1u : 0u) + 1u > cap) return;
    size_t at = used;
    if (used) list[at++] = ',';
    memcpy(list + at, item, len + 1u);
}

/* ------------------------------------------------------------------------------------------------------------------ */
/* The stamp                                                                                                            */
/* ------------------------------------------------------------------------------------------------------------------ */

enum { AIM_TC_PRESENT = 1, AIM_TC_OFF = 0, AIM_TC_UNREC = -1 };

typedef struct aim_tc_term {
    const char *name;
    int state;            /* AIM_TC_PRESENT, AIM_TC_OFF or AIM_TC_UNREC */
    char qualifier[40];   /* "" or the text after ':' */
} aim_tc_term;

/* the field that an `effective_id` of /aim/selector names */
static void aim_tc_partition_name(const char *selector, char *out, size_t cap)
{
    if (strcmp(selector, "rho") == 0) aim_tc_set(out, cap, "rho");
    else if (strcmp(selector, "J0_space") == 0) aim_tc_set(out, cap, "j0");
    else if (strcmp(selector, "gamma_MC") == 0) aim_tc_set(out, cap, "gamma_mc");
    else if (strcmp(selector, "gamma_MC_rel") == 0) aim_tc_set(out, cap, "gamma_mc_rel");
    else {
        char low[24], tok[24];
        aim_tc_lower(low, sizeof(low), selector);
        aim_tc_token(tok, sizeof(tok), low);
        (void)snprintf(out, cap, "other:%.17s", tok);
    }
}

int32_t aim_theory_cell_classify(const aim_theory_records *r, aim_theory_cell *c)
{
    if (!r || !c) return AIM_ERR_ARG;
    memset(c, 0, sizeof(*c));
    c->version = 1;
    char unrec[sizeof(c->unrecorded)] = "";
    char evidence[sizeof(c->evidence)] = "";

    /* ---- picture ---- */
    const char *picture = "unrecorded";
    if (r->readable) {
        const int x2c_record = r->has_one_electron_operator != 0;
        const int x2c_label = aim_tc_has_word(r->hamiltonian, "X2C");
        const int other_label = aim_tc_has_word(r->hamiltonian, "DKH") || aim_tc_has_word(r->hamiltonian, "ZORA") ||
                                aim_tc_has_word(r->hamiltonian, "BSS");
        if (r->has_four_component_flag && r->is_four_component) {
            picture = "dirac_4c";
        } else if (x2c_record || x2c_label) {
            picture = "x2c_2c";
            if (!x2c_record) aim_tc_append(evidence, sizeof(evidence), "picture:label");
        } else if (other_label) {
            picture = "other";
        } else if (r->has_spinor_flag && r->is_spinor) {
            picture = "pauli_2c";
        } else if (r->has_spinor_flag || r->has_four_component_flag) {
            picture = "nonrel";
        }
    }
    aim_tc_set(c->picture, sizeof(c->picture), picture);
    if (strcmp(picture, "unrecorded") == 0) aim_tc_append(unrec, sizeof(unrec), "picture");

    /* ---- species ---- */
    char species[sizeof(c->species)] = "";
    if (r->readable && r->n_electrons >= 0) {
        aim_tc_append(species, sizeof(species), "e:1:fermion");
        const int32_t n = r->n_species < AIM_THEORY_SPECIES_MAX ? r->n_species : AIM_THEORY_SPECIES_MAX;
        for (int32_t k = 0; k < n; ++k) {
            char sym[16], stat[12], item[64];
            aim_tc_token(sym, sizeof(sym), r->species_symbol[k][0] ? r->species_symbol[k] : "species");
            aim_tc_lower(stat, sizeof(stat), r->species_statistics[k]);
            (void)snprintf(item, sizeof(item), "%s:%.7g:%s", sym, r->species_mass_me[k], stat[0] ? stat : "unrecorded");
            aim_tc_append(species, sizeof(species), item);
        }
        if (r->n_species > 0) {
            /* a count beyond the evidence that the record holds is still a species that is there */
            for (int32_t k = n; k < r->n_species; ++k) aim_tc_append(species, sizeof(species), "species:0:unrecorded");
        }
    } else {
        aim_tc_set(species, sizeof(species), "unrecorded");
        aim_tc_append(unrec, sizeof(unrec), "species");
    }
    aim_tc_set(c->species, sizeof(c->species), species);

    /* ---- corner: the field the theory designates, from the picture and the species alone ---- */
    {
        const int multi = r->n_species > 0;
        const char *corner = "unrecorded";
        if (strcmp(picture, "unrecorded") != 0) {
            if (strcmp(picture, "dirac_4c") == 0) corner = multi ? "gamma_mc_rel" : "j0";
            else corner = multi ? "gamma_mc" : "rho";
        }
        aim_tc_set(c->corner, sizeof(c->corner), corner);
    }

    /* ---- terms: records only, never the Hamiltonian label ---- */
    aim_tc_term t[10];
    memset(t, 0, sizeof(t));
    t[0].name = "coulomb";        t[1].name = "gaunt";   t[2].name = "breit";   t[3].name = "ssss";
    t[4].name = "finite_nucleus"; t[5].name = "qed_vp";  t[6].name = "qed_se";  t[7].name = "static_E";
    t[8].name = "static_B";       t[9].name = "ri_cholesky";
    for (int k = 0; k < 10; ++k) t[k].state = AIM_TC_UNREC;
    if (r->readable) {
        const int cls = r->has_integral_classes != 0;
        const int bare = r->has_one_electron_operator && r->x2c_bare_coulomb;
        /* coulomb: a kept class, the bare Coulomb operator of the X2C record, or a manifest that lists the term */
        if ((cls && (r->integral_classes[0] == 1 || r->integral_classes[1] == 1 || r->integral_classes[2] == 1)) || bare ||
            r->native_two_electron) {
            t[0].state = AIM_TC_PRESENT;
        } else if (cls && r->integral_classes[0] == 0 && r->integral_classes[1] == 0 && r->integral_classes[2] == 0) {
            t[0].state = AIM_TC_OFF;
        }
        /* gaunt: the metadata of 4.11.13 if there is one, else the GT bit of the classes. The nonrelativistic picture is the
         * limit c -> infinity (the first steps of the chain), in which the interaction is the Coulomb operator alone. */
        if (r->native4c_gaunt >= 0) t[1].state = r->native4c_gaunt == 1 ? AIM_TC_PRESENT : AIM_TC_OFF;
        else if (cls) t[1].state = r->integral_classes[3] == 1 ? AIM_TC_PRESENT : AIM_TC_OFF;
        else if (bare || strcmp(picture, "nonrel") == 0) t[1].state = AIM_TC_OFF;
        /* breit: the retardation record only; a DCB label and the GT bit do not establish it (4.11.13). The instantaneous
         * Breit operator contains the Gaunt operator, so a recorded absence of Gaunt is an absence of Breit. */
        if (r->native4c_retardation >= 0) t[2].state = r->native4c_retardation == 1 ? AIM_TC_PRESENT : AIM_TC_OFF;
        else if (bare || strcmp(picture, "nonrel") == 0 || t[1].state == AIM_TC_OFF) t[2].state = AIM_TC_OFF;
        /* ssss: the SS bit of the classes; a state with no small-component functions has no (SS|SS) class */
        if (cls) t[3].state = r->integral_classes[2] == 1 ? AIM_TC_PRESENT : AIM_TC_OFF;
        else if (bare || (strcmp(picture, "unrecorded") != 0 && strcmp(picture, "dirac_4c") != 0)) t[3].state = AIM_TC_OFF;
        /* finite nucleus */
        if (strcmp(r->nuclear_model, "GAUSSIAN") == 0) {
            t[4].state = AIM_TC_PRESENT;
            aim_tc_set(t[4].qualifier, sizeof(t[4].qualifier), "gaussian");
        } else if (strcmp(r->nuclear_model, "POINT") == 0) {
            t[4].state = AIM_TC_OFF;
        }
        /* static fields: the record of the frame, never the default zero arrays */
        if (r->has_field_record) {
            t[7].state = r->efield_norm > 0.0 ? AIM_TC_PRESENT : AIM_TC_OFF;
            t[8].state = r->bfield_norm > 0.0 ? AIM_TC_PRESENT : AIM_TC_OFF;
            if (t[8].state == AIM_TC_PRESENT) aim_tc_set(t[8].qualifier, sizeof(t[8].qualifier), r->london_giao ? "london" : "plain");
        }
        /* the approximation of the two-electron operator: only its declaration can be recorded (4.11.4) */
        if (r->has_two_electron_approximation) {
            t[9].state = AIM_TC_PRESENT;
            char low[32], tok[32];
            aim_tc_lower(low, sizeof(low), r->approximation_method);
            aim_tc_token(tok, sizeof(tok), low);
            aim_tc_set(t[9].qualifier, sizeof(t[9].qualifier), tok[0] ? tok : "declared");
        }
    }
    char terms[sizeof(c->terms)] = "";
    char term_unrec[sizeof(c->unrecorded)] = "";
    for (int k = 0; k < 10; ++k) {
        if (t[k].state == AIM_TC_PRESENT) {
            char item[64];
            (void)snprintf(item, sizeof(item), "%s%s%s", t[k].name, t[k].qualifier[0] ? ":" : "", t[k].qualifier);
            aim_tc_append(terms, sizeof(terms), item);
        } else if (t[k].state == AIM_TC_UNREC) {
            aim_tc_append(term_unrec, sizeof(term_unrec), t[k].name);
        }
    }
    aim_tc_set(c->terms, sizeof(c->terms), terms[0] ? terms : "none");

    /* ---- pair density: the first rule that a record satisfies ---- */
    char pair[sizeof(c->pair_density)] = "";
    {
        const int four = strcmp(picture, "dirac_4c") == 0;
        const char *exact_active = four ? "correlated_4c_cumulant" : "exact_active_2rdm";
        /* The active space of the pair density against the whole orbital space, from records only. 1: the active space is the
         * whole space and every electron is active (no inactive orbital, no frozen core, no truncated virtuals); 2: it is
         * less; 0: no record states it. The full CI of the basis is that, in a complete-active-space or FCI label. */
        const char *ci_label = r->method[0] ? r->method : r->model;
        int space = 0;
        if (r->active_orbitals > 0 && r->full_orbitals > 0) {
            space = (r->active_orbitals == r->full_orbitals) ? 1 : 2;
            if (space == 1 && r->active_electrons >= 0 && r->n_electrons >= 0 && r->active_electrons != r->n_electrons) space = 2;
        }
        /* A state with quantum species is a CI over the electronic and the nuclear spaces: the electronic space alone never makes it
         * the full CI. Its species have their own record (/system/species_active_spaces): the full CI needs the record of every
         * species, each saying that its whole space is active and every one of its particles. 1: all of them say so; 2: a record
         * says that a space or a particle count is less; 0: a species has no record (absence is not agreement). */
        int species_space = 0;
        if (r->n_species > 0) {
            int missing = r->n_species > AIM_THEORY_SPECIES_MAX, less = 0;
            for (int32_t k = 0; k < r->n_species && k < AIM_THEORY_SPECIES_MAX; ++k) {
                if (r->species_orbitals[k] < 1 || r->species_particles[k] < 1 || r->species_active_orbitals[k] < 0 ||
                    r->species_active_particles[k] < 0) missing = 1;
                else if (r->species_active_orbitals[k] != r->species_orbitals[k] || r->species_active_particles[k] != r->species_particles[k]) less = 1;
            }
            species_space = less ? 2 : (missing ? 0 : 1);
        }
        const int less_space = space == 2 || (r->n_species > 0 && species_space == 2);
        const int full_ci = space == 1 && aim_tc_complete_ci_label(ci_label) && (r->n_species == 0 || species_space == 1);
        /* a functional that is not Hartree-Fock, or a Kohn-Sham model label, is a record that the state is no determinant */
        const int xc_named = !aim_tc_no_functional(r->xc_functional);
        const int xc_label = xc_named && !aim_tc_hf_functional(r->xc_functional);
        const int ks_label = !xc_named && aim_tc_ks_label(r->model);
        char low[64], tok[64];
        if (!r->readable) {
            /* nothing was read */
        } else if (r->has_xc_definition) {
            aim_tc_lower(low, sizeof(low), r->xc_name);
            aim_tc_token(tok, sizeof(tok), low);
            (void)snprintf(pair, sizeof(pair), "model:%.40s", tok[0] ? tok : "ks_functional");
        } else if (r->species_mixed_pair) {
            /* the electron-nucleus pair 2-RDM of a quantum species: the full CI of every space of the state, or a CI in a part of them */
            if (full_ci) {
                aim_tc_set(pair, sizeof(pair), "exact_fci:species_mixed");
                aim_tc_append(evidence, sizeof(evidence), "pair_density:label");
            } else {
                (void)snprintf(pair, sizeof(pair), "%s:species_mixed", exact_active);
            }
        } else if (strcmp(r->rank2_status, "AVAILABLE") == 0 && strcmp(r->rank2_kind, "HF_DETERMINANT") == 0) {
            /* the host exports the pair density of a determinant under the density kind that says so */
            aim_tc_set(pair, sizeof(pair), "exact_determinant:hf_determinant");
        } else if (strcmp(r->rank2_status, "AVAILABLE") == 0 &&
                   (strcmp(r->rank2_kind, "CC_LAMBDA_UNRELAXED") == 0 || strcmp(r->rank2_kind, "EOM_CC_UNRELAXED") == 0)) {
            /* the pair of a coupled-cluster state that its host wrote, of the kind of its one-particle density (CONVENTIONS.md 4.9):
             * the Hermitian part of the unrelaxed Lagrangian density. It reproduces the host's energy and is not N-representable, which
             * aim does not require; it is no CI pair and no model, so it has a class of its own, named by its kind. */
            (void)snprintf(pair, sizeof(pair), "cc_unrelaxed_pair:%s",
                           strcmp(r->rank2_kind, "CC_LAMBDA_UNRELAXED") == 0 ? "cc_lambda" : "eom_cc");
        } else if (strcmp(r->rank2_status, "AVAILABLE") == 0 || strcmp(r->rank2_status, "ACTIVE_SPACE_ONLY") == 0) {
            /* a pair density of a CI state: the full CI of the basis, a CI in an active space, or no record says which */
            if (full_ci) {
                aim_tc_set(pair, sizeof(pair), "exact_fci");
                aim_tc_append(evidence, sizeof(evidence), "pair_density:label");
            } else if (less_space) {
                if (strcmp(r->rank2_status, "ACTIVE_SPACE_ONLY") == 0 && r->rank2_reconstruction == 0)
                    aim_tc_set(pair, sizeof(pair), "none:active_space_only");
                else if (strcmp(r->rank2_status, "ACTIVE_SPACE_ONLY") == 0)
                    (void)snprintf(pair, sizeof(pair), "%s:%s", exact_active, r->rank2_reconstruction == 1 ? "reconstructed" : "active_space");
                else
                    aim_tc_set(pair, sizeof(pair), exact_active);
            }
        } else if (strcmp(r->rank2_status, "APPROXIMATE") == 0) {
            aim_tc_set(pair, sizeof(pair), "model:approximate");
        } else if (strncmp(r->rank1_kind, "CC_", 3) == 0 || strncmp(r->rank1_kind, "EOM_CC_", 7) == 0) {
            /* a coupled-cluster density kind without a pair density that is available: the one-particle density only */
            aim_tc_set(pair, sizeof(pair), "cc_1rdm_only");
        } else if (strcmp(r->rank2_status, "UNAVAILABLE") == 0) {
            aim_tc_set(pair, sizeof(pair), "none:unavailable");
        } else if (r->pair_unavailable == 1 || xc_label || ks_label || r->has_core_potential) {
            /* the records name what keeps the pair density from being exact (4.11.11): the host's own statement, a
             * functional other than Hartree-Fock, a Kohn-Sham model label, a pseudopotential or an ECP */
            const char *why = (xc_label || ks_label) ? "exchange_correlation_functional"
                              : (r->has_core_potential == 2 ? "pseudopotential"
                                 : (r->has_core_potential ? "effective_core_potential"
                                    : (strcmp(r->import_source, "molden") == 0 ? "molden_no_method_record" : "declared_by_host")));
            (void)snprintf(pair, sizeof(pair), "none:%s", why);
        } else if (r->import_declared_determinant == 1) {
            /* an import was told that the state is one Hartree-Fock determinant (aim_molden_options): its exchange is the pair density */
            aim_tc_set(pair, sizeof(pair), "exact_determinant:user_declared");
        } else if (r->n_electrons == 1 && r->n_species == 0) {
            /* one electron and clamped nuclei: no electron pair. With quantum nuclei the electron-nucleus pair is not recorded. */
            if (full_ci) {
                aim_tc_set(pair, sizeof(pair), "exact_fci");
                aim_tc_append(evidence, sizeof(evidence), "pair_density:label");
            } else {
                aim_tc_set(pair, sizeof(pair), "exact_determinant:one_electron");
            }
        } else if (aim_tc_hf_label(r->method[0] ? r->method : r->model)) {
            aim_tc_set(pair, sizeof(pair), "exact_determinant:label");
            aim_tc_append(evidence, sizeof(evidence), "pair_density:label");
        }
    }
    if (!pair[0]) {
        aim_tc_set(pair, sizeof(pair), "unrecorded");
        aim_tc_append(unrec, sizeof(unrec), "pair_density");
    }
    aim_tc_set(c->pair_density, sizeof(c->pair_density), pair);

    /* ---- time: the velocities, then the time records, else the format's stationary state ---- */
    if (r->has_velocities) aim_tc_set(c->time, sizeof(c->time), "trajectory_frame");
    else if (r->has_frames || r->time_au != 0.0 || r->time_step_index > 0) aim_tc_set(c->time, sizeof(c->time), "real_time_slice");
    else aim_tc_set(c->time, sizeof(c->time), "stationary");

    /* ---- method: as recorded ---- */
    {
        const char *label = r->method[0] ? r->method : r->model;
        if (strncmp(c->pair_density, "exact_fci", 9) == 0 && (c->pair_density[9] == '\0' || c->pair_density[9] == ':')) {
            /* the full CI of the basis, as the records state it; the label that the host gave is kept after the colon */
            char tok[sizeof(c->method)];
            aim_tc_token(tok, sizeof(tok), label);
            if (strcmp(tok, "FCI") == 0) aim_tc_set(c->method, sizeof(c->method), "FCI");
            else (void)snprintf(c->method, sizeof(c->method), "FCI:%.80s", tok);
        } else if (label[0]) {
            aim_tc_token(c->method, sizeof(c->method), label);
        } else {
            aim_tc_set(c->method, sizeof(c->method), "unrecorded");
            aim_tc_append(unrec, sizeof(unrec), "method");
        }
    }

    /* ---- the unrecorded list: coordinates first, then terms ---- */
    if (term_unrec[0]) {
        if (unrec[0]) aim_tc_append(unrec, sizeof(unrec), term_unrec);
        else aim_tc_set(unrec, sizeof(unrec), term_unrec);
    }
    {
        int32_t n = 0;
        for (const char *p = unrec; *p; ++p) {
            if (p == unrec || *p == ',') ++n;
        }
        c->n_unrecorded = unrec[0] ? n : 0;
    }
    aim_tc_set(c->unrecorded, sizeof(c->unrecorded), unrec[0] ? unrec : "none");

    /* ---- the run ---- */
    if (!r->has_run) {
        aim_tc_set(c->partition, sizeof(c->partition), "unrun");
        aim_tc_set(c->bie, sizeof(c->bie), "unrun");
    } else {
        if (strcmp(r->run_status, "refused") == 0) aim_tc_set(c->partition, sizeof(c->partition), "refused");
        else if (r->selector[0]) aim_tc_partition_name(r->selector, c->partition, sizeof(c->partition));
        else aim_tc_set(c->partition, sizeof(c->partition), "unrecorded");
        char bie[sizeof(c->bie)];
        aim_tc_token(bie, sizeof(bie), r->bie_status);
        aim_tc_set(c->bie, sizeof(c->bie), bie[0] ? bie : "unrecorded");
    }
    aim_tc_token(c->producer, sizeof(c->producer), r->producer);
    if (!c->producer[0]) aim_tc_set(c->producer, sizeof(c->producer), "unrecorded");
    aim_tc_set(c->evidence, sizeof(c->evidence), evidence[0] ? evidence : "records");

    /* ---- the reduction chain: the limits and approximations from the full theory, one step each, in a fixed order ---- */
    {
        /* nuclei: the species of the state; with none recorded the nuclei are the classical points of the file (m -> infinity) */
        if (!r->readable) {
            aim_tc_set(c->chain_nuclei, sizeof(c->chain_nuclei), "unrecorded");
        } else if (r->n_species == 0) {
            aim_tc_set(c->chain_nuclei, sizeof(c->chain_nuclei), "clamped(m->inf)");
        } else {
            char list[48] = "";
            const int32_t n = r->n_species < AIM_THEORY_SPECIES_MAX ? r->n_species : AIM_THEORY_SPECIES_MAX;
            for (int32_t k = 0; k < n; ++k) {
                char sym[16];
                aim_tc_token(sym, sizeof(sym), r->species_symbol[k][0] ? r->species_symbol[k] : "species");
                const size_t used = strlen(list), len = strlen(sym);
                if (used + len + (used ? 1u : 0u) + 1u > sizeof(list)) break;
                if (used) list[used] = '+';
                memcpy(list + used + (used ? 1u : 0u), sym, len + 1u);
            }
            (void)snprintf(c->chain_nuclei, sizeof(c->chain_nuclei), "quantum(%s)", list);
        }
        /* c: the nonrelativistic picture is the limit c -> infinity; a relativistic picture carries the c of its records */
        {
            const int four = strcmp(picture, "dirac_4c") == 0, x2c = strcmp(picture, "x2c_2c") == 0;
            if (strcmp(picture, "nonrel") == 0) {
                aim_tc_set(c->chain_c, sizeof(c->chain_c), "inf(nonrel)");
            } else if ((four || x2c) && r->c_declared != 0 && r->c_au > 0.0) {
                if (fabs(r->c_au / AIM_C_AU - 1.0) < 1e-6) aim_tc_set(c->chain_c, sizeof(c->chain_c), "physical");
                else (void)snprintf(c->chain_c, sizeof(c->chain_c), "%.9g(scaled)", r->c_au);
            } else {
                aim_tc_set(c->chain_c, sizeof(c->chain_c), "unrecorded");
            }
        }
        /* picture */
        if (strcmp(picture, "x2c_2c") == 0) {
            aim_tc_set(c->chain_picture, sizeof(c->chain_picture), "x2c_2c(O(a2Z2))");
        } else if (strcmp(picture, "other") == 0) {
            const char *word = aim_tc_has_word(r->hamiltonian, "DKH") ? "dkh" : (aim_tc_has_word(r->hamiltonian, "ZORA") ? "zora" : "bss");
            (void)snprintf(c->chain_picture, sizeof(c->chain_picture), "other(%s)", word);
        } else {
            aim_tc_set(c->chain_picture, sizeof(c->chain_picture), picture);
        }
        /* ops: the interaction operators that the records state present, Coulomb then Gaunt then Breit then (SS|SS);
         * a trailing ? when one of the four is not stated either way */
        {
            char ops[sizeof(c->chain_ops)] = "";
            int present = 0, unknown = 0;
            for (int k = 0; k < 4; ++k) {
                if (t[k].state == AIM_TC_PRESENT) {
                    const size_t used = strlen(ops);
                    (void)snprintf(ops + used, sizeof(ops) - used, "%s%s", used ? "+" : "", t[k].name);
                    ++present;
                } else if (t[k].state == AIM_TC_UNREC) {
                    ++unknown;
                }
            }
            if (!present) aim_tc_set(ops, sizeof(ops), unknown ? "unrecorded" : "none");
            else if (unknown) (void)snprintf(ops + strlen(ops), sizeof(ops) - strlen(ops), "?");
            aim_tc_set(c->chain_ops, sizeof(c->chain_ops), ops);
        }
        /* twoe: only a declaration can be recorded; "exact" is reserved for a record that states it, and none does */
        if (t[9].state == AIM_TC_PRESENT) {
            char low[32];
            aim_tc_lower(low, sizeof(low), r->approximation_method);
            if (strstr(low, "chol")) aim_tc_set(c->chain_twoe, sizeof(c->chain_twoe), "cholesky");
            else if (!low[0]) aim_tc_set(c->chain_twoe, sizeof(c->chain_twoe), "declared");
            else if (strstr(low, "ri") || strcmp(low, "df") == 0) aim_tc_set(c->chain_twoe, sizeof(c->chain_twoe), "ri");
            else aim_tc_token(c->chain_twoe, sizeof(c->chain_twoe), low);
        } else {
            aim_tc_set(c->chain_twoe, sizeof(c->chain_twoe), "unrecorded");
        }
        /* qed: the vacuum polarisation and the self-energy; no record of AIM-WFX-3.0 states either */
        if (t[5].state == AIM_TC_UNREC && t[6].state == AIM_TC_UNREC) aim_tc_set(c->chain_qed, sizeof(c->chain_qed), "unrecorded");
        else if (t[5].state == AIM_TC_OFF && t[6].state == AIM_TC_OFF) aim_tc_set(c->chain_qed, sizeof(c->chain_qed), "none");
        else (void)snprintf(c->chain_qed, sizeof(c->chain_qed), "%s%s%s%s", t[5].state == AIM_TC_PRESENT ? "vp" : "",
                            (t[5].state == AIM_TC_PRESENT && t[6].state == AIM_TC_PRESENT) ? "+" : "",
                            t[6].state == AIM_TC_PRESENT ? "se" : "",
                            (t[5].state == AIM_TC_UNREC || t[6].state == AIM_TC_UNREC) ? "?" : "");
        /* pair, time */
        {
            char base[sizeof(c->pair_density)];
            aim_tc_set(base, sizeof(base), c->pair_density);
            char *colon = strchr(base, ':');
            if (colon) *colon = '\0';
            const char *p = "unrecorded";
            if (strcmp(base, "none") == 0) p = "none";
            else if (strcmp(base, "model") == 0) p = "model_ks";
            else if (strcmp(base, "exact_determinant") == 0) p = "exact_det";
            else if (strcmp(base, "exact_active_2rdm") == 0) p = "active_2rdm";
            else if (strcmp(base, "exact_fci") == 0) p = "exact_fci";
            else if (strcmp(base, "correlated_4c_cumulant") == 0) p = "cumulant";
            else if (strcmp(base, "cc_1rdm_only") == 0) p = "cc_1rdm_only";
            else if (strcmp(base, "cc_unrelaxed_pair") == 0) p = "cc_pair";
            aim_tc_set(c->chain_pair, sizeof(c->chain_pair), p);
        }
        aim_tc_set(c->chain_time, sizeof(c->chain_time),
                   strcmp(c->time, "trajectory_frame") == 0 ? "trajectory"
                   : (strcmp(c->time, "real_time_slice") == 0 ? "rt_slice" : "stationary"));
        /* basis: a finite Gaussian expansion; no record of AIM-WFX-3.0 names the basis set */
        aim_tc_set(c->chain_basis, sizeof(c->chain_basis),
                   (r->has_gaussian_basis && r->n_primitives > 0) ? "finite(unrecorded)" : "unrecorded");
    }
    return AIM_OK;
}

int32_t aim_theory_cell_format(const aim_theory_cell *c, char *buf, size_t capacity)
{
    if (!c || !buf || capacity == 0u) return AIM_ERR_ARG;
    const int n = snprintf(buf, capacity,
                           "THEORY_CELL corner=%s picture=%s terms=%s species=%s pair_density=%s time=%s method=%s "
                           "unrecorded=%s partition=%s bie=%s producer=%s",
                           c->corner, c->picture, c->terms, c->species, c->pair_density, c->time, c->method,
                           c->unrecorded, c->partition, c->bie, c->producer);
    if (n < 0) {
        buf[0] = '\0';
        return AIM_ERR_RANGE;
    }
    return (size_t)n >= capacity ? AIM_ERR_RANGE : AIM_OK;
}

int32_t aim_theory_chain_format(const aim_theory_cell *c, char *buf, size_t capacity)
{
    if (!c || !buf || capacity == 0u) return AIM_ERR_ARG;
    const int n = snprintf(buf, capacity, "THEORY_CHAIN nuclei=%s c=%s picture=%s ops=%s twoe=%s qed=%s pair=%s time=%s basis=%s",
                           c->chain_nuclei, c->chain_c, c->chain_picture, c->chain_ops, c->chain_twoe, c->chain_qed,
                           c->chain_pair, c->chain_time, c->chain_basis);
    if (n < 0) {
        buf[0] = '\0';
        return AIM_ERR_RANGE;
    }
    return (size_t)n >= capacity ? AIM_ERR_RANGE : AIM_OK;
}

int32_t aim_h5_theory_cell(const char *h5_spec, aim_theory_cell *out)
{
    if (!h5_spec || !*h5_spec || !out) return AIM_ERR_ARG;
    aim_theory_records rec;
    const int32_t rc = aim_h5_read_theory_records(h5_spec, &rec);
    if (rc != AIM_OK) {
        memset(out, 0, sizeof(*out));
        return rc;
    }
    return aim_theory_cell_classify(&rec, out);
}

#ifdef AIM_HAVE_HDF5

/* ------------------------------------------------------------------------------------------------------------------ */
/* The evidence, read from a container                                                                                  */
/* ------------------------------------------------------------------------------------------------------------------ */

/* a dense collection of the RDM archive: <parent>/<stem>_<20 digits> */
static void aim_tc_ordinal_name(const char *stem, uint64_t k, char *out, size_t cap)
{
    (void)snprintf(out, cap, "%s_%020llu", stem, (unsigned long long)k);
}

static double aim_tc_norm3(const double *v)
{
    return sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
}

static int aim_tc_int_scalar(hid_t loc, const char *name, int32_t *out)
{
    if (aim_h5_h5_get_i32_scalar(loc, name, out)) return 1;
    double v = 0.0;
    if (aim_h5_h5_get_f64_scalar(loc, name, &v) && isfinite(v) && fabs(v) < 2.0e9) {
        *out = (int32_t)llround(v);
        return 1;
    }
    return 0;
}

static int aim_tc_prefix_ci(const char *text, const char *prefix)
{
    while (*prefix) {
        if (tolower((unsigned char)*text) != tolower((unsigned char)*prefix)) return 0;
        ++text;
        ++prefix;
    }
    return 1;
}

/* the first word after the format identifier of "AIM-WFX-3.0  ChronusQ". A record that does not begin with a format
 * identifier is free text of a host that writes no WFX ("none: direct MRA density source, no WFX") and names no producer. */
static void aim_tc_producer_word(const char *version_text, char *out, size_t cap)
{
    out[0] = '\0';
    const char *p = version_text;
    while (*p && isspace((unsigned char)*p)) ++p;
    if (!aim_tc_prefix_ci(p, "AIM-WFX") && !aim_tc_prefix_ci(p, "PGA-WFX")) return;
    while (*p && !isspace((unsigned char)*p)) ++p; /* the format identifier */
    while (*p && isspace((unsigned char)*p)) ++p;
    size_t k = 0u;
    while (*p && !isspace((unsigned char)*p) && k + 1u < cap) out[k++] = *p++;
    out[k] = '\0';
}

static void aim_tc_read_native4c(hid_t g_sys, aim_theory_records *r)
{
    r->native4c_gaunt = -1;
    r->native4c_retardation = -1;
    char *body = aim_h5_h5_get_str_scalar_alloc(g_sys, "native_4c_operator_metadata");
    if (!body) return;
    aim_native_4c_operator_metadata md;
    memset(&md, 0, sizeof(md));
    if (aim_wfx_parse_native_4c_operator_metadata(body, body + strlen(body), &md) == AIM_OK && md.present) {
        r->native4c_gaunt = md.gaunt_included ? 1 : 0;
        r->native4c_retardation = md.retardation_included ? 1 : 0;
    }
    free(body);
}

static void aim_tc_read_system(hid_t g_sys, aim_theory_records *r)
{
    int32_t v = 0;
    r->has_four_component_flag = aim_tc_int_scalar(g_sys, "is_four_component", &v);
    r->is_four_component = r->has_four_component_flag ? (v != 0) : 0;
    v = 0;
    r->has_spinor_flag = aim_tc_int_scalar(g_sys, "is_spinor", &v);
    r->is_spinor = r->has_spinor_flag ? (v != 0) : 0;
    (void)aim_h5_h5_get_str_scalar(g_sys, "relativistic_hamiltonian", r->hamiltonian, sizeof(r->hamiltonian));
    (void)aim_h5_h5_get_str_scalar(g_sys, "model", r->model, sizeof(r->model));
    r->n_electrons = -1;
    if (aim_tc_int_scalar(g_sys, "n_electrons", &v) && v >= 0) r->n_electrons = v;
    (void)aim_h5_h5_get_str_scalar(g_sys, "xc_functional", r->xc_functional, sizeof(r->xc_functional));
    if (aim_tc_has_word(r->hamiltonian, "ECP")) r->has_core_potential = 1;
    double cv = 0.0;
    if (aim_h5_h5_get_f64_scalar(g_sys, "c_au", &cv) && isfinite(cv) && cv > 0.0) r->c_au = cv;
    char version_text[128] = "";
    if (aim_h5_h5_get_str_scalar(g_sys, "aim_extended_wfx_version", version_text, sizeof(version_text))) {
        aim_tc_producer_word(version_text, r->producer, sizeof(r->producer));
        /* the converter writes its own name where the host named none: that is not a host's statement */
        if (strcmp(r->producer, "libaim") == 0) r->producer[0] = '\0';
    }
    int32_t pu = 0;
    r->pair_unavailable = (aim_tc_int_scalar(g_sys, "pair_density_unavailable", &pu) && pu == 1) ? 1 : 0;
    {
        /* what a foreign-format import (the Molden reader) says of the state it made: the source, and a declared determinant */
        aim_import_record import;
        int present = 0;
        if (aim_h5_get_import_record(g_sys, &import, &present) && present) {
            (void)snprintf(r->import_source, sizeof(r->import_source), "%s", import.source_format);
            r->import_declared_determinant = import.declared_determinant;
        }
    }

    /* the host's operator records */
    size_t n = 0u;
    int rank = 0;
    hsize_t dims[8];
    int32_t *classes = aim_h5_h5_link_exists(g_sys, "two_electron_integral_classes")
                           ? aim_h5_h5_read_i32_all(g_sys, "two_electron_integral_classes", &rank, dims, &n) : NULL;
    if (classes && n == 4u) {
        r->has_integral_classes = 1;
        for (int k = 0; k < 4; ++k) r->integral_classes[k] = classes[k] != 0 ? 1 : 0;
    }
    free(classes);
    aim_tc_read_native4c(g_sys, r);
    if (aim_h5_h5_link_exists(g_sys, "one_electron_operator")) {
        r->has_one_electron_operator = 1;
        char *body = aim_h5_h5_get_str_scalar_alloc(g_sys, "one_electron_operator");
        aim_one_electron_operator op;
        memset(&op, 0, sizeof(op));
        if (body && aim_wfx_parse_one_electron_operator(body, body + strlen(body), &op) == AIM_OK) {
            r->x2c_bare_coulomb = strcmp(op.two_electron_operator, "NONRELATIVISTIC_COULOMB") == 0;
            if (op.nuclear_model[0]) aim_tc_set(r->nuclear_model, sizeof(r->nuclear_model), op.nuclear_model);
            if (op.c_au > 0.0 && isfinite(op.c_au)) {
                r->c_au = op.c_au; /* the record states the c of the operator it describes */
                r->c_declared = 1;
            }
        }
        free(body);
    }
    if (aim_h5_h5_link_exists(g_sys, "native_energy_terms/names")) {
        r->has_native_terms = 1;
        size_t nn = 0u, stride = 0u;
        char *names = aim_h5_h5_read_str_arr(g_sys, "native_energy_terms/names", &nn, &stride);
        for (size_t k = 0u; names && k < nn; ++k) {
            if (strncmp(names + k * stride, "two_electron", stride) == 0 && names[k * stride + 12] == '\0')
                r->native_two_electron = 1;
        }
        free(names);
    }
    aim_two_electron_approximation approx;
    memset(&approx, 0, sizeof(approx));
    if (aim_h5_read_two_electron_approximation_group(g_sys, &approx) && approx.n_records > 0) {
        r->has_two_electron_approximation = 1;
        for (int32_t k = 0; k < approx.n_records && k < AIM_TWO_ELECTRON_APPROX_MAX; ++k) {
            if (approx.method[k][0]) {
                aim_tc_set(r->approximation_method, sizeof(r->approximation_method), approx.method[k]);
                break;
            }
        }
    }
    aim_ks_xc_definition def;
    memset(&def, 0, sizeof(def));
    if (aim_h5_read_xc_definition_group(g_sys, &def) > 0) {
        r->has_xc_definition = 1;
        aim_tc_set(r->xc_name, sizeof(r->xc_name), def.name);
    }
}

static void aim_tc_read_geometry_fields_time(hid_t mol, aim_theory_records *r)
{
    hid_t g = aim_h5_h5_group_open_opt(mol, "geometry");
    if (g >= 0) {
        char model[16] = "";
        if (aim_h5_h5_get_str_scalar(g, "nuclear_charge_model", model, sizeof(model)) && model[0]) {
            aim_tc_set(r->nuclear_model, sizeof(r->nuclear_model), model);
        }
        r->has_velocities = aim_h5_h5_link_exists(g, "nuclear_velocities_au") ? 1 : 0;
        /* a pseudopotential: a centre whose family is neither all-electron (ALL) nor a ghost (GHOST) */
        size_t nfam = 0u, stride = 0u;
        char *fam = aim_h5_h5_read_str_arr(g, "potential_family", &nfam, &stride);
        for (size_t k = 0u; fam && k < nfam; ++k) {
            const char *row = fam + k * stride;
            const char *tok[3] = {NULL, NULL, NULL};
            size_t len[3] = {0u, 0u, 0u};
            int t = 0;
            for (const char *q = row; *q && t < 3;) {
                while (*q && isspace((unsigned char)*q)) ++q;
                const char *start = q;
                while (*q && !isspace((unsigned char)*q)) ++q;
                if (q > start) {
                    tok[t] = start;
                    len[t] = (size_t)(q - start);
                    ++t;
                }
            }
            if (t == 3 && !(len[2] == 3u && strncmp(tok[2], "ALL", 3u) == 0) && !(len[2] == 5u && strncmp(tok[2], "GHOST", 5u) == 0)) {
                if (r->has_core_potential == 0) r->has_core_potential = 2;
            }
        }
        free(fam);
        {
            hid_t gb = aim_h5_h5_group_open_opt(mol, "basis");
            if (gb >= 0) {
                if (aim_h5_h5_link_exists(gb, "edf")) r->has_core_potential = 1; /* an <EDF> core density: an ECP */
                H5Gclose(gb);
            }
        }
        H5Gclose(g);
    }
    g = aim_h5_h5_group_open_opt(mol, "fields");
    if (g >= 0) {
        int32_t v = 0;
        r->has_field_record = (aim_tc_int_scalar(g, "has_ext_field_frame", &v) && v == 1) ? 1 : 0;
        if (r->has_field_record) {
            int rank = 0;
            hsize_t dims[8];
            size_t n = 0u;
            double *e = aim_h5_h5_read_f64_all(g, "ext_efield_au", &rank, dims, &n);
            if (e && n == 3u) r->efield_norm = aim_tc_norm3(e);
            free(e);
            n = 0u;
            double *b = aim_h5_h5_read_f64_all(g, "ext_bfield_au", &rank, dims, &n);
            if (b && n == 3u) r->bfield_norm = aim_tc_norm3(b);
            free(b);
        }
        v = 0;
        r->london_giao = (aim_tc_int_scalar(g, "london_giao", &v) && v == 1) ? 1 : 0;
        /* the WFX importer keeps the time of a <Time> record beside the field record */
        double tf = 0.0;
        if (aim_h5_h5_get_f64_scalar(g, "time_au", &tf) && isfinite(tf)) r->time_au = tf;
        v = 0;
        if (aim_tc_int_scalar(g, "time_step_index", &v)) r->time_step_index = v;
        H5Gclose(g);
    }
    g = aim_h5_h5_group_open_opt(mol, "trajectory");
    if (g >= 0) {
        int32_t v = 0;
        /* a host's AIM-H5 states its frames and its time here; the WFX importer keeps the count of the frame list as
         * wfx_frame_count, with no time of its own */
        r->has_frames = (aim_tc_int_scalar(g, "has_frames", &v) && v == 1) ? 1 : 0;
        v = 0;
        if (aim_tc_int_scalar(g, "wfx_frame_count", &v) && v > 0) r->has_frames = 1;
        double t = 0.0;
        if (aim_h5_h5_get_f64_scalar(g, "time_au", &t) && isfinite(t) && t != 0.0) r->time_au = t;
        v = 0;
        if (aim_tc_int_scalar(g, "time_step_index", &v) && v != 0) r->time_step_index = v;
        H5Gclose(g);
    }
}

static void aim_tc_read_species(hid_t mol, aim_theory_records *r)
{
    hid_t g = aim_h5_h5_group_open_opt(mol, "multicomponent");
    if (g < 0) return;
    int32_t n = 0;
    if (aim_tc_int_scalar(g, "n_species", &n) && n > 0) {
        if (n > AIM_MC_MAX_SPECIES) n = AIM_MC_MAX_SPECIES; /* no state has more, and the count is a loop bound below */
        r->n_species = n;
        for (int32_t k = 0; k < n && k < AIM_THEORY_SPECIES_MAX; ++k) {
            char name[24];
            (void)snprintf(name, sizeof(name), "species_%d", (int)k);
            hid_t gs = aim_h5_h5_group_open_opt(g, name);
            if (gs < 0) continue;
            (void)aim_h5_h5_get_str_scalar(gs, "symbol", r->species_symbol[k], sizeof(r->species_symbol[k]));
            double m = 0.0;
            if (aim_h5_h5_get_f64_scalar(gs, "mass_me", &m) && isfinite(m)) r->species_mass_me[k] = m;
            (void)aim_h5_h5_get_str_scalar(gs, "statistics", r->species_statistics[k], sizeof(r->species_statistics[k]));
            int32_t ea = 0;
            if (aim_tc_int_scalar(gs, "has_ea_2rdm", &ea) && ea == 1) r->species_mixed_pair = 1;
            H5Gclose(gs);
        }
    }
    H5Gclose(g);
}

/* the all-electron legs of a coverage record: every species leg named "electron" */
static int aim_tc_electron_legs(hid_t gc)
{
    int32_t count = 0;
    if (!aim_tc_int_scalar(gc, "species_count", &count) || count < 1 || count > 8) return 0;
    for (int32_t k = 0; k < count; ++k) {
        char name[48], leg[32] = "";
        aim_tc_ordinal_name("species_leg", (uint64_t)k, name, sizeof(name));
        hid_t gl = aim_h5_h5_group_open_opt(gc, name);
        if (gl < 0) return 0;
        const int ok = aim_h5_h5_get_str_scalar(gl, "species", leg, sizeof(leg));
        H5Gclose(gl);
        if (!ok || !aim_tc_has_word(leg, "electron")) return 0;
    }
    return 1;
}

/* full_space_reconstruction_supported of the pair block of the state `chosen` in a pair group (state_id and the flag, one entry
 * for each block): 1 or 0, -1 when the group states none or no block belongs to the state */
static int32_t aim_tc_pair_flag(hid_t group, int64_t chosen)
{
    int rank = 0;
    hsize_t dims[8];
    size_t ni = 0u, nf = 0u;
    int32_t flag = -1;
    int64_t *ids = aim_h5_h5_read_i64_all(group, "state_id", &rank, dims, &ni);
    int32_t *flags = aim_h5_h5_read_i32_all(group, "full_space_reconstruction_supported", &rank, dims, &nf);
    if (ids && flags && ni == nf) {
        for (size_t i = 0u; i < ni; ++i) {
            if (ids[i] == chosen) {
                flag = flags[i] != 0 ? 1 : 0;
                break;
            }
        }
    }
    free(ids);
    free(flags);
    return flag;
}

static void aim_tc_read_rdm(hid_t mol, aim_theory_records *r)
{
    hid_t g = aim_h5_h5_group_open_opt(mol, "rdm");
    if (g < 0) return;
    /* the state that the catalog selects, else the first one */
    int64_t chosen = -1;
    hid_t gcat = aim_h5_h5_group_open_opt(g, "state_catalog");
    if (gcat >= 0) {
        for (uint64_t k = 0u; k < 4096u; ++k) {
            char name[48];
            aim_tc_ordinal_name("state", k, name, sizeof(name));
            hid_t gs = aim_h5_h5_group_open_opt(gcat, name);
            if (gs < 0) break;
            int64_t sid = -1;
            int32_t selected = 0;
            const int have_id = aim_h5_h5_get_i64_scalar(gs, "state_id", &sid);
            (void)aim_tc_int_scalar(gs, "selected", &selected);
            if (k == 0u || (selected == 1 && chosen < 0)) {
                char method[96] = "";
                if (aim_h5_h5_get_str_scalar(gs, "method", method, sizeof(method)) && method[0]) {
                    aim_tc_set(r->method, sizeof(r->method), method);
                }
                if (have_id) chosen = sid;
                if (selected != 1 && k == 0u) {
                    /* keep scanning for an explicitly selected state; the first stays the fallback */
                    H5Gclose(gs);
                    continue;
                }
            }
            if (selected == 1 && have_id) {
                chosen = sid;
                char method[96] = "";
                r->method[0] = '\0'; /* the label of the selected state, and none when it has none: never the label of the first state */
                if (aim_h5_h5_get_str_scalar(gs, "method", method, sizeof(method)) && method[0]) {
                    aim_tc_set(r->method, sizeof(r->method), method);
                }
                H5Gclose(gs);
                break;
            }
            H5Gclose(gs);
        }
        H5Gclose(gcat);
    }
    hid_t gcov = aim_h5_h5_group_open_opt(g, "coverage");
    if (gcov >= 0) {
        for (uint64_t k = 0u; k < 65536u; ++k) {
            char name[48];
            aim_tc_ordinal_name("coverage", k, name, sizeof(name));
            hid_t gc = aim_h5_h5_group_open_opt(gcov, name);
            if (gc < 0) break;
            int64_t sid = -1;
            int32_t rank = 0;
            (void)aim_h5_h5_get_i64_scalar(gc, "state_id", &sid);
            (void)aim_tc_int_scalar(gc, "rank", &rank);
            if (chosen < 0) chosen = sid; /* no catalog: the first state that has coverage */
            if (sid == chosen) {
                char kind[48] = "", status[24] = "";
                (void)aim_h5_h5_get_str_scalar(gc, "density_kind", kind, sizeof(kind));
                (void)aim_h5_h5_get_str_scalar(gc, "status", status, sizeof(status));
                if (rank == 1 && !r->rank1_kind[0]) aim_tc_set(r->rank1_kind, sizeof(r->rank1_kind), kind);
                if (rank == 2 && !r->rank2_status[0] && aim_tc_electron_legs(gc)) {
                    aim_tc_set(r->rank2_status, sizeof(r->rank2_status), status);
                    aim_tc_set(r->rank2_kind, sizeof(r->rank2_kind), kind);
                }
            }
            H5Gclose(gc);
        }
        H5Gclose(gcov);
    }
    /* the active space of the pair density against the whole space (CONVENTIONS.md 4.13.4): the active-to-parent map of the
     * basis maps, the sizes of the four-component active pair block, and the words of aim's own state catalog */
    r->active_orbitals = -1;
    r->full_orbitals = -1;
    r->active_electrons = -1;
    hid_t gmaps = aim_h5_h5_group_open_opt(g, "basis_maps");
    if (gmaps >= 0) {
        for (uint64_t k = 0u; k < 4096u; ++k) {
            char name[48];
            aim_tc_ordinal_name("map", k, name, sizeof(name));
            hid_t gm = aim_h5_h5_group_open_opt(gmaps, name);
            if (gm < 0) break;
            int64_t owner = -2;
            int32_t has_map = 0, nchild = 0, nparent = 0;
            (void)aim_h5_h5_get_i64_scalar(gm, "state_id", &owner);
            (void)aim_tc_int_scalar(gm, "has_active_to_parent", &has_map);
            (void)aim_tc_int_scalar(gm, "n_functions", &nchild);
            (void)aim_tc_int_scalar(gm, "n_parent_functions", &nparent);
            if (has_map == 1 && nchild > 0 && nparent > 0 && (owner == chosen || owner == -1) && r->active_orbitals < 0) {
                r->active_orbitals = nchild;
                r->full_orbitals = nparent;
            }
            H5Gclose(gm);
        }
        H5Gclose(gmaps);
    }
    /* the active pair block of the chosen state: is the full space reconstructed? The spinor block of a two- or four-component
     * state; a scalar state has the same record in its own pair group (a spinor state with a scalar image has it in the
     * spinor group alone: the record of the image says nothing of the spinor pair). */
    r->rank2_reconstruction = -1;
    hid_t g2 = aim_h5_h5_group_open_opt(g, "kramers_active_2rdm");
    if (g2 < 0) {
        hid_t gs2 = aim_h5_h5_group_open_opt(g, "active_2rdm");
        if (gs2 >= 0) {
            r->rank2_reconstruction = aim_tc_pair_flag(gs2, chosen);
            H5Gclose(gs2);
        }
    }
    if (g2 >= 0) {
        r->rank2_reconstruction = aim_tc_pair_flag(g2, chosen);
        int32_t na = 0, ns = 0;
        if (r->active_orbitals < 0 && aim_tc_int_scalar(g2, "n_active", &na) && aim_tc_int_scalar(g2, "n_spinors", &ns) && na > 0 && ns > 0) {
            r->active_orbitals = na;
            r->full_orbitals = ns;
        }
        H5Gclose(g2);
    }
    H5Gclose(g);
}


/* The record of the active space of the electrons and of each quantum species (/system/species_active_spaces, written from
 * <AIM Species Active Spaces>, HOST_SYNC_SPEC.md): for each of them the orbitals of its whole space, the orbitals of its
 * active space, its particles and the particles that are active. A record that contradicts the state is not read at all: a
 * particle count that is not the state's, a number out of range, a symbol twice. The stamp then says what the other records
 * say, and for a state with quantum species that is unrecorded. The entry of the electrons is merged with what the maps of the
 * basis and the size of the four-component pair block say about their space: when the two disagree about whether the space is
 * whole, the statement that it is less wins. */
static void aim_tc_read_active_spaces(hid_t mol, aim_theory_records *r)
{
    hid_t gsys = aim_h5_h5_group_open_opt(mol, "system");
    if (gsys < 0) return;
    hid_t g = aim_h5_h5_group_open_opt(gsys, "species_active_spaces");
    H5Gclose(gsys);
    if (g < 0) return;
    int32_t n = 0;
    int rank = 0;
    hsize_t dims[8];
    size_t nsym = 0u, stride = 0u, n_orb = 0u, n_aorb = 0u, n_par = 0u, n_apar = 0u;
    char *sym = NULL;
    int32_t *orb = NULL, *aorb = NULL, *par = NULL, *apar = NULL;
    int ok = aim_tc_int_scalar(g, "n_records", &n) && n > 0 && n <= AIM_THEORY_SPECIES_MAX + 1;
    if (ok) {
        sym = aim_h5_h5_read_str_arr(g, "symbol", &nsym, &stride);
        orb = aim_h5_h5_read_i32_all(g, "n_orbitals", &rank, dims, &n_orb);
        aorb = aim_h5_h5_read_i32_all(g, "n_active_orbitals", &rank, dims, &n_aorb);
        par = aim_h5_h5_read_i32_all(g, "n_particles", &rank, dims, &n_par);
        apar = aim_h5_h5_read_i32_all(g, "n_active_particles", &rank, dims, &n_apar);
        ok = sym && orb && aorb && par && apar && nsym == (size_t)n && n_orb == (size_t)n && n_aorb == (size_t)n &&
             n_par == (size_t)n && n_apar == (size_t)n && stride > 1u;
    }
    int electron = -1;
    for (int32_t k = 0; ok && k < n; ++k) {
        const char *name = sym + (size_t)k * stride;
        const size_t len = strnlen(name, stride);
        if (len == 0u || len >= stride || orb[k] < 1 || par[k] < 1 || aorb[k] < 0 || aorb[k] > orb[k] || apar[k] < 0 || apar[k] > par[k]) ok = 0;
        for (int32_t j = 0; ok && j < k; ++j) {
            if (strncmp(name, sym + (size_t)j * stride, stride) == 0) ok = 0;
        }
        if (ok && len == 8u && memcmp(name, "electron", 8u) == 0) electron = k;
    }
    /* the species of the state: a record of one that is there must count its particles as the state does */
    int32_t match[AIM_THEORY_SPECIES_MAX];
    for (int32_t s = 0; s < AIM_THEORY_SPECIES_MAX; ++s) match[s] = -1;
    if (ok && electron >= 0 && r->n_electrons >= 0 && par[electron] != r->n_electrons) ok = 0;
    hid_t gmc = ok ? aim_h5_h5_group_open_opt(mol, "multicomponent") : -1;
    for (int32_t s = 0; ok && s < r->n_species && s < AIM_THEORY_SPECIES_MAX; ++s) {
        /* the symbol of the species in full (the record has up to 31 characters, the stamp keeps 15 of them) */
        char full[64] = "";
        hid_t gsp = -1;
        if (gmc >= 0) {
            char name[24];
            (void)snprintf(name, sizeof(name), "species_%d", (int)s);
            gsp = aim_h5_h5_group_open_opt(gmc, name);
            if (gsp >= 0) (void)aim_h5_h5_get_str_scalar(gsp, "symbol", full, sizeof(full));
        }
        if (!full[0]) (void)snprintf(full, sizeof(full), "%s", r->species_symbol[s]);
        const size_t full_len = strlen(full);
        for (int32_t k = 0; full_len > 0u && k < n; ++k) {
            if (k != electron && strnlen(sym + (size_t)k * stride, stride) == full_len && memcmp(sym + (size_t)k * stride, full, full_len) == 0) match[s] = k;
        }
        if (match[s] >= 0 && gsp >= 0) {
            double count = 0.0;
            if (aim_h5_h5_get_f64_scalar(gsp, "n_particles", &count) && isfinite(count) && fabs(count - (double)par[match[s]]) > 1e-6) ok = 0;
        }
        if (gsp >= 0) H5Gclose(gsp);
    }
    if (gmc >= 0) H5Gclose(gmc);
    if (ok) {
        if (electron >= 0) {
            const int rec_whole = aorb[electron] == orb[electron];
            if (r->active_orbitals < 0 || r->full_orbitals < 0) {
                r->active_orbitals = aorb[electron];
                r->full_orbitals = orb[electron];
            } else if (!rec_whole && r->active_orbitals == r->full_orbitals) {
                r->active_orbitals = aorb[electron];
                r->full_orbitals = orb[electron];
            }
            r->active_electrons = apar[electron];
        }
        for (int32_t s = 0; s < AIM_THEORY_SPECIES_MAX; ++s) {
            if (match[s] < 0) continue;
            r->species_orbitals[s] = orb[match[s]];
            r->species_active_orbitals[s] = aorb[match[s]];
            r->species_particles[s] = par[match[s]];
            r->species_active_particles[s] = apar[match[s]];
        }
    }
    free(sym); free(orb); free(aorb); free(par); free(apar);
    H5Gclose(g);
}

/* Gaussian primitives of the orbital basis: the family of basis that a state is expanded in (no record names the set) */
static void aim_tc_read_basis(hid_t mol, aim_theory_records *r)
{
    hid_t g = aim_h5_h5_group_open_opt(mol, "basis");
    if (g < 0) return;
    static const char *const sets[] = {"electronic_scalar", "electronic_large"};
    for (size_t s = 0u; s < sizeof(sets) / sizeof(sets[0]) && !r->has_gaussian_basis; ++s) {
        hid_t gb = aim_h5_h5_group_open_opt(g, sets[s]);
        if (gb < 0) continue;
        hid_t gp = aim_h5_h5_group_open_opt(gb, "unrolled_primitives");
        if (gp >= 0) {
            int32_t n = 0;
            if (aim_tc_int_scalar(gp, "n_primitives", &n) && n > 0) {
                r->has_gaussian_basis = 1;
                r->n_primitives = n;
            }
            H5Gclose(gp);
        }
        H5Gclose(gb);
    }
    H5Gclose(g);
}

/* Does the WFX text that a converted container keeps declare a speed of light, as <Speed of Light au> or as the second field of
 * <Relativistic Hamiltonian>? A container with no such text (a host's own AIM-H5) leaves it unknown: an AIM-H5 declares its c. */
static void aim_tc_scan_declared_c(hid_t mol, aim_theory_records *r)
{
    hid_t g = aim_h5_h5_group_open_opt(mol, "wfx_passthrough");
    if (g < 0) return;
    int rank = 0;
    hsize_t dims[8];
    size_t total = 0u, n = 0u;
    if (aim_h5_h5_get_dset_dims(g, "raw_wfx_text", &rank, dims, &total) && total > 0u && total <= ((size_t)64u << 20)) {
        uint8_t *bytes = aim_h5_h5_read_u8_all(g, "raw_wfx_text", &n);
        char *text = (bytes && n > 0u) ? (char *)malloc(n + 1u) : NULL;
        if (text) {
            memcpy(text, bytes, n);
            text[n] = '\0';
            int declared = strstr(text, "<Speed of Light au>") != NULL;
            const char *h = strstr(text, "<Relativistic Hamiltonian>");
            if (!declared && h) {
                h += sizeof("<Relativistic Hamiltonian>") - 1u;
                while (*h && isspace((unsigned char)*h)) ++h;
                while (*h && !isspace((unsigned char)*h) && *h != '<') ++h;
                while (*h && isspace((unsigned char)*h)) ++h;
                declared = (*h >= '0' && *h <= '9') || *h == '.' || *h == '+' || *h == '-';
            }
            r->c_declared = declared ? 1 : 0;
        }
        free(text);
        free(bytes);
    }
    H5Gclose(g);
}
static void aim_tc_read_run(hid_t mol, aim_theory_records *r)
{
    hid_t g = aim_h5_h5_group_open_opt(mol, "aim");
    if (g < 0) return;
    char status[24] = "";
    (void)aim_h5_h5_get_str_scalar(g, "status", status, sizeof(status));
    if (status[0] && strcmp(status, "pending") != 0) {
        r->has_run = 1;
        aim_tc_set(r->run_status, sizeof(r->run_status), status);
        hid_t gs = aim_h5_h5_group_open_opt(g, "selector");
        if (gs >= 0) {
            (void)aim_h5_h5_get_str_scalar(gs, "effective_id", r->selector, sizeof(r->selector));
            H5Gclose(gs);
        }
    }
    H5Gclose(g);
}

static int32_t aim_tc_read_theory_records(const char *h5_spec, aim_theory_records *out)
{
    if (!h5_spec || !*h5_spec || !out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    out->n_electrons = -1;
    out->native4c_gaunt = -1;
    out->native4c_retardation = -1;
    out->rank2_reconstruction = -1;
    out->active_orbitals = -1;
    out->full_orbitals = -1;
    out->active_electrons = -1;
    out->c_declared = -1;
    for (int32_t s = 0; s < AIM_THEORY_SPECIES_MAX; ++s) {
        out->species_orbitals[s] = out->species_active_orbitals[s] = -1;
        out->species_particles[s] = out->species_active_particles[s] = -1;
    }
    char *fpath = NULL, *mid = NULL;
    int32_t rc = aim_h5_split_path_target(h5_spec, &fpath, &mid);
    if (rc != AIM_OK) {
        free(fpath);
        free(mid);
        return rc;
    }
    if (!aim_is_h5_file(fpath)) {
        free(fpath);
        free(mid);
        return AIM_ERR_IO;
    }
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL;
    void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fapl = aim_h5_make_fapl(0);
    hid_t fid = fapl >= 0 ? H5Fopen(fpath, H5F_ACC_RDONLY, fapl) : -1;
    if (fapl >= 0) H5Pclose(fapl);
    int close_mol = 0;
    int32_t open_rc = AIM_ERR_IO;
    hid_t mol = fid >= 0 ? aim_h5_open_mol_root_ro_nolock(fid, mid, &close_mol, &open_rc) : -1;
    if (mol < 0) {
        rc = fid < 0 ? AIM_ERR_IO : (open_rc != AIM_OK ? open_rc : AIM_ERR_PARSE);
    } else {
        out->readable = 1;
        aim_tc_scan_declared_c(mol, out); /* before the system records: the X2C record states its own c */
        hid_t g_sys = aim_h5_h5_group_open_opt(mol, "system");
        if (g_sys >= 0) {
            aim_tc_read_system(g_sys, out);
            H5Gclose(g_sys);
        }
        char meta_producer[64] = "";
        hid_t g_meta = aim_h5_h5_group_open_opt(mol, "metadata");
        if (g_meta >= 0) {
            (void)aim_h5_h5_get_str_scalar(g_meta, "producer", meta_producer, sizeof(meta_producer));
            H5Gclose(g_meta);
        }
        /* the converter writes its own name where the host named none: that is not a host's statement */
        if (!out->producer[0] && meta_producer[0] && strcmp(meta_producer, "libaim") != 0)
            aim_tc_set(out->producer, sizeof(out->producer), meta_producer);
        aim_tc_read_geometry_fields_time(mol, out);
        aim_tc_read_basis(mol, out);
        aim_tc_read_species(mol, out);
        aim_tc_read_rdm(mol, out);
        aim_tc_read_active_spaces(mol, out);
        aim_tc_read_run(mol, out);
        rc = AIM_OK;
    }
    if (close_mol && mol >= 0) H5Gclose(mol);
    if (fid >= 0) H5Fclose(fid);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    free(fpath);
    free(mid);
    if (rc == AIM_OK && out->has_run) {
        /* the basin-energy status of the run, by its own reader (it infers it for runs that predate the record) */
        aim_h5_bie_status_record bs;
        if (aim_h5_read_bie_status(h5_spec, &bs) == AIM_OK) aim_tc_set(out->bie_status, sizeof(out->bie_status), bs.status);
    }
    return rc;
}

/* The parsers of the operator records that the reader runs clear the detail of the last refusal on this thread, and the stamp of a
 * run that refused is written at the end of that run, before the command line prints what was refused. The stamp is a label: it
 * leaves the detail as it found it. */
int32_t aim_h5_read_theory_records(const char *h5_spec, aim_theory_records *out)
{
    char kept[512];
    (void)snprintf(kept, sizeof(kept), "%s", aim_last_error_detail());
    const int32_t rc = aim_tc_read_theory_records(h5_spec, out);
    aim_error_detail_set("%s", kept);
    return rc;
}

/* ------------------------------------------------------------------------------------------------------------------ */
/* /aim/theory_cell                                                                                                     */
/* ------------------------------------------------------------------------------------------------------------------ */

int32_t aim_h5_write_theory_cell(const char *h5_path)
{
    if (!h5_path || !*h5_path) return AIM_ERR_ARG;
    aim_theory_cell cell;
    int32_t rc = aim_h5_theory_cell(h5_path, &cell);
    if (rc != AIM_OK) return rc;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL;
    void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1;
    int close_mol = 0;
    rc = AIM_OK;
    hid_t g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (g_aim < 0) {
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return rc != AIM_OK ? rc : AIM_ERR_IO;
    }
    aim_h5_h5_delete_if_exists(g_aim, "theory_cell");
    hid_t g = aim_h5_h5_group_create(g_aim, "theory_cell");
    int ok = g >= 0;
    if (ok) {
        ok = aim_h5_h5_put_i32_scalar(g, "version", cell.version) &&
             aim_h5_h5_put_str_scalar(g, "corner", cell.corner) &&
             aim_h5_h5_put_str_scalar(g, "picture", cell.picture) &&
             aim_h5_h5_put_str_scalar(g, "terms", cell.terms) &&
             aim_h5_h5_put_str_scalar(g, "species", cell.species) &&
             aim_h5_h5_put_str_scalar(g, "pair_density", cell.pair_density) &&
             aim_h5_h5_put_str_scalar(g, "time", cell.time) &&
             aim_h5_h5_put_str_scalar(g, "method", cell.method) &&
             aim_h5_h5_put_str_scalar(g, "unrecorded", cell.unrecorded) &&
             aim_h5_h5_put_i32_scalar(g, "n_unrecorded", cell.n_unrecorded) &&
             aim_h5_h5_put_str_scalar(g, "partition", cell.partition) &&
             aim_h5_h5_put_str_scalar(g, "bie", cell.bie) &&
             aim_h5_h5_put_str_scalar(g, "producer", cell.producer) &&
             aim_h5_h5_put_str_scalar(g, "evidence", cell.evidence);
    }
    if (ok) {
        hid_t gc = aim_h5_h5_group_create(g, "chain");
        ok = gc >= 0 &&
             aim_h5_h5_put_i32_scalar(gc, "version", cell.version) &&
             aim_h5_h5_put_str_scalar(gc, "nuclei", cell.chain_nuclei) &&
             aim_h5_h5_put_str_scalar(gc, "c", cell.chain_c) &&
             aim_h5_h5_put_str_scalar(gc, "picture", cell.chain_picture) &&
             aim_h5_h5_put_str_scalar(gc, "ops", cell.chain_ops) &&
             aim_h5_h5_put_str_scalar(gc, "twoe", cell.chain_twoe) &&
             aim_h5_h5_put_str_scalar(gc, "qed", cell.chain_qed) &&
             aim_h5_h5_put_str_scalar(gc, "pair", cell.chain_pair) &&
             aim_h5_h5_put_str_scalar(gc, "time", cell.chain_time) &&
             aim_h5_h5_put_str_scalar(gc, "basis", cell.chain_basis);
        if (gc >= 0) H5Gclose(gc);
    }
    if (g >= 0) H5Gclose(g);
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return ok ? AIM_OK : AIM_ERR_IO;
}

int32_t aim_h5_read_theory_cell(const char *h5_spec, aim_theory_cell *out)
{
    if (!h5_spec || !*h5_spec || !out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL;
    void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1;
    int close_mol = 0;
    int32_t rc = AIM_ERR_IO;
    hid_t g_aim = aim_h5_open_mol_subgroup_ro_locked(h5_spec, "aim", &fid, &mol, &close_mol, &rc);
    if (g_aim >= 0) {
        rc = AIM_ERR_UNSUPPORTED;
        hid_t g = aim_h5_h5_group_open_opt(g_aim, "theory_cell");
        if (g >= 0) {
            int ok = 1;
            int32_t v = 0, n = 0;
            ok = ok && aim_tc_int_scalar(g, "version", &v);
            ok = ok && aim_h5_h5_get_str_scalar(g, "corner", out->corner, sizeof(out->corner));
            ok = ok && aim_h5_h5_get_str_scalar(g, "picture", out->picture, sizeof(out->picture));
            ok = ok && aim_h5_h5_get_str_scalar(g, "terms", out->terms, sizeof(out->terms));
            ok = ok && aim_h5_h5_get_str_scalar(g, "species", out->species, sizeof(out->species));
            ok = ok && aim_h5_h5_get_str_scalar(g, "pair_density", out->pair_density, sizeof(out->pair_density));
            ok = ok && aim_h5_h5_get_str_scalar(g, "time", out->time, sizeof(out->time));
            ok = ok && aim_h5_h5_get_str_scalar(g, "method", out->method, sizeof(out->method));
            ok = ok && aim_h5_h5_get_str_scalar(g, "unrecorded", out->unrecorded, sizeof(out->unrecorded));
            ok = ok && aim_tc_int_scalar(g, "n_unrecorded", &n);
            ok = ok && aim_h5_h5_get_str_scalar(g, "partition", out->partition, sizeof(out->partition));
            ok = ok && aim_h5_h5_get_str_scalar(g, "bie", out->bie, sizeof(out->bie));
            ok = ok && aim_h5_h5_get_str_scalar(g, "producer", out->producer, sizeof(out->producer));
            ok = ok && aim_h5_h5_get_str_scalar(g, "evidence", out->evidence, sizeof(out->evidence));
            hid_t gc = aim_h5_h5_group_open_opt(g, "chain");
            ok = ok && gc >= 0;
            if (gc >= 0) {
                ok = ok && aim_h5_h5_get_str_scalar(gc, "nuclei", out->chain_nuclei, sizeof(out->chain_nuclei));
                ok = ok && aim_h5_h5_get_str_scalar(gc, "c", out->chain_c, sizeof(out->chain_c));
                ok = ok && aim_h5_h5_get_str_scalar(gc, "picture", out->chain_picture, sizeof(out->chain_picture));
                ok = ok && aim_h5_h5_get_str_scalar(gc, "ops", out->chain_ops, sizeof(out->chain_ops));
                ok = ok && aim_h5_h5_get_str_scalar(gc, "twoe", out->chain_twoe, sizeof(out->chain_twoe));
                ok = ok && aim_h5_h5_get_str_scalar(gc, "qed", out->chain_qed, sizeof(out->chain_qed));
                ok = ok && aim_h5_h5_get_str_scalar(gc, "pair", out->chain_pair, sizeof(out->chain_pair));
                ok = ok && aim_h5_h5_get_str_scalar(gc, "time", out->chain_time, sizeof(out->chain_time));
                ok = ok && aim_h5_h5_get_str_scalar(gc, "basis", out->chain_basis, sizeof(out->chain_basis));
                H5Gclose(gc);
            }
            out->version = v;
            out->n_unrecorded = n;
            rc = ok ? AIM_OK : AIM_ERR_PARSE;
            H5Gclose(g);
        }
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

#else /* no HDF5 */

int32_t aim_h5_read_theory_records(const char *h5_spec, aim_theory_records *out)
{
    (void)h5_spec;
    if (out) {
        memset(out, 0, sizeof(*out));
        out->n_electrons = -1;
        out->native4c_gaunt = -1;
        out->native4c_retardation = -1;
        out->rank2_reconstruction = -1;
        out->active_orbitals = -1;
        out->full_orbitals = -1;
        out->active_electrons = -1;
        out->c_declared = -1;
        for (int32_t s = 0; s < AIM_THEORY_SPECIES_MAX; ++s) {
            out->species_orbitals[s] = out->species_active_orbitals[s] = -1;
            out->species_particles[s] = out->species_active_particles[s] = -1;
        }
    }
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_write_theory_cell(const char *h5_path)
{
    (void)h5_path;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_theory_cell(const char *h5_spec, aim_theory_cell *out)
{
    (void)h5_spec;
    if (out) memset(out, 0, sizeof(*out));
    return AIM_ERR_UNSUPPORTED;
}

#endif
