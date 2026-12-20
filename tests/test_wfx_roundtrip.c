/*
 * test_wfx_roundtrip.c -- what aim_wfn_write_wfx3 writes, aim_wfn_load_file reads back as the same handle.
 *
 * The HeH+ file is a DIRAC export (Levy-Leblond RHF, PGA-WFX-2.0) with Kramers spinor blocks and a state catalog whose
 * one-particle record is the spinor 1-RDM. The scalar handle keeps that archive, and the writer writes it back without
 * the spinor blocks, which a scalar handle cannot hold. The scalar payload is that state's scalar orbitals, as it already
 * is in the original file. For a selected legacy state-specific 1-RDM, the writer carries its source ordinal and kind as
 * provenance while the primary orbitals continue to carry the numerical density.
 *
 * Checked on the rewritten file: it loads; it has the atoms, basis and electrons of the original and its density at
 * eight points; the pair-density tier and the state identity are the same; every record of the archive (states, links,
 * basis roots and maps, tensors, coverage) is equal to the original's; a second write is byte for byte the first. The
 * rewritten file declares the Hamiltonian of the original (the word of <Relativistic Hamiltonian>), so it is a spinor
 * file as the original is, and its one-electron operator is judged as the original's: a file that declares SF-X2C, which
 * AIM does not evaluate, is judged so again after a rewrite, and not as a file that declares nothing (B43b); the same for
 * a file whose model alone names such an operator, which the writer now keeps (<Model>).
 * Controls: a scalar file round-trips and declares nothing; a four-component file is still refused as unsupported; a
 * catalog whose selected state has no link is still refused (as a scalar file: the Hamiltonian tag exempts a spinor file
 * from the rule, as it exempts the original).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef AIM_SOURCE_DIR
#  error "AIM_SOURCE_DIR names the source tree (tests/data)"
#endif
#ifndef AIM_BINARY_DIR
#  error "AIM_BINARY_DIR names the scratch directory"
#endif

static int failures;

static int expect(int condition, const char *message)
{
    if (!condition) {
        fprintf(stderr, "FAIL: %s\n", message);
        ++failures;
    }
    return condition;
}

static char *read_file(const char *path, size_t *len_out)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return NULL;
    size_t cap = 1u << 16, len = 0;
    char *buf = (char *)malloc(cap);
    while (buf) {
        size_t nr = fread(buf + len, 1u, cap - len - 1u, fp);
        len += nr;
        if (nr == 0 || ferror(fp)) break;
        if (len + 1u >= cap) {
            char *grown = (char *)realloc(buf, cap * 2u);
            if (!grown) { free(buf); buf = NULL; break; }
            buf = grown;
            cap *= 2u;
        }
    }
    fclose(fp);
    if (buf) { buf[len] = '\0'; if (len_out) *len_out = len; }
    return buf;
}

static int write_file(const char *path, const char *data, size_t len)
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    int ok = fwrite(data, 1u, len, fp) == len;
    return fclose(fp) == 0 && ok;
}

/* ---- the densities ----------------------------------------------------------------------------------------- */

static int same_density(const aim_wfn *a, const aim_wfn *b)
{
    /* eight points around the two nuclei of HeH+ (H at z = +0.80, He at z = -0.20 bohr) and far from them */
    static const double points[][3] = {
        {0.0, 0.0, 0.80}, {0.0, 0.0, -0.20}, {0.0, 0.0, 0.30}, {0.5, 0.2, 0.10},
        {0.0, 0.0, -1.50}, {1.0, -0.7, 0.40}, {0.0, 0.0, 3.00}, {0.2, 0.2, -0.90}};
    int ok = 1;
    for (size_t i = 0; i < sizeof(points) / sizeof(points[0]); ++i) {
        double ra = NAN, rb = NAN;
        int32_t sa = aim_eval_density_jet(a, points[i], 0, &ra, NULL, NULL, NULL);
        int32_t sb = aim_eval_density_jet(b, points[i], 0, &rb, NULL, NULL, NULL);
        char msg[160];
        (void)snprintf(msg, sizeof(msg), "density at point %zu: %.17g against %.17g (status %d, %d)", i, ra, rb,
                       (int)sa, (int)sb);
        ok = expect(sa == AIM_OK && sb == AIM_OK && ra > 0.0 && fabs(ra - rb) <= 1e-12 * fmax(fabs(ra), 1e-10), msg) && ok;
    }
    return ok;
}

/* ---- the archives ------------------------------------------------------------------------------------------ */

static int str_eq(const char *a, const char *b)
{
    return (!a || !b) ? a == b : strcmp(a, b) == 0;
}

static int dbl_eq(double a, double b)
{
    return a == b || fabs(a - b) <= 1e-15 * fmax(fabs(a), fabs(b));
}

#define ARCHIVE_CHECK(cond, ...) \
    do { if (!(cond)) { char msg_[200]; (void)snprintf(msg_, sizeof(msg_), __VA_ARGS__); (void)expect(0, msg_); ++bad; } } while (0)

/* The number of differences between two archives: every state, link, basis root and map, tensor record and coverage
 * record, field by field, and the binding of the WFX orbitals */
static int archive_differences(const aim_rdm_archive *a, const aim_rdm_archive *b)
{
    int bad = 0;
    ARCHIVE_CHECK(aim_rdm_archive_state_count(a) == aim_rdm_archive_state_count(b), "state count");
    ARCHIVE_CHECK(aim_rdm_archive_record_count(a) == aim_rdm_archive_record_count(b), "tensor record count");
    ARCHIVE_CHECK(aim_rdm_archive_wfx_link_count(a) == aim_rdm_archive_wfx_link_count(b), "link count");
    ARCHIVE_CHECK(aim_rdm_archive_basis_root_count(a) == aim_rdm_archive_basis_root_count(b), "basis root count");
    ARCHIVE_CHECK(aim_rdm_archive_basis_map_count(a) == aim_rdm_archive_basis_map_count(b), "basis map count");
    ARCHIVE_CHECK(aim_rdm_archive_coverage_count(a) == aim_rdm_archive_coverage_count(b), "coverage count");
    const char *ida = NULL, *idb = NULL;
    int ra = aim_rdm_archive_get_wfx_orbital_basis_id(a, &ida), rb = aim_rdm_archive_get_wfx_orbital_basis_id(b, &idb);
    ARCHIVE_CHECK(ra == rb && (ra != AIM_OK || str_eq(ida, idb)), "orbital basis binding");

    for (size_t i = 0; i < aim_rdm_archive_state_count(a) && i < aim_rdm_archive_state_count(b); ++i) {
        aim_rdm_state x, y;
        ARCHIVE_CHECK(aim_rdm_archive_state_info(a, i, &x) == AIM_OK && aim_rdm_archive_state_info(b, i, &y) == AIM_OK,
                      "state %zu readable", i);
        if (bad) return bad;
        ARCHIVE_CHECK(x.state_id == y.state_id && x.has_native_root == y.has_native_root && x.native_root == y.native_root &&
                      x.root_index_base == y.root_index_base && x.root_resolved == y.root_resolved, "state %zu root", i);
        ARCHIVE_CHECK(str_eq(x.producer, y.producer) && str_eq(x.method, y.method) && str_eq(x.symmetry, y.symmetry) &&
                      str_eq(x.spin_sector, y.spin_sector) && str_eq(x.label, y.label) &&
                      str_eq(x.ensemble_label, y.ensemble_label) && str_eq(x.data_status, y.data_status),
                      "state %zu text", i);
        ARCHIVE_CHECK(x.has_ensemble_id == y.has_ensemble_id && x.ensemble_id == y.ensemble_id &&
                      x.has_ensemble_member == y.has_ensemble_member && x.ensemble_member == y.ensemble_member &&
                      x.has_multiplicity == y.has_multiplicity && x.multiplicity == y.multiplicity &&
                      x.has_spin_projection == y.has_spin_projection && dbl_eq(x.spin_projection, y.spin_projection) &&
                      x.has_energy == y.has_energy && dbl_eq(x.energy, y.energy) &&
                      x.has_ensemble_weight == y.has_ensemble_weight && dbl_eq(x.ensemble_weight, y.ensemble_weight) &&
                      x.solved == y.solved && x.converged == y.converged && x.selected == y.selected,
                      "state %zu numbers", i);
    }
    for (size_t i = 0; i < aim_rdm_archive_wfx_link_count(a) && i < aim_rdm_archive_wfx_link_count(b); ++i) {
        aim_rdm_wfx_link x, y;
        ARCHIVE_CHECK(aim_rdm_archive_wfx_link_info(a, i, &x) == AIM_OK && aim_rdm_archive_wfx_link_info(b, i, &y) == AIM_OK,
                      "link %zu readable", i);
        if (bad) return bad;
        ARCHIVE_CHECK(x.state_id == y.state_id && x.record_id == y.record_id && x.rank == y.rank &&
                      x.wfx_ordinal == y.wfx_ordinal && str_eq(x.density_kind, y.density_kind) &&
                      str_eq(x.storage, y.storage), "link %zu", i);
    }
    for (size_t i = 0; i < aim_rdm_archive_basis_root_count(a) && i < aim_rdm_archive_basis_root_count(b); ++i) {
        aim_rdm_basis_root x, y;
        ARCHIVE_CHECK(aim_rdm_archive_basis_root_info(a, i, &x) == AIM_OK && aim_rdm_archive_basis_root_info(b, i, &y) == AIM_OK,
                      "basis root %zu readable", i);
        if (bad) return bad;
        ARCHIVE_CHECK(str_eq(x.basis_id, y.basis_id) && x.n_functions == y.n_functions, "basis root %zu", i);
    }
    for (size_t i = 0; i < aim_rdm_archive_basis_map_count(a) && i < aim_rdm_archive_basis_map_count(b); ++i) {
        aim_rdm_basis_map x, y;
        ARCHIVE_CHECK(aim_rdm_archive_basis_map_info(a, i, &x) == AIM_OK && aim_rdm_archive_basis_map_info(b, i, &y) == AIM_OK,
                      "basis map %zu readable", i);
        if (bad) return bad;
        int same_shape = str_eq(x.basis_id, y.basis_id) && str_eq(x.parent_basis_id, y.parent_basis_id) &&
                         x.state_id == y.state_id && x.n_parent_functions == y.n_parent_functions &&
                         x.n_functions == y.n_functions && (x.coefficients_imag == NULL) == (y.coefficients_imag == NULL) &&
                         (x.active_to_parent == NULL) == (y.active_to_parent == NULL);
        ARCHIVE_CHECK(same_shape, "basis map %zu header", i);
        for (size_t k = 0; same_shape && k < (size_t)(x.n_parent_functions * x.n_functions); ++k)
            ARCHIVE_CHECK(dbl_eq(x.coefficients_real[k], y.coefficients_real[k]) &&
                          (!x.coefficients_imag || dbl_eq(x.coefficients_imag[k], y.coefficients_imag[k])),
                          "basis map %zu value %zu", i, k);
        for (size_t k = 0; same_shape && x.active_to_parent && k < (size_t)x.n_functions; ++k)
            ARCHIVE_CHECK(x.active_to_parent[k] == y.active_to_parent[k], "basis map %zu active index %zu", i, k);
    }
    for (size_t i = 0; i < aim_rdm_archive_record_count(a) && i < aim_rdm_archive_record_count(b); ++i) {
        aim_rdm_record x, y;
        ARCHIVE_CHECK(aim_rdm_archive_record_info(a, i, &x) == AIM_OK && aim_rdm_archive_record_info(b, i, &y) == AIM_OK,
                      "record %zu readable", i);
        if (bad) return bad;
        int same_shape = x.record_id == y.record_id && x.bra_state_id == y.bra_state_id &&
                         x.ket_state_id == y.ket_state_id && x.rank == y.rank && x.n_axes == y.n_axes &&
                         x.value_count == y.value_count && (x.imag_values == NULL) == (y.imag_values == NULL);
        ARCHIVE_CHECK(same_shape, "record %zu header", i);
        for (size_t k = 0; same_shape && k < x.n_axes; ++k)
            ARCHIVE_CHECK(str_eq(x.species_by_axis[k], y.species_by_axis[k]) && str_eq(x.basis_by_axis[k], y.basis_by_axis[k]) &&
                          str_eq(x.spin_component_by_axis[k], y.spin_component_by_axis[k]) && x.dimensions[k] == y.dimensions[k],
                          "record %zu axis %zu", i, k);
        for (size_t k = 0; same_shape && k < x.value_count; ++k)
            ARCHIVE_CHECK(dbl_eq(x.real_values[k], y.real_values[k]) && (!x.imag_values || dbl_eq(x.imag_values[k], y.imag_values[k])),
                          "record %zu value %zu", i, k);
        ARCHIVE_CHECK(str_eq(x.density_kind, y.density_kind) && str_eq(x.normalization, y.normalization) &&
                      str_eq(x.basis_scope, y.basis_scope) && str_eq(x.representation, y.representation) &&
                      str_eq(x.index_convention, y.index_convention) && str_eq(x.metric_convention, y.metric_convention) &&
                      str_eq(x.source_index_convention, y.source_index_convention) && str_eq(x.label, y.label),
                      "record %zu conventions", i);
        ARCHIVE_CHECK(x.has_trace == y.has_trace && dbl_eq(x.trace_real, y.trace_real) && dbl_eq(x.trace_imag, y.trace_imag) &&
                      x.has_expected_trace == y.has_expected_trace && dbl_eq(x.expected_trace_real, y.expected_trace_real) &&
                      dbl_eq(x.expected_trace_imag, y.expected_trace_imag) && dbl_eq(x.trace_tolerance, y.trace_tolerance) &&
                      x.trace_verified == y.trace_verified, "record %zu traces", i);
    }
    for (size_t i = 0; i < aim_rdm_archive_coverage_count(a) && i < aim_rdm_archive_coverage_count(b); ++i) {
        aim_rdm_coverage x, y;
        ARCHIVE_CHECK(aim_rdm_archive_coverage_info(a, i, &x) == AIM_OK && aim_rdm_archive_coverage_info(b, i, &y) == AIM_OK,
                      "coverage %zu readable", i);
        if (bad) return bad;
        int same_shape = x.state_id == y.state_id && x.rank == y.rank && x.species_count == y.species_count &&
                         str_eq(x.density_kind, y.density_kind) && str_eq(x.status, y.status) && str_eq(x.reason, y.reason);
        ARCHIVE_CHECK(same_shape, "coverage %zu", i);
        for (size_t k = 0; same_shape && k < x.species_count; ++k)
            ARCHIVE_CHECK(str_eq(x.species_by_leg[k], y.species_by_leg[k]), "coverage %zu leg %zu", i, k);
    }
    return bad;
}

/* The catalog identity and selected-source provenance both survive a WFX rewrite. */
static int same_identity(const aim_wfn *a, const aim_wfn *b)
{
    aim_wfx_state_identity x, y;
    if (aim_wfn_get_wfx_state_identity(a, &x) != AIM_OK || aim_wfn_get_wfx_state_identity(b, &y) != AIM_OK) return 0;
    return x.wfx_state == y.wfx_state && x.density_kind == y.density_kind &&
           x.state_id == y.state_id && x.native_root == y.native_root && x.native_root_index_base == y.native_root_index_base &&
           x.native_root_resolved == y.native_root_resolved &&
           x.identity_record_present == y.identity_record_present && x.solved == y.solved && x.converged == y.converged &&
           x.selected == y.selected && x.has_native_root == y.has_native_root && x.has_energy == y.has_energy &&
           dbl_eq(x.energy_hartree, y.energy_hartree) && x.has_multiplicity == y.has_multiplicity &&
           x.multiplicity == y.multiplicity && x.has_spin_projection == y.has_spin_projection &&
           x.has_ensemble_id == y.has_ensemble_id && x.ensemble_id == y.ensemble_id &&
           x.has_ensemble_member == y.has_ensemble_member && x.ensemble_member == y.ensemble_member &&
           x.has_ensemble_weight == y.has_ensemble_weight && dbl_eq(x.ensemble_weight, y.ensemble_weight) &&
           str_eq(x.producer, y.producer) && str_eq(x.method, y.method) && str_eq(x.symmetry, y.symmetry) &&
           str_eq(x.spin_sector, y.spin_sector) && str_eq(x.state_label, y.state_label) &&
           str_eq(x.ensemble_label, y.ensemble_label) && str_eq(x.data_status, y.data_status);
}

static int selected_source_is(const char *label, const aim_wfn *wfn, int32_t expected_state, int32_t expected_kind,
                              const char *which)
{
    int32_t state = -1, kind = -1;
    int32_t status = aim_wfn_get_wfx_state(wfn, &state, &kind);
    char msg[256];
    (void)snprintf(msg, sizeof(msg), "%s: %s selected-source status/state/kind (%d/%d/%d)", label, which,
                   (int)status, (int)state, (int)kind);
    if (expected_state > 0)
        return expect(status == AIM_OK && state == expected_state && kind == expected_kind, msg);
    return expect(status == AIM_ERR_UNSUPPORTED && state == 0 && kind == AIM_WFX_DEFAULT_ORBITALS, msg);
}

/* ---- the round trips --------------------------------------------------------------------------------------- */

/* The Hamiltonian a handle declares and whether its one-electron operator is one AIM evaluates (with the reason when it
 * is not): the verdict of CONVENTIONS 4.4 that a comparison with a host energy relies on */
static void hamiltonian_of(const aim_wfn *w, char *label, size_t cap, char *model, size_t model_cap, int32_t *evaluated,
                           char *reason, size_t reason_cap)
{
    label[0] = '\0';
    reason[0] = '\0';
    model[0] = '\0';
    (void)aim_wfn_get_hamiltonian(w, label, cap, model, model_cap);
    *evaluated = aim_wfn_one_electron_operator_evaluated(w, reason, reason_cap);
}

/* Loads `source`, writes it, reloads it and compares: the handle, the density, the archive and the second write.
 * `with_archive` says whether the file carries a state catalog to compare; `hamiltonian` and `model` are the words the
 * original declares ("" for none), which the rewritten file declares as well. */
static int round_trip(const char *label, const char *source, int with_archive, const char *hamiltonian, const char *model,
                      int32_t expected_wfx_state, int32_t expected_density_kind)
{
    const char *first = AIM_BINARY_DIR "/wfx_roundtrip_first.wfx";
    const char *second = AIM_BINARY_DIR "/wfx_roundtrip_second.wfx";
    char msg[256];
    int32_t status = AIM_OK;
    aim_wfn *w0 = aim_wfn_load_file(source, NULL, NULL, NULL, &status);
    (void)snprintf(msg, sizeof(msg), "%s: load the original (status %d)", label, (int)status);
    if (!expect(w0 != NULL && status == AIM_OK, msg)) return 0;
    int ok = 1;
    ok = selected_source_is(label, w0, expected_wfx_state, expected_density_kind, "original") && ok;
    if (expected_wfx_state > 0) {
        int32_t selected_status = AIM_OK;
        aim_wfn *explicit_source = aim_wfn_load_wfx_state(source, expected_wfx_state, expected_density_kind,
                                                          &selected_status);
        (void)snprintf(msg, sizeof(msg), "%s: explicit selector chooses the current source block (status %d)", label,
                       (int)selected_status);
        ok = expect(explicit_source != NULL && selected_status == AIM_OK, msg) && ok;
        if (explicit_source) {
            ok = selected_source_is(label, explicit_source, expected_wfx_state, expected_density_kind,
                                    "explicit selector") && ok;
            ok = same_density(w0, explicit_source) && ok;
        }
        aim_wfn_destroy(explicit_source);
    }

    (void)remove(first);
    (void)remove(second);
    (void)snprintf(msg, sizeof(msg), "%s: aim_wfn_write_wfx3", label);
    int write_ok = expect(aim_wfn_write_wfx3(w0, first) == AIM_OK, msg);
    ok = write_ok && ok;
    if (write_ok && expected_wfx_state > 0) {
        int32_t selected_status = AIM_OK;
        aim_wfn *selected = aim_wfn_load_wfx_state(first, expected_wfx_state, expected_density_kind, &selected_status);
        (void)snprintf(msg, sizeof(msg), "%s: provenance does not select an absent source block (status %d)", label,
                       (int)selected_status);
        ok = expect(selected == NULL && selected_status == AIM_ERR_UNSUPPORTED, msg) && ok;
        aim_wfn_destroy(selected);
    }
    aim_wfn *w1 = write_ok ? aim_wfn_load_file(first, NULL, NULL, NULL, &status) : NULL;
    (void)snprintf(msg, sizeof(msg), "%s: the rewritten file loads (status %d)", label, (int)status);
    ok = expect(w1 != NULL && status == AIM_OK, msg) && ok;
    if (w1) {
        ok = selected_source_is(label, w1, expected_wfx_state, expected_density_kind, "rewritten") && ok;
        (void)snprintf(msg, sizeof(msg), "%s: atoms, basis and electrons are those of the original", label);
        ok = expect(aim_wfn_natoms(w0) == aim_wfn_natoms(w1) && aim_wfn_nao(w0) == aim_wfn_nao(w1) &&
                    fabs(aim_wfn_nelec(w0) - aim_wfn_nelec(w1)) <= 1e-12, msg) && ok;
        ok = same_density(w0, w1) && ok;

        int32_t tier0 = -1, tier1 = -1;
        (void)snprintf(msg, sizeof(msg), "%s: the pair-density tier is the original's", label);
        ok = expect(aim_wfn_xc_info(w0, &tier0, NULL, NULL) == AIM_OK && aim_wfn_xc_info(w1, &tier1, NULL, NULL) == AIM_OK &&
                    tier0 == tier1, msg) && ok;
        (void)snprintf(msg, sizeof(msg), "%s: the state identity is the original's", label);
        ok = expect(same_identity(w0, w1), msg) && ok;

        /* a spinor export declares its Hamiltonian, and the rewritten file declares it too: without the tag the file reads
         * as a scalar one, and the one-electron operator is judged as if no Hamiltonian were declared (B43b) */
        char lab0[64], lab1[64], mod0[64], mod1[64], why0[160], why1[160];
        int32_t ev0 = 0, ev1 = 0;
        hamiltonian_of(w0, lab0, sizeof(lab0), mod0, sizeof(mod0), &ev0, why0, sizeof(why0));
        hamiltonian_of(w1, lab1, sizeof(lab1), mod1, sizeof(mod1), &ev1, why1, sizeof(why1));
        (void)snprintf(msg, sizeof(msg), "%s: the original declares \"%s\" and the rewritten file \"%.40s\"", label, hamiltonian, lab1);
        ok = expect(strcmp(lab0, hamiltonian) == 0 && strcmp(lab1, hamiltonian) == 0, msg) && ok;
        /* and the model: it alone can name an operator that AIM does not evaluate */
        (void)snprintf(msg, sizeof(msg), "%s: the original's model is \"%s\" and the rewritten file's \"%.40s\"", label, model, mod1);
        ok = expect(strcmp(mod0, model) == 0 && strcmp(mod1, model) == 0, msg) && ok;
        (void)snprintf(msg, sizeof(msg), "%s: the one-electron operator is judged as for the original (%d \"%.50s\", then %d \"%.50s\")",
                       label, (int)ev0, why0, (int)ev1, why1);
        ok = expect(ev0 == ev1 && strcmp(why0, why1) == 0, msg) && ok;

        aim_rdm_archive *a0 = NULL, *a1 = NULL;
        int32_t c0 = aim_wfn_rdm_archive_copy(w0, &a0), c1 = aim_wfn_rdm_archive_copy(w1, &a1);
        (void)snprintf(msg, sizeof(msg), "%s: the archive %s", label, with_archive ? "is carried" : "is absent as in the original");
        ok = expect(with_archive ? (c0 == AIM_OK && c1 == AIM_OK && a0 && a1) : (c0 == c1 && !a0 == !a1), msg) && ok;
        if (a0 && a1) ok = expect(archive_differences(a0, a1) == 0, "every record of the archive equals the original's") && ok;
        aim_rdm_archive_destroy(a0);
        aim_rdm_archive_destroy(a1);

        /* a second write of the reloaded handle is the first write, byte for byte */
        size_t n1 = 0, n2 = 0;
        char *t1 = read_file(first, &n1), *t2 = NULL;
        (void)snprintf(msg, sizeof(msg), "%s: write the reloaded handle", label);
        ok = expect(aim_wfn_write_wfx3(w1, second) == AIM_OK, msg) && ok;
        t2 = read_file(second, &n2);
        (void)snprintf(msg, sizeof(msg), "%s: a second write is byte for byte the first (%zu and %zu bytes)", label, n1, n2);
        ok = expect(t1 && t2 && n1 == n2 && memcmp(t1, t2, n1) == 0, msg) && ok;
        free(t1);
        free(t2);
    }
    aim_wfn_destroy(w0);
    aim_wfn_destroy(w1);
    (void)remove(first);
    (void)remove(second);
    return ok;
}

/* the text with the first <tag> ... </tag> block removed, tags included; NULL when it is absent */
static char *without_block(const char *text, const char *tag)
{
    char open[128], close[128];
    (void)snprintf(open, sizeof(open), "<%s>", tag);
    (void)snprintf(close, sizeof(close), "</%s>", tag);
    const char *a = strstr(text, open);
    const char *b = a ? strstr(a, close) : NULL;
    if (!a || !b) return NULL;
    b += strlen(close);
    if (*b == '\n') ++b;
    char *out = (char *)malloc(strlen(text) + 1u);
    if (!out) return NULL;
    memcpy(out, text, (size_t)(a - text));
    strcpy(out + (a - text), b);
    return out;
}

/* the text with the first `from` after `after` replaced by `to`; NULL when it is absent */
static char *replace_after(const char *text, const char *after, const char *from, const char *to)
{
    const char *a = strstr(text, after);
    const char *f = a ? strstr(a, from) : NULL;
    if (!f) return NULL;
    char *out = (char *)malloc(strlen(text) + strlen(to) + 1u);
    if (!out) return NULL;
    memcpy(out, text, (size_t)(f - text));
    strcpy(out + (f - text), to);
    strcpy(out + (f - text) + strlen(to), f + strlen(from));
    return out;
}

/* A file that declares a Hamiltonian AIM does not evaluate (here SF-X2C, the one-electron operator of a DIRAC X2C run) is
 * judged so, and the rewritten file declares it too: without its tag the rewrite would be judged as one with no Hamiltonian
 * declared, whose one-electron operator AIM evaluates, and a host energy would be compared with a term AIM does not have. */
static int hamiltonian_survives(const char *heh, const char *scratch, const char *rewritten)
{
    char msg[256], lab0[64], lab1[64], mod0[64], mod1[64], why0[160], why1[160];
    int32_t status = AIM_OK, ev0 = -1, ev1 = -1;
    char *text = read_file(heh, NULL);
    char *x2c = text ? replace_after(text, "<Relativistic Hamiltonian>", "LEVY-LEBLOND", "SF-X2C") : NULL;
    int ok = expect(x2c != NULL && write_file(scratch, x2c, strlen(x2c)), "write HeH+ declaring SF-X2C");
    aim_wfn *w0 = ok ? aim_wfn_load_file(scratch, NULL, NULL, NULL, &status) : NULL;
    (void)snprintf(msg, sizeof(msg), "HeH+ declaring SF-X2C loads (status %d)", (int)status);
    ok = expect(w0 != NULL && status == AIM_OK, msg) && ok;
    if (w0) {
        hamiltonian_of(w0, lab0, sizeof(lab0), mod0, sizeof(mod0), &ev0, why0, sizeof(why0));
        (void)snprintf(msg, sizeof(msg), "the original declares SF-X2C and its operator is not evaluated (\"%s\", %d, \"%.50s\")",
                       lab0, (int)ev0, why0);
        ok = expect(strcmp(lab0, "SF-X2C") == 0 && ev0 == 0 && strstr(why0, "x2c") != NULL, msg) && ok;
        (void)remove(rewritten);
        ok = expect(aim_wfn_write_wfx3(w0, rewritten) == AIM_OK, "write HeH+ declaring SF-X2C") && ok;
        aim_wfn *w1 = aim_wfn_load_file(rewritten, NULL, NULL, NULL, &status);
        (void)snprintf(msg, sizeof(msg), "the rewritten file loads (status %d)", (int)status);
        ok = expect(w1 != NULL && status == AIM_OK, msg) && ok;
        if (w1) {
            hamiltonian_of(w1, lab1, sizeof(lab1), mod1, sizeof(mod1), &ev1, why1, sizeof(why1));
            (void)snprintf(msg, sizeof(msg),
                           "the rewritten file declares SF-X2C and its operator is not evaluated (\"%.40s\", %d, \"%.50s\")", lab1,
                           (int)ev1, why1);
            ok = expect(strcmp(lab1, "SF-X2C") == 0 && ev1 == 0 && strcmp(why0, why1) == 0, msg) && ok;
        }
        aim_wfn_destroy(w1);
    }
    aim_wfn_destroy(w0);
    free(text);
    free(x2c);
    (void)remove(scratch);
    (void)remove(rewritten);
    return ok;
}

/* the text with `insertion` put in front of the first `marker`; NULL when it is absent */
static char *insert_before(const char *text, const char *marker, const char *insertion)
{
    const char *m = strstr(text, marker);
    if (!m) return NULL;
    char *out = (char *)malloc(strlen(text) + strlen(insertion) + 1u);
    if (!out) return NULL;
    memcpy(out, text, (size_t)(m - text));
    strcpy(out + (m - text), insertion);
    strcpy(out + (m - text) + strlen(insertion), m);
    return out;
}

/* A file whose <Model> alone names an operator AIM does not evaluate (SF-X2C-RHF, with no <Relativistic Hamiltonian>) is
 * judged so (CONVENTIONS.md 4.4), and so is the file written from it: the writer keeps the model as it keeps the
 * Hamiltonian. Without it a rewrite flipped the verdict from "not evaluated" to "evaluated". */
static int model_survives(const char *water, const char *scratch, const char *rewritten)
{
    char msg[256], lab0[64], lab1[64], mod0[64], mod1[64], why0[160], why1[160];
    int32_t status = AIM_OK, ev0 = -1, ev1 = -1;
    char *text = read_file(water, NULL);
    char *x2c = text ? insert_before(text, "<Number of Nuclei>", "<Model>\n SF-X2C-RHF\n</Model>\n") : NULL;
    int ok = expect(x2c != NULL && write_file(scratch, x2c, strlen(x2c)), "write water with the model SF-X2C-RHF");
    aim_wfn *w0 = ok ? aim_wfn_load_file(scratch, NULL, NULL, NULL, &status) : NULL;
    (void)snprintf(msg, sizeof(msg), "water with the model SF-X2C-RHF loads (status %d)", (int)status);
    ok = expect(w0 != NULL && status == AIM_OK, msg) && ok;
    if (w0) {
        hamiltonian_of(w0, lab0, sizeof(lab0), mod0, sizeof(mod0), &ev0, why0, sizeof(why0));
        (void)snprintf(msg, sizeof(msg), "the original declares no Hamiltonian, the model SF-X2C-RHF, and is not evaluated (\"%.40s\", \"%.40s\", %d, \"%.50s\")",
                       lab0, mod0, (int)ev0, why0);
        ok = expect(lab0[0] == '\0' && strcmp(mod0, "SF-X2C-RHF") == 0 && ev0 == 0 && strstr(why0, "x2c") != NULL, msg) && ok;
        (void)remove(rewritten);
        ok = expect(aim_wfn_write_wfx3(w0, rewritten) == AIM_OK, "write water with the model SF-X2C-RHF") && ok;
        aim_wfn *w1 = aim_wfn_load_file(rewritten, NULL, NULL, NULL, &status);
        (void)snprintf(msg, sizeof(msg), "the rewritten file loads (status %d)", (int)status);
        ok = expect(w1 != NULL && status == AIM_OK, msg) && ok;
        if (w1) {
            hamiltonian_of(w1, lab1, sizeof(lab1), mod1, sizeof(mod1), &ev1, why1, sizeof(why1));
            (void)snprintf(msg, sizeof(msg),
                           "the rewritten file has the model SF-X2C-RHF and is not evaluated (\"%.40s\", \"%.40s\", %d, \"%.50s\")",
                           lab1, mod1, (int)ev1, why1);
            ok = expect(lab1[0] == '\0' && strcmp(mod1, "SF-X2C-RHF") == 0 && ev1 == 0 && strcmp(why0, why1) == 0, msg) && ok;
            /* and the file has one <Model> block */
            size_t n1 = 0;
            char *t1 = read_file(rewritten, &n1);
            const char *m1 = t1 ? strstr(t1, "<Model>") : NULL;
            ok = expect(m1 != NULL && strstr(m1 + 1, "<Model>") == NULL, "the rewritten file has one <Model> block") && ok;
            free(t1);
        }
        aim_wfn_destroy(w1);
    }
    aim_wfn_destroy(w0);
    free(text);
    free(x2c);
    (void)remove(scratch);
    (void)remove(rewritten);
    return ok;
}

static int provenance_refusal(const char *label, const char *scratch, const char *text)
{
    char msg[256];
    int32_t status = AIM_OK;
    int made = text && write_file(scratch, text, strlen(text));
    (void)snprintf(msg, sizeof(msg), "%s: write the metadata variant", label);
    int ok = expect(made, msg);
    aim_wfn *wfn = made ? aim_wfn_load_file(scratch, NULL, NULL, NULL, &status) : NULL;
    (void)snprintf(msg, sizeof(msg), "%s: malformed or conflicting provenance is refused (status %d)", label, (int)status);
    ok = expect(wfn == NULL && status == AIM_ERR_PARSE, msg) && ok;
    aim_wfn_destroy(wfn);
    (void)remove(scratch);
    return ok;
}

static int provenance_refusals(const char *heh, const char *scratch)
{
    static const char malformed_block[] = "<AIM WFX 1-RDM Provenance>\n 1 UNKNOWN\n</AIM WFX 1-RDM Provenance>\n";
    static const char zero_ordinal_block[] = "<AIM WFX 1-RDM Provenance>\n 0 CI_UNRELAXED\n</AIM WFX 1-RDM Provenance>\n";
    static const char valid_block[] = "<AIM WFX 1-RDM Provenance>\n 1 CI_UNRELAXED\n</AIM WFX 1-RDM Provenance>\n";
    char *source = read_file(heh, NULL);
    char *malformed = source ? insert_before(source, "<AIM Native Energy Terms>", malformed_block) : NULL;
    char *zero_ordinal = source ? insert_before(source, "<AIM Native Energy Terms>", zero_ordinal_block) : NULL;
    char *one_valid = source ? insert_before(source, "<AIM Native Energy Terms>", valid_block) : NULL;
    char *duplicate = one_valid ? insert_before(one_valid, "<AIM Native Energy Terms>", valid_block) : NULL;
    int ok = 1;
    ok = provenance_refusal("unknown source density kind", scratch, malformed) && ok;
    ok = provenance_refusal("zero source ordinal", scratch, zero_ordinal) && ok;
    ok = provenance_refusal("duplicate source provenance", scratch, duplicate) && ok;
    free(source);
    free(malformed);
    free(zero_ordinal);
    free(one_valid);
    free(duplicate);
    return ok;
}

int main(void)
{
    static const char second_zvec_block[] = "<RDM Block>\n 2 ZVEC_RELAXED\n"
                                            " 2.000000000000000E+00 0.000000000000000E+00\n"
                                            " 0.000000000000000E+00 1.387778780781446E-17\n</RDM Block>\n";
    static const char primary_provenance[] = "<AIM WFX 1-RDM Provenance>\n 1 CI_UNRELAXED\n"
                                              "</AIM WFX 1-RDM Provenance>\n";
    const char *heh = AIM_SOURCE_DIR "/tests/data/heh_dirac_ll_rhf.wfx";
    const char *scratch = AIM_BINARY_DIR "/wfx_roundtrip_variant.wfx";
    const char *zvec_source = AIM_BINARY_DIR "/wfx_roundtrip_zvec_source.wfx";
    char msg[256];

    /* the DIRAC HeH+ export: spinor blocks, a catalog, the Kramers 1-RDM tensor */
    (void)round_trip("HeH+ (DIRAC, spinor blocks and catalog)", heh, 1, "LEVY-LEBLOND", "LEVY-LEBLOND-RHF",
                     1, AIM_WFX_CI_UNRELAXED);
    (void)round_trip("HeH+ (DIRAC, Levy-Leblond RHF)", AIM_SOURCE_DIR "/tests/data/heh_dirac_levy_leblond_rhf.wfx", 1, "LEVY-LEBLOND",
                     "LEVY-LEBLOND-RHF", 1, AIM_WFX_CI_UNRELAXED);
    char *heh_text = read_file(heh, NULL);
    char *two_rdms = heh_text ? insert_before(heh_text, "</State Specific 1-RDMs>", second_zvec_block) : NULL;
    char *zvec_text = two_rdms ? insert_before(two_rdms, "<AIM Native Energy Terms>", primary_provenance) : NULL;
    int zvec_made = zvec_text && write_file(zvec_source, zvec_text, strlen(zvec_text));
    (void)expect(zvec_made, "make a two-state ZVEC_RELAXED fixture with distinct primary provenance");
    if (zvec_made)
        (void)round_trip("HeH+ (alternate ZVEC_RELAXED selection)", zvec_source, 1, "LEVY-LEBLOND", "LEVY-LEBLOND-RHF",
                         2, AIM_WFX_ZVEC_RELAXED);
    free(heh_text);
    free(two_rdms);
    free(zvec_text);
    (void)remove(zvec_source);
    /* a scalar file: nothing changes for it, and it declares no Hamiltonian */
    (void)round_trip("water (scalar)", AIM_SOURCE_DIR "/tests/data/h2o_rhf_631gs.wfx", 0, "", "", 0,
                     AIM_WFX_DEFAULT_ORBITALS);
    (void)provenance_refusals(heh, scratch);

    /* a Hamiltonian that AIM does not evaluate is still declared after a rewrite */
    (void)hamiltonian_survives(heh, AIM_BINARY_DIR "/wfx_roundtrip_x2c.wfx", AIM_BINARY_DIR "/wfx_roundtrip_x2c_out.wfx");
    /* and so is a model that alone names one */
    (void)model_survives(AIM_SOURCE_DIR "/tests/data/h2o_rhf_631gs.wfx", AIM_BINARY_DIR "/wfx_roundtrip_model.wfx",
                         AIM_BINARY_DIR "/wfx_roundtrip_model_out.wfx");

    /* a four-component file is still not a scalar handle */
    int32_t status = AIM_OK;
    aim_wfn *w4 = aim_wfn_load_file(AIM_SOURCE_DIR "/tests/data/tilted_gaussian_pair_4c.wfx", NULL, NULL, NULL, &status);
    (void)snprintf(msg, sizeof(msg), "a four-component file is refused as unsupported (status %d)", (int)status);
    (void)expect(w4 == NULL && status == AIM_ERR_UNSUPPORTED, msg);
    aim_wfn_destroy(w4);

    /* the rule that accepts a catalog whose selected state has only its SCF spinor tensor is not a rule that accepts any
     * catalog: the selected state of a scalar file (the rewritten file without its Hamiltonian tag, which marks it a
     * spinor file and exempts it from the rule) whose only link is removed has no scalar density to read, and is refused */
    const char *first = AIM_BINARY_DIR "/wfx_roundtrip_unlinked_source.wfx";
    aim_wfn *w0 = aim_wfn_load_file(heh, NULL, NULL, NULL, &status);
    char *text = (w0 && aim_wfn_write_wfx3(w0, first) == AIM_OK) ? read_file(first, NULL) : NULL;
    char *unlinked_spinor = text ? without_block(text, "AIM RDM Block Link") : NULL;
    char *unlinked = unlinked_spinor ? without_block(unlinked_spinor, "Relativistic Hamiltonian") : NULL;
    free(unlinked_spinor);
    int made = unlinked != NULL && write_file(scratch, unlinked, strlen(unlinked));
    (void)expect(made, "write the rewritten file without the link of its selected state");
    if (made) {
        aim_wfn *wu = aim_wfn_load_file(scratch, NULL, NULL, NULL, &status);
        (void)snprintf(msg, sizeof(msg), "a selected state without any one-particle link is refused (status %d)", (int)status);
        (void)expect(wu == NULL && status == AIM_ERR_PARSE, msg);
        aim_wfn_destroy(wu);
    }
    free(text);
    free(unlinked);
    aim_wfn_destroy(w0);
    (void)remove(first);
    (void)remove(scratch);

    if (failures) return 1;
    printf("PASS: test_wfx_roundtrip (a rewritten file reloads as the same handle).\n");
    return 0;
}
