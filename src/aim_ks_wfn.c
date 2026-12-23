/*
 * aim_ks_wfn.c — The Kohn-Sham model of a determinant: the definition record, the spin densities of its orbitals, the
 *                semilocal exchange-correlation energy density at a point, and its integral over all space
 *
 * A host that solved a Kohn-Sham state writes `<AIM Exchange-Correlation Functional Definition>` (CONVENTIONS.md 4.11.14,
 * HOST_SYNC_SPEC.md). aim_wfn_set_ks_definition installs it on the determinant of the orbitals: the exchange cumulant of
 * the determinant, each mode weight multiplied by the exact-exchange coefficient alpha, so that every pair-energy
 * consumer (the Maxwell field energy of the basin rows, the molecular exchange energy) sees alpha times the exchange of
 * the orbitals, and the semilocal energy density of the definition, evaluated from the occupied orbitals wherever a
 * basin energy density is integrated (aim_jet_maxwell.c). The result is a labelled model: tier AIM_XC_KS_DFT, never the
 * exact pair density of the state.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_internal.h"
#include "aim_wfx_internal.h"

#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ----------------------------------------------------------------- record text */

static void ks_excerpt(const char *a, const char *b, char *out, size_t cap)
{
    size_t n = (size_t)(b - a);
    if (n >= cap) n = cap - 1u;
    memcpy(out, a, n);
    out[n] = '\0';
    for (size_t i = 0; i < n; ++i) {
        if (!isprint((unsigned char)out[i])) out[i] = ' ';
    }
}

static int ks_ieq(const char *s, size_t n, const char *word)
{
    if (strlen(word) != n) return 0;
    for (size_t i = 0; i < n; ++i) {
        if (toupper((unsigned char)s[i]) != toupper((unsigned char)word[i])) return 0;
    }
    return 1;
}

/* one finite decimal real in [s, s + n); the Fortran exponent letter D is read as E */
static int ks_real(const char *s, size_t n, double *out)
{
    char tmp[64];
    if (n == 0 || n >= sizeof(tmp)) return 0;
    memcpy(tmp, s, n);
    tmp[n] = '\0';
    char *e = NULL;
    const double v = aim_strtod_fortran(tmp, &e);
    if (e == tmp || *e != '\0' || !isfinite(v)) return 0;
    *out = v;
    return 1;
}

/* a non-negative integer of at most nine digits */
static int ks_uint(const char *s, size_t n, int32_t *out)
{
    if (n == 0 || n > 9) return 0;
    int32_t v = 0;
    for (size_t i = 0; i < n; ++i) {
        if (s[i] < '0' || s[i] > '9') return 0;
        v = 10 * v + (int32_t)(s[i] - '0');
    }
    *out = v;
    return 1;
}

typedef struct ks_line {
    const char *key, *key_end, *val, *val_end, *line, *line_end;
} ks_line;

/* the next non-blank line of [*pp, end): its key (first token) and the rest, trimmed; 0 at the end */
static int ks_next(const char **pp, const char *end, ks_line *ln, size_t *line_no)
{
    while (*pp < end) {
        const char *le = (const char *)memchr(*pp, '\n', (size_t)(end - *pp));
        const char *next = le ? le + 1 : end;
        if (!le) le = end;
        const char *k0 = *pp;
        *pp = next;
        ++*line_no;
        while (k0 < le && isspace((unsigned char)*k0)) ++k0;
        if (k0 >= le) continue;
        const char *k1 = k0;
        while (k1 < le && !isspace((unsigned char)*k1)) ++k1;
        const char *v0 = k1;
        while (v0 < le && isspace((unsigned char)*v0)) ++v0;
        const char *v1 = le;
        while (v1 > v0 && isspace((unsigned char)v1[-1])) --v1;
        ln->key = k0; ln->key_end = k1; ln->val = v0; ln->val_end = v1; ln->line = k0; ln->line_end = le;
        return 1;
    }
    return 0;
}

static void ks_copy_text(char *dst, size_t cap, const char *a, const char *b)
{
    size_t n = (size_t)(b - a);
    if (n >= cap) n = cap - 1u;
    memcpy(dst, a, n);
    dst[n] = '\0';
}

AIM_INTERNAL int32_t aim_ks_definition_parse(const char *begin, const char *end, aim_ks_xc_definition *out)
{
    if (!out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    aim_error_detail_clear();
    if (!begin || !end || end < begin) return AIM_ERR_ARG;
    char excerpt[96];

    /* the version first: a record of another version is kept as its number and read no further */
    {
        const char *p = begin;
        size_t no = 0;
        ks_line ln;
        int found = 0;
        while (ks_next(&p, end, &ln, &no)) {
            if (!ks_ieq(ln.key, (size_t)(ln.key_end - ln.key), "VERSION")) continue;
            int32_t v = 0;
            if (found || !ks_uint(ln.val, (size_t)(ln.val_end - ln.val), &v)) {
                ks_excerpt(ln.line, ln.line_end, excerpt, sizeof(excerpt));
                aim_error_detail_set("xc functional definition: line %zu \"%s\": %s", no, excerpt,
                                     found ? "VERSION is given twice" : "VERSION is not a non-negative integer");
                return AIM_ERR_PARSE;
            }
            found = 1;
            out->version = v;
        }
        if (!found) {
            aim_error_detail_set("xc functional definition: the record has no VERSION");
            return AIM_ERR_PARSE;
        }
        if (out->version != 1) return AIM_OK;
    }

    enum { H_NAME, H_EVAL, H_SPIN, H_EXX, H_EXCH, H_QUAD, H_N };
    int have[H_N] = {0};
    const char *p = begin;
    size_t no = 0;
    ks_line ln;
    while (ks_next(&p, end, &ln, &no)) {
        const size_t klen = (size_t)(ln.key_end - ln.key), vlen = (size_t)(ln.val_end - ln.val);
        ks_excerpt(ln.line, ln.line_end, excerpt, sizeof(excerpt));
#define KS_FAIL(...) do { aim_error_detail_set("xc functional definition: line %zu \"%s\": " __VA_ARGS__); \
                          return AIM_ERR_PARSE; } while (0)
        if (ks_ieq(ln.key, klen, "VERSION")) continue;
#define KS_ONCE(slot, key) do { if (have[slot]++) KS_FAIL(key " is given twice", no, excerpt); } while (0)
        if (ks_ieq(ln.key, klen, "NAME")) {
            KS_ONCE(H_NAME, "NAME");
            ks_copy_text(out->name, sizeof(out->name), ln.val, ln.val_end);
        } else if (ks_ieq(ln.key, klen, "EVALUATOR")) {
            KS_ONCE(H_EVAL, "EVALUATOR");
            if (vlen == 0) KS_FAIL("EVALUATOR has no value", no, excerpt);
            ks_copy_text(out->evaluator, sizeof(out->evaluator), ln.val, ln.val_end);
        } else if (ks_ieq(ln.key, klen, "SPIN_FORM")) {
            KS_ONCE(H_SPIN, "SPIN_FORM");
            if (ks_ieq(ln.val, vlen, "collinear")) out->noncollinear = 0;
            else if (ks_ieq(ln.val, vlen, "noncollinear")) out->noncollinear = 1;
            else KS_FAIL("SPIN_FORM is neither collinear nor noncollinear", no, excerpt);
        } else if (ks_ieq(ln.key, klen, "EXACT_EXCHANGE")) {
            KS_ONCE(H_EXX, "EXACT_EXCHANGE");
            const char *t = ln.val;
            for (int k = 0; k < 3; ++k) {
                while (t < ln.val_end && isspace((unsigned char)*t)) ++t;
                const char *t1 = t;
                while (t1 < ln.val_end && !isspace((unsigned char)*t1)) ++t1;
                if (!ks_real(t, (size_t)(t1 - t), &out->exact_exchange[k]))
                    KS_FAIL("EXACT_EXCHANGE needs three finite reals", no, excerpt);
                t = t1;
            }
            while (t < ln.val_end && isspace((unsigned char)*t)) ++t;
            if (t != ln.val_end) KS_FAIL("text after the three reals of EXACT_EXCHANGE", no, excerpt);
        } else if (ks_ieq(ln.key, klen, "EXCHANGE_IN_TWO_ELECTRON")) {
            KS_ONCE(H_EXCH, "EXCHANGE_IN_TWO_ELECTRON");
            if (vlen == 1 && (ln.val[0] == '0' || ln.val[0] == '1')) out->exchange_in_two_electron = ln.val[0] - '0';
            else KS_FAIL("EXCHANGE_IN_TWO_ELECTRON is neither 0 nor 1", no, excerpt);
        } else if (ks_ieq(ln.key, klen, "QUADRATURE")) {
            KS_ONCE(H_QUAD, "QUADRATURE");
            ks_copy_text(out->quadrature, sizeof(out->quadrature), ln.val, ln.val_end);
        } else if (ks_ieq(ln.key, klen, "COMPONENT")) {
            if (out->n_components >= AIM_KS_MAX_COMPONENTS) KS_FAIL("more than 16 components", no, excerpt);
            const char *t = ln.val, *t1 = t;
            while (t1 < ln.val_end && !isspace((unsigned char)*t1)) ++t1;
            int32_t number = 0;
            if (!ks_uint(t, (size_t)(t1 - t), &number)) KS_FAIL("COMPONENT needs a libxc number first", no, excerpt);
            t = t1;
            while (t < ln.val_end && isspace((unsigned char)*t)) ++t;
            t1 = t;
            while (t1 < ln.val_end && !isspace((unsigned char)*t1)) ++t1;
            double coef = 0.0;
            if (!ks_real(t, (size_t)(t1 - t), &coef)) KS_FAIL("COMPONENT needs a finite coefficient second", no, excerpt);
            t = t1;
            while (t < ln.val_end && isspace((unsigned char)*t)) ++t;
            t1 = t;
            while (t1 < ln.val_end && !isspace((unsigned char)*t1)) ++t1;
            if (t1 == t || (size_t)(t1 - t) >= sizeof(out->component_name[0])) KS_FAIL("COMPONENT needs a name third", no, excerpt);
            const char *t2 = t1;
            while (t2 < ln.val_end && isspace((unsigned char)*t2)) ++t2;
            if (t2 != ln.val_end) KS_FAIL("text after the name of a COMPONENT", no, excerpt);
            const int32_t k = out->n_components++;
            out->component_number[k] = number;
            out->component_coefficient[k] = coef;
            ks_copy_text(out->component_name[k], sizeof(out->component_name[k]), t, t1);
        } else {
            /* a key of a later producer: kept by name, the record loads and is refused as unsupported */
            char key[40];
            ks_copy_text(key, sizeof(key), ln.key, ln.key_end);
            if (!strstr(out->unknown_keys, key)) {
                const size_t used = strlen(out->unknown_keys);
                if (used + strlen(key) + 2u < sizeof(out->unknown_keys))
                    (void)snprintf(out->unknown_keys + used, sizeof(out->unknown_keys) - used, "%s%s", used ? "," : "", key);
            }
        }
#undef KS_ONCE
#undef KS_FAIL
    }
    const char *missing = !have[H_EVAL] ? "EVALUATOR" : !have[H_SPIN] ? "SPIN_FORM" : !have[H_EXX] ? "EXACT_EXCHANGE"
                        : !have[H_EXCH] ? "EXCHANGE_IN_TWO_ELECTRON" : out->n_components < 1 ? "COMPONENT" : NULL;
    if (missing) {
        aim_error_detail_set("xc functional definition: the record has no %s", missing);
        memset(out, 0, sizeof(*out));
        return AIM_ERR_PARSE;
    }
    return AIM_OK;
}

AIM_INTERNAL char *aim_ks_definition_format(const aim_ks_xc_definition *def)
{
    if (!def) return NULL;
    const size_t cap = 1024u + (size_t)AIM_KS_MAX_COMPONENTS * 128u;
    char *s = (char *)malloc(cap);
    if (!s) return NULL;
    size_t n = 0;
#define KS_PUT(...) do { if (n < cap) { const int w = snprintf(s + n, cap - n, __VA_ARGS__); if (w > 0) n += (size_t)w; } } while (0)
    KS_PUT(" VERSION %d\n", (int)def->version);
    if (def->version == 1) {
        if (def->name[0]) KS_PUT(" NAME %s\n", def->name);
        KS_PUT(" EVALUATOR %s\n", def->evaluator);
        KS_PUT(" SPIN_FORM %s\n", def->noncollinear ? "noncollinear" : "collinear");
        KS_PUT(" EXACT_EXCHANGE %.17e %.17e %.17e\n", def->exact_exchange[0], def->exact_exchange[1], def->exact_exchange[2]);
        KS_PUT(" EXCHANGE_IN_TWO_ELECTRON %d\n", (int)def->exchange_in_two_electron);
        if (def->quadrature[0]) KS_PUT(" QUADRATURE %s\n", def->quadrature);
        for (int32_t k = 0; k < def->n_components && k < AIM_KS_MAX_COMPONENTS; ++k)
            KS_PUT(" COMPONENT %d %.17e %s\n", (int)def->component_number[k], def->component_coefficient[k],
                   def->component_name[k][0] ? def->component_name[k] : "UNNAMED");
    }
#undef KS_PUT
    if (n >= cap) { free(s); return NULL; }
    return s;
}

/* ------------------------------------------------------ spin densities at a point */

/* The weights of orbital i in the alpha and beta spin densities: both halves of a doubly occupied orbital with no spin
 * label, all of a labelled one in its spin */
static void ks_spin_weights(const aim_wfn *wfn, int32_t i, double *wa, double *wb)
{
    const double occ = wfn->no_occ[i];
    const int spin = wfn->no_spin ? wfn->no_spin[i] : AIM_SPIN_ANY;
    if (spin == AIM_SPIN_ALPHA) { *wa = occ; *wb = 0.0; }
    else if (spin == AIM_SPIN_BETA) { *wa = 0.0; *wb = occ; }
    else { *wa = 0.5 * occ; *wb = 0.5 * occ; }
}

AIM_INTERNAL int32_t aim_ks_spin_density_point(const aim_wfn *wfn, const double xyz[3], double rho[2], double sigma[3])
{
    if (!wfn || !xyz || !rho || !sigma || wfn->nao <= 0 || !wfn->no_C || !wfn->no_occ) return AIM_ERR_ARG;
    const int32_t nao = wfn->nao;
    int32_t n_act = 0;
    for (int32_t i = wfn->n_no; i > 0; --i) {
        if (wfn->no_occ[i - 1] != 0.0) { n_act = i; break; }
    }
    rho[0] = rho[1] = 0.0;
    double ga[3] = {0.0, 0.0, 0.0}, gb[3] = {0.0, 0.0, 0.0};
    if (n_act > 0) {
        double ao_stack[4 * 256];
        double *ao_heap = NULL, *ao = ao_stack;
        if ((size_t)nao > 256u) {
            ao_heap = (double *)malloc(4u * (size_t)nao * sizeof(double));
            if (!ao_heap) return AIM_ERR_NOMEM;
            ao = ao_heap;
        }
        const int32_t rc = aim_eval_ao_jet(wfn, xyz, 1, ao);
        if (rc != AIM_OK) { free(ao_heap); return rc; }
        enum { KS_BATCH = 32 };
        double jet[4 * KS_BATCH], jet_im[4 * KS_BATCH];
        for (int32_t first = 0; first < n_act; first += KS_BATCH) {
            int32_t count = n_act - first;
            if (count > KS_BATCH) count = KS_BATCH;
            aim_density_contract_mo_batch(count, nao, 4, wfn->no_C + (size_t)first * (size_t)nao, ao, jet);
            if (wfn->mo_C_im)
                aim_density_contract_mo_batch(count, nao, 4, wfn->mo_C_im + (size_t)first * (size_t)nao, ao, jet_im);
            for (int32_t i = 0; i < count; ++i) {
                double wa, wb;
                ks_spin_weights(wfn, first + i, &wa, &wb);
                if (wa == 0.0 && wb == 0.0) continue;
                const double *j = jet + 4 * i;
                double dens = j[0] * j[0], gx = j[0] * j[1], gy = j[0] * j[2], gz = j[0] * j[3];
                if (wfn->mo_C_im) {
                    const double *m = jet_im + 4 * i;
                    dens += m[0] * m[0];
                    gx += m[0] * m[1]; gy += m[0] * m[2]; gz += m[0] * m[3];
                }
                rho[0] += wa * dens; rho[1] += wb * dens;
                ga[0] += 2.0 * wa * gx; ga[1] += 2.0 * wa * gy; ga[2] += 2.0 * wa * gz;
                gb[0] += 2.0 * wb * gx; gb[1] += 2.0 * wb * gy; gb[2] += 2.0 * wb * gz;
            }
        }
        free(ao_heap);
    }
    sigma[0] = ga[0] * ga[0] + ga[1] * ga[1] + ga[2] * ga[2];
    sigma[1] = ga[0] * gb[0] + ga[1] * gb[1] + ga[2] * gb[2];
    sigma[2] = gb[0] * gb[0] + gb[1] * gb[1] + gb[2] * gb[2];
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_ks_energy_density_point(const aim_wfn *wfn, const double xyz[3], double *e_out)
{
    if (!wfn || !xyz || !e_out) return AIM_ERR_ARG;
    if (!wfn->ks_defined) return AIM_ERR_UNSUPPORTED;
    double rho[2], sigma[3];
    int32_t rc = aim_ks_spin_density_point(wfn, xyz, rho, sigma);
    if (rc != AIM_OK) return rc;
    /* roundoff can leave a spin density a few ulp below zero far from every nucleus */
    if (rho[0] < 0.0) rho[0] = 0.0;
    if (rho[1] < 0.0) rho[1] = 0.0;
    return aim_ks_definition_energy_density(&wfn->ks_def, rho, sigma, e_out);
}

int32_t aim_wfn_ks_energy_density(const aim_wfn *wfn, const double xyz[3], double *e_out)
{
    return aim_ks_energy_density_point(wfn, xyz, e_out);
}

/* ------------------------------------------------------------- the model handle */

int32_t aim_wfn_ks_definition(const aim_wfn *wfn, aim_ks_xc_definition *out)
{
    if (!wfn || !out) return AIM_ERR_ARG;
    if (!wfn->ks_defined) return AIM_ERR_UNSUPPORTED;
    *out = wfn->ks_def;
    return AIM_OK;
}

int32_t aim_wfn_set_ks_definition(aim_wfn *wfn, const aim_ks_xc_definition *def)
{
    if (!wfn || !def) return AIM_ERR_ARG;
    char why[96];
    if (aim_ks_definition_support(def, why, sizeof(why)) != AIM_OK) {
        aim_error_detail_set("Kohn-Sham definition refused: %s", why);
        return AIM_ERR_UNSUPPORTED;
    }
    if (wfn->wfx_is_spinor || wfn->n_edf > 0 || wfn->has_spin_1rdm || wfn->gasscf_state ||
        wfn->nao <= 0 || wfn->n_no <= 0 || !wfn->no_C || !wfn->no_occ) {
        aim_error_detail_set("Kohn-Sham definition refused: not a one-component determinant of occupied orbitals");
        return AIM_ERR_UNSUPPORTED;
    }
    /* the loader marked the pair density unavailable because the host said so; the definition replaces that with the
     * model, and the determinant exchange is rebuilt from the orbitals */
    wfn->no_exchange = 0;
    wfn->pair_unavailable = 0;
    wfn->pair_unavailable_reason[0] = '\0';
    wfn->ks_defined = 0;
    int32_t rc = aim_wfn_set_rhf_exchange_cumulant(wfn);
    if (rc != AIM_OK) {
        aim_wfn_mark_pair_unavailable_reason(wfn, "ks_determinant_exchange_unavailable");
        aim_error_detail_set("Kohn-Sham definition refused: the orbitals do not form a determinant with known spins");
        return AIM_ERR_UNSUPPORTED;
    }
    const double alpha = def->exact_exchange[0];
    if (alpha == 0.0) {
        rc = aim_wfn_set_cumulant_modes(wfn, 0, NULL, NULL); /* a pure functional: no exact exchange, no modes */
        if (rc != AIM_OK) return rc;
    } else {
        for (int32_t m = 0; m < wfn->n_xc_modes; ++m) wfn->xc_lambdas[m] *= alpha;
    }
    wfn->xc_tier = AIM_XC_KS_DFT;
    wfn->xc_trunc_residual = 0.0;
    wfn->ks_def = *def;
    wfn->ks_defined = 1;
    return AIM_OK;
}

/* ------------------------------------------------- the molecular quadrature of E_xc
 *
 * E_xc^sl is the integral of the semilocal energy density over all space. Its rule is the one that the other molecular
 * integrals take (CONVENTIONS.md Principle 7): the central adaptive Becke multicentre builder of src/aim_quad.c, whose
 * radial rule is built on the density along the axes of the centres and whose angular rule climbs the Lebedev ladder
 * until the density moments settle. It is built at the tolerance of the context and again at a hundredth of it, and the
 * difference of the two integrals is the quadrature error that the audit reports; nothing here fixes a grid. */

static double ks_density_callback(const void *user, const double x[3], double *scratch)
{
    double rho = 0.0;
    aim_eval_density_point_buf((const aim_wfn *)user, x, 0, scratch, &rho, NULL, NULL, NULL, NULL, NULL);
    return rho;
}

typedef struct ks_grid_job {
    const aim_wfn *wfn;
    int32_t n_r;
    const double *rad_r;            /* [n_r] radii, bohr */
    const double *rad_w;            /* [n_r] radial weights including r^2 dr */
    int32_t n_ang;
    const double *ang_d3;           /* [3 n_ang] unit vectors */
    const double *ang_w;            /* [n_ang], sum 4 pi */
    double *partial;                /* [n_atoms * n_r] */
    unsigned char *failed;          /* [n_atoms * n_r] */
} ks_grid_job;

static void ks_grid_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    const ks_grid_job *job = (const ks_grid_job *)arg;
    const aim_wfn *wfn = job->wfn;
    for (aim_int item = begin; item < end; ++item) {
        const int32_t a = (int32_t)(item / job->n_r), ir = (int32_t)(item % job->n_r);
        const double r = job->rad_r[ir];
        double acc = 0.0;
        for (int32_t k = 0; k < job->n_ang; ++k) {
            const double x[3] = {wfn->atom_xyz[3 * a] + r * job->ang_d3[3 * k],
                                 wfn->atom_xyz[3 * a + 1] + r * job->ang_d3[3 * k + 1],
                                 wfn->atom_xyz[3 * a + 2] + r * job->ang_d3[3 * k + 2]};
            const double pw = aim_quad_becke_weight(wfn->n_atoms, wfn->atom_xyz, a, x);
            if (!isfinite(pw)) { job->failed[item] = 1; break; }
            if (pw <= 0.0) continue;
            double e = 0.0;
            if (aim_ks_energy_density_point(wfn, x, &e) != AIM_OK || !isfinite(e)) { job->failed[item] = 1; break; }
            acc += job->ang_w[k] * pw * e;
        }
        job->partial[item] = job->rad_w[ir] * acc;
    }
}

/* E_xc^sl on the rule that the central builder gives at tolerance tol */
static int32_t ks_grid_energy(aim_ctx *ctx, const aim_wfn *wfn, double tol, double *e_out)
{
    const int32_t nat = wfn->n_atoms;
    if (nat < 1 || !wfn->atom_xyz) return AIM_ERR_ARG;
    aim_basin_field bf;
    memset(&bf, 0, sizeof(bf));
    bf.user = wfn;
    bf.n_scratch = (aim_int)AIM_AO_JET_NCOMP(2) * (aim_int)(wfn->nao > 0 ? wfn->nao : 1);
    bf.density = ks_density_callback;
    int32_t n_r = 0, n_ang = 0;
    double *rad_r = NULL, *rad_w = NULL, *ang_d3 = NULL, *ang_w = NULL;
    int32_t rc = aim_quad_build_multicenter_grid_tol(ctx, tol, AIM_QUAD_RAD_BECKE, 0.85, 80.0, &bf, nat, wfn->atom_xyz, NULL,
                                                     50, &n_r, &rad_r, &rad_w, &n_ang, &ang_d3, &ang_w);
    if (rc != AIM_OK) return rc;
    const size_t rows = (size_t)nat * (size_t)n_r;
    double *partial = (double *)calloc(rows, sizeof(double));
    unsigned char *failed = (unsigned char *)calloc(rows, 1u);
    if (!partial || !failed) rc = AIM_ERR_NOMEM;
    if (rc == AIM_OK) {
        const ks_grid_job job = {wfn, n_r, rad_r, rad_w, n_ang, ang_d3, ang_w, partial, failed};
        aim_parallel_for(ctx, (aim_int)rows, ks_grid_worker, (void *)&job);
        double e = 0.0;
        for (size_t i = 0; i < rows; ++i) {
            if (failed[i]) { rc = AIM_ERR_RANGE; break; }
            e += partial[i]; /* the rows in their fixed order: the sum does not depend on the number of threads */
        }
        if (rc == AIM_OK) *e_out = e;
    }
    free(rad_r); free(rad_w); free(ang_d3); free(ang_w); free(partial); free(failed);
    return rc;
}

int32_t aim_ks_basin_xc_energies(aim_ctx *ctx, const aim_wfn *wfn, int32_t n_atoms, double *exc_out, double *sum_out)
{
    if (!ctx || !wfn || !exc_out || n_atoms < 1 || n_atoms != wfn->n_atoms) return AIM_ERR_ARG;
    if (!wfn->ks_defined) return AIM_ERR_UNSUPPORTED;
    aim_atom_result *rows = (aim_atom_result *)calloc((size_t)n_atoms, sizeof(aim_atom_result));
    if (!rows) return AIM_ERR_NOMEM;
    aim_wfn view = *wfn; /* the same orbitals; only the integrand of the energy channel differs, and nothing in it is freed */
    view.ks_xc_only = 1;
    const int32_t rc = aim_integrate_basins(ctx, &view, 1, rows, NULL, NULL);
    if (rc == AIM_OK || rc == AIM_ERR_CONVERGE) {
        double sum = 0.0;
        for (int32_t a = 0; a < n_atoms; ++a) {
            exc_out[a] = rows[a].V_BIE;
            sum += rows[a].V_BIE;
        }
        if (sum_out) *sum_out = sum;
    }
    free(rows);
    return rc;
}

double aim_ks_xc_limit(double quadrature_error)
{
    const double own = isfinite(quadrature_error) ? 10.0 * fabs(quadrature_error) : 0.0;
    return own > AIM_KS_XC_LIMIT_FLOOR ? own : AIM_KS_XC_LIMIT_FLOOR;
}

int32_t aim_ks_molecular_xc_energy(aim_ctx *ctx, const aim_wfn *wfn, double *exc_out, double *error_out)
{
    if (!wfn || !exc_out) return AIM_ERR_ARG;
    if (!wfn->ks_defined) return AIM_ERR_UNSUPPORTED;
    double coarse = NAN, fine = NAN;
    const double tol = aim_quad_ctx_tol(ctx);
    int32_t rc = ks_grid_energy(ctx, wfn, tol, &coarse);
    if (rc == AIM_OK) rc = ks_grid_energy(ctx, wfn, fmax(0.01 * tol, 1e-13), &fine);
    if (rc != AIM_OK) return rc;
    *exc_out = fine;
    if (error_out) *error_out = fabs(fine - coarse);
    return AIM_OK;
}
