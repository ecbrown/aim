/*
 * aim_fci_4c_density.c - the four-component density of the electron of an in-process relativistic NEO-FCI state
 *
 * The Dirac-Coulomb-Gaunt route of aim_run_fci solves the electron and the quantum nuclei as positive-energy Dirac particles in
 * the restricted-kinetic-balance span of their Gaussian bases. The electron one-matrix of its state, g_ij = <a_j^+ a_i>
 * over the positive-energy spinors u_i (each a four-component function of Cartesian Gaussian primitives, the small component made
 * of the shifted primitives), is turned here into the four-component density of the file route: the natural spinors of g are written
 * as the text of an extended WFX state, the tags and the values and nothing else, and that text is read by the loader of the files
 * (aim_wfx_4c_load_buffer_frame). The density of an in-process state is therefore the density that its file would load as, with the
 * same evaluator, the same small-component density and the same Dirac kinetic energy density; no second implementation of the
 * evaluator exists, and the in-process and the file routes can differ only in the text, which round-trips every double.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim_wfx_internal.h"

#include <stdarg.h>
#include <stdio.h>

typedef struct fci4c_text {
    char *p;
    size_t n, cap;
    int failed;
} fci4c_text;

static void fci4c_put(fci4c_text *t, const char *fmt, ...)
{
    if (t->failed) return;
    for (;;) {
        va_list ap;
        va_start(ap, fmt);
        const int w = vsnprintf(t->p ? t->p + t->n : NULL, t->p ? t->cap - t->n : 0u, fmt, ap);
        va_end(ap);
        if (w < 0) { t->failed = 1; return; }
        if (t->p && (size_t)w < t->cap - t->n) { t->n += (size_t)w; return; }
        const size_t need = t->n + (size_t)w + 1u;
        size_t cap = t->cap ? t->cap : 4096u;
        while (cap < need) {
            if (cap > SIZE_MAX / 2u) { t->failed = 1; return; }
            cap *= 2u;
        }
        char *q = (char *)realloc(t->p, cap);
        if (!q) { t->failed = 1; return; }
        t->p = q;
        t->cap = cap;
    }
}

/* the values of a block, ncol to a line */
static void fci4c_reals(fci4c_text *t, const double *v, size_t n, size_t ncol)
{
    for (size_t i = 0; i < n; ++i) fci4c_put(t, "%s%.16e", (i % ncol == 0) ? (i ? "\n " : " ") : " ", v[i]);
    fci4c_put(t, "\n");
}

static void fci4c_ints(fci4c_text *t, const int32_t *v, size_t n, size_t ncol)
{
    for (size_t i = 0; i < n; ++i) fci4c_put(t, "%s%d", (i % ncol == 0) ? (i ? "\n " : " ") : " ", (int)v[i]);
    fci4c_put(t, "\n");
}

/* the atom (1-based) a primitive sits on, 0 when none: a primitive of the electron span is centred on a nucleus */
static int32_t fci4c_atom_of(const aim_fci_4c_density_input *in, const double center[3])
{
    for (int32_t a = 0; a < in->n_atoms; ++a) {
        if (memcmp(in->atom_xyz + 3 * (size_t)a, center, 3 * sizeof(double)) == 0) return a + 1;
    }
    return 0;
}

/* one component block of the primitive list: centres, types, exponents and the three angular exponents */
static void fci4c_primitive_blocks(fci4c_text *t, const aim_fci_4c_density_input *in, const int32_t *which, int32_t n,
                                   const char *centers, const char *types, const char *exps, const char *lxyz)
{
    int32_t *ctr = (int32_t *)malloc((size_t)n * sizeof(int32_t));
    int32_t *typ = (int32_t *)malloc((size_t)n * sizeof(int32_t));
    int32_t *lx = (int32_t *)malloc(3u * (size_t)n * sizeof(int32_t));
    double *ex = (double *)malloc((size_t)n * sizeof(double));
    if (!ctr || !typ || !lx || !ex) {
        t->failed = 1;
        free(ctr); free(typ); free(lx); free(ex);
        return;
    }
    for (int32_t k = 0; k < n; ++k) {
        const aim_prim_term *term = &in->terms[which[k]];
        ctr[k] = fci4c_atom_of(in, term->center);
        const int32_t kt = aim_lxyz_to_keith_type(term->exp_xyz[0], term->exp_xyz[1], term->exp_xyz[2]);
        typ[k] = kt > 0 ? kt : 1; /* the three angular exponents below are what the loader uses */
        lx[3 * k + 0] = term->exp_xyz[0];
        lx[3 * k + 1] = term->exp_xyz[1];
        lx[3 * k + 2] = term->exp_xyz[2];
        ex[k] = term->alpha;
    }
    fci4c_put(t, "<%s>\n", centers);   fci4c_ints(t, ctr, (size_t)n, 10);       fci4c_put(t, "</%s>\n", centers);
    fci4c_put(t, "<%s>\n", types);     fci4c_ints(t, typ, (size_t)n, 10);       fci4c_put(t, "</%s>\n", types);
    fci4c_put(t, "<%s>\n", exps);      fci4c_reals(t, ex, (size_t)n, 4);        fci4c_put(t, "</%s>\n", exps);
    fci4c_put(t, "<%s>\n", lxyz);      fci4c_ints(t, lx, 3u * (size_t)n, 9);    fci4c_put(t, "</%s>\n", lxyz);
    free(ctr); free(typ); free(lx); free(ex);
}

AIM_INTERNAL int32_t aim_fci_natural_spinors_build(int32_t n_raw, int32_t n_spinors, const double *re, const double *im,
                                                   const double *g_re, const double *g_im, double particle_count,
                                                   aim_fci_natural_spinors *out)
{
    if (!out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    if (n_raw < 1 || n_spinors < 1 || !re || !im || !g_re || !g_im || !(particle_count >= 1.0) || !isfinite(particle_count))
        return AIM_ERR_ARG;
    const size_t m = (size_t)n_spinors, mm = m * m, nraw = (size_t)n_raw;
    if (nraw > SIZE_MAX / 4u / m / sizeof(double)) return AIM_ERR_RANGE;
    int32_t rc = AIM_ERR_NOMEM;
    double *gr = (double *)malloc(mm * sizeof(double)), *gi = (double *)malloc(mm * sizeof(double));
    double *vr = (double *)malloc(mm * sizeof(double)), *vi = (double *)malloc(mm * sizeof(double));
    double *ev = (double *)malloc(m * sizeof(double));
    size_t *cols = (size_t *)malloc(m * sizeof(size_t));
    if (!gr || !gi || !vr || !vi || !ev || !cols) goto done;
    /* g is Hermitian by construction; a rounding-level asymmetry is removed before the eigensolver */
    for (size_t i = 0; i < m; ++i) {
        for (size_t j = 0; j < m; ++j) {
            gr[i * m + j] = 0.5 * (g_re[i * m + j] + g_re[j * m + i]);
            gi[i * m + j] = 0.5 * (g_im[i * m + j] - g_im[j * m + i]);
        }
    }
    rc = aim_hermitian_eig(n_spinors, gr, gi, ev, vr, vi);
    if (rc != AIM_OK) goto done;
    /* the natural spinors, the largest occupation first: chi_a = sum_j V[j][a] u_j, g = V diag(n) V^+, so that rho = sum_a n_a |chi_a|^2
     * is the J^0 of the state; an occupation below -1e-10 is not a density matrix */
    size_t nn = 0;
    double trace = 0.0;
    for (size_t a = m; a-- > 0;) {
        if (ev[a] < -1e-10) { rc = AIM_ERR_PRECISION; goto done; }
        if (ev[a] <= 0.0) continue;
        cols[nn++] = a;
        trace += ev[a];
    }
    if (nn < 1u || fabs(trace - particle_count) > 1e-8 * fmax(1.0, particle_count)) { rc = AIM_ERR_PRECISION; goto done; }
    if (nn > SIZE_MAX / 4u / nraw / sizeof(double)) { rc = AIM_ERR_RANGE; goto done; }
    out->n_raw = n_raw;
    out->n_spinors = n_spinors;
    out->n_nat = (int32_t)nn;
    out->occ = (double *)malloc(nn * sizeof(double));
    out->v_re = (double *)malloc(m * nn * sizeof(double));
    out->v_im = (double *)malloc(m * nn * sizeof(double));
    out->re = (double *)calloc(nraw * 4u * nn, sizeof(double));
    out->im = (double *)calloc(nraw * 4u * nn, sizeof(double));
    rc = AIM_ERR_NOMEM;
    if (!out->occ || !out->v_re || !out->v_im || !out->re || !out->im) goto done;
    for (size_t k = 0; k < nn; ++k) {
        out->occ[k] = ev[cols[k]];
        for (size_t j = 0; j < m; ++j) {
            out->v_re[j * nn + k] = vr[j * m + cols[k]];
            out->v_im[j * nn + k] = vi[j * m + cols[k]];
        }
    }
    for (size_t mu = 0; mu < nraw; ++mu) {
        for (size_t comp = 0; comp < 4u; ++comp) {
            const double *br = re + (mu * 4u + comp) * m, *bi = im + (mu * 4u + comp) * m;
            for (size_t k = 0; k < nn; ++k) {
                double sr = 0.0, si = 0.0;
                for (size_t j = 0; j < m; ++j) {
                    const double wr = out->v_re[j * nn + k], wi = out->v_im[j * nn + k];
                    sr += br[j] * wr - bi[j] * wi;
                    si += br[j] * wi + bi[j] * wr;
                }
                out->re[(mu * 4u + comp) * nn + k] = sr;
                out->im[(mu * 4u + comp) * nn + k] = si;
            }
        }
    }
    rc = AIM_OK;
done:
    free(gr); free(gi); free(vr); free(vi); free(ev); free(cols);
    if (rc != AIM_OK) aim_fci_natural_spinors_free(out);
    return rc;
}

AIM_INTERNAL void aim_fci_natural_spinors_free(aim_fci_natural_spinors *n)
{
    if (!n) return;
    free(n->occ); free(n->v_re); free(n->v_im); free(n->re); free(n->im);
    memset(n, 0, sizeof(*n));
}

AIM_INTERNAL aim_wfx_4c_density *aim_fci_4c_density_create(const aim_fci_4c_density_input *in, int32_t *status_out)
{
    int32_t rc = AIM_ERR_ARG;
    aim_wfx_4c_density *density = NULL;
    int32_t *used_l = NULL, *used_s = NULL, *list_l = NULL, *list_s = NULL;
    fci4c_text text = {NULL, 0, 0, 0};
    if (status_out) *status_out = AIM_ERR_ARG;
    if (!in || in->n_atoms < 1 || !in->atomic_Z || !in->atom_xyz || in->n_raw < 1 || !in->terms || !in->nat || !in->nat->occ ||
        in->nat->n_raw != in->n_raw || in->nat->n_nat < 1 || !in->nat->re || !in->nat->im || !(in->c_light > 0.0) ||
        !isfinite(in->c_light) || !(in->mass_me > 0.0) || !isfinite(in->mass_me) || !(in->particle_count >= 1.0) ||
        fabs(in->particle_count - floor(in->particle_count + 0.5)) > 1e-12 || !in->hamiltonian || !in->hamiltonian[0] ||
        strncmp(in->hamiltonian, "4C", 2) != 0 || strpbrk(in->hamiltonian, " \t\r\n<>")) {
        return NULL;
    }
    const aim_fci_natural_spinors *nat = in->nat;
    const size_t nraw = (size_t)in->n_raw, nn = (size_t)nat->n_nat;
    for (int32_t k = 0; k < in->n_raw; ++k) {
        if (!fci4c_atom_of(in, in->terms[k].center)) { rc = AIM_ERR_ARG; goto done; }
    }
    used_l = (int32_t *)calloc(nraw, sizeof(int32_t));
    used_s = (int32_t *)calloc(nraw, sizeof(int32_t));
    rc = AIM_ERR_NOMEM;
    if (!used_l || !used_s) goto done;
    for (size_t k = 0; k < nn; ++k)
        for (size_t mu = 0; mu < nraw; ++mu)
            for (size_t comp = 0; comp < 4u; ++comp) {
                const size_t ix = (mu * 4u + comp) * nn + k;
                if (nat->re[ix] != 0.0 || nat->im[ix] != 0.0) {
                    if (comp < 2u) used_l[mu] = 1; else used_s[mu] = 1;
                }
            }
    /* the large and the small primitive lists: the primitives that carry a nonzero coefficient of that component */
    int32_t n_l = 0, n_s = 0;
    for (size_t mu = 0; mu < nraw; ++mu) { n_l += used_l[mu] != 0; n_s += used_s[mu] != 0; }
    if (n_s == 0) { rc = AIM_ERR_UNSUPPORTED; goto done; } /* no small component: the large component is the whole density */
    if (n_l == 0) { rc = AIM_ERR_ARG; goto done; }
    list_l = (int32_t *)malloc((size_t)n_l * sizeof(int32_t));
    list_s = (int32_t *)malloc((size_t)n_s * sizeof(int32_t));
    if (!list_l || !list_s) { rc = AIM_ERR_NOMEM; goto done; }
    for (size_t mu = 0, il = 0, is = 0; mu < nraw; ++mu) {
        if (used_l[mu]) list_l[il++] = (int32_t)mu;
        if (used_s[mu]) list_s[is++] = (int32_t)mu;
    }

    fci4c_put(&text, "<Title>\n AIM in-process relativistic NEO-FCI: natural spinors of a one-matrix\n</Title>\n");
    fci4c_put(&text, "<Keywords>\n GTO\n</Keywords>\n");
    fci4c_put(&text, "<Number of Nuclei>\n %d\n</Number of Nuclei>\n", (int)in->n_atoms);
    fci4c_put(&text, "<Number of Primitives>\n %d\n</Number of Primitives>\n", (int)n_l);
    fci4c_put(&text, "<Number of Perturbations>\n 0\n</Number of Perturbations>\n");
    fci4c_put(&text, "<Number of Electrons>\n %d\n</Number of Electrons>\n", (int)floor(in->particle_count + 0.5));
    fci4c_put(&text, "<Nuclear Charges>\n");
    fci4c_reals(&text, in->atomic_Z, (size_t)in->n_atoms, 4);
    fci4c_put(&text, "</Nuclear Charges>\n<Nuclear Cartesian Coordinates>\n");
    for (int32_t a = 0; a < in->n_atoms; ++a)
        fci4c_put(&text, " %.16e %.16e %.16e\n", in->atom_xyz[3 * a], in->atom_xyz[3 * a + 1], in->atom_xyz[3 * a + 2]);
    fci4c_put(&text, "</Nuclear Cartesian Coordinates>\n");
    fci4c_primitive_blocks(&text, in, list_l, n_l, "Primitive Centers", "Primitive Types", "Primitive Exponents",
                           "Primitive Exponents Lx Ly Lz");
    fci4c_put(&text, "<Relativistic 4c and X2C Spinor Blocks>\n</Relativistic 4c and X2C Spinor Blocks>\n");
    fci4c_put(&text, "<Relativistic Hamiltonian>\n %s %.17g\n</Relativistic Hamiltonian>\n", in->hamiltonian, in->c_light);
    fci4c_put(&text, "<Small Component Primitive Count>\n %d\n</Small Component Primitive Count>\n", (int)n_s);
    fci4c_primitive_blocks(&text, in, list_s, n_s, "Small Component Primitive Centers", "Small Component Primitive Types",
                           "Small Component Primitive Exponents", "Small Component Primitive Exponents Lx Ly Lz");
    fci4c_put(&text, "<Kramers Spinor Count>\n %d\n</Kramers Spinor Count>\n<Quaternion Kramers Spinor Basis>\n", (int)nn);
    for (size_t k = 0; k < nn; ++k) {
        fci4c_put(&text, "<Spinor Number>\n %d\n</Spinor Number>\n %d 1 %.16e %.16e 0\n", (int)k + 1, (int)k + 1, 0.0, nat->occ[k]);
        for (int part = 0; part < 2; ++part) {
            const int32_t *list = part ? list_s : list_l;
            const int32_t n_list = part ? n_s : n_l;
            fci4c_put(&text, part ? "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n" : "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n");
            for (int32_t q = 0; q < n_list; ++q) {
                const size_t base = ((size_t)list[q] * 4u + (part ? 2u : 0u)) * nn + k;
                fci4c_put(&text, " %.16e %.16e %.16e %.16e\n", nat->re[base], nat->im[base], nat->re[base + nn], nat->im[base + nn]);
            }
            fci4c_put(&text, part ? "</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n" : "</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n");
        }
    }
    fci4c_put(&text, "</Quaternion Kramers Spinor Basis>\n");
    /* the one-matrix in its natural spinors: diagonal, the occupations n_a (their sum is the particle number) */
    fci4c_put(&text, "<Kramers State Specific Spinor 1-RDMs>\n<KRDM Block>\n 1 CI_UNRELAXED %d\n<Real Part>\n", (int)nn);
    for (size_t k = 0; k < nn; ++k) {
        for (size_t l = 0; l < nn; ++l) fci4c_put(&text, "%s%.16e", l ? " " : " ", k == l ? nat->occ[k] : 0.0);
        fci4c_put(&text, "\n");
    }
    fci4c_put(&text, "</Real Part>\n<Imag Part>\n");
    for (size_t k = 0; k < nn; ++k) {
        for (size_t l = 0; l < nn; ++l) fci4c_put(&text, "%s%.16e", l ? " " : " ", 0.0);
        fci4c_put(&text, "\n");
    }
    fci4c_put(&text, "</Imag Part>\n</KRDM Block>\n</Kramers State Specific Spinor 1-RDMs>\n");
    if (text.failed || !text.p) { rc = AIM_ERR_NOMEM; goto done; }

    int32_t load_rc = AIM_OK;
    density = aim_wfx_4c_load_buffer_frame(text.p, text.n, 0, 0, NULL, NULL, &load_rc);
    rc = density ? AIM_OK : (load_rc != AIM_OK ? load_rc : AIM_ERR_PARSE);
    if (density) density->mass_me = in->mass_me;
done:
    free(text.p);
    free(used_l); free(used_s); free(list_l); free(list_s);
    if (status_out) *status_out = rc;
    return rc == AIM_OK ? density : NULL;
}
