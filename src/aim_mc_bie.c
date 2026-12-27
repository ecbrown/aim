/*
 * aim_mc_bie.c — canonical basin interaction energies of the multicomponent selector fields (Gamma_MC, Gamma_MC^rel)
 *
 * The basins are the zero-flux basins of the field a multicomponent state partitions (aim_mc_state_info.field_label). The row of
 * a basin is the gradient-form kinetic energy of every species plus the field energy of the slice located in the basin,
 *
 *     u = (1/8 pi) [ |E_tot|^2 - sum_c |E_c|^2 ]                                   the fields of the species and of the classical charges c
 *       + (1/8 pi) sum_s q_s^2 sum_nu lambda_nu^s |E[g_nu^s]|^2                    the hole modes of each species' pair density (N_s = 1 cancels self-Hartree)
 *       + (1/4 pi) sum_{s<t} q_s q_t sum_m E[X_m] . E[Y_m]                          the cumulant of the pair tensor of two species,
 *
 * each term a three-dimensional density of the slice (axiom K2), evaluated at a point from Boys-Hermite tables that this file
 * builds for every species space. The adaptive ray integrator of the canonical routes integrates the density of every channel over
 * each basin with its compactified exterior to infinity: the field-energy density decays as r^-4, so the exterior of a sphere carries
 * sum_{i<j} q_i q_j / R and a density-bounded cloud cannot close. The sum over the basins is the energy of the state for every
 * partition of space; independent analytic references (aim_ints contractions of the state's own tensors, aim_mc_bie_ref below) are
 * evaluated beside it, and the residuals are raw: nothing is rescaled.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim_wfx_internal.h"
#include "aim_4c_internal.h"

#include <float.h>
#include <stdarg.h>
#if defined(_MSC_VER) && !defined(__clang__)
#  include <intrin.h>
#else
#  include <stdatomic.h>
#endif

/* a flag that any worker may set while the others read it (the tree's pattern, aim_basin_flow.c) */
#if defined(_MSC_VER) && !defined(__clang__)
typedef volatile long bie_flag;
static void bie_flag_set(bie_flag *f) { (void)_InterlockedExchange(f, 1L); }
static int bie_flag_get(bie_flag *f) { return _InterlockedCompareExchange(f, 0L, 0L) != 0L; }
#else
typedef atomic_int bie_flag;
static void bie_flag_set(bie_flag *f) { atomic_store_explicit(f, 1, memory_order_relaxed); }
static int bie_flag_get(bie_flag *f) { return atomic_load_explicit(f, memory_order_relaxed) != 0; }
#endif

#define BIE_PARTITION "punctured_maxwell_mc_field"
#define BIE_DEFAULT_MAX_RAYS 400000
#define BIE_FOUR_PI 12.566370614359172953850573533118
#define BIE_EIGHT_PI 25.132741228718345907701147066236

/* A private diagnostic, silent unless AIM_MC_BIE_PROFILE=1: the stages of a run with their wall times (stderr) */
static int bie_profile_on(void)
{
    const char *v = getenv("AIM_MC_BIE_PROFILE");
    return v && (strcmp(v, "1") == 0 || strcmp(v, "2") == 0);
}

static void bie_profile(int on, int64_t t0_ns, const char *stage, int32_t a, int64_t detail)
{
    if (!on) return;
    const int64_t now = aim_sym_now_ns();
    fprintf(stderr, "aim-mc-bie-profile stage=%s basin=%d detail=%lld elapsed_s=%.3f\n", stage, (int)a, (long long)detail,
            t0_ns > 0 && now >= t0_ns ? (double)(now - t0_ns) * 1e-9 : 0.0);
}

/* ------------------------------------------------------------------------------------------------------------------ *
 * Refusals
 * ------------------------------------------------------------------------------------------------------------------ */

static int32_t bie_refuse(aim_mc_bie_report *r, const char *code, const char *fmt, ...)
{
    r->status = AIM_ERR_UNSUPPORTED;
    snprintf(r->refusal_code, sizeof(r->refusal_code), "%s", code);
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(r->refusal_reason, sizeof(r->refusal_reason), fmt, ap);
    va_end(ap);
    aim_error_detail_set("%s: %s", r->refusal_code, r->refusal_reason);
    return AIM_ERR_UNSUPPORTED;
}

/* ------------------------------------------------------------------------------------------------------------------ *
 * Boys-Hermite tables
 *
 * One table per species space: the modes are density functions of that space, written as symmetric AO matrices M (the density at
 * a point is sum_{mu nu} M_{mu nu} chi_mu chi_nu). The table gives the field E^+ = -grad int rho(r') / |r - r'| of every mode as
 * a unit positive source at a point (aim_hermite_table_potentials).
 * ------------------------------------------------------------------------------------------------------------------ */

typedef struct bie_hset {
    int32_t          n_modes;
    int32_t          n_hcenters;
    aim_hermite_ctr *hcenters;
    double          *herm_coeffs;
} bie_hset;

static void bie_hset_free(bie_hset *h)
{
    if (!h) return;
    free(h->hcenters);
    free(h->herm_coeffs);
    memset(h, 0, sizeof(*h));
}

/* mats: [n_modes][nao * nao]. The Hermite expansion of every AO pair that carries a mode, on the product centres of the primitive
 * pairs (the construction of aim_wfn_rebuild_hermite, with the modes given as matrices). */
static int32_t bie_hset_build(const aim_prim_term *terms, const int32_t *ao_term_off, int32_t nao, int32_t n_modes,
                              const double *mats, bie_hset *out)
{
    memset(out, 0, sizeof(*out));
    if (!terms || !ao_term_off || nao <= 0 || n_modes <= 0 || !mats) return AIM_ERR_ARG;
    const size_t nn = (size_t)nao * (size_t)nao;
    double *mvals = (double *)malloc((size_t)n_modes * sizeof(double));
    int32_t cap = 64, n_ctrs = 0;
    aim_hermite_ctr *ctrs = (aim_hermite_ctr *)calloc((size_t)cap, sizeof(*ctrs));
    aim_hctr_map cmap = {NULL, 0u, 0u};
    int32_t rc = (mvals && ctrs) ? AIM_OK : AIM_ERR_NOMEM;
    int32_t max_prim_l = 0;
    for (int32_t it = 0; it < ao_term_off[nao]; ++it) {
        const aim_prim_term *t = &terms[it];
        const int32_t l = t->exp_xyz[0] + t->exp_xyz[1] + t->exp_xyz[2];
        if (l <= AIM_MAX_ANGULAR_MOMENTUM && l > max_prim_l) max_prim_l = l;
    }

    /* pass 1: the product centres of every AO pair that carries any mode */
    for (int32_t mu = 0; mu < nao && rc == AIM_OK; ++mu) {
        for (int32_t nu = mu; nu < nao && rc == AIM_OK; ++nu) {
            const double sym = (mu == nu) ? 1.0 : 2.0;
            int any = 0;
            for (int32_t m = 0; m < n_modes; ++m) {
                const double *M = mats + (size_t)m * nn;
                mvals[m] = sym * 0.5 * (M[(size_t)mu * (size_t)nao + (size_t)nu] + M[(size_t)nu * (size_t)nao + (size_t)mu]);
                if (fabs(mvals[m]) > 1e-16) any = 1;
            }
            if (!any) continue;
            for (int32_t ia = ao_term_off[mu]; ia < ao_term_off[mu + 1] && rc == AIM_OK; ++ia) {
                const aim_prim_term *ta = &terms[ia];
                const int la = ta->exp_xyz[0] + ta->exp_xyz[1] + ta->exp_xyz[2];
                if (la > AIM_MAX_ANGULAR_MOMENTUM) continue;
                for (int32_t ib = ao_term_off[nu]; ib < ao_term_off[nu + 1] && rc == AIM_OK; ++ib) {
                    const aim_prim_term *tb = &terms[ib];
                    const int lb = tb->exp_xyz[0] + tb->exp_xyz[1] + tb->exp_xyz[2];
                    if (lb > AIM_MAX_ANGULAR_MOMENTUM) continue;
                    const double p = ta->alpha + tb->alpha;
                    const double mu_red = (ta->alpha * tb->alpha) / p;
                    const double dx = ta->center[0] - tb->center[0], dy = ta->center[1] - tb->center[1],
                                 dz = ta->center[2] - tb->center[2];
                    if (exp(-mu_red * (dx * dx + dy * dy + dz * dz)) < 1e-16) continue;
                    const double Px = (ta->alpha * ta->center[0] + tb->alpha * tb->center[0]) / p;
                    const double Py = (ta->alpha * ta->center[1] + tb->alpha * tb->center[1]) / p;
                    const double Pz = (ta->alpha * ta->center[2] + tb->alpha * tb->center[2]) / p;
                    uint64_t kp;
                    int64_t kq[3];
                    if (!aim_hctr_key(p, Px, Py, Pz, &kp, kq)) { rc = AIM_ERR_RANGE; break; }
                    const int32_t found = aim_hctr_find(&cmap, kp, kq);
                    if (found >= 0) {
                        if (la + lb > ctrs[found].L_max) ctrs[found].L_max = la + lb;
                    } else {
                        if (n_ctrs == cap) {
                            if (cap > INT32_MAX / 2 || (uint64_t)cap * 2u > SIZE_MAX / sizeof(*ctrs)) { rc = AIM_ERR_RANGE; break; }
                            aim_hermite_ctr *nc = (aim_hermite_ctr *)realloc(ctrs, (size_t)cap * 2u * sizeof(*ctrs));
                            if (!nc) { rc = AIM_ERR_NOMEM; break; }
                            ctrs = nc;
                            cap *= 2;
                        }
                        rc = aim_hctr_insert(&cmap, kp, kq, n_ctrs);
                        if (rc != AIM_OK) break;
                        ctrs[n_ctrs].P[0] = Px; ctrs[n_ctrs].P[1] = Py; ctrs[n_ctrs].P[2] = Pz;
                        ctrs[n_ctrs].p = p;
                        ctrs[n_ctrs].L_max = la + lb;
                        ++n_ctrs;
                    }
                }
            }
        }
    }
    aim_int total_tuv = 0;
    for (int32_t ic = 0; ic < n_ctrs && rc == AIM_OK; ++ic) {
        const int Lc = ctrs[ic].L_max;
        ctrs[ic].n_tuv = ((Lc + 1) * (Lc + 2) * (Lc + 3)) / 6;
        ctrs[ic].coeff_off = total_tuv * (aim_int)n_modes;
        total_tuv += ctrs[ic].n_tuv;
        if ((uint64_t)total_tuv > (((uint64_t)1 << 28) / (uint64_t)n_modes)) rc = AIM_ERR_RANGE; /* 2 GiB of coefficients */
    }
    double *hco = NULL, *Ex = NULL;
    if (rc == AIM_OK) {
        hco = (double *)calloc((size_t)(total_tuv * (aim_int)n_modes + 1), sizeof(double));
        const size_t stride = (size_t)(max_prim_l + 1) * (size_t)(max_prim_l + 1) * (size_t)(2 * max_prim_l + 2);
        Ex = (double *)malloc(3u * stride * sizeof(double));
        if (!hco || !Ex) rc = AIM_ERR_NOMEM;
    }
    /* pass 2: the coefficients */
    for (int32_t mu = 0; mu < nao && rc == AIM_OK; ++mu) {
        for (int32_t nu = mu; nu < nao && rc == AIM_OK; ++nu) {
            const double sym = (mu == nu) ? 1.0 : 2.0;
            int any = 0;
            for (int32_t m = 0; m < n_modes; ++m) {
                const double *M = mats + (size_t)m * nn;
                mvals[m] = sym * 0.5 * (M[(size_t)mu * (size_t)nao + (size_t)nu] + M[(size_t)nu * (size_t)nao + (size_t)mu]);
                if (fabs(mvals[m]) > 1e-16) any = 1;
            }
            if (!any) continue;
            const size_t stride = (size_t)(max_prim_l + 1) * (size_t)(max_prim_l + 1) * (size_t)(2 * max_prim_l + 2);
            double *Ey = Ex + stride, *Ez = Ex + 2u * stride;
            for (int32_t ia = ao_term_off[mu]; ia < ao_term_off[mu + 1] && rc == AIM_OK; ++ia) {
                const aim_prim_term *ta = &terms[ia];
                const int lxa = ta->exp_xyz[0], lya = ta->exp_xyz[1], lza = ta->exp_xyz[2];
                if (lxa + lya + lza > AIM_MAX_ANGULAR_MOMENTUM) continue;
                for (int32_t ib = ao_term_off[nu]; ib < ao_term_off[nu + 1] && rc == AIM_OK; ++ib) {
                    const aim_prim_term *tb = &terms[ib];
                    const int lxb = tb->exp_xyz[0], lyb = tb->exp_xyz[1], lzb = tb->exp_xyz[2];
                    if (lxb + lyb + lzb > AIM_MAX_ANGULAR_MOMENTUM) continue;
                    const double p = ta->alpha + tb->alpha;
                    const double mu_red = (ta->alpha * tb->alpha) / p;
                    const double dx = ta->center[0] - tb->center[0], dy = ta->center[1] - tb->center[1],
                                 dz = ta->center[2] - tb->center[2];
                    const double kab = exp(-mu_red * (dx * dx + dy * dy + dz * dz));
                    if (kab < 1e-16) continue;
                    const double Px = (ta->alpha * ta->center[0] + tb->alpha * tb->center[0]) / p;
                    const double Py = (ta->alpha * ta->center[1] + tb->alpha * tb->center[1]) / p;
                    const double Pz = (ta->alpha * ta->center[2] + tb->alpha * tb->center[2]) / p;
                    uint64_t kp;
                    int64_t kq[3];
                    if (!aim_hctr_key(p, Px, Py, Pz, &kp, kq)) { rc = AIM_ERR_RANGE; break; }
                    const int32_t ic = aim_hctr_find(&cmap, kp, kq);
                    if (ic < 0) { rc = AIM_ERR_CONVERGE; break; }
                    aim_md_1d_gen_dyn(lxa, lxb, p, Px - ta->center[0], Px - tb->center[0], 1.0, Ex);
                    aim_md_1d_gen_dyn(lya, lyb, p, Py - ta->center[1], Py - tb->center[1], 1.0, Ey);
                    aim_md_1d_gen_dyn(lza, lzb, p, Pz - ta->center[2], Pz - tb->center[2], kab, Ez);
                    const int ntx = lxa + lxb + 2, nty = lya + lyb + 2, ntz = lza + lzb + 2;
                    const double w_ab = ta->weight * tb->weight;
                    double *base = hco + ctrs[ic].coeff_off;
                    for (int t = 0; t <= lxa + lxb; ++t) {
                        const double vx = aim_md_1d_val(Ex, lxb, ntx, lxa, lxb, t);
                        if (vx == 0.0) continue;
                        for (int u = 0; u <= lya + lyb; ++u) {
                            const double vxy = vx * aim_md_1d_val(Ey, lyb, nty, lya, lyb, u);
                            if (vxy == 0.0) continue;
                            for (int v = 0; v <= lza + lzb; ++v) {
                                const double prod = w_ab * vxy * aim_md_1d_val(Ez, lzb, ntz, lza, lzb, v);
                                if (prod == 0.0) continue;
                                double *row = base + (aim_int)aim_tuv_idx(t, u, v) * (aim_int)n_modes;
                                for (int32_t m = 0; m < n_modes; ++m) row[m] += prod * mvals[m];
                            }
                        }
                    }
                }
            }
        }
    }
    free(Ex);
    free(mvals);
    free(cmap.slots);
    if (rc != AIM_OK) {
        free(ctrs);
        free(hco);
        return rc;
    }
    /* trim the empty top shells of every centre, as the wavefunction's own table does */
    int32_t dst = 0;
    aim_int kept = 0;
    for (int32_t ic = 0; ic < n_ctrs; ++ic) {
        const double *hc = hco + ctrs[ic].coeff_off;
        int best = -1;
        for (int L = ctrs[ic].L_max; L >= 0 && best < 0; --L) {
            const int i0 = (L * (L + 1) * (L + 2)) / 6, i1 = ((L + 1) * (L + 2) * (L + 3)) / 6;
            for (int id0 = i0; id0 < i1 && best < 0; ++id0)
                for (int32_t m = 0; m < n_modes; ++m)
                    if (fabs(hc[(aim_int)id0 * n_modes + m]) > 1e-18) { best = L; break; }
        }
        if (best < 0) continue;
        const int32_t ntuv = ((best + 1) * (best + 2) * (best + 3)) / 6;
        const aim_int new_off = kept * (aim_int)n_modes;
        if (new_off != ctrs[ic].coeff_off) memmove(hco + new_off, hc, (size_t)ntuv * (size_t)n_modes * sizeof(double));
        ctrs[dst] = ctrs[ic];
        ctrs[dst].L_max = best;
        ctrs[dst].n_tuv = ntuv;
        ctrs[dst].coeff_off = new_off;
        kept += ntuv;
        ++dst;
    }
    out->n_modes = n_modes;
    out->n_hcenters = dst;
    out->hcenters = ctrs;
    out->herm_coeffs = hco;
    return AIM_OK;
}

/* planes: 4 * n_modes doubles; the field components of mode m are planes[(1 + k) * n_modes + m] (E^+ of a unit source) */
static int32_t bie_hset_fields(const bie_hset *h, const double x[3], double *planes)
{
    return aim_hermite_table_potentials(h->n_hcenters, h->hcenters, h->herm_coeffs, h->n_modes, x, 1, 0, planes);
}

/* ------------------------------------------------------------------------------------------------------------------ *
 * The state: components, classical charges, sectors
 * ------------------------------------------------------------------------------------------------------------------ */

/* the field terms of a row: the classical charges with each other, the electrons with the classical charges, the electrons (self field and holes), the
 * species with the classical charges, the electrons with the species, the species with each other, and the Gaunt interaction of the electrons with the
 * species and of the species with each other (Dirac particles) */
enum { BIE_V_CC = 0, BIE_V_EC, BIE_V_EE, BIE_V_SC, BIE_V_ES, BIE_V_SS, BIE_V_GES, BIE_V_GSS, BIE_N_V };

typedef struct bie_comp {
    int32_t         is_electron;
    int32_t         species;        /* the index among the quantum species, -1 for the electrons */
    char            symbol[32];
    double          charge, mass, n_part;
    int32_t         nao;            /* basis functions of the space: the AOs of the electrons, the primitives of a species */
    const aim_prim_term *terms;
    const int32_t  *ao_term_off;
    aim_prim_term  *own_terms;
    int32_t        *own_off;
    const double   *dm_ao;          /* the density matrix over the basis [nao * nao] */
    int32_t         n_orb;          /* natural orbitals that the pair tensors of this component use, 0: none */
    const double   *C;              /* [n_orb * nao] */
    double         *D;              /* orbital 1-RDM [n_orb * n_orb], owned */
    int32_t         n_xc;           /* the hole modes of the electrons */
    const double   *xc_lambda;
    int32_t         n_modes;        /* width of the table */
    double         *mats;           /* [n_modes][nao * nao] */
    bie_hset        hs;
    uint8_t        *active;         /* [nao]: the basis functions that carry any density (the far-field logarithm sums these) */
    double         *own_dm;         /* the charge-density matrix over the primitives of a four-component electron slot, owned */
} bie_comp;

typedef struct bie_sector {
    int32_t x, y;                   /* components, x < y; x == y for the identical particles of one species */
    double  qq;                     /* q_x q_y; q^2 / 2 for x == y (each pair once) */
    int32_t n_pairs;                /* modes that pair one to one */
    int32_t col_x, col_y;           /* first table column of the sector's modes in each space */
    int32_t is_ea;                  /* the sector is electron-species */
    int32_t col_gx[3], col_gy[3];   /* the first table column of the modes of the three Cartesian currents (the Gaunt channel of Dirac particles) */
    int32_t has_gaunt;
} bie_sector;

#define BIE_MAX_SECTORS ((AIM_MC_MAX_SPECIES * (AIM_MC_MAX_SPECIES + 1)) / 2)

typedef struct bie_prep {
    const aim_mc_state *mc;
    aim_mc_state_info   info;
    int32_t             n_comp;
    bie_comp            comp[AIM_MC_MAX_SPECIES];
    int32_t             n_sector;
    bie_sector          sector[BIE_MAX_SECTORS];
    int32_t             n_classical;
    int32_t             classical_needs_net_charge;
    double             *cl_Z;       /* [n_classical] */
    double             *cl_xyz;     /* [3 * n_classical] */
    double             *cl_zeta;    /* [n_classical], 0 for a point charge */
    int32_t            *cl_atom;    /* the atom of the electron wavefunction that the classical charge is */
    int32_t             n_channels;
    int32_t             product_declared;
    size_t              mc_scratch;
    int32_t             max_modes;
    /* the four-component electron sector: the plan of the field route (the twelve channels), the operator of the host */
    const aim_wfx_4c_density *e4c;
    aim_4c_field_plan   plan;
    int32_t             plan_ready;
    uint32_t            op_flag;          /* AIM_4C_BIE_COULOMB, _GAUNT or _BREIT */
    char                operator_name[8];
    char                operator_provenance[40];
    int32_t             operator_declared;
    /* a state whose quantum species are Dirac particles (the relativistic NEO-FCI route): every component is built from its natural spinors */
    int32_t             dirac;
    aim_mc_dirac_refs   dirac_refs;
} bie_prep;

static void bie_prep_free(bie_prep *P)
{
    if (!P) return;
    for (int32_t k = 0; k < P->n_comp; ++k) {
        bie_comp *c = &P->comp[k];
        free(c->own_terms);
        free(c->own_off);
        free(c->D);
        free(c->mats);
        free(c->active);
        free(c->own_dm);
        bie_hset_free(&c->hs);
    }
    if (P->plan_ready) aim_4c_field_plan_free(&P->plan);
    free(P->cl_Z);
    free(P->cl_xyz);
    free(P->cl_zeta);
    free(P->cl_atom);
    memset(P, 0, sizeof(*P));
}

/* AO matrix of the density phi_i phi_j of two orbitals of a component: (1/2)(C_i C_j^T + C_j C_i^T) */
static void bie_pair_mode_matrix(const bie_comp *c, int32_t i, int32_t j, double *M)
{
    const size_t n = (size_t)c->nao;
    const double *ci = c->C + (size_t)i * n, *cj = c->C + (size_t)j * n;
    for (size_t mu = 0; mu < n; ++mu)
        for (size_t nu = 0; nu < n; ++nu) M[mu * n + nu] = 0.5 * (ci[mu] * cj[nu] + cj[mu] * ci[nu]);
}

/* The AO matrix of the density sum_{ij} Z_ij phi_i phi_j with the symmetric orbital-space matrix Z: C^T Z C */
static void bie_orbital_matrix_to_ao(const bie_comp *c, const double *Z, double *M, double *tmp)
{
    const size_t n = (size_t)c->nao, no = (size_t)c->n_orb;
    for (size_t i = 0; i < no; ++i)
        for (size_t nu = 0; nu < n; ++nu) {
            double s = 0.0;
            for (size_t j = 0; j < no; ++j) s += Z[i * no + j] * c->C[j * n + nu];
            tmp[i * n + nu] = s;
        }
    for (size_t mu = 0; mu < n; ++mu)
        for (size_t nu = 0; nu < n; ++nu) {
            double s = 0.0;
            for (size_t i = 0; i < no; ++i) s += c->C[i * n + mu] * tmp[i * n + nu];
            M[mu * n + nu] = s;
        }
}

static size_t bie_pair_count(int32_t n) { return (size_t)n * (size_t)(n + 1) / 2u; }

/* The symmetrized cumulant of one pair sector, over the pairs p = (i <= j) of the orbitals of x and q = (a <= b) of those of y:
 * c[p][q] = sum over the ordered realizations of (Gamma[i,a,j,b] - D_x[i,j] D_y[a,b]). With a NULL tensor (a declared Hartree
 * product) the cumulant is zero and nothing is returned. */
static int32_t bie_sector_cumulant(const bie_comp *X, const bie_comp *Y, const double *G, double **c_out)
{
    *c_out = NULL;
    if (!G) return AIM_OK;
    const int32_t nx = X->n_orb, ny = Y->n_orb;
    const size_t np = bie_pair_count(nx), nq = bie_pair_count(ny);
    if (np == 0u || nq == 0u || nx > 16384 || ny > 16384 || np > ((size_t)1 << 28) / nq) return AIM_ERR_RANGE; /* at most 2 GiB of pair modes */
    double *c = (double *)calloc(np * nq, sizeof(double));
    if (!c) return AIM_ERR_NOMEM;
    for (int32_t i = 0; i < nx; ++i)
        for (int32_t a = 0; a < ny; ++a)
            for (int32_t j = 0; j < nx; ++j)
                for (int32_t b = 0; b < ny; ++b) {
                    const double g = G[(((size_t)i * (size_t)ny + (size_t)a) * (size_t)nx + (size_t)j) * (size_t)ny + (size_t)b];
                    const double cum = g - X->D[(size_t)i * (size_t)nx + (size_t)j] * Y->D[(size_t)a * (size_t)ny + (size_t)b];
                    const int32_t lo = i < j ? i : j, hi = i < j ? j : i;
                    const int32_t alo = a < b ? a : b, ahi = a < b ? b : a;
                    const size_t p = (size_t)hi * (size_t)(hi + 1) / 2u + (size_t)lo;
                    const size_t q = (size_t)ahi * (size_t)(ahi + 1) / 2u + (size_t)alo;
                    c[p * nq + q] += cum;
                }
    *c_out = c;
    return AIM_OK;
}

/* the pair index of (lo <= hi) is hi (hi + 1) / 2 + lo; the inverse for a loop */
static void bie_pair_unindex(size_t p, int32_t *lo, int32_t *hi)
{
    int32_t h = 0;
    while ((size_t)(h + 1) * (size_t)(h + 2) / 2u <= p) ++h;
    *hi = h;
    *lo = (int32_t)(p - (size_t)h * (size_t)(h + 1) / 2u);
}

/* ------------------------------------------------------------------------------------------------------------------ *
 * Preparation: the components, the classical charges, the sectors and the tables
 * ------------------------------------------------------------------------------------------------------------------ */

static int bie_integer(double n) { return isfinite(n) && n >= 0.0 && fabs(n - floor(n + 0.5)) <= 1e-9; }

/* The distinct centres of a species' primitives: 1 when they share a centre (within 1e-6 bohr), else 0. */
static int bie_species_centre(const aim_mc_species_view *sv, double c[3])
{
    if (sv->n_prims <= 0 || !sv->center_xyz) return 0;
    memcpy(c, sv->center_xyz, 3u * sizeof(double));
    for (int32_t k = 1; k < sv->n_prims; ++k) {
        const double *q = sv->center_xyz + 3 * (size_t)k;
        if (fabs(q[0] - c[0]) > 1e-6 || fabs(q[1] - c[1]) > 1e-6 || fabs(q[2] - c[2]) > 1e-6) return 0;
    }
    return 1;
}

static int32_t bie_prepare_classical(bie_prep *P, int32_t nat, const double *Zs, const double *xyzs, const double *zetas,
                                     aim_mc_bie_report *rep)
{
    const int32_t n_sp = P->info.n_quantum_species;
    uint8_t *replaced = (uint8_t *)calloc((size_t)(nat > 0 ? nat : 1), 1);
    if (!replaced) return AIM_ERR_NOMEM;
    int32_t unmatched_heavy_positive = 0;
    for (int32_t s = 0; s < n_sp; ++s) {
        aim_mc_species_view sv;
        if (aim_mc_state_species_view(P->mc, s, &sv) != AIM_OK || sv.is_callback) continue;
        if (sv.mass_me < 10.0) continue; /* leptons (positrons, m ~ 1 m_e) replace nothing; muons (~207 m_e) and nuclei do */
        double c[3];
        const int one_centre = bie_species_centre(&sv, c);
        int32_t hits = 0, hit_atom = -1;
        for (int32_t a = 0; a < nat; ++a) {
            if (Zs[a] == 0.0) continue;
            if (one_centre && aim_hypot3(c[0] - xyzs[3 * a], c[1] - xyzs[3 * a + 1],
                                         c[2] - xyzs[3 * a + 2]) <= 1e-3 &&
                sv.charge > 0.0 && fabs(Zs[a] - sv.charge) < 1e-9 && !replaced[a]) {
                ++hits;
                hit_atom = a;
            }
        }
        if (one_centre && hits == 1) {
            replaced[hit_atom] = 1;
        } else if (one_centre && hits > 1) {
            free(replaced);
            return bie_refuse(rep, "mc_bie_classical_assignment_ambiguous",
                              "species %s matches %d classical charges of charge %g at its common centre",
                              sv.symbol, (int)hits, sv.charge);
        } else if (sv.charge > 0.0) {
            unmatched_heavy_positive = 1;
        }
    }
    int32_t n = 0;
    int32_t n_positive_unreplaced = 0;
    for (int32_t a = 0; a < nat; ++a) {
        if (Zs[a] != 0.0 && !replaced[a]) {
            ++n;
            if (Zs[a] > 0.0) ++n_positive_unreplaced;
        }
    }
    P->classical_needs_net_charge = (unmatched_heavy_positive && n_positive_unreplaced > 0) ? 1 : 0;
    P->n_classical = n;
    P->cl_Z = (double *)malloc((size_t)(n > 0 ? n : 1) * sizeof(double));
    P->cl_xyz = (double *)malloc(3u * (size_t)(n > 0 ? n : 1) * sizeof(double));
    P->cl_zeta = (double *)malloc((size_t)(n > 0 ? n : 1) * sizeof(double));
    P->cl_atom = (int32_t *)malloc((size_t)(n > 0 ? n : 1) * sizeof(int32_t));
    if (!P->cl_Z || !P->cl_xyz || !P->cl_zeta || !P->cl_atom) {
        free(replaced);
        return AIM_ERR_NOMEM;
    }
    int32_t j = 0;
    for (int32_t a = 0; a < nat; ++a) {
        if (Zs[a] == 0.0 || replaced[a]) continue;
        P->cl_Z[j] = Zs[a];
        memcpy(P->cl_xyz + 3 * (size_t)j, xyzs + 3 * (size_t)a, 3u * sizeof(double));
        P->cl_zeta[j] = (zetas ? zetas[a] : 0.0);
        P->cl_atom[j] = a;
        ++j;
    }
    free(replaced);
    return AIM_OK;
}

/* The charge-density matrix of the four-component electrons over their primitives (large and small): rho(r) = sum D[mu][nu] chi_mu chi_nu,
 * D[mu][nu] = sum over the two spin components sigma of the component type of mu and nu, and over the spinor pairs, of
 * Re[ D_pq conj(C[mu sigma][p]) C[nu sigma][q] ]; the same contraction as aim_wfx_4c_density_product. */
static int32_t bie_4c_density_matrix(const aim_wfx_4c_density *d, double **D_out)
{
    const size_t np = (size_t)d->n_prims, nact = (size_t)d->n_active_spinors, nch = np * 2u;
    if (np == 0u || nact == 0u || !d->terms || !d->prim_comp_base || !d->nz_c_off) return AIM_ERR_UNSUPPORTED;
    double *Cre = (double *)calloc(nch * nact, sizeof(double)), *Cim = (double *)calloc(nch * nact, sizeof(double));
    double *Dre = (double *)calloc(nact * nact, sizeof(double)), *Dim = (double *)calloc(nact * nact, sizeof(double));
    double *D = (double *)calloc(np * np, sizeof(double));
    if (!Cre || !Cim || !Dre || !Dim || !D) {
        free(Cre); free(Cim); free(Dre); free(Dim); free(D);
        return AIM_ERR_NOMEM;
    }
    for (size_t ch = 0; ch < nch; ++ch)
        for (size_t idx = d->nz_c_off[ch]; idx < d->nz_c_off[ch + 1u]; ++idx) {
            Cre[ch * nact + (size_t)d->nz_c_ai[idx]] = d->nz_c_re[idx];
            Cim[ch * nact + (size_t)d->nz_c_ai[idx]] = d->nz_c_im[idx];
        }
    for (size_t k = 0; k < d->n_nz; ++k) {
        Dre[(size_t)d->nz_ai_p[k] * nact + (size_t)d->nz_ai_q[k]] += d->nz_re[k];
        Dim[(size_t)d->nz_ai_p[k] * nact + (size_t)d->nz_ai_q[k]] += d->nz_im[k];
    }
    for (size_t mu = 0; mu < np; ++mu)
        for (size_t nu = 0; nu < np; ++nu) {
            if (d->prim_comp_base[mu] != d->prim_comp_base[nu]) continue;
            double sum = 0.0;
            for (size_t sg = 0; sg < 2u; ++sg) {
                const double *ar = Cre + (2u * mu + sg) * nact, *ai = Cim + (2u * mu + sg) * nact;
                const double *br = Cre + (2u * nu + sg) * nact, *bi = Cim + (2u * nu + sg) * nact;
                for (size_t p = 0; p < nact; ++p) {
                    if (ar[p] == 0.0 && ai[p] == 0.0) continue;
                    for (size_t q = 0; q < nact; ++q) {
                        const double zr = ar[p] * br[q] + ai[p] * bi[q], zi = ar[p] * bi[q] - ai[p] * br[q];
                        sum += Dre[p * nact + q] * zr - Dim[p * nact + q] * zi;
                    }
                }
            }
            D[mu * np + nu] = sum;
        }
    free(Cre); free(Cim); free(Dre); free(Dim);
    *D_out = D;
    return AIM_OK;
}

/* The charge density that the density matrix reproduces, against the evaluator of the state at a few points: the references of the
 * product sectors contract this matrix with the Hermite tables of the species, so a layout that differs from the evaluator's must
 * be found here and not as a residual of the closure. */
static int32_t bie_4c_check_density_matrix(const aim_wfx_4c_density *d, const double *D)
{
    const size_t np = (size_t)d->n_prims;
    double *chi = (double *)malloc(np * sizeof(double));
    if (!chi) return AIM_ERR_NOMEM;
    int32_t rc = AIM_OK;
    const int32_t n_pt = 4;
    for (int32_t ip = 0; ip < n_pt && rc == AIM_OK; ++ip) {
        double x[3];
        if (ip < 3) {
            const int32_t a = ip < d->n_atoms ? ip : 0;
            x[0] = d->atom_xyz[3 * (size_t)a] + 0.31; x[1] = d->atom_xyz[3 * (size_t)a + 1] - 0.17; x[2] = d->atom_xyz[3 * (size_t)a + 2] + 0.23;
        } else {
            x[0] = 0.4; x[1] = -0.3; x[2] = 0.9;
        }
        double ref = 0.0, g[3], h[9];
        rc = aim_wfx_4c_density_eval_point(d, x, 0, &ref, g, h);
        if (rc != AIM_OK) break;
        for (size_t mu = 0; mu < np; ++mu) {
            const aim_prim_term *t = &d->terms[mu];
            const double dx = x[0] - t->center[0], dy = x[1] - t->center[1], dz = x[2] - t->center[2];
            chi[mu] = t->weight * pow(dx, t->exp_xyz[0]) * pow(dy, t->exp_xyz[1]) * pow(dz, t->exp_xyz[2]) *
                      exp(-t->alpha * (dx * dx + dy * dy + dz * dz));
        }
        double val = 0.0;
        for (size_t mu = 0; mu < np; ++mu)
            for (size_t nu = 0; nu < np; ++nu) val += D[mu * np + nu] * chi[mu] * chi[nu];
        if (!(fabs(val - ref) <= 1e-9 * (1.0 + fabs(ref)))) rc = AIM_ERR_PARSE;
    }
    free(chi);
    return rc;
}

/* The conditions under which a four-component state is not a static, field-free one (the conditions of aim_4c_field_plan_init that
 * name a field or a time), so that the refusal carries its own name. */
static int bie_4c_has_external_field(const aim_wfx_4c_density *d)
{
    if (d->em_london_giao || d->em_has_frames || d->em_time_dependent_state || d->em_n_pulse_modes || d->n_freq1 || d->n_freq2 ||
        d->em_time_au != 0.0 || d->em_time_step_index != 0 || d->em_frame_index != 0) return 1;
    for (int k = 0; k < 3; ++k)
        if (d->em_efield[k] != 0.0 || d->em_bfield[k] != 0.0 || d->em_vec_potential[k] != 0.0 || d->em_gauge_origin[k] != 0.0) return 1;
    if (d->nuclear_vel)
        for (int32_t k = 0; k < 3 * d->n_atoms; ++k)
            if (d->nuclear_vel[k] != 0.0) return 1;
    return 0;
}

/* Four-component electrons: the checks of the field route that apply to a state with quantum species, the operator and its
 * provenance. The operator is never read off the label of the file: a one-electron state has no electron-electron interaction (the
 * choice carries no energy), and any other state needs the caller's declaration, which the analytic energy of the declared operator
 * must confirm against the host's total when the caller gives one. The record of DIRAC-NEO exports is absent (NEO jobs skip the
 * property module), and the many-electron states that do carry one have their own canonical route, punctured_maxwell_field. */
/* Refuse point nuclei with Z >= (sqrt(3)/2) c (gamma <= 1/2), where Dirac densities become non-integrable. */
static int32_t bie_4c_check_supercritical(const aim_wfx_4c_density *d, aim_mc_bie_report *rep)
{
    if (!d || d->n_atoms <= 0 || !d->atomic_Z) return AIM_OK;
    const double c_au = (d->c_light > 0.0) ? d->c_light : AIM_C_AU;
    const double z_crit = 0.5 * sqrt(3.0) * c_au;
    for (int32_t a = 0; a < d->n_atoms; ++a) {
        const double zeta = d->nuclear_zeta ? d->nuclear_zeta[a] : 0.0;
        if (zeta <= 0.0 && d->atomic_Z[a] >= z_crit) {
            return bie_refuse(rep, "mc_bie_supercritical_point_nucleus",
                              "point nucleus %d has Z = %g >= (sqrt(3)/2) c = %.6g (gamma <= 1/2): point-nucleus relativistic densities are not integrable",
                              (int)a, d->atomic_Z[a], z_crit);
        }
    }
    return AIM_OK;
}

/* 0: nonrelativistic, 1: Dirac/4c relativistic, 2: two-component relativistic picture */
static int bie_wfn_hamiltonian_relativity(const char *h)
{
    if (!h || !h[0]) return 0;
    char low[64];
    size_t i = 0;
    for (; h[i] && i + 1u < sizeof(low); ++i) {
        const unsigned char ch = (unsigned char)h[i];
        low[i] = (char)((ch >= 'A' && ch <= 'Z') ? (ch + ('a' - 'A')) : ch);
    }
    low[i] = '\0';
    if (strcmp(low, "nr") == 0 || strcmp(low, "coulomb") == 0 || strcmp(low, "schrodinger") == 0 ||
        strstr(low, "nonrel") != NULL || strstr(low, "non-rel") != NULL ||
        strstr(low, "non_rel") != NULL || strstr(low, "levy-leblond") != NULL ||
        strstr(low, "levy_leblond") != NULL) {
        return 0;
    }
    if (strstr(low, "x2c") != NULL || strstr(low, "2c") != NULL ||
        strstr(low, "two-component") != NULL || strstr(low, "two_component") != NULL ||
        strstr(low, "dkh") != NULL || strstr(low, "zora") != NULL ||
        strstr(low, "iora") != NULL || strstr(low, "bss") != NULL ||
        strstr(low, "iotc") != NULL || strstr(low, "douglas-kroll") != NULL) {
        return 2;
    }
    if (strcmp(low, "dc") == 0 || strncmp(low, "dc ", 3) == 0 ||
        strncmp(low, "dc-", 3) == 0 || strncmp(low, "dc_", 3) == 0 ||
        strstr(low, "dirac") != NULL || strstr(low, "4c") != NULL ||
        strstr(low, "four-component") != NULL || strstr(low, "four_component") != NULL ||
        strstr(low, "dcb") != NULL || strstr(low, "dcg") != NULL ||
        strstr(low, "relativ") != NULL) {
        return 1;
    }
    return 0;
}

static int32_t bie_prepare_4c(const aim_mc_bie_options *opt, const aim_wfx_4c_density *d4, bie_prep *P, aim_mc_bie_report *rep)
{
    if (P->info.electron_field != AIM_MC_ELECTRON_FIELD_J0 || d4->n_prim_s <= 0)
        return bie_refuse(rep, "mc_bie_refused_two_component_picture",
                          "the four-component electron slot has no small components: no Dirac J0 and no operator to partition");
    if (bie_4c_has_external_field(d4))
        return bie_refuse(rep, "mc_bie_refused_external_field", "an electromagnetic field, a gauge, a pulse or a time is declared: the partition of a static field-free state only");
    if (d4->center_role)
        for (int32_t a = 0; a < d4->n_atoms; ++a)
            if (d4->center_role[a] == AIM_CENTER_EXTERNAL_CHARGE)
                return bie_refuse(rep, "mc_bie_refused_external_charges", "centre %d is an external point charge without a function", (int)a);
    {
        const int32_t src = bie_4c_check_supercritical(d4, rep);
        if (src != AIM_OK) return src;
    }
    if (d4->pair_unavailable || !aim_4c_field_pair_density_supported(d4))
        return bie_refuse(rep, "mc_bie_pair_sector_absent",
                          "the pair density of the four-component electrons is unavailable, approximated or inconsistent: the electron-electron field channels need the exact one");
    const int one_electron = d4->electron_count <= 1.0 + 1e-8;
    uint32_t op = 0u;
    const char *prov = NULL;
    if (opt && opt->operator_declaration) {
        op = opt->operator_declaration;
        if (op != AIM_4C_BIE_COULOMB && op != AIM_4C_BIE_GAUNT && op != AIM_4C_BIE_BREIT) return AIM_ERR_ARG; /* not one of DC, DCG, DCB */
        prov = (opt->has_host_energy && isfinite(opt->host_energy_ha)) ? "declared_by_caller" : "declared_by_caller_unverified";
        P->operator_declared = 1;
    } else if (one_electron) {
        op = AIM_4C_BIE_COULOMB;
        prov = "one_electron_state";
    } else {
        return bie_refuse(rep, "mc_bie_native_operator_absent",
                          "the %d-electron four-component state needs its operator declared (--bie-operator dc|dcg|dcb): the energy the basins sum to is that of the "
                          "operator the host solved, which the label of the file does not fix, and the exports of DIRAC-NEO carry no operator record "
                          "(a state of electrons only with a state-bound record has the route punctured_maxwell_field)",
                          (int)(d4->electron_count + 0.5));
    }
    snprintf(P->operator_name, sizeof(P->operator_name), "%s", op == AIM_4C_BIE_COULOMB ? "DC" : op == AIM_4C_BIE_GAUNT ? "DCG" : "DCB");
    snprintf(P->operator_provenance, sizeof(P->operator_provenance), "%s", prov);
    P->op_flag = op;
    P->e4c = d4;
    return AIM_OK;
}

/* The field plan of the four-component route (its pair engine is the expensive part of a state of several electrons), built after the
 * analytic references so that a declared operator that the host's total refutes is refused first. */
static int32_t bie_4c_plan(bie_prep *P, aim_mc_bie_report *rep)
{
    if (!P->e4c || P->plan_ready) return AIM_OK;
    const int32_t prc = aim_4c_field_plan_init(&P->plan, P->e4c);
    if (prc == AIM_ERR_NOMEM) return AIM_ERR_NOMEM;
    if (prc != AIM_OK)
        return bie_refuse(rep, "mc_bie_refused_four_component_state",
                          "the four-component field plan refuses the state (status %d): a static state of nuclei only, with an exact pair density, an "
                          "operator scope the field route supports and no coincident nuclei, is required", (int)prc);
    if (!P->plan.kinetic_eval) {
        aim_4c_field_plan_free(&P->plan);
        return bie_refuse(rep, "mc_bie_refused_four_component_state",
                          "the four-component field plan provides no signed Dirac kinetic evaluator");
    }
    P->plan_ready = 1;
    return AIM_OK;
}

/* A static uniform field, a gauge, a pulse or a time on a scalar wavefunction: neither the rows nor the references would carry the
 * term of the field in the energy, and closure would look perfect. */
static int bie_wfn_has_external_field(const aim_wfn *w)
{
    if (w->em_london_giao || w->em_n_pulse_modes || w->n_freq1 || w->n_freq2 || w->em_time_au != 0.0 || w->em_time_step_index != 0 ||
        w->em_frame_index != 0) return 1;
    for (int k = 0; k < 3; ++k)
        if (w->ext_efield[k] != 0.0 || w->ext_bfield[k] != 0.0 || w->em_vec_potential[k] != 0.0 || w->em_gauge_origin[k] != 0.0) return 1;
    if (w->nuclear_vel)
        for (int32_t k = 0; k < 3 * w->n_atoms; ++k)
            if (w->nuclear_vel[k] != 0.0) return 1;
    return 0;
}

static int32_t bie_pair_ao_sum(const bie_comp *X, const bie_comp *Y, const double *G, double *sum_out);

/* ------------------------------------------------------------------------------------------------------------------ *
 * Dirac particles: the natural spinors of every component, the real transition functions of a pair of spinors, the cumulants of the
 * pair sectors in that basis
 *
 * A component is a Dirac particle of one particle with the natural spinors chi_a (four components on the raw primitives) and the
 * occupations n_a. The transition density of two spinors, T_ca(r) = chi_c^+ chi_a, is complex; for the pairs lo <= hi the real functions
 * R_p = Re T_{lo,hi} and, for lo < hi, I_p = Im T_{lo,hi}, are the real basis in which the pair cumulant of two components x, y is a real
 * matrix: with the 2-RDM Gamma[(a b),(c d)] of the state, rho_2(r1, r2) = sum Gamma_{ab,cd} T^x_{ca}(r1) T^y_{db}(r2), and T_ca = R + i sigma I
 * (sigma = +1 for c < a, -1 for c > a), the cumulant K = Gamma - n_a n_b delta_ac delta_bd gives
 *     C(r1, r2) = sum_{pq} kappa[p][q] F^x_p(r1) F^y_q(r2),
 *     kappa[R_p][R_q] += Re K,   kappa[I_p][I_q] -= sigma_x sigma_y Re K,   kappa[R_p][I_q] -= sigma_y Im K,   kappa[I_p][R_q] -= sigma_x Im K.
 * Every function is a symmetric matrix over the raw primitives (the primitives of the Hermite tables of the component), and the sector
 * is the engine's own: the smaller side's functions are the plain modes, and the partner of each is the cumulant-weighted sum of the
 * other side's functions.
 * ------------------------------------------------------------------------------------------------------------------ */

/* the J^0 density matrix of a Dirac particle over its raw primitives: D[mu][nu] = sum_a n_a sum_comp Re[conj(c[mu comp a]) c[nu comp a]] */
static int32_t bie_dirac_density_matrix(const aim_mc_dirac_view *v, double **D_out)
{
    const size_t n = (size_t)v->n_raw, nn = (size_t)v->n_nat;
    if (n > SIZE_MAX / n / sizeof(double)) return AIM_ERR_RANGE;
    double *D = (double *)calloc(n * n, sizeof(double));
    if (!D) return AIM_ERR_NOMEM;
    for (size_t k = 0; k < nn; ++k)
        for (size_t comp = 0; comp < 4u; ++comp)
            for (size_t mu = 0; mu < n; ++mu) {
                const size_t a = (mu * 4u + comp) * nn + k;
                if (v->re[a] == 0.0 && v->im[a] == 0.0) continue;
                for (size_t nu = 0; nu < n; ++nu) {
                    const size_t b = (nu * 4u + comp) * nn + k;
                    D[mu * n + nu] += v->occ[k] * (v->re[a] * v->re[b] + v->im[a] * v->im[b]);
                }
            }
    *D_out = D;
    return AIM_OK;
}

static size_t bie_dirac_n_functions(int32_t n_nat) { return (size_t)n_nat * (size_t)n_nat; }

/* The entries of the Dirac matrices alpha_x, alpha_y, alpha_z in the components (large alpha, large beta, small alpha, small beta): alpha_k couples
 * the large and the small components through the Pauli matrix sigma_k. The density is the identity. */
typedef struct bie_dirac_entry { int a, b; double wr, wi; } bie_dirac_entry;
static const bie_dirac_entry bie_dirac_identity[4] = {{0, 0, 1.0, 0.0}, {1, 1, 1.0, 0.0}, {2, 2, 1.0, 0.0}, {3, 3, 1.0, 0.0}};
static const bie_dirac_entry bie_dirac_alpha[3][4] = {
    {{0, 3, 1.0, 0.0}, {1, 2, 1.0, 0.0}, {2, 1, 1.0, 0.0}, {3, 0, 1.0, 0.0}},
    {{0, 3, 0.0, -1.0}, {1, 2, 0.0, 1.0}, {2, 1, 0.0, -1.0}, {3, 0, 0.0, 1.0}},
    {{0, 2, 1.0, 0.0}, {1, 3, -1.0, 0.0}, {2, 0, 1.0, 0.0}, {3, 1, -1.0, 0.0}}};

/* the matrix of the real function with index f of the natural spinors of a particle, for the operator op (0: the density chi_c^+ chi_a, k = 1, 2, 3:
 * the current chi_c^+ alpha_k chi_a): f < n (n + 1) / 2 is R of the pair (lo <= hi) with the index hi (hi + 1) / 2 + lo, the rest are I of the pairs
 * lo < hi with the index hi (hi - 1) / 2 + lo; R and I are the real and the imaginary part of the function of the pair (lo, hi) */
static void bie_dirac_function_matrix(const aim_mc_dirac_view *v, int op, size_t f, double *M)
{
    const size_t n = (size_t)v->n_raw, nn = (size_t)v->n_nat, npr = nn * (nn + 1u) / 2u;
    int kind = 0;
    size_t q = f;
    if (f >= npr) {
        kind = 1;
        q = f - npr;
    }
    size_t lo, hi;
    if (kind == 0) {
        size_t h = 0;
        while ((h + 1u) * (h + 2u) / 2u <= q) ++h;
        hi = h;
        lo = q - h * (h + 1u) / 2u;
    } else {
        size_t h = 1;
        while ((h + 1u) * h / 2u <= q) ++h;
        hi = h;
        lo = q - h * (h - 1u) / 2u;
    }
    const bie_dirac_entry *ent = op == 0 ? bie_dirac_identity : bie_dirac_alpha[op - 1];
    for (size_t mu = 0; mu < n; ++mu)
        for (size_t nu = 0; nu < n; ++nu) {
            double acc = 0.0;
            for (int e = 0; e < 4; ++e) {
                /* W conj(c[mu a lo]) c[nu b hi] and, for the symmetrized matrix, W conj(c[nu a lo]) c[mu b hi] */
                for (int side = 0; side < 2; ++side) {
                    const size_t m1 = side ? nu : mu, m2 = side ? mu : nu;
                    const size_t i1 = (m1 * 4u + (size_t)ent[e].a) * nn + lo, i2 = (m2 * 4u + (size_t)ent[e].b) * nn + hi;
                    const double cr = v->re[i1] * v->re[i2] + v->im[i1] * v->im[i2], ci = v->re[i1] * v->im[i2] - v->im[i1] * v->re[i2];
                    acc += kind == 0 ? ent[e].wr * cr - ent[e].wi * ci : ent[e].wr * ci + ent[e].wi * cr;
                }
            }
            M[mu * n + nu] = 0.5 * acc;
        }
}

/* the cumulant of a pair sector in the real transition basis: kappa[p][q], p over the n_x^2 functions of x, q over the n_y^2 of y.
 * The pair 2-RDM must be consistent with the one-matrices, diagonal in the natural spinors: its two partial traces are checked. */
static int32_t bie_dirac_cumulant(const aim_mc_dirac_view *X, const aim_mc_dirac_view *Y, const double *Gr, const double *Gi, int subtract_product,
                                  double **kappa_out, double *trace_err_out)
{
    const size_t nx = (size_t)X->n_nat, ny = (size_t)Y->n_nat, fx = nx * nx, fy = ny * ny, npx = nx * (nx + 1u) / 2u, npy = ny * (ny + 1u) / 2u;
    if (fx > 8192u || fy > 8192u || fx > ((size_t)1 << 28) / fy) return AIM_ERR_RANGE;
    double *kap = (double *)calloc(fx * fy, sizeof(double));
    if (!kap) return AIM_ERR_NOMEM;
    double err = 0.0;
    /* partial traces: sum_b Gamma[(a b),(c b)] = n^x_a delta_ac, sum_a Gamma[(a b),(a d)] = n^y_b delta_bd */
    for (size_t a = 0; a < nx; ++a)
        for (size_t c = 0; c < nx; ++c) {
            double sr = 0.0, si = 0.0;
            for (size_t b = 0; b < ny; ++b) {
                sr += Gr[((a * ny + b) * nx + c) * ny + b];
                si += Gi[((a * ny + b) * nx + c) * ny + b];
            }
            err = fmax(err, hypot(sr - (a == c ? X->occ[a] : 0.0), si));
        }
    for (size_t b = 0; b < ny; ++b)
        for (size_t d = 0; d < ny; ++d) {
            double sr = 0.0, si = 0.0;
            for (size_t a = 0; a < nx; ++a) {
                sr += Gr[((a * ny + b) * nx + a) * ny + d];
                si += Gi[((a * ny + b) * nx + a) * ny + d];
            }
            err = fmax(err, hypot(sr - (b == d ? Y->occ[b] : 0.0), si));
        }
    *trace_err_out = err;
    for (size_t a = 0; a < nx; ++a)
        for (size_t b = 0; b < ny; ++b)
            for (size_t c = 0; c < nx; ++c)
                for (size_t d = 0; d < ny; ++d) {
                    const size_t ix = ((a * ny + b) * nx + c) * ny + d;
                    double kr = Gr[ix], ki = Gi[ix];
                    if (subtract_product && a == c && b == d) kr -= X->occ[a] * Y->occ[b];
                    if (kr == 0.0 && ki == 0.0) continue;
                    /* T^x_{ca}: the pair (c, a) of the first particle, T^y_{db}: the pair (d, b) of the second */
                    const size_t plo = c < a ? c : a, phi = c < a ? a : c, qlo = d < b ? d : b, qhi = d < b ? b : d;
                    const size_t pr = phi * (phi + 1u) / 2u + plo, qr = qhi * (qhi + 1u) / 2u + qlo;
                    const int px = c != a, qx = d != b;
                    const double sx = c < a ? 1.0 : -1.0, sy = d < b ? 1.0 : -1.0;
                    const size_t pi_ = px ? npx + phi * (phi - 1u) / 2u + plo : 0u, qi_ = qx ? npy + qhi * (qhi - 1u) / 2u + qlo : 0u;
                    kap[pr * fy + qr] += kr;
                    if (px && qx) kap[pi_ * fy + qi_] -= sx * sy * kr;
                    if (qx) kap[pr * fy + qi_] -= sy * ki;
                    if (px) kap[pi_ * fy + qr] -= sx * ki;
                }
    *kappa_out = kap;
    return AIM_OK;
}

/* A state of Dirac particles (the relativistic NEO-FCI route): the components, the classical charges, the sectors and the tables, from
 * the natural spinors of the particles. The route fixes the operator (Dirac-Coulomb-Gaunt): nothing is declared and nothing is read from a label. */
static int32_t bie_prepare_dirac(const aim_mc_state *mc, const aim_mc_bie_options *opt, bie_prep *P, aim_mc_bie_report *rep)
{
    const aim_wfx_4c_density *d4 = aim_mc_state_electron_4c(mc);
    if (!d4 || aim_mc_state_dirac_refs(mc, &P->dirac_refs) != AIM_OK || P->dirac_refs.n_comp != 1 + P->info.n_quantum_species)
        return bie_refuse(rep, "mc_bie_refused_dirac_species",
                          "the Dirac data of the state are absent: the spinors of the particles, their pair 2-RDMs and the references are attached for one electron and "
                          "one or two quantum nuclei with small components, and this state has none of them");
    if (bie_4c_has_external_field(d4))
        return bie_refuse(rep, "mc_bie_refused_external_field", "an electromagnetic field, a gauge, a pulse or a time is declared: the partition of a static field-free state only");
    {
        const int32_t src = bie_4c_check_supercritical(d4, rep);
        if (src != AIM_OK) return src;
    }
    if (P->dirac_refs.unlocated & 1)
        return bie_refuse(rep, "mc_bie_refused_finite_nucleus",
                          "the pair operator holds the contact term of a finite nuclear charge radius, which this version does not locate: use point nuclei (finite_nucleus = 0)");
    if (P->dirac_refs.unlocated & 2)
        return bie_refuse(rep, "mc_bie_refused_breit_retardation",
                          "the pair operator holds the retardation of the Breit interaction, which this version does not locate: the Gaunt interaction is located, its retardation is not");
    if (opt && opt->operator_declaration)
        return bie_refuse(rep, "mc_bie_operator_declaration_inapplicable",
                          "an operator is declared for a state whose route fixes it (Dirac-Coulomb-Gaunt): the declaration applies to states read from files");
    {
        const double ne = aim_mc_state_electron_count(mc);
        if (!bie_integer(ne) || ne < 1.0 - 1e-9)
            return bie_refuse(rep, "mc_bie_noninteger_particle_count", "the state holds %g electrons (expected an integer >= 1)", ne);
        if (fabs(ne - 1.0) > 1e-9)
            return bie_refuse(rep, "mc_bie_same_species_pair_absent", "the state holds %g electrons and its pair 2-RDMs are those of distinguishable single particles", ne);
    }
    P->dirac = 1;
    P->op_flag = AIM_4C_BIE_GAUNT;
    snprintf(P->operator_name, sizeof(P->operator_name), "DCG");
    snprintf(P->operator_provenance, sizeof(P->operator_provenance), "fixed_by_producing_route");
    P->n_comp = 1 + P->info.n_quantum_species;
    if (P->n_comp > AIM_MC_MAX_SPECIES) return bie_refuse(rep, "mc_bie_too_many_species", "%d components", (int)P->n_comp);
    P->n_channels = 3 * P->n_comp + BIE_N_V;
    if (P->n_channels > AIM_BASIN_MAX_CHANNELS) return bie_refuse(rep, "mc_bie_too_many_species", "%d channels need more than the %d of one cubature", (int)P->n_channels, AIM_BASIN_MAX_CHANNELS);
    aim_mc_dirac_view view[AIM_MC_MAX_SPECIES];
    int32_t rc = AIM_OK;
    for (int32_t k = 0; k < P->n_comp && rc == AIM_OK; ++k) {
        bie_comp *c = &P->comp[k];
        rc = aim_mc_state_dirac_view(mc, k, &view[k]);
        if (rc != AIM_OK) return bie_refuse(rep, "mc_bie_refused_dirac_species", "component %d has no natural spinors", (int)k);
        c->is_electron = k == 0;
        c->species = k - 1;
        c->n_part = 1.0;
        if (k == 0) {
            snprintf(c->symbol, sizeof(c->symbol), "e");
            c->charge = -1.0;
            c->mass = 1.0;
        } else {
            aim_mc_species_view sv;
            rc = aim_mc_state_species_view(mc, k - 1, &sv);
            if (rc != AIM_OK) return rc;
            if (sv.is_callback)
                return bie_refuse(rep, "mc_bie_refused_species_callback_density", "species %s is supplied by a density callback", sv.symbol);
            if (!bie_integer(sv.n_particles) || sv.n_particles < 1.0 - 1e-9)
                return bie_refuse(rep, "mc_bie_noninteger_particle_count", "species %s has %g particles (expected an integer >= 1)", sv.symbol, sv.n_particles);
            if (fabs(sv.n_particles - 1.0) > 1e-9)
                return bie_refuse(rep, "mc_bie_same_species_pair_absent", "species %s has %g particles", sv.symbol, sv.n_particles);
            snprintf(c->symbol, sizeof(c->symbol), "%s", sv.symbol);
            c->charge = sv.charge;
            c->mass = sv.mass_me;
        }
        c->nao = view[k].n_raw;
        c->terms = view[k].terms;
        c->own_off = (int32_t *)malloc(((size_t)c->nao + 1u) * sizeof(int32_t));
        if (!c->own_off) return AIM_ERR_NOMEM;
        for (int32_t m = 0; m <= c->nao; ++m) c->own_off[m] = m;
        c->ao_term_off = c->own_off;
        rc = bie_dirac_density_matrix(&view[k], &c->own_dm);
        if (rc != AIM_OK) return rc;
        c->dm_ao = c->own_dm;
        c->n_xc = 0;
    }
    rc = bie_prepare_classical(P, d4->n_atoms, d4->atomic_Z, d4->atom_xyz, d4->nuclear_zeta, rep);
    if (rc != AIM_OK) return rc;
    {
        double net = -P->comp[0].n_part;
        for (int32_t c = 0; c < P->n_classical; ++c) net += P->cl_Z[c];
        for (int32_t k = 1; k < P->n_comp; ++k) net += P->comp[k].n_part * P->comp[k].charge;
        double declared = 0.0;
        const int from_file = aim_mc_state_declared_net_charge(mc, &declared);
        const int has_decl = from_file || (opt && opt->has_net_charge);
        if (P->classical_needs_net_charge && !has_decl)
            return bie_refuse(rep, "mc_bie_classical_assignment_ambiguous",
                              "quantum positive species failed to match a classical nucleus and no net charge was declared to verify the classical assignment");
        rep->net_charge = has_decl ? net : NAN;
        if (from_file && fabs(net - declared) > 1e-6)
            return bie_refuse(rep, "mc_bie_classical_assignment_ambiguous", "the charges the energy contains sum to %+g, the state declares %+g", net, declared);
        if (opt && opt->has_net_charge && fabs(net - opt->net_charge) > 1e-6)
            return bie_refuse(rep, "mc_bie_classical_assignment_ambiguous", "the charges the energy contains sum to %+g, the caller declares %+g", net, opt->net_charge);
    }
    /* the sectors: every pair of charged components; the pair 2-RDM carries the correlation, no tensor is ever replaced by a product */
    double *kap[BIE_MAX_SECTORS] = {NULL}, *kapg[BIE_MAX_SECTORS] = {NULL};
    int32_t plain_x[BIE_MAX_SECTORS] = {0};
    for (int32_t x = 0; x < P->n_comp && rc == AIM_OK; ++x)
        for (int32_t y = x + 1; y < P->n_comp && rc == AIM_OK; ++y) {
            if (P->comp[x].charge * P->comp[y].charge == 0.0) continue;
            int32_t nx = 0, ny = 0;
            const double *Gi = NULL;
            const double *Gr = aim_mc_state_dirac_pair_view(mc, x, y, &nx, &ny, &Gi);
            if (!Gr || nx != view[x].n_nat || ny != view[y].n_nat) {
                rc = bie_refuse(rep, "mc_bie_pair_sector_absent", "the %s-%s pair 2-RDM of the Dirac particles is absent or does not match their spinors", P->comp[x].symbol, P->comp[y].symbol);
                break;
            }
            double trace_err = 0.0;
            rc = bie_dirac_cumulant(&view[x], &view[y], Gr, Gi, 1, &kap[P->n_sector], &trace_err);
            /* the Gaunt operator is bilinear in the currents of the two particles: the full pair 2-RDM, with no product of one-matrices removed */
            if (rc == AIM_OK) { double unused = 0.0; rc = bie_dirac_cumulant(&view[x], &view[y], Gr, Gi, 0, &kapg[P->n_sector], &unused); }
            if (rc == AIM_ERR_RANGE) {
                rc = bie_refuse(rep, "mc_bie_pair_sector_absent", "the %s-%s pair 2-RDM is too large for its transition modes", P->comp[x].symbol, P->comp[y].symbol);
                break;
            }
            if (rc != AIM_OK) break;
            if (!(trace_err <= 1e-8)) {
                rc = bie_refuse(rep, "mc_bie_pair_sector_absent",
                                "the %s-%s pair 2-RDM is not consistent with the one-matrices of the natural spinors (partial traces differ by %.3e)",
                                P->comp[x].symbol, P->comp[y].symbol, trace_err);
                break;
            }
            bie_sector *S = &P->sector[P->n_sector];
            S->x = x;
            S->y = y;
            S->qq = P->comp[x].charge * P->comp[y].charge;
            S->is_ea = (x == 0);
            S->has_gaunt = 1;
            const size_t fxn = bie_dirac_n_functions(view[x].n_nat), fyn = bie_dirac_n_functions(view[y].n_nat);
            plain_x[P->n_sector] = (fxn <= fyn);
            S->n_pairs = (int32_t)(fxn <= fyn ? fxn : fyn);
            ++P->n_sector;
        }
    if (rc != AIM_OK) {
        for (int32_t k = 0; k < BIE_MAX_SECTORS; ++k) { free(kap[k]); free(kapg[k]); }
        return rc;
    }
    for (int32_t k = 0; k < P->n_comp; ++k) {
        bie_comp *c = &P->comp[k];
        c->active = (uint8_t *)calloc((size_t)c->nao, 1);
        if (!c->active) { rc = AIM_ERR_NOMEM; break; }
        for (int32_t m = 0; m < c->nao; ++m)
            for (int32_t n = 0; n < c->nao; ++n)
                if (c->dm_ao[(size_t)m * (size_t)c->nao + (size_t)n] != 0.0) { c->active[m] = 1; break; }
        c->n_modes = 1;
    }
    if (rc != AIM_OK) {
        for (int32_t k = 0; k < BIE_MAX_SECTORS; ++k) { free(kap[k]); free(kapg[k]); }
        return rc;
    }
    for (int32_t k = 0; k < P->n_sector; ++k) {
        bie_sector *S = &P->sector[k];
        S->col_x = P->comp[S->x].n_modes;
        S->col_y = P->comp[S->y].n_modes;
        P->comp[S->x].n_modes += S->n_pairs;
        P->comp[S->y].n_modes += S->n_pairs;
        for (int op = 0; op < 3; ++op) { /* the modes of the three Cartesian currents */
            S->col_gx[op] = P->comp[S->x].n_modes;
            S->col_gy[op] = P->comp[S->y].n_modes;
            P->comp[S->x].n_modes += S->n_pairs;
            P->comp[S->y].n_modes += S->n_pairs;
        }
    }
    for (int32_t k = 0; k < P->n_comp && rc == AIM_OK; ++k) {
        bie_comp *c = &P->comp[k];
        const size_t nn = (size_t)c->nao * (size_t)c->nao;
        if (c->n_modes > P->max_modes) P->max_modes = c->n_modes;
        if (nn > SIZE_MAX / sizeof(double) / (size_t)c->n_modes) { rc = AIM_ERR_RANGE; break; }
        c->mats = (double *)calloc((size_t)c->n_modes * nn, sizeof(double));
        if (!c->mats) { rc = AIM_ERR_NOMEM; break; }
        memcpy(c->mats, c->dm_ao, nn * sizeof(double));
    }
    for (int32_t k = 0; k < P->n_sector && rc == AIM_OK; ++k) {
        bie_sector *S = &P->sector[k];
        const aim_mc_dirac_view *Vx = &view[S->x], *Vy = &view[S->y];
        bie_comp *X = &P->comp[S->x], *Y = &P->comp[S->y];
        const size_t fx = bie_dirac_n_functions(Vx->n_nat), fy = bie_dirac_n_functions(Vy->n_nat);
        const int px = plain_x[k];
        const aim_mc_dirac_view *Vpl = px ? Vx : Vy, *Vco = px ? Vy : Vx;
        bie_comp *Pl = px ? X : Y, *Co = px ? Y : X;
        const int32_t col_pl = px ? S->col_x : S->col_y, col_co = px ? S->col_y : S->col_x;
        const size_t n_pl = px ? fx : fy, n_co = px ? fy : fx;
        const size_t nn_pl = (size_t)Pl->nao * (size_t)Pl->nao, nn_co = (size_t)Co->nao * (size_t)Co->nao;
        double *F = (double *)malloc(nn_co * sizeof(double));
        if (!F) { rc = AIM_ERR_NOMEM; break; }
        for (size_t m = 0; m < n_pl; ++m) {
            bie_dirac_function_matrix(Vpl, 0, m, Pl->mats + (size_t)(col_pl + (int32_t)m) * nn_pl);
            double *partner = Co->mats + (size_t)(col_co + (int32_t)m) * nn_co;
            for (size_t q = 0; q < n_co; ++q) {
                const double cv = px ? kap[k][m * fy + q] : kap[k][q * fy + m];
                if (cv == 0.0) continue;
                bie_dirac_function_matrix(Vco, 0, q, F);
                for (size_t t = 0; t < nn_co; ++t) partner[t] += cv * F[t];
            }
        }
        /* the modes of the currents: the plain side's current functions and, as their partner, the sum of the other side's current functions
         * weighted by the full pair 2-RDM in the real transition basis */
        for (int op = 1; op <= 3; ++op) {
            const int32_t cgp = px ? S->col_gx[op - 1] : S->col_gy[op - 1], cgc = px ? S->col_gy[op - 1] : S->col_gx[op - 1];
            for (size_t m = 0; m < n_pl; ++m) {
                bie_dirac_function_matrix(Vpl, op, m, Pl->mats + (size_t)(cgp + (int32_t)m) * nn_pl);
                double *partner = Co->mats + (size_t)(cgc + (int32_t)m) * nn_co;
                for (size_t q = 0; q < n_co; ++q) {
                    const double cv = px ? kapg[k][m * fy + q] : kapg[k][q * fy + m];
                    if (cv == 0.0) continue;
                    bie_dirac_function_matrix(Vco, op, q, F);
                    for (size_t t = 0; t < nn_co; ++t) partner[t] += cv * F[t];
                }
            }
        }
        free(F);
    }
    for (int32_t k = 0; k < BIE_MAX_SECTORS; ++k) { free(kap[k]); free(kapg[k]); }
    /* The modes of every sector, contracted with the electron repulsion integrals of the primitives, must give the Coulomb expectation value of
     * the pair that the producing route computed from its CI vector and its own pair integrals: the product of the one-matrices plus the cumulant
     * in the real transition basis. A mismatch means that the natural spinors, the pair 2-RDM and the modes do not describe one state. */
    for (int32_t k = 0; k < P->n_sector && rc == AIM_OK; ++k) {
        const bie_sector *S = &P->sector[k];
        const bie_comp *X = &P->comp[S->x], *Y = &P->comp[S->y];
        const size_t nx2 = (size_t)X->nao * (size_t)X->nao, ny2 = (size_t)Y->nao * (size_t)Y->nao;
        if (nx2 > ((size_t)1 << 28) / ny2) continue; /* a pair too large for the dense check: the references of the producing route stand alone */
        double *G = (double *)calloc(nx2 * ny2, sizeof(double));
        if (!G) { rc = AIM_ERR_NOMEM; break; }
        for (size_t a = 0; a < nx2; ++a)
            for (size_t b = 0; b < ny2; ++b) G[a * ny2 + b] = X->dm_ao[a] * Y->dm_ao[b];
        for (int32_t m = 0; m < S->n_pairs; ++m) {
            const double *MX = X->mats + (size_t)(S->col_x + m) * nx2, *MY = Y->mats + (size_t)(S->col_y + m) * ny2;
            for (size_t a = 0; a < nx2; ++a) {
                if (MX[a] == 0.0) continue;
                for (size_t b = 0; b < ny2; ++b) G[a * ny2 + b] += MX[a] * MY[b];
            }
        }
        double sum = 0.0;
        const int32_t src = bie_pair_ao_sum(X, Y, G, &sum);
        free(G);
        if (src == AIM_ERR_NOMEM) { rc = src; break; }
        if (src != AIM_OK) continue;
        const double e_modes = S->qq * sum, e_ref = P->dirac_refs.coulomb[S->x][S->y];
        if (!(fabs(e_modes - e_ref) <= 1e-8 * (1.0 + fabs(e_ref)))) {
            rc = bie_refuse(rep, "mc_bie_pair_sector_absent",
                            "the %s-%s modes give the Coulomb energy %.12f of the pair and the CI vector %.12f: the natural spinors and the pair 2-RDM do not describe one state",
                            P->comp[S->x].symbol, P->comp[S->y].symbol, e_modes, e_ref);
            break;
        }
        /* and the modes of the currents give the Gaunt energy of the pair, -q q' sum_k (J_k | J'_k), that the route computed from its CI vector */
        double *Gg = (double *)calloc(nx2 * ny2, sizeof(double));
        if (!Gg) { rc = AIM_ERR_NOMEM; break; }
        for (int op = 0; op < 3; ++op)
            for (int32_t m = 0; m < S->n_pairs; ++m) {
                const double *MX = X->mats + (size_t)(S->col_gx[op] + m) * nx2, *MY = Y->mats + (size_t)(S->col_gy[op] + m) * ny2;
                for (size_t a = 0; a < nx2; ++a) {
                    if (MX[a] == 0.0) continue;
                    for (size_t b = 0; b < ny2; ++b) Gg[a * ny2 + b] += MX[a] * MY[b];
                }
            }
        double sum_g = 0.0;
        const int32_t grc = bie_pair_ao_sum(X, Y, Gg, &sum_g);
        free(Gg);
        if (grc == AIM_ERR_NOMEM) { rc = grc; break; }
        if (grc != AIM_OK) continue;
        const double eg_modes = -S->qq * sum_g, eg_ref = P->dirac_refs.other[S->x][S->y];
        if (!(fabs(eg_modes - eg_ref) <= 1e-6 * fabs(eg_ref) + 5e-15)) {
            rc = bie_refuse(rep, "mc_bie_pair_sector_absent",
                            "the %s-%s current modes give the Gaunt energy %.12e of the pair and the CI vector %.12e: the natural spinors and the pair 2-RDM do not describe one state",
                            P->comp[S->x].symbol, P->comp[S->y].symbol, eg_modes, eg_ref);
            break;
        }
    }
    for (int32_t k = 0; k < P->n_comp && rc == AIM_OK; ++k) {
        bie_comp *c = &P->comp[k];
        rc = bie_hset_build(c->terms, c->ao_term_off, c->nao, c->n_modes, c->mats, &c->hs);
        if (rc != AIM_OK && rc != AIM_ERR_NOMEM)
            rc = bie_refuse(rep, "mc_bie_pair_sector_absent", "the Hermite table of %s has %d modes and could not be built (status %d)", c->symbol, (int)c->n_modes, (int)rc);
        free(c->mats);
        c->mats = NULL;
    }
    P->mc_scratch = aim_mc_state_scratch_doubles(mc);
    return rc;
}

/* the electrons or a species as a component of the state; the natural orbitals are attached only where a tensor needs them */
static int32_t bie_prepare(const aim_mc_state *mc, const aim_mc_bie_options *opt, bie_prep *P, aim_mc_bie_report *rep)
{
    memset(P, 0, sizeof(*P));
    P->mc = mc;
    int32_t rc = aim_mc_state_get_info(mc, &P->info);
    if (rc != AIM_OK) return rc;
    P->product_declared = aim_mc_state_product_declared(mc) || (opt && opt->declare_hartree_product);
    rep->product_declared = P->product_declared;
    snprintf(rep->coordinate_frame, sizeof(rep->coordinate_frame), "%s", P->info.coordinate_frame);
    const aim_wfn *ew = aim_mc_state_electron_wfn(mc);
    const aim_wfx_4c_density *d4 = aim_mc_state_electron_4c(mc);
    if (!P->info.has_electrons) return bie_refuse(rep, "mc_bie_electron_slot_absent", "the state has no electrons: the field energy needs the electron slot");
    if (aim_mc_state_species_dirac(mc)) return bie_prepare_dirac(mc, opt, P, rep);
    if (!ew && !d4) {
        return bie_refuse(rep, "mc_bie_refused_electron_callback_density",
                          "the electron slot is a callback density: it has no wavefunction, so no Coulomb field of its pair density");
    }
    if (d4) {
        rc = bie_prepare_4c(opt, d4, P, rep);
        if (rc != AIM_OK) return rc;
    } else {
    if (P->info.electron_field == AIM_MC_ELECTRON_FIELD_J0) {
        return bie_refuse(rep, "mc_bie_refused_electron_callback_density",
                          "the electrons are the J0 marginal of a four-component model without its spinors (a scalar wavefunction declared J0): "
                          "no operator-matched field energy");
    }
    if (P->info.electron_field == AIM_MC_ELECTRON_FIELD_2C_PICTURE) {
        return bie_refuse(rep, "mc_bie_refused_two_component_picture",
                          "the electrons are the density of an effective two-component picture: not the density of the operator the host solved");
    }
    {
        const int hrel = bie_wfn_hamiltonian_relativity(ew->hamiltonian);
        if (hrel == 2)
            return bie_refuse(rep, "mc_bie_refused_two_component_picture",
                              "the scalar electronic wavefunction declares a two-component relativistic Hamiltonian ('%s')", ew->hamiltonian);
        if (hrel == 1)
            return bie_refuse(rep, "mc_bie_refused_four_component_state",
                              "the scalar electronic wavefunction declares a relativistic Hamiltonian ('%s') without four-component spinors", ew->hamiltonian);
    }
    if (ew->ks_defined || (ew->pair_unavailable && strstr(ew->pair_unavailable_reason, "ks_") != NULL)) {
        return bie_refuse(rep, "mc_bie_refused_ks_multicomponent", "a Kohn-Sham multicomponent state: its energy holds terms of the functional that no field density describes");
    }
    if (ew->n_edf > 0) return bie_refuse(rep, "mc_bie_refused_effective_core", "an effective core potential is not a Coulomb field");
    if (ew->mo_C_im || aim_wfn_london_active(ew) || ew->wfx_is_spinor || bie_wfn_has_external_field(ew))
        return bie_refuse(rep, "mc_bie_refused_external_field",
                          "complex or London orbitals, a spinor state, an electromagnetic field, a gauge, a pulse, a time or moving nuclei: the partition of a static field-free scalar state only");
    if (ew->pair_unavailable)
        return bie_refuse(rep, "mc_bie_pair_sector_absent", "the electron-electron pair density is unavailable (%s)",
                          ew->pair_unavailable_reason[0] ? ew->pair_unavailable_reason : "declared by the host");
    if (ew->herm_dirty || ew->xc_trunc_residual != 0.0 || (ew->nelec != 0.0 && ew->n_hcenters == 0))
        return bie_refuse(rep, "mc_bie_pair_sector_absent", "the electron pair density is truncated or its Hermite table is not built");
    for (int32_t a = 0; a < ew->n_atoms; ++a)
        if (aim_wfn_is_external_charge(ew, a))
            return bie_refuse(rep, "mc_bie_refused_external_charges", "centre %d is an external point charge without a function", (int)a);
    if (opt && opt->operator_declaration)
        return bie_refuse(rep, "mc_bie_operator_declaration_inapplicable",
                          "an operator is declared for electrons that are nonrelativistic: the declaration applies to four-component electrons only");
    snprintf(P->operator_name, sizeof(P->operator_name), "NR");
    snprintf(P->operator_provenance, sizeof(P->operator_provenance), "nonrelativistic_hamiltonian");
    }

    P->n_comp = 1 + P->info.n_quantum_species;
    if (P->n_comp > AIM_MC_MAX_SPECIES) return bie_refuse(rep, "mc_bie_too_many_species", "%d components", (int)P->n_comp);
    P->n_channels = 3 * P->n_comp + BIE_N_V;
    if (P->n_channels > AIM_BASIN_MAX_CHANNELS) return bie_refuse(rep, "mc_bie_too_many_species", "%d channels need more than the %d of one cubature", (int)P->n_channels, AIM_BASIN_MAX_CHANNELS);

    bie_comp *E = &P->comp[0];
    E->is_electron = 1;
    E->species = -1;
    snprintf(E->symbol, sizeof(E->symbol), "e");
    E->charge = -1.0;
    E->mass = 1.0;
    E->n_part = aim_mc_state_electron_count(mc);
    if (d4) {
        /* the charge density J0 as a density matrix over the primitives, for the references; its fields come from the plan */
        E->nao = d4->n_prims;
        E->terms = d4->terms;
        E->own_off = (int32_t *)malloc(((size_t)d4->n_prims + 1u) * sizeof(int32_t));
        if (!E->own_off) return AIM_ERR_NOMEM;
        for (int32_t k = 0; k <= d4->n_prims; ++k) E->own_off[k] = k;
        E->ao_term_off = E->own_off;
        rc = bie_4c_density_matrix(d4, &E->own_dm);
        if (rc == AIM_OK) rc = bie_4c_check_density_matrix(d4, E->own_dm);
        if (rc == AIM_ERR_NOMEM) return rc;
        if (rc != AIM_OK) return bie_refuse(rep, "mc_bie_pair_sector_absent", "the charge density of the four-component electrons over their primitives does not reproduce the density of the state (status %d)", (int)rc);
        E->dm_ao = E->own_dm;
        E->n_xc = 0;
    } else {
        E->nao = ew->nao;
        E->terms = ew->terms;
        E->ao_term_off = ew->ao_term_off;
        E->dm_ao = ew->dm1_ao;
        E->n_xc = ew->n_xc_modes;
        E->xc_lambda = ew->xc_lambdas;
    }
    if (!E->terms || !E->ao_term_off || !E->dm_ao || E->nao <= 0) return bie_refuse(rep, "mc_bie_pair_sector_absent", "the electron wavefunction holds no density matrix");

    for (int32_t s = 0; s < P->info.n_quantum_species; ++s) {
        aim_mc_species_view sv;
        rc = aim_mc_state_species_view(mc, s, &sv);
        if (rc != AIM_OK) return rc;
        if (sv.is_callback)
            return bie_refuse(rep, "mc_bie_refused_species_callback_density", "species %s is supplied by a density callback", sv.symbol);
        if (!bie_integer(sv.n_particles) || sv.n_particles < 1.0 - 1e-9)
            return bie_refuse(rep, "mc_bie_noninteger_particle_count", "species %s has %g particles (expected an integer >= 1)", sv.symbol, sv.n_particles);
        if (sv.n_particles > 1.5 && sv.charge != 0.0 && !aim_mc_state_ss_tensor(mc, s, s, NULL, NULL))
            return bie_refuse(rep, "mc_bie_same_species_pair_absent",
                              "species %s has %g identical particles and the state carries no pair density of them that matches their one-particle density", sv.symbol, sv.n_particles);
        if (!sv.gamma_prim || sv.n_prims <= 0)
            return bie_refuse(rep, "mc_bie_species_without_orbitals", "species %s has no density matrix over primitives", sv.symbol);
        bie_comp *c = &P->comp[1 + s];
        c->is_electron = 0;
        c->species = s;
        snprintf(c->symbol, sizeof(c->symbol), "%s", sv.symbol);
        c->charge = sv.charge;
        c->mass = sv.mass_me;
        c->n_part = sv.n_particles;
        c->nao = sv.n_prims;
        c->own_terms = (aim_prim_term *)calloc((size_t)sv.n_prims, sizeof(aim_prim_term));
        c->own_off = (int32_t *)malloc(((size_t)sv.n_prims + 1u) * sizeof(int32_t));
        if (!c->own_terms || !c->own_off) return AIM_ERR_NOMEM;
        for (int32_t k = 0; k < sv.n_prims; ++k) {
            memcpy(c->own_terms[k].center, sv.center_xyz + 3 * (size_t)k, 3u * sizeof(double));
            c->own_terms[k].alpha = sv.prim_exp[k];
            c->own_terms[k].weight = 1.0;
            for (int d = 0; d < 3; ++d) c->own_terms[k].exp_xyz[d] = sv.prim_lxyz[3 * (size_t)k + (size_t)d];
            c->own_off[k] = k;
        }
        c->own_off[sv.n_prims] = sv.n_prims;
        c->terms = c->own_terms;
        c->ao_term_off = c->own_off;
        c->dm_ao = sv.gamma_prim;
    }

    rc = d4 ? bie_prepare_classical(P, d4->n_atoms, d4->atomic_Z, d4->atom_xyz, d4->nuclear_zeta, rep)
            : bie_prepare_classical(P, ew->n_atoms, ew->atomic_Z, ew->atom_xyz, ew->nuclear_zeta, rep);
    if (rc != AIM_OK) return rc;
    {
        double net = -P->comp[0].n_part; /* the electrons: N_e of charge -1 */
        for (int32_t c = 0; c < P->n_classical; ++c) net += P->cl_Z[c];
        for (int32_t k = 1; k < P->n_comp; ++k) net += P->comp[k].n_part * P->comp[k].charge;
        /* the charges the energy contains must add up to the net charge that the file or the caller declares, each when given */
        double declared = 0.0;
        const int from_file = aim_mc_state_declared_net_charge(mc, &declared);
        const int has_decl = from_file || (opt && opt->has_net_charge);
        if (P->classical_needs_net_charge && !has_decl)
            return bie_refuse(rep, "mc_bie_classical_assignment_ambiguous",
                              "quantum positive species failed to match a classical nucleus and no net charge was declared to verify the classical assignment");
        rep->net_charge = has_decl ? net : NAN;
        if (from_file && fabs(net - declared) > 1e-6)
            return bie_refuse(rep, "mc_bie_classical_assignment_ambiguous",
                              "the charges the energy contains (%d classical charges, %d species, %g electrons) sum to %+g, the state declares %+g",
                              (int)P->n_classical, (int)(P->n_comp - 1), P->comp[0].n_part, net, declared);
        if (opt && opt->has_net_charge && fabs(net - opt->net_charge) > 1e-6)
            return bie_refuse(rep, "mc_bie_classical_assignment_ambiguous",
                              "the charges the energy contains (%d classical charges, %d species, %g electrons) sum to %+g, the caller declares %+g",
                              (int)P->n_classical, (int)(P->n_comp - 1), P->comp[0].n_part, net, opt->net_charge);
    }

    /* the sectors: every pair of components, and the identical particles of one species among themselves. A tensor makes the sector a
     * cumulant; without one the state must declare a product, and a declared product says nothing of identical particles, whose tensor
     * was required above. */
    double *cum[BIE_MAX_SECTORS] = {NULL};
    int32_t sector_plain_x[BIE_MAX_SECTORS] = {0};
    for (int32_t x = 0; x < P->n_comp && rc == AIM_OK; ++x) {
        for (int32_t y = x; y < P->n_comp && rc == AIM_OK; ++y) {
            if (P->comp[x].charge * P->comp[y].charge == 0.0) continue;
            if (x == y && (x == 0 || P->comp[x].n_part < 1.5)) continue; /* the electrons have their hole modes; one particle has no pair */
            int32_t nx = 0, ny = 0;
            const double *G = (x == 0) ? aim_mc_state_ea_tensor(mc, y - 1, &nx, &ny)
                                       : aim_mc_state_ss_tensor(mc, x - 1, y - 1, &nx, &ny);
            if (!G) {
                if (P->product_declared) continue;
                rc = bie_refuse(rep, "mc_bie_pair_sector_absent",
                                "the %s-%s pair sector carries no tensor and the state declares no Hartree product",
                                P->comp[x].symbol, P->comp[y].symbol);
                break;
            }
            bie_comp *X = &P->comp[x], *Y = &P->comp[y];
            if (x == 0 && !ew) {
                rc = bie_refuse(rep, "mc_bie_pair_sector_absent",
                                "the %s-%s pair tensor of a four-component electron slot is indexed by natural orbitals that the slot does not hold", X->symbol, Y->symbol);
                break;
            }
            for (int side = 0; side < 2 && rc == AIM_OK; ++side) {
                bie_comp *c = side ? Y : X;
                if (c->D) continue;
                if (c->is_electron) {
                    c->n_orb = ew->n_no;
                    c->C = ew->no_C;
                } else {
                    aim_mc_species_view sv;
                    rc = aim_mc_state_species_view(mc, c->species, &sv);
                    if (rc != AIM_OK) break;
                    c->n_orb = sv.n_orb;
                    c->C = sv.mo_C;
                }
                if (c->n_orb <= 0 || !c->C) {
                    rc = bie_refuse(rep, "mc_bie_species_without_orbitals", "component %s has no natural orbitals for its pair tensor", c->symbol);
                    break;
                }
                int32_t n_chk = 0;
                rc = aim_mc_state_orbital_rdm(mc, c->is_electron ? -1 : c->species, &c->D, &n_chk);
                if (rc == AIM_ERR_NOMEM) break;
                if (rc != AIM_OK || n_chk != c->n_orb) {
                    rc = bie_refuse(rep, "mc_bie_species_without_orbitals", "the natural orbitals of %s are not orthonormal in the metric of their basis", c->symbol);
                    break;
                }
            }
            if (rc != AIM_OK) break;
            if (nx != X->n_orb || ny != Y->n_orb) {
                rc = bie_refuse(rep, "mc_bie_pair_sector_absent", "the %s-%s tensor has %d x %d orbitals, the components %d x %d",
                                X->symbol, Y->symbol, (int)nx, (int)ny, (int)X->n_orb, (int)Y->n_orb);
                break;
            }
            bie_sector *S = &P->sector[P->n_sector];
            S->x = x;
            S->y = y;
            S->qq = (x == y ? 0.5 : 1.0) * X->charge * Y->charge;
            S->is_ea = (x == 0);
            const size_t n2x = bie_pair_count(X->n_orb), n2y = bie_pair_count(Y->n_orb);
            sector_plain_x[P->n_sector] = (n2x <= n2y);
            S->n_pairs = (int32_t)(n2x <= n2y ? n2x : n2y);
            rc = bie_sector_cumulant(X, Y, G, &cum[P->n_sector]);
            if (rc == AIM_ERR_RANGE)
                rc = bie_refuse(rep, "mc_bie_pair_sector_absent", "the %s-%s pair tensor is too large for its pair modes (%d x %d orbitals)",
                                X->symbol, Y->symbol, (int)X->n_orb, (int)Y->n_orb);
            if (rc != AIM_OK) break;
            ++P->n_sector;
        }
    }
    if (rc != AIM_OK) {
        for (int32_t k = 0; k < BIE_MAX_SECTORS; ++k) free(cum[k]);
        return rc;
    }

    /* the basis functions that carry density */
    for (int32_t k = 0; k < P->n_comp; ++k) {
        bie_comp *c = &P->comp[k];
        c->active = (uint8_t *)calloc((size_t)c->nao, 1);
        if (!c->active) { rc = AIM_ERR_NOMEM; break; }
        for (int32_t m = 0; m < c->nao; ++m)
            for (int32_t n = 0; n < c->nao; ++n)
                if (c->dm_ao[(size_t)m * (size_t)c->nao + (size_t)n] != 0.0) { c->active[m] = 1; break; }
    }
    if (rc != AIM_OK) {
        for (int32_t k = 0; k < BIE_MAX_SECTORS; ++k) free(cum[k]);
        return rc;
    }
    /* the widths of the tables */
    for (int32_t k = 0; k < P->n_comp; ++k) P->comp[k].n_modes = 1 + (P->comp[k].is_electron ? P->comp[k].n_xc : 0);
    for (int32_t k = 0; k < P->n_sector; ++k) {
        bie_sector *S = &P->sector[k];
        S->col_x = P->comp[S->x].n_modes;
        P->comp[S->x].n_modes += S->n_pairs;
        S->col_y = P->comp[S->y].n_modes;
        P->comp[S->y].n_modes += S->n_pairs;
    }
    /* the mode matrices and the tables */
    for (int32_t k = 0; k < P->n_comp && rc == AIM_OK; ++k) {
        bie_comp *c = &P->comp[k];
        if (k == 0 && P->e4c) continue;
        const size_t nn = (size_t)c->nao * (size_t)c->nao;
        if (c->n_modes > P->max_modes) P->max_modes = c->n_modes;
        if (nn > SIZE_MAX / sizeof(double) / (size_t)c->n_modes) { rc = AIM_ERR_RANGE; break; }
        c->mats = (double *)calloc((size_t)c->n_modes * nn, sizeof(double));
        double *scratch = (double *)malloc(nn * sizeof(double));
        if (!c->mats || !scratch) { free(scratch); rc = AIM_ERR_NOMEM; break; }
        memcpy(c->mats, c->dm_ao, nn * sizeof(double));
        if (c->is_electron) {
            for (int32_t m = 0; m < c->n_xc; ++m) {
                const double *M = aim_wfn_xc_mode_dense(ew, m, scratch);
                if (!M) { rc = bie_refuse(rep, "mc_bie_pair_sector_absent", "the electron hole mode %d has no matrix", (int)m); break; }
                memcpy(c->mats + (size_t)(1 + m) * nn, M, nn * sizeof(double));
            }
        }
        free(scratch);
    }
    for (int32_t k = 0; k < P->n_sector && rc == AIM_OK; ++k) {
        bie_sector *S = &P->sector[k];
        bie_comp *X = &P->comp[S->x], *Y = &P->comp[S->y];
        const size_t n2x = bie_pair_count(X->n_orb), n2y = bie_pair_count(Y->n_orb);
        const int plain_x = sector_plain_x[k];
        bie_comp *Pl = plain_x ? X : Y, *Co = plain_x ? Y : X;
        const int32_t col_pl = plain_x ? S->col_x : S->col_y, col_co = plain_x ? S->col_y : S->col_x;
        const size_t n_pl = plain_x ? n2x : n2y, n_co = plain_x ? n2y : n2x;
        const size_t nn_pl = (size_t)Pl->nao * (size_t)Pl->nao, nn_co = (size_t)Co->nao * (size_t)Co->nao;
        const int32_t no_co = Co->n_orb;
        double *Z = (double *)malloc((size_t)no_co * (size_t)no_co * sizeof(double));
        double *tmp = (double *)malloc((size_t)no_co * (size_t)Co->nao * sizeof(double));
        if (!Z || !tmp) { free(Z); free(tmp); rc = AIM_ERR_NOMEM; break; }
        for (size_t m = 0; m < n_pl; ++m) {
            int32_t lo, hi;
            bie_pair_unindex(m, &lo, &hi);
            bie_pair_mode_matrix(Pl, lo, hi, Pl->mats + (size_t)(col_pl + (int32_t)m) * nn_pl);
            /* the contracted partner: sum over the pairs of the other component of c[p][q] times its pair density */
            memset(Z, 0, (size_t)no_co * (size_t)no_co * sizeof(double));
            for (size_t q = 0; q < n_co; ++q) {
                int32_t qlo, qhi;
                bie_pair_unindex(q, &qlo, &qhi);
                const double cv = plain_x ? cum[k][m * n_co + q] : cum[k][q * n_pl + m];
                if (qlo == qhi) Z[(size_t)qlo * (size_t)no_co + (size_t)qlo] += cv;
                else {
                    Z[(size_t)qlo * (size_t)no_co + (size_t)qhi] += 0.5 * cv;
                    Z[(size_t)qhi * (size_t)no_co + (size_t)qlo] += 0.5 * cv;
                }
            }
            bie_orbital_matrix_to_ao(Co, Z, Co->mats + (size_t)(col_co + (int32_t)m) * nn_co, tmp);
        }
        free(Z);
        free(tmp);
    }
    for (int32_t k = 0; k < BIE_MAX_SECTORS; ++k) free(cum[k]);
    for (int32_t k = 0; k < P->n_comp && rc == AIM_OK; ++k) {
        bie_comp *c = &P->comp[k];
        if (k == 0 && P->e4c) continue;
        rc = bie_hset_build(c->terms, c->ao_term_off, c->nao, c->n_modes, c->mats, &c->hs);
        if (rc != AIM_OK && rc != AIM_ERR_NOMEM) {
            rc = bie_refuse(rep, "mc_bie_pair_sector_absent", "the Hermite table of %s has %d modes and could not be built (status %d)",
                            c->symbol, (int)c->n_modes, (int)rc);
        }
        free(c->mats);
        c->mats = NULL;
    }
    P->mc_scratch = aim_mc_state_scratch_doubles(mc);
    return rc;
}

/* ------------------------------------------------------------------------------------------------------------------ *
 * The channels at a point
 *
 * Per component k: the density, G_k and K_k (3k, 3k + 1, 3k + 2); then the six field terms V_cc, V_ec, V_ee, V_sc, V_es, V_ss. The
 * field of a charged source is q times the field E^+ of its unit positive density. The rays of a basin start at the classical
 * charge A inside it (-1: at the attractor); the field of A never enters a square, so no cancellation of singular terms occurs:
 * |E_tot|^2 - sum_c |E_c|^2 = 2 E_A . E_reg + |E_reg|^2 - sum_{c != A} |E_c|^2.
 * ------------------------------------------------------------------------------------------------------------------ */


typedef struct bie_shared {
    const bie_prep *P;
    int32_t         origin_cl;
    bie_flag       *mixed_flag;   /* set by a sample whose kinetic families are mixed (any worker) */
    int32_t         profile;      /* AIM_MC_BIE_PROFILE: report the radial panels of the integrator */
} bie_shared;

typedef struct bie_ws {
    int64_t n_panels, n_samples;
    aim_4c_field_workspace w4;
    int32_t w4_ready;
    double *mcs;
    double *planes[AIM_MC_MAX_SPECIES];
    double  rho[AIM_MC_MAX_SPECIES], G[AIM_MC_MAX_SPECIES], K[AIM_MC_MAX_SPECIES];
} bie_ws;

static int32_t bie_ws_create(const void *shared, void **out)
{
    const bie_shared *sh = (const bie_shared *)shared;
    const bie_prep *P = sh->P;
    bie_ws *ws = (bie_ws *)calloc(1, sizeof(*ws));
    if (!ws) return AIM_ERR_NOMEM;
    ws->mcs = (double *)malloc(P->mc_scratch * sizeof(double));
    int ok = ws->mcs != NULL;
    for (int32_t k = 0; k < P->n_comp && ok; ++k) {
        ws->planes[k] = (double *)malloc(4u * (size_t)P->comp[k].n_modes * sizeof(double));
        ok = ws->planes[k] != NULL;
    }
    if (!ok) {
        free(ws->mcs);
        for (int32_t k = 0; k < P->n_comp; ++k) free(ws->planes[k]);
        free(ws);
        return AIM_ERR_NOMEM;
    }
    if (P->e4c) {
        const int32_t rc = aim_4c_field_workspace_init(&ws->w4, &P->plan);
        if (rc != AIM_OK) {
            aim_4c_field_workspace_free(&ws->w4);
            free(ws->mcs);
            for (int32_t k = 0; k < P->n_comp; ++k) free(ws->planes[k]);
            free(ws);
            return rc;
        }
        ws->w4_ready = 1;
    }
    *out = ws;
    return AIM_OK;
}

static void bie_ws_destroy(const void *shared, void *workspace)
{
    const bie_shared *sh = (const bie_shared *)shared;
    bie_ws *ws = (bie_ws *)workspace;
    if (!ws) return;
    for (int32_t k = 0; k < sh->P->n_comp; ++k) free(ws->planes[k]);
    if (ws->w4_ready) aim_4c_field_workspace_free(&ws->w4);
    free(ws->mcs);
    free(ws);
}

static double bie_dot3(const double a[3], const double b[3]) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

static void bie_panel_progress(const void *shared, void *workspace, int32_t target, int32_t depth, int32_t disposition,
                               double density_error, double density_budget, const double *channel_errors,
                               const double *channel_budgets)
{
    const bie_shared *sh = (const bie_shared *)shared;
    bie_ws *ws = (bie_ws *)workspace;
    if (!sh->profile || !ws) return;
    if (++ws->n_panels % 2000 != 1) return;
    int worst = -1;
    double ratio = density_budget > 0.0 ? density_error / density_budget : 0.0;
    for (int32_t k = 0; k < sh->P->n_channels; ++k) {
        const double r = channel_budgets[k] > 0.0 ? channel_errors[k] / channel_budgets[k] : 0.0;
        if (r > ratio) { ratio = r; worst = k; }
    }
    fprintf(stderr, "aim-mc-bie-profile panel target=%d n_panels=%lld n_samples=%lld disposition=%d depth=%d worst_channel=%d error_over_budget=%.3g\n",
            (int)target, (long long)ws->n_panels, (long long)ws->n_samples, (int)disposition, (int)depth, worst, ratio);
}

static int32_t bie_sample(const void *shared, void *workspace, const double x[3], double *ch, double *rho_out)
{
    const bie_shared *sh = (const bie_shared *)shared;
    const bie_prep *P = sh->P;
    bie_ws *ws = (bie_ws *)workspace;
    ++ws->n_samples;
    const int32_t nc = P->n_comp;
    double gamma = 0.0, hess[9];
    int32_t rc = aim_mc_state_eval_all(P->mc, x, 2, ws->mcs, &gamma, NULL, hess, ws->rho, ws->G, ws->K);
    if (rc != AIM_OK) return rc;
    if (!isfinite(gamma) || gamma < 0.0 || !aim_all_finite(hess, 9u) ||
        !aim_all_finite(ws->rho, (size_t)nc) || !aim_all_finite(ws->G, (size_t)nc) || !aim_all_finite(ws->K, (size_t)nc))
        return AIM_ERR_RANGE;
    if (P->e4c) {
        /* the gradient family of a Dirac electron: G_D = K_D + (1/4 m_e) Laplacian J0. The evaluator's G of this slot is K_D itself
         * (its two forms are not told apart), so the row is never built from it. */
        double rho_j = 0.0, grad_j[3], hess_j[9];
        rc = aim_wfx_4c_density_eval_point(P->e4c, x, 2, &rho_j, grad_j, hess_j);
        if (rc != AIM_OK) return rc;
        if (!isfinite(rho_j) || !aim_all_finite(hess_j, 9u)) return AIM_ERR_RANGE;
        ws->G[0] = ws->K[0] + 0.25 * (hess_j[0] + hess_j[4] + hess_j[8]);
    }
    if (P->dirac) {
        /* every component is a Dirac particle: its gradient family is G_D = K_D + (1/4 m) Laplacian J0 with its own four-component density,
         * the K of the evaluator being K_D itself (verified against the evaluator's own G before overwrite and against rho_j) */
        for (int32_t k = 0; k < nc; ++k) {
            const aim_wfx_4c_density *dk = aim_mc_state_dirac_d4(P->mc, k);
            if (!dk) return AIM_ERR_ARG;
            if (!(fabs(ws->G[k] - ws->K[k]) <= 1e-9 * (1.0 + fabs(ws->K[k])))) {
                bie_flag_set(sh->mixed_flag);
                return AIM_ERR_RANGE;
            }
            double rho_j = 0.0, grad_j[3], hess_j[9];
            rc = aim_wfx_4c_density_eval_point(dk, x, 2, &rho_j, grad_j, hess_j);
            if (rc != AIM_OK) return rc;
            if (!isfinite(rho_j) || !aim_all_finite(hess_j, 9u)) return AIM_ERR_RANGE;
            if (!(fabs(rho_j - ws->rho[k]) <= 1e-9 * (1.0 + fabs(rho_j)))) {
                bie_flag_set(sh->mixed_flag);
                return AIM_ERR_RANGE;
            }
            ws->G[k] = ws->K[k] + 0.25 / P->comp[k].mass * (hess_j[0] + hess_j[4] + hess_j[8]);
        }
    }
    if (!aim_all_finite(ws->G, (size_t)nc)) return AIM_ERR_RANGE;
    /* One kinetic family for every species: G_s - K_s = (1/4 m_s) Laplacian n_s pointwise, so the sum over the species is a quarter
     * of the Laplacian of the selector field. A mixed family (the evaluator's G of a Dirac electron is K_D itself) fails here. */
    {
        double lhs = 0.0, mag = 0.0;
        for (int32_t k = 0; k < nc; ++k) {
            lhs += ws->G[k] - ws->K[k];
            mag += fabs(ws->G[k]) + fabs(ws->K[k]);
        }
        const double rhs = 0.25 * (hess[0] + hess[4] + hess[8]);
        if (!isfinite(lhs) || !isfinite(rhs)) return AIM_ERR_RANGE;
        if (fabs(lhs - rhs) > 1e-7 * (1.0 + mag + fabs(rhs))) {
            bie_flag_set(sh->mixed_flag);
            return AIM_ERR_RANGE;
        }
    }

    /* the field of every source: the species through their tables, the classical charges by their closed forms */
    double E[AIM_MC_MAX_SPECIES][3];
    double plan_values[AIM_4C_ALLSPACE_N_VALUES] = {0}, plan_nn = 0.0;
    for (int32_t k = 0; k < nc; ++k) {
        const bie_comp *c = &P->comp[k];
        if (k == 0 && P->e4c) {
            /* the electron field of the four-component route (the signed charge density -J0) and its pair channels */
            rc = aim_4c_field_point_ext(&P->plan, &ws->w4, x, plan_values, &plan_nn, E[0]);
            if (rc != AIM_OK) return rc;
            /* the K of the evaluator's electron slot is the signed Dirac kinetic density of the field route: the G_D built from it is then in
             * the family of the sum rule checked above, which cannot see an electron slot whose K is not K_D */
            if (!(fabs(ws->K[0] - plan_values[AIM_4C_ALLSPACE_T_DIRAC_SIGNED]) <= 1e-9 * (1.0 + fabs(ws->K[0])))) {
                bie_flag_set(sh->mixed_flag);
                return AIM_ERR_RANGE;
            }
            continue;
        }
        rc = bie_hset_fields(&c->hs, x, ws->planes[k]);
        if (rc != AIM_OK) return rc;
        const int32_t n = c->n_modes;
        for (int d = 0; d < 3; ++d) E[k][d] = c->charge * ws->planes[k][(size_t)(1 + d) * (size_t)n];
    }
    double EA[3] = {0.0, 0.0, 0.0}, ECo[3] = {0.0, 0.0, 0.0}, sumsq_other = 0.0;
    for (int32_t c = 0; c < P->n_classical; ++c) {
        const double *R = P->cl_xyz + 3 * (size_t)c;
        const double dx[3] = {x[0] - R[0], x[1] - R[1], x[2] - R[2]};
        const double r2 = bie_dot3(dx, dx), r = sqrt(r2), zeta = P->cl_zeta[c];
        if (r2 == 0.0 && !(zeta > 0.0)) return AIM_ERR_RANGE; /* a point charge has no pointwise field-energy value */
        const double f = zeta > 0.0 ? aim_nuclear_gaussian_field_factor(P->cl_Z[c], zeta, r) : P->cl_Z[c] / (r2 * r);
        const double e[3] = {dx[0] * f, dx[1] * f, dx[2] * f};
        if (c == sh->origin_cl) {
            memcpy(EA, e, sizeof(EA));
        } else {
            for (int d = 0; d < 3; ++d) ECo[d] += e[d];
            sumsq_other += bie_dot3(e, e);
        }
    }
    const double EC[3] = {EA[0] + ECo[0], EA[1] + ECo[1], EA[2] + ECo[2]};

    double V[BIE_N_V] = {0.0};
    V[BIE_V_CC] = (bie_dot3(EA, ECo) + 0.5 * (bie_dot3(ECo, ECo) - sumsq_other)) / BIE_FOUR_PI;
    V[BIE_V_EC] = bie_dot3(E[0], EC) / BIE_FOUR_PI;
    if (P->e4c) {
        /* the pair channels of the operator the host solved: the electric volume, plus Gaunt or the full Breit volume */
        V[BIE_V_EE] = plan_values[AIM_4C_ALLSPACE_C_VOLUME] +
                      (P->op_flag == AIM_4C_BIE_GAUNT ? plan_values[AIM_4C_ALLSPACE_G_VOLUME] :
                       P->op_flag == AIM_4C_BIE_BREIT ? plan_values[AIM_4C_ALLSPACE_B_VOLUME] : 0.0);
    } else if (P->dirac) {
        /* one electron: its self-field energy and the hole that removes it cancel exactly (a distinguishable particle has no pair with itself) */
        V[BIE_V_EE] = 0.0;
    } else {
        const bie_comp *e = &P->comp[0];
        const int32_t n = e->n_modes;
        double self = bie_dot3(E[0], E[0]);
        for (int32_t m = 0; m < e->n_xc; ++m) {
            const double f[3] = {ws->planes[0][(size_t)n + (size_t)(1 + m)], ws->planes[0][2u * (size_t)n + (size_t)(1 + m)],
                                 ws->planes[0][3u * (size_t)n + (size_t)(1 + m)]};
            self += e->xc_lambda[m] * bie_dot3(f, f);
        }
        V[BIE_V_EE] = self / BIE_EIGHT_PI;
    }
    for (int32_t k = 1; k < nc; ++k) {
        V[BIE_V_SC] += bie_dot3(E[k], EC) / BIE_FOUR_PI;
        V[BIE_V_ES] += bie_dot3(E[0], E[k]) / BIE_FOUR_PI;
        for (int32_t j = 1; j < k; ++j) V[BIE_V_SS] += bie_dot3(E[j], E[k]) / BIE_FOUR_PI;
        if (P->comp[k].n_part > 1.5) V[BIE_V_SS] += bie_dot3(E[k], E[k]) / BIE_EIGHT_PI; /* identical particles; their sector holds the cumulant */
    }
    for (int32_t s = 0; s < P->n_sector; ++s) {
        const bie_sector *S = &P->sector[s];
        const int32_t nx = P->comp[S->x].n_modes, ny = P->comp[S->y].n_modes;
        const double *px = ws->planes[S->x], *py = ws->planes[S->y];
        double sum = 0.0;
        for (int32_t m = 0; m < S->n_pairs; ++m) {
            const int32_t cx = S->col_x + m, cy = S->col_y + m;
            sum += px[(size_t)nx + (size_t)cx] * py[(size_t)ny + (size_t)cy] +
                   px[2u * (size_t)nx + (size_t)cx] * py[2u * (size_t)ny + (size_t)cy] +
                   px[3u * (size_t)nx + (size_t)cx] * py[3u * (size_t)ny + (size_t)cy];
        }
        V[S->is_ea ? BIE_V_ES : BIE_V_SS] += S->qq * sum / BIE_FOUR_PI;
        if (S->has_gaunt) {
            /* the Gaunt interaction -q q' alpha . alpha' / r of the pair: the field energy density of the three Cartesian currents,
             * -(q q' / 4 pi) sum_k E[J_k] . E[J'_k], summed over the modes of each */
            double sumg = 0.0;
            for (int op = 0; op < 3; ++op)
                for (int32_t m = 0; m < S->n_pairs; ++m) {
                    const int32_t cx = S->col_gx[op] + m, cy = S->col_gy[op] + m;
                    sumg += px[(size_t)nx + (size_t)cx] * py[(size_t)ny + (size_t)cy] + px[2u * (size_t)nx + (size_t)cx] * py[2u * (size_t)ny + (size_t)cy] +
                            px[3u * (size_t)nx + (size_t)cx] * py[3u * (size_t)ny + (size_t)cy];
                }
            V[S->is_ea ? BIE_V_GES : BIE_V_GSS] -= S->qq * sumg / BIE_FOUR_PI;
        }
    }
    for (int32_t k = 0; k < nc; ++k) {
        ch[3 * k + 0] = ws->rho[k];
        ch[3 * k + 1] = ws->G[k];
        ch[3 * k + 2] = ws->K[k];
    }
    for (int32_t v = 0; v < BIE_N_V; ++v) ch[3 * nc + v] = V[v];
    *rho_out = gamma;
    return aim_all_finite(ch, (size_t)P->n_channels) ? AIM_OK : AIM_ERR_RANGE;
}

/* AIM_MC_BIE_PROFILE=2: the channels at a few points of the z axis (private diagnostic of the integrand) */
static void bie_debug_samples(const bie_prep *P)
{
    bie_flag mixed;
    memset((void *)&mixed, 0, sizeof(mixed));
    bie_shared sh;
    sh.P = P;
    sh.origin_cl = -1;
    sh.mixed_flag = &mixed;
    sh.profile = 0;
    void *ws = NULL;
    if (bie_ws_create(&sh, &ws) != AIM_OK) return;
    static const double zs[] = {0.05, 0.3, 1.0, 1.4, 3.0, 10.0, 30.0, 100.0, 1000.0, 1e4, 5e4, 1e5, 5e5};
    for (size_t i = 0; i < sizeof(zs) / sizeof(zs[0]); ++i) {
        const double x[3] = {0.1, 0.2, zs[i]};
        double ch[AIM_BASIN_MAX_CHANNELS], rho = 0.0;
        const int32_t rc = bie_sample(&sh, ws, x, ch, &rho);
        fprintf(stderr, "aim-mc-bie-profile sample z=%g rc=%d Gamma=%.6e", zs[i], (int)rc, rho);
        if (rc == AIM_OK) {
            const int32_t nc = P->n_comp;
            for (int32_t k = 0; k < nc; ++k) fprintf(stderr, " [%s n=%.3e G=%.3e K=%.3e]", P->comp[k].symbol, ch[3 * k], ch[3 * k + 1], ch[3 * k + 2]);
            fprintf(stderr, " V=[cc %.3e ec %.3e ee %.3e sc %.3e es %.3e ss %.3e]", ch[3 * nc], ch[3 * nc + 1], ch[3 * nc + 2], ch[3 * nc + 3], ch[3 * nc + 4], ch[3 * nc + 5]);
            double vsum = 0.0;
            for (int v = 0; v < BIE_N_V; ++v) vsum += ch[3 * nc + v];
            fprintf(stderr, " sumV*r^4=%.5f", vsum * pow(zs[i] * zs[i] + 0.05, 2.0));
        }
        fprintf(stderr, " mixed=%d\n", (int)mixed);
    }
    {
        const int64_t t0 = aim_sym_now_ns();
        const int n_rep = 20000;
        double ch[AIM_BASIN_MAX_CHANNELS], rho = 0.0;
        for (int i = 0; i < n_rep; ++i) {
            const double x[3] = {0.1 + 1e-4 * (double)(i % 7), 0.2, 0.7 + 1e-3 * (double)(i % 11)};
            (void)bie_sample(&sh, ws, x, ch, &rho);
        }
        const int64_t t1 = aim_sym_now_ns();
        fprintf(stderr, "aim-mc-bie-profile sampler_us_per_call=%.2f (%d calls)\n", (double)(t1 - t0) * 1e-3 / (double)n_rep, n_rep);
    }
    bie_ws_destroy(&sh, ws);
}

/* ------------------------------------------------------------------------------------------------------------------ *
 * The basin field: ownership by the selector field, captured balls, the length unit of the case
 * ------------------------------------------------------------------------------------------------------------------ */

/* ln Gamma and grad Gamma / Gamma, finite far into the vacuum where Gamma itself underflows. Every component is evaluated with one
 * common exponent shift (the smallest alpha |r - A|^2 among the terms of its active basis functions), which cancels in the
 * gradient and is subtracted from the logarithm, and the components are combined in log space: ln sum_k w_k n_k with the
 * largest term factored out. The field of the species and of the electrons is a sum of Gaussians, positive wherever it has
 * support, so no cancellation is hidden by the shift. */
typedef struct bie_logfield {
    const aim_density_source *src;
    const bie_prep *P;
    const aim_wfx_4c_density *e4c;
    int32_t n_scratch;
} bie_logfield;

static void bie_cart_factor(int n, double alpha, double d, double *v, double *dv)
{
    double pm = 1.0;
    for (int i = 1; i < n; ++i) pm *= d;
    *v = n > 0 ? pm * d : 1.0;
    *dv = (n > 0 ? (double)n * pm : 0.0) - 2.0 * alpha * d * *v;
}

/* the shifted density n and its gradient of one component at x: 1, or 0 where it vanishes (no basis function reaches x), or -1 where it
 * cannot be evaluated (a non-finite value): a component that fails is not a component that vanishes */
static int bie_comp_log(const bie_comp *c, const double x[3], double *chi, double *ln_n, double g[3])
{
    double shift = 1e300;
    for (int32_t mu = 0; mu < c->nao; ++mu) {
        if (!c->active[mu]) continue;
        for (int32_t t = c->ao_term_off[mu]; t < c->ao_term_off[mu + 1]; ++t) {
            const aim_prim_term *tt = &c->terms[t];
            if (tt->weight == 0.0) continue;
            const double dx = x[0] - tt->center[0], dy = x[1] - tt->center[1], dz = x[2] - tt->center[2];
            const double e = tt->alpha * (dx * dx + dy * dy + dz * dz);
            if (!isfinite(e)) return -1;
            if (e < shift) shift = e;
        }
    }
    if (!(shift < 1e300)) return 0;
    for (int32_t mu = 0; mu < c->nao; ++mu) {
        double a0 = 0.0, a1 = 0.0, a2 = 0.0, a3 = 0.0;
        if (c->active[mu]) {
            for (int32_t t = c->ao_term_off[mu]; t < c->ao_term_off[mu + 1]; ++t) {
                const aim_prim_term *tt = &c->terms[t];
                if (tt->weight == 0.0) continue; /* before the exponential: a term left out of the shift may overflow it */
                const double d[3] = {x[0] - tt->center[0], x[1] - tt->center[1], x[2] - tt->center[2]};
                const double w = tt->weight * exp(-(tt->alpha * (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]) - shift));
                if (w == 0.0) continue;
                double v[3], dv[3];
                for (int k = 0; k < 3; ++k) bie_cart_factor(tt->exp_xyz[k], tt->alpha, d[k], &v[k], &dv[k]);
                a0 += w * v[0] * v[1] * v[2];
                a1 += w * dv[0] * v[1] * v[2];
                a2 += w * v[0] * dv[1] * v[2];
                a3 += w * v[0] * v[1] * dv[2];
            }
        }
        chi[4 * (size_t)mu] = a0;
        chi[4 * (size_t)mu + 1] = a1;
        chi[4 * (size_t)mu + 2] = a2;
        chi[4 * (size_t)mu + 3] = a3;
    }
    double n = 0.0, gx = 0.0, gy = 0.0, gz = 0.0;
    const size_t nao = (size_t)c->nao;
    for (size_t mu = 0; mu < nao; ++mu) {
        if (!c->active[mu]) continue;
        double rowv = 0.0, rowx = 0.0, rowy = 0.0, rowz = 0.0;
        for (size_t nu = 0; nu < nao; ++nu) {
            const double D = c->dm_ao[mu * nao + nu];
            if (D == 0.0) continue;
            rowv += D * chi[4 * nu];
            rowx += D * chi[4 * nu + 1];
            rowy += D * chi[4 * nu + 2];
            rowz += D * chi[4 * nu + 3];
        }
        n += chi[4 * mu] * rowv;
        gx += chi[4 * mu] * rowx + chi[4 * mu + 1] * rowv;
        gy += chi[4 * mu] * rowy + chi[4 * mu + 2] * rowv;
        gz += chi[4 * mu] * rowz + chi[4 * mu + 3] * rowv;
    }
    if (!isfinite(n) || !isfinite(gx + gy + gz)) return -1;
    if (!(n > 0.0)) return 0;
    *ln_n = log(n) - 2.0 * shift;
    g[0] = gx / n;
    g[1] = gy / n;
    g[2] = gz / n;
    return 1;
}

static void bie_log_density(const void *user, const double x[3], double *scratch, double *ln_rho, double g[3])
{
    const bie_logfield *lf = (const bie_logfield *)user;
    const bie_prep *P = lf->P;
    double L[AIM_MC_MAX_SPECIES], G[AIM_MC_MAX_SPECIES][3];
    int ok[AIM_MC_MAX_SPECIES];
    double best = -1e300;
    for (int32_t k = 0; k < P->n_comp; ++k) {
        double ln_n = 0.0;
        int status;
        if (k == 0 && lf->e4c) {
            status = (aim_wfx_4c_log_density_jet(lf->e4c, x, 1, scratch, &ln_n, G[k], NULL) == AIM_OK && isfinite(ln_n)) ? 1 : -1;
        } else {
            status = bie_comp_log(&P->comp[k], x, scratch, &ln_n, G[k]);
        }
        if (status < 0) { /* a component that cannot be evaluated leaves the field unresolved here: never the field of the others */
            *ln_rho = NAN;
            g[0] = g[1] = g[2] = NAN;
            return;
        }
        ok[k] = status;
        L[k] = ok[k] ? ln_n - log(P->comp[k].mass) : -1e300; /* the weight m_e / m_k */
        if (ok[k] && L[k] > best) best = L[k];
    }
    if (best <= -1e299) {
        *ln_rho = -1e300;
        g[0] = g[1] = g[2] = 0.0;
        return;
    }
    double sum = 0.0, gx = 0.0, gy = 0.0, gz = 0.0;
    for (int32_t k = 0; k < P->n_comp; ++k) {
        if (!ok[k]) continue;
        const double w = exp(L[k] - best);
        sum += w;
        gx += w * G[k][0];
        gy += w * G[k][1];
        gz += w * G[k][2];
    }
    *ln_rho = best + log(sum);
    g[0] = gx / sum;
    g[1] = gy / sum;
    g[2] = gz / sum;
}

static int32_t bie_log_hessian(const void *user, const double x[3], double *scratch, double H[9])
{
    const aim_density_source *src = ((const bie_logfield *)user)->src;
    double rho = 0.0, grad[3], hess[9];
    const int32_t rc = src->eval(src->user, x, 2, scratch, &rho, grad, hess);
    if (rc != AIM_OK) return rc;
    if (!(rho > 1e-300) || !isfinite(rho) || !aim_all_finite(grad, 3) || !aim_all_finite(hess, 9)) return AIM_ERR_RANGE;
    for (int i = 0; i < 3; ++i) {
        const double gi = grad[i] / rho;
        for (int j = 0; j < 3; ++j) H[3 * i + j] = hess[3 * i + j] / rho - gi * (grad[j] / rho);
    }
    return aim_all_finite(H, 9) ? AIM_OK : AIM_ERR_RANGE;
}

static double bie_density(const void *user, const double x[3], double *scratch)
{
    const aim_density_source *src = ((const bie_logfield *)user)->src;
    double rho = NAN;
    if (src->eval(src->user, x, 0, scratch, &rho, NULL, NULL) != AIM_OK) return NAN;
    return rho;
}

static void bie_field_params(aim_ctx *ctx, aim_basin_field *field)
{
    field->ray_nprobe = (int32_t)aim_ctx_param_i64_or(ctx, "basin.ray_nprobe", 512);
    field->ray_max_segments = (int32_t)aim_ctx_param_i64_or(ctx, "basin.ray_max_segments", 16);
    field->ray_max_depth = (int32_t)aim_ctx_param_i64_or(ctx, "basin.ray_max_depth", 14);
    field->line_npanel = (int32_t)aim_ctx_param_i64_or(ctx, "basin.line_npanel", 64);
    field->ascent_max_steps = (int32_t)aim_ctx_param_i64_or(ctx, "basin.ascent_max_steps", 6000);
    field->stiff_max_steps = (int32_t)aim_ctx_param_i64_or(ctx, "basin.stiff_max_steps", 3000);
}

static double bie_length_unit(const aim_basin_field *field)
{
    double nearest2 = 1.0;
    for (int32_t kind = 0; kind < 2; ++kind) {
        const double *xyz = kind == 0 ? field->center_xyz : field->attr_xyz;
        const int32_t n = kind == 0 ? field->n_center : field->n_attr;
        for (int32_t i = 0; i < n; ++i)
            for (int32_t j = 0; j < i; ++j) {
                double d2 = 0.0;
                for (int32_t q = 0; q < 3; ++q) {
                    const double d = xyz[3u * (size_t)i + (size_t)q] - xyz[3u * (size_t)j + (size_t)q];
                    d2 += d * d;
                }
                if (d2 > 1e-8 && d2 < nearest2) nearest2 = d2;
            }
    }
    return sqrt(nearest2);
}

static int32_t bie_fit_capture(const aim_basin_field *field, double *cap, double unit)
{
    for (int32_t k = 0; k < field->n_attr; ++k) {
        cap[k] = fmin(cap[k], 0.28 * unit);
        if (!(cap[k] >= 1e-5 * unit)) return AIM_ERR_CONVERGE;
    }
    if (unit >= 1.0) return aim_basin_fit_capture(field, cap);
    aim_basin_view *view = aim_basin_view_create(field, unit);
    if (!view) return AIM_ERR_NOMEM;
    const aim_basin_field *scaled = aim_basin_view_field(view);
    double *scaled_cap = (double *)scaled->attr_cap;
    const int32_t rc = aim_basin_fit_capture(scaled, scaled_cap);
    for (int32_t k = 0; rc >= 0 && k < field->n_attr; ++k) cap[k] = scaled_cap[k] * unit;
    aim_basin_view_destroy(view);
    return rc;
}

static int32_t bie_owner(const aim_basin_field *field, const double xyz[3], double *scratch, int32_t *owner)
{
    int unlisted = 0, captured = 0;
    const double unit = field->unit > 0.0 ? field->unit : 1.0;
    const double scaled[3] = {xyz[0] / unit, xyz[1] / unit, xyz[2] / unit};
    const int32_t a = aim_basin_owner(field, scaled, 3e-7, scratch, NULL, &unlisted, &captured);
    if (!captured || unlisted || a < 0 || a >= field->n_attr) return AIM_ERR_CONVERGE;
    *owner = a;
    return AIM_OK;
}

/* capture radii: a quarter of the distance to the nearest other attractor, kept clear of every centre that another attractor
 * owns and of the other critical points (the rules of the four-component route) */
static int32_t bie_attractors(const aim_density_source *src, const aim_cp *cps, const aim_cp_search_report *search, double *xyz, double *cap)
{
    int32_t n = 0;
    for (int32_t k = 0; k < search->n_written; ++k) {
        const aim_cp *cp = &cps[k];
        if (cp->type != AIM_CP_ATTRACTOR) continue;
        if (!cp->local_test_passed || cp->rank != 3 || cp->signature != -3 || !aim_coords_ok(cp->xyz, 3) ||
            n >= search->counts_nbrc[0])
            return AIM_ERR_CONVERGE;
        memcpy(xyz + 3u * (size_t)n, cp->xyz, 3u * sizeof(double));
        ++n;
    }
    if (n != search->counts_nbrc[0]) return AIM_ERR_CONVERGE;
    for (int32_t a = 0; a < n; ++a) {
        double nearest = DBL_MAX;
        for (int32_t b = 0; b < n; ++b) {
            if (a == b) continue;
            const double d = aim_hypot3(xyz[3 * a] - xyz[3 * b], xyz[3 * a + 1] - xyz[3 * b + 1], xyz[3 * a + 2] - xyz[3 * b + 2]);
            if (!(d > 1e-6) || !isfinite(d)) return AIM_ERR_CONVERGE;
            nearest = fmin(nearest, d);
        }
        cap[a] = fmin(0.28, 0.25 * nearest);
        int32_t own = -1;
        double best_own = 0.35 * 0.35;
        for (int32_t c = 0; c < src->n_centers; ++c) {
            const double *C = src->center_xyz + 3 * (size_t)c;
            const double r2 = (xyz[3 * a] - C[0]) * (xyz[3 * a] - C[0]) + (xyz[3 * a + 1] - C[1]) * (xyz[3 * a + 1] - C[1]) +
                              (xyz[3 * a + 2] - C[2]) * (xyz[3 * a + 2] - C[2]);
            if (!isfinite(r2)) return AIM_ERR_CONVERGE;
            if (r2 > best_own) continue;
            int closest = 1;
            for (int32_t b = 0; b < n; ++b) {
                if (b == a) continue;
                const double b2 = (xyz[3 * b] - C[0]) * (xyz[3 * b] - C[0]) + (xyz[3 * b + 1] - C[1]) * (xyz[3 * b + 1] - C[1]) +
                                  (xyz[3 * b + 2] - C[2]) * (xyz[3 * b + 2] - C[2]);
                if (!(r2 < b2)) { closest = 0; break; }
            }
            if (closest) { best_own = r2; own = c; }
        }
        for (int32_t c = 0; c < src->n_centers; ++c) {
            if (c == own) continue;
            const double *C = src->center_xyz + 3 * (size_t)c;
            const double r2 = (xyz[3 * a] - C[0]) * (xyz[3 * a] - C[0]) + (xyz[3 * a + 1] - C[1]) * (xyz[3 * a + 1] - C[1]) +
                              (xyz[3 * a + 2] - C[2]) * (xyz[3 * a + 2] - C[2]);
            if (!isfinite(r2)) return AIM_ERR_CONVERGE;
            if (r2 > 1e-6) cap[a] = fmin(cap[a], 0.18 * sqrt(r2));
        }
        for (int32_t b = 0; b < search->n_written; ++b) {
            if (cps[b].type == AIM_CP_ATTRACTOR) continue;
            if (!aim_coords_ok(cps[b].xyz, 3)) return AIM_ERR_CONVERGE;
            const double r2 = (xyz[3 * a] - cps[b].xyz[0]) * (xyz[3 * a] - cps[b].xyz[0]) +
                              (xyz[3 * a + 1] - cps[b].xyz[1]) * (xyz[3 * a + 1] - cps[b].xyz[1]) +
                              (xyz[3 * a + 2] - cps[b].xyz[2]) * (xyz[3 * a + 2] - cps[b].xyz[2]);
            if (!(r2 > 0.0) || !isfinite(r2)) return AIM_ERR_CONVERGE;
            cap[a] = fmin(cap[a], 0.38 * sqrt(r2));
        }
        if (!(cap[a] > 0.0) || !isfinite(cap[a])) return AIM_ERR_CONVERGE;
    }
    return AIM_OK;
}

/* ------------------------------------------------------------------------------------------------------------------ *
 * Independent analytic references
 *
 * The energy of the state from the integral engine, term by term, with no use of the field densities: T_e, V_ee, V_ec, V_cc from
 * aim_recompute_total_energy of the electron wavefunction with the nuclei that species replace set to zero charge; T_s and V_sc of
 * each species from the primitive-basis kinetic and nuclear-attraction matrices; the pair sectors as q_x q_y sum Gamma^AO (mu nu|lam sig)
 * over the shell quartets of the composite basis, with Gamma^AO the pair tensor transformed to the AOs, or the product of the two
 * density matrices of a declared Hartree product. They are the numbers the basin sums are held to.
 * ------------------------------------------------------------------------------------------------------------------ */

typedef struct bie_ref {
    double T[AIM_MC_MAX_SPECIES];
    double V[BIE_N_V];
    double total;
} bie_ref;

/* sum_{mu nu lam sig} G[(mu nu), (lam sig)] (mu nu|lam sig), mu nu over the nx AOs of X, lam sig over the ny AOs of Y */
static int32_t bie_pair_ao_sum(const bie_comp *X, const bie_comp *Y, const double *G, double *sum_out)
{
    const int32_t nx = X->nao, ny = Y->nao;
    const int32_t n_ao = nx + ny;
    const int32_t nt_x = X->ao_term_off[nx], nt_y = Y->ao_term_off[ny];
    const size_t n_terms = (size_t)nt_x + (size_t)nt_y;
    int32_t *off = (int32_t *)malloc(((size_t)n_ao + 1u) * sizeof(int32_t));
    aim_prim_term *terms = (aim_prim_term *)malloc(n_terms * sizeof(aim_prim_term));
    if (!off || !terms) { free(off); free(terms); return AIM_ERR_NOMEM; }
    memcpy(terms, X->terms, (size_t)nt_x * sizeof(aim_prim_term));
    memcpy(terms + nt_x, Y->terms, (size_t)nt_y * sizeof(aim_prim_term));
    for (int32_t m = 0; m <= nx; ++m) off[m] = X->ao_term_off[m];
    for (int32_t m = 1; m <= ny; ++m) off[nx + m] = nt_x + Y->ao_term_off[m];
    double zero_z = 0.0, origin[3] = {0.0, 0.0, 0.0};
    aim_wfn comp;
    memset(&comp, 0, sizeof(comp));
    comp.n_atoms = 1;
    comp.atomic_Z = &zero_z;
    comp.atom_xyz = origin;
    comp.nao = n_ao;
    comp.ao_term_off = off;
    comp.terms = terms;
    aim_ints *ints = aim_ints_create(&comp);
    free(off);
    free(terms);
    if (!ints) return AIM_ERR_NOMEM;
    const int32_t n_sh = aim_ints_nshells(ints);
    int32_t rc = AIM_OK;
    int32_t *nfunc = (int32_t *)calloc((size_t)n_sh, sizeof(int32_t));
    int32_t **ao = (int32_t **)calloc((size_t)n_sh, sizeof(int32_t *));
    int32_t *xs = (int32_t *)malloc((size_t)n_sh * sizeof(int32_t));
    int32_t *ys = (int32_t *)malloc((size_t)n_sh * sizeof(int32_t));
    if (!nfunc || !ao || !xs || !ys) rc = AIM_ERR_NOMEM;
    int32_t n_xs = 0, n_ys = 0, maxf = 1;
    for (int32_t s = 0; s < n_sh && rc == AIM_OK; ++s) {
        rc = aim_ints_shell(ints, s, NULL, &nfunc[s], NULL, NULL);
        if (rc != AIM_OK) break;
        ao[s] = (int32_t *)malloc((size_t)nfunc[s] * sizeof(int32_t));
        if (!ao[s]) { rc = AIM_ERR_NOMEM; break; }
        rc = aim_ints_shell(ints, s, NULL, NULL, NULL, ao[s]);
        if (rc != AIM_OK) break;
        int has_x = 0, has_y = 0;
        for (int32_t f = 0; f < nfunc[s]; ++f) {
            if (ao[s][f] < nx) has_x = 1;
            else has_y = 1;
        }
        if (has_x) xs[n_xs++] = s;
        if (has_y) ys[n_ys++] = s;
        if (nfunc[s] > maxf) maxf = nfunc[s];
    }
    double *eri = rc == AIM_OK ? (double *)malloc((size_t)maxf * (size_t)maxf * (size_t)maxf * (size_t)maxf * sizeof(double)) : NULL;
    if (rc == AIM_OK && !eri) rc = AIM_ERR_NOMEM;
    double sum = 0.0, comp_k = 0.0;
    const size_t ny2 = (size_t)ny * (size_t)ny;
    for (int32_t ia = 0; ia < n_xs && rc == AIM_OK; ++ia)
        for (int32_t ib = 0; ib < n_xs && rc == AIM_OK; ++ib)
            for (int32_t ic = 0; ic < n_ys && rc == AIM_OK; ++ic)
                for (int32_t id = 0; id < n_ys && rc == AIM_OK; ++id) {
                    const int32_t sa = xs[ia], sb = xs[ib], sc = ys[ic], sd = ys[id];
                    rc = aim_ints_eri_shells(ints, sa, sb, sc, sd, eri);
                    if (rc != AIM_OK) break;
                    size_t k = 0;
                    for (int32_t fa = 0; fa < nfunc[sa]; ++fa)
                        for (int32_t fb = 0; fb < nfunc[sb]; ++fb)
                            for (int32_t fc = 0; fc < nfunc[sc]; ++fc)
                                for (int32_t fd = 0; fd < nfunc[sd]; ++fd, ++k) {
                                    const int32_t a = ao[sa][fa], b = ao[sb][fb], c = ao[sc][fc], d = ao[sd][fd];
                                    if (a >= nx || b >= nx || c < nx || d < nx) continue;
                                    const double term = G[((size_t)a * (size_t)nx + (size_t)b) * ny2 + (size_t)(c - nx) * (size_t)ny + (size_t)(d - nx)] * eri[k];
                                    const double y = term - comp_k;
                                    const double t = sum + y;
                                    comp_k = (t - sum) - y;
                                    sum = t;
                                }
                }
    free(eri);
    if (ao)
        for (int32_t s = 0; s < n_sh; ++s) free(ao[s]);
    free(ao);
    free(nfunc);
    free(xs);
    free(ys);
    aim_ints_destroy(ints);
    if (rc == AIM_OK) *sum_out = sum;
    return rc;
}

/* Gamma^AO[(mu nu), (lam sig)] of a pair tensor Gamma[i, a, j, b], or of the product of the two density matrices */
static int32_t bie_pair_ao_matrix(const bie_comp *X, const bie_comp *Y, const double *tensor, double **G_out)
{
    const size_t nx = (size_t)X->nao, ny = (size_t)Y->nao;
    /* nx^2 ny^2 doubles, at most 2^28 (2 GiB): a larger pair sector is refused as a reference that cannot be evaluated */
    if (nx == 0 || ny == 0 || nx > 16384u || ny > 16384u || nx * nx > ((size_t)1 << 28) / (ny * ny)) return AIM_ERR_RANGE;
    double *G = (double *)calloc(nx * nx * ny * ny, sizeof(double));
    if (!G) return AIM_ERR_NOMEM;
    if (!tensor) {
        for (size_t m = 0; m < nx; ++m)
            for (size_t n = 0; n < nx; ++n)
                for (size_t l = 0; l < ny; ++l)
                    for (size_t s = 0; s < ny; ++s) G[(m * nx + n) * ny * ny + l * ny + s] = X->dm_ao[m * nx + n] * Y->dm_ao[l * ny + s];
        *G_out = G;
        return AIM_OK;
    }
    const size_t ox = (size_t)X->n_orb, oy = (size_t)Y->n_orb;
    /* A1[i][a][j][sigma] = sum_b Gamma[i,a,j,b] C_Y[b,sigma] */
    double *A1 = (double *)calloc(ox * oy * ox * ny, sizeof(double));
    double *A2 = (double *)calloc(ox * ny * ox * ny, sizeof(double));
    double *A3 = (double *)calloc(ox * ny * nx * ny, sizeof(double));
    if (!A1 || !A2 || !A3) { free(A1); free(A2); free(A3); free(G); return AIM_ERR_NOMEM; }
    for (size_t i = 0; i < ox; ++i)
        for (size_t a = 0; a < oy; ++a)
            for (size_t j = 0; j < ox; ++j)
                for (size_t b = 0; b < oy; ++b) {
                    const double g = tensor[((i * oy + a) * ox + j) * oy + b];
                    if (g == 0.0) continue;
                    for (size_t s = 0; s < ny; ++s) A1[((i * oy + a) * ox + j) * ny + s] += g * Y->C[b * ny + s];
                }
    for (size_t i = 0; i < ox; ++i)
        for (size_t a = 0; a < oy; ++a)
            for (size_t j = 0; j < ox; ++j)
                for (size_t l = 0; l < ny; ++l) {
                    const double ca = Y->C[a * ny + l];
                    if (ca == 0.0) continue;
                    for (size_t s = 0; s < ny; ++s) A2[((i * ny + l) * ox + j) * ny + s] += ca * A1[((i * oy + a) * ox + j) * ny + s];
                }
    for (size_t i = 0; i < ox; ++i)
        for (size_t l = 0; l < ny; ++l)
            for (size_t j = 0; j < ox; ++j)
                for (size_t n = 0; n < nx; ++n) {
                    const double cj = X->C[j * nx + n];
                    if (cj == 0.0) continue;
                    for (size_t s = 0; s < ny; ++s) A3[((i * ny + l) * nx + n) * ny + s] += cj * A2[((i * ny + l) * ox + j) * ny + s];
                }
    for (size_t m = 0; m < nx; ++m)
        for (size_t i = 0; i < ox; ++i) {
            const double ci = X->C[i * nx + m];
            if (ci == 0.0) continue;
            for (size_t l = 0; l < ny; ++l)
                for (size_t n = 0; n < nx; ++n)
                    for (size_t s = 0; s < ny; ++s) G[(m * nx + n) * ny * ny + l * ny + s] += ci * A3[((i * ny + l) * nx + n) * ny + s];
        }
    free(A1); free(A2); free(A3);
    *G_out = G;
    return AIM_OK;
}

static int32_t bie_reference(aim_ctx *ctx, const bie_prep *P, const aim_wfn *ew, bie_ref *ref)
{
    memset(ref, 0, sizeof(*ref));
    if (P->dirac) {
        /* Dirac particles: the expectation values the producing route computed from its CI vector and its own integrals, kinetic energy of
         * every particle and Coulomb part of every pair; the rest of the pair operators (Gaunt) is what the rows do not yet hold. The
         * split must add up to the eigenvalue of the state. */
        const aim_mc_dirac_refs *r = &P->dirac_refs;
        double other = 0.0;
        for (int32_t k = 0; k < P->n_comp; ++k) ref->T[k] = r->kinetic[k];
        for (int32_t x = 0; x < P->n_comp; ++x)
            for (int32_t y = x + 1; y < P->n_comp; ++y) {
                ref->V[x == 0 ? BIE_V_ES : BIE_V_SS] += r->coulomb[x][y];
                ref->V[x == 0 ? BIE_V_GES : BIE_V_GSS] += r->other[x][y];
                other += r->other[x][y];
            }
        ref->total = 0.0;
        for (int32_t k = 0; k < P->n_comp; ++k) ref->total += ref->T[k];
        for (int32_t v = 0; v < BIE_N_V; ++v) ref->total += ref->V[v];
        (void)other;
        /* the kinetic energies, the Coulomb and the Gaunt parts of the pairs add up to the eigenvalue of the state */
        if (!isfinite(ref->total) || !(fabs(ref->total - r->total) <= 1e-9 * (1.0 + fabs(r->total)))) return AIM_ERR_RANGE;
        return AIM_OK;
    }
    if (P->e4c) {
        /* four-component electrons: the analytic contractions of the field route, with the replaced nuclei at zero charge */
        const aim_wfx_4c_density *d = P->e4c;
        double *Zc = (double *)calloc((size_t)(d->n_atoms > 0 ? d->n_atoms : 1), sizeof(double));
        double *Zr = (double *)calloc((size_t)(d->real_n_atoms > 0 ? d->real_n_atoms : 1), sizeof(double));
        if (!Zc || !Zr) { free(Zc); free(Zr); return AIM_ERR_NOMEM; }
        for (int32_t c = 0; c < P->n_classical; ++c) Zc[P->cl_atom[c]] = d->atomic_Z[P->cl_atom[c]];
        if (d->real_atom_map)
            for (int32_t i = 0; i < d->real_n_atoms; ++i) Zr[i] = Zc[d->real_atom_map[i]];
        aim_wfx_4c_density dc = *d;
        dc.atomic_Z = Zc;
        dc.real_atomic_Z = Zr;
        double n_e = 0.0, t_d = 0.0, vne = 0.0, dip[3], e_total = 0.0, e_kept = 0.0, e_ext = 0.0;
        int32_t n_ext = 0;
        int32_t rc = aim_4c_mol_ref_1e(ctx, &dc, &n_e, &t_d, &vne, dip);
        if (rc == AIM_OK) rc = aim_4c_mol_ref_energy(ctx, &dc, P->op_flag, &e_total);
        if (rc == AIM_OK) rc = aim_center_repulsion(dc.n_atoms, dc.atomic_Z, dc.atom_xyz, dc.center_role, &e_kept, &e_ext, &n_ext);
        free(Zc);
        free(Zr);
        if (rc != AIM_OK) return rc;
        ref->T[0] = t_d;
        ref->V[BIE_V_EC] = vne;
        ref->V[BIE_V_CC] = e_kept;
        ref->V[BIE_V_EE] = e_total - t_d - vne - e_kept;
        if (!isfinite(ref->T[0] + ref->V[BIE_V_EC] + ref->V[BIE_V_EE] + ref->V[BIE_V_CC])) return AIM_ERR_RANGE;
    } else {
    /* the electrons: the wavefunction with the replaced nuclei at zero charge */
    {
        double *Zc = (double *)calloc((size_t)(ew->n_atoms > 0 ? ew->n_atoms : 1), sizeof(double));
        if (!Zc) return AIM_ERR_NOMEM;
        for (int32_t c = 0; c < P->n_classical; ++c) Zc[P->cl_atom[c]] = ew->atomic_Z[P->cl_atom[c]];
        aim_wfn cw = *ew;
        cw.atomic_Z = Zc;
        aim_energy_breakdown bd;
        memset(&bd, 0, sizeof(bd));
        const int32_t rc = aim_recompute_total_energy(ctx, &cw, NULL, &bd);
        free(Zc);
        if (rc != AIM_OK) return rc;
        ref->T[0] = bd.e_kinetic;
        ref->V[BIE_V_EC] = bd.e_Vnuc;
        ref->V[BIE_V_EE] = bd.e_2e;
        ref->V[BIE_V_CC] = bd.e_Vnn;
        if (!isfinite(ref->T[0] + ref->V[BIE_V_EC] + ref->V[BIE_V_EE] + ref->V[BIE_V_CC])) return AIM_ERR_RANGE;
    }
    }
    /* the species: kinetic energy and attraction to the classical charges */
    for (int32_t k = 1; k < P->n_comp; ++k) {
        const bie_comp *c = &P->comp[k];
        double zero_z = 0.0, origin[3] = {0.0, 0.0, 0.0};
        aim_wfn pw;
        memset(&pw, 0, sizeof(pw));
        pw.n_atoms = P->n_classical > 0 ? P->n_classical : 1;
        pw.atomic_Z = P->n_classical > 0 ? P->cl_Z : &zero_z;
        pw.atom_xyz = P->n_classical > 0 ? P->cl_xyz : origin;
        pw.nuclear_zeta = P->n_classical > 0 ? P->cl_zeta : NULL;
        pw.nao = c->nao;
        pw.ao_term_off = (int32_t *)c->ao_term_off;
        pw.terms = (aim_prim_term *)c->terms;
        aim_ints *ints = aim_ints_create(&pw);
        if (!ints) return AIM_ERR_NOMEM;
        const size_t nn = (size_t)c->nao * (size_t)c->nao;
        double *S = (double *)malloc(nn * sizeof(double)), *T = (double *)malloc(nn * sizeof(double)), *V = (double *)malloc(nn * sizeof(double));
        int32_t rc = (S && T && V) ? aim_ints_int1e(ints, S, T, V) : AIM_ERR_NOMEM;
        aim_ints_destroy(ints);
        if (rc == AIM_OK) {
            double t = 0.0, v = 0.0;
            for (size_t i = 0; i < nn; ++i) {
                t += c->dm_ao[i] * T[i];
                v += c->dm_ao[i] * V[i];
            }
            ref->T[k] = t / c->mass;
            ref->V[BIE_V_SC] += P->n_classical > 0 ? -c->charge * v : 0.0;
        }
        free(S); free(T); free(V);
        if (rc != AIM_OK) return rc;
    }
    /* the pair sectors: the full pair energy, the product part and the cumulant together */
    for (int32_t x = 0; x < P->n_comp; ++x)
        for (int32_t y = x; y < P->n_comp; ++y) {
            const bie_comp *X = &P->comp[x], *Y = &P->comp[y];
            if (X->charge * Y->charge == 0.0) continue;
            if (x == y && (x == 0 || X->n_part < 1.5)) continue;
            int32_t nx = 0, ny = 0;
            const double *tensor = (x == 0) ? aim_mc_state_ea_tensor(P->mc, y - 1, &nx, &ny)
                                            : aim_mc_state_ss_tensor(P->mc, x - 1, y - 1, &nx, &ny);
            if (x == y && !tensor) return AIM_ERR_UNSUPPORTED;
            double *G = NULL, sum = 0.0;
            int32_t rc = bie_pair_ao_matrix(X, Y, tensor, &G);
            if (rc == AIM_OK) rc = bie_pair_ao_sum(X, Y, G, &sum);
            free(G);
            if (rc != AIM_OK) return rc;
            ref->V[x == 0 ? BIE_V_ES : BIE_V_SS] += (x == y ? 0.5 : 1.0) * X->charge * Y->charge * sum;
        }
    ref->total = 0.0;
    for (int32_t k = 0; k < P->n_comp; ++k) ref->total += ref->T[k];
    for (int32_t v = 0; v < BIE_N_V; ++v) ref->total += ref->V[v];
    return isfinite(ref->total) ? AIM_OK : AIM_ERR_RANGE;
}

/* ------------------------------------------------------------------------------------------------------------------ *
 * The driver
 * ------------------------------------------------------------------------------------------------------------------ */

void aim_mc_bie_options_default(aim_mc_bie_options *opt)
{
    if (!opt) return;
    memset(opt, 0, sizeof(*opt));
    opt->population_tolerance = 5e-5; /* the defaults of the canonical ray routes: 5e-5 electrons, 3e-3 hartree, summed over the basins */
    opt->energy_tolerance = 3e-3;
    opt->host_energy_ha = NAN;
}

static void bie_report_init(aim_mc_bie_report *rep)
{
    memset(rep, 0, sizeof(*rep));
    snprintf(rep->partition, sizeof(rep->partition), "%s", BIE_PARTITION);
    snprintf(rep->kinetic_form, sizeof(rep->kinetic_form), "gradient");
    for (int32_t k = 0; k < AIM_MC_MAX_SPECIES; ++k) rep->ref_T_species[k] = NAN;
    rep->ref_V_cc = rep->ref_V_ec = rep->ref_V_ee = rep->ref_V_sc = rep->ref_V_es = rep->ref_V_ss = rep->ref_V_gaunt_es = rep->ref_V_gaunt_ss = NAN;
    rep->ref_E_total = rep->closure_residual_E = rep->closure_residual_T = NAN;
    for (int v = 0; v < 8; ++v) rep->closure_residual_V[v] = NAN;
    rep->host_energy_ha = rep->host_residual_ref = rep->host_residual_E = NAN;
    rep->net_charge = NAN;
    rep->unlocated_terms[0] = '\0';
    rep->unlocated_energy_ha = 0.0;
    snprintf(rep->expectation_definition, sizeof(rep->expectation_definition),
             "joint_energy_expectation_located_by_3d_one_body_marginal_basins");
    snprintf(rep->rungs, sizeof(rep->rungs),
             "3d_one_body_marginal=computed; clamped_comparator_line=limit_only; joint_manifold=not_computed; mass_conormal=not_computed; "
             "spacetime_worldtube=not_computed");
    rep->status = AIM_OK;
}

int32_t aim_mc_integrate_bie(aim_ctx *ctx, const aim_mc_state *mc, const aim_mc_bie_options *opt_in, int32_t max_basins,
                             aim_mc_bie_basin *basins_out, aim_mc_bie_report *rep)
{
    if (!rep) return AIM_ERR_ARG;
    bie_report_init(rep);
    if (!mc || !basins_out || max_basins < 1 || max_basins > AIM_MC_BIE_MAX_BASINS) {
        rep->status = AIM_ERR_ARG;
        return AIM_ERR_ARG;
    }
    aim_error_detail_clear();
    aim_mc_bie_options opt;
    aim_mc_bie_options_default(&opt);
    if (opt_in) opt = *opt_in;
    if (opt.has_host_energy && !isfinite(opt.host_energy_ha)) {
        rep->status = AIM_ERR_ARG;
        return AIM_ERR_ARG;
    }
    if (!(opt.population_tolerance > 0.0)) opt.population_tolerance = 5e-5;
    if (!(opt.energy_tolerance > 0.0)) opt.energy_tolerance = 3e-3;
    aim_ctx *own_ctx = NULL;
    aim_ctx *use_ctx = ctx;
    if (!use_ctx) {
        own_ctx = aim_ctx_create(AIM_EXEC_OPENMP, 0);
        if (!own_ctx) {
            rep->status = AIM_ERR_NOMEM;
            return AIM_ERR_NOMEM;
        }
        use_ctx = own_ctx;
    }
    const int prof = bie_profile_on();
    const int64_t t_begin = prof ? aim_sym_now_ns() : 0;
    bie_prep P;
    bie_ref ref = {0};
    aim_cp *cps = NULL;
    double *attr_xyz = NULL, *cap = NULL, *scratch = NULL;
    int32_t *origin_cl = NULL;
    aim_density_source src;
    memset(&src, 0, sizeof(src));
    int32_t rc = bie_prepare(mc, &opt, &P, rep);
    if (rc != AIM_OK) goto done;
    snprintf(rep->operator_name, sizeof(rep->operator_name), "%s", P.operator_name);
    snprintf(rep->operator_provenance, sizeof(rep->operator_provenance), "%s", P.operator_provenance);
    bie_profile(prof, t_begin, "prepared", -1, P.n_channels);
    if (prof && getenv("AIM_MC_BIE_PROFILE") && strcmp(getenv("AIM_MC_BIE_PROFILE"), "2") == 0) bie_debug_samples(&P);
    rep->n_species = P.n_comp;
    rep->n_classical = P.n_classical;
    snprintf(rep->field_label, sizeof(rep->field_label), "%s", P.info.field_label);
    rep->selector_tier = P.info.selector_tier;
    const aim_wfn *ew = aim_mc_state_electron_wfn(mc);

    if (P.e4c && !P.dirac) {
        rc = bie_4c_plan(&P, rep);
        if (rc != AIM_OK) goto done;
    }
    /* The analytic references come first: they cost seconds where the integration costs hours, and a declared operator that the host's
     * total does not confirm is refused before any of it. */
    int have_ref = 0;
    if (!opt.skip_reference) {
        const int32_t rrc = bie_reference(use_ctx, &P, ew, &ref);
        bie_profile(prof, t_begin, "references", -1, rrc);
        if (rrc != AIM_OK) {
            rc = rrc == AIM_ERR_NOMEM ? rrc : bie_refuse(rep, "mc_bie_reference_unavailable", "the analytic references of the state could not be evaluated (status %d)", (int)rrc);
            goto done;
        }
        have_ref = 1;
        rep->ref_E_total = ref.total;
        {
            double ref_T_sum = 0.0;
            for (int32_t k = 0; k < P.n_comp; ++k) {
                rep->ref_T_species[k] = ref.T[k];
                ref_T_sum += ref.T[k];
            }
            (void)ref_T_sum;
            rep->ref_V_cc = ref.V[BIE_V_CC]; rep->ref_V_ec = ref.V[BIE_V_EC]; rep->ref_V_ee = ref.V[BIE_V_EE];
            rep->ref_V_sc = ref.V[BIE_V_SC]; rep->ref_V_es = ref.V[BIE_V_ES]; rep->ref_V_ss = ref.V[BIE_V_SS];
            rep->ref_V_gaunt_es = ref.V[BIE_V_GES]; rep->ref_V_gaunt_ss = ref.V[BIE_V_GSS];
        }
        if (opt.has_host_energy) {
            const double total_with_unlocated = ref.total + rep->unlocated_energy_ha;
            rep->host_energy_ha = opt.host_energy_ha;
            rep->host_residual_ref = total_with_unlocated - opt.host_energy_ha;
            /* a declared operator is accepted only if it reproduces the host's total on a lab_pinned state */
            if (P.operator_declared) {
                if (strcmp(rep->coordinate_frame, "lab_pinned") != 0) {
                    rc = bie_refuse(rep, "mc_bie_operator_not_reproduced",
                                    "comparing a declared operator %s against --host-energy requires a lab_pinned state (coordinate frame is '%s')",
                                    P.operator_name, rep->coordinate_frame);
                    goto done;
                }
                if (!isfinite(rep->host_residual_ref) || fabs(rep->host_residual_ref) > 1e-6) {
                    rc = bie_refuse(rep, "mc_bie_operator_not_reproduced",
                                    "the declared operator %s gives %.10f hartree for the state, the host reports %.10f (difference %+.3e): the host solved another operator",
                                    P.operator_name, total_with_unlocated, opt.host_energy_ha, rep->host_residual_ref);
                    goto done;
                }
            }
        }
    } else if (P.operator_declared && opt.has_host_energy) {
        rc = bie_refuse(rep, "mc_bie_reference_unavailable",
                        "a declared operator is confirmed against the host's total only through the analytic energy of the state, and the references were skipped");
        goto done;
    }

    if (opt.references_only) {
        if (!have_ref) {
            rc = bie_refuse(rep, "mc_bie_reference_unavailable", "references_only asks for the analytic references and they are skipped");
        } else {
            rep->sum_Gamma_N = NAN;
            rc = AIM_OK;
        }
        goto done;
    }
    rc = aim_mc_state_as_density_source(mc, &src);
    if (rc != AIM_OK) goto done;
    cps = (aim_cp *)calloc(256, sizeof(*cps));
    aim_cp_search_report cr;
    memset(&cr, 0, sizeof(cr));
    if (!cps) { rc = AIM_ERR_NOMEM; goto done; }
    rc = aim_search_critical_points_source(use_ctx, &src, NULL, 256, cps, &cr);
    /* a diffuse species (positrons, anions) can still have density on the faces of the default box, and points outside it: the search is
     * repeated in a larger box, and refused below if the density reaches the faces of the largest one */
    for (double margin = 1.5 * aim_ctx_param_f64_or(use_ctx, "cp.box_margin", 12.0);
         (rc == AIM_OK || rc == AIM_ERR_CONVERGE) && (cr.status_flags & AIM_CPS_DENSITY_AT_BOX) && margin < 41.0; margin *= 1.5) {
        const aim_cp_search_options wider = {0.0, margin, 0, 0};
        memset(cps, 0, 256u * sizeof(*cps));
        memset(&cr, 0, sizeof(cr));
        rc = aim_search_critical_points_source(use_ctx, &src, &wider, 256, cps, &cr);
    }
    if (rc == AIM_ERR_NOMEM) goto done;
    if ((rc != AIM_OK && rc != AIM_ERR_CONVERGE) || cr.counts_nbrc[0] <= 0 || cr.counts_nbrc[0] > cr.n_written ||
        cr.n_written != cr.n_found || cr.n_degenerate || cr.n_local_test_failed || (cr.status_flags & ~AIM_CPS_BELOW_FLOOR_ZEROS)) {
        rc = bie_refuse(rep, "mc_bie_field_unresolved", "the critical-point search of %s is incomplete (status %d, flags 0x%x, %d degenerate)",
                        P.info.field_label, (int)rc, (unsigned)cr.status_flags, (int)cr.n_degenerate);
        goto done;
    }
    const int32_t nattr = cr.counts_nbrc[0];
    bie_profile(prof, t_begin, "critical-points", -1, nattr);
    if (nattr > max_basins) {
        rc = bie_refuse(rep, "mc_bie_basin_count", "%d attractors, the caller's table holds %d", (int)nattr, (int)max_basins);
        goto done;
    }
    attr_xyz = (double *)malloc(3u * (size_t)nattr * sizeof(double));
    cap = (double *)malloc((size_t)nattr * sizeof(double));
    origin_cl = (int32_t *)malloc((size_t)nattr * sizeof(int32_t));
    if (!attr_xyz || !cap || !origin_cl) { rc = AIM_ERR_NOMEM; goto done; }
    rc = bie_attractors(&src, cps, &cr, attr_xyz, cap);
    if (rc != AIM_OK) {
        rc = bie_refuse(rep, "mc_bie_field_unresolved", "the attractors of %s cannot be given capture balls", P.info.field_label);
        goto done;
    }
    aim_basin_field field;
    memset(&field, 0, sizeof(field));
    bie_logfield lf;
    lf.src = &src;
    lf.P = &P;
    lf.e4c = aim_mc_state_electron_4c(mc);
    {
        size_t need = (size_t)src.n_scratch;
        size_t basis = 16u;
        for (int32_t k = 0; k < P.n_comp; ++k) basis += 4u * (size_t)P.comp[k].nao;
        if (lf.e4c) basis += 80u * (size_t)(lf.e4c->n_active_spinors > 0 ? lf.e4c->n_active_spinors : 1);
        if (basis > need) need = basis;
        lf.n_scratch = (int32_t)need;
        field.n_scratch = (aim_int)need;
    }
    field.user = &lf;
    scratch = (double *)malloc(((size_t)field.n_scratch + 64u) * sizeof(double));
    if (!scratch) { rc = AIM_ERR_NOMEM; goto done; }
    field.log_density = bie_log_density;
    field.log_hessian = bie_log_hessian;
    field.density = bie_density;
    field.n_attr = nattr;
    field.attr_xyz = attr_xyz;
    field.attr_cap = cap;
    field.n_center = src.n_centers;
    field.center_xyz = src.center_xyz;
    field.unit = 1.0;
    bie_field_params(use_ctx, &field);
    const double unit = bie_length_unit(&field);
    rc = bie_fit_capture(&field, cap, unit);
    if (rc != 0) {
        if (rc > 0) rc = AIM_ERR_CONVERGE;
        rc = bie_refuse(rep, "mc_bie_field_unresolved", "the capture balls of %s could not be verified", P.info.field_label);
        goto done;
    }
    bie_profile(prof, t_begin, "capture-verified", -1, 0);
    /* the classical charge in each basin, from the exact ownership of its position */
    for (int32_t a = 0; a < nattr; ++a) origin_cl[a] = -1;
    {
        aim_basin_view *view = unit < 1.0 ? aim_basin_view_create(&field, unit) : NULL;
        if (unit < 1.0 && !view) { rc = AIM_ERR_NOMEM; goto done; }
        const aim_basin_field *ownership = view ? aim_basin_view_field(view) : &field;
        for (int32_t c = 0; c < P.n_classical && rc == AIM_OK; ++c) {
            int32_t own = -1;
            const int32_t orc = bie_owner(ownership, P.cl_xyz + 3 * (size_t)c, scratch, &own);
            if (orc != AIM_OK) {
                rc = bie_refuse(rep, "mc_bie_field_unresolved", "the owner of classical charge %d (Z = %g) is unresolved", (int)c, P.cl_Z[c]);
            } else if (origin_cl[own] >= 0) {
                rc = bie_refuse(rep, "mc_bie_multi_puncture_basin", "classical charges %d and %d lie in one basin of %s", (int)origin_cl[own], (int)c, P.info.field_label);
            } else {
                origin_cl[own] = c;
            }
        }
        aim_basin_view_destroy(view);
        if (rc != AIM_OK) goto done;
    }

    const int32_t nc = P.n_comp, nch = P.n_channels;
    aim_ray_tol tol;
    memset(&tol, 0, sizeof(tol));
    tol.N = opt.population_tolerance / (double)nattr;
    tol.E = opt.energy_tolerance / (double)nattr;
    tol.L = fmin(1e-5, opt.population_tolerance);
    tol.n_channels = nch;
    {
        /* The energy budget is shared by the kinetic channels and the field channels that carry it: the six Coulomb field channels, and the two Gaunt
         * channels only in a state of Dirac particles, where they have budgets of their own (below). Every other state is integrated with the share
         * it had before the Gaunt channels existed, so that its rows do not move with the number of channels of the cubature (they did, by up to
         * 4e-5 hartree in a field term of HeH+, when the share was taken over all eight). */
        const int32_t nv_share = P.dirac ? BIE_N_V : BIE_N_V - 2;
        const double e_abs = opt.energy_tolerance / (double)nattr / (double)(nc + nv_share);
        for (int32_t k = 0; k < nc; ++k) {
            tol.channel_abs[3 * k + 0] = opt.population_tolerance / (double)nattr;
            tol.channel_abs[3 * k + 1] = e_abs;
            tol.channel_abs[3 * k + 2] = e_abs;
        }
        for (int32_t v = 0; v < BIE_N_V; ++v) tol.channel_abs[3 * nc + v] = e_abs;
        /* the Gaunt channels of Dirac particles are about 1e-8 hartree and below: their budget is a thousandth of their analytic energy (and
         * never above the others), a floor of 1e-13 hartree per basin, so that the cubature resolves them instead of reading them as zero */
        if (P.dirac && have_ref) {
            const int32_t gv[2] = {BIE_V_GES, BIE_V_GSS};
            for (int g = 0; g < 2; ++g) tol.channel_abs[3 * nc + gv[g]] = fmin(e_abs, fmax(1e-3 * fabs(ref.V[gv[g]]) / (double)nattr, 1e-13));
        }
    }
    int32_t n_unconverged = 0;
    bie_flag mixed_flag;
    memset((void *)&mixed_flag, 0, sizeof(mixed_flag));
    for (int32_t a = 0; a < nattr; ++a) {
        bie_shared shared;
        shared.P = &P;
        shared.origin_cl = origin_cl[a];
        shared.mixed_flag = &mixed_flag;
        shared.profile = prof;
        aim_basin_channel_field channels;
        memset(&channels, 0, sizeof(channels));
        channels.shared = &shared;
        channels.n_channels = nch;
        channels.workspace_create = bie_ws_create;
        channels.workspace_destroy = bie_ws_destroy;
        channels.sample = bie_sample;
        if (prof) channels.panel_progress = bie_panel_progress;
        channels.phi_fold = 1;
        aim_basin_field target = field;
        target.target = a;
        target.channels = &channels;
        if (origin_cl[a] >= 0) {
            memcpy(target.origin, P.cl_xyz + 3 * (size_t)origin_cl[a], 3u * sizeof(double));
            target.origin_Z = P.cl_Z[origin_cl[a]];
            target.origin_zeta = P.cl_zeta[origin_cl[a]];
        } else {
            memcpy(target.origin, attr_xyz + 3 * (size_t)a, 3u * sizeof(double));
            target.origin_Z = 0.0;
            target.origin_zeta = 0.0;
        }
        aim_ray_accum part;
        memset(&part, 0, sizeof(part));
        part.n_channels = nch;
        aim_basin_report measured;
        memset(&measured, 0, sizeof(measured));
        aim_basin_view *view = unit < 1.0 ? aim_basin_view_create(&target, unit) : NULL;
        if (unit < 1.0 && !view) { rc = AIM_ERR_NOMEM; goto done; }
        const aim_basin_field *scaled = view ? aim_basin_view_field(view) : &target;
        const int32_t crc = aim_basin_cubature(use_ctx, scaled, &tol, opt.max_rays > 0 ? opt.max_rays : BIE_DEFAULT_MAX_RAYS, &part, &measured);
        aim_basin_view_destroy(view);
        bie_profile(prof, t_begin, "basin-cubature", a, measured.n_rays);
        if (bie_flag_get(&mixed_flag)) {
            rc = bie_refuse(rep, "mc_bie_mixed_kinetic_family",
                            "the sum over the species of (G_s - K_s) is not a quarter of the Laplacian of %s at a sample point: the species are not in one kinetic family",
                            P.info.field_label);
            goto done;
        }
        if (crc != AIM_OK && crc != AIM_ERR_CONVERGE) { rc = crc; goto done; }
        aim_mc_bie_basin *B = &basins_out[a];
        memset(B, 0, sizeof(*B));
        B->attractor_index = a;
        B->classical_origin = origin_cl[a];
        B->classical_atom = origin_cl[a] >= 0 ? P.cl_atom[origin_cl[a]] : -1;
        memcpy(B->attractor_xyz, attr_xyz + 3 * (size_t)a, 3u * sizeof(double));
        const int ok = crc == AIM_OK && measured.converged && !part.n_unresolved_nodes && !part.n_unresolved_rays &&
                       !part.n_unlisted_max_nodes && !part.n_coordinate_limit_events && part.n_channels == nch;
        B->converged = ok;
        if (!ok) ++n_unconverged;
        B->Gamma_N = part.N;
        B->error_N = measured.radial_error_N + measured.angular_error_N;
        B->n_species = nc;
        double err_T = 0.0, err_V = 0.0, err_K = 0.0;
        for (int32_t k = 0; k < nc; ++k) {
            aim_mc_species_basin *sb = &B->species[k];
            snprintf(sb->symbol, sizeof(sb->symbol), "%s", P.comp[k].symbol);
            sb->mass_weight = 1.0 / P.comp[k].mass;
            sb->N_s = part.channel[3 * k + 0];
            sb->Gamma_N_s = sb->mass_weight * sb->N_s;
            sb->G_s = part.channel[3 * k + 1];
            sb->K_s = part.channel[3 * k + 2];
            sb->L_s = sb->K_s - sb->G_s;
            B->T_G += sb->G_s;
            B->T_K += sb->K_s;
            err_T += part.err_channel[3 * k + 1] + part.angular_error_channel[3 * k + 1];
            err_K += part.err_channel[3 * k + 2] + part.angular_error_channel[3 * k + 2];
        }
        B->V_cc = part.channel[3 * nc + BIE_V_CC];
        B->V_ec = part.channel[3 * nc + BIE_V_EC];
        B->V_ee = part.channel[3 * nc + BIE_V_EE];
        B->V_sc = part.channel[3 * nc + BIE_V_SC];
        B->V_es = part.channel[3 * nc + BIE_V_ES];
        B->V_ss = part.channel[3 * nc + BIE_V_SS];
        B->V_gaunt_es = part.channel[3 * nc + BIE_V_GES];
        B->V_gaunt_ss = part.channel[3 * nc + BIE_V_GSS];
        for (int32_t v = 0; v < BIE_N_V; ++v) err_V += part.err_channel[3 * nc + v] + part.angular_error_channel[3 * nc + v];
        B->V_BIE = B->V_cc + B->V_ec + B->V_ee + B->V_sc + B->V_es + B->V_ss + B->V_gaunt_es + B->V_gaunt_ss;
        B->E_BIE = B->T_G + B->V_BIE;
        B->error_E = err_T + err_V;
        B->T_form_difference = B->T_G - B->T_K;
        /* the sum rule is a check on the integration, so its threshold does not loosen with the requested budget */
        B->zero_flux = fabs(B->T_form_difference) <= fmin(5.0 * (err_T + err_K), 1e-5 * (1.0 + fabs(B->T_G))) + 1e-9;
        rep->n_points += measured.n_points;
    }
    rep->n_basins = nattr;
    rep->n_unconverged_basins = n_unconverged;
    for (int32_t a = 0; a < nattr; ++a) {
        const aim_mc_bie_basin *B = &basins_out[a];
        rep->sum_Gamma_N += B->Gamma_N;
        rep->sum_T_G += B->T_G;
        rep->sum_T_K += B->T_K;
        rep->sum_V_cc += B->V_cc; rep->sum_V_ec += B->V_ec; rep->sum_V_ee += B->V_ee;
        rep->sum_V_sc += B->V_sc; rep->sum_V_es += B->V_es; rep->sum_V_ss += B->V_ss;
        rep->sum_V_gaunt_es += B->V_gaunt_es; rep->sum_V_gaunt_ss += B->V_gaunt_ss;
        rep->sum_V_BIE += B->V_BIE;
        rep->sum_E_BIE += B->E_BIE;
        rep->sum_error_E += B->error_E;
        if (fabs(B->T_form_difference) > rep->max_abs_T_form_difference) rep->max_abs_T_form_difference = fabs(B->T_form_difference);
        for (int32_t k = 0; k < nc; ++k) {
            rep->sum_N_species[k] += B->species[k].N_s;
            rep->sum_G_species[k] += B->species[k].G_s;
        }
    }
    bie_profile(prof, t_begin, "basins-done", -1, 0);
    if (have_ref) {
        /* an unfinished estimate refuses the affected result (CONVENTIONS.md, Section 2): with a basin unconverged the sums are kept raw and flagged
         * and no residual against the references is formed */
        double ref_T = 0.0;
        for (int32_t k = 0; k < nc; ++k) {
            rep->ref_T_species[k] = ref.T[k];
            ref_T += ref.T[k];
        }
        rep->ref_V_cc = ref.V[BIE_V_CC]; rep->ref_V_ec = ref.V[BIE_V_EC]; rep->ref_V_ee = ref.V[BIE_V_EE];
        rep->ref_V_sc = ref.V[BIE_V_SC]; rep->ref_V_es = ref.V[BIE_V_ES]; rep->ref_V_ss = ref.V[BIE_V_SS];
        rep->ref_V_gaunt_es = ref.V[BIE_V_GES]; rep->ref_V_gaunt_ss = ref.V[BIE_V_GSS];
        rep->ref_E_total = ref.total;
        if (n_unconverged == 0) {
            rep->closure_residual_E = rep->sum_E_BIE - ref.total;
            rep->closure_residual_T = rep->sum_T_G - ref_T;
            rep->closure_residual_V[0] = rep->sum_V_cc - ref.V[BIE_V_CC];
            rep->closure_residual_V[1] = rep->sum_V_ec - ref.V[BIE_V_EC];
            rep->closure_residual_V[2] = rep->sum_V_ee - ref.V[BIE_V_EE];
            rep->closure_residual_V[3] = rep->sum_V_sc - ref.V[BIE_V_SC];
            rep->closure_residual_V[4] = rep->sum_V_es - ref.V[BIE_V_ES];
            rep->closure_residual_V[5] = rep->sum_V_ss - ref.V[BIE_V_SS];
            rep->closure_residual_V[6] = rep->sum_V_gaunt_es - ref.V[BIE_V_GES];
            rep->closure_residual_V[7] = rep->sum_V_gaunt_ss - ref.V[BIE_V_GSS];
        }
    }
    if (opt.has_host_energy && isfinite(opt.host_energy_ha)) {
        rep->host_energy_ha = opt.host_energy_ha;
        if (n_unconverged == 0) rep->host_residual_E = rep->sum_E_BIE - opt.host_energy_ha;
        if (have_ref) rep->host_residual_ref = ref.total - opt.host_energy_ha;
    }
    rc = n_unconverged > 0 ? AIM_ERR_CONVERGE : AIM_OK;
done:
    rep->status = rc;
    free(cps);
    free(attr_xyz);
    free(cap);
    free(origin_cl);
    free(scratch);
    bie_prep_free(&P);
    if (own_ctx) aim_ctx_destroy(own_ctx);
    return rc;
}

/* The classical point charges of the energy of a state: the nuclei of its electron wavefunction that no quantum species replaces, with the
 * assignment of the canonical route above (which refuses the ambiguous ones). The arrays are malloc'ed, n_out is the count; for the
 * Shahbazian comparator of the legacy wall, which takes the same charges. AIM_ERR_UNSUPPORTED: the assignment is ambiguous or the
 * electrons are not a wavefunction. */
AIM_INTERNAL int32_t aim_mc_bie_classical_charges(const aim_mc_state *mc, int32_t *n_out, double **z_out, double **xyz_out)
{
    if (!mc || !n_out || !z_out || !xyz_out) return AIM_ERR_ARG;
    *n_out = 0;
    *z_out = *xyz_out = NULL;
    bie_prep P;
    memset(&P, 0, sizeof(P));
    P.mc = mc;
    int32_t rc = aim_mc_state_get_info(mc, &P.info);
    if (rc != AIM_OK) return rc;
    const aim_wfn *ew = aim_mc_state_electron_wfn(mc);
    const aim_wfx_4c_density *d4 = aim_mc_state_electron_4c(mc);
    if (!ew && !d4) return AIM_ERR_UNSUPPORTED;
    aim_mc_bie_report scratch;
    bie_report_init(&scratch);
    rc = d4 ? bie_prepare_classical(&P, d4->n_atoms, d4->atomic_Z, d4->atom_xyz, d4->nuclear_zeta, &scratch)
            : bie_prepare_classical(&P, ew->n_atoms, ew->atomic_Z, ew->atom_xyz, ew->nuclear_zeta, &scratch);
    if (rc == AIM_OK) {
        /* the guard of the canonical route: the charges must add up to the net charge the file declares, or the nuclei of a model state that uses
         * light species for them would be counted twice */
        double declared = 0.0;
        const int from_file = aim_mc_state_declared_net_charge(mc, &declared);
        if (P.classical_needs_net_charge && !from_file) {
            rc = AIM_ERR_UNSUPPORTED;
            aim_error_detail_set("mc_bie_classical_assignment_ambiguous: quantum positive species failed to match a classical nucleus and no net charge was declared");
        } else if (from_file) {
            double net = -aim_mc_state_electron_count(mc);
            for (int32_t c = 0; c < P.n_classical; ++c) net += P.cl_Z[c];
            for (int32_t s = 0; s < P.info.n_quantum_species; ++s) {
                aim_mc_species_view sv;
                if (aim_mc_state_species_view(mc, s, &sv) == AIM_OK) net += sv.n_particles * sv.charge;
            }
            if (fabs(net - declared) > 1e-6) rc = AIM_ERR_UNSUPPORTED;
        }
    }
    if (rc == AIM_OK) {
        const size_t n = (size_t)P.n_classical;
        double *z = (double *)malloc((n > 0 ? n : 1) * sizeof(double));
        double *xyz = (double *)malloc(3u * (n > 0 ? n : 1) * sizeof(double));
        if (!z || !xyz) {
            free(z);
            free(xyz);
            rc = AIM_ERR_NOMEM;
        } else {
            if (n > 0) {
                memcpy(z, P.cl_Z, n * sizeof(double));
                memcpy(xyz, P.cl_xyz, 3u * n * sizeof(double));
            }
            *n_out = P.n_classical;
            *z_out = z;
            *xyz_out = xyz;
        }
    }
    bie_prep_free(&P);
    return rc;
}
