/*
 * aim_mc.c — Multicomponent Non-Born-Oppenheimer (MC-AIM) Prototype
 *
 * Implements <Non-BO Quantum Species> WFX parsing, explicit multi-species GTO &
 * callback state management, Gamma_MC(r) = sum_s (m_e / m_s) rho_s^(1)(r) evaluation,
 * species-resolved kinetic density (G_s, K_s, L_s), aim_density_source /
 * aim_kinetic_eval_fn callbacks, and Biegler-Koenig flow basin integration over
 * the shared Gamma_MC zero-flux partition.
 *
 * Implements CONVENTIONS.md Section 4 & Section 6 item 6 in pure ISO C17
 * (zero VLAs, zero globals, hosted safe).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim_wfx_internal.h"

#define AIM_MC_SQRT_PI 1.77245385090551602729816748334114518
#define AIM_MC_PI      3.14159265358979323846264338327950288

/* The natural spinors of a Dirac particle of the state, copied: [n_raw] primitives, [n_nat] occupations, the complex coefficients
 * [n_raw][4][n_nat] (large alpha, large beta, small alpha, small beta) */
typedef struct aim_mc_dirac_spinors {
    int32_t n_raw, n_nat;
    aim_prim_term *terms;
    double *occ, *re, *im;
} aim_mc_dirac_spinors;

/* The pair 2-RDM of two Dirac particles in their natural spinors, Gamma[(a b),(c d)] = sum over the rest of C_{a b rest} C^*_{c d rest},
 * stored [nx][ny][nx][ny] with a, c the spinors of the component x and b, d those of y; component 0 is the electron, k >= 1 the species k - 1 */
typedef struct aim_mc_dirac_pair {
    int32_t x, y, nx, ny;
    double *re, *im;
} aim_mc_dirac_pair;

typedef struct aim_mc_species {
    char    symbol[32];
    double  mass_me;
    double  charge;
    double  spin;
    int32_t statistics;
    int32_t is_callback;
    double  n_particles;
    double  tr_rdm1;

    /* GTO representation (when is_callback == 0) */
    int32_t  n_prims;
    int32_t  n_orb;
    double  *center_xyz;    /* [3 * n_prims] */
    int32_t *prim_type;     /* [n_prims] */
    int32_t *prim_lxyz;     /* [3 * n_prims] */
    double  *prim_exp;      /* [n_prims] */
    double  *mo_occ;        /* [n_orb], nullable */
    double  *mo_C;          /* [n_orb * n_prims], nullable */
    double  *gamma_prim;    /* [n_prims * n_prims], symmetric */

    /* Optional external callback representation (when is_callback == 1) */
    aim_density_source  cb_src;
    aim_kinetic_eval_fn cb_kin;
    void                 *cb_kin_user;
    aim_int             cb_kin_n_scratch;

    /* Optional electron-species pair 2-RDM metadata & tensor */
    int32_t  has_ea_2rdm;
    int32_t  ea_n_e_orb;
    int32_t  ea_n_sp_orb;
    double   tr_ea_2rdm;
    double  *gamma_ea;

    /* A Dirac particle (the relativistic NEO-FCI route): its natural spinors on the raw primitives, and a four-component density
     * (owned) for its Dirac kinetic energy density and its small-component density; the scalar entries above keep its J^0 marginal */
    int32_t  has_dirac;
    aim_mc_dirac_spinors dirac;
    aim_wfx_4c_density *dirac_d4;
    aim_kinetic_eval_fn dirac_kin;
    aim_int  dirac_kin_n_scratch;
} aim_mc_species;

/* A species-species pair 2-RDM Gamma[a1, b1, a2, b2] of the quantum species a < b, in the natural orbitals of both */
typedef struct aim_mc_ss_sector {
    int32_t  a, b;
    int32_t  n_a, n_b;
    double  *gamma;   /* [n_a * n_b * n_a * n_b] */
} aim_mc_ss_sector;

struct aim_mc_state {
    char    coordinate_frame[64];
    int32_t rdm_norm;
    int32_t selector_tier;

    /* Optional electronic sector: owned aim_wfn, borrowed aim_wfn, or callback source */
    aim_wfn            *e_owned_wfn;
    const aim_wfn      *e_wfn;
    const aim_wfx_4c_density *e_4c;          /* four-component electrons behind the source, borrowed or owned */
    aim_wfx_4c_density *e_owned_4c;          /* the same density when the state owns it (the file loader) */
    int32_t               e_field;           /* enum aim_mc_electron_field */
    uint32_t              diagnostics;       /* AIM_MC_DIAG_* bits for aim_mc_integrate_basins; cleared when the electron slot changes */
    int32_t               e_has_source;
    aim_density_source  e_src;
    aim_kinetic_eval_fn e_kin;
    void                 *e_kin_user;
    aim_int             e_kin_n_scratch;
    double                e_n_electrons;

    /* Non-electronic quantum species */
    int32_t           n_species;
    aim_mc_species *species;
    int32_t           n_ss;
    aim_mc_ss_sector *ss;
    /* The state is a Hartree product of its components (a nuclear-electronic Hartree-Fock state): a pair sector without a tensor
     * then has the zero cumulant. Declared by the model of the file or by the caller; never inferred from missing data. */
    int32_t           product_declared;
    /* Every quantum species is a positive-energy Dirac particle (the Dirac-Coulomb-Gaunt route of aim_run_fci); the entries of the
     * species hold the scalar J^0 marginals. Declared by the producer of the state, never inferred. */
    int32_t           species_dirac;
    /* the Dirac data of the electrons, of the pairs of components and the analytic references of the producing route (aim_internal.h) */
    int32_t           has_e_dirac;
    aim_mc_dirac_spinors e_dirac;
    aim_mc_dirac_pair *dirac_pair;
    int32_t           n_dirac_pair;
    aim_mc_dirac_refs dirac_refs;
    int32_t           has_dirac_refs;
    /* The net charge the file declares (<Net Charge>), when it does: the guard of the classical-charge assignment of the basin energies */
    int32_t           has_declared_net_charge;
    double            declared_net_charge;

    /* Combined unique centers for CP seeding / BK integration */
    int32_t n_centers;
    double *center_xyz;
    size_t  scratch_doubles;
};

static int aim_mc_mul_size(size_t a, size_t b, size_t *out)
{
    if (!out || (a != 0 && b > SIZE_MAX / a)) return 0;
    *out = a * b;
    return 1;
}

static int aim_mc_coords_ok(const double *v, size_t n)
{
    if (!v) return 0;
    for (size_t i = 0; i < n; ++i) {
        if (!isfinite(v[i])) return 0;
    }
    return 1;
}

static int32_t aim_mc_resolve_selector_tier(void)
{
    int32_t idx = aim_selector_find("gamma_MC");
    if (idx < 0) return AIM_TIER_RED;
    aim_selector_info info;
    if (aim_selector_get(idx, &info) != AIM_OK) return AIM_TIER_RED;
    return info.tier;
}

/* The field the state partitions, by the picture of its electron slot (Gamma_MC^rel only for J^0 of a Dirac state) */
static const char *aim_mc_field_label(int32_t electron_field)
{
    if (electron_field == AIM_MC_ELECTRON_FIELD_J0) return "gamma_mc_rel";
    if (electron_field == AIM_MC_ELECTRON_FIELD_2C_PICTURE) return "gamma_mc_2c_picture";
    return "gamma_mc";
}

/* Registry entry of that field. Gamma_MC has two: its weights close the atoms exactly in the laboratory frame only, so a
 * nonrelativistic state that declares lab_pinned has gamma_MC_lab and every other frame has gamma_MC. Gamma_MC^rel is split in
 * the same way into gamma_mc_rel_lab and gamma_mc_rel. The two-component
 * picture and an undeclared picture are not in the registry and keep the status of gamma_MC. */
const char *aim_mc_registry_id(int32_t electron_field, const char *coordinate_frame)
{
    const int lab = coordinate_frame && strcmp(coordinate_frame, "lab_pinned") == 0;
    if (electron_field == AIM_MC_ELECTRON_FIELD_J0) return lab ? "gamma_mc_rel_lab" : "gamma_mc_rel";
    return lab && electron_field == AIM_MC_ELECTRON_FIELD_RHO ? "gamma_MC_lab" : "gamma_MC";
}

static int32_t aim_mc_field_tier(const aim_mc_state *mc)
{
    const char *id = mc ? aim_mc_registry_id(mc->e_field, mc->coordinate_frame) : "gamma_MC";
    int32_t idx = aim_selector_find(id);
    aim_selector_info info;
    if (idx < 0 || aim_selector_get(idx, &info) != AIM_OK) return AIM_TIER_RED;
    return info.tier;
}

/* The picture of a scalar wavefunction: nonrelativistic unless the file declares a relativistic Hamiltonian other than
 * the Levy-Leblond limit, which makes it an effective two-component source */
static int32_t aim_mc_wfn_field(const aim_wfn *w)
{
    const char *h = w ? w->hamiltonian : "";
    if (!h[0] || strcmp(h, "LEVY-LEBLOND") == 0 || strcmp(h, "LEVY_LEBLOND") == 0) return AIM_MC_ELECTRON_FIELD_RHO;
    return AIM_MC_ELECTRON_FIELD_2C_PICTURE;
}

static int32_t aim_mc_total_species_count(const aim_mc_state *mc)
{
    if (!mc) return 0;
    return ((mc->e_wfn || mc->e_has_source) ? 1 : 0) + mc->n_species;
}

/* A callback has no overlap matrix to contract; its declared normalization
 * supplies the analytic reference against which the raw quadrature is checked. */
static double aim_mc_callback_trace(const aim_mc_state *mc, double n_particles)
{
    return mc->rdm_norm == AIM_MC_NORM_UNIT && n_particles > 0.0 ? 1.0 : n_particles;
}

static int aim_mc_callback_scratch_fits(aim_int density, aim_int kinetic)
{
    uint64_t max = SIZE_MAX / sizeof(double) - 16u;
    uint64_t d = density > 0 ? (uint64_t)density : 1u;
    return d <= max && (uint64_t)kinetic <= max - d;
}

static void aim_mc_update_scratch_size(aim_mc_state *mc)
{
    if (!mc) return;
    size_t scr = 16u;
    if (mc->e_wfn && mc->e_wfn->nao > 0) {
        size_t ns = 0;
        if (aim_mc_mul_size(10u, (size_t)mc->e_wfn->nao, &ns) && ns > scr) scr = ns;
    } else if (mc->e_has_source) {
        size_t ds = (mc->e_src.n_scratch > 0) ? (size_t)mc->e_src.n_scratch : 1u;
        size_t ks = (mc->e_kin && mc->e_kin_n_scratch > 0) ? (size_t)mc->e_kin_n_scratch : 0u;
        if (ds + ks + 16u > scr) scr = ds + ks + 16u;
    }
    for (int32_t i = 0; i < mc->n_species; ++i) {
        const aim_mc_species *sp = &mc->species[i];
        if (!sp->is_callback) {
            size_t ps = 0;
            if (aim_mc_mul_size(10u, (size_t)sp->n_prims, &ps) && ps + 16u > scr) scr = ps + 16u;
            if (sp->dirac_kin && sp->dirac_kin_n_scratch > 0 && (size_t)sp->dirac_kin_n_scratch + 16u > scr)
                scr = (size_t)sp->dirac_kin_n_scratch + 16u;
        } else {
            size_t ds = (sp->cb_src.n_scratch > 0) ? (size_t)sp->cb_src.n_scratch : 1u;
            size_t ks = (sp->cb_kin && sp->cb_kin_n_scratch > 0) ? (size_t)sp->cb_kin_n_scratch : 0u;
            if (ds + ks + 16u > scr) scr = ds + ks + 16u;
        }
    }
    mc->scratch_doubles = scr;
}

static int32_t aim_mc_rebuild_centers(aim_mc_state *mc)
{
    if (!mc) return AIM_ERR_ARG;
    uint64_t cap = 0;
    if (mc->e_wfn && mc->e_wfn->n_atoms > 0) cap += (size_t)mc->e_wfn->n_atoms;
    else if (mc->e_has_source && mc->e_src.n_centers > 0) cap += (size_t)mc->e_src.n_centers;
    for (int32_t i = 0; i < mc->n_species; ++i) {
        const aim_mc_species *sp = &mc->species[i];
        if (!sp->is_callback && sp->n_prims > 0) cap += (size_t)sp->n_prims;
        else if (sp->is_callback && sp->cb_src.n_centers > 0) cap += (size_t)sp->cb_src.n_centers;
    }
    if (cap == 0) {
        free(mc->center_xyz);
        mc->center_xyz = NULL;
        mc->n_centers = 0;
        return AIM_OK;
    }
    if (cap > INT32_MAX / 3 || cap > SIZE_MAX / (3u * sizeof(double))) return AIM_ERR_RANGE;
    double *buf = (double *)malloc(3u * cap * sizeof(double));
    if (!buf) return AIM_ERR_NOMEM;
    int32_t nc = 0;

    const double *src_list[32] = {0};
    int32_t src_counts[32] = {0};
    int32_t n_src = 0;
    if (mc->e_wfn && mc->e_wfn->n_atoms > 0 && mc->e_wfn->atom_xyz) {
        src_list[n_src] = mc->e_wfn->atom_xyz;
        src_counts[n_src] = mc->e_wfn->n_atoms;
        ++n_src;
    } else if (mc->e_has_source && mc->e_src.n_centers > 0 && mc->e_src.center_xyz) {
        src_list[n_src] = mc->e_src.center_xyz;
        src_counts[n_src] = mc->e_src.n_centers;
        ++n_src;
    }
    for (int32_t i = 0; i < mc->n_species && n_src < 32; ++i) {
        const aim_mc_species *sp = &mc->species[i];
        if (!sp->is_callback && sp->n_prims > 0 && sp->center_xyz) {
            src_list[n_src] = sp->center_xyz;
            src_counts[n_src] = sp->n_prims;
            ++n_src;
        } else if (sp->is_callback && sp->cb_src.n_centers > 0 && sp->cb_src.center_xyz) {
            src_list[n_src] = sp->cb_src.center_xyz;
            src_counts[n_src] = sp->cb_src.n_centers;
            ++n_src;
        }
    }

    for (int32_t s = 0; s < n_src; ++s) {
        for (int32_t k = 0; k < src_counts[s]; ++k) {
            const double *p = src_list[s] + 3 * k;
            int dup = 0;
            for (int32_t j = 0; j < nc; ++j) {
                double dx = p[0] - buf[3 * j + 0];
                double dy = p[1] - buf[3 * j + 1];
                double dz = p[2] - buf[3 * j + 2];
                if (dx * dx + dy * dy + dz * dz <= 1e-16) {
                    dup = 1;
                    break;
                }
            }
            if (!dup) {
                buf[3 * nc + 0] = p[0];
                buf[3 * nc + 1] = p[1];
                buf[3 * nc + 2] = p[2];
                ++nc;
            }
        }
    }
    free(mc->center_xyz);
    mc->center_xyz = buf;
    mc->n_centers = nc;
    return AIM_OK;
}

static void aim_mc_dirac_spinors_free(aim_mc_dirac_spinors *d)
{
    if (!d) return;
    free(d->terms); free(d->occ); free(d->re); free(d->im);
    memset(d, 0, sizeof(*d));
}

static void aim_mc_species_free(aim_mc_species *sp)
{
    if (!sp) return;
    free(sp->center_xyz);
    free(sp->prim_type);
    free(sp->prim_lxyz);
    free(sp->prim_exp);
    free(sp->mo_occ);
    free(sp->mo_C);
    free(sp->gamma_prim);
    free(sp->gamma_ea);
    aim_mc_dirac_spinors_free(&sp->dirac);
    if (sp->dirac_d4) aim_wfx_4c_density_destroy(sp->dirac_d4);
    memset(sp, 0, sizeof(*sp));
}

/* Compute exact analytical primitive-overlap trace Tr(Gamma_prim * S) via McMurchie-Davidson 1D overlap. */
static double aim_mc_gto_overlap_trace(
    int32_t n_prims, const double *center_xyz, const int32_t *prim_lxyz,
    const double *prim_exp, const double *gamma_prim)
{
    int32_t max_l = 0;
    for (int32_t mu = 0; mu < 3 * n_prims; ++mu) {
        if (prim_lxyz[mu] > max_l) max_l = prim_lxyz[mu];
    }
    if (max_l > AIM_MAX_PRIM_L) return 0.0;
    size_t e1d_stride = (size_t)(max_l + 1) * (size_t)(max_l + 1) * (size_t)(2 * max_l + 2);
    double *Ex = (double *)malloc(3u * e1d_stride * sizeof(double));
    if (!Ex) return 0.0;
    double *Ey = Ex + e1d_stride;
    double *Ez = Ex + 2u * e1d_stride;
    double tr = 0.0;
    for (int32_t mu = 0; mu < n_prims; ++mu) {
        const double *A = center_xyz + 3 * mu;
        const int32_t *la = prim_lxyz + 3 * mu;
        double aa = prim_exp[mu];
        for (int32_t nu = mu; nu < n_prims; ++nu) {
            double gmn = gamma_prim[(size_t)mu * (size_t)n_prims + (size_t)nu];
            if (fabs(gmn) <= 0.0) continue;
            const double *B = center_xyz + 3 * nu;
            const int32_t *lb = prim_lxyz + 3 * nu;
            double ab = prim_exp[nu];
            double p = aa + ab;
            double inv_p = 1.0 / p;
            double mu_ab = aa * ab * inv_p;
            double dx = A[0] - B[0], dy = A[1] - B[1], dz = A[2] - B[2];
            double r2 = dx * dx + dy * dy + dz * dz;
            if (mu_ab * r2 > 140.0) continue;
            double kab = exp(-mu_ab * r2);
            double Px = (aa * A[0] + ab * B[0]) * inv_p;
            double Py = (aa * A[1] + ab * B[1]) * inv_p;
            double Pz = (aa * A[2] + ab * B[2]) * inv_p;
            aim_md_1d_gen_dyn(la[0], lb[0], p, Px - A[0], Px - B[0], kab, Ex);
            aim_md_1d_gen_dyn(la[1], lb[1], p, Py - A[1], Py - B[1], 1.0, Ey);
            aim_md_1d_gen_dyn(la[2], lb[2], p, Pz - A[2], Pz - B[2], 1.0, Ez);
            double ov = (AIM_MC_SQRT_PI * sqrt(inv_p)) * (AIM_MC_PI * inv_p) *
                        aim_md_1d_val(Ex, lb[0], la[0] + lb[0] + 2, la[0], lb[0], 0) *
                        aim_md_1d_val(Ey, lb[1], la[1] + lb[1] + 2, la[1], lb[1], 0) *
                        aim_md_1d_val(Ez, lb[2], la[2] + lb[2] + 2, la[2], lb[2], 0);
            double sym = (mu == nu) ? 1.0 : 2.0;
            tr += sym * gmn * ov;
        }
    }
    free(Ex);
    return tr;
}

AIM_INTERNAL int32_t aim_mc_gto_overlap_matrix(
    int32_t n_prims, const double *center_xyz, const int32_t *prim_lxyz,
    const double *prim_exp, double *overlap_out)
{
    if (n_prims <= 0 || !center_xyz || !prim_lxyz || !prim_exp || !overlap_out) return AIM_ERR_ARG;
    int32_t max_l = 0;
    for (int32_t i = 0; i < 3 * n_prims; ++i) {
        if (prim_lxyz[i] < 0 || prim_lxyz[i] > AIM_MAX_PRIM_L) return AIM_ERR_RANGE;
        if (prim_lxyz[i] > max_l) max_l = prim_lxyz[i];
    }
    size_t n2 = 0;
    if (!aim_mc_mul_size((size_t)n_prims, (size_t)n_prims, &n2) || n2 > SIZE_MAX / sizeof(double)) {
        return AIM_ERR_RANGE;
    }
    size_t e1d_stride = (size_t)(max_l + 1) * (size_t)(max_l + 1) * (size_t)(2 * max_l + 2);
    double *Ex = (double *)malloc(3u * e1d_stride * sizeof(double));
    if (!Ex) return AIM_ERR_NOMEM;
    double *Ey = Ex + e1d_stride;
    double *Ez = Ex + 2u * e1d_stride;
    memset(overlap_out, 0, n2 * sizeof(double));
    for (int32_t mu = 0; mu < n_prims; ++mu) {
        const double *A = center_xyz + (size_t)3 * (size_t)mu;
        const int32_t *la = prim_lxyz + (size_t)3 * (size_t)mu;
        double aa = prim_exp[mu];
        for (int32_t nu = mu; nu < n_prims; ++nu) {
            const double *B = center_xyz + (size_t)3 * (size_t)nu;
            const int32_t *lb = prim_lxyz + (size_t)3 * (size_t)nu;
            double ab = prim_exp[nu];
            double p = aa + ab;
            if (!isfinite(p) || !(p > 0.0)) { free(Ex); return AIM_ERR_RANGE; }
            double inv_p = 1.0 / p;
            double mu_ab = aa * (ab * inv_p);
            double dx = A[0] - B[0], dy = A[1] - B[1], dz = A[2] - B[2];
            double r2 = dx * dx + dy * dy + dz * dz;
            double ov = 0.0;
            if (isfinite(r2) && isfinite(mu_ab) && !(mu_ab * r2 > 140.0)) {
                double kab = exp(-mu_ab * r2);
                double Px = A[0] + (ab * inv_p) * (B[0] - A[0]);
                double Py = A[1] + (ab * inv_p) * (B[1] - A[1]);
                double Pz = A[2] + (ab * inv_p) * (B[2] - A[2]);
                if (!isfinite(kab) || !isfinite(Px) || !isfinite(Py) || !isfinite(Pz)) {
                    free(Ex);
                    return AIM_ERR_RANGE;
                }
                aim_md_1d_gen_dyn(la[0], lb[0], p, Px - A[0], Px - B[0], kab, Ex);
                aim_md_1d_gen_dyn(la[1], lb[1], p, Py - A[1], Py - B[1], 1.0, Ey);
                aim_md_1d_gen_dyn(la[2], lb[2], p, Pz - A[2], Pz - B[2], 1.0, Ez);
                ov = (AIM_MC_SQRT_PI * sqrt(inv_p)) * (AIM_MC_PI * inv_p) *
                     aim_md_1d_val(Ex, lb[0], la[0] + lb[0] + 2, la[0], lb[0], 0) *
                     aim_md_1d_val(Ey, lb[1], la[1] + lb[1] + 2, la[1], lb[1], 0) *
                     aim_md_1d_val(Ez, lb[2], la[2] + lb[2] + 2, la[2], lb[2], 0);
                if (!isfinite(ov)) { free(Ex); return AIM_ERR_RANGE; }
            }
            overlap_out[(size_t)mu * (size_t)n_prims + (size_t)nu] = ov;
            overlap_out[(size_t)nu * (size_t)n_prims + (size_t)mu] = ov;
        }
    }
    free(Ex);
    return AIM_OK;
}

/* Transform a stored AO 1-RDM P to C S P S C^T, while verifying that C is
 * orthonormal in the same metric. The pair-tensor API has no room for a
 * nonorthogonal metric, so accepting such an orbital basis would make its
 * contraction test mathematically ambiguous. */
AIM_INTERNAL int32_t aim_mc_build_orbital_rdm(
    int32_t n_ao, int32_t n_orb, const double *C, const double *P,
    const double *S, double *rdm_out)
{
    if (n_ao <= 0 || n_orb <= 0 || !C || !P || !S || !rdm_out) return AIM_ERR_ARG;
    size_t nao2 = 0, nao_norb = 0, norb2 = 0;
    if (!aim_mc_mul_size((size_t)n_ao, (size_t)n_ao, &nao2) ||
        !aim_mc_mul_size((size_t)n_ao, (size_t)n_orb, &nao_norb) ||
        !aim_mc_mul_size((size_t)n_orb, (size_t)n_orb, &norb2) ||
        nao2 > SIZE_MAX / sizeof(double) || nao_norb > SIZE_MAX / sizeof(double) ||
        norb2 > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    if (!aim_mc_coords_ok(C, nao_norb) || !aim_mc_coords_ok(P, nao2) ||
        !aim_mc_coords_ok(S, nao2)) return AIM_ERR_UNSUPPORTED;

    double *sp = (double *)malloc(nao2 * sizeof(double));
    double *sps = (double *)malloc(nao2 * sizeof(double));
    double *cs = (double *)malloc(nao_norb * sizeof(double));
    double *csp = (double *)malloc(nao_norb * sizeof(double));
    double *metric = (double *)malloc(norb2 * sizeof(double));
    if (!sp || !sps || !cs || !csp || !metric) {
        free(sp); free(sps); free(cs); free(csp); free(metric);
        return AIM_ERR_NOMEM;
    }

    int32_t rc = aim_dgemm(0, 0, n_ao, n_ao, n_ao, 1.0, S, P, 0.0, sp);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_ao, n_ao, n_ao, 1.0, sp, S, 0.0, sps);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_orb, n_ao, n_ao, 1.0, C, S, 0.0, cs);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_orb, n_orb, n_ao, 1.0, cs, C, 0.0, metric);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_orb, n_ao, n_ao, 1.0, C, sps, 0.0, csp);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_orb, n_orb, n_ao, 1.0, csp, C, 0.0, rdm_out);
    if (rc == AIM_OK) {
        for (int32_t p = 0; p < n_orb; ++p) {
            for (int32_t q = 0; q < n_orb; ++q) {
                double metric_pq = metric[(size_t)p * (size_t)n_orb + (size_t)q];
                double rdm_pq = rdm_out[(size_t)p * (size_t)n_orb + (size_t)q];
                if (!isfinite(metric_pq) || !isfinite(rdm_pq)) {
                    rc = AIM_ERR_UNSUPPORTED;
                    break;
                }
                double target = (p == q) ? 1.0 : 0.0;
                if (fabs(metric_pq - target) > AIM_RDM2_TRACE_TOL ||
                    fabs(rdm_pq - rdm_out[(size_t)q * (size_t)n_orb + (size_t)p]) >
                        AIM_RDM2_TRACE_TOL * fmax(1.0, fmax(fabs(rdm_pq),
                            fabs(rdm_out[(size_t)q * (size_t)n_orb + (size_t)p])))) {
                    rc = AIM_ERR_UNSUPPORTED;
                    break;
                }
            }
            if (rc != AIM_OK) break;
        }
    }
    free(sp); free(sps); free(cs); free(csp); free(metric);
    return rc;
}

static int aim_mc_integer_particle_count(double n)
{
    return isfinite(n) && n >= 0.0 && fabs(n - nearbyint(n)) <= AIM_NELEC_TOL;
}

static int aim_mc_rdm_close(double actual, double expected)
{
    return isfinite(actual) && isfinite(expected) &&
           fabs(actual - expected) <= AIM_RDM2_TRACE_TOL * fmax(1.0, fmax(fabs(actual), fabs(expected)));
}

static int32_t aim_mc_validate_ea_2rdm(
    const aim_mc_state *mc, const aim_mc_species *sp,
    int32_t n_e_orb, int32_t n_sp_orb, const double *gamma_ea)
{
    if (!mc || !sp || !gamma_ea || n_e_orb <= 0 || n_sp_orb <= 0) return AIM_ERR_ARG;
    const aim_wfn *ew = mc->e_wfn;
    if (mc->rdm_norm != AIM_MC_NORM_PARTICLE_COUNTING || !ew || mc->e_has_source ||
        ew->mo_C_im || aim_wfn_london_active(ew) || ew->n_no <= 0 || ew->nao <= 0 || !ew->no_C || !ew->dm1_ao ||
        sp->is_callback || sp->n_orb <= 0 || !sp->mo_C || !sp->gamma_prim ||
        n_e_orb != ew->n_no || n_sp_orb != sp->n_orb ||
        !aim_mc_integer_particle_count(mc->e_n_electrons) ||
        !aim_mc_integer_particle_count(sp->n_particles) ||
        !aim_mc_rdm_close(ew->nelec, mc->e_n_electrons) ||
        !aim_mc_rdm_close(sp->tr_rdm1, sp->n_particles)) return AIM_ERR_UNSUPPORTED;

    size_t ne2 = 0, ns2 = 0, pair_dim = 0, total = 0;
    if (!aim_mc_mul_size((size_t)n_e_orb, (size_t)n_e_orb, &ne2) ||
        !aim_mc_mul_size((size_t)n_sp_orb, (size_t)n_sp_orb, &ns2) ||
        !aim_mc_mul_size((size_t)n_e_orb, (size_t)n_sp_orb, &pair_dim) ||
        !aim_mc_mul_size(pair_dim, pair_dim, &total) ||
        ne2 > SIZE_MAX / sizeof(double) || ns2 > SIZE_MAX / sizeof(double) ||
        total > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    if (!aim_mc_coords_ok(gamma_ea, total)) return AIM_ERR_PARSE;

    size_t eao2 = 0, spao2 = 0;
    if (!aim_mc_mul_size((size_t)ew->nao, (size_t)ew->nao, &eao2) ||
        !aim_mc_mul_size((size_t)sp->n_prims, (size_t)sp->n_prims, &spao2) ||
        eao2 > SIZE_MAX / sizeof(double) || spao2 > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    double *Se = (double *)malloc(eao2 * sizeof(double));
    double *Ss = (double *)malloc(spao2 * sizeof(double));
    double *De = (double *)malloc(ne2 * sizeof(double));
    double *Ds = (double *)malloc(ns2 * sizeof(double));
    if (!Se || !Ss || !De || !Ds) {
        free(Se); free(Ss); free(De); free(Ds);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = aim_md_int1e(ew, Se, NULL, NULL);
    if (rc == AIM_OK) rc = aim_mc_gto_overlap_matrix(
        sp->n_prims, sp->center_xyz, sp->prim_lxyz, sp->prim_exp, Ss);
    if (rc == AIM_OK) rc = aim_mc_build_orbital_rdm(
        ew->nao, ew->n_no, ew->no_C, ew->dm1_ao, Se, De);
    if (rc == AIM_OK) rc = aim_mc_build_orbital_rdm(
        sp->n_prims, sp->n_orb, sp->mo_C, sp->gamma_prim, Ss, Ds);
    if (rc != AIM_OK) {
        free(Se); free(Ss); free(De); free(Ds);
        return rc;
    }

    double tr_e = 0.0, tr_s = 0.0;
    for (int32_t i = 0; i < n_e_orb; ++i) tr_e += De[(size_t)i * (size_t)n_e_orb + (size_t)i];
    for (int32_t a = 0; a < n_sp_orb; ++a) tr_s += Ds[(size_t)a * (size_t)n_sp_orb + (size_t)a];
    if (!aim_mc_rdm_close(tr_e, mc->e_n_electrons) || !aim_mc_rdm_close(tr_s, sp->n_particles)) {
        free(Se); free(Ss); free(De); free(Ds);
        return AIM_ERR_UNSUPPORTED;
    }

    double tr_ea = 0.0;
    for (size_t row = 0; row < pair_dim; ++row) {
        for (size_t col = 0; col < pair_dim; ++col) {
            double value = gamma_ea[row * pair_dim + col];
            if (!aim_mc_rdm_close(value, gamma_ea[col * pair_dim + row])) {
                free(Se); free(Ss); free(De); free(Ds);
                return AIM_ERR_UNSUPPORTED;
            }
            if (row == col) tr_ea += value;
        }
    }
    double expected_trace = mc->e_n_electrons * sp->n_particles;
    if (!aim_mc_rdm_close(tr_ea, expected_trace)) {
        free(Se); free(Ss); free(De); free(Ds);
        return AIM_ERR_UNSUPPORTED;
    }

    for (int32_t i = 0; i < n_e_orb; ++i) {
        for (int32_t j = 0; j < n_e_orb; ++j) {
            double contracted = 0.0;
            for (int32_t a = 0; a < n_sp_orb; ++a) {
                size_t row = (size_t)i * (size_t)n_sp_orb + (size_t)a;
                size_t col = (size_t)j * (size_t)n_sp_orb + (size_t)a;
                contracted += gamma_ea[row * pair_dim + col];
            }
            double expected = sp->n_particles * De[(size_t)i * (size_t)n_e_orb + (size_t)j];
            if (!aim_mc_rdm_close(contracted, expected)) {
                free(Se); free(Ss); free(De); free(Ds);
                return AIM_ERR_UNSUPPORTED;
            }
        }
    }
    for (int32_t a = 0; a < n_sp_orb; ++a) {
        for (int32_t b = 0; b < n_sp_orb; ++b) {
            double contracted = 0.0;
            for (int32_t i = 0; i < n_e_orb; ++i) {
                size_t row = (size_t)i * (size_t)n_sp_orb + (size_t)a;
                size_t col = (size_t)i * (size_t)n_sp_orb + (size_t)b;
                contracted += gamma_ea[row * pair_dim + col];
            }
            double expected = mc->e_n_electrons * Ds[(size_t)a * (size_t)n_sp_orb + (size_t)b];
            if (!aim_mc_rdm_close(contracted, expected)) {
                free(Se); free(Ss); free(De); free(Ds);
                return AIM_ERR_UNSUPPORTED;
            }
        }
    }
    free(Se); free(Ss); free(De); free(Ds);
    return AIM_OK;
}

/* The species-species pair tensor of two quantum species checked against their own orbital 1-RDMs: the trace N_a N_b, the
 * Hermiticity, and both contractions. The same checks, and the same tolerance, as the mixed electron-species tensor. */
static int32_t aim_mc_validate_ss_2rdm(
    const aim_mc_state *mc, const aim_mc_species *sa, const aim_mc_species *sb,
    int32_t n_a, int32_t n_b, const double *gamma)
{
    if (!mc || !sa || !sb || !gamma || n_a <= 0 || n_b <= 0) return AIM_ERR_ARG;
    if (mc->rdm_norm != AIM_MC_NORM_PARTICLE_COUNTING ||
        sa->is_callback || sa->n_orb <= 0 || !sa->mo_C || !sa->gamma_prim ||
        sb->is_callback || sb->n_orb <= 0 || !sb->mo_C || !sb->gamma_prim ||
        n_a != sa->n_orb || n_b != sb->n_orb ||
        !aim_mc_integer_particle_count(sa->n_particles) || !aim_mc_integer_particle_count(sb->n_particles) ||
        !aim_mc_rdm_close(sa->tr_rdm1, sa->n_particles) || !aim_mc_rdm_close(sb->tr_rdm1, sb->n_particles)) {
        return AIM_ERR_UNSUPPORTED;
    }
    size_t na2 = 0, nb2 = 0, pair_dim = 0, total = 0;
    if (!aim_mc_mul_size((size_t)n_a, (size_t)n_a, &na2) || !aim_mc_mul_size((size_t)n_b, (size_t)n_b, &nb2) ||
        !aim_mc_mul_size((size_t)n_a, (size_t)n_b, &pair_dim) || !aim_mc_mul_size(pair_dim, pair_dim, &total) ||
        total > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    if (!aim_mc_coords_ok(gamma, total)) return AIM_ERR_PARSE;
    size_t pa2 = 0, pb2 = 0;
    if (!aim_mc_mul_size((size_t)sa->n_prims, (size_t)sa->n_prims, &pa2) ||
        !aim_mc_mul_size((size_t)sb->n_prims, (size_t)sb->n_prims, &pb2) ||
        pa2 > SIZE_MAX / sizeof(double) || pb2 > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    double *Sa = (double *)malloc(pa2 * sizeof(double));
    double *Sb = (double *)malloc(pb2 * sizeof(double));
    double *Da = (double *)malloc(na2 * sizeof(double));
    double *Db = (double *)malloc(nb2 * sizeof(double));
    if (!Sa || !Sb || !Da || !Db) {
        free(Sa); free(Sb); free(Da); free(Db);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = aim_mc_gto_overlap_matrix(sa->n_prims, sa->center_xyz, sa->prim_lxyz, sa->prim_exp, Sa);
    if (rc == AIM_OK) rc = aim_mc_gto_overlap_matrix(sb->n_prims, sb->center_xyz, sb->prim_lxyz, sb->prim_exp, Sb);
    if (rc == AIM_OK) rc = aim_mc_build_orbital_rdm(sa->n_prims, sa->n_orb, sa->mo_C, sa->gamma_prim, Sa, Da);
    if (rc == AIM_OK) rc = aim_mc_build_orbital_rdm(sb->n_prims, sb->n_orb, sb->mo_C, sb->gamma_prim, Sb, Db);
    free(Sa); free(Sb);
    if (rc != AIM_OK) {
        free(Da); free(Db);
        return rc;
    }
    double trace = 0.0;
    int ok = 1;
    for (size_t row = 0; row < pair_dim && ok; ++row) {
        for (size_t col = 0; col < pair_dim; ++col) {
            const double v = gamma[row * pair_dim + col];
            if (!aim_mc_rdm_close(v, gamma[col * pair_dim + row])) { ok = 0; break; }
            if (row == col) trace += v;
        }
    }
    if (ok && !aim_mc_rdm_close(trace, sa->n_particles * sb->n_particles)) ok = 0;
    for (int32_t a1 = 0; a1 < n_a && ok; ++a1) {
        for (int32_t a2 = 0; a2 < n_a && ok; ++a2) {
            double c = 0.0;
            for (int32_t b = 0; b < n_b; ++b)
                c += gamma[((size_t)a1 * (size_t)n_b + (size_t)b) * pair_dim + ((size_t)a2 * (size_t)n_b + (size_t)b)];
            if (!aim_mc_rdm_close(c, sb->n_particles * Da[(size_t)a1 * (size_t)n_a + (size_t)a2])) ok = 0;
        }
    }
    for (int32_t b1 = 0; b1 < n_b && ok; ++b1) {
        for (int32_t b2 = 0; b2 < n_b && ok; ++b2) {
            double c = 0.0;
            for (int32_t a = 0; a < n_a; ++a)
                c += gamma[((size_t)a * (size_t)n_b + (size_t)b1) * pair_dim + ((size_t)a * (size_t)n_b + (size_t)b2)];
            if (!aim_mc_rdm_close(c, sa->n_particles * Db[(size_t)b1 * (size_t)n_b + (size_t)b2])) ok = 0;
        }
    }
    free(Da); free(Db);
    return ok ? AIM_OK : AIM_ERR_UNSUPPORTED;
}

/* The pair tensor of the N_s >= 2 identical particles of one species checked against its orbital 1-RDM: Hermiticity, the symmetry
 * Gamma[a,b,c,d] = Gamma[b,a,d,c] of identical particles (bosons and fermions alike), the trace N_s (N_s - 1) and the contraction
 * sum_b Gamma[a,b,c,b] = (N_s - 1) gamma_s[a,c]. */
static int32_t aim_mc_validate_same_species_2rdm(const aim_mc_state *mc, const aim_mc_species *sp, int32_t n, const double *gamma)
{
    if (!mc || !sp || !gamma || n <= 0) return AIM_ERR_ARG;
    if (mc->rdm_norm != AIM_MC_NORM_PARTICLE_COUNTING || sp->is_callback || sp->n_orb != n || !sp->mo_C || !sp->gamma_prim ||
        !aim_mc_integer_particle_count(sp->n_particles) || sp->n_particles < 1.5 || !aim_mc_rdm_close(sp->tr_rdm1, sp->n_particles))
        return AIM_ERR_UNSUPPORTED;
    const size_t m = (size_t)n;
    size_t dim = 0, total = 0, np2 = 0;
    if (!aim_mc_mul_size(m, m, &dim) || !aim_mc_mul_size(dim, dim, &total) || total > SIZE_MAX / sizeof(double) ||
        !aim_mc_mul_size((size_t)sp->n_prims, (size_t)sp->n_prims, &np2) || np2 > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    if (!aim_mc_coords_ok(gamma, total)) return AIM_ERR_PARSE;
    double *S = (double *)malloc(np2 * sizeof(double)), *D = (double *)malloc(dim * sizeof(double));
    int32_t rc = (S && D) ? aim_mc_gto_overlap_matrix(sp->n_prims, sp->center_xyz, sp->prim_lxyz, sp->prim_exp, S) : AIM_ERR_NOMEM;
    if (rc == AIM_OK) rc = aim_mc_build_orbital_rdm(sp->n_prims, sp->n_orb, sp->mo_C, sp->gamma_prim, S, D);
    free(S);
    if (rc != AIM_OK) {
        free(D);
        return rc;
    }
    int ok = 1;
    double trace = 0.0;
    for (size_t a = 0; a < m && ok; ++a)
        for (size_t b = 0; b < m && ok; ++b)
            for (size_t c = 0; c < m && ok; ++c)
                for (size_t d = 0; d < m; ++d) {
                    const double v = gamma[(a * m + b) * dim + c * m + d];
                    if (!aim_mc_rdm_close(v, gamma[(c * m + d) * dim + a * m + b]) ||
                        !aim_mc_rdm_close(v, gamma[(b * m + a) * dim + d * m + c])) {
                        ok = 0;
                        break;
                    }
                    if (a == c && b == d) trace += v;
                }
    if (ok && !aim_mc_rdm_close(trace, sp->n_particles * (sp->n_particles - 1.0))) ok = 0;
    for (size_t a = 0; a < m && ok; ++a)
        for (size_t c = 0; c < m && ok; ++c) {
            double sum = 0.0;
            for (size_t b = 0; b < m; ++b) sum += gamma[(a * m + b) * dim + c * m + b];
            if (!aim_mc_rdm_close(sum, (sp->n_particles - 1.0) * D[a * m + c])) ok = 0;
        }
    free(D);
    return ok ? AIM_OK : AIM_ERR_UNSUPPORTED;
}

static void aim_mc_monom_jet(int32_t k, double a, double x, int32_t order, double out[3])
{
    double e = exp(-a * x * x);
    double xk = (k == 0) ? 1.0 : pow(x, (double)k);
    out[0] = xk * e;
    if (order >= 1) {
        double km1 = (k == 0) ? 0.0 : ((k == 1) ? 1.0 : (double)k * pow(x, (double)(k - 1)));
        out[1] = (km1 - 2.0 * a * x * xk) * e;
    }
    if (order >= 2) {
        double km2 = (k <= 1) ? 0.0 : ((k == 2) ? 2.0 : (double)(k * (k - 1)) * pow(x, (double)(k - 2)));
        out[2] = (km2 - 2.0 * a * (double)(2 * k + 1) * xk + 4.0 * a * a * x * x * xk) * e;
    }
}

/* Evaluate one Cartesian GTO quantum species: number density rho^(1), gradient, Hessian, and kinetic (G_s, K_s). */
static void aim_mc_eval_species_gto(
    const aim_mc_species *sp, const double xyz[3], int32_t deriv_order, double *prim_buf10,
    double *rho_out, double grad_out[3], double hess_out[9], double *G_out, double *K_out)
{
    const size_t np = (size_t)sp->n_prims;
    const int32_t jet_order = (deriv_order >= 2 || G_out || K_out) ? 2 : (deriv_order >= 1 ? 1 : 0);
    double jx[3] = {0.0}, jy[3] = {0.0}, jz[3] = {0.0};
    for (size_t mu = 0; mu < np; ++mu) {
        const double *C = sp->center_xyz + 3 * mu;
        const int32_t *l = sp->prim_lxyz + 3 * mu;
        double a = sp->prim_exp[mu];
        aim_mc_monom_jet(l[0], a, xyz[0] - C[0], jet_order, jx);
        aim_mc_monom_jet(l[1], a, xyz[1] - C[1], jet_order, jy);
        aim_mc_monom_jet(l[2], a, xyz[2] - C[2], jet_order, jz);
        prim_buf10[0 * np + mu] = jx[0] * jy[0] * jz[0];
        if (jet_order >= 1) {
            prim_buf10[1 * np + mu] = jx[1] * jy[0] * jz[0];
            prim_buf10[2 * np + mu] = jx[0] * jy[1] * jz[0];
            prim_buf10[3 * np + mu] = jx[0] * jy[0] * jz[1];
        }
        if (jet_order >= 2) {
            prim_buf10[4 * np + mu] = jx[2] * jy[0] * jz[0];
            prim_buf10[5 * np + mu] = jx[1] * jy[1] * jz[0];
            prim_buf10[6 * np + mu] = jx[1] * jy[0] * jz[1];
            prim_buf10[7 * np + mu] = jx[0] * jy[2] * jz[0];
            prim_buf10[8 * np + mu] = jx[0] * jy[1] * jz[1];
            prim_buf10[9 * np + mu] = jx[0] * jy[0] * jz[2];
        }
    }

    double rho = 0.0, gx = 0.0, gy = 0.0, gz = 0.0;
    double hxx = 0.0, hxy = 0.0, hxz = 0.0, hyy = 0.0, hyz = 0.0, hzz = 0.0;
    double g_kin = 0.0, k_kin = 0.0;
    const double kin_pref = 0.5 / sp->mass_me;

    if (sp->n_orb > 0 && sp->mo_occ && sp->mo_C) {
        for (int32_t i = 0; i < sp->n_orb; ++i) {
            double occ = sp->mo_occ[i];
            if (occ == 0.0) continue;
            const double *ci = sp->mo_C + (size_t)i * (size_t)np;
            double p0 = 0.0;
            for (size_t mu = 0; mu < np; ++mu) p0 += ci[mu] * prim_buf10[0 * np + mu];
            rho += occ * p0 * p0;
            if (jet_order >= 1) {
                double px = 0.0, py = 0.0, pz = 0.0;
                for (size_t mu = 0; mu < np; ++mu) {
                    px += ci[mu] * prim_buf10[1 * np + mu];
                    py += ci[mu] * prim_buf10[2 * np + mu];
                    pz += ci[mu] * prim_buf10[3 * np + mu];
                }
                gx += 2.0 * occ * p0 * px;
                gy += 2.0 * occ * p0 * py;
                gz += 2.0 * occ * p0 * pz;
                if (jet_order >= 2) {
                    double pxx = 0.0, pxy = 0.0, pxz = 0.0, pyy = 0.0, pyz = 0.0, pzz = 0.0;
                    for (size_t mu = 0; mu < np; ++mu) {
                        pxx += ci[mu] * prim_buf10[4 * np + mu];
                        pxy += ci[mu] * prim_buf10[5 * np + mu];
                        pxz += ci[mu] * prim_buf10[6 * np + mu];
                        pyy += ci[mu] * prim_buf10[7 * np + mu];
                        pyz += ci[mu] * prim_buf10[8 * np + mu];
                        pzz += ci[mu] * prim_buf10[9 * np + mu];
                    }
                    g_kin += kin_pref * occ * (px * px + py * py + pz * pz);
                    k_kin += -kin_pref * occ * p0 * (pxx + pyy + pzz);
                    hxx += 2.0 * occ * (px * px + p0 * pxx);
                    hxy += 2.0 * occ * (px * py + p0 * pxy);
                    hxz += 2.0 * occ * (px * pz + p0 * pxz);
                    hyy += 2.0 * occ * (py * py + p0 * pyy);
                    hyz += 2.0 * occ * (py * pz + p0 * pyz);
                    hzz += 2.0 * occ * (pz * pz + p0 * pzz);
                }
            }
        }
    } else {
        for (size_t mu = 0; mu < np; ++mu) {
            double m0 = prim_buf10[0 * np + mu];
            double mx = jet_order >= 1 ? prim_buf10[1 * np + mu] : 0.0;
            double my = jet_order >= 1 ? prim_buf10[2 * np + mu] : 0.0;
            double mz = jet_order >= 1 ? prim_buf10[3 * np + mu] : 0.0;
            double mxx = jet_order >= 2 ? prim_buf10[4 * np + mu] : 0.0;
            double mxy = jet_order >= 2 ? prim_buf10[5 * np + mu] : 0.0;
            double mxz = jet_order >= 2 ? prim_buf10[6 * np + mu] : 0.0;
            double myy = jet_order >= 2 ? prim_buf10[7 * np + mu] : 0.0;
            double myz = jet_order >= 2 ? prim_buf10[8 * np + mu] : 0.0;
            double mzz = jet_order >= 2 ? prim_buf10[9 * np + mu] : 0.0;
            for (size_t nu = mu; nu < np; ++nu) {
                double gmn = sp->gamma_prim[(size_t)mu * (size_t)np + (size_t)nu];
                if (gmn == 0.0) continue;
                double w = (mu == nu) ? gmn : 2.0 * gmn;
                double n0 = prim_buf10[0 * np + nu];
                rho += w * m0 * n0;
                if (jet_order >= 1) {
                    double nx = prim_buf10[1 * np + nu];
                    double ny = prim_buf10[2 * np + nu];
                    double nz = prim_buf10[3 * np + nu];
                    gx += w * (mx * n0 + m0 * nx);
                    gy += w * (my * n0 + m0 * ny);
                    gz += w * (mz * n0 + m0 * nz);
                    if (jet_order >= 2) {
                        double nxx = prim_buf10[4 * np + nu];
                        double nxy = prim_buf10[5 * np + nu];
                        double nxz = prim_buf10[6 * np + nu];
                        double nyy = prim_buf10[7 * np + nu];
                        double nyz = prim_buf10[8 * np + nu];
                        double nzz = prim_buf10[9 * np + nu];
                        g_kin += kin_pref * w * (mx * nx + my * ny + mz * nz);
                        k_kin += -0.5 * kin_pref * w * (m0 * (nxx + nyy + nzz) + n0 * (mxx + myy + mzz));
                        hxx += w * (mxx * n0 + 2.0 * mx * nx + m0 * nxx);
                        hxy += w * (mxy * n0 + mx * ny + my * nx + m0 * nxy);
                        hxz += w * (mxz * n0 + mx * nz + mz * nx + m0 * nxz);
                        hyy += w * (myy * n0 + 2.0 * my * ny + m0 * nyy);
                        hyz += w * (myz * n0 + my * nz + mz * ny + m0 * nyz);
                        hzz += w * (mzz * n0 + 2.0 * mz * nz + m0 * nzz);
                    }
                }
            }
        }
    }

    if (rho_out) *rho_out = rho;
    if (grad_out && deriv_order >= 1) {
        grad_out[0] = gx; grad_out[1] = gy; grad_out[2] = gz;
    }
    if (hess_out && deriv_order >= 2) {
        hess_out[0] = hxx; hess_out[1] = hxy; hess_out[2] = hxz;
        hess_out[3] = hxy; hess_out[4] = hyy; hess_out[5] = hyz;
        hess_out[6] = hxz; hess_out[7] = hyz; hess_out[8] = hzz;
    }
    if (G_out) *G_out = g_kin;
    if (K_out) *K_out = k_kin;
}

static int32_t aim_mc_eval_all_internal(
    const aim_mc_state *mc, const double xyz[3], int32_t deriv_order, double *scratch,
    double *gamma_out, double grad_out[3], double hess_out[9],
    double *G_tot_out, double *K_tot_out,
    double *rho_sp_out, double *G_sp_out, double *K_sp_out)
{
    if (!mc || !xyz || !scratch || deriv_order < 0 || deriv_order > 2) return AIM_ERR_ARG;
    if (!aim_mc_coords_ok(xyz, 3)) return AIM_ERR_RANGE;
    if ((deriv_order >= 1 && !grad_out && !gamma_out) || (deriv_order >= 2 && !hess_out && !gamma_out)) {
        /* ok: callers passing NULL grad_out/hess_out are handled individually */
    }
    const int32_t tot_sp = aim_mc_total_species_count(mc);
    if (tot_sp <= 0) return AIM_ERR_ARG;

    double gtot = 0.0, gt_x = 0.0, gt_y = 0.0, gt_z = 0.0;
    double htot[9] = {0.0};
    double Gk_tot = 0.0, Kk_tot = 0.0;
    int have_kin_all = (G_tot_out || K_tot_out) ? 1 : 0;
    int32_t sp_out_idx = 0;

    if (mc->e_wfn) {
        double r_e = 0.0, ge[3] = {0.0}, he[9] = {0.0}, g_e = NAN, k_e = NAN;
        int32_t wfn_ord = (deriv_order >= 2 || G_tot_out || K_tot_out || G_sp_out || K_sp_out) ? 2 : deriv_order;
        aim_eval_density_point_buf(
            mc->e_wfn, xyz, wfn_ord, scratch, &r_e,
            deriv_order >= 1 ? ge : NULL,
            deriv_order >= 2 ? he : NULL,
            NULL,
            (G_tot_out || G_sp_out) ? &g_e : NULL,
            (K_tot_out || K_sp_out) ? &k_e : NULL);
        if (!isfinite(r_e)) return AIM_ERR_RANGE;
        gtot += r_e;
        if (deriv_order >= 1) { gt_x += ge[0]; gt_y += ge[1]; gt_z += ge[2]; }
        if (deriv_order >= 2) { for (int i = 0; i < 9; ++i) htot[i] += he[i]; }
        if (rho_sp_out) rho_sp_out[sp_out_idx] = r_e;
        if (G_sp_out) G_sp_out[sp_out_idx] = g_e;
        if (K_sp_out) K_sp_out[sp_out_idx] = k_e;
        if (have_kin_all) { Gk_tot += g_e; Kk_tot += k_e; }
        ++sp_out_idx;
    } else if (mc->e_has_source) {
        double r_e = 0.0, ge[3] = {0.0}, he[9] = {0.0}, g_e = NAN, k_e = NAN;
        int32_t rc = AIM_OK;
        size_t d_scr = (mc->e_src.n_scratch > 0) ? (size_t)mc->e_src.n_scratch : 1u;
        if ((G_tot_out || K_tot_out || G_sp_out || K_sp_out) && mc->e_kin) {
            if (!aim_wfx_4c_try_eval_with_kinetic(
                    &mc->e_src, mc->e_kin, mc->e_kin_user, xyz, deriv_order, scratch,
                    &r_e, deriv_order >= 1 ? ge : NULL, deriv_order >= 2 ? he : NULL,
                    &g_e, &k_e, &rc)) {
                rc = mc->e_src.eval(mc->e_src.user, xyz, deriv_order, scratch,
                                    &r_e, deriv_order >= 1 ? ge : NULL, deriv_order >= 2 ? he : NULL);
                if (rc == AIM_OK) {
                    int32_t krc = mc->e_kin(mc->e_kin_user, xyz, scratch + d_scr, &g_e, &k_e);
                    if (krc != AIM_OK) { g_e = NAN; k_e = NAN; have_kin_all = 0; }
                }
            }
        } else {
            rc = mc->e_src.eval(mc->e_src.user, xyz, deriv_order, scratch,
                                &r_e, deriv_order >= 1 ? ge : NULL, deriv_order >= 2 ? he : NULL);
            have_kin_all = 0;
        }
        if (rc != AIM_OK || !isfinite(r_e)) return (rc != AIM_OK) ? rc : AIM_ERR_RANGE;
        gtot += r_e;
        if (deriv_order >= 1) { gt_x += ge[0]; gt_y += ge[1]; gt_z += ge[2]; }
        if (deriv_order >= 2) { for (int i = 0; i < 9; ++i) htot[i] += he[i]; }
        if (rho_sp_out) rho_sp_out[sp_out_idx] = r_e;
        if (G_sp_out) G_sp_out[sp_out_idx] = g_e;
        if (K_sp_out) K_sp_out[sp_out_idx] = k_e;
        if (have_kin_all) { Gk_tot += g_e; Kk_tot += k_e; }
        ++sp_out_idx;
    }

    for (int32_t s = 0; s < mc->n_species; ++s) {
        const aim_mc_species *sp = &mc->species[s];
        const double inv_m = 1.0 / sp->mass_me;
        double r_s = 0.0, gs[3] = {0.0}, hs[9] = {0.0}, g_s = NAN, k_s = NAN;
        if (!sp->is_callback) {
            const int dirac_kin = sp->dirac_kin != NULL;
            aim_mc_eval_species_gto(
                sp, xyz, deriv_order, scratch, &r_s,
                deriv_order >= 1 ? gs : NULL,
                deriv_order >= 2 ? hs : NULL,
                (G_tot_out || G_sp_out) && !dirac_kin ? &g_s : NULL,
                (K_tot_out || K_sp_out) && !dirac_kin ? &k_s : NULL);
            /* a Dirac particle: the kinetic energy density is that of its four-component density (its G and K are the one density,
             * as the electrons' of a four-component state); the orbital evaluation above is finished with the buffer */
            if (dirac_kin && (G_tot_out || K_tot_out || G_sp_out || K_sp_out)) {
                const int32_t krc = sp->dirac_kin(sp->dirac_d4, xyz, scratch, &g_s, &k_s);
                if (krc != AIM_OK) { g_s = NAN; k_s = NAN; have_kin_all = 0; }
            }
        } else {
            size_t d_scr = (sp->cb_src.n_scratch > 0) ? (size_t)sp->cb_src.n_scratch : 1u;
            int32_t rc = sp->cb_src.eval(
                sp->cb_src.user, xyz, deriv_order, scratch,
                &r_s, deriv_order >= 1 ? gs : NULL, deriv_order >= 2 ? hs : NULL);
            if (rc != AIM_OK || !isfinite(r_s)) return (rc != AIM_OK) ? rc : AIM_ERR_RANGE;
            if ((G_tot_out || K_tot_out || G_sp_out || K_sp_out) && sp->cb_kin) {
                int32_t krc = sp->cb_kin(sp->cb_kin_user, xyz, scratch + d_scr, &g_s, &k_s);
                if (krc != AIM_OK) { g_s = NAN; k_s = NAN; have_kin_all = 0; }
            } else {
                have_kin_all = 0;
            }
        }
        gtot += inv_m * r_s;
        if (deriv_order >= 1) {
            gt_x += inv_m * gs[0];
            gt_y += inv_m * gs[1];
            gt_z += inv_m * gs[2];
        }
        if (deriv_order >= 2) {
            for (int i = 0; i < 9; ++i) htot[i] += inv_m * hs[i];
        }
        if (rho_sp_out) rho_sp_out[sp_out_idx] = r_s;
        if (G_sp_out) G_sp_out[sp_out_idx] = g_s;
        if (K_sp_out) K_sp_out[sp_out_idx] = k_s;
        if (have_kin_all) { Gk_tot += g_s; Kk_tot += k_s; }
        ++sp_out_idx;
    }

    if (gamma_out) *gamma_out = gtot;
    if (grad_out && deriv_order >= 1) {
        grad_out[0] = gt_x; grad_out[1] = gt_y; grad_out[2] = gt_z;
    }
    if (hess_out && deriv_order >= 2) {
        memcpy(hess_out, htot, sizeof(htot));
    }
    if (G_tot_out) *G_tot_out = have_kin_all ? Gk_tot : NAN;
    if (K_tot_out) *K_tot_out = have_kin_all ? Kk_tot : NAN;
    return AIM_OK;
}

static int32_t aim_mc_density_source_cb(
    void *user, const double xyz[3], int32_t deriv_order, double *scratch,
    double *rho, double grad[3], double hess[9])
{
    return aim_mc_eval_all_internal(
        (const aim_mc_state *)user, xyz, deriv_order, scratch,
        rho, grad, hess, NULL, NULL, NULL, NULL, NULL);
}

static int32_t aim_mc_kinetic_eval_cb(
    void *user, const double xyz[3], double *scratch, double *G, double *K)
{
    double dummy = 0.0;
    return aim_mc_eval_all_internal(
        (const aim_mc_state *)user, xyz, 2, scratch,
        &dummy, NULL, NULL, G, K, NULL, NULL, NULL);
}

aim_mc_state *aim_mc_state_create(
    const char *coordinate_frame, int32_t rdm_norm, int32_t *status_out)
{
    if (rdm_norm != AIM_MC_NORM_PARTICLE_COUNTING && rdm_norm != AIM_MC_NORM_UNIT) {
        if (status_out) *status_out = AIM_ERR_ARG;
        return NULL;
    }
    aim_mc_state *mc = (aim_mc_state *)calloc(1, sizeof(aim_mc_state));
    if (!mc) {
        if (status_out) *status_out = AIM_ERR_NOMEM;
        return NULL;
    }
    const char *frm = (coordinate_frame && coordinate_frame[0]) ? coordinate_frame : "body_frame";
    snprintf(mc->coordinate_frame, sizeof(mc->coordinate_frame), "%s", frm);
    mc->rdm_norm = rdm_norm;
    mc->selector_tier = aim_mc_resolve_selector_tier();
    aim_mc_update_scratch_size(mc);
    if (status_out) *status_out = AIM_OK;
    return mc;
}

static void aim_mc_dirac_pairs_free(aim_mc_state *mc)
{
    for (int32_t k = 0; k < mc->n_dirac_pair; ++k) {
        free(mc->dirac_pair[k].re);
        free(mc->dirac_pair[k].im);
    }
    free(mc->dirac_pair);
    mc->dirac_pair = NULL;
    mc->n_dirac_pair = 0;
    mc->has_dirac_refs = 0;
}

void aim_mc_state_destroy(aim_mc_state *mc)
{
    if (!mc) return;
    if (mc->e_owned_wfn) aim_wfn_destroy(mc->e_owned_wfn);
    if (mc->e_owned_4c) aim_wfx_4c_density_destroy(mc->e_owned_4c);
    aim_mc_dirac_spinors_free(&mc->e_dirac);
    aim_mc_dirac_pairs_free(mc);
    if (mc->species) {
        for (int32_t i = 0; i < mc->n_species; ++i) aim_mc_species_free(&mc->species[i]);
        free(mc->species);
    }
    if (mc->ss) {
        for (int32_t i = 0; i < mc->n_ss; ++i) free(mc->ss[i].gamma);
        free(mc->ss);
    }
    free(mc->center_xyz);
    free(mc);
}

/* Publish a replacement electron source only after its centers are ready. */
static int32_t aim_mc_replace_electrons(aim_mc_state *mc, aim_mc_state *next)
{
    next->center_xyz = NULL;
    int32_t rc = aim_mc_rebuild_centers(next);
    if (rc != AIM_OK) return rc;
    aim_mc_update_scratch_size(next);
    free(mc->center_xyz);
    if (mc->e_owned_wfn != next->e_owned_wfn) aim_wfn_destroy(mc->e_owned_wfn);
    if (mc->e_owned_4c && mc->e_owned_4c != next->e_owned_4c) aim_wfx_4c_density_destroy(mc->e_owned_4c);
    *mc = *next;
    return AIM_OK;
}

int32_t aim_mc_state_attach_electrons_wfn(aim_mc_state *mc, const aim_wfn *wfn_borrowed)
{
    if (!mc || !wfn_borrowed || wfn_borrowed->n_atoms <= 0 || wfn_borrowed->nao <= 0) {
        return AIM_ERR_ARG;
    }
    if (mc->n_species >= AIM_MC_MAX_SPECIES) return AIM_ERR_RANGE;
    aim_mc_state next = *mc;
    if (wfn_borrowed != next.e_owned_wfn) next.e_owned_wfn = NULL;
    next.e_wfn = wfn_borrowed;
    next.e_4c = NULL;
    next.e_owned_4c = NULL;
    next.diagnostics = 0;
    next.e_field = aim_mc_wfn_field(wfn_borrowed);
    next.e_has_source = 0;
    memset(&next.e_src, 0, sizeof(next.e_src));
    next.e_kin = NULL;
    next.e_kin_user = NULL;
    next.e_kin_n_scratch = 0;
    next.e_n_electrons = wfn_borrowed->nelec;
    for (int32_t i = 0; i < next.n_species; ++i) {
        const aim_mc_species *sp = &next.species[i];
        if (sp->has_ea_2rdm) {
            int32_t rdm_rc = aim_mc_validate_ea_2rdm(
                &next, sp, sp->ea_n_e_orb, sp->ea_n_sp_orb, sp->gamma_ea);
            if (rdm_rc != AIM_OK) return rdm_rc;
        }
    }
    return aim_mc_replace_electrons(mc, &next);
}

int32_t aim_mc_state_attach_electrons_source(
    aim_mc_state *mc, const aim_density_source *source,
    aim_kinetic_eval_fn kinetic_eval, void *kinetic_user, aim_int kinetic_n_scratch, double n_electrons)
{
    if (!mc || !source || !source->eval || source->n_scratch < 0 ||
        source->n_centers <= 0 || !source->center_xyz ||
        !isfinite(n_electrons) || n_electrons < 0.0 ||
        (kinetic_eval && kinetic_n_scratch < 0)) {
        return AIM_ERR_ARG;
    }
    for (int32_t i = 0; i < mc->n_species; ++i) {
        if (mc->species[i].has_ea_2rdm) return AIM_ERR_UNSUPPORTED;
    }
    if (mc->n_species >= AIM_MC_MAX_SPECIES ||
        !aim_mc_callback_scratch_fits(source->n_scratch, kinetic_eval ? kinetic_n_scratch : 0)) return AIM_ERR_RANGE;
    aim_mc_state next = *mc;
    next.e_owned_wfn = NULL;
    next.e_wfn = NULL;
    next.e_4c = NULL;
    next.e_owned_4c = NULL;
    next.diagnostics = 0;
    next.e_field = AIM_MC_ELECTRON_FIELD_UNSPECIFIED;
    next.e_has_source = 1;
    next.e_src = *source;
    next.e_kin = kinetic_eval;
    next.e_kin_user = kinetic_eval ? kinetic_user : NULL;
    next.e_kin_n_scratch = kinetic_eval ? kinetic_n_scratch : 0;
    next.e_n_electrons = n_electrons;
    return aim_mc_replace_electrons(mc, &next);
}

int32_t aim_mc_state_attach_electrons_4c(aim_mc_state *mc, const aim_wfx_4c_density *density)
{
    if (!mc || !density) return AIM_ERR_ARG;
    /* a relaxed (response) 1-RDM is not the density of a state, and a declared count must be the one the trace holds; an UNRELAXED
     * kind (CI_UNRELAXED, the expectation value of the state) contains the substring and is one */
    if (strstr(density->density_kind, "RELAXED") != NULL && strstr(density->density_kind, "UNRELAXED") == NULL)
        return AIM_ERR_UNSUPPORTED;
    if (!isfinite(density->electron_count) || density->electron_count < 0.0 ||
        fabs(density->rdm_trace - density->electron_count) > 1e-8 * fmax(1.0, density->electron_count)) {
        return AIM_ERR_UNSUPPORTED;
    }
    aim_density_source src;
    int32_t rc = aim_wfx_4c_density_as_source(density, &src);
    if (rc != AIM_OK) return rc;
    aim_kinetic_eval_fn keval = NULL;
    aim_int kscr = 0;
    if (density->n_prim_s > 0) {
        rc = aim_wfx_4c_density_as_kinetic_source(density, &keval, &kscr);
        if (rc != AIM_OK) return rc;
    }
    if (src.n_scratch < 0 || src.n_centers <= 0 || !src.center_xyz) return AIM_ERR_ARG;
    for (int32_t i = 0; i < mc->n_species; ++i) {
        if (mc->species[i].has_ea_2rdm) return AIM_ERR_UNSUPPORTED;
    }
    if (mc->n_species >= AIM_MC_MAX_SPECIES || !aim_mc_callback_scratch_fits(src.n_scratch, keval ? kscr : 0)) {
        return AIM_ERR_RANGE;
    }
    aim_mc_state next = *mc;
    next.e_owned_wfn = NULL;
    next.e_wfn = NULL;
    next.e_4c = density;
    next.diagnostics = 0;
    if ((const aim_wfx_4c_density *)mc->e_owned_4c != density) next.e_owned_4c = NULL;
    /* J^0 only where both components are there: a four-component label without small-component functions holds the
     * large component alone */
    next.e_field = (strncmp(density->hamiltonian, "4C", 2) == 0 && density->n_prim_s > 0)
                       ? AIM_MC_ELECTRON_FIELD_J0 : AIM_MC_ELECTRON_FIELD_2C_PICTURE;
    next.e_has_source = 1;
    next.e_src = src;
    next.e_kin = keval;
    next.e_kin_user = keval ? (void *)density : NULL;
    next.e_kin_n_scratch = keval ? kscr : 0;
    next.e_n_electrons = density->electron_count;
    return aim_mc_replace_electrons(mc, &next);
}

AIM_INTERNAL int32_t aim_mc_state_attach_electrons_4c_owned(aim_mc_state *mc, aim_wfx_4c_density *density)
{
    int32_t rc = aim_mc_state_attach_electrons_4c(mc, density);
    if (rc != AIM_OK) return rc;
    /* the state replaced the density it owned before (aim_mc_replace_electrons) and now owns this one */
    mc->e_owned_4c = density;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_mc_state_declare_dirac_species(aim_mc_state *mc)
{
    if (!mc) return AIM_ERR_ARG;
    mc->species_dirac = 1;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_mc_state_species_dirac(const aim_mc_state *mc)
{
    return mc ? mc->species_dirac : 0;
}

static int32_t aim_mc_dirac_spinors_copy(aim_mc_dirac_spinors *dst, const aim_mc_dirac_input *in)
{
    size_t n_c = 0, n_o = 0;
    if (!in || in->n_raw < 1 || in->n_nat < 1 || !in->terms || !in->occ || !in->re || !in->im) return AIM_ERR_ARG;
    if (!aim_mc_mul_size((size_t)in->n_raw, 4u, &n_c) || !aim_mc_mul_size(n_c, (size_t)in->n_nat, &n_o) ||
        n_o > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    aim_mc_dirac_spinors d;
    memset(&d, 0, sizeof(d));
    d.n_raw = in->n_raw;
    d.n_nat = in->n_nat;
    d.terms = (aim_prim_term *)malloc((size_t)in->n_raw * sizeof(aim_prim_term));
    d.occ = (double *)malloc((size_t)in->n_nat * sizeof(double));
    d.re = (double *)malloc(n_o * sizeof(double));
    d.im = (double *)malloc(n_o * sizeof(double));
    if (!d.terms || !d.occ || !d.re || !d.im) {
        aim_mc_dirac_spinors_free(&d);
        return AIM_ERR_NOMEM;
    }
    memcpy(d.terms, in->terms, (size_t)in->n_raw * sizeof(aim_prim_term));
    memcpy(d.occ, in->occ, (size_t)in->n_nat * sizeof(double));
    memcpy(d.re, in->re, n_o * sizeof(double));
    memcpy(d.im, in->im, n_o * sizeof(double));
    aim_mc_dirac_spinors_free(dst);
    *dst = d;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_mc_state_set_dirac_spinors(aim_mc_state *mc, int32_t comp, const aim_mc_dirac_input *in, aim_wfx_4c_density *d4)
{
    if (!mc || comp < 0 || comp > mc->n_species || !in) return AIM_ERR_ARG;
    if (comp == 0) {
        if (d4) return AIM_ERR_ARG; /* the electrons' four-component density is the slot itself */
        const int32_t rc = aim_mc_dirac_spinors_copy(&mc->e_dirac, in);
        if (rc == AIM_OK) mc->has_e_dirac = 1;
        return rc;
    }
    aim_mc_species *sp = &mc->species[comp - 1];
    if (!d4 || sp->is_callback) return AIM_ERR_ARG;
    aim_kinetic_eval_fn keval = NULL;
    aim_int kscr = 0;
    int32_t rc = aim_wfx_4c_density_as_kinetic_source(d4, &keval, &kscr);
    if (rc != AIM_OK) return rc;
    if (!aim_mc_callback_scratch_fits(1, kscr)) return AIM_ERR_RANGE;
    rc = aim_mc_dirac_spinors_copy(&sp->dirac, in);
    if (rc != AIM_OK) return rc;
    if (sp->dirac_d4) aim_wfx_4c_density_destroy(sp->dirac_d4);
    sp->dirac_d4 = d4;
    sp->dirac_kin = keval;
    sp->dirac_kin_n_scratch = kscr;
    sp->has_dirac = 1;
    aim_mc_update_scratch_size(mc);
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_mc_state_set_dirac_pair(aim_mc_state *mc, int32_t x, int32_t y, int32_t nx, int32_t ny,
                                                 const double *g_re, const double *g_im)
{
    if (!mc || x < 0 || y <= x || y > mc->n_species || nx < 1 || ny < 1 || !g_re || !g_im) return AIM_ERR_ARG;
    size_t pd = 0, total = 0;
    if (!aim_mc_mul_size((size_t)nx, (size_t)ny, &pd) || !aim_mc_mul_size(pd, pd, &total) || total > SIZE_MAX / sizeof(double))
        return AIM_ERR_RANGE;
    aim_mc_dirac_pair *grown = (aim_mc_dirac_pair *)realloc(mc->dirac_pair, ((size_t)mc->n_dirac_pair + 1u) * sizeof(*grown));
    if (!grown) return AIM_ERR_NOMEM;
    mc->dirac_pair = grown;
    aim_mc_dirac_pair *p = &mc->dirac_pair[mc->n_dirac_pair];
    p->x = x;
    p->y = y;
    p->nx = nx;
    p->ny = ny;
    p->re = (double *)malloc(total * sizeof(double));
    p->im = (double *)malloc(total * sizeof(double));
    if (!p->re || !p->im) {
        free(p->re);
        free(p->im);
        return AIM_ERR_NOMEM;
    }
    memcpy(p->re, g_re, total * sizeof(double));
    memcpy(p->im, g_im, total * sizeof(double));
    ++mc->n_dirac_pair;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_mc_state_set_dirac_refs(aim_mc_state *mc, const aim_mc_dirac_refs *refs)
{
    if (!mc || !refs || refs->n_comp < 1 || refs->n_comp > AIM_MC_MAX_SPECIES) return AIM_ERR_ARG;
    mc->dirac_refs = *refs;
    mc->has_dirac_refs = 1;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_mc_state_dirac_view(const aim_mc_state *mc, int32_t comp, aim_mc_dirac_view *out)
{
    if (!mc || !out || comp < 0 || comp > mc->n_species) return AIM_ERR_ARG;
    const aim_mc_dirac_spinors *d = NULL;
    if (comp == 0) d = mc->has_e_dirac ? &mc->e_dirac : NULL;
    else d = mc->species[comp - 1].has_dirac ? &mc->species[comp - 1].dirac : NULL;
    if (!d) return AIM_ERR_UNSUPPORTED;
    out->n_raw = d->n_raw;
    out->n_nat = d->n_nat;
    out->terms = d->terms;
    out->occ = d->occ;
    out->re = d->re;
    out->im = d->im;
    return AIM_OK;
}

AIM_INTERNAL const double *aim_mc_state_dirac_pair_view(const aim_mc_state *mc, int32_t x, int32_t y, int32_t *nx_out, int32_t *ny_out,
                                                        const double **im_out)
{
    if (!mc) return NULL;
    for (int32_t k = 0; k < mc->n_dirac_pair; ++k) {
        const aim_mc_dirac_pair *p = &mc->dirac_pair[k];
        if (p->x != x || p->y != y) continue;
        if (nx_out) *nx_out = p->nx;
        if (ny_out) *ny_out = p->ny;
        if (im_out) *im_out = p->im;
        return p->re;
    }
    return NULL;
}

AIM_INTERNAL int32_t aim_mc_state_dirac_refs(const aim_mc_state *mc, aim_mc_dirac_refs *out)
{
    if (!mc || !out) return AIM_ERR_ARG;
    if (!mc->has_dirac_refs) return AIM_ERR_UNSUPPORTED;
    *out = mc->dirac_refs;
    return AIM_OK;
}

AIM_INTERNAL const aim_wfx_4c_density *aim_mc_state_dirac_d4(const aim_mc_state *mc, int32_t comp)
{
    if (!mc || comp < 0 || comp > mc->n_species) return NULL;
    return comp == 0 ? mc->e_4c : mc->species[comp - 1].dirac_d4;
}

int32_t aim_mc_state_set_electron_field(aim_mc_state *mc, int32_t field)
{
    if (!mc || field < AIM_MC_ELECTRON_FIELD_UNSPECIFIED || field > AIM_MC_ELECTRON_FIELD_2C_PICTURE) return AIM_ERR_ARG;
    /* a four-component density declares its own picture; a wavefunction or a callback is declared by its caller */
    if (mc->e_4c || !(mc->e_wfn || mc->e_has_source)) return AIM_ERR_UNSUPPORTED;
    mc->e_field = field;
    return AIM_OK;
}

int32_t aim_mc_state_set_diagnostics(aim_mc_state *mc, uint32_t flags)
{
    if (!mc || (flags & ~(uint32_t)AIM_MC_DIAG_SMALL_COMPONENT_FLUX)) return AIM_ERR_ARG;
    /* rho_S exists only where the electron slot is a four-component density that carries small-component functions */
    if ((flags & AIM_MC_DIAG_SMALL_COMPONENT_FLUX) && !(mc->e_4c && mc->e_4c->n_prim_s > 0)) return AIM_ERR_UNSUPPORTED;
    mc->diagnostics = flags;
    return AIM_OK;
}

int32_t aim_mc_state_remove_species(aim_mc_state *mc)
{
    if (!mc) return AIM_ERR_ARG;
    if (!(mc->e_wfn || mc->e_has_source)) return AIM_ERR_UNSUPPORTED; /* nothing would remain */
    aim_mc_state next = *mc;
    next.species = NULL;
    next.n_species = 0;
    next.species_dirac = 0; /* no species left to be Dirac particles */
    next.dirac_pair = NULL;
    next.n_dirac_pair = 0;
    next.has_dirac_refs = 0;
    next.center_xyz = NULL;
    int32_t rc = aim_mc_rebuild_centers(&next);
    if (rc != AIM_OK) return rc;
    aim_mc_update_scratch_size(&next);
    for (int32_t i = 0; i < mc->n_species; ++i) aim_mc_species_free(&mc->species[i]);
    free(mc->species);
    aim_mc_dirac_pairs_free(mc);
    free(mc->center_xyz);
    *mc = next;
    return AIM_OK;
}

static int32_t aim_mc_append_species(aim_mc_state *mc, aim_mc_species *sp)
{
    aim_mc_species *species = (aim_mc_species *)realloc(mc->species,
        (size_t)(mc->n_species + 1) * sizeof(*species));
    if (!species) {
        aim_mc_species_free(sp);
        return AIM_ERR_NOMEM;
    }
    mc->species = species;
    species[mc->n_species++] = *sp;
    int32_t rc = aim_mc_rebuild_centers(mc);
    if (rc != AIM_OK) {
        aim_mc_species_free(&species[--mc->n_species]);
        return rc;
    }
    aim_mc_update_scratch_size(mc);
    return AIM_OK;
}

static int32_t aim_mc_add_species_gto_ex(
    aim_mc_state *mc, const char *symbol, double mass_me, double charge, double spin,
    int32_t statistics, double n_particles, int32_t n_prims, const double *center_xyz,
    const int32_t *prim_type, const int32_t *prim_lxyz_explicit, const double *prim_exp,
    int32_t n_orb, const double *mo_occ, const double *mo_C, const double *gamma_prim)
{
    if (!mc || !symbol || !symbol[0] || !isfinite(mass_me) || !(mass_me > 0.0) ||
        !isfinite(charge) || !isfinite(spin) || spin < 0.0 ||
        (statistics != AIM_MC_FERMION && statistics != AIM_MC_BOSON &&
         statistics != AIM_MC_DISTINGUISHABLE) ||
        !isfinite(n_particles) || n_particles < 0.0 ||
        n_prims <= 0 || !center_xyz || (!prim_type && !prim_lxyz_explicit) || !prim_exp) {
        return AIM_ERR_ARG;
    }
    int have_mo = (n_orb > 0 && mo_occ && mo_C);
    int have_gp = (gamma_prim != NULL);
    if ((have_mo && have_gp) || (!have_mo && !have_gp) || (n_orb < 0)) return AIM_ERR_ARG;
    if (aim_mc_total_species_count(mc) >= AIM_MC_MAX_SPECIES) return AIM_ERR_RANGE;

    size_t np = (size_t)n_prims;
    size_t n_ctr3 = 0, np2 = 0, norb_np = 0;
    if (!aim_mc_mul_size(np, 3u, &n_ctr3) || !aim_mc_mul_size(np, np, &np2) ||
        (have_mo && !aim_mc_mul_size((size_t)n_orb, np, &norb_np))) {
        return AIM_ERR_RANGE;
    }
    if (n_prims > INT32_MAX / 3 || np2 > SIZE_MAX / sizeof(double) ||
        norb_np > SIZE_MAX / sizeof(double) || np > (SIZE_MAX / sizeof(double) - 16u) / 10u) return AIM_ERR_RANGE;
    if (!aim_mc_coords_ok(center_xyz, n_ctr3) || !aim_mc_coords_ok(prim_exp, np)) {
        return AIM_ERR_PARSE;
    }
    for (int32_t mu = 0; mu < n_prims; ++mu) {
        if (!(prim_exp[mu] > 0.0)) return AIM_ERR_PARSE;
    }
    if (have_mo && (!aim_mc_coords_ok(mo_occ, (size_t)n_orb) || !aim_mc_coords_ok(mo_C, norb_np))) {
        return AIM_ERR_PARSE;
    }
    if (have_gp && !aim_mc_coords_ok(gamma_prim, np2)) return AIM_ERR_PARSE;

    aim_mc_species sp;
    memset(&sp, 0, sizeof(sp));
    snprintf(sp.symbol, sizeof(sp.symbol), "%s", symbol);
    sp.mass_me = mass_me;
    sp.charge = charge;
    sp.spin = spin;
    sp.statistics = statistics;
    sp.is_callback = 0;
    sp.n_particles = n_particles;
    sp.n_prims = n_prims;
    sp.n_orb = have_mo ? n_orb : 0;

    sp.center_xyz = (double *)malloc(n_ctr3 * sizeof(double));
    sp.prim_type = (int32_t *)malloc(np * sizeof(int32_t));
    sp.prim_lxyz = (int32_t *)malloc(n_ctr3 * sizeof(int32_t));
    sp.prim_exp = (double *)malloc(np * sizeof(double));
    sp.gamma_prim = (double *)calloc(np2, sizeof(double));
    if (have_mo) {
        sp.mo_occ = (double *)malloc((size_t)n_orb * sizeof(double));
        sp.mo_C = (double *)malloc(norb_np * sizeof(double));
    }
    if (!sp.center_xyz || !sp.prim_type || !sp.prim_lxyz || !sp.prim_exp || !sp.gamma_prim ||
        (have_mo && (!sp.mo_occ || !sp.mo_C))) {
        aim_mc_species_free(&sp);
        return AIM_ERR_NOMEM;
    }

    memcpy(sp.center_xyz, center_xyz, n_ctr3 * sizeof(double));
    memcpy(sp.prim_exp, prim_exp, np * sizeof(double));
    for (int32_t mu = 0; mu < n_prims; ++mu) {
        if (prim_lxyz_explicit) {
            int32_t lx = prim_lxyz_explicit[3 * mu + 0];
            int32_t ly = prim_lxyz_explicit[3 * mu + 1];
            int32_t lz = prim_lxyz_explicit[3 * mu + 2];
            if (lx < 0 || ly < 0 || lz < 0) {
                aim_mc_species_free(&sp);
                return AIM_ERR_PARSE;
            }
            if ((int64_t)lx + ly + lz > AIM_MAX_ANGULAR_MOMENTUM) {
                aim_mc_species_free(&sp);
                return AIM_ERR_UNSUPPORTED;
            }
            sp.prim_lxyz[3 * mu + 0] = lx;
            sp.prim_lxyz[3 * mu + 1] = ly;
            sp.prim_lxyz[3 * mu + 2] = lz;
            int32_t kt = prim_type ? prim_type[mu] : aim_lxyz_to_keith_type(lx, ly, lz);
            sp.prim_type[mu] = kt > 0 ? kt : 1;
        } else {
            sp.prim_type[mu] = prim_type[mu];
            if (aim_keith_type_to_lxyz(prim_type[mu], sp.prim_lxyz + 3 * mu) != AIM_OK) {
                aim_mc_species_free(&sp);
                return AIM_ERR_PARSE;
            }
        }
    }

    if (have_mo) {
        memcpy(sp.mo_occ, mo_occ, (size_t)n_orb * sizeof(double));
        memcpy(sp.mo_C, mo_C, norb_np * sizeof(double));
        double *weighted = (double *)malloc(norb_np * sizeof(double));
        if (!weighted) {
            aim_mc_species_free(&sp);
            return AIM_ERR_NOMEM;
        }
        for (int32_t i = 0; i < n_orb; ++i) {
            double *row = weighted + (size_t)i * np;
            int32_t rc = aim_dcopy(n_prims, sp.mo_C + (size_t)i * np, row);
            if (rc == AIM_OK) rc = aim_dscal(n_prims, sp.mo_occ[i], row);
            if (rc != AIM_OK) {
                free(weighted);
                aim_mc_species_free(&sp);
                return rc;
            }
        }
        int32_t rc = aim_dgemm(1, 0, n_prims, n_prims, n_orb, 1.0,
                               sp.mo_C, weighted, 0.0, sp.gamma_prim);
        free(weighted);
        if (rc != AIM_OK) {
            aim_mc_species_free(&sp);
            return rc;
        }
    } else {
        for (int32_t mu = 0; mu < n_prims; ++mu) {
            for (int32_t nu = mu; nu < n_prims; ++nu) {
                double a = gamma_prim[(size_t)mu * np + (size_t)nu];
                double b = gamma_prim[(size_t)nu * np + (size_t)mu];
                if (fabs(a - b) > 1e-6 * (1.0 + fabs(a) + fabs(b))) {
                    aim_mc_species_free(&sp);
                    return AIM_ERR_ARG;
                }
                double sym = 0.5 * (a + b);
                sp.gamma_prim[(size_t)mu * np + (size_t)nu] = sym;
                sp.gamma_prim[(size_t)nu * np + (size_t)mu] = sym;
            }
        }
    }

    sp.tr_rdm1 = aim_mc_gto_overlap_trace(sp.n_prims, sp.center_xyz, sp.prim_lxyz, sp.prim_exp, sp.gamma_prim);

    if (!isfinite(sp.tr_rdm1)) {
        aim_mc_species_free(&sp);
        return AIM_ERR_RANGE;
    }
    return aim_mc_append_species(mc, &sp);
}

int32_t aim_mc_state_add_species_gto(
    aim_mc_state *mc, const char *symbol, double mass_me, double charge, double spin,
    int32_t statistics, double n_particles, int32_t n_prims, const double *center_xyz,
    const int32_t *prim_type, const double *prim_exp, int32_t n_orb,
    const double *mo_occ, const double *mo_C, const double *gamma_prim)
{
    return aim_mc_add_species_gto_ex(
        mc, symbol, mass_me, charge, spin, statistics, n_particles,
        n_prims, center_xyz, prim_type, NULL, prim_exp, n_orb, mo_occ, mo_C, gamma_prim);
}

int32_t aim_mc_state_add_species_source(
    aim_mc_state *mc, const char *symbol, double mass_me, double charge, double spin,
    int32_t statistics, double n_particles, const aim_density_source *source,
    aim_kinetic_eval_fn kinetic_eval, void *kinetic_user, aim_int kinetic_n_scratch)
{
    if (!mc || !symbol || !symbol[0] || !isfinite(mass_me) || !(mass_me > 0.0) ||
        !isfinite(charge) || !isfinite(spin) || spin < 0.0 ||
        (statistics != AIM_MC_FERMION && statistics != AIM_MC_BOSON &&
         statistics != AIM_MC_DISTINGUISHABLE) ||
        !isfinite(n_particles) || n_particles < 0.0 ||
        !source || !source->eval || source->n_scratch < 0 ||
        (kinetic_eval && kinetic_n_scratch < 0)) {
        return AIM_ERR_ARG;
    }
    if (source->n_centers < 0 || (source->n_centers && !source->center_xyz)) return AIM_ERR_ARG;
    if (!aim_mc_callback_scratch_fits(source->n_scratch, kinetic_eval ? kinetic_n_scratch : 0)) return AIM_ERR_RANGE;
    if (aim_mc_total_species_count(mc) >= AIM_MC_MAX_SPECIES) return AIM_ERR_RANGE;

    aim_mc_species sp;
    memset(&sp, 0, sizeof(sp));
    snprintf(sp.symbol, sizeof(sp.symbol), "%s", symbol);
    sp.mass_me = mass_me;
    sp.charge = charge;
    sp.spin = spin;
    sp.statistics = statistics;
    sp.is_callback = 1;
    sp.n_particles = n_particles;
    sp.tr_rdm1 = aim_mc_callback_trace(mc, n_particles);
    sp.cb_src = *source;
    sp.cb_kin = kinetic_eval;
    sp.cb_kin_user = kinetic_eval ? kinetic_user : NULL;
    sp.cb_kin_n_scratch = kinetic_eval ? kinetic_n_scratch : 0;

    return aim_mc_append_species(mc, &sp);
}

int32_t aim_mc_state_set_species_ea_2rdm(
    aim_mc_state *mc, int32_t quantum_species_idx,
    int32_t n_e_orb, int32_t n_sp_orb, const double *gamma_ea)
{
    if (!mc || quantum_species_idx < 0 || quantum_species_idx >= mc->n_species ||
        n_e_orb <= 0 || n_sp_orb <= 0 || !gamma_ea) {
        return AIM_ERR_ARG;
    }
    size_t pair_dim = 0, total = 0;
    if (!aim_mc_mul_size((size_t)n_e_orb, (size_t)n_sp_orb, &pair_dim) ||
        !aim_mc_mul_size(pair_dim, pair_dim, &total) ||
        total > SIZE_MAX / sizeof(double)) {
        return AIM_ERR_RANGE;
    }
    aim_mc_species *sp = &mc->species[quantum_species_idx];
    int32_t rdm_rc = aim_mc_validate_ea_2rdm(mc, sp, n_e_orb, n_sp_orb, gamma_ea);
    if (rdm_rc != AIM_OK) return rdm_rc;

    double *copy = (double *)malloc(total * sizeof(double));
    if (!copy) return AIM_ERR_NOMEM;
    memcpy(copy, gamma_ea, total * sizeof(double));

    double tr = 0.0;
    for (int32_t i = 0; i < n_e_orb; ++i) {
        for (int32_t a = 0; a < n_sp_orb; ++a) {
            size_t idx = ((size_t)i * (size_t)n_sp_orb + (size_t)a) * pair_dim +
                         ((size_t)i * (size_t)n_sp_orb + (size_t)a);
            tr += copy[idx];
        }
    }

    free(sp->gamma_ea);
    sp->gamma_ea = copy;
    sp->has_ea_2rdm = 1;
    sp->ea_n_e_orb = n_e_orb;
    sp->ea_n_sp_orb = n_sp_orb;
    sp->tr_ea_2rdm = tr;
    return AIM_OK;
}

/* Attach a species-species pair tensor Gamma[a1, b1, a2, b2] (row-major) of the quantum species a <= b, in the natural orbitals of
 * both: the ordered particle-counting density <a+_{a1} a+_{b1} a_{b2} a_{a2}> whose trace is N_a N_b and whose two contractions
 * are N_b gamma_a and N_a gamma_b; for a == b, two or more identical particles, the trace is N (N - 1) and the contraction
 * (N - 1) gamma. A tensor already attached for the pair is replaced only after the new one has passed. */
int32_t aim_mc_state_set_species_pair_2rdm(
    aim_mc_state *mc, int32_t quantum_species_a, int32_t quantum_species_b,
    int32_t n_a_orb, int32_t n_b_orb, const double *gamma_ab)
{
    if (!mc || quantum_species_a < 0 || quantum_species_b < quantum_species_a || quantum_species_b >= mc->n_species ||
        n_a_orb <= 0 || n_b_orb <= 0 || !gamma_ab || (quantum_species_a == quantum_species_b && n_a_orb != n_b_orb)) {
        return AIM_ERR_ARG;
    }
    size_t pair_dim = 0, total = 0;
    if (!aim_mc_mul_size((size_t)n_a_orb, (size_t)n_b_orb, &pair_dim) || !aim_mc_mul_size(pair_dim, pair_dim, &total) ||
        total > SIZE_MAX / sizeof(double)) {
        return AIM_ERR_RANGE;
    }
    int32_t rc = quantum_species_a == quantum_species_b
                     ? aim_mc_validate_same_species_2rdm(mc, &mc->species[quantum_species_a], n_a_orb, gamma_ab)
                     : aim_mc_validate_ss_2rdm(mc, &mc->species[quantum_species_a], &mc->species[quantum_species_b],
                                               n_a_orb, n_b_orb, gamma_ab);
    if (rc != AIM_OK) return rc;
    double *copy = (double *)malloc(total * sizeof(double));
    if (!copy) return AIM_ERR_NOMEM;
    memcpy(copy, gamma_ab, total * sizeof(double));
    for (int32_t k = 0; k < mc->n_ss; ++k) {
        if (mc->ss[k].a == quantum_species_a && mc->ss[k].b == quantum_species_b) {
            free(mc->ss[k].gamma);
            mc->ss[k].gamma = copy;
            mc->ss[k].n_a = n_a_orb;
            mc->ss[k].n_b = n_b_orb;
            return AIM_OK;
        }
    }
    aim_mc_ss_sector *grown = (aim_mc_ss_sector *)realloc(mc->ss, ((size_t)mc->n_ss + 1u) * sizeof(*grown));
    if (!grown) {
        free(copy);
        return AIM_ERR_NOMEM;
    }
    mc->ss = grown;
    mc->ss[mc->n_ss].a = quantum_species_a;
    mc->ss[mc->n_ss].b = quantum_species_b;
    mc->ss[mc->n_ss].n_a = n_a_orb;
    mc->ss[mc->n_ss].n_b = n_b_orb;
    mc->ss[mc->n_ss].gamma = copy;
    ++mc->n_ss;
    return AIM_OK;
}

/* ---- XML-like WFX sub-block helpers for <Non-BO Quantum Species> ---- */
static const char *aim_mc_find_tag_in_span(const char *start, const char *end, const char *tag)
{
    if (!start || !end || !tag || end <= start) return NULL;
    size_t tlen = strlen(tag);
    for (const char *p = start; (size_t)(end - p) >= tlen; ++p) {
        if (*p == '<' && strncmp(p, tag, tlen) == 0) {
            return p + tlen;
        }
    }
    return NULL;
}

static const char *aim_mc_find_literal_in_span(const char *start, const char *end, const char *lit)
{
    if (!start || !end || !lit || end <= start) return NULL;
    size_t llen = strlen(lit);
    for (const char *p = start; (size_t)(end - p) >= llen; ++p) {
        if (strncmp(p, lit, llen) == 0) return p;
    }
    return NULL;
}

static int aim_mc_expect_lit(const char **pp, const char *end, const char *lit)
{
    const char *p = *pp;
    size_t n = strlen(lit);
    while (p < end && isspace((unsigned char)*p)) ++p;
    if ((size_t)(end - p) < n || strncmp(p, lit, n) != 0) return 0;
    *pp = p + n;
    return 1;
}

static int aim_mc_read_reals_span(const char **pp, const char *end, size_t n, double *out)
{
    const char *p = *pp;
    for (size_t i = 0; i < n; ++i) {
        while (p < end && isspace((unsigned char)*p)) ++p;
        if (p >= end || *p == '<') return 0;
        char *e = NULL;
        double v = aim_wfx_strtod_fortran(p, &e);
        if (e == p || e > end || !isfinite(v) ||
            (e < end && !isspace((unsigned char)*e) && *e != '<' && *e != '+' && *e != '-')) {
            return 0;
        }
        out[i] = v;
        p = e;
    }
    *pp = p;
    return 1;
}

static int aim_mc_read_ints_span(const char **pp, const char *end, size_t n, int32_t *out)
{
    const char *p = *pp;
    for (size_t i = 0; i < n; ++i) {
        while (p < end && isspace((unsigned char)*p)) ++p;
        if (p >= end || *p == '<') return 0;
        char *e = NULL;
        long v = strtol(p, &e, 10);
        if (e == p || e > end || (e < end && !isspace((unsigned char)*e) && *e != '<') ||
            v < -2000000000L || v > 2000000000L) {
            return 0;
        }
        out[i] = (int32_t)v;
        p = e;
    }
    *pp = p;
    return 1;
}

static int aim_mc_read_token_tag(
    const char *start, const char *end, const char *open_tag, const char *close_tag,
    char *tok_out, size_t tok_cap)
{
    const char *p = aim_mc_find_tag_in_span(start, end, open_tag);
    if (!p) return 0;
    while (p < end && isspace((unsigned char)*p)) ++p;
    size_t n = 0;
    while (p < end && !isspace((unsigned char)*p) && *p != '<') {
        if (n + 1 >= tok_cap) return 0;
        tok_out[n++] = *p++;
    }
    tok_out[n] = '\0';
    return n > 0 && aim_mc_expect_lit(&p, end, close_tag);
}

static int aim_mc_block_reals_span(
    const char *start, const char *end, const char *open_tag, const char *close_tag,
    size_t n, double *out)
{
    const char *p = aim_mc_find_tag_in_span(start, end, open_tag);
    return p && aim_mc_read_reals_span(&p, end, n, out) && aim_mc_expect_lit(&p, end, close_tag);
}

static int aim_mc_block_ints_span(
    const char *start, const char *end, const char *open_tag, const char *close_tag,
    size_t n, int32_t *out)
{
    const char *p = aim_mc_find_tag_in_span(start, end, open_tag);
    return p && aim_mc_read_ints_span(&p, end, n, out) && aim_mc_expect_lit(&p, end, close_tag);
}

static int32_t aim_mc_parse_stats_token(const char *tok)
{
    if (!tok) return 0;
    if (strcmp(tok, "FERMION") == 0 || strcmp(tok, "fermion") == 0) return AIM_MC_FERMION;
    if (strcmp(tok, "BOSON") == 0 || strcmp(tok, "boson") == 0) return AIM_MC_BOSON;
    if (strcmp(tok, "DISTINGUISHABLE") == 0 || strcmp(tok, "distinguishable") == 0) {
        return AIM_MC_DISTINGUISHABLE;
    }
    return 0;
}

/* The model line of the file declares a nuclear-electronic Hartree-Fock state: "<Model> NEO-HF ... </Model>". Only that declaration
 * makes the pair sectors without a tensor a Hartree product (the zero cumulant); a file without it is never taken for one. */
static int aim_mc_model_declares_product(const char *buf, const char *buf_end)
{
    const char *open = aim_mc_find_tag_in_span(buf, buf_end, "<Model>");
    const char *close = open ? aim_mc_find_literal_in_span(open, buf_end, "</Model>") : NULL;
    if (!open || !close) return 0;
    /* the first word of the model is the method, the rest the electronic Hamiltonian ("NEO-HF 4C-DC"): only an exact NEO-HF is a Hartree product
     * (NEO-HF-MP2 and the like are correlated) */
    const char *p = open; /* the tag finder returns the text after the tag */
    while (p < close && isspace((unsigned char)*p)) ++p;
    char word[16];
    size_t n = 0;
    while (p < close && !isspace((unsigned char)*p) && *p != '<' && n + 1 < sizeof(word)) word[n++] = (char)toupper((unsigned char)*p++);
    word[n] = '\0';
    if (p < close && !isspace((unsigned char)*p) && *p != '<') return 0; /* a longer word than any method name here */
    return strcmp(word, "NEO-HF") == 0 || strcmp(word, "NEO_HF") == 0;
}

/* Attach the pair densities of the quantum species that the RDM archive of the file holds for its one selected state: the rank-two
 * records of kind expectation (bra = ket) with the axes [a, b, a, b] of the species a <= b, real, over the full orbital set of each
 * species. The basis of an axis must be a declared basis root of n_orb functions in which the archive also holds the one-particle
 * density of that species for the same state and kind, and that density must be the diagonal occupations of the orbitals of the
 * species block: this binds the root to those orbitals, in their order. The record of a product ansatz of two different species adds
 * nothing to the declaration of the product and is left out. A record that does not meet these conditions, or whose tensor fails the
 * checks of aim_mc_state_set_species_pair_2rdm, is not attached: the energy partition then refuses the missing sector by name. */
static int aim_mc_record_binds_species(const aim_rdm_archive *ar, const aim_mc_species *sp, int64_t state_id, const char *basis, const char *kind)
{
    int root = 0, bound = 0;
    for (size_t i = 0; i < aim_rdm_archive_basis_root_count(ar) && !root; ++i) {
        aim_rdm_basis_root r;
        root = aim_rdm_archive_basis_root_info(ar, i, &r) == AIM_OK && strcmp(r.basis_id, basis) == 0 && r.n_functions == (uint64_t)sp->n_orb;
    }
    for (size_t i = 0; root && i < aim_rdm_archive_record_count(ar) && !bound; ++i) {
        aim_rdm_record r;
        if (aim_rdm_archive_record_info(ar, i, &r) != AIM_OK || r.rank != 1u || r.n_axes != 2u || r.bra_state_id != state_id ||
            r.ket_state_id != state_id || r.imag_values || strcmp(r.density_kind, kind) != 0) continue;
        bound = 1;
        for (int k = 0; k < 2 && bound; ++k)
            bound = strcmp(r.species_by_axis[k], sp->symbol) == 0 && strcmp(r.basis_by_axis[k], basis) == 0 && r.dimensions[k] == (uint64_t)sp->n_orb;
        const size_t n = (size_t)sp->n_orb;
        for (size_t p = 0; p < n * n && bound; ++p)
            bound = aim_mc_rdm_close(r.real_values[p], p / n == p % n ? sp->mo_occ[p / n] : 0.0);
    }
    return bound;
}

static int32_t aim_mc_attach_archive_pairs(aim_mc_state *mc, const char *buf)
{
    if (mc->rdm_norm != AIM_MC_NORM_PARTICLE_COUNTING) return AIM_OK;
    aim_rdm_archive *ar = NULL;
    int32_t rc = aim_wfx_parse_rdm_archive_buffer(buf, &ar);
    if (rc != AIM_OK || !ar) {
        aim_rdm_archive_destroy(ar);
        return rc == AIM_ERR_NOMEM ? rc : AIM_OK;
    }
    int64_t state_id = -1;
    int n_selected = 0;
    for (size_t i = 0; i < aim_rdm_archive_state_count(ar); ++i) {
        aim_rdm_state s;
        if (aim_rdm_archive_state_info(ar, i, &s) == AIM_OK && s.selected) {
            state_id = s.state_id;
            ++n_selected;
        }
    }
    rc = AIM_OK;
    for (size_t i = 0; n_selected == 1 && i < aim_rdm_archive_record_count(ar) && rc == AIM_OK; ++i) {
        aim_rdm_record r;
        if (aim_rdm_archive_record_info(ar, i, &r) != AIM_OK || r.rank != 2u || r.n_axes != 4u || r.bra_state_id != state_id ||
            r.ket_state_id != state_id || r.imag_values || strcmp(r.index_convention, AIM_RDM_INDEX_CANONICAL_V1) != 0 ||
            strcmp(r.metric_convention, AIM_RDM_METRIC_ORTHONORMAL_DELTA) != 0) continue;
        int32_t ab[2] = {-1, -1};
        for (int k = 0; k < 2; ++k)
            for (int32_t s = 0; s < mc->n_species; ++s)
                if (strcmp(r.species_by_axis[k], mc->species[s].symbol) == 0) ab[k] = ab[k] == -1 ? s : -2; /* a repeated symbol binds nothing */
        if (ab[0] < 0 || ab[1] < ab[0]) continue;
        if (ab[0] != ab[1] && strcmp(r.density_kind, "PRODUCT_ANSATZ") == 0) continue;
        if (aim_mc_state_ss_tensor(mc, ab[0], ab[1], NULL, NULL)) continue;
        int ok = 1;
        for (int k = 0; k < 2 && ok; ++k) {
            const aim_mc_species *sp = &mc->species[ab[k]];
            ok = !sp->is_callback && sp->n_orb > 0 && sp->mo_occ && r.dimensions[k] == (uint64_t)sp->n_orb && r.dimensions[k + 2] == r.dimensions[k] &&
                 strcmp(r.species_by_axis[k + 2], r.species_by_axis[k]) == 0 && strcmp(r.basis_by_axis[k + 2], r.basis_by_axis[k]) == 0 &&
                 aim_mc_record_binds_species(ar, sp, state_id, r.basis_by_axis[k], r.density_kind);
        }
        if (!ok) continue;
        rc = aim_mc_state_set_species_pair_2rdm(mc, ab[0], ab[1], mc->species[ab[0]].n_orb, mc->species[ab[1]].n_orb, r.real_values);
        if (rc != AIM_ERR_NOMEM) rc = AIM_OK;
    }
    aim_rdm_archive_destroy(ar);
    return rc;
}

aim_mc_state *aim_mc_state_load_buffer(const char *buf, size_t len, int32_t *status_out)
{
    if (!buf || len == 0) {
        if (status_out) *status_out = AIM_ERR_ARG;
        return NULL;
    }
    const char *buf_end = buf + len;
    const char *sec_body = aim_mc_find_tag_in_span(buf, buf_end, "<Non-BO Quantum Species>");
    const char *sec_close = sec_body ? aim_mc_find_literal_in_span(sec_body, buf_end, "</Non-BO Quantum Species>") : NULL;
    if (!sec_body || !sec_close) {
        if (status_out) *status_out = AIM_ERR_PARSE;
        return NULL;
    }

    int32_t n_sp = 0;
    if (!aim_mc_block_ints_span(sec_body, sec_close,
                                  "<Number of Quantum Species>", "</Number of Quantum Species>",
                                  1, &n_sp) ||
        n_sp <= 0 || n_sp > AIM_MC_MAX_SPECIES) {
        if (status_out) *status_out = AIM_ERR_PARSE;
        return NULL;
    }

    char frame_tok[64] = "body_frame";
    if (aim_mc_find_tag_in_span(sec_body, sec_close, "<Coordinate Frame>")) {
        if (!aim_mc_read_token_tag(sec_body, sec_close,
                                     "<Coordinate Frame>", "</Coordinate Frame>",
                                     frame_tok, sizeof(frame_tok))) {
            if (status_out) *status_out = AIM_ERR_PARSE;
            return NULL;
        }
    }

    int32_t norm_kind = AIM_MC_NORM_PARTICLE_COUNTING;
    if (aim_mc_find_tag_in_span(sec_body, sec_close, "<RDM Normalization>")) {
        char ntok[64] = {0};
        if (!aim_mc_read_token_tag(sec_body, sec_close,
                                     "<RDM Normalization>", "</RDM Normalization>",
                                     ntok, sizeof(ntok))) {
            if (status_out) *status_out = AIM_ERR_PARSE;
            return NULL;
        }
        if (strcmp(ntok, "PARTICLE_COUNTING") == 0) norm_kind = AIM_MC_NORM_PARTICLE_COUNTING;
        else if (strcmp(ntok, "UNIT") == 0) norm_kind = AIM_MC_NORM_UNIT;
        else {
            if (status_out) *status_out = AIM_ERR_PARSE;
            return NULL;
        }
    }

    int32_t st = AIM_OK;
    aim_mc_state *mc = aim_mc_state_create(frame_tok, norm_kind, &st);
    if (!mc) {
        if (status_out) *status_out = st;
        return NULL;
    }
    mc->product_declared = aim_mc_model_declares_product(buf, buf_end);
    {
        double q = 0.0;
        if (aim_mc_find_tag_in_span(buf, buf_end, "<Net Charge>") &&
            aim_mc_block_reals_span(buf, buf_end, "<Net Charge>", "</Net Charge>", 1, &q)) {
            mc->has_declared_net_charge = 1;
            mc->declared_net_charge = q;
        }
    }

    /* Four-component electrons (a four-component Hamiltonian or small-component functions): J_e^0 = psi^dagger psi from the
     * spinors and their 1-RDM, not the large-component orbitals of the scalar section a producer may also write */
    if (aim_wfx_is_four_component(buf)) {
        int32_t est = AIM_OK;
        aim_wfx_4c_density *d4 = aim_wfx_4c_load_buffer_frame(buf, len, 0, 0, NULL, NULL, &est);
        if (!d4) {
            aim_mc_state_destroy(mc);
            if (status_out) *status_out = est != AIM_OK ? est : AIM_ERR_PARSE;
            return NULL;
        }
        est = aim_mc_state_attach_electrons_4c(mc, d4);
        if (est != AIM_OK) {
            aim_wfx_4c_density_destroy(d4);
            aim_mc_state_destroy(mc);
            if (status_out) *status_out = est;
            return NULL;
        }
        mc->e_owned_4c = d4;
    } else if (aim_mc_find_tag_in_span(buf, buf_end, "<Molecular Orbital Primitive Coefficients>")) {
        int32_t est = AIM_OK;
        aim_wfn *wfn = aim_wfx_load_wfn_buffer_internal(buf, len, &est);
        if (!wfn) {
            aim_mc_state_destroy(mc);
            if (status_out) *status_out = est != AIM_OK ? est : AIM_ERR_PARSE;
            return NULL;
        }
        mc->e_owned_wfn = wfn;
        est = aim_mc_state_attach_electrons_wfn(mc, wfn);
        if (est != AIM_OK) {
            aim_mc_state_destroy(mc);
            if (status_out) *status_out = est;
            return NULL;
        }
    }

    const char *cursor = sec_body;
    for (int32_t idx = 0; idx < n_sp; ++idx) {
        const char *sp_body = aim_mc_find_tag_in_span(cursor, sec_close, "<Quantum Species>");
        const char *sp_close = sp_body ? aim_mc_find_literal_in_span(sp_body, sec_close, "</Quantum Species>") : NULL;
        if (!sp_body || !sp_close) {
            aim_mc_state_destroy(mc);
            if (status_out) *status_out = AIM_ERR_PARSE;
            return NULL;
        }

        char sym_tok[32] = {0}, stats_tok[32] = {0};
        double mass_me = 0.0, charge = 0.0, spin = 0.0, n_part = 0.0;
        int32_t n_prims = 0;
        if (!aim_mc_read_token_tag(sp_body, sp_close, "<Species Symbol>", "</Species Symbol>", sym_tok, sizeof(sym_tok)) ||
            !aim_mc_block_reals_span(sp_body, sp_close, "<Species Mass Me>", "</Species Mass Me>", 1, &mass_me) ||
            !aim_mc_block_reals_span(sp_body, sp_close, "<Species Charge>", "</Species Charge>", 1, &charge) ||
            !aim_mc_block_reals_span(sp_body, sp_close, "<Species Spin>", "</Species Spin>", 1, &spin) ||
            !aim_mc_read_token_tag(sp_body, sp_close, "<Species Statistics>", "</Species Statistics>", stats_tok, sizeof(stats_tok)) ||
            !aim_mc_block_reals_span(sp_body, sp_close, "<Species Particle Count>", "</Species Particle Count>", 1, &n_part) ||
            !aim_mc_block_ints_span(sp_body, sp_close, "<Species Number of Primitives>", "</Species Number of Primitives>", 1, &n_prims) ||
            n_prims <= 0) {
            aim_mc_state_destroy(mc);
            if (status_out) *status_out = AIM_ERR_PARSE;
            return NULL;
        }
        int32_t stats = aim_mc_parse_stats_token(stats_tok);
        if (!stats) {
            aim_mc_state_destroy(mc);
            if (status_out) *status_out = AIM_ERR_PARSE;
            return NULL;
        }

        size_t np = (size_t)n_prims, n_ctr3 = 0, np2 = 0;
        if (!aim_mc_mul_size(np, 3u, &n_ctr3) || !aim_mc_mul_size(np, np, &np2) ||
            n_ctr3 > SIZE_MAX / sizeof(double) || np2 > SIZE_MAX / sizeof(double)) {
            aim_mc_state_destroy(mc);
            if (status_out) *status_out = AIM_ERR_RANGE;
            return NULL;
        }
        double *ctr = (double *)malloc(n_ctr3 * sizeof(double));
        int32_t *ptyp = (int32_t *)malloc(np * sizeof(int32_t));
        int32_t *plxyz = NULL;
        double *pexp = (double *)malloc(np * sizeof(double));
        if (!ctr || !ptyp || !pexp) {
            free(ctr); free(ptyp); free(pexp);
            aim_mc_state_destroy(mc);
            if (status_out) *status_out = AIM_ERR_NOMEM;
            return NULL;
        }
        int has_sp_lxyz = (aim_mc_find_tag_in_span(sp_body, sp_close, "<Species Primitive Exponents Lx Ly Lz>") != NULL);
        if (has_sp_lxyz) {
            plxyz = (int32_t *)malloc(n_ctr3 * sizeof(int32_t));
            if (!plxyz) {
                free(ctr); free(ptyp); free(pexp);
                aim_mc_state_destroy(mc);
                if (status_out) *status_out = AIM_ERR_NOMEM;
                return NULL;
            }
        }
        if (!aim_mc_block_reals_span(sp_body, sp_close, "<Species Primitive Centers>", "</Species Primitive Centers>", n_ctr3, ctr) ||
            !aim_mc_block_ints_span(sp_body, sp_close, "<Species Primitive Types>", "</Species Primitive Types>", np, ptyp) ||
            !aim_mc_block_reals_span(sp_body, sp_close, "<Species Primitive Exponents>", "</Species Primitive Exponents>", np, pexp) ||
            (has_sp_lxyz &&
             !aim_mc_block_ints_span(sp_body, sp_close, "<Species Primitive Exponents Lx Ly Lz>",
                                       "</Species Primitive Exponents Lx Ly Lz>", n_ctr3, plxyz))) {
            free(ctr); free(ptyp); free(plxyz); free(pexp);
            aim_mc_state_destroy(mc);
            if (status_out) *status_out = AIM_ERR_PARSE;
            return NULL;
        }

        int32_t add_rc = AIM_ERR_PARSE;
        if (aim_mc_find_tag_in_span(sp_body, sp_close, "<Species Natural Orbitals Count>")) {
            int32_t n_orb = 0;
            if (aim_mc_block_ints_span(sp_body, sp_close, "<Species Natural Orbitals Count>", "</Species Natural Orbitals Count>", 1, &n_orb) &&
                n_orb > 0) {
                size_t norb_np = 0;
                if (!aim_mc_mul_size((size_t)n_orb, np, &norb_np) || norb_np > SIZE_MAX / sizeof(double)) {
                    add_rc = AIM_ERR_RANGE;
                } else {
                    double *occ = (double *)malloc((size_t)n_orb * sizeof(double));
                    double *moc = (double *)malloc(norb_np * sizeof(double));
                    if (!occ || !moc) {
                        add_rc = AIM_ERR_NOMEM;
                    } else if (aim_mc_block_reals_span(sp_body, sp_close, "<Species Natural Orbital Occupations>", "</Species Natural Orbital Occupations>", (size_t)n_orb, occ) &&
                               aim_mc_block_reals_span(sp_body, sp_close, "<Species Natural Orbital Coefficients>", "</Species Natural Orbital Coefficients>", norb_np, moc)) {
                        add_rc = aim_mc_add_species_gto_ex(
                            mc, sym_tok, mass_me, charge, spin, stats, n_part,
                            n_prims, ctr, ptyp, plxyz, pexp, n_orb, occ, moc, NULL);
                    }
                    free(occ); free(moc);
                }
            }
        } else if (aim_mc_find_tag_in_span(sp_body, sp_close, "<Species Primitive 1-RDM>")) {
            double *gp = (double *)malloc(np2 * sizeof(double));
            if (!gp) {
                add_rc = AIM_ERR_NOMEM;
            } else if (aim_mc_block_reals_span(sp_body, sp_close, "<Species Primitive 1-RDM>", "</Species Primitive 1-RDM>", np2, gp)) {
                add_rc = aim_mc_add_species_gto_ex(
                    mc, sym_tok, mass_me, charge, spin, stats, n_part,
                    n_prims, ctr, ptyp, plxyz, pexp, 0, NULL, NULL, gp);
            }
            free(gp);
        }
        free(ctr); free(ptyp); free(plxyz); free(pexp);
        if (add_rc != AIM_OK) {
            aim_mc_state_destroy(mc);
            if (status_out) *status_out = add_rc;
            return NULL;
        }

        const char *p_ea = aim_mc_find_tag_in_span(sp_body, sp_close, "<Species Electron-Nucleus Pair 2-RDM>");
        if (p_ea) {
            int32_t dims[2] = {0, 0};
            if (!aim_mc_read_ints_span(&p_ea, sp_close, 2, dims) || dims[0] <= 0 || dims[1] <= 0) {
                aim_mc_state_destroy(mc);
                if (status_out) *status_out = AIM_ERR_PARSE;
                return NULL;
            }
            size_t pd = 0, tot_ea = 0;
            if (!aim_mc_mul_size((size_t)dims[0], (size_t)dims[1], &pd) ||
                !aim_mc_mul_size(pd, pd, &tot_ea) || tot_ea > SIZE_MAX / sizeof(double)) {
                aim_mc_state_destroy(mc);
                if (status_out) *status_out = AIM_ERR_RANGE;
                return NULL;
            }
            if (tot_ea > (size_t)(sp_close - p_ea)) {
                aim_mc_state_destroy(mc);
                if (status_out) *status_out = AIM_ERR_PARSE;
                return NULL;
            }
            double *g_ea = (double *)malloc(tot_ea * sizeof(double));
            if (!g_ea) {
                aim_mc_state_destroy(mc);
                if (status_out) *status_out = AIM_ERR_NOMEM;
                return NULL;
            }
            int32_t ea_rc = AIM_ERR_PARSE;
            if (aim_mc_read_reals_span(&p_ea, sp_close, tot_ea, g_ea) &&
                aim_mc_expect_lit(&p_ea, sp_close, "</Species Electron-Nucleus Pair 2-RDM>")) {
                ea_rc = aim_mc_state_set_species_ea_2rdm(mc, idx, dims[0], dims[1], g_ea);
            }
            free(g_ea);
            if (ea_rc != AIM_OK) {
                aim_mc_state_destroy(mc);
                if (status_out) *status_out = ea_rc;
                return NULL;
            }
        }
        cursor = sp_close + strlen("</Quantum Species>");
    }
    {
        const int32_t prc = aim_mc_attach_archive_pairs(mc, buf);
        if (prc != AIM_OK) {
            aim_mc_state_destroy(mc);
            if (status_out) *status_out = prc;
            return NULL;
        }
    }

    if (status_out) *status_out = AIM_OK;
    return mc;
}

aim_mc_state *aim_mc_state_load_file(const char *wfx_path, int32_t *status_out)
{
    size_t len = 0;
    int32_t st = AIM_OK;
    char *buf = aim_wfx_read_file_buf(wfx_path, &len, &st);
    if (!buf) {
        if (status_out) *status_out = st;
        return NULL;
    }
    aim_mc_state *mc = aim_mc_state_load_buffer(buf, len, status_out);
    free(buf);
    return mc;
}

int32_t aim_mc_state_get_info(const aim_mc_state *mc, aim_mc_state_info *info_out)
{
    if (!mc || !info_out) return AIM_ERR_ARG;
    memset(info_out, 0, sizeof(*info_out));
    snprintf(info_out->coordinate_frame, sizeof(info_out->coordinate_frame), "%s", mc->coordinate_frame);
    info_out->rdm_norm = mc->rdm_norm;
    info_out->selector_tier = aim_mc_field_tier(mc);
    info_out->electron_field = mc->e_field;
    snprintf(info_out->field_label, sizeof(info_out->field_label), "%s", aim_mc_field_label(mc->e_field));
    info_out->has_electrons = (mc->e_wfn || mc->e_has_source) ? 1 : 0;
    info_out->n_quantum_species = mc->n_species;
    info_out->total_species = aim_mc_total_species_count(mc);
    info_out->n_electrons = mc->e_n_electrons;
    double tr_g = mc->e_has_source ? aim_mc_callback_trace(mc, mc->e_n_electrons) : mc->e_n_electrons;
    for (int32_t s = 0; s < mc->n_species; ++s) {
        tr_g += mc->species[s].tr_rdm1 / mc->species[s].mass_me;
    }
    info_out->tr_gamma_mc = tr_g;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_mc_state_species_view(const aim_mc_state *mc, int32_t quantum_species_idx, aim_mc_species_view *out)
{
    if (!mc || !out || quantum_species_idx < 0 || quantum_species_idx >= mc->n_species) return AIM_ERR_ARG;
    const aim_mc_species *sp = &mc->species[quantum_species_idx];
    out->symbol = sp->symbol;
    out->mass_me = sp->mass_me;
    out->charge = sp->charge;
    out->spin = sp->spin;
    out->n_particles = sp->n_particles;
    out->statistics = sp->statistics;
    out->is_callback = sp->is_callback;
    out->n_prims = sp->is_callback ? 0 : sp->n_prims;
    out->n_orb = sp->n_orb;
    out->center_xyz = sp->center_xyz;
    out->prim_lxyz = sp->prim_lxyz;
    out->prim_exp = sp->prim_exp;
    out->gamma_prim = sp->gamma_prim;
    out->mo_occ = sp->mo_occ;
    out->mo_C = sp->mo_C;
    out->has_ea_2rdm = sp->has_ea_2rdm;
    return AIM_OK;
}

AIM_INTERNAL const aim_wfn *aim_mc_state_electron_wfn(const aim_mc_state *mc)
{
    return mc ? mc->e_wfn : NULL;
}

AIM_INTERNAL double aim_mc_state_electron_count(const aim_mc_state *mc)
{
    return mc ? mc->e_n_electrons : NAN;
}

AIM_INTERNAL const aim_wfx_4c_density *aim_mc_state_electron_4c(const aim_mc_state *mc)
{
    return mc ? mc->e_4c : NULL;
}

AIM_INTERNAL const double *aim_mc_state_ea_tensor(const aim_mc_state *mc, int32_t quantum_species_idx,
                                                  int32_t *n_e_orb_out, int32_t *n_sp_orb_out)
{
    if (!mc || quantum_species_idx < 0 || quantum_species_idx >= mc->n_species) return NULL;
    const aim_mc_species *sp = &mc->species[quantum_species_idx];
    if (!sp->has_ea_2rdm || !sp->gamma_ea) return NULL;
    if (n_e_orb_out) *n_e_orb_out = sp->ea_n_e_orb;
    if (n_sp_orb_out) *n_sp_orb_out = sp->ea_n_sp_orb;
    return sp->gamma_ea;
}

AIM_INTERNAL const double *aim_mc_state_ss_tensor(const aim_mc_state *mc, int32_t a, int32_t b,
                                                  int32_t *n_a_orb_out, int32_t *n_b_orb_out)
{
    if (!mc) return NULL;
    for (int32_t k = 0; k < mc->n_ss; ++k) {
        const aim_mc_ss_sector *sec = &mc->ss[k];
        if (sec->a != a || sec->b != b) continue;
        if (n_a_orb_out) *n_a_orb_out = sec->n_a;
        if (n_b_orb_out) *n_b_orb_out = sec->n_b;
        return sec->gamma;
    }
    return NULL;
}

AIM_INTERNAL int32_t aim_mc_state_product_declared(const aim_mc_state *mc)
{
    return mc ? mc->product_declared : 0;
}

AIM_INTERNAL int32_t aim_mc_state_declared_net_charge(const aim_mc_state *mc, double *q_out)
{
    if (!mc || !mc->has_declared_net_charge) return 0;
    if (q_out) *q_out = mc->declared_net_charge;
    return 1;
}

int32_t aim_mc_state_declare_hartree_product(aim_mc_state *mc, int32_t declared)
{
    if (!mc || (declared != 0 && declared != 1)) return AIM_ERR_ARG;
    mc->product_declared = declared;
    return AIM_OK;
}

AIM_INTERNAL size_t aim_mc_state_scratch_doubles(const aim_mc_state *mc)
{
    return mc ? (mc->scratch_doubles > 0 ? mc->scratch_doubles : 16u) : 0u;
}

/* Every species at a point with a caller's scratch (aim_mc_state_scratch_doubles doubles): the selector field Gamma and its
 * derivatives of the order asked, and the density and both kinetic forms of each species in the order of the state (the
 * electrons first). Any output may be NULL. G and K are NaN for a species without a kinetic form. */
AIM_INTERNAL int32_t aim_mc_state_eval_all(
    const aim_mc_state *mc, const double xyz[3], int32_t deriv_order, double *scratch,
    double *gamma_out, double grad_out[3], double hess_out[9],
    double *rho_sp_out, double *G_sp_out, double *K_sp_out)
{
    double g_tot = 0.0, k_tot = 0.0;
    const int want_kin = G_sp_out || K_sp_out;
    return aim_mc_eval_all_internal(mc, xyz, deriv_order, scratch, gamma_out, grad_out, hess_out,
                                    want_kin ? &g_tot : NULL, want_kin ? &k_tot : NULL, rho_sp_out, G_sp_out, K_sp_out);
}

/* The orbital 1-RDM D[i * n + j] of the natural orbitals that the pair tensors of the state use for one component: the
 * electrons (component -1, the natural orbitals of the wavefunction) or a quantum species (its index). D is the transform
 * C S P S C^T of the stored density matrix; the routine checks that the orbitals are orthonormal in the metric of the basis. The
 * caller frees *D_out. AIM_ERR_UNSUPPORTED for a component that has no natural orbitals or is supplied by callbacks. */
AIM_INTERNAL int32_t aim_mc_state_orbital_rdm(const aim_mc_state *mc, int32_t component, double **D_out, int32_t *n_orb_out)
{
    if (!mc || !D_out || !n_orb_out || component < -1 || component >= mc->n_species) return AIM_ERR_ARG;
    *D_out = NULL;
    *n_orb_out = 0;
    int32_t rc = AIM_OK;
    if (component < 0) {
        const aim_wfn *ew = mc->e_wfn;
        if (!ew || ew->mo_C_im || aim_wfn_london_active(ew) || ew->n_no <= 0 || ew->nao <= 0 || !ew->no_C || !ew->dm1_ao)
            return AIM_ERR_UNSUPPORTED;
        const size_t nn = (size_t)ew->nao * (size_t)ew->nao, no2 = (size_t)ew->n_no * (size_t)ew->n_no;
        double *S = (double *)malloc(nn * sizeof(double));
        double *D = (double *)malloc(no2 * sizeof(double));
        if (!S || !D) {
            free(S); free(D);
            return AIM_ERR_NOMEM;
        }
        rc = aim_md_int1e(ew, S, NULL, NULL);
        if (rc == AIM_OK) rc = aim_mc_build_orbital_rdm(ew->nao, ew->n_no, ew->no_C, ew->dm1_ao, S, D);
        free(S);
        if (rc != AIM_OK) {
            free(D);
            return rc;
        }
        *D_out = D;
        *n_orb_out = ew->n_no;
        return AIM_OK;
    }
    const aim_mc_species *sp = &mc->species[component];
    if (sp->is_callback || sp->n_orb <= 0 || !sp->mo_C || !sp->gamma_prim || sp->n_prims <= 0) return AIM_ERR_UNSUPPORTED;
    const size_t pp = (size_t)sp->n_prims * (size_t)sp->n_prims, oo = (size_t)sp->n_orb * (size_t)sp->n_orb;
    double *S = (double *)malloc(pp * sizeof(double));
    double *D = (double *)malloc(oo * sizeof(double));
    if (!S || !D) {
        free(S); free(D);
        return AIM_ERR_NOMEM;
    }
    rc = aim_mc_gto_overlap_matrix(sp->n_prims, sp->center_xyz, sp->prim_lxyz, sp->prim_exp, S);
    if (rc == AIM_OK) rc = aim_mc_build_orbital_rdm(sp->n_prims, sp->n_orb, sp->mo_C, sp->gamma_prim, S, D);
    free(S);
    if (rc != AIM_OK) {
        free(D);
        return rc;
    }
    *D_out = D;
    *n_orb_out = sp->n_orb;
    return AIM_OK;
}

int32_t aim_mc_state_get_species_info(
    const aim_mc_state *mc, int32_t total_species_idx, aim_mc_species_info *info_out)
{
    if (!mc || !info_out) return AIM_ERR_ARG;
    const int32_t has_e = (mc->e_wfn || mc->e_has_source) ? 1 : 0;
    const int32_t tot = has_e + mc->n_species;
    if (total_species_idx < 0 || total_species_idx >= tot) return AIM_ERR_RANGE;
    memset(info_out, 0, sizeof(*info_out));
    if (has_e && total_species_idx == 0) {
        snprintf(info_out->symbol, sizeof(info_out->symbol), "e");
        info_out->mass_me = 1.0;
        info_out->charge = -1.0;
        info_out->spin = 0.5;
        info_out->statistics = AIM_MC_FERMION;
        info_out->is_callback = mc->e_has_source ? 1 : 0;
        info_out->n_prims = mc->e_wfn ? mc->e_wfn->nao : 0;
        info_out->n_orb = mc->e_wfn ? mc->e_wfn->n_no : 0;
        info_out->n_particles = mc->e_n_electrons;
        info_out->tr_rdm1 = mc->e_has_source ? aim_mc_callback_trace(mc, mc->e_n_electrons) : mc->e_n_electrons;
        return AIM_OK;
    }
    const aim_mc_species *sp = &mc->species[total_species_idx - has_e];
    snprintf(info_out->symbol, sizeof(info_out->symbol), "%s", sp->symbol);
    info_out->mass_me = sp->mass_me;
    info_out->charge = sp->charge;
    info_out->spin = sp->spin;
    info_out->statistics = sp->statistics;
    info_out->is_callback = sp->is_callback;
    info_out->n_prims = sp->n_prims;
    info_out->n_orb = sp->n_orb;
    info_out->n_particles = sp->n_particles;
    info_out->tr_rdm1 = sp->tr_rdm1;
    info_out->has_ea_2rdm = sp->has_ea_2rdm;
    info_out->ea_n_e_orb = sp->ea_n_e_orb;
    info_out->ea_n_sp_orb = sp->ea_n_sp_orb;
    info_out->tr_ea_2rdm = sp->tr_ea_2rdm;
    return AIM_OK;
}

int32_t aim_mc_state_get_species_ea_2rdm(
    const aim_mc_state *mc, int32_t quantum_species_idx,
    aim_mc_species_info *species_info_out, size_t capacity,
    double *gamma_ea_out, size_t *n_values_out)
{
    if (!mc || quantum_species_idx < 0 || quantum_species_idx >= mc->n_species ||
        !species_info_out || !n_values_out || (!gamma_ea_out && capacity != 0u)) {
        return AIM_ERR_ARG;
    }
    const aim_mc_species *sp = &mc->species[quantum_species_idx];
    int32_t has_e = (mc->e_wfn || mc->e_has_source) ? 1 : 0;
    int32_t info_rc = aim_mc_state_get_species_info(
        mc, quantum_species_idx + has_e, species_info_out);
    if (info_rc != AIM_OK) return info_rc;
    if (!sp->has_ea_2rdm || !sp->gamma_ea) {
        *n_values_out = 0u;
        return AIM_ERR_UNSUPPORTED;
    }
    size_t pair_dim = 0, total = 0;
    if (sp->ea_n_e_orb <= 0 || sp->ea_n_sp_orb <= 0 ||
        !aim_mc_mul_size((size_t)sp->ea_n_e_orb, (size_t)sp->ea_n_sp_orb, &pair_dim) ||
        !aim_mc_mul_size(pair_dim, pair_dim, &total) || total > SIZE_MAX / sizeof(double)) {
        *n_values_out = 0u;
        return AIM_ERR_RANGE;
    }
    *n_values_out = total;
    if (!gamma_ea_out) return AIM_OK;
    if (capacity < total) return AIM_ERR_RANGE;
    memcpy(gamma_ea_out, sp->gamma_ea, total * sizeof(double));
    return AIM_OK;
}

/* Copy an attached species-species pair tensor. With gamma_ab_out == NULL and capacity == 0 the orbital counts and the extent are
 * queried. AIM_ERR_UNSUPPORTED when no tensor is attached for the pair; a short buffer returns AIM_ERR_RANGE with nothing copied. */
int32_t aim_mc_state_get_species_pair_2rdm(
    const aim_mc_state *mc, int32_t quantum_species_a, int32_t quantum_species_b,
    int32_t *n_a_orb_out, int32_t *n_b_orb_out, size_t capacity, double *gamma_ab_out, size_t *n_values_out)
{
    if (!mc || quantum_species_a < 0 || quantum_species_b < quantum_species_a || quantum_species_b >= mc->n_species ||
        !n_values_out || (!gamma_ab_out && capacity != 0u)) {
        return AIM_ERR_ARG;
    }
    for (int32_t k = 0; k < mc->n_ss; ++k) {
        const aim_mc_ss_sector *sec = &mc->ss[k];
        if (sec->a != quantum_species_a || sec->b != quantum_species_b) continue;
        size_t pair_dim = 0, total = 0;
        if (!aim_mc_mul_size((size_t)sec->n_a, (size_t)sec->n_b, &pair_dim) || !aim_mc_mul_size(pair_dim, pair_dim, &total) ||
            total > SIZE_MAX / sizeof(double)) {
            *n_values_out = 0u;
            return AIM_ERR_RANGE;
        }
        if (n_a_orb_out) *n_a_orb_out = sec->n_a;
        if (n_b_orb_out) *n_b_orb_out = sec->n_b;
        *n_values_out = total;
        if (!gamma_ab_out) return AIM_OK;
        if (capacity < total) return AIM_ERR_RANGE;
        memcpy(gamma_ab_out, sec->gamma, total * sizeof(double));
        return AIM_OK;
    }
    *n_values_out = 0u;
    return AIM_ERR_UNSUPPORTED;
}

typedef struct aim_mc_ea_shell {
    int32_t nfunc;
    int32_t *ao;
    int32_t has_electron_basis;
    int32_t has_species_basis;
} aim_mc_ea_shell;

/* Make a temporary AO view containing the electronic AO functions followed by
 * the species primitive functions. The integral handle copies the primitive
 * descriptors during construction, so the view owns only these two arrays. */
static int32_t aim_mc_ea_composite_basis(
    const aim_wfn *ew, const aim_mc_species *sp, aim_wfn *basis,
    int32_t **offsets_out, aim_prim_term **terms_out)
{
    if (!ew || !sp || !basis || !offsets_out || !terms_out || ew->nao <= 0 ||
        ew->n_atoms <= 0 || !ew->ao_term_off || !ew->terms || !ew->atomic_Z || !ew->atom_xyz ||
        sp->n_prims <= 0 || !sp->center_xyz || !sp->prim_lxyz || !sp->prim_exp) return AIM_ERR_UNSUPPORTED;

    size_t n_ao = (size_t)ew->nao + (size_t)sp->n_prims;
    if (n_ao > (size_t)AIM_MAX_SQUARE || n_ao > (size_t)INT32_MAX) return AIM_ERR_RANGE;
    int32_t n_e_terms = ew->ao_term_off[ew->nao];
    if (n_e_terms <= 0) return AIM_ERR_UNSUPPORTED;
    for (int32_t i = 0; i < ew->nao; ++i) {
        if (ew->ao_term_off[i] < 0 || ew->ao_term_off[i + 1] <= ew->ao_term_off[i] ||
            ew->ao_term_off[i + 1] > n_e_terms) return AIM_ERR_UNSUPPORTED;
    }
    size_t n_terms = (size_t)n_e_terms + (size_t)sp->n_prims;
    if (n_terms > (size_t)INT32_MAX || n_ao + 1u > SIZE_MAX / sizeof(int32_t) ||
        n_terms > SIZE_MAX / sizeof(aim_prim_term)) return AIM_ERR_RANGE;

    int32_t *offsets = (int32_t *)malloc((n_ao + 1u) * sizeof(*offsets));
    aim_prim_term *terms = (aim_prim_term *)malloc(n_terms * sizeof(*terms));
    if (!offsets || !terms) {
        free(offsets);
        free(terms);
        return AIM_ERR_NOMEM;
    }
    memcpy(offsets, ew->ao_term_off, (size_t)(ew->nao + 1) * sizeof(*offsets));
    memcpy(terms, ew->terms, (size_t)n_e_terms * sizeof(*terms));
    for (int32_t mu = 0; mu < sp->n_prims; ++mu) {
        size_t idx = (size_t)ew->nao + (size_t)mu;
        offsets[idx] = n_e_terms + mu;
        aim_prim_term *term = &terms[(size_t)n_e_terms + (size_t)mu];
        term->center[0] = sp->center_xyz[(size_t)3 * (size_t)mu + 0u];
        term->center[1] = sp->center_xyz[(size_t)3 * (size_t)mu + 1u];
        term->center[2] = sp->center_xyz[(size_t)3 * (size_t)mu + 2u];
        term->alpha = sp->prim_exp[mu];
        term->weight = 1.0;
        term->exp_xyz[0] = sp->prim_lxyz[(size_t)3 * (size_t)mu + 0u];
        term->exp_xyz[1] = sp->prim_lxyz[(size_t)3 * (size_t)mu + 1u];
        term->exp_xyz[2] = sp->prim_lxyz[(size_t)3 * (size_t)mu + 2u];
    }
    offsets[n_ao] = (int32_t)n_terms;

    memset(basis, 0, sizeof(*basis));
    basis->n_atoms = ew->n_atoms;
    basis->atomic_Z = ew->atomic_Z;
    basis->atom_xyz = ew->atom_xyz;
    basis->nao = (int32_t)n_ao;
    basis->ao_term_off = offsets;
    basis->terms = terms;
    *offsets_out = offsets;
    *terms_out = terms;
    return AIM_OK;
}

static int aim_mc_ea_tensor_extent(const size_t dims[4], size_t *extent_out)
{
    size_t n01 = 0, n23 = 0;
    return dims && extent_out && aim_mc_mul_size(dims[0], dims[1], &n01) &&
           aim_mc_mul_size(dims[2], dims[3], &n23) && aim_mc_mul_size(n01, n23, extent_out);
}

/* Contract the first species MO axis of canonical Gamma[i,a,j,b], while
 * writing [i,j,k,b] for only one requested species shell k. This avoids a
 * full Gamma-to-AO 4-tensor and lets the later electron transforms stay in a
 * single species shell-pair block. */
static int32_t aim_mc_ea_project_first_species_axis(
    const double *gamma_ea, double *output, int32_t n_e_orb, int32_t n_sp_orb,
    const aim_mc_ea_shell *shell, const aim_wfn *ew, const aim_mc_species *sp)
{
    if (!gamma_ea || !output || n_e_orb <= 0 || n_sp_orb <= 0 || !shell || !shell->ao || !ew || !sp) {
        return AIM_ERR_ARG;
    }
    size_t dims[4] = {(size_t)n_e_orb, (size_t)n_e_orb,
                      (size_t)shell->nfunc, (size_t)n_sp_orb};
    size_t extent = 0;
    if (!aim_mc_ea_tensor_extent(dims, &extent) || extent > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    for (int32_t i = 0; i < n_e_orb; ++i) {
        for (int32_t j = 0; j < n_e_orb; ++j) {
            for (int32_t k = 0; k < shell->nfunc; ++k) {
                int32_t ao = shell->ao[k];
                for (int32_t b = 0; b < n_sp_orb; ++b) {
                    double sum = 0.0, correction = 0.0;
                    for (int32_t a = 0; a < n_sp_orb; ++a) {
                        double c = 0.0;
                        if (ao >= ew->nao && ao < ew->nao + sp->n_prims) {
                            c = sp->mo_C[(size_t)a * (size_t)sp->n_prims + (size_t)(ao - ew->nao)];
                        }
                        size_t src = (((size_t)i * (size_t)n_sp_orb + (size_t)a) *
                                      (size_t)n_e_orb + (size_t)j) * (size_t)n_sp_orb + (size_t)b;
                        double term = c * gamma_ea[src];
                        if (!isfinite(term)) return AIM_ERR_RANGE;
                        double y = term - correction;
                        double next = sum + y;
                        correction = (next - sum) - y;
                        sum = next;
                    }
                    if (!isfinite(sum)) return AIM_ERR_RANGE;
                    size_t dst = (((size_t)i * (size_t)n_e_orb + (size_t)j) *
                                  (size_t)shell->nfunc + (size_t)k) * (size_t)n_sp_orb + (size_t)b;
                    output[dst] = sum;
                }
            }
        }
    }
    return AIM_OK;
}

/* Transform one remaining MO axis into one shell's local AO functions. The
 * input and output retain the axis order; indices from the other particle
 * basis have zero coefficients in this role, even when aim_ints groups both
 * species into the same integral shell. */
static int32_t aim_mc_ea_project_axis_to_shell(
    const double *input, double *output, const size_t dims[4], int32_t axis,
    int32_t n_shell_func, int32_t electron_axis, const int32_t *ao_indices,
    const aim_wfn *ew, const aim_mc_species *sp)
{
    if (!input || !output || !dims || axis < 0 || axis > 3 || n_shell_func <= 0 ||
        !ao_indices || !ew || !sp) return AIM_ERR_ARG;
    size_t outer = 1u, inner = 1u;
    for (int32_t k = 0; k < axis; ++k) {
        if (!aim_mc_mul_size(outer, dims[k], &outer)) return AIM_ERR_RANGE;
    }
    for (int32_t k = axis + 1; k < 4; ++k) {
        if (!aim_mc_mul_size(inner, dims[k], &inner)) return AIM_ERR_RANGE;
    }
    size_t count = 0;
    if (!aim_mc_mul_size(outer, (size_t)n_shell_func, &count) ||
        !aim_mc_mul_size(count, inner, &count) || count > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;

    size_t n_mo = dims[axis];
    for (size_t o = 0; o < outer; ++o) {
        for (int32_t f = 0; f < n_shell_func; ++f) {
            int32_t ao = ao_indices[f];
            for (size_t q = 0; q < inner; ++q) {
                double sum = 0.0, correction = 0.0;
                for (size_t m = 0; m < n_mo; ++m) {
                    double coeff = 0.0;
                    if (electron_axis) {
                        if (ao >= 0 && ao < ew->nao) {
                            coeff = ew->no_C[m * (size_t)ew->nao + (size_t)ao];
                        }
                    } else if (ao >= ew->nao && ao < ew->nao + sp->n_prims) {
                        coeff = sp->mo_C[m * (size_t)sp->n_prims + (size_t)(ao - ew->nao)];
                    }
                    double term = coeff * input[(o * n_mo + m) * inner + q];
                    if (!isfinite(term)) return AIM_ERR_RANGE;
                    double y = term - correction;
                    double next = sum + y;
                    correction = (next - sum) - y;
                    sum = next;
                }
                if (!isfinite(sum)) return AIM_ERR_RANGE;
                output[(o * (size_t)n_shell_func + (size_t)f) * inner + q] = sum;
            }
        }
    }
    return AIM_OK;
}

int32_t aim_mc_state_eval_species_ea_pair_density(
    const aim_mc_state *mc, int32_t quantum_species_idx,
    const double electron_xyz[3], const double species_xyz[3], double *pair_density_out)
{
    if (!mc || !pair_density_out || quantum_species_idx < 0 || quantum_species_idx >= mc->n_species ||
        !aim_mc_coords_ok(electron_xyz, 3) || !aim_mc_coords_ok(species_xyz, 3)) {
        return AIM_ERR_ARG;
    }
    const aim_mc_species *sp = &mc->species[quantum_species_idx];
    const aim_wfn *ew = mc->e_wfn;
    if (!sp->has_ea_2rdm || !sp->gamma_ea || !ew || ew->mo_C_im || aim_wfn_london_active(ew) || !ew->no_C || ew->nao <= 0 ||
        sp->is_callback || sp->n_prims <= 0 || !sp->mo_C || ew->n_no <= 0 || sp->n_orb <= 0 ||
        ew->n_no != sp->ea_n_e_orb || sp->n_orb != sp->ea_n_sp_orb) {
        return AIM_ERR_UNSUPPORTED;
    }

    const size_t limit = SIZE_MAX / sizeof(double);
    const size_t basis_n = (size_t)(ew->nao > sp->n_prims ? ew->nao : sp->n_prims);
    const size_t orbital_n = (size_t)ew->n_no + (size_t)sp->n_orb;
    size_t pair_n;
    if (!aim_mc_mul_size((size_t)ew->n_no, (size_t)sp->n_orb, &pair_n) || pair_n > INT32_MAX ||
        basis_n > limit || orbital_n > limit - basis_n || pair_n > (limit - basis_n - orbital_n) / 2u) {
        return AIM_ERR_RANGE;
    }
    double *basis = (double *)malloc((basis_n + orbital_n + 2u * pair_n) * sizeof(*basis));
    if (!basis) return AIM_ERR_NOMEM;
    double *orb_e = basis + basis_n;
    double *orb_s = orb_e + ew->n_no;
    double *pair = orb_s + sp->n_orb;
    double *product = pair + pair_n;

    int32_t rc = aim_eval_ao_jet(ew, electron_xyz, 0, basis);
    if (rc == AIM_OK) rc = aim_dgemv(0, ew->n_no, ew->nao, 1.0, ew->no_C, basis, 0.0, orb_e);
    if (rc == AIM_OK) {
        for (int32_t mu = 0; mu < sp->n_prims; ++mu) {
            const double *center = sp->center_xyz + 3u * (size_t)mu;
            const int32_t *l = sp->prim_lxyz + 3u * (size_t)mu;
            double value = 1.0;
            for (int coord = 0; coord < 3; ++coord) {
                double jet[3];
                aim_mc_monom_jet(l[coord], sp->prim_exp[mu], species_xyz[coord] - center[coord], 0, jet);
                value *= jet[0];
            }
            basis[mu] = value;
        }
        rc = aim_dgemv(0, sp->n_orb, sp->n_prims, 1.0, sp->mo_C, basis, 0.0, orb_s);
    }
    if (rc == AIM_OK) {
        for (int32_t i = 0; i < ew->n_no; ++i) {
            for (int32_t a = 0; a < sp->n_orb; ++a) {
                pair[(size_t)i * (size_t)sp->n_orb + (size_t)a] = orb_e[i] * orb_s[a];
            }
        }
        rc = aim_dgemv(0, (int32_t)pair_n, (int32_t)pair_n, 1.0, sp->gamma_ea, pair, 0.0, product);
    }
    double rho = NAN;
    if (rc == AIM_OK) rc = aim_ddot((int32_t)pair_n, pair, product, &rho);
    if (rc == AIM_OK) {
        if (!isfinite(rho)) rc = AIM_ERR_RANGE;
        else *pair_density_out = rho;
    }
    free(basis);
    return rc;
}

int32_t aim_mc_state_eval_species_ea_coulomb(
    const aim_mc_state *mc, int32_t quantum_species_idx, double *energy_out)
{
    if (!mc || !energy_out || quantum_species_idx < 0 || quantum_species_idx >= mc->n_species) {
        return AIM_ERR_ARG;
    }
    const aim_mc_species *sp = &mc->species[quantum_species_idx];
    const aim_wfn *ew = mc->e_wfn;
    if (!sp->has_ea_2rdm || !sp->gamma_ea || !ew || sp->is_callback || sp->n_orb <= 0 || !sp->mo_C ||
        ew->mo_C_im || aim_wfn_london_active(ew)) return AIM_ERR_UNSUPPORTED;
    int32_t rc = aim_mc_validate_ea_2rdm(mc, sp, sp->ea_n_e_orb, sp->ea_n_sp_orb, sp->gamma_ea);
    if (rc != AIM_OK) return rc;
    if (sp->charge == 0.0) {
        *energy_out = 0.0;
        return AIM_OK;
    }

    aim_wfn composite;
    int32_t *offsets = NULL;
    aim_prim_term *terms = NULL;
    rc = aim_mc_ea_composite_basis(ew, sp, &composite, &offsets, &terms);
    if (rc != AIM_OK) return rc;
    aim_ints *ints = aim_ints_create(&composite);
    free(offsets);
    free(terms);
    if (!ints) return AIM_ERR_NOMEM;

    int32_t n_shells = aim_ints_nshells(ints);
    if (n_shells <= 0 || (size_t)n_shells > SIZE_MAX / sizeof(aim_mc_ea_shell) ||
        (size_t)n_shells > SIZE_MAX / sizeof(int32_t)) {
        aim_ints_destroy(ints);
        return AIM_ERR_RANGE;
    }
    aim_mc_ea_shell *shells = (aim_mc_ea_shell *)calloc((size_t)n_shells, sizeof(*shells));
    int32_t *e_shell_ids = (int32_t *)malloc((size_t)n_shells * sizeof(*e_shell_ids));
    int32_t *s_shell_ids = (int32_t *)malloc((size_t)n_shells * sizeof(*s_shell_ids));
    if (!shells || !e_shell_ids || !s_shell_ids) {
        free(shells); free(e_shell_ids); free(s_shell_ids);
        aim_ints_destroy(ints);
        return AIM_ERR_NOMEM;
    }

    int32_t n_e_shells = 0, n_s_shells = 0, max_e_func = 0, max_s_func = 0;
    for (int32_t ish = 0; ish < n_shells && rc == AIM_OK; ++ish) {
        rc = aim_ints_shell(ints, ish, NULL, &shells[ish].nfunc, NULL, NULL);
        if (rc != AIM_OK) break;
        if (shells[ish].nfunc <= 0 || (size_t)shells[ish].nfunc > SIZE_MAX / sizeof(int32_t)) {
            rc = AIM_ERR_RANGE;
            break;
        }
        shells[ish].ao = (int32_t *)malloc((size_t)shells[ish].nfunc * sizeof(*shells[ish].ao));
        if (!shells[ish].ao) {
            rc = AIM_ERR_NOMEM;
            break;
        }
        rc = aim_ints_shell(ints, ish, NULL, NULL, NULL, shells[ish].ao);
        if (rc != AIM_OK) break;
        for (int32_t f = 0; f < shells[ish].nfunc; ++f) {
            int32_t ao = shells[ish].ao[f];
            if (ao < 0 || ao >= composite.nao) {
                rc = AIM_ERR_RANGE;
                break;
            }
            if (ao < ew->nao) shells[ish].has_electron_basis = 1;
            else shells[ish].has_species_basis = 1;
        }
        if (rc != AIM_OK) break;
        if (shells[ish].has_electron_basis) {
            e_shell_ids[n_e_shells++] = ish;
            if (shells[ish].nfunc > max_e_func) max_e_func = shells[ish].nfunc;
        }
        if (shells[ish].has_species_basis) {
            s_shell_ids[n_s_shells++] = ish;
            if (shells[ish].nfunc > max_s_func) max_s_func = shells[ish].nfunc;
        }
    }
    if (rc == AIM_OK && (n_e_shells == 0 || n_s_shells == 0)) rc = AIM_ERR_UNSUPPORTED;

    size_t max_count = 0;
    if (rc == AIM_OK) {
        size_t dims[4] = {(size_t)ew->n_no, (size_t)ew->n_no,
                          (size_t)max_s_func, (size_t)sp->n_orb};
        for (int32_t stage = 0; stage < 4; ++stage) {
            size_t extent = 0;
            if (!aim_mc_ea_tensor_extent(dims, &extent)) {
                rc = AIM_ERR_RANGE;
                break;
            }
            if (extent > max_count) max_count = extent;
            if (stage == 0) dims[3] = (size_t)max_s_func;
            else if (stage == 1) dims[0] = (size_t)max_e_func;
            else if (stage == 2) dims[1] = (size_t)max_e_func;
        }
        if (rc == AIM_OK && (!max_count || max_count > SIZE_MAX / sizeof(double))) rc = AIM_ERR_RANGE;
    }

    double *eri_block = NULL, *species_axis = NULL, *species_pair = NULL, *pair_block = NULL;
    if (rc == AIM_OK) {
        eri_block = (double *)malloc(max_count * sizeof(double));
        species_axis = (double *)malloc(max_count * sizeof(double));
        species_pair = (double *)malloc(max_count * sizeof(double));
        pair_block = (double *)malloc(max_count * sizeof(double));
        if (!eri_block || !species_axis || !species_pair || !pair_block) rc = AIM_ERR_NOMEM;
    }

    double sum = 0.0, correction = 0.0;
    for (int32_t ic = 0; ic < n_s_shells && rc == AIM_OK; ++ic) {
        const aim_mc_ea_shell *c = &shells[s_shell_ids[ic]];
        rc = aim_mc_ea_project_first_species_axis(
            sp->gamma_ea, species_axis, ew->n_no, sp->n_orb, c, ew, sp);
        if (rc != AIM_OK) break;
        for (int32_t id = 0; id < n_s_shells && rc == AIM_OK; ++id) {
            const aim_mc_ea_shell *d = &shells[s_shell_ids[id]];
            size_t dims[4] = {(size_t)ew->n_no, (size_t)ew->n_no,
                              (size_t)c->nfunc, (size_t)sp->n_orb};
            rc = aim_mc_ea_project_axis_to_shell(
                species_axis, species_pair, dims, 3, d->nfunc, 0, d->ao, ew, sp);
            if (rc != AIM_OK) break;
            dims[3] = (size_t)d->nfunc;

            for (int32_t ia = 0; ia < n_e_shells && rc == AIM_OK; ++ia) {
                const aim_mc_ea_shell *a = &shells[e_shell_ids[ia]];
                for (int32_t ib = 0; ib < n_e_shells && rc == AIM_OK; ++ib) {
                    const aim_mc_ea_shell *b = &shells[e_shell_ids[ib]];
                    size_t quartet_dims[4] = {(size_t)a->nfunc, (size_t)b->nfunc,
                                              (size_t)c->nfunc, (size_t)d->nfunc};
                    size_t extent = 0;
                    if (!aim_mc_ea_tensor_extent(quartet_dims, &extent) || extent > max_count) {
                        rc = AIM_ERR_RANGE;
                        break;
                    }

                    size_t e_a_dims[4] = {(size_t)ew->n_no, dims[1], dims[2], dims[3]};
                    /* Keep the species projections for the enclosing shell loops.
                     * The integral buffer is scratch until the RDM block is ready. */
                    rc = aim_mc_ea_project_axis_to_shell(
                        species_pair, eri_block, e_a_dims, 0, a->nfunc, 1, a->ao, ew, sp);
                    if (rc != AIM_OK) break;
                    e_a_dims[0] = (size_t)a->nfunc;
                    rc = aim_mc_ea_project_axis_to_shell(
                        eri_block, pair_block, e_a_dims, 1, b->nfunc, 1, b->ao, ew, sp);
                    if (rc != AIM_OK) break;

                    rc = aim_ints_eri_shells(ints, e_shell_ids[ia], e_shell_ids[ib],
                                             s_shell_ids[ic], s_shell_ids[id], eri_block);
                    if (rc != AIM_OK) break;
                    for (size_t k = 0; k < extent; ++k) {
                        double term = pair_block[k] * eri_block[k];
                        if (!isfinite(term)) {
                            rc = AIM_ERR_RANGE;
                            break;
                        }
                        double y = term - correction;
                        double next_sum = sum + y;
                        correction = (next_sum - sum) - y;
                        sum = next_sum;
                    }
                }
            }
        }
    }

    if (rc == AIM_OK) {
        double energy = -sp->charge * sum;
        if (!isfinite(energy)) rc = AIM_ERR_RANGE;
        else *energy_out = energy;
    }
    free(eri_block);
    free(species_axis);
    free(species_pair);
    free(pair_block);
    for (int32_t ish = 0; ish < n_shells; ++ish) free(shells[ish].ao);
    free(shells);
    free(e_shell_ids);
    free(s_shell_ids);
    aim_ints_destroy(ints);
    return rc;
}

int32_t aim_mc_state_as_density_source(const aim_mc_state *mc, aim_density_source *source_out)
{
    if (!mc || !source_out || aim_mc_total_species_count(mc) <= 0 ||
        mc->n_centers <= 0 || !mc->center_xyz || (uint64_t)mc->scratch_doubles > (uint64_t)INT64_MAX) {
        return AIM_ERR_ARG;
    }
    memset(source_out, 0, sizeof(*source_out));
    source_out->eval = aim_mc_density_source_cb;
    source_out->user = (void *)mc;
    source_out->n_scratch = (aim_int)mc->scratch_doubles;
    source_out->n_centers = mc->n_centers;
    source_out->center_xyz = mc->center_xyz;
    return AIM_OK;
}

int32_t aim_mc_state_as_kinetic_source(
    const aim_mc_state *mc, aim_kinetic_eval_fn *eval_out, aim_int *n_scratch_out)
{
    if (!mc || !eval_out || !n_scratch_out || aim_mc_total_species_count(mc) <= 0 ||
        (uint64_t)mc->scratch_doubles > (uint64_t)INT64_MAX) {
        return AIM_ERR_ARG;
    }
    *eval_out = aim_mc_kinetic_eval_cb;
    *n_scratch_out = (aim_int)mc->scratch_doubles;
    return AIM_OK;
}

int32_t aim_mc_state_eval_point(
    const aim_mc_state *mc, const double xyz[3],
    double *gamma_mc_out, double grad_out[3], double hess_out[9],
    double *rho_species_out, double *G_species_out, double *K_species_out)
{
    if (!mc || !xyz || aim_mc_total_species_count(mc) <= 0) return AIM_ERR_ARG;
    size_t scr_n = mc->scratch_doubles > 0 ? mc->scratch_doubles : 16u;
    double *scratch = (double *)malloc(scr_n * sizeof(double));
    if (!scratch) return AIM_ERR_NOMEM;
    int32_t order = hess_out ? 2 : (grad_out ? 1 : 0);
    double g_tot = 0.0, k_tot = 0.0;
    int32_t rc = aim_mc_eval_all_internal(
        mc, xyz, order, scratch, gamma_mc_out, grad_out, hess_out,
        (G_species_out || K_species_out) ? &g_tot : NULL,
        (G_species_out || K_species_out) ? &k_tot : NULL,
        rho_species_out, G_species_out, K_species_out);
    free(scratch);
    return rc;
}

/* ---- Deterministic leaf quadrature collector for species breakdown over Gamma_MC BK basins ---- */
typedef struct aim_mc_sample_bucket {
    double  *xyz;
    double  *wts;
    int32_t *basin;
    size_t   len;
    size_t   cap;
} aim_mc_sample_bucket;

typedef struct aim_mc_collector {
    int32_t                 n_threads;
    int32_t                 n_basins;
    aim_mc_sample_bucket *buckets;
} aim_mc_collector;

static int32_t aim_mc_sample_sink(
    int32_t basin_idx, int32_t atom_idx, int32_t tid, aim_int n_pts,
    const double *xyz_pts, const double *weights, void *user)
{
    (void)atom_idx;
    aim_mc_collector *col = (aim_mc_collector *)user;
    if (!col || tid < 0 || tid >= col->n_threads || n_pts < 0 || basin_idx < 0) return AIM_ERR_ARG;
    if (n_pts == 0) return AIM_OK;
    if (!xyz_pts || !weights) return AIM_ERR_ARG;
    aim_mc_sample_bucket *bk = &col->buckets[tid];
    const size_t limit = SIZE_MAX / (3u * sizeof(double));
    if ((uint64_t)n_pts > limit - bk->len) return AIM_ERR_RANGE;
    size_t add = (size_t)n_pts;
    if (bk->len + add > bk->cap) {
        size_t ncap = bk->cap ? bk->cap : 1024u;
        while (ncap < bk->len + add) {
            if (ncap > limit / 2u) { ncap = bk->len + add; break; }
            ncap *= 2u;
        }
        double *nxyz = (double *)realloc(bk->xyz, ncap * 3u * sizeof(double));
        if (!nxyz) return AIM_ERR_NOMEM;
        bk->xyz = nxyz;
        double *nwts = (double *)realloc(bk->wts, ncap * sizeof(double));
        if (!nwts) return AIM_ERR_NOMEM;
        bk->wts = nwts;
        int32_t *nbas = (int32_t *)realloc(bk->basin, ncap * sizeof(int32_t));
        if (!nbas) return AIM_ERR_NOMEM;
        bk->basin = nbas;
        bk->cap = ncap;
    }
    memcpy(bk->xyz + bk->len * 3u, xyz_pts, add * 3u * sizeof(double));
    memcpy(bk->wts + bk->len, weights, add * sizeof(double));
    for (size_t i = 0; i < add; ++i) bk->basin[bk->len + i] = basin_idx;
    bk->len += add;
    return AIM_OK;
}

typedef struct aim_mc_int_job {
    const aim_mc_state *mc;
    int32_t               n_basins;
    int32_t               n_species;
    aim_int             n_pts;
    const double         *xyz;
    const double         *wts;
    const int32_t        *basin_ids;
    int32_t               n_threads;
    /* Per-thread [n_threads * n_basins * n_species * 3] accumulators {N_s, G_s, K_s}, plus [n_threads * n_basins] volume */
    double               *thread_acc;
    double               *thread_vol;
    int32_t              *thread_err;
    /* AIM_MC_DIAG_SMALL_COMPONENT_FLUX: the four-component electrons, their scratch size, and the per-thread
     * [n_threads * n_basins * 3] accumulators {int rho_S, int m_e^-1 Laplacian rho_S, int Laplacian Gamma} */
    const aim_wfx_4c_density *small_density;
    size_t                small_scratch;
    double               *thread_diag;
    /* the quantum species that are Dirac particles (their small-component densities enter the flux with the weight 1/m_s) */
    const aim_wfx_4c_density *small_species[AIM_MC_MAX_SPECIES];
} aim_mc_int_job;

static void aim_mc_integrate_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    aim_mc_int_job *jb = (aim_mc_int_job *)arg;
    const int32_t utid = (tid >= 0 && tid < jb->n_threads) ? tid : 0;
    const size_t scr_n = jb->mc->scratch_doubles > 0 ? jb->mc->scratch_doubles : 16u;
    double *scratch = (double *)malloc(scr_n * sizeof(double));
    if (!scratch) {
        jb->thread_err[utid] = AIM_ERR_NOMEM;
        return;
    }
    double rho_sp[AIM_MC_MAX_SPECIES], g_sp[AIM_MC_MAX_SPECIES], k_sp[AIM_MC_MAX_SPECIES];
    const size_t bs_stride = (size_t)jb->n_species * 3u;
    double *my_acc = jb->thread_acc + (size_t)utid * (size_t)jb->n_basins * bs_stride;
    double *my_vol = jb->thread_vol + (size_t)utid * (size_t)jb->n_basins;
    /* the small-component density has its own scratch: it never shares the buffer of the species evaluation */
    double *small_scratch = jb->small_density ? (double *)malloc(jb->small_scratch * sizeof(double)) : NULL;
    double *my_diag = jb->thread_diag ? jb->thread_diag + (size_t)utid * (size_t)jb->n_basins * 3u : NULL;
    if (jb->small_density && (!small_scratch || !my_diag)) {
        free(small_scratch);
        free(scratch);
        jb->thread_err[utid] = AIM_ERR_NOMEM;
        return;
    }

    for (aim_int idx = begin; idx < end; ++idx) {
        int32_t b = jb->basin_ids[idx];
        if (b < 0 || b >= jb->n_basins) continue;
        double w = jb->wts[idx];
        if (!isfinite(w) || w == 0.0) continue;
        double g_mc = 0.0, g_tot = 0.0, k_tot = 0.0, hess_mc[9];
        int32_t rc = aim_mc_eval_all_internal(
            jb->mc, jb->xyz + 3 * idx, 2, scratch,
            &g_mc, NULL, jb->small_density ? hess_mc : NULL, &g_tot, &k_tot, rho_sp, g_sp, k_sp);
        if (rc != AIM_OK) {
            jb->thread_err[utid] = rc;
            free(scratch);
            free(small_scratch);
            return;
        }
        if (jb->small_density) {
            double rho_small = 0.0, grad_small[3], hess_small[9];
            rc = aim_wfx_4c_density_eval_small(jb->small_density, jb->xyz + 3 * idx, 2, small_scratch,
                                               &rho_small, grad_small, hess_small);
            if (rc != AIM_OK) {
                jb->thread_err[utid] = rc;
                free(scratch);
                free(small_scratch);
                return;
            }
            /* the electron weight m_e / m_e = 1; a quantum species that is a Dirac particle adds its own small-component density with the
             * weight m_e / m_s (a nonrelativistic species has none) */
            double *drow = my_diag + (size_t)b * 3u;
            drow[0] += w * rho_small;
            drow[1] += w * (hess_small[0] + hess_small[4] + hess_small[8]);
            drow[2] += w * (hess_mc[0] + hess_mc[4] + hess_mc[8]);
            for (int32_t k = 0; k < jb->mc->n_species; ++k) {
                const aim_wfx_4c_density *dk = jb->small_species[k];
                if (!dk) continue;
                double rho_k = 0.0, grad_k[3], hess_k[9];
                rc = aim_wfx_4c_density_eval_small(dk, jb->xyz + 3 * idx, 2, small_scratch, &rho_k, grad_k, hess_k);
                if (rc != AIM_OK) {
                    jb->thread_err[utid] = rc;
                    free(scratch);
                    free(small_scratch);
                    return;
                }
                drow[0] += w * rho_k;
                drow[1] += w * (hess_k[0] + hess_k[4] + hess_k[8]) / jb->mc->species[k].mass_me;
            }
        }
        my_vol[b] += w;
        double *row = my_acc + (size_t)b * bs_stride;
        for (int32_t s = 0; s < jb->n_species; ++s) {
            row[3 * s + 0] += w * rho_sp[s];
            row[3 * s + 1] += w * g_sp[s];
            row[3 * s + 2] += w * k_sp[s];
        }
    }
    free(scratch);
    free(small_scratch);
}

int32_t aim_mc_integrate_basins(
    aim_ctx *ctx, const aim_mc_state *mc,
    const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options,
    int32_t max_basins, aim_mc_basin_result *basins_out, aim_mc_report *report_out)
{
    if (!mc || !basins_out || max_basins < 1 || aim_mc_total_species_count(mc) <= 0 ||
        mc->n_centers <= 0) {
        return AIM_ERR_ARG;
    }

    aim_mc_state_info sinfo;
    int32_t status = aim_mc_state_get_info(mc, &sinfo);
    if (status != AIM_OK) return status;
    const int32_t tot_sp = sinfo.total_species;
    /* a diagnostic that cannot be computed is refused before the quadrature, never reported as zero */
    const int want_small = (mc->diagnostics & AIM_MC_DIAG_SMALL_COMPONENT_FLUX) != 0;
    if (want_small && !(mc->e_4c && mc->e_4c->n_prim_s > 0 && mc->e_src.n_scratch > 0)) return AIM_ERR_UNSUPPORTED;

    aim_ctx *own_ctx = NULL;
    aim_ctx *use_ctx = ctx;
    if (!use_ctx) {
        own_ctx = aim_ctx_create(AIM_EXEC_OPENMP, 0);
        if (!own_ctx) return AIM_ERR_NOMEM;
        use_ctx = own_ctx;
    }

    aim_kinetic_eval_fn saved_kin = use_ctx->kinetic_eval;
    void *saved_kin_user = use_ctx->kinetic_user;
    aim_int saved_kin_scr = use_ctx->kinetic_n_scratch;

    aim_density_source mc_src;
    aim_kinetic_eval_fn keval = NULL;
    aim_int kscr = 0;
    status = aim_mc_state_as_density_source(mc, &mc_src);
    if (status == AIM_OK) status = aim_mc_state_as_kinetic_source(mc, &keval, &kscr);
    if (status != AIM_OK) {
        if (own_ctx) aim_ctx_destroy(own_ctx);
        return status;
    }
    use_ctx->kinetic_eval = keval;
    use_ctx->kinetic_user = (void *)mc;
    use_ctx->kinetic_n_scratch = kscr;

    aim_basin_flow_result *bk_res = (aim_basin_flow_result *)calloc((size_t)max_basins, sizeof(*bk_res));
    aim_density_basins_report bk_rep;
    memset(&bk_rep, 0, sizeof(bk_rep));
    int32_t n_threads = aim_ctx_num_threads(use_ctx);
    if (n_threads < 1) n_threads = 1;

    aim_mc_collector col;
    memset(&col, 0, sizeof(col));
    col.n_threads = n_threads;
    col.n_basins = max_basins;
    col.buckets = (aim_mc_sample_bucket *)calloc((size_t)n_threads, sizeof(aim_mc_sample_bucket));
    if (!bk_res || !col.buckets) {
        free(bk_res);
        free(col.buckets);
        use_ctx->kinetic_eval = saved_kin;
        use_ctx->kinetic_user = saved_kin_user;
        use_ctx->kinetic_n_scratch = saved_kin_scr;
        if (own_ctx) aim_ctx_destroy(own_ctx);
        return AIM_ERR_NOMEM;
    }

    int32_t bk_rc = aim_integrate_density_basins_flow_sampled(
        use_ctx, &mc_src, cp_options, flow_options, max_basins, bk_res, &bk_rep,
        aim_mc_sample_sink, &col);

    use_ctx->kinetic_eval = saved_kin;
    use_ctx->kinetic_user = saved_kin_user;
    use_ctx->kinetic_n_scratch = saved_kin_scr;

    if (bk_rc != AIM_OK && bk_rc != AIM_ERR_CONVERGE) {
        for (int32_t t = 0; t < n_threads; ++t) {
            free(col.buckets[t].xyz); free(col.buckets[t].wts); free(col.buckets[t].basin);
        }
        free(col.buckets); free(bk_res);
        if (own_ctx) aim_ctx_destroy(own_ctx);
        return bk_rc;
    }

    const int32_t nb = bk_rep.n_basins;
    const size_t acc_stride = (size_t)tot_sp * 3u;
    size_t thread_rows = 0;
    size_t n_points = 0;
    const size_t max_points = SIZE_MAX / (3u * sizeof(double));
    for (int32_t t = 0; t < n_threads; ++t) {
        if (col.buckets[t].len > max_points - n_points) {
            status = AIM_ERR_RANGE;
            break;
        }
        n_points += col.buckets[t].len;
    }
    if (status != AIM_OK || nb <= 0 || nb > max_basins ||
        !aim_mc_mul_size((size_t)n_threads, (size_t)nb, &thread_rows) ||
        thread_rows > SIZE_MAX / sizeof(double) / acc_stride ||
        (size_t)nb > SIZE_MAX / sizeof(*basins_out)) {
        for (int32_t t = 0; t < n_threads; ++t) {
            free(col.buckets[t].xyz); free(col.buckets[t].wts); free(col.buckets[t].basin);
        }
        free(col.buckets); free(bk_res);
        if (own_ctx) aim_ctx_destroy(own_ctx);
        return AIM_ERR_RANGE;
    }

    const aim_int total_pts = (aim_int)n_points;

    double *flat_xyz = total_pts > 0 ? (double *)malloc((size_t)total_pts * 3u * sizeof(double)) : NULL;
    double *flat_wts = total_pts > 0 ? (double *)malloc((size_t)total_pts * sizeof(double)) : NULL;
    int32_t *flat_bas = total_pts > 0 ? (int32_t *)malloc((size_t)total_pts * sizeof(int32_t)) : NULL;
    double *thread_acc = (double *)calloc(thread_rows * acc_stride, sizeof(double));
    double *thread_vol = (double *)calloc(thread_rows, sizeof(double));
    int32_t *thread_err = (int32_t *)calloc((size_t)n_threads, sizeof(int32_t));
    double *thread_diag = want_small ? (double *)calloc(thread_rows * 3u, sizeof(double)) : NULL;
    if ((total_pts > 0 && (!flat_xyz || !flat_wts || !flat_bas)) || !thread_acc || !thread_vol || !thread_err ||
        (want_small && !thread_diag)) {
        free(flat_xyz); free(flat_wts); free(flat_bas); free(thread_acc); free(thread_vol); free(thread_err);
        free(thread_diag);
        for (int32_t t = 0; t < n_threads; ++t) {
            free(col.buckets[t].xyz); free(col.buckets[t].wts); free(col.buckets[t].basin);
        }
        free(col.buckets); free(bk_res);
        if (own_ctx) aim_ctx_destroy(own_ctx);
        return AIM_ERR_NOMEM;
    }

    size_t pos = 0;
    for (int32_t t = 0; t < n_threads; ++t) {
        size_t bl = col.buckets[t].len;
        if (bl > 0) {
            memcpy(flat_xyz + pos * 3u, col.buckets[t].xyz, bl * 3u * sizeof(double));
            memcpy(flat_wts + pos, col.buckets[t].wts, bl * sizeof(double));
            memcpy(flat_bas + pos, col.buckets[t].basin, bl * sizeof(int32_t));
            pos += bl;
        }
        free(col.buckets[t].xyz); free(col.buckets[t].wts); free(col.buckets[t].basin);
    }
    free(col.buckets);

    if (total_pts > 0) {
        aim_mc_int_job jb;
        memset(&jb, 0, sizeof(jb));
        jb.mc = mc; jb.n_basins = nb; jb.n_species = tot_sp; jb.n_pts = total_pts; jb.xyz = flat_xyz; jb.wts = flat_wts;
        jb.basin_ids = flat_bas; jb.n_threads = n_threads; jb.thread_acc = thread_acc; jb.thread_vol = thread_vol;
        jb.thread_err = thread_err; jb.small_density = want_small ? mc->e_4c : NULL; jb.small_scratch = (size_t)mc->e_src.n_scratch;
        jb.thread_diag = thread_diag;
        if (want_small) {
            for (int32_t k = 0; k < mc->n_species; ++k) {
                const aim_mc_species *spk = &mc->species[k];
                if (!spk->has_dirac || !spk->dirac_d4 || spk->dirac_d4->n_prim_s <= 0) continue;
                jb.small_species[k] = spk->dirac_d4;
                if ((size_t)spk->dirac_kin_n_scratch > jb.small_scratch) jb.small_scratch = (size_t)spk->dirac_kin_n_scratch;
            }
        }
        aim_parallel_for(use_ctx, total_pts, aim_mc_integrate_worker, &jb);
    }
    free(flat_xyz); free(flat_wts); free(flat_bas);

    int32_t work_rc = AIM_OK;
    for (int32_t t = 0; t < n_threads; ++t) {
        if (thread_err[t] != AIM_OK) { work_rc = thread_err[t]; break; }
    }
    free(thread_err);
    if (work_rc != AIM_OK) {
        free(thread_acc); free(thread_vol); free(thread_diag); free(bk_res);
        if (own_ctx) aim_ctx_destroy(own_ctx);
        return work_rc;
    }

    aim_mc_species_info sp_infos[AIM_MC_MAX_SPECIES];
    for (int32_t s = 0; s < tot_sp; ++s) {
        aim_mc_state_get_species_info(mc, s, &sp_infos[s]);
    }

    memset(basins_out, 0, (size_t)nb * sizeof(*basins_out));
    double sum_G_N = 0.0, sum_L_tot = 0.0, sum_small_N = 0.0, sum_small_flux = 0.0, sum_total_flux = 0.0;
    double sum_sp_N[AIM_MC_MAX_SPECIES] = {0.0};
    double sum_sp_L[AIM_MC_MAX_SPECIES] = {0.0};
    const size_t bs_stride = (size_t)tot_sp * 3u;

    for (int32_t b = 0; b < nb; ++b) {
        aim_mc_basin_result *out = &basins_out[b];
        out->attractor_index = bk_res[b].attractor_index;
        out->atom_index = bk_res[b].atom_index;
        out->converged = bk_res[b].converged;
        out->selector_tier = sinfo.selector_tier;
        memcpy(out->attractor_xyz, bk_res[b].attractor_xyz, 3u * sizeof(double));
        out->Gamma_N = bk_res[b].N;
        double vol = 0.0;
        for (int32_t t = 0; t < n_threads; ++t) vol += thread_vol[(size_t)t * (size_t)nb + (size_t)b];
        out->volume = vol;
        out->G_mc = bk_res[b].G;
        out->K_mc = bk_res[b].K;
        out->L_mc = bk_res[b].L;
        out->n_species = tot_sp;

        double gamma_from_sp = 0.0;
        for (int32_t s = 0; s < tot_sp; ++s) {
            double ns = 0.0, gs = 0.0, ks = 0.0;
            for (int32_t t = 0; t < n_threads; ++t) {
                const double *row = thread_acc + (size_t)t * (size_t)nb * bs_stride + (size_t)b * bs_stride;
                ns += row[3 * s + 0];
                gs += row[3 * s + 1];
                ks += row[3 * s + 2];
            }
            aim_mc_species_basin *sb = &out->species[s];
            memcpy(sb->symbol, sp_infos[s].symbol, sizeof(sb->symbol));
            sb->symbol[sizeof(sb->symbol) - 1] = '\0';
            sb->mass_weight = 1.0 / sp_infos[s].mass_me;
            sb->N_s = ns;
            sb->Gamma_N_s = sb->mass_weight * ns;
            sb->G_s = gs;
            sb->K_s = ks;
            sb->L_s = ks - gs;
            gamma_from_sp += sb->Gamma_N_s;
            sum_sp_N[s] += ns;
            sum_sp_L[s] += sb->L_s;
        }
        out->component_sum_N_diff = gamma_from_sp - out->Gamma_N;
        out->small_component_N = NAN;
        out->small_component_boundary_flux = NAN;
        out->total_field_boundary_flux = NAN;
        if (want_small) {
            double d[3] = {0.0, 0.0, 0.0};
            for (int32_t t = 0; t < n_threads; ++t) {
                const double *row = thread_diag + ((size_t)t * (size_t)nb + (size_t)b) * 3u;
                for (int k = 0; k < 3; ++k) d[k] += row[k];
            }
            out->small_component_N = d[0];
            out->small_component_boundary_flux = d[1];
            out->total_field_boundary_flux = d[2];
            sum_small_N += d[0];
            sum_small_flux += d[1];
            sum_total_flux += d[2];
        }
        sum_G_N += out->Gamma_N;
        sum_L_tot += out->L_mc;
    }

    if (report_out) {
        memset(report_out, 0, sizeof(*report_out));
        report_out->selector_tier = sinfo.selector_tier;
        report_out->electron_field = sinfo.electron_field;
        snprintf(report_out->field_label, sizeof(report_out->field_label), "%s", sinfo.field_label);
        report_out->n_basins = nb;
        report_out->n_unconverged_basins = bk_rep.n_unconverged_basins;
        report_out->n_species = tot_sp;
        report_out->n_sample_points = (int32_t)(total_pts > INT32_MAX ? INT32_MAX : total_pts);
        report_out->sum_Gamma_N = sum_G_N;
        report_out->ref_Gamma_N = sinfo.tr_gamma_mc;
        report_out->closure_residual_Gamma_N = sum_G_N - sinfo.tr_gamma_mc;
        report_out->sum_L_mc = sum_L_tot;
        report_out->diagnostics = want_small ? AIM_MC_DIAG_SMALL_COMPONENT_FLUX : 0u;
        report_out->sum_small_component_N = want_small ? sum_small_N : NAN;
        report_out->sum_small_component_boundary_flux = want_small ? sum_small_flux : NAN;
        report_out->sum_total_field_boundary_flux = want_small ? sum_total_flux : NAN;
        for (int32_t s = 0; s < tot_sp; ++s) {
            report_out->sum_N_species[s] = sum_sp_N[s];
            report_out->ref_N_species[s] = sp_infos[s].tr_rdm1;
            report_out->sum_L_species[s] = sum_sp_L[s];
        }
        report_out->bk_report = bk_rep;
    }

    free(thread_acc);
    free(thread_vol);
    free(thread_diag);
    free(bk_res);
    if (own_ctx) aim_ctx_destroy(own_ctx);
    return bk_rc;
}
