/*
 * aim_atomic_ci.c — Native field-free Coulomb CI for spherical Gaussian atoms
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"

enum { AIM_ACI_N = AIM_ATOMIC_CI_MAX_SPATIAL, AIM_ACI_NS = 2 * AIM_ACI_N };
#define AIM_ACI_BIT(p) (UINT64_C(1) << (p))
#define AIM_ACI_BASIS "aim.atomic.ci.complex_ls.v1"
#define AIM_ACI_AO "aim.atomic.ci.spherical_spin_ao.v1"

static const char *const aim_aci_rdm_species[2] = {"electron", "electron"};
static const char *const aim_aci_rdm_basis[2] = {AIM_ACI_BASIS, AIM_ACI_BASIS};
static const char *const aim_aci_rdm_spin[2] = {NULL, NULL};

typedef struct aim_aci_root {
    const aim_atomic_block *block;
    int32_t root;
    double energy;
} aim_aci_root;

struct aim_atomic_ci_data {
    int32_t n, ne, nd;
    uint64_t rdm_dimensions[2];
    aim_wfn *basis;
    int32_t gas_norb[AIM_ACI_N], cum_min[AIM_ACI_N], cum_max[AIM_ACI_N];
    uint64_t mask[AIM_ATOMIC_CI_MAX_DETERMINANTS];
    aim_atomic_resolution resolution;
    aim_aci_root *root;
    aim_atomic_spectrum_state *state;
    double *map, *dipole;
};

void aim_atomic_ci_result_free(aim_atomic_ci_result *result)
{
    if (!result) return;
    aim_atomic_ci_data *d = result->data;
    if (d) {
        aim_wfn_destroy(d->basis);
        aim_atomic_resolution_free(&d->resolution);
        free(d->root);
        free(d->state);
        free(d->map);
        free(d->dipole);
        free(d);
    }
    memset(result, 0, sizeof(*result));
}

static int32_t aim_aci_basis(const aim_atomic_ci_config *cfg, aim_wfn **out)
{
    if (cfg->atomic_number < 1 || cfg->n_electrons < 1 || cfg->n_electrons > AIM_ACI_NS)
        return AIM_ERR_ARG;
    if (cfg->basis_name) {
        if (cfg->n_shells || cfg->n_primitives || cfg->shell_l || cfg->shell_nprim ||
            cfg->prim_exponents || cfg->prim_coeffs) return AIM_ERR_ARG;
        return aim_fci_atomic_basis(cfg->atomic_number, cfg->basis_name, out);
    }
    if (cfg->n_shells > AIM_ACI_N) return AIM_ERR_RANGE;
    if (cfg->n_shells < 1 || cfg->n_primitives < 1 || !cfg->shell_l || !cfg->shell_nprim ||
        !cfg->prim_exponents || !cfg->prim_coeffs) return AIM_ERR_ARG;
    int32_t n = 0, np = 0;
    for (int32_t s = 0; s < cfg->n_shells; ++s) {
        if (cfg->shell_l[s] < 0 || cfg->shell_l[s] > AIM_MAX_ANGULAR_MOMENTUM ||
            cfg->shell_nprim[s] < 1 || cfg->shell_nprim[s] > cfg->n_primitives - np)
            return AIM_ERR_ARG;
        np += cfg->shell_nprim[s];
        n += 2 * cfg->shell_l[s] + 1;
    }
    if (np != cfg->n_primitives) return AIM_ERR_ARG;
    if (n > AIM_ACI_N) return AIM_ERR_RANGE;
    for (int32_t i = 0; i < np; ++i)
        if (!isfinite(cfg->prim_exponents[i]) || cfg->prim_exponents[i] <= 0.0 ||
            !isfinite(cfg->prim_coeffs[i])) return AIM_ERR_ARG;
    /* Only the basis and point charge of this integral-engine handle are
     * used. No starting orbitals or density enter the Hamiltonian. */
    const int32_t atom[AIM_ACI_N] = {0};
    const double z = cfg->atomic_number, origin[3] = {0}, occ = 1.0, seed[AIM_ACI_N] = {1.0};
    *out = aim_wfn_create_gto(1, &z, origin, cfg->n_shells, atom, cfg->shell_l,
                              cfg->shell_nprim, cfg->prim_exponents, cfg->prim_coeffs,
                              0, 1, 1, &occ, seed);
    return *out ? AIM_OK : AIM_ERR_RANGE;
}

/* Prefix counts saturate above the solve limit. Unranking at most nd
 * surviving masks in increasing integer order also handles a tiny GAS
 * embedded in a combinatorially large parent FCI space. */
static int32_t aim_aci_determinants(const aim_atomic_ci_config *cfg, const aim_wfn *w,
                                    aim_atomic_ci_result *result)
{
    aim_atomic_ci_data *d = result->data;
    const int n = 2 * w->nao, ne = cfg->n_electrons;
    if (ne > n || cfg->n_gas < 0 || cfg->n_gas > w->n_basis_shells ||
        (cfg->n_gas && (!cfg->gas_norb || !cfg->cum_min || !cfg->cum_max))) return AIM_ERR_ARG;
    int lo[AIM_ACI_NS + 1] = {0}, hi[AIM_ACI_NS + 1];
    for (int i = 0; i <= n; ++i) hi[i] = i;
    int end = 0, shell = 0, count = 0;
    for (int g = 0; g < cfg->n_gas; ++g) {
        if (cfg->gas_norb[g] < 1 || cfg->gas_norb[g] > w->nao - end) return AIM_ERR_ARG;
        end += cfg->gas_norb[g];
        while (count < end && shell < w->n_basis_shells)
            count += 2 * w->basis_shell_l[shell++] + 1;
        if (count != end || cfg->cum_min[g] < 0 || cfg->cum_max[g] < cfg->cum_min[g] ||
            cfg->cum_max[g] > 2 * end) return AIM_ERR_ARG;
        lo[2 * end] = cfg->cum_min[g];
        hi[2 * end] = cfg->cum_max[g];
        d->gas_norb[g] = cfg->gas_norb[g];
        d->cum_min[g] = cfg->cum_min[g];
        d->cum_max[g] = cfg->cum_max[g];
    }
    if (cfg->n_gas && end != w->nao) return AIM_ERR_ARG;
    uint16_t ways[AIM_ACI_NS + 1][AIM_ACI_NS + 1] = {{1}};
    const int cap = AIM_ATOMIC_CI_MAX_DETERMINANTS;
    for (int i = 1; i <= n; ++i)
        for (int k = lo[i]; k <= hi[i] && k <= ne; ++k) {
            const int total = ways[i-1][k] + (k ? ways[i-1][k-1] : 0);
            ways[i][k] = (uint16_t)(total > cap ? cap + 1 : total);
        }
    const int nd = ways[n][ne];
    if (!nd) return AIM_ERR_ARG;
    if (nd > cap) return AIM_ERR_RANGE;
    d->n = w->nao;
    d->rdm_dimensions[0] = d->rdm_dimensions[1] = (uint64_t)(2 * n);
    d->ne = ne;
    d->nd = nd;
    for (int a = 0; a < nd; ++a) {
        int r = a, k = ne;
        uint64_t mask = 0;
        for (int p = n-1; p >= 0 && k; --p)
            if (r >= ways[p][k]) {
                r -= ways[p][k];
                mask |= AIM_ACI_BIT(p);
                --k;
            }
        if (k || r) return AIM_ERR_RANGE;
        d->mask[a] = mask;
    }
    /* Every entry through row 64 fits exactly in uint64_t. */
    uint64_t full[AIM_ACI_NS + 1] = {1};
    for (int i = 1; i <= n; ++i)
        for (int k = i; k >= 1; --k) full[k] += full[k-1];
    result->full_dimension = full[ne];
    result->gas_restricted = full[ne] != (uint64_t)nd;
    result->n_gas = cfg->n_gas;
    result->gas_norb = d->gas_norb;
    result->cum_min = d->cum_min;
    result->cum_max = d->cum_max;
    return AIM_OK;
}

/* Diagonally scale and symmetrically orthonormalize the radial overlap
 * for each l. The same real radial matrix acts on every m and spin. */
static int32_t aim_aci_columns(const aim_wfn *w, const double *s, aim_atomic_orbital *orbitals,
                              double *cr, double *ci, double *min_ratio)
{
    const int n = w->nao, ns = w->n_basis_shells;
    int off[AIM_ACI_N + 1] = {0};
    for (int a = 0; a < ns; ++a) off[a+1] = off[a] + 2 * w->basis_shell_l[a] + 1;
    if (off[ns] != n) return AIM_ERR_ARG;
    *min_ratio = 1.0;
    for (int l = 0; l <= AIM_MAX_ANGULAR_MOMENTUM; ++l) {
        int shells[AIM_ACI_N], nr = 0;
        double scale[AIM_ACI_N];
        for (int a = 0; a < ns; ++a) {
            if (w->basis_shell_l[a] != l) continue;
            const double norm2 = s[(n+1) * off[a]];
            if (!isfinite(norm2) || norm2 <= 0.0) return AIM_ERR_PRECISION;
            scale[nr] = 1.0 / sqrt(norm2);
            shells[nr++] = a;
        }
        if (!nr) continue;
        double sr[AIM_ACI_N * AIM_ACI_N], u[AIM_ACI_N * AIM_ACI_N], e[AIM_ACI_N];
        for (int i = 0; i < nr; ++i)
            for (int j = 0; j < nr; ++j)
                sr[i*nr+j] = scale[i] * s[off[shells[i]]*n + off[shells[j]]] * scale[j];
        int32_t rc = aim_dsyev(nr, sr, e, u);
        if (rc != AIM_OK) return rc;
        if (!(e[nr-1] > 0.0) || !(e[0] > 1e-11 * e[nr-1])) return AIM_ERR_PRECISION;
        *min_ratio = fmin(*min_ratio, e[0] / e[nr-1]);
        for (int j = 0; j < nr; ++j) {
            double radial[AIM_ACI_N] = {0};
            for (int i = 0; i < nr; ++i)
                for (int k = 0; k < nr; ++k)
                    radial[i] += scale[i] * u[i*nr+k] * u[j*nr+k] / sqrt(e[k]);
            for (int m = -l; m <= l; ++m) {
                const int col = off[shells[j]] + m + l;
                for (int t = 0; t < 2; ++t)
                    orbitals[2*col+t] = (aim_atomic_orbital){shells[j], l, -1, 2*m, 1 - 2*t, 1};
                aim_atomic_column c;
                rc = aim_atomic_shell_column(orbitals + 2*col, &c);
                if (rc != AIM_OK) return rc;
                for (int i = 0; i < nr; ++i)
                    for (int a = 0; a <= 2*l; ++a) {
                        const int ij = (off[shells[i]] + a) * n + col;
                        cr[ij] = radial[i] * c.re[2*a];
                        ci[ij] = radial[i] * c.im[2*a];
                    }
            }
        }
    }
    return AIM_OK;
}

/* Rotate the leading AO axis to the end after each contraction. Chemist
 * order (pq|rs) has bra axes p,r, so only those columns are conjugated.
 * Each tensor is split real/imaginary followed by equal-size scratch. */
static int32_t aim_aci_transform(int n, int rank, const double *c, double *x, double *scratch)
{
    const int batch = rank == 4 ? n*n*n : n, count = n*batch;
    const double *ci = c + n*n, *minus_ci = ci + n*n;
    for (int a = 0; a < rank; ++a) {
        double *src = a % 2 ? scratch : x, *dst = a % 2 ? x : scratch;
        int32_t rc = aim_zgemm(1, 0, batch, n, n, 1.0, src, src + count,
                               c, a % 2 ? ci : minus_ci, 0.0, dst, dst + count);
        if (rc != AIM_OK) return rc;
    }
    return aim_all_finite(x, 2u * (size_t)count) ? AIM_OK : AIM_ERR_RANGE;
}

/* Promote spatial columns and electric length moments to interleaved
 * spin orbitals. For an electron D_0=-z, D_+1=(x+i y)/sqrt(2),
 * D_-1=-(x-i y)/sqrt(2). The atomic nucleus lies at the origin. */
static int32_t aim_aci_operators(aim_atomic_ci_result *result, const double *c, const double *mom)
{
    aim_atomic_ci_data *d = result->data;
    const int n = d->n, n2 = n*n, ns = 2*n, ns2 = ns*ns;
    d->map = (double *)calloc(2u * (size_t)ns2, sizeof(double));
    d->dipole = (double *)calloc(6u * (size_t)ns2, sizeof(double));
    if (!d->map || !d->dipole) return AIM_ERR_NOMEM;
    for (int j = 0; j < 3; ++j) {
        const double *v = d->dipole + 2*j*ns2;
        result->e1[j] = (aim_atomic_operator_component){
            .operator_id = "electric_dipole_length", .kind = AIM_ATOMIC_OPERATOR_ELECTRIC,
            .rank = 1, .q = j-1, .parity = -1, .units = "e_bohr", .basis_id = AIM_ACI_BASIS,
            .n_basis = (uint64_t)ns, .real_matrix = v, .imag_matrix = v + ns2
        };
    }
    for (int p = 0; p < n; ++p)
        for (int q = 0; q < n; ++q) {
            const int i = p*n + q;
            const double *x = mom + i, *y = x + 2*n2, *z = y + 2*n2;
            for (int spin = 0; spin < 2; ++spin) {
                const int a = (2*p+spin)*ns + 2*q + spin;
                d->map[a] = c[i];
                d->map[a+ns2] = c[i+n2];
                double *op = d->dipole + a;
                op[0]     = (-x[0] - y[n2]) / sqrt(2.0);
                op[ns2]   = (-x[n2] + y[0]) / sqrt(2.0);
                op[2*ns2] = -z[0];
                op[3*ns2] = -z[n2];
                op[4*ns2] = (x[0] - y[n2]) / sqrt(2.0);
                op[5*ns2] = (x[n2] + y[0]) / sqrt(2.0);
            }
        }
    return aim_all_finite(d->dipole, 6u * (size_t)ns2) ? AIM_OK : AIM_ERR_RANGE;
}

/* The toggled orbital is occupied before annihilation and empty before
 * creation. Both signs count occupied lower indices in the current ket. */
static int aim_aci_sign(uint64_t mask, int p)
{
    int sign = 1;
    for (uint64_t k = mask & (AIM_ACI_BIT(p) - 1u); k; k &= k - 1u) sign = -sign;
    return sign;
}

static int aim_aci_index(const aim_atomic_ci_data *d, uint64_t mask)
{
    int lo = 0, hi = d->nd;
    while (lo < hi) {
        const int m = (lo + hi) / 2;
        if (d->mask[m] < mask) lo = m + 1;
        else hi = m;
    }
    return lo < d->nd && d->mask[lo] == mask ? lo : -1;
}

/* Sum h_pq a+_p a_q + (pq|rs) a+_p a+_r a_s a_q / 2. The spin deltas
 * belong to p,q and r,s separately. Projection onto a GAS occurs only
 * after the complete string, never after an intermediate substitution. */
static void aim_aci_slater(const aim_atomic_ci_data *d, const double *h, const double *g,
                           double *hr, double *hi)
{
    const int n = d->n, ns = 2*n, n2 = n*n, nd = d->nd;
    for (int j = 0; j < nd; ++j) {
        const uint64_t ket = d->mask[j];
        for (int q = 0; q < ns; ++q) {
            if (!(ket & AIM_ACI_BIT(q))) continue;
            const int sq = aim_aci_sign(ket, q);
            const uint64_t a = ket ^ AIM_ACI_BIT(q);
            for (int p = q % 2; p < ns; p += 2) {
                if (a & AIM_ACI_BIT(p)) continue;
                const int i = aim_aci_index(d, a | AIM_ACI_BIT(p));
                if (i < 0) continue;
                const int sign = sq * aim_aci_sign(a, p), k = (p/2)*n + q/2;
                hr[i*nd+j] += sign * h[k];
                hi[i*nd+j] += sign * h[n2+k];
            }
            for (int s = 0; s < ns; ++s) {
                if (!(a & AIM_ACI_BIT(s))) continue;
                const int ss = sq * aim_aci_sign(a, s);
                const uint64_t b = a ^ AIM_ACI_BIT(s);
                for (int r = s % 2; r < ns; r += 2) {
                    if (b & AIM_ACI_BIT(r)) continue;
                    const int sr = ss * aim_aci_sign(b, r);
                    const uint64_t c = b | AIM_ACI_BIT(r);
                    for (int p = q % 2; p < ns; p += 2) {
                        if (c & AIM_ACI_BIT(p)) continue;
                        const int k = ((p/2)*n + q/2)*n2 + (r/2)*n + s/2;
                        if (g[k] == 0.0 && g[n2*n2+k] == 0.0) continue;
                        const int i = aim_aci_index(d, c | AIM_ACI_BIT(p));
                        if (i < 0) continue;
                        const double weight = 0.5 * sr * aim_aci_sign(c, p);
                        hr[i*nd+j] += weight * g[k];
                        hi[i*nd+j] += weight * g[n2*n2+k];
                    }
                }
            }
        }
    }
}

static int32_t aim_aci_solve(aim_ctx *ctx, const aim_wfn *w, aim_atomic_ci_result *result)
{
    aim_atomic_ci_data *d = result->data;
    const int n = d->n, n2 = n*n, n4 = n2*n2, nd = d->nd;
    aim_atomic_orbital orb[AIM_ACI_NS];
    aim_atomic_space *space = NULL;
    aim_ints *ints = aim_ints_create(w);
    double *work = (double *)calloc(16u * (size_t)n2, sizeof(double));
    double *eri = NULL, *ham = NULL;
    int32_t rc = AIM_ERR_NOMEM;
    if (!ints || !work) goto done;
    double *s = work, *h = s + 2*n2, *v = h + 2*n2, *xyz = v + n2;
    double *c = xyz + 6*n2, *scratch = c + 3*n2;
    rc = aim_ints_int1e(ints, s, h, v);
    if (rc != AIM_OK) goto done;
    for (int i = 0; i < n2; ++i) h[i] += v[i];
    rc = aim_aci_columns(w, s, orb, c, c + n2, &result->overlap_min_ratio);
    if (rc != AIM_OK) goto done;
    for (int i = 0; i < n2; ++i) c[2*n2+i] = -c[n2+i];
    rc = aim_aci_transform(n, 2, c, s, scratch);
    if (rc != AIM_OK) goto done;
    for (int i = 0; i < n2; ++i) {
        const double err = hypot(s[i] - (i % (n+1) == 0 ? 1.0 : 0.0), s[n2+i]);
        result->overlap_defect = fmax(result->overlap_defect, err);
    }
    if (result->overlap_defect > 1e-10) { rc = AIM_ERR_PRECISION; goto done; }
    rc = aim_atomic_space_create(2*n, orb, nd, d->mask, &space);
    if (rc == AIM_OK) rc = aim_aci_transform(n, 2, c, h, scratch);
    if (rc == AIM_OK) rc = aim_md_int1e_multipole(w, NULL, 1, xyz, NULL);
    if (rc != AIM_OK) goto done;
    /* Native moments arrive as three real matrices, packed consecutively. */
    for (int a = 2; a > 0; --a) {
        memcpy(xyz + 2*a*n2, xyz + a*n2, (size_t)n2 * sizeof(double));
        memset(xyz + a*n2, 0, (size_t)n2 * sizeof(double));
    }
    for (int a = 0; a < 3 && rc == AIM_OK; ++a)
        rc = aim_aci_transform(n, 2, c, xyz + 2*a*n2, scratch);
    if (rc == AIM_OK) rc = aim_aci_operators(result, c, xyz);
    if (rc != AIM_OK) goto done;
    ham = (double *)calloc(2u * (size_t)nd * (size_t)nd, sizeof(double));
    if (d->ne > 1) eri = (double *)calloc(4u * (size_t)n4, sizeof(double));
    if (!ham || (d->ne > 1 && !eri)) { rc = AIM_ERR_NOMEM; goto done; }
    if (d->ne > 1) {
        rc = aim_ints_eri_dense(ctx, ints, 0.0, eri, NULL);
        if (rc == AIM_OK) rc = aim_aci_transform(n, 4, c, eri, eri + 2*n4);
        if (rc != AIM_OK) goto done;
    }
    aim_aci_slater(d, h, eri, ham, ham + nd*nd);
    rc = aim_atomic_resolution_build(space, ham, ham + nd*nd, 1e-9, 1e-10, &d->resolution);
done:
    aim_atomic_space_destroy(space);
    aim_ints_destroy(ints);
    free(work);
    free(eri);
    free(ham);
    return rc;
}

static int aim_aci_root_cmp(const void *aa, const void *bb)
{
    const aim_aci_root *a = (const aim_aci_root *)aa, *b = (const aim_aci_root *)bb;
    if (a->energy != b->energy) return a->energy < b->energy ? -1 : 1;
    const aim_atomic_term x = a->block->sector.term, y = b->block->sector.term;
    if (x.l != y.l) return x.l - y.l;
    if (x.two_s != y.two_s) return x.two_s - y.two_s;
    if (x.parity != y.parity) return y.parity - x.parity;
    return a->root - b->root;
}

static int32_t aim_aci_states(aim_atomic_ci_result *result)
{
    aim_atomic_ci_data *d = result->data;
    const aim_atomic_resolution *res = &d->resolution;
    d->root = (aim_aci_root *)calloc((size_t)d->nd, sizeof(*d->root));
    d->state = (aim_atomic_spectrum_state *)calloc((size_t)d->nd, sizeof(*d->state));
    if (!d->root || !d->state) return AIM_ERR_NOMEM;
    int nr = 0, count = 0;
    for (int a = 0; a < res->n_block; ++a) {
        const aim_atomic_block *b = res->block + a;
        const aim_atomic_term t = b->sector.term;
        if (t.two_j != -1 || t.l < 0 || t.two_s < 0 ||
            b->sector.n_member != (2*t.l+1)*(t.two_s+1)) return AIM_ERR_CONVERGE;
        for (int k = 0; k < b->sector.n_copy; ++k) {
            if (nr >= d->nd || !isfinite(b->energy[k])) return AIM_ERR_CONVERGE;
            d->root[nr++] = (aim_aci_root){b, k, b->energy[k]};
        }
    }
    qsort(d->root, (size_t)nr, sizeof(*d->root), aim_aci_root_cmp);
    for (int a = 0; a < nr; ++a) {
        const aim_aci_root *r = d->root + a;
        const aim_atomic_term t = r->block->sector.term;
        for (int m = 0; m < r->block->sector.n_member; ++m) {
            if (count >= d->nd) return AIM_ERR_CONVERGE;
            d->state[count] = (aim_atomic_spectrum_state){count, a, m, t.l, t.two_s, t.two_j,
                                                   t.parity, 1, 1, r->energy};
            ++count;
        }
    }
    if (count != d->nd || res->n_det != d->nd) return AIM_ERR_CONVERGE;
    result->n_states = count;
    result->n_multiplets = nr;
    result->state = d->state;
    result->n_det = d->nd;
    result->complete_roots = 1;
    result->n_spin_orbitals = 2*d->n;
    result->n_electrons = d->ne;
    result->basis_id = AIM_ACI_BASIS;
    result->hamiltonian = "nonrelativistic_coulomb_point_clamped";
    result->scalar_defect = res->scalar_defect;
    result->reconstruction_defect = res->reconstruction_defect;
    result->identity_defect = res->identity_defect;
    return AIM_OK;
}

int32_t aim_run_atomic_ci(aim_ctx *ctx, const aim_atomic_ci_config *cfg, aim_atomic_ci_result *out)
{
    if (!ctx || !cfg || !out || out->data) return AIM_ERR_ARG;
    aim_atomic_ci_result result = {0};
    result.atomic_number = cfg->atomic_number;
    result.data = (aim_atomic_ci_data *)calloc(1, sizeof(*result.data));
    if (!result.data) return AIM_ERR_NOMEM;
    int32_t rc = aim_aci_basis(cfg, &result.data->basis);
    const aim_wfn *w = result.data->basis;
    if (rc == AIM_OK && (w->nao > AIM_ACI_N || w->n_basis_shells < 1 ||
                         w->n_basis_shells > w->nao || !w->basis_shell_l)) rc = AIM_ERR_RANGE;
    if (rc == AIM_OK) rc = aim_wfn_get_basis_shells(w, &result.basis);
    if (rc == AIM_OK) rc = aim_aci_determinants(cfg, w, &result);
    if (rc == AIM_OK) rc = aim_aci_solve(ctx, w, &result);
    if (rc == AIM_OK) rc = aim_aci_states(&result);
    if (rc == AIM_OK) *out = result;
    else aim_atomic_ci_result_free(&result);
    return rc;
}

static int32_t aim_aci_archive_state(aim_rdm_archive *archive, const aim_atomic_spectrum_state *s,
                                     int gas, int include_pairs)
{
    const int mult = s->two_s + 1;
    const int ml = s->member_index / mult - s->l;
    const int ms2 = 2 * (s->member_index % mult) - s->two_s;
    char symmetry[128], label[96];
    snprintf(symmetry, sizeof(symmetry), "L=%d 2S=%d parity=%+d M_L=%d 2M_S=%d",
             (int)s->l, (int)s->two_s, (int)s->parity, ml, ms2);
    snprintf(label, sizeof(label), "multiplet=%d member=%d", (int)s->multiplet_id, (int)s->member_index);
    const aim_rdm_state a = {
        .state_id = s->state_id, .producer = "aim", .method = gas ? "atomic_LS_GAS_CI" : "atomic_LS_FCI",
        .has_native_root = 1, .native_root = s->state_id, .root_resolved = 1,
        .has_ensemble_member = 1, .ensemble_member = 0,
        .symmetry = symmetry, .spin_sector = "LS", .has_multiplicity = 1, .multiplicity = mult,
        .has_spin_projection = 1, .spin_projection = 0.5 * ms2, .label = label,
        .has_energy = 1, .energy = s->energy_hartree, .solved = s->solved, .converged = s->converged,
        .data_status = include_pairs ? NULL : "Outside requested transition subset"
    };
    return aim_rdm_archive_add_state(archive, &a);
}

static int32_t aim_aci_transition_values(const aim_atomic_ci_data *d, int bra, int ket,
                                         double *re, double *im, double *trace_real,
                                         double *trace_imag)
{
    const aim_atomic_spectrum_state *a = d->state + bra, *b = d->state + ket;
    const aim_aci_root *ra = d->root + a->multiplet_id, *rb = d->root + b->multiplet_id;
    const int ma = ra->block->sector.n_member, mb = rb->block->sector.n_member;
    const int n = 2*d->n, nd = d->nd;
    const size_t n2 = (size_t)n * (size_t)n;
    memset(re, 0, n2 * sizeof(*re));
    memset(im, 0, n2 * sizeof(*im));
    for (int j = 0; j < nd; ++j) {
        const int jb = (rb->root*nd+j)*mb + b->member_index;
        const double x = rb->block->ci_re[jb], y = rb->block->ci_im[jb];
        if (x == 0.0 && y == 0.0) continue;
        for (int q = 0; q < n; ++q) {
            if (!(d->mask[j] & AIM_ACI_BIT(q))) continue;
            const uint64_t m = d->mask[j] ^ AIM_ACI_BIT(q);
            const int sq = aim_aci_sign(d->mask[j], q);
            /* Include spin-changing densities even though E1 is spin scalar. */
            for (int p = 0; p < n; ++p) {
                if (m & AIM_ACI_BIT(p)) continue;
                const int i = aim_aci_index(d, m | AIM_ACI_BIT(p));
                if (i < 0) continue;
                const int ia = (ra->root*nd+i)*ma + a->member_index;
                const double u = ra->block->ci_re[ia], v = ra->block->ci_im[ia];
                const int sign = sq * aim_aci_sign(m, p);
                re[p*n+q] += sign * (u*x + v*y);
                im[p*n+q] += sign * (u*y - v*x);
            }
        }
    }
    double tr = 0.0, ti = 0.0;
    for (int p = 0; p < n; ++p) {
        tr += re[p*(n+1)];
        ti += im[p*(n+1)];
    }
    const double expected = bra == ket ? d->ne : 0.0;
    if (!(hypot(tr - expected, ti) <= 1e-9)) return AIM_ERR_CONVERGE;
    *trace_real = tr;
    *trace_imag = ti;
    return AIM_OK;
}

static int32_t aim_aci_archive_record(const aim_atomic_ci_data *d, int bra, int ket,
                                      double *work, aim_rdm_archive *archive)
{
    const aim_atomic_spectrum_state *a = d->state + bra, *b = d->state + ket;
    const int n = 2*d->n, nd = d->nd;
    double *re = work, *im = work + (size_t)n * (size_t)n;
    double tr = 0.0, ti = 0.0;
    const int32_t rc = aim_aci_transition_values(d, bra, ket, re, im, &tr, &ti);
    if (rc != AIM_OK) return rc;
    const double expected = bra == ket ? d->ne : 0.0;
    const aim_rdm_record record = {
        .record_id = (int64_t)bra*nd + ket, .bra_state_id = a->state_id, .ket_state_id = b->state_id,
        .rank = 1, .n_axes = 2, .species_by_axis = aim_aci_rdm_species,
        .basis_by_axis = aim_aci_rdm_basis, .spin_component_by_axis = aim_aci_rdm_spin,
        .dimensions = d->rdm_dimensions, .value_count = (size_t)n * (size_t)n,
        .real_values = re, .imag_values = im, .density_kind = "transition",
        .normalization = "particle_number", .basis_scope = "full", .representation = "complex_spin_orbital",
        .index_convention = AIM_RDM_INDEX_CANONICAL_V1, .metric_convention = AIM_RDM_METRIC_ORTHONORMAL_DELTA,
        .has_trace = 1, .trace_real = tr, .trace_imag = ti, .trace_verified = 1,
        .has_expected_trace = 1, .expected_trace_real = expected, .trace_tolerance = 1e-9
    };
    return aim_rdm_archive_add_record(archive, &record);
}

static int aim_aci_state_index(const aim_atomic_ci_data *d, int64_t state_id)
{
    for (int i = 0; i < d->nd; ++i)
        if (d->state[i].state_id == state_id) return i;
    return -1;
}

int32_t aim_atomic_ci_transition_rdm(const aim_atomic_ci_result *result,
                                     int64_t bra_state_id, int64_t ket_state_id,
                                     size_t value_capacity, double *real_values,
                                     double *imag_values, aim_rdm_record *out)
{
    if (!result || !result->data || !real_values || !imag_values || !out ||
        real_values == imag_values) return AIM_ERR_ARG;
    const aim_atomic_ci_data *d = result->data;
    if (result->state != d->state || result->n_states != d->nd ||
        result->n_spin_orbitals != 2*d->n) return AIM_ERR_ARG;
    const int bra = aim_aci_state_index(d, bra_state_id);
    const int ket = aim_aci_state_index(d, ket_state_id);
    if (bra < 0 || ket < 0) return AIM_ERR_ARG;
    const size_t n = (size_t)(2*d->n), n2 = n*n;
    if (value_capacity < n2) return AIM_ERR_RANGE;
    double tr = 0.0, ti = 0.0;
    const int32_t rc = aim_aci_transition_values(d, bra, ket, real_values, imag_values, &tr, &ti);
    if (rc != AIM_OK) return rc;
    const double expected = bra == ket ? d->ne : 0.0;
    const aim_rdm_record record = {
        .record_id = (int64_t)bra*d->nd + ket,
        .bra_state_id = d->state[bra].state_id, .ket_state_id = d->state[ket].state_id,
        .rank = 1, .n_axes = 2, .species_by_axis = aim_aci_rdm_species,
        .basis_by_axis = aim_aci_rdm_basis, .spin_component_by_axis = aim_aci_rdm_spin,
        .dimensions = d->rdm_dimensions, .value_count = n2,
        .real_values = real_values, .imag_values = imag_values, .density_kind = "transition",
        .normalization = "particle_number", .basis_scope = "full", .representation = "complex_spin_orbital",
        .index_convention = AIM_RDM_INDEX_CANONICAL_V1, .metric_convention = AIM_RDM_METRIC_ORTHONORMAL_DELTA,
        .has_trace = 1, .trace_real = tr, .trace_imag = ti, .trace_verified = 1,
        .has_expected_trace = 1, .expected_trace_real = expected, .trace_tolerance = 1e-9
    };
    *out = record;
    return AIM_OK;
}

int32_t aim_atomic_ci_archive(const aim_atomic_ci_result *result, int32_t n_ids,
                              const int64_t *ids, aim_rdm_archive **out)
{
    if (!result || !result->data || !out || n_ids < 0 || ((n_ids == 0) != (ids == NULL)))
        return AIM_ERR_ARG;
    const aim_atomic_ci_data *d = result->data;
    if (n_ids > d->nd) return AIM_ERR_ARG;
    const int count = n_ids ? n_ids : d->nd, ns = 2*d->n;
    int id[AIM_ATOMIC_CI_MAX_DETERMINANTS], seen[AIM_ATOMIC_CI_MAX_DETERMINANTS] = {0};
    for (int i = 0; i < count; ++i) {
        const int64_t k = ids ? ids[i] : i;
        if (k < 0 || k >= d->nd || seen[k]) return AIM_ERR_ARG;
        seen[k] = 1;
        id[i] = (int)k;
    }
    const aim_rdm_basis_root ao = {AIM_ACI_AO, (uint64_t)ns};
    const aim_rdm_basis_map map = {
        .basis_id = AIM_ACI_BASIS, .parent_basis_id = AIM_ACI_AO, .state_id = -1,
        .n_parent_functions = (uint64_t)ns, .n_functions = (uint64_t)ns,
        .coefficients_real = d->map, .coefficients_imag = d->map + ns*ns
    };
    double *work = (double *)calloc(2u * (size_t)ns * (size_t)ns, sizeof(*work));
    if (!work) return AIM_ERR_NOMEM;
    aim_rdm_archive *archive = NULL;
    int32_t rc = aim_rdm_archive_create(&archive);
    if (rc == AIM_OK) rc = aim_rdm_archive_add_basis_root(archive, &ao);
    if (rc == AIM_OK) rc = aim_rdm_archive_add_basis_map(archive, &map);
    for (int i = 0; i < d->nd && rc == AIM_OK; ++i)
        rc = aim_aci_archive_state(archive, d->state + i, result->gas_restricted, seen[i]);
    for (int i = 0; i < count && rc == AIM_OK; ++i)
        for (int j = 0; j < count && rc == AIM_OK; ++j)
            rc = aim_aci_archive_record(d, id[i], id[j], work, archive);
    free(work);
    if (rc == AIM_OK) *out = archive;
    else aim_rdm_archive_destroy(archive);
    return rc;
}

#undef AIM_ACI_AO
#undef AIM_ACI_BASIS
#undef AIM_ACI_BIT
