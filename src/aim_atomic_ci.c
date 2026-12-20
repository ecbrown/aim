/*
 * aim_atomic_ci.c — Native field-free Coulomb CI for spherical Gaussian atoms
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"
#include "aim/observables.h"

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
    double recoil_kinetic, recoil_mass_polarization;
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
    double *map, *dipole, *magnetic, *position2;
    double *recoil_kinetic_ham, *recoil_mass_polarization_ham;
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
        free(d->magnetic);
        free(d->position2);
        free(d->recoil_kinetic_ham);
        free(d->recoil_mass_polarization_ham);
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
    d->rdm_dimensions[0] = d->rdm_dimensions[1] = (uint64_t)n;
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

/* Add the mass-polarization tensor in the same chemist ordering as the Coulomb ERIs:
 * g[p,q,r,s] = -sum_k <p|d_k|q><r|d_k|s>/M, where the momentum operator is
 * -i d_k and the two factors act on different electrons. The spin deltas and
 * the 1/2 antisymmetrized determinant contraction are supplied by aim_aci_slater. */
static int32_t aim_aci_mass_polarization(int n, double mass_me, const double *momentum, double *g)
{
    if (n < 1 || !(mass_me > 0.0) || !isfinite(mass_me) || !momentum || !g) return AIM_ERR_ARG;
    const int n2 = n * n;
    const size_t n4 = (size_t)n2 * (size_t)n2;
    const double inv_mass = 1.0 / mass_me;
    if (!isfinite(inv_mass)) return AIM_ERR_RANGE;
    for (int p = 0; p < n; ++p)
        for (int q = 0; q < n; ++q)
            for (int r = 0; r < n; ++r)
                for (int s = 0; s < n; ++s) {
                    const size_t pq = (size_t)p * (size_t)n + (size_t)q;
                    const size_t rs = (size_t)r * (size_t)n + (size_t)s;
                    const size_t k4 = pq * n2 + rs;
                    double real = 0.0, imag = 0.0;
                    for (int axis = 0; axis < 3; ++axis) {
                        const size_t base = (size_t)2 * (size_t)axis * (size_t)n2;
                        const double ar = momentum[base + pq], ai = momentum[base + (size_t)n2 + pq];
                        const double br = momentum[base + rs], bi = momentum[base + (size_t)n2 + rs];
                        real -= inv_mass * (ar * br - ai * bi);
                        imag -= inv_mass * (ar * bi + ai * br);
                    }
                    g[k4] += real;
                    g[n4 + k4] += imag;
                }
    return aim_all_finite(g, 2u * n4) ? AIM_OK : AIM_ERR_RANGE;
}

/* Native real one-body moments are packed component-first. Expand them to
 * complex storage, then transform each component into the orthonormal MO basis. */
static int32_t aim_aci_transform_real_blocks(int n, int nblock, const double *c,
                                              double *blocks, double *scratch)
{
    const int n2 = n*n;
    for (int a = nblock - 1; a > 0; --a) {
        memcpy(blocks + (size_t)2 * (size_t)a * (size_t)n2,
               blocks + (size_t)a * (size_t)n2, (size_t)n2 * sizeof(double));
        memset(blocks + (size_t)a * (size_t)n2, 0, (size_t)n2 * sizeof(double));
    }
    memset(blocks + (size_t)n2, 0, (size_t)n2 * sizeof(double));
    for (int a = 0; a < nblock; ++a) {
        const int32_t rc = aim_aci_transform(n, 2, c,
                                              blocks + (size_t)2 * (size_t)a * (size_t)n2,
                                              scratch);
        if (rc != AIM_OK) return rc;
    }
    return AIM_OK;
}

/* Publish one-body electronic moments in interleaved spin orbitals. The E1
 * convention is the Condon-Shortley spherical vector convention and origin at
 * the point nucleus. Rank 2 is [r tensor r]^2_q in the same convention. */
static int32_t aim_aci_operators(aim_atomic_ci_result *result, const double *c,
                                  const double *dip, const double *ang,
                                  const double *quad)
{
    aim_atomic_ci_data *d = result->data;
    const int n = d->n, n2 = n*n, ns = 2*n, ns2 = ns*ns;
    d->map = (double *)calloc(2u * (size_t)ns2, sizeof(double));
    d->dipole = (double *)calloc(6u * (size_t)ns2, sizeof(double));
    d->position2 = (double *)calloc(12u * (size_t)ns2, sizeof(double));
    if (result->nuclear_mass_me == 0.0) d->magnetic = (double *)calloc(6u * (size_t)ns2, sizeof(double));
    if (!d->map || !d->dipole || !d->position2 ||
        (result->nuclear_mass_me == 0.0 && !d->magnetic)) return AIM_ERR_NOMEM;
    result->m1_status = result->nuclear_mass_me == 0.0 ?
                        "clamped_electronic_relative" : "finite_mass_magnetic_operator_unsupported";
    for (int j = 0; j < 3; ++j) {
        const double *v = d->dipole + 2*j*ns2;
        result->e1[j] = (aim_atomic_operator_component){
            .operator_id = "electronic_dipole_length_electron_nucleus_relative",
            .kind = AIM_ATOMIC_OPERATOR_ELECTRIC,
            .rank = 1, .q = j-1, .parity = -1, .units = "e_bohr",
            .normalization = "Condon_Shortley_spherical_vector",
            .coordinate_frame = "electron_nucleus_relative_origin_at_point_nucleus",
            .basis_id = AIM_ACI_BASIS,
            .n_basis = (uint64_t)ns, .real_matrix = v, .imag_matrix = v + ns2
        };
        if (d->magnetic) {
            const double *m = d->magnetic + 2*j*ns2;
            result->m1[j] = (aim_atomic_operator_component){
                .operator_id = "electronic_magnetic_dipole_minus_L_gS",
                .kind = AIM_ATOMIC_OPERATOR_MAGNETIC,
                .rank = 1, .q = j-1, .parity = 1, .units = "mu_B",
                .normalization = "Condon_Shortley_spherical_vector",
                .coordinate_frame = "electron_nucleus_relative_origin_at_point_nucleus",
                .basis_id = AIM_ACI_BASIS,
                .n_basis = (uint64_t)ns, .real_matrix = m, .imag_matrix = m + ns2
            };
        }
    }
    for (int j = 0; j < 6; ++j) {
        const int rank = j == 0 ? 0 : 2;
        const int q = j == 0 ? 0 : j - 3;
        const double *v = d->position2 + 2*j*ns2;
        result->r2[j] = (aim_atomic_operator_component){
            .operator_id = rank == 0 ? "position_r2_scalar" : "position_r2_quadrupole",
            .kind = AIM_ATOMIC_OPERATOR_POSITION,
            .rank = rank, .q = q, .parity = 1, .units = "bohr2",
            .normalization = rank == 0 ? "scalar_r_squared" : "Condon_Shortley_r_tensor_r_rank2",
            .coordinate_frame = "electron_nucleus_relative_origin_at_point_nucleus",
            .basis_id = AIM_ACI_BASIS,
            .n_basis = (uint64_t)ns, .real_matrix = v, .imag_matrix = v + ns2
        };
    }
    for (int p = 0; p < n; ++p)
        for (int q = 0; q < n; ++q) {
            const int i = p*n + q;
            const double *x = dip + i, *y = x + 2*n2, *z = y + 2*n2;
            const double *xx = quad + i, *xy = xx + 2*n2, *xz = xy + 2*n2;
            const double *yy = xz + 2*n2, *yz = yy + 2*n2, *zz = yz + 2*n2;
            const double sq2 = sqrt(2.0), sq6 = sqrt(6.0);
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

                double *r2 = d->position2 + a;
                r2[0] = xx[0] + yy[0] + zz[0];
                r2[ns2] = xx[n2] + yy[n2] + zz[n2];
                r2[2*ns2] = 0.5 * (xx[0] - yy[0]) + xy[n2];
                r2[3*ns2] = 0.5 * (xx[n2] - yy[n2]) - xy[0];
                r2[4*ns2] = xz[0] + yz[n2];
                r2[5*ns2] = xz[n2] - yz[0];
                r2[6*ns2] = (2.0*zz[0] - xx[0] - yy[0]) / sq6;
                r2[7*ns2] = (2.0*zz[n2] - xx[n2] - yy[n2]) / sq6;
                r2[8*ns2] = -xz[0] + yz[n2];
                r2[9*ns2] = -xz[n2] - yz[0];
                r2[10*ns2] = 0.5 * (xx[0] - yy[0]) - xy[n2];
                r2[11*ns2] = 0.5 * (xx[n2] - yy[n2]) + xy[0];

                if (d->magnetic) {
                    /* aim_md_int1e_momentum returns <p|r x grad|q>; L=-i r x grad. */
                    const double *lx = ang + i, *ly = lx + 2*n2, *lz = ly + 2*n2;
                    const double lxr = lx[n2], lxi = -lx[0];
                    const double lyr = ly[n2], lyi = -ly[0];
                    const double lzr = lz[n2], lzi = -lz[0];
                    const size_t k = (size_t)a;
                    const double inv = 1.0 / sq2;
                    d->magnetic[k] -= (lxr + lyi) * inv;
                    d->magnetic[(size_t)ns2 + k] -= (lxi - lyr) * inv;
                    d->magnetic[(size_t)4 * (size_t)ns2 + k] += (lxr - lyi) * inv;
                    d->magnetic[(size_t)5 * (size_t)ns2 + k] += (lxi + lyr) * inv;
                    d->magnetic[(size_t)2 * (size_t)ns2 + k] -= lzr;
                    d->magnetic[(size_t)3 * (size_t)ns2 + k] -= lzi;
                    if (p == q) {
                        const double spin_z = spin == 0 ? 0.5 : -0.5;
                        d->magnetic[(size_t)2 * (size_t)ns2 + k] -= AIM_G_ELECTRON * spin_z;
                    }
                }
            }
            if (d->magnetic && p == q) {
                for (int bra_spin = 0; bra_spin < 2; ++bra_spin)
                    for (int ket_spin = 0; ket_spin < 2; ++ket_spin) {
                        if (bra_spin == ket_spin) continue;
                        const int a = (2*p+bra_spin)*ns + 2*q + ket_spin;
                        const double sy_im = bra_spin == 0 ? -0.5 : 0.5;
                        const double sx_re = 0.5;
                        d->magnetic[a] -= AIM_G_ELECTRON * (sx_re + sy_im) / sqrt(2.0);
                        d->magnetic[4*ns2 + a] += AIM_G_ELECTRON * (sx_re - sy_im) / sqrt(2.0);
                    }
            }
        }
    if (d->magnetic && !aim_all_finite(d->magnetic, 6u * (size_t)ns2)) return AIM_ERR_RANGE;
    if (!aim_all_finite(d->dipole, 6u * (size_t)ns2) ||
        !aim_all_finite(d->position2, 12u * (size_t)ns2)) return AIM_ERR_RANGE;
    return AIM_OK;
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
            if (h) {
                for (int p = q % 2; p < ns; p += 2) {
                    if (a & AIM_ACI_BIT(p)) continue;
                    const int i = aim_aci_index(d, a | AIM_ACI_BIT(p));
                    if (i < 0) continue;
                    const int sign = sq * aim_aci_sign(a, p), k = (p/2)*n + q/2;
                    hr[i*nd+j] += sign * h[k];
                    hi[i*nd+j] += sign * h[n2+k];
                }
            }
            if (!g) continue;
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
    const double mass_me = result->nuclear_mass_me;
    aim_atomic_orbital orb[AIM_ACI_NS];
    aim_atomic_space *space = NULL;
    aim_ints *ints = aim_ints_create(w);
    double *work = (double *)calloc(18u * (size_t)n2, sizeof(double));
    double *operator_moments = (double *)calloc(18u * (size_t)n2, sizeof(double));
    double *eri = NULL, *mass_eri = NULL, *ham = NULL;
    int32_t rc = AIM_ERR_NOMEM;
    if (!ints || !work || !operator_moments) goto done;
    double *s = work, *h = s + 2*n2, *v = h + 2*n2, *xyz = v + n2;
    double *c = xyz + 6*n2, *scratch = c + 3*n2, *h_recoil = scratch + 2*n2;
    rc = aim_ints_int1e(ints, s, h, v);
    if (rc != AIM_OK) goto done;
    for (int i = 0; i < n2; ++i) {
        if (mass_me > 0.0) h_recoil[i] = h[i] / mass_me;
        h[i] += v[i] + h_recoil[i];
    }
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
    if (rc == AIM_OK && mass_me > 0.0) rc = aim_aci_transform(n, 2, c, h_recoil, scratch);
    if (rc == AIM_OK && mass_me > 0.0) rc = aim_md_int1e_momentum(w, NULL, xyz, NULL);
    if (rc != AIM_OK) goto done;
    if (mass_me > 0.0) {
        /* Momentum derivatives arrive as three real matrices, packed consecutively. */
        for (int a = 2; a > 0; --a) {
            memcpy(xyz + 2*a*n2, xyz + a*n2, (size_t)n2 * sizeof(double));
            memset(xyz + a*n2, 0, (size_t)n2 * sizeof(double));
        }
        for (int a = 0; a < 3 && rc == AIM_OK; ++a)
            rc = aim_aci_transform(n, 2, c, xyz + 2*a*n2, scratch);
    }
    if (rc != AIM_OK) goto done;
    ham = (double *)calloc(2u * (size_t)nd * (size_t)nd, sizeof(double));
    if (d->ne > 1) eri = (double *)calloc(4u * (size_t)n4, sizeof(double));
    if (mass_me > 0.0 && d->ne > 1) mass_eri = (double *)calloc(2u * (size_t)n4, sizeof(double));
    if (!ham || (d->ne > 1 && !eri)) { rc = AIM_ERR_NOMEM; goto done; }
    if (mass_me > 0.0 && d->ne > 1 && !mass_eri) { rc = AIM_ERR_NOMEM; goto done; }
    if (d->ne > 1) {
        rc = aim_ints_eri_dense(ctx, ints, 0.0, eri, NULL);
        if (rc == AIM_OK) rc = aim_aci_transform(n, 4, c, eri, eri + 2*n4);
        if (rc != AIM_OK) goto done;
    }
    if (mass_me > 0.0) {
        d->recoil_kinetic_ham = (double *)calloc(2u * (size_t)nd * (size_t)nd, sizeof(double));
        if (!d->recoil_kinetic_ham) { rc = AIM_ERR_NOMEM; goto done; }
        aim_aci_slater(d, h_recoil, NULL, d->recoil_kinetic_ham, d->recoil_kinetic_ham + (size_t)nd * (size_t)nd);
        if (d->ne > 1) {
            rc = aim_aci_mass_polarization(n, mass_me, xyz, mass_eri);
            if (rc != AIM_OK) goto done;
            for (size_t i = 0; i < 2u * (size_t)n4; ++i) eri[i] += mass_eri[i];
            d->recoil_mass_polarization_ham = (double *)calloc(2u * (size_t)nd * (size_t)nd, sizeof(double));
            if (!d->recoil_mass_polarization_ham) { rc = AIM_ERR_NOMEM; goto done; }
            aim_aci_slater(d, NULL, mass_eri, d->recoil_mass_polarization_ham,
                           d->recoil_mass_polarization_ham + (size_t)nd * (size_t)nd);
        }
    }
    aim_aci_slater(d, h, eri, ham, ham + nd*nd);
    rc = aim_md_int1e_multipole(w, NULL, 2, operator_moments,
                                 operator_moments + 6*n2);
    if (rc != AIM_OK) goto done;
    rc = aim_aci_transform_real_blocks(n, 3, c, operator_moments, scratch);
    if (rc == AIM_OK) rc = aim_aci_transform_real_blocks(n, 6, c, operator_moments + 6*n2, scratch);
    const double *angular_momentum = NULL;
    if (rc == AIM_OK && mass_me == 0.0) {
        rc = aim_md_int1e_momentum(w, NULL, NULL, xyz);
        if (rc == AIM_OK) rc = aim_aci_transform_real_blocks(n, 3, c, xyz, scratch);
        angular_momentum = xyz;
    }
    if (rc == AIM_OK)
        rc = aim_aci_operators(result, c, operator_moments, angular_momentum,
                               operator_moments + 6*n2);
    if (rc != AIM_OK) goto done;
    rc = aim_atomic_resolution_build(space, ham, ham + nd*nd, 1e-9, 1e-10, &d->resolution);
done:
    aim_atomic_space_destroy(space);
    aim_ints_destroy(ints);
    free(work);
    free(operator_moments);
    free(eri);
    free(mass_eri);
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

static double aim_aci_root_expectation(const aim_atomic_block *block, int root, int n_det, const double *h)
{
    if (!h) return 0.0;
    const int n_member = block->sector.n_member;
    const size_t off = (size_t)root * (size_t)n_det * (size_t)n_member;
    const size_t nn = (size_t)n_det * (size_t)n_det;
    double value = 0.0;
    for (int i = 0; i < n_det; ++i) {
        const double xir = block->ci_re[off + (size_t)i * (size_t)n_member];
        const double xii = block->ci_im[off + (size_t)i * (size_t)n_member];
        for (int j = 0; j < n_det; ++j) {
            const double xjr = block->ci_re[off + (size_t)j * (size_t)n_member];
            const double xji = block->ci_im[off + (size_t)j * (size_t)n_member];
            const size_t ij = (size_t)i * (size_t)n_det + (size_t)j;
            value += h[ij] * (xir * xjr + xii * xji) + h[nn + ij] * (xii * xjr - xir * xji);
        }
    }
    return value;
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
            const double recoil_kinetic = aim_aci_root_expectation(b, k, d->nd, d->recoil_kinetic_ham);
            const double recoil_pair = aim_aci_root_expectation(b, k, d->nd, d->recoil_mass_polarization_ham);
            if (!isfinite(recoil_kinetic) || !isfinite(recoil_pair)) return AIM_ERR_PRECISION;
            d->root[nr++] = (aim_aci_root){b, k, b->energy[k], recoil_kinetic, recoil_pair};
        }
    }
    qsort(d->root, (size_t)nr, sizeof(*d->root), aim_aci_root_cmp);
    for (int a = 0; a < nr; ++a) {
        const aim_aci_root *r = d->root + a;
        const aim_atomic_term t = r->block->sector.term;
        for (int m = 0; m < r->block->sector.n_member; ++m) {
            if (count >= d->nd) return AIM_ERR_CONVERGE;
            d->state[count] = (aim_atomic_spectrum_state){
                .state_id = count, .multiplet_id = a, .member_index = m, .l = t.l,
                .two_s = t.two_s, .two_j = t.two_j, .parity = t.parity,
                .solved = 1, .converged = 1, .energy_hartree = r->energy,
                .recoil_kinetic_hartree = r->recoil_kinetic,
                .recoil_mass_polarization_hartree = r->recoil_mass_polarization
            };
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
    result->hamiltonian = (result->nuclear_mass_me > 0.0) ?
                          "nonrelativistic_point_finite_mass_com_separated" :
                          "nonrelativistic_coulomb_point_clamped";
    result->scalar_defect = res->scalar_defect;
    result->reconstruction_defect = res->reconstruction_defect;
    result->identity_defect = res->identity_defect;
    return AIM_OK;
}

static int32_t aim_aci_mass_resolve(const aim_atomic_ci_config *cfg, aim_atomic_ci_result *result)
{
    if (!cfg || !result || cfg->atomic_number < 1 || cfg->mass_number < 0 ||
        !isfinite(cfg->nuclear_mass_me) || cfg->nuclear_mass_me < 0.0 ||
        (cfg->mass_number > 0 && cfg->mass_number < cfg->atomic_number)) return AIM_ERR_ARG;
    result->mass_number = cfg->mass_number;
    result->atomic_mass_u = NAN;
    result->atomic_mass_uncertainty_u = NAN;
    result->electron_binding_ha = NAN;
    result->electron_binding_model_rms_ha = NAN;
    if (cfg->nuclear_mass_me > 0.0) {
        if (!isfinite(1.0 / cfg->nuclear_mass_me)) return AIM_ERR_RANGE;
        result->nuclear_mass_me = cfg->nuclear_mass_me;
        result->nuclear_mass_uncertainty_me = 0.0;
        result->nuclear_mass_systematic_rms_me = 0.0;
        result->nuclear_mass_source = "explicit_input";
        result->nuclear_mass_flags = 0;
        return AIM_OK;
    }
    if (cfg->mass_number == 0) {
        result->nuclear_mass_me = 0.0;
        result->nuclear_mass_uncertainty_me = 0.0;
        result->nuclear_mass_systematic_rms_me = 0.0;
        result->nuclear_mass_source = "clamped_point_nucleus";
        result->nuclear_mass_flags = 0;
        return AIM_OK;
    }
    aim_nuclear_mass_info info;
    memset(&info, 0, sizeof(info));
    const int32_t rc = aim_nuclear_mass_lookup(cfg->atomic_number, cfg->mass_number, &info);
    if (rc != AIM_OK) return rc;
    const char *mass_source = aim_nuclear_mass_source_name(info.source);
    if (info.atomic_number != cfg->atomic_number || info.mass_number != cfg->mass_number ||
        !(info.nuclear_mass_me > 0.0) || !isfinite(info.nuclear_mass_me) ||
        !isfinite(info.nuclear_mass_uncertainty_me) || info.nuclear_mass_uncertainty_me < 0.0 ||
        !(info.atomic_mass_u > 0.0) || !isfinite(info.atomic_mass_u) ||
        !isfinite(info.atomic_mass_uncertainty_u) || info.atomic_mass_uncertainty_u < 0.0 ||
        !isfinite(info.electron_binding_ha) || info.electron_binding_ha < 0.0 ||
        (!isnan(info.electron_binding_model_rms_ha) &&
         (!isfinite(info.electron_binding_model_rms_ha) || info.electron_binding_model_rms_ha < 0.0)) ||
        (!isnan(info.nuclear_mass_systematic_rms_me) &&
         (!isfinite(info.nuclear_mass_systematic_rms_me) || info.nuclear_mass_systematic_rms_me < 0.0)) ||
        !mass_source || strcmp(mass_source, "unknown nuclear-mass source") == 0)
        return AIM_ERR_PRECISION;
    result->nuclear_mass_me = info.nuclear_mass_me;
    result->nuclear_mass_uncertainty_me = info.nuclear_mass_uncertainty_me;
    result->nuclear_mass_systematic_rms_me = info.nuclear_mass_systematic_rms_me;
    result->atomic_mass_u = info.atomic_mass_u;
    result->atomic_mass_uncertainty_u = info.atomic_mass_uncertainty_u;
    result->electron_binding_ha = info.electron_binding_ha;
    result->electron_binding_model_rms_ha = info.electron_binding_model_rms_ha;
    result->nuclear_mass_source = mass_source;
    result->nuclear_mass_flags = info.flags;
    return result->nuclear_mass_source ? AIM_OK : AIM_ERR_PRECISION;
}

int32_t aim_run_atomic_ci(aim_ctx *ctx, const aim_atomic_ci_config *cfg, aim_atomic_ci_result *out)
{
    if (!ctx || !cfg || !out || out->data) return AIM_ERR_ARG;
    aim_atomic_ci_result result = {0};
    result.atomic_number = cfg->atomic_number;
    int32_t rc = aim_aci_mass_resolve(cfg, &result);
    result.data = (aim_atomic_ci_data *)calloc(1, sizeof(*result.data));
    if (!result.data) return AIM_ERR_NOMEM;
    if (rc == AIM_OK) rc = aim_aci_basis(cfg, &result.data->basis);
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

static int aim_aci_same_basis(const aim_wfn_basis_shells *left, const aim_wfn_basis_shells *right)
{
    if (!left || !right || left->n_shells < 1 || left->n_primitives < 1 ||
        left->n_shells != right->n_shells ||
        left->n_primitives != right->n_primitives) return 0;
    for (int32_t shell = 0; shell < left->n_shells; ++shell) {
        if (!left->center_index || !right->center_index || !left->angular_momentum ||
            !right->angular_momentum || !left->is_cartesian || !right->is_cartesian ||
            !left->group_index || !right->group_index || !left->coefficients_are_normalized ||
            !right->coefficients_are_normalized || !left->primitive_offsets || !right->primitive_offsets ||
            left->center_index[shell] != right->center_index[shell] ||
            left->angular_momentum[shell] != right->angular_momentum[shell] ||
            left->is_cartesian[shell] != right->is_cartesian[shell] ||
            left->group_index[shell] != right->group_index[shell] ||
            left->coefficients_are_normalized[shell] != right->coefficients_are_normalized[shell] ||
            left->primitive_offsets[shell] != right->primitive_offsets[shell] ||
            left->primitive_offsets[shell + 1] != right->primitive_offsets[shell + 1]) return 0;
    }
    if (left->n_primitives && (!left->exponents || !right->exponents ||
                               !left->contraction_coefficients || !right->contraction_coefficients)) return 0;
    for (int32_t primitive = 0; primitive < left->n_primitives; ++primitive)
        if (left->exponents[primitive] != right->exponents[primitive] ||
            left->contraction_coefficients[primitive] != right->contraction_coefficients[primitive]) return 0;
    return 1;
}

static const aim_atomic_spectrum_state *aim_aci_find_state(const aim_atomic_ci_result *result,
                                                            int64_t state_id)
{
    if (!result || !result->state || result->n_states < 1) return NULL;
    for (int32_t i = 0; i < result->n_states; ++i)
        if (result->state[i].state_id == state_id) return result->state + i;
    return NULL;
}

AIM_INTERNAL int32_t aim_atomic_ci_state_overlap_internal(
    const aim_atomic_ci_result *left_result, int64_t left_state_id,
    const aim_atomic_ci_result *right_result, int64_t right_state_id,
    double *overlap_real_out, double *overlap_imag_out)
{
    if (!left_result || !right_result || !left_result->data || !right_result->data ||
        !overlap_real_out || !overlap_imag_out) return AIM_ERR_ARG;
    const aim_atomic_ci_data *left = left_result->data, *right = right_result->data;
    const aim_atomic_spectrum_state *left_state = aim_aci_find_state(left_result, left_state_id);
    const aim_atomic_spectrum_state *right_state = aim_aci_find_state(right_result, right_state_id);
    if (!left_state || !right_state) return AIM_ERR_RANGE;
    if (left->nd < 1 || left->nd > AIM_ATOMIC_CI_MAX_DETERMINANTS ||
        right->nd < 1 || right->nd > AIM_ATOMIC_CI_MAX_DETERMINANTS ||
        !left->root || !right->root || left_result->n_multiplets < 1 ||
        right_result->n_multiplets < 1) return AIM_ERR_PARSE;
    if (left_result->atomic_number != right_result->atomic_number ||
        left_result->n_electrons != right_result->n_electrons ||
        left_result->nuclear_mass_me != right_result->nuclear_mass_me ||
        !left_result->hamiltonian || !right_result->hamiltonian ||
        strcmp(left_result->hamiltonian, right_result->hamiltonian) != 0 ||
        !left_result->basis_id || !right_result->basis_id ||
        strcmp(left_result->basis_id, right_result->basis_id) != 0 ||
        left->n != right->n || left->ne != right->ne ||
        !aim_aci_same_basis(&left_result->basis, &right_result->basis)) return AIM_ERR_UNSUPPORTED;
    if (left_state->l != right_state->l || left_state->two_s != right_state->two_s ||
        left_state->two_j != right_state->two_j || left_state->parity != right_state->parity ||
        left_state->member_index != right_state->member_index) return AIM_ERR_UNSUPPORTED;
    if (left_state->multiplet_id < 0 || right_state->multiplet_id < 0 ||
        left_state->multiplet_id >= left_result->n_multiplets ||
        right_state->multiplet_id >= right_result->n_multiplets ||
        left->root[left_state->multiplet_id].block == NULL ||
        right->root[right_state->multiplet_id].block == NULL) return AIM_ERR_PARSE;
    const aim_aci_root *left_root = left->root + left_state->multiplet_id;
    const aim_aci_root *right_root = right->root + right_state->multiplet_id;
    const aim_atomic_block *left_block = left_root->block, *right_block = right_root->block;
    if (!left_block || !right_block || !left_block->ci_re || !left_block->ci_im ||
        !right_block->ci_re || !right_block->ci_im || left_root->root < 0 || right_root->root < 0 ||
        left_root->root >= left_block->sector.n_copy || right_root->root >= right_block->sector.n_copy ||
        left_state->member_index < 0 || right_state->member_index < 0 ||
        left_state->member_index >= left_block->sector.n_member ||
        right_state->member_index >= right_block->sector.n_member ||
        left_block->sector.n_member != right_block->sector.n_member ||
        left->nd != left_result->n_det || right->nd != right_result->n_det) return AIM_ERR_PARSE;
    double sum_real = 0.0, sum_imag = 0.0, correction_real = 0.0, correction_imag = 0.0;
    const size_t left_root_offset = (size_t)left_root->root * (size_t)left->nd *
                                    (size_t)left_block->sector.n_member;
    const size_t right_root_offset = (size_t)right_root->root * (size_t)right->nd *
                                     (size_t)right_block->sector.n_member;
    for (int32_t i = 0; i < left->nd; ++i) {
        const size_t left_offset = left_root_offset + (size_t)i * (size_t)left_block->sector.n_member +
                                   (size_t)left_state->member_index;
        const double left_re = left_block->ci_re[left_offset];
        const double left_im = left_block->ci_im[left_offset];
        for (int32_t j = 0; j < right->nd; ++j) {
            if (left->mask[i] != right->mask[j]) continue;
            const size_t right_offset = right_root_offset + (size_t)j * (size_t)right_block->sector.n_member +
                                        (size_t)right_state->member_index;
            const double right_re = right_block->ci_re[right_offset];
            const double right_im = right_block->ci_im[right_offset];
            const double term_real = left_re * right_re + left_im * right_im;
            const double term_imag = left_re * right_im - left_im * right_re;
            const double y_real = term_real - correction_real;
            const double t_real = sum_real + y_real;
            correction_real = (t_real - sum_real) - y_real;
            sum_real = t_real;
            const double y_imag = term_imag - correction_imag;
            const double t_imag = sum_imag + y_imag;
            correction_imag = (t_imag - sum_imag) - y_imag;
            sum_imag = t_imag;
            break;
        }
    }
    if (!isfinite(sum_real) || !isfinite(sum_imag)) return AIM_ERR_PRECISION;
    *overlap_real_out = sum_real;
    *overlap_imag_out = sum_imag;
    return AIM_OK;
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
