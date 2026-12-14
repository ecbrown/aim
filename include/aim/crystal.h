/*
 * aim/crystal.h — Periodic Bloch crystals, automatic k-mesh selector & torus topology
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_CRYSTAL_H
#define AIM_CRYSTAL_H

#include "aim/wfn.h"

#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * 9. Periodic Solids (Automatic k-Point Selection, Built-In Models, & Crystal Zero-Flux)
 * ------------------------------------------------------------------------- */
/* Automatic symmetry-preserving Gamma-centered k-grid selector (CONVENTIONS.md Section 5.3):
 * Given primitive lattice vectors lattice_vectors[9] (row-major [a1; a2; a3] in bohr; zero row = non-periodic)
 * and atomic coordinates atom_xyz[3 * n_atoms], infers periodicity d in {0,1,2,3} (detecting vacuum
 * slab/wire gaps > 12 bohr) and chooses point-group-preserving Gamma-centered counts nk_out3[3]
 * for cutoff length R_k (30 bohr when is_metallic == 0; 50 bohr when is_metallic != 0). */
AIM_API int32_t aim_select_kgrid_auto(
    int32_t n_atoms,
    const double *atom_xyz,
    const double *lattice_vectors,
    int32_t is_metallic,
    int32_t *dim_periodic_out,
    int32_t *nk_out3);

/* Self-consistent Monkhorst-Pack Bloch crystal constructors (pass nk_mp = AIM_KGRID_AUTO = 0
 * for automatic symmetry-preserving Gamma-centered R_k + gap-adaptive metallic refinement!):
 *   - BCC Li (Im-3m, space group 229, a_bohr ~ 6.597): 14-face Wigner-Seitz cell with <EDF> 1s^2 core;
 *   - Rock-Salt LiH (Fm-3m, space group 225, a_bohr ~ 7.716): Li(4a) + H(4b) ionic crystal.
 * a_bohr is used as given. Returns NULL for an a_bohr that is not a positive finite number, or when the lattice
 * sums of the model would be truncated: when a lattice vector within 22 bohr lies outside |i|, |j|, |k| <= 5 of the
 * primitive vectors, or when more than 512 images lie within 22 bohr (a_bohr <= 5.728312 for BCC Li,
 * a_bohr <= 7.137742 for rock-salt LiH). */
AIM_API aim_crystal *aim_crystal_create_bcc_li(double a_bohr, int32_t nk_mp);
AIM_API aim_crystal *aim_crystal_create_rocksalt_lih(double a_bohr, int32_t nk_mp);

/* Built-in crystal model from geometry: given n_atoms, nuclear_charges, atom_xyz and primitive lattice vectors
 * lattice_vectors[9], returns BCC Li for one atom and rock-salt LiH otherwise on the automatic k grid, with
 * a_bohr = cbrt(2 V) or cbrt(4 V) from the cell volume V, and NULL for zero volume or unsupported cell sizes. */
AIM_API aim_crystal *aim_crystal_model_from_geometry(
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    const double *lattice_vectors);

AIM_API int32_t aim_crystal_kgrid_info(
    const aim_crystal *crystalystal,
    int32_t *dim_periodic_out,
    int32_t *nk_xyz_out3,
    int32_t *n_kpts_total_out,
    double *band_gap_ha_out,
    int32_t *is_metallic_out);

AIM_API void           aim_crystal_destroy(aim_crystal *crystal);

AIM_API int32_t aim_crystal_eval_density_batch(
    aim_ctx *ctx,
    const aim_crystal *crystalystal,
    aim_int n_pts,
    const double *xyz_pts,
    int32_t deriv_order,
    double *rho_out,
    double *grad_out,
    double *hess_out,
    double *lap_out);

/* Verify zero-flux nabla(rho) . n == 0 across crystallographic Wigner-Seitz / mirror faces:
 * writes max |nabla(rho) . n| on {111} and {100} faces into face_flux_out[2]. */
AIM_API int32_t aim_crystal_verify_ws_zero_flux(
    const aim_crystal *crystalystal,
    int32_t n_grid_per_face,
    double *face_flux_out2);

/* Classify torus critical points per primitive cell and verify chi(T^3) = n - b + r - c == 0:
 * writes counts_nbrc_out[4] = {n, b, r, c} and *euler_torus_out = n - b + r - c. The sites and multiplicities are
 * those of a cubic density. They are used only where the cubic group maps the lattice, every atom (modulo the lattice)
 * and the set of k points with its weights and band occupations onto themselves, in a cell whose lattice sums are
 * not cut short (the constructors refuse those); otherwise AIM_ERR_UNSUPPORTED, with nothing written, as for a
 * rock-salt cell with an even number of grid points per axis, or a metal whose band occupations at a k point and at
 * its images differ by more than 1e-9 (an odd automatic grid does not rule that out). */
AIM_API int32_t aim_crystal_torus_topology(
    const aim_crystal *crystalystal,
    int32_t *counts_nbrc_out4,
    int32_t *euler_torus_out);

/* Integrate primitive-cell atomic basins in either AIM_SYM_MAXIMAL (one octant times eight)
 * or explicit AIM_SYM_C1 ("dumb way" full 4*pi rays), reporting honest N(Omega), q, G, K, L:
 * out_atoms_flat[n_basis_atoms * 8] = {Z, N, q, volume, G, K, L, r_bcp_along_bond}
 * summary_out[3] = {N_sum - N_cell_exact, sum_L, max_abs_L}. AIM_SYM_MAXIMAL uses the octants only where the
 * cubic group passes the tests of aim_crystal_torus_topology; otherwise it integrates as AIM_SYM_C1, and
 * r_bcp_along_bond, which rests on that group, is NaN in both modes. */
AIM_API int32_t aim_crystal_integrate_cell_flat(
    aim_ctx *ctx,
    const aim_crystal *crystalystal,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t sym_mode,
    double *out_atoms_flat,
    double *summary_out3);

#ifdef __cplusplus
}
#endif

#endif /* AIM_CRYSTAL_H */
