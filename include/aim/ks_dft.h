/*
 * aim/ks_dft.h — Kohn-Sham exchange-correlation energy densities and the functional definition of a host
 *
 * Part of the libaim public API (umbrella header: aim.h).
 *
 * A Kohn-Sham state has no physical pair density, so its basin energies are those of a labelled model: the orbital
 * energies of a determinant (kinetic, nuclear attraction, Coulomb, nuclear repulsion), the exact exchange of that
 * determinant scaled by the host's exact-exchange coefficient, and the semilocal exchange-correlation energy
 * density of the host's functional, integrated over each basin (CONVENTIONS.md 4.11.14; HOST_SYNC_SPEC.md,
 * "Kohn-Sham exchange-correlation definition"). The numbers that name a functional are libxc functional numbers
 * (an identifier space only: no libxc code or library is used). Every energy density is evaluated from the
 * published formulas in ISO C17.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_KS_DFT_H
#define AIM_KS_DFT_H

#include "aim/export.h"
#include "aim/types.h"

#ifdef __cplusplus
extern "C" {
#endif

/* At most this many leaf functionals in one definition. */
#define AIM_KS_MAX_COMPONENTS 16

/* Leaf functionals that aim evaluates, under their libxc numbers. */
enum aim_ks_libxc_number {
    AIM_KS_LDA_X         = 1,   /* Slater exchange, spin-scaled */
    AIM_KS_LDA_C_VWN     = 7,   /* Vosko-Wilk-Nusair V: Ceperley-Alder parameters, spin-stiffness interpolation */
    AIM_KS_LDA_C_VWN_RPA = 8,   /* Vosko-Wilk-Nusair: RPA parameters, f(zeta) interpolation */
    AIM_KS_GGA_X_PBE     = 101, /* Perdew-Burke-Ernzerhof exchange */
    AIM_KS_GGA_X_B88     = 106, /* Becke 1988 exchange */
    AIM_KS_GGA_C_PBE     = 130, /* Perdew-Burke-Ernzerhof correlation */
    AIM_KS_GGA_C_LYP     = 131  /* Lee-Yang-Parr correlation */
};

/* The functional definition a host exports (`<AIM Exchange-Correlation Functional Definition>`, AIM-H5
 * `/system/xc_definition`). The semilocal energy is  E_xc^sl = sum_k c_k int rho eps_k d^3r  with eps_k the energy per
 * particle of the leaf functional number_k at (rho_alpha, rho_beta, sigma_aa, sigma_ab, sigma_bb); the exact-exchange
 * operator of the host is [alpha + beta erfc(omega r12)] / r12 (libxc convention). */
typedef struct aim_ks_xc_definition {
    int32_t version;                       /* 1 */
    int32_t noncollinear;                  /* SPIN_FORM: 0 collinear, 1 noncollinear (generalized or two-component) */
    int32_t exchange_in_two_electron;      /* 1: the host's two_electron term holds J and the exact exchange */
    int32_t n_components;                  /* 1 .. AIM_KS_MAX_COMPONENTS */
    double  exact_exchange[3];             /* alpha (long range), beta (short range minus alpha), omega */
    int32_t component_number[AIM_KS_MAX_COMPONENTS];       /* libxc number of the leaf, 0 for a host kernel without one */
    double  component_coefficient[AIM_KS_MAX_COMPONENTS];
    char    component_name[AIM_KS_MAX_COMPONENTS][48];
    char    name[96];                      /* the host's name for the functional (informational) */
    char    evaluator[96];                 /* what evaluated the energy density (provenance) */
    char    quadrature[192];               /* the host's numerical integration of the semilocal energy (optional) */
    char    unknown_keys[96];              /* keys of the record that aim does not know, comma separated; "" when none */
} aim_ks_xc_definition;

/* The name of a leaf functional that aim evaluates ("XC_GGA_X_B88"), NULL for a number it does not. */
AIM_API const char *aim_ks_component_name(int32_t libxc_number);

/* Energy per particle (hartree) of one leaf functional at the spin densities rho = {rho_alpha, rho_beta} (bohr^-3) and
 * the gradient invariants sigma = {|grad rho_a|^2, grad rho_a . grad rho_b, |grad rho_b|^2} (bohr^-8), with the input
 * thresholds of the libxc reference implementation (a point below a functional's density threshold gives 0).
 * AIM_ERR_UNSUPPORTED for a number that aim does not evaluate, AIM_ERR_ARG for a negative or non-finite input. */
AIM_API int32_t aim_ks_component_eps(int32_t libxc_number, const double rho[2], const double sigma[3], double *eps_out);

/* The semilocal energy density of a definition at that point, sum_k c_k rho eps_k, in hartree per bohr^3. */
AIM_API int32_t aim_ks_definition_energy_density(
    const aim_ks_xc_definition *def, const double rho[2], const double sigma[3], double *e_out);

/* AIM_OK when aim partitions the definition. Otherwise AIM_ERR_UNSUPPORTED, and reason (nullable) receives the
 * name of why: ks_definition_version_unsupported, ks_definition_unknown_key, ks_noncollinear_spinor_functional_unsupported,
 * ks_manifest_exchange_convention_unsupported, ks_range_separated_exchange_not_implemented or
 * ks_component_<number>_not_implemented (HOST_SYNC_SPEC.md, "Kohn-Sham exchange-correlation definition"). */
AIM_API int32_t aim_ks_definition_support(const aim_ks_xc_definition *def, char *reason, size_t reason_cap);

/* Installs the Kohn-Sham model of a definition on a determinant: the determinant exchange of the orbitals scaled
 * by alpha, tier AIM_XC_KS_DFT, and the definition (for the semilocal energy). The handle must be a one-component
 * determinant with integer occupations. AIM_ERR_UNSUPPORTED (nothing changed, the pair density stays as it was) for
 * a definition that aim does not partition or a handle that is not a determinant. */
AIM_API int32_t aim_wfn_set_ks_definition(aim_wfn *wfn, const aim_ks_xc_definition *def);

/* The definition of a Kohn-Sham model handle; AIM_ERR_UNSUPPORTED for any other handle. */
AIM_API int32_t aim_wfn_ks_definition(const aim_wfn *wfn, aim_ks_xc_definition *out);

/* The semilocal exchange-correlation energy density of a Kohn-Sham model handle at a point, hartree per bohr^3, from
 * the occupied orbitals (spin densities and their gradients). AIM_ERR_UNSUPPORTED for another handle. */
AIM_API int32_t aim_wfn_ks_energy_density(const aim_wfn *wfn, const double xyz[3], double *e_out);

/* The semilocal exchange-correlation energy of a Kohn-Sham model handle over all space, by atom-centred quadrature
 * with Becke weights (independent of the basin partition), in hartree; *error_out (nullable) receives the difference
 * between the finest grid and the one before. */
AIM_API int32_t aim_ks_molecular_xc_energy(aim_ctx *ctx, const aim_wfn *wfn, double *exc_out, double *error_out);

/* The semilocal exchange-correlation energy of each zero-flux basin of a Kohn-Sham model handle: exc_out[a] is the integral of
 * the semilocal energy density over the basin of atom a (n_atoms entries, the atoms of the handle), by the adaptive basin
 * integrator that gives the basin energies (the energy channel of a view whose integrand is the semilocal energy density alone),
 * and *sum_out (nullable) their sum, which is the semilocal energy of the molecule within the integration error. Their sum
 * agrees with aim_ks_molecular_xc_energy, which no basin enters, and with the host's exchange_correlation term within the
 * limits of the two quadratures. AIM_ERR_UNSUPPORTED for another handle; AIM_ERR_CONVERGE as aim_integrate_basins. */
AIM_API int32_t aim_ks_basin_xc_energies(aim_ctx *ctx, const aim_wfn *wfn, int32_t n_atoms, double *exc_out, double *sum_out);

/* The limit of a comparison of the semilocal exchange-correlation energy with a host's number, in hartree: both are
 * quadratures. It is the larger of AIM_KS_XC_LIMIT_FLOOR (the precision of a production DFT grid of the hosts, the
 * reference precision of the host's number) and ten times the error estimate of aim's own quadrature. */
#define AIM_KS_XC_LIMIT_FLOOR 1e-4
AIM_API double aim_ks_xc_limit(double quadrature_error);

#ifdef __cplusplus
}
#endif

#endif /* AIM_KS_DFT_H */
