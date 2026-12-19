/*
 * aim/constants.h -- the one definition of every physical constant aim uses
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * Rules (CONVENTIONS.md Section 3.1):
 *   - A physical constant is defined here and nowhere else. Source files, tools, tests and the manual
 *     generator refer to these macros; a second copy of a value is a defect.
 *   - A quantity that a source file or a state declares for itself (the speed of light in a wavefunction
 *     file, the masses of a multicomponent state) is read from that state. The values below are aim's own
 *     defaults for a state that declares nothing.
 *   - Unit systems: Gaussian Hartree atomic units, unless the name says otherwise.
 */

#ifndef AIM_CONSTANTS_H
#define AIM_CONSTANTS_H

/* Stringization of a macro value (for default-value text that must follow the number) */
#define AIM_STRINGIFY_(x) #x
#define AIM_STRINGIFY(x)  AIM_STRINGIFY_(x)

/* The CODATA adjustment that the values below come from */
#define AIM_CODATA_EDITION        2018

/* SI defining constants (exact) */
#define AIM_SI_C_MPS              299792458.0             /* speed of light in vacuum, m/s */
#define AIM_SI_H_JS               6.62607015e-34          /* Planck constant, J s */

/* Fine-structure constant and speed of light in atomic units */
#define AIM_ALPHA_INV             137.035999084           /* 1 / alpha */
#define AIM_C_AU                  AIM_ALPHA_INV           /* c in atomic units */
#define AIM_LAMBDA_COMPTON_AU     (1.0 / AIM_C_AU)        /* alpha * a_0 = 1 / c */

/* Atomic units of length and energy in SI */
#define AIM_A0_M                  5.29177210903e-11       /* Bohr radius, m */
#define AIM_EH_J                  4.3597447222071e-18     /* Hartree energy, J */

/* Particle masses in electron masses (nuclear masses are bare-nucleus masses) */
#define AIM_M_PROTON_AU           1836.15267343
#define AIM_M_DEUTERON_AU         3670.48296788
#define AIM_M_TRITON_AU           5496.92153573
#define AIM_M_MUON_AU             206.7682830
#define AIM_AMU_AU                1822.888486209          /* atomic mass unit in electron masses */

/* g-factors; the electron value is the magnitude |g_e| */
#define AIM_G_ELECTRON            2.00231930436256
#define AIM_G_PROTON              5.5856946893
#define AIM_G_DEUTERON            0.8574382338
#define AIM_G_HELION              (-4.255250615)

/* Magnetons */
#define AIM_MU_B_JT               9.2740100783e-24        /* Bohr magneton, J/T */
#define AIM_MU_N_JT               5.0507837461e-27        /* nuclear magneton, J/T */
#define AIM_MU_N_OVER_H_MHZ_T     7.6225932291            /* nuclear magneton / h, MHz/T */

/* Root-mean-square nuclear charge radii, fm */
#define AIM_R_PROTON_FM           0.8414
#define AIM_R_DEUTERON_FM         2.12799

/* Hartree energy in frequency units */
#define AIM_HARTREE_TO_HZ         6.579683920502e15
#define AIM_HARTREE_TO_MHZ        (AIM_HARTREE_TO_HZ * 1.0e-6)
#define AIM_HARTREE_TO_KHZ        (AIM_HARTREE_TO_HZ * 1.0e-3)
#define AIM_HARTREE_TO_PER_M      2.194746313632e7        /* Hartree energy / (h c), 1/m */
#define AIM_HARTREE_TO_CM1        (AIM_HARTREE_TO_PER_M * 1.0e-2)
#define AIM_CM1_TO_MHZ            29979.2458              /* c in cm/us (exact) */

/* Atomic unit of time */
#define AIM_FS_PER_AU             0.024188843265857

/* Length conversions */
#define AIM_BOHR_TO_ANGSTROM      (AIM_A0_M * 1.0e10)
#define AIM_ANGSTROM_TO_BOHR      (1.0 / AIM_BOHR_TO_ANGSTROM)
#define AIM_FM_TO_BOHR            (1.0e-15 / AIM_A0_M)
#define AIM_R_PROTON_BOHR         (AIM_R_PROTON_FM * AIM_FM_TO_BOHR)
#define AIM_R_DEUTERON_BOHR       (AIM_R_DEUTERON_FM * AIM_FM_TO_BOHR)

#endif /* AIM_CONSTANTS_H */
