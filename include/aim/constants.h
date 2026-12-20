/*
 * aim/constants.h -- the one definition of every physical constant aim uses
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * Source of the numbers: the 2022 CODATA adjustment,
 *   P. J. Mohr, D. B. Newell, B. N. Taylor, E. Tiesinga, "CODATA recommended values of the fundamental physical
 *   constants: 2022", Rev. Mod. Phys. 97, 025002 (2025), doi:10.1103/RevModPhys.97.025002, arXiv:2409.03787;
 *   digits as listed at https://physics.nist.gov/cuu/Constants/ (the 2022 table). The standard uncertainty, in
 *   the unit of the quantity, is in AIM_CONSTANTS_TABLE at the end of this file.
 *
 * Rules (CONVENTIONS.md Section 3.1):
 *   - A physical constant is defined here and nowhere else. Source files, tools, tests and the manual generator
 *     use these macros; a second copy of a value is a defect (test c_constants scans for them).
 *   - A quantity that a file or a state declares for itself (the speed of light in a wavefunction file, the
 *     masses of a multicomponent state) is read from that state. The values below are aim's own defaults for a
 *     state that declares nothing, and the values of aim's own calculations.
 *   - A published CODATA quantity is copied digit for digit from the table. A conversion that CODATA does not
 *     list is an exact expression of the quantities above it.
 *   - Atomic units are Gaussian Hartree units unless the name carries a unit (_M, _J, _HZ, _FM, ...).
 */

#ifndef AIM_CONSTANTS_H
#define AIM_CONSTANTS_H

/* Stringization of a macro value (default-value text that must follow the number) */
#define AIM_STRINGIFY_(x) #x
#define AIM_STRINGIFY(x)  AIM_STRINGIFY_(x)

/* The CODATA adjustment that the values below come from */
#define AIM_CODATA_EDITION        2022

/* SI defining constants and definitions (exact) */
#define AIM_SI_C_MPS              299792458.0             /* speed of light in vacuum, m/s */
#define AIM_SI_H_JS               6.62607015e-34          /* Planck constant, J s */
#define AIM_SI_E_C                1.602176634e-19         /* elementary charge, C */
#define AIM_SI_KB_JK              1.380649e-23            /* Boltzmann constant, J/K */
#define AIM_SI_NA_PER_MOL         6.02214076e23           /* Avogadro constant, 1/mol */
#define AIM_CAL_J                 4.184                   /* thermochemical calorie, J */

/* Fine-structure constant and speed of light in atomic units */
#define AIM_ALPHA_INV             137.035999177           /* 1 / alpha */
#define AIM_C_AU                  AIM_ALPHA_INV           /* c in atomic units */
#define AIM_LAMBDA_COMPTON_AU     (1.0 / AIM_C_AU)        /* alpha * a_0 = 1 / c */

/* Atomic units of length, energy, mass and time in SI */
#define AIM_A0_M                  5.29177210544e-11       /* Bohr radius, m */
#define AIM_EH_J                  4.3597447222060e-18     /* Hartree energy, J */
#define AIM_ME_KG                 9.1093837139e-31        /* electron mass, kg */
#define AIM_AU_TIME_S             2.4188843265864e-17     /* hbar / E_h, s */
#define AIM_AU_DIPOLE_CM          8.4783536198e-30        /* e a_0, C m */
#define AIM_AU_BFIELD_T           2.35051757077e5         /* hbar / (e a_0^2), T */

/* Particle masses in electron masses (nuclear masses are bare-nucleus masses) */
#define AIM_M_PROTON_AU           1836.152673426
#define AIM_M_DEUTERON_AU         3670.482967655
#define AIM_M_TRITON_AU           5496.92153551
#define AIM_M_HELION_AU           5495.88527984
#define AIM_M_ALPHA_AU            7294.29954171
#define AIM_U_M_PROTON_AU         3.2e-8
#define AIM_U_M_DEUTERON_AU       6.3e-8
#define AIM_U_M_TRITON_AU         2.1e-7
#define AIM_U_M_HELION_AU         1.6e-7
#define AIM_U_M_ALPHA_AU          1.7e-7
#define AIM_M_MUON_AU             206.7682827
#define AIM_ME_U                  5.485799090441e-4       /* electron mass in atomic mass units */
#define AIM_U_ME_U                9.7e-15                /* standard uncertainty of electron mass in u */
#define AIM_AMU_AU                (1.0 / AIM_ME_U)        /* atomic mass unit in electron masses */

/* g-factors; the electron value is the magnitude |g_e| (CODATA lists it negative) */
#define AIM_G_ELECTRON            2.00231930436092
#define AIM_G_PROTON              5.5856946893
#define AIM_G_DEUTERON            0.8574382335
#define AIM_G_TRITON              5.957924930
#define AIM_G_HELION              (-4.2552506995)

/* Magnetons */
#define AIM_MU_B_JT               9.2740100657e-24        /* Bohr magneton, J/T */
#define AIM_MU_N_JT               5.0507837393e-27        /* nuclear magneton, J/T */
#define AIM_MU_N_OVER_H_MHZ_T     7.6225932188            /* nuclear magneton / h, MHz/T */

/* Root-mean-square nuclear charge radii, fm */
#define AIM_R_PROTON_FM           0.84075
#define AIM_R_DEUTERON_FM         2.12778

/* Hartree energy in other units */
#define AIM_HARTREE_TO_EV         27.211386245981
#define AIM_HARTREE_TO_HZ         6.5796839204999e15
#define AIM_HARTREE_TO_MHZ        (AIM_HARTREE_TO_HZ * 1.0e-6)
#define AIM_HARTREE_TO_KHZ        (AIM_HARTREE_TO_HZ * 1.0e-3)
#define AIM_HARTREE_TO_PER_M      2.1947463136314e7       /* Hartree energy / (h c), 1/m */
#define AIM_HARTREE_TO_CM1        (AIM_HARTREE_TO_PER_M * 1.0e-2)
#define AIM_HARTREE_TO_K          3.1577502480398e5       /* Hartree energy / k_B, K */
#define AIM_HARTREE_TO_KJMOL      (AIM_EH_J * AIM_SI_NA_PER_MOL * 1.0e-3)
#define AIM_HARTREE_TO_KCALMOL    (AIM_HARTREE_TO_KJMOL / AIM_CAL_J)
#define AIM_RYDBERG_HZ            3.2898419602500e15      /* Rydberg constant times c, Hz */
#define AIM_CM1_TO_MHZ            29979.2458              /* c in cm/us (exact) */

/* Atomic unit of time, dipole moment */
#define AIM_FS_PER_AU             (AIM_AU_TIME_S * 1.0e15)
#define AIM_DEBYE_CM              (1.0e-21 / AIM_SI_C_MPS) /* debye, C m (exact) */
#define AIM_DEBYE_PER_AU          (AIM_AU_DIPOLE_CM / AIM_DEBYE_CM)

/* Length conversions */
#define AIM_BOHR_TO_ANGSTROM      (AIM_A0_M * 1.0e10)
#define AIM_ANGSTROM_TO_BOHR      (1.0 / AIM_BOHR_TO_ANGSTROM)
#define AIM_FM_TO_BOHR            (1.0e-15 / AIM_A0_M)
#define AIM_R_PROTON_BOHR         (AIM_R_PROTON_FM * AIM_FM_TO_BOHR)
#define AIM_R_DEUTERON_BOHR       (AIM_R_DEUTERON_FM * AIM_FM_TO_BOHR)

/*
 * The table of record: X(macro, symbol, unit, kind, standard uncertainty in that unit).
 * kind 0: exact (SI definition); kind 1: adjusted CODATA quantity; kind 2: derived (an exact expression of
 * rows above it; no independent uncertainty, listed as 0). A consumer expands the macro name through its own X,
 * for example { #m, (double)(m), symbol, unit, kind, u }; the manual generator and test c_constants do.
 * The table is written as two macros, joined at the end, only so that no logical source line is longer than the 4095
 * characters that ISO C17 (5.2.4.1) guarantees every implementation.
 */
#define AIM_CONSTANTS_TABLE_1(X)                                                                            \
    X(AIM_SI_C_MPS,           "c",                              "m s^-1",        0, 0.0)                    \
    X(AIM_SI_H_JS,            "h",                              "J s",           0, 0.0)                    \
    X(AIM_SI_E_C,             "e",                              "C",             0, 0.0)                    \
    X(AIM_SI_KB_JK,           "k_B",                            "J K^-1",        0, 0.0)                    \
    X(AIM_SI_NA_PER_MOL,      "N_A",                            "mol^-1",        0, 0.0)                    \
    X(AIM_CAL_J,              "thermochemical calorie",         "J",             0, 0.0)                    \
    X(AIM_ALPHA_INV,          "1/alpha = c in atomic units",    "1",             1, 2.1e-8)                 \
    X(AIM_A0_M,               "a_0",                            "m",             1, 8.2e-21)                \
    X(AIM_EH_J,               "E_h",                            "J",             1, 4.8e-30)                \
    X(AIM_ME_KG,              "m_e",                            "kg",            1, 2.8e-40)                \
    X(AIM_AU_TIME_S,          "hbar/E_h",                       "s",             1, 2.6e-29)                \
    X(AIM_AU_DIPOLE_CM,       "e a_0",                          "C m",           1, 1.3e-39)                \
    X(AIM_AU_BFIELD_T,        "hbar/(e a_0^2)",                 "T",             1, 7.3e-5)                 \
    X(AIM_M_PROTON_AU,        "m_p/m_e",                        "1",             1, AIM_U_M_PROTON_AU)       \
    X(AIM_M_DEUTERON_AU,      "m_d/m_e",                        "1",             1, AIM_U_M_DEUTERON_AU)     \
    X(AIM_M_TRITON_AU,        "m_t/m_e",                        "1",             1, AIM_U_M_TRITON_AU)       \
    X(AIM_M_HELION_AU,        "m_h/m_e (helion)",               "1",             1, AIM_U_M_HELION_AU)        \
    X(AIM_M_ALPHA_AU,         "m_alpha/m_e",                    "1",             1, AIM_U_M_ALPHA_AU)         \
    X(AIM_M_MUON_AU,          "m_mu/m_e",                       "1",             1, 4.6e-6)                 \
    X(AIM_ME_U,               "m_e in u",                       "u",             1, AIM_U_ME_U)              \
    X(AIM_AMU_AU,             "u/m_e",                          "1",             2, 0.0)                    \
    X(AIM_G_ELECTRON,         "g_e, magnitude",                 "1",             1, 3.6e-13)                \
    X(AIM_G_PROTON,           "g_p",                            "1",             1, 1.6e-9)                 \
    X(AIM_G_DEUTERON,         "g_d",                            "1",             1, 2.2e-9)                 \
    X(AIM_G_TRITON,           "g_t",                            "1",             1, 1.2e-8)                 \
    X(AIM_G_HELION,           "g_h (3He nucleus)",              "1",             1, 3.4e-9)                 \
    X(AIM_MU_B_JT,            "mu_B",                           "J T^-1",        1, 2.9e-33)                \
    X(AIM_MU_N_JT,            "mu_N",                           "J T^-1",        1, 1.6e-36)                \
    X(AIM_MU_N_OVER_H_MHZ_T,  "mu_N/h",                         "MHz T^-1",      1, 2.4e-9)                 \
    X(AIM_R_PROTON_FM,        "r_p (rms charge radius)",        "fm",            1, 6.4e-4)                 \
    X(AIM_R_DEUTERON_FM,      "r_d (rms charge radius)",        "fm",            1, 2.7e-4)
#define AIM_CONSTANTS_TABLE_2(X)                                                                            \
    X(AIM_HARTREE_TO_EV,      "E_h in eV",                      "eV",            1, 3.0e-11)                \
    X(AIM_HARTREE_TO_HZ,      "E_h/h",                          "Hz",            1, 7.2e3)                  \
    X(AIM_HARTREE_TO_MHZ,     "E_h/h",                          "MHz",           2, 0.0)                    \
    X(AIM_HARTREE_TO_KHZ,     "E_h/h",                          "kHz",           2, 0.0)                    \
    X(AIM_HARTREE_TO_PER_M,   "E_h/(h c)",                      "m^-1",          1, 2.4e-5)                 \
    X(AIM_HARTREE_TO_CM1,     "E_h/(h c)",                      "cm^-1",         2, 0.0)                    \
    X(AIM_HARTREE_TO_K,       "E_h/k_B",                        "K",             1, 3.4e-7)                 \
    X(AIM_HARTREE_TO_KJMOL,   "E_h N_A",                        "kJ mol^-1",     2, 0.0)                    \
    X(AIM_HARTREE_TO_KCALMOL, "E_h N_A / calorie",              "kcal mol^-1",   2, 0.0)                    \
    X(AIM_RYDBERG_HZ,         "R_inf c",                        "Hz",            1, 3.6e3)                  \
    X(AIM_CM1_TO_MHZ,         "c",                              "MHz per cm^-1", 0, 0.0)                    \
    X(AIM_FS_PER_AU,          "atomic unit of time",            "fs",            2, 0.0)                    \
    X(AIM_DEBYE_CM,           "debye",                          "C m",           0, 0.0)                    \
    X(AIM_DEBYE_PER_AU,       "e a_0 in debye",                 "D",             2, 0.0)                    \
    X(AIM_BOHR_TO_ANGSTROM,   "a_0 in angstrom",                "angstrom",      2, 0.0)                    \
    X(AIM_ANGSTROM_TO_BOHR,   "angstrom in a_0",                "bohr",          2, 0.0)                    \
    X(AIM_FM_TO_BOHR,         "fm in a_0",                      "bohr",          2, 0.0)                    \
    X(AIM_R_PROTON_BOHR,      "r_p",                            "bohr",          2, 0.0)                    \
    X(AIM_R_DEUTERON_BOHR,    "r_d",                            "bohr",          2, 0.0)
#define AIM_CONSTANTS_TABLE(X) AIM_CONSTANTS_TABLE_1(X) AIM_CONSTANTS_TABLE_2(X)

#endif /* AIM_CONSTANTS_H */
