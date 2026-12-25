/* Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include <stdio.h>
#include <stdlib.h>

static const char gemini_index[] =
    "# AIM | Atoms in Molecules\n\n"
    "ecbrown/aim is an ISO C17 library for real-space partitioning of quantum "
    "states and the calculation of atomic and interatomic properties.\n\n"
    "=> guide.gmi Read the AIM text guide\n"
    "=> https://ericcbrown.com/aim/playground.html Analyze WFX or WFN in your browser\n"
    "=> https://github.com/ecbrown/aim/tree/v1.2.0 Public source (v1.2.0)\n"
    "=> https://github.com/ecbrown/aim/blob/v1.2.0/docs/qc-contributing.md QC contributor guide\n"
    "=> https://ericcbrown.com/aim/manual/ Illustrated manual\n"
    "=> https://ftp.ericcbrown.com/pub/aim/latest/zoo/aim/tests/ AIM Test Zoo\n";

static const char gopher_index[] =
    "iAIM | Atoms in Molecules\t\n"
    "iecbrown/aim is an ISO C17 library for real-space partitioning of quantum\t\n"
    "istates and the calculation of atomic and interatomic properties.\t\n"
    "0Read the AIM text guide\t/aim/guide.txt\n"
    "hAnalyze WFX or WFN in your browser\tURL:https://ericcbrown.com/aim/playground.html\t"
    "gopher.ericcbrown.com\t70\n"
    "hPublic source (v1.2.0)\tURL:https://github.com/ecbrown/aim/tree/v1.2.0\t"
    "gopher.ericcbrown.com\t70\n"
    "hQC contributor guide\tURL:https://github.com/ecbrown/aim/blob/v1.2.0/docs/qc-contributing.md\t"
    "gopher.ericcbrown.com\t70\n"
    "hIllustrated manual\tURL:https://ericcbrown.com/aim/manual/\t"
    "gopher.ericcbrown.com\t70\n"
    "hAIM Test Zoo\tURL:https://ftp.ericcbrown.com/pub/aim/latest/zoo/aim/tests/\t"
    "gopher.ericcbrown.com\t70\n";

static const char guide[] =
    "## Build and call AIM\n\n"
    "Build `aim` out of source with a C17 compiler. Use the hosted aim.c and\n"
    "aim.h files when calling AIM from inside a quantum chemistry program.\n"
    "The core works with the platform C and math libraries. Hosted calls use\n"
    "the C ABI, including from C++, Fortran through ISO_C_BINDING, and script\n"
    "bindings. The optional BLAS and HDF5 integrations add accelerated\n"
    "arithmetic and file interchange.\n\n"
    "## Find atoms from the field\n\n"
    "Follow the gradient of the selector toward an attractor. Starting points\n"
    "that reach the same attractor form a basin. At a smooth spatial boundary,\n"
    "the gradient runs along the boundary and has zero normal flux. For a\n"
    "stationary nonrelativistic electronic problem the selector can be the\n"
    "electron density. The four-component electronic density includes both\n"
    "the large and small spinor components. Joint and spacetime analyses\n"
    "select the fields and density matrices required for their regime.\n\n"
    "## Follow molecular assembly\n\n"
    "Identify the atomic or ionic terms at large separation, then follow the\n"
    "states as the fragments approach. If the preparation treats all members\n"
    "of an exactly degenerate multiplet equally, an equal-weight ensemble\n"
    "restores the symmetry of that multiplet. Combine its state RDMs before\n"
    "constructing the selector. Use the RDMs of that same state or ensemble\n"
    "for regional observables, including pair contributions.\n\n"
    "## Use AIM with a QC program\n\n"
    "The program guides describe the applicable input-deck options for WFX\n"
    "export, AIM-H5 export, and hosted analysis. Planned feedback will let\n"
    "a host use regional orbital overlaps to guide a GASSCF active space.\n"
    "Compatible molecular WFX exports are also usable in AIMAll, critic2,\n"
    "and Multiwfn. Keep the native archive for state identity, RDMs, and\n"
    "fields needed by a more detailed analysis.\n\n"
    "AIM 1.2.0 completes all four corners of the selector square (rho,\n"
    "Gamma_MC, J^0, Gamma_MC^rel) as working static and response physics,\n"
    "adding canonical multicomponent basin interaction energies, the\n"
    "walled-off MC-IQA comparator, the fast exact four-component field\n"
    "engine with certified axial-meridian cubature, magnetic CP-SA-GASSCF\n"
    "with London orbitals, Ky-Fan ensemble GASSCF convergence (D3h CH3),\n"
    "polyatomic DIRAC-NEO water and HCN fixtures, and a Molden importer\n"
    "with convention guard. It builds on AIM 1.1.0/1.1.1's ChronusQ host\n"
    "qualification, canonical scalar and four-component BIE, native\n"
    "integral/libcint and finite-basis atomic/FCI controls, full spatial\n"
    "and supported double-group symmetry, and macOS portability. Full\n"
    "relativistic atomic spectra, adaptive nuclear packet/EM/spacetime,\n"
    "and advanced sparse linear-scaling QC remain separate research\n"
    "milestones. The other QC program bridges remain previews pending\n"
    "their own qualification.\n"
    "The contributor guide gives the clean-checkout commands.\n"
    "CASSCF is the case with one active subspace and full configuration\n"
    "interaction within it. Keep the state and native molecular result so\n"
    "the independent AIM result and the basin sum can both be checked.\n\n"
    "AIM is free software under MIT. Text and figures are CC BY 4.0, Eric C. Brown.\n";

static int write_page(const char *path, const char *header, const char *body)
{
    FILE *out = fopen(path, "w");
    if (!out) {
        perror(path);
        return 0;
    }
    const int written = fputs(header, out) != EOF && fputs(body, out) != EOF;
    const int closed = fclose(out) == 0;
    if (!written || !closed) {
        fprintf(stderr, "Could not write %s\n", path);
        return 0;
    }
    return 1;
}

int main(int argc, char **argv)
{
    if (argc != 5) {
        fputs("usage: aim_text_site_gen index.gmi guide.gmi gophermap guide.txt\n", stderr);
        return EXIT_FAILURE;
    }
    if (!write_page(argv[1], gemini_index, "") ||
        !write_page(argv[2], "# AIM text guide\n\n", guide) ||
        !write_page(argv[3], gopher_index, "") ||
        !write_page(argv[4], "AIM text guide\n==============\n\n", guide)) {
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
