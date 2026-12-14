(* ::Package:: *)
(* Copyright (C) 2026 Eric Brown *)
(*
 * AIMC.wl — Stack 3: Wolfram Language 15 ForeignFunctionLoad C17 Bridge
 *
 * Calls the compiled ISO C17 library libaim.{so,dylib,dll} directly through
 * the public include/aim.h ABI using fixed-width CInt32 / CInt64 / CDouble
 * FFI descriptors (cross-platform across Windows x64, Linux, macOS, and BSD).
 * Zero Wolfram SDK headers exist inside aim.c.
 *
 * SPDX-License-Identifier: MIT
 *)

BeginPackage["AIMC`"];

aimCLoadLibrary::usage = "aimCLoadLibrary[libPath] binds all public aim.h C17 functions via ForeignFunctionLoad.";
aimCEvalWFXDensityBatch::usage = "aimCEvalWFXDensityBatch[path, stateOrdinal, densityKind, pts, derivOrder, needKin, backend, nThreads] loads, evaluates, and releases an explicitly selected WFX state. densityKind is 1 or \"CI_UNRELAXED\" (1), or 2 or \"ZVEC_RELAXED\" (2); the result reports the selected file-local state identity.";
aimCEvalWFX4CDensityBatch::usage = "aimCEvalWFX4CDensityBatch[path, stateOrdinal, densityKind, pts, derivOrder] loads the exact four-component WFX <KRDM Block> selected by its positive file-local ordinal and case-sensitive densityKind token, evaluates J^0 and requested analytic Cartesian jets at pts in bohr, and releases the handle. The result reports the selected identity and any matching native COSCI provenance.";
aimCWFX4CDensityGetRDM::usage = "aimCWFX4CDensityGetRDM[path, stateOrdinal, densityKind] loads the four-component WFX state selected as in aimCEvalWFX4CDensityBatch, queries n and copies the state's spinor 1-RDM with aim_wfx_4c_density_get_rdm, and releases the handle. The result reports the selected identity and gives nSpinors and the matrices re and im (n x n, element (i, j) of the file's <Real Part> and <Imag Part> at row i, column j, spinors in the file's order).";
aimCStateCheckRDM::usage = "aimCStateCheckRDM[nSpinors, wfxRe, wfxIm, nativeForm, nativeRe, nativeIm, controlRe, controlIm, tolerance] calls aim_state_check_rdm in libaim with the arguments of aimStateCheckRDM (matrices as rank-2 arrays or flat row-major lists; None for a null pointer) and returns the fields of aim_state_rdm_report as an Association in the C order. The wrapper checks only what C cannot see, the sizes of the arrays; every other invalid input is passed on, and C refuses it with a Failure tagged CStateCheckRDMError that carries the status code. Indeterminate and +-Infinity entries are passed as NaN and +-Inf, so that the C check refuses them.";
aimCStateCheckSpectral::usage = "aimCStateCheckSpectral[n, nSupport, dRe, dIm, vRe, vIm, occupations, occupationBound, nWeights, weights] calls aim_state_check_spectral in libaim with the arguments of aimStateCheckSpectral (weights may be None, which is a null pointer) and returns the fields of aim_state_spectral_report as an Association in the C order. The wrapper checks only the sizes of the arrays; C refuses every other invalid input, with a Failure tagged CStateCheckSpectralError that carries the status code. Indeterminate and +-Infinity entries are passed as NaN and +-Inf, so that the C check refuses them.";
aimCMultipoleApproxDensityEval::usage = "aimCMultipoleApproxDensityEval[spec, lmax, pts, derivOrder, options, backend, nThreads] builds the multipole approximate density of a spec with aim_multipole_approx_density_build_wfn in libaim (lmax 0..8; options is an Association with the optional keys \"rhoFloor\", \"boxMargin\" and \"ratio\", each 0 for the default of aim_multipole_approx_density_options), evaluates it with aim_multipole_approx_density_eval at the points pts and releases it. The result is a list of Associations with the keys rho, grad and hess (order 0, 1 or 2), as aimMultipoleApproxDensityEval gives them. A build that C refuses gives a Failure tagged CMultipoleApproxDensityBuildError that carries the status code.";
aimCStateCheckSCF::usage = "aimCStateCheckSCF[nPairs, nLarge, nSmall, nProbes, wfxOccupations, nativeOccupations, wfxEnergies, nativeEnergies, wfxLarge, nativeLarge, wfxSmall, nativeSmall, largeValues, smallValues, tolerances] calls aim_state_check_scf in libaim with the arguments of aimStateCheckSCF (arrays as nested arrays or flat row-major lists; tolerances None for a null pointer, a list of the seven values, or an Association with their keys) and returns the fields of aim_state_scf_report as an Association in the C order. The wrapper checks only what C cannot see, the sizes of the arrays and the form of tolerances; every other invalid input is passed on, and C refuses it with a Failure tagged CStateCheckSCFError that carries the status code. Indeterminate and +-Infinity entries are passed as NaN and +-Inf, so that the C check refuses them.";
aimCVersion::usage = "aimCVersion[] calls aim_version_{major,minor,patch} in libaim.";
aimCLinalgTier::usage = "aimCLinalgTier[] calls aim_linalg_tier in libaim.";
aimCShellNComp::usage = "aimCShellNComp[l, cart] calls aim_shell_ncomp in libaim.";
aimCKeithTypeToLXYZ::usage = "aimCKeithTypeToLXYZ[ptype] calls aim_keith_type_to_lxyz in libaim.";
aimCLXYZToKeithType::usage = "aimCLXYZToKeithType[{lx, ly, lz}] calls aim_lxyz_to_keith_type in libaim.";
aimCBoysBatch::usage = "aimCBoysBatch[mMax, tList] calls aim_boys_batch in libaim.";
aimCMDInt1e::usage = "aimCMDInt1e[spec] evaluates analytical McMurchie-Davidson S, T, and V_nuc matrices via libaim.";
aimCEvalDensityBatch::usage = "aimCEvalDensityBatch[spec, pts, derivOrder, needKin, backend, nThreads] evaluates rho, grad, hess, lap, G, K, and L via libaim.";
aimCSearchCriticalPoints::usage = "aimCSearchCriticalPoints[spec, rhoFloor, boxMargin, maxRounds, maxCPs, backend, nThreads] calls aim_search_critical_points_flat in libaim: a sampled critical-point search with its Poincare-Hopf sum as computed (no Wolfram-native mirror).";
aimCSearchCriticalPointsMultipoleApproxDensity::usage = "aimCSearchCriticalPointsMultipoleApproxDensity[spec, lmax, rhoFloor, boxMargin, maxRounds, maxCPs, backend, nThreads] calls aim_search_critical_points_multipole_approx_density in libaim: the critical-point search seeded by the multipole approximate density (aimMultipoleApproxDensityBuild is the native multipole approximate density; the search driver has no native mirror, as the exact search has none). It returns the status of the search, its points as aimCSearchCriticalPoints gives them, the search report and the report of the multipole approximate density (whether it was used, the fallback and its reason, the pairs, the counts of density calls of each phase, the sampled errors).";
aimCCertifyCriticalPoint::usage = "aimCCertifyCriticalPoint[spec, seedXYZ, halfWidth] calls aim_certify_cp_flat in libaim.";
aimCSymmetricInertia::usage = "aimCSymmetricInertia[a, err, tol] calls aim_symmetric_inertia in libaim.";
aimCSpacetimeSylvester4D::usage = "aimCSpacetimeSylvester4D[hess4x4, eigTol] calls aim_spacetime_sylvester_4d in libaim.";
aimCEvalMaxwellFieldsBatch::usage = "aimCEvalMaxwellFieldsBatch[spec, pts, puncturedAtomA, backend, nThreads] calls aim_eval_maxwell_fields_batch in libaim.";
aimCRayBasinIntegrals::usage = "aimCRayBasinIntegrals[spec, atom, dir, tolN, tolE, computeIQA] calls aim_ray_basin_integrals.";
aimCIntegrateAtomAdaptive::usage = "aimCIntegrateAtomAdaptive[spec, atom, nTheta, nPhi, tolN, tolE, maxRays, computeIQA, backend, nThreads] calls aim_integrate_atom_adaptive_flat.";
aimCIntegrateAttractorBasin::usage = "aimCIntegrateAttractorBasin[spec, attractorXYZ, target, nTheta, nPhi, tolN, maxRays, backend, nThreads] calls the C17 Biegler–König default aim_integrate_attractor_basin_flat; an eligible whole-molecule failure may use the flagged legacy ray fallback.";
aimCIntegrateAttractorBasinRay::usage = "aimCIntegrateAttractorBasinRay[spec, attractorXYZ, target, nTheta, nPhi, tolN, maxRays, backend, nThreads] calls aim_integrate_attractor_basin_ray_flat for parity with the native Wolfram legacy ray integrator.";
aimCIntegrateDensityBasins::usage = "aimCIntegrateDensityBasins[spec, nTheta, nPhi, tolN, maxRays, maxBasins, backend, nThreads] calls the C17 Biegler–König default aim_integrate_density_basins_flat, which may use its flagged legacy ray fallback: one basin per maximum listed by the sampled critical-point search, with no completeness guarantee (no Wolfram-native mirror).";
aimCIntegrateDensityBasinsFlowSym::usage = "aimCIntegrateDensityBasinsFlowSym[spec, symMode, maxBasins, backend, nThreads, cpOptions, flowOptions] calls aim_integrate_density_basins_flow_sym (C1 or MAXIMAL); returns the started-representative count and documents inherited diagnostics for projected partner rows. MAXIMAL requires the C exact signed-coordinate certificate and may fall back to C1. No Wolfram-native BK flow/symmetry implementation is provided.";
aimCIntegrateBasins::usage = "aimCIntegrateBasins[spec, nTheta, nPhi, nRad, computeIQA, backend, nThreads] calls aim_integrate_basins_flat in libaim.";
aimCIASGaussMaxwellZeroODE::usage = "aimCIASGaussMaxwellZeroODE[spec, atomCup, atomOther, rBallBohr, nCheb, mFourier, backend, nThreads] calls aim_ias_gauss_maxwell_zero_ode_flat in libaim.";
aimCIntegrateBasinsZeroODE::usage = "aimCIntegrateBasinsZeroODE[spec, nTheta, nPhi, nRad, computeIQA, backend, nThreads] calls aim_integrate_basins_zero_ode_flat, the compatibility entry point for ordinary steepest-ascent basin integration in libaim.";
aimCCrystalAudit::usage = "aimCCrystalAudit[kind, aBohr, nkMP] solves BCC Li or Rock-Salt LiH via libaim and returns zero-flux, torus topology (Indeterminate where libaim refuses it: the cubic group must map the lattice, the atoms and the k set with its weights and band occupations onto themselves), and Symmetry == C1 cell populations; a Failure tagged CCrystalRefused where libaim refuses the cell: an aBohr that is not positive, or one whose lattice sums would be cut short (no default cell replaces it).";
aimCDyadicWittRoundTrip::usage = "aimCDyadicWittRoundTrip[mat3x3] embeds a 3x3 dyadic into G_{4,4,0} Witt bivectors and recovers it via libaim.";
aimCMaxwellFaradayStress44::usage = "aimCMaxwellFaradayStress44[eVec3, bVec3, cAU] calls aim_maxwell_faraday_stress44 in libaim. The stressDyadic result is traction stress sigma_ij, with outward field momentum flux T_EM^ij = -sigma_ij.";
aimCCovariantDipole44::usage = "aimCCovariantDipole44[dRaw3, qNet, shiftY3] calls aim_covariant_dipole44 in libaim.";
aimCDiracPolarMTH::usage = "aimCDiracPolarMTH[spinorEven8] calls aim_dirac_polar_mth in libaim.";
aimCComptonErfCoulomb::usage = "aimCComptonErfCoulomb[r, lambdaC] calls aim_compton_erf_coulomb in libaim.";
aimCH2pLChemMaxDiag::usage = "aimCH2pLChemMaxDiag[paramsAssoc] calls aim_h2p_lchem_max_diag_flat in libaim.";
aimCH2pLChemMax::usage = "aimCH2pLChemMax[paramsAssoc] calls aim_h2p_lchem_max_flat in libaim.";

aimCWfnHandle::usage = "aimCWfnHandle[id] is a live libaim wavefunction handle made by aimCLoadWfn or aimCCreateWfn. Every aimC* call that takes a spec Association also takes a handle. Release it with aimCDestroyWfn.";
aimCLoadWfn::usage = "aimCLoadWfn[path] loads a classic .wfn, Wide-WFN or .wfx / AIM-WFX-3.0 file with aim_wfn_load_file and gives a handle, or Failure with the C status in \"Code\".";
aimCCreateWfn::usage = "aimCCreateWfn[spec] makes a persistent handle from a spec Association with aim_wfn_create_gto.";
aimCDestroyWfn::usage = "aimCDestroyWfn[handle] releases the handle; later use of it gives Failure.";
aimCWithWfn::usage = "aimCWithWfn[path, f] loads the file, and aimCWithWfn[spec, f] makes a handle from the spec; each applies f to the handle and releases it afterwards, also on abort. A handle that the caller made is not accepted: the caller releases it with aimCDestroyWfn.";
aimCWfnInfo::usage = "aimCWfnInfo[source] gives atom, AO and electron counts, nuclear charges and coordinates, the pair-density (XC) tier and, for a loaded file, the format, orthonormality error and permutation repair flag.";
aimCXCInfo::usage = "aimCXCInfo[source] calls aim_wfn_xc_info.";
aimCSetRHFExchangeCumulant::usage = "aimCSetRHFExchangeCumulant[handle] calls aim_wfn_set_rhf_exchange_cumulant and gives its status.";
aimCSet1eExactCumulant::usage = "aimCSet1eExactCumulant[handle] calls aim_wfn_set_1e_exact_cumulant and gives its status.";
aimCSetCumulantModes::usage = "aimCSetCumulantModes[handle, {<|\"lambda\" -> l, \"aoMat\" -> m|>, ...}] calls aim_wfn_set_cumulant_modes and gives its status; {} asks for Hartree only.";
aimCSetActive2RDM::usage = "aimCSetActive2RDM[handle, <|\"nInact\", \"inactIdx\" (0-based, Automatic), \"nAct\", \"actIdx\", \"refMOs\" (None), \"rdm1\" (nAct x nAct), \"rdm2\" (nAct^4, chemist order)|>] calls aim_wfn_set_active_2rdm and gives its status.";
aimCSetXCMetadata::usage = "aimCSetXCMetadata[handle, tier, truncResidual, lambdaC] calls aim_wfn_set_xc_metadata and gives its status.";
aimCWriteWideWfn::usage = "aimCWriteWideWfn[source, path] calls aim_wfn_write_wide_wfn and gives its status.";
aimCWriteWFX3::usage = "aimCWriteWFX3[source, path] calls aim_wfn_write_wfx3 and gives its status.";
aimCHasHDF5::usage = "aimCHasHDF5[] returns True if libaim was built with HDF5 support (aim_h5 v1.0), False otherwise.";
aimCIsH5File::usage = "aimCIsH5File[path] returns True if path is a valid aim_h5 HDF5 file, False otherwise.";
aimCWfxToH5::usage = "aimCWfxToH5[wfxPath, h5Path] converts a .wfx/.wfn file into the 0-based aim_h5 v1.0 HDF5 format.";
aimCH5ToWfx::usage = "aimCH5ToWfx[h5Path, wfxPath] converts an aim_h5 v1.0 HDF5 file back to AIM-WFX-3.0.";
aimCH5PopulateMDIntegrals::usage = "aimCH5PopulateMDIntegrals[source, h5Path, include2e, asSparseCOO, tau] writes exact 1e/2e McMurchie-Davidson integrals into /integrals of an .aimh5 file.";
aimCH5ReadCoreEnergy::usage = "aimCH5ReadCoreEnergy[h5Path] reads /integrals/core_energy_hartree from an .aimh5 file.";
aimCH5ReadInt1eMatrix::usage = "aimCH5ReadInt1eMatrix[h5Path, name] reads a 1e integral matrix/tensor from /integrals/one_electron (or /integrals/relativistic).";
aimCH5ReadERIDense::usage = "aimCH5ReadERIDense[h5Path] reads /integrals/two_electron (dense, sparse_coo, or cholesky_df) as a rank-4 chemist-order array.";
aimCH5ReadTopology::usage = "aimCH5ReadTopology[h5Path] reads /aim/topology (critical points and Poincare-Hopf report) from an .aimh5 file.";
aimCH5ReadBasins::usage = "aimCH5ReadBasins[h5Path] reads /aim/basins (atoms, hasIQA, and basin errors) from an .aimh5 file.";
aimCH5RunProject::usage = "aimCH5RunProject[h5Path, computeIQA, populateIntegrals, backend, nThreads] runs CP search + adaptive basin integration (+ optional IQA & MD integrals) directly on an .aimh5 file and saves results in /aim and /integrals.";
aimCH5SetLibver::usage = "aimCH5SetLibver[low, high] sets HDF5 libver bounds (1=V18, 2=V110, 3=V112, 4=V114, 5=LATEST) via aim_h5_set_libver.";
aimCH5GetFileLibver::usage = "aimCH5GetFileLibver[h5Path] reads the HDF5 libver bounds {low, high} of an existing .aimh5 file.";
aimCH5ProjectCreate::usage = "aimCH5ProjectCreate[h5Path, title] creates a multi-molecule aim_h5 v1.0 project container.";
aimCH5AddWfxMolecule::usage = "aimCH5AddWfxMolecule[h5Path, molId, wfxPath] imports a .wfx/.wfn file as /molecules/<molId> inside an .aimh5 project container.";
aimCH5ListMolecules::usage = "aimCH5ListMolecules[h5Path] returns the ordered list of molecule IDs in a multi-molecule .aimh5 project container.";
aimCH5RunAllMolecules::usage = "aimCH5RunAllMolecules[h5Path, computeIQA, populateIntegrals, backend, nThreads] runs CP search + basin integration across all molecules in a multi-molecule .aimh5 project container.";
aimCH5BuildAndStoreApproxDensity::usage = "aimCH5BuildAndStoreApproxDensity[h5Spec, lmax, options, backend, nThreads] builds and stores the Becke multipole /approx_density cartoon in an .h5/.aimh5 file or path#molId target.";
aimCH5EvalApproxDensity::usage = "aimCH5EvalApproxDensity[h5Spec, pts, derivOrder] loads the persisted /approx_density cartoon from an .h5/.aimh5 file or path#molId target and evaluates it at pts.";
aimCH5ReadTracedPaths::usage = "aimCH5ReadTracedPaths[h5Spec] reads /aim/debug/traced_paths (BCP bond branches and diagnostic rays) from an .h5/.aimh5 file or path#molId target.";
aimCTraceBondPath::usage = "aimCTraceBondPath[source, bcpXYZ, dirSign, stepBohr, maxSteps] calls aim_trace_bond_path from the bond point bcpXYZ (dirSign negative: the other way) and gives the path, at most maxSteps points, and the 0-based atom where it ends (-1: none). maxSteps runs from 2, the least that C takes, to 10^7.";
aimCIntegrateBasinsSym::usage = "aimCIntegrateBasinsSym[source, nTheta, nPhi, nRad, computeIQA, symMode, unfold, backend, nThreads] calls aim_integrate_basins_sym and gives the status, the atoms and the sums. Since libaim 1.7.1 every atom is integrated and written, whatever symMode (1 maximal, 0 C1, the only values) and unfold are: both are passed on and have no effect, and nUniqueComputed is the number of atoms. nThreads defaults to $ProcessorCount.";
aimCIntegrateBasinsTol::usage = "aimCIntegrateBasinsTol[source, nTheta, nPhi, tolN, tolL, computeIQA, backend, nThreads] calls aim_integrate_basins_tol and gives the status, the atoms (as aimCIntegrateBasinsSym) and, for each atom, the fields of aim_basin_error: the radial errors of N and L, the number of points and the number of unconverged panels. nThreads defaults to $ProcessorCount.";

Begin["`Private`"];

If[!AssociationQ[$ffi], $ffi = <||>];
If[!AssociationQ[$ffiSigs], $ffiSigs = <||>];

ptrDoubleType = "RawPointer"::["CDouble"];
ptrInt32Type  = "RawPointer"::["CInt"];
ptrByteType   = "RawPointer"::["UnsignedInteger8"];

(* Inline fixed-width C records used by aim_integrate_density_basins_flow_sym. Array members have the same
   layout as nested homogeneous product types in the Wolfram FFI. *)
cpSearchOptionsFFIType = {"CDouble", "CDouble", "CInt", "CInt"};
flowOptionsFFIType = {"CDouble", "CDouble", "CDouble", "CInt", "CInt"};
cpSearchReportFFIType = {
  "CInt", "CInt", "CInt", {"CInt", "CInt", "CInt", "CInt"},
  "CInt", "CInt", "CInt", "CInt", "CInt", "CInt",
  "Integer64", "Integer64", "Integer64", "Integer64", "CDouble",
  {"CDouble", "CDouble", "CDouble"}, {"CDouble", "CDouble", "CDouble"}, "CDouble"};
densityBasinsReportFFIType = Join[ConstantArray["CInt", 8], ConstantArray["CDouble", 5], {cpSearchReportFFIType}];
basinFlowResultFFIType = {
  "CInt", "CInt", "CInt", "CInt", "CInt", "CInt", "CDouble",
  {"CDouble", "CDouble", "CDouble"}, {"CDouble", "CDouble", "CDouble"},
  "CDouble", "CDouble", "CDouble", {"CDouble", "CDouble", "CDouble"},
  "CDouble", "CDouble", "CDouble",
  ConstantArray["CDouble", 6], ConstantArray["CDouble", 6], ConstantArray["CDouble", 6],
  "CDouble", "CDouble", "Integer64", "Integer64", "CInt"};
multipoleApproxOptionsFFIType = {"CInt", "CInt", "CDouble", "CDouble", "CDouble"};
ptrMultipoleApproxOptionsType = "RawPointer"::[multipoleApproxOptionsFFIType];
(* aim_multipole_approx_density_report: twelve int32, eight int64, six doubles; aim_cp: ten doubles, then four int32 (the last is the union).
   The sizes and offsets that these lists assume are asserted at compile time in tests/test_multipole_approx_density.c. *)
multipoleApproxReportFFIType = Join[ConstantArray["CInt", 12], ConstantArray["Integer64", 8], ConstantArray["CDouble", 6]];
cpFFIType = {{"CDouble", "CDouble", "CDouble"}, "CDouble", "CDouble", {"CDouble", "CDouble", "CDouble"}, "CDouble", "CDouble",
  "CInt", "CInt", "CInt", "CInt"};
ptrMultipoleApproxReportType = "RawPointer"::[multipoleApproxReportFFIType];
ptrCPType = "RawPointer"::[cpFFIType];
ptrCPSearchReportType = "RawPointer"::[cpSearchReportFFIType];
multipoleApproxReportKeys = {"used", "lmax", "fallback", "fallbackReason", "nCandidates", "nCandidatesRefined", "nPairs",
  "nPairsGuaranteed", "nPairsMatched", "nLoops", "nZoneFound", "multipoleApproxConsistent", "nEvalBuild", "nEvalValidation",
  "nEvalRefine", "nEvalZone", "nEvalFallback", "nEvalTotal", "nSeedsRefused", "nFacePointsRefused", "errorRho",
  "errorGrad", "errorLength", "zoneLength", "maxPointGradient", "minPairPersistence"};
ptrCPSearchOptionsType = "RawPointer"::[cpSearchOptionsFFIType];
ptrFlowOptionsType = "RawPointer"::[flowOptionsFFIType];
ptrDensityBasinsReportType = "RawPointer"::[densityBasinsReportFFIType];
ptrBasinFlowResultType = "RawPointer"::[basinFlowResultFFIType];

(* aim_state_rdm_report and aim_state_spectral_report: four int32 fields, then doubles (8 and 7), so the C
   compiler adds no padding; the FFI lays the records out by the platform ABI as well. *)
stateRDMReportFFIType = Join[ConstantArray["CInt", 4], ConstantArray["CDouble", 8]];
stateSpectralReportFFIType = Join[ConstantArray["CInt", 4], ConstantArray["CDouble", 7]];
ptrStateRDMReportType = "RawPointer"::[stateRDMReportFFIType];
ptrStateSpectralReportType = "RawPointer"::[stateSpectralReportFFIType];
(* aim_state_scf_report: six int32 (24 bytes, so that the doubles that follow are aligned) and twelve doubles *)
stateSCFReportFFIType = Join[ConstantArray["CInt", 6], ConstantArray["CDouble", 12]];
ptrStateSCFReportType = "RawPointer"::[stateSCFReportFFIType];
stateSCFReportKeys = {"n_pairs", "n_probes", "occupations_match", "energies_match", "rdm_match", "density_match",
  "occupation_max_abs", "occupation_max_scaled", "energy_max_abs", "energy_max_scaled", "large_max_abs",
  "large_relative_frobenius", "small_max_abs", "small_relative_frobenius", "density_max_abs", "density_max_scaled",
  "wfx_electrons", "native_electrons"};
(* aim_state_scf_tolerances: seven doubles *)
stateSCFToleranceKeys = {"occupation_atol", "occupation_rtol", "energy_atol", "energy_rtol", "rdm_relative_frobenius",
  "density_atol", "density_rtol"};
stateRDMReportKeys = {"n_spinors", "matches", "control_supplied", "control_rejected", "max_abs_difference",
  "control_max_abs_difference", "wfx_hermiticity", "native_hermiticity", "wfx_trace_re", "wfx_trace_im",
  "native_trace_re", "native_trace_im"};
stateSpectralReportKeys = {"n_negative_occupations", "occupations_admissible", "within_bound", "n_negative_weights",
  "occupation_min", "occupation_max", "negative_occupation_l1", "residual_max", "residual_frobenius",
  "residual_bound", "negative_weight_sum"};

(* aim_atom_result and aim_basin_error, with the members in the order of include/aim.h. A record of the first
   starts with an int32 and then holds doubles, so a gap follows the int32 and the FFI, which lays records out by the
   platform ABI as the C compiler does, supplies it. *)
atomResultFFIType = Join[{"CInt", "CDouble", ConstantArray["CDouble", 3], "CDouble", "CDouble",
  ConstantArray["CDouble", 3]}, ConstantArray["CDouble", 9]];
basinErrorFFIType = {"CDouble", "CDouble", "Integer64", "CInt"};
ptrAtomResultType = "RawPointer"::[atomResultFFIType];
ptrBasinErrorType = "RawPointer"::[basinErrorFFIType];
tracedPathMetaFFIType = Join[ConstantArray["CInt", 8], ConstantArray["CDouble", 3]];
ptrTracedPathMetaType = "RawPointer"::[tracedPathMetaFFIType];

zeroFFIField["CDouble"] := 0.0;
zeroFFIField[_String] := 0;
zeroFFIField[t_List] := zeroFFIStruct[t];
zeroFFIStruct[t_List] := zeroFFIField /@ t;

$ffiSigs = <|
  "verMaj"        -> {"aim_version_major", {} -> "CInt"},
  "verMin"        -> {"aim_version_minor", {} -> "CInt"},
  "verPat"        -> {"aim_version_patch", {} -> "CInt"},
  "linalgTier"    -> {"aim_linalg_tier", {} -> "CInt"},
  "ncomp"         -> {"aim_shell_ncomp", {"CInt", "CInt"} -> "CInt"},
  "keithToL"      -> {"aim_keith_type_to_lxyz", {"CInt", ptrInt32Type} -> "CInt"},
  "lToKeith"      -> {"aim_lxyz_to_keith_type", {"CInt", "CInt", "CInt"} -> "CInt"},
  "ctxCreate"     -> {"aim_ctx_create", {"CInt", "CInt"} -> "OpaqueRawPointer"},
  "ctxDestroy"    -> {"aim_ctx_destroy", {"OpaqueRawPointer"} -> "Void"},
  "wfnLoadWFXState" -> {"aim_wfn_load_wfx_state", {ptrByteType, "CInt", "CInt", ptrInt32Type} -> "OpaqueRawPointer"},
  "wfnGetWFXState"  -> {"aim_wfn_get_wfx_state", {"OpaqueRawPointer", ptrInt32Type, ptrInt32Type} -> "CInt"},
  "wfx4cLoadState"  -> {"aim_wfx_4c_density_load_state", {ptrByteType, "CInt", ptrByteType, ptrInt32Type} -> "OpaqueRawPointer"},
  "wfx4cDestroy"    -> {"aim_wfx_4c_density_destroy", {"OpaqueRawPointer"} -> "Void"},
  "wfx4cGetState"   -> {"aim_wfx_4c_density_get_state", {
      "OpaqueRawPointer", ptrInt32Type, ptrByteType, "CInt", ptrInt32Type, ptrInt32Type, ptrDoubleType, ptrDoubleType
    } -> "CInt"},
  "wfx4cEvalPoint"  -> {"aim_wfx_4c_density_eval_point", {
      "OpaqueRawPointer", ptrDoubleType, "CInt", ptrDoubleType, ptrDoubleType, ptrDoubleType
    } -> "CInt"},
  (* The slots that C allows to be null are OpaqueRawPointer: they take OpaqueRawPointer[0] or any typed pointer *)
  "wfx4cGetRDM"     -> {"aim_wfx_4c_density_get_rdm", {
      "OpaqueRawPointer", ptrInt32Type, "CInt", "OpaqueRawPointer", "OpaqueRawPointer"
    } -> "CInt"},
  "stateCheckRDM"   -> {"aim_state_check_rdm", {
      "CInt", ptrDoubleType, ptrDoubleType, "CInt", ptrDoubleType, "OpaqueRawPointer", "OpaqueRawPointer",
      "OpaqueRawPointer", "CDouble", ptrStateRDMReportType
    } -> "CInt"},
  "stateCheckSpectral" -> {"aim_state_check_spectral", {
      "CInt", "CInt", ptrDoubleType, ptrDoubleType, ptrDoubleType, ptrDoubleType, ptrDoubleType, "CDouble", "CInt",
      "OpaqueRawPointer", ptrStateSpectralReportType
    } -> "CInt"},
  "multipoleApproxBuildWfn" -> {"aim_multipole_approx_density_build_wfn", {"OpaqueRawPointer", "OpaqueRawPointer", ptrMultipoleApproxOptionsType, ptrInt32Type} -> "OpaqueRawPointer"},
  "multipoleApproxEval"   -> {"aim_multipole_approx_density_eval", {"OpaqueRawPointer", "Integer64", ptrDoubleType, "CInt", ptrDoubleType, ptrDoubleType, ptrDoubleType} -> "CInt"},
  "multipoleApproxDestroy" -> {"aim_multipole_approx_density_destroy", {"OpaqueRawPointer"} -> "Void"},
  "searchMultipoleApproxWfn" -> {"aim_search_critical_points_multipole_approx_density", {"OpaqueRawPointer", "OpaqueRawPointer", ptrCPSearchOptionsType,
      ptrMultipoleApproxOptionsType, "CInt", ptrCPType, ptrCPSearchReportType, ptrMultipoleApproxReportType} -> "CInt"},
  (* the tolerances may be null: a pointer to the seven doubles, or OpaqueRawPointer[0] *)
  "stateCheckSCF" -> {"aim_state_check_scf", {
      "CInt", "CInt", "CInt", "CInt",
      ptrDoubleType, ptrDoubleType, ptrDoubleType, ptrDoubleType,
      ptrDoubleType, ptrDoubleType, ptrDoubleType, ptrDoubleType,
      ptrDoubleType, ptrDoubleType,
      "OpaqueRawPointer", ptrStateSCFReportType
    } -> "CInt"},
  "boysBatch"     -> {"aim_boys_batch", {"CInt", "Integer64", ptrDoubleType, ptrDoubleType} -> "CInt"},
  (* A slot that the header allows to be NULL is declared "OpaqueRawPointer", as in the state-check bindings: it takes
     OpaqueRawPointer[0] or any typed pointer. That is the one intended approximation of a type here: ref_mo_C, a
     const double * that may be NULL, in aim_wfn_set_active_2rdm. The entry wfnSetAct passes NULL; wfnSetActRef declares
     the same slot as the typed double pointer and passes the reference orbitals. *)
  "wfnLoadFile" -> {"aim_wfn_load_file", {ptrByteType, ptrInt32Type, ptrDoubleType, ptrInt32Type, ptrInt32Type} -> "OpaqueRawPointer"},
  "wfnNAtoms"    -> {"aim_wfn_natoms", {"OpaqueRawPointer"} -> "CInt"},
  "wfnNElec"     -> {"aim_wfn_nelec", {"OpaqueRawPointer"} -> "CDouble"},
  "wfnXCInfo"    -> {"aim_wfn_xc_info", {"OpaqueRawPointer", ptrInt32Type, ptrDoubleType, ptrDoubleType} -> "CInt"},
  "wfnSetXCMeta" -> {"aim_wfn_set_xc_metadata", {"OpaqueRawPointer", "CInt", "CDouble", "CDouble"} -> "CInt"},
  "wfnSetRHF"    -> {"aim_wfn_set_rhf_exchange_cumulant", {"OpaqueRawPointer"} -> "CInt"},
  "wfnSet1e"     -> {"aim_wfn_set_1e_exact_cumulant", {"OpaqueRawPointer"} -> "CInt"},
  "wfnSetAct"    -> {"aim_wfn_set_active_2rdm", {"OpaqueRawPointer", "CInt", ptrInt32Type, "CInt", ptrInt32Type, "OpaqueRawPointer", ptrDoubleType, ptrDoubleType} -> "CInt"},
  "wfnSetActRef" -> {"aim_wfn_set_active_2rdm", {"OpaqueRawPointer", "CInt", ptrInt32Type, "CInt", ptrInt32Type, ptrDoubleType, ptrDoubleType, ptrDoubleType} -> "CInt"},
  "wfnWriteWide" -> {"aim_wfn_write_wide_wfn", {"OpaqueRawPointer", ptrByteType} -> "CInt"},
  "wfnWriteWFX3" -> {"aim_wfn_write_wfx3", {"OpaqueRawPointer", ptrByteType} -> "CInt"},
  "hasHDF5"      -> {"aim_has_hdf5", {} -> "CInt"},
  "isAimH5"      -> {"aim_is_h5_file", {ptrByteType} -> "CInt"},
  "wfxToAimH5"   -> {"aim_wfx_to_h5", {ptrByteType, ptrByteType} -> "CInt"},
  "aimH5ToWfx"   -> {"aim_h5_to_wfx", {ptrByteType, ptrByteType} -> "CInt"},
  "wfxAugFromH5" -> {"aim_wfx_augment_from_h5", {ptrByteType, ptrByteType, ptrByteType} -> "CInt"},
  "aimH5PopMD"   -> {"aim_h5_populate_md_integrals", {"OpaqueRawPointer", "OpaqueRawPointer", ptrByteType, "CInt", "CInt", "CDouble"} -> "CInt"},
  "aimH5CoreE"   -> {"aim_h5_read_core_energy", {ptrByteType, ptrDoubleType} -> "CInt"},
  "aimH5Int1e"   -> {"aim_h5_read_int1e_matrix", {ptrByteType, ptrByteType, ptrInt32Type, ptrInt32Type, ptrInt32Type, "Integer64", "OpaqueRawPointer"} -> "CInt"},
  "aimH5Int1eW"  -> {"aim_h5_read_int1e_matrix", {ptrByteType, ptrByteType, ptrInt32Type, ptrInt32Type, ptrInt32Type, "Integer64", ptrDoubleType} -> "CInt"},
  "aimH5ERI"     -> {"aim_h5_read_eri_dense", {ptrByteType, ptrInt32Type, "Integer64", "OpaqueRawPointer"} -> "CInt"},
  "aimH5ERIW"    -> {"aim_h5_read_eri_dense", {ptrByteType, ptrInt32Type, "Integer64", ptrDoubleType} -> "CInt"},
  "aimH5ReadTop" -> {"aim_h5_read_topology", {ptrByteType, ptrInt32Type, "CInt", "OpaqueRawPointer", ptrCPSearchReportType} -> "CInt"},
  "aimH5ReadTopW" -> {"aim_h5_read_topology", {ptrByteType, ptrInt32Type, "CInt", ptrCPType, ptrCPSearchReportType} -> "CInt"},
  "aimH5ReadBas" -> {"aim_h5_read_basins", {ptrByteType, ptrInt32Type, ptrInt32Type, "CInt", "OpaqueRawPointer", "OpaqueRawPointer"} -> "CInt"},
  "aimH5ReadBasW" -> {"aim_h5_read_basins", {ptrByteType, ptrInt32Type, ptrInt32Type, "CInt", ptrAtomResultType, ptrBasinErrorType} -> "CInt"},
  "aimH5RunProj" -> {"aim_h5_run_project", {"OpaqueRawPointer", ptrByteType, "CInt", "CInt", ptrInt32Type, ptrInt32Type} -> "CInt"},
  "aimH5SetLibver" -> {"aim_h5_set_libver", {"CInt", "CInt"} -> "CInt"},
  "aimH5GetLibver" -> {"aim_h5_get_libver", {ptrInt32Type, ptrInt32Type} -> "CInt"},
  "aimH5FileLibver" -> {"aim_h5_get_file_libver", {ptrByteType, ptrInt32Type, ptrInt32Type} -> "CInt"},
  "aimH5ProjCreate" -> {"aim_h5_project_create", {ptrByteType, ptrByteType} -> "CInt"},
  "aimH5MolCount" -> {"aim_h5_molecule_count", {ptrByteType, ptrInt32Type} -> "CInt"},
  "aimH5MolId" -> {"aim_h5_molecule_id", {ptrByteType, "CInt", "CInt", ptrByteType} -> "CInt"},
  "aimH5AddWfxMol" -> {"aim_h5_add_wfx_molecule", {ptrByteType, ptrByteType, ptrByteType} -> "CInt"},
  "aimH5RunAllMol" -> {"aim_h5_run_all_molecules", {"OpaqueRawPointer", ptrByteType, "CInt", "CInt", ptrInt32Type} -> "CInt"},
  "aimH5BuildApprox" -> {"aim_h5_build_and_store_approx_density", {"OpaqueRawPointer", ptrByteType, ptrMultipoleApproxOptionsType} -> "CInt"},
  "aimH5LoadApprox" -> {"aim_h5_load_approx_density", {ptrByteType, "OpaqueRawPointer", ptrInt32Type} -> "OpaqueRawPointer"},
  "aimH5ReadPaths" -> {"aim_h5_read_traced_paths", {ptrByteType, ptrInt32Type, ptrInt32Type, "CInt", "OpaqueRawPointer", "Integer64", "OpaqueRawPointer", "OpaqueRawPointer", "OpaqueRawPointer"} -> "CInt"},
  "aimH5ReadPathsW" -> {"aim_h5_read_traced_paths", {ptrByteType, ptrInt32Type, ptrInt32Type, "CInt", ptrTracedPathMetaType, "Integer64", ptrDoubleType, ptrDoubleType, ptrDoubleType} -> "CInt"},
  "traceBondPath" -> {"aim_trace_bond_path", {"OpaqueRawPointer", ptrDoubleType, "CInt", "CDouble", "CInt", ptrDoubleType, ptrInt32Type} -> "CInt"},
  "basinsSym"    -> {"aim_integrate_basins_sym", {"OpaqueRawPointer", "OpaqueRawPointer", "CInt", "CInt", "CInt", "CInt", "CInt", "CInt",
      ptrAtomResultType, ptrInt32Type, ptrDoubleType, ptrDoubleType} -> "CInt"},
  "basinsTol"    -> {"aim_integrate_basins_tol", {"OpaqueRawPointer", "OpaqueRawPointer", "CInt", "CInt", "CDouble", "CDouble", "CInt",
      ptrAtomResultType, ptrBasinErrorType} -> "CInt"},
  "wfnCreate"     -> {"aim_wfn_create_gto", {
      "CInt", ptrDoubleType, ptrDoubleType,
      "CInt", ptrInt32Type, ptrInt32Type, ptrInt32Type,
      ptrDoubleType, ptrDoubleType,
      "CInt", "CInt",
      "CInt", ptrDoubleType, ptrDoubleType} -> "OpaqueRawPointer"},
  "wfnSetCumulant" -> {"aim_wfn_set_cumulant_modes", {"OpaqueRawPointer", "CInt", ptrDoubleType, ptrDoubleType} -> "CInt"},
  "wfnNAO"         -> {"aim_wfn_nao", {"OpaqueRawPointer"} -> "CInt"},
  "wfnDestroy"     -> {"aim_wfn_destroy", {"OpaqueRawPointer"} -> "Void"},
  "evalDensityBatch" -> {"aim_eval_density_batch", {
      "OpaqueRawPointer", "OpaqueRawPointer",
      "Integer64", ptrDoubleType, "CInt", "CInt",
      ptrDoubleType, ptrDoubleType, ptrDoubleType, ptrDoubleType, ptrDoubleType, ptrDoubleType} -> "CInt"},
  "certifyCPFlat" -> {"aim_certify_cp_flat", {"OpaqueRawPointer", ptrDoubleType, "CDouble", ptrDoubleType} -> "CInt"},
  "searchCPFlat"  -> {"aim_search_critical_points_flat", {
      "OpaqueRawPointer", "OpaqueRawPointer", "CDouble", "CDouble", "CInt", "CInt", ptrDoubleType, ptrDoubleType} -> "CInt"},
  "symInertia"    -> {"aim_symmetric_inertia", {"CInt", ptrDoubleType, ptrDoubleType, "CDouble", ptrInt32Type} -> "CInt"},
  "symInertiaNoErr" -> {"aim_symmetric_inertia", {"CInt", ptrDoubleType, "OpaqueRawPointer", "CDouble", ptrInt32Type} -> "CInt"},
  "sylvester4D"   -> {"aim_spacetime_sylvester_4d", {ptrDoubleType, "CDouble", ptrInt32Type} -> "CInt"},
  "evalMaxwellBatch" -> {"aim_eval_maxwell_fields_batch", {
      "OpaqueRawPointer", "OpaqueRawPointer",
      "Integer64", ptrDoubleType, "CInt",
      ptrDoubleType, ptrDoubleType, ptrDoubleType, ptrDoubleType, ptrDoubleType} -> "CInt"},
  "rayBasinIntegrals" -> {"aim_ray_basin_integrals", {
      "OpaqueRawPointer", "CInt", ptrDoubleType, "CDouble", "CDouble", "CInt", ptrDoubleType} -> "CInt"},
  "integrateAtomAdaptiveFlat" -> {"aim_integrate_atom_adaptive_flat", {
      "OpaqueRawPointer", "OpaqueRawPointer", "CInt", "CInt", "CInt", "CDouble", "CDouble", "Integer64", "CInt",
      ptrDoubleType, ptrDoubleType} -> "CInt"},
  "attractorBasinFlat" -> {"aim_integrate_attractor_basin_flat", {
      "OpaqueRawPointer", "OpaqueRawPointer", "CInt", ptrDoubleType, "CInt", "CInt", "CInt", "CDouble", "Integer64",
      ptrDoubleType, ptrDoubleType} -> "CInt"},
  "attractorBasinRayFlat" -> {"aim_integrate_attractor_basin_ray_flat", {
      "OpaqueRawPointer", "OpaqueRawPointer", "CInt", ptrDoubleType, "CInt", "CInt", "CInt", "CDouble", "Integer64",
      ptrDoubleType, ptrDoubleType} -> "CInt"},
  "densityBasinsFlat" -> {"aim_integrate_density_basins_flat", {
      "OpaqueRawPointer", "OpaqueRawPointer", "CInt", "CInt", "CDouble", "Integer64", "CInt",
      ptrDoubleType, ptrDoubleType, ptrDoubleType, ptrDoubleType} -> "CInt"},
  "densityBasinsFlowSym" -> {"aim_integrate_density_basins_flow_sym", {
      "OpaqueRawPointer", "OpaqueRawPointer", ptrCPSearchOptionsType, ptrFlowOptionsType, "CInt", "CInt",
      ptrBasinFlowResultType, ptrDensityBasinsReportType, ptrInt32Type} -> "CInt"},
  "integrateBasinsFlat" -> {"aim_integrate_basins_flat", {
      "OpaqueRawPointer", "OpaqueRawPointer",
      "CInt", "CInt", "CInt", "CInt",
      ptrDoubleType, ptrDoubleType} -> "CInt"},
  "iasZeroODEFlat" -> {"aim_ias_gauss_maxwell_zero_ode_flat", {
      "OpaqueRawPointer", "OpaqueRawPointer",
      "CInt", "CInt", "CDouble", "CInt", "CInt",
      ptrDoubleType} -> "CInt"},
  "integrateBasinsZeroODEFlat" -> {"aim_integrate_basins_zero_ode_flat", {
      "OpaqueRawPointer", "OpaqueRawPointer",
      "CInt", "CInt", "CInt", "CInt",
      ptrDoubleType, ptrDoubleType} -> "CInt"},
  "mdInt1e"       -> {"aim_md_int1e", {"OpaqueRawPointer", ptrDoubleType, ptrDoubleType, ptrDoubleType} -> "CInt"},
  "crystBccLi"    -> {"aim_crystal_create_bcc_li", {"CDouble", "CInt"} -> "OpaqueRawPointer"},
  "crystRockLiH"  -> {"aim_crystal_create_rocksalt_lih", {"CDouble", "CInt"} -> "OpaqueRawPointer"},
  "crystDestroy"  -> {"aim_crystal_destroy", {"OpaqueRawPointer"} -> "Void"},
  "crystWSFlux"   -> {"aim_crystal_verify_ws_zero_flux", {"OpaqueRawPointer", "CInt", ptrDoubleType} -> "CInt"},
  "crystTorus"    -> {"aim_crystal_torus_topology", {"OpaqueRawPointer", ptrInt32Type, ptrInt32Type} -> "CInt"},
  "crystKInfo"    -> {"aim_crystal_kgrid_info", {"OpaqueRawPointer", ptrInt32Type, ptrInt32Type, ptrInt32Type, ptrDoubleType, ptrInt32Type} -> "CInt"},
  "crystIntCell"  -> {"aim_crystal_integrate_cell_flat", {"OpaqueRawPointer", "OpaqueRawPointer", "CInt", "CInt", "CInt", "CInt", ptrDoubleType, ptrDoubleType} -> "CInt"},
  "dyadicToWitt"  -> {"aim_dyadic3x3_to_witt44", {ptrDoubleType, ptrDoubleType} -> "CInt"},
  "wittToDyadic"  -> {"aim_witt44_to_dyadic3x3", {ptrDoubleType, ptrDoubleType, ptrDoubleType} -> "CInt"},
  "faradayStress" -> {"aim_maxwell_faraday_stress44", {ptrDoubleType, ptrDoubleType, "CDouble", ptrDoubleType, ptrDoubleType, ptrDoubleType, ptrDoubleType, ptrDoubleType} -> "CInt"},
  "covDipole44"   -> {"aim_covariant_dipole44", {ptrDoubleType, "CDouble", ptrDoubleType, ptrDoubleType, ptrDoubleType, ptrDoubleType} -> "CInt"},
  "diracPolar"    -> {"aim_dirac_polar_mth", {ptrDoubleType, ptrDoubleType, ptrDoubleType, ptrDoubleType, ptrDoubleType, ptrDoubleType, ptrDoubleType, ptrDoubleType} -> "CInt"},
  "comptonErf"    -> {"aim_compton_erf_coulomb", {"CDouble", "CDouble", ptrDoubleType, ptrDoubleType} -> "CInt"},
  "h2pLChemMaxFlat" -> {"aim_h2p_lchem_max_flat", {"CInt", "CInt", "CInt", ptrDoubleType, ptrDoubleType} -> "CInt"},
  "h2pLChemDiagFlat" -> {"aim_h2p_lchem_max_diag_flat", {"CInt", "CInt", "CInt", ptrDoubleType, ptrDoubleType} -> "CInt"}
|>;

ffi[key_String] := Module[{spec},
  If[!KeyExistsQ[$ffi, key],
    spec = $ffiSigs[key];
    $ffi[key] = ForeignFunctionLoad[$ffiLibPath, spec[[1]], spec[[2]]];
  ];
  $ffi[key]
];

aimCLoadLibrary[libPath_String] := Module[{},
  If[!FileExistsQ[libPath],
    Return[Failure["MissingSharedLibrary", <|"Path" -> libPath|>], Module]
  ];
  If[!StringQ[$ffiLibPath] || $ffiLibPath =!= libPath,
    $ffi = <||>;
    $ffiLibPath = libPath;
  ];
  <|"status" -> "loaded", "path" -> libPath, "version" -> aimCVersion[], "linalgTier" -> aimCLinalgTier[]|>
];

allocDouble[list_List] := RawMemoryExport[N[Flatten[list]], "CDouble"];
allocInt32[list_List]  := RawMemoryExport[ Round[Flatten[list]], "CInt" ];
allocZeroDouble[n_Integer] := RawMemoryExport[ConstantArray[0.0, Max[1, n]], "CDouble"];
allocZeroInt32[n_Integer]  := RawMemoryExport[ConstantArray[0, Max[1, n]], "CInt"];

(* Marshaling for the state checks. A real entry is a number that N turns into a machine real, or Indeterminate or
   +-Infinity: those three are written as NaN and +-Inf bit patterns, so that the check in C and not the wrapper
   refuses them. The wrappers test only what C cannot see, the sizes of the arrays. *)
stateSpecialRealPattern = Indeterminate | DirectedInfinity[1] | DirectedInfinity[-1];
stateSpecialBits[Indeterminate] = 16^^7FF8000000000000;
stateSpecialBits[DirectedInfinity[1]] = 16^^7FF0000000000000;
stateSpecialBits[DirectedInfinity[-1]] = 16^^FFF0000000000000;

stateRealEntryQ[x_] := MatchQ[x, stateSpecialRealPattern] ||
  (NumericQ[x] && Head[N[x]] === Real && MachineNumberQ[N[x]]);

(* The entries of an r x c array, given as a rank-2 array or as its flat row-major list, in row-major order;
   $Failed if the size is wrong or an entry is not real *)
stateRealList[a_, r_Integer, c_Integer] := Module[{flat},
  flat = Which[
    ArrayQ[a, 2] && Dimensions[a] === {r, c}, Flatten[a],
    ArrayQ[a, 1] && Length[a] === r c, a,
    True, $Failed
  ];
  If[flat =!= $Failed && AllTrue[flat, stateRealEntryQ], flat, $Failed]
];

stateRealVector[a_, k_Integer] := If[ArrayQ[a, 1] && Length[a] === k && AllTrue[a, stateRealEntryQ], a, $Failed];

(* The entries of an array with the given dimensions, from the nested array or from the flat row-major list, in
   row-major order; $Failed if the size is wrong or an entry is not real *)
stateRealArray[a_, dims_List] := Module[{flat},
  flat = Which[
    ArrayQ[a, Length[dims]] && Dimensions[a] === dims, Flatten[a],
    ArrayQ[a, 1] && Length[a] === Times @@ dims, a,
    True, $Failed
  ];
  If[flat =!= $Failed && AllTrue[flat, stateRealEntryQ], flat, $Failed]
];

(* The tolerances of the SCF check: None (a null pointer), the seven values as a list, or an Association with their
   keys. The values are not judged here, C refuses a zero, a negative or a non-finite one. *)
stateSCFToleranceList[None] := None;
stateSCFToleranceList[t_List] /; Length[t] === 7 := If[AllTrue[t, stateRealEntryQ], t, $Failed];
stateSCFToleranceList[t_Association] := If[Sort[Keys[t]] === Sort[stateSCFToleranceKeys],
  stateSCFToleranceList[Lookup[t, stateSCFToleranceKeys]], $Failed];
stateSCFToleranceList[_] := $Failed;

(* A C double array from a flat list; an empty list becomes one zero, which C never reads *)
allocDoubleIEEE[flat_List] := Module[{special, plain, p, q},
  special = Position[flat, stateSpecialRealPattern, {1}, Heads -> False];
  plain = If[special === {}, flat, ReplacePart[flat, Thread[special -> 0.]]];
  p = RawMemoryExport[If[plain === {}, {0.}, N[plain]], "CDouble"];
  If[special =!= {},
    (* write the bit patterns through a UnsignedInteger64 view of the same memory *)
    q = RawPointer[p["Value"]["Address"], "UnsignedInteger64"];
    Scan[RawMemoryWrite[q, stateSpecialBits[flat[[First[#]]]], First[#] - 1] &, special]
  ];
  p
];

stateNullable[None] := OpaqueRawPointer[0];
stateNullable[flat_List] := allocDoubleIEEE[flat];

stateCheckBadInput[fn_String, reason_String] :=
  Failure["InvalidCStateCheckInput", <|"Function" -> fn, "Reason" -> reason|>];

aimCVersion[] := <|
  "major" -> ffi["verMaj"][],
  "minor" -> ffi["verMin"][],
  "patch" -> ffi["verPat"][]
|>;

aimCLinalgTier[] := ffi["linalgTier"][];

aimWFXDensityKindCode[kind_Integer] /; MemberQ[{1, 2}, kind] := kind;
aimWFXDensityKindCode["CI_UNRELAXED"] := 1;
aimWFXDensityKindCode["ZVEC_RELAXED"] := 2;
aimWFXDensityKindCode[_] := Missing["InvalidDensityKind"];

aimWFXDensityKindName[1] := "CI_UNRELAXED";
aimWFXDensityKindName[2] := "ZVEC_RELAXED";
aimWFXDensityKindName[0] := None;
aimWFXDensityKindName[_] := "UNKNOWN";

aimCWFXStatePath[path_String] := RawMemoryExport[Join[ToCharacterCode[path, "UTF-8"], {0}], "UnsignedInteger8"];

getCWFXState[handle_] := Module[{pState, pKind, rc, state, kind},
  pState = allocZeroInt32[1];
  pKind = allocZeroInt32[1];
  rc = ffi["wfnGetWFXState"][handle, pState, pKind];
  state = First[RawMemoryImport[pState, {"List", 1}]];
  kind = First[RawMemoryImport[pKind, {"List", 1}]];
  If[rc != 0,
    Return[Failure["CWFXStateInfoError", <|"Code" -> rc, "wfxStateOrdinal" -> state,
      "densityKindCode" -> kind, "densityKind" -> aimWFXDensityKindName[kind]|>], Module]
  ];
  <|"status" -> rc, "wfxStateOrdinal" -> state, "densityKindCode" -> kind,
    "densityKind" -> aimWFXDensityKindName[kind]|>
];

withCWFXState[path_String, stateOrdinal_Integer, densityKind_, bodyFn_] := Module[
  {kindCode, pPath, pStatus, loadFn, getFn, destroyFn, handle, status, info, result},
  kindCode = aimWFXDensityKindCode[densityKind];
  If[stateOrdinal <= 0 || stateOrdinal > 2147483647 || !IntegerQ[kindCode] || StringContainsQ[path, FromCharacterCode[0]],
    Return[Failure["InvalidCWFXStateRequest", <|"Path" -> path, "wfxStateOrdinal" -> stateOrdinal,
      "densityKind" -> densityKind|>], Module]
  ];
  loadFn = Quiet@Check[ffi["wfnLoadWFXState"], $Failed];
  getFn = Quiet@Check[ffi["wfnGetWFXState"], $Failed];
  destroyFn = Quiet@Check[ffi["wfnDestroy"], $Failed];
  If[loadFn === $Failed || FailureQ[loadFn] || getFn === $Failed || FailureQ[getFn] ||
      destroyFn === $Failed || FailureQ[destroyFn],
    Return[Failure["CWFXStateAPIUnavailable", <|"Path" -> path, "Version" -> aimCVersion[]|>], Module]
  ];
  pPath = aimCWFXStatePath[path];
  pStatus = allocZeroInt32[1];
  handle = Quiet@Check[loadFn[pPath, stateOrdinal, kindCode, pStatus], $Failed];
  If[handle === $Failed || FailureQ[handle],
    Return[Failure["CWFXLoadCallFailed", <|"Path" -> path, "wfxStateOrdinal" -> stateOrdinal,
      "densityKindCode" -> kindCode|>], Module]
  ];
  status = First[RawMemoryImport[pStatus, {"List", 1}]];
  If[NullRawPointerQ[handle],
    Return[Failure["CWFXLoadError", <|"Code" -> status, "Path" -> path,
      "wfxStateOrdinal" -> stateOrdinal, "densityKindCode" -> kindCode,
      "densityKind" -> aimWFXDensityKindName[kindCode]|>], Module]
  ];
  info = getCWFXState[handle];
  If[FailureQ[info] || status != 0 || info["wfxStateOrdinal"] =!= stateOrdinal || info["densityKindCode"] =!= kindCode,
    destroyFn[handle];
    Return[Failure["CWFXStateIdentityMismatch", <|"Code" -> If[FailureQ[info], info[[2]]["Code"], status],
      "RequestedStateOrdinal" -> stateOrdinal, "RequestedDensityKindCode" -> kindCode,
      "Selected" -> info|>], Module]
  ];
  Internal`WithLocalSettings[Null, result = bodyFn[handle, info], destroyFn[handle]];
  result
];

aimCShellNComp[l_Integer, cart_Integer] := ffi["ncomp"][l, cart];

aimCKeithTypeToLXYZ[ptype_Integer] := Module[{pOut, rc},
  pOut = allocZeroInt32[3];
  rc = ffi["keithToL"][ptype, pOut];
  If[rc != 0, Return[Failure["CKeithError", <|"Code" -> rc|>], Module]];
  RawMemoryImport[pOut, {"List", 3}]
];

aimCLXYZToKeithType[{lx_Integer, ly_Integer, lz_Integer}] := ffi["lToKeith"][lx, ly, lz];

aimCEvalWFXDensityBatch[path_String, stateOrdinal_Integer, densityKind_, pts_List,
  derivOrder_Integer: 0, needKin_Integer: 0, backend_Integer: 2, nThreads_Integer: $ProcessorCount] :=
  withCWFXState[path, stateOrdinal, densityKind, Function[{handle, info}, Module[{density},
    density = cEvalDensityBatch[handle, pts, derivOrder, needKin, backend, nThreads];
    If[FailureQ[density], Return[density, Module]];
    Join[info, <|"path" -> path, "density" -> density|>]
  ]]];

aimWFX4CDensityKindQ[kind_String] := Module[{bytes = ToCharacterCode[kind, "UTF-8"]},
  0 < Length[bytes] < 64 && AllTrue[bytes, 33 <= # <= 126 && # != 60 && # != 62 &]
];

aimWFX4CPointsQ[pts_List] := AllTrue[pts,
  ListQ[#] && Length[#] == 3 && AllTrue[#, NumericQ[#] && Element[N[#], Reals] &] &
];

aimCWFX4CKindPath[kind_String] :=
  RawMemoryExport[Join[ToCharacterCode[kind, "UTF-8"], {0}], "UnsignedInteger8"];

getCWFX4CState[handle_] := Module[
  {pState, pKind, pRoot, pSymmetry, pElectrons, pTrace, rc, state, kindBytes, root, symmetry, electrons, trace},
  pState = allocZeroInt32[1];
  pKind = RawMemoryExport[ConstantArray[0, 64], "UnsignedInteger8"];
  pRoot = allocZeroInt32[1];
  pSymmetry = allocZeroInt32[1];
  pElectrons = allocZeroDouble[1];
  pTrace = allocZeroDouble[1];
  rc = ffi["wfx4cGetState"][handle, pState, pKind, 64, pRoot, pSymmetry, pElectrons, pTrace];
  state = First[RawMemoryImport[pState, {"List", 1}]];
  kindBytes = RawMemoryImport[pKind, {"List", 64}];
  root = First[RawMemoryImport[pRoot, {"List", 1}]];
  symmetry = First[RawMemoryImport[pSymmetry, {"List", 1}]];
  electrons = First[RawMemoryImport[pElectrons, {"List", 1}]];
  trace = First[RawMemoryImport[pTrace, {"List", 1}]];
  If[rc != 0,
    Return[Failure["CWFX4CStateInfoError", <|"Code" -> rc, "wfxStateOrdinal" -> state|>], Module]
  ];
  <|"status" -> rc, "wfxStateOrdinal" -> state,
    "densityKind" -> FromCharacterCode[TakeWhile[kindBytes, # != 0 &], "UTF-8"],
    "sourceRoot" -> root, "sourceSymmetry" -> symmetry,
    "electronCount" -> electrons, "rdmTrace" -> trace|>
];

withCWFX4CDensityState[path_String, stateOrdinal_Integer, densityKind_String, bodyFn_] := Module[
  {loadFn, getFn, destroyFn, evalFn, pPath, pKind, pStatus, handle, status, info, result},
  If[StringLength[path] == 0 || StringContainsQ[path, FromCharacterCode[0]] ||
      stateOrdinal < 1 || stateOrdinal > 2147483647 || !aimWFX4CDensityKindQ[densityKind],
    Return[Failure["InvalidCWFX4CStateRequest", <|"Path" -> path,
      "wfxStateOrdinal" -> stateOrdinal, "densityKind" -> densityKind|>], Module]
  ];
  loadFn = Quiet@Check[ffi["wfx4cLoadState"], $Failed];
  getFn = Quiet@Check[ffi["wfx4cGetState"], $Failed];
  destroyFn = Quiet@Check[ffi["wfx4cDestroy"], $Failed];
  evalFn = Quiet@Check[ffi["wfx4cEvalPoint"], $Failed];
  If[loadFn === $Failed || FailureQ[loadFn] || getFn === $Failed || FailureQ[getFn] ||
      destroyFn === $Failed || FailureQ[destroyFn] || evalFn === $Failed || FailureQ[evalFn],
    Return[Failure["CWFX4CStateAPIUnavailable", <|"Path" -> path, "Version" -> aimCVersion[]|>], Module]
  ];
  pPath = aimCWFXStatePath[path];
  pKind = aimCWFX4CKindPath[densityKind];
  pStatus = allocZeroInt32[1];
  handle = Quiet@Check[loadFn[pPath, stateOrdinal, pKind, pStatus], $Failed];
  If[handle === $Failed || FailureQ[handle],
    Return[Failure["CWFX4CLoadCallFailed", <|"Path" -> path,
      "wfxStateOrdinal" -> stateOrdinal, "densityKind" -> densityKind|>], Module]
  ];
  status = First[RawMemoryImport[pStatus, {"List", 1}]];
  If[NullRawPointerQ[handle],
    Return[Failure["CWFX4CLoadError", <|"Code" -> status, "Path" -> path,
      "wfxStateOrdinal" -> stateOrdinal, "densityKind" -> densityKind|>], Module]
  ];
  info = getCWFX4CState[handle];
  If[FailureQ[info] || status != 0 || info["wfxStateOrdinal"] =!= stateOrdinal ||
      info["densityKind"] =!= densityKind,
    destroyFn[handle];
    Return[Failure["CWFX4CStateIdentityMismatch", <|"Code" -> If[FailureQ[info], info[[2]]["Code"], status],
      "RequestedStateOrdinal" -> stateOrdinal, "RequestedDensityKind" -> densityKind,
      "Selected" -> info|>], Module]
  ];
  Internal`WithLocalSettings[Null, result = bodyFn[handle, info, evalFn], destroyFn[handle]];
  result
];

aimCEvalWFX4CDensityBatch[path_String, stateOrdinal_Integer, densityKind_String, pts_List,
  derivOrder_Integer: 0] := Module[{result},
  If[derivOrder < 0 || derivOrder > 2 || !aimWFX4CPointsQ[pts],
    Return[Failure["InvalidCWFX4CDensityRequest", <|"Path" -> path,
      "wfxStateOrdinal" -> stateOrdinal, "derivOrder" -> derivOrder|>], Module]
  ];
  result = withCWFX4CDensityState[path, stateOrdinal, densityKind, Function[{handle, info, evalFn}, Module[
    {density, pXYZ, pRho, pGrad, pHess, rc, rho, grad, hess, pointResult},
    density = Table[
      pXYZ = allocDouble[pts[[i]]];
      pRho = allocZeroDouble[1];
      pGrad = allocZeroDouble[3];
      pHess = allocZeroDouble[9];
      rc = evalFn[handle, pXYZ, derivOrder, pRho, pGrad, pHess];
      If[rc != 0,
        Return[Failure["CWFX4CDensityEvalError", <|"Code" -> rc, "PointIndex" -> i|>], Module]
      ];
      rho = First[RawMemoryImport[pRho, {"List", 1}]];
      grad = RawMemoryImport[pGrad, {"List", 3}];
      hess = Partition[RawMemoryImport[pHess, {"List", 9}], 3];
      pointResult = <|"rho" -> rho|>;
      If[derivOrder >= 1, AssociateTo[pointResult, "grad" -> grad]];
      If[derivOrder >= 2, AssociateTo[pointResult, "hess" -> hess]];
      pointResult,
      {i, Length[pts]}
    ];
    Join[info, <|"path" -> path, "density" -> density|>]
  ]]];
  result
];

(* The selected state's spinor 1-RDM, copied as the loader read it: query n with null arrays, then copy *)
aimCWFX4CDensityGetRDM[path_String, stateOrdinal_Integer, densityKind_String] :=
  withCWFX4CDensityState[path, stateOrdinal, densityKind, Function[{handle, info, evalFn}, Module[
    {getFn, pN, rc, n, pRe, pIm},
    getFn = Quiet@Check[ffi["wfx4cGetRDM"], $Failed];
    If[getFn === $Failed || FailureQ[getFn],
      Return[Failure["CWFX4CGetRDMUnavailable", <|"Library" -> $ffiLibPath|>], Module]];
    pN = allocZeroInt32[1];
    rc = getFn[handle, pN, 0, OpaqueRawPointer[0], OpaqueRawPointer[0]];
    n = First[RawMemoryImport[pN, {"List", 1}]];
    If[rc != 0 || n < 1 || n n > 2147483647,
      Return[Failure["CWFX4CGetRDMError", <|"Code" -> rc, "nSpinors" -> n, "Stage" -> "query"|>], Module]];
    pRe = allocZeroDouble[n n];
    pIm = allocZeroDouble[n n];
    rc = getFn[handle, pN, n n, pRe, pIm];
    If[rc != 0,
      Return[Failure["CWFX4CGetRDMError", <|"Code" -> rc, "nSpinors" -> n, "Stage" -> "copy"|>], Module]];
    Join[info, <|"path" -> path, "nSpinors" -> n,
      "re" -> Partition[RawMemoryImport[pRe, {"List", n n}], n],
      "im" -> Partition[RawMemoryImport[pIm, {"List", n n}], n]|>]
  ]]];

aimCStateCheckRDM[nSpinors_, wfxRe_, wfxIm_, nativeForm_, nativeRe_, nativeIm_, controlRe_, controlIm_,
    tolerance_] := Module[
  {fn = "aimCStateCheckRDM", n = nSpinors, tol, m, mats, stateFn, pWRe, pWIm, pNRe, pNIm, pCRe, pCIm, pReport, rc},
  If[!StringQ[$ffiLibPath], Return[Failure["NoLibraryLoaded", <||>], Module]];
  tol = If[NumericQ[tolerance], N[tolerance], $Failed];
  If[!(IntegerQ[n] && 1 <= n <= 2147483647 && IntegerQ[nativeForm] && Abs[nativeForm] <= 2147483647 &&
      Head[tol] === Real && MachineNumberQ[tol]),
    Return[stateCheckBadInput[fn,
      "nSpinors must be a positive integer, nativeForm an int32 integer, and tolerance a machine real"], Module]];
  (* the size C reads of a native or control matrix: n x n in the spinor form, (n/2) x (n/2) in the pair form *)
  m = If[nativeForm === 2, Quotient[n, 2], n];
  mats = {stateRealList[wfxRe, n, n], stateRealList[wfxIm, n, n], stateRealList[nativeRe, m, m],
    If[nativeIm === None, None, stateRealList[nativeIm, m, m]],
    If[controlRe === None, None, stateRealList[controlRe, m, m]],
    If[controlIm === None, None, stateRealList[controlIm, m, m]]};
  If[MemberQ[mats, $Failed],
    Return[stateCheckBadInput[fn,
      "each array must have the size its arguments imply, with machine reals (or Indeterminate or +-Infinity) as entries"],
      Module]];
  stateFn = Quiet@Check[ffi["stateCheckRDM"], $Failed];
  If[stateFn === $Failed || FailureQ[stateFn],
    Return[Failure["CStateCheckUnavailable", <|"Library" -> $ffiLibPath|>], Module]];
  pWRe = allocDoubleIEEE[mats[[1]]];
  pWIm = allocDoubleIEEE[mats[[2]]];
  pNRe = allocDoubleIEEE[mats[[3]]];
  {pNIm, pCRe, pCIm} = stateNullable /@ mats[[4 ;; 6]];
  pReport = RawMemoryExport[{zeroFFIStruct[stateRDMReportFFIType]}, stateRDMReportFFIType];
  rc = stateFn[n, pWRe, pWIm, nativeForm, pNRe, pNIm, pCRe, pCIm, tol, pReport];
  If[rc != 0, Return[Failure["CStateCheckRDMError", <|"Code" -> rc|>], Module]];
  AssociationThread[stateRDMReportKeys, Flatten[RawMemoryRead[pReport]]]
];

aimCStateCheckSpectral[n_, nSupport_, dRe_, dIm_, vRe_, vIm_, occupations_, occupationBound_, nWeights_,
    weights_] := Module[
  {fn = "aimCStateCheckSpectral", bound, mats, stateFn, pDRe, pDIm, pVRe, pVIm, pOcc, pWeights, pReport, rc},
  If[!StringQ[$ffiLibPath], Return[Failure["NoLibraryLoaded", <||>], Module]];
  bound = If[NumericQ[occupationBound], N[occupationBound], $Failed];
  If[!(IntegerQ[n] && 1 <= n <= 2147483647 && IntegerQ[nSupport] && 1 <= nSupport <= 2147483647 &&
      IntegerQ[nWeights] && Abs[nWeights] <= 2147483647 && Head[bound] === Real && MachineNumberQ[bound]),
    Return[stateCheckBadInput[fn,
      "n and nSupport must be positive integers, nWeights an int32 integer, and occupationBound a machine real"],
      Module]];
  mats = {stateRealList[dRe, n, n], stateRealList[dIm, n, n], stateRealList[vRe, n, nSupport],
    stateRealList[vIm, n, nSupport], stateRealVector[occupations, nSupport],
    If[weights === None, None, stateRealVector[weights, nWeights]]};
  If[MemberQ[mats, $Failed],
    Return[stateCheckBadInput[fn,
      "each array must have the size its arguments imply, with machine reals (or Indeterminate or +-Infinity) as entries"],
      Module]];
  stateFn = Quiet@Check[ffi["stateCheckSpectral"], $Failed];
  If[stateFn === $Failed || FailureQ[stateFn],
    Return[Failure["CStateCheckUnavailable", <|"Library" -> $ffiLibPath|>], Module]];
  pDRe = allocDoubleIEEE[mats[[1]]];
  pDIm = allocDoubleIEEE[mats[[2]]];
  pVRe = allocDoubleIEEE[mats[[3]]];
  pVIm = allocDoubleIEEE[mats[[4]]];
  pOcc = allocDoubleIEEE[mats[[5]]];
  (* no weights is a null pointer, not an exported empty list *)
  pWeights = If[mats[[6]] === None || mats[[6]] === {}, OpaqueRawPointer[0], allocDoubleIEEE[mats[[6]]]];
  pReport = RawMemoryExport[{zeroFFIStruct[stateSpectralReportFFIType]}, stateSpectralReportFFIType];
  rc = stateFn[n, nSupport, pDRe, pDIm, pVRe, pVIm, pOcc, bound, nWeights, pWeights, pReport];
  If[rc != 0, Return[Failure["CStateCheckSpectralError", <|"Code" -> rc|>], Module]];
  AssociationThread[stateSpectralReportKeys, Flatten[RawMemoryRead[pReport]]]
];

aimCStateCheckSCF[nPairs_, nLarge_, nSmall_, nProbes_, wfxOccupations_, nativeOccupations_, wfxEnergies_,
    nativeEnergies_, wfxLarge_, nativeLarge_, wfxSmall_, nativeSmall_, largeValues_, smallValues_, tolerances_] :=
  Module[
    {fn = "aimCStateCheckSCF", tol, arrays, stateFn, pointers, pTolerances, pReport, rc},
    If[!StringQ[$ffiLibPath], Return[Failure["NoLibraryLoaded", <||>], Module]];
    If[!AllTrue[{nPairs, nLarge, nSmall, nProbes}, IntegerQ[#] && 1 <= # <= 2147483647 &],
      Return[stateCheckBadInput[fn, "nPairs, nLarge, nSmall and nProbes must be integers from 1 to 2147483647"],
        Module]];
    tol = stateSCFToleranceList[tolerances];
    If[tol === $Failed,
      Return[stateCheckBadInput[fn, "tolerances must be None, a list of seven reals, or an Association with the keys " <>
        "of aim_state_scf_tolerances"], Module]];
    arrays = {stateRealVector[wfxOccupations, nPairs], stateRealVector[nativeOccupations, nPairs],
      stateRealVector[wfxEnergies, nPairs], stateRealVector[nativeEnergies, nPairs],
      stateRealArray[wfxLarge, {nPairs, nLarge, 4}], stateRealArray[nativeLarge, {nPairs, nLarge, 4}],
      stateRealArray[wfxSmall, {nPairs, nSmall, 4}], stateRealArray[nativeSmall, {nPairs, nSmall, 4}],
      stateRealArray[largeValues, {nProbes, nLarge}], stateRealArray[smallValues, {nProbes, nSmall}]};
    If[MemberQ[arrays, $Failed],
      Return[stateCheckBadInput[fn,
        "each array must have the size its arguments imply, with machine reals (or Indeterminate or +-Infinity) as entries"],
        Module]];
    stateFn = Quiet@Check[ffi["stateCheckSCF"], $Failed];
    If[stateFn === $Failed || FailureQ[stateFn],
      Return[Failure["CStateCheckUnavailable", <|"Library" -> $ffiLibPath|>], Module]];
    pointers = allocDoubleIEEE /@ arrays;
    (* no tolerances is a null pointer: C then uses the published bounds *)
    pTolerances = If[tol === None, OpaqueRawPointer[0], allocDoubleIEEE[tol]];
    pReport = RawMemoryExport[{zeroFFIStruct[stateSCFReportFFIType]}, stateSCFReportFFIType];
    rc = stateFn[nPairs, nLarge, nSmall, nProbes, Sequence @@ pointers, pTolerances, pReport];
    If[rc != 0, Return[Failure["CStateCheckSCFError", <|"Code" -> rc|>], Module]];
    AssociationThread[stateSCFReportKeys, Flatten[RawMemoryRead[pReport]]]
  ];

aimCBoysBatch[mMax_Integer, tList_List] := Module[{nPts, pT, pOut, rc, flat},
  nPts = Length[tList];
  pT = allocDouble[tList];
  pOut = allocZeroDouble[nPts * (mMax + 1)];
  rc = ffi["boysBatch"][mMax, nPts, pT, pOut];
  flat = RawMemoryImport[pOut, {"List", nPts * (mMax + 1)}];
  If[rc != 0, Return[Failure["CBoysError", <|"Code" -> rc|>], Module]];
  Partition[flat, mMax + 1]
];

(* Wavefunction sources. Every call takes either a spec Association (the one of AIM`aimCreateGTOWfn; a handle is
   made and released inside the call) or a persistent handle aimCWfnHandle[id] from aimCLoadWfn / aimCCreateWfn.
   C trusts the array sizes it is given, so the shapes are checked here. *)
If[!AssociationQ[$handles], $handles = <||>];
If[!IntegerQ[$handleCount], $handleCount = 0];

nullPtrQ[p_] := MatchQ[p, OpaqueRawPointer[0]] || TrueQ[Quiet[NullRawPointerQ[p]]];
realQ[x_] := NumericQ[x] && Element[N[x], Reals];
realsQ[x_] := AllTrue[Flatten[{x}], realQ];
pointsQ[x_] := MatrixQ[x, NumericQ] && Dimensions[x][[2]] === 3 && realsQ[x];
vec3Q[x_] := VectorQ[x, NumericQ] && Length[x] === 3 && realsQ[x];
int32Q[x_] := IntegerQ[x] && -2147483648 <= x <= 2147483647;

(* a C string: UTF-8 bytes and the terminating zero; a path with an embedded zero would be cut short, so it is refused *)
cPathQ[s_] := StringQ[s] && s =!= "" && !StringContainsQ[s, FromCharacterCode[0]];
cStringPtr[s_String] := RawMemoryExport[Join[ToCharacterCode[s, "UTF-8"], {0}], "UnsignedInteger8"];
expandAimH5Spec[s_String] := Module[{pos = StringPosition[s, "#"], k, pfx, sfx},
  If[pos === {}, ExpandFileName[s],
    k = Last[pos][[1]];
    pfx = If[k > 1, StringTake[s, k - 1], ""];
    sfx = StringDrop[s, k];
    If[pfx =!= "" && sfx =!= "" && (StringMatchQ[pfx, ___ ~~ (".aimh5" | ".h5"), IgnoreCase -> True] || FileExistsQ[pfx]),
      ExpandFileName[pfx] <> "#" <> sfx,
      ExpandFileName[s]
    ]
  ]
];

(* the first shape fault of a spec, as a string; None if there is none. Values (finiteness, exponent range, 1*^6 bohr) are judged by C or below *)
specFault[spec_Association] := Module[{z, xyz, sh, cart, occ, c, nao, modes},
  If[!AllTrue[{"atomicZ", "atomXYZ", "shells", "noOcc", "noC"}, KeyExistsQ[spec, #] &], Return["MissingKey", Module]];
  {z, xyz, sh, occ, c} = Lookup[spec, {"atomicZ", "atomXYZ", "shells", "noOcc", "noC"}];
  cart = Lookup[spec, "cart", 0];
  Which[
    !(VectorQ[z] && Length[z] >= 1), "atomicZ",
    !(MatrixQ[xyz] && Dimensions[xyz] === {Length[z], 3}), "atomXYZ",
    !MemberQ[{0, 1}, cart], "cart",
    !(ListQ[sh] && Length[sh] >= 1 && AllTrue[sh, AssociationQ]), "shells",
    !AllTrue[sh, IntegerQ[#["atom"]] && 1 <= #["atom"] <= Length[z] &], "shellAtom",
    !AllTrue[sh, VectorQ[#["exponents"]] && Length[#["exponents"]] >= 1 && VectorQ[#["coeffs"]] &&
        Length[#["coeffs"]] === Length[#["exponents"]] &], "shellPrimitives",
    !(VectorQ[occ] && Length[occ] >= 1), "noOcc",
    True,
      nao = Total[Map[aimCShellNComp[#["l"], cart] &, sh]];
      modes = Lookup[spec, "cumulantModes", Automatic];
      Which[
        !(MatrixQ[c] && Dimensions[c] === {Length[occ], nao}), "noC",
        ListQ[modes] && !modesShapeQ[modes, nao], "cumulantModes",
        True, None]
  ]
];

modesShapeQ[modes_List, nao_] := AllTrue[modes, AssociationQ[#] && realQ[#["lambda"]] &&
    MatrixQ[#["aoMat"]] && Dimensions[#["aoMat"]] === {nao, nao} && realsQ[#["aoMat"]] &];

specNumbersQ[spec_Association] := realsQ[{spec["atomicZ"], spec["atomXYZ"], spec["noOcc"], spec["noC"],
      Lookup[spec["shells"], "exponents"], Lookup[spec["shells"], "coeffs"]}] &&
  AllTrue[Flatten[Lookup[spec["shells"], "exponents"]], 1.*^-30 <= N[#] <= 1.*^30 &];

(* a new C handle from a spec, or Failure; the caller releases it *)
newCWfn[spec_Association] := Module[
  {atomicZ, atomXYZ, shells, cart, coeffsNorm, noOcc, noC, ls, fault, wfnPtr, modes, rc},
  ls = If[ListQ[Lookup[spec, "shells"]], Quiet[Lookup[spec["shells"], "l"]], {}];
  (* aim_wfn_create_gto returns no handle for angular momentum outside 0..6 *)
  If[!AllTrue[ls, IntegerQ[#] && 0 <= # <= 6 &],
    Return[Failure["UnsupportedAngularMomentum", <|"l" -> ls, "Maximum" -> 6|>], Module]];
  fault = specFault[spec];
  If[fault =!= None, Return[Failure["InvalidSpec", <|"Fault" -> fault|>], Module]];
  (* nor for an exponent outside [1*^-30, 1*^30] or any number that is not real and finite *)
  If[!specNumbersQ[spec], Return[Failure["InvalidNumber", <||>], Module]];
  atomicZ = N[spec["atomicZ"]];
  atomXYZ = N[spec["atomXYZ"]];
  shells = spec["shells"];
  cart = Lookup[spec, "cart", 0];
  coeffsNorm = Lookup[spec, "coeffsAreNorm", 1];
  noOcc = N[spec["noOcc"]];
  noC = N[spec["noC"]];
  wfnPtr = ffi["wfnCreate"][
    Length[atomicZ], allocDouble[atomicZ], allocDouble[atomXYZ],
    Length[shells], allocInt32[Map[#["atom"] - 1 &, shells]], allocInt32[Map[#["l"] &, shells]],
    allocInt32[Map[Length[#["exponents"]] &, shells]],
    allocDouble[Map[#["exponents"] &, shells]], allocDouble[Map[#["coeffs"] &, shells]],
    cart, coeffsNorm,
    Length[noOcc], allocDouble[noOcc], allocDouble[noC]
  ];
  (* C refuses here, among others, a coordinate beyond 1*^6 bohr *)
  If[nullPtrQ[wfnPtr], Return[Failure["CWfnCreateRefused", <||>], Module]];
  modes = Lookup[spec, "cumulantModes", Automatic];
  If[ListQ[modes] && Length[modes] > 0,
    rc = setModesPtr[wfnPtr, modes];
    If[rc != 0,
      ffi["wfnDestroy"][wfnPtr];
      Return[Failure["CCumulantError", <|"Code" -> rc|>], Module]]
  ];
  wfnPtr
];

setModesPtr[wfnPtr_, modes_List] := If[modes === {},
  ffi["wfnSetCumulant"][wfnPtr, 0, allocZeroDouble[1], allocZeroDouble[1]],
  ffi["wfnSetCumulant"][wfnPtr, Length[modes], allocDouble[Map[#["lambda"] &, modes]],
    allocDouble[Map[#["aoMat"] &, modes]]]
];

registerHandle[ptr_, extra_Association] := (
  $handleCount++;
  $handles[$handleCount] = Join[<|"ptr" -> ptr|>, extra];
  aimCWfnHandle[$handleCount]
);

withCWfn[aimCWfnHandle[id_], bodyFn_] := If[KeyExistsQ[$handles, id],
  bodyFn[$handles[id]["ptr"]],
  Failure["CWfnDestroyed", <|"Handle" -> id|>]
];

withCWfn[spec_Association, bodyFn_] := Module[{ptr = newCWfn[spec]},
  If[FailureQ[ptr], Return[ptr, Module]];
  WithCleanup[bodyFn[ptr], ffi["wfnDestroy"][ptr]]
];

(* anything else is no source: a Failure passes through, so that calls can be nested *)
withCWfn[f_Failure, _] := f;
withCWfn[source_, _] := Failure["InvalidWfnSource", <|"Head" -> Head[source]|>];

(* a handle made from a spec keeps the spec's nuclei, which are exact; a loaded file's are read back (geometryPtr) *)
aimCCreateWfn[spec_Association] := Module[{ptr = newCWfn[spec]},
  If[FailureQ[ptr], ptr,
    registerHandle[ptr, <|"geometry" -> <|"atomicZ" -> N[spec["atomicZ"]], "atomXYZ" -> N[spec["atomXYZ"]]|>|>]]
];

$formatNames = {"Unknown", "WFNClassic", "WideWFN", "WFX10", "PGAWFX20", "AIMWFX3", "AIM_H5"};

aimCLoadWfn[path_String] := Module[{pFmt, pErr, pPerm, pSt, ptr, st, fmt},
  If[!cPathQ[path], Return[Failure["InvalidPath", <|"Path" -> path|>], Module]];
  pFmt = allocZeroInt32[1];
  pErr = allocZeroDouble[1];
  pPerm = allocZeroInt32[1];
  pSt = allocZeroInt32[1];
  ptr = ffi["wfnLoadFile"][cStringPtr[expandAimH5Spec[path]], pFmt, pErr, pPerm, pSt];
  st = First[RawMemoryImport[pSt, {"List", 1}]];
  (* C returns NULL with the status when a load fails; a handle that came with an error status would not be kept *)
  If[!nullPtrQ[ptr] && st != 0, ffi["wfnDestroy"][ptr]];
  If[nullPtrQ[ptr] || st != 0, Return[Failure["CWfnLoadError", <|"Code" -> st, "Path" -> path|>], Module]];
  fmt = First[RawMemoryImport[pFmt, {"List", 1}]];
  registerHandle[ptr, <|"load" -> <|"path" -> path, "format" -> fmt,
    "formatName" -> If[0 <= fmt < Length[$formatNames], $formatNames[[fmt + 1]], "Unknown"],
    "orthoError" -> First[RawMemoryImport[pErr, {"List", 1}]],
    "permRepaired" -> First[RawMemoryImport[pPerm, {"List", 1}]], "status" -> st|>|>]
];

aimCDestroyWfn[aimCWfnHandle[id_]] := If[KeyExistsQ[$handles, id],
  ffi["wfnDestroy"][$handles[id]["ptr"]];
  KeyDropFrom[$handles, id];
  Null,
  Failure["CWfnDestroyed", <|"Handle" -> id|>]
];

(* a path or a spec only: a handle that the caller made stays the caller's to release *)
SetAttributes[aimCWithWfn, HoldRest];
aimCWithWfn[source : _String | _Association, f_] := Module[{h},
  h = If[StringQ[source], aimCLoadWfn[source], aimCCreateWfn[source]];
  If[FailureQ[h], Return[h, Module]];
  WithCleanup[f[h], aimCDestroyWfn[h]]
];

xcTierNames = {"NONE", "EXACT_2RDM", "LOWRANK_MODES", "KS_DFT", "HF_EXCHANGE", "UNAVAILABLE"};

xcInfoPtr[ptr_] := Module[{pT = allocZeroInt32[1], pR = allocZeroDouble[1], pL = allocZeroDouble[1], rc, t},
  rc = ffi["wfnXCInfo"][ptr, pT, pR, pL];
  If[rc != 0, Return[Failure["CXCInfoError", <|"Code" -> rc|>], Module]];
  t = First[RawMemoryImport[pT, {"List", 1}]];
  <|"xcTier" -> t, "xcTierName" -> If[0 <= t <= 5, xcTierNames[[t + 1]], "?"],
    "truncResidual" -> First[RawMemoryImport[pR, {"List", 1}]], "lambdaC" -> First[RawMemoryImport[pL, {"List", 1}]]|>
];

aimCXCInfo[source_] := withCWfn[source, Function[{ptr}, xcInfoPtr[ptr]]];

(* a number as printf writes it, read as a machine number *)
cNumber[s_String] := Module[{p = StringSplit[s, "e"]},
  N[ToExpression[First[p] <> "`30"] 10^If[Length[p] == 2, ToExpression[StringDelete[p[[2]], "+"]], 0]]];

(* C has no accessor for the nuclei of a handle: they are read back from a Wide-WFN written to a temporary file, which
   holds coordinates with 17 digits and charges with 10 decimals *)
geometryPtr[ptr_] := Module[{file = ExpandFileName[CreateFile[]], rc, lines, rows},
  WithCleanup[
    rc = ffi["wfnWriteWide"][ptr, cStringPtr[file]];
    If[rc != 0,
      Failure["CGeometryError", <|"Code" -> rc|>],
      lines = Take[StringSplit[ReadString[file], "\n"], 2 + ffi["wfnNAtoms"][ptr]];
      rows = Map[StringSplit, Drop[lines, 2]];
      <|"atomicZ" -> Map[cNumber[#[[-1]]] &, rows],
        "atomXYZ" -> Map[Map[cNumber, #[[5 ;; 7]]] &, rows]|>],
    DeleteFile[file]]
];

geometryFor[spec_Association, ptr_] := <|"atomicZ" -> N[spec["atomicZ"]], "atomXYZ" -> N[spec["atomXYZ"]]|>;
geometryFor[aimCWfnHandle[id_], ptr_] :=
  If[KeyExistsQ[$handles[id], "geometry"], $handles[id]["geometry"], geometryPtr[ptr]];

aimCWfnInfo[source : _Association | _aimCWfnHandle] := withCWfn[
  source,
  Function[{ptr},
    Module[{geom = geometryFor[source, ptr], xc = xcInfoPtr[ptr]},
      If[FailureQ[geom], Return[geom, Module]];
      If[FailureQ[xc], Return[xc, Module]];
      Join[
        <|"nAtoms" -> ffi["wfnNAtoms"][ptr], "nAO" -> ffi["wfnNAO"][ptr], "nElectrons" -> ffi["wfnNElec"][ptr]|>,
        geom,
        xc,
        If[MatchQ[source, _aimCWfnHandle], Lookup[Lookup[$handles, First[source], <||>], "load", <||>], <||>]
      ]
    ]
  ]
];

(* the setters change a handle, so they take handles only *)
aimCSetRHFExchangeCumulant[h_aimCWfnHandle] := withCWfn[h, Function[{p}, ffi["wfnSetRHF"][p]]];
aimCSet1eExactCumulant[h_aimCWfnHandle] := withCWfn[h, Function[{p}, ffi["wfnSet1e"][p]]];
aimCSetXCMetadata[h_aimCWfnHandle, tier_Integer, resid_, lambdaC_] := withCWfn[h,
  Function[{p},
    (* tier is enum aim_xc_tier, 0 to 5; C refuses a negative Compton wavelength *)
    If[!(MemberQ[Range[0, 5], tier] && realQ[resid] && realQ[lambdaC]),
      Failure["InvalidArgument", <|"Function" -> "aimCSetXCMetadata"|>],
      ffi["wfnSetXCMeta"][p, tier, N[resid], N[lambdaC]]]]];
aimCSetCumulantModes[h_aimCWfnHandle, modes_List] := withCWfn[h,
  Function[{p},
    If[!modesShapeQ[modes, ffi["wfnNAO"][p]], Failure["InvalidSpec", <|"Fault" -> "cumulantModes"|>],
      setModesPtr[p, modes]]]];

aimCSetActive2RDM[h_aimCWfnHandle, a_Association] := withCWfn[h,
  Function[{p},
    Module[{nao, nIn, nAct, inIdx, actIdx, ref, d1, d2},
      nao = ffi["wfnNAO"][p];
      nIn = Lookup[a, "nInact", 0];
      nAct = Lookup[a, "nAct", 0];
      (* C takes at most 46340 orbitals, and the bound keeps a mistaken count from building a huge index list;
         a negative count goes to C, which refuses it *)
      If[!(int32Q[nIn] && int32Q[nAct] && nIn <= 46340 && nAct <= 46340),
        Return[Failure["InvalidSpec", <|"Fault" -> "counts"|>], Module]];
      (* The header lets C take NULL index arrays for the default ranges 0 .. n_inact - 1 and n_inact .. n_inact + n_act - 1.
         The bridge builds those ranges itself, to check them against the rows of refMOs, and passes explicit arrays, which
         are the same indices; an empty array goes as one zero that C does not read, its count being zero. *)
      inIdx = Replace[Lookup[a, "inactIdx", Automatic], Automatic :> Range[0, nIn - 1]];
      actIdx = Replace[Lookup[a, "actIdx", Automatic], Automatic :> Range[nIn, nIn + nAct - 1]];
      ref = Lookup[a, "refMOs", None];
      d1 = Flatten[{Lookup[a, "rdm1", {}]}];
      d2 = Flatten[{Lookup[a, "rdm2", {}]}];
      If[nIn >= 0 && nAct >= 0 && !(VectorQ[inIdx, int32Q] && Length[inIdx] === nIn && VectorQ[actIdx, int32Q] &&
            Length[actIdx] === nAct && Length[d1] === nAct^2 && Length[d2] === nAct^4),
        Return[Failure["InvalidSpec", <|"Fault" -> "sizes"|>], Module]];
      (* C cannot know the number of rows of the reference orbitals *)
      If[ref =!= None && !(MatrixQ[ref] && Dimensions[ref][[2]] === nao && VectorQ[Join[inIdx, actIdx], int32Q] &&
            AllTrue[Join[inIdx, actIdx], 0 <= # < Length[ref] &] && AllTrue[Flatten[ref], stateRealEntryQ]),
        Return[Failure["InvalidSpec", <|"Fault" -> "refMOs"|>], Module]];
      If[!AllTrue[Join[d1, d2], stateRealEntryQ], Return[Failure["InvalidSpec", <|"Fault" -> "values"|>], Module]];
      (* Indeterminate and +-Infinity are written as NaN and +-Inf, so that C refuses them (AIM_ERR_UNSUPPORTED) and
         withholds the pair density *)
      If[ref === None,
        ffi["wfnSetAct"][p, nIn, allocInt32Pad[inIdx], nAct, allocInt32Pad[actIdx], OpaqueRawPointer[0],
          allocDoubleIEEE[d1], allocDoubleIEEE[d2]],
        ffi["wfnSetActRef"][p, nIn, allocInt32Pad[inIdx], nAct, allocInt32Pad[actIdx], allocDoubleIEEE[Flatten[ref]],
          allocDoubleIEEE[d1], allocDoubleIEEE[d2]]
      ]
    ]
  ]
];

allocInt32Pad[l_List] := If[l === {}, allocZeroInt32[1], allocInt32[l]];

writeWfn[key_String, source_, path_String] :=
  If[!cPathQ[path], Failure["InvalidPath", <|"Path" -> path|>],
    withCWfn[source, Function[{p}, ffi[key][p, cStringPtr[ExpandFileName[path]]]]]];
aimCWriteWideWfn[source_, path_String] := writeWfn["wfnWriteWide", source, path];
aimCWriteWFX3[source_, path_String] := writeWfn["wfnWriteWFX3", source, path];
aimCHasHDF5[] := TrueQ[ffi["hasHDF5"][] != 0];
aimCIsH5File[path_String] := If[!cPathQ[path], False, TrueQ[ffi["isAimH5"][cStringPtr[expandAimH5Spec[path]]] != 0]];
aimCWfxToH5[wfxPath_String, h5Path_String] :=
  If[!cPathQ[wfxPath] || !cPathQ[h5Path], Failure["InvalidPath", <|"WfxPath" -> wfxPath, "AimH5Path" -> h5Path|>],
    ffi["wfxToAimH5"][cStringPtr[ExpandFileName[wfxPath]], cStringPtr[expandAimH5Spec[h5Path]]]];
aimCH5ToWfx[h5Path_String, wfxPath_String] :=
  If[!cPathQ[h5Path] || !cPathQ[wfxPath], Failure["InvalidPath", <|"AimH5Path" -> h5Path, "WfxPath" -> wfxPath|>],
    ffi["aimH5ToWfx"][cStringPtr[expandAimH5Spec[h5Path]], cStringPtr[ExpandFileName[wfxPath]]]];
aimCWfxAugmentFromH5[inWfxPath_String, h5Path_String, outWfxPath_String] :=
  If[!cPathQ[inWfxPath] || !cPathQ[h5Path] || !cPathQ[outWfxPath],
    Failure["InvalidPath", <|"InWfxPath" -> inWfxPath, "AimH5Path" -> h5Path, "OutWfxPath" -> outWfxPath|>],
    ffi["wfxAugFromH5"][cStringPtr[ExpandFileName[inWfxPath]], cStringPtr[expandAimH5Spec[h5Path]], cStringPtr[ExpandFileName[outWfxPath]]]];
aimCH5PopulateMDIntegrals[source_, h5Path_String, include2e_Integer: 1, asSparseCOO_Integer: 1, tau_: 1.*^-13,
  backend_Integer: 2, nThreads_Integer: $ProcessorCount] := Module[{nt, ctx, rc},
  If[!cPathQ[h5Path] || !realQ[tau], Return[Failure["InvalidArgument", <|"Function" -> "aimCH5PopulateMDIntegrals"|>], Module]];
  nt = Replace[nThreads, Automatic :> $ProcessorCount];
  withCWfn[source, Function[{p},
    ctx = newCtx[backend, nt];
    If[FailureQ[ctx], ctx,
      rc = ffi["aimH5PopMD"][ctx, p, cStringPtr[expandAimH5Spec[h5Path]], include2e, asSparseCOO, N[tau]];
      ffi["ctxDestroy"][ctx];
      rc
    ]
  ]]
];
aimCH5ReadCoreEnergy[h5Path_String] := Module[{pOut, rc},
  If[!cPathQ[h5Path], Return[Failure["InvalidPath", <|"AimH5Path" -> h5Path|>], Module]];
  pOut = allocZeroDouble[1];
  rc = ffi["aimH5CoreE"][cStringPtr[expandAimH5Spec[h5Path]], pOut];
  If[rc != 0, Return[Failure["CAimH5Error", <|"Code" -> rc|>], Module]];
  First[RawMemoryImport[pOut, {"List", 1}]]
];
aimCH5ReadInt1eMatrix[h5Path_String, name_String] := Module[{pC, pR, pK, rc, nc, nr, nk, cap, pBuf, flat, ep},
  If[!cPathQ[h5Path] || name === "", Return[Failure["InvalidArgument", <|"Function" -> "aimCH5ReadInt1eMatrix"|>], Module]];
  ep = expandAimH5Spec[h5Path];
  pC = allocZeroInt32[1]; pR = allocZeroInt32[1]; pK = allocZeroInt32[1];
  rc = ffi["aimH5Int1e"][cStringPtr[ep], cStringPtr[name], pC, pR, pK, 0, OpaqueRawPointer[0]];
  If[rc != 0, Return[Failure["CAimH5Error", <|"Code" -> rc|>], Module]];
  nc = First[RawMemoryImport[pC, {"List", 1}]];
  nr = First[RawMemoryImport[pR, {"List", 1}]];
  nk = First[RawMemoryImport[pK, {"List", 1}]];
  cap = nc * nr * nk;
  pBuf = allocZeroDouble[cap];
  rc = ffi["aimH5Int1eW"][cStringPtr[ep], cStringPtr[name], pC, pR, pK, cap, pBuf];
  If[rc != 0, Return[Failure["CAimH5Error", <|"Code" -> rc|>], Module]];
  flat = RawMemoryImport[pBuf, {"List", cap}];
  If[nc == 1, ArrayReshape[flat, {nr, nk}], ArrayReshape[flat, {nc, nr, nk}]]
];
aimCH5ReadERIDense[h5Path_String] := Module[{pN, rc, n, cap, pBuf, flat, ep},
  If[!cPathQ[h5Path], Return[Failure["InvalidPath", <|"AimH5Path" -> h5Path|>], Module]];
  ep = expandAimH5Spec[h5Path];
  pN = allocZeroInt32[1];
  rc = ffi["aimH5ERI"][cStringPtr[ep], pN, 0, OpaqueRawPointer[0]];
  If[rc != 0, Return[Failure["CAimH5Error", <|"Code" -> rc|>], Module]];
  n = First[RawMemoryImport[pN, {"List", 1}]];
  cap = n^4;
  pBuf = allocZeroDouble[cap];
  rc = ffi["aimH5ERIW"][cStringPtr[ep], pN, cap, pBuf];
  If[rc != 0, Return[Failure["CAimH5Error", <|"Code" -> rc|>], Module]];
  flat = RawMemoryImport[pBuf, {"List", cap}];
  ArrayReshape[flat, {n, n, n, n}]
];
aimCH5ReadTopology[h5Path_String] := Module[{pN, pRep, rc, n, rep, pCPs, cps, ep},
  If[!cPathQ[h5Path], Return[Failure["InvalidPath", <|"AimH5Path" -> h5Path|>], Module]];
  ep = expandAimH5Spec[h5Path];
  pN = allocZeroInt32[1];
  pRep = RawMemoryExport[{zeroFFIStruct[cpSearchReportFFIType]}, cpSearchReportFFIType];
  rc = ffi["aimH5ReadTop"][cStringPtr[ep], pN, 0, OpaqueRawPointer[0], pRep];
  If[rc != 0, Return[Failure["CAimH5Error", <|"Code" -> rc|>], Module]];
  n = First[RawMemoryImport[pN, {"List", 1}]];
  rep = Flatten[RawMemoryRead[pRep]];
  cps = If[n > 0,
    pCPs = RawMemoryExport[ConstantArray[zeroFFIStruct[cpFFIType], n], cpFFIType];
    rc = ffi["aimH5ReadTopW"][cStringPtr[ep], pN, n, pCPs, pRep];
    If[rc != 0, Return[Failure["CAimH5Error", <|"Code" -> rc|>], Module]];
    Table[With[{b = Flatten[RawMemoryRead[pCPs, i - 1]]},
      <|"xyz" -> b[[1 ;; 3]], "rho" -> b[[4]], "gradNorm" -> b[[5]], "hessEig" -> b[[6 ;; 8]], "laplacian" -> b[[9]],
        "krawczykRadius" -> b[[10]], "rank" -> Round[b[[11]]], "signature" -> Round[b[[12]]], "type" -> Round[b[[13]]],
        "localTestPassed" -> Round[b[[14]]]|>], {i, n}],
    {}];
  <|"nCPs" -> n,
    "poincareHopf" -> Round[rep[[8]]],
    "counts" -> Round[rep[[4 ;; 7]]],
    "criticalPoints" -> cps|>
];
aimCH5ReadBasins[h5Path_String] := Module[{pN, pIqa, rc, n, hasIqa, pAt, pErr, ep},
  If[!cPathQ[h5Path], Return[Failure["InvalidPath", <|"AimH5Path" -> h5Path|>], Module]];
  ep = expandAimH5Spec[h5Path];
  pN = allocZeroInt32[1]; pIqa = allocZeroInt32[1];
  rc = ffi["aimH5ReadBas"][cStringPtr[ep], pN, pIqa, 0, OpaqueRawPointer[0], OpaqueRawPointer[0]];
  If[rc != 0, Return[Failure["CAimH5Error", <|"Code" -> rc|>], Module]];
  n = First[RawMemoryImport[pN, {"List", 1}]];
  hasIqa = First[RawMemoryImport[pIqa, {"List", 1}]];
  pAt = RawMemoryExport[ConstantArray[zeroFFIStruct[atomResultFFIType], n], atomResultFFIType];
  pErr = RawMemoryExport[ConstantArray[zeroFFIStruct[basinErrorFFIType], n], basinErrorFFIType];
  rc = ffi["aimH5ReadBasW"][cStringPtr[ep], pN, pIqa, n, pAt, pErr];
  If[rc != 0, Return[Failure["CAimH5Error", <|"Code" -> rc|>], Module]];
  <|"nAtoms" -> n, "hasIQA" -> (hasIqa != 0),
    "atoms" -> atomStructC /@ readRecords[pAt, n],
    "errors" -> basinErrorC /@ readRecords[pErr, n]|>
];
aimCH5RunProject[h5Path_String, computeIQA_Integer: 1, populateIntegrals_Integer: 1,
  backend_Integer: 2, nThreads_Integer: $ProcessorCount] := Module[{ctx, pNCP, pNAt, rc, ncp, nat},
  If[!cPathQ[h5Path], Return[Failure["InvalidPath", <|"AimH5Path" -> h5Path|>], Module]];
  If[!(int32Q[computeIQA] && int32Q[populateIntegrals]),
    Return[Failure["InvalidArgument", <|"Function" -> "aimCH5RunProject"|>], Module]];
  ctx = newCtx[backend, nThreads];
  If[FailureQ[ctx], Return[ctx, Module]];
  pNCP = allocZeroInt32[1]; pNAt = allocZeroInt32[1];
  rc = ffi["aimH5RunProj"][ctx, cStringPtr[expandAimH5Spec[h5Path]], computeIQA, populateIntegrals, pNCP, pNAt];
  ncp = First[RawMemoryImport[pNCP, {"List", 1}]];
  nat = First[RawMemoryImport[pNAt, {"List", 1}]];
  ffi["ctxDestroy"][ctx];
  If[!MemberQ[{0, -6}, rc], Return[Failure["CAimH5Error", <|"Code" -> rc|>], Module]];
  <|"status" -> rc, "nCPs" -> ncp, "nAtoms" -> nat|>
];
aimCH5SetLibver[low_Integer, high_Integer] := (
  If[!(int32Q[low] && int32Q[high]), Return[Failure["InvalidArgument", <|"Function" -> "aimCH5SetLibver"|>]]];
  ffi["aimH5SetLibver"][low, high]
);
aimCH5GetFileLibver[h5Path_String] := Module[{pLow, pHigh, rc},
  If[!cPathQ[h5Path], Return[Failure["InvalidPath", <|"AimH5Path" -> h5Path|>], Module]];
  pLow = allocZeroInt32[1]; pHigh = allocZeroInt32[1];
  rc = ffi["aimH5FileLibver"][cStringPtr[expandAimH5Spec[h5Path]], pLow, pHigh];
  If[rc != 0, Return[Failure["CAimH5Error", <|"Code" -> rc|>], Module]];
  {First[RawMemoryImport[pLow, {"List", 1}]], First[RawMemoryImport[pHigh, {"List", 1}]]}
];
aimCH5ProjectCreate[h5Path_String, title_String: "AIM Project"] := (
  If[!cPathQ[h5Path] || !StringQ[title], Return[Failure["InvalidPath", <|"AimH5Path" -> h5Path|>]]];
  ffi["aimH5ProjCreate"][cStringPtr[ExpandFileName[h5Path]], cStringPtr[title]]
);
aimCH5AddWfxMolecule[h5Path_String, molId_String, wfxPath_String] := (
  If[!cPathQ[h5Path] || !cPathQ[molId] || !cPathQ[wfxPath],
    Return[Failure["InvalidArgument", <|"Function" -> "aimCH5AddWfxMolecule"|>]]];
  ffi["aimH5AddWfxMol"][cStringPtr[ExpandFileName[h5Path]], cStringPtr[molId], cStringPtr[ExpandFileName[wfxPath]]]
);
aimCH5ListMolecules[h5Path_String] := Module[{ep, pCnt, rc, cnt, cap = 260, pBuf, bytes},
  If[!cPathQ[h5Path], Return[Failure["InvalidPath", <|"AimH5Path" -> h5Path|>], Module]];
  ep = ExpandFileName[h5Path];
  pCnt = allocZeroInt32[1];
  rc = ffi["aimH5MolCount"][cStringPtr[ep], pCnt];
  If[rc != 0, Return[Failure["CAimH5Error", <|"Code" -> rc|>], Module]];
  cnt = First[RawMemoryImport[pCnt, {"List", 1}]];
  Table[
    pBuf = RawMemoryExport[ConstantArray[0, cap], "UnsignedInteger8"];
    rc = ffi["aimH5MolId"][cStringPtr[ep], i - 1, cap, pBuf];
    If[rc != 0, Return[Failure["CAimH5Error", <|"Code" -> rc|>], Module]];
    bytes = RawMemoryImport[pBuf, {"List", cap}];
    FromCharacterCode[TakeWhile[bytes, # != 0 &], "UTF-8"],
    {i, cnt}
  ]
];
aimCH5RunAllMolecules[h5Path_String, computeIQA_Integer: 1, populateIntegrals_Integer: 1,
  backend_Integer: 2, nThreads_Integer: $ProcessorCount] := Module[{ctx, pNDone, rc, nd},
  If[!cPathQ[h5Path], Return[Failure["InvalidPath", <|"AimH5Path" -> h5Path|>], Module]];
  If[!(int32Q[computeIQA] && int32Q[populateIntegrals]),
    Return[Failure["InvalidArgument", <|"Function" -> "aimCH5RunAllMolecules"|>], Module]];
  ctx = newCtx[backend, nThreads];
  If[FailureQ[ctx], Return[ctx, Module]];
  pNDone = allocZeroInt32[1];
  rc = ffi["aimH5RunAllMol"][ctx, cStringPtr[ExpandFileName[h5Path]], computeIQA, populateIntegrals, pNDone];
  nd = First[RawMemoryImport[pNDone, {"List", 1}]];
  ffi["ctxDestroy"][ctx];
  If[!MemberQ[{0, -6}, rc], Return[Failure["CAimH5Error", <|"Code" -> rc|>], Module]];
  <|"status" -> rc, "nDone" -> nd|>
];
aimCH5BuildAndStoreApproxDensity[h5Spec_String, lmax_Integer: 2, options_Association: <||>,
  backend_Integer: 2, nThreads_Integer: $ProcessorCount] := Module[{vals, ctx, pOpt, rc},
  If[!cPathQ[h5Spec], Return[Failure["InvalidPath", <|"AimH5Spec" -> h5Spec|>], Module]];
  vals = {lmax, 0, N[Lookup[options, "rhoFloor", 0.]], N[Lookup[options, "boxMargin", 0.]], N[Lookup[options, "ratio", 0.]]};
  If[!(AllTrue[Take[vals, {3, 5}], NumericQ[#] && Element[#, Reals] &] && int32Q[lmax]),
    Return[Failure["InvalidMultipoleApproxDensityInput", <|"lmax" -> lmax, "options" -> options|>], Module]];
  ctx = newCtx[backend, nThreads];
  If[FailureQ[ctx], Return[ctx, Module]];
  pOpt = RawMemoryExport[{vals}, multipoleApproxOptionsFFIType];
  rc = ffi["aimH5BuildApprox"][ctx, cStringPtr[expandAimH5Spec[h5Spec]], pOpt];
  ffi["ctxDestroy"][ctx];
  rc
];
aimCH5EvalApproxDensity[h5Spec_String, pts_List, derivOrder_Integer: 2] := Module[
  {pSt, mad, st, nPts, pPts, pRho, pGrad, pHess, rc, rhoL, gradL, hessL},
  If[!cPathQ[h5Spec] || !MemberQ[{0, 1, 2}, derivOrder] ||
      !MatchQ[pts, {{_?NumericQ, _?NumericQ, _?NumericQ} ...}],
    Return[Failure["InvalidMultipoleApproxDensityInput", <|"h5Spec" -> h5Spec, "derivOrder" -> derivOrder|>], Module]];
  pSt = allocZeroInt32[1];
  mad = ffi["aimH5LoadApprox"][cStringPtr[expandAimH5Spec[h5Spec]], OpaqueRawPointer[0], pSt];
  st = First[RawMemoryImport[pSt, {"List", 1}]];
  If[NullRawPointerQ[mad], Return[Failure["CAimH5Error", <|"Code" -> st|>], Module]];
  nPts = Length[pts];
  pPts = allocDouble[pts];
  pRho = allocZeroDouble[nPts];
  pGrad = allocZeroDouble[3 nPts];
  pHess = allocZeroDouble[9 nPts];
  rc = ffi["multipoleApproxEval"][mad, nPts, pPts, derivOrder, pRho, pGrad, pHess];
  rhoL = RawMemoryImport[pRho, {"List", nPts}];
  gradL = Partition[RawMemoryImport[pGrad, {"List", 3 nPts}], 3];
  hessL = Map[Partition[#, 3] &, Partition[RawMemoryImport[pHess, {"List", 9 nPts}], 9]];
  ffi["multipoleApproxDestroy"][mad];
  If[rc != 0, Return[Failure["CMultipoleApproxDensityEvalError", <|"Code" -> rc|>], Module]];
  Table[<|"rho" -> rhoL[[i]], "grad" -> If[derivOrder >= 1, gradL[[i]], Missing["NotComputed"]],
    "hess" -> If[derivOrder >= 2, hessL[[i]], Missing["NotComputed"]]|>, {i, nPts}]
];
aimCH5ReadTracedPaths[h5Spec_String] := Module[
  {ep, pNP, pNPts, rc, nPaths, nPts, pMeta, pXYZ, pRho, pGr, xyzFlat, rhoFlat, grFlat, paths},
  If[!cPathQ[h5Spec], Return[Failure["InvalidPath", <|"AimH5Spec" -> h5Spec|>], Module]];
  ep = expandAimH5Spec[h5Spec];
  pNP = allocZeroInt32[1]; pNPts = allocZeroInt32[1];
  rc = ffi["aimH5ReadPaths"][cStringPtr[ep], pNP, pNPts, 0, OpaqueRawPointer[0], 0,
    OpaqueRawPointer[0], OpaqueRawPointer[0], OpaqueRawPointer[0]];
  If[rc != 0, Return[Failure["CAimH5Error", <|"Code" -> rc|>], Module]];
  nPaths = First[RawMemoryImport[pNP, {"List", 1}]];
  nPts   = First[RawMemoryImport[pNPts, {"List", 1}]];
  If[nPaths == 0 || nPts == 0,
    Return[<|"nPaths" -> nPaths, "totalPoints" -> nPts, "paths" -> {}|>, Module]];
  pMeta = RawMemoryExport[ConstantArray[zeroFFIStruct[tracedPathMetaFFIType], nPaths], tracedPathMetaFFIType];
  pXYZ  = allocZeroDouble[3 nPts];
  pRho  = allocZeroDouble[nPts];
  pGr   = allocZeroDouble[nPts];
  rc = ffi["aimH5ReadPathsW"][cStringPtr[ep], pNP, pNPts, nPaths, pMeta, nPts, pXYZ, pRho, pGr];
  If[rc != 0, Return[Failure["CAimH5Error", <|"Code" -> rc|>], Module]];
  xyzFlat = Partition[RawMemoryImport[pXYZ, {"List", 3 nPts}], 3];
  rhoFlat = RawMemoryImport[pRho, {"List", nPts}];
  grFlat  = RawMemoryImport[pGr, {"List", nPts}];
  paths = Table[
    With[{m = Flatten[RawMemoryRead[pMeta, i - 1]]},
      With[{np = Round[m[[6]]], off = Round[m[[7]]]},
        <|
          "pathKind"          -> Round[m[[1]]],
          "sourceCPIndex"     -> Round[m[[2]]],
          "branchSign"        -> Round[m[[3]]],
          "terminusAtomIndex" -> Round[m[[4]]],
          "terminusCPIndex"   -> Round[m[[5]]],
          "nPoints"           -> np,
          "pointOffset"       -> off,
          "converged"         -> Round[m[[8]]],
          "arcLengthBohr"     -> m[[9]],
          "minRho"            -> m[[10]],
          "maxRho"            -> m[[11]],
          "pointsXYZ"         -> xyzFlat[[off + 1 ;; off + np]],
          "rho"               -> rhoFlat[[off + 1 ;; off + np]],
          "gradNorm"          -> grFlat[[off + 1 ;; off + np]]
        |>
      ]
    ],
    {i, nPaths}
  ];
  <|"nPaths" -> nPaths, "totalPoints" -> nPts, "paths" -> paths|>
];

(* the C path buffer holds 3 max_steps doubles, 24 bytes a step; 1e7 steps are 240 MB, far beyond a bond path *)
aimCTraceBondPath[source : _Association | _aimCWfnHandle, bcpXYZ_?vec3Q, dirSign_Integer, stepBohr_: 0.02,
  maxSteps_Integer: 400] := withCWfn[
  source,
  Function[{ptr},
    Module[{pPath, pTerm, n},
      If[!(int32Q[dirSign] && realQ[stepBohr] && 2 <= maxSteps <= 10^7),
        Return[Failure["InvalidArgument", <|"Function" -> "aimCTraceBondPath"|>], Module]];
      pPath = allocZeroDouble[3 maxSteps];
      pTerm = allocZeroInt32[1];
      n = ffi["traceBondPath"][ptr, allocDouble[bcpXYZ], dirSign, N[stepBohr], maxSteps, pPath, pTerm];
      If[n < 0, Return[Failure["CBondPathError", <|"Code" -> n|>], Module]];
      <|"path" -> Partition[RawMemoryImport[pPath, {"List", 3 n}], 3],
        "terminusAtom0Based" -> First[RawMemoryImport[pTerm, {"List", 1}]]|>
    ]
  ]
];

(* aim_atom_result is read as a record, {atom_index, nuclear_charge, center[3], N, q, dipole[3], volume, G, K, L,
   E_virial, V_IQA, E_IQA, dV_surf, lambda_loc}, and aim_basin_error as {radial_error_N, radial_error_L, n_points,
   n_unconverged_panels}; there is no flat form of the calls that fill them. V_IQA and E_IQA are NaN without compute_iqa
   (a machine real NaN, which prints as NaN). dV_surf (a placeholder, 0) and lambda_loc (NaN: no integrator computes
   it) are not returned. *)
readRecords[ptr_, n_Integer] := Table[Flatten[RawMemoryRead[ptr, i - 1]], {i, n}];
atomStructC[r_List] := <|"atomIndex" -> r[[1]], "nuclearCharge" -> r[[2]], "center" -> r[[3 ;; 5]],
  atomRowC[r[[6 ;; 17]]]|>;
basinErrorC[r_List] := <|"radialErrorN" -> r[[1]], "radialErrorL" -> r[[2]], "nPoints" -> r[[3]],
  "nUnconvergedPanels" -> r[[4]]|>;

(* a context for a call that fills records; C takes the backends of enum aim_exec_backend, 0 to 3, and refuses others
   with no context *)
newCtx[backend_Integer, nThreads_Integer] := Module[{ctx},
  If[!(int32Q[backend] && int32Q[nThreads]), Return[Failure["InvalidArgument", <|"Backend" -> backend, "Threads" -> nThreads|>], Module]];
  ctx = ffi["ctxCreate"][backend, nThreads];
  If[nullPtrQ[ctx], Failure["CContextCreationFailed", <|"Backend" -> backend, "Threads" -> nThreads|>], ctx]
];

(* Since libaim 1.7.1 every atom is integrated and written, whatever symMode and unfold: the arguments are kept for
   the C signature and have no effect, and nUniqueComputed is the number of atoms (C1 and MAXIMAL agree bit for bit) *)
aimCIntegrateBasinsSym[source : _Association | _aimCWfnHandle, nTheta_Integer: 14, nPhi_Integer: 28,
  nRad_Integer: 32, computeIQA_Integer: 1, symMode_Integer: 1, unfold_Integer: 1, backend_Integer: 2,
  nThreads_Integer: $ProcessorCount] := withCWfn[
  source,
  Function[{wfnPtr},
    Module[{ctx, n, pAt, pU, pDelta, pSum, rc, s},
      (* symMode is enum aim_sym_mode, AIM_SYM_C1 0 or AIM_SYM_MAXIMAL 1 *)
      If[!(AllTrue[{nTheta, nPhi, nRad, computeIQA, unfold}, int32Q] && MemberQ[{0, 1}, symMode]),
        Return[Failure["InvalidArgument", <|"Function" -> "aimCIntegrateBasinsSym"|>], Module]];
      ctx = newCtx[backend, nThreads];
      If[FailureQ[ctx], Return[ctx, Module]];
      n = ffi["wfnNAtoms"][wfnPtr];
      pAt = RawMemoryExport[ConstantArray[zeroFFIStruct[atomResultFFIType], n], atomResultFFIType];
      pU = allocZeroInt32[1];
      (* delta_pair_out has no size and no NULL in the header; C 1.11.0 fills n_atoms^2 doubles with zeros (a placeholder),
         and the bridge supplies that many and returns none of them *)
      pDelta = allocZeroDouble[n n];
      pSum = allocZeroDouble[4];
      rc = ffi["basinsSym"][ctx, wfnPtr, nTheta, nPhi, nRad, computeIQA, symMode, unfold, pAt, pU, pDelta, pSum];
      s = RawMemoryImport[pSum, {"List", 4}];
      ffi["ctxDestroy"][ctx];
      (* -6: some basin is not converged; every result is present *)
      If[! MemberQ[{0, -6}, rc], Return[Failure["CBasinSymError", <|"Code" -> rc|>], Module]];
      <|"status" -> rc,
        "atoms" -> atomStructC /@ readRecords[pAt, n],
        "nUniqueComputed" -> First[RawMemoryImport[pU, {"List", 1}]],
        "populationClosureResidual" -> s[[1]], "lagrangianSum" -> s[[2]], "totalEIQA" -> s[[3]], "maxAbsL" -> s[[4]]|>
    ]
  ]
];

aimCIntegrateBasinsTol[source : _Association | _aimCWfnHandle, nTheta_Integer: 14, nPhi_Integer: 28,
  tolN_: 5.*^-5, tolL_: 1.*^-5, computeIQA_Integer: 1, backend_Integer: 2, nThreads_Integer: $ProcessorCount] := withCWfn[
  source,
  Function[{wfnPtr},
    Module[{ctx, n, pAt, pErr, rc},
      If[!(AllTrue[{nTheta, nPhi, computeIQA}, int32Q] && realQ[tolN] && realQ[tolL]),
        Return[Failure["InvalidArgument", <|"Function" -> "aimCIntegrateBasinsTol"|>], Module]];
      ctx = newCtx[backend, nThreads];
      If[FailureQ[ctx], Return[ctx, Module]];
      n = ffi["wfnNAtoms"][wfnPtr];
      pAt = RawMemoryExport[ConstantArray[zeroFFIStruct[atomResultFFIType], n], atomResultFFIType];
      pErr = RawMemoryExport[ConstantArray[zeroFFIStruct[basinErrorFFIType], n], basinErrorFFIType];
      rc = ffi["basinsTol"][ctx, wfnPtr, nTheta, nPhi, N[tolN], N[tolL], computeIQA, pAt, pErr];
      ffi["ctxDestroy"][ctx];
      (* -6: some basin is not converged; every result is present *)
      If[! MemberQ[{0, -6}, rc], Return[Failure["CBasinTolError", <|"Code" -> rc|>], Module]];
      <|"status" -> rc, "atoms" -> atomStructC /@ readRecords[pAt, n], "errors" -> basinErrorC /@ readRecords[pErr, n]|>
    ]
  ]
];

aimCEvalDensityBatch[
  spec : _Association | _aimCWfnHandle,
  pts_List,
  derivOrder_Integer: 0,
  needKin_Integer: 0,
  backend_Integer: 2,
  nThreads_Integer: $ProcessorCount
] := withCWfn[
  spec,
  Function[{wfnPtr},
    cEvalDensityBatch[wfnPtr, pts, derivOrder, needKin, backend, nThreads]
  ]
];

cEvalDensityBatch[wfnPtr_, pts_List, derivOrder_Integer, needKin_Integer, backend_Integer, nThreads_Integer] :=
  Module[{ctx, nPts, pPts, pRho, pGrad, pHess, pLap, pG, pK, rc, rhoL, gradL, hessL, lapL, gL, kL},
      If[!pointsQ[pts], Return[Failure["InvalidPoints", <||>], Module]];
      ctx = newCtx[backend, nThreads];
      If[FailureQ[ctx], Return[ctx, Module]];
      nPts = Length[pts];
      pPts  = allocDouble[pts];
      pRho  = allocZeroDouble[nPts];
      pGrad = allocZeroDouble[3 * nPts];
      pHess = allocZeroDouble[9 * nPts];
      pLap  = allocZeroDouble[nPts];
      pG    = allocZeroDouble[nPts];
      pK    = allocZeroDouble[nPts];
      rc = ffi["evalDensityBatch"][ctx, wfnPtr, nPts, pPts, derivOrder, needKin, pRho, pGrad, pHess, pLap, pG, pK];
      rhoL  = RawMemoryImport[pRho,  {"List", nPts}];
      gradL = Partition[RawMemoryImport[pGrad, {"List", 3 * nPts}], 3];
      hessL = Map[Function[{m}, Partition[m, 3]], Partition[RawMemoryImport[pHess, {"List", 9 * nPts}], 9]];
      lapL  = RawMemoryImport[pLap,  {"List", nPts}];
      gL    = RawMemoryImport[pG,    {"List", nPts}];
      kL    = RawMemoryImport[pK,    {"List", nPts}];
      ffi["ctxDestroy"][ctx];
      If[rc != 0, Return[Failure["CDensityError", <|"Code" -> rc|>], Module]];
      Table[
        <|
          "rho"  -> rhoL[[i]],
          "grad" -> gradL[[i]],
          "hess" -> hessL[[i]],
          "lap"  -> lapL[[i]],
          "G"    -> gL[[i]],
          "K"    -> kL[[i]],
          "L"    -> kL[[i]] - gL[[i]]
        |>,
        {i, 1, nPts}
      ]
  ];

aimCCertifyCriticalPoint[spec : _Association | _aimCWfnHandle, seedXYZ_List, halfWidth_: 1.*^-4] := withCWfn[
  spec,
  Function[{wfnPtr},
    Module[{pSeed, pBuf, rc, b},
      If[!(vec3Q[seedXYZ] && NumericQ[halfWidth]), Return[Failure["CCPError", <|"Code" -> -1|>], Module]];
      pSeed = allocDouble[seedXYZ];
      pBuf  = allocZeroDouble[14];
      rc = ffi["certifyCPFlat"][wfnPtr, pSeed, N[halfWidth], pBuf];
      b = RawMemoryImport[pBuf, {"List", 14}];
      (* -6: Newton did not converge; the outputs hold the last iterate *)
      If[! MemberQ[{0, -6}, rc], Return[Failure["CCPError", <|"Code" -> rc|>], Module]];
      <|
        "xyz"            -> b[[1 ;; 3]],
        "rho"            -> b[[4]],
        "gradNorm"       -> b[[5]],
        "hessEig"        -> b[[6 ;; 8]],
        "laplacian"      -> b[[9]],
        "krawczykRadius" -> b[[10]],
        "rank"           -> Round[b[[11]]],
        "signature"      -> Round[b[[12]]],
        "type"           -> Round[b[[13]]],
        "localTestPassed" -> Round[b[[14]]],
        "certified"      -> Round[b[[14]]], (* deprecated key *)
        "status"         -> rc
      |>
    ]
  ]
];

aimCSearchCriticalPoints[spec : _Association | _aimCWfnHandle, rhoFloor_: 0., boxMargin_: 0., maxRounds_Integer: 0,
  maxCPs_Integer: 256, backend_Integer: 2, nThreads_Integer: $ProcessorCount] := withCWfn[
  spec,
  Function[{wfnPtr},
    Module[{ctx, pCPs, pRep, rc, r, flat, cps},
      ctx = newCtx[backend, nThreads];
      If[FailureQ[ctx], Return[ctx, Module]];
      pCPs = allocZeroDouble[14 * maxCPs];
      pRep = allocZeroDouble[20];
      rc = ffi["searchCPFlat"][ctx, wfnPtr, N[rhoFloor], N[boxMargin], maxRounds, maxCPs, pCPs, pRep];
      r = RawMemoryImport[pRep, {"List", 20}];
      flat = RawMemoryImport[pCPs, {"List", 14 * maxCPs}];
      ffi["ctxDestroy"][ctx];
      (* -3 truncated and -6 Poincare-Hopf mismatch still fill the outputs *)
      If[! MemberQ[{0, -3, -6}, rc], Return[Failure["CCPSearchError", <|"Code" -> rc|>], Module]];
      cps = Map[
        Function[{b}, <|"xyz" -> b[[1 ;; 3]], "rho" -> b[[4]], "gradNorm" -> b[[5]], "hessEig" -> b[[6 ;; 8]],
          "laplacian" -> b[[9]], "krawczykRadius" -> b[[10]], "rank" -> Round[b[[11]]], "signature" -> Round[b[[12]]],
          "type" -> Round[b[[13]]], "localTestPassed" -> Round[b[[14]]], "certified" -> Round[b[[14]]]|>],
        Take[Partition[flat, 14], Round[r[[3]]]]
      ];
      <|"status" -> rc, "flags" -> Round[r[[1]]], "nFound" -> Round[r[[2]]], "counts" -> Round[r[[4 ;; 7]]],
        "poincareHopf" -> Round[r[[8]]], "nDegenerate" -> Round[r[[9]]], "rounds" -> Round[r[[11]]],
        "criticalPoints" -> cps|>
    ]
  ]
];

aimCMultipoleApproxDensityEval[spec_Association, lmax_Integer, pts_List, derivOrder_Integer: 2, options_Association: <||>,
  backend_Integer: 2, nThreads_Integer: $ProcessorCount] := Module[{vals, result},
  vals = {lmax, 0, N[Lookup[options, "rhoFloor", 0.]], N[Lookup[options, "boxMargin", 0.]], N[Lookup[options, "ratio", 0.]]};
  If[!(AllTrue[Take[vals, {3, 5}], NumericQ[#] && Element[#, Reals] &] && -2147483648 <= lmax <= 2147483647 &&
        MemberQ[{0, 1, 2}, derivOrder] && MatchQ[pts, {{_?NumericQ, _?NumericQ, _?NumericQ} ...}]),
    Return[Failure["InvalidMultipoleApproxDensityInput", <|"lmax" -> lmax, "options" -> options, "derivOrder" -> derivOrder|>], Module]];
  result = withCWfn[spec, Function[{wfnPtr}, Module[{ctx, pOpt, pStatus, mad, status, nPts, pPts, pRho, pGrad, pHess, rc, rhoL, gradL, hessL},
    ctx = newCtx[backend, nThreads];
    If[FailureQ[ctx], Return[ctx, Module]];
    pOpt = RawMemoryExport[{vals}, multipoleApproxOptionsFFIType];
    pStatus = allocZeroInt32[1];
    mad = ffi["multipoleApproxBuildWfn"][ctx, wfnPtr, pOpt, pStatus];
    status = First[RawMemoryImport[pStatus, {"List", 1}]];
    If[NullRawPointerQ[mad],
      ffi["ctxDestroy"][ctx];
      Return[Failure["CMultipoleApproxDensityBuildError", <|"Code" -> status|>], Module]];
    nPts = Length[pts];
    pPts = allocDouble[pts];
    pRho = allocZeroDouble[nPts];
    pGrad = allocZeroDouble[3 nPts];
    pHess = allocZeroDouble[9 nPts];
    rc = ffi["multipoleApproxEval"][mad, nPts, pPts, derivOrder, pRho, pGrad, pHess];
    rhoL = RawMemoryImport[pRho, {"List", nPts}];
    gradL = Partition[RawMemoryImport[pGrad, {"List", 3 nPts}], 3];
    hessL = Map[Partition[#, 3] &, Partition[RawMemoryImport[pHess, {"List", 9 nPts}], 9]];
    ffi["multipoleApproxDestroy"][mad];
    ffi["ctxDestroy"][ctx];
    If[rc != 0, Return[Failure["CMultipoleApproxDensityEvalError", <|"Code" -> rc|>], Module]];
    Table[<|"rho" -> rhoL[[i]], "grad" -> If[derivOrder >= 1, gradL[[i]], Missing["NotComputed"]],
      "hess" -> If[derivOrder >= 2, hessL[[i]], Missing["NotComputed"]]|>, {i, nPts}]
  ]]];
  result
];

aimCSearchCriticalPointsMultipoleApproxDensity[spec_Association, lmax_Integer: 0, rhoFloor_: 0., boxMargin_: 0., maxRounds_Integer: 0,
  maxCPs_Integer: 256, backend_Integer: 2, nThreads_Integer: $ProcessorCount] := Module[{result},
  If[!(NumericQ[rhoFloor] && NumericQ[boxMargin] && 1 <= maxCPs <= 2147483647 && -2147483648 <= lmax <= 2147483647 &&
        -2147483648 <= maxRounds <= 2147483647),
    Return[Failure["InvalidMultipoleApproxDensitySearchInput", <|"lmax" -> lmax, "maxCPs" -> maxCPs, "maxRounds" -> maxRounds|>], Module]];
  result = withCWfn[spec, Function[{wfnPtr}, Module[{ctx, pOpt, pApprox, pCPs, pRep, pCRep, rc, rep, crep, nW, cps},
    ctx = newCtx[backend, nThreads];
    If[FailureQ[ctx], Return[ctx, Module]];
    pOpt = RawMemoryExport[{{N[rhoFloor], N[boxMargin], maxRounds, 0}}, cpSearchOptionsFFIType];
    pApprox = RawMemoryExport[{{lmax, 0, 0., 0., 0.}}, multipoleApproxOptionsFFIType];
    pCPs = RawMemoryExport[ConstantArray[zeroFFIStruct[cpFFIType], maxCPs], cpFFIType];
    pRep = RawMemoryExport[{zeroFFIStruct[cpSearchReportFFIType]}, cpSearchReportFFIType];
    pCRep = RawMemoryExport[{zeroFFIStruct[multipoleApproxReportFFIType]}, multipoleApproxReportFFIType];
    rc = ffi["searchMultipoleApproxWfn"][ctx, wfnPtr, pOpt, pApprox, maxCPs, pCPs, pRep, pCRep];
    rep = Flatten[RawMemoryRead[pRep]];
    crep = Flatten[RawMemoryRead[pCRep]];
    nW = Round[rep[[3]]];
    (* The statuses that carry a result are those of the search: 0, -3 (a list cut off at maxCPs) and -6 (a Poincare-Hopf sum
       other than 1), after a fallback as well; with them the outputs are filled. The others (an argument, an allocation, a
       failing density callback) leave the outputs without a result. *)
    If[MemberQ[{0, -3, -6}, rc],
      cps = Table[With[{b = Flatten[RawMemoryRead[pCPs, i - 1]]},
        <|"xyz" -> b[[1 ;; 3]], "rho" -> b[[4]], "gradNorm" -> b[[5]], "hessEig" -> b[[6 ;; 8]], "laplacian" -> b[[9]],
          "krawczykRadius" -> b[[10]], "rank" -> Round[b[[11]]], "signature" -> Round[b[[12]]], "type" -> Round[b[[13]]],
          "localTestPassed" -> Round[b[[14]]]|>], {i, nW}],
      cps = {}];
    ffi["ctxDestroy"][ctx];
    If[!MemberQ[{0, -3, -6}, rc], Return[Failure["CMultipoleApproxDensitySearchError", <|"Code" -> rc, "report" -> rep, "multipoleApproxDensity" -> crep|>], Module]];
    <|"status" -> rc,
      "search" -> <|"flags" -> Round[rep[[1]]], "nFound" -> Round[rep[[2]]], "nWritten" -> nW, "counts" -> Round[rep[[4 ;; 7]]],
        "poincareHopf" -> Round[rep[[8]]], "nDegenerate" -> Round[rep[[9]]], "nLocalTestFailed" -> Round[rep[[10]]],
        "rounds" -> Round[rep[[11]]], "sourceStatus" -> Round[rep[[13]]]|>,
      "multipoleApproxDensity" -> AssociationThread[multipoleApproxReportKeys, crep],
      "criticalPoints" -> cps|>
  ]]];
  result
];

aimCSpacetimeSylvester4D[hess4x4_List, eigTol_: 1.*^-10] := Module[{pH, pOut, rc, out},
  pH = allocDouble[hess4x4];
  pOut = allocZeroInt32[2];
  rc = ffi["sylvester4D"][pH, N[eigTol], pOut];
  out = RawMemoryImport[pOut, {"List", 2}];
  (* -6: some eigenvalue is undetermined; the outputs hold the decided ones *)
  If[! MemberQ[{0, -6}, rc], Return[Failure["CSylvesterError", <|"Code" -> rc|>], Module]];
  <|"rank" -> out[[1]], "signature" -> out[[2]], "status" -> rc|>
];

aimCSymmetricInertia[a_List, err_: None, tol_: 0.] := Module[{pA, pE, pOut, rc, out},
  pA = allocDouble[a];
  pOut = allocZeroInt32[4];
  rc = If[err === None,
    ffi["symInertiaNoErr"][Length[a], pA, OpaqueRawPointer[0], N[tol], pOut],
    pE = allocDouble[err];
    ffi["symInertia"][Length[a], pA, pE, N[tol], pOut]];
  out = RawMemoryImport[pOut, {"List", 4}];
  If[! MemberQ[{0, -6}, rc], Return[Failure["CInertiaError", <|"Code" -> rc|>], Module]];
  <|"nPos" -> out[[1]], "nNeg" -> out[[2]], "nZero" -> out[[3]], "nUndetermined" -> out[[4]], "status" -> rc|>
];

aimCEvalMaxwellFieldsBatch[
  spec : _Association | _aimCWfnHandle,
  pts_List,
  puncturedAtomA_Integer: -1,
  backend_Integer: 2,
  nThreads_Integer: $ProcessorCount
] := withCWfn[
  spec,
  Function[{wfnPtr},
    Module[{ctx, nPts, pPts, pPT, pET, pPE, pEE, pU, rc, ptL, etL, peL, eeL, uL},
      If[!pointsQ[pts], Return[Failure["InvalidPoints", <||>], Module]];
      ctx = newCtx[backend, nThreads];
      If[FailureQ[ctx], Return[ctx, Module]];
      nPts = Length[pts];
      pPts = allocDouble[pts];
      pPT  = allocZeroDouble[nPts];
      pET  = allocZeroDouble[3 * nPts];
      pPE  = allocZeroDouble[nPts];
      pEE  = allocZeroDouble[3 * nPts];
      pU   = allocZeroDouble[nPts];
      rc = ffi["evalMaxwellBatch"][ctx, wfnPtr, nPts, pPts, puncturedAtomA, pPT, pET, pPE, pEE, pU];
      ptL = RawMemoryImport[pPT, {"List", nPts}];
      etL = Partition[RawMemoryImport[pET, {"List", 3 * nPts}], 3];
      peL = RawMemoryImport[pPE, {"List", nPts}];
      eeL = Partition[RawMemoryImport[pEE, {"List", 3 * nPts}], 3];
      uL  = RawMemoryImport[pU,  {"List", nPts}];
      ffi["ctxDestroy"][ctx];
      If[rc != 0, Return[Failure["CMaxwellError", <|"Code" -> rc|>], Module]];
      Table[
        <|
          "phiTot" -> ptL[[i]],
          "ETot"   -> etL[[i]],
          "phiE"   -> peL[[i]],
          "EE"     -> eeL[[i]],
          "uIQA"   -> uL[[i]]
        |>,
        {i, 1, nPts}
      ]
    ]
  ]
];

aimCRayBasinIntegrals[spec : _Association | _aimCWfnHandle, atom_Integer, dir_List, tolN_, tolE_, computeIQA_Integer] := withCWfn[
  spec,
  Function[{wfnPtr},
    Module[{pDir, pOut, rc},
      If[!vec3Q[dir], Return[Failure["CRayError", <|"Code" -> -1|>], Module]];
      pDir = allocDouble[N[dir]];
      pOut = allocZeroDouble[11];
      rc = ffi["rayBasinIntegrals"][wfnPtr, atom, pDir, N[tolN], N[tolE], computeIQA, pOut];
      If[rc != 0, Return[Failure["CRayError", <|"Code" -> rc|>], Module]];
      RawMemoryImport[pOut, {"List", 11}]
    ]
  ]
];

aimCIntegrateAtomAdaptive[spec : _Association | _aimCWfnHandle, atom_Integer, nTheta_Integer: 24, nPhi_Integer: 48,
  tolN_: 5.*^-5, tolE_: 3.*^-3, maxRays_Integer: 400000, computeIQA_Integer: 1, backend_Integer: 2,
  nThreads_Integer: $ProcessorCount] := withCWfn[
  spec,
  Function[{wfnPtr},
    Module[{ctx, pAt, pRep, rc, b, r},
      ctx = newCtx[backend, nThreads];
      If[FailureQ[ctx], Return[ctx, Module]];
      pAt = allocZeroDouble[14];
      pRep = allocZeroDouble[9];
      rc = ffi["integrateAtomAdaptiveFlat"][ctx, wfnPtr, atom, nTheta, nPhi, N[tolN], N[tolE], maxRays, computeIQA, pAt, pRep];
      b = RawMemoryImport[pAt, {"List", 14}];
      r = RawMemoryImport[pRep, {"List", 9}];
      ffi["ctxDestroy"][ctx];
      If[rc != 0, Return[Failure["CBasinError", <|"Code" -> rc|>], Module]];
      <|"atomIndex" -> atom, atomRowC[b], "report" -> basinReportC[r]|>
    ]
  ]
];

atomRowC[b_] := <|"N" -> b[[1]], "q" -> b[[2]], "dipole" -> b[[3 ;; 5]], "volume" -> b[[6]], "G" -> b[[7]],
  "K" -> b[[8]], "L" -> b[[9]], "EVirial" -> b[[10]], "VIQA" -> b[[11]], "EIQA" -> b[[12]]|>;

basinReportC[r_] := <|"radialErrorN" -> r[[1]], "radialErrorL" -> r[[2]], "radialErrorE" -> r[[3]],
  "angularErrorN" -> r[[4]], "angularErrorE" -> r[[5]], "nRays" -> Round[r[[6]]], "nPoints" -> Round[r[[7]]],
  "nUnconvergedPanels" -> Round[r[[8]]], "converged" -> Round[r[[9]]]|>;

aimCIntegrateAttractorBasinImpl[ffiKey_String, spec : _Association | _aimCWfnHandle, attractors_List, target_Integer,
  nTheta_Integer, nPhi_Integer, tolN_, maxRays_Integer, backend_Integer, nThreads_Integer] := withCWfn[
  spec,
  Function[{wfnPtr},
    Module[{ctx, pX, pAt, pRep, rc, b, r},
      If[!pointsQ[attractors], Return[Failure["CBasinError", <|"Code" -> -1|>], Module]];
      ctx = newCtx[backend, nThreads];
      If[FailureQ[ctx], Return[ctx, Module]];
      pX = allocDouble[attractors];
      pAt = allocZeroDouble[14];
      pRep = allocZeroDouble[9];
      rc = ffi[ffiKey][ctx, wfnPtr, Length[attractors], pX, target, nTheta, nPhi, N[tolN], maxRays, pAt, pRep];
      b = RawMemoryImport[pAt, {"List", 14}];
      r = RawMemoryImport[pRep, {"List", 9}];
      ffi["ctxDestroy"][ctx];
      If[rc != 0, Return[Failure["CBasinError", <|"Code" -> rc|>], Module]];
      <|"atomIndex" -> target, atomRowC[b], "report" -> basinReportC[r]|>
    ]
  ]
];

aimCIntegrateAttractorBasin[spec : _Association | _aimCWfnHandle, attractors_List, target_Integer, nTheta_Integer: 24,
  nPhi_Integer: 48, tolN_: 5.*^-5, maxRays_Integer: 400000, backend_Integer: 2, nThreads_Integer: $ProcessorCount] :=
  aimCIntegrateAttractorBasinImpl["attractorBasinFlat", spec, attractors, target, nTheta, nPhi, tolN, maxRays,
    backend, nThreads];

aimCIntegrateAttractorBasinRay[spec : _Association | _aimCWfnHandle, attractors_List, target_Integer, nTheta_Integer: 24,
  nPhi_Integer: 48, tolN_: 5.*^-5, maxRays_Integer: 400000, backend_Integer: 2, nThreads_Integer: $ProcessorCount] :=
  aimCIntegrateAttractorBasinImpl["attractorBasinRayFlat", spec, attractors, target, nTheta, nPhi, tolN, maxRays,
    backend, nThreads];

aimCIntegrateDensityBasins[spec : _Association | _aimCWfnHandle, nTheta_Integer: 24, nPhi_Integer: 48, tolN_: 5.*^-5,
  maxRays_Integer: 400000, maxBasins_Integer: 64, backend_Integer: 2, nThreads_Integer: $ProcessorCount] := withCWfn[
  spec,
  Function[{wfnPtr},
    Module[{ctx, pAt, pCen, pRep, pSum, rc, rows, centers, reps, s, n},
      ctx = newCtx[backend, nThreads];
      If[FailureQ[ctx], Return[ctx, Module]];
      pAt = allocZeroDouble[14 * maxBasins];
      pCen = allocZeroDouble[3 * maxBasins];
      pRep = allocZeroDouble[9 * maxBasins];
      pSum = allocZeroDouble[14];
      rc = ffi["densityBasinsFlat"][ctx, wfnPtr, nTheta, nPhi, N[tolN], maxRays, maxBasins, pAt, pCen, pRep, pSum];
      rows = Partition[RawMemoryImport[pAt, {"List", 14 * maxBasins}], 14];
      centers = Partition[RawMemoryImport[pCen, {"List", 3 * maxBasins}], 3];
      reps = Partition[RawMemoryImport[pRep, {"List", 9 * maxBasins}], 9];
      s = RawMemoryImport[pSum, {"List", 14}];
      ffi["ctxDestroy"][ctx];
      (* -3 and -6 come with a summary; other codes carry no result *)
      If[! MemberQ[{0, -3, -6}, rc], Return[Failure["CDensityBasinsError", <|"Code" -> rc|>], Module]];
      n = Round[s[[5]]];
      <|"status" -> rc, "flags" -> Round[s[[1]]], "nAttractors" -> Round[s[[2]]], "nNuclear" -> Round[s[[3]]],
        "nNonNuclear" -> Round[s[[4]]], "sumN" -> s[[9]], "nElectrons" -> s[[10]], "closureResidual" -> s[[11]],
        "sumL" -> s[[12]], "maxAbsL" -> s[[13]], "searchFlags" -> Round[s[[14]]],
        "basins" -> Table[<|"atomIndex" -> i - 1, "center" -> centers[[i]], atomRowC[rows[[i]]],
          "report" -> basinReportC[reps[[i]]]|>, {i, n}]|>
    ]
  ]
];

aimCFlowSymModeCode[0 | "C1"] := 0;
aimCFlowSymModeCode[1 | "MAXIMAL"] := 1;
aimCFlowSymModeCode[_] := Missing["InvalidFlowSymmetryMode"];
aimCFlowSymModeName[0] := "C1";
aimCFlowSymModeName[1] := "MAXIMAL";

cpSearchReportFlowC[r_List] := <|
  "flags" -> Round[r[[1]]], "nFound" -> Round[r[[2]]], "nWritten" -> Round[r[[3]]],
  "countsNBRC" -> Round[r[[4 ;; 7]]], "euler" -> Round[r[[8]]],
  "nDegenerate" -> Round[r[[9]]], "nLocalTestFailed" -> Round[r[[10]]],
  "rounds" -> Round[r[[11]]], "nNewLastRound" -> Round[r[[12]]], "sourceStatus" -> Round[r[[13]]],
  "nSeeds" -> Round[r[[14]]], "nUnconverged" -> Round[r[[15]]],
  "nLeftRegion" -> Round[r[[16]]], "nBelowFloor" -> Round[r[[17]]], "rhoFloor" -> r[[18]],
  "boxLo" -> r[[19 ;; 21]], "boxHi" -> r[[22 ;; 24]], "boxFaceRhoMax" -> r[[25]]|>;

densityBasinsFlowReportC[r_List] := <|
  "flags" -> Round[r[[1]]], "nAttractors" -> Round[r[[2]]], "nNuclear" -> Round[r[[3]]],
  "nNonNuclear" -> Round[r[[4]]], "nBasins" -> Round[r[[5]]],
  "nNucleiWithoutAttractor" -> Round[r[[6]]], "nNucleiWithSeveral" -> Round[r[[7]]],
  "nUnconvergedBasins" -> Round[r[[8]]], "sumN" -> r[[9]], "nElectrons" -> r[[10]],
  "closureResidual" -> r[[11]], "sumL" -> r[[12]], "maxAbsL" -> r[[13]],
  "search" -> cpSearchReportFlowC[r[[14 ;; 38]]]|>;

basinFlowResultC[r_List] := <|
  "attractorIndex" -> Round[r[[1]]], "atomIndex" -> Round[r[[2]]], "status" -> Round[r[[3]]],
  "converged" -> (Round[r[[4]]] != 0), "launchSamplesPassed" -> (Round[r[[5]]] != 0),
  "nFailedStreams" -> Round[r[[6]]], "nuclearCharge" -> r[[7]],
  "attractorXYZ" -> r[[8 ;; 10]], "momentOriginXYZ" -> r[[11 ;; 13]],
  "betaRadius" -> r[[14]], "N" -> r[[15]], "q" -> r[[16]], "dipole" -> r[[17 ;; 19]],
  "G" -> r[[20]], "K" -> r[[21]], "L" -> r[[22]],
  "estimatedError" -> r[[23 ;; 28]], "estimatedAngularError" -> r[[29 ;; 34]],
  "estimatedRadialError" -> r[[35 ;; 40]], "minimumLaunchOutward" -> r[[41]],
  "maximumFlowParameter" -> r[[42]], "nStreams" -> Round[r[[43]]],
  "nFlowSteps" -> Round[r[[44]]], "nAngularPatches" -> Round[r[[45]]]|>;

aimCIntegrateDensityBasinsFlowSym[
  spec : _Association | _aimCWfnHandle,
  symMode_: "MAXIMAL",
  maxBasins_Integer: 64,
  backend_Integer: 2,
  nThreads_Integer: $ProcessorCount,
  cpOptions_Association: <||>,
  flowOptions_Association: <||>
] := Module[{mode, cpVals, flowVals, flowFn, result},
  mode = aimCFlowSymModeCode[symMode];
  If[!IntegerQ[mode], Return[Failure["InvalidFlowSymmetryMode", <|"Mode" -> symMode|>], Module]];
  If[maxBasins < 1 || maxBasins > 2147483647,
    Return[Failure["InvalidMaxBasins", <|"Value" -> maxBasins|>], Module]];
  If[!StringQ[$ffiLibPath], Return[Failure["NoLibraryLoaded", <||>], Module]];

  cpVals = {Lookup[cpOptions, "rhoFloor", 0.0], Lookup[cpOptions, "boxMargin", 0.0],
    Lookup[cpOptions, "maxRounds", 0], 0};
  flowVals = {Lookup[flowOptions, "densityCutoff", 0.0], Lookup[flowOptions, "flowStepTolerance", 0.0],
    Lookup[flowOptions, "populationTolerance", 0.0], Lookup[flowOptions, "maxAngularPatches", 0],
    Lookup[flowOptions, "maxRadialPanels", 0]};
  If[!AllTrue[Take[cpVals, 2], NumericQ[#] && Element[N[#], Reals] &] || !IntegerQ[cpVals[[3]]] ||
      !AllTrue[Take[flowVals, 3], NumericQ[#] && Element[N[#], Reals] &] ||
      !AllTrue[flowVals[[4 ;; 5]], IntegerQ] ||
      !AllTrue[{cpVals[[3]], flowVals[[4]], flowVals[[5]]}, -2147483648 <= # <= 2147483647 &],
    Return[Failure["InvalidFlowOptions", <|"CriticalPointOptions" -> cpOptions, "FlowOptions" -> flowOptions|>], Module]];

  (* Resolve this new symbol only when called so loading the bridge remains compatible with older libaim builds. *)
  flowFn = Quiet@Check[ffi["densityBasinsFlowSym"], $Failed];
  If[flowFn === $Failed || FailureQ[flowFn],
    Return[Failure["DensityBasinsFlowSymUnavailable", <|"Library" -> $ffiLibPath|>], Module]];

  result = withCWfn[spec, Function[{wfnPtr}, Module[
    {ctx, pCP, pFlow, pBasins, pReport, pUnique, rc, reportRaw, report, nBasins, unique,
     rows, basins, summary},
    ctx = newCtx[backend, nThreads];
    If[FailureQ[ctx], Return[ctx, Module]];
    pCP = RawMemoryExport[{cpVals}, cpSearchOptionsFFIType];
    pFlow = RawMemoryExport[{flowVals}, flowOptionsFFIType];
    pBasins = RawMemoryExport[ConstantArray[zeroFFIStruct[basinFlowResultFFIType], maxBasins], basinFlowResultFFIType];
    pReport = RawMemoryExport[{zeroFFIStruct[densityBasinsReportFFIType]}, densityBasinsReportFFIType];
    pUnique = allocZeroInt32[1];
    Internal`WithLocalSettings[Null,
      rc = flowFn[ctx, wfnPtr, pCP, pFlow, mode, maxBasins, pBasins, pReport, pUnique];
      reportRaw = Flatten[RawMemoryRead[pReport]];
      report = densityBasinsFlowReportC[reportRaw];
      nBasins = report["nBasins"];
      unique = First[RawMemoryImport[pUnique, {"List", 1}]];
      If[!MemberQ[{0, -6}, rc],
        Return[Failure["CDensityBasinsFlowSymError", <|"Code" -> rc, "nUniqueComputed" -> unique,
          "report" -> report|>], Module]];
      (* This pointer is typed as a C record array, so RawMemoryRead offsets count records. *)
      rows = Table[Flatten[RawMemoryRead[pBasins, i - 1]], {i, nBasins}];
      basins = basinFlowResultC /@ rows;
      summary = <|"status" -> rc, "requestedSymmetryMode" -> aimCFlowSymModeName[mode],
        "nUniqueComputed" -> unique, "report" -> report, "basins" -> basins,
        "projectedPartnerDiagnosticsNote" ->
          "On projected partner rows, launch status, beta radius, maximum flow parameter, minimum launch value, and error estimates are inherited from the representative; stream, step, patch, and failure counts are zero. These are not independent checks or estimates."|>;
      summary,
      ffi["ctxDestroy"][ctx]
    ]
  ]]];
  result
];

aimCIntegrateBasins[
  spec : _Association | _aimCWfnHandle,
  nTheta_Integer: 14,
  nPhi_Integer: 28,
  nRad_Integer: 32,
  computeIQA_Integer: 1,
  backend_Integer: 2,
  nThreads_Integer: $ProcessorCount
] := withCWfn[
  spec,
  Function[{wfnPtr},
    Module[{ctx, nAtoms, pAtoms, pSum, rc, rows, sum4, atomicZ, atomXYZ, atomsOut, geom},
      geom = geometryFor[spec, wfnPtr];
      If[FailureQ[geom], Return[geom, Module]];
      ctx = newCtx[backend, nThreads];
      If[FailureQ[ctx], Return[ctx, Module]];
      atomicZ = geom["atomicZ"];
      atomXYZ = geom["atomXYZ"];
      nAtoms = Length[atomicZ];
      pAtoms = allocZeroDouble[14 * nAtoms];
      pSum   = allocZeroDouble[4];
      rc = ffi["integrateBasinsFlat"][ctx, wfnPtr, nTheta, nPhi, nRad, computeIQA, pAtoms, pSum];
      rows = Partition[RawMemoryImport[pAtoms, {"List", 14 * nAtoms}], 14];
      sum4 = RawMemoryImport[pSum, {"List", 4}];
      ffi["ctxDestroy"][ctx];
      (* -6: some basin is not converged; every result is present *)
      If[! MemberQ[{0, -6}, rc], Return[Failure["CBasinError", <|"Code" -> rc|>], Module]];
      atomsOut = Table[
        <|
          "atomIndex"     -> a - 1,
          "nuclearCharge" -> atomicZ[[a]],
          "center"        -> atomXYZ[[a]],
          "N"             -> rows[[a, 1]],
          "q"             -> rows[[a, 2]],
          "dipole"        -> rows[[a, 3 ;; 5]],
          "volume"        -> rows[[a, 6]],
          "G"             -> rows[[a, 7]],
          "K"             -> rows[[a, 8]],
          "L"             -> rows[[a, 9]],
          "EVirial"       -> rows[[a, 10]],
          "VIQA"          -> rows[[a, 11]],
          "EIQA"          -> rows[[a, 12]]
        |>,
        {a, 1, nAtoms}
      ];
      <|
        "status"                    -> rc,
        "atoms"                     -> atomsOut,
        "populationClosureResidual" -> sum4[[1]],
        "lagrangianSum"             -> sum4[[2]],
        "totalEIQA"                 -> sum4[[3]],
        "maxAbsL"                   -> sum4[[4]]
      |>
    ]
  ]
];

aimCIASGaussMaxwellZeroODE[
  spec : _Association | _aimCWfnHandle,
  atomCup_Integer,
  atomOther_Integer,
  rBallBohr_: 4.8,
  nCheb_Integer: 8,
  mFourier_Integer: 2,
  backend_Integer: 2,
  nThreads_Integer: $ProcessorCount
] := withCWfn[
  spec,
  Function[{wfnPtr},
    Module[{ctx, pOut, rc, b},
      ctx = newCtx[backend, nThreads];
      If[FailureQ[ctx], Return[ctx, Module]];
      pOut = allocZeroDouble[15];
      rc = ffi["iasZeroODEFlat"][ctx, wfnPtr, atomCup, atomOther, N[rBallBohr], nCheb, mFourier, pOut];
      b = RawMemoryImport[pOut, {"List", 15}];
      ffi["ctxDestroy"][ctx];
      If[rc != 0, Return[Failure["CIASZeroODEError", <|"Code" -> rc|>], Module]];
      <|
        "bcpXYZ"         -> b[[1 ;; 3]],
        "bcpRho"         -> b[[4]],
        "r0BCP"          -> b[[5]],
        "rBall"          -> b[[6]],
        "rmsZeroFluxCos" -> b[[7]],
        "fluxIAS"        -> b[[8]],
        "fluxCap"        -> b[[9]],
        "QNet"           -> b[[10]],
        "NElec"          -> b[[11]],
        "LDefect2D"      -> b[[12]],
        "iasArea"        -> b[[13]],
        "nIters"         -> Round[b[[14]]],
        "mirrorExact"    -> Round[b[[15]]]
      |>
    ]
  ]
];

aimCIntegrateBasinsZeroODE[
  spec : _Association | _aimCWfnHandle,
  nTheta_Integer: 14,
  nPhi_Integer: 28,
  nRad_Integer: 32,
  computeIQA_Integer: 1,
  backend_Integer: 2,
  nThreads_Integer: $ProcessorCount
] := withCWfn[
  spec,
  Function[{wfnPtr},
    Module[{ctx, nAtoms, pAtoms, pSum, rc, rows, sum4, atomicZ, atomXYZ, atomsOut, geom},
      geom = geometryFor[spec, wfnPtr];
      If[FailureQ[geom], Return[geom, Module]];
      ctx = newCtx[backend, nThreads];
      If[FailureQ[ctx], Return[ctx, Module]];
      atomicZ = geom["atomicZ"];
      atomXYZ = geom["atomXYZ"];
      nAtoms = Length[atomicZ];
      pAtoms = allocZeroDouble[14 * nAtoms];
      pSum   = allocZeroDouble[4];
      rc = ffi["integrateBasinsZeroODEFlat"][ctx, wfnPtr, nTheta, nPhi, nRad, computeIQA, pAtoms, pSum];
      rows = Partition[RawMemoryImport[pAtoms, {"List", 14 * nAtoms}], 14];
      sum4 = RawMemoryImport[pSum, {"List", 4}];
      ffi["ctxDestroy"][ctx];
      (* -6: some basin is not converged; every result is present *)
      If[! MemberQ[{0, -6}, rc], Return[Failure["CBasinZeroODEError", <|"Code" -> rc|>], Module]];
      atomsOut = Table[
        <|
          "atomIndex"     -> a - 1,
          "nuclearCharge" -> atomicZ[[a]],
          "center"        -> atomXYZ[[a]],
          "N"             -> rows[[a, 1]],
          "q"             -> rows[[a, 2]],
          "dipole"        -> rows[[a, 3 ;; 5]],
          "volume"        -> rows[[a, 6]],
          "G"             -> rows[[a, 7]],
          "K"             -> rows[[a, 8]],
          "L"             -> rows[[a, 9]],
          "EVirial"       -> rows[[a, 10]],
          "VIQA"          -> rows[[a, 11]],
          "EIQA"          -> rows[[a, 12]]
        |>,
        {a, 1, nAtoms}
      ];
      <|
        "status"                    -> rc,
        "atoms"                     -> atomsOut,
        "populationClosureResidual" -> sum4[[1]],
        "lagrangianSum"             -> sum4[[2]],
        "totalEIQA"                 -> sum4[[3]],
        "maxAbsL"                   -> sum4[[4]]
      |>
    ]
  ]
];

aimCMDInt1e[spec : _Association | _aimCWfnHandle] := withCWfn[
  spec,
  Function[{wfnPtr},
    Module[{nao, pS, pT, pV, rc},
      nao = ffi["wfnNAO"][wfnPtr];
      pS = allocZeroDouble[nao * nao];
      pT = allocZeroDouble[nao * nao];
      pV = allocZeroDouble[nao * nao];
      rc = ffi["mdInt1e"][wfnPtr, pS, pT, pV];
      If[rc != 0, Return[Failure["CMDInt1eError", <|"Code" -> rc|>], Module]];
      <|
        "S"    -> Partition[RawMemoryImport[pS, {"List", nao * nao}], nao],
        "T"    -> Partition[RawMemoryImport[pT, {"List", nao * nao}], nao],
        "Vnuc" -> Partition[RawMemoryImport[pV, {"List", nao * nao}], nao]
      |>
    ]
  ]
];

aimCCrystalAudit[kind_String, aBohr_: 6.597, nkMP_Integer: 0] := Module[
  {crPtr, nBasis, ctx, pFlux, pNBRC, pEuler, pDim, pNK3, pNKTot, pGap, pMet,
   pSym, pSumS, pC1, pSumC, flux, torusRC, nbrc, euler, nk3, isMet, gap, symRows, c1Rows},
  crPtr = If[kind === "BCC_Li",
    nBasis = 1; ffi["crystBccLi"][N[aBohr], nkMP],
    nBasis = 2; ffi["crystRockLiH"][N[aBohr], nkMP]
  ];
  (* libaim 1.7.1 refuses a constant that is not a positive finite number and a cell whose lattice sums would be cut
     short: the constructor returns NULL (1.7.0 built the default cell for BCC aBohr <= 2 and rock-salt aBohr <= 3) *)
  If[NullRawPointerQ[crPtr], Return[Failure["CCrystalRefused", <|"Crystal" -> kind, "aBohr" -> N[aBohr]|>], Module]];
  ctx = newCtx[2, 4];
  If[FailureQ[ctx], ffi["crystDestroy"][crPtr]; Return[ctx, Module]];
  pFlux  = allocZeroDouble[2];
  pNBRC  = allocZeroInt32[4];
  pEuler = allocZeroInt32[1];
  pDim   = allocZeroInt32[1];
  pNK3   = allocZeroInt32[3];
  pNKTot = allocZeroInt32[1];
  pGap   = allocZeroDouble[1];
  pMet   = allocZeroInt32[1];
  pSym   = allocZeroDouble[8 * nBasis];
  pSumS  = allocZeroDouble[3];
  pC1    = allocZeroDouble[8 * nBasis];
  pSumC  = allocZeroDouble[3];

  ffi["crystWSFlux"][crPtr, 4, pFlux];
  (* the torus topology needs the cubic group; libaim 1.7.1 refuses it otherwise (-8) and writes nothing *)
  torusRC = ffi["crystTorus"][crPtr, pNBRC, pEuler];
  ffi["crystKInfo"][crPtr, pDim, pNK3, pNKTot, pGap, pMet];
  ffi["crystIntCell"][ctx, crPtr, 12, 20, 20, 1, pSym, pSumS];
  ffi["crystIntCell"][ctx, crPtr, 12, 20, 20, 0, pC1,  pSumC];

  flux    = RawMemoryImport[pFlux,  {"List", 2}];
  nbrc    = If[torusRC == 0, RawMemoryImport[pNBRC,  {"List", 4}], ConstantArray[Indeterminate, 4]];
  euler   = If[torusRC == 0, First[RawMemoryImport[pEuler, {"List", 1}]], Indeterminate];
  nk3     = RawMemoryImport[pNK3,   {"List", 3}];
  gap     = First[RawMemoryImport[pGap,   {"List", 1}]];
  isMet   = First[RawMemoryImport[pMet,   {"List", 1}]];
  symRows = Partition[RawMemoryImport[pSym, {"List", 8 * nBasis}], 8];
  c1Rows  = Partition[RawMemoryImport[pC1,  {"List", 8 * nBasis}], 8];

  ffi["ctxDestroy"][ctx];
  ffi["crystDestroy"][crPtr];
  <|
    "crystal"             -> kind,
    "aBohr"               -> N[aBohr],
    "autoKGrid"           -> nk3,
    "isMetallic"          -> isMet,
    "bandGapHa"           -> gap,
    "maxMirrorNormalFlux" -> Max[flux],
    "torusNBRC"           -> nbrc,
    "torusEulerChi"       -> euler,
    "N_SymMaximal"        -> symRows[[All, 2]],
    "N_ExplicitC1"        -> c1Rows[[All, 2]],
    "q_SymMaximal"        -> symRows[[All, 3]],
    "L_SymMaximal"        -> symRows[[All, 7]],
    "rBCP_Bohr"           -> symRows[[1, 8]],
    "SymVsC1_MaxPopDiff"  -> Max[Abs[symRows[[All, 2]] - c1Rows[[All, 2]]]]
  |>
];

aimCDyadicWittRoundTrip[mat3x3_List] := Module[{pM, pB, pOut, pTr},
  pM   = allocDouble[mat3x3];
  pB   = allocZeroDouble[256];
  pOut = allocZeroDouble[9];
  pTr  = allocZeroDouble[1];
  ffi["dyadicToWitt"][pM, pB];
  ffi["wittToDyadic"][pB, pOut, pTr];
  <|
    "wittMV" -> RawMemoryImport[pB, {"List", 256}],
    "dyadic" -> Partition[RawMemoryImport[pOut, {"List", 9}], 3],
    "trace"  -> First[RawMemoryImport[pTr, {"List", 1}]]
  |>
];

aimCMaxwellFaradayStress44[eVec3_List, bVec3_List, cAU_: 137.035999084] := Module[
  {pE, pB, pF, pL, pU, pS, pT},
  pE = allocDouble[eVec3];
  pB = allocDouble[bVec3];
  pF = allocZeroDouble[256];
  pL = allocZeroDouble[1];
  pU = allocZeroDouble[1];
  pS = allocZeroDouble[3];
  pT = allocZeroDouble[9];
  ffi["faradayStress"][pE, pB, N[cAU], pF, pL, pU, pS, pT];
  <|
    "faradayMV"    -> RawMemoryImport[pF, {"List", 256}],
    "lagrangianEM" -> First[RawMemoryImport[pL, {"List", 1}]],
    "energyDens"   -> First[RawMemoryImport[pU, {"List", 1}]],
    "poynting"     -> RawMemoryImport[pS, {"List", 3}],
    "stressDyadic" -> Partition[RawMemoryImport[pT, {"List", 9}], 3]
  |>
];

aimCCovariantDipole44[dRaw3_List, qNet_, shiftY3_List] := Module[{pD, pY, pD0, pD1, pSh},
  pD  = allocDouble[dRaw3];
  pY  = allocDouble[shiftY3];
  pD0 = allocZeroDouble[256];
  pD1 = allocZeroDouble[256];
  pSh = allocZeroDouble[3];
  ffi["covDipole44"][pD, N[qNet], pY, pD0, pD1, pSh];
  <|
    "dipoleOrigMV"    -> RawMemoryImport[pD0, {"List", 256}],
    "dipoleShiftedMV" -> RawMemoryImport[pD1, {"List", 256}],
    "dipoleShifted3"  -> RawMemoryImport[pSh, {"List", 3}]
  |>
];

aimCDiracPolarMTH[spinorEven8_List] := Module[{pSp, pG, pS, pO, pR0, pBe, pJ4, pR8},
  pSp = allocDouble[spinorEven8];
  pG  = allocZeroDouble[1];
  pS  = allocZeroDouble[1];
  pO  = allocZeroDouble[1];
  pR0 = allocZeroDouble[1];
  pBe = allocZeroDouble[1];
  pJ4 = allocZeroDouble[4];
  pR8 = allocZeroDouble[8];
  ffi["diracPolar"][pSp, pG, pS, pO, pR0, pBe, pJ4, pR8];
  <|
    "gammaOsmotic" -> First[RawMemoryImport[pG,  {"List", 1}]],
    "sigmaBar"     -> First[RawMemoryImport[pS,  {"List", 1}]],
    "omegaPS"      -> First[RawMemoryImport[pO,  {"List", 1}]],
    "rho0"         -> First[RawMemoryImport[pR0, {"List", 1}]],
    "betaYT"       -> First[RawMemoryImport[pBe, {"List", 1}]],
    "current4"     -> RawMemoryImport[pJ4, {"List", 4}],
    "rotorEven8"   -> RawMemoryImport[pR8, {"List", 8}]
  |>
];

aimCComptonErfCoulomb[r_, lambdaC_] := Module[{pPhi, pE},
  pPhi = allocZeroDouble[1];
  pE   = allocZeroDouble[1];
  ffi["comptonErf"][N[r], N[lambdaC], pPhi, pE];
  <|
    "phi"  -> First[RawMemoryImport[pPhi, {"List", 1}]],
    "eRad" -> First[RawMemoryImport[pE,   {"List", 1}]]
  |>
];

$h2pLChemResultKeys = {
  "EBO", "alphaPar", "alphaPerp", "EDBOC", "EnonBOShift",
  "NAtom1", "NAtom2", "zBCP", "rhoBCP", "lapBCP",
  "Efns", "EDiracShift", "ErecoilRel", "EQEDTot", "EcavityPF",
  "EtotalMax", "EIQA1", "EIQA2", "reAlphaW", "imAlphaW",
  "betaZZZ", "alphaPrimeXY", "deltaGParPPM", "deltaGPerpPPM",
  "bF1MHz", "bF2MHz", "NQCCDkHz", "gRot", "nPhoton", "gSuperNorm"
};

$h2pLChemDiagKeys = {
  "NResidual", "NErrorEstimate", "EelAtom1", "EelAtom2", "EelResidual", "EIQAResidual",
  "surfaceEtaEnd", "surfaceXiFrozen", "unsupportedFlags", "empiricalFlags"
};

aimCH2pLChemMax[] := aimCH2pLChemMax[<||>];

aimCH2pLChemMax[paramsAssoc_Association] :=
  h2pLChemCall["h2pLChemMaxFlat", $h2pLChemResultKeys, paramsAssoc];

aimCH2pLChemMaxDiag[paramsAssoc_Association] :=
  h2pLChemCall["h2pLChemDiagFlat", $h2pLChemDiagKeys, paramsAssoc];

h2pLChemCall[symbol_String, keys_List, paramsAssoc_Association] := Module[
  {isHD, fl, jRot, dials, pDials, pOut, rc, b},
  isHD  = Round[Lookup[paramsAssoc, "isHDPlus", 0]];
  fl    = BitAnd[Round[Lookup[paramsAssoc, "rungFlags", 32767]], 32767];
  jRot  = Round[Lookup[paramsAssoc, "JRot", 0]];
  dials = N[{
    Lookup[paramsAssoc, "RBohr", 2.0],
    Lookup[paramsAssoc, "FzAU", 0.0],
    Lookup[paramsAssoc, "FxAU", 0.0],
    Lookup[paramsAssoc, "BzAU", 0.0],
    Lookup[paramsAssoc, "omegaAU", 0.0],
    Lookup[paramsAssoc, "gammaDampAU", 0.01],
    Lookup[paramsAssoc, "lambdaCavAU", 0.0],
    Lookup[paramsAssoc, "omegaCavAU", 0.435],
    Lookup[paramsAssoc, "cAU", 137.035999084]
  }];
  pDials = allocDouble[dials];
  pOut   = allocZeroDouble[Length[keys]];
  rc     = ffi[symbol][isHD, fl, jRot, pDials, pOut];
  b      = RawMemoryImport[pOut, {"List", Length[keys]}];
  If[rc != 0, Return[Failure["CH2pLChemError", <|"Code" -> rc|>], Module]];
  AssociationThread[keys, Map[If[NumberQ[#], #, Indeterminate] &, b]]
];

End[];
EndPackage[];
