#!/usr/bin/env wolframscript
(* Copyright (C) 2026 Eric Brown *)
(* TestAIMCallingCFiles.wls - the bindings of AIMC.wl for wavefunction handles and files, the pair density, bond
   paths and the symmetry and tolerance basin calls, each against a reference that this script derives or that AIM.wl
   computes. Arguments: the source directory and the path of libaim.

   C function                                  Reference
   aim_wfn_load_file                         the header, nuclei and electron count that this script parses from the text of
                                               a .wfn and a .wfx file; the files that the two writers write, read back, give
                                               the density of AIM.wl and the nuclei bit for bit (Wide-WFN)
   aim_wfn_natoms, _nelec, _nao              the same parsed values and the spec
   aim_wfn_write_wide_wfn, _write_wfx3       the round trip just described
   aim_wfn_xc_info, _set_xc_metadata         the values set, read back; the tiers of the header's contract
   aim_wfn_set_rhf_exchange_cumulant,
   _set_1e_exact_cumulant, _set_cumulant_modes,
   _set_active_2rdm                            the IQA integrand uIQA of AIM.wl for the same cumulant, with the exchange of
                                               a doubly occupied orbital written by hand (lambda = -2, matrix phi phi^T)
   aim_trace_bond_path                       aimTraceBondPath of AIM.wl, both directions
   aim_integrate_basins_sym                  aimIntegrateAtomAdaptive of AIM.wl, the call that aimIntegrateBasins makes for
                                               each atom, for one atom; aim_integrate_basins_flat and _tol, bit for bit,
                                               for two atoms
   aim_integrate_basins_tol                  the same native call (one atom); the C adaptive call and the sym call, atom by
                                               atom and bit for bit, for two atoms

   Doubles that must agree "bit for bit" are compared by their eight bytes. A refused call must give a Failure that
   carries the C status. Set AIM_WL_KEEP_GOING=1 to list every failed check instead of stopping at the first. *)

args = If[Length[$ScriptCommandLine] >= 2, Rest[$ScriptCommandLine],
  Replace[$CommandLine, {___, "-script", _, rest___} :> {rest}]];
srcDir = args[[1]];
libPath = args[[2]];

Get[FileNameJoin[{srcDir, "wolfram", "AIM.wl"}]];
Get[FileNameJoin[{srcDir, "wolfram", "AIMC.wl"}]];

keepGoing = Environment["AIM_WL_KEEP_GOING"] === "1";
failed = {};
nChecks = 0;
tempFiles = {};
newTempFile[] := With[{f = ExpandFileName[CreateFile[]]}, AppendTo[tempFiles, f]; f];
cleanupTempFiles[] := (Scan[If[FileExistsQ[#], DeleteFile[#]] &, tempFiles]; tempFiles = {});

(* the message is built only when the check fails *)
SetAttributes[assertTrue, HoldRest];
assertTrue[cond_, msg_] := (nChecks++;
  If[!TrueQ[cond],
    With[{m = msg},
      WriteString["stderr", "FAIL: " <> m <> "\n"];
      If[keepGoing, AppendTo[failed, m], cleanupTempFiles[]; Exit[1]]]]);

loadInfo = aimCLoadLibrary[libPath];
assertTrue[AssociationQ[loadInfo] && loadInfo["status"] === "loaded", "ForeignFunctionLoad libaim"];

(* The leaves of nested lists and associations, and equality of doubles to the last bit by their eight bytes: SameQ and
   Equal let approximate numbers differ in their last bits, and a NaN of the C library (V_IQA and E_IQA without IQA)
   comes back as a machine real NaN, which no subtraction can compare *)
leaves[x_Association] := Flatten[leaves /@ Values[x]];
leaves[x_List] := Flatten[leaves /@ x];
leaves[x_] := {x};
doubleBytes[x_Real] := ExportByteArray[{x}, "Real64"];
sameDouble[x_, y_] := If[Head[x] === Real && Head[y] === Real, doubleBytes[x] === doubleBytes[y], x === y];
bitEqual[a_, b_] := With[{la = leaves[a], lb = leaves[b]},
  Length[la] === Length[lb] && And @@ MapThread[sameDouble, {la, lb}]];
(* the first leaf at which two results differ, for the message of a failed check *)
firstDiff[a_, b_] := With[{la = leaves[a], lb = leaves[b]},
  If[Length[la] =!= Length[lb], {"lengths", Length[la], Length[lb]},
    SelectFirst[Transpose[{Range[Length[la]], la, lb}], !sameDouble[#[[2]], #[[3]]] &, "equal"]]];
(* exponent bits all one and a mantissa that is not zero: the first two bytes of the big-endian double and the rest *)
nanQ[x_] := Head[x] === Real && Module[{b = Normal[ExportByteArray[{x}, "Real64", ByteOrdering -> 1]]},
  BitAnd[b[[1]], 127] == 127 && BitAnd[b[[2]], 240] == 240 && (BitAnd[b[[2]], 15] != 0 || Max[b[[3 ;;]]] > 0)];
failCode[f_] := If[FailureQ[f], f[[2]]["Code"], None];

(* numbers of a text, as the big test reads a .wfn: Fortran exponents D and E; N turns long decimals into machine reals *)
wfnNumbers[s_String] := (N[ToExpression[StringReplace[#, RegularExpression["[EeDd]"] :> "*^"]]] &) /@
  StringCases[s, RegularExpression["[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[EeDd][+-]?[0-9]+)?"]];
wfxBlock[text_String, tag_String] :=
  First[StringCases[text, "<" <> tag <> ">" ~~ Shortest[b__] ~~ "</" <> tag <> ">" :> b], ""];

dataFile[name_] := FileNameJoin[{srcDir, "tests", "data", name}];

(* H2+ in two s Gaussians of exponent 0.65, 2 bohr apart (one electron), and the same in a doubly occupied orbital *)
al = 0.65; rDist = 2.0;
s12 = Exp[-0.5 al rDist^2];
cMO = 1.0/Sqrt[2.0 (1.0 + s12)];
specH2p = <|"atomicZ" -> {1.0, 1.0}, "atomXYZ" -> {{0.0, 0.0, 0.0}, {0.0, 0.0, rDist}},
  "shells" -> {<|"atom" -> 1, "l" -> 0, "exponents" -> {al}, "coeffs" -> {1.0}|>,
    <|"atom" -> 2, "l" -> 0, "exponents" -> {al}, "coeffs" -> {1.0}|>},
  "cart" -> 0, "coeffsAreNorm" -> 1, "noOcc" -> {1.0}, "noC" -> {{cMO, cMO}}|>;
specH2 = <|specH2p, "noOcc" -> {2.0}|>;
wfnH2p = aimCreateGTOWfn[specH2p];

(* ------------------------------------------------------------------------------------------------------------ *)
(* 1. Files: aim_wfn_load_file, natoms, nelec, xc_info                                                         *)
(* ------------------------------------------------------------------------------------------------------------ *)

assertTrue[failCode[aimCLoadWfn[dataFile["no_such_file.wfn"]]] === -4, "load: a missing file is AIM_ERR_IO"];
badFile = newTempFile[];
WriteString[badFile, "not a wavefunction\n"]; Close[badFile];
assertTrue[Module[{c = failCode[aimCLoadWfn[badFile]]}, IntegerQ[c] && c < 0], "load: garbage is refused"];
assertTrue[FailureQ[aimCLoadWfn[""]] && FailureQ[aimCLoadWfn["a" <> FromCharacterCode[0] <> "b"]],
  "load: an empty path and a path with an embedded zero are refused before C"];

(* H2O, a classic .wfn: the header, nuclei and occupations as the script parses them from the text *)
h2oText = Import[dataFile["h2o_rhf_631gs.wfn"], "Text"];
h2oLines = StringSplit[h2oText, "\n"];
{h2oNMO, h2oNPrim, h2oNAtom} = Round[wfnNumbers[h2oLines[[2]]]];
h2oAtomRows = wfnNumbers /@ h2oLines[[3 ;; 2 + h2oNAtom]];
h2oZ = Last /@ h2oAtomRows;
h2oXYZ = #[[3 ;; 5]] & /@ h2oAtomRows;
h2oNElectrons = Total[StringCases[h2oText, "OCC NO =" ~~ Whitespace ~~ n : NumberString :> ToExpression[n]]];
assertTrue[h2oNAtom == 3 && Sort[h2oZ] == {1., 1., 8.} && h2oNElectrons == 10., "the parsed header of the H2O file"];

h2o = aimCLoadWfn[dataFile["h2o_rhf_631gs.wfn"]];
assertTrue[Head[h2o] === aimCWfnHandle, "load: H2O gives a handle: " <> ToString[InputForm[h2o]]];
info = aimCWfnInfo[h2o];
assertTrue[AssociationQ[info] && info["nAtoms"] == h2oNAtom && Abs[info["nElectrons"] - h2oNElectrons] < 1.*^-6 &&
  info["formatName"] === "WFNClassic" && info["status"] == 0 && info["nAO"] > 0 &&
  Max[Abs[info["atomicZ"] - h2oZ]] < 1.*^-9 && Max[Abs[info["atomXYZ"] - h2oXYZ]] < 1.*^-14 &&
  info["xcTierName"] === "HF_EXCHANGE",
  "load: the .wfn information against the parsed header " <> ToString[InputForm[KeyDrop[info, "atomXYZ"]]]];
assertTrue[Head[aimCXCInfo[h2o]] === Association && aimCXCInfo[h2o]["xcTierName"] === "HF_EXCHANGE",
  "xc_info of a loaded determinant"];

(* tetrahedrane, a .wfx: the same checks against the blocks of the text *)
tetPath = dataFile["tetrahedrane_rhf_def2tzvp.wfx"];
tetText = Import[tetPath, "Text"];
tetZ = wfnNumbers[wfxBlock[tetText, "Nuclear Charges"]];
tetXYZ = Partition[wfnNumbers[wfxBlock[tetText, "Nuclear Cartesian Coordinates"]], 3];
tetNElectrons = First[wfnNumbers[wfxBlock[tetText, "Number of Electrons"]]];
tet = aimCWithWfn[tetPath, aimCWfnInfo];
assertTrue[AssociationQ[tet] && tet["nAtoms"] == Length[tetZ] == 8 && Abs[tet["nElectrons"] - tetNElectrons] < 1.*^-6 &&
  tetNElectrons == 28. && StringContainsQ[tet["formatName"], "WFX"] && Max[Abs[tet["atomicZ"] - tetZ]] < 1.*^-9 &&
  Max[Abs[tet["atomXYZ"] - tetXYZ]] < 1.*^-14 && tet["xcTierName"] === "HF_EXCHANGE",
  "load: the .wfx information against the parsed blocks " <> ToString[InputForm[KeyDrop[tet, "atomXYZ"]]]];

aimCDestroyWfn[h2o];
assertTrue[FailureQ[aimCWfnInfo[h2o]] && FailureQ[aimCDestroyWfn[h2o]] && FailureQ[aimCXCInfo[h2o]],
  "a destroyed handle gives Failure"];
assertTrue[FailureQ[aimCXCInfo["no source"]] && FailureQ[aimCWriteWFX3[Failure["x", <||>], "a"]],
  "a call with no wavefunction source gives Failure"];

(* ------------------------------------------------------------------------------------------------------------ *)
(* 2. Writers and the handle lifecycle                                                                            *)
(* ------------------------------------------------------------------------------------------------------------ *)

(* The two writers, read back: the density of AIM.wl at points off the axes, and the coordinates (irrational, so that a
   short format shows). The Wide-WFN keeps them bit for bit, the WFX to 1e-14. *)
specOff = <|specH2p, "atomXYZ" -> {{0.1, -Sqrt[2.0], Pi/7.}, {0.1, -Sqrt[2.0], Pi/7. + 2.0}}|>;
ptsRT = {{0.23, -1.31, 0.64}, {-0.41, -1.19, 1.12}};
refRT = aimEvalDensityBatch[aimCreateGTOWfn[specOff], ptsRT, 2, 1];
specRT = aimCEvalDensityBatch[specOff, ptsRT, 2, 1, 2, $ProcessorCount];
Do[
  file = newTempFile[];
  assertTrue[w[specOff, file] === 0, "write: " <> ToString[w]];
  aimCWithWfn[file, Function[{h},
    With[{d = aimCEvalDensityBatch[h, ptsRT, 2, 1, 2, $ProcessorCount], i = aimCWfnInfo[h]},
      assertTrue[Max[Table[Max[Abs[N[refRT[[j, k]]] - d[[j, k]]]], {j, 2}, {k, {"rho", "grad", "hess", "lap", "G", "K", "L"}}]] < 1.*^-12,
        "read back the density of AIM.wl: " <> ToString[w]];
      assertTrue[Max[Abs[Flatten[Values /@ d] - Flatten[Values /@ specRT]]] < 1.*^-12,
        "read back the density of the spec call: " <> ToString[w]];
      assertTrue[Max[Abs[i["atomXYZ"] - N[specOff["atomXYZ"]]]] <= If[w === aimCWriteWideWfn, 0., 1.*^-14] &&
        i["atomicZ"] == {1., 1.} && Abs[i["nElectrons"] - 1.] < 1.*^-12 && i["nAtoms"] == 2,
        "read back the nuclei and the electron count: " <> ToString[w]]]]],
  {w, {aimCWriteWideWfn, aimCWriteWFX3}}
];
assertTrue[FailureQ[aimCWriteWideWfn[specH2p, ""]] && FailureQ[aimCWriteWFX3[specH2p, "a" <> FromCharacterCode[0]]] &&
  Module[{c = aimCWriteWFX3[specH2p, FileNameJoin[{$TemporaryDirectory, "no_such_dir_aim", "x.wfx"}]]}, IntegerQ[c] && c < 0],
  "writers: an empty path, a path with an embedded zero and a missing directory are refused"];

If[aimCHasHDF5[],
  Module[{wfxTmp = newTempFile[], h5Tmp = newTempFile[], wfxRtTmp = newTempFile[], sMat, eriT, md1},
    assertTrue[aimCWriteWFX3[specOff, wfxTmp] === 0 &&
      aimCWfxToH5[wfxTmp, h5Tmp] === 0 &&
      aimCIsH5File[h5Tmp] && aimIsH5File[h5Tmp],
      "aim_h5 v1.0 write & detection"];
    aimCWithWfn[h5Tmp, Function[{hH5},
      With[{infoH5 = aimCWfnInfo[hH5], dH5 = aimCEvalDensityBatch[hH5, ptsRT, 2, 1, 2, $ProcessorCount]},
        assertTrue[infoH5["formatName"] === "AIM_H5" && infoH5["nAtoms"] == 2 &&
          Max[Abs[dH5[[1, "rho"]] - N[refRT[[1, "rho"]]]]] < 1.*^-13,
          "aim_h5 direct load and density match"]
      ];
      assertTrue[aimCH5PopulateMDIntegrals[hH5, h5Tmp, 1, 1, 1.*^-13] === 0, "aim_h5 /integrals populate"];
      sMat = aimCH5ReadInt1eMatrix[h5Tmp, "overlap"];
      eriT = aimCH5ReadERIDense[h5Tmp];
      md1 = aimCMDInt1e[hH5];
      assertTrue[Abs[aimCH5ReadCoreEnergy[h5Tmp] - 0.5] < 1.*^-13 &&
        Max[Abs[sMat - md1["S"]]] < 1.*^-13 &&
        Dimensions[eriT] === {2, 2, 2, 2} &&
        Abs[eriT[[1, 1, 1, 1]] - N[Pi^(5/2) / (4.0 * al^(5/2))]] < 1.*^-12 &&
        Max[Abs[eriT - Transpose[eriT, {2, 1, 3, 4}]]] < 1.*^-13 &&
        Max[Abs[eriT - Transpose[eriT, {3, 4, 1, 2}]]] < 1.*^-13,
        "aim_h5 /integrals S, Vnn, and 8-fold COO ERI parity"];
    ]];
    assertTrue[aimCH5GetFileLibver[h5Tmp] === {2, 2}, "aim_h5 default libver is V110"];
    With[{projRes = aimCH5RunProject[h5Tmp, 0, 1]},
      assertTrue[AssociationQ[projRes] && projRes["status"] == 0 && projRes["nCPs"] == 3 && projRes["nAtoms"] == 2,
        "aim_h5 /aim run project"];
      With[{top = aimCH5ReadTopology[h5Tmp], bas = aimCH5ReadBasins[h5Tmp], tp = aimCH5ReadTracedPaths[h5Tmp]},
        assertTrue[AssociationQ[top] && top["nCPs"] == 3 && top["poincareHopf"] == 1 &&
          AssociationQ[bas] && bas["nAtoms"] == 2 && Abs[Total[Lookup[bas["atoms"], "N"]] - 1.] < 1.*^-3 &&
          AssociationQ[tp] && tp["nPaths"] >= 2 &&
          AllTrue[Select[tp["paths"], #["pathKind"] == 1 &], #["converged"] == 1 && Length[#["pointsXYZ"]] >= 2 &],
          "aim_h5 /aim topology, debug traced paths, & basins persistence"]
      ]
    ];
    Module[{projTmp = newTempFile[], projDotH5, evalDirect, evalH5, evalH5Root},
      projDotH5 = projTmp <> ".h5";
      assertTrue[aimCH5ProjectCreate[projTmp, "WL15Multi"] === 0 &&
        aimCH5AddWfxMolecule[projTmp, "h2p_off", wfxTmp] === 0 &&
        aimCH5ListMolecules[projTmp] === {"h2p_off"} &&
        aimCH5BuildAndStoreApproxDensity[projTmp <> "#h2p_off", 2] === 0 &&
        aimCH5BuildAndStoreApproxDensity[h5Tmp, 2] === 0 &&
        aimCH5ProjectCreate[projDotH5, "WL15DotH5"] === 0 &&
        aimCH5AddWfxMolecule[projDotH5, "h2p_off", wfxTmp] === 0 &&
        aimCH5RunProject[projDotH5 <> "#h2p_off", 0, 0]["nCPs"] == 3 &&
        Length[aimCH5ReadTracedPaths[projDotH5 <> "#h2p_off"]["paths"]] >= 2,
        "aim_h5 multi-molecule container (.h5 & extensionless) + /approx_density + debug traced paths"];
      evalDirect = aimCMultipoleApproxDensityEval[specOff, 2, ptsRT, 2];
      evalH5 = aimCH5EvalApproxDensity[projTmp <> "#h2p_off", ptsRT, 2];
      evalH5Root = aimCH5EvalApproxDensity[h5Tmp, ptsRT, 2];
      assertTrue[evalH5 === evalH5Root &&
        Max[Abs[Flatten[Values /@ evalDirect] - Flatten[Values /@ evalH5]]] < 1.*^-13,
        "aim_h5 reloaded /approx_density cartoon matches bit-for-bit across containers and <1e-13 vs specOff"];
      Quiet[DeleteFile[{projTmp, projDotH5}]]
    ];
    assertTrue[aimCH5ToWfx[h5Tmp, wfxRtTmp] === 0 && !aimCIsH5File[wfxRtTmp], "aim_h5 -> wfx"];
  ]
];

(* the handle of a spec keeps the nuclei exactly, and a handle is released by aimCDestroyWfn only *)
hSpec = aimCCreateWfn[specOff];
infoSpec = aimCWfnInfo[hSpec];
assertTrue[infoSpec["atomXYZ"] === N[specOff["atomXYZ"]] && infoSpec["atomicZ"] === {1., 1.} && infoSpec["nAtoms"] == 2 &&
  infoSpec["nAO"] == 2 && aimCWfnInfo[specOff]["nAO"] == 2 && !KeyExistsQ[infoSpec, "formatName"],
  "info of a handle made from a spec: " <> ToString[InputForm[infoSpec]]];
captured = None;
assertTrue[aimCWithWfn[specH2p, Function[{h}, captured = h; aimCWfnInfo[h]["nAtoms"]]] == 2 &&
  FailureQ[aimCWfnInfo[captured]], "aimCWithWfn releases the handle after the call"];
CheckAbort[aimCWithWfn[specH2p, Function[{h}, captured = h; Abort[]]], Null];
assertTrue[Head[captured] === aimCWfnHandle && FailureQ[aimCWfnInfo[captured]], "aimCWithWfn releases the handle after an abort"];
assertTrue[FailureQ[aimCWithWfn[dataFile["no_such_file.wfn"], aimCWfnInfo]] && FailureQ[aimCWithWfn[<|"atomicZ" -> {1.0}|>, aimCWfnInfo]],
  "aimCWithWfn passes on the Failure of a load or a spec"];
(* a handle that is given back to aimCWithWfn is not the call's to release: the call does not apply to it *)
assertTrue[Head[aimCWithWfn[hSpec, aimCWfnInfo]] === aimCWithWfn && AssociationQ[aimCWfnInfo[hSpec]],
  "aimCWithWfn takes a path or a spec only"];

(* shapes and refusals before and inside C *)
assertTrue[AllTrue[{<|specH2p, "noC" -> {{1.0}}|>, <|specH2p, "cart" -> 2|>, <|specH2p, "shells" -> {}|>,
    <|specH2p, "atomXYZ" -> {{0.0, 0.0, 0.0}}|>, <|specH2p, "atomXYZ" -> {{0.0, 0.0, 0.0}, {0.0, 0.0, 1.1*^6}}|>},
  FailureQ[aimCCreateWfn[#]] &], "bad specs and a coordinate beyond 1e6 bohr are refused"];
assertTrue[FailureQ[aimCEvalDensityBatch[specH2p, {{0.0, 0.0}}, 0, 0]], "points of the wrong shape are refused"];

(* ------------------------------------------------------------------------------------------------------------ *)
(* 3. The pair density. set_xc_metadata and xc_info are tested by setting and reading back; the other four setters by the  *)
(* IQA integrand of AIM.wl for the same cumulant                                                                          *)
(* ------------------------------------------------------------------------------------------------------------ *)

ptIQA = {0.1, 0.2, 0.3};
probe[h_] := aimCEvalMaxwellFieldsBatch[h, {ptIQA}, 0, 2, $ProcessorCount][[1]]["uIQA"];
nativeU[spec_] := aimEvalMaxwellFieldsBatch[aimCreateGTOWfn[spec], {ptIQA}, 0][[1]]["uIQA"];
modeRHF = <|"lambda" -> -2.0, "aoMat" -> cMO^2 {{1., 1.}, {1., 1.}}|>;
uNatHartree = nativeU[specH2];
uNatRHF = nativeU[<|specH2, "cumulantModes" -> {modeRHF}|>];

h = aimCCreateWfn[specH2];
assertTrue[aimCXCInfo[h]["xcTierName"] === "NONE" && aimCXCInfo[h]["xcTier"] == 0,
  "a gto handle of two electrons carries no cumulant"];
uHartree = probe[h];
assertTrue[Abs[uHartree - uNatHartree] < 1.*^-11, "Hartree-only IQA integrand against AIM.wl"];
assertTrue[Module[{c = aimCSet1eExactCumulant[h]}, IntegerQ[c] && c < 0] && aimCXCInfo[h]["xcTierName"] === "NONE" &&
  sameDouble[probe[h], uHartree], "the one-electron cumulant refuses two electrons and leaves the handle as it was"];
assertTrue[aimCSetRHFExchangeCumulant[h] === 0 && aimCXCInfo[h]["xcTierName"] === "HF_EXCHANGE", "RHF exchange"];
uRHF = probe[h];
assertTrue[Abs[uRHF - uNatRHF] < 1.*^-11 && Abs[uRHF - uHartree] > 1.*^-6,
  "RHF exchange: the IQA integrand of AIM.wl with the mode -2 phi phi^T written by hand, and not Hartree only"];
assertTrue[aimCSetCumulantModes[h, {}] === 0 && Abs[probe[h] - uHartree] < 1.*^-14, "no modes is Hartree only"];
assertTrue[aimCSetCumulantModes[h, {modeRHF}] === 0 && Abs[probe[h] - uRHF] < 1.*^-13, "the same exchange as an explicit mode"];
assertTrue[AllTrue[{{<|"lambda" -> 1.0, "aoMat" -> {{1.0}}|>}, {<|"lambda" -> {}, "aoMat" -> modeRHF["aoMat"]|>},
    {<|"lambda" -> I, "aoMat" -> modeRHF["aoMat"]|>}, {<|"lambda" -> 1.0|>}, {<|"lambda" -> 1.0, "aoMat" -> I modeRHF["aoMat"]|>}},
  FailureQ[aimCSetCumulantModes[h, #]] &] && Abs[probe[h] - uRHF] < 1.*^-13, "modes of the wrong shape or type are refused and change nothing"];
(* two modes of different weights, given to AIM.wl as well (symmetric matrices), in both orders: the pairs of a weight and
   its matrix must stay together, and the sum does not depend on the order *)
modesTwo = {<|"lambda" -> -1.3, "aoMat" -> {{0.4, 0.1}, {0.1, 0.2}}|>, <|"lambda" -> 0.7, "aoMat" -> {{0.3, -0.2}, {-0.2, 0.5}}|>};
uNatTwo = nativeU[<|specH2, "cumulantModes" -> modesTwo|>];
assertTrue[aimCSetCumulantModes[h, modesTwo] === 0 && Abs[probe[h] - uNatTwo] < 1.*^-11 && Abs[uNatTwo - uHartree] > 1.*^-6 &&
  Abs[uNatTwo - uRHF] > 1.*^-6 && aimCSetCumulantModes[h, Reverse[modesTwo]] === 0 && Abs[probe[h] - uNatTwo] < 1.*^-11,
  "two explicit modes of different weights against AIM.wl given the same modes: " <>
    ToString[InputForm[{probe[h], uNatTwo, uHartree, uRHF}]]];

(* an active 2-RDM that describes the same determinant: one doubly occupied orbital, as the active space or as the
   inactive core (P2 = 2, trace N (N - 1) = 2) *)
assertTrue[aimCSetActive2RDM[h, <|"nAct" -> 1, "rdm1" -> {{2.0}}, "rdm2" -> {2.0}|>] === 0 &&
  aimCXCInfo[h]["xcTierName"] === "EXACT_2RDM" && Abs[probe[h] - uRHF] < 1.*^-13, "a determinant given as an active 2-RDM"];
assertTrue[aimCSetActive2RDM[h, <|"nAct" -> 1, "refMOs" -> {{cMO, cMO}}, "rdm1" -> {{2.0}}, "rdm2" -> {2.0}|>] === 0 &&
  Abs[probe[h] - uRHF] < 1.*^-13, "active 2-RDM with reference orbitals"];
assertTrue[aimCSetActive2RDM[h, <|"nInact" -> 1, "nAct" -> 0|>] === 0 && aimCXCInfo[h]["xcTierName"] === "EXACT_2RDM" &&
  Abs[probe[h] - uRHF] < 1.*^-13 && aimCSetActive2RDM[h, <|"nInact" -> 1, "inactIdx" -> {0}, "nAct" -> 0|>] === 0 &&
  Abs[probe[h] - uRHF] < 1.*^-13, "a determinant given as an inactive orbital, with and without its index"];
assertTrue[FailureQ[aimCSetActive2RDM[h, <|"nAct" -> 1, "rdm1" -> {{2.0}}, "rdm2" -> {2.0, 0.0}|>]] &&
  FailureQ[aimCSetActive2RDM[h, <|"nAct" -> 1, "actIdx" -> {1}, "refMOs" -> {{cMO, cMO}}, "rdm1" -> {{2.0}}, "rdm2" -> {2.0}|>]] &&
  FailureQ[aimCSetActive2RDM[h, <|"nAct" -> 1, "actIdx" -> {-1}, "refMOs" -> {{cMO, cMO}}, "rdm1" -> {{2.0}}, "rdm2" -> {2.0}|>]] &&
  FailureQ[aimCSetActive2RDM[h, <|"nAct" -> 1.5, "rdm1" -> {{2.0}}, "rdm2" -> {2.0}|>]] &&
  FailureQ[aimCSetActive2RDM[h, <|"nInact" -> 10^9|>]] && FailureQ[aimCSetActive2RDM[h, <|"nAct" -> 1, "rdm1" -> {{I}}, "rdm2" -> {2.0}|>]],
  "active 2-RDM sizes, counts and values are checked before C"];
assertTrue[aimCSetActive2RDM[h, <|"nAct" -> 1, "rdm1" -> {{2.0}}, "rdm2" -> {1.5}|>] === -8 &&
  aimCSetActive2RDM[h, <|"nInact" -> -1|>] === -1 && aimCSetActive2RDM[h, <|"nInact" -> 5|>] === -3 &&
  aimCXCInfo[h]["xcTierName"] === "EXACT_2RDM" && Abs[probe[h] - uRHF] < 1.*^-13,
  "C refuses a bad trace (-8), a negative count (-1) and an index beyond the orbitals (-3), and leaves an exact 2-RDM in place"];

(* a value that is NaN or infinite reaches C, which refuses it and, without an exact 2-RDM before, withholds the pair density *)
hN = aimCCreateWfn[specH2];
assertTrue[aimCSetActive2RDM[hN, <|"nAct" -> 1, "rdm1" -> {{Indeterminate}}, "rdm2" -> {2.0}|>] === -8 &&
  aimCXCInfo[hN]["xcTierName"] === "UNAVAILABLE" &&
  aimCSetActive2RDM[hN, <|"nAct" -> 1, "rdm1" -> {{2.0}}, "rdm2" -> {Infinity}|>] === -8 &&
  aimCSetActive2RDM[hN, <|"nAct" -> 1, "refMOs" -> {{Indeterminate, cMO}}, "rdm1" -> {{2.0}}, "rdm2" -> {2.0}|>] === -8 &&
  failCode[aimCEvalMaxwellFieldsBatch[hN, {ptIQA}, 0, 2, $ProcessorCount]] === -8,
  "a non-finite 2-RDM or orbital is refused by C and withholds the pair density"];
assertTrue[aimCSetRHFExchangeCumulant[hN] === 0 && aimCXCInfo[hN]["xcTierName"] === "HF_EXCHANGE" &&
  Abs[probe[hN] - uRHF] < 1.*^-13, "a setter restores it"];
aimCDestroyWfn[hN];

(* the metadata, set and read back; C refuses an unknown tier and a negative Compton wavelength *)
assertTrue[aimCSetXCMetadata[h, 2, 3.5*^-4, 0.0125] === 0 &&
  Module[{i = aimCXCInfo[h]}, i["xcTier"] == 2 && i["xcTierName"] === "LOWRANK_MODES" && sameDouble[i["truncResidual"], 3.5*^-4] &&
    sameDouble[i["lambdaC"], 0.0125]], "xc metadata, set and read back"];
assertTrue[FailureQ[aimCSetXCMetadata[h, 6, 0., 0.]] && FailureQ[aimCSetXCMetadata[h, -1, 0., 0.]] &&
  aimCSetXCMetadata[h, 3, 0., -1.] === -1 && FailureQ[aimCSetXCMetadata[h, 3, I, 0.]] &&
  FailureQ[aimCSetXCMetadata[h, 3, 0., "x"]] && aimCXCInfo[h]["xcTier"] == 2,
  "xc metadata refusals change nothing: the bridge refuses a tier outside 0 to 5, C a negative Compton wavelength (-1)"];
assertTrue[aimCSetXCMetadata[h, 5, 0.0, 0.0] === 0 && aimCXCInfo[h]["xcTierName"] === "UNAVAILABLE" &&
  failCode[aimCEvalMaxwellFieldsBatch[h, {ptIQA}, 0, 2, $ProcessorCount]] === -8 &&
  failCode[aimCIntegrateBasinsSym[h, 8, 8, 8, 1, 1, 1, 2, $ProcessorCount]] === -8, "an unavailable pair density withholds IQA"];
assertTrue[aimCSetRHFExchangeCumulant[h] === 0 && aimCXCInfo[h]["xcTierName"] === "HF_EXCHANGE", "a setter restores it"];
aimCDestroyWfn[h];

(* one electron: the exact one-electron cumulant that C sets at creation, undone and restored bit for bit *)
h1 = aimCCreateWfn[specH2p];
u1 = probe[h1];
assertTrue[aimCXCInfo[h1]["xcTierName"] === "NONE" && Abs[u1 - nativeU[specH2p]] < 1.*^-11,
  "a one-electron handle: the exact cumulant, as in AIM.wl"];
assertTrue[aimCSetCumulantModes[h1, {}] === 0 && Abs[probe[h1] - u1] > 1.*^-6, "without the cumulant the electron repels itself"];
assertTrue[aimCSet1eExactCumulant[h1] === 0 && sameDouble[probe[h1], u1] && aimCXCInfo[h1]["xcTierName"] === "NONE",
  "the one-electron cumulant, set again, restores the integrand bit for bit"];
aimCDestroyWfn[h1];

(* ------------------------------------------------------------------------------------------------------------ *)
(* 4. Bond paths: aim_trace_bond_path against aimTraceBondPath                                                *)
(* ------------------------------------------------------------------------------------------------------------ *)

bcp = aimCCertifyCriticalPoint[specH2p, {0.0, 0.0, 1.05}]["xyz"];
Do[
  pC = aimCTraceBondPath[specH2p, bcp, s, 0.02, 400];
  pW = aimTraceBondPath[wfnH2p, bcp, s, 0.02, 400];
  assertTrue[AssociationQ[pC] && pC["terminusAtom0Based"] == If[s > 0, 1, 0] &&
    pW["terminusAtom0Based"] == pC["terminusAtom0Based"] && Length[pC["path"]] == Length[pW["path"]] &&
    Max[Abs[pC["path"] - pW["path"]]] < 1.*^-10 && pC["path"][[1]] == bcp,
    "bond path, C against AIM.wl, direction " <> ToString[s]],
  {s, {1, -1}}
];
(* a handle gives the path of its spec; a path that has not reached an atom ends at -1 *)
hPath = aimCCreateWfn[specH2p];
assertTrue[bitEqual[aimCTraceBondPath[hPath, bcp, 1, 0.02, 400], aimCTraceBondPath[specH2p, bcp, 1, 0.02, 400]] &&
  aimCTraceBondPath[hPath, bcp, 1, 0.02, 5]["terminusAtom0Based"] == -1 && Length[aimCTraceBondPath[hPath, bcp, 1, 0.02, 5]["path"]] == 5,
  "a bond path from a handle, and one cut short at five points"];
aimCDestroyWfn[hPath];
assertTrue[failCode[aimCTraceBondPath[specH2p, bcp, 1, 0.0, 400]] === -1 && failCode[aimCTraceBondPath[specH2p, bcp, 1, -0.02, 400]] === -1 &&
  AllTrue[{1, 0, -5, -2^31, 10^8}, FailureQ[aimCTraceBondPath[specH2p, bcp, 1, 0.02, #]] &&
    aimCTraceBondPath[specH2p, bcp, 1, 0.02, #][[1]] === "InvalidArgument" &] &&
  Length[aimCTraceBondPath[specH2p, bcp, 1, 0.02, 2]["path"]] == 2 &&
  FailureQ[aimCTraceBondPath[specH2p, bcp, 2^31, 0.02, 400]] && FailureQ[aimCTraceBondPath[specH2p, bcp, 1, "x", 400]],
  "bond path argument refusals: C refuses a step that is not positive (-1); the bridge refuses fewer than two points, more than 10^7 and integers beyond int32"];

(* ------------------------------------------------------------------------------------------------------------ *)
(* 5. Basins: aim_integrate_basins_sym and _tol                                                                 *)
(* ------------------------------------------------------------------------------------------------------------ *)

(* one atom, where the native cubature is cheap: s and p functions in a doubly occupied orbital without symmetry *)
cSP = Normalize[{0.5, 0.31, -0.47, 0.62}];
specP = <|"atomicZ" -> {1.0}, "atomXYZ" -> {{0.0, 0.0, 0.0}},
  "shells" -> {<|"atom" -> 1, "l" -> 0, "exponents" -> {0.5}, "coeffs" -> {1.0}|>,
    <|"atom" -> 1, "l" -> 1, "exponents" -> {0.8}, "coeffs" -> {1.0}|>}, "cart" -> 0, "coeffsAreNorm" -> 1,
  "noOcc" -> {2.0}, "noC" -> {cSP}|>;
wfnP = aimCreateGTOWfn[specP];
(* the thread argument of the two new calls defaults to every processor *)
defaultThreads[f_] := Cases[DownValues[f], Verbatim[Optional][Verbatim[Pattern][s_Symbol, _], v_] /; SymbolName[s] === "nThreads" :> v, Infinity];
assertTrue[defaultThreads[aimCIntegrateBasinsSym] === {$ProcessorCount} && defaultThreads[aimCIntegrateBasinsTol] === {$ProcessorCount},
  "the default thread count of the sym and tol calls is $ProcessorCount: " <>
    ToString[InputForm[{defaultThreads[aimCIntegrateBasinsSym], defaultThreads[aimCIntegrateBasinsTol], $ProcessorCount}]]];
(* and so does every other thread argument of the bridge that has a default: the older calls and the multipole approximate density calls
   (the symbol is not evaluated, so that a name that has a value cannot get in the way) *)
threadDefaultsOf[name_String] := DeleteDuplicates[Cases[ToExpression[name, InputForm, Function[s, DownValues[s], HoldAll]],
  Verbatim[Optional][Verbatim[Pattern][s_Symbol, _], v_] /; SymbolName[s] === "nThreads" :> v, Infinity]];
withThreadDefault = Select[Association[Map[StringReplace[#, "AIMC`" -> ""] -> threadDefaultsOf[#] &, Names["AIMC`aimC*"]]],
  # =!= {} &];
assertTrue[Length[withThreadDefault] >= 16 && AllTrue[Values[withThreadDefault], # === {$ProcessorCount} &] &&
  KeyExistsQ[withThreadDefault, "aimCMultipoleApproxDensityEval"] && KeyExistsQ[withThreadDefault, "aimCSearchCriticalPointsMultipoleApproxDensity"],
  "every thread default of the bridge is $ProcessorCount: " <> ToString[InputForm[withThreadDefault]]];
atomKeys = {"N", "q", "dipole", "volume", "G", "K", "L", "EVirial"};
atomDiff[a_, b_] := Max[Abs[Flatten[Lookup[a, atomKeys]] - Flatten[Lookup[b, atomKeys]]]];

(* One native adaptive call serves both calls: aimIntegrateBasins takes, for each atom, the call below (5e-5 electrons,
   3e-3 hartree for the energy, tol_L = min(tol_N, 1e-5)), which is what aim_integrate_basins_sym and, at tol_N 5e-5 and
   tol_L 1e-5, aim_integrate_basins_tol compute. It takes minutes, for it needs 1620 rays and 2e5 points however loose
   the tolerance. *)
adP = aimIntegrateAtomAdaptive[wfnP, 0, 6, 8, 5.*^-5, 3.*^-3, 400000, 0];
cAdP = aimCIntegrateAtomAdaptive[specP, 0, 6, 8, 5.*^-5, 3.*^-3, 400000, 0];
symP = aimCIntegrateBasinsSym[specP, 6, 8, 20, 0];
(* The orbital mixes s and p, so the nucleus, the one attractor that the call lists, is not a critical point of this
   density, which has two maxima beside it. libaim 1.11.0 checks that a listed attractor is a maximum and does not call
   the basin converged otherwise: converged is 0 in the adaptive call and the status is AIM_ERR_CONVERGE (-6), with
   every result present, in the sym and tol calls. The native adaptive call has no such check; its values are those of C
   all the same. *)
assertTrue[AssociationQ[symP] && symP["status"] == -6 && cAdP["report"]["converged"] == 0 && symP["nUniqueComputed"] == 1 &&
  Length[symP["atoms"]] == 1 && atomDiff[symP["atoms"][[1]], adP] < 1.*^-11 && symP["atoms"][[1]]["atomIndex"] == 0 &&
  symP["atoms"][[1]]["nuclearCharge"] == adP["nuclearCharge"] && symP["atoms"][[1]]["center"] == adP["center"] &&
  Abs[symP["populationClosureResidual"] - (adP["N"] - 2.)] < 1.*^-11 && Abs[symP["lagrangianSum"] - adP["L"]] < 1.*^-11 &&
  Abs[symP["maxAbsL"] - Abs[adP["L"]]] < 1.*^-11,
  "aim_integrate_basins_sym of one atom against aimIntegrateAtomAdaptive: " <> ToString[InputForm[{symP, adP, cAdP["report"]}]]];
assertTrue[Abs[symP["atoms"][[1]]["N"] - 2.] < 1.*^-3 && nanQ[symP["atoms"][[1]]["VIQA"]] && nanQ[symP["atoms"][[1]]["EIQA"]] &&
  !nanQ[0.] && !nanQ[1.5] && nanQ[symP["totalEIQA"]],
  "the two electrons of the atom; without IQA the energies V_IQA and E_IQA are NaN: " <> ToString[InputForm[symP]]];
tolP = aimCIntegrateBasinsTol[specP, 6, 8, 5.*^-5, 1.*^-5, 0];
assertTrue[AssociationQ[tolP] && tolP["status"] == -6 && atomDiff[tolP["atoms"][[1]], adP] < 1.*^-11 &&
  tolP["atoms"][[1]]["center"] == adP["center"] && bitEqual[tolP["atoms"], symP["atoms"]] &&
  tolP["errors"][[1]]["nPoints"] == adP["report"]["nPoints"] &&
  Abs[tolP["errors"][[1]]["radialErrorN"] - adP["report"]["radialErrorN"]] < 1.*^-12 &&
  Abs[tolP["errors"][[1]]["radialErrorL"] - adP["report"]["radialErrorL"]] < 1.*^-12 &&
  tolP["errors"][[1]]["nUnconvergedPanels"] == adP["report"]["nUnconvergedPanels"],
  "aim_integrate_basins_tol of one atom against aimIntegrateAtomAdaptive: " <> ToString[InputForm[{tolP, adP["report"]}]]];

(* a density whose maximum is the nucleus (the s orbital alone): the basin is converged, the status is 0, and the records
   of the sym and tol calls hold the values of the adaptive call of C bit for bit (the records against its flat array) *)
specS = Join[specP, <|"noC" -> {{1., 0., 0., 0.}}|>];
cAdS = aimCIntegrateAtomAdaptive[specS, 0, 6, 8, 5.*^-5, 3.*^-3, 400000, 0];
symS = aimCIntegrateBasinsSym[specS, 6, 8, 20, 0];
tolS = aimCIntegrateBasinsTol[specS, 6, 8, 5.*^-5, 1.*^-5, 0];
assertTrue[cAdS["report"]["converged"] == 1 && symS["status"] == 0 && tolS["status"] == 0 &&
  bitEqual[Lookup[symS["atoms"][[1]], atomKeys], Lookup[cAdS, atomKeys]] && bitEqual[tolS["atoms"], symS["atoms"]] &&
  Abs[symS["atoms"][[1]]["N"] - 2.] < 1.*^-3 && tolS["errors"][[1]]["nPoints"] == cAdS["report"]["nPoints"] &&
  sameDouble[tolS["errors"][[1]]["radialErrorN"], cAdS["report"]["radialErrorN"]] &&
  sameDouble[tolS["errors"][[1]]["radialErrorL"], cAdS["report"]["radialErrorL"]],
  "a basin whose attractor is the nucleus is converged: status 0, the values of the adaptive call of C: " <>
    ToString[InputForm[{symS["status"], tolS["status"], firstDiff[Lookup[symS["atoms"][[1]], atomKeys], Lookup[cAdS, atomKeys]], cAdS["report"]}]]];

(* two atoms (H2+): the decoded records of the sym call equal the flat call bit for bit, atom by atom, with their
   nuclear charges and centers *)
flat = aimCIntegrateBasins[specH2p, 10, 16, 20, 1, 2, $ProcessorCount];
sym = aimCIntegrateBasinsSym[specH2p, 10, 16, 20, 1, 1, 1, 2, $ProcessorCount];
assertTrue[AssociationQ[sym] && sym["status"] == flat["status"] && sym["nUniqueComputed"] == 2 && bitEqual[sym["atoms"], flat["atoms"]] &&
  bitEqual[Lookup[sym, {"populationClosureResidual", "lagrangianSum", "totalEIQA", "maxAbsL"}],
    Lookup[flat, {"populationClosureResidual", "lagrangianSum", "totalEIQA", "maxAbsL"}]] &&
  Lookup[sym["atoms"], "atomIndex"] == {0, 1} && Abs[Total[Lookup[sym["atoms"], "N"]] - 1.] < 1.*^-3,
  "the decoded records of aim_integrate_basins_sym equal the flat call bit for bit"];

(* Since libaim 1.7.1 neither the symmetry mode nor the unfolding changes a bit, and neither does the context: the
   default uses every processor, the others are OpenMP with three threads and native threads with four. A coarse mesh
   will do. *)
modes = Table[aimCIntegrateBasinsSym[specH2p, 6, 8, 8, 0, m, u, 2, $ProcessorCount], {m, {1, 0}}, {u, {1, 0}}];
symDefault = aimCIntegrateBasinsSym[specH2p, 6, 8, 8, 0];
symOMP = aimCIntegrateBasinsSym[specH2p, 6, 8, 8, 0, 1, 1, 1, Max[1, $ProcessorCount - 1]];
assertTrue[bitEqual[modes[[1, 1]], modes[[1, 2]]] && bitEqual[modes[[1, 1]], modes[[2, 1]]] && bitEqual[modes[[1, 1]], modes[[2, 2]]] &&
  modes[[2, 2]]["nUniqueComputed"] == 2 && AllTrue[modes[[2, 2]]["atoms"], #["N"] > 0.49 &] &&
  bitEqual[symDefault, modes[[1, 1]]] && bitEqual[symOMP, modes[[1, 1]]],
  "symmetry mode, unfolding and thread count have no effect on the bits: every atom is integrated and written: " <>
    ToString[InputForm[{firstDiff[modes[[1, 1]], modes[[1, 2]]], firstDiff[modes[[1, 1]], modes[[2, 1]]],
      firstDiff[modes[[1, 1]], modes[[2, 2]]], firstDiff[symDefault, modes[[1, 1]]], firstDiff[symOMP, modes[[1, 1]]],
      Lookup[modes[[2, 2]]["atoms"], "N"]}]]];

(* the tolerance call at the constants of the sym call equals it; at the mesh of the adaptive call it equals that, atom 0 *)
tolSmall = aimCIntegrateBasinsTol[specH2p, 6, 8, 5.*^-5, 1.*^-5, 0, 2, $ProcessorCount];
tol2 = aimCIntegrateBasinsTol[specH2p, 10, 16, 5.*^-5, 1.*^-5, 0, 2, $ProcessorCount];
one = aimCIntegrateAtomAdaptive[specH2p, 0, 10, 16, 5.*^-5, 3.*^-3, 400000, 0, 2, $ProcessorCount];
assertTrue[tolSmall["status"] == modes[[1, 1]]["status"] && bitEqual[tolSmall["atoms"], modes[[1, 1]]["atoms"]],
  "the tolerance call at the constants of the sym call equals it bit for bit: " <>
    ToString[InputForm[firstDiff[tolSmall["atoms"], modes[[1, 1]]["atoms"]]]]];
oneAtom0 = Join[<|"atomIndex" -> 0, "nuclearCharge" -> 1., "center" -> {0., 0., 0.}|>, KeyDrop[one, {"atomIndex", "report"}]];
assertTrue[AssociationQ[tol2] && bitEqual[tol2["atoms"][[1]], oneAtom0] &&
  tol2["errors"][[1]]["nPoints"] == one["report"]["nPoints"] && sameDouble[tol2["errors"][[1]]["radialErrorN"], one["report"]["radialErrorN"]] &&
  sameDouble[tol2["errors"][[1]]["radialErrorL"], one["report"]["radialErrorL"]] &&
  tol2["errors"][[1]]["nUnconvergedPanels"] == one["report"]["nUnconvergedPanels"] && Length[tol2["errors"]] == 2 &&
  AllTrue[tol2["errors"], #["radialErrorN"] >= 0. && #["radialErrorL"] >= 0. && IntegerQ[#["nPoints"]] && #["nPoints"] > 0 &] &&
  Abs[Total[Lookup[tol2["atoms"], "N"]] - 1.] < 1.*^-3,
  "tolerance call equals the adaptive call atom by atom, report included, and the population closes: " <>
    ToString[InputForm[{firstDiff[tol2["atoms"][[1]], oneAtom0], tol2["errors"], one["report"], Lookup[tol2["atoms"], "N"]}]]];
assertTrue[failCode[aimCIntegrateBasinsTol[specH2p, 10, 16, 0.0, 1.*^-5, 0]] === -1 &&
  failCode[aimCIntegrateBasinsTol[specH2p, 10, 16, 5.*^-5, -1.*^-5, 0]] === -1 && failCode[aimCIntegrateBasinsSym[specH2p, 1, 16, 20, 0]] === -1 &&
  failCode[aimCIntegrateBasinsSym[specH2p, 10, 3, 20, 0]] === -1 && failCode[aimCIntegrateBasinsSym[specH2p, 10, 16, 3, 0]] === -1,
  "C refuses a mesh or a tolerance out of range (-1)"];
assertTrue[FailureQ[aimCIntegrateBasinsSym[specH2p, 10, 16, 20, 0, 1, 1, 9, $ProcessorCount]] && FailureQ[aimCIntegrateBasinsSym[specH2p, 2^31, 16, 20, 0]] &&
  FailureQ[aimCIntegrateBasinsTol[specH2p, 10, 16, "x", 1.*^-5, 0]] && FailureQ[aimCIntegrateBasinsTol[specH2p, 10, 16, 5.*^-5, 1.*^-5, 0, 2, 2^31]],
  "a backend that C does not know, and integers beyond int32, are refused before C"];
assertTrue[AllTrue[{2, -1, 3}, FailureQ[aimCIntegrateBasinsSym[specH2p, 6, 8, 8, 0, #]] &] &&
  AllTrue[{0, 1}, AssociationQ[aimCIntegrateBasinsSym[specH2p, 4, 8, 8, 0, #]] &],
  "symMode is 0 or 1, as enum aim_sym_mode says; the bridge refuses other values before C"];

(* handles in the calls that took a spec: a handle made from a spec, and one read back from a Wide-WFN, whose nuclei the
   bridge reads from a temporary Wide-WFN *)
hBasin = aimCCreateWfn[specH2p];
Do[
  assertTrue[bitEqual[p[[2]], p[[3]]], "basins of a handle equal the basins of its spec bit for bit: " <> p[[1]] <> " " <>
    ToString[InputForm[firstDiff[p[[2]], p[[3]]]]]],
  {p, {{"flat", aimCIntegrateBasins[hBasin, 6, 8, 8, 0, 2, $ProcessorCount], aimCIntegrateBasins[specH2p, 6, 8, 8, 0, 2, $ProcessorCount]},
    {"zero ODE", aimCIntegrateBasinsZeroODE[hBasin, 6, 8, 8, 0, 2, $ProcessorCount], aimCIntegrateBasinsZeroODE[specH2p, 6, 8, 8, 0, 2, $ProcessorCount]},
    {"sym", aimCIntegrateBasinsSym[hBasin, 6, 8, 8, 0], modes[[1, 1]]},
    {"tol", aimCIntegrateBasinsTol[hBasin, 6, 8, 5.*^-5, 1.*^-5, 0, 2, $ProcessorCount], tolSmall}}}
];
aimCDestroyWfn[hBasin];
fileOff = newTempFile[];
aimCWriteWideWfn[specOff, fileOff];
flatOff = aimCIntegrateBasins[specOff, 6, 8, 8, 0, 2, $ProcessorCount];
flatLoaded = aimCWithWfn[fileOff, Function[{hh}, aimCIntegrateBasins[hh, 6, 8, 8, 0, 2, $ProcessorCount]]];
assertTrue[AssociationQ[flatLoaded] && Lookup[flatLoaded["atoms"], "center"] === Lookup[flatOff["atoms"], "center"] &&
  Lookup[flatLoaded["atoms"], "nuclearCharge"] == {1., 1.} && Max[Abs[Lookup[flatLoaded["atoms"], "N"] - Lookup[flatOff["atoms"], "N"]]] < 1.*^-3,
  "basins of a loaded handle: its nuclei are read back from the file"];

(* the other calls that took a spec take a handle *)
hAll = aimCCreateWfn[specH2p];
attH2p = {{0., 0., 0.}, {0., 0., rDist}};
Do[
  assertTrue[bitEqual[p[[2]], p[[3]]], "a handle gives the bits of its spec: " <> p[[1]] <> " " <>
    ToString[InputForm[firstDiff[p[[2]], p[[3]]]]]],
  {p, {{"density batch", aimCEvalDensityBatch[hAll, ptsRT, 2, 1, 2, $ProcessorCount], aimCEvalDensityBatch[specH2p, ptsRT, 2, 1, 2, $ProcessorCount]},
    {"critical point", aimCCertifyCriticalPoint[hAll, {0.0, 0.0, 1.05}], aimCCertifyCriticalPoint[specH2p, {0.0, 0.0, 1.05}]},
    {"Maxwell fields", aimCEvalMaxwellFieldsBatch[hAll, ptsRT, 0, 2, $ProcessorCount], aimCEvalMaxwellFieldsBatch[specH2p, ptsRT, 0, 2, $ProcessorCount]},
    {"1e integrals", aimCMDInt1e[hAll], aimCMDInt1e[specH2p]},
    {"critical-point search", aimCSearchCriticalPoints[hAll], aimCSearchCriticalPoints[specH2p]},
    {"adaptive atom", aimCIntegrateAtomAdaptive[hAll, 0, 6, 8, 1.*^-3, 3.*^-3, 400000, 0, 2, $ProcessorCount],
      aimCIntegrateAtomAdaptive[specH2p, 0, 6, 8, 1.*^-3, 3.*^-3, 400000, 0, 2, $ProcessorCount]},
    {"ray", aimCRayBasinIntegrals[hAll, 0, {0., 0., 1.}, 1.*^-4, 3.*^-3, 0], aimCRayBasinIntegrals[specH2p, 0, {0., 0., 1.}, 1.*^-4, 3.*^-3, 0]},
    {"attractor basin, rays", aimCIntegrateAttractorBasinRay[hAll, attH2p, 1, 6, 8, 1.*^-2, 2000, 2, $ProcessorCount],
      aimCIntegrateAttractorBasinRay[specH2p, attH2p, 1, 6, 8, 1.*^-2, 2000, 2, $ProcessorCount]}}}
];
assertTrue[FailureQ[aimCIntegrateAttractorBasin[hAll, {{0., 0., I}}, 0]] && FailureQ[aimCIntegrateAttractorBasinRay[hAll, {{0., 0.}}, 0]] &&
  AssociationQ[aimCIntegrateDensityBasinsFlowSym[hAll, "C1", 4, 2, $ProcessorCount]],
  "a handle in the attractor-basin and flow-symmetry calls; an attractor list of the wrong shape or type is refused"];
aimCDestroyWfn[hAll];
aimCDestroyWfn[hSpec];

(* every call that makes a context refuses a backend that C does not know, with a Failure and no call of C: the older
   calls, the multipole approximate density calls and the new ones (C would take a NULL context and run serially); points that are wrong are
   refused first *)
badBackend = {
  aimCEvalDensityBatch[specH2p, ptsRT, 0, 0, 9, $ProcessorCount],
  aimCEvalMaxwellFieldsBatch[specH2p, ptsRT, 0, 9, $ProcessorCount],
  aimCSearchCriticalPoints[specH2p, 0., 0., 0, 256, 9, $ProcessorCount],
  aimCIntegrateAtomAdaptive[specH2p, 0, 6, 8, 1.*^-3, 3.*^-3, 400000, 0, 9, $ProcessorCount],
  aimCIntegrateAttractorBasin[specH2p, attH2p, 1, 6, 8, 1.*^-2, 2000, 9, $ProcessorCount],
  aimCIntegrateAttractorBasinRay[specH2p, attH2p, 1, 6, 8, 1.*^-2, 2000, 9, $ProcessorCount],
  aimCIntegrateDensityBasins[specH2p, 6, 8, 1.*^-2, 2000, 4, 9, $ProcessorCount],
  aimCIntegrateDensityBasinsFlowSym[specH2p, "C1", 4, 9, $ProcessorCount],
  aimCIntegrateBasins[specH2p, 6, 8, 8, 0, 9, $ProcessorCount],
  aimCIntegrateBasinsZeroODE[specH2p, 6, 8, 8, 0, 9, $ProcessorCount],
  aimCIASGaussMaxwellZeroODE[specH2p, 0, 1, 4.8, 8, 2, 9, $ProcessorCount],
  aimCMultipoleApproxDensityEval[specH2p, 0, {{0., 0., 0.5}}, 2, <||>, 9, $ProcessorCount],
  aimCSearchCriticalPointsMultipoleApproxDensity[specH2p, 0, 0., 0., 0, 64, 9, $ProcessorCount]};
assertTrue[Length[badBackend] == 13 && AllTrue[badBackend, FailureQ[#] && #[[1]] === "CContextCreationFailed" &],
  "a backend that C refuses gives a Failure from every call that makes a context: " <>
    ToString[InputForm[Map[If[FailureQ[#], #[[1]], Head[#]] &, badBackend]]]];
assertTrue[FailureQ[aimCEvalDensityBatch[specH2p, {{0.0, 0.0}}, 0, 0, 9, $ProcessorCount]] &&
  aimCEvalDensityBatch[specH2p, {{0.0, 0.0}}, 0, 0, 9, $ProcessorCount][[1]] === "InvalidPoints" &&
  aimCEvalMaxwellFieldsBatch[specH2p, {{0.0, 0.0}}, 0, 9, $ProcessorCount][[1]] === "InvalidPoints",
  "wrong points are refused before a context is made"];

assertTrue[AIMC`Private`$handles === <||>, "every handle of this script is released: " <> ToString[Keys[AIMC`Private`$handles]]];
cleanupTempFiles[];

If[failed =!= {},
  WriteString["stderr", "FAILED: ", ToString[Length[failed]], " of ", ToString[nChecks], " checks\n"];
  Exit[1]];
WriteString["stdout", "PASS: wavefunction handles, files, pair density, bond paths and the sym and tol basin calls agree with libaim and AIM.wl through the FFI (", ToString[nChecks], " checks)\n"];
Exit[0];
