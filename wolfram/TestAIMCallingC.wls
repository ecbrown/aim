#!/usr/bin/env wolframscript
(* Copyright (C) 2026 Eric Brown *)
(* TestAIMCallingC.wls — Stack 3 Cross-Stack Parity Suite (WL15 Native == WL15 Calling C17) *)

args = If[Length[$ScriptCommandLine] >= 2, Rest[$ScriptCommandLine], Replace[$CommandLine, {___, "-script", _, rest___} :> {rest}]];
srcDir  = args[[1]];
libPath = args[[2]];

Get[FileNameJoin[{srcDir, "wolfram", "AIM.wl"}]];
Get[FileNameJoin[{srcDir, "wolfram", "AIMC.wl"}]];

assertTrue[cond_, msg_String] := If[!TrueQ[cond],
  WriteString["stderr", "FAIL: " <> msg <> "\n"];
  Exit[1]
];

wfnNumbers[s_String] := (ToExpression[StringReplace[#, RegularExpression["[EeDd]"] :> "*^"]] &) /@
  StringCases[s, RegularExpression["[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[EeDd][+-]?[0-9]+)?"]];

wfnSectionValues[lines_List, label_String, n_Integer] := Take[Flatten[
  wfnNumbers[StringDrop[#, StringLength[label]]] & /@ Select[lines, StringStartsQ[#, label] &]], n];

wfnMOData[lines_List, nMO_Integer, nPrim_Integer] := Module[{occ = {}, coeffs = {}, i = 1, head, row},
  While[i <= Length[lines] && Length[occ] < nMO,
    If[StringStartsQ[StringTrim[lines[[i]]], "MO "],
      head = wfnNumbers[lines[[i]]];
      AppendTo[occ, head[[2]]];
      i++;
      row = {};
      While[i <= Length[lines] && !StringStartsQ[StringTrim[lines[[i]]], "MO "] &&
          !StringStartsQ[StringTrim[lines[[i]]], "END DATA"],
        row = Join[row, wfnNumbers[lines[[i]]]];
        i++
      ];
      AppendTo[coeffs, Take[row, nPrim]],
      i++
    ]
  ];
  {occ, coeffs}
];

loadInfo = aimCLoadLibrary[libPath];
assertTrue[AssociationQ[loadInfo] && loadInfo["status"] === "loaded", "ForeignFunctionLoad libaim"];
assertTrue[aimVersion[] === aimCVersion[], "Version parity WL vs C17"];

(* Explicit WFX state selection: two orthogonal one-electron states share the same basis and geometry. *)
cReal[x_?NumericQ] := StringReplace[ToString[InputForm[N[x]]], "*^" -> "e"];
wfxRows[rows_List] := StringJoin@Table[
  "<MO Number>\n " <> ToString[i] <> "\n</MO Number>\n " <>
    StringRiffle[cReal /@ rows[[i]], " "] <> "\n",
  {i, 1, Length[rows]}];
wfxRDMBlock[state_Integer, kind_String, values_List] :=
  "<RDM Block>\n " <> ToString[state] <> " " <> kind <> "\n " <>
    StringRiffle[cReal /@ values, " "] <> "\n</RDM Block>\n";
stateNormS = 1.0/Sqrt[(N[Pi]/2.0)^(3.0/2.0)];
stateNormPz = 2.0*stateNormS;
stateMOs = {{stateNormS, 0.0}, {0.0, stateNormPz}};
wfxTempDir = Environment["TMPDIR"];
If[!StringQ[wfxTempDir] || !DirectoryQ[wfxTempDir], wfxTempDir = $TemporaryDirectory];
wfxStatePath = FileNameJoin[{wfxTempDir, "aim-wfx-state-" <> CreateUUID[] <> ".wfx"}];
wfxStateText = StringJoin[
  "<Title>\nExplicit state selector smoke input\n</Title>\n",
  "<Keywords>\nGTO\n</Keywords>\n",
  "<Number of Nuclei>\n1\n</Number of Nuclei>\n",
  "<Number of Primitives>\n2\n</Number of Primitives>\n",
  "<Number of Occupied Molecular Orbitals>\n2\n</Number of Occupied Molecular Orbitals>\n",
  "<Number of Electrons>\n1\n</Number of Electrons>\n",
  "<Nuclear Charges>\n1.0\n</Nuclear Charges>\n",
  "<Nuclear Cartesian Coordinates>\n0.0 0.0 0.0\n</Nuclear Cartesian Coordinates>\n",
  "<Primitive Centers>\n1 1\n</Primitive Centers>\n",
  "<Primitive Types>\n1 4\n</Primitive Types>\n",
  "<Primitive Exponents>\n1.0 1.0\n</Primitive Exponents>\n",
  "<Molecular Orbital Occupation Numbers>\n1.0 0.0\n</Molecular Orbital Occupation Numbers>\n",
  "<Molecular Orbital Primitive Coefficients>\n", wfxRows[stateMOs],
  "</Molecular Orbital Primitive Coefficients>\n",
  "<AIM Extended WFX Version>\nAIM-WFX-3.0 state smoke\n</AIM Extended WFX Version>\n",
  "<Extended MO Count>\n2\n</Extended MO Count>\n",
  "<Extended MO Primitive Coefficients>\n", wfxRows[stateMOs],
  "</Extended MO Primitive Coefficients>\n",
  "<State Specific 1-RDMs>\n",
  wfxRDMBlock[1, "CI_UNRELAXED", {1.0, 0.0, 0.0, 0.0}],
  wfxRDMBlock[2, "CI_UNRELAXED", {0.0, 0.0, 0.0, 1.0}],
  wfxRDMBlock[1, "ZVEC_RELAXED", {0.0, 0.0, 0.0, 1.0}],
  wfxRDMBlock[2, "ZVEC_RELAXED", {1.0, 0.0, 0.0, 0.0}],
  "</State Specific 1-RDMs>\n",
  "<End of WFX File>\n"
];
wfxStateStream = OpenWrite[wfxStatePath, CharacterEncoding -> "UTF-8"];
WriteString[wfxStateStream, wfxStateText];
Close[wfxStateStream];
statePts = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.6}, {0.3, -0.2, 0.7}};
stateNativeSpec[state_Integer] := <|
  "atomicZ" -> {1.0}, "atomXYZ" -> {{0.0, 0.0, 0.0}},
  "shells" -> {
    <|"atom" -> 1, "l" -> 0, "exponents" -> {1.0}, "coeffs" -> {1.0}|>,
    <|"atom" -> 1, "l" -> 1, "exponents" -> {1.0}, "coeffs" -> {1.0}|>
  },
  "cart" -> 1, "coeffsAreNorm" -> 0, "noOcc" -> {1.0, 0.0},
  "noC" -> If[state == 1,
    {{stateNormS, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, stateNormPz}},
    {{0.0, 0.0, 0.0, stateNormPz}, {stateNormS, 0.0, 0.0, 0.0}}
  ]
|>;
state1Result = aimCEvalWFXDensityBatch[wfxStatePath, 1, "CI_UNRELAXED", statePts, 0, 0, 0, $ProcessorCount];
state2Result = aimCEvalWFXDensityBatch[wfxStatePath, 2, 1, statePts, 0, 0, 0, $ProcessorCount];
state1RelaxedResult = aimCEvalWFXDensityBatch[wfxStatePath, 1, "ZVEC_RELAXED", statePts, 0, 0, 0, $ProcessorCount];
nativeState1 = aimEvalDensityBatch[aimCreateGTOWfn[stateNativeSpec[1]], statePts, 0, 0];
nativeState2 = aimEvalDensityBatch[aimCreateGTOWfn[stateNativeSpec[2]], statePts, 0, 0];
missingWFXState = aimCEvalWFXDensityBatch[wfxStatePath, 3, "CI_UNRELAXED", statePts, 0, 0, 0, $ProcessorCount];
badWFXPath = aimCEvalWFXDensityBatch[wfxStatePath <> FromCharacterCode[0], 1, 1, statePts, 0, 0, 0, $ProcessorCount];
badWFXOrdinal = aimCEvalWFXDensityBatch[wfxStatePath, 2147483648, 1, statePts, 0, 0, 0, $ProcessorCount];
DeleteFile[wfxStatePath];
assertTrue[AssociationQ[state1Result] && AssociationQ[state2Result] && AssociationQ[state1RelaxedResult],
  "Explicit WFX state load and evaluate"];
assertTrue[state1Result["status"] === 0 && state1Result["wfxStateOrdinal"] === 1 &&
    state1Result["densityKindCode"] === 1 && state1Result["densityKind"] === "CI_UNRELAXED" &&
    state2Result["status"] === 0 && state2Result["wfxStateOrdinal"] === 2 &&
    state2Result["densityKindCode"] === 1 && state1RelaxedResult["wfxStateOrdinal"] === 1 &&
    state1RelaxedResult["densityKindCode"] === 2 && state1RelaxedResult["densityKind"] === "ZVEC_RELAXED",
  "CInt state identity and density-kind values are preserved"];
assertTrue[Max[Abs[Lookup[state1Result["density"], "rho"] - Lookup[nativeState1, "rho"]]] < 1.*^-13 &&
    Max[Abs[Lookup[state2Result["density"], "rho"] - Lookup[nativeState2, "rho"]]] < 1.*^-13 &&
    Max[Abs[Lookup[state1RelaxedResult["density"], "rho"] - Lookup[nativeState2, "rho"]]] < 1.*^-13,
  "Explicit selected-state density matches independent native GTO constructions"];
assertTrue[Abs[state1Result["density"][[1]]["rho"] - state2Result["density"][[1]]["rho"]] > 1.*^-3 &&
    Abs[state1Result["density"][[1]]["rho"] - state1RelaxedResult["density"][[1]]["rho"]] > 1.*^-3,
  "Explicit WFX roots and density kinds produce their distinct numeric densities"];
assertTrue[FailureQ[missingWFXState] && IntegerQ[missingWFXState[[2]]["Code"]] && missingWFXState[[2]]["Code"] < 0,
  "Unavailable WFX state returns a signed C status"];
assertTrue[FailureQ[badWFXPath] && FailureQ[badWFXOrdinal],
  "WFX selector rejects embedded NUL paths and ordinals outside CInt32 before FFI"];

(* Selected four-component J^0: independently contract a nonzero-imaginary spinor 1-RDM, then represent its
   positive real primitive density matrix as native Wolfram natural orbitals over the same large/small GTO basis. *)
wfx4cD = {{1.0, 0.2 + 0.31 I}, {0.2 - 0.31 I, 1.0}};
wfx4cLargeAlpha0 = {{0.72 + 0.11 I, 0.24 - 0.07 I}, {0.18 - 0.21 I, 0.61 + 0.09 I}};
wfx4cLargeBeta0 = {{0.08 - 0.13 I, 0.17 + 0.04 I}, {0.21 + 0.06 I, 0.09 - 0.10 I}};
wfx4cSmallAlpha0 = {{0.19 + 0.07 I}, {0.13 - 0.16 I}};
wfx4cSmallBeta0 = {{0.05 - 0.02 I}, {0.11 + 0.03 I}};
wfx4cPL0 = Re[ConjugateTranspose[wfx4cLargeAlpha0] . wfx4cD . wfx4cLargeAlpha0 +
    ConjugateTranspose[wfx4cLargeBeta0] . wfx4cD . wfx4cLargeBeta0];
wfx4cPS0 = Re[ConjugateTranspose[wfx4cSmallAlpha0] . wfx4cD . wfx4cSmallAlpha0 +
    ConjugateTranspose[wfx4cSmallBeta0] . wfx4cD . wfx4cSmallBeta0];
wfx4cP0 = ArrayFlatten[{{wfx4cPL0, ConstantArray[0.0, {2, 1}]},
    {ConstantArray[0.0, {1, 2}], wfx4cPS0}}];
wfx4cScale = Sqrt[2.0/Tr[wfx4cP0]];
wfx4cLargeAlpha = wfx4cScale wfx4cLargeAlpha0;
wfx4cLargeBeta = wfx4cScale wfx4cLargeBeta0;
wfx4cSmallAlpha = wfx4cScale wfx4cSmallAlpha0;
wfx4cSmallBeta = wfx4cScale wfx4cSmallBeta0;
wfx4cPL = Re[ConjugateTranspose[wfx4cLargeAlpha] . wfx4cD . wfx4cLargeAlpha +
    ConjugateTranspose[wfx4cLargeBeta] . wfx4cD . wfx4cLargeBeta];
wfx4cPS = Re[ConjugateTranspose[wfx4cSmallAlpha] . wfx4cD . wfx4cSmallAlpha +
    ConjugateTranspose[wfx4cSmallBeta] . wfx4cD . wfx4cSmallBeta];
wfx4cP = ArrayFlatten[{{wfx4cPL, ConstantArray[0.0, {2, 1}]},
    {ConstantArray[0.0, {1, 2}], wfx4cPS}}];
wfx4cP = N[(wfx4cP + Transpose[wfx4cP])/2.0];
{wfx4cNoOcc, wfx4cNoVecs} = Eigensystem[wfx4cP];
wfx4cPts = {{0.13, 0.02, -0.07}, {0.4, -0.3, 0.2}, {0.0, 0.0, 0.0}};
wfx4cQuaternionRow[alpha_, beta_, spinor_Integer] := Flatten[Table[
  {Re[alpha[[spinor, p]]], Im[alpha[[spinor, p]]], Re[beta[[spinor, p]]], Im[beta[[spinor, p]]]},
  {p, Length[alpha[[spinor]]]}]];
wfx4cCoeffTag[tag_String, values_List] :=
  "<" <> tag <> ">\n" <> StringRiffle[cReal /@ values, " "] <> "\n</" <> tag <> ">\n";
wfx4cSpinorBlock[spinor_Integer] := StringJoin[
  "<Spinor Number>\n" <> ToString[spinor] <> "\n</Spinor Number>\n",
  wfx4cCoeffTag["Large Spinor AlphaRe AlphaIm BetaRe BetaIm",
    wfx4cQuaternionRow[wfx4cLargeAlpha, wfx4cLargeBeta, spinor]],
  wfx4cCoeffTag["Small Spinor AlphaRe AlphaIm BetaRe BetaIm",
    wfx4cQuaternionRow[wfx4cSmallAlpha, wfx4cSmallBeta, spinor]]
];
wfx4cText = StringJoin[
  "<Number of Nuclei>\n1\n</Number of Nuclei>\n",
  "<Number of Primitives>\n2\n</Number of Primitives>\n",
  "<Number of Electrons>\n2\n</Number of Electrons>\n",
  "<Nuclear Charges>\n2.0\n</Nuclear Charges>\n",
  "<Nuclear Cartesian Coordinates>\n0 0 0\n</Nuclear Cartesian Coordinates>\n",
  "<Primitive Centers>\n1 1\n</Primitive Centers>\n",
  "<Primitive Types>\n1 1\n</Primitive Types>\n",
  "<Primitive Exponents>\n1.1 0.55\n</Primitive Exponents>\n",
  "<Relativistic 4c and X2C Spinor Blocks>\n",
  "<Relativistic Hamiltonian>\n4C-DC 137.0\n</Relativistic Hamiltonian>\n",
  "<Small Component Primitive Count>\n1\n</Small Component Primitive Count>\n",
  "</Relativistic 4c and X2C Spinor Blocks>\n",
  "<Small Component Primitive Centers>\n1\n</Small Component Primitive Centers>\n",
  "<Small Component Primitive Types>\n1\n</Small Component Primitive Types>\n",
  "<Small Component Primitive Exponents>\n1.6\n</Small Component Primitive Exponents>\n",
  "<Kramers Spinor Count>\n2\n</Kramers Spinor Count>\n",
  "<Quaternion Kramers Spinor Basis>\n", wfx4cSpinorBlock[1], wfx4cSpinorBlock[2],
  "</Quaternion Kramers Spinor Basis>\n",
  "<Kramers State Specific Spinor 1-RDMs>\n",
  "<KRDM Block>\n2 NONZERO_IMAGINARY_CI 2\n",
  wfx4cCoeffTag["Real Part", Re[Flatten[wfx4cD]]],
  wfx4cCoeffTag["Imag Part", Im[Flatten[wfx4cD]]],
  "</KRDM Block>\n</Kramers State Specific Spinor 1-RDMs>\n",
  "<COSCI TRDM Density Provenance>\n",
  "density_kind NONZERO_IMAGINARY_CI\nwfx_state 2\nstate_root 7\nstate_symmetry 3\n",
  "</COSCI TRDM Density Provenance>\n"
];
wfx4cTempDir = Environment["TMPDIR"];
If[!StringQ[wfx4cTempDir] || !DirectoryQ[wfx4cTempDir], wfx4cTempDir = $TemporaryDirectory];
wfx4cPath = FileNameJoin[{wfx4cTempDir, "aim-wfx4c-state-" <> CreateUUID[] <> ".wfx"}];
wfx4cStream = Quiet@Check[OpenWrite[wfx4cPath, CharacterEncoding -> "UTF-8"], $Failed];
If[wfx4cStream === $Failed && wfx4cTempDir =!= $TemporaryDirectory,
  wfx4cTempDir = $TemporaryDirectory;
  wfx4cPath = FileNameJoin[{wfx4cTempDir, "aim-wfx4c-state-" <> CreateUUID[] <> ".wfx"}];
  wfx4cStream = Quiet@Check[OpenWrite[wfx4cPath, CharacterEncoding -> "UTF-8"], $Failed]
];
assertTrue[wfx4cStream =!= $Failed, "open temporary 4C WFX smoke fixture outside the library directory"];
If[wfx4cStream =!= $Failed, WriteString[wfx4cStream, wfx4cText]; Close[wfx4cStream]];
wfx4cSelected = aimCEvalWFX4CDensityBatch[wfx4cPath, 2, "NONZERO_IMAGINARY_CI", wfx4cPts, 2];
wfx4cWrongOrdinal = aimCEvalWFX4CDensityBatch[wfx4cPath, 1, "NONZERO_IMAGINARY_CI", wfx4cPts, 2];
wfx4cWrongKind = aimCEvalWFX4CDensityBatch[wfx4cPath, 2, "WRONG_KIND", wfx4cPts, 2];
wfx4cBadPath = aimCEvalWFX4CDensityBatch[wfx4cPath <> FromCharacterCode[0], 2,
  "NONZERO_IMAGINARY_CI", wfx4cPts, 2];
wfx4cBadOrdinal = aimCEvalWFX4CDensityBatch[wfx4cPath, 2147483648,
  "NONZERO_IMAGINARY_CI", wfx4cPts, 2];
If[FileExistsQ[wfx4cPath], DeleteFile[wfx4cPath]];
wfx4cNativeSpec = <|
  "atomicZ" -> {2.0}, "atomXYZ" -> {{0.0, 0.0, 0.0}},
  "shells" -> {
    <|"atom" -> 1, "l" -> 0, "exponents" -> {1.1}, "coeffs" -> {1.0}|>,
    <|"atom" -> 1, "l" -> 0, "exponents" -> {0.55}, "coeffs" -> {1.0}|>,
    <|"atom" -> 1, "l" -> 0, "exponents" -> {1.6}, "coeffs" -> {1.0}|>
  },
  "cart" -> 1, "coeffsAreNorm" -> 0, "noOcc" -> N[wfx4cNoOcc], "noC" -> N[wfx4cNoVecs]
|>;
wfx4cNative = aimEvalDensityBatch[aimCreateGTOWfn[wfx4cNativeSpec], wfx4cPts, 2, 0];
assertTrue[ListQ[wfx4cNative], "construct native GTO natural-orbital reference for the complex 4C density"];
assertTrue[AssociationQ[wfx4cSelected] && wfx4cSelected["wfxStateOrdinal"] === 2 &&
    wfx4cSelected["densityKind"] === "NONZERO_IMAGINARY_CI" && wfx4cSelected["sourceRoot"] === 7 &&
    wfx4cSelected["sourceSymmetry"] === 3 && Abs[wfx4cSelected["electronCount"] - 2.0] < 1.*^-14 &&
    Abs[wfx4cSelected["rdmTrace"] - 2.0] < 1.*^-14,
  "selected 4C WFX exposes the exact file-local ordinal and native provenance"];
If[AssociationQ[wfx4cSelected] && ListQ[wfx4cNative],
  wfx4cJetDelta = Max[Abs[Flatten[Join[
    Lookup[wfx4cSelected["density"], "rho"] - Lookup[wfx4cNative, "rho"],
    MapThread[Subtract, {Lookup[wfx4cSelected["density"], "grad"], Lookup[wfx4cNative, "grad"]}],
    MapThread[Subtract, {Lookup[wfx4cSelected["density"], "hess"], Lookup[wfx4cNative, "hess"]}]
  ]]]],
  assertTrue[wfx4cJetDelta < 2.*^-11 && Min[Lookup[wfx4cSelected["density"], "rho"]] > 0,
    "selected complex 4C rho, gradient, and Hessian match independent native GTO natural orbitals"]
];
assertTrue[FailureQ[wfx4cWrongOrdinal] && IntegerQ[wfx4cWrongOrdinal[[2]]["Code"]] &&
    wfx4cWrongOrdinal[[2]]["Code"] < 0 && FailureQ[wfx4cWrongKind] &&
    IntegerQ[wfx4cWrongKind[[2]]["Code"]] && wfx4cWrongKind[[2]]["Code"] < 0,
  "selected 4C density has no wrong-state or wrong-kind fallback"];
assertTrue[FailureQ[wfx4cBadPath] && FailureQ[wfx4cBadOrdinal],
  "4C selector rejects embedded NUL paths and state ordinals outside CInt32 before FFI"];

Do[
  assertTrue[aimShellNComp[l, c] === aimCShellNComp[l, c], "ShellNComp parity"],
  {l, 0, 6}, {c, 0, 1}
];

Do[
  lWL = aimKeithTypeToLXYZ[pt];
  lC  = aimCKeithTypeToLXYZ[pt];
  assertTrue[lWL === lC && aimCLXYZToKeithType[lC] === pt, "Keith 1..84 WL vs C17 parity at pt=" <> ToString[pt]],
  {pt, 1, 84}
];

badSpec = <|"atomicZ" -> {1.0}, "atomXYZ" -> {{0.0, 0.0, 0.0}},
  "shells" -> {<|"atom" -> 1, "l" -> 7, "exponents" -> {0.8}, "coeffs" -> {1.0}|>}, "cart" -> 1, "coeffsAreNorm" -> 1,
  "noOcc" -> {1.0}, "noC" -> {UnitVector[36, 1]}|>;
assertTrue[FailureQ[aimCreateGTOWfn[badSpec]] && FailureQ[aimCEvalDensityBatch[badSpec, {{0.1, 0.2, 0.3}}, 0, 0]],
  "WL15 <-> C17 refuse angular momentum 7"];
badExp = <|badSpec, "shells" -> {<|"atom" -> 1, "l" -> 0, "exponents" -> {-1.0}, "coeffs" -> {1.0}|>}, "noC" -> {{1.0}}|>;
assertTrue[FailureQ[aimCreateGTOWfn[badExp]] && FailureQ[aimCEvalDensityBatch[badExp, {{0.1, 0.2, 0.3}}, 0, 0]],
  "WL15 <-> C17 refuse a negative exponent"];

(* 1. Boys F_0..F_14 cross-stack parity *)
tGrid = {0.0, 1.*^-12, 0.05, 1.75, 12.4, 24.0, 75.0};
bWL = N[aimBoysBatch[14, tGrid]];
bC  = aimCBoysBatch[14, tGrid];
boysDiff = Max[Abs[bWL - bC]];
assertTrue[boysDiff < 1.*^-14, "Boys WL vs C17 diff = " <> ToString[CForm[boysDiff]]];

(* 2. Full s, p, d, f, g, h, i (l = 0..6) cross-stack parity in BOTH Spherical (cart=0) and Cartesian (cart=1) *)
Do[
  nCompTot = Total[Map[Function[{lv}, aimShellNComp[lv, cartMode]], {0, 2, 4, 6, 1, 3, 5}]];
  cCoeffs = Table[0.11 * Cos[0.53 * k], {k, 1, nCompTot}];
  spec = <|
    "atomicZ" -> {2.0, 1.0},
    "atomXYZ" -> {{0.0, 0.0, 0.0}, {0.0, 0.0, 1.5}},
    "shells" -> {
      <|"atom" -> 1, "l" -> 0, "exponents" -> {1.4},  "coeffs" -> {1.0}|>,
      <|"atom" -> 1, "l" -> 2, "exponents" -> {0.9},  "coeffs" -> {1.0}|>,
      <|"atom" -> 1, "l" -> 4, "exponents" -> {0.55}, "coeffs" -> {1.0}|>,
      <|"atom" -> 1, "l" -> 6, "exponents" -> {0.42}, "coeffs" -> {1.0}|>,
      <|"atom" -> 2, "l" -> 1, "exponents" -> {1.1},  "coeffs" -> {1.0}|>,
      <|"atom" -> 2, "l" -> 3, "exponents" -> {0.7},  "coeffs" -> {1.0}|>,
      <|"atom" -> 2, "l" -> 5, "exponents" -> {0.48}, "coeffs" -> {1.0}|>
    },
    "cart" -> cartMode,
    "coeffsAreNorm" -> 1,
    "noOcc" -> {1.0},
    "noC" -> {cCoeffs}
  |>;
  wfnWL = aimCreateGTOWfn[spec];
  pts = {{0.23, -0.31, 0.64}, {-0.41, 0.19, 1.12}};

  dWL = aimEvalDensityBatch[wfnWL, pts, 2, 1];
  dC  = aimCEvalDensityBatch[spec, pts, 2, 1, 2, $ProcessorCount];
  Do[
    assertTrue[Max[Abs[N[dWL[[i, k]]] - dC[[i, k]]]] < 1.*^-12,
      "Density jet mismatch cart=" <> ToString[cartMode] <> " key=" <> k],
    {i, 1, 2}, {k, {"rho", "grad", "hess", "lap", "G", "K", "L"}}
  ];

  mWL = aimEvalMaxwellFieldsBatch[wfnWL, pts, 0];
  mC  = aimCEvalMaxwellFieldsBatch[spec, pts, 0, 2, $ProcessorCount];
  Do[
    assertTrue[Max[Abs[N[mWL[[i, k]]] - mC[[i, k]]]] < 1.*^-11,
      "Maxwell field mismatch cart=" <> ToString[cartMode] <> " key=" <> k],
    {i, 1, 2}, {k, {"phiTot", "ETot", "phiE", "EE", "uIQA"}}
  ],
  {cartMode, {0, 1}}
];

(* 3. H2+ critical point, 4D Sylvester, & full 3D IQA basin cross-stack parity + OpenMP == OSThreads *)
al = 0.65; rDist = 2.0;
s12 = Exp[-0.5 * al * rDist^2];
cMO = 1.0 / Sqrt[2.0 * (1.0 + s12)];
specH2p = <|
  "atomicZ" -> {1.0, 1.0},
  "atomXYZ" -> {{0.0, 0.0, 0.0}, {0.0, 0.0, rDist}},
  "shells" -> {
    <|"atom" -> 1, "l" -> 0, "exponents" -> {al}, "coeffs" -> {1.0}|>,
    <|"atom" -> 2, "l" -> 0, "exponents" -> {al}, "coeffs" -> {1.0}|>
  },
  "cart" -> 0,
  "coeffsAreNorm" -> 1,
  "noOcc" -> {1.0},
  "noC" -> {{cMO, cMO}}
|>;
wfnH2p = aimCreateGTOWfn[specH2p];

cpWL = aimCertifyCriticalPoint[wfnH2p, {0.0, 0.0, 1.05}, 1.*^-4];
cpC  = aimCCertifyCriticalPoint[specH2p, {0.0, 0.0, 1.05}, 1.*^-4];
assertTrue[cpWL["localTestPassed"] == 1 && cpC["localTestPassed"] == 1, "Cross-stack BCP local test"];
cpFarWL = aimCertifyCriticalPoint[wfnH2p, {0.0, 6.0, 6.0}, 1.*^-4];
cpFarC  = aimCCertifyCriticalPoint[specH2p, {0.0, 6.0, 6.0}, 1.*^-4];
assertTrue[{cpFarWL["status"], cpFarWL["localTestPassed"]} === {-6, 0} && {cpFarC["status"], cpFarC["localTestPassed"]} === {-6, 0} &&
  cpFarWL["krawczykRadius"] == -1.0 && cpFarC["krawczykRadius"] == -1.0, "Cross-stack non-convergence status"];
assertTrue[Max[Abs[N[cpWL["xyz"]] - cpC["xyz"]]] < 1.*^-13, "Cross-stack BCP xyz parity"];
assertTrue[Abs[N[cpWL["rho"]] - cpC["rho"]] < 1.*^-14, "Cross-stack BCP rho parity"];

(* Critical-point search through the FFI. There is no native Wolfram mirror of the search, so each point is checked
   with the native certification, and H2+ has exactly two maxima and the bond point between them. *)
cpsC = aimCSearchCriticalPoints[specH2p];
assertTrue[cpsC["status"] == 0 && cpsC["counts"] == {2, 1, 0, 0} && cpsC["poincareHopf"] == 1,
  "C17 H2+ critical-point search via WL15 FFI: " <> ToString[InputForm[{cpsC["status"], cpsC["counts"]}]]];
assertTrue[
  And @@ Map[
    Function[{cp}, With[{n = aimCertifyCriticalPoint[wfnH2p, cp["xyz"], 1.*^-4]},
      n["signature"] == cp["signature"] && Max[Abs[N[n["xyz"]] - cp["xyz"]]] < 1.*^-8]],
    cpsC["criticalPoints"]],
  "WL15 native certification of the searched points"];

(* Inertia of small symmetric matrices: native mirror against C17 *)
inertiaCases = {
  {DiagonalMatrix[{-1.*^9, -1.*^9, -1.*^9, -1.*^-2}], None},
  {1.*^-20 {{2.0, 1.0, 0.3, -0.2}, {1.0, -1.5, 0.4, 0.1}, {0.3, 0.4, 0.7, 0.5}, {-0.2, 0.1, 0.5, -0.9}}, None},
  {{{1.0, 1.0}, {1.0, 1.0}}, None},
  {DiagonalMatrix[{-0.25, -0.25, 0.18, 2.8*^-17}], 1.*^-15 IdentityMatrix[4]},
  {DiagonalMatrix[{-0.25, -0.25, 0.18, 0.}], None}};
assertTrue[
  And @@ Map[aimSymmetricInertia[#[[1]], #[[2]]] === aimCSymmetricInertia[#[[1]], #[[2]]] &, inertiaCases],
  "WL15 <-> C17 symmetric inertia parity"];
assertTrue[aimCSymmetricInertia[inertiaCases[[1, 1]]]["nNeg"] == 4, "C17 equilibrated inertia of a graded diagonal"];

(* Machine extremes: subnormal averaging, error bounds and finite near-overflow inputs. *)
tiny = Quiet[N[1/2^1074], General::munfl];
subnormalShape = tiny {{1.0, 2.0}, {2.0, 5.0}};
subnormalZeroErr = ConstantArray[0.0, {2, 2}];
subnormalErr = ConstantArray[2.0 tiny, {2, 2}];
assertTrue[
  And @@ Map[aimSymmetricInertia[#[[1]], #[[2]]] === aimCSymmetricInertia[#[[1]], #[[2]]] &,
    {{subnormalShape, None}, {subnormalShape, subnormalZeroErr}, {subnormalShape, subnormalErr}}],
  "WL15 <-> C17 subnormal inertia and error-bound parity"];
assertTrue[aimSymmetricInertia[subnormalShape, None]["nPos"] == 2 &&
  aimSymmetricInertia[subnormalShape, subnormalZeroErr]["nPos"] == 2 &&
  aimSymmetricInertia[subnormalShape, subnormalErr]["nUndetermined"] == 1,
  "Subnormal positive definite matrix and bounded uncertainty"];
large = $MaxMachineNumber;
largeShape = DiagonalMatrix[{large, large}];
largeErr = DiagonalMatrix[{large, large}];
largeAsymmetric = {{0.0, large}, {0.9 large, 0.0}};
assertTrue[
  And @@ Map[aimSymmetricInertia[#[[1]], #[[2]]] === aimCSymmetricInertia[#[[1]], #[[2]]] &,
    {{largeShape, None}, {largeShape, largeErr}, {largeAsymmetric, None}}],
  "WL15 <-> C17 near-maximum inertia and error-bound parity"];
assertTrue[aimSymmetricInertia[largeShape, None]["nPos"] == 2 &&
  aimSymmetricInertia[largeShape, largeErr]["nUndetermined"] == 2 &&
  aimSymmetricInertia[largeAsymmetric, None]["nNeg"] == 1,
  "Near-maximum finite matrix and error bounds"];
smallSpacetime = DiagonalMatrix[tiny {1.0, 2.0, 3.0, 4.0}];
largeSpacetime = DiagonalMatrix[{large, -large, large, -large}];
smallSpacetimeWL = aimSpacetimeSylvester4D[smallSpacetime];
smallSpacetimeC = aimCSpacetimeSylvester4D[smallSpacetime];
largeSpacetimeWL = aimSpacetimeSylvester4D[largeSpacetime];
largeSpacetimeC = aimCSpacetimeSylvester4D[largeSpacetime];
assertTrue[{smallSpacetimeWL["rank"], smallSpacetimeWL["signature"], smallSpacetimeWL["status"]} ===
    {smallSpacetimeC["rank"], smallSpacetimeC["signature"], smallSpacetimeC["status"]} &&
  {largeSpacetimeWL["rank"], largeSpacetimeWL["signature"], largeSpacetimeWL["status"]} ===
    {largeSpacetimeC["rank"], largeSpacetimeC["signature"], largeSpacetimeC["status"]} &&
  AllTrue[Join[smallSpacetimeWL["eigenvalues"], largeSpacetimeWL["eigenvalues"]],
    NumericQ[#] && Abs[#] <= large &],
  "4D spacetime inertia parity and finite eigenvalues at machine extremes"];

(* Two s Gaussians 10 bohr apart: the bond point has rho 3.4e-11; native and C17 must agree (review M1) *)
specFar = <|"atomicZ" -> {1.0, 1.0}, "atomXYZ" -> {{0.0, 0.0, 0.0}, {0.0, 0.0, 10.0}},
  "shells" -> {<|"atom" -> 1, "l" -> 0, "exponents" -> {0.5}, "coeffs" -> {1.0}|>,
    <|"atom" -> 2, "l" -> 0, "exponents" -> {0.45}, "coeffs" -> {1.0}|>}, "cart" -> 0, "coeffsAreNorm" -> 1,
  "noOcc" -> {2.0, 2.0}, "noC" -> {{1.0, 0.0}, {0.0, 1.0}}|>;
wfnFar = aimCreateGTOWfn[specFar];
Do[
  weakWL = aimCertifyCriticalPoint[wfnFar, {0.0, 0.0, z0}, 1.*^-4];
  weakC = aimCCertifyCriticalPoint[specFar, {0.0, 0.0, z0}, 1.*^-4];
  assertTrue[{weakWL["status"], weakWL["rank"], weakWL["type"], weakWL["localTestPassed"]} === {0, 3, 2, 1} &&
    {weakC["status"], weakC["rank"], weakC["type"], weakC["localTestPassed"]} === {0, 3, 2, 1} &&
    Max[Abs[N[weakWL["xyz"]] - weakC["xyz"]]] < 1.*^-8, "Cross-stack weak bond point"],
  {z0, {4.879674, 4.929674}}];
assertTrue[aimSymmetricInertia[{{0.0, 1.0}, {-1.0, 0.0}}] === aimCSymmetricInertia[{{0.0, 1.0}, {-1.0, 0.0}}],
  "Antisymmetric input parity"];
assertTrue[aimSymmetricInertia[IdentityMatrix[2], None]["nPos"] == 2 &&
  aimSymmetricInertia[IdentityMatrix[2], None, 1.*^-10]["nPos"] == 2 &&
  aimSpacetimeSylvester4D[IdentityMatrix[4]]["rank"] == 4, "Inertia with explicit optional arguments"];
assertTrue[FailureQ[aimSymmetricInertia[IdentityMatrix[5]]] && FailureQ[aimCSymmetricInertia[IdentityMatrix[5]]],
  "Inertia argument checks"];

(* Rays of one basin: WL native against C17 in direct, re-entrant-free and tail directions, with IQA *)
rayDirs = {{0.0, 0.0, 1.0}, {0.6, 0.0, 0.8}, {0.0, 0.8, -0.6}};
rayDiff = Max[Table[Max[Abs[aimRayBasinIntegrals[wfnH2p, 0, d, 1.*^-4, 3.*^-3, 1][[1 ;; 8]] -
    aimCRayBasinIntegrals[specH2p, 0, d, 1.*^-4, 3.*^-3, 1][[1 ;; 8]]]], {d, rayDirs}]];
assertTrue[rayDiff < 1.*^-12, "WL15 <-> C17 H2+ basin ray parity diff = " <> ToString[CForm[rayDiff]]];

(* The LiH WFN lists Cartesian p_x/p_y/p_z as separate primitive records. Reassemble each
   same-centre, same-exponent triplet as one Cartesian p shell and map its MO coefficients. *)
lihWFNPath = FileNameJoin[{srcDir, "tests", "data", "lih_rhf_def2tzvp.wfn"}];
lihWFNLines = Import[lihWFNPath, "Lines"];
lihHeader = Round[wfnNumbers[lihWFNLines[[2]]]];
{lihNMO, lihNPrim, lihNAtom} = lihHeader;
lihAtomRows = wfnNumbers /@ lihWFNLines[[3 ;; 2 + lihNAtom]];
lihAtomicZ = Last /@ lihAtomRows;
lihAtomXYZ = #[[3 ;; 5]] & /@ lihAtomRows;
lihCenters = Round[wfnSectionValues[lihWFNLines, "CENTRE ASSIGNMENTS", lihNPrim]];
lihTypes = Round[wfnSectionValues[lihWFNLines, "TYPE ASSIGNMENTS", lihNPrim]];
lihExponents = wfnSectionValues[lihWFNLines, "EXPONENTS", lihNPrim];
{lihOcc, lihMO} = wfnMOData[lihWFNLines, lihNMO, lihNPrim];
lihGroups = GatherBy[Range[lihNPrim],
  Function[ip, {lihCenters[[ip]], lihExponents[[ip]], Total[aimKeithTypeToLXYZ[lihTypes[[ip]]]]}]];
lihAoMap = Flatten[Map[Function[group,
  If[Total[aimKeithTypeToLXYZ[lihTypes[[First[group]]]]] == 0, group, SortBy[group, lihTypes[[#]] &]]], lihGroups]];
lihShells = Map[Function[group,
  <|"atom" -> lihCenters[[First[group]]],
    "l" -> Total[aimKeithTypeToLXYZ[lihTypes[[First[group]]]]],
    "exponents" -> {lihExponents[[First[group]]]}, "coeffs" -> {1.0}|>], lihGroups];
lihGroupedMO = Table[lihMO[[im, lihAoMap]], {im, 1, lihNMO}];
lihSpec = <|"atomicZ" -> lihAtomicZ, "atomXYZ" -> lihAtomXYZ, "shells" -> lihShells,
  "cart" -> 1, "coeffsAreNorm" -> 0, "noOcc" -> lihOcc, "noC" -> lihGroupedMO|>;
lihNative = aimCreateGTOWfn[lihSpec];
assertTrue[AssociationQ[lihNative] && lihNative["nao"] == lihNPrim &&
  Dimensions[lihNative["noC"]] === {lihNMO, lihNPrim}, "LiH raw WFN primitive mapping into native WL"];
lihCheckPoint = {0.37, -0.29, 1.17};
lihNativeDensity = First[aimEvalDensityBatch[lihNative, {lihCheckPoint}, 0, 0]]["rho"];
lihBridgeDensity = First[aimCEvalDensityBatch[lihSpec, {lihCheckPoint}, 0, 0]]["rho"];
assertTrue[Abs[lihNativeDensity - lihBridgeDensity] < 1.*^-12,
  "LiH grouped Cartesian shell density parity at an off-axis point"];

lihTheta = 0.69975;
lihPhi = 0.35;
lihDir = {Sin[lihTheta] Cos[lihPhi], Sin[lihTheta] Sin[lihPhi], -Cos[lihTheta]};
lihNativeRay = aimRayBasinIntegrals[lihNative, 1, lihDir, 1.*^-9, 1.*^-8, 0];
lihBridgeRay = aimCRayBasinIntegrals[lihSpec, 1, lihDir, 1.*^-9, 1.*^-8, 0];
lihField = First[AIM`Private`fitCaptureWL[lihNative,
  AIM`Private`basinFieldWL[lihNative, 1, 0]]];
lihSegmentResult = AIM`Private`raySegmentsWL[lihNative, lihDir, lihField];
lihCrossings = lihSegmentResult[[2]];
lihRayDensity[r_?NumericQ] := First[aimEvalDensityBatch[lihNative,
  {lihAtomXYZ[[2]] + r lihDir}, 0, 0]]["rho"];
lihRayReference = NIntegrate[lihRayDensity[r] r^2, {r, 0.0, 3.63970820},
    PrecisionGoal -> 9, AccuracyGoal -> 12, MaxRecursion -> 20,
    Method -> {"GlobalAdaptive", "SymbolicProcessing" -> 0}] +
  NIntegrate[lihRayDensity[r] r^2, {r, 3.76979665, Infinity},
    PrecisionGoal -> 9, AccuracyGoal -> 12, MaxRecursion -> 20,
    Method -> {"GlobalAdaptive", "SymbolicProcessing" -> 0}];
lihRayDiff = Abs[lihNativeRay[[1]] - lihBridgeRay[[1]]];
WriteString["stdout", "LiH grazing ray: " <> ToString[InputForm[{lihCrossings, lihNativeRay[[1]],
    lihBridgeRay[[1]], lihRayReference, lihRayDiff}]] <> "\n"];
assertTrue[Length[lihCrossings] == 2 &&
    Max[Abs[lihCrossings[[All, 1]] - {3.63970820, 3.76979665}]] < 2.*^-5 &&
    Abs[lihNativeRay[[1]] - lihRayReference] < 5.*^-7 &&
    Abs[lihBridgeRay[[1]] - lihRayReference] < 5.*^-7 && lihRayDiff < 5.*^-7,
  "WL native and unchanged C17 bridge resolve both LiH grazing-ray crossings against the split WFN integral"];

(* A model density just after a pitchfork (three s Gaussians): the saddles lie inside the capture radius of the central
   maximum, so rays from it are right only where both stacks reduce that ball *)
nnaA = 0.81; nnaB = 0.2025;
specNNA = <|"atomicZ" -> {1.0, 1.0, 1.0}, "atomXYZ" -> {{0.0, 0.0, -2.0}, {0.0, 0.0, 2.0}, {0.0, 0.0, 0.0}},
  "shells" -> {<|"atom" -> 1, "l" -> 0, "exponents" -> {nnaA}, "coeffs" -> {1.0}|>,
    <|"atom" -> 2, "l" -> 0, "exponents" -> {nnaA}, "coeffs" -> {1.0}|>,
    <|"atom" -> 3, "l" -> 0, "exponents" -> {nnaB}, "coeffs" -> {1.0}|>}, "cart" -> 1, "coeffsAreNorm" -> 0,
  "noOcc" -> {1.0, 1.0, 1.0},
  "noC" -> {{0.425963019, 0.0, 0.0}, {0.0, 0.425963019, 0.0}, {0.0, 0.0, 0.163229491}}|>;
wfnNNA = aimCreateGTOWfn[specNNA];
nnaRays = Table[{aimRayBasinIntegrals[wfnNNA, 2, d, 1.*^-6, 3.*^-3, 0][[1]],
    aimCRayBasinIntegrals[specNNA, 2, d, 1.*^-6, 3.*^-3, 0][[1]]}, {d, {{0.0, 0.0, 1.0}, {0.6, 0.0, 0.8}, {1.0, 0.0, 0.0}}}];
(* Along the axis the ray ends at the saddle, 0.011 bohr out (1.35*^-8; with the unfitted radius it ran to 0.04). Oblique
   rays leave between close surfaces; the radial bracket is 2*^-8 (1 + r^2/16) bohr. *)
assertTrue[Max[Abs[nnaRays[[All, 1]] - nnaRays[[All, 2]]]] < 2.*^-9 && nnaRays[[1, 2]] < 2.*^-8,
  "WL15 <-> C17 rays of the basin between two close saddles: " <> ToString[InputForm[nnaRays]]];

(* A pair with a maximum between its nuclei has no single surface between them. A third centre midway with a broad
   maximum: the samples on the segment show two minima, and both stacks refuse before any saddle is chosen *)
specTri = <|"atomicZ" -> {1.0, 1.0, 1.0}, "atomXYZ" -> {{0.0, 0.0, -1.5}, {0.0, 0.0, 1.5}, {0.0, 0.0, 0.0}},
  "shells" -> Table[<|"atom" -> k, "l" -> 0, "exponents" -> {1.0}, "coeffs" -> {1.0}|>, {k, 3}], "cart" -> 1,
  "coeffsAreNorm" -> 1, "noOcc" -> {1.0, 1.0, 1.0}, "noC" -> IdentityMatrix[3] * 1.0|>;
iasTriWL = aimIASGaussMaxwellZeroODE[aimCreateGTOWfn[specTri], 0, 1, 4.8, 8, 2];
iasTriC = aimCIASGaussMaxwellZeroODE[specTri, 0, 1, 4.8, 8, 2, 2, $ProcessorCount];
assertTrue[FailureQ[iasTriWL] && First[iasTriWL] === "MaximumBetweenPair" && FailureQ[iasTriC] &&
    iasTriC[[2]]["Code"] == -8,
  "WL15 <-> C17 zero-ODE surface refused with a maximum between the pair: " <> ToString[InputForm[{iasTriWL, iasTriC}]]];
(* The outer centres of the pitchfork model: its two saddles lie closer together than the samples. C17 finds one from
   its further seeds and refuses because its bond path ends at the central maximum; the native solver has no further
   seeds and stops at the maximum the smallest sample leads to. Both fail; neither returns a surface *)
iasNNAWL = aimIASGaussMaxwellZeroODE[wfnNNA, 0, 1, 4.8, 8, 2];
iasNNAC = aimCIASGaussMaxwellZeroODE[specNNA, 0, 1, 4.8, 8, 2, 2, $ProcessorCount];
assertTrue[FailureQ[iasNNAWL] && FailureQ[iasNNAC] && iasNNAC[[2]]["Code"] == -8,
  "WL15 / C17 zero-ODE surface refused between close saddles: " <> ToString[InputForm[{iasNNAWL[[1]], iasNNAC}]]];

(* The same pair 34 bohr apart, where probing must go past the far nucleus and a ray ends at its last probed radius *)
specFar = <|specH2p, "atomXYZ" -> {{0.0, 0.0, 0.0}, {0.0, 0.0, 34.0}}, "noC" -> {{1.0, 1.0} / Sqrt[2.0]}|>;
wfnFar = aimCreateGTOWfn[specFar];
farDiff = Max[Table[Max[Abs[aimRayBasinIntegrals[wfnFar, 0, d, 1.*^-4, 3.*^-3, iqa][[1 ;; 8]] -
    aimCRayBasinIntegrals[specFar, 0, d, 1.*^-4, 3.*^-3, iqa][[1 ;; 8]]]],
  {d, {{0.0, 0.0, 1.0}, {0.6, 0.0, 0.8}}}, {iqa, {0, 1}}]];
assertTrue[farDiff < 1.*^-12, "WL15 <-> C17 separated-pair ray parity diff = " <> ToString[CForm[farDiff]]];

(* Angular cubature: WL native against C17 where rays are cheap (one atom), with refinement. The s + p density
   has no symmetry of the cell mesh, so no two cells tie in the refinement order. *)
cSP = Normalize[{0.5, 0.31, -0.47, 0.62}];
specP = <|"atomicZ" -> {1.0}, "atomXYZ" -> {{0.0, 0.0, 0.0}},
  "shells" -> {<|"atom" -> 1, "l" -> 0, "exponents" -> {0.5}, "coeffs" -> {1.0}|>,
    <|"atom" -> 1, "l" -> 1, "exponents" -> {0.8}, "coeffs" -> {1.0}|>}, "cart" -> 0, "coeffsAreNorm" -> 1,
  "noOcc" -> {2.0}, "noC" -> {cSP}|>;
basinDiff[a_, b_] := {a["report"]["nRays"] - b["report"]["nRays"], a["report"]["nPoints"] - b["report"]["nPoints"],
  a["N"] - b["N"], a["G"] - b["G"], Max[Abs[a["dipole"] - b["dipole"]]],
  a["report"]["angularErrorN"] - b["report"]["angularErrorN"]};
adWL = aimIntegrateAtomAdaptive[aimCreateGTOWfn[specP], 0, 24, 48, 1.*^-9, 1.*^-3, 6000, 0];
adC = aimCIntegrateAtomAdaptive[specP, 0, 24, 48, 1.*^-9, 1.*^-3, 6000, 0, 2, $ProcessorCount];
adDiff = basinDiff[adWL, adC];
WriteString["stdout", "one-atom cubature: " <> ToString[InputForm[{adC["report"], adDiff}]] <> "\n"];
assertTrue[adDiff[[1 ;; 2]] === {0, 0} && Max[Abs[adDiff]] < 1.*^-11,
  "WL15 <-> C17 adaptive cubature parity: " <> ToString[InputForm[adDiff]]];

(* The native basin routine remains legacy ray cubature. Compare it with the explicit C17 ray entry point;
   the C17 default now uses Biegler–König and is tested independently below. *)
abWL = aimIntegrateAttractorBasin[aimCreateGTOWfn[specP], {{0.0, 0.0, 0.0}}, 0, 24, 48, 2.*^-2, 0];
abC = aimCIntegrateAttractorBasinRay[specP, {{0.0, 0.0, 0.0}}, 0, 24, 48, 2.*^-2, 0, 2, $ProcessorCount];
abDiff = basinDiff[abWL, abC];
assertTrue[abDiff[[1 ;; 2]] === {0, 0} && Max[Abs[abDiff]] < 1.*^-11,
  "WL15 native <-> C17 explicit-ray attractor basin parity: " <> ToString[InputForm[abDiff]]];

(* Two basins, with a surface to place on every meridian (H2+, first mesh). The native cubature takes of the order of
   an hour, so it runs only when AIM_SLOW_PARITY is 1. *)
If[Environment["AIM_SLOW_PARITY"] === "1",
  attH2p = {{0.0, 0.0, 0.0}, {0.0, 0.0, rDist}};
  abWL = aimIntegrateAttractorBasin[wfnH2p, attH2p, 1, 24, 48, 1.*^-3, 0];
  abC = aimCIntegrateAttractorBasinRay[specH2p, attH2p, 1, 24, 48, 1.*^-3, 0, 2, $ProcessorCount];
  abDiff = basinDiff[abWL, abC];
  WriteString["stdout", "H2+ attractor basin: " <> ToString[InputForm[{abC["N"], abC["report"], abDiff}]] <> "\n"];
  assertTrue[abDiff[[1 ;; 2]] === {0, 0} && Max[Abs[abDiff]] < 1.*^-10 && Abs[abC["N"] - 0.5] < 2.*^-3,
    "WL15 native <-> C17 explicit-ray H2+ attractor basin parity: " <> ToString[InputForm[abDiff]]]
];

(* max_rays 0 asks for the initial angular mesh only (aim.h), on which BK does not converge for this H2+ and the
   default wrapper falls back; the BK populations need the refinement budget of the wrapper default. *)
dbC = aimCIntegrateDensityBasins[specH2p, 24, 48, 1.*^-3, 400000, 4, 2, $ProcessorCount];
assertTrue[dbC["status"] == 0 && dbC["nAttractors"] == 2 && dbC["nNuclear"] == 2 && Length[dbC["basins"]] == 2 &&
  BitAnd[dbC["flags"], 32] == 0 && Abs[dbC["closureResidual"]] < 2.*^-3 &&
  And @@ (Function[{b}, b["report"]["converged"] == 1 && b["report"]["nRays"] > 0 &&
        b["report"]["nPoints"] == 0 && b["report"]["radialErrorN"] >= 0 && b["report"]["angularErrorN"] >= 0] /@
      dbC["basins"]),
  "C17 H2+ Biegler–König default populations and flow diagnostics via WL15 FFI: " <>
    ToString[InputForm[KeyDrop[dbC, "basins"]]]];

(* As for dbC: max_rays 0 is the initial mesh only, on which BK does not converge and the default falls back. *)
abBK = aimCIntegrateAttractorBasin[specH2p, {{0.0, 0.0, 0.0}, {0.0, 0.0, rDist}}, 1,
  24, 48, 1.*^-3, 400000, 2, $ProcessorCount];
assertTrue[!FailureQ[abBK] && Abs[abBK["N"] - 0.5] < 2.*^-3 && abBK["report"]["converged"] == 1 &&
  abBK["report"]["nRays"] > 0 && abBK["report"]["nPoints"] == 0 &&
  abBK["report"]["radialErrorN"] >= 0 && abBK["report"]["angularErrorN"] >= 0,
  "C17 single-basin default exposes Biegler–König population and estimates: " <> ToString[InputForm[abBK]]];

(* After the pitchfork the flow and its ray fallback can disagree on the small central basin. The default path then
   reports that basin unconverged (status -6, AIM_ERR_CONVERGE, flag 16) instead of choosing between them. Either
   outcome passes, provided success means the central basin converged and a refusal flags it unconverged, as in
   tests/test_density_basins.c; the populations are reported as computed in both cases. *)
dbNNA = aimCIntegrateDensityBasins[specNNA, 24, 48, 5.*^-5, 400000, 4, 2, $ProcessorCount];
assertTrue[MemberQ[{0, -6}, dbNNA["status"]] && dbNNA["nAttractors"] == 3 && Length[dbNNA["basins"]] == 3 &&
  BitAnd[dbNNA["flags"], 32] != 0 &&
  (dbNNA["status"] == 0) === (dbNNA["basins"][[3]]["report"]["converged"] == 1 && BitAnd[dbNNA["flags"], 16] == 0) &&
  Abs[dbNNA["basins"][[3]]["N"] - 0.010062] < 5.*^-5 && Abs[dbNNA["sumN"] - 1.55562484] < 1.*^-4,
  "C17 Biegler–König default reports its legacy ray fallback and flags a central basin where flow and rays disagree: " <>
    ToString[InputForm[KeyDrop[dbNNA, "basins"]]]];

basOMP = aimCIntegrateBasins[specH2p, 10, 16, 20, 1, 1, $ProcessorCount];
basOST = aimCIntegrateBasins[specH2p, 10, 16, 20, 1, 2, $ProcessorCount];

assertTrue[basOMP === basOST, "Bit-for-bit identity OpenMP == Native OSThreads via WL15 FFI"];
assertTrue[Abs[basOST["populationClosureResidual"]] < 1.*^-4,
  "C17 H2+ basin population closure via WL15 FFI: " <> ToString[InputForm[basOST["populationClosureResidual"]]]];
(* The whole-molecule call takes no tolerance and converges each atomic energy to 3*^-3 hartree only: its H2+ total is
   5.0*^-4 hartree from the exact value (9*^-8 in 1.6.0). The energy gate therefore asks the adaptive call for
   tol_E 3*^-4. *)
eAtoms = Table[aimCIntegrateAtomAdaptive[specH2p, a, 10, 16, 5.*^-5, 3.*^-4, 400000, 1, 2, $ProcessorCount], {a, 0, 1}];
eTotal = Total[Map[#["EIQA"] &, eAtoms]];
assertTrue[And @@ Map[#["report"]["converged"] == 1 &, eAtoms] && Abs[eTotal - (-0.4919650417507121)] < 5.*^-5,
  "C17 H2+ 3D IQA closure via WL15 FFI: " <> ToString[InputForm[eTotal]]];

h4 = {{2.5, 0.1, 0.0, 0.0}, {0.1, -1.4, 0.0, 0.0}, {0.0, 0.0, -3.2, 0.0}, {0.0, 0.0, 0.0, -0.9}};
s4WL = aimSpacetimeSylvester4D[h4];
s4C  = aimCSpacetimeSylvester4D[h4];
assertTrue[s4WL["rank"] == s4C["rank"] && s4WL["signature"] == s4C["signature"], "4D Sylvester parity"];

(* 4. Analytical McMurchie-Davidson 1e integrals & Periodic Crystal Zero-Flux + Torus Euler = 0 *)
mdH2p = aimCMDInt1e[specH2p];
assertTrue[Abs[mdH2p["S"][[1, 1]] - 1.0] < 1.*^-14 && Abs[mdH2p["S"][[1, 2]] - s12] < 1.*^-14, "MD 1e overlap S"];
assertTrue[Abs[mdH2p["T"][[1, 1]] - 1.5 * al] < 1.*^-14, "MD 1e kinetic T"];

crLi  = aimCCrystalAudit["BCC_Li", 6.597, 0];
crLiH = aimCCrystalAudit["RockSalt_LiH", 7.716, 0];
assertTrue[crLi["isMetallic"] == 1 && crLiH["isMetallic"] == 0, "Auto-k metal vs insulator classification"];
assertTrue[crLi["maxMirrorNormalFlux"] < 1.*^-14 && crLi["torusEulerChi"] == 0 && crLi["torusNBRC"] === {1, 7, 12, 6},
  "BCC Li Wigner-Seitz mirror zero-flux & torus (1,7,12,6)"];
assertTrue[crLi["SymVsC1_MaxPopDiff"] < 1.*^-2, "BCC Li Im-3m == C1 population"];
assertTrue[crLiH["maxMirrorNormalFlux"] < 1.*^-14 && crLiH["torusEulerChi"] == 0,
  "Rock-Salt LiH mirror zero-flux & torus Euler = 0"];
assertTrue[crLiH["SymVsC1_MaxPopDiff"] < 1.5*^-2 && crLiH["q_SymMaximal"][[1]] > 0.5 &&
  Abs[Total[crLiH["N_SymMaximal"]] - 4.0] < 4.*^-2,
  "Rock-Salt LiH Fm-3m == C1 ionic charge transfer & neutral cell closure"];
(* A compressed cell whose lattice sums would be cut short is refused: a failure, not zeros *)
crLiBad = aimCCrystalAudit["BCC_Li", 3.0, 3];
assertTrue[FailureQ[crLiBad] && First[crLiBad] === "CCrystalRefused", "BCC Li a = 3.0 refused: " <> ToString[InputForm[crLiBad]]];
(* No default cell in place of a small constant (1.7.0 built a = 6.597 for BCC a <= 2 and 7.716 for rock salt a <= 3) *)
crLiSmall = aimCCrystalAudit["BCC_Li", 1.5, 3];
crLiHSmall = aimCCrystalAudit["RockSalt_LiH", 3.0, 3];
assertTrue[FailureQ[crLiSmall] && First[crLiSmall] === "CCrystalRefused" &&
  FailureQ[crLiHSmall] && First[crLiHSmall] === "CCrystalRefused",
  "small constants refused: " <> ToString[InputForm[{crLiSmall, crLiHSmall}]]];

(* 5. Cross-Stack WL15 <-> C17 G_{4,4,0}, Dyadic <-> Witt, Faraday Stress, Covariant Dipole, & MTH Parity *)
mTest = {{1.25, -0.40, 0.15}, {-0.40, -2.10, 0.33}, {0.15, 0.33, 0.55}};
wWL = aimDyadic3x3ToWitt44[mTest];
wC  = aimCDyadicWittRoundTrip[mTest];
assertTrue[
  Max[Abs[N[wWL] - wC["wittMV"]]] < 1.*^-15 && Max[Abs[wC["dyadic"] - mTest]] < 1.*^-14,
  "WL15 <-> C17 3x3 Dyadic <-> G_{4,4,0} Witt bivector parity"
];

fWL = aimMaxwellFaradayStress44[{0.35, -0.22, 0.48}, {-0.004, 0.009, -0.003}, 137.035999084];
fC  = aimCMaxwellFaradayStress44[{0.35, -0.22, 0.48}, {-0.004, 0.009, -0.003}, 137.035999084];
assertTrue[
  Max[Abs[fWL["stressDyadic"] - fC["stressDyadic"]]] < 1.*^-15 &&
  Abs[fWL["energyDens"] - fC["energyDens"]] < 1.*^-15,
  "WL15 <-> C17 Faraday Maxwell stress sandwich == 3x3 dyadic parity"
];

dWL = aimCovariantDipole44[{0.0, 0.0, -0.412}, -0.5, {0.3, -0.7, 1.535}];
dC  = aimCCovariantDipole44[{0.0, 0.0, -0.412}, -0.5, {0.3, -0.7, 1.535}];
assertTrue[Max[Abs[dWL["dipoleShifted3"] - dC["dipoleShifted3"]]] < 1.*^-15,
  "WL15 <-> C17 origin-covariant charged-basin dipole parity"];

mthWL = aimDiracPolarMTH[{0.6, -0.2, 0.3, 0.1, 0.0, 0.0, 0.0, Sqrt[0.5]}];
mthC  = aimCDiracPolarMTH[{0.6, -0.2, 0.3, 0.1, 0.0, 0.0, 0.0, Sqrt[0.5]}];
assertTrue[
  Abs[mthWL["gammaOsmotic"] - mthC["gammaOsmotic"]] < 1.*^-15 &&
  Max[Abs[mthWL["rotorEven8"] - mthC["rotorEven8"]]] < 1.*^-14,
  "WL15 <-> C17 MTH 4c polar spinor decomposition parity"
];

erfWL = aimComptonErfCoulomb[0.02, 1.0 / 137.035999084];
erfC  = aimCComptonErfCoulomb[0.02, 1.0 / 137.035999084];
assertTrue[Abs[erfWL["phi"] - erfC["phi"]] < 1.*^-14 && Abs[erfWL["eRad"] - erfC["eRad"]] < 1.*^-12,
  "WL15 <-> C17 Compton Erf-Maxwell parity"];

(* 6. Cross-Stack WL15 <-> C17 v1.4.0 Zero-ODE IAS + Gauss-Maxwell & 3D Lyapunov DAG Parity *)
(* 1.7.1 never takes the mirror disk: both stacks find the H2+ surface by collocation (counts bounded as below) *)
iasH2pWL = aimIASGaussMaxwellZeroODE[wfnH2p, 0, 1, 5.2, 8, 2];
iasH2pC  = aimCIASGaussMaxwellZeroODE[specH2p, 0, 1, 5.2, 8, 2, 2, $ProcessorCount];
iasH2pDiff = {
  Max[Abs[iasH2pWL["bcpXYZ"] - iasH2pC["bcpXYZ"]]],
  Abs[iasH2pWL["QNet"] - iasH2pC["QNet"]],
  Abs[iasH2pWL["NElec"] - iasH2pC["NElec"]],
  Abs[iasH2pWL["fluxIAS"] - iasH2pC["fluxIAS"]],
  Abs[iasH2pWL["fluxCap"] - iasH2pC["fluxCap"]],
  Abs[iasH2pWL["iasArea"] / iasH2pC["iasArea"] - 1],
  Abs[iasH2pWL["rmsZeroFluxCos"] - iasH2pC["rmsZeroFluxCos"]]};
assertTrue[
  iasH2pWL["mirrorExact"] == 0 && iasH2pC["mirrorExact"] == 0 &&
  1 <= iasH2pWL["nIters"] <= 12 && 1 <= iasH2pC["nIters"] <= 12 &&
  Abs[iasH2pWL["nIters"] - iasH2pC["nIters"]] <= 4 && Abs[iasH2pC["QNet"] - 0.5] < 2.*^-4 &&
  And @@ Thread[iasH2pDiff < {1.*^-10, 1.*^-13, 1.*^-11, 1.*^-8, 1.*^-8, 1.*^-7, 1.*^-6}],
  "WL15 <-> C17 H2+ Zero-ODE IAS parity, without the mirror disk: " <>
    ToString[InputForm[{iasH2pWL["nIters"], iasH2pC["nIters"], iasH2pDiff}]]
];

(* Heteronuclear curved Chebyshev-Fourier IAS cross-stack parity (1e polar HeH2+ model) *)
alA = 1.60; alB = 1.15; rPol = 1.80;
pPol = alA + alB;
sPol = ((4.0 * alA * alB) / (pPol^2))^(3/4) * Exp[-(alA * alB / pPol) * rPol^2];
cA0 = 0.78; cB0 = 0.52;
nrmPol = Sqrt[cA0^2 + cB0^2 + 2.0 * cA0 * cB0 * sPol];
specPol = <|
  "atomicZ" -> {2.0, 1.0},
  "atomXYZ" -> {{0.0, 0.0, 0.0}, {0.0, 0.0, rPol}},
  "shells" -> {
    <|"atom" -> 1, "l" -> 0, "exponents" -> {alA}, "coeffs" -> {1.0}|>,
    <|"atom" -> 2, "l" -> 0, "exponents" -> {alB}, "coeffs" -> {1.0}|>
  },
  "cart" -> 0,
  "coeffsAreNorm" -> 1,
  "noOcc" -> {1.0},
  "noC" -> {{cA0 / nrmPol, cB0 / nrmPol}}
|>;
wfnPol = aimCreateGTOWfn[specPol];
iasPolWL = aimIASGaussMaxwellZeroODE[wfnPol, 1, 0, 4.6, 8, 2];
iasPolC  = aimCIASGaussMaxwellZeroODE[specPol, 1, 0, 4.6, 8, 2, 2, $ProcessorCount];
(* The iteration stops when the cost no longer falls by 1*^-13, which is at rounding level: fused multiply-add moves that
   step (5 iterations natively, 8 in C17 built by Apple clang on arm64) while the surface and what follows from it
   agree. The counts are therefore bounded, not equated. *)
iasPolDiff = {
  Max[Abs[iasPolWL["bcpXYZ"] - iasPolC["bcpXYZ"]]],
  Abs[iasPolWL["QNet"] - iasPolC["QNet"]],
  Abs[iasPolWL["NElec"] - iasPolC["NElec"]],
  Abs[iasPolWL["fluxIAS"] - iasPolC["fluxIAS"]],
  Abs[iasPolWL["fluxCap"] - iasPolC["fluxCap"]],
  Abs[iasPolWL["iasArea"] / iasPolC["iasArea"] - 1],
  Abs[iasPolWL["rmsZeroFluxCos"] - iasPolC["rmsZeroFluxCos"]]};
assertTrue[
  iasPolWL["mirrorExact"] == 0 && iasPolC["mirrorExact"] == 0 &&
  1 <= iasPolWL["nIters"] <= 12 && 1 <= iasPolC["nIters"] <= 12 &&
  Abs[iasPolWL["nIters"] - iasPolC["nIters"]] <= 4 &&
  And @@ Thread[iasPolDiff < {1.*^-10, 1.*^-11, 1.*^-11, 1.*^-8, 1.*^-8, 1.*^-7, 1.*^-6}],
  "WL15 <-> C17 heteronuclear curved Zero-ODE IAS parity: " <>
    ToString[InputForm[{iasPolWL["nIters"], iasPolC["nIters"], iasPolDiff}]]
];

dagOMP = aimCIntegrateBasinsZeroODE[specH2p, 10, 16, 20, 1, 1, $ProcessorCount];
assertTrue[dagOMP === basOMP, "Compatibility basin entry returns the basin integrator's results via WL15 FFI"];

(* 7. Cross-Stack WL15 <-> C17 H2+/HD+ summit parity: results and diagnostics, Indeterminate matched exactly *)
lcBase = <|"JRot" -> 1, "RBohr" -> 2.0, "FzAU" -> 0.01, "FxAU" -> 0.01, "BzAU" -> 0.01, "omegaAU" -> 0.20,
  "gammaDampAU" -> 0.01, "lambdaCavAU" -> 0.05, "omegaCavAU" -> 0.435|>;
lcCases = {
  Join[lcBase, <|"isHDPlus" -> 1, "rungFlags" -> 32767|>],
  Join[lcBase, <|"isHDPlus" -> 1, "rungFlags" -> 32767 - 48 - 2|>],
  <|"isHDPlus" -> 0, "rungFlags" -> 1, "RBohr" -> 2.0, "FzAU" -> 0.001|>,
  <|"isHDPlus" -> 1, "rungFlags" -> 16384 + 64 + 1, "RBohr" -> 2.5, "FzAU" -> -0.002|>
};
lcDiff[a_, b_] := Max[0.0, MapThread[
  Which[NumberQ[#1] && NumberQ[#2], Abs[#1 - #2] / Max[1.0, Abs[#2]], #1 === #2, 0.0, True, Infinity] &,
  {Values[a], Values[b]}]];
Do[
  lcWL = aimH2pLChemMax[spec];
  lcC = aimCH2pLChemMax[spec];
  lcDWL = aimH2pLChemMaxDiag[spec];
  lcDC = aimCH2pLChemMaxDiag[spec];
  lcD = {lcDiff[lcWL, lcC], lcDiff[KeyDrop[lcDWL, "NErrorEstimate"], KeyDrop[lcDC, "NErrorEstimate"]]};
  assertTrue[Keys[lcWL] === Keys[lcC] && Keys[lcDWL] === Keys[lcDC] && Max[lcD] < 1.*^-10,
    "WL15 <-> C17 H2+/HD+ summit parity diffs=" <> ToString[InputForm[lcD]]],
  {spec, lcCases}
];

(* Check the C Bethe-log path against the native WL path at independent table nodes. *)
Do[
  refSpec = <|"isHDPlus" -> 0, "rungFlags" -> 16384, "RBohr" -> refR|>;
  refWL = aimH2pLChemMax[refSpec];
  refC = aimCH2pLChemMax[refSpec];
  assertTrue[
    Abs[refWL["EQEDTot"] - refC["EQEDTot"]] < 1.*^-13 &&
    Abs[refWL["EtotalMax"] - refC["EtotalMax"]] < 1.*^-13,
    "H2+ fixed-nucleus alpha^3 radiative-contact parity at R=" <> ToString[refR]
  ],
  {refR, {0.5, 2.0, 7.0}}
];

WriteString["stdout", "PASS: Stack 3 WL15 ForeignFunctionLoad <-> C17 parity verified across s..i (Keith 1..84), MD 1e, Crystals, G_{4,4,0}/Dyadics, Zero-ODE, & v1.5.0 L_chem Summit.\n"];
Exit[0];
