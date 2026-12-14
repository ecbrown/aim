#!/usr/bin/env wolframscript
(* Copyright (C) 2026 Eric Brown *)
(*
 * BuildEvaluatedNotebook.wls — Out-of-Source Evaluated Wolfram Notebook Builder
 *
 * Generates and evaluates ${CMAKE_BINARY_DIR}/notebooks/AIM_Reference.nb strictly
 * outside the git source tree, persisting paired Input + Output cells with native 2D
 * BoxData equations, tables, and Graphics (zero NotebookEvaluate CLI calls, zero Private` leaks).
 *)

args = If[Length[$ScriptCommandLine] >= 2, Rest[$ScriptCommandLine], Replace[$CommandLine, {___, "-script", _, rest___} :> {rest}]];
srcDir  = ExpandFileName[args[[1]]];
libPath = ExpandFileName[args[[2]]];
nbOut   = ExpandFileName[args[[3]]];

(* Enforce CONVENTIONS.md Section 1: notebook must NEVER be written inside srcDir *)
If[StringStartsQ[nbOut, srcDir <> "/"] && !StringStartsQ[nbOut, FileNameJoin[{srcDir, "build"}] <> "/"],
  WriteString["stderr", "FAIL: refusing to write notebook inside source directory: " <> nbOut <> "\n"];
  Exit[1]
];

SetDirectory[$TemporaryDirectory];

(* Standalone InitializationCell -> True loader cell (separate from body cells to prevent ::shdw) *)
initCode = StringJoin[
  "Get[", ToString[InputForm[FileNameJoin[{srcDir, "wolfram", "AIM.wl"}]]], "];\n",
  "Get[", ToString[InputForm[FileNameJoin[{srcDir, "wolfram", "AIMC.wl"}]]], "];\n",
  "aimCLoadLibrary[", ToString[InputForm[libPath]], "]"
];

sanitizeBoxes[boxes_] := ReplaceAll[
  boxes,
  HoldPattern[sym_Symbol] /; Quiet[Check[
    StringMatchQ[Context[Unevaluated[sym]], ("AIM`" | "AIMC`") ~~ ___ ~~ ("Private`" | "Internal`")],
    False
  ]] :> With[{gSym = Symbol["Global`" <> SymbolName[Unevaluated[sym]]]}, gSym /; True]
] /. s_String :> StringReplace[s, RegularExpression["(?:AIM|AIMC)`(?:[A-Za-z]+`)?(?:Private|Internal)`"] -> ""];

evalPairCell[codeStr_String, idx_Integer, isInit_: False] := Module[
  {msgs = {}, val, outBoxes, inCell, outCell},
  Internal`HandlerBlock[
    {"Message", Function[{m}, If[TrueQ[Last[m]], AppendTo[msgs, Extract[m, 1, HoldForm]]]]},
    val = Block[{$Context = "Global`"}, ToExpression[codeStr]]
  ];
  If[msgs =!= {},
    WriteString["stderr", "FAIL: unexpected WL message in cell " <> ToString[idx] <> ": " <> ToString[msgs] <> "\n"];
    Exit[1]
  ];
  If[val === $Failed || val === $Aborted || !FreeQ[val, _Failure | _Missing],
    WriteString["stderr", "FAIL: cell " <> ToString[idx] <> " evaluated to failure: " <> ToString[val] <> "\n"];
    Exit[1]
  ];
  outBoxes = sanitizeBoxes[ToBoxes[val, StandardForm]];
  inCell = If[TrueQ[isInit],
    Cell[codeStr, "Input", InitializationCell -> True, CellLabel -> "In[" <> ToString[idx] <> "]:="],
    Cell[codeStr, "Input", CellLabel -> "In[" <> ToString[idx] <> "]:="]
  ];
  outCell = Cell[BoxData[outBoxes], "Output", CellLabel -> "Out[" <> ToString[idx] <> "]="];
  Cell[CellGroupData[{inCell, outCell}, Open]]
];

(* Evaluate initialization cell first so AIM` and AIMC` are active in Global` $ContextPath *)
cell1 = evalPairCell[initCode, 1, True];

cell2 = evalPairCell[
  "convSpec = aimLoadConventions[];\n" <>
  "<|\"Schema\" -> convSpec[\"schema\"], \"Units\" -> convSpec[\"units\"][\"system\"], " <>
  "\"AllowedStacks\" -> convSpec[\"triple_stack\"][\"allowed_library_languages\"], " <>
  "\"DefaultHarmonics\" -> convSpec[\"basis\"][\"default_harmonics\"]|>",
  2
];

cell3 = evalPairCell[
  "tPts = {0.0, 0.25, 1.5, 8.0, 24.0, 65.0};\n" <>
  "oracle50 = Map[Function[{tv}, N[Table[aimBoysF[m, SetPrecision[tv, 50]], {m, 0, 6}], 16]], tPts];\n" <>
  "ffiC17   = aimCBoysBatch[6, tPts];\n" <>
  "<|\"MaxAbsDiff_50DigitOracle_vs_C17\" -> Max[Abs[oracle50 - ffiC17]], \"Sample_T1p5_F0_to_F3\" -> ffiC17[[3, 1 ;; 4]]|>",
  3
];

cell4 = evalPairCell[
  "alH = 0.65; rBond = 2.0;\n" <>
  "s12H = Exp[-0.5 * alH * rBond^2];\n" <>
  "cBond = 1.0 / Sqrt[2.0 * (1.0 + s12H)];\n" <>
  "h2pSpec = <|\"atomicZ\" -> {1.0, 1.0}, \"atomXYZ\" -> {{0.0, 0.0, 0.0}, {0.0, 0.0, rBond}},\n" <>
  "  \"shells\" -> {<|\"atom\" -> 1, \"l\" -> 0, \"exponents\" -> {alH}, \"coeffs\" -> {1.0}|>,\n" <>
  "               <|\"atom\" -> 2, \"l\" -> 0, \"exponents\" -> {alH}, \"coeffs\" -> {1.0}|>},\n" <>
  "  \"cart\" -> 0, \"coeffsAreNorm\" -> 1, \"noOcc\" -> {1.0}, \"noC\" -> {{cBond, cBond}}|>;\n" <>
  "wfnNative = aimCreateGTOWfn[h2pSpec];\n" <>
  "rayDir = {0.6, 0.0, 0.8};\n" <>
  "rayNative = aimRayBasinIntegrals[wfnNative, 0, rayDir, 1.*^-4, 3.*^-3, 1];\n" <>
  "rayC17 = aimCRayBasinIntegrals[h2pSpec, 0, rayDir, 1.*^-4, 3.*^-3, 1];\n" <>
  "basC17OMP = aimCIntegrateBasins[h2pSpec, 8, 12, 16, 1, 1, $ProcessorCount];\n" <>
  "basC17OST = aimCIntegrateBasins[h2pSpec, 8, 12, 16, 1, 2, $ProcessorCount];\n" <>
  "<|\"C17_OSThreads_TotalEIQA\" -> basC17OST[\"totalEIQA\"],\n" <>
  "  \"CrossStack_Ray_MaxAbsDiff\" -> Max[Abs[rayNative[[1 ;; 8]] - rayC17[[1 ;; 8]]]],\n" <>
  "  \"OpenMP_Equals_OSThreads_BitForBit\" -> (basC17OMP === basC17OST)|>",
  4
];

cell5 = evalPairCell[
  "zGrid = Range[-1.2, 3.2, 0.05];\n" <>
  "ptsAxis = Map[Function[{zv}, {0.0, 0.0, zv}], zGrid];\n" <>
  "rhoNative = Lookup[aimEvalDensityBatch[wfnNative, ptsAxis, 0, 0], \"rho\"];\n" <>
  "rhoC17    = Lookup[aimCEvalDensityBatch[h2pSpec, ptsAxis, 0, 0, 2, $ProcessorCount], \"rho\"];\n" <>
  "ListLinePlot[{Transpose[{zGrid, rhoNative}], Transpose[{zGrid, rhoC17}]},\n" <>
  "  PlotStyle -> {Directive[RGBColor[0.14, 0.35, 0.65], AbsoluteThickness[2.2]],\n" <>
  "                Directive[RGBColor[0.72, 0.20, 0.16], Dashed, AbsoluteThickness[2.0]]},\n" <>
  "  Frame -> True,\n" <>
  "  FrameLabel -> {\"Internuclear axis z (bohr)\", \"Electron density rho(z) (a.u.)\"},\n" <>
  "  PlotLabel -> \"AIM Triple Stack: WL15 Native vs C17 ForeignFunctionLoad\",\n" <>
  "  Epilog -> {PointSize[0.018], RGBColor[0.42, 0.25, 0.69], Point[{{0.0, rhoC17[[25]]}, {2.0, rhoC17[[65]]}}]},\n" <>
  "  ImageSize -> 520]",
  5
];

cell6 = evalPairCell[
  "bccLi   = aimCCrystalAudit[\"BCC_Li\", 6.597, 0];\n" <>
  "rockLiH = aimCCrystalAudit[\"RockSalt_LiH\", 7.716, 0];\n" <>
  "<|\"BCC_Li_Im3m_AutoK\" -> KeyTake[bccLi, {\"autoKGrid\", \"isMetallic\", \"maxMirrorNormalFlux\", \"torusNBRC\", \"torusEulerChi\", \"N_SymMaximal\"}],\n" <>
  "  \"RockSalt_LiH_Fm3m_AutoK\" -> KeyTake[rockLiH, {\"autoKGrid\", \"isMetallic\", \"bandGapHa\", \"maxMirrorNormalFlux\", \"torusNBRC\", \"torusEulerChi\", \"q_SymMaximal\"}]|>",
  6
];

cell7 = evalPairCell[
  "dyadM = {{1.25, -0.40, 0.15}, {-0.40, -2.10, 0.33}, {0.15, 0.33, 0.55}};\n" <>
  "wittC = aimCDyadicWittRoundTrip[dyadM];\n" <>
  "mthK  = aimCDiracPolarMTH[{0.6, -0.2, 0.3, 0.1, 0.0, 0.0, 0.0, Sqrt[0.5]}];\n" <>
  "dipB2m = aimCCovariantDipole44[{0.0, 0.0, -0.412}, -0.5, {0.0, 0.0, 1.535}];\n" <>
  "<|\"DyadicWittMaxErr\" -> Max[Abs[wittC[\"dyadic\"] - dyadM]],\n" <>
  "  \"KleinHorizon_SigmaBar\" -> mthK[\"sigmaBar\"],\n" <>
  "  \"KleinHorizon_PositiveGammaOsmotic\" -> mthK[\"gammaOsmotic\"],\n" <>
  "  \"CovariantChargedDipoleZ\" -> dipB2m[\"dipoleShifted3\"][[3]]|>",
  7
];

cell8 = evalPairCell[
  "iasH2pWL = aimIASGaussMaxwellZeroODE[wfnNative, 0, 1, 4.8, 8, 2];\n" <>
  "iasH2pC  = aimCIASGaussMaxwellZeroODE[h2pSpec, 0, 1, 4.8, 8, 2, 2, $ProcessorCount];\n" <>
  "dagH2pC  = aimCIntegrateBasinsZeroODE[h2pSpec, 10, 16, 20, 1, 2, $ProcessorCount];\n" <>
  "<|\"MirrorExact_Iters\" -> {iasH2pC[\"mirrorExact\"], iasH2pC[\"nIters\"]},\n" <>
  "  \"IAS_GaussMaxwell_QNet_CrossStackDiff\" -> Abs[iasH2pWL[\"QNet\"] - iasH2pC[\"QNet\"]],\n" <>
  "  \"CompatibilityEntry_TotalEIQA\" -> dagH2pC[\"totalEIQA\"],\n" <>
  "  \"DAG_ZeroODE_PopClosureResidual\" -> dagH2pC[\"populationClosureResidual\"]|>",
  8
];

cell9 = evalPairCell[
  "hdMaxSpec = <|\"isHDPlus\" -> 1, \"rungFlags\" -> 32717, \"JRot\" -> 1, \"RBohr\" -> 2.0,\n" <>
  "  \"FzAU\" -> 0.01, \"FxAU\" -> 0.01, \"BzAU\" -> 0.01, \"omegaAU\" -> 0.20,\n" <>
  "  \"gammaDampAU\" -> 0.01, \"lambdaCavAU\" -> 0.05, \"omegaCavAU\" -> 0.435|>;\n" <>
  "hdWL = aimH2pLChemMax[hdMaxSpec];\n" <>
  "hdC  = aimCH2pLChemMax[hdMaxSpec];\n" <>
  "<|\"EtotalMax_Ha\" -> hdC[\"EtotalMax\"],\n" <>
  "  \"NQCC_D_kHz\" -> hdC[\"NQCCDkHz\"],\n" <>
  "  \"PolaritonPhotonNumber\" -> hdC[\"nPhoton\"],\n" <>
  "  \"IQA_EnergyClosure_Ha\" -> Abs[(hdC[\"EIQA1\"] + hdC[\"EIQA2\"]) - hdC[\"EtotalMax\"]],\n" <>
  "  \"CrossStack_MaxRelDiff_30Obs\" -> Max[Abs[Values[hdWL] - Values[hdC]] / Map[Function[{v}, Max[1.0, Abs[v]]], Values[hdC]]]|>",
  9
];

eqDisplayCell = Cell[
  BoxData[
    RowBox[{
      SubscriptBox["V", "IQA"], "(", SubscriptBox["\[CapitalOmega]", "A"], ")", " ", "=", " ",
      FractionBox["1", RowBox[{"8", "\[Pi]"}]],
      RowBox[{"\[Integral]", RowBox[{
        RowBox[{"(", RowBox[{
          RowBox[{"2", " ", SubsuperscriptBox["E", "A", "nuc"], "\[CenterDot]", SubscriptBox["E", "reg,A"]}],
          "+", SuperscriptBox[RowBox[{"|", SubscriptBox["E", "reg,A"], "|"}], "2"],
          "-", RowBox[{UnderscriptBox["\[Sum]", RowBox[{"B", "\[NotEqual]", "A"}]], SuperscriptBox[RowBox[{"|", SubsuperscriptBox["E", "B", "nuc"], "|"}], "2"]}],
          "+", RowBox[{UnderscriptBox["\[Sum]", "\[Nu]"], SubscriptBox["\[Lambda]", "\[Nu]"], SuperscriptBox[RowBox[{"|", SubscriptBox["E", "\[Nu]"], "|"}], "2"]}]}], ")"}],
        SuperscriptBox["d", "3"], "r"
      }]}]
    }]
  ],
  "DisplayFormula"
];

nbExpr = Notebook[{
  Cell["AIM Triple-Stack Verified Reference Notebook", "Title", CellTags -> "AIM_Top"],
  Cell["Generated and evaluated out-of-source in the CMake build directory from CONVENTIONS.md, aim.h / aim.c (ISO C17 + OpenMP + native OS threads), AIM.wl (WL15 Native), and AIMC.wl (WL15 ForeignFunctionLoad).", "Subtitle"],
  Cell["1. Initialization & ForeignFunctionLoad Binding", "Section", CellTags -> "Sec_Init"],
  cell1,
  Cell["2. Authoritative Conventions Contract (aim.conventions.v1)", "Section", CellTags -> "Sec_Conventions"],
  eqDisplayCell,
  cell2,
  Cell["3. 50-Digit Boys Oracle vs ISO C17 Kernel", "Section", CellTags -> "Sec_Boys"],
  cell3,
  Cell["4. Zero-Flux Basin & 3D Punctured-Maxwell IQA Parity (Serial == OpenMP == OS Threads == WL15)", "Section", CellTags -> "Sec_IQA"],
  cell4,
  Cell["5. Axial Electron Density Profile Across Stacks", "Section", CellTags -> "Sec_Plot"],
  cell5,
  Cell["6. Periodic Crystals: Symmetry-Guaranteed Zero-Flux Surfaces, Torus Euler = 0, & Symmetry == C1", "Section", CellTags -> "Sec_Crystals"],
  cell6,
  Cell["7. G_{4+M_F,4+M_F,0|M_B,M_B} Schwinger-Bader Horizon, Isomorphic 3x3 Dyadics, & Covariant Dipoles", "Section", CellTags -> "Sec_GA44"],
  cell7,
  Cell["8. Zero-ODE Variational IAS, Bounded-Ball Gauss-Maxwell Flux, & 3D Lyapunov DAG", "Section", CellTags -> "Sec_ZeroODE"],
  cell8,
  Cell["9. 15-Rung L_chem Summit Model for H2+ & HD+ (v1.5.0)", "Section", CellTags -> "Sec_LChemMax"],
  cell9
},
  WindowTitle -> "AIM Triple-Stack Verified Notebook"
];

If[!DirectoryQ[DirectoryName[nbOut]],
  CreateDirectory[DirectoryName[nbOut], CreateIntermediateDirectories -> True]
];
Export[nbOut, nbExpr, "NB"];
WriteString["stdout", "WROTE evaluated out-of-source notebook: " <> nbOut <> "\n"];
Exit[0];
