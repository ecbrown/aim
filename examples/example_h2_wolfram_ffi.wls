#!/usr/bin/env wolframscript
(* Copyright (C) 2026 Eric Brown *)
(*
 * example_h2_wolfram_ffi.wls — Official WL15 Native + WL15 Calling C17 Example
 *
 * Demonstrates running AIM in both Stack 2 (pure Wolfram Language 15 mathematical
 * reference) and Stack 3 (Wolfram Language 15 calling ISO C17 libaim via
 * ForeignFunctionLoad across OpenMP and native OS threads).
 *)

args = If[Length[$ScriptCommandLine] >= 2, Rest[$ScriptCommandLine], Replace[$CommandLine, {___, "-script", _, rest___} :> {rest}]];
srcDir  = If[Length[args] >= 1, args[[1]], DirectoryName[DirectoryName[$InputFileName]]];
libPath = If[Length[args] >= 2, args[[2]], FileNameJoin[{srcDir, "build", "libaim.so"}]];

Get[FileNameJoin[{srcDir, "wolfram", "AIM.wl"}]];
Get[FileNameJoin[{srcDir, "wolfram", "AIMC.wl"}]];
aimCLoadLibrary[libPath];

al = 0.65; rBond = 2.0;
s12 = Exp[-0.5 * al * rBond^2];
cMO = 1.0 / Sqrt[2.0 * (1.0 + s12)];
spec = <|
  "atomicZ" -> {1.0, 1.0},
  "atomXYZ" -> {{0.0, 0.0, 0.0}, {0.0, 0.0, rBond}},
  "shells" -> {
    <|"atom" -> 1, "l" -> 0, "exponents" -> {al}, "coeffs" -> {1.0}|>,
    <|"atom" -> 2, "l" -> 0, "exponents" -> {al}, "coeffs" -> {1.0}|>
  },
  "cart" -> 0,
  "coeffsAreNorm" -> 1,
  "noOcc" -> {1.0},
  "noC" -> {{cMO, cMO}}
|>;

wfnWL  = aimCreateGTOWfn[spec];
rayWL  = aimRayBasinIntegrals[wfnWL, 0, {0.6, 0.0, 0.8}, 1.*^-4, 3.*^-3, 1];
rayC   = aimCRayBasinIntegrals[spec, 0, {0.6, 0.0, 0.8}, 1.*^-4, 3.*^-3, 1];
basOMP = aimCIntegrateBasins[spec, 14, 24, 28, 1, 1, $ProcessorCount];
basOST = aimCIntegrateBasins[spec, 14, 24, 28, 1, 2, $ProcessorCount];

WriteString["stdout", StringForm[
  "AIM Triple Stack Example (H2+ at R = `` bohr):\n  |WL15 Native - C17| on one basin ray = ``\n  WL15->C17 (OMP)   = `` Ha\n  WL15->C17 (OSTh)  = `` Ha\n  Bit-identical OMP == OSTh: ``\n",
  rBond,
  ScientificForm[Max[Abs[rayWL[[1 ;; 8]] - rayC[[1 ;; 8]]]], 3],
  NumberForm[basOMP["totalEIQA"], {10, 6}],
  NumberForm[basOST["totalEIQA"], {10, 6}],
  basOMP === basOST
]];
Exit[0];
