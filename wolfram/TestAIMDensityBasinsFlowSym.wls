#!/usr/bin/env wolframscript
(* Copyright (C) 2026 Eric Brown *)
(* Focused FFI test for the additive BK signed-coordinate symmetry wrapper. *)

args = If[Length[$ScriptCommandLine] >= 2, Rest[$ScriptCommandLine],
  Replace[$CommandLine, {___, "-script", _, rest___} :> {rest}]];
srcDir = args[[1]];
libPath = args[[2]];
Get[FileNameJoin[{srcDir, "wolfram", "AIMC.wl"}]];

assertTrue[cond_, msg_String] := If[!TrueQ[cond],
  WriteString["stderr", "FAIL: " <> msg <> "\n"];
  Exit[1]
];

loadInfo = aimCLoadLibrary[libPath];
assertTrue[AssociationQ[loadInfo] && loadInfo["status"] === "loaded", "load libaim without eager optional-symbol binding"];

(* A normalized, homonuclear two-centre 1s model centered on the origin. *)
rDist = 2.0;
alpha = 0.65;
overlap = Exp[-0.5 alpha rDist^2];
cMO = 1.0/Sqrt[2.0 (1.0 + overlap)];
spec = <|
  "atomicZ" -> {1.0, 1.0},
  "atomXYZ" -> {{0.0, 0.0, -rDist/2.0}, {0.0, 0.0, rDist/2.0}},
  "shells" -> {
    <|"atom" -> 1, "l" -> 0, "exponents" -> {alpha}, "coeffs" -> {1.0}|>,
    <|"atom" -> 2, "l" -> 0, "exponents" -> {alpha}, "coeffs" -> {1.0}|>
  },
  "cart" -> 0, "coeffsAreNorm" -> 1, "noOcc" -> {1.0}, "noC" -> {{cMO, cMO}}
|>;

c1 = aimCIntegrateDensityBasinsFlowSym[spec, "C1", 4, 2, $ProcessorCount];
maximal = aimCIntegrateDensityBasinsFlowSym[spec, "MAXIMAL", 4, 2, $ProcessorCount];
assertTrue[AssociationQ[c1] && AssociationQ[maximal],
  "C1 and MAXIMAL calls return reports: " <> ToString[InputForm[{c1, maximal}]]];
assertTrue[c1["status"] === 0 && maximal["status"] === 0,
  "tiny symmetric H2+ BK integrals converge: " <> ToString[InputForm[{c1["status"], maximal["status"]}]]];
assertTrue[Length[c1["basins"]] == 2 && Length[maximal["basins"]] == 2 &&
    c1["report"]["search"]["euler"] == 1 && maximal["report"]["search"]["euler"] == 1,
  "decoded basin rows and nested critical-point report match the C struct layout"];
assertTrue[c1["nUniqueComputed"] == 2 && maximal["nUniqueComputed"] == 1,
  "C1 starts two representative integrations and MAXIMAL projects the exact mirror pair"];
assertTrue[AllTrue[Join[c1["basins"], maximal["basins"]],
    AssociationQ[#] && #["converged"] && #["launchSamplesPassed"] &],
  "all returned representative and projected rows carry converged, launch-passed output"];
assertTrue[Count[c1["basins"], row_ /; row["nStreams"] > 0] == 2 &&
    Count[maximal["basins"], row_ /; row["nStreams"] > 0] == 1 &&
    Count[maximal["basins"], row_ /; row["nStreams"] == 0] == 1,
  "decoded stream counts distinguish one computed representative from its projected partner: " <>
    ToString[InputForm[{c1["nUniqueComputed"], Lookup[c1["basins"], "nStreams"],
      maximal["nUniqueComputed"], Lookup[maximal["basins"], "nStreams"]}]]];
assertTrue[Max[Abs[maximal["basins"][[1]]["estimatedError"] -
        maximal["basins"][[2]]["estimatedError"]]] == 0.0 &&
    Abs[maximal["report"]["closureResidual"]] < 2.*^-4 &&
    Abs[maximal["report"]["closureResidual"] - c1["report"]["closureResidual"]] < 2.*^-4,
  "projected errors are inherited and raw population closure agrees between modes"];
assertTrue[StringQ[maximal["projectedPartnerDiagnosticsNote"]] &&
    FailureQ[aimCIntegrateDensityBasinsFlowSym[spec, "INVALID", 4, 2, $ProcessorCount]],
  "wrapper reports diagnostic inheritance and rejects an unknown symmetry mode"];

WriteString["stdout", "PASS: Wolfram FFI BK density-flow symmetry wrapper\n"];
