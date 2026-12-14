#!/usr/bin/env wolframscript
(* Copyright (C) 2026 Eric Brown *)
(* TestAIMInts.wls — integrals: native Wolfram (Stack 2) against the C library through FFI (Stack 3) *)

args = If[Length[$ScriptCommandLine] >= 2, Rest[$ScriptCommandLine], Replace[$CommandLine, {___, "-script", _, rest___} :> {rest}]];
srcDir  = args[[1]];
libPath = args[[2]];

Get[FileNameJoin[{srcDir, "wolfram", "AIM.wl"}]];
Get[FileNameJoin[{srcDir, "wolfram", "AIMInts.wl"}]];
Get[FileNameJoin[{srcDir, "wolfram", "AIMIntsC.wl"}]];
aimCIntsLoad[libPath];

failures = 0;
check[name_String, err_, tol_] := Module[{ok = TrueQ[NumericQ[err] && err <= tol]},
  Print["  ", name, ": ", CForm[N[err]], "  (gate ", CForm[tol], ")", If[ok, "", "  FAIL"]];
  If[!ok, failures++]
];
maxd[a_, b_] := Max[Abs[Flatten[a - b]]];

makeSpec[cart_, shells_] := Module[{n},
  n = Total[Map[If[cart == 1, (#["l"] + 1) (#["l"] + 2)/2, 2 #["l"] + 1] &, shells]];
  <|"atomicZ" -> {8., 1.}, "atomXYZ" -> {{0., 0., 0.}, {1.2, 0.7, -0.5}}, "shells" -> shells, "cart" -> cart,
    "coeffsAreNorm" -> 1, "noOcc" -> {2.}, "noC" -> {UnitVector[n, 1] // N}|>
];
sh[a_, l_, e_, c_] := <|"atom" -> a, "l" -> l, "exponents" -> e, "coeffs" -> c|>;

Do[
  spec = makeSpec[cart, {sh[1, 0, {13.0, 2.4}, {0.4, 0.7}], sh[1, 2, {0.9}, {1.0}], sh[2, 0, {0.6}, {1.0}],
     sh[2, 1, {1.1}, {1.0}]}];
  aux = makeSpec[cart, {sh[1, 0, {9.0}, {1.0}], sh[1, 0, {1.3}, {1.0}], sh[1, 1, {1.5}, {1.0}],
     sh[1, 2, {1.7}, {1.0}], sh[2, 0, {1.1}, {1.0}]}];
  wfn = aimCreateGTOWfn[spec];
  auxWfn = aimCreateGTOWfn[aux];
  n = wfn["nao"];
  Print["cart = ", cart, ", nao = ", n];
  w1 = aimIntsInt1e[wfn];
  c1 = aimCIntsInt1e[spec];
  Do[check[key <> " native vs C", maxd[w1[key], c1[key]], 1.*^-11], {key, {"S", "T", "Vnuc"}}];
  eri = aimIntsERIDense[wfn];
  full = aimCIntsERIFull[spec, 2];
  check["ERI native vs aim_md_int2e_full", maxd[eri, full], 1.*^-11];
  dense = aimCIntsERIDense[spec, 0., 2];
  check["aim_ints_eri_dense(tau = 0) vs int2e_full", maxd[dense["eri"], full], 0.];
  screened = aimCIntsERIDense[spec, 1.*^-9, 2];
  check["screened (tau = 1e-9) vs native", maxd[screened["eri"], eri], 2.*^-9];
  check["quartet count", Abs[screened["stats"]["nQuartets"] - 55], 0];
  info = aimCIntsShells[spec];
  check["shell AO lists cover the basis", Total[Abs[Sort[Flatten[Map[#["ao"] &, info["shells"]]]] - Range[n]]], 0];
  aos = Map[#["ao"] &, info["shells"]];
  quartet = {2, 4, 3, 2};
  check["aim_ints_eri_shells vs native",
    maxd[aimCIntsERIShells[spec, quartet], eri[[aos[[2]], aos[[4]], aos[[3]], aos[[2]]]]], 1.*^-11];
  q = aimCIntsSchwarz[spec];
  qNative = Table[Sqrt[Max[Table[Abs[eri[[i, j, i, j]]], {i, aos[[a]]}, {j, aos[[b]]}]]], {a, Length[aos]}, {b, Length[aos]}];
  check["Schwarz factors native vs C", maxd[q, qNative], 1.*^-11];
  dms = {Table[N[Cos[0.7 i + 1.3 j]], {i, n}, {j, n}], Table[N[1/(1 + Abs[i - j])], {i, n}, {j, n}]};
  jk = aimIntsJK[eri, dms];
  cjk = aimCIntsJK[spec, dms, 0., 2];
  check["J native vs C", maxd[jk["J"], cjk["J"]], 1.*^-10];
  check["K native vs C", maxd[jk["K"], cjk["K"]], 1.*^-10];
  check["(P|Q) native vs C", maxd[aimInts2C[auxWfn], aimCInts2C[aux]], 1.*^-11];
  check["(mn|P) native vs C", maxd[aimInts3C[wfn, auxWfn], aimCInts3C[spec, aux, 2]], 1.*^-11];
  fit = aimIntsDensityFit[wfn, auxWfn, 1.*^-12];
  cfit = aimCIntsDensityFit[spec, aux, 1.*^-12, dms, 2];
  check["DF kept functions", Abs[fit["nFit"] - cfit["nFit"]], 0];
  check["DF residual native vs C", maxd[fit["residual"], cfit["residual"]], 1.*^-9];
  b = fit["B"];
  jFit = Map[Function[{d}, Table[b[[m, k]] . Total[b d, 2], {m, n}, {k, n}]], dms];
  kFit = Map[Function[{d}, Table[Total[Table[b[[m, All, p]] . d . b[[k, All, p]], {p, fit["nFit"]}]], {m, n}, {k, n}]], dms];
  check["DF J native vs C", maxd[jFit, cfit["J"]], 1.*^-9];
  check["DF K native vs C", maxd[kFit, cfit["K"]], 1.*^-9],
  {cart, {0, 1}}
];

Print["Boys function (spec with i shells for m <= 24)"];
iSpec = makeSpec[0, {sh[1, 6, {1.0}, {1.0}]}];
boysErr = Max[Table[
  exact = Table[N[Hypergeometric1F1[m + 1/2, m + 3/2, -SetPrecision[t, 50]]/(2 m + 1), 30], {m, 0, 24}];
  Max[Abs[(aimCIntsBoys[iSpec, 24, t] - exact)/exact]],
  {t, {0., 1.*^-9, 0.05, 0.35000001, 7.77, 18., 35.949, 35.95, 36., 47.3, 62., 200.}}]];
check["relative error against 50-digit Hypergeometric1F1", boysErr, 1.*^-14];

nativeErr = Max[Table[
  exact = Table[N[Hypergeometric1F1[m + 1/2, m + 3/2, -t]/(2 m + 1), 30], {m, 0, 24}];
  Max[Abs[(First[aimBoysBatch[24, {N[t]}]] - exact)/exact]],
  {t, {36, 61, 62, 63, 70, 119, 121}}]];
check["native aimBoysBatch, m <= 24 around the former seam at 62", nativeErr, 1.*^-13];

Print["Geometry-only HF SCF Auto mode through C (not mirrored natively); PySCF values in the same basis"];
h2AutoEnergy = aimCIntsFromGeometry[{1., 1.}, {{0, 0, -0.7}, {0, 0, 0.7}}];
check["H2 RHF Auto", Abs[h2AutoEnergy - (-1.1323637030582923)], 1.*^-9];
check["Li ROHF Auto", Abs[aimCIntsFromGeometry[{3.}, {{0, 0, 0}}] - (-7.190799611564307)], 1.*^-9];

(* optional third argument: an external provider library, held to the native results *)
If[Length[args] >= 3,
  spec = makeSpec[0, {sh[1, 0, {13.0, 2.4}, {0.4, 0.7}], sh[1, 2, {0.9}, {1.0}], sh[2, 0, {0.6}, {1.0}], sh[2, 1, {1.1}, {1.0}]}];
  wfn = aimCreateGTOWfn[spec];
  pr = aimCIntsProvider[spec, args[[3]]];
  If[!AssociationQ[pr], Print["  provider failed: ", pr]; failures++,
    Print["provider ", pr["name"], " through FFI against native Wolfram"];
    w1 = aimIntsInt1e[wfn];
    Do[check[key <> " native vs provider", maxd[w1[key], pr[key]], 1.*^-11], {key, {"S", "T", "Vnuc"}}];
    check["ERI native vs provider", maxd[aimIntsERIDense[wfn], pr["eri"]], 1.*^-11]]];
check["statistics name the internal engine",
  If[aimCIntsERIDense[makeSpec[0, {sh[1, 0, {1.0}, {1.0}]}], 0., 1]["stats"]["provider"] === "internal", 0, 1], 0];

If[failures > 0, Print["TestAIMInts: ", failures, " FAILURES"]; Exit[1]];
Print["TestAIMInts: all gates passed"];
Exit[0];
