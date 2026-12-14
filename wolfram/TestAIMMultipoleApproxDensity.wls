#!/usr/bin/env wolframscript
(* Copyright (C) 2026 Eric Brown *)
(* TestAIMMultipoleApproxDensity.wls - the native Wolfram multipole approximate density of a density (AIM.wl) against libaim called through AIMC.wl.

   aimMultipoleApproxDensityBuild and aimMultipoleApproxDensityEval compute the multipole approximate density from the definitions in include/aim.h: the real solid
   harmonics from the recurrence for r^l P_l^m / sin^m as symbolic polynomials, their derivatives by D, each cubic
   spline as the solution of the linear system of its own conditions, the density from the native evaluator of
   aimEvalDensityBatch. libaim builds and evaluates the same multipole approximate density in C, with the harmonics as sparse tables,
   the splines by the tridiagonal system of the slopes and the density from its own code. The test compares the two,
   from the density of a water-like model (three centers, s and p Cartesian shells, five occupied natural orbitals)
   at lmax 0, 1 and 2: the value, the gradient and the Hessian at 25 points, each to a relative tolerance of 1e-9 of
   the largest entry in its row (the splines are solved in two ways and the density in two, and the tail of the
   profile is an exponential extrapolation; the differences seen are 5e-15, 9e-13 and 3e-11). The largest differences
   are printed at the end.

   Checks of the native multipole approximate density alone: the harmonics are orthonormal on the angular rule of the build (to rounding)
   and equal the known forms of l = 1 and 2; a multipole approximate density of a one-center density with angular content up to l = 2
   reproduces it, with lmax 2, to the accuracy of the radial splines, and with lmax 0 does not.

   The nodes follow the C rules on both sides: the last shell on the face of the box at most, a finer ratio where the
   box holds fewer than six shells at the given one, a Failure for a box that does not reach twice the innermost
   radius, for a density that is not positive at a center, and for more than 4000 nodes.

   The multipole-approximate-density-seeded search is called through the bridge (aimCSearchCriticalPointsMultipoleApproxDensity; the search has no native
   mirror, as the exact search has none): it lists the points of the exact search through the bridge, its report adds
   up, and a floor that cuts the bond point of H2 sends it back to the exact search, whose points it returns.

   Invalid input gives a Failure on both sides: lmax 9, a ratio outside (1, 4], a non-positive floor or margin. *)

args = If[Length[$ScriptCommandLine] >= 2, Rest[$ScriptCommandLine],
  Replace[$CommandLine, {___, "-script", _, rest___} :> {rest}]];
srcDir = args[[1]];
libPath = args[[2]];

Get[FileNameJoin[{srcDir, "wolfram", "AIM.wl"}]];
Get[FileNameJoin[{srcDir, "wolfram", "AIMC.wl"}]];

SetAttributes[assertTrue, HoldRest];
assertTrue[cond_, msg_] := If[!TrueQ[cond],
  WriteString["stderr", "FAIL: " <> msg <> "\n"];
  Exit[1]
];

loadInfo = aimCLoadLibrary[libPath];
assertTrue[AssociationQ[loadInfo] && loadInfo["status"] === "loaded", "ForeignFunctionLoad libaim"];

(* ------------------------------------------------------------------------------------------------------------ *)
(* 1. The harmonics: orthonormal on the rule, and the known forms of degrees 1 and 2                              *)
(* ------------------------------------------------------------------------------------------------------------ *)

{rdirs, rwts} = AIM`Private`aimMultipoleApproxDensityAngular[2, False];
assertTrue[Abs[Total[rwts] - 4. Pi] < 1.*^-13, "the weights of the angular rule sum to 4 Pi"];
harmonics = AIM`Private`aimMultipoleApproxDensityHarmonics[2];
assertTrue[Length[harmonics] == 9, "nine harmonics up to l = 2"];
sMatrix = Table[harmonics[[k, 1]] @@ # & /@ rdirs, {k, 9}];
gram = Table[rwts . (sMatrix[[i]] sMatrix[[j]]), {i, 9}, {j, 9}];
assertTrue[Max[Abs[gram - IdentityMatrix[9]]] < 1.*^-13, "the real harmonics are orthonormal on the rule: " <> ToString[Max[Abs[gram - IdentityMatrix[9]]]]];
xt = {0.3, -0.5, 0.7};
(* index l^2 + l + m: (0,0) (1,-1) (1,0) (1,1) (2,-2) (2,-1) (2,0) (2,1) (2,2) *)
assertTrue[Abs[harmonics[[1, 1]] @@ xt - 1./Sqrt[4. Pi]] < 1.*^-15, "S_00"];
assertTrue[Abs[harmonics[[2, 1]] @@ xt - Sqrt[3./(4. Pi)] xt[[2]]] < 1.*^-15 &&
    Abs[harmonics[[3, 1]] @@ xt - Sqrt[3./(4. Pi)] xt[[3]]] < 1.*^-15 &&
    Abs[harmonics[[4, 1]] @@ xt - Sqrt[3./(4. Pi)] xt[[1]]] < 1.*^-15, "S_1m are sqrt(3/4 pi) (y, z, x)"];
r2 = xt . xt;
assertTrue[Abs[harmonics[[7, 1]] @@ xt - Sqrt[5./(16. Pi)] (3. xt[[3]]^2 - r2)] < 1.*^-14 &&
    Abs[harmonics[[9, 1]] @@ xt - Sqrt[15./(16. Pi)] (xt[[1]]^2 - xt[[2]]^2)] < 1.*^-14 &&
    Abs[harmonics[[5, 1]] @@ xt - Sqrt[15./(4. Pi)] xt[[1]] xt[[2]]] < 1.*^-14, "S_20, S_22, S_2-2"];

(* ------------------------------------------------------------------------------------------------------------ *)
(* 2. The splines: through the nodes, and the C0, C1 and C2 joins and the not-a-knot condition                    *)
(* ------------------------------------------------------------------------------------------------------------ *)

tn = {0., 1.*^-7, 3.*^-7, 9.*^-7, 3.*^-6, 1.2*^-5, 4.*^-5, 2.*^-4, 1.*^-3, 5.*^-3, 3.*^-2, 0.2, 1.1, 6.};
yn = Sin[3. Sqrt[tn]] + Exp[-tn];
sp = AIM`Private`aimMultipoleApproxDensitySpline[tn, yn];
assertTrue[Length[sp] == Length[tn], "one row per node"];
splineValue[k_, tt_] := sp[[k, 1]] + (tt - tn[[k]]) (sp[[k, 2]] + (tt - tn[[k]]) (sp[[k, 3]] + (tt - tn[[k]]) sp[[k, 4]]));
assertTrue[Max[Table[Abs[splineValue[k, tn[[k + 1]]] - yn[[k + 1]]], {k, Length[tn] - 1}]] < 1.*^-11, "the spline passes through its nodes"];
joins = Table[
  With[{h = tn[[k + 1]] - tn[[k]]},
    {Abs[sp[[k, 2]] + h (2 sp[[k, 3]] + 3 h sp[[k, 4]]) - sp[[k + 1, 2]]]/(1. + Abs[sp[[k + 1, 2]]]),
     Abs[2 sp[[k, 3]] + 6 h sp[[k, 4]] - 2 sp[[k + 1, 3]]]/(1. + Abs[sp[[k + 1, 3]]])}],
  {k, Length[tn] - 2}];
assertTrue[Max[joins] < 1.*^-8, "the first and second derivatives join: " <> ToString[Max[joins]]];
assertTrue[Abs[sp[[1, 4]] - sp[[2, 4]]]/(1. + Abs[sp[[2, 4]]]) < 1.*^-8 &&
    Abs[sp[[-3, 4]] - sp[[-2, 4]]]/(1. + Abs[sp[[-2, 4]]]) < 1.*^-8, "not-a-knot: the third derivative is continuous at the second and last but one nodes"];

(* ------------------------------------------------------------------------------------------------------------ *)
(* 3. A one-center density with angular content up to l = 2, evaluated by the native multipole approximate density                       *)
(* ------------------------------------------------------------------------------------------------------------ *)

(* p_x, p_y, p_z and s Cartesian shells, natural orbitals mixing them: the density has l <= 2 at one center *)
oneCenter = <|"atomicZ" -> {6.}, "atomXYZ" -> {{0., 0., 0.}},
  "shells" -> {<|"atom" -> 1, "l" -> 0, "exponents" -> {0.9}, "coeffs" -> {1.}|>,
    <|"atom" -> 1, "l" -> 1, "exponents" -> {0.9}, "coeffs" -> {1.}|>},
  "cart" -> 1, "coeffsAreNorm" -> 1, "noOcc" -> {1., 0.7, 0.5},
  "noC" -> {{0.9, 0.2, 0.1, 0.3}, {0.1, 0.5, -0.4, 0.2}, {0.2, -0.3, 0.1, 0.6}}|>;
oneWfn = aimCreateGTOWfn[oneCenter];
checkPts = Table[With[{r = 0.2 + 0.35 k, u = Sin[1.7 k], ph = 2.3 k}, {r Sqrt[1 - u^2] Cos[ph], r Sqrt[1 - u^2] Sin[ph], r u}], {k, 10}];
exactOne = aimEvalDensityBatch[oneWfn, checkPts, 0, 0][[All, "rho"]];
errs = Table[Max[Abs[exactOne - aimMultipoleApproxDensityEval[aimMultipoleApproxDensityBuild[oneCenter, lmax], checkPts, 0][[All, "rho"]]]], {lmax, 0, 2}];
assertTrue[errs[[3]] < 1.*^-3 Max[exactOne] && errs[[1]] > 1.*^-2 Max[exactOne],
  "one center: lmax 2 reproduces a density of degree 2, lmax 0 does not: " <> ToString[errs]];

(* ------------------------------------------------------------------------------------------------------------ *)
(* 4. The native multipole approximate density against C, from a water-like density                                                      *)
(* ------------------------------------------------------------------------------------------------------------ *)

water = <|"atomicZ" -> {8., 1., 1.},
  "atomXYZ" -> {{0., 0., 0.2217}, {0., 1.4309, -0.8865}, {0., -1.4309, -0.8865}},
  "shells" -> {
    <|"atom" -> 1, "l" -> 0, "exponents" -> {130.7093, 23.80886, 6.443608}, "coeffs" -> {0.154329, 0.535328, 0.444635}|>,
    <|"atom" -> 1, "l" -> 0, "exponents" -> {5.033151, 1.169596, 0.380389}, "coeffs" -> {-0.0999672, 0.399513, 0.700115}|>,
    <|"atom" -> 1, "l" -> 1, "exponents" -> {5.033151, 1.169596, 0.380389}, "coeffs" -> {0.155916, 0.607684, 0.391957}|>,
    <|"atom" -> 2, "l" -> 0, "exponents" -> {3.425251, 0.6239137, 0.1688554}, "coeffs" -> {0.154329, 0.535328, 0.444635}|>,
    <|"atom" -> 3, "l" -> 0, "exponents" -> {3.425251, 0.6239137, 0.1688554}, "coeffs" -> {0.154329, 0.535328, 0.444635}|>},
  "cart" -> 1, "coeffsAreNorm" -> 1, "noOcc" -> {2., 2., 2., 2., 2.},
  "noC" -> {{0.99, 0.02, 0., 0., 0., 0.002, 0.002},
    {-0.23, 0.84, 0., 0., 0.10, 0.14, 0.14},
    {0., 0., 0., 0.64, 0., 0.50, -0.50},
    {0.12, -0.55, 0., 0., 0.76, -0.27, -0.27},
    {0., 0., 1., 0., 0., 0., 0.}}|>;

(* 25 points: near each center, between them, and out to 7 bohr *)
waterPts = Join[
  {{0., 0., 0.2217}, {0., 0.3, 0.1}, {0., 0., 1.5}, {0.2, 0.1, -0.3}, {0., 1.4309, -0.8865}, {0., 1.0, -0.6},
   {0., -1.1, -0.7}, {0.5, 0.6, -0.4}, {0., 0., -0.9}, {1.0, 0., 0.5}, {0., 2.5, -0.9}, {-0.6, -2.0, 0.3},
   {0., 0., 3.0}, {2.5, 1.0, -1.0}, {0., -4.0, 1.0}, {3.0, 3.0, 3.0}, {-5.0, 0.5, 1.0}, {0., 0., -5.0}},
  Table[With[{r = 0.4 + 0.9 k, u = Sin[2.1 k], ph = 1.3 k}, {r Sqrt[1 - u^2] Cos[ph], r Sqrt[1 - u^2] Sin[ph], r u}], {k, 7}]];

maxAbsDiff = <|"rho" -> 0., "grad" -> 0., "hess" -> 0.|>;
maxRelDiff = <|"rho" -> 0., "grad" -> 0., "hess" -> 0.|>;
Do[
  nat = aimMultipoleApproxDensityEval[aimMultipoleApproxDensityBuild[water, lmax], waterPts, 2];
  cc = aimCMultipoleApproxDensityEval[water, lmax, waterPts, 2];
  assertTrue[ListQ[nat] && ListQ[cc] && Length[nat] == Length[waterPts] && Length[cc] == Length[waterPts],
    "lmax " <> ToString[lmax] <> ": both sides must give a list of results: " <> ToString[{Head[nat], Head[cc]}]];
  Do[
    With[{a = nat[[i, key]], b = cc[[i, key]]},
      Module[{scale = Max[Abs[Flatten[{b}]]], d = Max[Abs[Flatten[{a - b}]]]},
        maxAbsDiff[key] = Max[maxAbsDiff[key], d];
        maxRelDiff[key] = Max[maxRelDiff[key], If[scale > 0, d/scale, d]];
        assertTrue[d <= 1.*^-9 scale + 1.*^-300,
          "lmax " <> ToString[lmax] <> ", point " <> ToString[i] <> ", " <> key <> ": native " <> ToString[InputForm[a]] <>
            ", C " <> ToString[InputForm[b]]]]],
    {i, Length[waterPts]}, {key, {"rho", "grad", "hess"}}],
  {lmax, {0, 1, 2}}];

(* orders 0 and 1 of C give the same values and no gradient or Hessian they did not compute *)
c0 = aimCMultipoleApproxDensityEval[water, 1, Take[waterPts, 3], 0];
c1 = aimCMultipoleApproxDensityEval[water, 1, Take[waterPts, 3], 1];
c2 = aimCMultipoleApproxDensityEval[water, 1, Take[waterPts, 3], 2];
assertTrue[c0[[All, "rho"]] === c1[[All, "rho"]] && c1[[All, "rho"]] === c2[[All, "rho"]] && c1[[All, "grad"]] === c2[[All, "grad"]] &&
    MissingQ[c0[[1, "grad"]]] && MissingQ[c1[[1, "hess"]]], "orders 0, 1 and 2 of C agree and give only what they computed"];

(* the ratio of the nodes is an option on both sides *)
natR = aimMultipoleApproxDensityEval[aimMultipoleApproxDensityBuild[water, 0, 1.*^-10, 12., 1.8], Take[waterPts, 6], 2];
ccR = aimCMultipoleApproxDensityEval[water, 0, Take[waterPts, 6], 2, <|"ratio" -> 1.8|>];
assertTrue[Max[Abs[Flatten[natR[[All, "rho"]] - ccR[[All, "rho"]]]]] < 1.*^-9 Max[ccR[[All, "rho"]]], "radial ratio 1.8: native against C"];

(* a small box: fewer than six shells at the ratio, so a finer ratio, the last shell on the face; both sides alike *)
natS = aimMultipoleApproxDensityEval[aimMultipoleApproxDensityBuild[water, 0, 1.*^-10, 0.03], Take[waterPts, 10], 2];
ccS = aimCMultipoleApproxDensityEval[water, 0, Take[waterPts, 10], 2, <|"boxMargin" -> 0.03|>];
assertTrue[ListQ[natS] && ListQ[ccS] && Max[Abs[Flatten[natS[[All, "rho"]] - ccS[[All, "rho"]]]]] < 1.*^-9 Max[ccS[[All, "rho"]]] &&
    Max[Abs[Flatten[natS[[All, "grad"]] - ccS[[All, "grad"]]]]] < 1.*^-9 Max[Abs[Flatten[ccS[[All, "grad"]]]]],
  "a box margin of 0.03 bohr: native against C"];
(* the box of 12 bohr: no shell of the native multipole approximate density lies beyond the face *)
bigC = aimMultipoleApproxDensityBuild[water, 0];
assertTrue[Max[Last /@ (#["t"] & /@ bigC["atoms"])] <= 12.^2 (1 + 1.*^-12), "no shell of the native multipole approximate density lies beyond the face of the box"];

(* a box that does not reach twice the innermost radius, a ratio that needs more than 4000 nodes, and a density that
   is zero at the center: a Failure on both sides *)
assertTrue[FailureQ[aimMultipoleApproxDensityBuild[water, 0, 1.*^-10, 0.001]] && FailureQ[aimCMultipoleApproxDensityEval[water, 0, Take[waterPts, 3], 2, <|"boxMargin" -> 0.001|>]],
  "a box margin of 0.001 bohr: Failure on both sides"];
assertTrue[FailureQ[aimMultipoleApproxDensityBuild[water, 0, 1.*^-10, 12., 1.000000001]] &&
    FailureQ[aimCMultipoleApproxDensityEval[water, 0, Take[waterPts, 3], 2, <|"ratio" -> 1.000000001|>]],
  "a ratio that needs more than 4000 nodes: Failure on both sides"];
pOnly = <|"atomicZ" -> {6.}, "atomXYZ" -> {{0., 0., 0.}},
  "shells" -> {<|"atom" -> 1, "l" -> 1, "exponents" -> {1.}, "coeffs" -> {1.}|>}, "cart" -> 1, "coeffsAreNorm" -> 1,
  "noOcc" -> {2.}, "noC" -> {{1., 0., 0.}}|>;
assertTrue[FailureQ[aimMultipoleApproxDensityBuild[pOnly, 0]] && FailureQ[aimCMultipoleApproxDensityEval[pOnly, 0, {{1., 0., 0.}}, 2]],
  "a density that is zero at its center: Failure on both sides"];

(* ------------------------------------------------------------------------------------------------------------ *)
(* 5. The seeded search through the bridge                                                                        *)
(* ------------------------------------------------------------------------------------------------------------ *)

exactS = aimCSearchCriticalPoints[water, 0., 0., 0, 64, 2, $ProcessorCount];
seededS = aimCSearchCriticalPointsMultipoleApproxDensity[water, 0, 0., 0., 0, 64, 2, $ProcessorCount];
assertTrue[AssociationQ[exactS] && AssociationQ[seededS], "both searches return an Association"];
sameCPs[a_List, b_List] := Length[a] == Length[b] &&
  And @@ (Function[{p}, Count[b, q_ /; q["type"] == p["type"] && Max[Abs[q["xyz"] - p["xyz"]]] < 1.*^-4] == 1] /@ a);
cr = seededS["multipoleApproxDensity"];
assertTrue[seededS["status"] === exactS["status"] && sameCPs[seededS["criticalPoints"], exactS["criticalPoints"]] &&
    seededS["search"]["poincareHopf"] === exactS["poincareHopf"] && cr["lmax"] == 0 && cr["used"] == 1 && cr["fallback"] == 0 &&
    cr["nEvalTotal"] == cr["nEvalBuild"] + cr["nEvalValidation"] + cr["nEvalRefine"] + cr["nEvalZone"] + cr["nEvalFallback"] &&
    cr["nEvalBuild"] > 0 && cr["nCandidates"] >= 5 && cr["errorRho"] > 0.,
  "the seeded search through the bridge lists the points of the exact search: " <> ToString[InputForm[{seededS["status"], cr}]]];

(* a floor above the bond point and below the nuclei of H2: the Poincare-Hopf sum is not 1, the search falls back to the exact
   one, and returns its points (the water-like model above is a made-up density with one maximum, no bond point) *)
h2 = <|"atomicZ" -> {1., 1.}, "atomXYZ" -> {{0., 0., -0.7}, {0., 0., 0.7}},
  "shells" -> {<|"atom" -> 1, "l" -> 0, "exponents" -> {3.425251, 0.6239137, 0.1688554}, "coeffs" -> {0.154329, 0.535328, 0.444635}|>,
    <|"atom" -> 2, "l" -> 0, "exponents" -> {3.425251, 0.6239137, 0.1688554}, "coeffs" -> {0.154329, 0.535328, 0.444635}|>},
  "cart" -> 1, "coeffsAreNorm" -> 1, "noOcc" -> {2.}, "noC" -> {{0.55, 0.55}}|>;
exactH = aimCSearchCriticalPoints[h2, 0., 0., 0, 64, 2, $ProcessorCount];
seededH = aimCSearchCriticalPointsMultipoleApproxDensity[h2, 0, 0., 0., 0, 64, 2, $ProcessorCount];
assertTrue[exactH["status"] === 0 && seededH["status"] === 0 && sameCPs[seededH["criticalPoints"], exactH["criticalPoints"]] &&
    Length[exactH["criticalPoints"]] == 3, "H2: the seeded search lists the two nuclei and the bond point of the exact search: " <>
    ToString[InputForm[{exactH["status"], seededH["status"], Length[exactH["criticalPoints"]]}]]];
bcpMax = Max[#["rho"] & /@ Select[exactH["criticalPoints"], #["type"] == 2 &]];
attMin = Min[#["rho"] & /@ Select[exactH["criticalPoints"], #["type"] == 1 &]];
assertTrue[0. < bcpMax < attMin, "H2 has a bond point of lower density than its nuclei: " <> ToString[{bcpMax, attMin}]];
flo = 1.05 bcpMax;
assertTrue[flo < attMin, "a floor between the bond point and the nuclei exists: " <> ToString[{flo, attMin}]];
exactF = aimCSearchCriticalPoints[h2, flo, 0., 0, 64, 2, $ProcessorCount];
seededF = aimCSearchCriticalPointsMultipoleApproxDensity[h2, 0, flo, 0., 0, 64, 2, $ProcessorCount];
crF = seededF["multipoleApproxDensity"];
assertTrue[exactF["status"] === -6 && seededF["status"] === -6 && crF["fallback"] == 1 && crF["fallbackReason"] == 2 && crF["used"] == 0 &&
    sameCPs[seededF["criticalPoints"], exactF["criticalPoints"]] && crF["nEvalFallback"] > 0 &&
    crF["nEvalTotal"] == crF["nEvalBuild"] + crF["nEvalValidation"] + crF["nEvalRefine"] + crF["nEvalZone"] + crF["nEvalFallback"],
  "a floor that cuts the bond point sends the search back to the exact one: " <> ToString[InputForm[{seededF["status"], crF}]]];
assertTrue[FailureQ[aimCSearchCriticalPointsMultipoleApproxDensity[water, 9, 0., 0., 0, 64, 2, $ProcessorCount]], "lmax 9: Failure from the search through the bridge"];

(* ------------------------------------------------------------------------------------------------------------ *)
(* 6. Invalid input is a Failure on both sides                                                                    *)
(* ------------------------------------------------------------------------------------------------------------ *)

assertTrue[FailureQ[aimMultipoleApproxDensityBuild[water, 9]] && FailureQ[aimCMultipoleApproxDensityEval[water, 9, waterPts, 2]],
  "lmax 9: Failure on both sides"];
assertTrue[FailureQ[aimMultipoleApproxDensityBuild[water, 0, 1.*^-10, 12., 0.5]] && FailureQ[aimCMultipoleApproxDensityEval[water, 0, waterPts, 2, <|"ratio" -> 5.|>]],
  "a radial ratio outside (1, 4]: Failure on both sides"];
assertTrue[FailureQ[aimMultipoleApproxDensityBuild[water, 0, -1., 12.]], "a negative floor: Failure (native)"];
assertTrue[FailureQ[aimCMultipoleApproxDensityEval[water, 0, waterPts, 3]], "derivative order 3: Failure (bridge)"];
cBad = aimCMultipoleApproxDensityEval[water, 9, waterPts, 2];
assertTrue[MemberQ[{"InvalidMultipoleApproxDensityInput", "CMultipoleApproxDensityBuildError"}, cBad[[1]]], "lmax 9 gives a tagged Failure from the bridge or from C"];

WriteString["stdout", "multipole approximate density: native and C agree; largest differences, absolute and relative to the largest entry of the row: ",
  ToString[InputForm[maxAbsDiff]], ", ", ToString[InputForm[maxRelDiff]], "\n"];
