#!/usr/bin/env wolframscript
(* Copyright (C) 2026 Eric Brown *)
(* TestAIMStateChecks.wls - the native Wolfram state checks (AIM.wl) against libaim called through AIMC.wl.

   aimStateCheckRDM and aimStateCheckSpectral compute the reports of aim_state_check_rdm and
   aim_state_check_spectral from the definitions in include/aim.h with whole-matrix operations; the C functions
   use loops and no complex type. The test compares the two on the inputs of tests/test_state_checks.c and on random
   complex Hermitian, generic, unitary and Kramers-pair data. Counts and 0/1 verdicts must agree exactly; the other
   fields to 1e-14 relative, with an absolute floor where the quantity is roundoff of a sum: 1e-14 for the traces and
   a quarter of the library's own roundoff bound (residual_bound) for the rebuild residuals, which the two stacks
   compute in different orders (Wolfram with matrix products, C with plain loops), and for the unperturbed random
   cases D is built by a third route, a sum of outer products. The largest difference per field is printed at the end.

   Invalid input must give a Failure on both sides. The wrapper passes to C everything that C can judge (a form, a
   tolerance, a support larger than n, null weights with a positive count, and NaN or Inf entries, which the wrapper
   writes as NaN and Inf bit patterns), and then the Failure must carry the C status code -1. Array sizes that C cannot
   see are refused by the wrapper before the call.

   Exact ties (a difference equal to the tolerance, an occupation equal to the bound) test the comparison operators;
   Wolfram's own LessEqual, Greater and Equal ignore the last bits of approximate numbers, so the native functions use
   Sign[a - b] for every verdict.

   The selected-state accessor is tested on four-component WFX fixtures against the matrix this script parses from
   the same text.

   aimStateCheckSCF mirrors aim_state_check_scf in the same way, with matrix products where C builds each 1-RDM one
   row at a time. It is compared with C on the fixture of tests/test_state_checks.c, case scf (its hand-computed
   numbers, each of the four verdicts failing alone, a Kramers phase rotation of the pairs that must not matter and a
   rotation per primitive that must, exact ties), and on random data in both array forms: identical sides, sides
   rotated by random phases, and sides perturbed in one input. The differences of two nearly equal sums, which the
   two stacks add in different orders, get absolute floors; every count and verdict must agree exactly. *)

args = If[Length[$ScriptCommandLine] >= 2, Rest[$ScriptCommandLine],
  Replace[$CommandLine, {___, "-script", _, rest___} :> {rest}]];
srcDir = args[[1]];
libPath = args[[2]];

Get[FileNameJoin[{srcDir, "wolfram", "AIM.wl"}]];
Get[FileNameJoin[{srcDir, "wolfram", "AIMC.wl"}]];

tempFiles = {};
cleanupTempFiles[] := (Scan[If[FileExistsQ[#], DeleteFile[#]] &, tempFiles]; tempFiles = {});

(* the message is built only when the check fails *)
SetAttributes[assertTrue, HoldRest];
assertTrue[cond_, msg_] := If[!TrueQ[cond],
  WriteString["stderr", "FAIL: " <> msg <> "\n"];
  cleanupTempFiles[];
  Exit[1]
];

loadInfo = aimCLoadLibrary[libPath];
assertTrue[AssociationQ[loadInfo] && loadInfo["status"] === "loaded", "ForeignFunctionLoad libaim"];

(* ------------------------------------------------------------------------------------------------------------ *)
(* Report fields, in the order of the C structs in include/aim.h                                               *)
(* ------------------------------------------------------------------------------------------------------------ *)

rdmIntFields = {"n_spinors", "matches", "control_supplied", "control_rejected"};
rdmRealFields = {"max_abs_difference", "control_max_abs_difference", "wfx_hermiticity", "native_hermiticity",
  "wfx_trace_re", "wfx_trace_im", "native_trace_re", "native_trace_im"};
spectralIntFields = {"n_negative_occupations", "occupations_admissible", "within_bound", "n_negative_weights"};
spectralRealFields = {"occupation_min", "occupation_max", "negative_occupation_l1", "residual_max",
  "residual_frobenius", "residual_bound", "negative_weight_sum"};

(* sums of terms of either sign get an absolute floor of 1e-14; the rebuild residuals, which are roundoff of sums,
   one of a quarter of the C report's own bound 100 eps n max(1, max|D|) *)
absoluteFloor[f_, cc_] := Which[
  MemberQ[{"wfx_trace_re", "wfx_trace_im", "native_trace_re", "native_trace_im"}, f], 1.*^-14,
  MemberQ[{"residual_max", "residual_frobenius"}, f], cc["residual_bound"]/4,
  True, 0.];
relativeTolerance = 1.*^-14;

(* SameQ and Equal let approximate numbers differ in their last bits; x - y is exactly zero only for equal doubles *)
sameDouble[x_, y_] := Head[x] === Real && Head[y] === Real && x - y === 0.;

maxAbsDiff = <||>;
maxRelDiff = <||>;
nCompared = 0;
(* The relative difference of a residual is taken against the larger of its value and the unit roundoff scale
   n eps max(1, max|D|) = residual_bound/100: a residual of 1e-16 in one stack and 0 in the other is not a large
   relative difference but the roundoff of two routes. The same goes for a field that has its own floor (the SCF
   check's differences of two nearly equal sums): the relative difference is taken against the larger of its value and
   that floor. *)
trackField[f_, a_, b_, cc_, floors_Association: <||>] := Module[{d = Abs[a - b], scale},
  scale = Which[MemberQ[{"residual_max", "residual_frobenius"}, f], cc["residual_bound"]/100.,
    KeyExistsQ[floors, f], floors[f], True, $MinMachineNumber];
  maxAbsDiff[f] = Max[Lookup[maxAbsDiff, f, 0.], d];
  maxRelDiff[f] = Max[Lookup[maxRelDiff, f, 0.], If[d == 0., 0., d/Max[Abs[b], scale]]]
];

(* Both reports: the same keys in the order of the C struct, equal integers, and real fields within the tolerance.
   floors, if given, replaces the absolute floor of the fields that it names. *)
agree[label_String, nat_, cc_, intFields_List, realFields_List, floors_Association: <||>] := (
  assertTrue[AssociationQ[nat] && AssociationQ[cc],
    label <> ": both sides must give a report: " <> ToString[InputForm[{nat, cc}]]];
  assertTrue[Keys[nat] === Join[intFields, realFields] && Keys[cc] === Keys[nat],
    label <> ": report keys in the order of the C struct: " <> ToString[InputForm[{Keys[nat], Keys[cc]}]]];
  Do[
    assertTrue[IntegerQ[nat[f]] && IntegerQ[cc[f]] && nat[f] === cc[f],
      label <> ": " <> f <> ", native " <> ToString[nat[f]] <> ", C " <> ToString[cc[f]]],
    {f, intFields}];
  Do[
    assertTrue[Head[nat[f]] === Real && Head[cc[f]] === Real,
      label <> ": " <> f <> " must be a real on both sides: " <> ToString[InputForm[{nat[f], cc[f]}]]];
    trackField[f, nat[f], cc[f], cc, floors];
    assertTrue[Abs[nat[f] - cc[f]] <= Lookup[floors, f, absoluteFloor[f, cc]] + relativeTolerance Abs[cc[f]],
      label <> ": " <> f <> ", native " <> ToString[InputForm[nat[f]]] <> ", C " <> ToString[InputForm[cc[f]]]],
    {f, realFields}];
  nCompared++;
);

rdmBoth[label_String, n_, wRe_, wIm_, form_, nRe_, nIm_, cRe_, cIm_, tol_] := Module[{nat, cc},
  nat = aimStateCheckRDM[n, wRe, wIm, form, nRe, nIm, cRe, cIm, tol];
  cc = aimCStateCheckRDM[n, wRe, wIm, form, nRe, nIm, cRe, cIm, tol];
  agree[label, nat, cc, rdmIntFields, rdmRealFields];
  cc
];

spectralBoth[label_String, n_, ns_, dRe_, dIm_, vRe_, vIm_, occ_, bound_, nW_, wts_] := Module[{nat, cc},
  nat = aimStateCheckSpectral[n, ns, dRe, dIm, vRe, vIm, occ, bound, nW, wts];
  cc = aimCStateCheckSpectral[n, ns, dRe, dIm, vRe, vIm, occ, bound, nW, wts];
  agree[label, nat, cc, spectralIntFields, spectralRealFields];
  (* the bound is 100 DBL_EPSILON n max(1, max|D|), written out here once more from the header *)
  assertTrue[Abs[cc["residual_bound"]/(100. $MachineEpsilon n Max[1., Max[Abs[dRe + I dIm]]]) - 1.] < 1.*^-13,
    label <> ": the residual bound is 100 eps n max(1, max|D|): " <> ToString[InputForm[cc]]];
  cc
];

(* ------------------------------------------------------------------------------------------------------------ *)
(* 1. The inputs of tests/test_state_checks.c, case rdm                                                          *)
(* ------------------------------------------------------------------------------------------------------------ *)

(* a 2 x 2 Hermitian matrix with an imaginary off-diagonal pair, a control that differs in one element, and the
   imaginary part of the transposed (not conjugated) matrix; flat row-major lists as in C *)
cWRe = {0.5, 0.3, 0.3, 0.5}; cWIm = {0., 0.2, -0.2, 0.};
cControlRe = {0.5, 0.3, 0.3, 0.5 + 1.*^-9}; cControlIm = {0., 0.2, -0.2, 0.};
cTransposedIm = {0., -0.2, 0.2, 0.};

r = rdmBoth["spinor form with a control", 2, cWRe, cWIm, 1, cWRe, cWIm, cControlRe, cControlIm, 1.*^-12];
assertTrue[r["matches"] == 1 && r["max_abs_difference"] == 0. && r["control_supplied"] == 1 &&
    r["control_rejected"] == 1 && Abs[r["control_max_abs_difference"] - 1.*^-9] < 1.*^-15,
  "spinor form: match, control rejected: " <> ToString[InputForm[r]]];
assertTrue[r["wfx_hermiticity"] == 0. && r["native_hermiticity"] == 0. && r["wfx_trace_re"] == 1. &&
    r["wfx_trace_im"] == 0. && r["native_trace_re"] == 1. && r["native_trace_im"] == 0., "spinor form: Hermitian, traces"];

r = rdmBoth["transposed source", 2, cWRe, cWIm, 1, cWRe, cTransposedIm, None, None, 1.*^-12];
assertTrue[r["matches"] == 0 && Abs[r["max_abs_difference"] - 0.4] < 1.*^-15 && r["control_supplied"] == 0 &&
    r["control_rejected"] == 0 && r["control_max_abs_difference"] == 0.,
  "a transposed source must fail: " <> ToString[InputForm[r]]];

(* Kramers-pair form: S(i, j), i = 2p + a and j = 2q + b (0-based), is P(p, q)/2 when a == b and zero otherwise *)
pairSpinorMatrix[pm_List] := With[{n = 2 Length[pm]},
  Table[If[Mod[i, 2] == Mod[j, 2], pm[[Quotient[i, 2] + 1, Quotient[j, 2] + 1]]/2, 0.], {i, 0, n - 1}, {j, 0, n - 1}]];
(* the same pair matrix placed in the alpha-beta blocks instead, as the C test does *)
wrongBlockMatrix[pm_List] := With[{n = 2 Length[pm]},
  Table[If[Mod[i, 2] != Mod[j, 2], pm[[Quotient[i, 2] + 1, Quotient[j, 2] + 1]]/2, 0.], {i, 0, n - 1}, {j, 0, n - 1}]];

cP = {{1.9, 0.1}, {0.1, 0.1}};
cControlP = {{1.8, 0.1}, {0.1, 0.2}};
cS = pairSpinorMatrix[cP];
zero4 = ConstantArray[0., {4, 4}];
r = rdmBoth["Kramers-pair form with a control", 4, cS, zero4, 2, cP, None, cControlP, None, 1.*^-15];
assertTrue[r["matches"] == 1 && r["max_abs_difference"] == 0. && r["control_rejected"] == 1 &&
    Abs[r["control_max_abs_difference"] - 0.05] < 1.*^-14,
  "Kramers-pair form: expansion matches, control rejected: " <> ToString[InputForm[r]]];
assertTrue[Abs[r["native_trace_re"] - 2.] < 1.*^-15 && Abs[r["wfx_trace_re"] - 2.] < 1.*^-15, "pair trace"];
r = rdmBoth["pair placed in the wrong block", 4, wrongBlockMatrix[cP], zero4, 2, cP, None, None, None, 1.*^-15];
assertTrue[r["matches"] == 0, "a pair matrix in the wrong block must fail: " <> ToString[InputForm[r]]];

(* a non-Hermitian WFX matrix: the report measures it and the comparison stays separate *)
cNonHermitianIm = {0., 0.2, 0.1, 0.};
r = rdmBoth["non-Hermitian WFX matrix", 2, cWRe, cNonHermitianIm, 1, cWRe, cNonHermitianIm, None, None, 1.*^-12];
assertTrue[r["matches"] == 1 && Abs[r["wfx_hermiticity"] - 0.3] < 1.*^-15 &&
    Abs[r["native_hermiticity"] - 0.3] < 1.*^-15, "Hermiticity of a non-Hermitian matrix: " <> ToString[InputForm[r]]];

(* Ties. The differences and the tolerances are exact binary fractions, so the comparisons carry no rounding:
   matches is max_abs_difference <= tolerance, and control_rejected is a control difference above the tolerance. *)
tieIdentity = {1., 0., 0., 1.}; tieMoved = {1., 0.25, 0., 1.}; tieZeros = {0., 0., 0., 0.};
Do[
  r = rdmBoth["tie, tolerance " <> ToString[InputForm[tie[[1]]]], 2, tieIdentity, tieZeros, 1, tieMoved, tieZeros,
    tieMoved, tieZeros, tie[[1]]];
  assertTrue[r["max_abs_difference"] == 0.25 && r["control_max_abs_difference"] == 0.25 &&
      r["matches"] == tie[[2]] && r["control_rejected"] == tie[[3]],
    "tie against a tolerance of " <> ToString[InputForm[tie[[1]]]] <> ": " <> ToString[InputForm[r]]],
  {tie, {{0.25, 1, 0}, {0.25 (1. - $MachineEpsilon/2), 0, 1}, {0.25 (1. + $MachineEpsilon), 1, 0}}}];

(* ------------------------------------------------------------------------------------------------------------ *)
(* 2. Invalid input on both sides. The wrapper passes everything that C can judge to C: the failure must carry   *)
(*    the C status code -1 (AIM_ERR_ARG). Indeterminate and Infinity entries reach C as NaN and Inf.            *)
(* ------------------------------------------------------------------------------------------------------------ *)

invalidRDM = {
  {"NaN in the WFX matrix", {2, {0.5, Indeterminate, 0.3, 0.5}, cWIm, 1, cWRe, cWIm, None, None, 1.*^-12}},
  {"Inf in the WFX matrix", {2, cWRe, {0., Infinity, -0.2, 0.}, 1, cWRe, cWIm, None, None, 1.*^-12}},
  {"-Inf in the source", {2, cWRe, cWIm, 1, {0.5, 0.3, 0.3, -Infinity}, None, None, None, 1.*^-12}},
  {"NaN in the control", {2, cWRe, cWIm, 1, cWRe, cWIm, {0.5, 0.3, Indeterminate, 0.5}, cWIm, 1.*^-12}},
  {"odd dimension in the Kramers-pair form", {3, ConstantArray[0., {3, 3}], ConstantArray[0., {3, 3}], 2, {{1.}},
    None, None, None, 1.*^-12}},
  {"imaginary part in the Kramers-pair form", {4, cS, zero4, 2, cP, cP, None, None, 1.*^-12}},
  {"control imaginary part in the Kramers-pair form", {4, cS, zero4, 2, cP, None, cControlP, cControlP, 1.*^-12}},
  {"unknown form 3", {2, cWRe, cWIm, 3, cWRe, cWIm, None, None, 1.*^-12}},
  {"unknown form 0", {2, cWRe, cWIm, 0, cWRe, cWIm, None, None, 1.*^-12}},
  {"zero tolerance", {2, cWRe, cWIm, 1, cWRe, cWIm, None, None, 0.}},
  {"negative tolerance", {2, cWRe, cWIm, 1, cWRe, cWIm, None, None, -1.*^-12}},
  {"control imaginary part without its real part", {2, cWRe, cWIm, 1, cWRe, cWIm, None, cControlIm, 1.*^-12}}
};
Do[
  nat = aimStateCheckRDM @@ case[[2]];
  cc = aimCStateCheckRDM @@ case[[2]];
  assertTrue[FailureQ[nat], "native, " <> case[[1]] <> ": must be a Failure, got " <> ToString[InputForm[nat]]];
  assertTrue[FailureQ[cc] && cc[[1]] === "CStateCheckRDMError" && cc[[2]]["Code"] === -1,
    "C, " <> case[[1]] <> ": must be refused by C with code -1, got " <> ToString[InputForm[cc]]],
  {case, invalidRDM}];

(* sizes that C cannot see: the wrapper refuses them before the call (a failure of the wrapper, not of C) *)
badShapeRDM = {
  {"an array one element short", {2, {0.5, 0.3, 0.3}, cWIm, 1, cWRe, cWIm, None, None, 1.*^-12}},
  {"a 3 x 2 matrix", {2, {{0.5, 0.3}, {0.3, 0.5}, {0., 0.}}, cWIm, 1, cWRe, cWIm, None, None, 1.*^-12}},
  {"a pair matrix of the wrong size", {4, cS, zero4, 2, Flatten[cP][[;; 3]], None, None, None, 1.*^-12}},
  {"a complex entry in a real array", {2, {0.5, 0.3, 0.3, 0.5 + 0.1 I}, cWIm, 1, cWRe, cWIm, None, None, 1.*^-12}},
  {"a symbolic entry", {2, {0.5, symbolicEntry, 0.3, 0.5}, cWIm, 1, cWRe, cWIm, None, None, 1.*^-12}},
  {"a missing source matrix", {2, cWRe, cWIm, 1, None, None, None, None, 1.*^-12}},
  {"no dimension", {0, cWRe, cWIm, 1, cWRe, cWIm, None, None, 1.*^-12}},
  {"a symbolic tolerance", {2, cWRe, cWIm, 1, cWRe, cWIm, None, None, symbolicTolerance}}
};
Do[
  nat = aimStateCheckRDM @@ case[[2]];
  cc = aimCStateCheckRDM @@ case[[2]];
  assertTrue[FailureQ[nat] && nat[[1]] === "InvalidStateCheckInput", "native, " <> case[[1]] <> ": " <> ToString[InputForm[nat]]];
  assertTrue[FailureQ[cc] && cc[[1]] === "InvalidCStateCheckInput", "wrapper, " <> case[[1]] <> ": " <> ToString[InputForm[cc]]],
  {case, badShapeRDM}];
assertTrue[FailureQ[aimStateCheckRDM[46341, cWRe, cWIm, 1, cWRe, cWIm, None, None, 1.*^-12]],
  "native: more than 46340 spinors"];

(* ------------------------------------------------------------------------------------------------------------ *)
(* 3. Random spinor 1-RDM checks                                                                                  *)
(* ------------------------------------------------------------------------------------------------------------ *)

SeedRandom[20261211];
gauss[r_, c_] := RandomVariate[NormalDistribution[], {r, c}];
complexMatrix[r_, c_] := gauss[r, c] + I gauss[r, c];
(* (A + A^H)/2 is Hermitian to the last bit; its off-diagonal imaginary parts are nonzero *)
hermitianMatrix[n_] := Module[{a = complexMatrix[n, n]}, (a + ConjugateTranspose[a])/2];
unitaryMatrix[n_] := ConjugateTranspose[First[QRDecomposition[complexMatrix[n, n]]]];
(* one element of a complex or real matrix moved by size, in a random direction in the complex plane *)
perturbed[m_, size_] := Module[{p = RandomInteger[{1, Length[m]}, 2], u = Exp[I RandomReal[{0, 2 Pi}]]},
  ReplacePart[m, p -> m[[Sequence @@ p]] + size u]];
perturbedReal[m_, size_] := Module[{p = RandomInteger[{1, Length[m]}, 2]},
  ReplacePart[m, p -> m[[Sequence @@ p]] + size]];
parts[m_] := {N[Re[m]], N[Im[m]]};
rebuild[v_, occ_] := Total[Table[occ[[k]] Outer[Times, v[[All, k]], Conjugate[v[[All, k]]]], {k, Length[occ]}]];

tol = 1.*^-12;
Do[
  Do[
    Module[{w, wRe, wIm, fl, big, tiny, big2, t, nRe, nIm, cRe, cIm, gw, gn, gc, m, pm, pmBig, s, zeros, label, r, sT},
      label = "n = " <> ToString[n] <> ", sample " <> ToString[sample];
      fl = If[OddQ[sample], Flatten, Identity];     (* both array forms: flat row-major and rank-2 *)
      w = hermitianMatrix[n];
      {wRe, wIm} = parts[w];
      (* the four combinations of (matches, control rejected): the source and the control each move or not *)
      big = perturbed[w, 1.*^-6]; big2 = perturbed[w, 1.*^-6]; tiny = perturbed[w, 1.*^-14];
      Do[
        {nRe, nIm} = parts[combo[[1]]]; {cRe, cIm} = parts[combo[[2]]];
        r = rdmBoth[label <> ", " <> combo[[3]], n, fl[wRe], fl[wIm], 1, fl[nRe], fl[nIm], fl[cRe], fl[cIm], tol];
        assertTrue[{r["matches"], r["control_rejected"]} === combo[[4]] && r["control_supplied"] == 1,
          label <> ", " <> combo[[3]] <> ": expected verdicts " <> ToString[combo[[4]]] <> ", got " <> ToString[InputForm[r]]],
        {combo, {{w, big, "source equal, control moved", {1, 1}}, {w, tiny, "source equal, control within tolerance", {1, 0}},
          {big, big2, "source moved, control moved", {0, 1}}, {big, tiny, "source moved, control within tolerance", {0, 0}}}}];
      (* the unperturbed Hermitian matrix is exactly Hermitian, with real trace *)
      r = rdmBoth[label <> ", unperturbed", n, fl[wRe], fl[wIm], 1, fl[wRe], fl[wIm], None, None, tol];
      assertTrue[r["matches"] == 1 && r["max_abs_difference"] == 0. && r["wfx_hermiticity"] == 0. &&
          r["native_hermiticity"] == 0. && r["wfx_trace_im"] == 0. && r["control_supplied"] == 0,
        label <> ": unperturbed: " <> ToString[InputForm[r]]];
      (* a source that is the transpose of W, not its conjugate transpose: it differs by 2 |Im W| *)
      t = Transpose[w];
      {nRe, nIm} = parts[t];
      r = rdmBoth[label <> ", transposed source", n, fl[wRe], fl[wIm], 1, fl[nRe], fl[nIm], None, None, tol];
      assertTrue[r["matches"] == 0 && Abs[r["max_abs_difference"] - 2 Max[Abs[wIm]]] < 1.*^-13,
        label <> ": a transposed source must fail by 2 max|Im W|: " <> ToString[InputForm[r]]];
      (* a real source (a null native_im): it differs from W by its imaginary part *)
      r = rdmBoth[label <> ", real source", n, fl[wRe], fl[wIm], 1, fl[wRe], None, None, None, tol];
      assertTrue[r["matches"] == 0 && Abs[r["max_abs_difference"] - Max[Abs[wIm]]] < 1.*^-13,
        label <> ": a real source differs by max|Im W|: " <> ToString[InputForm[r]]];
      (* a real control in the spinor form (control_re set, control_im null): it differs from W by its imaginary part *)
      r = rdmBoth[label <> ", real control", n, fl[wRe], fl[wIm], 1, fl[wRe], fl[wIm], fl[wRe], None, tol];
      assertTrue[r["matches"] == 1 && r["control_supplied"] == 1 && r["control_rejected"] == 1 &&
          Abs[r["control_max_abs_difference"] - Max[Abs[wIm]]] < 1.*^-13,
        label <> ": a real control differs by max|Im W|: " <> ToString[InputForm[r]]];
      (* generic matrices, none of them Hermitian: every numeric field is nonzero *)
      gw = complexMatrix[n, n]; gn = complexMatrix[n, n]; gc = complexMatrix[n, n];
      Do[
        r = rdmBoth[label <> ", generic, tolerance " <> ToString[gtol], n, fl[Re[gw]], fl[Im[gw]], 1, fl[Re[gn]],
          fl[Im[gn]], fl[Re[gc]], fl[Im[gc]], gtol];
        assertTrue[r["wfx_hermiticity"] > 0.01 && r["native_hermiticity"] > 0.01 && r["max_abs_difference"] > 0.01 &&
            r["control_max_abs_difference"] > 0.01 && r["wfx_trace_im"] != 0. && r["native_trace_im"] != 0. &&
            r["wfx_trace_re"] != 0. && r["native_trace_re"] != 0. &&
            r["matches"] == Boole[r["max_abs_difference"] <= gtol] &&
            r["control_rejected"] == Boole[r["control_max_abs_difference"] > gtol],
          label <> ": generic matrices: " <> ToString[InputForm[r]]],
        {gtol, {1.*^-12, 100.}}];
      assertTrue[r["matches"] == 1 && r["control_rejected"] == 0, label <> ": generic matrices, tolerance 100"];
      (* Kramers pairs: P real and not symmetric, so that P(p, q) against P(q, p) shows *)
      If[EvenQ[n],
        m = n/2;
        pm = gauss[m, m];
        pmBig = perturbedReal[pm, 1.*^-6];
        s = pairSpinorMatrix[pm];
        zeros = ConstantArray[0., {n, n}];
        r = rdmBoth[label <> ", pairs, control moved", n, fl[s], fl[zeros], 2, fl[pm], None, fl[pmBig], None, tol];
        assertTrue[r["matches"] == 1 && r["max_abs_difference"] == 0. && r["control_rejected"] == 1 &&
            Abs[r["control_max_abs_difference"] - 1.*^-6/2] < 1.*^-10 && Abs[r["native_trace_re"] - Tr[pm]] < 1.*^-13 &&
            Abs[r["native_hermiticity"] - Max[Abs[pm - Transpose[pm]]]/2] < 1.*^-13 &&
            Abs[r["wfx_hermiticity"] - Max[Abs[pm - Transpose[pm]]]/2] < 1.*^-13,
          label <> ": pair expansion: " <> ToString[InputForm[r]]];
        r = rdmBoth[label <> ", pairs, control within tolerance", n, fl[s], fl[zeros], 2, fl[pm], None,
          fl[perturbedReal[pm, 1.*^-14]], None, tol];
        assertTrue[r["matches"] == 1 && r["control_rejected"] == 0, label <> ": pair control within tolerance"];
        sT = pairSpinorMatrix[Transpose[pm]];
        r = rdmBoth[label <> ", pairs, P transposed", n, fl[sT], fl[zeros], 2, fl[pm], None, None, None, tol];
        assertTrue[r["matches"] == Boole[Max[Abs[pm - Transpose[pm]]] <= tol],
          label <> ": an index-order slip in P must fail unless P is symmetric: " <> ToString[InputForm[r]]];
        r = rdmBoth[label <> ", pairs, wrong block", n, fl[wrongBlockMatrix[pm]], fl[zeros], 2, fl[pm], None, None,
          None, tol];
        assertTrue[r["matches"] == 0, label <> ": the pair in the wrong block must fail"];
        (* a generic complex WFX matrix against pairs, every field nonzero *)
        r = rdmBoth[label <> ", pairs, generic", n, fl[Re[gw]], fl[Im[gw]], 2, fl[pm], None, fl[gauss[m, m]], None, 0.5];
        assertTrue[r["wfx_hermiticity"] > 0.01 && Abs[r["native_hermiticity"] - Max[Abs[pm - Transpose[pm]]]/2] < 1.*^-13 &&
            r["max_abs_difference"] > 0.1 && r["control_max_abs_difference"] > 0.1 && r["wfx_trace_im"] != 0.,
          label <> ": generic WFX matrix against pairs: " <> ToString[InputForm[r]]]
      ]
    ],
    {sample, 1, 3}],
  {n, 2, 12}];

(* ------------------------------------------------------------------------------------------------------------ *)
(* 4. The inputs of tests/test_state_checks.c, case spectral                                                     *)
(* ------------------------------------------------------------------------------------------------------------ *)

(* D = 1.5 v1 v1^H + 0.5 v2 v2^H with v1 = (1, i)/sqrt 2 and v2 = (1, -i)/sqrt 2, so D = [[1, -i/2], [i/2, 1]] *)
h = Sqrt[0.5];
cVRe = {h, h, 0., 0.}; cVIm = {0., 0., h, -h};
cDRe = {1., 0., 0., 1.}; cDIm = {0., -0.5, 0.5, 0.};
cOcc = {1.5, 0.5};
cWeights = {0.7, -0.2, 0.5, -0.05};

r = spectralBoth["spectral check", 2, 2, cDRe, cDIm, cVRe, cVIm, cOcc, 1.*^-12, 4, cWeights];
assertTrue[r["within_bound"] == 1 && r["residual_max"] <= 1.*^-15 && r["residual_frobenius"] <= 1.*^-15,
  "rebuild residual: " <> ToString[InputForm[r]]];
assertTrue[Abs[r["residual_bound"] - 100. $MachineEpsilon 2.] <= 1.*^-28, "bound " <> ToString[InputForm[r["residual_bound"]]]];
assertTrue[r["occupations_admissible"] == 1 && r["n_negative_occupations"] == 0 && r["occupation_min"] == 0.5 &&
    r["occupation_max"] == 1.5 && r["negative_occupation_l1"] == 0., "occupations: " <> ToString[InputForm[r]]];
assertTrue[r["n_negative_weights"] == 2 && Abs[r["negative_weight_sum"] + 0.25] < 1.*^-15,
  "negative weights: " <> ToString[InputForm[r]]];

(* a source matrix that the eigensystem does not rebuild *)
r = spectralBoth["perturbed source", 2, 2, {1., 1.*^-10, 1.*^-10, 1.}, cDIm, cVRe, cVIm, cOcc, 1.*^-12, 0, None];
assertTrue[r["within_bound"] == 0 && r["residual_max"] > 5.*^-11, "a perturbed source must fail: " <> ToString[InputForm[r]]];

(* a negative occupation beyond roundoff *)
r = spectralBoth["negative occupation", 2, 2, cDRe, cDIm, cVRe, cVIm, {2.1, -0.1}, 1.*^-12, 0, None];
assertTrue[r["occupations_admissible"] == 0 && r["n_negative_occupations"] == 1 && r["occupation_min"] == -0.1 &&
    r["negative_occupation_l1"] == 0.1, "negative occupation: " <> ToString[InputForm[r]]];

(* Ties of the occupation checks: with V = 1 the source is diag(occupations) and the rebuild is exact. One negative
   occupation of -0.5 sits on the bound 0.5 from both sides (the minimum and the sum); two of -0.25 sit on it with the
   sum alone. Zero occupations and zero weights are not negative. *)
eye2Re = {1., 0., 0., 1.}; zero2 = {0., 0., 0., 0.};
Do[
  r = spectralBoth["tie, occupations " <> ToString[InputForm[tie[[1]]]] <> ", bound " <> ToString[InputForm[tie[[2]]]], 2, 2,
    {tie[[1, 1]], 0., 0., tie[[1, 2]]}, zero2, eye2Re, zero2, tie[[1]], tie[[2]], 0, None];
  assertTrue[r["within_bound"] == 1 && r["occupations_admissible"] == tie[[3]],
    "tie of the occupations " <> ToString[InputForm[tie[[1]]]] <> ": " <> ToString[InputForm[r]]],
  {tie, {{{1., -0.5}, 0.5, 1}, {{1., -0.5}, 0.5 (1. - $MachineEpsilon/2), 0}, {{1., -0.5}, 0.5 (1. + $MachineEpsilon), 1}}}];
r = spectralBoth["tie, two occupations of -0.25", 2, 2, {-0.25, 0., 0., -0.25}, zero2, eye2Re, zero2, {-0.25, -0.25}, 0.5, 0, None];
assertTrue[r["occupations_admissible"] == 1 && r["n_negative_occupations"] == 2 && r["negative_occupation_l1"] == 0.5,
  "tie of the sum of two negative occupations: " <> ToString[InputForm[r]]];
r = spectralBoth["below the tie, two occupations of -0.25", 2, 2, {-0.25, 0., 0., -0.25}, zero2, eye2Re, zero2, {-0.25, -0.25},
  0.5 (1. - $MachineEpsilon/2), 0, None];
assertTrue[r["occupations_admissible"] == 0 && r["occupation_min"] == -0.25,
  "just below the tie, the sum of two negative occupations exceeds the bound: " <> ToString[InputForm[r]]];
r = spectralBoth["zero occupations and weights", 2, 2, {1., 0., 0., 0.}, zero2, eye2Re, zero2, {1., 0.}, 1.*^-12, 3, {0., -0.5, 0.}];
assertTrue[r["n_negative_occupations"] == 0 && r["occupations_admissible"] == 1 && r["n_negative_weights"] == 1 &&
    r["negative_weight_sum"] == -0.5, "zero is not negative: " <> ToString[InputForm[r]]];

invalidSpectral = {
  {"support larger than the dimension", {2, 3, cDRe, cDIm, ConstantArray[0., 6], ConstantArray[0., 6], {1., 1., 1.},
    1.*^-12, 0, None}},
  {"zero occupation bound", {2, 2, cDRe, cDIm, cVRe, cVIm, cOcc, 0., 0, None}},
  {"negative occupation bound", {2, 2, cDRe, cDIm, cVRe, cVIm, cOcc, -1.*^-12, 0, None}},
  {"weights missing", {2, 2, cDRe, cDIm, cVRe, cVIm, cOcc, 1.*^-12, 2, None}},
  {"negative number of weights", {2, 2, cDRe, cDIm, cVRe, cVIm, cOcc, 1.*^-12, -1, None}},
  {"NaN in D", {2, 2, {1., Indeterminate, 0., 1.}, cDIm, cVRe, cVIm, cOcc, 1.*^-12, 0, None}},
  {"Inf in V", {2, 2, cDRe, cDIm, cVRe, {0., 0., Infinity, -h}, cOcc, 1.*^-12, 0, None}},
  {"NaN in the occupations", {2, 2, cDRe, cDIm, cVRe, cVIm, {1.5, Indeterminate}, 1.*^-12, 0, None}},
  {"NaN in the weights", {2, 2, cDRe, cDIm, cVRe, cVIm, cOcc, 1.*^-12, 2, {0.5, Indeterminate}}}
};
Do[
  nat = aimStateCheckSpectral @@ case[[2]];
  cc = aimCStateCheckSpectral @@ case[[2]];
  assertTrue[FailureQ[nat], "native, " <> case[[1]] <> ": must be a Failure, got " <> ToString[InputForm[nat]]];
  assertTrue[FailureQ[cc] && cc[[1]] === "CStateCheckSpectralError" && cc[[2]]["Code"] === -1,
    "C, " <> case[[1]] <> ": must be refused by C with code -1, got " <> ToString[InputForm[cc]]],
  {case, invalidSpectral}];

badShapeSpectral = {
  {"V one element short", {2, 2, cDRe, cDIm, {h, h, 0.}, cVIm, cOcc, 1.*^-12, 0, None}},
  {"occupations of the wrong length", {2, 2, cDRe, cDIm, cVRe, cVIm, {1.5, 0.5, 0.1}, 1.*^-12, 0, None}},
  {"weights of the wrong length", {2, 2, cDRe, cDIm, cVRe, cVIm, cOcc, 1.*^-12, 3, {0.5, 0.2}}},
  {"a symbolic entry", {2, 2, cDRe, {0., symbolicEntry, 0.5, 0.}, cVRe, cVIm, cOcc, 1.*^-12, 0, None}},
  {"no support", {2, 0, cDRe, cDIm, cVRe, cVIm, cOcc, 1.*^-12, 0, None}}
};
Do[
  nat = aimStateCheckSpectral @@ case[[2]];
  cc = aimCStateCheckSpectral @@ case[[2]];
  assertTrue[FailureQ[nat] && nat[[1]] === "InvalidStateCheckInput", "native, " <> case[[1]] <> ": " <> ToString[InputForm[nat]]];
  assertTrue[FailureQ[cc] && cc[[1]] === "InvalidCStateCheckInput", "wrapper, " <> case[[1]] <> ": " <> ToString[InputForm[cc]]],
  {case, badShapeSpectral}];

(* ------------------------------------------------------------------------------------------------------------ *)
(* 5. Random unitary V with occupations, including n_support < n                                                  *)
(* ------------------------------------------------------------------------------------------------------------ *)

Do[
  Module[{u, supports},
    u = unitaryMatrix[n];
    assertTrue[Max[Abs[ConjugateTranspose[u] . u - IdentityMatrix[n]]] < 1.*^-13, "the random matrix is unitary, n = " <> ToString[n]];
    supports = DeleteDuplicates[{n, Max[1, n - 1], 1, RandomInteger[{1, n}]}];
    Do[
      Module[{v, occ, d, nW, wts, wArg, label, flat, fl, dRe, dIm, vRe, vIm, r, bigD, occNeg, dNeg},
        label = "n = " <> ToString[n] <> ", n_support = " <> ToString[ns];
        flat = OddQ[n + ns];
        fl = If[flat, Flatten, Identity];
        v = u[[All, 1 ;; ns]];
        occ = RandomReal[{0.05, 2.}, ns];
        (* D as a sum of outer products occ_k v_k v_k^H, a different route from the product V diag(occ) V^H that
           both checks form, so that the unperturbed residuals are the roundoff of two routes *)
        d = rebuild[v, occ];
        nW = RandomInteger[{0, 6}];
        wts = RandomReal[{-1, 1}, nW];
        wArg = If[nW == 0, If[OddQ[n], None, {}], wts];     (* no weights: a null pointer, or an empty list *)
        {vRe, vIm} = parts[v];
        {dRe, dIm} = parts[d];
        (* rebuilt exactly: within the bound, admissible *)
        r = spectralBoth[label <> ", unperturbed", n, ns, fl[dRe], fl[dIm], fl[vRe], fl[vIm], occ, 1.*^-12, nW, wArg];
        assertTrue[r["within_bound"] == 1 && r["occupations_admissible"] == 1 && r["n_negative_occupations"] == 0 &&
            r["n_negative_weights"] == Count[wts, _?Negative] && sameDouble[r["occupation_min"], Min[occ]] &&
            sameDouble[r["occupation_max"], Max[occ]] &&
            Abs[r["negative_weight_sum"] - Total[Select[wts, # < 0 &]]] < 1.*^-14,
          label <> ": unperturbed: " <> ToString[InputForm[r]]];
        (* one element of D moved by 1e-6: admissible but not within the bound *)
        bigD = perturbed[d, 1.*^-6];
        r = spectralBoth[label <> ", perturbed D", n, ns, fl[Re[bigD]], fl[Im[bigD]], fl[vRe], fl[vIm], occ, 1.*^-12, nW, wArg];
        assertTrue[r["within_bound"] == 0 && r["occupations_admissible"] == 1 && Abs[r["residual_max"] - 1.*^-6] < 1.*^-9 &&
            r["residual_frobenius"] >= r["residual_max"] - 1.*^-15,
          label <> ": a perturbed source must fail: " <> ToString[InputForm[r]]];
        (* the conjugation slip V occ V^T, and the transposed source: not rebuilt *)
        dNeg = v . DiagonalMatrix[occ] . Transpose[v];
        r = spectralBoth[label <> ", unconjugated V^T", n, ns, fl[Re[dNeg]], fl[Im[dNeg]], fl[vRe], fl[vIm], occ, 1.*^-12, nW, wArg];
        assertTrue[Max[Abs[dNeg - d]] > 1.*^-4 && r["within_bound"] == 0 && r["residual_max"] > 1.*^-4,
          label <> ": V occ V^T must not rebuild V occ V^H: " <> ToString[InputForm[r]]];
        r = spectralBoth[label <> ", transposed D", n, ns, fl[Re[Transpose[d]]], fl[Im[Transpose[d]]], fl[vRe], fl[vIm], occ,
          1.*^-12, nW, wArg];
        assertTrue[Max[Abs[Transpose[d] - d]] > 1.*^-4 && r["within_bound"] == 0 &&
            Abs[r["residual_max"] - Max[Abs[Transpose[d] - d]]] < 1.*^-13,
          label <> ": D^T must not be rebuilt: " <> ToString[InputForm[r]]];
        (* a negative occupation beyond the bound, with D rebuilt from it: within the bound, not admissible *)
        occNeg = ReplacePart[occ, RandomInteger[{1, ns}] -> -1.*^-9];
        dNeg = rebuild[v, occNeg];
        r = spectralBoth[label <> ", negative occupation", n, ns, fl[Re[dNeg]], fl[Im[dNeg]], fl[vRe], fl[vIm], occNeg,
          1.*^-12, nW, wArg];
        assertTrue[r["within_bound"] == 1 && r["occupations_admissible"] == 0 && r["n_negative_occupations"] == 1 &&
            sameDouble[r["occupation_min"], -1.*^-9] && sameDouble[r["negative_occupation_l1"], 1.*^-9],
          label <> ": a negative occupation: " <> ToString[InputForm[r]]];
        (* the same occupations with a bound of 1e-3: admissible, though one occupation is negative *)
        r = spectralBoth[label <> ", negative occupation, wide bound", n, ns, fl[Re[dNeg]], fl[Im[dNeg]], fl[vRe], fl[vIm],
          occNeg, 1.*^-3, nW, wArg];
        assertTrue[r["occupations_admissible"] == 1 && r["n_negative_occupations"] == 1, label <> ": wide bound"];
        (* negative occupations of -4e-13 against a bound of 1e-12: the minimum passes, the sum of two passes
           (8e-13), the sum of three does not (1.2e-12) *)
        Do[
          If[ns >= k,
            occNeg = occ; occNeg[[1 ;; k]] = -4.*^-13;
            dNeg = rebuild[v, occNeg];
            r = spectralBoth[label <> ", " <> ToString[k] <> " small negative occupations", n, ns, fl[Re[dNeg]], fl[Im[dNeg]],
              fl[vRe], fl[vIm], occNeg, 1.*^-12, nW, wArg];
            assertTrue[r["n_negative_occupations"] == k && sameDouble[r["occupation_min"], -4.*^-13] &&
                r["occupations_admissible"] == Boole[k <= 2] && Abs[r["negative_occupation_l1"] - k 4.*^-13] < 1.*^-23,
              label <> ": " <> ToString[k] <> " small negative occupations: " <> ToString[InputForm[r]]]],
          {k, {1, 2, 3}}];
        (* a source unrelated to V, not Hermitian: every numeric field is nonzero *)
        bigD = complexMatrix[n, n];
        r = spectralBoth[label <> ", generic D", n, ns, fl[Re[bigD]], fl[Im[bigD]], fl[vRe], fl[vIm], occ, 1.*^-12, nW, wArg];
        assertTrue[r["within_bound"] == 0 && r["residual_max"] > 0.1 && r["residual_frobenius"] >= r["residual_max"] - 1.*^-15,
          label <> ": generic D: " <> ToString[InputForm[r]]]
      ],
      {ns, supports}]
  ],
  {n, 2, 12}];

(* ------------------------------------------------------------------------------------------------------------ *)
(* 6. The selected-state accessor against the matrix this script parses from the same WFX text                    *)
(* ------------------------------------------------------------------------------------------------------------ *)

(* the fixture of tests/test_state_checks.c: two spinors, a complex Hermitian block *)
complexDFixture =
  "<Number of Nuclei>\n1\n</Number of Nuclei>\n" <>
  "<Number of Primitives>\n2\n</Number of Primitives>\n" <>
  "<Number of Electrons>\n1\n</Number of Electrons>\n" <>
  "<Nuclear Charges>\n1.0\n</Nuclear Charges>\n" <>
  "<Nuclear Cartesian Coordinates>\n0 0 0\n</Nuclear Cartesian Coordinates>\n" <>
  "<Primitive Centers>\n1 1\n</Primitive Centers>\n" <>
  "<Primitive Types>\n1 2\n</Primitive Types>\n" <>
  "<Primitive Exponents>\n1.0 1.0\n</Primitive Exponents>\n" <>
  "<Relativistic 4c and X2C Spinor Blocks>\n" <>
  "<Relativistic Hamiltonian>\n4C-DC 137.0\n</Relativistic Hamiltonian>\n" <>
  "<Small Component Primitive Count>\n1\n</Small Component Primitive Count>\n" <>
  "</Relativistic 4c and X2C Spinor Blocks>\n" <>
  "<Small Component Primitive Centers>\n1\n</Small Component Primitive Centers>\n" <>
  "<Small Component Primitive Types>\n1\n</Small Component Primitive Types>\n" <>
  "<Small Component Primitive Exponents>\n1.0\n</Small Component Primitive Exponents>\n" <>
  "<Kramers Spinor Count>\n2\n</Kramers Spinor Count>\n" <>
  "<Quaternion Kramers Spinor Basis>\n" <>
  "<Spinor Number>\n1\n</Spinor Number>\n" <>
  "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n1 0 0 0 0 0 0 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n" <>
  "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 0 0\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n" <>
  "<Spinor Number>\n2\n</Spinor Number>\n" <>
  "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 0 0 0 1 0 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n" <>
  "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 0 0\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n" <>
  "</Quaternion Kramers Spinor Basis>\n" <>
  "<Kramers State Specific Spinor 1-RDMs>\n" <>
  "<KRDM Block>\n1 STATE_TEST 2\n" <>
  "<Real Part>\n0.5 0.3 0.3 0.5\n</Real Part>\n" <>
  "<Imag Part>\n0 0.2 -0.2 0\n</Imag Part>\n" <>
  "</KRDM Block>\n</Kramers State Specific Spinor 1-RDMs>\n";

(* the same text for n spinors: each spinor block has one large primitive (8 numbers) and one small (4 numbers) *)
fixtureText[n_Integer, electrons_Integer, reTokens_List, imTokens_List] := StringJoin[
  "<Number of Nuclei>\n1\n</Number of Nuclei>\n",
  "<Number of Primitives>\n2\n</Number of Primitives>\n",
  "<Number of Electrons>\n" <> ToString[electrons] <> "\n</Number of Electrons>\n",
  "<Nuclear Charges>\n1.0\n</Nuclear Charges>\n",
  "<Nuclear Cartesian Coordinates>\n0 0 0\n</Nuclear Cartesian Coordinates>\n",
  "<Primitive Centers>\n1 1\n</Primitive Centers>\n",
  "<Primitive Types>\n1 2\n</Primitive Types>\n",
  "<Primitive Exponents>\n1.0 1.0\n</Primitive Exponents>\n",
  "<Relativistic 4c and X2C Spinor Blocks>\n",
  "<Relativistic Hamiltonian>\n4C-DC 137.0\n</Relativistic Hamiltonian>\n",
  "<Small Component Primitive Count>\n1\n</Small Component Primitive Count>\n",
  "</Relativistic 4c and X2C Spinor Blocks>\n",
  "<Small Component Primitive Centers>\n1\n</Small Component Primitive Centers>\n",
  "<Small Component Primitive Types>\n1\n</Small Component Primitive Types>\n",
  "<Small Component Primitive Exponents>\n1.0\n</Small Component Primitive Exponents>\n",
  "<Kramers Spinor Count>\n" <> ToString[n] <> "\n</Kramers Spinor Count>\n",
  "<Quaternion Kramers Spinor Basis>\n",
  Table[
    "<Spinor Number>\n" <> ToString[k] <> "\n</Spinor Number>\n" <>
    "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n" <> If[k == 2, "0 0 0 0 0 1 0 0", "1 0 0 0 0 0 0 0"] <>
    "\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n" <>
    "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 0 0\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n",
    {k, n}],
  "</Quaternion Kramers Spinor Basis>\n",
  "<Kramers State Specific Spinor 1-RDMs>\n",
  "<KRDM Block>\n1 STATE_TEST " <> ToString[n] <> "\n",
  "<Real Part>\n" <> StringRiffle[reTokens, " "] <> "\n</Real Part>\n",
  "<Imag Part>\n" <> StringRiffle[imTokens, " "] <> "\n</Imag Part>\n",
  "</KRDM Block>\n</Kramers State Specific Spinor 1-RDMs>\n"
];
assertTrue[fixtureText[2, 1, {"0.5", "0.3", "0.3", "0.5"}, {"0", "0.2", "-0.2", "0"}] === complexDFixture,
  "the fixture builder reproduces the fixture of the C test"];

(* the numbers of the Real Part or Imag Part of the selected block, parsed here and not by libaim *)
parseReals[s_String] := N[ToExpression[StringReplace[#, {"e" -> "*^", "E" -> "*^", "d" -> "*^", "D" -> "*^"}]]] & /@
  StringSplit[s];
parseKRDM[text_String, state_Integer, kind_String] := Module[{blocks, picked, header, n, part},
  blocks = StringCases[text, "<KRDM Block>" ~~ Shortest[body___] ~~ "</KRDM Block>" :> body];
  picked = Select[blocks,
    With[{hd = StringSplit[First[StringSplit[StringTrim[#], "\n"]]]}, Length[hd] == 3 && hd[[1]] == ToString[state] && hd[[2]] == kind] &];
  If[Length[picked] =!= 1, Return[$Failed, Module]];
  header = StringSplit[First[StringSplit[StringTrim[First[picked]], "\n"]]];
  n = ToExpression[header[[3]]];
  part[tag_] := parseReals[First[StringCases[First[picked], "<" <> tag <> ">" ~~ Shortest[b___] ~~ "</" <> tag <> ">" :> b]]];
  <|"n" -> n, "re" -> Partition[part["Real Part"], n], "im" -> Partition[part["Imag Part"], n]|>
];

wfxTempDir = Environment["TMPDIR"];
If[!StringQ[wfxTempDir] || !DirectoryQ[wfxTempDir], wfxTempDir = $TemporaryDirectory];
writeFixture[text_String] := Module[{path, stream},
  path = FileNameJoin[{wfxTempDir, "aim-state-checks-" <> CreateUUID[] <> ".wfx"}];
  AppendTo[tempFiles, path];
  stream = OpenWrite[path, CharacterEncoding -> "UTF-8"];
  WriteString[stream, text];
  Close[stream];
  path
];

(* A random Hermitian matrix of six decimals, with integer trace: the loader checks both. A decimal such as
   "0.123457" is read to the same double by the C library and by this script. *)
nFix = 6; electronsFix = 3;
micro[k_Integer] := If[k < 0, "-", ""] <> ToString[Quotient[Abs[k], 10^6]] <> "." <> IntegerString[Mod[Abs[k], 10^6], 10, 6];
Module[{diag, offRe, offIm, reK, imK},
  diag = RandomInteger[{100000, 900000}, nFix - 1];
  diag = Append[diag, electronsFix 10^6 - Total[diag]];
  offRe = RandomInteger[{-999999, 999999}, {nFix, nFix}];
  offIm = RandomInteger[{-999999, 999999}, {nFix, nFix}];
  reK = Table[Which[i == j, diag[[i]], i < j, offRe[[i, j]], True, offRe[[j, i]]], {i, nFix}, {j, nFix}];
  imK = Table[Which[i == j, 0, i < j, offIm[[i, j]], True, -offIm[[j, i]]], {i, nFix}, {j, nFix}];
  randomFixture = fixtureText[nFix, electronsFix, micro /@ Flatten[reK], micro /@ Flatten[imK]];
];

Do[
  Module[{path, text = fixture[[2]], parsed, got, n, r},
    path = writeFixture[text];
    parsed = parseKRDM[text, 1, "STATE_TEST"];
    assertTrue[AssociationQ[parsed], fixture[[1]] <> ": this script parses the fixture"];
    n = parsed["n"];
    got = aimCWFX4CDensityGetRDM[path, 1, "STATE_TEST"];
    assertTrue[AssociationQ[got] && got["status"] === 0 && got["wfxStateOrdinal"] === 1 &&
        got["densityKind"] === "STATE_TEST" && got["nSpinors"] === n && Dimensions[got["re"]] === {n, n} &&
        Dimensions[got["im"]] === {n, n},
      fixture[[1]] <> ": the accessor returns the selected state: " <> ToString[InputForm[got]]];
    (* the accessor copies the file's matrix in the file's order: element (i, j) of the file at row i, column j *)
    assertTrue[Max[Abs[got["re"] - parsed["re"]]] === 0. && Max[Abs[got["im"] - parsed["im"]]] === 0.,
      fixture[[1]] <> ": the accessor's matrix is the matrix parsed from the file"];
    assertTrue[Max[Abs[parsed["im"]]] > 0.1 && Abs[got["rdmTrace"] - Tr[parsed["re"]]] < 1.*^-12 &&
        got["electronCount"] == Round[Tr[parsed["re"]]],
      fixture[[1]] <> ": trace of the matrix, and imaginary parts that show a transposition"];
    (* the whole route, the accessor's matrix against the parsed one; the transposed (not conjugated) matrix is a
       control that must be rejected, and as a source it must fail *)
    r = rdmBoth[fixture[[1]] <> ", accessor against the parsed matrix", n, got["re"], got["im"], 1, parsed["re"],
      parsed["im"], Transpose[parsed["re"]], Transpose[parsed["im"]], 1.*^-12];
    assertTrue[r["matches"] == 1 && r["max_abs_difference"] == 0. && r["wfx_hermiticity"] == 0. &&
        r["control_rejected"] == 1,
      fixture[[1]] <> ": the accessor's matrix matches, the transposed control is rejected: " <> ToString[InputForm[r]]];
    r = rdmBoth[fixture[[1]] <> ", accessor against the transposed matrix", n, got["re"], got["im"], 1,
      Transpose[parsed["re"]], Transpose[parsed["im"]], None, None, 1.*^-12];
    assertTrue[r["matches"] == 0, fixture[[1]] <> ": a transposed source must fail: " <> ToString[InputForm[r]]];
    (* an absent state or kind: Failures from the shared loader *)
    assertTrue[FailureQ[aimCWFX4CDensityGetRDM[path, 2, "STATE_TEST"]] &&
        FailureQ[aimCWFX4CDensityGetRDM[path, 1, "OTHER_KIND"]], fixture[[1]] <> ": an absent state or kind"]
  ],
  {fixture, {{"fixture of the C test", complexDFixture}, {"random 6-spinor fixture", randomFixture}}}];
cleanupTempFiles[];

(* ------------------------------------------------------------------------------------------------------------ *)
(* 7. The SCF reference check                                                                                     *)
(* ------------------------------------------------------------------------------------------------------------ *)

scfIntFields = {"n_pairs", "n_probes", "occupations_match", "energies_match", "rdm_match", "density_match"};
scfRealFields = {"occupation_max_abs", "occupation_max_scaled", "energy_max_abs", "energy_max_scaled", "large_max_abs",
  "large_relative_frobenius", "small_max_abs", "small_relative_frobenius", "density_max_abs", "density_max_scaled",
  "wfx_electrons", "native_electrons"};
scfPublished = {1.*^-13, 1.*^-13, 1.*^-10, 1.*^-12, 1.*^-12, 2.*^-10, 2.*^-11};
scfToleranceKeys = {"occupation_atol", "occupation_rtol", "energy_atol", "energy_rtol", "rdm_relative_frobenius",
  "density_atol", "density_rtol"};

(* A side is an Association with "occ", "en", "large" and "small" (the coefficients, {pairs, primitives, 4}); the
   primitives at the probes are an Association with "large" and "small", {probes, primitives}. *)
scfSideDims[w_Association, chi_Association] := {Length[w["occ"]], Dimensions[w["large"]][[2]], Dimensions[w["small"]][[2]],
  Length[chi["large"]]};
scfCall[f_, w_Association, n_Association, chi_Association, tol_] := f @@ Join[scfSideDims[w, chi],
  {w["occ"], n["occ"], w["en"], n["en"], w["large"], n["large"], w["small"], n["small"], chi["large"], chi["small"], tol}];

(* The two stacks on the same input, which must agree on every field. The arrays go in as rank-3 and rank-2 arrays or,
   with flat -> True, as flat row-major lists. The roundoff of the differences of two nearly equal sums (the 1-RDMs
   from the product of matrices here, and from loops in C; the density in two orders) gets an absolute floor, as the
   traces and the rebuild residuals do above. *)
scfFloors[tol_] := Module[{densityAtol = Which[tol === None, scfPublished[[6]], AssociationQ[tol], tol["density_atol"],
    True, tol[[6]]]},
  <|"large_max_abs" -> 1.*^-14, "small_max_abs" -> 1.*^-14, "large_relative_frobenius" -> 1.*^-14,
    "small_relative_frobenius" -> 1.*^-14, "density_max_abs" -> 1.*^-12, "density_max_scaled" -> 1.*^-12/densityAtol|>];
scfBoth[label_String, w_Association, n_Association, chi_Association, tol_, flat_: False] := Module[
  {nat, cc, f = If[flat, Flatten, Identity], ws, ns, chis},
  {ws, ns} = Map[Association["occ" -> #["occ"], "en" -> #["en"], "large" -> f[#["large"]], "small" -> f[#["small"]]] &, {w, n}];
  chis = <|"large" -> f[chi["large"]], "small" -> f[chi["small"]]|>;
  nat = aimStateCheckSCF @@ Join[scfSideDims[w, chi], {ws["occ"], ns["occ"], ws["en"], ns["en"], ws["large"], ns["large"],
    ws["small"], ns["small"], chis["large"], chis["small"], tol}];
  cc = aimCStateCheckSCF @@ Join[scfSideDims[w, chi], {ws["occ"], ns["occ"], ws["en"], ns["en"], ws["large"], ns["large"],
    ws["small"], ns["small"], chis["large"], chis["small"], tol}];
  agree[label, nat, cc, scfIntFields, scfRealFields, scfFloors[tol]];
  cc
];

(* the Kramers phase of the verifier's regression: (Q0, Q1) and (Q2, Q3) of every primitive of pair k rotate by phases[k] *)
scfRotate[q_List, phases_List] := MapThread[
  Function[{pair, phi}, With[{c = Cos[phi], s = Sin[phi]},
    Map[{c #[[1]] - s #[[2]], s #[[1]] + c #[[2]], c #[[3]] + s #[[4]], -s #[[3]] + c #[[4]]} &, pair]]], {q, phases}];
scfRotatePhases[w_Association, phases_List] := Join[w, <|"large" -> scfRotate[w["large"], phases],
  "small" -> scfRotate[w["small"], phases]|>];

(* The fixture of tests/test_state_checks.c, case scf: four pairs, three large and two small primitives, four probes *)
cScfBase = <|
  "occ" -> {2., 1., 1., 0.},
  "en" -> {-1.5, -0.25, 0.75, 1.25},
  "large" -> {{{0.6, 0.3, -0.2, 0.1}, {0.2, -0.4, 0.5, 0.3}, {0., 0., 0., 0.}},
    {{-0.1, 0.7, 0.2, -0.3}, {0.4, 0.1, -0.6, 0.2}, {0., 0., 0., 0.}},
    {{0., 0., 0., 0.}, {0., 0., 0., 0.}, {0.1, 0., 0., 0.}},
    {{0., 0., 0., 0.}, {0., 0., 0., 0.}, {0., 0., 0., 0.}}},
  "small" -> {{{0.05, -0.02, 0.03, 0.01}, {0., 0.04, -0.01, 0.02}},
    {{0.02, 0., 0.01, -0.03}, {-0.04, 0.01, 0., 0.05}},
    {{0., 0., 0., 0.}, {0., 0., 0., 0.}},
    {{0., 0., 0., 0.}, {0., 0., 0., 0.}}}|>;
cScfChi = <|
  "large" -> {{1., 0.5, 0.}, {0.2, -0.3, 0.}, {-0.7, 0.9, 0.}, {0., 0., 1.*^4}},
  "small" -> {{0.1, 0.2}, {0., 0.}, {-0.3, 0.1}, {0., 0.}}|>;

r = scfBoth["identical sides", cScfBase, cScfBase, cScfChi, None];
assertTrue[r["occupations_match"] == 1 && r["energies_match"] == 1 && r["rdm_match"] == 1 && r["density_match"] == 1 &&
    r["n_pairs"] == 4 && r["n_probes"] == 4 && r["wfx_electrons"] == 4. && r["native_electrons"] == 4. &&
    AllTrue[r /@ {"occupation_max_abs", "occupation_max_scaled", "energy_max_abs", "energy_max_scaled", "large_max_abs",
      "large_relative_frobenius", "small_max_abs", "small_relative_frobenius", "density_max_abs", "density_max_scaled"},
      # == 0. &],
  "identical sides: every difference is zero and every verdict a match: " <> ToString[InputForm[r]]];

(* hand-computed, as in the C test: 0.01 more WFX occupation in pair 0 changes each 1-RDM by 0.01 times the Gram matrix of
   that pair, and the largest change of a density is 0.00771026 *)
Do[
  r = scfBoth["occupation of pair 0 " <> If[sign > 0, "plus", "minus"] <> " 0.01",
    Append[cScfBase, "occ" -> {2. + sign 0.01, 1., 1., 0.}], cScfBase, cScfChi, None];
  assertTrue[Abs[r["large_max_abs"] - 0.0054] < 1.*^-13 && Abs[r["small_max_abs"] - 3.9*^-5] < 1.*^-14 &&
      Abs[r["density_max_abs"] - 0.00771026] < 1.*^-12 && Abs[r["occupation_max_abs"] - 0.01] < 1.*^-15 &&
      r["occupations_match"] == 0 && r["rdm_match"] == 0 && r["density_match"] == 0 && r["energies_match"] == 1 &&
      Abs[r["wfx_electrons"] - (4. + sign 0.01)] < 1.*^-14,
    "hand-computed differences for " <> ToString[sign] <> ": " <> ToString[InputForm[r]]],
  {sign, {1, -1}}];

(* each of the four verdicts fails on its own *)
r = scfBoth["occupation of the empty pair", Append[cScfBase, "occ" -> {2., 1., 1., 1.*^-9}], cScfBase, cScfChi, None];
assertTrue[r["occupations_match"] == 0 && r["energies_match"] == 1 && r["rdm_match"] == 1 && r["density_match"] == 1 &&
    r["occupation_max_scaled"] > 1.*^3, "only the occupations fail: " <> ToString[InputForm[r]]];
r = scfBoth["energy of pair 0", Append[cScfBase, "en" -> {-1.5 + 1.*^-9, -0.25, 0.75, 1.25}], cScfBase, cScfChi, None];
assertTrue[r["occupations_match"] == 1 && r["energies_match"] == 0 && r["rdm_match"] == 1 && r["density_match"] == 1 &&
    5. < r["energy_max_scaled"] < 20., "only the energies fail: " <> ToString[InputForm[r]]];
r = scfBoth["coefficient of pair 0", Append[cScfBase, "large" -> ReplacePart[cScfBase["large"], {1, 1, 1} -> 0.6 + 1.*^-11]],
  cScfBase, cScfChi, None];
assertTrue[r["occupations_match"] == 1 && r["energies_match"] == 1 && r["rdm_match"] == 0 && r["density_match"] == 1 &&
    r["large_relative_frobenius"] > 1.*^-12 && r["small_relative_frobenius"] == 0. && r["density_max_scaled"] < 1.,
  "only the 1-RDM fails: " <> ToString[InputForm[r]]];
r = scfBoth["coefficient of pair 2", Append[cScfBase, "large" -> ReplacePart[cScfBase["large"], {3, 3, 1} -> 0.1 + 5.*^-12]],
  cScfBase, cScfChi, None];
assertTrue[r["occupations_match"] == 1 && r["energies_match"] == 1 && r["rdm_match"] == 1 && r["density_match"] == 0 &&
    r["large_relative_frobenius"] < 1.*^-12 && r["density_max_scaled"] > 2., "only the density fails: " <> ToString[InputForm[r]]];

(* a Kramers phase rotation of the WFX pairs must not matter; a rotation that differs between the primitives of a pair must *)
Module[{phases = {0.35, 1.25, 2.15, 3.05}, rotated, slipped},
  rotated = scfRotatePhases[cScfBase, phases];
  assertTrue[Max[Abs[rotated["large"] - cScfBase["large"]]] > 0.1, "the rotation changes the coefficients"];
  r = scfBoth["phase-rotated pairs", rotated, cScfBase, cScfChi, None];
  assertTrue[r["occupations_match"] == 1 && r["energies_match"] == 1 && r["rdm_match"] == 1 && r["density_match"] == 1 &&
      r["large_max_abs"] < 1.*^-14 && r["small_max_abs"] < 1.*^-15 && r["large_relative_frobenius"] < 1.*^-14,
    "a phase rotation must not matter: " <> ToString[InputForm[r]]];
  slipped = Append[cScfBase, "large" -> MapThread[
    Function[{pair, phi}, MapIndexed[With[{c = Cos[phi + 0.5 (#2[[1]] - 1)], s = Sin[phi + 0.5 (#2[[1]] - 1)]},
      {c #1[[1]] - s #1[[2]], s #1[[1]] + c #1[[2]], c #1[[3]] + s #1[[4]], -s #1[[3]] + c #1[[4]]}] &, pair]],
    {cScfBase["large"], phases}]];
  r = scfBoth["a phase that depends on the primitive", slipped, cScfBase, cScfChi, None];
  assertTrue[r["rdm_match"] == 0 && r["large_relative_frobenius"] > 1.*^-3,
    "a phase that depends on the primitive must fail: " <> ToString[InputForm[r]]];
];

(* the tolerances: None is the published list, the list and the Association give the same report, and a tolerance
   governs its own verdict *)
Module[{w = Append[cScfBase, "large" -> ReplacePart[cScfBase["large"], {1, 1, 1} -> 0.6 + 1.*^-11]], r1, r2, r3, r4, nat, loose},
  r1 = scfBoth["tolerances None", w, cScfBase, cScfChi, None];
  r2 = scfBoth["tolerances, the published list", w, cScfBase, cScfChi, scfPublished];
  r3 = scfBoth["tolerances, the published Association", w, cScfBase, cScfChi, AssociationThread[scfToleranceKeys, scfPublished]];
  assertTrue[r1 === r2 && r1 === r3 && r1["rdm_match"] == 0, "None, the list and the Association are the published bounds"];
  nat = Function[t, scfCall[aimStateCheckSCF, w, cScfBase, cScfChi, t]];
  assertTrue[nat[None] === nat[scfPublished] && nat[None] === nat[AssociationThread[scfToleranceKeys, scfPublished]],
    "the native check: None, the list and the Association agree"];
  loose = scfPublished; loose[[5]] = 1.*^-9;
  r4 = scfBoth["a looser 1-RDM bound", w, cScfBase, cScfChi, loose];
  assertTrue[r4["rdm_match"] == 1 && r4["large_relative_frobenius"] == r1["large_relative_frobenius"],
    "a looser 1-RDM bound accepts the same difference"];
  loose = scfPublished; loose[[6]] = 1.*^-12; loose[[7]] = 1.*^-13;
  r4 = scfBoth["a tighter density bound", w, cScfBase, cScfChi, loose];
  assertTrue[r4["density_match"] == 0 && r4["rdm_match"] == 0 && r4["occupations_match"] == 1,
    "a tighter density bound rejects it"];
];

(* Exact ties: every number is a binary fraction, so each limit and each ratio carries no rounding. A difference on
   its tolerance passes, as C does with <=, and Sign[a - b] does here. *)
scfTiny[occW_, occN_, enW_, enN_, qW_, qN_, chi_, tol_] := Module[{zero = {{{0., 0., 0., 0.}}}, side},
  side = Function[{occ, en, q}, <|"occ" -> {occ}, "en" -> {en}, "large" -> {{{q, 0., 0., 0.}}}, "small" -> zero|>];
  scfBoth["tiny", side[occW, enW, qW], side[occN, enN, qN], <|"large" -> {{chi}}, "small" -> {{0.}}|>, tol]
];
Module[{t},
  t = scfPublished; t[[1]] = 0.25; t[[2]] = 0.5;
  r = scfTiny[0.5, 0., 0., 0., 0., 0., 0., t];
  assertTrue[r["occupation_max_abs"] == 0.5 && r["occupation_max_scaled"] == 1. && r["occupations_match"] == 1,
    "an occupation difference on its tolerance passes: " <> ToString[InputForm[r]]];
  r = scfTiny[0.5 (1. + 1.*^-12), 0., 0., 0., 0., 0., 0., t];
  assertTrue[r["occupation_max_scaled"] > 1. && r["occupations_match"] == 0, "just beyond its tolerance it fails"];
  t = scfPublished; t[[3]] = 0.25; t[[4]] = 0.5;
  r = scfTiny[1., 1., 0.5, 0., 0., 0., 0., t];
  assertTrue[r["energy_max_scaled"] == 1. && r["energies_match"] == 1, "an energy difference on its tolerance passes"];
  r = scfTiny[1., 1., 0.5 (1. + 1.*^-12), 0., 0., 0., 0., t];
  assertTrue[r["energy_max_scaled"] > 1. && r["energies_match"] == 0, "an energy difference just beyond its tolerance fails"];
  t = scfPublished; t[[5]] = 0.25;
  r = scfTiny[1., 1., 0., 0., 0.5, 0., 0., t];
  assertTrue[r["large_relative_frobenius"] == 0.25 && r["large_max_abs"] == 0.25 && r["rdm_match"] == 1,
    "a relative Frobenius difference on its bound passes: " <> ToString[InputForm[r]]];
  t[[5]] = 0.25 (1. - 1.*^-12);
  r = scfTiny[1., 1., 0., 0., 0.5, 0., 0., t];
  assertTrue[r["rdm_match"] == 0, "a relative Frobenius difference just beyond its bound fails"];
  t = scfPublished; t[[5]] = 1.; t[[6]] = 0.125; t[[7]] = 0.5;
  r = scfTiny[1., 1., 0., 0., 0.5, 0., 1., t];
  assertTrue[r["density_max_abs"] == 0.25 && r["density_max_scaled"] == 1. && r["density_match"] == 1 && r["rdm_match"] == 1,
    "a density difference on its tolerance passes: " <> ToString[InputForm[r]]];
  t[[6]] = 0.125 (1. - 1.*^-12);
  r = scfTiny[1., 1., 0., 0., 0.5, 0., 1., t];
  assertTrue[r["density_max_scaled"] > 1. && r["density_match"] == 0 && r["rdm_match"] == 1,
    "a density difference just beyond its tolerance fails"];
];

(* Random data: every size, both array forms; the pairs identical, rotated by random phases, and perturbed in each
   input in turn. The two stacks must agree on every field, and the verdicts follow the perturbation. *)
SeedRandom[20261212];
randomSide[nP_, nL_, nS_] := <|"occ" -> RandomReal[{0.1, 2.}, nP], "en" -> RandomReal[{-5., 1.}, nP],
  "large" -> RandomReal[{-1., 1.}, {nP, nL, 4}], "small" -> RandomReal[{-0.2, 0.2}, {nP, nS, 4}]|>;
randomChi[nQ_, nL_, nS_] := <|"large" -> RandomReal[{-1., 1.}, {nQ, nL}], "small" -> RandomReal[{-1., 1.}, {nQ, nS}]|>;
Do[
  Module[{nP = dims[[1]], nL = dims[[2]], nS = dims[[3]], nQ = dims[[4]], label, flat, nat, chi, phases, w, r, pos, bigL},
    label = "pairs " <> ToString[nP] <> ", large " <> ToString[nL] <> ", small " <> ToString[nS] <> ", probes " <> ToString[nQ];
    flat = OddQ[nP + nL + nQ];
    nat = randomSide[nP, nL, nS];
    chi = randomChi[nQ, nL, nS];
    r = scfBoth[label <> ", identical", nat, nat, chi, None, flat];
    assertTrue[r["occupations_match"] == 1 && r["energies_match"] == 1 && r["rdm_match"] == 1 && r["density_match"] == 1 &&
        r["large_max_abs"] == 0. && r["density_max_abs"] == 0. && r["wfx_electrons"] == r["native_electrons"],
      label <> ": identical sides: " <> ToString[InputForm[r]]];
    (* a random Kramers phase for each pair *)
    phases = RandomReal[{-Pi, Pi}, nP];
    w = scfRotatePhases[nat, phases];
    r = scfBoth[label <> ", phase-rotated", w, nat, chi, None, flat];
    assertTrue[r["occupations_match"] == 1 && r["energies_match"] == 1 && r["rdm_match"] == 1 && r["density_match"] == 1 &&
        r["large_max_abs"] < 1.*^-13 && r["small_max_abs"] < 1.*^-13,
      label <> ": a phase rotation must not matter: " <> ToString[InputForm[r]]];
    (* one coefficient of the large component moved by 1e-4 *)
    pos = {RandomInteger[{1, nP}], RandomInteger[{1, nL}], RandomInteger[{1, 4}]};
    bigL = ReplacePart[nat["large"], pos -> nat["large"][[Sequence @@ pos]] + 1.*^-4];
    r = scfBoth[label <> ", perturbed coefficient", Append[nat, "large" -> bigL], nat, chi, None, flat];
    assertTrue[r["rdm_match"] == 0 && r["occupations_match"] == 1 && r["energies_match"] == 1 && r["large_max_abs"] > 1.*^-9,
      label <> ": a perturbed coefficient must fail the 1-RDM: " <> ToString[InputForm[r]]];
    (* one occupation and one energy moved by 1e-9 *)
    pos = RandomInteger[{1, nP}];
    r = scfBoth[label <> ", perturbed occupation", Append[nat, "occ" -> ReplacePart[nat["occ"], pos -> nat["occ"][[pos]] + 1.*^-9]],
      nat, chi, None, flat];
    assertTrue[r["occupations_match"] == 0 && Abs[r["occupation_max_abs"] - 1.*^-9] < 1.*^-15 &&
        Abs[r["wfx_electrons"] - r["native_electrons"] - 1.*^-9] < 1.*^-13,
      label <> ": a perturbed occupation must fail the occupations: " <> ToString[InputForm[r]]];
    r = scfBoth[label <> ", perturbed energy", Append[nat, "en" -> ReplacePart[nat["en"], pos -> nat["en"][[pos]] - 1.*^-9]],
      nat, chi, None, flat];
    assertTrue[r["energies_match"] == 0 && r["occupations_match"] == 1 && r["rdm_match"] == 1,
      label <> ": a perturbed energy must fail the energies: " <> ToString[InputForm[r]]];
    (* random, unrelated sides: every number is large, and the 1-RDM, the density and the occupations all fail *)
    r = scfBoth[label <> ", unrelated", randomSide[nP, nL, nS], nat, chi, None, flat];
    assertTrue[r["occupations_match"] == 0 && r["energies_match"] == 0 && r["rdm_match"] == 0 && r["density_match"] == 0 &&
        r["large_max_abs"] > 1.*^-6,
      label <> ": unrelated sides: " <> ToString[InputForm[r]]]
  ],
  {dims, Join[{{1, 1, 1, 1}, {2, 3, 2, 4}, {4, 3, 2, 4}}, Table[{RandomInteger[{1, 5}], RandomInteger[{1, 7}], RandomInteger[{1, 4}],
    RandomInteger[{1, 6}]}, {12}]]}];

(* invalid input: C refuses what it can judge with the status code -1, and the native check gives a Failure *)
Module[{sideNaN, badCases, nat, cc, dims = {4, 3, 2, 4}, base = Join[{4, 3, 2, 4}, {cScfBase["occ"], cScfBase["occ"], cScfBase["en"],
    cScfBase["en"], cScfBase["large"], cScfBase["large"], cScfBase["small"], cScfBase["small"], cScfChi["large"], cScfChi["small"], None}]},
  (* each array in turn gets Indeterminate and Infinity in its first element *)
  badCases = Flatten[Table[
    Module[{args = base, first},
      args[[4 + k]] = ReplacePart[args[[4 + k]], Table[1, Length[Dimensions[args[[4 + k]]]]] -> bad];
      {"array " <> ToString[k] <> " with " <> ToString[bad], args}],
    {k, 10}, {bad, {Indeterminate, Infinity, -Infinity}}], 1];
  Do[
    nat = aimStateCheckSCF @@ case[[2]];
    cc = aimCStateCheckSCF @@ case[[2]];
    assertTrue[FailureQ[nat], "native, " <> case[[1]] <> ": must be a Failure, got " <> ToString[InputForm[nat]]];
    assertTrue[FailureQ[cc] && cc[[1]] === "CStateCheckSCFError" && cc[[2]]["Code"] === -1,
      "C, " <> case[[1]] <> ": must be refused by C with code -1, got " <> ToString[InputForm[cc]]],
    {case, badCases}];
  (* tolerances that C refuses: zero, negative, not finite *)
  Do[
    Module[{args = base, t},
      t = scfPublished; t[[field]] = bad;
      args[[15]] = t;
      nat = aimStateCheckSCF @@ args;
      cc = aimCStateCheckSCF @@ args;
      assertTrue[FailureQ[nat], "native, tolerance " <> ToString[field] <> " = " <> ToString[bad] <> ": a Failure"];
      assertTrue[FailureQ[cc] && cc[[1]] === "CStateCheckSCFError" && cc[[2]]["Code"] === -1,
        "C, tolerance " <> ToString[field] <> " = " <> ToString[bad] <> ": code -1, got " <> ToString[InputForm[cc]]]],
    {field, 7}, {bad, {0., -1.*^-12, Indeterminate, Infinity}}];
  (* forms and sizes that C cannot see: the wrapper refuses them before the call *)
  badCases = {
    {"a count of zero", ReplacePart[base, 1 -> 0]},
    {"a symbolic count", ReplacePart[base, 2 -> symbolicCount]},
    {"occupations one short", ReplacePart[base, 5 -> Most[cScfBase["occ"]]]},
    {"coefficients of the wrong shape", ReplacePart[base, 9 -> cScfBase["large"][[All, 1 ;; 2]]]},
    {"probe values of the wrong shape", ReplacePart[base, 13 -> cScfChi["large"][[1 ;; 3]]]},
    {"a symbolic entry", ReplacePart[base, 14 -> ReplacePart[cScfChi["small"], {1, 1} -> symbolicEntry]]},
    {"tolerances of the wrong length", ReplacePart[base, 15 -> Most[scfPublished]]},
    {"tolerances with a wrong key", ReplacePart[base, 15 -> AssociationThread[Append[Most[scfToleranceKeys], "other"], scfPublished]]},
    {"a symbolic tolerance", ReplacePart[base, 15 -> ReplacePart[scfPublished, 3 -> symbolicTolerance]]}};
  Do[
    nat = aimStateCheckSCF @@ case[[2]];
    cc = aimCStateCheckSCF @@ case[[2]];
    assertTrue[FailureQ[nat] && nat[[1]] === "InvalidStateCheckInput", "native, " <> case[[1]] <> ": " <> ToString[InputForm[nat]]];
    assertTrue[FailureQ[cc] && cc[[1]] === "InvalidCStateCheckInput", "wrapper, " <> case[[1]] <> ": " <> ToString[InputForm[cc]]],
    {case, badCases}];
];

(* ------------------------------------------------------------------------------------------------------------ *)
(* Summary                                                                                                        *)
(* ------------------------------------------------------------------------------------------------------------ *)

sci[x_] := If[x == 0., "0", Module[{e = Floor[Log10[x]]}, ToString[NumberForm[x/10^e, {3, 2}]] <> "e" <> ToString[e]]];
WriteString["stdout", "Largest native-versus-C difference per field over ", ToString[nCompared], " compared reports (absolute, relative):\n"];
Do[
  WriteString["stdout", "  ", StringPadRight[f, 28], StringPadLeft[sci[Lookup[maxAbsDiff, f, 0.]], 10], "  ",
    StringPadLeft[sci[Lookup[maxRelDiff, f, 0.]], 10], "\n"],
  {f, Join[rdmRealFields, spectralRealFields, scfRealFields]}];
WriteString["stdout", "PASS: native Wolfram state checks agree with libaim through the FFI (", ToString[nCompared], " reports; verdicts exact, numbers to 1e-14 relative plus the stated floors)\n"];
Exit[0];
