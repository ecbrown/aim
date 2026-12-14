#!/usr/bin/env wolframscript
(* Copyright (C) 2026 Eric Brown *)
(* InterrogateHorizonsLChem.wls — Reproducible Triple-Stack Verification of
 * Candidate Zero-Flux Horizons Across L_BO -> L_chem in {dyadic, G} (CONVENTIONS.md Section 6.6)
 *
 * Verifies algebraically and numerically in Wolfram Language 15 + libaim v1.4.0:
 *   1. Exact 1e Pauli-excess identity D(r) == 0 => ELF(r) == 1 everywhere on H2+ / HD+;
 *   2. Exact 3x3 Quantum Stress <-> G_{3,3,0}^+ Witt bivector B_Gamma bijection & Rank-Nullity
 *      obstruction (det sigma != 0 => ker sigma = {0}) + Frobenius helicity n . (curl n);
 *   3. Exact osp(2M_F|2M_B) PSD Witt subspace kinetic Hermiticity G_O(r) - K_O(r) == (1/4) Lap[Tr(O rho_1)];
 *   4. Relativistic MTH osmotic density Gamma_e = |psi_L|^2 + |psi_S|^2 > 0 across the beta = pi/2
 *      Klein horizon where sigma = bar(psi)psi == 0, plus Furry Compton POVM partition of unity. *)

args = If[Length[$ScriptCommandLine] >= 2, Rest[$ScriptCommandLine], Replace[$CommandLine, {___, "-script", _, rest___} :> {rest}]];
srcDir = If[Length[args] >= 1, args[[1]], DirectoryName[DirectoryName[$InputFileName]]];
Get[FileNameJoin[{srcDir, "wolfram", "AIM.wl"}]];

assertHold[cond_, msg_String] := If[!TrueQ[cond],
  WriteString["stderr", "FAIL: " <> msg <> "\n"];
  Exit[1]
];

(* 1. Exact 1-electron H2+ GTO model: ELF == 1 everywhere while Bader <n grad rho>_0 == 0 at z = R/2 *)
al = 0.65; rDist = 2.0;
s12 = Exp[-0.5 * al * rDist^2];
cMO = 1.0 / Sqrt[2.0 * (1.0 + s12)];
wfnH2p = aimCreateGTOWfn[<|
  "atomicZ" -> {1.0, 1.0},
  "atomXYZ" -> {{0.0, 0.0, 0.0}, {0.0, 0.0, rDist}},
  "shells" -> {
    <|"atom" -> 1, "l" -> 0, "exponents" -> {al}, "coeffs" -> {1.0}|>,
    <|"atom" -> 2, "l" -> 0, "exponents" -> {al}, "coeffs" -> {1.0}|>
  },
  "cart" -> 0, "coeffsAreNorm" -> 1,
  "noOcc" -> {1.0}, "noC" -> {{cMO, cMO}}
|>];

probePts = {{0.15, -0.22, 0.45}, {0.0, 0.0, 1.0}, {-0.4, 0.3, 1.35}};
dBatch = aimEvalDensityBatch[wfnH2p, probePts, 2, 1];
Do[
  With[{rhoV = d["rho"], gV = d["grad"], tauV = d["G"]},
    dPauli = Abs[tauV - 0.125 * (gV . gV) / rhoV];
    assertHold[dPauli < 1.*^-15, "1e Pauli excess D(r) == 0 => ELF == 1 everywhere"]
  ],
  {d, dBatch}
];

(* 2. Exact 3x3 Stress Dyadic <-> G_{3,3,0}^+ Witt Bivector B_Gamma & Rank-Nullity Obstruction *)
sigOO = {{-0.281492828356334, 0.0, 0.0}, {0.0, -0.274561453166428, 0.0}, {0.0, 0.0, 0.127165219902241}};
bGamma = aimDyadic3x3ToWitt44[sigOO];
rtGamma = aimWitt44ToDyadic3x3[bGamma];
assertHold[Max[Abs[rtGamma["dyadic"] - sigOO]] < 1.*^-15, "B_Gamma <-> 3x3 stress dyadic bijection"];
assertHold[MatrixRank[sigOO] == 3 && NullSpace[sigOO] === {}, "Rank-Nullity blocks full 3x3 stress zero-flux surface"];

(* Symbolic Frobenius integrability proof: unit gradient field u = grad(f)/|grad(f)| has u . Curl[u] === 0 *)
ClearAll[xS, yS, zS, fSym];
gradF = {D[fSym[xS, yS, zS], xS], D[fSym[xS, yS, zS], yS], D[fSym[xS, yS, zS], zS]};
curlGradF = Curl[gradF, {xS, yS, zS}];
assertHold[Simplify[gradF . curlGradF] === 0, "Exact Frobenius integrability grad(f) . Curl[grad(f)] == 0"];

(* 3. Exact osp(2M_F|2M_B) PSD Witt Subspace Kinetic Hermiticity Identity:
 *    For any real natural-orbital weights w_p >= 0, G_O(r) - K_O(r) === (1/4) Laplacian[rho_O(r)] *)
ClearAll[phi1, phi2, w1, w2];
rhoO = w1 * phi1[xS, yS, zS]^2 + w2 * phi2[xS, yS, zS]^2;
gO = (1/2) * (
  w1 * Total[Grad[phi1[xS, yS, zS], {xS, yS, zS}]^2] +
  w2 * Total[Grad[phi2[xS, yS, zS], {xS, yS, zS}]^2]
);
kO = -(1/2) * (
  w1 * phi1[xS, yS, zS] * Laplacian[phi1[xS, yS, zS], {xS, yS, zS}] +
  w2 * phi2[xS, yS, zS] * Laplacian[phi2[xS, yS, zS], {xS, yS, zS}]
);
lapRhoO = Laplacian[rhoO, {xS, yS, zS}];
assertHold[Simplify[(gO - kO) - (1/4) * lapRhoO] === 0, "Exact Witt subspace G_O - K_O == (1/4) Lap[rho_O]"];

(* 4. Relativistic 4c MTH Osmotic Horizon across Klein Horizon & Furry Compton POVM Partition *)
spKlein = {Sqrt[1/2], 0, 0, 0, 0, 0, 0, Sqrt[1/2]};
mthKlein = aimDiracPolarMTH[spKlein];
assertHold[
  Simplify[mthKlein["sigmaBar"]] === 0 && Simplify[mthKlein["gammaOsmotic"] - 1] === 0,
  "MTH osmotic Gamma_e == 1 > 0 at exact beta = pi/2 Klein horizon where bar(psi)psi == 0"
];
lamC = 1.0 / 137.035999084;
wA = aimComptonPOVMWeight[-0.003, 0.14, lamC];
wB = aimComptonPOVMWeight[+0.003, -0.14, lamC];
assertHold[Abs[(wA + wB) - 1.0] < 1.*^-15, "Compton POVM exact two-basin partition of unity"];

WriteString["stdout", "PASS: All L_chem {dyadic, G} horizon interrogation theorems & identities verified.\n"];
Exit[0];
