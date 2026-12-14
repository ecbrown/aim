#!/usr/bin/env wolframscript
(* Copyright (C) 2026 Eric Brown *)
(* TestAIMNative.wls — Stack 2 Native Wolfram Language 15 Verification Suite *)

args = If[Length[$ScriptCommandLine] >= 2, Rest[$ScriptCommandLine], Replace[$CommandLine, {___, "-script", _, rest___} :> {rest}]];
srcDir = If[Length[args] >= 1, args[[1]], Directory[]];
Get[FileNameJoin[{srcDir, "wolfram", "AIM.wl"}]];

assertTrue[cond_, msg_String] := If[!TrueQ[cond],
  WriteString["stderr", "FAIL: " <> msg <> "\n"];
  Exit[1]
];

(* 1. CONVENTIONS.md contract & zero source .nb check *)
conv = aimLoadConventions[];
assertTrue[AssociationQ[conv] && conv["schema"] === "aim.conventions.v1", "CONVENTIONS.md schema"];
assertTrue[Abs[conv["units"]["c_au"] - 137.035999084] < 10^-9, "CONVENTIONS c_au"];
assertTrue[conv["basis"]["spherical_shell_sizes"] === Table[aimShellNComp[l, 0], {l, 0, 6}], "Spherical shell sizes l=0..6"];
assertTrue[conv["basis"]["cartesian_shell_sizes"] === Table[aimShellNComp[l, 1], {l, 0, 6}], "Cartesian shell sizes l=0..6"];
assertTrue[conv["wfx_standard_version"] === "AIM-WFX-3.0", "WFX-3.0 standard version"];
assertTrue[Length[conv["principles"]] == 7, "Seven Architectural Principles in CONVENTIONS.md"];

(* Keith 1..84 bijection & reverse-lexicographic switch at h (36..56) and i (57..84) *)
Do[
  lxyz = aimKeithTypeToLXYZ[pt];
  assertTrue[ListQ[lxyz] && aimLXYZToKeithType[lxyz] === pt, "Keith 1..84 bijection at pt=" <> ToString[pt]],
  {pt, 1, 84}
];
assertTrue[aimKeithTypeToLXYZ[36] === {0, 0, 5} && aimKeithTypeToLXYZ[56] === {5, 0, 0}, "Keith h-shell switch 36..56"];
assertTrue[aimKeithTypeToLXYZ[57] === {0, 0, 6} && aimKeithTypeToLXYZ[84] === {6, 0, 0}, "Keith i-shell switch 57..84"];

Do[
  nbHits = FileNames["*.nb", FileNameJoin[{srcDir, sub}], Infinity];
  assertTrue[nbHits === {}, "Forbidden .nb in source directory " <> sub],
  {sub, {"include", "src", "wolfram", "tests", "examples", "site"}}
];

(* 2. 50-digit Boys oracle verification across T = 0, Rational, and large arguments *)
Do[
  Do[
    val = aimBoysF[m, SetPrecision[tv, 55]];
    ref = NIntegrate[(u^(2 * m)) * Exp[-SetPrecision[tv, 58] * u^2], {u, 0, 1}, WorkingPrecision -> 52];
    err = Abs[val - ref];
    assertTrue[err < 10^-45, "50-digit Boys F_" <> ToString[m] <> "(" <> ToString[tv] <> ") err=" <> ToString[CForm[N[err]]]],
    {m, {0, 3, 8, 10}}
  ],
  {tv, {1/10000, 7/4, 21/2, 45, 85}}
];

(* 3. Exact symbolic/algebraic orthonormality of all Spherical Harmonic shells l = 0..6 (1s, 3p, 5d, 7f, 9g, 11h, 13i) *)
gaussMoment1D[p_Integer] := If[OddQ[p], 0, If[p == 0, 1, Product[k, {k, 1, p - 1, 2}] / (2^(p/2))]];
Do[
  tab = aimSolidHarmonicTable[l, 0];
  dfL = If[2 * l - 1 <= 1, 1, Product[k, {k, 1, 2 * l - 1, 2}]];
  pref = (2^l) / dfL;
  gram = Table[
    pref * Total[
      Flatten[
        Table[
          tA[[1]] * tB[[1]] *
            gaussMoment1D[tA[[2, 1]] + tB[[2, 1]]] *
            gaussMoment1D[tA[[2, 2]] + tB[[2, 2]]] *
            gaussMoment1D[tA[[2, 3]] + tB[[2, 3]]],
          {tA, tab[[a]]}, {tB, tab[[b]]}
        ]
      ]
    ],
    {a, 1, Length[tab]}, {b, 1, Length[tab]}
  ];
  assertTrue[Simplify[gram - IdentityMatrix[Length[tab]]] === ConstantArray[0, {Length[tab], Length[tab]}],
    "Exact Solid Harmonic orthonormality failed at l=" <> ToString[l]
  ],
  {l, 0, 6}
];

specL[l_] := <|"atomicZ" -> {1.0}, "atomXYZ" -> {{0.0, 0.0, 0.0}},
  "shells" -> {<|"atom" -> 1, "l" -> l, "exponents" -> {0.8}, "coeffs" -> {1.0}|>}, "cart" -> 1,
  "coeffsAreNorm" -> 1, "noOcc" -> {1.0}, "noC" -> {UnitVector[Max[1, (l + 1) (l + 2)/2], 1]}|>;
assertTrue[AssociationQ[aimCreateGTOWfn[specL[6]]] && FailureQ[aimCreateGTOWfn[specL[7]]] &&
  FailureQ[aimCreateGTOWfn[specL[-1]]], "Angular momentum 6 accepted, 7 and -1 refused"];
specN[a_, c_] := <|specL[0], "shells" -> {<|"atom" -> 1, "l" -> 0, "exponents" -> {a}, "coeffs" -> {c}|>}|>;
assertTrue[AssociationQ[aimCreateGTOWfn[specN[1/2, 1]]] &&
  AllTrue[{specN[-1.0, 1.0], specN[0.0, 1.0], specN[1.*^31, 1.0], specN[Indeterminate, 1.0], specN[Infinity, 1.0],
    specN[1.0, Indeterminate]}, FailureQ[aimCreateGTOWfn[#]] &],
  "Gaussian exponents and coefficients are validated"];

(* 4. Analytic density/Hessian/kinetic & Maxwell field checks across s..g *)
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
  "cart" -> 0,
  "coeffsAreNorm" -> 1,
  "noOcc" -> {1.0},
  "noC" -> {{cMO, cMO}}
|>];

pt = {0.2, -0.15, 0.7};
dEv = First[aimEvalDensityBatch[wfnH2p, {pt}, 2, 1]];
assertTrue[Abs[dEv["L"] - (-0.25 * dEv["lap"])] < 10^-14, "Bader L = -lap/4 identity"];
assertTrue[FailureQ[aimEvalAOJet[wfnH2p, pt, 3]] && FailureQ[aimEvalDensityBatch[wfnH2p, {pt}, 3, 0]] &&
  Length[aimEvalAOJet[wfnH2p, pt, 2]] == 10, "derivative orders above 2 refused"];
assertTrue[FailureQ[aimEvalAOJet[wfnH2p, pt, -1]] && FailureQ[AIM`Private`aimEvalDensityPoint[wfnH2p, pt, -1, 0]] &&
  FailureQ[aimEvalDensityBatch[wfnH2p, {pt}, -1, 0]], "negative derivative orders refused"];

cpBond = aimCertifyCriticalPoint[wfnH2p, {0.0, 0.0, 1.0}, 1.*^-4];
assertTrue[cpBond["localTestPassed"] == 1 && cpBond["status"] == 0 && cpBond["signature"] == -1, "H2+ BCP local test"];
cpFar = aimCertifyCriticalPoint[wfnH2p, {0.0, 6.0, 6.0}, 1.*^-4];
assertTrue[cpFar["status"] == -6 && cpFar["localTestPassed"] == 0 && cpFar["krawczykRadius"] == -1.0,
  "Newton without convergence is not reported as success"];
cpWide = aimCertifyCriticalPoint[wfnH2p, {0.0, 0.0, 1.0}, 2.0];
assertTrue[cpWide["status"] == 0 && cpWide["localTestPassed"] == 0 && cpWide["krawczykRadius"] == -1.0,
  "no radius without a passed local test"];

(* Basin rays. A full native H2+ basin costs hours, so the native stack checks the ray rule against NIntegrate and
   the angular cubature on a one-atom density; Stack 3 holds both to C17. Along the axis away from the other proton
   the ray stays in its basin to infinity; towards it the ray leaves at the midplane, z = 1. *)
rhoOnAxis[zv_?NumericQ] := First[aimEvalDensityBatch[wfnH2p, {{0.0, 0.0, N[zv]}}, 0, 0]]["rho"];
rayRef[sgn_, pts__] := NIntegrate[rhoOnAxis[sgn rv] rv^2, {rv, pts}, PrecisionGoal -> 11, AccuracyGoal -> 13,
  MaxRecursion -> 20];
rayAway = aimRayBasinIntegrals[wfnH2p, 0, {0.0, 0.0, -1.0}, 1.*^-8, 1.*^-6, 0];
rayToward = aimRayBasinIntegrals[wfnH2p, 0, {0.0, 0.0, 1.0}, 1.*^-8, 1.*^-6, 0];
assertTrue[Abs[rayAway[[1]] - rayRef[-1, 0, 1, 12]] < 1.*^-8, "WL native H2+ ray to infinity against NIntegrate"];
assertTrue[Abs[rayToward[[1]] - rayRef[1, 0, 1]] < 2.*^-5, "WL native H2+ ray leaves at the midplane"];

(* The ray meets the symmetry plane at Sec[theta]. A displaced prediction
   places both trial endpoints on one side, so final ascents must reject it. *)
bracketField = First[AIM`Private`fitCaptureWL[wfnH2p, AIM`Private`basinFieldWL[wfnH2p, 0, 0]]];
bracketTheta = 0.20;
bracketDir = {Sin[bracketTheta], 0.0, Cos[bracketTheta]};
Do[
  hints = {{0.18, shift Sec[0.18], 1}, {0.16, shift Sec[0.16], 1}};
  bracket = AIM`Private`raySegmentsWL[wfnH2p, bracketDir, bracketField, bracketTheta, hints];
  assertTrue[Length[bracket[[2]]] == 1 && bracket[[2, 1, 2]] == 1 &&
    Abs[bracket[[2, 1, 1]] - Sec[bracketTheta]] < 5.*^-7 && !bracket[[3]] && !bracket[[4]],
    "H2+ bracket at the symmetry plane with prediction scale " <> ToString[shift]],
  {shift, {1.0, 0.975}}
];

wfnP = aimCreateGTOWfn[<|"atomicZ" -> {1.0}, "atomXYZ" -> {{0.0, 0.0, 0.0}},
  "shells" -> {<|"atom" -> 1, "l" -> 1, "exponents" -> {0.8}, "coeffs" -> {1.0}|>}, "cart" -> 0, "coeffsAreNorm" -> 1,
  "noOcc" -> {2.0}, "noC" -> {{0.6, 0.0, 0.8}}|>];
basP = aimIntegrateAtomAdaptive[wfnP, 0, 24, 48, 2.*^-2, 1.*^-3, 0, 0];
WriteString["stdout", "one-atom basin: " <> ToString[InputForm[{basP["N"], basP["report"]}]] <> "\n"];
(* 2 phi sectors of 15 meridians, each a scan of 9 rays and 3 panels of 15 *)
assertTrue[basP["report"]["converged"] == 1 && basP["report"]["nRays"] == 1620 &&
  Abs[basP["N"] - 2.0] < 1.*^-3 && basP["report"]["angularErrorN"] < 2.*^-2,
  "WL native adaptive angular cubature on one atom, N = " <> ToString[InputForm[basP["N"]]]];
basPa = aimIntegrateAttractorBasin[wfnP, {{0.0, 0.0, 0.0}}, 0, 24, 48, 2.*^-2, 0];
assertTrue[basPa["N"] === basP["N"] && basPa["nuclearCharge"] == 1.0,
  "WL native basin of a one-maximum list is the whole space"];

(* Published fixed-nucleus H2+ Bethe-log values: Korobov, Hilico & Karr, Table I. *)
betheLogReferences = {
  {0.0, 4.370422917}, {0.5, 3.215803070}, {1.0, 3.062912414},
  {1.4, 3.027454949}, {1.8, 3.015147393}, {2.0, 3.012508830},
  {2.2, 3.010932968}, {2.6, 3.009099455}, {3.0, 3.007520064},
  {3.5, 3.004987392}, {4.0, 3.001853814}, {5.0, 2.995328425},
  {6.0, 2.990304442}, {7.0, 2.987243004}
};
Do[
  assertTrue[
    Abs[AIM`Private`betheLnK0WL[betheRef[[1]]] - betheRef[[2]]] < 5.*^-10,
    "Published H2+ Bethe logarithm at R=" <> ToString[betheRef[[1]]]
  ],
  {betheRef, betheLogReferences}
];

(* 5. Exact G_{4+M_F,4+M_F,0|M_B,M_B} Schwinger-Bader, Dyadic <-> Witt, & MTH 4c Horizon Identities *)
nc44 = aimMV44NullConformal[];
assertTrue[
  aimMV44GP[nc44["eo"], nc44["eo"]][[1]] == 0 &&
  aimMV44GP[nc44["einf"], nc44["einf"]][[1]] == 0 &&
  (1/2) * (aimMV44GP[nc44["eo"], nc44["einf"]][[1]] + aimMV44GP[nc44["einf"], nc44["eo"]][[1]]) == -1 &&
  aimMV44GP[nc44["dvir"], nc44["dvir"]][[1]] == 1,
  "Exact symbolic G_{1,1,0} null Witt & Bader virial bivector identities"
];

matA = {{5/4, -2/5, 3/20}, {-2/5, -21/10, 33/100}, {3/20, 33/100, 11/20}};
matB = {{-3/10, 7/10, -1/5}, {1/4, 17/20, -9/20}, {-1/10, 3/5, -3/20}};
bA = aimDyadic3x3ToWitt44[matA];
bB = aimDyadic3x3ToWitt44[matB];
bComm = aimMV44GP[bA, bB] - aimMV44GP[bB, bA];
assertTrue[
  Simplify[aimWitt44ToDyadic3x3[bA]["dyadic"] - matA] === ConstantArray[0, {3, 3}] &&
  Simplify[aimWitt44ToDyadic3x3[bComm]["dyadic"] - (matA . matB - matB . matA)] === ConstantArray[0, {3, 3}],
  "Exact symbolic 3x3 Dyadic <-> G_{3,3,0}^+ Witt bivector Lie isomorphism"
];

spKlein = {3/5, -1/5, 3/10, 1/10, 0, 0, 0, 1/Sqrt[2]};
mthK = aimDiracPolarMTH[spKlein];
assertTrue[
  Simplify[mthK["sigmaBar"]] === 0 && Simplify[mthK["gammaOsmotic"] - 1] === 0,
  "Exact symbolic MTH Klein horizon Gamma_e = 1 > 0 while sigma = 0"
];

(* 6. v1.4.0/v1.5.0 Zero-ODE Variational IAS, 3D Lyapunov DAG, & H2+/HD+ L_chem Summit *)
assertTrue[aimVersion[] === <|"major" -> 0, "minor" -> 0, "patch" -> 1|>, "WL native version 0.0.1"];

(* 1.7.1 never takes the mirror disk (its symmetry is not proven): the collocation must still find the midplane *)
iasH2p = aimIASGaussMaxwellZeroODE[wfnH2p, 0, 1, 5.2, 8, 2];
assertTrue[
  iasH2p["mirrorExact"] == 0 && 1 <= iasH2p["nIters"] <= 12 &&
  iasH2p["rmsZeroFluxCos"] < 10^-4 && Abs[iasH2p["QNet"] - 0.5] < 2.*^-4,
  "WL native H2+ Zero-ODE Gauss-Maxwell flux by collocation, without the mirror disk"
];

lcH2 = aimH2pLChemMax[<|"isHDPlus" -> 0, "rungFlags" -> 0, "RBohr" -> 2.0|>];
{lcP, lcM} = Table[aimH2pLChemMax[<|"isHDPlus" -> 0, "rungFlags" -> 1, "RBohr" -> 2.0, "FzAU" -> f|>], {f, {0.0005, -0.0005}}];
lcDiag = aimH2pLChemMaxDiag[<|"isHDPlus" -> 0, "rungFlags" -> 1, "RBohr" -> 2.0, "FzAU" -> 0.0005|>];
lcHD = aimH2pLChemMax[<|"isHDPlus" -> 1, "rungFlags" -> 32767, "RBohr" -> 2.0|>];
assertTrue[
  Abs[lcH2["EBO"] - (-0.6026342144949)] < 1.*^-9 &&
  (* independent variational finite-field solution at R = 2: dN/dF = 3.874138 *)
  Abs[(lcP["NAtom2"] - lcM["NAtom2"]) / 0.001 - 3.874138] < 2.*^-5 &&
  Abs[lcDiag["NResidual"]] < 1.*^-10 && Abs[lcDiag["EIQAResidual"]] < 1.*^-10 &&
  Abs[lcP["EtotalMax"] - lcH2["EBO"] + 0.5 lcP["alphaPar"] 0.0005^2] < 1.*^-14 &&
  lcHD["NAtom1"] === Indeterminate && lcHD["EDBOC"] === Indeterminate,
  "WL native H2+/HD+ summit-model gates"
];

qedOutsideRange = aimH2pLChemMax[<|"isHDPlus" -> 0, "rungFlags" -> 16384, "RBohr" -> 7.01|>];
assertTrue[FailureQ[qedOutsideRange] && qedOutsideRange[[1]] === "BetheLogOutOfRange",
  "WL rejects QED Bethe-log requests outside the published range"];

WriteString["stdout", "PASS: Stack 2 Wolfram Language 15 native suite verified (50-digit Boys + s..g Solid Harmonics + G_{4,4,0} + Zero-ODE + L_chem Summit).\n"];
Exit[0];
