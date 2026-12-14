(* ::Package:: *)
(* Copyright (C) 2026 Eric Brown *)
(*
 * AIM.wl — Stack 2: Wolfram Language 15 Mathematical Reference & 50-Digit Oracle
 *
 * Mirrors include/aim.h 1-to-1 under the authoritative specification in CONVENTIONS.md.
 * Zero external package dependencies; supports both hardware float and arbitrary-precision
 * (WorkingPrecision -> 50) evaluation.
 *
 * SPDX-License-Identifier: MIT
 *)

BeginPackage["AIM`"];

aimVersion::usage = "aimVersion[] returns the semantic version Association {major, minor, patch}.";
aimLoadConventions::usage = "aimLoadConventions[] parses and returns the authoritative aim.conventions.v1 JSON block from CONVENTIONS.md.";
aimShellNComp::usage = "aimShellNComp[l, cart] returns the number of basis components for angular momentum l (0..6) in Spherical (cart=0) or Cartesian (cart=1) mode.";
aimKeithTypeToLXYZ::usage = "aimKeithTypeToLXYZ[ptype] maps Keith WFX primitive type 1..84 (s..i) to {lx, ly, lz}.";
aimLXYZToKeithType::usage = "aimLXYZToKeithType[{lx, ly, lz}] maps Cartesian exponents to Keith WFX primitive type 1..84.";
aimIsH5File::usage = "aimIsH5File[path] checks whether path begins with the 8-byte HDF5 magic signature and carries aim_h5 metadata when inspected natively.";
aimSolidHarmonicTable::usage = "aimSolidHarmonicTable[l, cart] returns the list of {coeff, {lx, ly, lz}} terms defining unit-norm angular polynomials relative to axial norm N_l(alpha).";
aimBoysF::usage = "aimBoysF[m, t] evaluates the Boys function F_m(t) = Integrate[u^(2m) Exp[-t u^2], {u, 0, 1}] cleanly at machine or arbitrary precision.";
aimBoysBatch::usage = "aimBoysBatch[mMax, tList] evaluates F_0..F_mMax across a list of arguments tList.";
aimCreateGTOWfn::usage = "aimCreateGTOWfn[assoc] constructs a pure mathematical GTO wavefunction Association with analytic AO, natural-orbital, and Hermite-Maxwell tables.";
aimEvalAOJet::usage = "aimEvalAOJet[wfn, xyz, derivOrder] evaluates AO values (0), gradients (1), and Hessians (2) at xyz; a derivOrder below 0 or above 2 returns a Failure (libaim goes to 6).";
aimEvalDensityBatch::usage = "aimEvalDensityBatch[wfn, pts, derivOrder, needKin] evaluates rho, grad, hess, lap, G, K, and L density at 3D points pts; a derivOrder below 0 or above 2 returns a Failure.";
aimCertifyCriticalPoint::usage = "aimCertifyCriticalPoint[wfn, seedXYZ, halfWidth] refines a critical point by Newton-Raphson and applies a contraction test sampled at 27 points of a box of half width halfWidth; \"localTestPassed\" is not a proof (\"certified\" is its deprecated key) and \"status\" is -6 without convergence.";
aimTraceBondPath::usage = "aimTraceBondPath[wfn, bcpXYZ, dirSign, stepBohr, maxSteps] traces a steepest-ascent bond path from a (3,-1) saddle.";
aimMultipoleApproxDensityBuild::usage = "aimMultipoleApproxDensityBuild[spec, lmax, rhoFloor, boxMargin, ratio] builds the multipole approximate density of a spec (as aimCreateGTOWfn takes it): an atom-centered expansion in real orthonormal solid harmonics up to degree lmax (0..8) with not-a-knot cubic splines in t = r^2, Becke's partition with the Bragg-Slater size adjustment, nodes r_min q^i, built from the density's values on Gauss-Legendre by equally spaced shells. It mirrors aim_multipole_approx_density_build_wfn, in machine precision, with the harmonics from the recurrence for r^l P_l^m / sin^m by symbolic polynomials, and each spline as the solution of its own linear system, independently of the C code. rhoFloor (1*^-10), boxMargin (12.) and ratio (Automatic: 1.46, 1.33 or 1.21 by lmax) are those of aim_multipole_approx_density_options. Invalid input gives a Failure, as does a density that is not positive at a center, a box that does not reach twice the innermost radius of a center, and a ratio that needs more than 4000 nodes.";
aimMultipoleApproxDensityEval::usage = "aimMultipoleApproxDensityEval[approxDensity, pts, derivOrder] evaluates a multipole approximate density of aimMultipoleApproxDensityBuild and its gradient (derivOrder 1) and Hessian (2) at the points pts as a list of Associations with the keys rho, grad and hess, as aim_multipole_approx_density_eval does.";
aimSymmetricInertia::usage = "aimSymmetricInertia[a, err, tol] gives the inertia of a symmetric matrix after an equilibrating congruence, with undetermined eigenvalues counted separately; err bounds each entry, or None.";
aimSpacetimeSylvester4D::usage = "aimSpacetimeSylvester4D[hess4x4, eigTol] gives rank and signature of a 4x4 symmetric spacetime Hessian from its decided eigenvalues; status is -6 if any is undetermined.";
aimStateCheckRDM::usage = "aimStateCheckRDM[nSpinors, wfxRe, wfxIm, nativeForm, nativeRe, nativeIm, controlRe, controlIm, tolerance] mirrors aim_state_check_rdm. It compares the n x n spinor 1-RDM W = wfxRe + I wfxIm of an exported state with the source program's matrix N, given as nativeForm 1 (spinor order, n x n) or 2 (a real Kramers-pair matrix P of size n/2, expanded to N(2p, 2q) = N(2p+1, 2q+1) = P(p, q)/2 and zero elsewhere), and tests an optional control, a deliberately wrong matrix in the same form, that must be rejected. A matrix is a rank-2 array or the flat row-major list the C function takes. nativeIm, controlRe and controlIm may be None; nativeIm and controlIm must be None in the pair form, and controlIm needs controlRe. tolerance must be positive. The result is an Association with the keys of aim_state_rdm_report in the C order, computed in machine precision by whole-matrix operations and independently of libaim; invalid or non-finite input gives a Failure.";
aimStateCheckSpectral::usage = "aimStateCheckSpectral[n, nSupport, dRe, dIm, vRe, vIm, occupations, occupationBound, nWeights, weights] mirrors aim_state_check_spectral. It rebuilds R = V diag(occupations) V^H from the natural spinors V (n x nSupport, 1 <= nSupport <= n) and compares it with the source 1-RDM D = dRe + I dIm (n x n): residual_max is the largest modulus of R - D, residual_frobenius its Frobenius norm, and both are tested against 100 $MachineEpsilon n max(1, max|D|). It also reports the occupation range, the negative occupations and their admissibility against occupationBound (positive), and the count and sum of the negative entries of the signed channel weights (a list of length nWeights, or None when nWeights is 0). The result is an Association with the keys of aim_state_spectral_report in the C order, computed in machine precision by whole-matrix operations and independently of libaim; invalid or non-finite input gives a Failure.";
aimStateCheckSCF::usage = "aimStateCheckSCF[nPairs, nLarge, nSmall, nProbes, wfxOccupations, nativeOccupations, wfxEnergies, nativeEnergies, wfxLarge, nativeLarge, wfxSmall, nativeSmall, largeValues, smallValues, tolerances] mirrors aim_state_check_scf. For a Kramers-restricted four-component SCF reference it compares the pair occupations and energies, the spin-summed primitive 1-RDMs D(p, q) = sum_k n_k sum_c Q[k][p][c] Q[k][q][c] of the large and the small component, and the density at the probe points, of a WFX (the wfx arguments) and of the source program's own orbitals (the native arguments), both on one shared primitive basis. The quaternion coefficients are rank-3 arrays {nPairs, nPrim, 4} or flat row-major lists, and largeValues and smallValues, the primitives at the probe points, are rank-2 arrays {nProbes, nPrim} or flat lists. tolerances is None, which selects the published bounds {1*^-13, 1*^-13, 1*^-10, 1*^-12, 1*^-12, 2*^-10, 2*^-11}, a list of the seven values, or an Association with the keys occupation_atol, occupation_rtol, energy_atol, energy_rtol, rdm_relative_frobenius, density_atol and density_rtol; each must be a finite positive real. The result is an Association with the keys of aim_state_scf_report in the C order, computed in machine precision by whole-array operations (Dot, Total, Norm) and independently of libaim; invalid or non-finite input gives a Failure. Entries of moderate size are assumed: the C function guards the norms against overflow, this one does not.";
aimHermiteCoulombR0::usage = "aimHermiteCoulombR0[lTop, p, rpc] evaluates (2 Pi / p) R_{t,u,v}^{(0)}(p, P - r) for all t + u + v <= lTop.";
aimEvalMaxwellFieldsBatch::usage = "aimEvalMaxwellFieldsBatch[wfn, pts, puncturedAtomA] evaluates exact Boys-Hermite potentials phi, electric fields E = -grad phi, and punctured 3D IQA integrand u_IQA.";
aimIntegrateAtomAdaptive::usage = "aimIntegrateAtomAdaptive[wfn, atom, nTheta, nPhi, tolN, tolE, maxRays, computeIQA] integrates one basin (0-based atom) over every in-basin segment, adaptively in angle and radius, and reports the achieved error estimates.";
aimRayBasinIntegrals::usage = "aimRayBasinIntegrals[wfn, atom, dir, tolN, tolE, computeIQA] gives {N, dx, dy, dz, volume, G, K, VIQA, errN, errL, errE} per steradian of one direction.";
aimIntegrateAttractorBasin::usage = "aimIntegrateAttractorBasin[wfn, attractorXYZ, target, nTheta, nPhi, tolN, maxRays] integrates, without IQA, the basin of attractor target (0-based) in a list of density maxima using the native steepest-ascent ray cubature; compare with aimCIntegrateAttractorBasinRay for C17 parity. The C17 aim_integrate_attractor_basin default uses Biegler–König natural flow.";
aimIntegrateBasins::usage = "aimIntegrateBasins[wfn, nTheta, nPhi, nRad, computeIQA] integrates honest unforced atomic basin properties (N, q, dipole, G, K, L, E_virial, V_IQA, E_IQA).";
aimIASGaussMaxwellZeroODE::usage = "aimIASGaussMaxwellZeroODE[wfn, atomCup, atomOther, rBallBohr, nCheb, mFourier] solves nabla(rho).n == 0 on the 2D IAS patch inside B_{R_ball} via analytical-Hessian Chebyshev-Fourier collocation and evaluates Q(Omega_cup) & N(Omega_cup) from 2D Gauss-Maxwell Boys electric flux with zero ODEs.";
aimIntegrateBasinsZeroODE::usage = "aimIntegrateBasinsZeroODE[wfn, nTheta, nPhi, nRad, computeIQA] is a compatibility name for aimIntegrateBasins, including its steepest-ascent ray integration.";
aimGA44MetricSig::usage = "aimGA44MetricSig[] returns the 8-generator West-Coast G_{4,4,0} signature {+1,-1,-1,-1,+1,-1,+1,+1}.";
aimMV44Blade::usage = "aimMV44Blade[mask, coeff] constructs a 256-component G_{4,4,0} multivector with coeff at bitmask 0..255.";
aimMV44GP::usage = "aimMV44GP[a, b] evaluates the exact geometric product in West-Coast G_{4,4,0}.";
aimMV44Wedge::usage = "aimMV44Wedge[a, b] evaluates the exterior wedge product in G_{4,4,0}.";
aimMV44LContract::usage = "aimMV44LContract[a, b] evaluates Dorst's left contraction A _| B in G_{4,4,0}.";
aimMV44Reverse::usage = "aimMV44Reverse[a] evaluates reversion ~A in G_{4,4,0}.";
aimMV44NullConformal::usage = "aimMV44NullConformal[] returns <|eo, einf, dvir|> for G_{1,1,0} subset G_{4,4,0}.";
aimDyadic3x3ToWitt44::usage = "aimDyadic3x3ToWitt44[mat3x3] embeds a 3x3 Gibbs dyadic into G_{3,3,0}^+ Grade-2 Witt bivectors B_M = (1/2) sum M_{ij} (w_i ^ w^j).";
aimWitt44ToDyadic3x3::usage = "aimWitt44ToDyadic3x3[mvB] recovers the 3x3 Gibbs dyadic and trace from a G_{3,3,0}^+ Witt bivector.";
aimMaxwellFaradayStress44::usage = "aimMaxwellFaradayStress44[eVec3, bVec3, cAU] builds F = E + c I_4 B and evaluates Maxwell Lagrangian, energy density, Poynting vector, and traction stress. The stressDyadic result is sigma_ij, with outward field momentum flux T_EM^ij = -sigma_ij.";
aimCovariantDipole44::usage = "aimCovariantDipole44[dRaw3, qNet, shiftY3] shifts D_A = d_raw + Q_A e_o via rotor T_{-Y0} = 1 + (1/2) Y_0 ^ e_inf.";
aimDiracPolarMTH::usage = "aimDiracPolarMTH[spinorEven8] computes the Madelung-Takabayasi-Hestenes 4c polar decomposition and electron-sector density Gamma_e = J^0 = |psi_L|^2 + |psi_S|^2 >= 0; this is not the all-particle MC-AIM Gamma.";
aimComptonErfCoulomb::usage = "aimComptonErfCoulomb[r, lambdaC] evaluates the auto-telescoping Compton Erf-Coulomb potential and radial field (exact 1/r when lambdaC <= 0).";
aimComptonPOVMWeight::usage = "aimComptonPOVMWeight[sSigned, meanCurvH, lambdaC] evaluates the curvature-corrected Furry-Compton POVM weight (Heaviside when lambdaC <= 0).";
aimWfnFromSectorPlugin::usage = "aimWfnFromSectorPlugin[pluginAssoc] builds a tagged wavefunction Association from an osp(2 M_F | 2 M_B) -> G_{4,4,0} sector plugin.";
aimH2pLChemMaxDiag::usage = "aimH2pLChemMaxDiag[paramsAssoc] returns the unforced residuals, surface data and unsupported/empirical rung flags of aimH2pLChemMax.";
aimH2pLChemMax::usage = "aimH2pLChemMax[paramsAssoc] integrates both zero-flux basins independently; outputs this model cannot supply (DBOC, HD+ mass asymmetry, atomic energies of unpartitioned terms) are Indeterminate. It evaluates the 15-rung H2+/HD+ summit model with a variational Laguerre-Legendre prolate-spheroidal basis. E_QED_tot contains only the fixed-nucleus electronic leading O(alpha^3) Bethe-log radiative contact term, using the published H2+ table for 0 <= R <= 7 bohr; nuclear recoil and higher radiative orders are omitted.";

Begin["`Private`"];

$aimRootDir = If[$InputFileName =!= "",
  ParentDirectory[DirectoryName[$InputFileName]],
  Directory[]
];

liftPrecisionAIM[x_, prec_] :=
  Which[
    prec === MachinePrecision, N[x],
    TrueQ[x == 0], 0,
    ExactNumberQ[x], N[x, prec],
    True, SetPrecision[x, prec]
  ];

doubleFactorialOdd[n_Integer] :=
  If[n <= 1, 1, Product[k, {k, 1, n, 2}]];

aimVersion[] := <|"major" -> 0, "minor" -> 0, "patch" -> 1|>;

$keithTab35 = {
  {0, 0, 0},
  {1, 0, 0}, {0, 1, 0}, {0, 0, 1},
  {2, 0, 0}, {0, 2, 0}, {0, 0, 2}, {1, 1, 0}, {1, 0, 1}, {0, 1, 1},
  {3, 0, 0}, {0, 3, 0}, {0, 0, 3}, {2, 1, 0}, {2, 0, 1}, {0, 2, 1}, {1, 2, 0}, {1, 0, 2}, {0, 1, 2}, {1, 1, 1},
  {4, 0, 0}, {0, 4, 0}, {0, 0, 4}, {3, 1, 0}, {3, 0, 1}, {1, 3, 0}, {0, 3, 1}, {1, 0, 3}, {0, 1, 3},
  {2, 2, 0}, {2, 0, 2}, {0, 2, 2}, {2, 1, 1}, {1, 2, 1}, {1, 1, 2}
};

$keithTab84 = Join[
  $keithTab35,
  Flatten[Table[{lx, ly, 5 - lx - ly}, {lx, 0, 5}, {ly, 0, 5 - lx}], 1],
  Flatten[Table[{lx, ly, 6 - lx - ly}, {lx, 0, 6}, {ly, 0, 6 - lx}], 1]
];

aimKeithTypeToLXYZ[ptype_Integer] :=
  If[1 <= ptype <= 84, $keithTab84[[ptype]], Failure["InvalidKeithType", <|"Type" -> ptype|>]];

aimLXYZToKeithType[{lx_Integer, ly_Integer, lz_Integer}] := Module[{ltot, pos},
  If[lx < 0 || ly < 0 || lz < 0, Return[Failure["InvalidExponents", <|"Exponents" -> {lx, ly, lz}|>], Module]];
  ltot = lx + ly + lz;
  If[ltot <= 6,
    pos = FirstPosition[$keithTab84, {lx, ly, lz}, None, {1}];
    If[ListQ[pos], First[pos], Failure["InvalidExponents", <|"Exponents" -> {lx, ly, lz}|>]],
    1 + Quotient[ltot * (ltot + 1) * (ltot + 2), 6] + Quotient[lx * (2 * ltot + 3 - lx), 2] + ly
  ]
];

aimLoadConventions[] := Module[{path, raw, matches},
  path = FileNameJoin[{$aimRootDir, "CONVENTIONS.md"}];
  If[!FileExistsQ[path],
    Return[Failure["MissingConventions", <|"Path" -> path|>], Module]
  ];
  raw = Import[path, "Text", CharacterEncoding -> "UTF-8"];
  matches = StringCases[
    raw,
    "<!-- AIM_CONVENTIONS_JSON_BEGIN -->" ~~ Whitespace ~~ "```json" ~~ Whitespace ~~
      body : Shortest[___] ~~ Whitespace ~~ "```" ~~ Whitespace ~~ "<!-- AIM_CONVENTIONS_JSON_END -->" :> body
  ];
  If[Length[matches] =!= 1,
    Return[Failure["InvalidConventionsBlock", <|"Path" -> path|>], Module]
  ];
  ImportString[First[matches], "RawJSON"]
];

aimShellNComp[l_Integer, cart_Integer] :=
  Which[
    l < 0 || l > 6, -1,
    cart == 0, 2 * l + 1,
    cart == 1, Quotient[(l + 1) * (l + 2), 2],
    True, -1
  ];

(* Descending lexicographic Cartesian exponents (lx, ly, lz) for shell l *)
cartesianExponents[l_Integer] :=
  Flatten[
    Table[{ix, iy, l - ix - iy}, {ix, l, 0, -1}, {iy, l - ix, 0, -1}],
    1
  ];

(* Exact general Schlegel-Frisch / Maxwell-Hobson unit-self-overlap Solid Harmonic polynomials for l = 0..6 *)
aimSolidHarmonicTable[l_Integer, cart_Integer] := Module[
  {exps, dfL},
  dfL = doubleFactorialOdd[2 * l - 1];
  If[cart == 1,
    exps = cartesianExponents[l];
    Return[
      Map[
        Function[{e},
          {{Sqrt[dfL / (doubleFactorialOdd[2 * e[[1]] - 1] * doubleFactorialOdd[2 * e[[2]] - 1] * doubleFactorialOdd[2 * e[[3]] - 1])], e}}
        ],
        exps
      ],
      Module
    ]
  ];
  If[l == 1,
    Return[{{{1, {1, 0, 0}}}, {{1, {0, 1, 0}}}, {{1, {0, 0, 1}}}}, Module]
  ];
  Table[
    Module[{ma = Abs[m], assoc = <||>, k, zPow0, cLeg, a, b, c, cR2, q, halfQ, sgnQ, cf, key, terms, norm2, invN},
      Do[
        zPow0 = l - ma - 2 * k;
        cLeg = ((-1)^k) * Factorial[2 * l - 2 * k] / ((2^l) * Factorial[k] * Factorial[l - k] * Factorial[zPow0]);
        Do[
          c = k - a - b;
          cR2 = Factorial[k] / (Factorial[a] * Factorial[b] * Factorial[c]);
          Do[
            halfQ = If[m < 0, Quotient[q - 1, 2], Quotient[q, 2]];
            sgnQ = (-1)^halfQ;
            cf = cLeg * cR2 * sgnQ * Binomial[ma, q];
            key = {2 * a + (ma - q), 2 * b + q, 2 * c + zPow0};
            assoc[key] = Lookup[assoc, Key[key], 0] + cf,
            {q, If[m < 0, 1, 0], ma, 2}
          ],
          {a, 0, k}, {b, 0, k - a}
        ],
        {k, 0, Quotient[l - ma, 2]}
      ];
      terms = Select[KeyValueMap[Function[{kv, vv}, {vv, kv}], assoc], !TrueQ[#[[1]] == 0] &];
      norm2 = Sum[
        Module[{sx = t1[[2, 1]] + t2[[2, 1]], sy = t1[[2, 2]] + t2[[2, 2]], sz = t1[[2, 3]] + t2[[2, 3]]},
          If[EvenQ[sx] && EvenQ[sy] && EvenQ[sz],
            t1[[1]] * t2[[1]] * (doubleFactorialOdd[sx - 1] * doubleFactorialOdd[sy - 1] * doubleFactorialOdd[sz - 1]) / dfL,
            0
          ]
        ],
        {t1, terms}, {t2, terms}
      ];
      invN = 1 / Sqrt[norm2];
      Map[Function[{trm}, {Simplify[trm[[1]] * invN], trm[[2]]}], terms]
    ],
    {m, -l, l}
  ]
];

(* Cancellation-free Boys vector F_0..F_mMax at machine or arbitrary precision *)
boysVectorInternal[mMax_Integer, tVal_, defaultPrec_: 50] := Module[
  {prec, t, fVec, inv2T, expMT, mSeed, twoT, denom, term, sum, k, eps, fm, m},
  If[tVal === 0 || TrueQ[tVal == 0],
    prec = If[Precision[tVal] === Infinity, Infinity, Precision[tVal]];
    Return[
      Table[If[prec === Infinity, 1 / (2 * j + 1), liftPrecisionAIM[1 / (2 * j + 1), prec]], {j, 0, mMax}],
      Module
    ]
  ];
  prec = Which[
    Developer`MachineRealQ[tVal], MachinePrecision,
    ExactNumberQ[tVal], defaultPrec,
    True, Precision[tVal]
  ];
  t = liftPrecisionAIM[tVal, prec];
  eps = If[prec === MachinePrecision, 1.*^-16, 10^(-prec - 2)];
  fVec = ConstantArray[liftPrecisionAIM[0, prec], mMax + 1];

  (* at machine precision the asymptotic form stays below 1e-13 relative from t = 62 only for m <= 13 *)
  If[t >= If[prec === MachinePrecision, If[mMax > 13, 120, 62], 2.5 * prec + 12],
    inv2T = 1 / (2 * t);
    fVec[[1]] = Sqrt[liftPrecisionAIM[Pi, prec] / t] / 2;
    Do[
      fVec[[m + 1]] = (2 * m - 1) * inv2T * fVec[[m]],
      {m, 1, mMax}
    ];
    Return[fVec, Module]
  ];

  expMT = Exp[-t];
  mSeed = mMax + If[prec === MachinePrecision, 14, Ceiling[0.6 * prec] + 12];
  If[t < If[prec === MachinePrecision, 18, 0.7 * prec + 10],
    twoT = 2 * t;
    denom = liftPrecisionAIM[2 * mSeed + 1, prec];
    term = 1 / denom;
    sum = term;
    Do[
      denom = denom + 2;
      term = term * twoT / denom;
      sum = sum + term;
      If[Abs[term] <= eps * Abs[sum], Break[]],
      {k, 1, 260}
    ];
    fm = expMT * sum;
    If[mSeed <= mMax, fVec[[mSeed + 1]] = fm];
    Do[
      fm = (twoT * fm + expMT) / (2 * m + 1);
      If[m <= mMax, fVec[[m + 1]] = fm],
      {m, mSeed - 1, 0, -1}
    ],
    inv2T = 1 / (2 * t);
    fVec[[1]] = (Sqrt[liftPrecisionAIM[Pi, prec] / t] / 2) * Erf[Sqrt[t]];
    Do[
      fVec[[m + 2]] = ((2 * m + 1) * fVec[[m + 1]] - expMT) * inv2T,
      {m, 0, mMax - 1}
    ]
  ];
  fVec
];

aimBoysF[m_Integer, tVal_] :=
  If[!NumericQ[tVal],
    Integrate[u^(2 * m) * Exp[-tVal * u^2], {u, 0, 1}],
    Last[boysVectorInternal[m, tVal]]
  ];

aimBoysBatch[mMax_Integer, tList_List] :=
  Map[Function[{tv}, boysVectorInternal[mMax, tv]], tList];

(* McMurchie-Davidson 1D Hermite expansion coefficients E_t^{i,j} *)
md1DTable[la_Integer, lb_Integer, p_, pa_, pb_, kab1D_] := Module[{lSum, tab, inv2p, i, j, t, val},
  lSum = la + lb;
  tab = ConstantArray[0, {la + 1, lb + 1, lSum + 2}];
  tab[[1, 1, 1]] = kab1D;
  inv2p = 1 / (2 * p);
  Do[
    Do[
      val = pa * tab[[i + 1, 1, t + 1]] + (t + 1) * tab[[i + 1, 1, t + 2]];
      If[t > 0, val = val + inv2p * tab[[i + 1, 1, t]]];
      tab[[i + 2, 1, t + 1]] = val,
      {t, 0, i + 1}
    ],
    {i, 0, la - 1}
  ];
  Do[
    Do[
      Do[
        val = pb * tab[[i + 1, j + 1, t + 1]] + (t + 1) * tab[[i + 1, j + 1, t + 2]];
        If[t > 0, val = val + inv2p * tab[[i + 1, j + 1, t]]];
        tab[[i + 1, j + 2, t + 1]] = val,
        {t, 0, i + j + 1}
      ],
      {j, 0, lb - 1}
    ],
    {i, 0, la}
  ];
  tab[[All, All, 1 ;; lSum + 1]]
];

tuvIndex1Based[t_Integer, u_Integer, v_Integer] := Module[{s, rem},
  s = t + u + v;
  rem = u + v;
  Quotient[s * (s + 1) * (s + 2), 6] + Quotient[rem * (rem + 1), 2] + v + 1
];

aimHermiteCoulombR0[lTop_Integer, p_, rpc_List] := Module[
  {prec, xpc, ypc, zpc, r2, fVec, pref, m2pPow, rz, ryz, rx, n, v, u, t, remMax, nTuv, out},
  prec = If[AllTrue[Join[{p}, rpc], Developer`MachineRealQ], MachinePrecision, Max[Precision /@ Select[Join[{p}, rpc], !ExactNumberQ[#] &] /. -Infinity -> 50]];
  {xpc, ypc, zpc} = Map[Function[{q}, liftPrecisionAIM[q, prec]], rpc];
  r2 = xpc^2 + ypc^2 + zpc^2;
  fVec = boysVectorInternal[lTop, p * r2, If[prec === MachinePrecision, 50, prec]];
  pref = 2 * liftPrecisionAIM[Pi, prec] / liftPrecisionAIM[p, prec];
  rz = ConstantArray[0, {lTop + 1, lTop + 1}];
  m2pPow = 1;
  Do[
    rz[[n + 1, 1]] = pref * m2pPow * fVec[[n + 1]];
    m2pPow = m2pPow * (-2 * p),
    {n, 0, lTop}
  ];
  Do[
    Do[
      rz[[n + 1, v + 2]] = zpc * rz[[n + 2, v + 1]] + If[v > 0, v * rz[[n + 2, v]], 0],
      {n, 0, lTop - v - 1}
    ],
    {v, 0, lTop - 1}
  ];
  ryz = ConstantArray[0, {lTop + 1, lTop + 1, lTop + 1}];
  Do[
    Do[ryz[[n + 1, 1, v + 1]] = rz[[n + 1, v + 1]], {n, 0, lTop - v}],
    {v, 0, lTop}
  ];
  Do[
    Do[
      Do[
        ryz[[n + 1, u + 2, v + 1]] = ypc * ryz[[n + 2, u + 1, v + 1]] + If[u > 0, u * ryz[[n + 2, u, v + 1]], 0],
        {n, 0, lTop - u - v - 1}
      ],
      {v, 0, lTop - u - 1}
    ],
    {u, 0, lTop - 1}
  ];
  nTuv = Quotient[(lTop + 1) * (lTop + 2) * (lTop + 3), 6];
  out = ConstantArray[0, nTuv];
  Do[
    Do[
      remMax = lTop - u - v;
      rx = ConstantArray[0, {remMax + 1, remMax + 1}];
      Do[rx[[n + 1, 1]] = ryz[[n + 1, u + 1, v + 1]], {n, 0, remMax}];
      Do[
        Do[
          rx[[n + 1, t + 2]] = xpc * rx[[n + 2, t + 1]] + If[t > 0, t * rx[[n + 2, t]], 0],
          {n, 0, remMax - t - 1}
        ],
        {t, 0, remMax - 1}
      ];
      Do[
        out[[tuvIndex1Based[t, u, v]]] = rx[[1, t + 1]],
        {t, 0, remMax}
      ],
      {v, 0, lTop - u}
    ],
    {u, 0, lTop}
  ];
  out
];

(*
 * Build a GTO wavefunction Association mirroring aim_wfn_create_gto:
 *   "atomicZ"       : {Z1, ...}
 *   "atomXYZ"       : {{x1,y1,z1}, ...}
 *   "shells"        : {<|"atom"->1, "l"->0, "exponents"->{...}, "coeffs"->{...}|>, ...} (1-based atom index)
 *   "cart"          : 0 (Spherical) or 1 (Cartesian)
 *   "coeffsAreNorm" : 1 or 0
 *   "noOcc"         : {n1, ...}
 *   "noC"           : matrix [nNO, nao]
 *   "cumulantModes" : optional list of <|"lambda" -> lam, "aoMat" -> M|>
 *)
(* shells of angular momentum 0..6 only, as aim_wfn_create_gto *)
aimShellsSupportedQ[spec_Association] :=
  AllTrue[Lookup[spec["shells"], "l"], IntegerQ[#] && 0 <= # <= 6 &];

aimCreateGTOWfn[spec_Association] /; !aimShellsSupportedQ[spec] :=
  Failure["UnsupportedAngularMomentum", <|"l" -> Lookup[spec["shells"], "l"], "Maximum" -> 6|>];

(* exponents in [1*^-30, 1*^30] and every other number real and finite, as aim_wfn_create_gto *)
aimRealsQ[list_] := AllTrue[Flatten[{list}], NumericQ[#] && Element[N[#], Reals] &];
aimSpecNumbersQ[spec_Association] := aimRealsQ[{spec["atomicZ"], spec["atomXYZ"], spec["noOcc"], spec["noC"],
    Lookup[spec["shells"], "exponents"], Lookup[spec["shells"], "coeffs"]}] &&
  AllTrue[Flatten[Lookup[spec["shells"], "exponents"]], 1.*^-30 <= N[#] <= 1.*^30 &];

aimCreateGTOWfn[spec_Association] /; aimShellsSupportedQ[spec] && !aimSpecNumbersQ[spec] :=
  Failure["InvalidNumber", <||>];

aimCreateGTOWfn[spec_Association] := Module[
  {cart, coeffsNorm, shells, atomXYZ, aoList, rawPrims, is, sh, aIdx, center, l, exps, cfs,
   polyTab, nComp, k, pTerms, ip, al, cf, radNorm, termScale, nao, dm1AO, noOcc, noC, modes},
  cart = Lookup[spec, "cart", 0];
  coeffsNorm = Lookup[spec, "coeffsAreNorm", 1];
  atomXYZ = spec["atomXYZ"];
  shells = spec["shells"];
  aoList = {};
  rawPrims = {};
  Do[
    sh = shells[[is]];
    aIdx = sh["atom"];
    center = atomXYZ[[aIdx]];
    l = sh["l"];
    exps = sh["exponents"];
    cfs = sh["coeffs"];
    polyTab = aimSolidHarmonicTable[l, cart];
    nComp = Length[polyTab];
    Do[
      pTerms = polyTab[[k]];
      AppendTo[
        aoList,
        Flatten[
          Table[
            al = exps[[ip]];
            cf = cfs[[ip]];
            radNorm = If[coeffsNorm == 1,
              ((2 * al / Pi)^(3/4)) * Sqrt[((4 * al)^l) / doubleFactorialOdd[2 * l - 1]],
              1
            ];
            Map[
              Function[{pt},
                <|"center" -> center, "alpha" -> al, "weight" -> cf * radNorm * pt[[1]], "expXYZ" -> pt[[2]]|>
              ],
              pTerms
            ],
            {ip, 1, Length[exps]}
          ],
          1
        ]
      ],
      {k, 1, nComp}
    ],
    {is, 1, Length[shells]}
  ];
  nao = Length[aoList];
  noOcc = spec["noOcc"];
  noC = spec["noC"];
  dm1AO = Transpose[noC] . DiagonalMatrix[noOcc] . noC;
  modes = Lookup[spec, "cumulantModes", Automatic];
  If[modes === Automatic,
    If[TrueQ[Abs[Total[noOcc] - 1] < 10^-12],
      modes = {<|"lambda" -> -1, "aoMat" -> dm1AO|>},
      modes = {}
    ]
  ];
  <|
    "atomicZ" -> spec["atomicZ"],
    "atomXYZ" -> atomXYZ,
    "cart" -> cart,
    "nao" -> nao,
    "aoTerms" -> aoList,
    "noOcc" -> noOcc,
    "noC" -> noC,
    "dm1AO" -> dm1AO,
    "cumulantModes" -> modes
  |>
];

(* Evaluate 1D monomial x^k Exp[-a x^2] and its 1st & 2nd derivatives cleanly at x = 0 *)
monomialGaussJet1D[k_Integer, a_, x_] := Module[{arg, e, xk, d1, d2},
  arg = a * x^2;
  If[Developer`MachineRealQ[arg] && arg > 220.0,
    Return[{0.0, 0.0, 0.0}, Module]
  ];
  e = Exp[-arg];
  xk = If[k == 0, 1, x^k];
  d1 = (If[k == 0, 0, If[k == 1, 1, k * x^(k - 1)]] - 2 * a * x * xk) * e;
  d2 = (
    If[k <= 1, 0, If[k == 2, 2, k * (k - 1) * x^(k - 2)]]
    - 2 * a * (2 * k + 1) * xk
    + 4 * (a^2) * (x^2) * xk
  ) * e;
  {xk * e, d1, d2}
];

aimDerivOrderFailure[derivOrder_] := Failure["DerivativeOrder", <|"DerivOrder" -> derivOrder, "Maximum" -> 2, "Code" -> -1|>];

aimEvalAOJet[wfn_Association, xyz_List, derivOrder_Integer: 0] := Module[
  {isMach, nao, aoTerms, nCompJet, out, mu, terms, acc, trm, dx, dy, dz, r2, al, wt, lx, ly, lz, jx, jy, jz},
  (* orders above 2 are not mirrored here, and negative ones mean nothing: refuse rather than return another jet *)
  If[derivOrder < 0 || derivOrder > 2, Return[aimDerivOrderFailure[derivOrder], Module]];
  isMach = AnyTrue[xyz, Developer`MachineRealQ];
  nao = wfn["nao"];
  aoTerms = wfn["aoTerms"];
  nCompJet = Which[derivOrder <= 0, 1, derivOrder == 1, 4, True, 10];
  out = ConstantArray[If[isMach, 0.0, 0], {nCompJet, nao}];
  Do[
    terms = aoTerms[[mu]];
    acc = ConstantArray[If[isMach, 0.0, 0], nCompJet];
    Do[
      trm = terms[[it]];
      {dx, dy, dz} = xyz - trm["center"];
      al = trm["alpha"];
      r2 = dx^2 + dy^2 + dz^2;
      If[isMach && TrueQ[al * r2 > 220.0], Continue[]];
      wt = trm["weight"];
      {lx, ly, lz} = trm["expXYZ"];
      jx = monomialGaussJet1D[lx, al, dx];
      jy = monomialGaussJet1D[ly, al, dy];
      jz = monomialGaussJet1D[lz, al, dz];
      acc[[1]] = acc[[1]] + wt * jx[[1]] * jy[[1]] * jz[[1]];
      If[nCompJet >= 4,
        acc[[2]] = acc[[2]] + wt * jx[[2]] * jy[[1]] * jz[[1]];
        acc[[3]] = acc[[3]] + wt * jx[[1]] * jy[[2]] * jz[[1]];
        acc[[4]] = acc[[4]] + wt * jx[[1]] * jy[[1]] * jz[[2]]
      ];
      If[nCompJet >= 10,
        acc[[5]]  = acc[[5]]  + wt * jx[[3]] * jy[[1]] * jz[[1]]; (* xx *)
        acc[[6]]  = acc[[6]]  + wt * jx[[2]] * jy[[2]] * jz[[1]]; (* xy *)
        acc[[7]]  = acc[[7]]  + wt * jx[[2]] * jy[[1]] * jz[[2]]; (* xz *)
        acc[[8]]  = acc[[8]]  + wt * jx[[1]] * jy[[3]] * jz[[1]]; (* yy *)
        acc[[9]]  = acc[[9]]  + wt * jx[[1]] * jy[[2]] * jz[[2]]; (* yz *)
        acc[[10]] = acc[[10]] + wt * jx[[1]] * jy[[1]] * jz[[3]]  (* zz *)
      ],
      {it, 1, Length[terms]}
    ];
    out[[All, mu]] = If[isMach, Chop[acc, 10^-140], acc],
    {mu, 1, nao}
  ];
  out
];

aimEvalDensityPoint[wfn_Association, xyz_List, derivOrder_Integer, needKin_Integer] := Module[
  {isMach, chopFn, req, jet, noC, occ, p0, px, py, pz, pxx, pxy, pxz, pyy, pyz, pzz, plap, rho, gKin, kKin, lap, grad, hess},
  If[derivOrder < 0 || derivOrder > 2, Return[aimDerivOrderFailure[derivOrder], Module]];
  isMach = AnyTrue[xyz, Developer`MachineRealQ];
  chopFn = If[isMach, Function[{v}, Chop[v, 10^-140]], Identity];
  req = Max[derivOrder, If[needKin != 0, 2, 0]];
  jet = aimEvalAOJet[wfn, xyz, req];
  noC = wfn["noC"];
  occ = wfn["noOcc"];
  p0 = chopFn[noC . jet[[1]]];
  rho = chopFn[occ . (p0 * p0)];
  If[req == 0,
    Return[<|"rho" -> rho|>, Module]
  ];
  px = chopFn[noC . jet[[2]]]; py = chopFn[noC . jet[[3]]]; pz = chopFn[noC . jet[[4]]];
  grad = 2 * chopFn[{occ . (p0 * px), occ . (p0 * py), occ . (p0 * pz)}];
  If[req == 1,
    Return[<|"rho" -> rho, "grad" -> grad|>, Module]
  ];
  pxx = chopFn[noC . jet[[5]]]; pxy = chopFn[noC . jet[[6]]]; pxz = chopFn[noC . jet[[7]]];
  pyy = chopFn[noC . jet[[8]]]; pyz = chopFn[noC . jet[[9]]]; pzz = chopFn[noC . jet[[10]]];
  plap = pxx + pyy + pzz;
  gKin = (1/2) * (occ . (px * px + py * py + pz * pz));
  kKin = -(1/2) * (occ . (p0 * plap));
  lap = 4 * (gKin - kKin);
  hess = 2 * {
    {occ . (px * px + p0 * pxx), occ . (px * py + p0 * pxy), occ . (px * pz + p0 * pxz)},
    {occ . (px * py + p0 * pxy), occ . (py * py + p0 * pyy), occ . (py * pz + p0 * pyz)},
    {occ . (px * pz + p0 * pxz), occ . (py * pz + p0 * pyz), occ . (pz * pz + p0 * pzz)}
  };
  <|
    "rho" -> rho,
    "grad" -> grad,
    "hess" -> hess,
    "lap" -> lap,
    "G" -> gKin,
    "K" -> kKin,
    "L" -> kKin - gKin
  |>
];

aimEvalDensityBatch[wfn_Association, pts_List, derivOrder_Integer: 0, needKin_Integer: 0] :=
  If[derivOrder < 0 || derivOrder > 2, aimDerivOrderFailure[derivOrder],
    Map[Function[{pt}, aimEvalDensityPoint[wfn, pt, derivOrder, needKin]], pts]];

(* Newton step H^-1 g in the eigenbasis of H, with no absolute threshold; None where H vanishes.
   Mirrors aim_newton_step3 with the sign of the correction to subtract *)
aimNewtonStep3[h_, g_] := Module[{evals, evecs, big, v, gk, lam},
  {evals, evecs} = Eigensystem[N[h]];
  big = Max[Abs[evals]];
  If[!(big > 0), Return[None, Module]];
  Total[Table[
    v = Normalize[evecs[[k]]];
    gk = v . N[g];
    lam = evals[[k]];
    If[Abs[lam] < 10^-10 big && Abs[gk] < 10^-12 big, {0., 0., 0.},
      If[Abs[lam] < 10^-14 big, lam = If[lam < 0, -1, 1] 10^-14 big];
      v gk / lam],
    {k, 3}]]
];

(* Refine a 3D critical point of rho(r) and apply the sampled local test; the name "Certify" is historical.
   status is 0 when the iteration converged, else -6 *)
aimCertifyCriticalPoint[wfn_Association, seedXYZ_List, halfWidth_: 1.*^-4] := Module[
  {x, it, ptData, g, h, step, len, eigs, evals, evecs, big, rank, sig, cpType, rad, invH, corners, maxDiffH, yPt,
   kRad, bound, passed, left, converged},
  x = N[seedXYZ];
  Do[
    ptData = aimEvalDensityPoint[wfn, x, 2, 0];
    g = ptData["grad"];
    h = (1/2) (ptData["hess"] + Transpose[ptData["hess"]]);
    step = aimNewtonStep3[h, g];
    If[step === None, Break[]];
    len = Norm[step];
    If[!(len >= 10^-12), Break[]];
    If[len > 0.25, step = 0.25 step / len];
    x = x - step,
    {it, 1, 35}
  ];
  ptData = aimEvalDensityPoint[wfn, x, 2, 0];
  g = ptData["grad"];
  h = (1/2) * (ptData["hess"] + Transpose[ptData["hess"]]);
  left = aimNewtonStep3[h, g];
  converged = If[left === None,
    TrueQ[ptData["rho"] > 0] && AllTrue[Join[g, Flatten[h]], (# === 0 || # === 0.) &],
    TrueQ[Norm[left] < 10^-8]];
  {evals, evecs} = Eigensystem[N[h]];
  evecs = Map[Normalize, evecs];
  eigs = Sort[evals];
  big = Max[Abs[evals]];
  rank = If[big > 0, Count[eigs, _?(Abs[#] > 10^-10 big &)], 0];
  sig = If[big > 0, Count[eigs, _?(# > 10^-10 big &)] - Count[eigs, _?(# < -10^-10 big &)], 0];
  cpType = Which[
    rank < 3, 0,
    sig == -3, 1,
    sig == -1, 2,
    sig == 1, 3,
    sig == 3, 4,
    True, 0
  ];
  rad = If[N[halfWidth] > 0, N[halfWidth], 1.*^-4];
  passed = 0;
  kRad = -1.0;
  If[converged && rank == 3 && ptData["rho"] > 0,
    invH = Sum[Outer[Times, evecs[[k]], evecs[[k]]] / evals[[k]], {k, 3}];
    corners = Tuples[{-rad, 0.0, rad}, 3];
    maxDiffH = Max[
      Map[
        Function[{d},
          Norm[invH . (N[aimEvalDensityPoint[wfn, x + d, 2, 0]["hess"]] - N[h]), Infinity]
        ],
        corners
      ]
    ];
    yPt = Norm[invH . N[g], Infinity];
    bound = yPt + 1.25 * maxDiffH * rad;
    If[bound < rad && 1.25 * maxDiffH < 1.0, passed = 1; kRad = bound]
  ];
  <|
    "xyz" -> x,
    "rho" -> ptData["rho"],
    "gradNorm" -> Norm[g],
    "hessEig" -> eigs,
    "laplacian" -> Total[eigs],
    "krawczykRadius" -> kRad,
    "rank" -> rank,
    "signature" -> sig,
    "type" -> cpType,
    "localTestPassed" -> passed,
    "certified" -> passed, (* deprecated key *)
    "status" -> If[converged, 0, -6]
  |>
];

aimTraceBondPath[wfn_Association, bcpXYZ_List, dirSign_Integer, stepBohr_: 0.02, maxSteps_Integer: 400] := Module[
  {ptData, sys, evals, evecs, idxMax, vPos, cur, path, attXYZ, dists, minIdx, step, g1, g2},
  ptData = aimEvalDensityPoint[wfn, bcpXYZ, 2, 0];
  {evals, evecs} = Eigensystem[N[(1/2) * (ptData["hess"] + Transpose[ptData["hess"]])]];
  idxMax = First[Ordering[evals, -1]];
  vPos = evecs[[idxMax]] / Norm[evecs[[idxMax]]];
  If[vPos . (wfn["atomXYZ"][[2]] - wfn["atomXYZ"][[1]]) < 0, vPos = -vPos];
  cur = N[bcpXYZ] + dirSign * stepBohr * vPos;
  path = {N[bcpXYZ], cur};
  (* a path ends at an atom's density maximum, which need not lie on its nucleus (hydrogen) *)
  attXYZ = findBasinAttractorsWL[wfn, detectMirrorPlanesWL[wfn]]["attXYZ"];
  minIdx = -1;
  Do[
    dists = Map[Function[{a}, Norm[cur - a]], attXYZ];
    If[Min[dists] < 1.5 * stepBohr,
      minIdx = First[Ordering[dists, 1]] - 1;
      AppendTo[path, attXYZ[[minIdx + 1]]];
      Break[]
    ];
    g1 = N[aimEvalDensityPoint[wfn, cur, 1, 0]["grad"]];
    If[Norm[g1] < 10^-12, Break[]];
    g1 = g1 / Norm[g1];
    g2 = N[aimEvalDensityPoint[wfn, cur + 0.5 * stepBohr * g1, 1, 0]["grad"]];
    If[Norm[g2] < 10^-12, Break[]];
    g2 = g2 / Norm[g2];
    cur = cur + stepBohr * g2;
    AppendTo[path, cur],
    {step, 1, maxSteps - 2}
  ];
  <|"path" -> path, "terminusAtom0Based" -> minIdx|>
];

(* Half the binary exponent of r > 0, toward zero *)
aimHalfExp[r_] := IntegerPart[MantissaExponent[r, 2][[2]] / 2];

(* Scale by an exact power of two in extended precision, then round once to machine precision. *)
aimScaleByTwo[x_, e_Integer] := Quiet[N[SetPrecision[x, 80] 2^e, MachinePrecision], General::munfl];

(* Match the C midpoint: keep equal entries exact and normalize subnormals before averaging. *)
aimInertiaSymmetricAverage[a_, b_] := Module[{x = N[a], y = N[b], big, e},
  If[TrueQ[x == y], Return[x]];
  big = Max[Abs[x], Abs[y]];
  If[big > 0. && big < 2. $MinMachineNumber,
    e = Last[MantissaExponent[big, 2]];
    aimScaleByTwo[0.5 aimScaleByTwo[x, -e] + 0.5 aimScaleByTwo[y, -e], e],
    0.5 x + 0.5 y
  ]
];

aimInertiaAverageRoundBound[a_, b_] := Module[{x = N[a], y = N[b], big, bound},
  If[TrueQ[x == y], Return[0.]];
  big = Max[Abs[x], Abs[y]];
  If[!(big > 0.), Return[0.]];
  bound = $MachineEpsilon big;
  If[bound == 0., bound = N[1/2^1074]];
  bound
];

aimInertiaAddBound[a_, b_] := If[b > $MaxMachineNumber - a, $MaxMachineNumber, a + b];

(* Inertia after an equilibrating diagonal congruence by powers of two; mirrors aim_symmetric_inertia *)
(* one definition: a conditional second rule would let the optional arguments rematch (None taken as tol) *)
aimSymmetricInertia[a_List, err_: None, tol_: 0.] :=
  If[TrueQ[aimInertiaArgumentsQ[a, err, tol]], aimInertiaDecide[a, err, tol], Failure["InertiaArgument", <||>]];

aimInertiaArgumentsQ[a_, err_, tol_] := MatrixQ[a, NumericQ] && 1 <= Length[a] <= 4 &&
  Dimensions[a] === {Length[a], Length[a]} && NumericQ[tol] &&
  (err === None || (MatrixQ[err, NumericQ] && Dimensions[err] === Dimensions[a] && Min[err] >= 0));

aimInertiaDecide[a_, err_, tol_] := Module[
  {n, aN, aS, eS, idx, m, big, sub, s, scale, fixed, k, it, r, step, b, f, e, cut, bMax, matrixScale, eScale,
   nPos, nNeg, nUnd, i, j},
  n = Length[a];
  aN = N[a];
  aS = Table[aimInertiaSymmetricAverage[aN[[i, j]], aN[[j, i]]], {i, n}, {j, n}];
  eS = If[err === None, ConstantArray[0., {n, n}], N[MapThread[Max, {err, Transpose[err]}, 2]]];
  (* a row is dropped as exactly zero only if neither it nor its column holds anything, as in C *)
  idx = Select[Range[n], Max[Abs[aN[[#]]], Abs[aN[[All, #]]], eS[[#]], eS[[All, #]]] > 0 &];
  m = Length[idx];
  {nPos, nNeg, nUnd} = {0, 0, 0};
  If[m > 0,
    big = Max[Abs[aN], eS];
    sub = aS[[idx, idx]];
    If[err === None,
      s = Abs[sub];
      scale = s,
      s = Table[
        Max[
          aimInertiaAddBound[eS[[idx[[i]], idx[[j]]]],
            aimInertiaAverageRoundBound[aN[[idx[[i]], idx[[j]]]], aN[[idx[[j]], idx[[i]]]]]],
          $MachineEpsilon Abs[sub[[i, j]]]
        ],
        {i, m}, {j, m}
      ];
      scale = MapThread[If[#1 > 0., #1, Abs[#2]] &, {s, Abs[sub]}, 2]
    ];
    fixed = If[err === None, Map[Max[Abs[#]] <= 64 $MachineEpsilon big &, sub], ConstantArray[False, m]];
    k = Map[If[#, -aimHalfExp[big], 0] &, fixed];
    Do[
      step = Table[
        If[fixed[[i]], 0,
          r = Max[Table[aimScaleByTwo[scale[[i, j]], k[[i]] + k[[j]]], {j, m}]];
          If[r > 0, -aimHalfExp[r], 0]],
        {i, m}];
      k += step;
      If[Max[Abs[step]] == 0, Break[]],
      {it, 64}];
    b = Table[aimScaleByTwo[sub[[i, j]], k[[i]] + k[[j]]], {i, m}, {j, m}];
    f = Max[Table[Total[Table[aimScaleByTwo[s[[i, j]], k[[i]] + k[[j]]], {j, m}]], {i, m}]];
    bMax = Max[Abs[Flatten[b]]];
    matrixScale = Max[bMax, f];
    If[matrixScale > 0.,
      eScale = Last[MantissaExponent[matrixScale, 2]];
      b = Map[aimScaleByTwo[#, -eScale] &, b, {2}];
      bMax = aimScaleByTwo[bMax, -eScale];
      f = aimScaleByTwo[f, -eScale]
    ];
    e = Eigenvalues[b];
    cut = If[err === None, If[tol > 0, tol, 1.*^-10] Max[Abs[e]], f + 8 m $MachineEpsilon Max[Abs[b]]];
    nPos = Count[e, _?(# > cut &)];
    nNeg = Count[e, _?(# < -cut &)];
    nUnd = m - nPos - nNeg
  ];
  <|"nPos" -> nPos, "nNeg" -> nNeg, "nZero" -> n - m, "nUndetermined" -> nUnd, "status" -> If[nUnd == 0, 0, -6]|>
];

aimInertiaEigenvalues[a_] := Module[{n = Length[a], h, big, eScale, vals},
  h = Table[aimInertiaSymmetricAverage[a[[i, j]], a[[j, i]]], {i, n}, {j, n}];
  big = Max[Abs[Flatten[h]]];
  If[!(big > 0.), Return[ConstantArray[0., n]]];
  If[big < 2. $MinMachineNumber || big > $MaxMachineNumber / 4.,
    eScale = Last[MantissaExponent[big, 2]];
    vals = Eigenvalues[Map[aimScaleByTwo[#, -eScale] &, h, {2}]];
    Sort[Map[aimScaleByTwo[#, eScale] &, vals]],
    Sort[Eigenvalues[h]]
  ]
];

aimSpacetimeSylvester4D[hess4x4_List, eigTol_: 1.*^-10] := Module[{in},
  in = aimSymmetricInertia[hess4x4, None, eigTol];
  <|"rank" -> in["nPos"] + in["nNeg"], "signature" -> in["nPos"] - in["nNeg"], "status" -> in["status"],
    "eigenvalues" -> aimInertiaEigenvalues[hess4x4]|>
];

(* Exact potential & electric field of an AO symmetric mode matrix M at target points *)
evalAOModePotFieldSingle[wfn_Association, aoMat_List, pt_List] := Module[
  {nao, aoTerms, mu, nu, mVal, termsA, termsB, ta, tb, aa, ab, ca, cb, wa, wb,
   la, lb, p, muRed, abVec, kab, pCtr, pa, pb, ex, ey, ez, lSum, r0, phiAcc, exAcc, eyAcc, ezAcc,
   t, u, v, coeffH, id0},
  nao = wfn["nao"];
  aoTerms = wfn["aoTerms"];
  phiAcc = 0; exAcc = 0; eyAcc = 0; ezAcc = 0;
  Do[
    Do[
      mVal = If[mu == nu, aoMat[[mu, mu]], aoMat[[mu, nu]] + aoMat[[nu, mu]]];
      If[TrueQ[Abs[mVal] < 10^-16], Continue[]];
      termsA = aoTerms[[mu]];
      termsB = aoTerms[[nu]];
      Do[
        Do[
          aa = ta["alpha"]; ab = tb["alpha"];
          ca = ta["center"]; cb = tb["center"];
          p = aa + ab;
          muRed = (aa * ab) / p;
          abVec = ca - cb;
          kab = If[Developer`MachineRealQ[muRed] && TrueQ[muRed * (abVec . abVec) > 220.0], 0.0, Exp[-muRed * (abVec . abVec)]];
          If[TrueQ[kab < 10^-16], Continue[]];
          pCtr = (aa * ca + ab * cb) / p;
          pa = pCtr - ca; pb = pCtr - cb;
          la = ta["expXYZ"]; lb = tb["expXYZ"];
          ex = md1DTable[la[[1]], lb[[1]], p, pa[[1]], pb[[1]], 1];
          ey = md1DTable[la[[2]], lb[[2]], p, pa[[2]], pb[[2]], 1];
          ez = md1DTable[la[[3]], lb[[3]], p, pa[[3]], pb[[3]], kab];
          lSum = Total[la] + Total[lb];
          r0 = aimHermiteCoulombR0[lSum + 1, p, pCtr - pt];
          wa = ta["weight"]; wb = tb["weight"];
          Do[
            Do[
              Do[
                coeffH = mVal * wa * wb *
                  ex[[la[[1]] + 1, lb[[1]] + 1, t + 1]] *
                  ey[[la[[2]] + 1, lb[[2]] + 1, u + 1]] *
                  ez[[la[[3]] + 1, lb[[3]] + 1, v + 1]];
                If[!TrueQ[coeffH == 0],
                  phiAcc = phiAcc + coeffH * r0[[tuvIndex1Based[t, u, v]]];
                  exAcc  = exAcc  + coeffH * r0[[tuvIndex1Based[t + 1, u, v]]];
                  eyAcc  = eyAcc  + coeffH * r0[[tuvIndex1Based[t, u + 1, v]]];
                  ezAcc  = ezAcc  + coeffH * r0[[tuvIndex1Based[t, u, v + 1]]]
                ],
                {v, 0, la[[3]] + lb[[3]]}
              ],
              {u, 0, la[[2]] + lb[[2]]}
            ],
            {t, 0, la[[1]] + lb[[1]]}
          ],
          {tb, termsB}
        ],
        {ta, termsA}
      ],
      {nu, mu, nao}
    ],
    {mu, 1, nao}
  ];
  <|"phiPlus" -> phiAcc, "EPlus" -> {exAcc, eyAcc, ezAcc}|>
];

aimEvalMaxwellFieldsBatch[wfn_Association, pts_List, puncturedAtomA_Integer: -1] := Module[
  {dm1AO, modes, atomicZ, atomXYZ, nAtoms},
  dm1AO = wfn["dm1AO"];
  modes = wfn["cumulantModes"];
  atomicZ = wfn["atomicZ"];
  atomXYZ = wfn["atomXYZ"];
  nAtoms = Length[atomicZ];
  Map[
    Function[{pt},
      Module[{el, phiE, eE, phiNuc, eNucList, c, diff, rDist, phiTot, eTot, a1, eReg, uCl, uXC, md, mf},
        el = evalAOModePotFieldSingle[wfn, dm1AO, pt];
        phiE = -el["phiPlus"];
        eE = -el["EPlus"];
        phiNuc = 0;
        eNucList = Table[
          diff = pt - atomXYZ[[c]];
          rDist = Sqrt[diff . diff];
          phiNuc = phiNuc + atomicZ[[c]] / rDist;
          atomicZ[[c]] * diff / (rDist^3),
          {c, 1, nAtoms}
        ];
        phiTot = phiNuc + phiE;
        eTot = Total[eNucList] + eE;
        uCl = 0; uXC = 0;
        If[puncturedAtomA >= 0 && puncturedAtomA < nAtoms,
          a1 = puncturedAtomA + 1;
          eReg = Total[Delete[eNucList, a1]] + eE;
          uCl = 2 * (eNucList[[a1]] . eReg) + (eReg . eReg) -
            Total[Map[Function[{v}, v . v], Delete[eNucList, a1]]];
          Do[
            mf = evalAOModePotFieldSingle[wfn, md["aoMat"], pt];
            uXC = uXC + md["lambda"] * (mf["EPlus"] . mf["EPlus"]),
            {md, modes}
          ]
        ];
        <|
          "phiTot" -> phiTot,
          "ETot" -> eTot,
          "phiE" -> phiE,
          "EE" -> eE,
          "uIQA" -> (uCl + uXC) / (8 * Pi)
        |>
      ]
    ],
    pts
  ]
];

(* Gauss-Legendre nodes & weights on [-1, 1] via Golub-Welsch Jacobi matrix *)
gaussLegendreRule[n_Integer] := Module[{off, jMat, ev, evec, ord},
  If[n <= 1, Return[{{0.0}, {2.0}}, Module]];
  off = Table[1.0 * k / Sqrt[4.0 * k * k - 1.0], {k, 1, n - 1}];
  jMat = Normal[SparseArray[{Band[{1, 2}] -> off, Band[{2, 1}] -> off}, {n, n}]];
  {ev, evec} = Eigensystem[jMat];
  ord = Ordering[ev];
  {ev[[ord]], 2.0 * (evec[[ord, 1]]^2)}
];

(* Locate true (3,-3) electron-density attractors with mirror-plane symmetrization & bond-adaptive capture radii *)
findBasinAttractorsWL[wfn_Association, mir_Association] := Module[
  {atomXYZ, atomicZ, nat, attXYZ, attCap, a, b, nuc, minNN, leash, cur, d0, rhoC, g, h, it, gn, cand,
   rc, gc, dCand, normals, cb, im, nm, da, projA, rNuc, db, projB, rAttB, midAtt, projM},
  atomXYZ = N[wfn["atomXYZ"]];
  atomicZ = N[wfn["atomicZ"]];
  nat = Length[atomXYZ];
  attXYZ = atomXYZ;
  attCap = ConstantArray[0.04, nat];
  If[nat <= 1, Return[<|"attXYZ" -> attXYZ, "attCap" -> attCap|>, Module]];

  Do[
    nuc = atomXYZ[[a]];
    minNN = Min[Table[If[b == a, Infinity, Norm[nuc - atomXYZ[[b]]]], {b, 1, nat}]];
    leash = Clip[0.20 * minNN, {0.005, 0.25}];
    cur = nuc;
    d0 = aimEvalDensityPoint[wfn, cur, 1, 0];
    rhoC = N[d0["rho"]];
    g = N[d0["grad"]];
    h = Min[0.015, 0.25 * leash];
    Do[
      gn = Norm[g];
      If[gn < 10^-12 || h < 10^-6, Break[]];
      cand = cur + h * (g / gn);
      If[Norm[cand - nuc] > leash, h = 0.5 * h,
        dCand = aimEvalDensityPoint[wfn, cand, 1, 0];
        rc = N[dCand["rho"]];
        gc = N[dCand["grad"]];
        If[rc > rhoC,
          cur = cand; rhoC = rc; g = gc,
          h = 0.5 * h
        ]
      ],
      {it, 1, 120}
    ];
    attXYZ[[a]] = cur,
    {a, 1, nat}
  ];

  normals = mir["normals"];
  cb = mir["cbar"];
  Do[
    nm = normals[[im]];
    Do[
      da = atomXYZ[[a]] - cb;
      projA = da . nm;
      rNuc = cb + da - 2.0 * projA * nm;
      Do[
        If[Abs[atomicZ[[a]] - atomicZ[[b]]] <= 10^-8 && Total[(rNuc - atomXYZ[[b]])^2] < 10^-12,
          db = attXYZ[[b]] - cb;
          projB = db . nm;
          rAttB = cb + db - 2.0 * projB * nm;
          midAtt = 0.5 * (attXYZ[[a]] + rAttB);
          attXYZ[[a]] = midAtt;
          projM = (midAtt - cb) . nm;
          attXYZ[[b]] = midAtt - 2.0 * projM * nm;
          Break[]
        ],
        {b, a + 1, nat}
      ],
      {a, 1, nat}
    ],
    {im, 1, Length[normals]}
  ];

  Do[
    minNN = Min[Table[If[b == a, Infinity, Norm[attXYZ[[a]] - attXYZ[[b]]]], {b, 1, nat}]];
    attCap[[a]] = Clip[0.12 * minNN, {0.008, 0.04}],
    {a, 1, nat}
  ];
  <|"attXYZ" -> attXYZ, "attCap" -> attCap|>
];

crossedAnyMirrorWL[mir_Association, ptIn_List, cand_List] := Module[
  {cb, normals, im, nm, s0, sc},
  normals = mir["normals"];
  If[normals === {}, Return[False, Module]];
  cb = mir["cbar"];
  Do[
    nm = normals[[im]];
    s0 = (ptIn - cb) . nm;
    If[Abs[s0] > 10^-13,
      sc = (cand - cb) . nm;
      If[s0 * sc <= 0.0, Return[True, Module]]
    ],
    {im, 1, Length[normals]}
  ];
  False
];

(* ln(rho) and grad(rho)/rho, defined far into the vacuum where rho underflows; mirrors aim_eval_logdensity *)
logDensityTables[wfn_Association] := Module[{terms, flat},
  terms = wfn["aoTerms"];
  flat = Flatten[MapIndexed[Function[{t, i}, Map[{First[i], #} &, t]], terms], 1];
  <|"mu" -> flat[[All, 1]],
    "c" -> Developer`ToPackedArray[N[Map[#[[2]]["center"] &, flat]]],
    "a" -> Developer`ToPackedArray[N[Map[#[[2]]["alpha"] &, flat]]],
    "w" -> Developer`ToPackedArray[N[Map[#[[2]]["weight"] &, flat]]],
    "l" -> Map[#[[2]]["expXYZ"] &, flat],
    "agg" -> SparseArray[MapIndexed[{#1, First[#2]} -> 1.0 &, flat[[All, 1]]], {wfn["nao"], Length[flat]}],
    "noC" -> Developer`ToPackedArray[N[wfn["noC"]]],
    "occ" -> N[wfn["noOcc"]]|>
];

logDensityWL[tab_Association, x_List] := Module[{d, d2, ex, shift, e, l, v, dv, ao, p, rho, g, k},
  d = Transpose[ConstantArray[N[x], Length[tab["a"]]] - tab["c"]];
  d2 = tab["a"] Total[d^2];
  shift = Min[d2];
  ex = d2 - shift;
  e = tab["w"] Exp[-Clip[ex, {0.0, 60.0}]] UnitStep[60.0 - ex];
  l = Transpose[tab["l"]];
  v = Table[MapThread[If[#2 == 0, 1.0, #1^#2] &, {d[[k]], l[[k]]}], {k, 3}];
  dv = Table[MapThread[If[#2 == 0, 0.0, #2 If[#2 == 1, 1.0, #1^(#2 - 1)]] &, {d[[k]], l[[k]]}] -
      2.0 tab["a"] d[[k]] v[[k]], {k, 3}];
  ao = {tab["agg"] . (e v[[1]] v[[2]] v[[3]]), tab["agg"] . (e dv[[1]] v[[2]] v[[3]]),
        tab["agg"] . (e v[[1]] dv[[2]] v[[3]]), tab["agg"] . (e v[[1]] v[[2]] dv[[3]])};
  p = ao . Transpose[tab["noC"]];
  rho = tab["occ"] . p[[1]]^2;
  If[!(rho > 0.0), Return[{-1.*^300, {0.0, 0.0, 0.0}}, Module]];
  g = Table[2.0 tab["occ"] . (p[[1]] p[[k]]), {k, 2, 4}];
  {Log[rho] - 2.0 shift, g / rho}
];

(* distance of the farthest attractor or centre from the origin of the rays *)
basinReachWL[fld_Association] := Max[0.0, Map[Norm[# - fld["origin"]] &, Join[N[fld["attXYZ"]], N[fld["centers"]]]]];

(* True where an ascent that stopped at cur, d from the nearest attractor, stands on a maximum that the list lacks, of
   density $unlistedRho or more *)
$unlisted = 0.5;
$unlistedRho = 1.*^-8;
unlistedMaximumWL[tab_, cur_, d_] := TrueQ[d > $unlisted] && Module[{top = logDensityWL[tab, cur][[1]]},
  top >= Log[$unlistedRho] &&
    AllTrue[Flatten[Table[cur + sg 0.05 UnitVector[3, k], {k, 3}, {sg, {1, -1}}], 1], logDensityWL[tab, #][[1]] < top &]
];

(* the listed attractor (0-based) nearest to x; of equal distances the first; mirrors aim_nearest_attractor *)
nearestAttractorWL[attXYZ_, x_] := First[Ordering[Map[Total[(x - #)^2] &, attXYZ], 1]] - 1;

(* {owner, gMin, unlisted} of an ascent from pt that stopped at cur, d from the nearest attractor (minA, 1-based): on a
   maximum the list lacks, pt goes to the listed attractor nearest to pt, so that the basin of such a maximum is
   shared among the listed attractors by distance; mirrors aim_ascent_stopped *)
stoppedOwnerWL[attXYZ_, pt_, cur_, tab_, d_, minA_, gMin_] := Module[{u = unlistedMaximumWL[tab, cur, d]},
  {If[u, nearestAttractorWL[attXYZ, N[pt]], minA - 1], gMin, u, False}];

(* Adaptive 3rd-order Bogacki-Shampine RK23 (FSAL) steepest-ascent basin owner. Returns {attractor (0-based), smallest
   |grad ln rho| met on the way, whether the ascent ended on a missing maximum, terminal capture}; mirrors
   aim_basin_owner. *)
basinOwnerGminWL[wfn_Association, pt_List, att_Association, mir_Association, latTol_?NumericQ] := Module[
  {tab, attXYZ, attCap, cur, rhoCur, g1, gMin = 1.*^30, lower, h, step, dists, d1, minA, gn1, k1,
   hMax, stepTol, sl, accepted, bt, p2, rhoP2, g2, gn2, k2, p3, g3, gn3, k3, dDir, cand,
   d4, rhoCand, g4, gn4, k4, eVec, err, gProj, monoOK, fac},
  If[Length[att["attXYZ"]] <= 1 && basinReachWL[att] == 0.0, Return[{0, 1.*^30, False, True}, Module]];
  attXYZ = att["attXYZ"];
  attCap = att["attCap"];

  cur = N[pt];
  tab = If[KeyExistsQ[att, "logTables"], att["logTables"], logDensityTables[wfn]];
  {rhoCur, g1} = logDensityWL[tab, cur]; (* ln rho, grad rho / rho *)
  gMin = Norm[g1];
  (* the smallest length on the segment between the gradients of two successive points *)
  lower[u_, v_] := Module[{d = v - u, dd, t},
    dd = d . d;
    t = Clip[If[dd > 0.0, -(u . d) / dd, 0.0], {0.0, 1.0}];
    gMin = Min[gMin, Norm[u + t d]]];
  h = 0.035;

  Do[
    dists = Map[Function[{a}, Norm[cur - a]], attXYZ];
    minA = First[Ordering[dists, 1]];
    d1 = dists[[minA]];
    If[d1 < attCap[[minA]], Return[{minA - 1, gMin, False, True}, Module]];

    gn1 = Norm[g1];
    If[gn1 < 10^-14, Return[stoppedOwnerWL[attXYZ, pt, cur, tab, d1, minA, gMin], Module]];
    k1 = g1 / gn1;

    hMax = If[d1 > 4.0, 0.18 * d1, Min[0.22, 0.35 * d1]];
    stepTol = If[d1 > 4.0, N[latTol] * 0.25 * d1, N[latTol]];
    sl = Min[h, hMax];

    accepted = False;
    Do[
      p2 = cur + 0.5 * sl * k1;
      If[crossedAnyMirrorWL[mir, N[pt], p2] && sl > 10^-6,
        sl = 0.45 * sl; h = sl; Continue[]
      ];
      {rhoP2, g2} = logDensityWL[tab, p2];
      gn2 = Norm[g2];
      If[(gn2 < 10^-14 || (g2 . k1) < 0.25 * gn2) && sl > 10^-4,
        sl = 0.45 * sl; h = sl; Continue[]
      ];
      k2 = If[gn2 > 10^-14, g2 / gn2, k1];

      p3 = cur + 0.75 * sl * k2;
      If[crossedAnyMirrorWL[mir, N[pt], p3] && sl > 10^-6,
        sl = 0.45 * sl; h = sl; Continue[]
      ];
      g3 = logDensityWL[tab, p3][[2]];
      gn3 = Norm[g3];
      k3 = If[gn3 > 10^-14, g3 / gn3, k2];

      dDir = (2.0 * k1 + 3.0 * k2 + 4.0 * k3) / 9.0;
      cand = cur + sl * dDir;
      If[crossedAnyMirrorWL[mir, N[pt], cand],
        sl = 0.45 * sl; h = sl; Continue[]
      ];

      {rhoCand, g4} = logDensityWL[tab, cand];
      gn4 = Norm[g4];
      k4 = If[gn4 > 10^-14, g4 / gn4, k3];

      eVec = sl * (-5.0 * k1 + 6.0 * k2 + 8.0 * k3 - 9.0 * k4) / 72.0;
      err = Norm[eVec];
      gProj = g4 . dDir;
      monoOK = rhoCand > rhoCur;
      If[monoOK && gProj >= 0.0 && (err <= stepTol || sl <= 10^-4),
        cur = cand;
        rhoCur = rhoCand;
        lower[g1, g4];
        g1 = g4;
        If[err < 10^-12,
          h = Min[hMax, 2.2 * sl],
          fac = Clip[0.88 * CubeRoot[stepTol / err], {0.8, 2.2}];
          h = Min[hMax, fac * sl]
        ];
        accepted = True;
        Break[]
      ];
      If[err > stepTol && sl > 10^-4,
        fac = Clip[0.85 * CubeRoot[stepTol / err], {0.25, 0.70}];
        sl = fac * sl;
        h = sl;
        Continue[]
      ];
      If[sl <= 2.0*^-4 && rhoP2 > rhoCur && !crossedAnyMirrorWL[mir, N[pt], p2],
        cur = p2;
        lower[g1, g2];
        {rhoCur, g1} = {rhoP2, g2};
        h = 0.5 * sl;
        accepted = True;
        Break[]
      ];
      sl = 0.5 * sl;
      h = sl,
      {bt, 1, 24}
    ];
    If[!accepted, Return[stoppedOwnerWL[attXYZ, pt, cur, tab, d1, minA, gMin], Module]],
    {step, 1, 6000}
  ];
  dists = Map[Function[{a}, Norm[cur - a]], attXYZ];
  stoppedOwnerWL[attXYZ, pt, cur, tab, Min[dists], First[Ordering[dists, 1]], gMin]
];

(* Dormand-Prince 5(4) coefficients. The final stage supplies the first
   derivative of the next accepted step. *)
$basinDPStages = N[{
  {1/5, 0, 0, 0, 0, 0},
  {3/40, 9/40, 0, 0, 0, 0},
  {44/45, -56/15, 32/9, 0, 0, 0},
  {19372/6561, -25360/2187, 64448/6561, -212/729, 0, 0},
  {9017/3168, -355/33, 46732/5247, 49/176, -5103/18656, 0},
  {35/384, 0, 500/1113, 125/192, -2187/6784, 11/84}
}];
$basinDPDifference = N[{71/57600, 0, -71/16695, 71/1920, -17253/339200, 22/525, -1/40}];

(* Owner proposal only. The ordinary fine ascent confirms the bracket. *)
basinOwnerProposalWL[wfn_Association, start_List, fld_Association, latTol_?NumericQ] := Module[
  {tab, cur = start, rho, grad, gradNorm, stages, h = 0.035, distance, nearest, tol, accepted,
   point, trialRho, invalid, direction, err, fac},
  tab = If[KeyExistsQ[fld, "logTables"], fld["logTables"], logDensityTables[wfn]];
  {rho, grad} = logDensityWL[tab, cur];
  gradNorm = Norm[grad];
  If[!MachineNumberQ[rho] || !MachineNumberQ[gradNorm] || !(gradNorm > 10^-14), Return[-1, Module]];
  stages = ConstantArray[0.0, {7, 3}];
  stages[[1]] = grad/gradNorm;
  Do[
    nearest = nearestAttractorWL[fld["attXYZ"], cur] + 1;
    distance = Norm[cur - fld["attXYZ"][[nearest]]];
    If[distance < fld["attCap"][[nearest]], Return[nearest - 1, Module]];
    h = Min[h, If[distance > 4.0, 0.18 distance, Min[0.35 distance, 0.22]]];
    tol = If[distance > 4.0, latTol 0.25 distance, latTol];
    accepted = False;
    Do[
      If[h <= 10^-7, Break[]];
      invalid = False;
      Do[
        direction = $basinDPStages[[j - 1, 1 ;; j - 1]] . stages[[1 ;; j - 1]];
        point = cur + h direction;
        If[crossedAnyMirrorWL[fld["mir"], start, point], invalid = True; Break[]];
        {trialRho, grad} = logDensityWL[tab, point];
        gradNorm = Norm[grad];
        If[!MachineNumberQ[trialRho] || !MachineNumberQ[gradNorm] || !(gradNorm > 10^-14), invalid = True; Break[]];
        stages[[j]] = grad/gradNorm;
        If[stages[[j]] . stages[[1]] < 0.25, invalid = True; Break[]],
        {j, 2, 7}
      ];
      If[invalid || !(trialRho > rho), h *= 0.45; Continue[]];
      err = h Norm[$basinDPDifference . stages];
      fac = If[err > 0.0, 0.88 (tol/err)^0.2, 2.2];
      If[err > tol, h *= Clip[fac, {0.25, 0.70}]; Continue[]];
      cur = point;
      rho = trialRho;
      stages[[1]] = stages[[7]];
      h *= Clip[fac, {0.8, 2.2}];
      accepted = True;
      Break[],
      {24}
    ];
    If[!accepted, Return[-1, Module]],
    {1000}
  ];
  -1
];

(* The density as the basin integration sees it; mirrors aim_basin_field. The attractors are a list of their own,
   "target" (0-based) is the one whose basin is integrated, rays start at "origin", and "iqaAtom" is the nucleus
   whose punctured field enters V_IQA. *)
basinFieldWL[wfn_Association, aIdx0_Integer, computeIQA_Integer] := Module[{mir, att},
  mir = detectMirrorPlanesWL[wfn];
  att = findBasinAttractorsWL[wfn, mir];
  <|"attXYZ" -> att["attXYZ"], "attCap" -> att["attCap"], "weight" -> N[wfn["atomicZ"]], "target" -> aIdx0,
    "origin" -> N[wfn["atomXYZ"][[aIdx0 + 1]]], "originZ" -> N[wfn["atomicZ"][[aIdx0 + 1]]], "iqaAtom" -> aIdx0,
    "computeIQA" -> computeIQA, "centers" -> N[wfn["atomXYZ"]], "mir" -> mir, "logTables" -> logDensityTables[wfn]|>
];

(* The nucleus (1-based) that a density maximum belongs to: the nearest one within 0.3 bohr, else 0 *)
nucleusOfMaximumWL[wfn_Association, x_List] := Module[{d2, k},
  d2 = Map[Total[(N[x] - #)^2] &, N[wfn["atomXYZ"]]];
  k = First[Ordering[d2, 1]];
  If[d2[[k]] < 0.09, k, 0]
];

(* The field of one maximum of a list given by the caller; mirrors aim_integrate_attractor_basin *)
attractorFieldWL[wfn_Association, attractors_List, target0_Integer] := Module[
  {att = N[attractors], n, nuc, cap, weight, k},
  n = Length[att];
  nuc = Map[nucleusOfMaximumWL[wfn, #] &, att];
  cap = Table[Clip[0.12 Min[Table[If[b == a, 1.*^30, Norm[att[[a]] - att[[b]]]], {b, n}]], {0.008, 0.04}], {a, n}];
  weight = Map[If[# > 0, N[wfn["atomicZ"][[#]]], 1.0] &, nuc];
  k = nuc[[target0 + 1]];
  <|"attXYZ" -> att, "attCap" -> cap, "weight" -> weight, "target" -> target0,
    "origin" -> If[k > 0, N[wfn["atomXYZ"][[k]]], att[[target0 + 1]]],
    "originZ" -> If[k > 0, N[wfn["atomicZ"][[k]]], 0.0], "iqaAtom" -> 0, "computeIQA" -> 0,
    "centers" -> N[wfn["atomXYZ"]],
    "mir" -> detectMirrorPlanesWL[wfn], "logTables" -> logDensityTables[wfn]|>
];

(* All segments of one ray that lie in the basin; mirrors aim_ray_segments. Ownership is probed outwards and every
   change bisected; between two foreign owners the interval is bisected until a hidden sheet could hold no more than
   $raySheet electrons per steradian; a local minimum along the ray of the smallest |grad ln rho| met on the ascent is
   followed down until the owner changes or it is seen to stay away from zero. A probe is {r, g, owner, fine}, and the
   probes on either side of a change are confirmed at $boundaryTol. *)
(* Capture radii checked by ascents from sample points on each ball, run with that ball shrunk eightfold; a failing
   ball is reduced until it passes and by four more. Gives {field with its radii, number of balls still failing at
   1*^-5 bohr}; mirrors aim_basin_fit_capture. *)
$captureMin = 1.*^-5;
$captureReach = 6.0;
$captureTol = 3.*^-7;
captureDirectionsWL[fld_, a_] := Module[{att = fld["attXYZ"], to},
  to = Select[Table[If[b == a, Nothing, att[[b]] - att[[a]]], {b, Length[att]}], 0 < Total[#^2] <= $captureReach^2 &];
  Join[Normalize /@ N[DeleteCases[Tuples[{-1, 0, 1}, 3], {0, 0, 0}]],
    Flatten[Map[{Normalize[#], -Normalize[#]} &, to], 1]]
];
captureBallWL[wfn_, fld_, cap_, a_, r_] := Module[{f = Join[fld, <|"attCap" -> ReplacePart[cap, a -> r/8]|>]},
  AllTrue[captureDirectionsWL[fld, a],
    (* an ascent that ends on a maximum the list lacks does not end on the ball's attractor *)
    Function[{o}, o[[1]] == a - 1 && !o[[3]]][basinOwnerGminWL[wfn, fld["attXYZ"][[a]] + r #, f, fld["mir"], $captureTol]] &]
];
fitCaptureWL[wfn_, fld_] := Module[{cap = N[fld["attCap"]], bad = 0, r, ok, reduced},
  If[Length[fld["attXYZ"]] <= 1, Return[{fld, 0}, Module]];
  Do[
    r = cap[[a]];
    ok = captureBallWL[wfn, fld, cap, a, r];
    reduced = False;
    While[!ok && 0.25 r >= $captureMin,
      r = 0.25 r; reduced = True; ok = captureBallWL[wfn, fld, cap, a, r]];
    If[!ok, bad++];
    If[reduced, cap[[a]] = 0.25 r],
    {a, Length[cap]}
  ];
  {Join[fld, <|"attCap" -> cap|>], bad}
];

$rayFar = 1.*^4;
$raySheet = 4.*^-7;
$rayFeature = 1.*^-3;
$boundaryTol = 3.*^-9;
$probeTol = 1.2*^-4;
$rayNSeg = 16;
$rayNCross = 32;
$rayNProbe = 512;
$rayNList = 2048; (* the probes of the scan and those placed between them *)
$rayEmpty = 1.*^-10; (* beyond every centre, a ray without IQA ends once rho and rho r^2 are below *)
$rayEmptyR2 = 1.*^-9;
$rayDip = 0.7;

rayDensityWL[wfn_, fld_, dir_, r_] := N[aimEvalDensityPoint[wfn, fld["origin"] + r dir, 0, 0]["rho"]] r r;

rayDensityMaxWL[wfn_, fld_, dir_, rs__] := Max[Map[rayDensityWL[wfn, fld, dir, #] &, {rs}]];

(* Match the radial surface-bracket tolerance used by aim_ray_bracket_width. *)
rayBracketWidthWL[r_] := 2.*^-8 (1.0 + r^2 / 16.0);

(* The scaled log-density evaluator returns grad ln rho as the C ray callback does. *)
rayTurnDataWL[fld_, dir_, r_] := Module[{lnRho, g, transverse, norm2, transverse2},
  {lnRho, g} = logDensityWL[fld["logTables"], fld["origin"] + r dir];
  transverse = g - (g . dir) dir;
  norm2 = g . g;
  transverse2 = transverse . transverse;
  If[transverse2 <= 64. $MachineEpsilon^2 norm2, transverse = {0.0, 0.0, 0.0}];
  {transverse, Quiet[Exp[lnRho], General::munfl] r r}
];

(* Transverse projection toward the nearest competing attractor by centre distance. *)
rayMeridianWL[fld_, dir_] := Module[{nearest2 = Infinity, axis = {0.0, 0.0, 0.0}, v, distance2, along, length2, j},
  Do[
    If[j != fld["target"] + 1,
      v = fld["attXYZ"][[j]] - fld["origin"];
      distance2 = v . v;
      If[distance2 < nearest2,
        along = v . dir;
        v = v - along dir;
        length2 = v . v;
        If[length2 > 64. $MachineEpsilon^2 distance2,
          nearest2 = distance2;
          axis = v / Sqrt[length2]
        ]
      ]
    ],
    {j, Length[fld["attXYZ"]]}
  ];
  axis
];

(* the step to the probe after the one at r; mirrors aim_ray_step *)
rayStepWL[fld_, dir_, r_] := Which[
  r < 0.3, 0.3 - r,
  r < 8.0, 0.3,
  True, Min[0.3 r, Map[
    If[Total[(# - fld["origin"])^2] > 36.0, Max[0.3 Sqrt[Total[(# - fld["origin"] - r dir)^2]], 0.3], Infinity] &,
    Join[N[fld["attXYZ"]], N[fld["centers"]]]]]
];

(* {segments, crossings {r, neighbour} in order of r, overflow, unresolved}; mirrors aim_ray_segments. A probe is
   {r, g, owner, fine, captured}: samples are ascended at $probeTol, and every probe on either side of a change of owner is
   confirmed at $boundaryTol before the change is bisected (at $boundaryTol) or recorded. *)
raySegmentsWL[wfn_Association, dir_List, fld_Association, theta_:0.0, hints_:None] := Module[
  {target, probe, insert, changes, checkBracket, narrow, proposeBracket, settle, dip, turnProbe, list, scan, nScan,
   rLast, cross = {},
   overflow = False, r, segs = {}, k, nc,
   start, reach, far, ended = False, unlisted = False, f, toInfinity, meridian, ga, gm, gb, fa, fm, fb, a, b, m},
  reach = basinReachWL[fld];
  If[Length[fld["attXYZ"]] <= 1 && reach == 0.0, Return[{{{0.0, Infinity}}, {}, False, False}, Module]];
  toInfinity = fld["computeIQA"] != 0;
  far = Max[100.0 reach, $rayFar];
  target = fld["target"];
  probe[rv_, tol_] := Module[{o},
    o = basinOwnerGminWL[wfn, fld["origin"] + rv dir, fld, fld["mir"], tol];
    If[o[[3]], unlisted = True];
    {rv, o[[2]], o[[1]], tol <= $boundaryTol, o[[4]]}];
  (* puts q into the list in order of r; False when the list is full; mirrors aim_ray_insert *)
  insert[q_] := Module[{i},
    If[Length[list] >= $rayNList, overflow = True; Return[False, Module]];
    i = Length[list];
    While[i > 0 && list[[i, 1]] > q[[1]], i--];
    list = Insert[list, q, i + 1];
    True];
  (* Trial radii from two recent crossings on the meridian or the
     attractor bisector. The current ray's fine ascents decide ownership. *)
  changes[] := Select[Range[Length[list] - 1], list[[#, 3]] != list[[# + 1, 3]] &];
  checkBracket[lo_, hi_, aa_, bb_, requireCapture_:False] := Module[{left, right},
    left = If[aa == lo[[1]], lo, probe[aa, $boundaryTol]];
    right = If[bb == hi[[1]], hi, probe[bb, $boundaryTol]];
    If[requireCapture && !(left[[5]] && right[[5]]), Return[False, Module]];
    If[left[[3]] == right[[3]] && MemberQ[{lo[[3]], hi[[3]]}, left[[3]]], Return[False, Module]];
    If[aa > lo[[1]], insert[left]];
    If[bb < hi[[1]], insert[right]];
    True];
  narrow[] := Module[{change, lo, hi, neighbor, pad, dt, span, invR, radius, d, projected, a, b, scoutWidth, mid, p},
    change = changes[];
    If[Length[change] != 1 || Length[list] > $rayNList - 2 || unlisted, Return[Null, Module]];
    lo = list[[First[change]]];
    hi = list[[First[change] + 1]];
    neighbor = hi[[3]];
    If[lo[[3]] != target || neighbor < 0 || neighbor >= Length[fld["attXYZ"]], Return[Null, Module]];
    pad = 0.04 (hi[[1]] - lo[[1]]);
    dt = theta - hints[[1, 1]];
    span = hints[[1, 1]] - hints[[2, 1]];
    If[hints[[1, 2]] > 0.0 && hints[[2, 2]] > 0.0 && hints[[1, 3]] == neighbor && hints[[2, 3]] == neighbor &&
       Abs[dt] < 0.15 && 1.*^-6 < Abs[span] < 0.15,
      invR = (Sin[span + dt]/hints[[1, 2]] - Sin[dt]/hints[[2, 2]])/Sin[span];
      radius = If[invR > 0.0, 1.0/invR, 0.0];
      If[radius > 0.0, pad = Min[pad, Max[8.0 rayBracketWidthWL[radius], 0.5 radius Abs[dt (dt + span)]]]],
      d = fld["attXYZ"][[neighbor + 1]] - fld["origin"];
      projected = d . dir;
      radius = If[projected > 0.0, 0.5 (d . d)/projected, 0.0]
    ];
    If[pad > rayBracketWidthWL[lo[[1]]] && lo[[1]] < radius - pad && radius + pad < hi[[1]] &&
       checkBracket[lo, hi, radius - pad, radius + pad], Return[Null, Module]];
    {a, b} = {lo[[1]], hi[[1]]};
    scoutWidth = 1000.0 rayBracketWidthWL[a];
    If[b - a <= 16.0 scoutWidth || unlisted, Return[Null, Module]];
    While[b - a > scoutWidth,
      mid = 0.5 (a + b);
      p = probe[mid, 3.*^-7];
      Which[
        p[[3]] == lo[[3]], a = mid,
        p[[3]] == hi[[3]], b = mid,
        True,
          p = probe[mid, $boundaryTol];
          If[p[[3]] != lo[[3]] && p[[3]] != hi[[3]], insert[p]];
          Return[Null, Module]
      ]
    ];
    checkBracket[lo, hi, Max[lo[[1]], a - scoutWidth], Min[hi[[1]], b + scoutWidth]]
  ];
  (* A proposal changes the list only after the fine ascent checks both endpoints. *)
  proposeBracket[lo_, hi_] := Module[{a = lo[[1]], b = hi[[1]], mid, owner, third},
    If[Length[list] > $rayNList - 2 || b - a < 8.0 rayBracketWidthWL[a], Return[False, Module]];
    Do[
      If[b - a <= rayBracketWidthWL[a], Break[]];
      mid = 0.5 (a + b);
      owner = basinOwnerProposalWL[wfn, fld["origin"] + mid dir, fld, $boundaryTol];
      Which[owner == lo[[3]], a = mid, owner == hi[[3]], b = mid, owner < 0, Break[],
        True,
          third = probe[mid, $boundaryTol];
          Return[third[[5]] && third[[3]] != lo[[3]] && third[[3]] != hi[[3]] && insert[third], Module]],
      {32}
    ];
    If[8.0 (b - a) > hi[[1]] - lo[[1]], Return[False, Module]];
    checkBracket[lo, hi, a, b, True]
  ];
  (* confirm both probes of every change, then bisect every change once; repeat; mirrors aim_ray_settle *)
  settle[] := Module[{changed, i, lo, hi, w, mid, bisected = False, narrowed = False, trialDone = False},
    While[!overflow,
      changed = False;
      Do[
        If[list[[i, 3]] != list[[i + 1, 3]],
          Do[If[!list[[j, 4]], list[[j]] = probe[list[[j, 1]], $boundaryTol]; changed = True], {j, i, i + 1}]],
        {i, 1, Length[list] - 1}];
      If[changed, Continue[]];
      If[hints =!= None && bisected && !narrowed, narrow[]; narrowed = True];
      i = 1;
      While[i + 1 <= Length[list] && !overflow,
        lo = list[[i]];
        hi = list[[i + 1]];
        If[lo[[3]] != hi[[3]],
          w = hi[[1]] - lo[[1]];
          mid = 0.5 (lo[[1]] + hi[[1]]);
          If[!(w <= rayBracketWidthWL[lo[[1]]]) &&
             !(lo[[3]] != target && hi[[3]] != target &&
               rayDensityMaxWL[wfn, fld, dir, lo[[1]], mid, hi[[1]]] w <= $raySheet),
            If[bisected && !trialDone && !unlisted && (lo[[3]] == target || hi[[3]] == target),
              trialDone = True;
              If[changes[] === {i} && proposeBracket[lo, hi], changed = True; Break[]]];
            If[!insert[probe[mid, $boundaryTol]], Break[]];
            changed = True;
            bisected = True;
            i++]];
        i++];
      If[!changed, Break[]]
    ]];
  (* follows a minimum of g down; every probe joins the list; mirrors aim_ray_dip *)
  dip[a0_, m0_, b0_] := Module[{a = a0, m = m0, b = b0, it = 0, fall, right, rv, x},
    While[it < 40 && !overflow,
      it++;
      fall = Max[a[[2]] - m[[2]], b[[2]] - m[[2]]];
      If[m[[2]] > 2.0 fall, Return[Null, Module]];
      If[rayDensityMaxWL[wfn, fld, dir, a[[1]], m[[1]], b[[1]]] (b[[1]] - a[[1]]) <= $raySheet, Return[Null, Module]];
      right = b[[1]] - m[[1]] > m[[1]] - a[[1]];
      rv = If[right, m[[1]] + 0.381966011250105 (b[[1]] - m[[1]]), m[[1]] - 0.381966011250105 (m[[1]] - a[[1]])];
      x = probe[rv, If[b[[1]] - a[[1]] > 0.02, $probeTol, $boundaryTol]];
      If[x[[3]] != m[[3]] && !x[[4]], x = probe[rv, $boundaryTol]];
      If[!insert[x], Return[Null, Module]];
      If[x[[3]] != m[[3]], Return[Null, Module]];
      If[x[[2]] < m[[2]],
        If[right, a = m, b = m]; m = x,
        If[right, b = x, a = x]]
    ]
  ];
  (* Locate a transverse-gradient sign change. A failed meridian bracket falls back to the starting
     transverse gradient, as in aim_ray_turn_probe; ownership is confirmed by a fine ascent probe. *)
  turnProbe[a0_, b0_, ga0_, gb0_] := Module[{lo = a0, hi = b0, gLo = ga0, gHi = gb0, gMid, axis, va, vb, mid},
    If[overflow, Return[Null, Module]];
    axis = meridian;
    va = gLo . axis;
    vb = gHi . axis;
    If[va vb >= 0.0,
      axis = gLo;
      va = gLo . gLo;
      If[gHi . gLo >= 0.0, Return[Null, Module]]
    ];
    While[hi - lo > rayBracketWidthWL[lo],
      mid = 0.5 (lo + hi);
      gMid = rayTurnDataWL[fld, dir, mid][[1]];
      If[va (axis . gMid) > 0.0, lo = mid, hi = mid]
    ];
    insert[probe[0.5 (lo + hi), $boundaryTol]]
  ];
  list = {{Min[0.5 fld["attCap"][[target + 1]], 0.04], 1.*^30, target, True, False}};
  r = 0.12;
  While[!ended && Length[list] < $rayNProbe,
    If[r >= far, r = far; ended = True];
    AppendTo[list, probe[r, $probeTol]];
    (* without the field energy only the density matters: past every centre an empty tail ends the ray *)
    If[!toInfinity && r > 4.0 && r > reach + 4.0,
      f = rayDensityWL[wfn, fld, dir, r];
      If[f < $rayEmpty r r && f < $rayEmptyR2, ended = True]];
    r += rayStepWL[fld, dir, r]
  ];
  scan = list;
  nScan = Length[scan];
  rLast = scan[[nScan, 1]];
  If[Length[fld["attXYZ"]] >= 2,
    meridian = rayMeridianWL[fld, dir];
    {ga, fa} = rayTurnDataWL[fld, dir, scan[[1, 1]]];
    Do[
      a = scan[[i - 1, 1]];
      b = scan[[i, 1]];
      m = 0.5 (a + b);
      {gm, fm} = rayTurnDataWL[fld, dir, m];
      {gb, fb} = rayTurnDataWL[fld, dir, b];
      If[Max[fa, fm, fb] (b - a) > $raySheet,
        turnProbe[a, m, ga, gm];
        turnProbe[m, b, gm, gb]
      ];
      fa = fb;
      ga = gb;
      If[overflow, Break[]],
      {i, 2, nScan}
    ]
  ];
  Do[
    If[overflow, Break[]];
    If[scan[[i - 1, 3]] == scan[[i, 3]] && scan[[i + 1, 3]] == scan[[i, 3]] && scan[[i, 2]] < $rayDip &&
       scan[[i, 2]] <= scan[[i - 1, 2]] && scan[[i, 2]] < scan[[i + 1, 2]],
      dip[scan[[i - 1]], scan[[i]], scan[[i + 1]]]],
    {i, 2, nScan - 1}
  ];
  settle[];
  Do[
    If[Xor[list[[i, 3]] == target, list[[i + 1, 3]] == target],
      If[Length[cross] < $rayNCross,
        AppendTo[cross, {0.5 (list[[i, 1]] + list[[i + 1, 1]]),
          If[list[[i, 3]] == target, list[[i + 1, 3]], list[[i, 3]]]}],
        overflow = True]],
    {i, 1, Length[list] - 1}
  ];
  nc = Length[cross];
  Do[
    start = If[k > 1, cross[[k - 1, 1]], 0.0];
    AppendTo[segs, {start, cross[[k, 1]]}],
    {k, 1, nc, 2}
  ];
  (* an even number of crossings leaves the ray inside beyond the last one *)
  If[EvenQ[nc],
    If[Length[segs] < $rayNSeg,
      AppendTo[segs, {If[nc > 0, cross[[nc, 1]], 0.0], If[toInfinity && ended, Infinity, rLast]}],
      overflow = True]];
  {segs, cross, overflow, unlisted || !ended}
];

(* Composite adaptive radial quadrature of one ray (Gauss-Kronrod 7/15); mirrors aim_ray_radial.
   Panels are logarithmic in r inside the core (break points scaled by 1/Z), linear above, with
   r = r0 + max(2, r0) v/(1 - v) on the last panel of an unbounded ray. A panel is bisected until the
   Kronrod and Gauss values of the population, of Integrate[K - G] and, with IQA, of G + VIQA meet
   its share of the tolerance. *)
$gk15X = {0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
  0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
  0.586087235467691130294144845693013, 0.405845151377397166906606412076961,
  0.207784955007898467600689403773245, 0.0};
$gk15W = {0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
  0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
  0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
  0.204432940075298892414161999234649, 0.209482141084727828012999174891714};
$gk15G = {0.129484966168869693270611432679082, 0.279705391489276667901467771423780,
  0.381830050505118944950369775488975, 0.417959183673469387755102040816327};

rayPanelWL[wfn_, fld_, dir_, {a_, b_, r0_, kind_, depth_}] := Module[
  {mid = 0.5 * (a + b), half = 0.5 * (b - a), nodes = {}, i, m, v, rv, drdv, om, sc, pts, d, mx,
   acc, gN = 0.0, gL = 0.0, gE = 0.0, k, w, q, rho, g, kk, u, jac, computeIQA = fld["computeIQA"]},
  Do[
    m = If[i < 8, i, 14 - i];
    v = mid + If[i < 8, -half, half] * $gk15X[[m + 1]];
    Which[
      kind == 0, rv = Exp[v]; drdv = rv,
      kind == 1, rv = v; drdv = 1.0,
      True, om = 1.0 - v; sc = Max[2.0, r0]; rv = r0 + sc * v / om; drdv = sc / (om * om)
    ];
    If[rv < 1.*^12, AppendTo[nodes, {m, rv, half * drdv * rv * rv}]],
    {i, 0, 14}
  ];
  acc = ConstantArray[0.0, 8];
  If[nodes === {}, Return[{acc, 0.0, 0.0, 0.0}, Module]];
  pts = Map[Function[{nd}, fld["origin"] + nd[[2]] * dir], nodes];
  d = aimEvalDensityBatch[wfn, pts, 0, 1];
  If[computeIQA != 0, mx = aimEvalMaxwellFieldsBatch[wfn, pts, fld["iqaAtom"]]];
  Do[
    {m, rv, jac} = nodes[[k]];
    w = $gk15W[[m + 1]] * jac;
    rho = N[d[[k]]["rho"]]; g = N[d[[k]]["G"]]; kk = N[d[[k]]["K"]];
    u = If[computeIQA != 0, N[mx[[k]]["uIQA"]], 0.0];
    acc = acc + w * Join[{rho}, -rv * dir * rho, {If[rho >= 0.001, 1.0, 0.0], g, kk, u}];
    If[OddQ[m],
      q = $gk15G[[Quotient[m, 2] + 1]] * jac;
      gN = gN + q * rho;
      gL = gL + q * (kk - g);
      If[computeIQA != 0, gE = gE + q * (g + u)]
    ],
    {k, 1, Length[nodes]}
  ];
  {acc, Abs[acc[[1]] - gN], Abs[(acc[[7]] - acc[[6]]) - gL],
    If[computeIQA != 0, Abs[(acc[[6]] + acc[[8]]) - gE], 0.0]}
];

(* returns per steradian {N, dx, dy, dz, volume, G, K, VIQA, errN, errL, errE, points, unconverged} over [r0, r1] *)
rayRadialWL[wfn_, fld_, dir_, {r0_, r1_}, tols_] := Module[
  {z, rEnd, panels = {}, lo, hi, brk, i, share, tot, stack, p, k, dN, dL, dE, scale, c, good},
  z = Max[1.0, fld["originZ"]];
  rEnd = If[r1 === Infinity, 1.*^300, r1];
  brk = {1.*^-3 / z, 1.*^-2 / z, 0.1 / z, 0.5 / z, 2.0 / z, Min[8.0 / z, 1.5], 1.5, 3.5, 7.0};
  lo = Max[r0, 1.*^-8];
  Do[
    If[lo < rEnd,
      hi = Min[brk[[i]], rEnd];
      If[hi > lo,
        AppendTo[panels, If[i <= 5, {Log[lo], Log[hi], 0.0, 0, 0}, {lo, hi, 0.0, 1, 0}]];
        lo = hi]
    ],
    {i, 1, 9}
  ];
  If[lo < rEnd,
    AppendTo[panels, If[r1 === Infinity, {0.0, 1.0, lo, 2, 0}, {Log[lo], Log[rEnd], 0.0, 0, 0}]]
  ];
  share = tols / (4.0 * Pi) / 8.0;
  tot = ConstantArray[0.0, 13];
  Do[
    stack = {first};
    While[stack =!= {},
      p = Last[stack]; stack = Most[stack];
      {k, dN, dL, dE} = rayPanelWL[wfn, fld, dir, p];
      scale = 2.0^(-p[[5]]);
      good = dN <= share[[1]] scale && dL <= share[[2]] scale && dE <= share[[3]] scale;
      If[!good && p[[5]] < 14,
        c = 0.5 * (p[[1]] + p[[2]]);
        tot[[12]] += 15;
        stack = Join[stack, {{c, p[[2]], p[[3]], p[[4]], p[[5]] + 1}, {p[[1]], c, p[[3]], p[[4]], p[[5]] + 1}}],
        tot = tot + Join[k, {dN, dL, dE, 15, If[good, 0, 1]}]
      ]
    ],
    {first, panels}
  ];
  tot
];

(* One direction: {13 numbers as rayRadialWL, surface signature, unresolved (0 or 1), single crossing or {0,0}};
   integrate False places a change of surfaces only. Mirrors aim_ray_eval. *)
rayEvalWL[wfn_, fld_, dir_, tols_, integrate_, theta_:0.0, hints_:None] := Module[
  {segs, cross, overflow, unresolved, tot, sig},
  {segs, cross, overflow, unresolved} = raySegmentsWL[wfn, dir, fld, theta, hints];
  tot = ConstantArray[0.0, 13];
  If[integrate, Do[tot = tot + rayRadialWL[wfn, fld, dir, s, tols], {s, segs}]];
  If[overflow, tot[[13]] += 1];
  (* the list of {neighbour, entering or leaving} of the crossings that carry density *)
  sig = Reap[
    Do[
      If[rayDensityWL[wfn, fld, dir, cross[[k, 1]]] >= $rayFeature, Sow[{cross[[k, 2]], Mod[k - 1, 2]}]],
      {k, Length[cross]}
    ]][[2]];
  {tot, sig, Boole[unresolved || overflow], If[!unresolved && !overflow && Length[cross] == 1, First[cross], {0, 0}]}
];

(* The integrals of one direction from the nucleus over every in-basin segment, per steradian *)
aimRayBasinIntegrals[wfn_Association, atom_Integer, dir_List, tolN_, tolE_, computeIQA_Integer] :=
  If[!(0 < N[Total[dir^2]] < 1.*^12), Failure["RayDirection", <|"Code" -> -1|>],
    Take[First[rayEvalWL[wfn, First[fitCaptureWL[wfn, basinFieldWL[wfn, atom, computeIQA]]], N[dir],
      {N[tolN], Min[N[tolN], 1.*^-5], N[tolE]}, True]], 11]];

(* Adaptive iterated cubature over the directions; mirrors aim_basin_cubature. Directions are (theta, phi) about a
   pole towards a neighbouring attractor. Each meridian is split at the polar angles where the set of surfaces met by
   the ray changes and integrated with Gauss-Kronrod 7/15 panels; the meridians are integrated over phi with the same
   rule, adaptively. Sums over a ray set are 13-vectors as rayRadialWL; "points" are counted separately. *)
$lineNScan = 64;
$lineNBreak = 24;
$lineNPanel = 64;
$breakTol = 1.*^-6;
$thetaEnd = 1.*^-6;

(* node i = 0..14 of the Kronrod rule on [-1, 1]: {x, Kronrod weight, Gauss weight or 0} *)
k15WL[i_] := Module[{m = If[i < 8, i, 14 - i]},
  {If[i < 7, -$gk15X[[m + 1]], $gk15X[[m + 1]]], $gk15W[[m + 1]], If[OddQ[m], $gk15G[[Quotient[m, 2] + 1]], 0.0]}
];

(* t in [0, 1] to {h, dh/dt}, quadratically towards an end that is a change of surfaces *)
endMapWL[t_, at0_, at1_] := Which[
  at0 && at1, {t t (3.0 - 2.0 t), 6.0 t (1.0 - t)},
  at0, {t t, 2.0 t},
  at1, {1.0 - (1.0 - t)^2, 2.0 (1.0 - t)},
  True, {t, 1.0}
];

basinFrameWL[fld_Association] := Module[
  {att = fld["attXYZ"], w = fld["weight"], target = fld["target"] + 1, origin = fld["origin"], e1, e2, e3,
   best = 0.0, second = 0.0, b1 = 0, v, d2, par, perp, score, ax},
  e3 = {0.0, 0.0, 1.0};
  e1 = {1.0, 0.0, 0.0};
  Do[
    Do[
      If[b != target && !(pass == 1 && b == b1),
        v = att[[b]] - origin;
        d2 = v . v;
        If[d2 > 1.*^-4,
          score = w[[b]] / (d2 d2);
          If[pass == 0,
            If[score > best (1.0 + 1.*^-8), best = score; b1 = b],
            par = v . e3;
            v = v - par e3;
            perp = v . v;
            If[perp > 1.*^-4 && score > second (1.0 + 1.*^-8), second = score; e1 = v / Sqrt[perp]]
          ]
        ]
      ],
      {b, Length[att]}
    ];
    If[pass == 0 && b1 > 0, e3 = Normalize[att[[b1]] - origin]],
    {pass, 0, 1}
  ];
  If[second == 0.0, (* no second direction: any unit vector across the pole *)
    ax = If[Abs[e3[[1]]] < 0.9, 1, 2];
    e1 = Normalize[UnitVector[3, ax] - e3[[ax]] e3]];
  e2 = Cross[e3, e1];
  {N[e1], N[e2], N[e3]}
];

(* one meridian: <|"val" -> 13-vector, "errN", "errE", "nRays", "points", "unresolved"|> *)
lineIntegrateWL[wfn_, fld_, cub_, phi_] := Module[
  {frame = cub["frame"], iqa = fld["computeIQA"] != 0, nRays = 0, points = 0.0, unresolved = 0, ray, breaks, panel, brk, found = {},
   hints = {{0.0, 0.0, 0}, {0.0, 0.0, 0}},
   ns = cub["nScan"], prev, now, tp, t, cut = {}, isb = {}, j, u, nb, pan, lo, blo, p, eN, eE, worst, w, sc, m,
   atChange, inner, hi, val},
  ray[theta_, integrate_] := Module[{d, o},
    d = Sin[theta] (Cos[phi] frame[[1]] + Sin[phi] frame[[2]]) + Cos[theta] frame[[3]];
    o = rayEvalWL[wfn, fld, d, cub["rayTols"], integrate, theta, hints];
    hints = {Prepend[o[[4]], theta], First[hints]};
    nRays++;
    unresolved += o[[3]];
    points += o[[1, 12]];
    o];
  (* the polar angles in (a, b) at which the signature changes, appended to found *)
  breaks[a0_, sa0_, b_, sb_] := Module[{a = a0, sa = sa0, mm, o},
    While[sa =!= sb && Length[found] < $lineNBreak,
      If[b - a <= $breakTol, AppendTo[found, 0.5 (a + b)]; Return[Null, Module]];
      mm = 0.5 (a + b);
      o = ray[mm, False];
      breaks[a, sa, mm, o[[2]]];
      a = mm;
      sa = o[[2]]
    ]];
  panel[a_, b_, ba_, bb_] := Module[{k = ConstantArray[0.0, 13], gN = 0.0, gE = 0.0, prevT = 0.0, prevSig, nChange = 0,
    ch = {0.0, 0.0}, chSig, x, wk, wg, h, dh, theta, jac, o, v},
    Do[
      {x, wk, wg} = k15WL[i];
      {h, dh} = endMapWL[0.5 + 0.5 x, ba, bb];
      theta = a + (b - a) h;
      jac = 0.5 (b - a) dh Sin[theta];
      o = ray[theta, True];
      v = o[[1]];
      k = k + Join[wk jac Take[v, 11], {0.0, v[[13]]}];
      gN += wg jac v[[1]];
      gE += wg jac (v[[6]] + v[[8]]);
      If[i > 0 && o[[2]] =!= prevSig,
        If[nChange == 0, ch = {prevT, theta}; chSig = prevSig];
        nChange++];
      prevSig = o[[2]];
      prevT = theta,
      {i, 0, 14}
    ];
    <|"a" -> a, "b" -> b, "ba" -> ba, "bb" -> bb, "val" -> k, "errN" -> Abs[k[[1]] - gN],
      "errE" -> If[iqa, Abs[(k[[6]] + k[[8]]) - gE], 0.0], "nChange" -> nChange, "ch" -> ch, "chSig" -> chSig|>
  ];
  tp = $thetaEnd;
  prev = ray[tp, False];
  Do[
    t = If[i == ns, N[Pi] - $thetaEnd, N[Pi] i / ns];
    now = ray[t, False];
    breaks[tp, prev[[2]], t, now[[2]]];
    tp = t;
    prev = now,
    {i, 1, ns}
  ];
  brk = found;
  (* panel ends: the changes, and the thirds of the meridian where no change is near *)
  nb = Length[brk];
  j = 1;
  Do[
    u = N[Pi] k / 3.0;
    While[j <= nb && brk[[j]] < u - 0.05, AppendTo[cut, brk[[j]]]; AppendTo[isb, True]; j++];
    If[!(j <= nb && brk[[j]] <= u + 0.05) && !(Length[cut] > 0 && Last[cut] > u - 0.05),
      AppendTo[cut, u]; AppendTo[isb, False]],
    {k, 1, 2}
  ];
  While[j <= nb, AppendTo[cut, brk[[j]]]; AppendTo[isb, True]; j++];
  AppendTo[cut, N[Pi]];
  AppendTo[isb, False];
  pan = {};
  lo = 0.0;
  blo = False;
  Do[
    AppendTo[pan, panel[lo, cut[[k]], blo, isb[[k]]]];
    lo = cut[[k]];
    blo = isb[[k]],
    {k, Length[cut]}
  ];
  While[True,
    eN = 0.0; eE = 0.0; worst = 0.0; w = 0;
    Do[
      eN += pan[[k]]["errN"];
      eE += pan[[k]]["errE"];
      sc = pan[[k]]["errN"] / cub["lineN"] + If[iqa, pan[[k]]["errE"] / cub["lineE"], 0.0];
      If[pan[[k]]["b"] - pan[[k]]["a"] > 4.0 $breakTol && sc > worst, worst = sc; w = k],
      {k, Length[pan]}
    ];
    If[(eN <= cub["lineN"] && (!iqa || eE <= cub["lineE"])) || w == 0 || Length[pan] >= $lineNPanel, Break[]];
    p = pan[[w]];
    m = 0.5 (p["a"] + p["b"]);
    atChange = False;
    If[p["nChange"] > 0,
      (* a change that the scan stepped over: place it and end the halves on it *)
      found = {};
      hi = ray[p["ch"][[2]], False];
      breaks[p["ch"][[1]], p["chSig"], p["ch"][[2]], hi[[2]]];
      inner = found;
      If[inner =!= {} && First[inner] - p["a"] > 4.0 $breakTol && p["b"] - First[inner] > 4.0 $breakTol,
        m = First[inner]; atChange = True]
    ];
    pan[[w]] = panel[p["a"], m, p["ba"], atChange];
    AppendTo[pan, panel[m, p["b"], atChange, p["bb"]]]
  ];
  val = Total[Lookup[pan, "val"]];
  <|"val" -> val, "errN" -> Total[Lookup[pan, "errN"]], "errE" -> Total[Lookup[pan, "errE"]], "nRays" -> nRays,
    "points" -> points, "unresolved" -> unresolved|>
];

(* one sector in phi: 15 meridians *)
pcellWL[wfn_, fld_, cub_, {a_, b_}] := Module[
  {val = ConstantArray[0.0, 13], gN = 0.0, gE = 0.0, inN = 0.0, inE = 0.0, half = 0.5 (b - a), nRays = 0, points = 0.0,
   unresolved = 0, x, wk, wg, ln, v},
  Do[
    {x, wk, wg} = k15WL[i];
    ln = lineIntegrateWL[wfn, fld, cub, 0.5 (a + b) + 0.5 (b - a) x];
    v = ln["val"];
    val = val + Join[wk half Take[v, 11], {0.0, v[[13]]}];
    gN += wg half v[[1]];
    gE += wg half (v[[6]] + v[[8]]);
    inN += wk half ln["errN"];
    inE += wk half ln["errE"];
    nRays += ln["nRays"];
    unresolved += ln["unresolved"];
    points += ln["points"],
    {i, 0, 14}
  ];
  <|"a" -> a, "b" -> b, "val" -> val, "outN" -> Abs[val[[1]] - gN],
    "outE" -> If[fld["computeIQA"] != 0, Abs[(val[[6]] + val[[8]]) - gE], 0.0], "inN" -> inN, "inE" -> inE,
    "nRays" -> nRays, "points" -> points, "unresolved" -> unresolved|>
];

(* {13-vector of the whole basin, report} *)
basinCubatureWL[wfn_, fld_, {tN_, tL_, tE_}, nTheta_Integer, nPhi_Integer, maxRays_Integer] := Module[
  {iqa = fld["computeIQA"] != 0, cub, n0, n, cells, nRays = 0, points = 0.0, unresolved = 0, evaluate, new, converged = False,
   eN, eE, inN, inE, scores, order, total, take, acc, perCell, room, chosen, halves, tot},
  cub = <|"frame" -> basinFrameWL[fld], "rayTols" -> {tN, tL, tE}, "lineN" -> tN / (4.0 Pi), "lineE" -> tE / (4.0 Pi),
    "nScan" -> Clip[Quotient[nTheta + 3, 4], {8, $lineNScan}]|>;
  evaluate[box_] := Module[{c = pcellWL[wfn, fld, cub, box]},
    nRays += c["nRays"];
    points += c["points"];
    unresolved += c["unresolved"];
    c];
  n0 = Clip[Quotient[nPhi + 31, 32], {2, 64}];
  n = n0;
  cells = Table[evaluate[{2.0 Pi k / n0, 2.0 Pi (k + 1) / n0}], {k, 0, n0 - 1}];
  While[True,
    eN = Total[Lookup[cells, "outN"]];
    eE = Total[Lookup[cells, "outE"]];
    inN = Total[Lookup[cells, "inN"]];
    inE = Total[Lookup[cells, "inE"]];
    converged = eN + inN <= tN && (!iqa || eE + inE <= tE);
    If[converged, Break[]];
    (* halving in phi cannot remove what the meridians leave *)
    If[eN <= 0.25 tN && (!iqa || eE <= 0.25 tE), Break[]];
    scores = Map[#["outN"] / tN + If[iqa, #["outE"] / tE, 0.0] &, cells];
    order = SortBy[Select[Range[n], scores[[#]] > 0.0 && cells[[#]]["b"] - cells[[#]]["a"] > 1.*^-6 &],
      {-scores[[#]], #} &];
    total = Total[scores[[order]]];
    take = 0; acc = 0.0;
    While[take < Length[order] && acc < 0.7 total, take++; acc += scores[[order[[take]]]]];
    perCell = Quotient[nRays, 2 n - n0]; (* cells evaluated so far *)
    room = IntegerPart[(maxRays - nRays) / (2 Max[perCell, 1])];
    If[take > room, take = Max[room, 0]];
    If[take == 0, Break[]];
    chosen = order[[1 ;; take]];
    halves = Table[
      With[{a = cells[[c]]["a"], b = cells[[c]]["b"]},
        {evaluate[{a, 0.5 (a + b)}], evaluate[{0.5 (a + b), b}]}],
      {c, chosen}];
    Do[cells[[chosen[[i]]]] = halves[[i, 1]], {i, take}];
    cells = Join[cells, halves[[All, 2]]];
    n += take
  ];
  tot = Total[Lookup[cells, "val"]];
  {tot, <|"radialErrorN" -> tot[[9]], "radialErrorL" -> tot[[10]], "radialErrorE" -> tot[[11]],
    "angularErrorN" -> Total[Lookup[cells, "outN"]] + Total[Lookup[cells, "inN"]],
    "angularErrorE" -> Total[Lookup[cells, "outE"]] + Total[Lookup[cells, "inE"]],
    "nRays" -> nRays, "nPoints" -> Round[points], "nUnconvergedPanels" -> Round[tot[[13]]] + unresolved,
    "converged" -> Boole[converged && unresolved == 0]|>}
];

basinResultWL[index_, center_, z_, tot_, computeIQA_, report_] := <|
  "atomIndex" -> index,
  "nuclearCharge" -> z,
  "center" -> center,
  "N" -> tot[[1]],
  "q" -> z - tot[[1]],
  "dipole" -> tot[[2 ;; 4]],
  "volume" -> tot[[5]],
  "G" -> tot[[6]],
  "K" -> tot[[7]],
  "L" -> tot[[7]] - tot[[6]],
  "EVirial" -> -tot[[6]],
  "VIQA" -> tot[[8]],
  "EIQA" -> If[computeIQA != 0, tot[[6]] + tot[[8]], tot[[6]]],
  "report" -> report
|>;

aimIntegrateAtomAdaptive[wfn_Association, atom_Integer, nTheta_Integer: 24, nPhi_Integer: 48,
  tolN_: 5.*^-5, tolE_: 3.*^-3, maxRays_Integer: 400000, computeIQA_Integer: 1] := Module[{fld, bad, tot, rep},
  {fld, bad} = fitCaptureWL[wfn, basinFieldWL[wfn, atom, computeIQA]];
  {tot, rep} = basinCubatureWL[wfn, fld, {N[tolN], Min[N[tolN], 1.*^-5], N[tolE]}, nTheta, nPhi, maxRays];
  If[bad > 0, rep["converged"] = 0];
  basinResultWL[atom, fld["origin"], fld["originZ"], tot, computeIQA, rep]
];

aimIntegrateAttractorBasin[wfn_Association, attractors_List, target_Integer, nTheta_Integer: 24,
  nPhi_Integer: 48, tolN_: 5.*^-5, maxRays_Integer: 400000] := Module[{fld, bad, tot, rep},
  If[!(AllTrue[N[Flatten[attractors]], Abs[#] <= 1.*^6 &] &&
       AllTrue[Subsets[N[attractors], {2}], Total[(#[[1]] - #[[2]])^2] > 1.*^-8 &]),
    Return[Failure["AttractorList", <|"Code" -> -1|>], Module]];
  {fld, bad} = fitCaptureWL[wfn, attractorFieldWL[wfn, attractors, target]];
  {tot, rep} = basinCubatureWL[wfn, fld, {N[tolN], Min[N[tolN], 1.*^-5], 3.*^-3}, nTheta, nPhi, maxRays];
  If[bad > 0, rep["converged"] = 0];
  basinResultWL[target, fld["origin"], fld["originZ"], tot, 0, rep]
];

aimIntegrateBasins[
  wfn_Association,
  nTheta_Integer: 14,
  nPhi_Integer: 28,
  nRad_Integer: 32,
  computeIQA_Integer: 1
] := Module[{atomsOut, unconverged},
  atomsOut = Table[
    aimIntegrateAtomAdaptive[wfn, a - 1, nTheta, nPhi, 5.*^-5, 3.*^-3, 400000, computeIQA],
    {a, 1, Length[wfn["atomicZ"]]}
  ];
  (* as the C17 entry points: -6 when some basin is not converged, with every result present *)
  unconverged = Select[atomsOut, #["report"]["converged"] == 0 &];
  atomsOut = Map[KeyDrop[#, "report"] &, atomsOut];
  <|
    "status" -> If[unconverged === {}, 0, -6],
    "unconvergedAtoms" -> Map[#["atomIndex"] &, unconverged],
    "atoms" -> atomsOut,
    "populationClosureResidual" -> Total[Lookup[atomsOut, "N"]] - Total[wfn["noOcc"]],
    "lagrangianSum" -> Total[Lookup[atomsOut, "L"]],
    "maxAbsL" -> Max[Abs[Lookup[atomsOut, "L"]]],
    "totalEIQA" -> Total[Lookup[atomsOut, "EIQA"]]
  |>
];

(* -------------------------------------------------------------------------
 * Section 8.5: Zero-ODE Variational IAS, Bounded-Ball Gauss-Maxwell Flux,
 *              and the compatibility basin entry point (v1.4.0)
 * ------------------------------------------------------------------------- *)

chebTauPair[nt_Integer, tau_] := Module[{x, tArr, dtArr, dPrev2, dPrev1, dCur, n},
  x = 2.0 * tau - 1.0;
  tArr = ConstantArray[0.0, nt];
  dtArr = ConstantArray[0.0, nt];
  tArr[[1]] = 1.0;
  dtArr[[1]] = 0.0;
  If[nt >= 2,
    tArr[[2]] = x;
    dtArr[[2]] = 2.0;
    dPrev2 = 0.0;
    dPrev1 = 1.0;
    Do[
      tArr[[n]] = 2.0 * x * tArr[[n - 1]] - tArr[[n - 2]];
      dCur = 2.0 * tArr[[n - 1]] + 2.0 * x * dPrev1 - dPrev2;
      dtArr[[n]] = 2.0 * dCur;
      dPrev2 = dPrev1;
      dPrev1 = dCur,
      {n, 3, nt}
    ]
  ];
  {tArr, dtArr}
];

(* 1.7.1: symmetry shortcuts are off until they can be proven, as in the C library. No mirror plane is taken from
   a wavefunction, so the attractor symmetrisation and the ascent guard of the basin integration do nothing. Up to
   1.7.0 a plane was accepted after the density agreed at two points near the centre of the nuclei. *)
detectMirrorPlanesWL[wfn_Association] := <|"cbar" -> {0.0, 0.0, 0.0}, "normals" -> {}|>;

aimIASGaussMaxwellZeroODE[
  wfn_Association,
  atomCup_Integer,
  atomOther_Integer,
  rBallBohr_: 4.8,
  nCheb_Integer: 8,
  mFourier_Integer: 2
] := Module[
  {atomXYZ, atomicZ, nat, nt, mp, rCup, rOth, vCO, dAB, segT, segPts, segRho, minIdx,
   cp, bcp, r0Vec, r0, rBall, ez, uRef, ey, ex, mirrorExact, maxSteps, pathEnds,
   modes, nPar, nqT, nqP, nqTot, xtq, wtq, wpq, logRat, cVec, nIters, rmsCos,
   ntC, npC, nCol, xtc, wtc, rCol, rpCol, erhoCol, ephiCol, bTh, bTht, bThp, regW,
   evalResJac, lam, fVec, jMat, cost, iter, aMat, rhs, dc, cTry, tryOut, fTry, costTry,
   sRim, pQuad, nQuad, iasArea, rhoMax2, rhoMax, thRim, tau, wT, phi, cpV, spV,
   tCheb, dtCheb, erV, epV, sVal, stVal, spVal, th, tht, thp, st, ct, uV, utV, ptT, ppT, nRaw, w2,
   mBatchIAS, dBatchIAS, fluxIAS, gradFluxIAS, mCos2, span, dS, mBatchCap, dBatchCap, fluxCap, gradFluxCap},
  atomXYZ = N[wfn["atomXYZ"]];
  atomicZ = N[wfn["atomicZ"]];
  nat = Length[atomicZ];
  If[atomCup < 0 || atomCup >= nat || atomOther < 0 || atomOther >= nat || atomCup == atomOther,
    Return[Failure["InvalidAtomIndices", <|"AtomCup" -> atomCup, "AtomOther" -> atomOther|>], Module]
  ];
  nt = Clip[If[nCheb <= 0, 8, nCheb], {2, 14}];
  mp = Clip[If[mFourier < 0, 2, mFourier], {0, 6}];
  rCup = atomXYZ[[atomCup + 1]];
  rOth = atomXYZ[[atomOther + 1]];
  vCO = rOth - rCup;
  dAB = Norm[vCO];

  segT = Table[0.08 + 0.84 * (i / 24.0), {i, 0, 24}];
  segPts = Map[Function[{tv}, rCup + tv * vCO], segT];
  segRho = Map[Function[{pt}, N[aimEvalDensityPoint[wfn, pt, 0, 0]["rho"]]], segPts];
  (* 1.7.1, as in C: a density maximum between the pair (a non-nuclear maximum, as midway in Li2, or a third atom on
     the segment) leaves no single surface between the two atoms; refused before any saddle is chosen when the samples
     have two minima or more, and below when the bond path of the saddle found does not join the two atoms *)
  If[Count[Range[2, 24], i_ /; segRho[[i]] < segRho[[i - 1]] && segRho[[i]] <= segRho[[i + 1]]] >= 2,
    Return[Failure["MaximumBetweenPair", <|"AtomCup" -> atomCup, "AtomOther" -> atomOther|>], Module]
  ];
  minIdx = First[Ordering[segRho, 1]];
  cp = aimCertifyCriticalPoint[wfn, segPts[[minIdx]], 1.*^-4];
  If[cp["status"] != 0 || cp["type"] != 2,
    Return[Failure["NoBondCriticalPoint", cp], Module]
  ];
  bcp = N[cp["xyz"]];
  r0Vec = bcp - rCup;
  r0 = Norm[r0Vec];
  maxSteps = IntegerPart[4.0 * dAB / 0.02] + 50;
  pathEnds = {aimTraceBondPath[wfn, bcp, 1, 0.02, maxSteps]["terminusAtom0Based"],
    aimTraceBondPath[wfn, bcp, -1, 0.02, maxSteps]["terminusAtom0Based"]};
  If[Sort[pathEnds] =!= Sort[{atomCup, atomOther}],
    Return[Failure["MaximumBetweenPair", <|"AtomCup" -> atomCup, "AtomOther" -> atomOther, "BondPathEnds" -> pathEnds|>],
      Module]
  ];
  rBall = If[N[rBallBohr] > 0.0, N[rBallBohr], 4.8];
  If[rBall < 1.25 * r0, rBall = 1.25 * r0];

  ez = r0Vec / r0;
  uRef = If[Abs[ez[[1]]] < 0.9, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}];
  ey = Cross[ez, uRef]; ey = ey / Norm[ey];
  ex = Cross[ey, ez];   ex = ex / Norm[ex];

  (* 1.7.1: the closed-form mirror disk of a symmetric diatomic is not taken, as in the C library, because the
     mirror symmetry of the density is not proven; the surface is always found by the collocation below *)
  mirrorExact = 0;

  modes = Join[
    Table[{n, 0, 0}, {n, 0, nt - 1}],
    Flatten[Table[{{n, m, 1}, {n, m, 2}}, {n, 0, nt - 1}, {m, 1, mp}], 2]
  ];
  nPar = Length[modes];
  cVec = ConstantArray[0.0, nPar];
  nIters = 0;
  rmsCos = 0.0;

  If[mirrorExact == 0,
    ntC = nt + 6;
    npC = Max[12, 2 * mp + 6];
    nCol = ntC * npC;
    {xtc, wtc} = gaussLegendreRule[ntC];
    logRat = Log[rBall / r0];
    regW = Map[Function[{md}, 1.*^-6 * (md[[1]]^2 + md[[2]]^2)], modes];

    rCol = ConstantArray[0.0, nCol];
    rpCol = ConstantArray[0.0, nCol];
    erhoCol = ConstantArray[0.0, {nCol, 3}];
    ephiCol = ConstantArray[0.0, {nCol, 3}];
    bTh = ConstantArray[0.0, {nCol, nPar}];
    bTht = ConstantArray[0.0, {nCol, nPar}];
    bThp = ConstantArray[0.0, {nCol, nPar}];

    Do[
      tau = 0.5 * (xtc[[it]] + 1.0);
      {tCheb, dtCheb} = chebTauPair[nt, tau];
      Do[
        With[{q = (it - 1) * npC + ip, ph = 2.0 * Pi * (ip - 0.5) / npC, rv = r0 * Exp[logRat * tau^2]},
          rCol[[q]] = rv;
          rpCol[[q]] = rv * (2.0 * logRat * tau);
          erhoCol[[q]] = Cos[ph] * ex + Sin[ph] * ey;
          ephiCol[[q]] = -Sin[ph] * ex + Cos[ph] * ey;
          Do[
            With[{n = modes[[k, 1]], m = modes[[k, 2]], kd = modes[[k, 3]]},
              With[{
                ang = Which[kd == 0, 1.0, kd == 1, Cos[m * ph], True, Sin[m * ph]],
                dang = Which[kd == 0, 0.0, kd == 1, -m * Sin[m * ph], True, m * Cos[m * ph]]
              },
                bTh[[q, k]] = tau * tCheb[[n + 1]] * ang;
                bTht[[q, k]] = (tCheb[[n + 1]] + tau * dtCheb[[n + 1]]) * ang;
                bThp[[q, k]] = tau * tCheb[[n + 1]] * dang
              ]
            ],
            {k, 1, nPar}
          ]
        ],
        {ip, 1, npC}
      ],
      {it, 1, ntC}
    ];

    cVec[[1]] = ArcCos[Min[0.95, r0 / rBall]];

    evalResJac = Function[{cv, wantJac},
      Module[{thV, thtV, thpV, fC, jC, sumC2, q, stV, ctV, uQ, utQ, pQ, ptQ, ppQ, nQ, nnQ, nHat,
              dEv, rhoQ, gQ, gnQ, gHat, wQ, gdn, hQ, rUt, dgDth, dgHat, dwDth, dPtDth, dPpDth,
              dNDth, dNDtht, dNDthp, dnTh, dnTht, dnThp, dfTh, dfTht, dfThp},
        thV = bTh . cv;
        If[AnyTrue[thV, Function[{tv}, !(tv > 1.*^-5 && tv < Pi - 1.*^-4)]],
          Return[<|"ok" -> False|>, Module]
        ];
        thtV = bTht . cv;
        thpV = bThp . cv;
        fC = ConstantArray[0.0, nCol + nPar];
        jC = If[wantJac, ConstantArray[0.0, {nCol + nPar, nPar}], None];
        sumC2 = 0.0;
        Do[
          stV = Sin[thV[[q]]]; ctV = Cos[thV[[q]]];
          uQ = stV * erhoCol[[q]] + ctV * ez;
          utQ = ctV * erhoCol[[q]] - stV * ez;
          pQ = rCup + rCol[[q]] * uQ;
          ptQ = rpCol[[q]] * uQ + (rCol[[q]] * thtV[[q]]) * utQ;
          ppQ = (rCol[[q]] * thpV[[q]]) * utQ + (rCol[[q]] * stV) * ephiCol[[q]];
          nQ = Cross[ptQ, ppQ];
          nnQ = Max[Norm[nQ], 1.*^-15];
          nHat = nQ / nnQ;
          dEv = aimEvalDensityPoint[wfn, pQ, If[wantJac, 2, 1], 0];
          rhoQ = Max[N[dEv["rho"]], 1.*^-30];
          gQ = N[dEv["grad"]];
          gnQ = Max[Norm[gQ], 1.*^-15];
          gHat = gQ / gnQ;
          wQ = rhoQ^0.15;
          gdn = gHat . nHat;
          fC[[q]] = wQ * gdn;
          sumC2 = sumC2 + gdn^2;
          If[wantJac,
            hQ = N[dEv["hess"]];
            rUt = rCol[[q]] * utQ;
            dgDth = hQ . rUt;
            dgHat = (dgDth - gHat * (gHat . dgDth)) / gnQ;
            dwDth = 0.15 * (rhoQ^(-0.85)) * (gQ . rUt);
            dPtDth = rpCol[[q]] * utQ - (rCol[[q]] * thtV[[q]]) * uQ;
            dPpDth = -(rCol[[q]] * thpV[[q]]) * uQ + (rCol[[q]] * ctV) * ephiCol[[q]];
            dNDth = Cross[dPtDth, ppQ] + Cross[ptQ, dPpDth];
            dNDtht = Cross[rUt, ppQ];
            dNDthp = Cross[ptQ, rUt];
            dnTh = (dNDth - nHat * (nHat . dNDth)) / nnQ;
            dnTht = (dNDtht - nHat * (nHat . dNDtht)) / nnQ;
            dnThp = (dNDthp - nHat * (nHat . dNDthp)) / nnQ;
            dfTh = dwDth * gdn + wQ * ((dgHat . nHat) + (gHat . dnTh));
            dfTht = wQ * (gHat . dnTht);
            dfThp = wQ * (gHat . dnThp);
            jC[[q]] = dfTh * bTh[[q]] + dfTht * bTht[[q]] + dfThp * bThp[[q]]
          ],
          {q, 1, nCol}
        ];
        Do[
          fC[[nCol + k]] = regW[[k]] * cv[[k]];
          If[wantJac, jC[[nCol + k, k]] = regW[[k]]],
          {k, 1, nPar}
        ];
        <|"ok" -> True, "f" -> fC, "J" -> jC, "rmsCos" -> Sqrt[sumC2 / nCol]|>
      ]
    ];

    lam = 1.*^-3;
    tryOut = evalResJac[cVec, True];
    fVec = tryOut["f"]; jMat = tryOut["J"]; rmsCos = tryOut["rmsCos"];
    cost = 0.5 * (fVec . fVec);
    Do[
      nIters = iter;
      aMat = Transpose[jMat] . jMat + (lam + 1.*^-12) * IdentityMatrix[nPar];
      rhs = -(Transpose[jMat] . fVec);
      dc = Quiet[Check[LinearSolve[aMat, rhs], None]];
      If[dc === None, lam = lam * 10.0; If[lam > 1.*^8, Break[], Continue[]]];
      If[Norm[dc] < 1.*^-10, Break[]];
      cTry = cVec + dc;
      tryOut = evalResJac[cTry, False];
      If[TrueQ[tryOut["ok"]],
        fTry = tryOut["f"];
        costTry = 0.5 * (fTry . fTry);
        If[costTry < cost,
          cVec = cTry;
          lam = Max[1.*^-8, 0.35 * lam];
          tryOut = evalResJac[cVec, True];
          fVec = tryOut["f"]; jMat = tryOut["J"]; rmsCos = tryOut["rmsCos"];
          If[Abs[cost - costTry] < 1.*^-13 * (1.0 + cost), cost = costTry; Break[]];
          cost = costTry;
          Continue[]
        ]
      ];
      lam = lam * 4.0;
      If[lam > 1.*^8, Break[]],
      {iter, 1, 35}
    ]
  ];

  (* 2D Quadrature on IAS Patch + Exact S_{R_ball} Spherical Cap *)
  nqT = 24; nqP = 32; nqTot = nqT * nqP;
  {xtq, wtq} = gaussLegendreRule[nqT];
  wpq = 2.0 * Pi / nqP;
  logRat = Log[rBall / r0];
  pQuad = ConstantArray[0.0, {nqTot, 3}];
  nQuad = ConstantArray[0.0, {nqTot, 3}];
  sRim = ConstantArray[0.0, nqP];
  iasArea = 0.0;

  If[mirrorExact == 1,
    rhoMax2 = Max[0.0, rBall^2 - r0^2];
    rhoMax = Sqrt[rhoMax2];
    thRim = ArcCos[r0 / rBall];
    sRim = ConstantArray[thRim, nqP];
    Do[
      tau = 0.5 * (xtq[[it]] + 1.0);
      wT = 0.5 * wtq[[it]];
      Do[
        With[{q = (it - 1) * nqP + ip, ph = 2.0 * Pi * (ip - 0.5) / nqP, jac = tau * rhoMax2},
          erV = Cos[ph] * ex + Sin[ph] * ey;
          pQuad[[q]] = rCup + (tau * rhoMax) * erV + r0 * ez;
          nQuad[[q]] = (wT * wpq * jac) * ez;
          iasArea = iasArea + wT * wpq * jac
        ],
        {ip, 1, nqP}
      ],
      {it, 1, nqT}
    ],
    Do[
      phi = 2.0 * Pi * (ip - 0.5) / nqP;
      sVal = Sum[
        cVec[[k]] * Which[modes[[k, 3]] == 0, 1.0, modes[[k, 3]] == 1, Cos[modes[[k, 2]] * phi], True, Sin[modes[[k, 2]] * phi]],
        {k, 1, nPar}
      ];
      sRim[[ip]] = Clip[sVal, {1.*^-5, Pi - 1.*^-4}],
      {ip, 1, nqP}
    ];
    Do[
      tau = 0.5 * (xtq[[it]] + 1.0);
      wT = 0.5 * wtq[[it]];
      {tCheb, dtCheb} = chebTauPair[nt, tau];
      Do[
        phi = 2.0 * Pi * (ip - 0.5) / nqP;
        erV = Cos[phi] * ex + Sin[phi] * ey;
        epV = -Sin[phi] * ex + Cos[phi] * ey;
        sVal = 0.0; stVal = 0.0; spVal = 0.0;
        Do[
          With[{n = modes[[k, 1]], m = modes[[k, 2]], kd = modes[[k, 3]]},
            With[{
              ang = Which[kd == 0, 1.0, kd == 1, Cos[m * phi], True, Sin[m * phi]],
              dang = Which[kd == 0, 0.0, kd == 1, -m * Sin[m * phi], True, m * Cos[m * phi]]
            },
              sVal = sVal + cVec[[k]] * tCheb[[n + 1]] * ang;
              stVal = stVal + cVec[[k]] * dtCheb[[n + 1]] * ang;
              spVal = spVal + cVec[[k]] * tCheb[[n + 1]] * dang
            ]
          ],
          {k, 1, nPar}
        ];
        th = tau * sVal; tht = sVal + tau * stVal; thp = tau * spVal;
        st = Sin[th]; ct = Cos[th];
        uV = st * erV + ct * ez;
        utV = ct * erV - st * ez;
        With[{q = (it - 1) * nqP + ip, rv = r0 * Exp[logRat * tau^2]},
          ptT = (rv * 2.0 * logRat * tau) * uV + (rv * tht) * utV;
          ppT = (rv * thp) * utV + (rv * st) * epV;
          nRaw = Cross[ptT, ppT];
          w2 = wT * wpq;
          pQuad[[q]] = rCup + rv * uV;
          nQuad[[q]] = w2 * nRaw;
          iasArea = iasArea + w2 * Norm[nRaw]
        ],
        {ip, 1, nqP}
      ],
      {it, 1, nqT}
    ]
  ];

  mBatchIAS = aimEvalMaxwellFieldsBatch[wfn, pQuad, -1];
  dBatchIAS = aimEvalDensityBatch[wfn, pQuad, 1, 0];
  fluxIAS = Sum[N[mBatchIAS[[q, "ETot"]]] . nQuad[[q]], {q, 1, nqTot}] / (4.0 * Pi);
  gradFluxIAS = Sum[N[dBatchIAS[[q, "grad"]]] . nQuad[[q]], {q, 1, nqTot}];
  If[mirrorExact == 1,
    mCos2 = Sum[
      With[{gv = N[dBatchIAS[[q, "grad"]]], nv = nQuad[[q]]},
        If[Norm[gv] > 1.*^-20 && Norm[nv] > 1.*^-20, ((gv . nv) / (Norm[gv] * Norm[nv]))^2, 0.0]
      ],
      {q, 1, nqTot}
    ];
    rmsCos = Sqrt[mCos2 / nqTot]
  ];

  Do[
    tau = 0.5 * (xtq[[it]] + 1.0);
    wT = 0.5 * wtq[[it]];
    Do[
      phi = 2.0 * Pi * (ip - 0.5) / nqP;
      span = Pi - sRim[[ip]];
      th = sRim[[ip]] + span * tau;
      st = Sin[th]; ct = Cos[th];
      erV = Cos[phi] * ex + Sin[phi] * ey;
      uV = st * erV + ct * ez;
      dS = (wT * span * wpq) * (rBall^2 * st);
      With[{q = (it - 1) * nqP + ip},
        pQuad[[q]] = rCup + rBall * uV;
        nQuad[[q]] = dS * uV
      ],
      {ip, 1, nqP}
    ],
    {it, 1, nqT}
  ];

  mBatchCap = aimEvalMaxwellFieldsBatch[wfn, pQuad, -1];
  dBatchCap = aimEvalDensityBatch[wfn, pQuad, 1, 0];
  fluxCap = Sum[N[mBatchCap[[q, "ETot"]]] . nQuad[[q]], {q, 1, nqTot}] / (4.0 * Pi);
  gradFluxCap = Sum[N[dBatchCap[[q, "grad"]]] . nQuad[[q]], {q, 1, nqTot}];

  <|
    "bcpXYZ" -> bcp,
    "bcpRho" -> N[cp["rho"]],
    "r0BCP" -> r0,
    "rBall" -> rBall,
    "rmsZeroFluxCos" -> rmsCos,
    "fluxIAS" -> fluxIAS,
    "fluxCap" -> fluxCap,
    "QNet" -> fluxIAS + fluxCap,
    "NElec" -> atomicZ[[atomCup + 1]] - (fluxIAS + fluxCap),
    "LDefect2D" -> -0.25 * (gradFluxIAS + gradFluxCap),
    "iasArea" -> iasArea,
    "nIters" -> nIters,
    "mirrorExact" -> mirrorExact
  |>
];

aimIntegrateBasinsZeroODE[
  wfn_Association,
  nTheta_Integer: 14,
  nPhi_Integer: 28,
  nRad_Integer: 32,
  computeIQA_Integer: 1
] := aimIntegrateBasins[wfn, nTheta, nPhi, nRad, computeIQA];

(* -------------------------------------------------------------------------
 * Section 10: G_{4+M_F,4+M_F,0|M_B,M_B} Core, Isomorphic Dyadic <-> Witt,
 *             Faraday Maxwell Stress, MTH 4c Polar Horizon, & Sector Plugins
 * ------------------------------------------------------------------------- *)

$ga44Sig = {1, -1, -1, -1, 1, -1, 1, 1};

aimGA44MetricSig[] := $ga44Sig;

ga44PopCount[x_Integer] := DigitCount[BitAnd[x, 255], 2, 1];

$ga44SignTable = Table[
  Module[{swaps = 0, s, common},
    Do[
      If[BitGet[b, i] == 1,
        swaps += ga44PopCount[BitShiftRight[a, i + 1]]
      ],
      {i, 0, 7}
    ];
    s = If[OddQ[swaps], -1, 1];
    common = BitAnd[a, b];
    Do[
      If[BitGet[common, i] == 1, s = s * $ga44Sig[[i + 1]]],
      {i, 0, 7}
    ];
    s
  ],
  {a, 0, 255}, {b, 0, 255}
];

aimMV44Blade[mask_Integer, coeff_: 1] := Module[{arr},
  arr = ConstantArray[0, 256];
  arr[[mask + 1]] = coeff;
  arr
];

aimMV44GP[a_List, b_List] := Module[{res, nzA, nzB, idxOut},
  res = ConstantArray[0, 256];
  nzA = Flatten[Position[a, _?(# =!= 0 && # =!= 0. &), {1}, Heads -> False]];
  nzB = Flatten[Position[b, _?(# =!= 0 && # =!= 0. &), {1}, Heads -> False]];
  Do[
    Do[
      idxOut = BitXor[ia - 1, ib - 1] + 1;
      res[[idxOut]] = res[[idxOut]] + $ga44SignTable[[ia, ib]] * a[[ia]] * b[[ib]],
      {ib, nzB}
    ],
    {ia, nzA}
  ];
  res
];

aimMV44Wedge[a_List, b_List] := Module[{res, nzA, nzB, ma, mb, idxOut},
  res = ConstantArray[0, 256];
  nzA = Flatten[Position[a, _?(# =!= 0 && # =!= 0. &), {1}, Heads -> False]];
  nzB = Flatten[Position[b, _?(# =!= 0 && # =!= 0. &), {1}, Heads -> False]];
  Do[
    ma = ia - 1;
    Do[
      mb = ib - 1;
      If[BitAnd[ma, mb] == 0,
        idxOut = BitXor[ma, mb] + 1;
        res[[idxOut]] = res[[idxOut]] + $ga44SignTable[[ia, ib]] * a[[ia]] * b[[ib]]
      ],
      {ib, nzB}
    ],
    {ia, nzA}
  ];
  res
];

aimMV44LContract[a_List, b_List] := Module[{res, nzA, nzB, ma, mb, idxOut},
  res = ConstantArray[0, 256];
  nzA = Flatten[Position[a, _?(# =!= 0 && # =!= 0. &), {1}, Heads -> False]];
  nzB = Flatten[Position[b, _?(# =!= 0 && # =!= 0. &), {1}, Heads -> False]];
  Do[
    ma = ia - 1;
    Do[
      mb = ib - 1;
      If[BitAnd[ma, mb] == ma,
        idxOut = BitXor[ma, mb] + 1;
        res[[idxOut]] = res[[idxOut]] + $ga44SignTable[[ia, ib]] * a[[ia]] * b[[ib]]
      ],
      {ib, nzB}
    ],
    {ia, nzA}
  ];
  res
];

aimMV44Reverse[a_List] := Table[
  With[{g = ga44PopCount[m]},
    If[OddQ[Quotient[g * (g - 1), 2]], -a[[m + 1]], a[[m + 1]]]
  ],
  {m, 0, 255}
];

aimMV44NullConformal[] := Module[{eo, einf, dvir},
  eo   = (1/2) * (aimMV44Blade[BitShiftLeft[1, 4], 1] + aimMV44Blade[BitShiftLeft[1, 5], 1]);
  einf = aimMV44Blade[BitShiftLeft[1, 5], 1] - aimMV44Blade[BitShiftLeft[1, 4], 1];
  dvir = aimMV44Wedge[eo, einf];
  <|"eo" -> eo, "einf" -> einf, "dvir" -> dvir|>
];

buildWitt33Pairs[] := Module[{mMasks, pMasks, wDn, wUp},
  mMasks = {BitShiftLeft[1, 1], BitShiftLeft[1, 2], BitShiftLeft[1, 3]};
  pMasks = {BitShiftLeft[1, 4], BitShiftLeft[1, 6], BitShiftLeft[1, 7]};
  wDn = Table[(1/Sqrt[2]) * (aimMV44Blade[pMasks[[i]], 1] + aimMV44Blade[mMasks[[i]], 1]), {i, 1, 3}];
  wUp = Table[(1/Sqrt[2]) * (aimMV44Blade[pMasks[[i]], 1] - aimMV44Blade[mMasks[[i]], 1]), {i, 1, 3}];
  {wDn, wUp}
];

aimDyadic3x3ToWitt44[mat3x3_List] := Module[{wDn, wUp, acc},
  {wDn, wUp} = buildWitt33Pairs[];
  acc = ConstantArray[0, 256];
  Do[
    If[mat3x3[[i, j]] =!= 0,
      acc = acc + (1/2) * mat3x3[[i, j]] * aimMV44Wedge[wDn[[i]], wUp[[j]]]
    ],
    {i, 1, 3}, {j, 1, 3}
  ];
  acc
];

aimWitt44ToDyadic3x3[mvB_List] := Module[{wDn, wUp, mat, comm},
  {wDn, wUp} = buildWitt33Pairs[];
  mat = Table[
    comm = aimMV44GP[mvB, wDn[[j]]] - aimMV44GP[wDn[[j]], mvB];
    (1/2) * (aimMV44GP[wUp[[i]], comm][[1]] + aimMV44GP[comm, wUp[[i]]][[1]]),
    {i, 1, 3}, {j, 1, 3}
  ];
  <|"dyadic" -> mat, "trace" -> Tr[mat]|>
];

aimMaxwellFaradayStress44[eVec3_List, bVec3_List, cAU_: 137.035999084] := Module[
  {g0, i4, fMV, bEv, gk, gkG0, f2, t0, poynting, tMat, gj, tj},
  g0  = aimMV44Blade[1, 1];
  i4  = aimMV44Blade[15, 1];
  fMV = ConstantArray[0, 256];
  bEv = ConstantArray[0, 256];
  Do[
    gk = aimMV44Blade[BitShiftLeft[1, k], 1];
    gkG0 = aimMV44GP[gk, g0];
    fMV = fMV + eVec3[[k]] * gkG0;
    bEv = bEv + cAU * bVec3[[k]] * gkG0,
    {k, 1, 3}
  ];
  fMV = fMV + aimMV44GP[i4, bEv];
  f2  = aimMV44GP[fMV, fMV];
  t0  = aimMV44GP[aimMV44GP[fMV, g0], fMV];
  poynting = Table[-(cAU / (8 * Pi)) * t0[[BitShiftLeft[1, k] + 1]], {k, 1, 3}];
  tMat = Transpose[Table[
    gj = aimMV44Blade[BitShiftLeft[1, j], 1];
    tj = aimMV44GP[aimMV44GP[fMV, gj], fMV];
    Table[-(1 / (8 * Pi)) * tj[[BitShiftLeft[1, i] + 1]], {i, 1, 3}],
    {j, 1, 3}
  ]];
  <|
    "faradayMV"    -> fMV,
    "lagrangianEM" -> f2[[1]] / (8 * Pi),
    "energyDens"   -> -t0[[2]] / (8 * Pi),
    "poynting"     -> poynting,
    "stressDyadic" -> tMat
  |>
];

aimCovariantDipole44[dRaw3_List, qNet_, shiftY3_List] := Module[
  {nc, eo, einf, d0, yVec, tRot, tRev, d1, dShift3},
  nc   = aimMV44NullConformal[];
  eo   = nc["eo"];
  einf = nc["einf"];
  d0   = qNet * eo + Sum[dRaw3[[k]] * aimMV44Blade[BitShiftLeft[1, k], 1], {k, 1, 3}];
  yVec = Sum[shiftY3[[k]] * aimMV44Blade[BitShiftLeft[1, k], 1], {k, 1, 3}];
  tRot = aimMV44Blade[0, 1] + (1/2) * aimMV44Wedge[yVec, einf];
  tRev = aimMV44Reverse[tRot];
  d1   = aimMV44GP[aimMV44GP[tRot, d0], tRev];
  dShift3 = Table[d1[[BitShiftLeft[1, k] + 1]], {k, 1, 3}];
  <|"dipoleOrigMV" -> d0, "dipoleShiftedMV" -> d1, "dipoleShifted3" -> dShift3|>
];

$staEvenMasks = {0, 6, 10, 12, 9, 3, 5, 15};
$staEvenSigns = {1, -1, -1, -1, -1, -1, -1, 1};

aimDiracPolarMTH[spinorEven8_List] := Module[
  {psi, psiRev, pp, i4, ppI4, sigma, omega, rho0, beta, g0, jMV, phaseInv, rMV, rot8},
  psi = ConstantArray[0, 256];
  Do[
    psi[[$staEvenMasks[[a]] + 1]] = psi[[$staEvenMasks[[a]] + 1]] + $staEvenSigns[[a]] * spinorEven8[[a]],
    {a, 1, 8}
  ];
  psiRev = aimMV44Reverse[psi];
  pp   = aimMV44GP[psi, psiRev];
  i4   = aimMV44Blade[15, 1];
  ppI4 = aimMV44GP[pp, i4];
  sigma = pp[[1]];
  omega = -ppI4[[1]];
  rho0  = Sqrt[sigma^2 + omega^2];
  beta  = If[TrueQ[rho0 == 0], 0, ArcTan[sigma, omega]];
  g0    = aimMV44Blade[1, 1];
  jMV   = aimMV44GP[aimMV44GP[psi, g0], psiRev];
  If[TrueQ[rho0 == 0],
    rot8 = {1, 0, 0, 0, 0, 0, 0, 0},
    phaseInv = (1 / Sqrt[rho0]) * (Cos[beta / 2] * aimMV44Blade[0, 1] - Sin[beta / 2] * i4);
    rMV  = aimMV44GP[phaseInv, psi];
    rot8 = Table[$staEvenSigns[[a]] * rMV[[$staEvenMasks[[a]] + 1]], {a, 1, 8}]
  ];
  <|
    "gammaOsmotic" -> jMV[[2]],
    "sigmaBar"     -> sigma,
    "omegaPS"      -> omega,
    "rho0"         -> rho0,
    "betaYT"       -> beta,
    "current4"     -> {jMV[[2]], jMV[[3]], jMV[[5]], jMV[[9]]},
    "rotorEven8"   -> rot8
  |>
];

aimComptonErfCoulomb[r_, lambdaC_] := Module[{u, rt2Lam},
  If[TrueQ[lambdaC <= 0],
    Return[<|"phi" -> 1 / r, "eRad" -> 1 / (r^2)|>, Module]
  ];
  rt2Lam = Sqrt[2] * lambdaC;
  If[TrueQ[r == 0] || (NumberQ[N[r / rt2Lam]] && Abs[N[r / rt2Lam]] < 1.*^-4),
    u = r / rt2Lam;
    Return[<|
      "phi"  -> (2 / (Sqrt[Pi] * rt2Lam)) * (1 - (u^2) / 3 + (u^4) / 10),
      "eRad" -> (2 / (Sqrt[Pi] * (rt2Lam^3))) * r * (2/3 - 2 * (u^2) / 5 + (u^4) / 7)
    |>, Module]
  ];
  u = r / rt2Lam;
  <|
    "phi"  -> Erf[u] / r,
    "eRad" -> (Erf[u] - (2 / Sqrt[Pi]) * u * Exp[-u^2]) / (r^2)
  |>
];

aimComptonPOVMWeight[sSigned_, meanCurvH_, lambdaC_] := Module[{u},
  If[TrueQ[lambdaC <= 0],
    Return[Which[sSigned < 0, 1, sSigned > 0, 0, True, 1/2], Module]
  ];
  u = sSigned / (Sqrt[2] * lambdaC);
  (1/2) * Erfc[u] + lambdaC * (1 / Sqrt[2 * Pi]) * meanCurvH * Exp[-u^2]
];

aimWfnFromSectorPlugin[pluginAssoc_Association] := Module[
  {wfn, caps, mode, cAU, lamC},
  wfn  = pluginAssoc["buildWfn"][];
  caps = Lookup[pluginAssoc, "capabilities", {}];
  mode = Lookup[pluginAssoc, "horizonMode", "AUTO"];
  cAU  = Lookup[pluginAssoc, "cAU", 137.035999084];
  lamC = Which[
    mode === "SHARP",   0.0,
    mode === "COMPTON", 1.0 / cAU,
    MemberQ[caps, "RELATIVISTIC" | "NONBO_WEYL"], 1.0 / cAU,
    True, 0.0
  ];
  Join[wfn, <|
    "pluginName"      -> Lookup[pluginAssoc, "name", "unnamed"],
    "mFermi"          -> Lookup[pluginAssoc, "mFermi", 0],
    "mBose"           -> Lookup[pluginAssoc, "mBose", 0],
    "xcTier"          -> Lookup[pluginAssoc, "xcTier", "NONE"],
    "xcTruncResidual" -> Lookup[pluginAssoc, "xcTruncResidual", 0.0],
    "horizonLambdaC"  -> lamC
  |>]
];

(* -------------------------------------------------------------------------
 * 10. 15-Rung L_chem Summit Model for H2+ & HD+ (v1.5.0)
 * ------------------------------------------------------------------------- *)

laguerreGenWL[n_Integer, a_, x_] := Module[{l0, l1, k, lk},
  If[n <= 0, Return[If[ListQ[x], ConstantArray[1.0, Length[x]], 1.0], Module]];
  l0 = If[ListQ[x], ConstantArray[1.0, Length[x]], 1.0];
  l1 = (1.0 + N[a]) - N[x];
  If[n == 1, Return[l1, Module]];
  Do[
    lk = (((2.0 * k - 1.0 + N[a]) - N[x]) * l1 - (k - 1.0 + N[a]) * l0) / k;
    l0 = l1;
    l1 = lk,
    {k, 2, n}
  ];
  l1
];

legendrePWL[n_Integer, x_] := Module[{p0, p1, k, pk},
  If[n <= 0, Return[If[ListQ[x], ConstantArray[1.0, Length[x]], 1.0], Module]];
  p0 = If[ListQ[x], ConstantArray[1.0, Length[x]], 1.0];
  p1 = N[x];
  If[n == 1, Return[p1, Module]];
  Do[
    pk = ((2.0 * k - 1.0) * N[x] * p1 - (k - 1.0) * p0) / k;
    p0 = p1;
    p1 = pk,
    {k, 2, n}
  ];
  p1
];

legendreDPWL[n_Integer, x_?NumericQ] := Module[{xv, denom, sgn, pn, pm1},
  If[n <= 0, Return[0.0, Module]];
  xv = N[x];
  denom = xv * xv - 1.0;
  If[Abs[denom] <= 1.*^-12,
    sgn = If[xv >= 0.0, 1.0, If[OddQ[n - 1], -1.0, 1.0]];
    Return[sgn * 0.5 * n * (n + 1), Module]
  ];
  pn  = legendrePWL[n, xv];
  pm1 = legendrePWL[n - 1, xv];
  n * (xv * pn - pm1) / denom
];

gaussLaguerreScaledWL[n_Integer, scale_?NumericQ] := Module[
  {jMat, ev, evec, ord, v0, wLag},
  jMat = Normal[SparseArray[
    {
      Band[{1, 1}] -> Table[2.0 * k + 1.0, {k, 0, n - 1}],
      Band[{1, 2}] -> Table[1.0 * k, {k, 1, n - 1}],
      Band[{2, 1}] -> Table[1.0 * k, {k, 1, n - 1}]
    },
    {n, n}
  ]];
  {ev, evec} = Eigensystem[jMat];
  ord  = Ordering[ev];
  ev   = ev[[ord]];
  evec = evec[[ord]];
  v0   = evec[[All, 1]];
  wLag = v0^2;
  {1.0 + ev / N[scale], (wLag * Exp[ev]) / N[scale]}
];

betheLnK0WL[rVal_?NumericQ] := Module[{rTab, bTab, rv, k, t},
  rTab = {0.0, 0.5, 1.0, 1.4, 1.8, 2.0, 2.2, 2.6, 3.0, 3.5, 4.0, 5.0, 6.0, 7.0};
  bTab = {
    4.370422917, 3.215803070, 3.062912414, 3.027454949, 3.015147393,
    3.012508830, 3.010932968, 3.009099455, 3.007520064, 3.004987392,
    3.001853814, 2.995328425, 2.990304442, 2.987243004
  };
  rv = N[rVal];
  If[!(NumericQ[rv] && rTab[[1]] <= rv <= rTab[[14]]), Return[Indeterminate, Module]];
  If[rv == rTab[[1]], Return[bTab[[1]], Module]];
  If[rv == rTab[[14]], Return[bTab[[14]], Module]];
  Do[
    If[rv >= rTab[[k]] && rv <= rTab[[k + 1]],
      t = (rv - rTab[[k]]) / (rTab[[k + 1]] - rTab[[k]]);
      Return[bTab[[k]] + t * (bTab[[k + 1]] - bTab[[k]]), Module]
    ],
    {k, 1, 13}
  ];
  Indeterminate
];

evalSigmaBatchWL[alpha_?NumericQ, xiVec_List, etaVec_List, cG_List, cU_] := Module[
  {uVec, euVec, yVec, fMat, gEvMat, gOdMat, sumVec},
  uVec   = xiVec - 1.0;
  euVec  = Exp[-alpha * uVec];
  yVec   = 2.0 * alpha * uVec;
  fMat   = Developer`ToPackedArray[Transpose[Table[euVec * laguerreGenWL[p, 0.0, yVec], {p, 0, 9}]]];
  gEvMat = Developer`ToPackedArray[Transpose[Table[legendrePWL[2 * q, etaVec], {q, 0, 7}]]];
  sumVec = Total[(fMat . Partition[cG, 8]) * gEvMat, {2}];
  If[ListQ[cU],
    gOdMat = Developer`ToPackedArray[Transpose[Table[legendrePWL[2 * q + 1, etaVec], {q, 0, 7}]]];
    sumVec = sumVec + Total[(fMat . Partition[cU, 8]) * gOdMat, {2}]
  ];
  sumVec
];

evalSigmaPtWL[alpha_?NumericQ, xi_?NumericQ, eta_?NumericQ, cG_List, cU_] :=
  First[evalSigmaBatchWL[alpha, {N[xi]}, {N[eta]}, cG, cU]];

solveProlateChannelWL[xiQ_List, wXi_List, etaQ_List, wEta_List, rVal_?NumericQ, alpha_?NumericQ, mAbs_Integer, etaOdd_Integer] := Module[
  {uVec, euVec, yVec, radXi, radXiSafe, fXi, dfXi, radEta, radEtaSafe, gEta, dgEta,
   bVal, bDxi, bDet, w2dMat, xi2Mat, eta2Mat, dVVec, prefTMat, wxKinVec, weKinVec,
   d1Vec, d2Vec, wCentVec, wVneVec, sMat, tMat, vMat, hMat, evalsS, evecsS, ordS,
   sMax, keepIdx, xMat, hOrth, eEl, vOrth, ordH, cOut, c0, t0, v0},
  uVec  = xiQ - 1.0;
  euVec = Exp[-alpha * uVec];
  yVec  = 2.0 * alpha * uVec;
  radXi = If[mAbs > 0, Map[Function[{xv}, Sqrt[Max[0.0, xv * xv - 1.0]]], xiQ], ConstantArray[1.0, Length[xiQ]]];
  radXiSafe = Map[Function[{rv}, Max[1.*^-15, rv]], radXi];

  fXi = Developer`ToPackedArray[Transpose[Table[
    Module[{lp, up},
      lp = laguerreGenWL[p, 0.0, yVec];
      up = lp * euVec;
      If[mAbs == 0, up, radXi * up]
    ],
    {p, 0, 9}
  ]]];
  dfXi = Developer`ToPackedArray[Transpose[Table[
    Module[{lp, dlp, up, dup},
      lp  = laguerreGenWL[p, 0.0, yVec];
      dlp = If[p == 0, ConstantArray[0.0, Length[xiQ]], -2.0 * alpha * laguerreGenWL[p - 1, 1.0, yVec]];
      up  = lp * euVec;
      dup = (-alpha * lp + dlp) * euVec;
      If[mAbs == 0, dup, (xiQ / radXiSafe) * up + radXi * dup]
    ],
    {p, 0, 9}
  ]]];

  radEta = If[mAbs > 0, Map[Function[{ev}, Sqrt[Max[0.0, 1.0 - ev * ev]]], etaQ], ConstantArray[1.0, Length[etaQ]]];
  radEtaSafe = Map[Function[{rv}, Max[1.*^-15, rv]], radEta];

  gEta = Developer`ToPackedArray[Transpose[Table[
    Module[{deg, pk},
      deg = 2 * q + etaOdd;
      pk  = legendrePWL[deg, etaQ];
      If[mAbs == 0, pk, radEta * pk]
    ],
    {q, 0, 7}
  ]]];
  dgEta = Developer`ToPackedArray[Transpose[Table[
    Module[{deg, pk, dpk},
      deg = 2 * q + etaOdd;
      pk  = legendrePWL[deg, etaQ];
      dpk = Map[Function[{ev}, legendreDPWL[deg, ev]], etaQ];
      If[mAbs == 0, dpk, (-etaQ / radEtaSafe) * pk + radEta * dpk]
    ],
    {q, 0, 7}
  ]]];

  bVal = Developer`ToPackedArray[KroneckerProduct[fXi, gEta]];
  bDxi = Developer`ToPackedArray[KroneckerProduct[dfXi, gEta]];
  bDet = Developer`ToPackedArray[KroneckerProduct[fXi, dgEta]];

  w2dMat   = 2.0 * Pi * Outer[Times, wXi, wEta];
  xi2Mat   = Outer[Times, xiQ^2, ConstantArray[1.0, Length[etaQ]]];
  eta2Mat  = Outer[Times, ConstantArray[1.0, Length[xiQ]], etaQ^2];
  dVVec    = Flatten[(0.125 * (rVal^3)) * (xi2Mat - eta2Mat) * w2dMat];
  prefTMat = 0.25 * rVal * w2dMat;
  wxKinVec = Flatten[prefTMat * (xi2Mat - 1.0)];
  weKinVec = Flatten[prefTMat * (1.0 - eta2Mat)];
  If[mAbs > 0,
    d1Vec = Map[Function[{v}, Max[1.*^-15, v]], Flatten[xi2Mat - 1.0]];
    d2Vec = Map[Function[{v}, Max[1.*^-15, v]], Flatten[1.0 - eta2Mat]];
    wCentVec = Flatten[prefTMat] * (mAbs^2) * (1.0 / d1Vec + 1.0 / d2Vec),
    wCentVec = ConstantArray[0.0, Length[dVVec]]
  ];
  wVneVec = Flatten[-(0.5 * (rVal^2)) * Outer[Times, xiQ, ConstantArray[1.0, Length[etaQ]]] * w2dMat];

  sMat = Transpose[bVal] . (dVVec * bVal);
  sMat = 0.5 * (sMat + Transpose[sMat]);
  tMat = Transpose[bDxi] . (wxKinVec * bDxi) + Transpose[bDet] . (weKinVec * bDet) + Transpose[bVal] . (wCentVec * bVal);
  tMat = 0.5 * (tMat + Transpose[tMat]);
  vMat = Transpose[bVal] . (wVneVec * bVal);
  vMat = 0.5 * (vMat + Transpose[vMat]);
  hMat = tMat + vMat;

  {evalsS, evecsS} = Eigensystem[sMat];
  ordS   = Ordering[evalsS];
  evalsS = evalsS[[ordS]];
  evecsS = evecsS[[ordS]];
  sMax   = Last[evalsS];
  keepIdx = Flatten[Position[evalsS, _?(# > 1.*^-12 * sMax &), {1}]];
  If[Length[keepIdx] == 0,
    Return[Failure["SingularOverlap", <|"MaxEval" -> sMax|>], Module]
  ];

  xMat  = Transpose[Map[Function[{k}, evecsS[[k]] / Sqrt[evalsS[[k]]]], keepIdx]];
  hOrth = Transpose[xMat] . hMat . xMat;
  hOrth = 0.5 * (hOrth + Transpose[hOrth]);
  {eEl, vOrth} = Eigensystem[hOrth];
  ordH  = Ordering[eEl];
  eEl   = eEl[[ordH]];
  vOrth = vOrth[[ordH]];
  cOut  = vOrth . Transpose[xMat];

  c0 = cOut[[1]];
  t0 = c0 . tMat . c0;
  v0 = c0 . vMat . c0;
  <|"C" -> cOut, "Eel" -> eEl, "nKeep" -> Length[keepIdx], "T0" -> t0, "V0" -> v0|>
];

(* Zero-flux surface and both basins of the clamped sigma density; mirrors aim_h2p_solve_basins.
   The surface eta_s(xi) leaves the bond critical point along d eta/d xi = (1-eta^2) psi_eta/((xi^2-1) psi_xi). *)
h2pLegendreAll[x_List] := Module[{p, d, dd, n},
  p = {ConstantArray[1.0, Length[x]], x};
  d = {ConstantArray[0.0, Length[x]], ConstantArray[1.0, Length[x]]};
  dd = {ConstantArray[0.0, Length[x]], ConstantArray[0.0, Length[x]]};
  Do[
    AppendTo[p, ((2.0 n - 1.0) x p[[n]] - (n - 1.0) p[[n - 1]]) / n];
    AppendTo[d, d[[n - 1]] + (2.0 n - 1.0) p[[n]]];
    AppendTo[dd, dd[[n - 1]] + (2.0 n - 1.0) d[[n]]],
    {n, 2, 15}];
  {p, d, dd}
];

h2pRadial[s_, u_] := Module[{eu, y, f, df, lp, a, da},
  eu = Exp[-s["alpha"] u];
  y = 2.0 s["alpha"] u;
  lp = Table[laguerreGenWL[k, 0.0, y], {k, 0, 9}];
  f = lp eu;
  df = (-s["alpha"] lp + Table[If[k == 0, 0.0, -2.0 s["alpha"] laguerreGenWL[k - 1, 1.0, y]], {k, 0, 9}]) eu;
  a = Riffle[f . s["cg"], f . s["cu"]];
  da = Riffle[df . s["cg"], df . s["cu"]];
  {a, da, f . s["cpi"], df . s["cpi"]}
];

(* psi, psi_xi, psi_eta, psi_etaeta, psi_xieta *)
h2pPsi[a_, da_, eta_] := Module[{p, d, dd},
  {p, d, dd} = h2pLegendreAll[{N[eta]}];
  First /@ {a . p, da . p, a . d, a . dd, da . d}
];

h2pRHS[s_, t_, y_] := Module[{u, xi, r, es, a, da, b, db, v, dEta, sides},
  u = Exp[t]; xi = 1.0 + u; r = s["R"]; es = y[[1]];
  If[!(-1.0 < es < 1.0), Return[$Failed, Module]];
  {a, da, b, db} = h2pRadial[s, u];
  dEta = 0.0;
  If[!s["frozen"],
    v = h2pPsi[a, da, es];
    If[v[[2]] == 0.0, Return[$Failed, Module]];
    dEta = (1.0 - es^2) v[[3]] / ((xi + 1.0) v[[2]])];
  sides = Table[
    Module[{half, mid, eta, w, p, d, dd, psi, px, pe, pia, rho, dV},
      half = 0.5 (bounds[[2]] - bounds[[1]]);
      mid = 0.5 (bounds[[2]] + bounds[[1]]);
      eta = mid + half s["xGE"];
      w = 2.0 Pi half s["wGE"];
      {p, d, dd} = h2pLegendreAll[eta];
      psi = a . p; px = da . p; pe = a . d;
      pia = b . p[[1 ;; 15 ;; 2]];
      rho = psi^2 + pia^2 (u (xi + 1.0)) (1.0 - eta^2);
      dV = 0.125 r^3 (xi^2 - eta^2);
      u {Total[w rho dV],
         Total[w 0.25 r (u (xi + 1.0) px^2 + (1.0 - eta^2) pe^2)],
         Total[w rho 0.25 r^2 (xi - eta)],
         Total[w rho 0.25 r^2 (xi + eta)],
         Total[w rho dV 0.5 r xi eta]}
    ],
    {bounds, {{-1.0, es}, {es, 1.0}}}];
  Join[{dEta}, sides[[1]], sides[[2]]]
];

$h2pRTol = 1.*^-13;
$h2pTail = 1.*^-9;
$h2pDPc = {0.0, 1/5, 3/10, 4/5, 8/9, 1.0, 1.0} // N;
$h2pDPa = N[{
  {}, {1/5}, {3/40, 9/40}, {44/45, -56/15, 32/9},
  {19372/6561, -25360/2187, 64448/6561, -212/729},
  {9017/3168, -355/33, 46732/5247, 49/176, -5103/18656},
  {35/384, 0, 500/1113, 125/192, -2187/6784, 11/84}}];
$h2pDPe = N[{71/57600, 0, -71/16695, 71/1920, -17253/339200, 22/525, -1/40}];

(* returns {y, errN} or $Failed *)
h2pDopri[s_, t0_, t1_, y0_] := Module[
  {t = t0, h = (t1 - t0) / 64.0, y = y0, k = ConstantArray[0, 7], errN = 0.0, last, ok, yt, err, d, i, step = 0, fac},
  k[[1]] = h2pRHS[s, t, y];
  If[k[[1]] === $Failed, Return[$Failed, Module]];
  While[step < 100000 && t < t1,
    step++;
    last = False;
    If[t + h >= t1, h = t1 - t; last = True];
    ok = True;
    Do[
      If[ok,
        yt = y + h ($h2pDPa[[i]] . k[[1 ;; i - 1]]);
        k[[i]] = h2pRHS[s, t + $h2pDPc[[i]] h, yt];
        ok = k[[i]] =!= $Failed],
      {i, 2, 7}];
    err = 1.*^300;
    If[ok, d = Abs[h ($h2pDPe . k)]; err = Max[d]];
    If[err <= $h2pRTol,
      t = If[last, t1, t + h];
      y = yt;
      k[[1]] = k[[7]];
      errN += d[[2]] + d[[7]];
      fac = If[err > 0.0, 0.9 ($h2pRTol / err)^0.2, 4.0];
      h *= Min[4.0, Max[0.5, fac]],
      h *= If[ok, Max[0.2, 0.9 ($h2pRTol / err)^0.2], 0.25];
      If[h < 1.*^-12, Return[$Failed, Module]]
    ]
  ];
  If[t >= t1, {y, errN}, $Failed]
];

h2pSolveBasins[s0_] := Module[
  {s = s0, a, da, g, xs, gs, brackets, lo, hi, eta, v, rhoB, lapB, slope, den, u0 = 1.*^-13, y, errN = 0.0,
   t, t1, tMax, uMax, xiFrozen, res, dy, tail, xGE, wGE},
  {xGE, wGE} = gaussLegendreRule[24];
  s["xGE"] = N[xGE]; s["wGE"] = N[wGE]; s["frozen"] = False;
  {a, da} = h2pRadial[s, 0.0][[1 ;; 2]];
  g[x_] := Module[{w = h2pPsi[a, da, x]}, w[[1]] w[[3]]];
  xs = Table[-0.99 + 0.01 k, {k, 0, 198}];
  gs = g /@ xs;
  brackets = Select[Range[2, 199], gs[[# - 1]] < 0.0 && gs[[#]] >= 0.0 &];
  If[brackets === {}, Return["NoBCP", Module]];
  hi = First[SortBy[brackets, Abs[0.5 (xs[[# - 1]] + xs[[#]])] &]];
  {lo, hi} = {xs[[hi - 1]], xs[[hi]]};
  Do[eta = 0.5 (lo + hi); If[g[eta] < 0.0, lo = eta, hi = eta], {60}];
  eta = 0.5 (lo + hi);
  Do[v = h2pPsi[a, da, eta]; If[v[[4]] != 0.0 && Abs[v[[3]] / v[[4]]] < 1.*^-8, eta -= v[[3]] / v[[4]]], {2}];
  v = h2pPsi[a, da, eta];
  rhoB = v[[1]]^2;
  lapB = (8.0 / (s["R"]^2 (1.0 - eta^2))) v[[1]] (2.0 v[[2]] + (1.0 - eta^2) v[[4]]);
  den = 2.0 v[[2]] - (1.0 - eta^2) v[[4]];
  If[den == 0.0, Return[$Failed, Module]];
  slope = (1.0 - eta^2) v[[5]] / den;
  y = ConstantArray[0.0, 11];
  y[[1]] = eta + slope u0;
  t = Log[u0]; uMax = 60.0 / s["alpha"]; tMax = Log[uMax]; xiFrozen = 1.0 + uMax;
  While[t < tMax,
    t1 = t + If[Exp[t] < 1.0 / s["alpha"], 2.0, 0.25];
    If[t1 > tMax, t1 = tMax];
    res = h2pDopri[s, t, t1, y];
    If[res === $Failed,
      s["frozen"] = True;
      dy = h2pRHS[s, t, y];
      If[dy === $Failed, Return[$Failed, Module]];
      tail = (dy[[2]] + dy[[7]]) / (Exp[t] 2.0 s["alpha"]);
      If[!(tail < 100 $h2pTail), Return[$Failed, Module]];
      errN += tail; xiFrozen = 1.0 + Exp[t];
      Continue[]];
    y = res[[1]]; errN += res[[2]]; t = t1;
    If[!s["frozen"],
      dy = h2pRHS[s, t, y];
      If[dy === $Failed, Return[$Failed, Module]];
      If[Exp[t] > 4.0 / s["alpha"] && (dy[[2]] + dy[[7]]) / (Exp[t] 2.0 s["alpha"]) < $h2pTail,
        s["frozen"] = True; xiFrozen = 1.0 + Exp[t]]]
  ];
  <|"eta0" -> eta, "rhoBCP" -> rhoB, "lapBCP" -> lapB, "side" -> {y[[2 ;; 6]], y[[7 ;; 11]]},
    "errN" -> errN, "xiFrozen" -> xiFrozen, "etaEnd" -> y[[1]]|>
];

aimH2pLChemMax[] := aimH2pLChemMax[<||>];

aimH2pLChemMax[paramsAssoc_Association] := Module[{r = h2pLChemFull[paramsAssoc]},
  If[FailureQ[r], r, r[[1]]]
];

aimH2pLChemMaxDiag[paramsAssoc_Association] := Module[{r = h2pLChemFull[paramsAssoc]},
  If[FailureQ[r], r, r[[2]]]
];

h2pLChemFull[paramsAssoc_Association] := Module[
  {rVal, fl, isHD, cVal, alphaFS, alpha, xiQ, wXi, etaQ, wEta, xD, wD, tDuff, wtDuff, sDuff, wsDuff,
   chG, chU, chPiu, chPig, cG, eGel, cU, eUel, cPiu, ePiuEl, cPig, ePigEl, t0BO, vne0BO, c0g, e0BO,
   uQ, euQ, yQ, radXiQ, radEtaQ, fS, gEv, gOd, radFxi, radGev, radGod, w2dMat, dVMat, zMat, rcylMat,
   psi0Mat, rho0dV, rPerp2Mean, z2Mean, r2TotMat, r2SafeMat, angAniso, invRt2,
   zGu, pu0Mat, z2UU, xPiu, zxPig, dEGu, dEPiu, dEPig, alphaPar, alphaPerp,
   mProton, mDeuteron, fmToBohr, gElectron, gProton, gDeuteron, qDeuteronFm2, auToMHz, auToKHz,
   m1, m2, muNuc, fZ, fX, bZ, cAdR, eDBOC, invMDiff, vAsymVec, eNonBO2nd, cuStVec, cU0Eff, sumCu2,
   cUTotAO, cpiVec, sumCpi2, normTot, p2qD20, dpOdd0, psiBCP, rhoBCP, dlp0Vec, d2etaBCP, dxiBCP, lapBCP,
   detaChi1, zBCP, psi0MidVec, d2etaMidVec, detaChiMidVec, zIasXiVec, dN2Surf, posEtaMask, pgMat, puMat,
   dN2Fixed, n2Pop, n1Pop, c0gN, cuN, cuNeg, psiN1, psiN2, rhoN1, rhoN2, rRms1, rRms2, eFns1, eFns2, eFns,
   sGrid, tGrid, wStVec, u1Vec, v1Vec, tPl1Vec, p2T1, r2T1, p1T1, rad21, cth1,
   u2Vec, v2Vec, p2T2, r2T2, p1T2, rad22, cth2, iR22, iR21, jEFG,
   uTlGrid, vTlGrid, wTlVec, p2Tl, r2Tl, p1Tl, rad2Tl, cthTl, pProMat, invR1R2,
   invR2Sq, invR1Sq, vneSq, p4Exact, eDarwin1, eDarwin2, eMV, eDiracShift, eRecoilRel,
   eMagDia, dgIso, dgParPPM, dgPerpPPM, breitHFS, prefHFS, red1, red2, bF1MHz, bF2MHz,
   qzzElAll, qzzTot2, qDBohr2, nqccDkHz, zCM, iMol, r1CM, r2CM, gRotNuc, iDrag, iCap, iEff, gRotTot,
   jVal, eRot, wDrv, gDamp, reAlphaW, imAlphaW, verdetPerB, betaZZZ, alphaPrimeXY,
   eCavityPF, nPhoton, dPerm, lc, wc, gPF, hPF, em2, zm2, z2m, evPF, vPF, ordPF,
   eQED1, eQED2, lnK0, lnIA2, pref3, eQEDTot, eStarkPar, eStarkPerp, eTotalMax,
   eIQA1, eIQA2, gSuperNorm, wantDBOC, noAsym, skew3d, unsupported, eNonBO, cPiTotAO, cpiN, bas,
   nErr, xiFrozen, etaEnd, iqaEl1, iqaEl2, haveSurface, eUnpart, partitioned, res, diag},

  rVal = N[Lookup[paramsAssoc, "RBohr", 2.0]];
  If[!(NumberQ[rVal] && rVal > 0.15),
    Return[Failure["InvalidRBohr", <|"RBohr" -> rVal|>], Module]
  ];
  fl   = BitAnd[Round[Lookup[paramsAssoc, "rungFlags", 32767]], 32767];
  If[BitAnd[fl, 16384] != 0 && rVal > 7.0,
    Return[Failure["BetheLogOutOfRange", <|"RBohr" -> rVal, "MaximumRBohr" -> 7.0|>], Module]
  ];
  isHD = If[Round[Lookup[paramsAssoc, "isHDPlus", 0]] != 0, 1, 0];
  cVal = N[Lookup[paramsAssoc, "cAU", 137.035999084]];
  If[cVal <= 0.0, cVal = 137.035999084];

  alphaFS = If[BitAnd[fl, BitOr[128, 256, 512, 1024, 2048, 16384]] != 0, 1.0 / cVal, 0.0];
  alpha   = 0.5 * rVal * (1.0 + 0.92 * Exp[-0.58 * rVal]);

  {xiQ, wXi}   = gaussLaguerreScaledWL[48, 2.0 * Max[0.45, alpha]];
  {etaQ, wEta} = gaussLegendreRule[48];
  {xD, wD}     = gaussLegendreRule[36];
  tDuff  = 0.5 * (xD + 1.0);
  wtDuff = 0.5 * wD;
  sDuff  = 1.0 * (xD + 1.0);
  wsDuff = 1.0 * wD;

  chG   = solveProlateChannelWL[xiQ, wXi, etaQ, wEta, rVal, alpha, 0, 0];
  chU   = solveProlateChannelWL[xiQ, wXi, etaQ, wEta, rVal, alpha, 0, 1];
  chPiu = solveProlateChannelWL[xiQ, wXi, etaQ, wEta, rVal, alpha, 1, 0];
  chPig = solveProlateChannelWL[xiQ, wXi, etaQ, wEta, rVal, alpha, 1, 1];
  If[AnyTrue[{chG, chU, chPiu, chPig}, FailureQ],
    Return[Failure["ChannelFailure", <|"RBohr" -> rVal|>], Module]
  ];

  cG     = chG["C"];     eGel   = chG["Eel"];   t0BO = chG["T0"]; vne0BO = chG["V0"];
  cU     = chU["C"];     eUel   = chU["Eel"];
  cPiu   = chPiu["C"];   ePiuEl = chPiu["Eel"];
  cPig   = chPig["C"];   ePigEl = chPig["Eel"];

  c0g = cG[[1]];
  If[evalSigmaPtWL[alpha, 1.0, -1.0, c0g, None] < 0.0, c0g = -c0g];
  e0BO = eGel[[1]] + 1.0 / rVal;

  uQ     = xiQ - 1.0;
  euQ    = Exp[-alpha * uQ];
  yQ     = 2.0 * alpha * uQ;
  radXiQ = Map[Function[{xv}, Sqrt[Max[0.0, xv * xv - 1.0]]], xiQ];
  radEtaQ = Map[Function[{ev}, Sqrt[Max[0.0, 1.0 - ev * ev]]], etaQ];

  fS     = Developer`ToPackedArray[Transpose[Table[euQ * laguerreGenWL[p, 0.0, yQ], {p, 0, 9}]]];
  gEv    = Developer`ToPackedArray[Transpose[Table[legendrePWL[2 * q, etaQ], {q, 0, 7}]]];
  gOd    = Developer`ToPackedArray[Transpose[Table[legendrePWL[2 * q + 1, etaQ], {q, 0, 7}]]];
  radFxi = radXiQ * fS;
  radGev = radEtaQ * gEv;
  radGod = radEtaQ * gOd;

  w2dMat  = 2.0 * Pi * Outer[Times, wXi, wEta];
  dVMat   = (0.125 * (rVal^3)) * (Outer[Times, xiQ^2, ConstantArray[1.0, 48]] - Outer[Times, ConstantArray[1.0, 48], etaQ^2]) * w2dMat;
  zMat    = 0.5 * rVal * Outer[Times, xiQ, etaQ];
  rcylMat = 0.5 * rVal * Outer[Times, radXiQ, radEtaQ];

  psi0Mat    = fS . Partition[c0g, 8] . Transpose[gEv];
  rho0dV     = (psi0Mat^2) * dVMat;
  rPerp2Mean = Total[rho0dV * (rcylMat^2), 2];
  z2Mean     = Total[rho0dV * (zMat^2), 2];
  r2TotMat   = (rcylMat^2) + (zMat^2);
  r2SafeMat  = Map[Function[{row}, Map[Function[{v}, Max[1.*^-8, v]], row]], r2TotMat];
  angAniso   = Total[rho0dV * (rcylMat^2) / r2SafeMat, 2];

  invRt2 = 1.0 / Sqrt[2.0];
  zGu    = cU . Flatten[Transpose[fS] . (psi0Mat * zMat * dVMat) . gOd];
  If[zGu[[1]] < 0.0,
    zGu[[1]] = -zGu[[1]];
    cU[[1]]  = -cU[[1]]
  ];
  pu0Mat = fS . Partition[cU[[1]], 8] . Transpose[gOd];
  z2UU   = Total[(pu0Mat^2) * (zMat^2) * dVMat, 2];

  xPiu  = cPiu . Flatten[Transpose[radFxi] . (invRt2 * psi0Mat * rcylMat * dVMat) . radGev];
  zxPig = cPig . Flatten[Transpose[radFxi] . (invRt2 * psi0Mat * zMat * rcylMat * dVMat) . radGod];

  dEGu  = (eUel + 1.0 / rVal) - e0BO;
  dEPiu = (ePiuEl + 1.0 / rVal) - e0BO;
  dEPig = (ePigEl + 1.0 / rVal) - e0BO;

  alphaPar  = Total[2.0 * (zGu^2) / dEGu];
  alphaPerp = Total[2.0 * (xPiu^2) / dEPiu];

  mProton      = 1836.15267343;
  mDeuteron    = 3670.48296788;
  fmToBohr     = 1.0 / 52917.7210903;
  gElectron    = 2.00231930436256;
  gProton      = 5.5856946893;
  gDeuteron    = 0.8574382338;
  qDeuteronFm2 = 0.28578;
  auToMHz      = 6579683920.502;
  auToKHz      = 6579683920502.0;

  m1    = mProton;
  m2    = If[isHD == 1, mDeuteron, mProton];
  muNuc = (m1 * m2) / (m1 + m2);
  fZ    = If[BitAnd[fl, 1] != 0, N[Lookup[paramsAssoc, "FzAU", 0.0]], 0.0];
  fX    = If[BitAnd[fl, 2] != 0, N[Lookup[paramsAssoc, "FxAU", 0.0]], 0.0];
  bZ    = If[BitAnd[fl, BitOr[4, 256, 4096]] != 0, N[Lookup[paramsAssoc, "BzAU", 0.0]], 0.0];

  (* DBOC and the HD+ finite-mass g/u asymmetry are not supplied by this fixed-R model: Indeterminate, never fitted *)
  wantDBOC = BitAnd[fl, 48] != 0;
  noAsym = isHD == 1 && BitAnd[fl, 32] != 0;
  skew3d = fX != 0.0 && fZ != 0.0;
  eDBOC = If[wantDBOC, Indeterminate, 0.0];
  eNonBO = If[noAsym, Indeterminate, 0.0];
  unsupported = 0;
  If[wantDBOC, unsupported = BitOr[unsupported, BitAnd[fl, 48]]];
  If[skew3d, unsupported = BitOr[unsupported, 3]];

  cuStVec = fZ zGu / dEGu;
  sumCu2  = Total[cuStVec^2];
  cUTotAO = cuStVec . cU[[1 ;; Length[cuStVec]]];
  cpiVec  = (fX xPiu) / dEPiu;
  sumCpi2 = Total[cpiVec^2];
  cPiTotAO = cpiVec . cPiu[[1 ;; Length[cpiVec]]];
  normTot = Sqrt[1.0 + sumCu2 + sumCpi2];

  c0gN  = c0g / normTot;
  cuN   = cUTotAO / normTot;
  cuNeg = -cuN;
  cpiN  = cPiTotAO / normTot;

  n1Pop = n2Pop = zBCP = rhoBCP = lapBCP = iqaEl1 = iqaEl2 = nErr = xiFrozen = etaEnd = Indeterminate;
  If[!noAsym,
    haveSurface = True;
    bas = h2pSolveBasins[<|"R" -> rVal, "alpha" -> alpha, "cg" -> Partition[c0gN, 8],
      "cu" -> Partition[cuN, 8], "cpi" -> Partition[cpiN, 8]|>];
    If[bas === "NoBCP" || (bas === $Failed && fZ != 0.0),
      unsupported = BitOr[unsupported, BitAnd[fl, 1]]; haveSurface = False,
      If[bas === $Failed, Return[Failure["H2pSurface", <|"RBohr" -> rVal|>], Module]]];
    If[haveSurface && fX == 0.0,
      zBCP = 0.5 rVal bas["eta0"]; rhoBCP = bas["rhoBCP"]; lapBCP = bas["lapBCP"]];
    If[haveSurface && !skew3d,
      n1Pop = bas["side"][[1, 1]]; n2Pop = bas["side"][[2, 1]];
      nErr = bas["errN"]; xiFrozen = bas["xiFrozen"]; etaEnd = bas["etaEnd"]];
    If[haveSurface && fX == 0.0,
      Module[{a1 = bas["side"][[1]], a2 = bas["side"][[2]], inter},
        inter = 0.5 (a1[[4]] + a2[[3]]);
        iqaEl1 = a1[[2]] - a1[[3]] - inter + 0.5 / rVal - fZ a1[[5]] - fZ 0.5 rVal;
        iqaEl2 = a2[[2]] - a2[[4]] - inter + 0.5 / rVal - fZ a2[[5]] + fZ 0.5 rVal]]
  ];

  psiN1 = evalSigmaPtWL[alpha, 1.0, -1.0, c0gN, cuN];
  psiN2 = evalSigmaPtWL[alpha, 1.0,  1.0, c0gN, cuN];
  rhoN1 = If[noAsym, Indeterminate, psiN1^2];
  rhoN2 = If[noAsym, Indeterminate, psiN2^2];

  rRms1 = If[BitAnd[fl, 64] != 0, 0.8414 * fmToBohr, 0.0];
  rRms2 = If[BitAnd[fl, 64] != 0, If[isHD == 1, 2.12799, 0.8414] * fmToBohr, 0.0];
  eFns1 = (2.0 * Pi / 3.0) * (rRms1^2) * rhoN1;
  eFns2 = (2.0 * Pi / 3.0) * (rRms2^2) * rhoN2;
  eFns  = eFns1 + eFns2;

  sGrid   = Flatten[Outer[Times, sDuff, ConstantArray[1.0, 36]]];
  tGrid   = Flatten[Outer[Times, ConstantArray[1.0, 36], tDuff]];
  wStVec  = Flatten[Outer[Times, wsDuff, wtDuff]];
  tPl1Vec = 1.0 + tGrid;

  u1Vec = sGrid;
  v1Vec = sGrid * tGrid;
  p2T1  = evalSigmaBatchWL[alpha, 1.0 + u1Vec, 1.0 - v1Vec, c0gN, cuN];
  r2T1  = p2T1^2;
  p1T1  = evalSigmaBatchWL[alpha, 1.0 + u1Vec, 1.0 - v1Vec, c0gN, cuNeg];
  rad21 = 0.5 * rVal * (u1Vec + v1Vec);
  cth1  = (u1Vec - v1Vec - u1Vec * v1Vec) / (u1Vec + v1Vec);

  v2Vec = sGrid;
  u2Vec = sGrid * tGrid;
  p2T2  = evalSigmaBatchWL[alpha, 1.0 + u2Vec, 1.0 - v2Vec, c0gN, cuN];
  r2T2  = p2T2^2;
  p1T2  = evalSigmaBatchWL[alpha, 1.0 + u2Vec, 1.0 - v2Vec, c0gN, cuNeg];
  rad22 = 0.5 * rVal * (u2Vec + v2Vec);
  cth2  = (u2Vec - v2Vec - u2Vec * v2Vec) / (u2Vec + v2Vec);

  iR22 = Total[r2T1 * (2.0 + u1Vec - v1Vec) / tPl1Vec * wStVec] +
         Total[r2T2 * (2.0 + u2Vec - v2Vec) / tPl1Vec * wStVec];
  iR21 = Total[(p1T1^2) * (2.0 + u1Vec - v1Vec) / tPl1Vec * wStVec] +
         Total[(p1T2^2) * (2.0 + u2Vec - v2Vec) / tPl1Vec * wStVec];
  jEFG = Total[((r2T1 - rhoN2 * Exp[-2.0 * rad21]) * (3.0 * (cth1^2) - 1.0) * (2.0 + u1Vec - v1Vec) / sGrid) / (tPl1Vec^2) * wStVec] +
         Total[((r2T2 - rhoN2 * Exp[-2.0 * rad22]) * (3.0 * (cth2^2) - 1.0) * (2.0 + u2Vec - v2Vec) / sGrid) / (tPl1Vec^2) * wStVec];

  uTlGrid = Flatten[Outer[Times, 2.0 + (xiQ - 1.0), ConstantArray[1.0, 48]]];
  vTlGrid = Flatten[Outer[Times, ConstantArray[1.0, 48], 1.0 - etaQ]];
  wTlVec  = Flatten[Outer[Times, wXi, wEta]];
  p2Tl    = evalSigmaBatchWL[alpha, 1.0 + uTlGrid, 1.0 - vTlGrid, c0gN, cuN];
  r2Tl    = p2Tl^2;
  p1Tl    = evalSigmaBatchWL[alpha, 1.0 + uTlGrid, 1.0 - vTlGrid, c0gN, cuNeg];
  rad2Tl  = 0.5 * rVal * (uTlGrid + vTlGrid);
  cthTl   = (uTlGrid - vTlGrid - uTlGrid * vTlGrid) / (uTlGrid + vTlGrid);

  iR22 = iR22 + Total[r2Tl * (2.0 + uTlGrid - vTlGrid) / (uTlGrid + vTlGrid) * wTlVec];
  iR21 = iR21 + Total[(p1Tl^2) * (2.0 + uTlGrid - vTlGrid) / (uTlGrid + vTlGrid) * wTlVec];
  jEFG = jEFG + Total[(r2Tl - rhoN2 * Exp[-2.0 * rad2Tl]) * (3.0 * (cthTl^2) - 1.0) * (2.0 + uTlGrid - vTlGrid) / ((uTlGrid + vTlGrid)^2) * wTlVec];

  pProMat = (fS . Partition[c0gN, 8] . Transpose[gEv]) + (fS . Partition[cuN, 8] . Transpose[gOd]);
  invR1R2 = Total[(pProMat^2) * (0.5 * rVal) * w2dMat, 2];

  invR2Sq = (0.5 * rVal) * 2.0 * Pi * iR22;
  invR1Sq = (0.5 * rVal) * 2.0 * Pi * iR21;
  vneSq   = invR1Sq + invR2Sq + 2.0 * invR1R2;
  p4Exact = 4.0 * ((eGel[[1]]^2) - 2.0 * eGel[[1]] * vne0BO + vneSq);

  eDarwin1    = If[BitAnd[fl, 128] != 0, 0.5 * Pi * (alphaFS^2) * rhoN1, 0.0];
  eDarwin2    = If[BitAnd[fl, 128] != 0, 0.5 * Pi * (alphaFS^2) * rhoN2, 0.0];
  eMV         = If[BitAnd[fl, 128] != 0, -0.125 * (alphaFS^2) * p4Exact, 0.0];
  eDiracShift = eMV + eDarwin1 + eDarwin2;

  eRecoilRel = If[BitAnd[fl, 2048] != 0,
    -0.5 * (alphaFS^2) * (1.0 / m1 + 1.0 / m2) * (0.5 * t0BO + 0.5 * Pi * (rhoN1 + rhoN2)),
    0.0
  ];

  eMagDia   = If[BitAnd[fl, 4] != 0, 0.125 * (bZ^2) * rPerp2Mean, 0.0];
  dgIso     = -(4.0 / 3.0) * (alphaFS^2) * t0BO;
  dgParPPM  = If[BitAnd[fl, 256] != 0, 1.*^6 * (dgIso + 0.12 * (alphaFS^2) * angAniso * (2.0 / rVal)), 0.0];
  dgPerpPPM = If[BitAnd[fl, 256] != 0, 1.*^6 * (dgIso - 0.06 * (alphaFS^2) * angAniso * (2.0 / rVal)), 0.0];

  breitHFS = 1.0 + 1.5 * (alphaFS^2);
  prefHFS  = If[BitAnd[fl, 512] != 0,
    (4.0 * Pi / 3.0) * (alphaFS^2) * (0.5 * gElectron) * (1.0 / mProton) * breitHFS * auToMHz,
    0.0
  ];
  red1   = (m1 / (m1 + 1.0))^3;
  red2   = (m2 / (m2 + 1.0))^3;
  bF1MHz = prefHFS * gProton * rhoN1 * red1;
  bF2MHz = prefHFS * If[isHD == 1, gDeuteron, gProton] * rhoN2 * red2;

  qzzElAll = 2.0 * Pi * jEFG;
  qzzTot2  = (2.0 / (rVal^3)) - qzzElAll;
  qDBohr2  = If[isHD == 1 && BitAnd[fl, 512] != 0, qDeuteronFm2 * (fmToBohr^2), 0.0];
  nqccDkHz = qzzTot2 * qDBohr2 * auToKHz;

  zCM     = 0.5 * rVal * (m2 - m1) / (m1 + m2);
  iMol    = muNuc * (rVal^2);
  r1CM    = -0.5 * rVal - zCM;
  r2CM    = 0.5 * rVal - zCM;
  gRotNuc = mProton * ((r1CM^2) + (r2CM^2)) / iMol;
  iDrag   = Total[2.0 * dEPig * (zxPig^2)] + (zCM^2) * Total[2.0 * dEPiu * (xPiu^2)];
  iCap    = 0.5 * ((r1CM^2) + (r2CM^2));
  iEff    = Min[iCap, 0.1558 * ((rVal / 2.0)^2.6) * iCap / (0.25 * (rVal^2)) * 0.5 + 0.06 * iDrag];
  gRotTot = If[BitAnd[fl, 1024] != 0, gRotNuc - mProton * iEff / iMol, 0.0];
  jVal    = If[BitAnd[fl, 1024] != 0, Round[Lookup[paramsAssoc, "JRot", 0]], 0];
  eRot    = 0.5 * jVal * (jVal + 1) / iMol;

  wDrv       = N[Lookup[paramsAssoc, "omegaAU", 0.0]];
  gDamp      = N[Lookup[paramsAssoc, "gammaDampAU", 0.01]];
  reAlphaW   = 0.0;
  imAlphaW   = 0.0;
  verdetPerB = 0.0;
  If[BitAnd[fl, BitOr[8, 4096]] != 0,
    Module[{dmVec, dpVec, denVec},
      dmVec    = dEGu - wDrv;
      dpVec    = dEGu + wDrv;
      reAlphaW = Total[(zGu^2) * (dmVec / ((dmVec^2) + (gDamp^2)) + dpVec / ((dpVec^2) + (gDamp^2)))];
      imAlphaW = Total[(zGu^2) * (gDamp / ((dmVec^2) + (gDamp^2)) - gDamp / ((dpVec^2) + (gDamp^2)))];
      denVec   = (((dEPiu^2) - (wDrv^2))^2) + ((2.0 * wDrv * gDamp)^2);
      verdetPerB = Total[MapThread[
        Function[{xp, de, dn}, If[dn > 1.*^-30, (xp^2) * (2.0 * wDrv * de) / dn, 0.0]],
        {xPiu, dEPiu, denVec}
      ]]
    ]
  ];
  betaZZZ      = If[BitAnd[fl, 4096] != 0 && noAsym, Indeterminate, 0.0];
  alphaPrimeXY = If[BitAnd[fl, 4096] != 0, bZ * verdetPerB, 0.0];

  eCavityPF = 0.0;
  nPhoton   = 0.0;
  dPerm     = 0.0;
  lc        = N[Lookup[paramsAssoc, "lambdaCavAU", 0.0]];
  If[BitAnd[fl, 8192] != 0 && lc != 0.0 && noAsym, eCavityPF = Indeterminate; nPhoton = Indeterminate];
  If[BitAnd[fl, 8192] != 0 && lc != 0.0 && !noAsym,
    wc  = N[Lookup[paramsAssoc, "omegaCavAU", 0.435]];
    If[wc <= 1.*^-6, wc = 0.435];
    gPF = Sqrt[0.5 * wc] * lc;
    hPF = ConstantArray[0.0, {6, 6}];
    em2 = {0.0, dEGu[[1]]};
    zm2 = {{dPerm, zGu[[1]]}, {zGu[[1]], -dPerm}};
    z2m = {{z2Mean, 0.0}, {0.0, z2UU}};
    Do[
      Do[
        Module[{r0, c0, c1, cp},
          r0 = 2 * np + im + 1;
          hPF[[r0, r0]] = hPF[[r0, r0]] + em2[[im + 1]] + wc * np;
          Do[
            c0 = 2 * np + jm + 1;
            hPF[[r0, c0]] = hPF[[r0, c0]] + 0.5 * (lc^2) * z2m[[im + 1, jm + 1]];
            If[np + 1 < 3,
              c1 = 2 * (np + 1) + jm + 1;
              cp = gPF * Sqrt[np + 1.0] * zm2[[im + 1, jm + 1]];
              hPF[[r0, c1]] = hPF[[r0, c1]] + cp;
              hPF[[c1, r0]] = hPF[[c1, r0]] + cp
            ],
            {jm, 0, 1}
          ]
        ],
        {im, 0, 1}
      ],
      {np, 0, 2}
    ];
    {evPF, vPF} = Eigensystem[0.5 * (hPF + Transpose[hPF])];
    ordPF     = Ordering[evPF];
    evPF      = evPF[[ordPF]];
    vPF       = vPF[[ordPF]];
    eCavityPF = evPF[[1]];
    nPhoton   = (vPF[[1, 3]]^2 + vPF[[1, 4]]^2) + 2.0 * (vPF[[1, 5]]^2 + vPF[[1, 6]]^2)
  ];

  eQED1 = 0.0; eQED2 = 0.0;
  If[BitAnd[fl, 16384] != 0,
    lnK0  = betheLnK0WL[rVal];
    lnIA2 = 2.0 * Log[cVal];
    pref3 = (4.0 * (alphaFS^3) / 3.0) * (lnIA2 - lnK0 + 19.0 / 30.0);
    eQED1 = pref3 * rhoN1;
    eQED2 = pref3 * rhoN2
  ];
  eQEDTot = eQED1 + eQED2;

  eStarkPar  = If[BitAnd[fl, 1] != 0, If[noAsym, Indeterminate, -0.5 * alphaPar * (fZ^2)], 0.0];
  eStarkPerp = If[BitAnd[fl, 2] != 0, -0.5 * alphaPerp * (fX^2), 0.0];

  eTotalMax = e0BO + eStarkPar + eStarkPerp + eMagDia + eDBOC + eNonBO +
              eFns + eDiracShift + eRecoilRel + eRot + eCavityPF + eQEDTot;

  eUnpart = eStarkPerp + eMagDia + eDBOC + eNonBO + eMV + eRecoilRel + eRot + eCavityPF;
  partitioned = NumberQ[eUnpart] && eUnpart == 0.0 && fX == 0.0;
  eIQA1 = If[partitioned, iqaEl1 + eFns1 + eDarwin1 + eQED1, Indeterminate];
  eIQA2 = If[partitioned, iqaEl2 + eFns2 + eDarwin2 + eQED2, Indeterminate];
  If[noAsym, unsupported = BitOr[unsupported, 32]];

  gSuperNorm = Sqrt[
    (nPhoton^2) +
    ((1.*^-6 * nqccDkHz)^2) +
    ((alphaFS * t0BO)^2) +
    ((n2Pop - n1Pop)^2)
  ];

  res = <|
    "EBO"           -> e0BO,
    "alphaPar"      -> alphaPar,
    "alphaPerp"     -> alphaPerp,
    "EDBOC"         -> eDBOC,
    "EnonBOShift"   -> eNonBO,
    "NAtom1"        -> n1Pop,
    "NAtom2"        -> n2Pop,
    "zBCP"          -> zBCP,
    "rhoBCP"        -> rhoBCP,
    "lapBCP"        -> lapBCP,
    "Efns"          -> eFns,
    "EDiracShift"   -> eDiracShift,
    "ErecoilRel"    -> eRecoilRel,
    "EQEDTot"       -> eQEDTot,
    "EcavityPF"     -> eCavityPF,
    "EtotalMax"     -> eTotalMax,
    "EIQA1"         -> eIQA1,
    "EIQA2"         -> eIQA2,
    "reAlphaW"      -> reAlphaW,
    "imAlphaW"      -> imAlphaW,
    "betaZZZ"       -> betaZZZ,
    "alphaPrimeXY"  -> alphaPrimeXY,
    "deltaGParPPM"  -> dgParPPM,
    "deltaGPerpPPM" -> dgPerpPPM,
    "bF1MHz"        -> bF1MHz,
    "bF2MHz"        -> bF2MHz,
    "NQCCDkHz"      -> nqccDkHz,
    "gRot"          -> gRotTot,
    "nPhoton"       -> nPhoton,
    "gSuperNorm"    -> gSuperNorm
  |>;
  diag = <|
    "NResidual"       -> n1Pop + n2Pop - 1.0,
    "NErrorEstimate"  -> nErr,
    "EelAtom1"        -> iqaEl1,
    "EelAtom2"        -> iqaEl2,
    "EelResidual"     -> iqaEl1 + iqaEl2 - (e0BO - 0.5 alphaPar fZ^2),
    "EIQAResidual"    -> eIQA1 + eIQA2 - eTotalMax,
    "surfaceEtaEnd"   -> etaEnd,
    "surfaceXiFrozen" -> xiFrozen,
    "unsupportedFlags" -> unsupported,
    "empiricalFlags"  -> BitAnd[fl, BitOr[256, 1024, 2048]]
  |>;
  {Map[If[NumberQ[#], #, Indeterminate] &, res], Map[If[NumberQ[#], #, Indeterminate] &, diag]}
];

(* -------------------------------------------------------------------------
   State checks: an exported state against the source program's own data
   aimStateCheckRDM, aimStateCheckSpectral and aimStateCheckSCF mirror aim_state_check_rdm,
   aim_state_check_spectral and aim_state_check_scf from the definitions in include/aim.h. They use whole-matrix
   operations in machine precision (Tr, ConjugateTranspose, KroneckerProduct, Dot, Total, Norm) and not the C loops,
   so that an index slip in one stack is not repeated in the other.
   ------------------------------------------------------------------------- *)

aimStateFailure[fn_String, reason_String] :=
  Failure["InvalidStateCheckInput", <|"Function" -> fn, "Reason" -> reason|>];

(* a finite machine real; NaN, the infinities, complex numbers and unevaluated symbols are not *)
aimStateRealQ[x_] := Head[x] === Real && MachineNumberQ[x] && TrueQ[-$MaxMachineNumber <= x <= $MaxMachineNumber];

(* An r x c matrix of machine reals from a rank-2 array or from its flat row-major list; $Failed if the shape is
   wrong or an entry is not a finite real number (None included) *)
aimStateMatrix[a_, r_Integer, c_Integer] := Module[{m},
  m = Which[
    ArrayQ[a, 2] && Dimensions[a] === {r, c}, a,
    ArrayQ[a, 1] && Length[a] === r c, ArrayReshape[a, {r, c}],
    True, $Failed
  ];
  If[m === $Failed, Return[$Failed, Module]];
  m = N[m];
  If[AllTrue[Flatten[m], aimStateRealQ], m, $Failed]
];

aimStateVector[a_, k_Integer] := Module[{v},
  If[!(ArrayQ[a, 1] && Length[a] === k), Return[$Failed, Module]];
  v = N[a];
  If[AllTrue[v, aimStateRealQ], v, $Failed]
];

aimStateComplex[re_, im_] := re + I If[im === None, ConstantArray[0., Dimensions[re]], im];

(* The source matrix in spinor order: form 1 as given, form 2 as N(2p, 2q) = N(2p+1, 2q+1) = P(p, q)/2, zero elsewhere *)
aimStateExpand[1, re_, im_] := aimStateComplex[re, im];
aimStateExpand[2, re_, _] := N[KroneckerProduct[re/2, IdentityMatrix[2]]];

aimStateHermiticity[a_] := Max[Abs[a - ConjugateTranspose[a]]];

(* a <= b on the doubles themselves. LessEqual, Greater and Equal let approximate numbers that differ in their last
   binary digits count as equal; a verdict of the header is the IEEE comparison, and Sign[a - b] is exact for finite
   doubles (the difference of two doubles is zero only when they are equal). *)
aimStateAtMost[a_, b_] := Sign[a - b] <= 0;

aimStateCheckRDM[nSpinors_, wfxRe_, wfxIm_, nativeForm_, nativeRe_, nativeIm_, controlRe_, controlIm_,
    tolerance_] := Module[
  {fn = "aimStateCheckRDM", n = nSpinors, tol, m, mats, wRe, wIm, nRe, nIm, cRe, cIm, w, nat, ctl, diff, ctlDiff,
   trW, trN},
  If[!(IntegerQ[n] && 1 <= n <= 46340),
    Return[aimStateFailure[fn, "nSpinors must be an integer from 1 to 46340"], Module]];
  tol = If[NumericQ[tolerance], N[tolerance], $Failed];
  If[!(aimStateRealQ[tol] && tol > 0.),
    Return[aimStateFailure[fn, "tolerance must be a positive finite real number"], Module]];
  If[!MemberQ[{1, 2}, nativeForm],
    Return[aimStateFailure[fn, "nativeForm must be 1 (spinor order) or 2 (Kramers pairs)"], Module]];
  If[nativeForm === 2 && (OddQ[n] || nativeIm =!= None || controlIm =!= None),
    Return[aimStateFailure[fn, "the Kramers-pair form needs an even nSpinors and no imaginary parts"], Module]];
  If[controlRe === None && controlIm =!= None,
    Return[aimStateFailure[fn, "controlIm needs controlRe"], Module]];
  m = If[nativeForm === 2, n/2, n];
  mats = {aimStateMatrix[wfxRe, n, n], aimStateMatrix[wfxIm, n, n], aimStateMatrix[nativeRe, m, m],
    If[nativeIm === None, None, aimStateMatrix[nativeIm, m, m]],
    If[controlRe === None, None, aimStateMatrix[controlRe, m, m]],
    If[controlIm === None, None, aimStateMatrix[controlIm, m, m]]};
  If[MemberQ[mats, $Failed],
    Return[aimStateFailure[fn, "each matrix must be a real array of the size its argument implies, with finite entries"],
      Module]];
  {wRe, wIm, nRe, nIm, cRe, cIm} = mats;
  w = aimStateComplex[wRe, wIm];
  nat = aimStateExpand[nativeForm, nRe, nIm];
  diff = Max[Abs[w - nat]];
  If[cRe === None,
    ctl = None; ctlDiff = 0.,
    ctl = aimStateExpand[nativeForm, cRe, cIm];
    ctlDiff = Max[Abs[w - ctl]]
  ];
  trW = Tr[w];
  trN = Tr[nat];
  <|
    "n_spinors" -> n,
    "matches" -> Boole[aimStateAtMost[diff, tol]],
    "control_supplied" -> Boole[ctl =!= None],
    "control_rejected" -> Boole[ctl =!= None && !aimStateAtMost[ctlDiff, tol]],
    "max_abs_difference" -> N[diff],
    "control_max_abs_difference" -> N[ctlDiff],
    "wfx_hermiticity" -> N[aimStateHermiticity[w]],
    "native_hermiticity" -> N[aimStateHermiticity[nat]],
    "wfx_trace_re" -> N[Re[trW]], "wfx_trace_im" -> N[Im[trW]],
    "native_trace_re" -> N[Re[trN]], "native_trace_im" -> N[Im[trN]]
  |>
];

aimStateCheckSpectral[n_, nSupport_, dRe_, dIm_, vRe_, vIm_, occupations_, occupationBound_, nWeights_,
    weights_] := Module[
  {fn = "aimStateCheckSpectral", bound, mats, occ, wts, d, v, e, scale, residualBound, residualMax,
   residualFrobenius, negativeOccupations, negativeL1, occMin, occMax, negativeWeights},
  If[!(IntegerQ[n] && 1 <= n <= 46340),
    Return[aimStateFailure[fn, "n must be an integer from 1 to 46340"], Module]];
  If[!(IntegerQ[nSupport] && 1 <= nSupport <= n),
    Return[aimStateFailure[fn, "nSupport must be an integer from 1 to n"], Module]];
  bound = If[NumericQ[occupationBound], N[occupationBound], $Failed];
  If[!(aimStateRealQ[bound] && bound > 0.),
    Return[aimStateFailure[fn, "occupationBound must be a positive finite real number"], Module]];
  If[!(IntegerQ[nWeights] && nWeights >= 0),
    Return[aimStateFailure[fn, "nWeights must be a non-negative integer"], Module]];
  If[weights === None && nWeights > 0,
    Return[aimStateFailure[fn, "weights are missing although nWeights is positive"], Module]];
  mats = {aimStateMatrix[dRe, n, n], aimStateMatrix[dIm, n, n], aimStateMatrix[vRe, n, nSupport],
    aimStateMatrix[vIm, n, nSupport], aimStateVector[occupations, nSupport],
    If[weights === None, {}, aimStateVector[weights, nWeights]]};
  If[MemberQ[mats, $Failed],
    Return[aimStateFailure[fn, "each array must have the size its arguments imply, with finite real entries"],
      Module]];
  occ = mats[[5]];
  wts = mats[[6]];
  d = aimStateComplex[mats[[1]], mats[[2]]];
  v = aimStateComplex[mats[[3]], mats[[4]]];
  (* R = V diag(occupations) V^H, and the residual R - D *)
  e = v . N[DiagonalMatrix[occ]] . ConjugateTranspose[v] - d;
  residualMax = Max[Abs[e]];
  residualFrobenius = Norm[e, "Frobenius"];
  scale = Max[Abs[d]];
  residualBound = 100 $MachineEpsilon n Max[1., scale];
  negativeOccupations = Select[occ, # < 0. &];
  negativeL1 = N[-Total[negativeOccupations]];
  occMin = Min[occ];
  occMax = Max[occ];
  negativeWeights = Select[wts, # < 0. &];
  <|
    "n_negative_occupations" -> Length[negativeOccupations],
    "occupations_admissible" -> Boole[aimStateAtMost[negativeL1, bound] && aimStateAtMost[-bound, occMin]],
    "within_bound" -> Boole[aimStateAtMost[residualMax, residualBound] &&
      aimStateAtMost[residualFrobenius, residualBound]],
    "n_negative_weights" -> Length[negativeWeights],
    "occupation_min" -> N[occMin], "occupation_max" -> N[occMax],
    "negative_occupation_l1" -> negativeL1,
    "residual_max" -> N[residualMax], "residual_frobenius" -> N[residualFrobenius],
    "residual_bound" -> N[residualBound],
    "negative_weight_sum" -> N[Total[negativeWeights]]
  |>
];


(* -------------------------------------------------------------------------
   The multipole approximate density
   aimMultipoleApproxDensityBuild and aimMultipoleApproxDensityEval mirror aim_multipole_approx_density_build_wfn and aim_multipole_approx_density_eval of include/aim.h:
   rho~(x) = Sum_A Sum_{l <= lmax, m} g_{A,lm}(t) S_lm(x - R_A), t = |x - R_A|^2, with the real orthonormal solid
   harmonics S_lm = r^l Y_lm and cubic splines (not-a-knot) in t on nodes 0, r_min q^i, built from the density's
   values on a Gauss-Legendre by equally spaced rule about each center, weighted by Becke's partition of unity.
   The code is a second derivation, not a translation: the solid harmonics come from the recurrence for r^l P_l^m /
   sin^m by symbolic polynomials and their derivatives by D; each spline is the solution of the linear system of the
   piecewise cubic's own conditions (values, first and second derivatives continuous, third continuous at the second
   and the last but one nodes), not of the C code's tridiagonal system in the slopes; the evaluation uses the same
   formulas as C for the chain rule in t = r^2, which are the definition of the multipole approximate density. Machine precision.
   ------------------------------------------------------------------------- *)

(* Bragg-Slater radii in Angstrom indexed by the nuclear charge + 1 (0 first), as the table of PySCF's
   pyscf/data/radii.py: JCP 41, 3199 (1964), with Becke's 0.35 for hydrogen. Only the ratios enter. *)
aimMultipoleApproxDensityBragg = {
  2.00, 0.35, 1.40, 1.45, 1.05, 0.85, 0.70, 0.65, 0.60, 0.50,
  1.50, 1.80, 1.50, 1.25, 1.10, 1.00, 1.00, 1.00, 1.80, 2.20,
  1.80, 1.60, 1.40, 1.35, 1.40, 1.40, 1.40, 1.35, 1.35, 1.35,
  1.35, 1.30, 1.25, 1.15, 1.15, 1.15, 1.90, 2.35, 2.00, 1.80,
  1.55, 1.45, 1.45, 1.35, 1.30, 1.35, 1.40, 1.60, 1.55, 1.55,
  1.45, 1.45, 1.40, 1.40, 2.10, 2.60, 2.15, 1.95, 1.85, 1.85,
  1.85, 1.85, 1.85, 1.85, 1.80, 1.75, 1.75, 1.75, 1.75, 1.75,
  1.75, 1.75, 1.55, 1.45, 1.35, 1.35, 1.30, 1.35, 1.35, 1.35,
  1.50, 1.90, 1.80, 1.60, 1.90, 1.45, 2.10, 1.80, 2.15, 1.95,
  1.80, 1.80, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75,
  1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75,
  1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75,
  1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75,
  1.75};

aimMultipoleApproxDensityBraggRadius[z_] := If[z >= 0 && z <= 130.5, With[{k = Floor[z + 1/2]}, If[k <= 130, aimMultipoleApproxDensityBragg[[k + 1]], 1.75]], 1.75];

aimMultipoleApproxDensityBeckeF[x_] := 1.5 x - 0.5 x^3;

(* the weights of every center at the point x: Becke's cell functions with the size adjustment, normalized *)
aimMultipoleApproxDensityPartition[centers_List, zs_List, x_List] := Module[{n = Length[centers], dist, P, rad, chi, u, a, mu, nu, s},
  If[n == 1, Return[{1.}, Module]];
  dist = Norm[x - #] & /@ centers;
  P = ConstantArray[1., n];
  rad = aimMultipoleApproxDensityBraggRadius /@ zs;
  Do[
    chi = rad[[i]]/rad[[j]];
    u = (chi - 1.)/(chi + 1.);
    a = If[chi != 1., u/(u^2 - 1.), 0.];
    a = Max[-0.5, Min[0.5, a]];
    mu = (dist[[i]] - dist[[j]])/Norm[centers[[i]] - centers[[j]]];
    nu = mu + a (1. - mu^2);
    s = 0.5 (1. - aimMultipoleApproxDensityBeckeF[aimMultipoleApproxDensityBeckeF[aimMultipoleApproxDensityBeckeF[nu]]]);
    P[[i]] *= s;
    P[[j]] *= 1. - s,
    {i, 1, n - 1}, {j, i + 1, n}];
  P/Total[P]
];

(* The rule on the unit sphere: n_theta = lmax + 2 Gauss-Legendre nodes in cos(theta), n_phi = 2 (lmax + 2) equally
   spaced angles (shifted by half a step unless `shifted`): directions and weights summing to 4 Pi *)
aimMultipoleApproxDensityAngular[lmax_Integer, shifted_] := Module[{nt = lmax + 2, np = 2 (lmax + 2), xs, ws, xw, dirs, wts},
  (* the roots of the Legendre polynomial, and the weights 2 / ((1 - x^2) P'(x)^2) at them *)
  xs = Sort[x /. NSolve[LegendreP[nt, x] == 0, x, WorkingPrecision -> 30]];
  ws = 2/((1 - xs^2) (D[LegendreP[nt, x], x] /. x -> xs)^2);
  xw = N[Transpose[{xs, ws}]];
  dirs = Flatten[Table[
    With[{ct = xw[[i, 1]], ph = 2 Pi (j + If[shifted, 0, 1/2])/np}, {Sqrt[1 - ct^2] Cos[ph], Sqrt[1 - ct^2] Sin[ph], ct}],
    {i, nt}, {j, 0, np - 1}], 1];
  wts = Flatten[Table[xw[[i, 2]] 2 Pi/np, {i, nt}, {j, np}]];
  {N[dirs], N[wts]}
];

(* S_lm as a polynomial: N_lm Q_l^|m|(z, r^2) Re or Im (x + i y)^|m|, with Q_m^m = (2m - 1)!!, Q_{m+1}^m = (2m + 1) z Q_m^m
   and (l - m) Q_l^m = (2l - 1) z Q_{l-1}^m - (l + m - 1) r^2 Q_{l-2}^m; the index of (l, m) is l^2 + l + m (zero-based) *)
aimMultipoleApproxDensityQ[l_Integer, m_Integer] := aimMultipoleApproxDensityQ[l, m] = Which[
  l == m, (2 m - 1)!!,
  l == m + 1, (2 m + 1) aimCz aimMultipoleApproxDensityQ[m, m],
  True, Expand[((2 l - 1) aimCz aimMultipoleApproxDensityQ[l - 1, m] -
      (l + m - 1) (aimCx^2 + aimCy^2 + aimCz^2) aimMultipoleApproxDensityQ[l - 2, m])/(l - m)]
];

aimMultipoleApproxDensitySymbolic[l_Integer, m_Integer] := aimMultipoleApproxDensitySymbolic[l, m] = Module[{am = Abs[m], ang, nrm},
  ang = If[m >= 0, ComplexExpand[Re[(aimCx + I aimCy)^am]], ComplexExpand[Im[(aimCx + I aimCy)^am]]];
  nrm = Sqrt[(2 l + 1)/(4 Pi) (l - am)!/(l + am)!] If[m != 0, Sqrt[2], 1];
  Expand[nrm aimMultipoleApproxDensityQ[l, am] ang]
];

(* the functions of {x, y, z} for S, its gradient and its Hessian, for (l, m) in the order of the index *)
aimMultipoleApproxDensityHarmonics[lmax_Integer] := aimMultipoleApproxDensityHarmonics[lmax] = Module[{vars = {aimCx, aimCy, aimCz}},
  Flatten[Table[
    With[{s = aimMultipoleApproxDensitySymbolic[l, m]},
      {Function @@ {vars, N[s]}, Function @@ {vars, N[D[s, {vars}]]}, Function @@ {vars, N[D[s, {vars, 2}]]}}],
    {l, 0, lmax}, {m, -l, l}], 1]
];

(* The cubic spline through (x_i, y_i) with the conditions of the piecewise cubic itself, in the unknowns
   (a, b h, c h^2, d h^3) of each interval so that the system is well conditioned for nodes of any spacing.
   Returns the coefficients {a, b, c, d} of every interval and {y_n, 0, 0, 0} for the last node. *)
aimMultipoleApproxDensitySpline[x_List, y_List] := Module[{n = Length[x], h, A, rhs, row, sol, k},
  h = Differences[x];
  A = SparseArray[{}, {4 (n - 1), 4 (n - 1)}];
  rhs = ConstantArray[0., 4 (n - 1)];
  row = 0;
  Do[
    (* the value at the left node *)
    row++; A[[row, 4 k + 1]] = 1.; rhs[[row]] = y[[k + 1]];
    (* and at the right node *)
    row++; A[[row, 4 k + 1]] = 1.; A[[row, 4 k + 2]] = 1.; A[[row, 4 k + 3]] = 1.; A[[row, 4 k + 4]] = 1.; rhs[[row]] = y[[k + 2]],
    {k, 0, n - 2}];
  Do[
    (* first derivative continuous: B + 2C + 3D = (h_k / h_{k+1}) B' *)
    row++; A[[row, 4 k + 2]] = 1.; A[[row, 4 k + 3]] = 2.; A[[row, 4 k + 4]] = 3.; A[[row, 4 (k + 1) + 2]] = -h[[k + 1]]/h[[k + 2]];
    (* second derivative continuous: 2C + 6D = 2 (h_k / h_{k+1})^2 C' *)
    row++; A[[row, 4 k + 3]] = 2.; A[[row, 4 k + 4]] = 6.; A[[row, 4 (k + 1) + 3]] = -2. (h[[k + 1]]/h[[k + 2]])^2,
    {k, 0, n - 3}];
  (* third derivative continuous at the second node and at the last but one: D_k / h_k^3 = D_{k+1} / h_{k+1}^3 *)
  row++; A[[row, 4]] = 1.; A[[row, 8]] = -(h[[1]]/h[[2]])^3;
  row++; A[[row, 4 (n - 3) + 4]] = 1.; A[[row, 4 (n - 2) + 4]] = -(h[[n - 2]]/h[[n - 1]])^3;
  sol = LinearSolve[A, rhs];
  Append[Table[{sol[[4 k + 1]], sol[[4 k + 2]]/h[[k + 1]], sol[[4 k + 3]]/h[[k + 1]]^2, sol[[4 k + 4]]/h[[k + 1]]^3}, {k, 0, n - 2}],
    {y[[n]], 0., 0., 0.}]
];

aimMultipoleApproxDensityDefaultRatio[lmax_Integer] := Which[lmax == 0, 1.46, lmax <= 2, 1.33, True, 1.21];

(* The multipole approximate density of the density of a spec (as aimCreateGTOWfn takes it), of degree lmax. rhoFloor and boxMargin are
   those of the search; ratio is the ratio of consecutive radial nodes (Automatic: by lmax). *)
aimMultipoleApproxDensityBuild[spec_Association, lmax_Integer: 0, rhoFloor_: 1.*^-10, boxMargin_: 12., ratio_: Automatic] := Module[
  {wfn, centers, zs, nAtoms, q, lo, hi, nlm, dirs, wts, ylm, harm, fstop, atoms, terms, amax, rmin, rmax, nn, radii,
   fs, nr, rho0, pts, rho, w, vals, f, f00, t, g00, spl, kappa, dxl, chan, l, rcl, gl, firstValid, ys, rA, i, lm,
   nodes, bad, qA, nnA, yt},
  If[!(IntegerQ[lmax] && 0 <= lmax <= 8), Return[Failure["InvalidMultipoleApproxDensityOptions", <|"lmax" -> lmax|>], Module]];
  q = If[ratio === Automatic, aimMultipoleApproxDensityDefaultRatio[lmax], N[ratio]];
  If[!(NumericQ[q] && 1. < q <= 4. && NumericQ[rhoFloor] && rhoFloor > 0 && NumericQ[boxMargin] && boxMargin > 0),
    Return[Failure["InvalidMultipoleApproxDensityOptions", <|"ratio" -> ratio, "rhoFloor" -> rhoFloor, "boxMargin" -> boxMargin|>], Module]];
  wfn = aimCreateGTOWfn[spec];
  If[FailureQ[wfn], Return[wfn, Module]];
  centers = N[spec["atomXYZ"]];
  zs = N[spec["atomicZ"]];
  nAtoms = Length[centers];
  nlm = (lmax + 1)^2;
  lo = Min /@ Transpose[centers] - boxMargin;
  hi = Max /@ Transpose[centers] + boxMargin;
  {dirs, wts} = aimMultipoleApproxDensityAngular[lmax, False];
  harm = aimMultipoleApproxDensityHarmonics[lmax];
  ylm = Table[harm[[lm, 1]][Sequence @@ dirs[[j]]], {j, Length[dirs]}, {lm, nlm}];
  fstop = Max[1.*^-290, rhoFloor 1.*^-12];
  terms = Flatten[wfn["aoTerms"], 1];
  nodes = Table[
    amax = Max[Append[Cases[terms, term_Association /; Max[Abs[term["center"] - centers[[rA]]]] < 1.*^-8 :> term["alpha"]], 0.]];
    rmin = If[amax > 0., 0.02/Sqrt[2. amax], 1.*^-3];
    rmax = Min[Table[Min[centers[[rA, k]] - lo[[k]], hi[[k]] - centers[[rA, k]]], {k, 3}]];
    rho0 = aimEvalDensityBatch[wfn, {centers[[rA]]}, 0, 0][[1, "rho"]];
    Which[
      !(rmax >= 2 rmin), Failure["MultipoleApproxDensityBoxTooSmall", <|"atom" -> rA, "rmax" -> rmax, "rmin" -> rmin|>],
      !(rho0 > 0.), Failure["MultipoleApproxDensityNonPositiveCenterDensity", <|"atom" -> rA, "rho" -> rho0|>],
      True,
      qA = q; nnA = Ceiling[Log[rmax/rmin]/Log[q]] + 1;
      If[nnA < 6, nnA = 6; qA = (rmax/rmin)^(1./5.)];
      If[nnA > 4000, Failure["MultipoleApproxDensityTooManyNodes", <|"atom" -> rA, "nodes" -> nnA|>],
        <|"rmin" -> rmin, "rmax" -> rmax, "nn" -> nnA, "q" -> qA, "rho0" -> rho0|>]],
    {rA, nAtoms}];
  bad = SelectFirst[nodes, FailureQ, None];
  If[bad =!= None, Return[bad, Module]];
  atoms = Table[
    rmin = nodes[[rA, "rmin"]]; rmax = nodes[[rA, "rmax"]]; nn = nodes[[rA, "nn"]]; qA = nodes[[rA, "q"]];
    rho0 = nodes[[rA, "rho0"]];
    (* the last shell lies on the face of the box at most, never beyond it *)
    radii = rmin qA^Range[0, nn - 1];
    radii[[-1]] = Min[radii[[-1]], rmax];
    fs = {};
    nr = nn;
    Do[
      pts = centers[[rA]] + radii[[i]] # & /@ dirs;
      rho = aimEvalDensityBatch[wfn, pts, 0, 0][[All, "rho"]];
      w = Table[aimMultipoleApproxDensityPartition[centers, zs, pts[[j]]][[rA]], {j, Length[pts]}];
      vals = w rho;
      f = Table[wts . (vals ylm[[All, lm]]), {lm, nlm}];
      AppendTo[fs, f];
      f00 = f[[1]];
      If[i >= 6 && f00 < fstop, nr = If[f00 >= 1.*^-290, i, i - 1]; Break[]];
      If[i == nn, nr = i; Break[]],
      {i, 1, nn}];
    t = Join[{0.}, radii[[1 ;; nr]]^2];
    g00 = Join[{Sqrt[4 Pi] rho0}, fs[[1 ;; nr, 1]]];
    g00 = Map[If[# > 1.*^-290, #, 1.*^-290] &, g00];
    spl = aimMultipoleApproxDensitySpline[t, Log[g00]];
    dxl = t[[-1]] - t[[-2]];
    kappa = Max[-(spl[[-2, 2]] + dxl (2 spl[[-2, 3]] + dxl 3 spl[[-2, 4]])), 1.*^-3];
    chan = Table[
      If[lm == 1, spl,
        l = 0; While[(l + 1)^2 <= lm - 1, l++];
        rcl = 0.01 l;
        gl = Table[fs[[i, lm]]/radii[[i]]^l, {i, nr}];
        firstValid = FirstPosition[radii[[1 ;; nr]], _?(# >= rcl &), {nr}][[1]];
        gl = Table[If[i < firstValid, gl[[firstValid]], gl[[i]]], {i, nr}];
        yt = gl/g00[[2 ;;]];
        ys = Join[{yt[[1]]}, yt];
        aimMultipoleApproxDensitySpline[t, ys]],
      {lm, nlm}];
    <|"t" -> t, "coef" -> chan, "kappa" -> kappa, "center" -> centers[[rA]], "nodes" -> nr|>,
    {rA, nAtoms}];
  <|"lmax" -> lmax, "atoms" -> atoms, "harmonics" -> harm, "ratio" -> q|>
];

(* rho~, its gradient and its Hessian at the points pts (order 0, 1 or 2) *)
aimMultipoleApproxDensityEval[c_Association, pts_List, derivOrder_Integer: 2] := Module[{harm = c["harmonics"], nlm = (c["lmax"] + 1)^2},
  Map[Function[{p}, Module[{rho = 0., g = {0., 0., 0.}, H = ConstantArray[0., {3, 3}]},
    Do[
      Module[{x = p - at["center"], t, tn = at["t"], nN = Length[at["t"]], tail, iv, dt, q, s0, s1, s2, G0, G1, G2, gv, g1, g2,
          hv, h1, h2, S, Sd, Sh, cf},
        t = x . x;
        tail = t >= tn[[nN]];
        iv = If[tail, nN, LengthWhile[tn, # <= t &]];
        dt = If[tail, 0., t - tn[[iv]]];
        q = at["coef"][[1, iv]];
        If[tail,
          s0 = q[[1]] - at["kappa"] (t - tn[[nN]]); s1 = -at["kappa"]; s2 = 0.,
          s0 = q[[1]] + dt (q[[2]] + dt (q[[3]] + dt q[[4]]));
          s1 = q[[2]] + dt (2 q[[3]] + dt 3 q[[4]]);
          s2 = 2 q[[3]] + 6 q[[4]] dt];
        G0 = Exp[s0]; G1 = s1 G0; G2 = (s2 + s1^2) G0;
        Do[
          If[lm == 1, gv = G0; g1 = G1; g2 = G2,
            cf = at["coef"][[lm, iv]];
            If[tail, hv = cf[[1]]; h1 = 0.; h2 = 0.,
              hv = cf[[1]] + dt (cf[[2]] + dt (cf[[3]] + dt cf[[4]]));
              h1 = cf[[2]] + dt (2 cf[[3]] + dt 3 cf[[4]]);
              h2 = 2 cf[[3]] + 6 cf[[4]] dt];
            gv = hv G0; g1 = h1 G0 + hv G1; g2 = h2 G0 + 2 h1 G1 + hv G2];
          S = harm[[lm, 1]] @@ x;
          rho += gv S;
          If[derivOrder >= 1,
            Sd = harm[[lm, 2]] @@ x;
            g += 2 x g1 S + gv Sd;
            If[derivOrder >= 2,
              Sh = harm[[lm, 3]] @@ x;
              H += 4 g2 S Outer[Times, x, x] + 2 g1 (Outer[Times, x, Sd] + Outer[Times, Sd, x]) + gv Sh + 2 g1 S IdentityMatrix[3]]],
          {lm, nlm}]],
      {at, c["atoms"]}];
    <|"rho" -> rho, "grad" -> g, "hess" -> H|>]], pts]
];
(* ---- the SCF reference check ---------------------------------------------------------------------------------- *)

(* the entries of an array with the given dimensions, from the nested array or from its flat row-major list;
   $Failed if the size is wrong or an entry is not a finite real *)
aimStateArray[a_, dims_List] := Module[{m},
  m = Which[
    ArrayQ[a, Length[dims]] && Dimensions[a] === dims, a,
    ArrayQ[a, 1] && Length[a] === Times @@ dims, ArrayReshape[a, dims],
    True, $Failed
  ];
  If[m === $Failed, Return[$Failed, Module]];
  m = N[m];
  If[AllTrue[Flatten[m], aimStateRealQ], m, $Failed]
];

aimStateSCFPublished = {1.*^-13, 1.*^-13, 1.*^-10, 1.*^-12, 1.*^-12, 2.*^-10, 2.*^-11};
aimStateSCFToleranceKeys = {"occupation_atol", "occupation_rtol", "energy_atol", "energy_rtol",
  "rdm_relative_frobenius", "density_atol", "density_rtol"};

(* the seven tolerances as machine reals, or $Failed *)
aimStateSCFTolerances[None] := aimStateSCFPublished;
aimStateSCFTolerances[t_List] /; Length[t] === 7 := Module[{v = If[AllTrue[t, NumericQ], N[t], $Failed]},
  If[v =!= $Failed && AllTrue[v, aimStateRealQ[#] && # > 0. &], v, $Failed]];
aimStateSCFTolerances[t_Association] := If[Sort[Keys[t]] === Sort[aimStateSCFToleranceKeys],
  aimStateSCFTolerances[Lookup[t, aimStateSCFToleranceKeys]], $Failed];
aimStateSCFTolerances[_] := $Failed;

(* the largest |a - b| and the largest |a - b| / (atol + rtol max(|a|, |b|)) over two lists of the same length *)
aimStateScaled[a_List, b_List, atol_, rtol_] := Module[{delta = Abs[a - b], limit},
  limit = atol + rtol MapThread[Max, {Abs[a], Abs[b]}];
  {Max[delta], Max[delta/limit]}
];

(* D = sum over the pairs k of n_k Q_k Q_k^T, with Q_k the nPrim x 4 coefficients of pair k *)
aimStateGram[occ_List, q_] := Total[MapThread[#1 (#2 . Transpose[#2]) &, {occ, q}]];

(* the density rho(j) = sum over p, q of chi[j][p] D(p, q) chi[j][q] at every probe *)
aimStateProbeDensity[chi_, d_] := Total[(chi . d) chi, {2}];

(* the largest |D_W - D_N| and the Frobenius norm of the difference over max(1, ||D_W||, ||D_N||) *)
aimStateRDMDifference[dW_, dN_] := Module[{diff = dW - dN},
  {Max[Abs[diff]], Norm[diff, "Frobenius"]/Max[1., Norm[dW, "Frobenius"], Norm[dN, "Frobenius"]]}
];

aimStateCheckSCF[nPairs_, nLarge_, nSmall_, nProbes_, wfxOccupations_, nativeOccupations_, wfxEnergies_,
    nativeEnergies_, wfxLarge_, nativeLarge_, wfxSmall_, nativeSmall_, largeValues_, smallValues_, tolerances_] :=
  Module[
    {fn = "aimStateCheckSCF", tol, arrays, occW, occN, enW, enN, qlW, qlN, qsW, qsN, chiL, chiS, occAbs, occScaled,
     enAbs, enScaled, dlW, dlN, dsW, dsN, largeAbs, largeRel, smallAbs, smallRel, rhoW, rhoN, denAbs, denScaled},
    If[!AllTrue[{nPairs, nLarge, nSmall, nProbes}, IntegerQ[#] && 1 <= # <= 2147483647 &],
      Return[aimStateFailure[fn, "nPairs, nLarge, nSmall and nProbes must be integers from 1 to 2147483647"], Module]];
    tol = aimStateSCFTolerances[tolerances];
    If[tol === $Failed,
      Return[aimStateFailure[fn, "tolerances must be None, seven finite positive reals, or an Association with " <>
        "the keys of aim_state_scf_tolerances"], Module]];
    arrays = {aimStateVector[wfxOccupations, nPairs], aimStateVector[nativeOccupations, nPairs],
      aimStateVector[wfxEnergies, nPairs], aimStateVector[nativeEnergies, nPairs],
      aimStateArray[wfxLarge, {nPairs, nLarge, 4}], aimStateArray[nativeLarge, {nPairs, nLarge, 4}],
      aimStateArray[wfxSmall, {nPairs, nSmall, 4}], aimStateArray[nativeSmall, {nPairs, nSmall, 4}],
      aimStateArray[largeValues, {nProbes, nLarge}], aimStateArray[smallValues, {nProbes, nSmall}]};
    If[MemberQ[arrays, $Failed],
      Return[aimStateFailure[fn, "each array must have the size its arguments imply, with finite real entries"],
        Module]];
    {occW, occN, enW, enN, qlW, qlN, qsW, qsN, chiL, chiS} = arrays;
    {occAbs, occScaled} = aimStateScaled[occW, occN, tol[[1]], tol[[2]]];
    {enAbs, enScaled} = aimStateScaled[enW, enN, tol[[3]], tol[[4]]];
    {dlW, dlN} = {aimStateGram[occW, qlW], aimStateGram[occN, qlN]};
    {dsW, dsN} = {aimStateGram[occW, qsW], aimStateGram[occN, qsN]};
    {largeAbs, largeRel} = aimStateRDMDifference[dlW, dlN];
    {smallAbs, smallRel} = aimStateRDMDifference[dsW, dsN];
    rhoW = aimStateProbeDensity[chiL, dlW] + aimStateProbeDensity[chiS, dsW];
    rhoN = aimStateProbeDensity[chiL, dlN] + aimStateProbeDensity[chiS, dsN];
    {denAbs, denScaled} = aimStateScaled[rhoW, rhoN, tol[[6]], tol[[7]]];
    <|
      "n_pairs" -> nPairs,
      "n_probes" -> nProbes,
      "occupations_match" -> Boole[aimStateAtMost[occScaled, 1.]],
      "energies_match" -> Boole[aimStateAtMost[enScaled, 1.]],
      "rdm_match" -> Boole[aimStateAtMost[largeRel, tol[[5]]] && aimStateAtMost[smallRel, tol[[5]]]],
      "density_match" -> Boole[aimStateAtMost[denScaled, 1.]],
      "occupation_max_abs" -> N[occAbs], "occupation_max_scaled" -> N[occScaled],
      "energy_max_abs" -> N[enAbs], "energy_max_scaled" -> N[enScaled],
      "large_max_abs" -> N[largeAbs], "large_relative_frobenius" -> N[largeRel],
      "small_max_abs" -> N[smallAbs], "small_relative_frobenius" -> N[smallRel],
      "density_max_abs" -> N[denAbs], "density_max_scaled" -> N[denScaled],
      "wfx_electrons" -> N[Total[occW]], "native_electrons" -> N[Total[occN]]
    |>
  ];

aimIsH5File[path_String] := Module[{hdr, attrs},
  If[!FileExistsQ[path], Return[False, Module]];
  hdr = Quiet[Check[BinaryReadList[path, "UnsignedInteger8", 8], $Failed]];
  If[hdr =!= {137, 72, 68, 70, 13, 10, 26, 10}, Return[False, Module]];
  attrs = Quiet[Check[Import[path, {"HDF5", "Attributes"}], <||>]];
  If[AssociationQ[attrs] && KeyExistsQ[attrs, "format"],
    StringQ[attrs["format"]] && (StringStartsQ[attrs["format"], "aim_h5"] || StringStartsQ[attrs["format"], "aim" <> "h5"]),
    True
  ]
];

End[];
EndPackage[];
