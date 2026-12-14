#!/usr/bin/env wolframscript
(* Copyright (C) 2026 Eric Brown *)
(* TestAIMDiracSCF.wls - the SCF reference verifier of AIMDiracSCF.wl on fixtures that the test writes

   Usage: TestAIMDiracSCF.wls <srcDir> <libaim> <case>

   <case> is one of
     unfold    the basis helper: the HERMIT order, the Cartesian-to-spherical matrices for l = 2 and 3 against the real
               solid harmonics written out by hand and against their closed form, the unfolding of contracted shells
               into primitives (Cartesian and spherical), and the alignment of the geometry with the shell centers;
     typing    the .DFT directive and the native Kohn-Sham output, read from synthetic text;
     receipt   the writer of the receipt JSON against the text that Python's json.dumps gives: key order, escapes, doubles;
     verify    a small SCF reference written by the test (one atom, one Kramers pair): the verdict, the receipt in the
               schema of the Python verifier key for key, its identity fields, the SHA-256 of the four native datasets,
               the checks, the JSON text, and an open-shell case;
     refusals  what the verifier refuses and how: a missing file, an X2C file, a wrong digest, a perturbed coefficient,
               occupation, energy or exponent, and the rest of the clauses, each with its verdict and message;
     wfxreader the reader of the WFX text: malformed numeric, pair, quaternion and ensemble blocks, tags that are stricter than
               Python's, and a file that is not UTF-8, each made by a fixture that differs from the good one in one place;
     ckreader  the reader of the checkpoint and of the other inputs: the datasets of the MO basis, the geometry, the embedded
               text (a vector, UTF-8), the supplied files (UTF-8, the separators of str.splitlines), the capture result;
     kspbe     the typed Kohn-Sham PBE reference, its schema, and its refusals.
   libaim is the second argument; "none" runs the native Wolfram check alone (the other cases need no library).

   The fixtures hold numbers that a double represents exactly, written in Fortran E format with 17 digits, so that a
   difference in how a number is read would show in the matrices. The checkpoint is written by Export as HDF5. *)

args = If[Length[$ScriptCommandLine] >= 2, Rest[$ScriptCommandLine],
  Replace[$CommandLine, {___, "-script", _, rest___} :> {rest}]];
srcDir = args[[1]];
libPath = args[[2]];
testCase = args[[3]];

Get[FileNameJoin[{srcDir, "wolfram", "AIM.wl"}]];
Get[FileNameJoin[{srcDir, "wolfram", "AIMC.wl"}]];
Get[FileNameJoin[{srcDir, "wolfram", "AIMDirac.wl"}]];
Get[FileNameJoin[{srcDir, "wolfram", "AIMDiracSCF.wl"}]];

fixtureDir = FileNameJoin[{$TemporaryDirectory, "aim-dirac-scf-test-" <> ToString[$ProcessID] <> "-" <> testCase}];
If[DirectoryQ[fixtureDir], DeleteDirectory[fixtureDir, DeleteContents -> True]];
CreateDirectory[fixtureDir];
cleanup[] := If[DirectoryQ[fixtureDir], DeleteDirectory[fixtureDir, DeleteContents -> True]];

(* the message is built only when the check fails *)
SetAttributes[assertTrue, HoldRest];
assertTrue[cond_, msg_] := If[!TrueQ[cond],
  WriteString["stderr", "FAIL: " <> msg <> "\n"];
  cleanup[];
  Exit[1]
];

useC = libPath =!= "none";
If[useC,
  loadInfo = AIMC`aimCLoadLibrary[libPath];
  assertTrue[AssociationQ[loadInfo] && loadInfo["status"] === "loaded", "ForeignFunctionLoad libaim"]];

(* two values agree to a relative 1e-14 or to an absolute floor *)
closeTo[a_, b_, floor_ : 1.*^-300] := TrueQ[Abs[a - b] <= floor + 1.*^-14 Abs[b]];
(* all entries of two arrays agree *)
allClose[a_, b_, tol_ : 1.*^-14] := Dimensions[a] === Dimensions[b] && TrueQ[Max[Abs[Flatten[a] - Flatten[b]]] <= tol];

(* ------------------------------------------------------------------------------------------------------------ *)
(* Case unfold                                                                                                  *)
(* ------------------------------------------------------------------------------------------------------------ *)

(* The real solid harmonics S_lm in the normalization of HERMIT, from their closed form (Helgaker, Jorgensen and
   Olsen, Molecular Electronic-Structure Theory, eqs. 6.4.47 to 6.4.52), as the coefficients of the Cartesian
   monomials x^a y^b z^c; DIRAC's matrix is S_lm / Sqrt[(2l - 1)!!]. Exact arithmetic. *)
solidHarmonicCoefficients[l_Integer, m_Integer] := Module[
  {am = Abs[m], vm = If[m < 0, 1/2, 0], norm, poly = <||>},
  norm = Sqrt[2 (l + am)! (l - am)!/If[m == 0, 2, 1]]/(2^am l!);
  Do[
    Do[
      Do[
        With[{c = (-1)^(t + v - vm) (1/4)^t Binomial[l, t] Binomial[l - t, am + t] Binomial[t, u] Binomial[am, 2 v]},
          With[{yy = 2 (u + v), xx = 2 t + am - 2 (u + v), zz = l - 2 t - am},
            poly[{xx, yy, zz}] = Lookup[poly, Key[{xx, yy, zz}], 0] + c]],
        {v, vm, Floor[am/2 - vm] + vm}],
      {u, 0, t}],
    {t, 0, Floor[(l - am)/2]}];
  Association[KeyValueMap[#1 -> norm #2 &, poly]]
];

closedFormC2S[l_Integer] := Module[{order = AIMDiracSCF`aimDiracSCFHermitOrder[l], dfact = Product[k, {k, 2 l - 1, 1, -2}]},
  N[Table[Lookup[solidHarmonicCoefficients[l, m], Key[row], 0]/Sqrt[dfact], {row, order}, {m, -l, l}], 30]];

(* DIRAC's matrices written out by hand from the standard real solid harmonics (row order xx, xy, xz, yy, yz, zz and the
   ten f monomials in HERMIT order; column order m = -l, ..., l; each entry is the coefficient of the monomial in S_lm
   divided by Sqrt[(2l - 1)!!]):
   l = 2: S(2,-2) = Sqrt[3] xy, S(2,-1) = Sqrt[3] yz, S(2,0) = z^2 - (x^2 + y^2)/2, S(2,1) = Sqrt[3] xz,
          S(2,2) = Sqrt[3]/2 (x^2 - y^2);
   l = 3: S(3,-3) = Sqrt[10]/4 (3 x^2 y - y^3), S(3,-2) = Sqrt[15] xyz, S(3,-1) = Sqrt[6]/4 y (4 z^2 - x^2 - y^2),
          S(3,0) = z^3 - 3/2 z (x^2 + y^2), S(3,1) = Sqrt[6]/4 x (4 z^2 - x^2 - y^2), S(3,2) = Sqrt[15]/2 z (x^2 - y^2),
          S(3,3) = Sqrt[10]/4 x (x^2 - 3 y^2). *)
handC2S[2] = N[{
  {0, 0, -1/(2 Sqrt[3]), 0, 1/2}, {1, 0, 0, 0, 0}, {0, 0, 0, 1, 0}, {0, 0, -1/(2 Sqrt[3]), 0, -1/2}, {0, 1, 0, 0, 0}, {0, 0, 1/Sqrt[3], 0, 0}}, 30];
With[{a = Sqrt[10]/(4 Sqrt[15]), b = Sqrt[6]/(4 Sqrt[15]), c = 3/(2 Sqrt[15]), d = 1/Sqrt[15]},
  handC2S[3] = N[{
    {0, 0, 0, 0, -b, 0, a}, {3 a, 0, -b, 0, 0, 0, 0}, {0, 0, 0, -c, 0, 1/2, 0}, {0, 0, 0, 0, -b, 0, -3 a}, {0, 1, 0, 0, 0, 0, 0},
    {0, 0, 0, 0, 4 b, 0, 0}, {-a, 0, -b, 0, 0, 0, 0}, {0, 0, 0, -c, 0, -1/2, 0}, {0, 0, 4 b, 0, 0, 0, 0}, {0, 0, 0, d, 0, 0, 0}}, 30]];

If[testCase === "unfold",
  (* the HERMIT order *)
  assertTrue[AIMDiracSCF`aimDiracSCFHermitOrder[0] === {{0, 0, 0}}, "HERMIT order of s"];
  assertTrue[AIMDiracSCF`aimDiracSCFHermitOrder[1] === {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, "HERMIT order of p"];
  assertTrue[AIMDiracSCF`aimDiracSCFHermitOrder[2] === {{2, 0, 0}, {1, 1, 0}, {1, 0, 1}, {0, 2, 0}, {0, 1, 1}, {0, 0, 2}}, "HERMIT order of d"];
  assertTrue[AIMDiracSCF`aimDiracSCFHermitOrder[3] === {{3, 0, 0}, {2, 1, 0}, {2, 0, 1}, {1, 2, 0}, {1, 1, 1}, {1, 0, 2}, {0, 3, 0}, {0, 2, 1}, {0, 1, 2}, {0, 0, 3}},
    "HERMIT order of f"];

  (* the matrices: l = 0 and 1 are the identity; l = 2 and 3 equal the hand-written and the closed-form values *)
  assertTrue[AIMDiracSCF`aimDiracSCFC2S[0] === {{1.}} && AIMDiracSCF`aimDiracSCFC2S[1] === IdentityMatrix[3, WorkingPrecision -> MachinePrecision], "identity matrices for l = 0 and 1"];
  Do[
    With[{t = AIMDiracSCF`aimDiracSCFC2S[l]},
      assertTrue[Dimensions[t] === {(l + 1) (l + 2)/2, 2 l + 1}, "C2S dimensions, l = " <> ToString[l]];
      assertTrue[allClose[t, handC2S[l], 1.*^-14], "C2S against the hand-written matrix, l = " <> ToString[l] <> ": " <> ToString[Max[Abs[Flatten[t - handC2S[l]]]]]];
      assertTrue[allClose[t, closedFormC2S[l], 1.*^-14], "C2S against the closed form of the real solid harmonics, l = " <> ToString[l]]],
    {l, {2, 3}}];
  (* and the closed form of the hand-written l = 2 matrix is itself right, so that the two references are independent *)
  assertTrue[allClose[handC2S[2], closedFormC2S[2], 1.*^-14] && allClose[handC2S[3], closedFormC2S[3], 1.*^-14],
    "the hand-written matrices and the closed form agree"];
  (* l = 4 has no hand-written table: the closed form alone *)
  assertTrue[allClose[AIMDiracSCF`aimDiracSCFC2S[4], closedFormC2S[4], 1.*^-14], "C2S against the closed form, l = 4"];

  (* the unfolding of a synthetic group: an s shell of two primitives and a d shell of two contractions of two primitives *)
  Module[{atom = {0.125, -0.25, 0.5}, group, cart, sph, expectedCart, expectedSph, dOrder, dTypes, c2s2 = handC2S[2], coefs},
    coefs = {{0.2, 0.9}, {-0.5, 0.6}};
    group = <|"n_ao" -> 13, "n_shells" -> 2, "orbmom" -> {1, 3}, "n_prim" -> {2, 2}, "n_cont" -> {1, 2}, "center" -> Join[atom, atom],
      "exponents" -> {3., 0.5, 1.5, 0.3}, "contractions" -> {0.4, 0.7, 0.2, 0.9, -0.5, 0.6}|>;
    cart = AIMDiracSCF`aimDiracSCFUnfold[group, {atom}];
    assertTrue[AssociationQ[cart], "unfold a Cartesian group: " <> ToString[cart]];
    dOrder = AIMDiracSCF`aimDiracSCFHermitOrder[2];
    dTypes = {5, 8, 9, 6, 10, 7};  (* xx xy xz yy yz zz in the Keith numbering *)
    assertTrue[cart["n_prim"] === 14 && cart["n_ao"] === 13 && cart["is_spherical"] === False, "Cartesian counts"];
    assertTrue[cart["centers"] === ConstantArray[1, 14], "all primitives sit on atom 1"];
    assertTrue[cart["types"] === Join[{1, 1}, Flatten[Table[{t, t}, {t, dTypes}]]], "WFX types of the primitives: " <> ToString[cart["types"]]];
    assertTrue[cart["exponents"] === Join[{3., 0.5}, Flatten[Table[{1.5, 0.3}, {6}]]], "exponents of the primitives"];
    assertTrue[cart["lmn"] === Join[{{0, 0, 0}, {0, 0, 0}}, Flatten[Table[{o, o}, {o, dOrder}], 1]], "powers of the primitives"];
    (* the primitive-to-AO matrix, entry by entry: the s AO takes 0.4 and 0.7; contraction 1 of d takes 0.2 and 0.9 on AOs 2 to 7,
       contraction 2 takes -0.5 and 0.6 on AOs 8 to 13; primitive 2 + 2 (kc - 1) + ip belongs to component kc *)
    expectedCart = ConstantArray[0., {14, 13}];
    expectedCart[[1, 1]] = 0.4; expectedCart[[2, 1]] = 0.7;
    Do[expectedCart[[2 + 2 (kc - 1) + ip, 1 + (ic - 1) 6 + kc]] = coefs[[ic, ip]], {ic, 2}, {kc, 6}, {ip, 2}];
    assertTrue[cart["prim_to_ao"] === expectedCart, "Cartesian primitive-to-AO matrix"];
    assertTrue[Count[Flatten[cart["prim_to_ao"]], x_ /; x != 0.] === 2 + 24, "Cartesian: 26 nonzero entries"];

    (* the same shells in a spherical basis: 1 + 2 * 5 AOs *)
    sph = AIMDiracSCF`aimDiracSCFUnfold[Join[group, <|"n_ao" -> 11|>], {atom}];
    assertTrue[AssociationQ[sph] && sph["is_spherical"] === True && sph["n_prim"] === 14 && sph["n_ao"] === 11, "spherical counts"];
    assertTrue[sph["types"] === cart["types"] && sph["exponents"] === cart["exponents"], "the primitives do not depend on the AO convention"];
    expectedSph = ConstantArray[0., {14, 11}];
    expectedSph[[1, 1]] = 0.4; expectedSph[[2, 1]] = 0.7;
    Do[expectedSph[[2 + 2 (kc - 1) + ip, 1 + (ic - 1) 5 + ks]] += coefs[[ic, ip]] c2s2[[kc, ks]], {ic, 2}, {kc, 6}, {ip, 2}, {ks, 5}];
    assertTrue[allClose[sph["prim_to_ao"], expectedSph, 1.*^-15], "spherical primitive-to-AO matrix from the hand-written l = 2 matrix"];
    (* a d AO of the m = 0 type, for instance, is (zz - (xx + yy)/2)/Sqrt[3] on one contraction: check the column by hand *)
    assertTrue[closeTo[sph["prim_to_ao"][[2 + 2 (6 - 1) + 1, 1 + 3]], 0.2/Sqrt[3.], 1.*^-15] &&
      closeTo[sph["prim_to_ao"][[2 + 2 (1 - 1) + 2, 1 + 3]], -0.9/(2 Sqrt[3.]), 1.*^-15], "the m = 0 d function, by hand"]];

  (* an f shell: the types of its primitives in the Keith numbering, from the standard table *)
  Module[{atom = {0., 0., 0.}, f},
    f = AIMDiracSCF`aimDiracSCFUnfold[<|"n_ao" -> 10, "n_shells" -> 1, "orbmom" -> {4}, "n_prim" -> {1}, "n_cont" -> {1}, "center" -> atom,
      "exponents" -> {0.75}, "contractions" -> {1.}|>, {atom}];
    assertTrue[f["types"] === {11, 14, 15, 17, 20, 18, 12, 16, 19, 13}, "types of the f primitives in HERMIT order: " <> ToString[f["types"]]];
    assertTrue[f["prim_to_ao"] === IdentityMatrix[10, WorkingPrecision -> MachinePrecision], "a Cartesian f shell maps each primitive to its AO"]];

  (* a zero contraction coefficient makes a primitive disappear: it is not listed and takes no AO *)
  Module[{atom = {0., 0., 0.}, g},
    g = AIMDiracSCF`aimDiracSCFUnfold[<|"n_ao" -> 2, "n_shells" -> 1, "orbmom" -> {1}, "n_prim" -> {2}, "n_cont" -> {2}, "center" -> atom,
      "exponents" -> {2., 1.}, "contractions" -> {1., 0., 0., 1.}|>, {atom}];
    assertTrue[g["n_prim"] === 2 && g["prim_to_ao"] === {{1., 0.}, {0., 1.}}, "two contractions of two primitives"]];
  Module[{atom = {0., 0., 0.}, g},
    g = AIMDiracSCF`aimDiracSCFUnfold[<|"n_ao" -> 1, "n_shells" -> 1, "orbmom" -> {1}, "n_prim" -> {2}, "n_cont" -> {1}, "center" -> atom,
      "exponents" -> {2., 1.}, "contractions" -> {0.5, 0.}|>, {atom}];
    assertTrue[g["n_prim"] === 1 && g["exponents"] === {2.} && g["prim_to_ao"] === {{0.5}}, "a primitive with a zero coefficient is dropped"]];

  (* the center of a shell must be an atom, exactly, and an invalid group is reported *)
  assertTrue[FailureQ[AIMDiracSCF`aimDiracSCFUnfold[<|"n_ao" -> 1, "n_shells" -> 1, "orbmom" -> {1}, "n_prim" -> {1}, "n_cont" -> {1},
    "center" -> {0., 0., 1.*^-9}, "exponents" -> {1.}, "contractions" -> {1.}|>, {{0., 0., 0.}}]], "a center that is not exactly an atom"];
  assertTrue[FailureQ[AIMDiracSCF`aimDiracSCFUnfold[<|"n_ao" -> 1, "n_shells" -> 1, "orbmom" -> {1}, "n_prim" -> {1}, "n_cont" -> {1},
    "center" -> {0., 0., 0.}, "exponents" -> {-1.}, "contractions" -> {1.}|>, {{0., 0., 0.}}]], "a negative exponent"];
  assertTrue[FailureQ[AIMDiracSCF`aimDiracSCFUnfold[<|"n_ao" -> 3, "n_shells" -> 1, "orbmom" -> {1}, "n_prim" -> {1}, "n_cont" -> {1},
    "center" -> {0., 0., 0.}, "exponents" -> {1.}, "contractions" -> {1.}|>, {{0., 0., 0.}}]], "an AO count that the shells do not give"];

  (* the geometry: atoms snap onto the shell centers within 1e-4 bohr; two centers on one atom, or a distant center, fail *)
  Module[{coords = {{0., 0., 0.}, {0., 0., 2.}}, aligned},
    aligned = AIMDiracSCF`aimDiracSCFAlignGeometry[coords + 1.*^-9, {{0., 0., 0.}, {0., 0., 2.}, {0., 0., 2.}}];
    assertTrue[aligned === coords, "atoms snap onto their shell centers, repeated centers allowed: " <> ToString[aligned]];
    assertTrue[AIMDiracSCF`aimDiracSCFAlignGeometry[coords, {{0., 0., 0.}, {0., 0., 1.*^-5}}] === $Failed, "two different centers on one atom"];
    assertTrue[AIMDiracSCF`aimDiracSCFAlignGeometry[coords, {{0., 0., 0.}, {0., 0., 2.001}}] === $Failed, "a center 1e-3 bohr from every atom"]];

  (* the fixed Kronecker constant *)
  assertTrue[AIMDiracSCF`Private`$phi3 > 1.22 && AIMDiracSCF`Private`$phi3 < 1.23 &&
    Abs[AIMDiracSCF`Private`$phi3^4 - AIMDiracSCF`Private`$phi3 - 1] < 10^-35, "the real root of x^4 = x + 1 above 1"];
  (* the probe points: 4 per atom, 3 about the midpoint, 64 in the box, and the first Kronecker point by hand *)
  Module[{one = AIMDiracSCF`aimDiracSCFProbePoints[{{0., 0., 0.}}], two = AIMDiracSCF`aimDiracSCFProbePoints[{{0., 0., 0.}, {0., 0., 2.}}], g = AIMDiracSCF`Private`$phi3, first},
    assertTrue[Length[one] === 68 && Length[two] === 4 * 2 + 3 + 64, "probe counts"];
    assertTrue[one[[;; 4]] === {{0., 0., 0.}, {0.07, 0., 0.}, {0., 0.11, 0.}, {0., 0., 0.19}}, "offsets about an atom"];
    first = -2.5 + 5. N[FractionalPart[1/2 + 1/g], 20];
    assertTrue[closeTo[one[[5, 1]], first, 1.*^-14], "the first point of the Kronecker sequence"];
    assertTrue[AllTrue[Flatten[one[[5 ;;]]], -2.5 <= # <= 2.5 &], "the Kronecker points lie in the box"];
    assertTrue[one === AIMDiracSCF`aimDiracSCFProbePoints[{{0., 0., 0.}}], "the points are fixed"]];
  cleanup[];
  Print["PASS: unfold"];
  Exit[0]];

(* ------------------------------------------------------------------------------------------------------------ *)
(* Case typing                                                                                                  *)
(* ------------------------------------------------------------------------------------------------------------ *)

If[testCase === "typing",
  Module[{f = AIMDiracSCF`aimDiracSCFInputFunctional, refused},
    refused[x_] := AssociationQ[x] && TrueQ[x["refused"]];
    (* no directive, a directive of the PBE functional on its line or on the next, comments and blank lines between *)
    assertTrue[f[{"**DIRAC", ".WAVE FUNCTION", "**WAVE FUNCTION", ".SCF"}] === Null, "no .DFT"];
    assertTrue[f[{"**HAMILTONIAN", ".DFT PBE", "**END"}] === "PBE", ".DFT PBE on one line"];
    assertTrue[f[{"**HAMILTONIAN", ".DFT", " PBE", "**END"}] === "PBE", ".DFT, then PBE on the next line"];
    assertTrue[f[{".DFT", "", "! the functional", "# another comment", "  pbe  "}] === "PBE", "blank lines and comments between, lower case, white space"];
    assertTrue[f[{"  .dft   Pbe"}] === "PBE", "lower case directive"];
    assertTrue[Null === f[{".DFTX", " PBE"}], "a longer word is not the directive"];
    assertTrue[f[{"**HAMILTONIAN", ".DFT", " B3LYP"}] === <|"refused" -> True, "message" -> "unsupported DIRAC DFT functional 'B3LYP'; only PBE is supported"|>, "B3LYP is refused with its name"];
    assertTrue[f[{".DFT B3LYP"}]["message"] === "unsupported DIRAC DFT functional 'B3LYP'; only PBE is supported", "B3LYP on the directive line"];
    assertTrue[f[{".DFT", " PBE0"}]["message"] === "unsupported DIRAC DFT functional 'PBE0'; only PBE is supported", "PBE0 is not PBE"];
    assertTrue[f[{".DFT PBE", ".DFT PBE"}]["message"] === "multiple .DFT directives are unsupported", "two directives"];
    assertTrue[f[{".DFT PBE B3LYP"}]["message"] === "only an exact .DFT PBE functional is supported", "two words on the directive line"];
    assertTrue[f[{".DFT", " PBE B3LYP"}]["message"] === "only an exact .DFT PBE functional is supported", "two words on the next line"];
    assertTrue[f[{".DFT", "! only a comment"}]["message"] === ".DFT directive lacks a functional", "no functional"];
    assertTrue[f[{".DFT"}]["message"] === ".DFT directive lacks a functional", "directive at the end"]];

  Module[{p = AIMDiracSCF`aimDiracSCFParseOutput, good, refused, msg},
    good = " * Kohn-Sham calculation using the xc functional: PBE\n   PBEx : 1.0\n   PBEC : 1.0\n Total energy : -2.875\n";
    msg[text_] := With[{r = p[text]}, If[AssociationQ[r] && TrueQ[r["refused"]], r["message"], r]];
    assertTrue[p[good] === <|"functional" -> "PBE", "exchange_component" -> "PBEx", "exchange_weight" -> 1., "correlation_component" -> "PBEC",
      "correlation_weight" -> 1., "energy_hartree" -> -2.875|>, "a Kohn-Sham PBE output"];
    assertTrue[p[" * Kohn-Sham calculation using the xc functional: PBE\n PBEx: 1.000000\n PBEC: 1.0D+00\n Total energy: -2.8750D+00\n"]["energy_hartree"] === -2.875,
      "D exponents and no space before the colon"];
    assertTrue[p[" *  kohn-sham calculation using the XC functional: pbe\n pbex : 1.000004\n pbec : 0.999996\n total energy : -1.5\n"]["exchange_weight"] === 1.000004,
      "case does not matter; weights within 5e-6 are unit"];
    assertTrue[msg[StringReplace[good, "PBE\n" -> "B3LYP\n", 1]] === "native output must identify exactly one Kohn-Sham PBE calculation", "another functional"];
    assertTrue[msg[good <> good] === "native output must identify exactly one Kohn-Sham PBE calculation", "two functional lines"];
    assertTrue[msg["no functional line\n PBEx : 1.0\n PBEC : 1.0\n Total energy : -1.\n"] === "native output must identify exactly one Kohn-Sham PBE calculation", "no functional line"];
    assertTrue[msg[StringReplace[good, "   PBEx : 1.0\n" -> ""]] === "native output must report exactly one PBEx component weight", "no PBEx"];
    assertTrue[msg[good <> " PBEC : 1.0\n"] === "native output must report exactly one PBEC component weight", "two PBEC"];
    assertTrue[msg[StringReplace[good, "PBEC : 1.0" -> "PBEC : 0.5"]] === "native output PBEC weight is not exactly unit PBE", "a weight of 0.5"];
    assertTrue[msg[StringReplace[good, "PBEx : 1.0" -> "PBEx : 1.00001"]] === "native output PBEx weight is not exactly unit PBE", "a weight 1e-5 from 1"];
    assertTrue[msg[StringReplace[good, "PBEx : 1.0" -> "PBEx : abc"]] === "native output must report exactly one PBEx component weight", "a weight that is not a number does not match"];
    assertTrue[msg[StringReplace[good, " Total energy : -2.875\n" -> ""]] === "native output must contain exactly one total energy", "no energy"];
    assertTrue[msg[StringReplace[good, "PBEx : 1.0" -> "PBEx : 1e999"]] === "native output has invalid PBEx weight", "a weight that overflows"];
    assertTrue[msg[StringReplace[good, "Total energy : -2.875" -> "Total energy : -1e999"]] === "native output total energy is invalid", "an energy that overflows"];
    assertTrue[msg[good <> " Total energy : -3.0\n"] === "native output must contain exactly one total energy", "two energies"]];
  cleanup[];
  Print["PASS: typing"];
  Exit[0]];

(* ------------------------------------------------------------------------------------------------------------ *)
(* Case receipt                                                                                                 *)
(* ------------------------------------------------------------------------------------------------------------ *)

(* The writer of the receipt gives the text that Python's json.dumps(obj, indent=2, sort_keys=True) gives for the same
   object. The expected text below was written by json.dumps; the object holds keys that differ in length and share
   prefixes, empty lists and associations, nested lists, strings with every kind of escape, and doubles of every
   layout of Python's repr: the exponent form on either side, a final ".0", the shortest digits of sums and quotients,
   and the largest and smallest normal doubles. *)

If[testCase === "receipt",
  Module[{zValues, text, obj, expected, json, back, firstDifference},
    firstDifference[a_String, b_String] := Module[{la = StringSplit[a, "\n", All], lb = StringSplit[b, "\n", All], n, i},
      n = Max[Length[la], Length[lb]];
      la = PadRight[la, n, "<none>"]; lb = PadRight[lb, n, "<none>"];
      i = FirstPosition[MapThread[#1 === #2 &, {la, lb}], False, {0}, {1}];
      If[i === {0}, "no line differs", "line " <> ToString[First[i]] <> ": " <> ToString[la[[First[i]]], InputForm] <> " against " <> ToString[lb[[First[i]]], InputForm]]];
    zValues = {
        N[3602879701896397/36028797018963968], N[100], N[3961408125713217/39614081257132168796771975168], N[2833419889721787/18889465931478580854784],
        N[10000000000000000000000], N[10000000000000000], N[1000000000000000], N[8285044871162741/67108864], N[1351079888211149/4503599627370496],
        N[-23/8], N[1/8388608],
        N[1000000000000000052504760255204420248704468581108159154915854115511802457988908195786371375080447864043704443832883878176942523235360430575644792184786706982848387200926575803737830233794788090059368953234970799945081119038967640880074652742780142494579258788820056842838115669472196386865459400540160],
        N[6032057205060441/6032057205060440848842124543157735677050252251748505781796615064961622344493727293370973578138265743708225425014400837164813540499979063179105919597766951022193355091707896034850684039059079180396788349106095584290087446076413771468940477241550670753145517602931224392424029547429993824129889235158145614364972941312],
        N[848388532111147/68719476736], N[7378697629483821/73786976294838206464], N[5902958103587057/590295810358705651712], N[1], N[1/2], N[2],
        N[4951760157141521/4951760157141521099596496896], N[1/1048576], N[7378697629483821/147573952589676412928], N[123456], N[1234567890123456],
        N[2448832297382707/562949953421312], N[3011782250804019/1125899906842624],
        N[179769313486231570814527423731704356798070567525844996598917476803157260780028538760589558632766878171540458953514382464234321326889464182768467546703537516986049910576551282076245490090389328944075868508455133942304583236903222948165808559332123348274797826204144723168738177180919299881250404026184124858368],
        N[1/44942328371557897693232629769725618340449424473557664318357520289433168951375240783177119330601884005280028469967848339414697442203604155623211857659868531094441973356216371319075554900311523529863270738021251442209537670585615720368478277635206809290837627671146574559986811484619929076208839082406056034304],
        N[5404319552844595/18014398509481984], N[1000000000000000000000], N[9007199254740994], N[1152921504606847/1152921504606846976],
        N[3643801265716317/295147905179352825856], N[2205969824611425/10141204801825835211973625643008],
        N[3304695789481645/10141204801825835211973625643008], N[5454147085559349/20282409603651670423947251286016], N[1/17592186044416],
        N[99999999999999991611392],
        N[1/1371531017198422170813984062796802317518598158983083017528000497114049345439918236791293924884090698403321181334468027936239545965686161975806025929561417574903624675177501566133897549447983506160378135315589948797898488482227042247573189625097864053065113149143877397460535018451535921515162325512880128],
        N[5986310706507378352962293074805895248510699696029696], N[9007199254740991/158456325028528675187087900672],
        N[4503599627370497/79228162514264337593543950336], N[99999999999999991611392], N[8409999999999999475712], N[4053239664633447/4503599627370496],
        N[59923104495410526931242990468434471693311377570012608978724592993481656097588250315549672659195735698776762138897629303648851849283980134210219162890501940227302967333569461225424618281939237177254825243423356618523788986540947638273286944978825097573024722814788503568114237186566502697680960059301391499264],
        N[112986307451471/2305843009213693952], N[2367155675107913/134217728], N[4503599627370497], N[9999999999999998],
        N[7378697629483821/73786976294838206464], N[1844674407370955/18446744073709551616]};
    text = StringJoin["q\" b\\s t\t n\n r\r bell", FromCharacterCode[7], " del", FromCharacterCode[127], " e", FromCharacterCode[233], " snow",
      FromCharacterCode[9731], " grin", FromCharacterCode[128512], " bs", FromCharacterCode[8], " ff", FromCharacterCode[12]];
    obj = <|"z" -> zValues, "m" -> {<|"q" -> 1.5, "p" -> {True, Null}|>}, "container" -> <|"k" -> 3|>, "claim_scope" -> <|"k" -> 2|>, "checks" -> <|"k" -> 1|>,
      "b" -> "plain", "ab" -> -7, "aa" -> <|"y" -> Null, "x" -> True, "w" -> False, "v" -> {}, "u" -> <||>|>, "_u" -> {{1, 2}, {3}, {}},
      "a" -> text, "Z" -> 10^20, "B" -> 3|>;
    expected = StringRiffle[{
      "{",
      "  \"B\": 3,",
      "  \"Z\": 100000000000000000000,",
      "  \"_u\": [",
      "    [",
      "      1,",
      "      2",
      "    ],",
      "    [",
      "      3",
      "    ],",
      "    []",
      "  ],",
      "  \"a\": \"q\\\" b\\\\s t\\t n\\n r\\r bell\\u0007 del\\u007f e\\u00e9 snow\\u2603 grin\\ud83d\\ude00 bs\\b ff\\f\",",
      "  \"aa\": {",
      "    \"u\": {},",
      "    \"v\": [],",
      "    \"w\": false,",
      "    \"x\": true,",
      "    \"y\": null",
      "  },",
      "  \"ab\": -7,",
      "  \"b\": \"plain\",",
      "  \"checks\": {",
      "    \"k\": 1",
      "  },",
      "  \"claim_scope\": {",
      "    \"k\": 2",
      "  },",
      "  \"container\": {",
      "    \"k\": 3",
      "  },",
      "  \"m\": [",
      "    {",
      "      \"p\": [",
      "        true,",
      "        null",
      "      ],",
      "      \"q\": 1.5",
      "    }",
      "  ],",
      "  \"z\": [",
      "    0.1,",
      "    100.0,",
      "    1e-13,",
      "    1.5e-07,",
      "    1e+22,",
      "    1e+16,",
      "    1000000000000000.0,",
      "    123456789.12345679,",
      "    0.30000000000000004,",
      "    -2.875,",
      "    1.1920928955078125e-07,",
      "    1e+300,",
      "    1e-300,",
      "    12345.678,",
      "    0.0001,",
      "    1e-05,",
      "    1.0,",
      "    0.5,",
      "    2.0,",
      "    1e-12,",
      "    9.5367431640625e-07,",
      "    5e-05,",
      "    123456.0,",
      "    1234567890123456.0,",
      "    4.35,",
      "    2.675,",
      "    1.7976931348623157e+308,",
      "    2.2250738585072014e-308,",
      "    0.3,",
      "    1e+21,",
      "    9007199254740994.0,",
      "    0.001,",
      "    1.2345678901234568e-05,",
      "    2.1752541909165067e-16,",
      "    3.258681639963196e-16,",
      "    2.689102129451807e-16,",
      "    5.684341886080802e-14,",
      "    1e+23,",
      "    7.291122019556398e-304,",
      "    5.986310706507379e+51,",
      "    5.684341886080801e-14,",
      "    5.684341886080803e-14,",
      "    1e+23,",
      "    8.41e+21,",
      "    0.9000000000000001,",
      "    5.992310449541053e+307,",
      "    4.9e-05,",
      "    17636684.14285714,",
      "    4503599627370497.0,",
      "    9999999999999998.0,",
      "    0.0001,",
      "    9.999999999999999e-05",
      "  ]",
      "}"
    }, "\n"];
    json = AIMDiracSCF`aimDiracSCFReceiptJSON[obj];
    assertTrue[json === expected, "the JSON text differs from the text of json.dumps at " <> firstDifference[json, expected]];
    (* the doubles read back to the same doubles *)
    back = ImportString[json, "RawJSON"];
    assertTrue[AssociationQ[back] && Length[back["z"]] === Length[zValues] && AllTrue[Transpose[{back["z"], zValues}], Abs[N[#[[1]]] - #[[2]]] == 0. &],
      "the doubles read back exactly"];
    assertTrue[back["a"] === text, "the string with every escape reads back"]];
  cleanup[];
  Print["PASS: receipt"];
  Exit[0]];

(* ------------------------------------------------------------------------------------------------------------ *)
(* Fixtures for the cases that run the verifier: one atom, one electronic and one positronic Kramers pair          *)
(* ------------------------------------------------------------------------------------------------------------ *)

(* a real as Fortran E format with 17 significant digits, so that the reader meets what DIRAC writes *)
sci[x_] := Module[{v = N[x], q, k, m, s},
  If[v == 0., Return[" 0.0000000000000000E+00", Module]];
  q = SetPrecision[Abs[v], Infinity];
  k = Floor[Log[10, N[q, 30]]];
  m = Round[q 10^(16 - k)];
  If[m >= 10^17, k++; m = Round[q 10^(16 - k)]];
  If[m < 10^16, k--; m = Round[q 10^(16 - k)]];
  s = IntegerString[m];
  StringJoin[If[v < 0., "-", " "], StringTake[s, 1], ".", StringTake[s, {2, 17}], "E", If[k < 0, "-", "+"], If[Abs[k] < 10, "0", ""] <> ToString[Abs[k]]]];
numbers[m_] := StringRiffle[sci /@ Flatten[m], " "];
rows[m_] := StringJoin[(StringRiffle[sci /@ #, " "] <> "\n") & /@ m];

bohrAngstrom = 0.529177210903;
atom = {0.125, -0.25, 0.5};
largeExponents = {3., 0.5};
largeContraction = {0.5, 0.25};
smallExponent = 2.;
cL = {0.5, -0.25, 0.125, 0.0625};
cS = {{0.25, 0., -0.125, 0.5}, {-0.125, 0.25, 0., 0.0625}, {0., 0.125, 0.25, -0.25}};
cLp = {0.1875, 0., 0., 0.25};
cSp = {{0., 0.0625, 0., 0.}, {0., 0., 0.125, 0.}, {0.25, 0., 0., 0.0625}};
orbitalsRaw = Flatten[Table[Which[a == 1, If[mo == 1, cL[[q]], cLp[[q]]], True, If[mo == 1, cS[[a - 1, q]], cSp[[a - 1, q]]]], {q, 4}, {mo, 2}, {a, 4}]];
wfxLarge = Table[largeContraction[[p]] cL[[q]], {p, 2}, {q, 4}];
wfxSmall = cS;
defaultDeck = {"**DIRAC", ".WAVE FUNCTION", "**WAVE FUNCTION", ".SCF", "*END OF"};
defaultMolecule = {"INTGRL", "Helium fixture", "C   1", "        2.    1", "He     0.0000   0.0000   0.0000", "FINISH"};
padded[lines_] := (StringPadRight[#, 100] &) /@ lines;

(* the datasets of the checkpoint, as a list of rules in the order of a DIRAC file *)
checkpointRules[o_Association] := Module[{deck = Lookup[o, "deck", defaultDeck], z = Lookup[o, "Z", 2.], occC1 = Lookup[o, "occC1", 1.]},
  {"/input/dirac_inp" -> padded[deck], "/input/molecule_inp" -> padded[defaultMolecule],
   "/input/molecule/geometry" -> (atom bohrAngstrom + 1.*^-9), "/input/molecule/nuc_charge" -> {z},
   "/input/aobasis/1/n_ao" -> {1}, "/input/aobasis/1/n_shells" -> {1}, "/input/aobasis/1/orbmom" -> {1}, "/input/aobasis/1/n_prim" -> {2},
   "/input/aobasis/1/n_cont" -> {1}, "/input/aobasis/1/center" -> atom, "/input/aobasis/1/exponents" -> largeExponents,
   "/input/aobasis/1/contractions" -> largeContraction,
   "/input/aobasis/2/n_ao" -> {3}, "/input/aobasis/2/n_shells" -> {1}, "/input/aobasis/2/orbmom" -> {2}, "/input/aobasis/2/n_prim" -> {1},
   "/input/aobasis/2/n_cont" -> {1}, "/input/aobasis/2/center" -> atom, "/input/aobasis/2/exponents" -> {smallExponent},
   "/input/aobasis/2/contractions" -> {1.},
   "/result/symmetry/maxopr" -> {0}, "/result/execution/status" -> {2}, "/result/wavefunctions/scf/energy" -> {-2.875},
   "/result/wavefunctions/scf/mobasis/n_mo" -> {2}, "/result/wavefunctions/scf/mobasis/n_po" -> {1}, "/result/wavefunctions/scf/mobasis/n_fsym" -> {1},
   "/result/wavefunctions/scf/mobasis/orbitals_C1" -> orbitalsRaw, "/result/wavefunctions/scf/mobasis/occupations_C1" -> {occC1, 0.},
   "/result/wavefunctions/scf/mobasis/eigenvalues_C1" -> {-0.875, 1.5}, "/result/wavefunctions/scf/mobasis/shell_id_C1" -> {1, -2},
   "/result/wavefunctions/scf/mobasis/mo_index_C1" -> {1, 2}}];

setRule[rules_List, path_String, value_] := rules /. (path -> _) -> (path -> value);
dropRule[rules_List, prefix_String] := Select[rules, !StringStartsQ[#[[1]], prefix] &];

wfxText[o_Association] := Module[
  {d = Join[<|"hamiltonian" -> "4C-DC", "mode" -> "KR", "electrons" -> 2, "Z" -> 2., "atomicNumber" -> 2, "coords" -> atom,
     "exponents" -> largeExponents, "ensembleEnergy" -> -2.875, "pairEnergy" -> -0.875, "pairOccupation" -> 2., "large" -> wfxLarge,
     "small" -> wfxSmall, "extra" -> ""|>, o]},
  StringJoin[
    "<Title>\n DIRAC 4C-DHF (4C-DC) PGA-WFX-2.0 Expanded Wavefunction\n</Title>\n",
    "<Number of Nuclei>\n 1\n</Number of Nuclei>\n",
    "<Number of Electrons>\n ", ToString[d["electrons"]], "\n</Number of Electrons>\n",
    "<Net Charge>\n 0.000000000000000E+00\n</Net Charge>\n",
    "<Atomic Numbers>\n ", ToString[d["atomicNumber"]], "\n</Atomic Numbers>\n",
    "<Nuclear Charges>\n ", sci[d["Z"]], "\n</Nuclear Charges>\n",
    "<Nuclear Cartesian Coordinates>\n ", numbers[d["coords"]], "\n</Nuclear Cartesian Coordinates>\n",
    "<Number of Primitives>\n ", ToString[Length[d["exponents"]]], "\n</Number of Primitives>\n",
    "<Primitive Centers>\n ", StringRiffle[ConstantArray["1", Length[d["exponents"]]], " "], "\n</Primitive Centers>\n",
    "<Primitive Types>\n ", StringRiffle[ConstantArray["1", Length[d["exponents"]]], " "], "\n</Primitive Types>\n",
    "<Primitive Exponents>\n ", numbers[d["exponents"]], "\n</Primitive Exponents>\n",
    "<State Ensemble Metadata>\n 1\n 1  2  1   ", sci[1.], "  ", sci[d["ensembleEnergy"]], "  4C-DHF_GS\n</State Ensemble Metadata>\n",
    "<State Specific 1-RDMs>\n<RDM Block>\n 1  CI_UNRELAXED\n  ", numbers[{d["pairOccupation"]}], "\n</RDM Block>\n</State Specific 1-RDMs>\n",
    "<Relativistic 4c and X2C Spinor Blocks>\n",
    "<Relativistic Hamiltonian>\n ", d["hamiltonian"], "   1.370359991770000E+02\n</Relativistic Hamiltonian>\n",
    "<Kramers Symmetry Mode>\n ", d["mode"], "\n</Kramers Symmetry Mode>\n",
    "<Small Component Primitive Count>\n 3\n</Small Component Primitive Count>\n",
    "<Small Component Primitive Centers>\n 1 1 1\n</Small Component Primitive Centers>\n",
    "<Small Component Primitive Types>\n 2 3 4\n</Small Component Primitive Types>\n",
    "<Small Component Primitive Exponents>\n ", numbers[ConstantArray[smallExponent, 3]], "\n</Small Component Primitive Exponents>\n",
    "<Kramers Spinor Count>\n 2\n</Kramers Spinor Count>\n",
    "<Kramers Pair Spinor Count>\n 1\n</Kramers Pair Spinor Count>\n",
    "<Kramers Spinor Quaternion Coefficients>\n<Kramers Pair>\n 1  ", sci[d["pairEnergy"]], "  ", sci[d["pairOccupation"]], "  -1\n",
    "<Large Quaternion Q0 Q1 Q2 Q3>\n", rows[d["large"]], "</Large Quaternion Q0 Q1 Q2 Q3>\n",
    "<Small Quaternion Q0 Q1 Q2 Q3>\n", rows[d["small"]], "</Small Quaternion Q0 Q1 Q2 Q3>\n",
    "</Kramers Pair>\n</Kramers Spinor Quaternion Coefficients>\n",
    "</Relativistic 4c and X2C Spinor Blocks>\n", d["extra"]]];

fixtureCount = 0;

(* A file with its bytes edited: f takes the list of the bytes and gives the new list. *)
patchFile[path_String, f_] := Module[{bytes = Import[path, "Byte"], stream},
  stream = OpenWrite[path, BinaryFormat -> True];
  BinaryWrite[stream, f[bytes], "Byte"];
  Close[stream]];
(* the edit that replaces the first occurrence of one run of bytes by another; the run must be there *)
replaceBytes[pattern_List, new_List][bytes_List] := Module[{pos = SequencePosition[bytes, pattern, 1]},
  assertTrue[pos =!= {}, "the bytes to edit are in the file: " <> ToString[FromCharacterCode[pattern]]];
  Join[Take[bytes, pos[[1, 1]] - 1], new, Drop[bytes, pos[[1, 2]]]]];
(* the edit that makes the first byte of a text FF, which no UTF-8 text holds *)
badFirstByte[str_String] := replaceBytes[ToCharacterCode[str], Prepend[Rest[ToCharacterCode[str]], 255]];
(* the edit of a WFX text that sets the content of one block *)
setBlock[tag_String, content_String] := Function[t, StringReplace[t, RegularExpression["(?s)<" <> tag <> ">.*?</" <> tag <> ">"] ->
  "<" <> tag <> ">\n" <> content <> "\n</" <> tag <> ">"]];

(* Writes the fixture files and returns their paths and digests. Options: "deck", "Z", "occC1" (the checkpoint), "ckEdit" (a
   function on the list of dataset rules), "wfx" (an association for wfxText), "wfxTextEdit" (a function on the text),
   "capture" (an association merged into the capture result), "output" (the text of a native DIRAC output, or None); and the
   edits of the written files: "ckBytes", "wfxBytes", "inputBytes", "moleculeBytes", "outputBytes" (functions on the bytes),
   "inputText" and "moleculeText" (the text of the supplied files) and "captureText" (the text of the capture result). *)
makeFixture[o_Association : <||>] := Module[
  {dir, ck, wfx, inp, mol, cap, rules, deck = Lookup[o, "deck", defaultDeck], captureData, outPath = None, text},
  fixtureCount++;
  dir = FileNameJoin[{fixtureDir, "f" <> ToString[fixtureCount]}];
  CreateDirectory[dir];
  rules = Lookup[o, "ckEdit", Identity][checkpointRules[o]];
  ck = FileNameJoin[{dir, "checkpoint.h5"}];
  Export[ck, rules, "HDF5"];
  assertTrue[FileExistsQ[ck], "write the HDF5 fixture"];
  If[KeyExistsQ[o, "ckBytes"], patchFile[ck, o["ckBytes"]]];
  wfx = FileNameJoin[{dir, "reference.wfx"}];
  text = Lookup[o, "wfxTextEdit", Identity][wfxText[Lookup[o, "wfx", <||>]]];
  Export[wfx, text, "Text", CharacterEncoding -> "UTF-8"];
  If[KeyExistsQ[o, "wfxBytes"], patchFile[wfx, o["wfxBytes"]]];
  inp = FileNameJoin[{dir, "reference.inp"}];
  Export[inp, Lookup[o, "inputText", StringRiffle[Lookup[o, "inputLines", deck], "\n"] <> "\n"], "Text", CharacterEncoding -> "UTF-8"];
  If[KeyExistsQ[o, "inputBytes"], patchFile[inp, o["inputBytes"]]];
  mol = FileNameJoin[{dir, "reference.mol"}];
  Export[mol, Lookup[o, "moleculeText", StringRiffle[defaultMolecule, "\n"] <> "\n"], "Text", CharacterEncoding -> "UTF-8"];
  If[KeyExistsQ[o, "moleculeBytes"], patchFile[mol, o["moleculeBytes"]]];
  If[StringQ[Lookup[o, "output", None]],
    outPath = FileNameJoin[{dir, "dirac.out"}];
    Export[outPath, o["output"], "Text", CharacterEncoding -> "UTF-8"];
    If[KeyExistsQ[o, "outputBytes"], patchFile[outPath, o["outputBytes"]]]];
  captureData = <|"status" -> "complete_wfx_object_captured", "returncode" -> 0, "wfx" -> {<|"sha256" -> AIMDirac`aimDiracDigest[wfx]|>},
    "output_checkpoint_lineage" -> <|"after_invocation" -> <|"sha256" -> AIMDirac`aimDiracDigest[ck]|>|>|>;
  If[outPath =!= None,
    With[{h = AIMDirac`aimDiracDigest[outPath]},
      captureData = Join[captureData, <|"output_artifacts_sha256" -> <|"dirac.out" -> h|>, "native_output_path" -> "dirac.out",
        "native_output_provenance" -> <|"status" -> "captured", "path" -> "dirac.out", "sha256" -> h|>, "files" -> {"dirac.out", "reference.wfx"}|>]]];
  captureData = Join[captureData, Lookup[o, "capture", <||>]];
  cap = FileNameJoin[{dir, "result.json"}];
  If[StringQ[Lookup[o, "captureText", None]], Export[cap, o["captureText"], "Text"], Export[cap, captureData, "RawJSON"]];
  <|"dir" -> dir, "checkpoint" -> ck, "wfx" -> wfx, "input" -> inp, "molecule" -> mol, "capture" -> cap, "output" -> outPath,
    "ckHash" -> AIMDirac`aimDiracDigest[ck], "wfxHash" -> AIMDirac`aimDiracDigest[wfx]|>];

runVerify[fx_Association, extra___Rule] := AIMDiracSCF`aimDiracSCFVerify[fx["checkpoint"], fx["wfx"], fx["input"], fx["molecule"],
  extra, "C" -> useC, "VerifierScript" -> FileNameJoin[{srcDir, "wolfram", "verifiers", "VerifyDiracSCFReference.wls"}]];
runPlain[fx_Association] := runVerify[fx, "CaptureResult" -> fx["capture"], "ExpectedCheckpointSHA256" -> fx["ckHash"], "ExpectedWFXSHA256" -> fx["wfxHash"]];

expectRefusal[label_String, r_, verdict_String, name_String, messageStart_String] := (
  assertTrue[AssociationQ[r], label <> ": the verifier must return an association, not " <> ToString[r, InputForm]];
  assertTrue[r["verdict"] === verdict && r["verdict_strict"] === verdict && !KeyExistsQ[r, "receipt"],
    label <> ": verdict " <> ToString[r["verdict"]] <> ", expected " <> verdict <> " and no receipt; message " <> ToString[r["message"]]];
  assertTrue[StringStartsQ[r["message"], messageStart],
    label <> ": message " <> ToString[r["message"], InputForm] <> ", expected one that starts " <> ToString[messageStart, InputForm]];
  assertTrue[Last[r["clauses"]]["name"] === name && Last[r["clauses"]]["status"] === Switch[verdict, "NOT-RUN", "not-run", "UNSUPPORTED", "unsupported", _, "fail"],
    label <> ": the failed clause must be " <> name <> ", not " <> ToString[Last[r["clauses"]]]]);

expectPass[label_String, r_] := assertTrue[AssociationQ[r] && r["verdict"] === "PASS", label <> ": " <> ToString[Lookup[r, {"verdict", "message"}], InputForm]];

(* the Gram matrix of a pair's coefficients, the spin-summed primitive 1-RDM of one pair of occupation n *)
dm[q_, n_] := n q . Transpose[q];

(* the receipt of the Python tool, key by key (the extension block of this verifier aside) *)
expectedKeys = <|
  "top" -> {"checks", "claim_scope", "identity", "schema", "sources", "verified", "verifier"},
  "identity" -> {"hamiltonian", "kramers_mode", "native_scf", "occupation_mode", "reference_kind", "root", "source_program", "symmetry", "wfx"},
  "native_scf" -> {"c1_mo_map_dataset", "dataset_sha256", "eigenvalue_dataset", "electron_count", "electron_kramers_pairs", "energy_dataset", "energy_hartree",
    "fractional_pair_occupations", "group", "large_basis_group", "native_c1_column_to_source_mo", "occupation_dataset", "occupation_mode", "orbital_dataset",
    "positronic_kramers_pairs_excluded", "small_basis_group"},
  "dataset_sha256" -> {"eigenvalues_C1_sha256", "mo_index_C1_sha256", "occupations_C1_sha256", "orbitals_C1_sha256"},
  "wfx" -> {"container_density_kind", "ensemble_label", "ensemble_row_raw", "ordinal", "path", "sha256", "title"},
  "sources" -> {"basis_helper", "capture_result", "checkpoint", "input", "molecule"},
  "capture_result" -> {"artifacts", "capture_status", "checkpoint_digest_bound", "path", "sha256", "wfx_digest_bound"},
  "checks" -> {"container_tag_interpretation", "density_probe_count", "embedded_input_and_molecule_match", "geometry_abs_difference_bohr", "hamiltonian_picture",
    "kramers_phase_rdm_invariance_large", "kramers_phase_rdm_invariance_small", "native_to_wfx_large_primitive_1rdm", "native_to_wfx_pair_eigenvalues",
    "native_to_wfx_pair_occupations", "native_to_wfx_small_primitive_1rdm", "native_to_wfx_total_density_probes", "native_wfx_energy_abs_difference_hartree"}|>;
expectedKeys = Map[Sort, expectedKeys];
sortedKeys[a_Association] := Sort[Keys[a]];

(* the SHA-256 of the four native datasets of the fixture, as the Python tool hashes them (little-endian float64 and int64 bytes) *)
datasetHashes = <|"orbitals_C1_sha256" -> "96998fcff66293121f0477b54f9853cf563481766e59d44739b7cb45f1babc5d",
  "occupations_C1_sha256" -> "3239b05c38b825ebb79f103172438292a22a0951351a6b81be1df5d44776cc65",
  "eigenvalues_C1_sha256" -> "754a99e0662c66c4968a74725747e03bd0ed5aab8cc5d96547ee09b7aa09995b",
  "mo_index_C1_sha256" -> "0c730b69905c5ef7a4ca5269f72365400bde2dd2c04eaf9bbb3d1c4a265a0131"|>;

(* ------------------------------------------------------------------------------------------------------------ *)
(* Case verify                                                                                                  *)
(* ------------------------------------------------------------------------------------------------------------ *)

If[testCase === "verify",
  Module[{fx = makeFixture[], r, rec, ns, c, json, back},
    r = runPlain[fx];
    assertTrue[AssociationQ[r] && r["verdict"] === "PASS" && r["verdict_strict"] === "PASS" && r["message"] === "",
      "a consistent reference passes: " <> ToString[Lookup[r, {"verdict", "message"}], InputForm]];
    assertTrue[AllTrue[r["clauses"], #["status"] === "pass" &] && MemberQ[r["clauses"][[All, "name"]], "numerical_check"], "every clause passes"];
    rec = r["receipt"];
    assertTrue[sortedKeys[KeyDrop[rec, "aim_wolfram"]] === expectedKeys["top"], "top-level keys: " <> ToString[sortedKeys[rec]]];
    assertTrue[rec["schema"] === "dirac.scf-native-wfx-verification.v2" && rec["verified"] === True &&
      rec["claim_scope"] === "ordinary DIRAC SCF reference; no resolved COSCI root is asserted", "schema, verified and claim scope"];
    assertTrue[sortedKeys[rec["identity"]] === expectedKeys["identity"] && sortedKeys[rec["identity"]["native_scf"]] === expectedKeys["native_scf"] &&
      sortedKeys[rec["identity"]["native_scf"]["dataset_sha256"]] === expectedKeys["dataset_sha256"] && sortedKeys[rec["identity"]["wfx"]] === expectedKeys["wfx"],
      "identity keys"];
    assertTrue[sortedKeys[rec["sources"]] === expectedKeys["sources"] && sortedKeys[rec["sources"]["capture_result"]] === expectedKeys["capture_result"] &&
      sortedKeys[rec["checks"]] === expectedKeys["checks"], "sources and checks keys"];
    assertTrue[Sort[Keys[rec["verifier"]]] === {"basename", "schema", "sha256"} && rec["verifier"]["schema"] === "aim.dirac-scf-native-wfx-verifier.v1" &&
      StringStartsQ[rec["verifier"]["basename"], "VerifyDiracSCFReference.wls+AIMDiracSCF.wl+AIMDirac.wl"], "the verifier record names the script and the packages"];
    assertTrue[rec["verifier"]["sha256"] === IntegerString[Hash[ByteArray[Join @@ (Import[#, "Byte"] & /@ {FileNameJoin[{srcDir, "wolfram", "verifiers", "VerifyDiracSCFReference.wls"}],
        FileNameJoin[{srcDir, "wolfram", "AIMDiracSCF.wl"}], FileNameJoin[{srcDir, "wolfram", "AIMDirac.wl"}]})], "SHA256"], 16, 64],
      "the verifier digest is that of the three files concatenated in the order named"];
    assertTrue[rec["sources"]["basis_helper"]["sha256"] === AIMDirac`aimDiracDigest[FileNameJoin[{srcDir, "wolfram", "AIMDiracSCF.wl"}]] &&
      FileNameTake[rec["sources"]["basis_helper"]["path"]] === "AIMDiracSCF.wl", "the basis helper is the package"];

    (* the identity of the native reference: counts, the energy, the map, the occupation mode, and the four hashes *)
    ns = rec["identity"]["native_scf"];
    assertTrue[ns["electron_count"] === 2 && ns["electron_kramers_pairs"] === 1 && ns["positronic_kramers_pairs_excluded"] === 1 &&
      ns["energy_hartree"] === -2.875 && ns["native_c1_column_to_source_mo"] === {1, 2} && ns["fractional_pair_occupations"] === {} &&
      ns["occupation_mode"] === "closed_or_integer_occupation" && rec["identity"]["occupation_mode"] === "closed_or_integer_occupation" &&
      ns["large_basis_group"] === "/input/aobasis/1" && ns["small_basis_group"] === "/input/aobasis/2" && ns["group"] === "/result/wavefunctions/scf" &&
      ns["energy_dataset"] === "/result/wavefunctions/scf/energy" && ns["orbital_dataset"] === "result/wavefunctions/scf/mobasis/orbitals_C1",
      "native identity: " <> ToString[KeyDrop[ns, "dataset_sha256"], InputForm]];
    assertTrue[ns["dataset_sha256"] === datasetHashes, "the SHA-256 of the four native datasets, against the bytes the Python tool hashes: " <> ToString[ns["dataset_sha256"]]];
    assertTrue[rec["identity"]["reference_kind"] === "SCF_REFERENCE" && rec["identity"]["source_program"] === "DIRAC_SCF" && rec["identity"]["root"] === Null &&
      rec["identity"]["symmetry"] === Null && rec["identity"]["hamiltonian"] === "4C-DC" && rec["identity"]["kramers_mode"] === "KR", "reference kind and Hamiltonian"];
    assertTrue[rec["identity"]["wfx"]["sha256"] === fx["wfxHash"] && rec["identity"]["wfx"]["ordinal"] === 1 && rec["identity"]["wfx"]["container_density_kind"] === "CI_UNRELAXED" &&
      rec["identity"]["wfx"]["ensemble_label"] === "4C-DHF_GS" && Length[rec["identity"]["wfx"]["ensemble_row_raw"]] === 6 &&
      StringStartsQ[rec["identity"]["wfx"]["title"], "DIRAC 4C-DHF"], "WFX identity"];
    assertTrue[rec["sources"]["checkpoint"]["sha256"] === fx["ckHash"] && rec["sources"]["capture_result"]["checkpoint_digest_bound"] === True &&
      rec["sources"]["capture_result"]["wfx_digest_bound"] === True && rec["sources"]["capture_result"]["capture_status"] === "complete_wfx_object_captured" &&
      rec["sources"]["input"]["sha256"] === AIMDirac`aimDiracDigest[fx["input"]] && rec["sources"]["molecule"]["sha256"] === AIMDirac`aimDiracDigest[fx["molecule"]],
      "sources and the capture binding"];

    (* the checks: the fixture's two sides are the same numbers, so every difference is zero; the density at 68 probe points *)
    c = rec["checks"];
    assertTrue[c["density_probe_count"] === 68 && c["hamiltonian_picture"] === "4C-DC without picture change" && c["embedded_input_and_molecule_match"] === True,
      "probe count and picture"];
    assertTrue[c["native_to_wfx_pair_occupations"]["max_scaled_difference"] === 0. && c["native_to_wfx_pair_eigenvalues"]["max_scaled_difference"] === 0. &&
      c["native_to_wfx_large_primitive_1rdm"]["max_abs_difference"] === 0. && c["native_to_wfx_small_primitive_1rdm"]["relative_frobenius_difference"] === 0. &&
      c["native_to_wfx_total_density_probes"]["max_abs_difference"] === 0. && c["native_wfx_energy_abs_difference_hartree"] === 0. &&
      c["geometry_abs_difference_bohr"] === 0., "identical sides give zero differences"];
    assertTrue[c["native_to_wfx_pair_occupations"]["atol"] === 1.*^-13 && c["native_to_wfx_pair_eigenvalues"]["rtol"] === 1.*^-12 &&
      c["native_to_wfx_large_primitive_1rdm"]["relative_tolerance"] === 1.*^-12 && c["native_to_wfx_total_density_probes"]["atol"] === 2.*^-10 &&
      c["native_to_wfx_total_density_probes"]["rtol"] === 2.*^-11, "the published bounds are recorded"];
    (* the phase-gauge records are computed: the rotated WFX against the WFX, by the same check *)
    assertTrue[c["kramers_phase_rdm_invariance_large"]["relative_frobenius_difference"] <= 1.*^-15 &&
      c["kramers_phase_rdm_invariance_small"]["relative_frobenius_difference"] <= 1.*^-15 && c["kramers_phase_rdm_invariance_large"]["relative_tolerance"] === 1.*^-12,
      "phase-gauge invariance: " <> ToString[{c["kramers_phase_rdm_invariance_large"], c["kramers_phase_rdm_invariance_small"]}]];

    (* the extension block and the agreement of the two stacks *)
    assertTrue[AssociationQ[rec["aim_wolfram"]] && rec["aim_wolfram"]["native_wolfram_agrees_with_c"]["ok"] === True &&
      (!useC || (rec["aim_wolfram"]["library"]["loaded"] === True && StringLength[rec["aim_wolfram"]["library"]["sha256"]] === 64)),
      "the native Wolfram check agrees with libaim"];
    assertTrue[Sort[Keys[rec["aim_wolfram"]["verifier_files"]]] === Sort[{"AIMDirac.wl", "AIMDiracSCF.wl", "VerifyDiracSCFReference.wls"}],
      "the files that made the receipt: " <> ToString[Keys[rec["aim_wolfram"]["verifier_files"]], InputForm]];

    (* the JSON text: sorted keys, two-space indent, reals that read back to the same double *)
    json = AIMDiracSCF`aimDiracSCFReceiptJSON[rec];
    assertTrue[StringStartsQ[json, "{\n  \"aim_wolfram\": {\n    \"library\": {\n      \"loaded\": true,\n"] &&
      StringContainsQ[json, "\n  \"checks\": {\n    \"container_tag_interpretation\": \"CI_UNRELAXED is the WFX container tag; native source is SCF, not a COSCI root\",\n"],
      "the JSON begins as json.dumps(indent=2, sort_keys=True) would: " <> StringTake[json, 160]];
    assertTrue[StringContainsQ[json, "\n      \"fractional_pair_occupations\": [],\n"] && StringContainsQ[json, "\"root\": null,\n"] && StringContainsQ[json, "\"verified\": true"] &&
      StringContainsQ[json, "\"energy_hartree\": -2.875,\n"] && StringContainsQ[json, "\"native_c1_column_to_source_mo\": [\n        1,\n        2\n      ],\n"],
      "empty lists, null, true, a real, and a list of integers"];
    back = ImportString[json, "RawJSON"];
    assertTrue[AssociationQ[back] && back["identity"]["native_scf"]["energy_hartree"] === -2.875 && back["identity"]["native_scf"]["native_c1_column_to_source_mo"] === {1, 2} &&
      back["checks"]["density_probe_count"] === 68 && back["schema"] === rec["schema"], "the JSON reads back"];
    assertTrue[Max[Abs[N[back["checks"]["native_to_wfx_pair_eigenvalues"]["rtol"]] - 1.*^-12]] == 0. &&
      N[back["identity"]["native_scf"]["energy_hartree"]] - rec["identity"]["native_scf"]["energy_hartree"] == 0., "doubles read back exactly"];
    Module[{path = FileNameJoin[{fixtureDir, "receipt.json"}]},
      assertTrue[AIMDiracSCF`aimDiracSCFWriteReceipt[path, rec] === path && StringEndsQ[StringTrim[Import[path, "Text"], "\n"], "}"], "the receipt is written"]];

    (* the receipt without a capture result: the field is null, nothing else changes *)
    Module[{noCapture = runVerify[fx]},
      assertTrue[noCapture["verdict"] === "PASS" && noCapture["receipt"]["sources"]["capture_result"] === Null, "no capture result: null"]]];

  (* the agreement of the two stacks: integers exactly, reals within 1e-10 or the floor of their field, the absolute density
     difference not at all, the scaled density difference within a thousandth *)
  Module[{ag = AIMDiracSCF`Private`reportAgreement, base, with},
    base = <|"n_pairs" -> 3, "occupations_match" -> 1, "large_max_abs" -> 1.*^-11, "large_relative_frobenius" -> 1.*^-16,
      "density_max_abs" -> 1.*^-12, "density_max_scaled" -> 5.*^-6, "wfx_electrons" -> 6.|>;
    with[changes_Association] := ag[base, Join[base, changes], <|"large_max_abs" -> 1.*^-6|>];
    assertTrue[ag[base, base]["ok"] === True, "equal reports agree"];
    assertTrue[with[<|"occupations_match" -> 0|>]["fields_differing"] === {"occupations_match"}, "a verdict that differs is a disagreement"];
    assertTrue[with[<|"large_max_abs" -> 5.*^-7|>]["ok"] === True, "a difference below the floor of its field agrees"];
    assertTrue[with[<|"large_max_abs" -> 2.*^-6|>]["fields_differing"] === {"large_max_abs"}, "a difference above the floor does not"];
    assertTrue[with[<|"large_relative_frobenius" -> 1.*^-9|>]["fields_differing"] === {"large_relative_frobenius"}, "a field without a floor is held to 1e-10"];
    assertTrue[with[<|"density_max_abs" -> 1.|>]["ok"] === True, "the absolute density difference is not compared"];
    assertTrue[with[<|"density_max_scaled" -> 5.*^-6 + 5.*^-4|>]["ok"] === True &&
      with[<|"density_max_scaled" -> 5.*^-6 + 2.*^-3|>]["fields_differing"] === {"density_max_scaled"}, "the scaled density difference: a thousandth"];
    assertTrue[with[<|"wfx_electrons" -> 6. + 1.*^-8|>]["fields_differing"] === {"wfx_electrons"}, "the other reals are held to 1e-10"];
    assertTrue[ag[base, <|"x" -> 1|>]["ok"] === False && ag[base, Missing["NotRun"]]["ok"] === False, "reports with other keys, or none, disagree"];
    (* the largest diagonal entry of D: two pairs of occupations 2 and 1, two primitives; D(1,1) = 2 + 9, D(2,2) = 2 4 + 4 *)
    assertTrue[AIMDiracSCF`Private`gramScale[{2., 1.}, {{{1., 0., 0., 0.}, {0., 2., 0., 0.}}, {{0., 0., 3., 0.}, {1., 1., 1., 1.}}}] === 12.,
      "the largest diagonal entry of the 1-RDM"]];

  (* an open-shell reference: one half-filled pair of a hydrogen-like atom, the deck declares .OPEN SHELL *)
  Module[{fx, r, ns},
    fx = makeFixture[<|"deck" -> Append[defaultDeck, ".OPEN SHELL"], "Z" -> 1., "occC1" -> 0.5,
      "wfx" -> <|"electrons" -> 1, "Z" -> 1., "atomicNumber" -> 1, "pairOccupation" -> 1., "ensembleEnergy" -> -2.875|>|>];
    r = runPlain[fx];
    assertTrue[r["verdict"] === "PASS", "an open-shell reference passes: " <> ToString[Lookup[r, {"verdict", "message"}]]];
    ns = r["receipt"]["identity"]["native_scf"];
    assertTrue[r["receipt"]["identity"]["reference_kind"] === "SCF_AOC_REFERENCE" && ns["occupation_mode"] === "average_of_configuration" &&
      ns["fractional_pair_occupations"] === {1.} && r["receipt"]["identity"]["occupation_mode"] === "average_of_configuration", "average of configuration"]];
  (* DIRAC reads the first seven characters of a keyword (dirrdn.F: '.OPEN S'), so ".OPEN SHEL", as in the deck of case 2ba2be52, is the
     open-shell directive as well *)
  Module[{r},
    r = runPlain[makeFixture[<|"deck" -> Append[defaultDeck, ".OPEN SHEL"], "Z" -> 1., "occC1" -> 0.5,
      "wfx" -> <|"electrons" -> 1, "Z" -> 1., "atomicNumber" -> 1, "pairOccupation" -> 1., "ensembleEnergy" -> -2.875|>|>]];
    assertTrue[r["verdict"] === "PASS" && r["receipt"]["identity"]["reference_kind"] === "SCF_AOC_REFERENCE" &&
      r["receipt"]["identity"]["occupation_mode"] === "average_of_configuration", "the abbreviated directive .OPEN SHEL is an open-shell reference"]];
  cleanup[];
  Print["PASS: verify"];
  Exit[0]];

(* ------------------------------------------------------------------------------------------------------------ *)
(* Case refusals                                                                                                *)
(* ------------------------------------------------------------------------------------------------------------ *)

If[testCase === "refusals",
  Module[{fx, r, dBefore, dAfter, wl, ql2},
    (* a file that is not there *)
    fx = makeFixture[];
    DeleteFile[fx["wfx"]];
    expectRefusal["missing WFX", runPlain[fx], "NOT-RUN", "input_files_present", "cannot read "];
    fx = makeFixture[];
    expectRefusal["missing capture result", runVerify[fx, "CaptureResult" -> FileNameJoin[{fx["dir"], "absent.json"}]], "NOT-RUN", "input_files_present", "cannot read "];

    (* the digests of the sources *)
    fx = makeFixture[];
    expectRefusal["checkpoint digest", runVerify[fx, "ExpectedCheckpointSHA256" -> StringRepeat["0", 64]], "FAIL", "source_digests", "checkpoint digest differs from the requested exact source digest"];
    expectRefusal["WFX digest", runVerify[fx, "ExpectedWFXSHA256" -> StringRepeat["0", 64]], "FAIL", "source_digests", "WFX digest differs from the requested exact source digest"];
    expectRefusal["capture result for another checkpoint", runVerify[makeFixture[<|"capture" -> <|"output_checkpoint_lineage" -> <|"after_invocation" -> <|"sha256" -> StringRepeat["a", 64]|>|>|>|>],
      "CaptureResult" -> FileNameJoin[{fixtureDir, "f" <> ToString[fixtureCount], "result.json"}]], "FAIL", "capture_binding", "checkpoint digest does not match its capture result"];
    expectRefusal["capture result for another WFX", runVerify[makeFixture[<|"capture" -> <|"wfx" -> {<|"sha256" -> StringRepeat["b", 64]|>}|>|>],
      "CaptureResult" -> FileNameJoin[{fixtureDir, "f" <> ToString[fixtureCount], "result.json"}]], "FAIL", "capture_binding", "WFX digest does not match its capture result"];

    (* the WFX container, the Hamiltonian first *)
    expectRefusal["X2C file", runPlain[makeFixture[<|"wfx" -> <|"hamiltonian" -> "2C-X2C"|>|>]], "UNSUPPORTED", "wfx_hamiltonian",
      "unsupported Hamiltonian/picture '2C-X2C'; requires native 4C-DC"];
    expectRefusal["Kramers mode", runPlain[makeFixture[<|"wfx" -> <|"mode" -> "KU"|>|>]], "UNSUPPORTED", "wfx_kramers_mode", "unsupported Kramers mode 'KU'; requires KR"];
    expectRefusal["a block twice", runPlain[makeFixture[<|"wfxTextEdit" -> (# <> "<Number of Nuclei>\n 1\n</Number of Nuclei>\n" &)|>]], "FAIL", "wfx_container",
      "WFX requires exactly one <Number of Nuclei> block"];
    expectRefusal["electron count against the charges", runPlain[makeFixture[<|"wfx" -> <|"electrons" -> 3|>|>]], "FAIL", "wfx_nuclei",
      "WFX electron count disagrees with nuclear charge and net charge"];
    expectRefusal["occupation out of range", runPlain[makeFixture[<|"wfx" -> <|"pairOccupation" -> 2.5|>|>]], "FAIL", "wfx_pairs",
      "WFX Kramers pair 1 has invalid ordinal or occupation"];
    expectRefusal["container kind", runPlain[makeFixture[<|"wfxTextEdit" -> (StringReplace[#, "CI_UNRELAXED" -> "ZVEC_RELAXED"] &)|>]], "FAIL", "wfx_container",
      "SCF WFX container must be ordinal 1 / CI_UNRELAXED"];
    expectRefusal["a correlated state", runPlain[makeFixture[<|"wfx" -> <|"extra" -> "<COSCI TRDM Density Provenance>\nstate_root 1\n</COSCI TRDM Density Provenance>\n"|>|>]],
      "FAIL", "wfx_container", "WFX contains a selected correlated spinor state, not a plain SCF reference"];

    (* the checkpoint *)
    expectRefusal["execution status", runPlain[makeFixture[<|"ckEdit" -> (setRule[#, "/result/execution/status", {1}] &)|>]], "FAIL", "checkpoint_execution_status",
      "checkpoint does not have successful DIRAC execution status"];
    expectRefusal["X2C picture change", runPlain[makeFixture[<|"ckEdit" -> (Append[#, "/result/x2c_pct/active" -> {1}] &)|>]], "UNSUPPORTED", "checkpoint_no_x2c",
      "unsupported X2C picture-change data"];
    expectRefusal["X2C MO basis", runPlain[makeFixture[<|"ckEdit" -> (Append[#, "/result/wavefunctions/scf/x2c_mobasis/n_mo" -> {2}] &)|>]], "UNSUPPORTED", "checkpoint_no_x2c",
      "unsupported X2C picture-change MO basis"];
    expectRefusal["no MO basis", runPlain[makeFixture[<|"ckEdit" -> (dropRule[#, "/result/wavefunctions/scf/mobasis"] &)|>]], "UNSUPPORTED", "checkpoint_scf_mobasis",
      "checkpoint lacks /result/wavefunctions/scf/mobasis"];
    expectRefusal["MO basis without a dataset", runPlain[makeFixture[<|"ckEdit" -> (dropRule[#, "/result/wavefunctions/scf/mobasis/n_mo"] &)|>]], "UNSUPPORTED", "native_mobasis",
      "native SCF mobasis lacks n_mo"];
    expectRefusal["no embedded input", runPlain[makeFixture[<|"ckEdit" -> (dropRule[#, "/input/dirac_inp"] &)|>]], "UNSUPPORTED", "embedded_input",
      "checkpoint lacks embedded DIRAC input and molecule"];
    expectRefusal["supplied input differs", runPlain[makeFixture[<|"inputLines" -> Append[defaultDeck, ".PRINT 2"]|>]], "FAIL", "embedded_input",
      "supplied input does not match embedded checkpoint input"];
    expectRefusal["positronic count too small", runPlain[makeFixture[<|"ckEdit" -> (setRule[#, "/result/wavefunctions/scf/mobasis/n_po", {0}] &)|>]], "FAIL", "native_orbitals",
      "native shell_id_C1 positronic mask disagrees with n_po"];
    expectRefusal["no electronic orbitals", runPlain[makeFixture[<|"ckEdit" -> (setRule[#, "/result/wavefunctions/scf/mobasis/n_po", {2}] &)|>]], "UNSUPPORTED", "native_orbitals",
      "unsupported native SCF C1 coefficient dimensions"];
    expectRefusal["occupation above 1", runPlain[makeFixture[<|"occC1" -> 1.5|>]], "FAIL", "native_orbitals", "native SCF occupations or eigenvalues are invalid"];
    expectRefusal["map not a permutation", runPlain[makeFixture[<|"ckEdit" -> (setRule[#, "/result/wavefunctions/scf/mobasis/mo_index_C1", {1, 1}] &)|>]], "FAIL", "native_orbitals",
      "native mo_index_C1 is not a 1-based permutation"];
    expectRefusal["occupations do not sum to the electron count", runPlain[makeFixture[<|"occC1" -> 0.75|>]], "FAIL", "native_orbitals",
      "native Kramers occupations do not sum to the WFX electron count"];
    expectRefusal["geometry not at a center", runPlain[makeFixture[<|"ckEdit" -> (setRule[#, "/input/molecule/geometry", atom bohrAngstrom + 1.*^-3] &)|>]], "UNSUPPORTED", "native_geometry",
      "unsupported geometry/basis-center alignment"];
    expectRefusal["atomic number", runPlain[makeFixture[<|"wfx" -> <|"atomicNumber" -> 3|>|>]], "FAIL", "native_geometry", "native and WFX atomic numbers differ"];
    expectRefusal["WFX coordinates", runPlain[makeFixture[<|"wfx" -> <|"coords" -> atom + {1.*^-6, 0., 0.}|>|>]], "FAIL", "native_geometry", "native and WFX nuclear coordinates differ"];
    expectRefusal["WFX primitive exponents", runPlain[makeFixture[<|"wfx" -> <|"exponents" -> {3., 0.500001}|>|>]], "FAIL", "basis_matches_wfx",
      "WFX large exponents differ from the checkpoint basis"];
    expectRefusal["ensemble energy", runPlain[makeFixture[<|"wfx" -> <|"ensembleEnergy" -> -2.875001|>|>]], "FAIL", "native_energy",
      "WFX ensemble energy differs from the native SCF energy"];

    (* the numerical stages, each with the difference that the perturbation makes, worked out here from the arrays *)
    r = runPlain[makeFixture[<|"wfx" -> <|"pairOccupation" -> 2. - 1.*^-9|>|>]];
    expectRefusal["pair occupation", r, "FAIL", "pair_occupations", "WFX pair occupations differ from native SCF occupations"];
    assertTrue[closeTo[r["numbers"]["occupation_max_abs"], 1.*^-9, 1.*^-15] && r["numbers"]["occupation_max_scaled"] > 1., "the occupation difference is 1e-9 and scaled above 1: " <> ToString[r["numbers"]]];
    r = runPlain[makeFixture[<|"wfx" -> <|"pairEnergy" -> -0.875 + 2.^-23|>|>]];
    expectRefusal["pair energy", r, "FAIL", "pair_eigenvalues", "WFX pair eigenvalues differ from native SCF eigenvalues"];
    assertTrue[closeTo[r["numbers"]["energy_max_abs"], 2.^-23, 1.*^-15], "the energy difference is 2^-23"];

    (* one coefficient of the large block changed by 2^-10: the change of the 1-RDM is worked out from the Gram matrix *)
    wl = wfxLarge; wl[[1, 1]] += 2.^-10;
    r = runPlain[makeFixture[<|"wfx" -> <|"large" -> wl|>|>]];
    expectRefusal["perturbed large coefficient", r, "FAIL", "primitive_1rdm", "WFX large/small primitive 1-RDMs differ from the native checkpoint"];
    dBefore = dm[wfxLarge, 2.]; dAfter = dm[wl, 2.];
    assertTrue[closeTo[r["numbers"]["large_max_abs"], Max[Abs[dAfter - dBefore]], 1.*^-13] &&
      closeTo[r["numbers"]["large_relative_frobenius"], Norm[dAfter - dBefore, "Frobenius"]/Max[1., Norm[dAfter, "Frobenius"], Norm[dBefore, "Frobenius"]], 1.*^-13] &&
      r["numbers"]["small_max_abs"] === 0., "the 1-RDM difference of a perturbed coefficient, from the Gram matrix: " <> ToString[r["numbers"]]];
    ql2 = wfxSmall; ql2[[3, 4]] -= 2.^-12;
    r = runPlain[makeFixture[<|"wfx" -> <|"small" -> ql2|>|>]];
    expectRefusal["perturbed small coefficient", r, "FAIL", "primitive_1rdm", "WFX large/small primitive 1-RDMs differ from the native checkpoint"];
    assertTrue[r["numbers"]["small_max_abs"] > 0. && r["numbers"]["large_max_abs"] === 0., "only the small block differs"];
    (* the same perturbation in the native orbitals instead: the checkpoint's coefficient of the large AO, component 1 *)
    r = runPlain[makeFixture[<|"ckEdit" -> (setRule[#, "/result/wavefunctions/scf/mobasis/orbitals_C1", ReplacePart[orbitalsRaw, 1 -> orbitalsRaw[[1]] + 2.^-10]] &)|>]];
    expectRefusal["perturbed native coefficient", r, "FAIL", "primitive_1rdm", "WFX large/small primitive 1-RDMs differ from the native checkpoint"];

    (* the reference type: a .DFT directive needs the typed path *)
    expectRefusal[".DFT without a native output", runPlain[makeFixture[<|"deck" -> Join[defaultDeck, {".DFT", " PBE"}]|>]], "UNSUPPORTED", "reference_type",
      "explicit DFT input requires --ks-pbe-native-output; generic SCF identity is unsupported"];
    expectRefusal["B3LYP", runPlain[makeFixture[<|"deck" -> Join[defaultDeck, {".DFT", " B3LYP"}]|>]], "UNSUPPORTED", "reference_type",
      "unsupported DIRAC DFT functional 'B3LYP'; only PBE is supported"];
    expectRefusal["a native output for a plain deck", runVerify[makeFixture[<|"output" -> " * Kohn-Sham calculation using the xc functional: PBE\n"|>],
      "CaptureResult" -> FileNameJoin[{fixtureDir, "f" <> ToString[fixtureCount], "result.json"}], "NativeOutput" -> FileNameJoin[{fixtureDir, "f" <> ToString[fixtureCount], "dirac.out"}]],
      "UNSUPPORTED", "reference_type", "--ks-pbe-native-output requires an explicit .DFT PBE input"]];
  cleanup[];
  Print["PASS: refusals"];
  Exit[0]];

(* ------------------------------------------------------------------------------------------------------------ *)
(* Case kspbe                                                                                                   *)
(* ------------------------------------------------------------------------------------------------------------ *)

(* ------------------------------------------------------------------------------------------------------------ *)
(* Case wfxreader                                                                                               *)
(* ------------------------------------------------------------------------------------------------------------ *)

(* Each refusal is made by a fixture that differs from the good one in one place, and the assertion names the verdict, the clause
   and the message. Python refuses each of these inputs too, with a message of its own; the readers of tags and numbers are
   stricter than Python's, and the fixtures that follow them show it. *)
If[testCase === "wfxreader",
  Module[{refuseWfx, refuseBytes, header = RegularExpression["(?m)^ 1 .*-1$"], noLarge = RegularExpression["(?s)<Large Quaternion Q0 Q1 Q2 Q3>.*?</Large Quaternion Q0 Q1 Q2 Q3>"]},
    refuseWfx[label_, edit_, verdict_, name_, msg_] := expectRefusal[label, runPlain[makeFixture[<|"wfxTextEdit" -> edit|>]], verdict, name, msg];
    (* the numeric blocks *)
    refuseWfx["numeric block with text", setBlock["Nuclear Charges", " abc"], "FAIL", "wfx_container", "WFX numeric block contains an invalid or non-finite value (Nuclear Charges)"];
    refuseWfx["numeric block with nan", setBlock["Nuclear Charges", " nan"], "FAIL", "wfx_container", "WFX numeric block contains an invalid or non-finite value (Nuclear Charges)"];
    refuseWfx["numeric block with inf", setBlock["Nuclear Cartesian Coordinates", " 0. 0. inf"], "FAIL", "wfx_container", "WFX numeric block contains an invalid or non-finite value (Nuclear Cartesian Coordinates)"];
    refuseWfx["integer block with a real", setBlock["Atomic Numbers", " 2.5"], "FAIL", "wfx_container", "WFX numeric block contains an invalid value (Atomic Numbers)"];
    refuseWfx["one integer expected", setBlock["Number of Nuclei", " 1 2"], "FAIL", "wfx_container", "WFX <Number of Nuclei> must contain one integer"];
    refuseWfx["atomic numbers and nuclei differ", setBlock["Atomic Numbers", " 2 2"], "FAIL", "wfx_nuclei", "WFX nuclear or electron counts are inconsistent"];
    refuseWfx["coordinates not a multiple of 3", setBlock["Nuclear Cartesian Coordinates", " 0.1 0.2 0.3 0.4"], "FAIL", "wfx_nuclei", "WFX nuclear or electron counts are inconsistent"];
    refuseWfx["no electrons", setBlock["Number of Electrons", " 0"], "FAIL", "wfx_nuclei", "WFX nuclear or electron counts are inconsistent"];
    refuseWfx["primitive count", setBlock["Number of Primitives", " 3"], "FAIL", "wfx_primitives", "WFX large/small primitive arrays have inconsistent sizes"];
    (* the pairs *)
    refuseWfx["no pair records", StringReplace[#, RegularExpression["(?s)<Kramers Pair>.*?</Kramers Pair>"] -> ""] &, "FAIL", "wfx_pairs", "WFX has no Kramers-pair coefficient records"];
    refuseWfx["pair header", StringReplace[#, header -> " not a header"] &, "FAIL", "wfx_pairs", "WFX Kramers pair 1 has an invalid header"];
    refuseWfx["pair energy", StringReplace[#, header -> " 1  abc  2.0  -1"] &, "FAIL", "wfx_pairs", "WFX Kramers pair 1 has invalid energy or occupation"];
    refuseWfx["pair without a large block", StringReplace[#, noLarge -> ""] &, "FAIL", "wfx_pairs", "WFX Kramers pair 1 lacks a large or small quaternion block"];
    refuseWfx["quaternion block of 7 numbers", setBlock["Large Quaternion Q0 Q1 Q2 Q3", " 1. 2. 3. 4. 5. 6. 7."], "FAIL", "wfx_pairs", "WFX Kramers pair 1 quaternion dimensions are invalid"];
    (* the ensemble *)
    refuseWfx["ensemble with two rows", StringReplace[#, "<State Ensemble Metadata>\n 1\n" -> "<State Ensemble Metadata>\n 2\n"] &, "FAIL", "wfx_ensemble", "SCF WFX requires exactly one ensemble metadata row"];
    refuseWfx["ensemble row incomplete", setBlock["State Ensemble Metadata", " 1\n 1  2  1   1.0"], "FAIL", "wfx_ensemble", "SCF WFX ensemble row is incomplete"];
    refuseWfx["ensemble weight not a number", setBlock["State Ensemble Metadata", " 1\n 1  2  1   abc  -2.875  4C-DHF_GS"], "FAIL", "wfx_ensemble", "SCF WFX ensemble row has invalid weight or energy"];
    refuseWfx["ensemble weight 0.5", setBlock["State Ensemble Metadata", " 1\n 1  2  1   0.5  -2.875  4C-DHF_GS"], "FAIL", "wfx_ensemble", "SCF WFX ensemble must contain one finite unit-weight state"];
    (* a tag that Python reads and Wolfram does not *)
    refuseWfx["a tag in lower case", StringReplace[#, {"<Title>" -> "<title>", "</Title>" -> "</title>"}] &, "FAIL", "wfx_container", "WFX requires exactly one <Title> block"];
    (* the text of the file: UTF-8, universal newlines *)
    refuseBytes[label_, patch_] := expectRefusal[label, runPlain[makeFixture[<|"wfxBytes" -> patch|>]], "NOT-RUN", "input_files_readable", "cannot read UTF-8 WFX "];
    refuseBytes["a WFX with a byte FF", badFirstByte["DIRAC 4C-DHF"]];
    refuseBytes["a WFX with a truncated sequence", replaceBytes[ToCharacterCode["DIRAC"], {226, 130, 82, 65, 67}]];
    refuseBytes["a WFX with a lone surrogate", replaceBytes[ToCharacterCode["DIR"], {237, 160, 128}]];
    expectPass["a WFX with a valid U+FFFD", runPlain[makeFixture[<|"wfxBytes" -> replaceBytes[ToCharacterCode["DIR"], {239, 191, 189}]|>]]];
    expectPass["a WFX with CRLF line ends", runPlain[makeFixture[<|"wfxTextEdit" -> (StringReplace[#, "\n" -> "\r\n"] &)|>]]]];
  cleanup[];
  Print["PASS: wfxreader"];
  Exit[0]];

(* ------------------------------------------------------------------------------------------------------------ *)
(* Case ckreader                                                                                                *)
(* ------------------------------------------------------------------------------------------------------------ *)

(* The checkpoint and the other inputs, one fault in each fixture. *)
If[testCase === "ckreader",
  Module[{refuseCk, mobasis = "/result/wavefunctions/scf/mobasis/", pbeDeck = Join[defaultDeck, {".DFT", " PBE"}], f, nanBytes, orbitalBytes},
    refuseCk[label_, opts_Association, verdict_, name_, msg_] := expectRefusal[label, runPlain[makeFixture[opts]], verdict, name, msg];
    (* the geometry *)
    refuseCk["geometry of 4 numbers", <|"ckEdit" -> (setRule[#, "/input/molecule/geometry", Append[atom bohrAngstrom, 0.]] &)|>, "FAIL", "native_geometry",
      "checkpoint molecule geometry length is not a multiple of 3"];
    refuseCk["two charges for one atom", <|"ckEdit" -> (setRule[#, "/input/molecule/nuc_charge", {2., 2.}] &)|>, "FAIL", "native_geometry", "checkpoint molecule geometry and charges disagree"];
    refuseCk["native charge off by 1e-7", <|"Z" -> 2.0000001|>, "FAIL", "native_geometry", "WFX electron count does not match native nuclear charges/net charge"];
    (* the datasets of the MO basis, in the order of the Python tool *)
    refuseCk["n_fsym absent", <|"ckEdit" -> (dropRule[#, mobasis <> "n_fsym"] &)|>, "UNSUPPORTED", "native_mobasis", "native SCF mobasis lacks n_fsym"];
    refuseCk["n_fsym zero", <|"ckEdit" -> (setRule[#, mobasis <> "n_fsym", {0}] &)|>, "UNSUPPORTED", "native_mobasis", "native SCF symmetry count is invalid"];
    refuseCk["occupations as a table", <|"ckEdit" -> (setRule[#, mobasis <> "occupations_C1", {{1., 0.}}] &)|>, "UNSUPPORTED", "native_orbitals", "native C1 occupation/energy/map lengths disagree"];
    refuseCk["component count 1", <|"ckEdit" -> (setRule[#, mobasis <> "orbitals_C1", Take[orbitalsRaw, 8]] &)|>, "UNSUPPORTED", "native_orbitals", "unsupported native C1 component count 1; expected quaternion 4"];
    refuseCk["layout of the groups", <|"ckEdit" -> (setRule[#, "/result/symmetry/maxopr", {1}] &)|>, "UNSUPPORTED", "native_basis_groups", "unsupported large/small C1 basis group layout"];
    refuseCk["two electronic pairs", <|"ckEdit" -> (setRule[setRule[#, mobasis <> "shell_id_C1", {1, 1}], mobasis <> "n_po", {0}] &)|>, "FAIL", "native_orbitals", "native and WFX Kramers-pair counts differ"];
    refuseCk["angular momentum 8", <|"ckEdit" -> (setRule[#, "/input/aobasis/1/orbmom", {8}] &)|>, "UNSUPPORTED", "native_basis_groups", "unsupported large basis angular momentum"];
    (* a NaN in the coefficients: the HDF5 import of a dataset that holds one fails, so the dataset is in the file and cannot be read *)
    orbitalBytes = Normal[ExportByteArray[orbitalsRaw, "Real64", ByteOrdering -> -1]];
    nanBytes = Join[{0, 0, 0, 0, 0, 0, 248, 127}, Drop[orbitalBytes, 8]];
    refuseCk["a NaN in the native coefficients", <|"ckBytes" -> replaceBytes[orbitalBytes, nanBytes]|>, "UNSUPPORTED", "native_mobasis", "native SCF mobasis dataset orbitals_C1 cannot be read"];
    (* the primitives of the WFX against those of the checkpoint *)
    refuseCk["three large primitives in the WFX", <|"wfx" -> <|"exponents" -> {3., 0.5, 0.25}, "large" -> Append[wfxLarge, {0.0625, 0.03125, 0., 0.}]|>|>, "FAIL", "basis_matches_wfx",
      "native and WFX primitive counts differ"];
    refuseCk["primitive types of the WFX", <|"wfxTextEdit" -> setBlock["Primitive Types", " 1 2"]|>, "FAIL", "basis_matches_wfx", "WFX large primitive types differ from the checkpoint basis"];
    refuseCk["primitive centers of the WFX", <|"wfxTextEdit" -> setBlock["Primitive Centers", " 1 2"]|>, "FAIL", "basis_matches_wfx", "WFX large primitive centers differ from the checkpoint basis"];
    (* the embedded text: one-dimensional, valid UTF-8 *)
    refuseCk["embedded input as one string", <|"ckEdit" -> (setRule[#, "/input/dirac_inp", "one string"] &)|>, "UNSUPPORTED", "embedded_input", "embedded input /input/dirac_inp must be a vector"];
    refuseCk["embedded input as a table", <|"ckEdit" -> (setRule[#, "/input/dirac_inp", Partition[padded[defaultDeck], 1]] &)|>, "UNSUPPORTED", "embedded_input", "embedded input /input/dirac_inp must be a vector"];
    refuseCk["embedded molecule as a table", <|"ckEdit" -> (setRule[#, "/input/molecule_inp", Partition[padded[defaultMolecule], 1]] &)|>, "UNSUPPORTED", "embedded_input",
      "embedded input /input/molecule_inp must be a vector"];
    refuseCk["embedded input with a byte FF", <|"ckBytes" -> badFirstByte[".WAVE FUNCTION"]|>, "UNSUPPORTED", "embedded_input", "embedded input /input/dirac_inp is not valid UTF-8 text"];
    (* the supplied files: UTF-8, and the separators of str.splitlines *)
    refuseCk["supplied input with a byte FF", <|"inputBytes" -> badFirstByte["**DIRAC"]|>, "NOT-RUN", "input_files_readable", "cannot read input or molecule source"];
    refuseCk["supplied molecule with a byte FF", <|"moleculeBytes" -> badFirstByte["INTGRL"]|>, "NOT-RUN", "input_files_readable", "cannot read input or molecule source"];
    refuseCk["supplied molecule differs", <|"moleculeText" -> StringRiffle[Append[defaultMolecule, "EXTRA"], "\n"] <> "\n"|>, "FAIL", "embedded_input",
      "supplied molecule does not match embedded checkpoint molecule"];
    expectPass["the lines of the input end in \\f, \\v, \\x85, \\u2028 and \\r\\n",
      runPlain[makeFixture[<|"inputText" -> StringJoin[Riffle[defaultDeck, FromCharacterCode /@ {{12}, {11}, {133}, {8232}}]] <> "\r\n"|>]]];
    expectPass["the lines of the molecule end in \\x1c, \\x1d, \\x1e, \\u2029 and \\r",
      runPlain[makeFixture[<|"moleculeText" -> StringJoin[Riffle[defaultMolecule, FromCharacterCode /@ {{28}, {29}, {30}, {8233}, {13}}]] <> "\r\n"|>]]];
    (* str.rstrip removes more than ASCII white space: \x1f, \xa0 and \u3000 at the end of a supplied line are not a difference *)
    expectPass["the lines of the input end in \\x1f, \\xa0 and \\u3000, which rstrip removes",
      runPlain[makeFixture[<|"inputText" -> StringRiffle[(# <> FromCharacterCode[{31, 160, 12288}]) & /@ defaultDeck, "\n"] <> "\n"|>]]];
    expectPass["the lines of the molecule end in \\x1f and \\u2003, which rstrip removes",
      runPlain[makeFixture[<|"moleculeText" -> StringRiffle[(# <> FromCharacterCode[{31, 8195}]) & /@ defaultMolecule, "\n"] <> "\n"|>]]];
    (* a character that rstrip does not remove is a difference *)
    refuseCk["supplied input with a trailing x", <|"inputText" -> StringRiffle[(# <> "x") & /@ defaultDeck, "\n"] <> "\n"|>, "FAIL", "embedded_input",
      "supplied input does not match embedded checkpoint input"];
    (* the native output of a typed reference: UTF-8 *)
    f = makeFixture[<|"deck" -> pbeDeck, "output" -> " * Kohn-Sham calculation using the xc functional: PBE\n   PBEx : 1.0\n   PBEC : 1.0\n Total energy : -2.875\n",
      "outputBytes" -> badFirstByte[" * Kohn-Sham"]|>];
    expectRefusal["native output with a byte FF", runVerify[f, "CaptureResult" -> f["capture"], "NativeOutput" -> f["output"]], "NOT-RUN", "input_files_readable",
      "cannot read UTF-8 native DIRAC output "];
    (* the capture result, and the files that make the receipt *)
    refuseCk["unreadable capture result", <|"captureText" -> "{not json"|>, "FAIL", "capture_binding", "cannot read capture result "];
    (* a capture result that holds text beyond ASCII, written as UTF-8, is read as Python reads it *)
    f = makeFixture[];
    Export[f["capture"], StringInsert[Import[f["capture"], "Text"], "\"note\":\"caf\[EAcute] \[HappySmiley]\",", 2], "Text", CharacterEncoding -> "UTF-8"];
    expectPass["a capture result with non-ASCII text", runPlain[f]];
    (* The density at the probes can differ where the 1-RDMs agree to 1e-12 of the norm of D. Two s shells on the atom, a tight one of
       coefficient 500 (D = 5e5, which sets the norm) and a diffuse one of coefficient 1/2 in the native orbital and 1/2 + 2^-24 in the
       WFX: the 1-RDMs differ by 1.2e-7, 2.4e-13 of the norm, and the density by 1.2e-7 exp(-r^2) at a probe at r bohr from the atom,
       which is above the tolerance 2e-10 + 2e-11 rho between about 1 and 2.5 bohr, where the Kronecker probes lie. *)
    Module[{twoShells, orbitals, r},
      orbitals = Flatten[Table[Which[
          a == 1, If[mo == 1, {500., 0., 0., 0.}[[q]], cLp[[q]]],
          a == 2, If[mo == 1, {0., 0.5, 0., 0.}[[q]], 0.],
          True, If[mo == 1, cS[[a - 2, q]], cSp[[a - 2, q]]]], {q, 4}, {mo, 2}, {a, 5}]];
      twoShells[rules_List] := Fold[setRule[#1, #2[[1]], #2[[2]]] &, rules, {"/input/aobasis/1/n_ao" -> {2}, "/input/aobasis/1/n_shells" -> {2},
        "/input/aobasis/1/orbmom" -> {1, 1}, "/input/aobasis/1/n_prim" -> {1, 1}, "/input/aobasis/1/n_cont" -> {1, 1},
        "/input/aobasis/1/center" -> Join[atom, atom], "/input/aobasis/1/exponents" -> {3., 0.5}, "/input/aobasis/1/contractions" -> {1., 1.},
        mobasis <> "orbitals_C1" -> orbitals}];
      r = runPlain[makeFixture[<|"ckEdit" -> twoShells, "wfx" -> <|"large" -> {{500., 0., 0., 0.}, {0., 0.5 + 2.^-24, 0., 0.}}|>|>]];
      expectRefusal["density differs at the probes, 1-RDMs agree", r, "FAIL", "density_probes", "native and WFX total density differ at deterministic probes"];
      assertTrue[r["numbers"]["large_relative_frobenius"] < 1.*^-12 && r["numbers"]["density_max_scaled"] > 1., "the 1-RDMs agree to 1e-12 of the norm and the density differs: " <> ToString[r["numbers"]]]];
    f = makeFixture[];
    expectRefusal["verifier script that is not there", AIMDiracSCF`aimDiracSCFVerify[f["checkpoint"], f["wfx"], f["input"], f["molecule"], "C" -> useC,
      "VerifierScript" -> FileNameJoin[{fixtureDir, "absent.wls"}]], "NOT-RUN", "verifier_files_present", "cannot read the verifier files "]];
  cleanup[];
  Print["PASS: ckreader"];
  Exit[0]];

If[testCase === "kspbe",
  Module[{pbeDeck = Join[defaultDeck, {".DFT", " PBE"}], goodOutput, fx, r, rec, run, path},
    goodOutput = " * Kohn-Sham calculation using the xc functional: PBE\n   PBEx : 1.0\n   PBEC : 1.0\n Total energy : -2.875\n";
    run[o_Association, outputText_] := Module[{f = makeFixture[Join[<|"deck" -> pbeDeck|>, o, <|"output" -> outputText|>]]},
      {f, runVerify[f, "CaptureResult" -> f["capture"], "NativeOutput" -> f["output"], "ExpectedCheckpointSHA256" -> f["ckHash"], "ExpectedWFXSHA256" -> f["wfxHash"]]}];
    {fx, r} = run[<||>, goodOutput];
    assertTrue[r["verdict"] === "PASS", "a Kohn-Sham PBE reference passes: " <> ToString[Lookup[r, {"verdict", "message"}]]];
    rec = r["receipt"];
    assertTrue[rec["schema"] === "dirac.scf-native-wfx-verification.v3" && rec["verifier"]["schema"] === "aim.dirac-scf-native-wfx-verifier.v2" &&
      rec["claim_scope"] === "ordinary DIRAC Kohn-Sham PBE reference; no resolved COSCI root is asserted", "schema v3, verifier v2, claim scope"];
    assertTrue[rec["identity"]["reference_kind"] === "KS_PBE_REFERENCE" && rec["identity"]["source_program"] === "DIRAC_KS_DFT" &&
      rec["identity"]["method"] === <|"source_program" -> "DIRAC_KS_DFT", "family" -> "KOHN_SHAM_DFT", "functional" -> "PBE", "exchange_component" -> "PBEx", "exchange_weight" -> 1.,
        "correlation_component" -> "PBEC", "correlation_weight" -> 1.|>, "reference kind, program and method"];
    assertTrue[rec["sources"]["native_output"]["sha256"] === AIMDirac`aimDiracDigest[fx["output"]] && rec["sources"]["native_output"]["basename"] === "dirac.out" &&
      rec["sources"]["native_output"]["capture_status"] === "captured" && rec["sources"]["capture_result"]["native_output"] === rec["sources"]["native_output"],
      "the native output is bound to the receipt"];
    assertTrue[rec["checks"]["native_output_method_and_weights_match"] === True && rec["checks"]["native_output_energy_abs_difference_hartree"] === 0., "output checks"];
    assertTrue[sortedKeys[rec["checks"]] === Sort[Append[expectedKeys["checks"], "native_output_method_and_weights_match"] ~Join~ {"native_output_energy_abs_difference_hartree"}], "the typed receipt adds two checks"];
    (* an open-shell Kohn-Sham reference *)
    {fx, r} = run[<|"deck" -> Join[defaultDeck, {".OPEN SHELL", ".DFT", " PBE"}], "Z" -> 1., "occC1" -> 0.5,
      "wfx" -> <|"electrons" -> 1, "Z" -> 1., "atomicNumber" -> 1, "pairOccupation" -> 1.|>|>, goodOutput];
    assertTrue[r["verdict"] === "PASS" && r["receipt"]["identity"]["reference_kind"] === "KS_PBE_AOC_REFERENCE", "an average-of-configuration Kohn-Sham reference"];

    (* the refusals of the typed path *)
    {fx, r} = run[<||>, StringReplace[goodOutput, "PBEC : 1.0" -> "PBEC : 0.5"]];
    expectRefusal["PBEC weight", r, "FAIL", "reference_type", "native output PBEC weight is not exactly unit PBE"];
    {fx, r} = run[<||>, StringReplace[goodOutput, "PBE\n" -> "B3LYP\n", 1]];
    expectRefusal["output of another functional", r, "FAIL", "reference_type", "native output must identify exactly one Kohn-Sham PBE calculation"];
    {fx, r} = run[<||>, StringReplace[goodOutput, "-2.875" -> "-2.8"]];
    expectRefusal["output energy", r, "FAIL", "native_energy", "native output total energy differs from the checkpoint SCF energy"];
    (* the capture result must bind the output by digest, name it, list it, and have no other output *)
    Module[{f = makeFixture[<|"deck" -> pbeDeck, "output" -> goodOutput, "capture" -> <|"output_artifacts_sha256" -> <|"dirac.out" -> StringRepeat["c", 64]|>|>|>]},
      expectRefusal["output digest in the capture", runVerify[f, "CaptureResult" -> f["capture"], "NativeOutput" -> f["output"]], "FAIL", "capture_binding",
        "native output is not the sole digest-bound captured output"]];
    Module[{f = makeFixture[<|"deck" -> pbeDeck, "output" -> goodOutput, "capture" -> <|"output_artifacts_sha256" -> <|"dirac.out" -> StringRepeat["d", 64], "other.out" -> StringRepeat["e", 64]|>|>|>]},
      expectRefusal["two outputs in the capture", runVerify[f, "CaptureResult" -> f["capture"], "NativeOutput" -> f["output"]], "FAIL", "capture_binding",
        "native output is not the sole digest-bound captured output"]];
    Module[{f = makeFixture[<|"deck" -> pbeDeck, "output" -> goodOutput, "capture" -> <|"native_output_provenance" -> <|"status" -> "missing", "path" -> "dirac.out", "sha256" -> "x"|>|>|>]},
      expectRefusal["output provenance", runVerify[f, "CaptureResult" -> f["capture"], "NativeOutput" -> f["output"]], "FAIL", "capture_binding",
        "native output is not the sole digest-bound captured output"]];
    Module[{f = makeFixture[<|"deck" -> pbeDeck, "output" -> goodOutput|>]},
      expectRefusal["no capture result for a typed reference", runVerify[f, "NativeOutput" -> f["output"]], "FAIL", "capture_binding",
        "KS-PBE verification requires a fresh capture result"]];
    expectRefusal["B3LYP with an output", runVerify[makeFixture[<|"deck" -> Join[defaultDeck, {".DFT", " B3LYP"}], "output" -> goodOutput|>],
      "CaptureResult" -> FileNameJoin[{fixtureDir, "f" <> ToString[fixtureCount], "result.json"}], "NativeOutput" -> FileNameJoin[{fixtureDir, "f" <> ToString[fixtureCount], "dirac.out"}]],
      "UNSUPPORTED", "reference_type", "unsupported DIRAC DFT functional 'B3LYP'; only PBE is supported"]];
  cleanup[];
  Print["PASS: kspbe"];
  Exit[0]];

WriteString["stderr", "unknown case " <> testCase <> "; use unfold, typing, verify, refusals or kspbe\n"];
cleanup[];
Exit[1];
