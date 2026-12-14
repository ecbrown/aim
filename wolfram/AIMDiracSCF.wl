(* ::Package:: *)
(* Copyright (C) 2026 Eric Brown *)
(*
 * AIMDiracSCF.wl - State identification for DIRAC: the native SCF reference against a WFX file
 *
 * A DIRAC SCF run leaves a native checkpoint (HDF5) and, for AIM, a WFX file whose Kramers-pair quaternion
 * coefficients describe the occupied spinors on the large and small component primitives. The verifier here reads
 * both, rebuilds the native orbitals on the same primitives from the checkpoint's contracted, symmetry-folded C1
 * basis, and compares the two states through gauge-invariant quantities: the pair occupations and energies, the
 * spin-summed primitive 1-RDMs of the large and small components, and the total density at fixed probe points. The
 * comparison is made by aim_state_check_scf in libaim (through AIMC.wl) and by its native Wolfram version
 * (AIM.wl); the verifier requires them to agree.
 *
 * The package contains the pieces that the numerical check does not: the WFX reader, the checkpoint reader, the port
 * of DIRAC's basis helper (the HERMIT Cartesian order, the Cartesian-to-spherical matrices and the unfolding of
 * contracted shells into unnormalized Cartesian primitives), the typing of the reference (Hartree-Fock-type SCF,
 * average of configuration, or Kohn-Sham PBE) and the receipt. It runs the clauses of tools/verify_dirac_scf_reference.py,
 * with the typed Kohn-Sham PBE logic of the staging patch that was never applied to that tool, in that tool's order; the
 * parity table (reviews/dirac-scf-verifier-parity.md) lists each place where its behavior differs: the classes, the fixed
 * probes and phases, the stricter readers of tags and numbers, and the refusal of NaN coefficients. A refusal names the
 * first clause that fails, as the Python tool does, and gives a verdict by the rule of AIMDirac.wl:
 * NOT-RUN (a file is missing or is not UTF-8 text), UNSUPPORTED (the Hamiltonian, picture, layout or functional is outside the verifier),
 * FAIL (a native or a WFX value differs), PASS.
 *
 * Validation of the typed Kohn-Sham PBE logic: the parser of the native output and the receipts of schema v3 have run on synthetic
 * fixtures only. No archived case is a Kohn-Sham PBE reference, and no real DIRAC output has met the parser.
 *
 * Differences from the Python tool, all deliberate:
 *   - The probe points are fixed. The four offsets at each atom, and the three points about the midpoint of atoms 1
 *     and 2, are those of the Python tool; its 64 uniform random points are replaced by the first 64 points of a
 *     Kronecker sequence (Roberts, 2018, with the generalized golden ratio of three dimensions) in the box from the
 *     smallest atom coordinate minus 2.5 bohr to the largest plus 2.5 bohr. Nothing in the receipt depends on a
 *     random number generator.
 *   - The Kramers phase-gauge regression uses fixed phases, phi_k = pi (2 frac(k g) - 1) with g the golden-ratio
 *     conjugate, and is made by the same check: the WFX with its pair coefficients rotated by those phases against
 *     the WFX itself.
 *   - The receipt names this package as the basis helper and the script and package digests as the verifier.
 *
 * Where the typed Kohn-Sham PBE logic differs from the staging patch (the patch changes tools/verify_dirac_scf_reference.py
 * and tools/pack_dirac_wfx_aim.py; it was never applied to either):
 *   - Each refusal has a verdict. An explicit .DFT directive without the native output, a functional other than PBE, and a
 *     native output given for an input without .DFT are UNSUPPORTED, because the verifier has no such reference type. A
 *     native output that does not show one Kohn-Sham PBE calculation with unit PBEx and PBEC weights and one total energy,
 *     a total energy that differs from the checkpoint's, and a capture result that does not bind the output by digest are FAIL.
 *     The messages are those of the patch.
 *   - A receipt without a typed reference has the key set of schema v2. The patch also wrote capture_result.native_output
 *     (null) into those receipts; here that key, like sources.native_output, exists only in a typed receipt.
 *   - Only the verifier half of the patch is carried over. The packer still accepts schema v1 and v2 and the kinds
 *     SCF_REFERENCE and SCF_AOC_REFERENCE; a typed receipt (schema v3) needs the packer half of the patch.
 *
 * The scripts in wolfram/verifiers/ load AIM.wl, AIMC.wl, AIMDirac.wl and then this file.
 *
 * SPDX-License-Identifier: MIT
 *)

BeginPackage["AIMDiracSCF`"];

aimDiracSCFHermitOrder::usage = "aimDiracSCFHermitOrder[l] lists the Cartesian powers {lx, ly, lz} of a shell of angular momentum l in the order of HERMIT and DIRAC: lx from l down to 0, and for each lx, ly from l - lx down to 0.";
aimDiracSCFC2S::usage = "aimDiracSCFC2S[l] gives DIRAC's Cartesian-to-spherical matrix of a shell of angular momentum l, with one row per Cartesian component in HERMIT order and one column per real spherical component from m = -l to m = l; the identity for l = 0 and l = 1. A spherical function is the sum, over the rows, of the entry times the unnormalized Cartesian primitive x^lx y^ly z^lz exp(-alpha r^2).";
aimDiracSCFAlignGeometry::usage = "aimDiracSCFAlignGeometry[coords, shellCenters] snaps each atom that a shell center identifies (within 1*^-4 bohr) onto that center and gives the aligned coordinates, or $Failed when a center has no atom or two centers claim one atom.";
aimDiracSCFUnfold::usage = "aimDiracSCFUnfold[group, atomCoords] unfolds the contracted shells of a C1 AO basis group into unique unnormalized Cartesian primitives. group is an Association with n_ao, n_shells, orbmom, n_prim, n_cont, center (flat), exponents and contractions; atomCoords are the aligned atom coordinates in bohr. The result gives n_prim, n_ao, is_spherical, centers (1-based atoms), types (WFX types), lmn, exponents, coords and prim_to_ao (n_prim x n_ao).";
aimDiracSCFInputFunctional::usage = "aimDiracSCFInputFunctional[lines] gives \"PBE\" when the DIRAC input has exactly one .DFT directive naming the PBE functional, Null when it has none, and a refusal Association (\"refused\" -> True, \"message\") when the directive is repeated, empty, not a single word, or not PBE.";
aimDiracSCFParseOutput::usage = "aimDiracSCFParseOutput[text] reads a native DIRAC output for a Kohn-Sham PBE calculation: the one xc functional line, the PBEx and PBEC component weights (each 1 within 5*^-6) and the one total energy. It gives an Association, or a refusal Association (\"refused\" -> True, \"message\").";
aimDiracSCFProbePoints::usage = "aimDiracSCFProbePoints[atomCoords] gives the fixed probe points of the verifier: 4 per atom, 3 about the midpoint of atoms 1 and 2 when there are two or more, and 64 of a Kronecker sequence in the box around the atoms.";
aimDiracSCFVerify::usage = "aimDiracSCFVerify[checkpoint, wfx, input, molecule, options] verifies that a native DIRAC SCF reference in a checkpoint is the state of a WFX file, and gives an Association with \"verdict\", \"verdict_strict\" (the same), \"message\" (the first failed clause), \"clauses\", \"numbers\" and, when the verdict is PASS, \"receipt\", the receipt in the schema dirac.scf-native-wfx-verification.v2 (v3 for a Kohn-Sham PBE reference). Options: \"CaptureResult\" (None; the path of the run's result JSON, which must bind the checkpoint and the WFX by digest), \"ExpectedCheckpointSHA256\", \"ExpectedWFXSHA256\" (None), \"NativeOutput\" (None; the captured DIRAC output, required for an explicit .DFT input), \"C\" (True; False uses the native Wolfram check alone) and \"VerifierScript\" (None; the script to record).";
aimDiracSCFReceiptJSON::usage = "aimDiracSCFReceiptJSON[receipt] gives the JSON text of a receipt in the form of Python's json.dumps(receipt, indent=2, sort_keys=True), with floats written in their shortest form that reads back to the same double.";
aimDiracSCFWriteReceipt::usage = "aimDiracSCFWriteReceipt[path, receipt] writes aimDiracSCFReceiptJSON[receipt] and a final newline, and gives the path.";

Begin["`Private`"];

$packagePath = $InputFileName;

$bohrAngstrom = 0.529177210903;
$maxAngularMomentum = 6;
$schemaPlain = "dirac.scf-native-wfx-verification.v2";
$schemaKS = "dirac.scf-native-wfx-verification.v3";
$verifierSchemaPlain = "aim.dirac-scf-native-wfx-verifier.v1";
$verifierSchemaKS = "aim.dirac-scf-native-wfx-verifier.v2";

realQ[x_] := Head[x] === Real && MachineNumberQ[x] && TrueQ[-$MaxMachineNumber <= x <= $MaxMachineNumber];
atMost[a_, b_] := Sign[a - b] <= 0;
exactlyEqualQ[a_List, b_List] := Dimensions[a] === Dimensions[b] && (Flatten[a] - Flatten[b]) === ConstantArray[0., Length[Flatten[a]]];

cl[name_String, status_String, detail_ : Null] :=
  <|"name" -> name, "status" -> status, "class" -> "scf", "detail" -> detail, "in_strict" -> True, "strict_as" -> "fail"|>;

(* a refusal, thrown to the verifier's catch; status is "unsupported", "fail" or "not-run" *)
refuse[status_String, name_String, message_String, numbers_Association : <||>] :=
  Throw[<|"refusal" -> True, "status" -> status, "name" -> name, "message" -> message, "numbers" -> numbers|>, "scfRefusal"];

(* Python's str.splitlines: the separators are \n, \r\n, \r, \v, \f, \x1c, \x1d, \x1e, \x85, \u2028 and \u2029, and a separator at the end of
   the text does not start another line *)
splitLines[text_String] := Module[{parts = StringSplit[text,
    RegularExpression["\\r\\n|[\\n\\r\\x{0B}\\x{0C}\\x{1C}\\x{1D}\\x{1E}\\x{85}\\x{2028}\\x{2029}]"], All]},
  If[parts =!= {} && Last[parts] === "", Most[parts], parts]];

(* Python's str.rstrip() without an argument removes the characters whose str.isspace() is true: more than \s, namely \x1c to \x1f,
   \x85, \xa0, \u1680, \u2000 to \u200a, \u2028, \u2029, \u202f, \u205f and \u3000 as well as the ASCII white space *)
trimRight[s_String] := StringReplace[s, RegularExpression[
  "[\\t\\n\\x{0B}\\x{0C}\\r\\x{1C}-\\x{1F} \\x{85}\\x{A0}\\x{1680}\\x{2000}-\\x{200A}\\x{2028}\\x{2029}\\x{202F}\\x{205F}\\x{3000}]+\\z"] -> ""];

(* ------------------------------------------------------------------------------------------------------------ *)
(* The basis helper: HERMIT order, Cartesian-to-spherical matrices, unfolding                                   *)
(* ------------------------------------------------------------------------------------------------------------ *)

aimDiracSCFHermitOrder[l_Integer?NonNegative] := Flatten[Table[{lx, ly, l - lx - ly}, {lx, l, 0, -1}, {ly, l - lx, 0, -1}], 1];

doubleFactorialOdd[n_Integer] := If[n <= 0, 1, Product[k, {k, n, 2, -2}]];

aimDiracSCFC2S[l_Integer?NonNegative] := Module[
  {nc = (l + 1) (l + 2)/2, ns = 2 l + 1, legendre, cossin, tmat, cm, cmk, halfLKM, cmki, cmkij, ix, ix1, ilm1},
  If[l <= 1, Return[N[IdentityMatrix[nc]], Module]];
  (* the coefficients of the Legendre polynomial P_l in powers of z, and its derivatives as m grows *)
  legendre = ConstantArray[0., l + 1];
  Do[legendre[[l - 2 k + 1]] = ((-1.)^k)/(2.^l) Binomial[l, k] Binomial[2 (l - k), l], {k, 0, Quotient[l, 2]}];
  (* cos(m phi) and sin(m phi) as polynomials in x and y: row m, column n holds the coefficient of x^(m-n) y^n *)
  cossin = ConstantArray[0., {l + 1, l + 1}];
  Do[
    cossin[[m + 1, 1]] = 1.;
    Do[
      cossin[[m + 1, k + 1]] = cossin[[m, k]] ((-1.)^(k - 1));
      If[m > k, cossin[[m + 1, k + 1]] += cossin[[m, k + 1]]],
      {k, 1, m}],
    {m, 0, l}];
  tmat = ConstantArray[0., {nc, ns}];
  Do[
    cm = If[m == 0, 1., Sqrt[N[2 (l - m)!/(l + m)!]]];
    cm = cm/Sqrt[N[doubleFactorialOdd[2 l - 1]]];
    Do[
      If[m > 0, legendre[[k + 1]] = (k + 1.) legendre[[k + 2]]];
      cmk = cm legendre[[k + 1]];
      halfLKM = Quotient[l - k - m, 2];
      Do[
        cmki = cmk Binomial[halfLKM, i];
        Do[
          cmkij = cmki Binomial[i, j];
          Do[
            ix = l - 2 j - m + n;
            ix1 = Quotient[ix (ix + 1), 2] + l + 1 - m - 2 i;
            ilm1 = If[OddQ[n], 1 + l - m, 1 + l + m];
            tmat[[ix1, ilm1]] += cmkij cossin[[m + 1, n + 1]],
            {n, 0, m}],
          {j, 0, i}],
        {i, 0, halfLKM}],
      {k, Mod[l - m, 2], l - m, 2}],
    {m, 0, l}];
  tmat
];

(* a shell center identifies an atom if that atom is the nearest and lies within 1e-4 bohr; two different centers
   may not claim one atom *)
aimDiracSCFAlignGeometry[coords_List, centers_List] := Module[{aligned = coords, assigned = <||>, d, atom, ok = True},
  Do[
    d = Norm[# - c] & /@ coords;
    atom = First[Ordering[d, 1]];
    If[!(d[[atom]] < 1.*^-4), ok = False; Break[]];
    If[KeyExistsQ[assigned, atom] && !exactlyEqualQ[assigned[atom], c], ok = False; Break[]];
    assigned[atom] = c;
    aligned[[atom]] = c,
    {c, centers}];
  If[ok, aligned, $Failed]
];

(* WFX primitive types by Cartesian powers, from the Keith table of AIM.wl *)
$typeOfLMN := $typeOfLMN = Association[Table[AIM`aimKeithTypeToLXYZ[t] -> t, {t, 1, 84}]];

(* The Cartesian primitives of a C1 AO basis group and the matrix from them to the AOs. A primitive is identified by
   its atom, WFX type and exact exponent, and the primitives are listed in order of first use. *)
aimDiracSCFUnfold[group_Association, atomCoords_List] := Catch[unfoldCore[group, atomCoords], "scfUnfold"];

unfoldCore[group_Association, atomCoords_List] := Module[
  {nAo = group["n_ao"], nSh = group["n_shells"], orbmom = group["orbmom"], npSh = group["n_prim"], ncSh = group["n_cont"],
   centers, exps, contr, lVals, sumCart, sumSph, spherical, shellAtom, keys = <||>, prims = {}, records = {}, expOff = 0,
   coefOff = 0, nPrim, p2a, iao = 0},
  centers = Partition[group["center"], 3];
  exps = group["exponents"];
  contr = group["contractions"];
  lVals = orbmom - 1;
  sumCart = Total[((lVals + 1) (lVals + 2)/2) ncSh];
  sumSph = Total[(2 lVals + 1) ncSh];
  spherical = (nAo =!= sumCart && nAo === sumSph);
  shellAtom = Table[
    Module[{d = Norm[# - centers[[ish]]] & /@ atomCoords, best},
      best = First[Ordering[d, 1]];
      If[!exactlyEqualQ[atomCoords[[best]], centers[[ish]]],
        Throw[Failure["NoExactCenter", <|"Shell" -> ish|>], "scfUnfold"]];
      best],
    {ish, nSh}];
  Do[
    Module[{np = npSh[[ish]], nc = ncSh[[ish]], l = lVals[[ish]], e, co, order, atom = shellAtom[[ish]]},
      If[!(0 <= l <= $maxAngularMomentum),
        Throw[Failure["UnsupportedAngularMomentum", <|"l" -> l, "Shell" -> ish|>], "scfUnfold"]];
      e = exps[[expOff + 1 ;; expOff + np]];
      co = Partition[contr[[coefOff + 1 ;; coefOff + np nc]], np];
      expOff += np; coefOff += np nc;
      order = aimDiracSCFHermitOrder[l];
      Do[
        With[{wtype = $typeOfLMN[lmn]},
          Do[
            If[AllTrue[co[[All, ip]], Abs[#] <= 1.*^-300 &], Continue[]];
            With[{alpha = e[[ip]]},
              If[!(realQ[alpha] && alpha > 0.),
                Throw[Failure["InvalidExponent", <|"Shell" -> ish|>], "scfUnfold"]];
              With[{key = {atom, wtype, SetPrecision[alpha, Infinity]}},
                If[!KeyExistsQ[keys, key],
                  AppendTo[prims, {atom, wtype, lmn, alpha, centers[[ish]]}];
                  keys[key] = Length[prims]]]],
            {ip, np}]],
        {lmn, order}];
      AppendTo[records, {ish, atom, l, np, nc, e, co, order}]],
    {ish, nSh}];
  nPrim = Length[prims];
  p2a = ConstantArray[0., {nPrim, nAo}];
  Do[
    Module[{ish = r[[1]], atom = r[[2]], l = r[[3]], np = r[[4]], nc = r[[5]], e = r[[6]], co = r[[7]], order = r[[8]], ncDeg, naDeg, c2s},
      ncDeg = Length[order];
      naDeg = If[spherical && l >= 2, 2 l + 1, ncDeg];
      c2s = If[spherical && l >= 2, aimDiracSCFC2S[l], None];
      Do[
        Do[
          Do[
            With[{cval = co[[ic, ip]]},
              If[Abs[cval] <= 1.*^-300, Continue[]];
              With[{pidx = keys[{atom, $typeOfLMN[order[[kc]]], SetPrecision[e[[ip]], Infinity]}]},
                If[c2s === None,
                  p2a[[pidx, iao + kc]] += cval,
                  Do[p2a[[pidx, iao + ks]] += cval c2s[[kc, ks]], {ks, naDeg}]]]],
            {ip, np}],
          {kc, ncDeg}];
        iao += naDeg,
        {ic, nc}]],
    {r, records}];
  If[iao =!= nAo, Throw[Failure["AOCountMismatch", <|"Generated" -> iao, "Checkpoint" -> nAo|>], "scfUnfold"]];
  <|"n_prim" -> nPrim, "n_ao" -> nAo, "is_spherical" -> spherical, "centers" -> prims[[All, 1]], "types" -> prims[[All, 2]],
    "lmn" -> prims[[All, 3]], "exponents" -> prims[[All, 4]], "coords" -> prims[[All, 5]], "prim_to_ao" -> p2a|>
];

(* ------------------------------------------------------------------------------------------------------------ *)
(* Typing: the .DFT directive and the native output                                                             *)
(* ------------------------------------------------------------------------------------------------------------ *)

refusal[message_String] := <|"refused" -> True, "message" -> message|>;

aimDiracSCFInputFunctional[lines_List] := Module[{directives, index, rest, tokens, functional = ""},
  directives = Flatten[Position[lines, l_String /; StringStartsQ[l, RegularExpression["(?i)\\s*\\.DFT(\\s|\\z)"]], {1}, Heads -> False]];
  If[directives === {}, Return[Null, Module]];
  If[Length[directives] =!= 1, Return[refusal["multiple .DFT directives are unsupported"], Module]];
  index = First[directives];
  rest = StringTrim[StringReplace[lines[[index]], RegularExpression["(?i)\\A\\s*\\.DFT\\s*"] -> "", 1]];
  If[rest =!= "",
    tokens = StringSplit[rest];
    If[Length[tokens] =!= 1, Return[refusal["only an exact .DFT PBE functional is supported"], Module]];
    functional = First[tokens],
    Do[
      With[{v = StringTrim[following]},
        If[v === "" || StringStartsQ[v, "!"] || StringStartsQ[v, "#"], Continue[]];
        tokens = StringSplit[v];
        If[Length[tokens] =!= 1, Return[refusal["only an exact .DFT PBE functional is supported"], Module]];
        functional = First[tokens];
        Break[]],
      {following, lines[[index + 1 ;;]]}]];
  If[functional === "", Return[refusal[".DFT directive lacks a functional"], Module]];
  If[ToUpperCase[functional] =!= "PBE",
    Return[refusal["unsupported DIRAC DFT functional '" <> functional <> "'; only PBE is supported"], Module]];
  "PBE"
];

$floatPattern = "[+-]?(?:\\d+(?:\\.\\d*)?|\\.\\d+)(?:[EeDd][+-]?\\d+)?";

floatToken[s_String] := Module[{r = AIMDirac`aimDiracReals[s]}, If[ListQ[r] && Length[r] === 1, First[r], $Failed]];

aimDiracSCFParseOutput[text_String] := Module[{functionals, weights = <||>, found, energies, w, e},
  functionals = StringCases[text, RegularExpression["(?mi)^\\s*\\*\\s*Kohn-Sham calculation using the xc functional:\\s*(\\S+)\\s*$"] -> "$1"];
  If[Length[functionals] =!= 1 || ToUpperCase[First[functionals]] =!= "PBE",
    Return[refusal["native output must identify exactly one Kohn-Sham PBE calculation"], Module]];
  Do[
    found = StringCases[text, RegularExpression["(?mi)^\\s*" <> component <> "\\s*:\\s*(" <> $floatPattern <> ")\\s*$"] -> "$1"];
    If[Length[found] =!= 1,
      Return[refusal["native output must report exactly one " <> component <> " component weight"], Module]];
    w = floatToken[First[found]];
    If[w === $Failed, Return[refusal["native output has invalid " <> component <> " weight"], Module]];
    If[!realQ[w] || !atMost[Abs[w - 1.], 5.*^-6],
      Return[refusal["native output " <> component <> " weight is not exactly unit PBE"], Module]];
    weights[component] = w,
    {component, {"PBEx", "PBEC"}}];
  energies = StringCases[text, RegularExpression["(?mi)^\\s*Total energy\\s*:\\s*(" <> $floatPattern <> ")\\s*$"] -> "$1"];
  If[Length[energies] =!= 1, Return[refusal["native output must contain exactly one total energy"], Module]];
  e = floatToken[First[energies]];
  If[e === $Failed, Return[refusal["native output total energy is invalid"], Module]];
  If[!realQ[e], Return[refusal["native output total energy is non-finite"], Module]];
  <|"functional" -> "PBE", "exchange_component" -> "PBEx", "exchange_weight" -> weights["PBEx"],
    "correlation_component" -> "PBEC", "correlation_weight" -> weights["PBEC"], "energy_hartree" -> e|>
];

(* ------------------------------------------------------------------------------------------------------------ *)
(* Probe points                                                                                                 *)
(* ------------------------------------------------------------------------------------------------------------ *)

(* the generalized golden ratio of three dimensions, the real root of x^4 = x + 1 above 1, to 40 digits *)
$phi3 = N[Root[#^4 - # - 1 &, 2], 40];

aimDiracSCFProbePoints[atoms_List] := Module[
  {offsets = {{0., 0., 0.}, {0.07, 0., 0.}, {0., 0.11, 0.}, {0., 0., 0.19}}, pts, mid, lo, hi, g, alpha},
  pts = Flatten[Table[a + o, {a, atoms}, {o, offsets}], 1];
  If[Length[atoms] > 1,
    mid = 0.5 (atoms[[1]] + atoms[[2]]);
    pts = Join[pts, Table[mid + v, {v, {{0., 0., 0.}, {0.13, 0.02, 0.}, {-0.08, 0.17, 0.05}}}]]];
  lo = Min /@ Transpose[atoms] - 2.5;
  hi = Max /@ Transpose[atoms] + 2.5;
  g = $phi3;
  alpha = {1/g, 1/g^2, 1/g^3};
  Join[pts, Table[lo + (hi - lo) Table[N[FractionalPart[1/2 + i alpha[[d]]]], {d, 3}], {i, 64}]]
];

(* The values of the unnormalized Cartesian primitives x^lx y^ly z^lz exp(-alpha r^2) about their atoms, at the points:
   a (points x primitives) array. A power of 0 is 1, also at 0. An exponential below exp(-150), about 1e-65, is set to 0,
   so that the array holds machine numbers only (Wolfram would otherwise carry exp(-1000) as a number beyond the machine
   range, which the checks refuse); the same array serves both sides of the comparison, and the terms that this drops
   are below 1e-57 of a density that is compared to 2e-10. *)
primitiveValues[points_List, centers_List, lmn_List, exps_List, atomCoords_List] := Transpose[Table[
  Module[{c = atomCoords[[centers[[p]]]], d, ex = lmn[[p]], a},
    d = {points[[All, 1]] - c[[1]], points[[All, 2]] - c[[2]], points[[All, 3]] - c[[3]]};
    a = (d[[1]]^2 + d[[2]]^2 + d[[3]]^2) exps[[p]];
    (If[ex[[1]] == 0, 1., d[[1]]^ex[[1]]]) (If[ex[[2]] == 0, 1., d[[2]]^ex[[2]]]) (If[ex[[3]] == 0, 1., d[[3]]^ex[[3]]]) *
      (If[# > 150., 0., Exp[-#]] & /@ a)],
  {p, Length[exps]}]];

(* ------------------------------------------------------------------------------------------------------------ *)
(* JSON in the form of Python's json.dumps(indent=2, sort_keys=True)                                            *)
(* ------------------------------------------------------------------------------------------------------------ *)

jsonString[s_String] := "\"" <> StringJoin[Map[Function[ch,
  With[{code = First[ToCharacterCode[ch]]},
    Which[
      ch === "\"", "\\\"", ch === "\\", "\\\\", ch === "\n", "\\n", ch === "\r", "\\r", ch === "\t", "\\t",
      ch === "\b", "\\b", ch === "\f", "\\f",
      code > 65535, With[{c = code - 65536},
        "\\u" <> IntegerString[55296 + Quotient[c, 1024], 16, 4] <> "\\u" <> IntegerString[56320 + Mod[c, 1024], 16, 4]],
      code < 32 || code > 126, "\\u" <> IntegerString[code, 16, 4],
      True, ch]]], Characters[s]]] <> "\"";

(* Python's repr of a double, which is what json.dumps writes: the fewest significant digits that read back to the same
   double, and among the decimals of that length the one nearest the double, in Python's layout. All of it is exact
   arithmetic: the double is taken as the rational that it equals (SetPrecision[x, Infinity]; Rationalize[x, 0] only gives
   a simple rational near it), the reals that round to it form an interval whose ends lie half the spacing of the doubles
   away (a quarter below a power of two, where the spacing halves) and belong to it when its mantissa is even, and a
   decimal of p digits is accepted when it lies in the interval. The nearest decimal of p digits may lie outside the
   interval while its neighbor lies inside, below a power of two, so the neighbors are tried too. No conversion of
   Wolfram's from a decimal to a double enters. The layout is a decimal point with at least one digit after it, and the
   exponent form (e-05, e+16) when the decimal point lies at or before the fourth place to the left of the first digit, or
   beyond the sixteenth place to the right of it. *)
jsonReal[x_Real] := Module[{a, r, e10, e2, ulp, lo, hi, evenQ, found = None, p, scale, m0, cands, m, ex, ds, n, decpt, body, sign = If[x < 0., "-", ""]},
  If[!MachineNumberQ[x], Return[jsonReal[N[x]], Module]];
  If[!realQ[x], Return["null", Module]];
  If[x == 0., Return["0.0", Module]];
  a = Abs[x];
  r = SetPrecision[a, Infinity];
  e10 = Floor[Log10[N[r, 30]]];
  While[10^e10 > r, e10--];
  While[10^(e10 + 1) <= r, e10++];
  e2 = Floor[Log2[N[r, 30]]];
  While[2^e2 > r, e2--];
  While[2^(e2 + 1) <= r, e2++];
  ulp = 2^(Max[e2, -1022] - 52);
  evenQ = EvenQ[r/ulp];
  lo = r - If[r == 2^e2 && e2 > -1022, ulp/4, ulp/2];
  hi = r + ulp/2;
  Do[
    scale = 10^(e10 - p + 1);
    m0 = Round[r/scale];
    cands = Select[{m0, m0 + 1, m0 - 1}, 10^(p - 1) <= # <= 10^p && If[evenQ, lo <= # scale <= hi, lo < # scale < hi] &];
    If[cands =!= {},
      m = First[SortBy[cands, Abs[# scale - r] &]];
      ex = e10;
      If[m == 10^p, m = 10^(p - 1); ex = e10 + 1];
      found = {m, ex}; Break[]],
    {p, 17}];
  If[found === None, found = {m0, e10}];
  ds = StringReplace[IntegerString[found[[1]]], RegularExpression["0+$"] -> ""];
  n = StringLength[ds];
  decpt = found[[2]] + 1;
  body = If[decpt <= -4 || decpt > 16,
    StringTake[ds, 1] <> If[n > 1, "." <> StringDrop[ds, 1], ""] <> "e" <> If[found[[2]] < 0, "-", "+"] <> If[Abs[found[[2]]] < 10, "0", ""] <> ToString[Abs[found[[2]]]],
    Which[
      decpt <= 0, "0." <> StringJoin[ConstantArray["0", -decpt]] <> ds,
      decpt >= n, ds <> StringJoin[ConstantArray["0", decpt - n]] <> ".0",
      True, StringTake[ds, decpt] <> "." <> StringDrop[ds, decpt]]];
  sign <> body];

(* Python sorts keys by code point, a key before every longer key that begins with it; Wolfram's own order of lists puts the
   shorter first, so the codes are padded with -1 to one length *)
pySortedKeys[a_Association] := Module[{keys = ToString /@ Keys[a], n},
  n = Max[Append[StringLength /@ keys, 1]];
  Keys[a][[Ordering[PadRight[ToCharacterCode[#], n, -1] & /@ keys]]]];

jsonValue[x_, indent_Integer] := Module[{pad = StringJoin[ConstantArray["  ", indent + 1]], padEnd = StringJoin[ConstantArray["  ", indent]]},
  Which[
    AssociationQ[x],
      If[Length[x] == 0, "{}",
        "{\n" <> StringRiffle[(pad <> jsonString[ToString[#]] <> ": " <> jsonValue[x[#], indent + 1]) & /@ pySortedKeys[x], ",\n"] <> "\n" <> padEnd <> "}"],
    ListQ[x],
      If[Length[x] == 0, "[]",
        "[\n" <> StringRiffle[(pad <> jsonValue[#, indent + 1]) & /@ x, ",\n"] <> "\n" <> padEnd <> "]"],
    x === True, "true", x === False, "false", x === Null || MissingQ[x], "null",
    IntegerQ[x], ToString[x],
    Head[x] === Real, jsonReal[x],
    NumberQ[x] && Head[x] =!= Complex, jsonReal[N[x]],
    StringQ[x], jsonString[x],
    True, jsonString[ToString[x, InputForm]]]
];

aimDiracSCFReceiptJSON[receipt_Association] := jsonValue[receipt, 0];

aimDiracSCFWriteReceipt[path_String, receipt_Association] := (
  If[!DirectoryQ[DirectoryName[path]], CreateDirectory[DirectoryName[path], CreateIntermediateDirectories -> True]];
  Export[path, aimDiracSCFReceiptJSON[receipt] <> "\n", "Text", CharacterEncoding -> "UTF-8"];
  path);

(* ------------------------------------------------------------------------------------------------------------ *)
(* The WFX container of a 4C-DC SCF reference                                                                   *)
(* ------------------------------------------------------------------------------------------------------------ *)

sectionOrRefuse[text_String, tag_String] := With[{s = AIMDirac`aimDiracSection[text, tag]},
  If[MissingQ[s], refuse["fail", "wfx_container", "WFX requires exactly one <" <> tag <> "> block"], StringTrim[s]]];

realsOrRefuse[s_String, what_String] := With[{r = AIMDirac`aimDiracReals[s]},
  If[r === $Failed, refuse["fail", "wfx_container", "WFX numeric block contains an invalid or non-finite value (" <> what <> ")"], r]];

(* integers as numpy reads them: whole-number tokens only *)
intsOrRefuse[s_String, what_String] := Module[{t = StringSplit[s]},
  If[!AllTrue[t, StringMatchQ[#, RegularExpression["[+-]?[0-9]+"]] &],
    refuse["fail", "wfx_container", "WFX numeric block contains an invalid value (" <> what <> ")"]];
  ToExpression /@ t];

oneIntOrRefuse[text_String, tag_String] := With[{v = intsOrRefuse[sectionOrRefuse[text, tag], tag]},
  If[Length[v] =!= 1, refuse["fail", "wfx_container", "WFX <" <> tag <> "> must contain one integer"], First[v]]];

parseWFX[text_String] := Module[
  {ham, mode, nAtoms, nElectrons, atomicNumbers, charges, coords, netCharge, nL, pL, nS, pS, section, ids = {}, energies = {},
   occupations = {}, shells = {}, large = {}, small = {}, ensembleRows, ensemble, weight, energy, rdmSection, rdmBlocks, folded,
   po, pc, pairText, head, lq, sq, posL, posS},
  ham = StringSplit[sectionOrRefuse[text, "Relativistic Hamiltonian"]];
  If[ham === {} || ToUpperCase[First[ham]] =!= "4C-DC",
    refuse["unsupported", "wfx_hamiltonian", "unsupported Hamiltonian/picture '" <> If[ham === {}, "empty", First[ham]] <> "'; requires native 4C-DC"]];
  mode = ToUpperCase[StringTrim[sectionOrRefuse[text, "Kramers Symmetry Mode"]]];
  If[mode =!= "KR", refuse["unsupported", "wfx_kramers_mode", "unsupported Kramers mode '" <> mode <> "'; requires KR"]];
  nAtoms = oneIntOrRefuse[text, "Number of Nuclei"];
  nElectrons = oneIntOrRefuse[text, "Number of Electrons"];
  atomicNumbers = intsOrRefuse[sectionOrRefuse[text, "Atomic Numbers"], "Atomic Numbers"];
  charges = realsOrRefuse[sectionOrRefuse[text, "Nuclear Charges"], "Nuclear Charges"];
  coords = realsOrRefuse[sectionOrRefuse[text, "Nuclear Cartesian Coordinates"], "Nuclear Cartesian Coordinates"];
  netCharge = With[{v = realsOrRefuse[sectionOrRefuse[text, "Net Charge"], "Net Charge"]}, If[v === {}, refuse["fail", "wfx_container", "empty net charge"], First[v]]];
  If[Mod[Length[coords], 3] =!= 0, refuse["fail", "wfx_nuclei", "WFX nuclear or electron counts are inconsistent"]];
  coords = Partition[coords, 3];
  If[!(nAtoms > 0 && Length[atomicNumbers] === nAtoms && Length[charges] === nAtoms && Length[coords] === nAtoms && nElectrons > 0),
    refuse["fail", "wfx_nuclei", "WFX nuclear or electron counts are inconsistent"]];
  If[!atMost[Abs[Total[charges] - netCharge - nElectrons], 1.*^-8],
    refuse["fail", "wfx_nuclei", "WFX electron count disagrees with nuclear charge and net charge"]];
  nL = oneIntOrRefuse[text, "Number of Primitives"];
  pL = <|"centers" -> intsOrRefuse[sectionOrRefuse[text, "Primitive Centers"], "Primitive Centers"],
    "types" -> intsOrRefuse[sectionOrRefuse[text, "Primitive Types"], "Primitive Types"],
    "exponents" -> realsOrRefuse[sectionOrRefuse[text, "Primitive Exponents"], "Primitive Exponents"]|>;
  nS = oneIntOrRefuse[text, "Small Component Primitive Count"];
  pS = <|"centers" -> intsOrRefuse[sectionOrRefuse[text, "Small Component Primitive Centers"], "Small Component Primitive Centers"],
    "types" -> intsOrRefuse[sectionOrRefuse[text, "Small Component Primitive Types"], "Small Component Primitive Types"],
    "exponents" -> realsOrRefuse[sectionOrRefuse[text, "Small Component Primitive Exponents"], "Small Component Primitive Exponents"]|>;
  If[!(nS > 0 && AllTrue[Values[pL], Length[#] === nL &] && AllTrue[Values[pS], Length[#] === nS &]),
    refuse["fail", "wfx_primitives", "WFX large/small primitive arrays have inconsistent sizes"]];

  section = sectionOrRefuse[text, "Kramers Spinor Quaternion Coefficients"];
  po = StringPosition[section, "<Kramers Pair>"];
  pc = StringPosition[section, "</Kramers Pair>"];
  If[po === {} || Length[po] =!= Length[pc] || !AllTrue[Range[Length[po]], po[[#, 2]] < pc[[#, 1]] && (# == Length[po] || pc[[#, 2]] < po[[# + 1, 1]]) &],
    refuse["fail", "wfx_pairs", "WFX has no Kramers-pair coefficient records"]];
  Do[
    pairText = StringTake[section, {po[[index, 2]] + 1, pc[[index, 1]] - 1}];
    head = StringCases[pairText, RegularExpression["(?m)^\\s*([0-9]+)\\s+(\\S+)\\s+(\\S+)\\s+(-?[0-9]+)\\s*$"] -> {"$1", "$2", "$3", "$4"}, 1];
    If[head === {}, refuse["fail", "wfx_pairs", "WFX Kramers pair " <> ToString[index] <> " has an invalid header"]];
    head = First[head];
    With[{e = floatToken[head[[2]]], o = floatToken[head[[3]]]},
      If[e === $Failed || o === $Failed,
        refuse["fail", "wfx_pairs", "WFX Kramers pair " <> ToString[index] <> " has invalid energy or occupation"]];
      If[!(ToExpression[head[[1]]] === index && realQ[e] && 0. <= o <= 2.),
        refuse["fail", "wfx_pairs", "WFX Kramers pair " <> ToString[index] <> " has invalid ordinal or occupation"]];
      AppendTo[energies, e]; AppendTo[occupations, o]];
    AppendTo[ids, index];
    AppendTo[shells, ToExpression[head[[4]]]];
    posL = {StringPosition[pairText, "<Large Quaternion Q0 Q1 Q2 Q3>"], StringPosition[pairText, "</Large Quaternion Q0 Q1 Q2 Q3>"]};
    posS = {StringPosition[pairText, "<Small Quaternion Q0 Q1 Q2 Q3>"], StringPosition[pairText, "</Small Quaternion Q0 Q1 Q2 Q3>"]};
    If[Length[posL[[1]]] =!= 1 || Length[posL[[2]]] =!= 1 || Length[posS[[1]]] =!= 1 || Length[posS[[2]]] =!= 1,
      refuse["fail", "wfx_pairs", "WFX Kramers pair " <> ToString[index] <> " lacks a large or small quaternion block"]];
    lq = realsOrRefuse[StringTake[pairText, {posL[[1, 1, 2]] + 1, posL[[2, 1, 1]] - 1}], "large quaternion block"];
    sq = realsOrRefuse[StringTake[pairText, {posS[[1, 1, 2]] + 1, posS[[2, 1, 1]] - 1}], "small quaternion block"];
    If[Length[lq] =!= 4 nL || Length[sq] =!= 4 nS,
      refuse["fail", "wfx_pairs", "WFX Kramers pair " <> ToString[index] <> " quaternion dimensions are invalid"]];
    AppendTo[large, Partition[lq, 4]];
    AppendTo[small, Partition[sq, 4]],
    {index, Length[po]}];

  ensembleRows = Select[StringTrim /@ splitLines[sectionOrRefuse[text, "State Ensemble Metadata"]], # =!= "" &];
  If[Length[ensembleRows] =!= 2 || ensembleRows[[1]] =!= "1",
    refuse["fail", "wfx_ensemble", "SCF WFX requires exactly one ensemble metadata row"]];
  ensemble = StringSplit[ensembleRows[[2]]];
  If[Length[ensemble] < 6, refuse["fail", "wfx_ensemble", "SCF WFX ensemble row is incomplete"]];
  weight = floatToken[ensemble[[4]]]; energy = floatToken[ensemble[[5]]];
  If[weight === $Failed || energy === $Failed,
    refuse["fail", "wfx_ensemble", "SCF WFX ensemble row has invalid weight or energy"]];
  If[!(realQ[weight] && realQ[energy] && atMost[Abs[weight - 1.], 1.*^-12]),
    refuse["fail", "wfx_ensemble", "SCF WFX ensemble must contain one finite unit-weight state"]];

  rdmSection = sectionOrRefuse[text, "State Specific 1-RDMs"];
  rdmBlocks = {StringPosition[rdmSection, "<RDM Block>"], StringPosition[rdmSection, "</RDM Block>"]};
  If[Length[rdmBlocks[[1]]] =!= 1 || Length[rdmBlocks[[2]]] =!= 1 ||
      !StringContainsQ[StringTake[rdmSection, {rdmBlocks[[1, 1, 2]] + 1, rdmBlocks[[2, 1, 1]] - 1}], RegularExpression["(?m)^\\s*1\\s+CI_UNRELAXED\\s*$"]],
    refuse["fail", "wfx_container", "SCF WFX container must be ordinal 1 / CI_UNRELAXED"]];
  folded = ToLowerCase[text];
  If[StringContainsQ[folded, "<cosci trdm density provenance>"] || StringContainsQ[folded, "<kramers state specific spinor 1-rdms>"] ||
      StringContainsQ[folded, "<krci luciarel density provenance>"],
    refuse["fail", "wfx_container", "WFX contains a selected correlated spinor state, not a plain SCF reference"]];
  <|"hamiltonian" -> "4C-DC", "kramers_mode" -> mode, "n_electrons" -> nElectrons, "atomic_numbers" -> atomicNumbers,
    "nuclear_charges" -> charges, "coords" -> coords, "net_charge" -> netCharge,
    "prim_l" -> pL, "prim_s" -> pS, "pair_ids" -> ids, "pair_energies" -> energies, "pair_occupations" -> occupations,
    "pair_shells" -> shells, "q_l" -> large, "q_s" -> small, "ensemble" -> ensemble, "ensemble_weight" -> weight,
    "ensemble_energy" -> energy, "title" -> sectionOrRefuse[text, "Title"]|>
];

(* ------------------------------------------------------------------------------------------------------------ *)
(* Capture result                                                                                               *)
(* ------------------------------------------------------------------------------------------------------------ *)

checkCapture[path_, checkpointHash_String, wfxHash_String, nativeOutput_] := Module[
  {data, h5Hashes = {}, wfxHashes = {}, artifacts = <||>, outputs, lineage, after, records, outputHashes, outName, outHash, prov, files,
   nativeOutputRecord = Null, row},
  If[path === None, Return[Null, Module]];
  (* the bytes must be valid UTF-8, as Python's read_text needs; the JSON is then imported from the file, which keeps non-ASCII text *)
  data = If[StringQ[readUTF8[path]], Quiet[Check[Import[path, "RawJSON"], $Failed]], $Failed];
  If[!AssociationQ[data], refuse["fail", "capture_binding", "cannot read capture result " <> ToString[path]]];
  outputs = Lookup[data, "output_artifacts_sha256", <||>];
  If[AssociationQ[outputs],
    KeyValueMap[Function[{key, value},
      If[StringQ[value],
        If[StringEndsQ[ToLowerCase[key], ".h5"], AppendTo[h5Hashes, value]];
        If[StringEndsQ[ToLowerCase[key], ".wfx"], AppendTo[wfxHashes, value]];
        artifacts[key] = <|"sha256" -> value|>]], outputs]];
  lineage = Lookup[data, "output_checkpoint_lineage", <||>];
  after = If[AssociationQ[lineage], Lookup[lineage, "after_invocation", <||>], <||>];
  If[AssociationQ[after] && StringQ[Lookup[after, "sha256", Null]], AppendTo[h5Hashes, after["sha256"]]];
  records = Lookup[data, "wfx", {}];
  If[ListQ[records], Scan[If[AssociationQ[#] && StringQ[Lookup[#, "sha256", Null]], AppendTo[wfxHashes, #["sha256"]]] &, records]];
  If[nativeOutput =!= None,
    outName = FileNameTake[nativeOutput];
    outHash = AIMDirac`aimDiracDigest[nativeOutput];
    outputHashes = If[AssociationQ[outputs],
      Association[Select[Normal[outputs], StringQ[#[[1]]] && StringEndsQ[ToLowerCase[#[[1]]], ".out"] && StringQ[#[[2]]] &]], <||>];
    prov = Lookup[data, "native_output_provenance", Null];
    files = Lookup[data, "files", Null];
    If[Lookup[data, "native_output_path", Null] =!= outName || Length[outputHashes] =!= 1 || !KeyExistsQ[outputHashes, outName] ||
        outputHashes[outName] =!= outHash || !ListQ[files] || !MemberQ[files, outName] || !AssociationQ[prov] ||
        Sort[Keys[prov]] =!= {"path", "sha256", "status"} || prov["status"] =!= "captured" || prov["path"] =!= outName || prov["sha256"] =!= outHash,
      refuse["fail", "capture_binding", "native output is not the sole digest-bound captured output"]];
    nativeOutputRecord = <|"path" -> ExpandFileName[nativeOutput], "basename" -> outName, "sha256" -> outHash, "capture_status" -> "captured"|>];
  Do[
    row = Lookup[data, name, Null];
    If[AssociationQ[row] && StringQ[Lookup[row, "sha256", Null]],
      artifacts[name] = <|"path" -> ToString[Lookup[row, "path", ""]], "sha256" -> row["sha256"]|>;
      If[name === "native_scf_checkpoint", AppendTo[h5Hashes, row["sha256"]]];
      If[MemberQ[{"native_wfx", "expanded_wfx"}, name], AppendTo[wfxHashes, row["sha256"]]]],
    {name, {"native_scf_checkpoint", "native_wfx", "expanded_wfx", "effective_input", "geometry", "native_output", "pam_log",
      "dirac_source_executable", "pam_source_executable"}}];
  If[h5Hashes =!= {} && !MemberQ[h5Hashes, checkpointHash], refuse["fail", "capture_binding", "checkpoint digest does not match its capture result"]];
  If[wfxHashes =!= {} && !MemberQ[wfxHashes, wfxHash], refuse["fail", "capture_binding", "WFX digest does not match its capture result"]];
  Join[<|"path" -> ExpandFileName[path], "sha256" -> AIMDirac`aimDiracDigest[path],
    "checkpoint_digest_bound" -> If[h5Hashes =!= {}, MemberQ[h5Hashes, checkpointHash], False],
    "wfx_digest_bound" -> If[wfxHashes =!= {}, MemberQ[wfxHashes, wfxHash], False],
    "artifacts" -> artifacts,
    "capture_status" -> Lookup[data, "status", Lookup[data, "returncode", Null]]|>,
    If[nativeOutput =!= None, <|"native_output" -> nativeOutputRecord|>, <||>]]
];

(* ------------------------------------------------------------------------------------------------------------ *)
(* The checkpoint                                                                                               *)
(* ------------------------------------------------------------------------------------------------------------ *)

(* the dataset names of a file, kept until the next verification starts (the names carry a leading slash or not) *)
$h5NameCache = <||>;
h5Names[file_String] := (
  If[!KeyExistsQ[$h5NameCache, file], $h5NameCache[file] = Quiet[Check[Import[file, {"HDF5", "Datasets"}], {}]]];
  $h5NameCache[file]);
h5HasGroup[file_String, prefix_String] := AnyTrue[h5Names[file], StringStartsQ[#, prefix <> "/"] || StringStartsQ[#, StringDrop[prefix, 1] <> "/"] &];

h5Read[file_String, name_String] := AIMDirac`aimDiracHDF5[file, name];
h5First[x_] := If[ListQ[x], If[Length[Flatten[x]] >= 1, First[Flatten[x]], Missing["Empty"]], x];

h5Has[file_String, name_String] := MemberQ[h5Names[file], name] || MemberQ[h5Names[file], StringDrop[name, 1]];

(* The rows of an embedded text dataset, as Python's _h5_text_rows has them: the dataset must be one-dimensional (a single string,
   a table of strings or a ragged list is refused), and one that exists but that the HDF5 import cannot read, which is what bytes
   that are not valid UTF-8 do to it, is refused. Elements that are not text are written as text and then fail to match. *)
h5Rows[file_String, name_String] := Module[{x = h5Read[file, name]},
  Which[
    MissingQ[x],
      refuse["unsupported", "embedded_input", "embedded input " <> name <> If[h5Has[file, name], " is not valid UTF-8 text", " is missing"]],
    ListQ[x] && AllTrue[x, !ListQ[#] &], If[AllTrue[x, StringQ], x, ToString /@ x],
    True, refuse["unsupported", "embedded_input", "embedded input " <> name <> " must be a vector"]]];

aoGroup[file_String, group_String] := Module[{get = Function[n, h5Read[file, group <> "/" <> n]], r},
  r = <|"n_ao" -> h5First[get["n_ao"]], "n_shells" -> h5First[get["n_shells"]], "orbmom" -> Flatten[{get["orbmom"]}],
    "n_prim" -> Flatten[{get["n_prim"]}], "n_cont" -> Flatten[{get["n_cont"]}], "center" -> Flatten[{get["center"]}],
    "exponents" -> Flatten[{get["exponents"]}], "contractions" -> Flatten[{get["contractions"]}]|>;
  If[AnyTrue[Values[r], MissingQ[#] || (ListQ[#] && AnyTrue[#, MissingQ]) &], $Failed, r]];

sha256Bytes[data_List, type_String] := IntegerString[Hash[ExportByteArray[Flatten[data], type, ByteOrdering -> -1], "SHA256"], 16, 64];

(* Python's _relative_error: the largest difference, and the largest difference scaled by atol + rtol max(|a|, |b|) *)
relativeError[a_List, b_List, atol_, rtol_] := Module[{d = Abs[a - b], limit = atol + rtol Max[Abs[#1], Abs[#2]] & @@@ Transpose[{a, b}]},
  <|"max_abs_difference" -> If[d === {}, 0., Max[d]],
    "max_scaled_difference" -> If[d === {}, 0., Max[MapThread[If[#2 > 0., #1/#2, 0.] &, {d, limit}]]],
    "atol" -> atol, "rtol" -> rtol|>];

(* ------------------------------------------------------------------------------------------------------------ *)
(* The verifier                                                                                                 *)
(* ------------------------------------------------------------------------------------------------------------ *)

(* The Wolfram code that makes a receipt: the script that was run (when given), this package and the package of the
   readers. The record names them in that order and gives the SHA-256 of their bytes concatenated in that order, which
   is what `cat script package readers | sha256sum` prints. *)
verifierFiles[script_] := Join[If[StringQ[script], {script}, {}], {$packagePath, FileNameJoin[{DirectoryName[$packagePath], "AIMDirac.wl"}]}];

(* The bytes of a file, read through a stream of its own. The script that is running holds a text stream on its own file,
   and ReadByteArray of a file name would reuse that stream and refuse it. *)
fileByteArray[path_String] := Module[{stream = Quiet[OpenRead[path, BinaryFormat -> True]], bytes},
  If[Head[stream] =!= InputStream, Return[$Failed, Module]];
  bytes = ReadByteArray[stream];
  Close[stream];
  Which[Head[bytes] === ByteArray, bytes, bytes === EndOfFile, ByteArray[{}], True, $Failed]];
fileBytes[path_String] := With[{b = fileByteArray[path]}, If[ByteArrayQ[b], Normal[b], $Failed]];

(* The text of a file as Python's Path.read_text(encoding="utf-8") reads it, or $Failed. The bytes must be valid UTF-8: Wolfram's
   decoder turns a bad byte into the character of that code (a lone FF into U+00FF), and the encoding of the text then differs from
   the bytes, while a valid U+FFFD encodes to the bytes it came from. A lone surrogate, which Wolfram decodes and Python refuses, is
   refused here. A line end of \r\n or \r becomes \n, as universal newlines do. *)
surrogateQ[text_String] := With[{c = ToCharacterCode[text]}, Total[UnitStep[c - 55296] UnitStep[57343 - c]] > 0];
readUTF8[path_String] := Module[{bytes = fileByteArray[path], text},
  If[!ByteArrayQ[bytes], Return[$Failed, Module]];
  text = Quiet[ByteArrayToString[bytes, "UTF-8"]];
  If[!StringQ[text] || StringToByteArray[text, "UTF-8"] =!= bytes || surrogateQ[text], Return[$Failed, Module]];
  StringReplace[text, {"\r\n" -> "\n", "\r" -> "\n"}]];

textOrRefuse[path_String, message_String] := With[{t = readUTF8[path]}, If[StringQ[t], t, refuse["not-run", "input_files_readable", message]]];

verifierRecord[schema_String, script_] := Module[{files = verifierFiles[script], contents},
  contents = fileBytes /@ files;
  If[MemberQ[contents, $Failed], refuse["not-run", "verifier_files_present", "cannot read the verifier files " <> StringRiffle[files, ", "]]];
  <|"schema" -> schema, "basename" -> StringRiffle[FileNameTake /@ files, "+"],
    "sha256" -> IntegerString[Hash[ByteArray[Join @@ contents], "SHA256"], 16, 64]|>];

Options[aimDiracSCFVerify] = {"CaptureResult" -> None, "ExpectedCheckpointSHA256" -> None, "ExpectedWFXSHA256" -> None,
  "NativeOutput" -> None, "C" -> True, "VerifierScript" -> None};

(* the 3 x 3 pieces of the numerical check, from either stack *)
scfCheck[useC_, nP_, nL_, nS_, nProbe_, wOcc_, nOcc_, wEn_, nEn_, wL_, nLg_, wS_, nSm_, lVal_, sVal_] := Module[{nat, cc = Missing["NotRun"], args},
  args = {nP, nL, nS, nProbe, wOcc, nOcc, wEn, nEn, wL, nLg, wS, nSm, lVal, sVal, None};
  nat = AIM`aimStateCheckSCF @@ args;
  If[useC, cc = AIMC`aimCStateCheckSCF @@ args];
  <|"native" -> nat, "c" -> cc, "report" -> If[useC && AssociationQ[cc], cc, nat]|>];

(* The largest entry of a primitive 1-RDM D(p, q) = sum_k n_k sum_c Q[k][p][c] Q[k][q][c]. D is positive semidefinite, so no
   entry is larger in magnitude than the largest diagonal entry, D(p, p) = sum_k n_k sum_c Q[k][p][c]^2, which is cheap. *)
gramScale[occupations_List, q_List] := Max[Total[MapThread[#1 Total[#2^2, {2}] &, {occupations, q}]]];

(* The native Wolfram report and libaim's: equal integers (the verdicts and the counts), and reals that differ by at most
   1e-10 plus 1e-10 of the value, except for the three fields whose rebuild differences are roundoff of sums.
   - The largest differences of the large and the small 1-RDM are roundoff of sums of 4 nPairs products each, the two stacks
     sum in different orders, and four sums enter the difference of two matrices, so their results may differ by 16 nPairs
     machine epsilons of the largest entry of the matrix (gramScale), at least 1e-10. The entries are as large as 8e4 for
     the large component of BrH and 4.9e9 for its small component, where one unit of roundoff is 1.5e-11 and 9.5e-7.
   - The absolute difference of the densities at the probes carries no scale in the report, so it is not compared; the
     scaled difference, which divides it by the tolerance at the probe (2e-10 + 2e-11 rho), is: its roundoff is a few
     millionths of the tolerance, and the stacks may differ by a thousandth of it.
   - The four verdicts (occupations_match, energies_match, rdm_match, density_match) are integers in each report and must be
     equal. A floor on a real field therefore cannot hide a disagreement about a verdict: if the two stacks decided a
     tolerance differently, an integer would differ and the agreement clause would fail. The reals are the numbers behind the
     verdicts, and the floors only say how far two sums in a different order may differ.
   floors holds the floors of the first kind, by field. *)
$agreementFloor = <|"density_max_scaled" -> 1.*^-3|>;
$agreementSkipped = {"density_max_abs"};
reportAgreement[nat_, cc_, floors_Association : <||>] := Module[{bad = {}},
  If[!(AssociationQ[nat] && AssociationQ[cc] && Sort[Keys[nat]] === Sort[Keys[cc]]),
    Return[<|"ok" -> False, "fields_differing" -> {}, "reason" -> "a report is missing or the keys differ"|>, Module]];
  KeyValueMap[Function[{k, a},
    With[{b = cc[k]},
      Which[
        MemberQ[$agreementSkipped, k], Null,
        IntegerQ[a] || IntegerQ[b], If[a =!= b, AppendTo[bad, k]],
        True, If[!TrueQ[Abs[a - b] <= Lookup[floors, k, Lookup[$agreementFloor, k, 1.*^-10]] + 1.*^-10 Abs[b]], AppendTo[bad, k]]]]], nat];
  <|"ok" -> (bad === {}), "fields_differing" -> bad|>];

(* the fixed Kramers phases and the rotation of the pair coefficients, as phase_rotate_quaternion_pairs *)
fixedPhases[n_Integer] := Table[Pi (2 FractionalPart[N[k (Sqrt[5] - 1)/2, 20]] - 1), {k, n}] // N;
rotatePairs[q_List, phases_List] := MapThread[Function[{pair, phi},
  Module[{c = Cos[phi], s = Sin[phi]},
    Map[Function[v, {c v[[1]] - s v[[2]], s v[[1]] + c v[[2]], c v[[3]] + s v[[4]], -s v[[3]] + c v[[4]]}], pair]]], {q, phases}];

aimDiracSCFVerify[checkpoint_String, wfx_String, input_String, molecule_String, OptionsPattern[]] := Module[
  {t0 = AbsoluteTime[], useC = TrueQ[OptionValue["C"]], script = OptionValue["VerifierScript"], capturePath = OptionValue["CaptureResult"],
   nativeOutputPath = OptionValue["NativeOutput"], expCk = OptionValue["ExpectedCheckpointSHA256"], expWfx = OptionValue["ExpectedWFXSHA256"],
   clauses = {}, result, add},
  add[name_String, detail_ : Null] := AppendTo[clauses, cl[name, "pass", detail]];
  AIMDirac`aimDiracClearCache[];
  $h5NameCache = <||>;
  result = Catch[
    Module[
      {missing, ckHash, wfxHash, w, inputLines, moleculeLines, embeddedInput, embeddedMolecule, functional, method = Null, nativeOutputCheck = Null,
       nFsym, nMo, nPo, maxopr, largePath, smallPath, lg, sg, nAoL, nAoS, raw, denom, nComp, cAll, occ, eig, shellId, moMap, electronMask, nPairs,
       geometry, geomRaw, chargesRaw, charges, aligned, primL, primS, h5Energy, qNativeL, qNativeS, occNative, eigNative, probes, chiL, chiS, report,
       phaseReport, phases, wRotL, wRotS, native, fractional, deck, aoc, refKind, occupationMode, datasets, identity, sourcesRec, captureInfo,
       checks, schema, verifierSchema, claimScope, receipt, ag, elCount, nProbe, geometryCheck, expectedElectrons, orbmom},
      (* the inputs *)
      missing = Select[Join[{checkpoint, wfx, input, molecule}, If[capturePath =!= None, {capturePath}, {}], If[nativeOutputPath =!= None, {nativeOutputPath}, {}]],
        !FileExistsQ[#] &];
      If[missing =!= {}, refuse["not-run", "input_files_present", "cannot read " <> StringRiffle[missing, ", "]]];
      If[nativeOutputPath =!= None && capturePath === None, refuse["fail", "capture_binding", "KS-PBE verification requires a fresh capture result"]];
      ckHash = AIMDirac`aimDiracDigest[checkpoint];
      wfxHash = AIMDirac`aimDiracDigest[wfx];
      If[StringQ[expCk] && expCk =!= "" && ckHash =!= ToLowerCase[expCk],
        refuse["fail", "source_digests", "checkpoint digest differs from the requested exact source digest"]];
      If[StringQ[expWfx] && expWfx =!= "" && wfxHash =!= ToLowerCase[expWfx],
        refuse["fail", "source_digests", "WFX digest differs from the requested exact source digest"]];
      add["input_files_present"]; add["source_digests"];

      (* the WFX container: the Hamiltonian is the first refusal, as in the Python tool *)
      w = parseWFX[textOrRefuse[wfx, "cannot read UTF-8 WFX " <> ExpandFileName[wfx]]];
      add["wfx_container", <|"pairs" -> Length[w["pair_ids"]], "large_primitives" -> Length[w["prim_l"]["centers"]], "small_primitives" -> Length[w["prim_s"]["centers"]]|>];

      (* the checkpoint *)
      If[!h5HasGroup[checkpoint, "/result/wavefunctions/scf/mobasis"],
        refuse["unsupported", "checkpoint_scf_mobasis", "checkpoint lacks /result/wavefunctions/scf/mobasis"]];
      With[{status = h5First[h5Read[checkpoint, "/result/execution/status"]]},
        If[MissingQ[status] || status =!= 2, refuse["fail", "checkpoint_execution_status", "checkpoint does not have successful DIRAC execution status"]]];
      With[{x2c = h5First[h5Read[checkpoint, "/result/x2c_pct/active"]]},
        If[!MissingQ[x2c] && x2c === 1, refuse["unsupported", "checkpoint_no_x2c", "unsupported X2C picture-change data"]]];
      If[h5HasGroup[checkpoint, "/result/wavefunctions/scf/x2c_mobasis"], refuse["unsupported", "checkpoint_no_x2c", "unsupported X2C picture-change MO basis"]];
      If[!h5Has[checkpoint, "/input/dirac_inp"] || !h5Has[checkpoint, "/input/molecule_inp"],
        refuse["unsupported", "embedded_input", "checkpoint lacks embedded DIRAC input and molecule"]];
      inputLines = splitLines[textOrRefuse[input, "cannot read input or molecule source"]];
      moleculeLines = splitLines[textOrRefuse[molecule, "cannot read input or molecule source"]];
      embeddedInput = h5Rows[checkpoint, "/input/dirac_inp"];
      If[trimRight /@ embeddedInput =!= trimRight /@ inputLines, refuse["fail", "embedded_input", "supplied input does not match embedded checkpoint input"]];
      embeddedMolecule = h5Rows[checkpoint, "/input/molecule_inp"];
      If[trimRight /@ embeddedMolecule =!= trimRight /@ moleculeLines, refuse["fail", "embedded_input", "supplied molecule does not match embedded checkpoint molecule"]];
      add["embedded_input_and_molecule_match"];

      (* the type of the reference: a plain SCF reference, or an explicit Kohn-Sham PBE one with its native output *)
      functional = aimDiracSCFInputFunctional[inputLines];
      If[AssociationQ[functional], refuse["unsupported", "reference_type", functional["message"]]];
      If[functional === Null && nativeOutputPath =!= None,
        refuse["unsupported", "reference_type", "--ks-pbe-native-output requires an explicit .DFT PBE input"]];
      If[functional =!= Null && nativeOutputPath === None,
        refuse["unsupported", "reference_type", "explicit DFT input requires --ks-pbe-native-output; generic SCF identity is unsupported"]];
      If[functional === "PBE",
        nativeOutputCheck = aimDiracSCFParseOutput[textOrRefuse[nativeOutputPath, "cannot read UTF-8 native DIRAC output " <> ExpandFileName[nativeOutputPath]]];
        If[AssociationQ[nativeOutputCheck] && TrueQ[nativeOutputCheck["refused"]], refuse["fail", "reference_type", nativeOutputCheck["message"]]];
        method = <|"source_program" -> "DIRAC_KS_DFT", "family" -> "KOHN_SHAM_DFT", "functional" -> "PBE", "exchange_component" -> "PBEx",
          "exchange_weight" -> 1., "correlation_component" -> "PBEC", "correlation_weight" -> 1.|>];
      add["reference_type", If[method === Null, "SCF", "KS-PBE"]];

      (* the native orbitals: the datasets of the MO basis first, then the symmetry count, as the Python tool tests them. A dataset
         that is in the file and that the import cannot read holds a NaN or an infinity, which Python reads and does not refuse
         in the coefficients; it is refused here. *)
      Scan[Function[key,
        If[MissingQ[h5Read[checkpoint, "/result/wavefunctions/scf/mobasis/" <> key]],
          refuse["unsupported", "native_mobasis", If[h5Has[checkpoint, "/result/wavefunctions/scf/mobasis/" <> key],
            "native SCF mobasis dataset " <> key <> " cannot be read", "native SCF mobasis lacks " <> key]]]],
        {"n_mo", "n_po", "n_fsym", "orbitals_C1", "occupations_C1", "eigenvalues_C1", "shell_id_C1", "mo_index_C1"}];
      nFsym = h5First[h5Read[checkpoint, "/result/wavefunctions/scf/mobasis/n_fsym"]];
      If[MissingQ[nFsym] || !IntegerQ[nFsym] || nFsym <= 0, refuse["unsupported", "native_mobasis", "native SCF symmetry count is invalid"]];
      nMo = Total[Take[Flatten[{h5Read[checkpoint, "/result/wavefunctions/scf/mobasis/n_mo"]}], nFsym]];
      nPo = Total[Take[Flatten[{h5Read[checkpoint, "/result/wavefunctions/scf/mobasis/n_po"]}], nFsym]];
      maxopr = With[{m = h5First[h5Read[checkpoint, "/result/symmetry/maxopr"]]}, If[MissingQ[m], 0, m]];
      {largePath, smallPath} = If[maxopr > 0, {"/input/aobasis/3", "/input/aobasis/4"}, {"/input/aobasis/1", "/input/aobasis/2"}];
      If[!h5HasGroup[checkpoint, largePath] || !h5HasGroup[checkpoint, smallPath],
        refuse["unsupported", "native_basis_groups", "unsupported large/small C1 basis group layout"]];
      lg = aoGroup[checkpoint, largePath]; sg = aoGroup[checkpoint, smallPath];
      If[lg === $Failed || sg === $Failed, refuse["unsupported", "native_basis_groups", "unsupported large/small C1 basis group layout"]];
      nAoL = lg["n_ao"]; nAoS = sg["n_ao"];
      raw = Flatten[h5Read[checkpoint, "/result/wavefunctions/scf/mobasis/orbitals_C1"]];
      denom = (nAoL + nAoS) nMo;
      If[denom <= 0 || Mod[Length[raw], denom] =!= 0 || nMo <= nPo,
        refuse["unsupported", "native_orbitals", "unsupported native SCF C1 coefficient dimensions"]];
      nComp = Length[raw]/denom;
      If[nComp =!= 4, refuse["unsupported", "native_orbitals", "unsupported native C1 component count " <> ToString[nComp] <> "; expected quaternion 4"]];
      (* the coefficients are stored with the AO index fastest, then the MO, then the quaternion component *)
      cAll = ArrayReshape[raw, {4, nMo, nAoL + nAoS}];
      occ = h5Read[checkpoint, "/result/wavefunctions/scf/mobasis/occupations_C1"];
      eig = h5Read[checkpoint, "/result/wavefunctions/scf/mobasis/eigenvalues_C1"];
      shellId = h5Read[checkpoint, "/result/wavefunctions/scf/mobasis/shell_id_C1"];
      moMap = h5Read[checkpoint, "/result/wavefunctions/scf/mobasis/mo_index_C1"];
      (* the shapes, as Python compares them: a table of one row holds nMo numbers and is not a vector of nMo *)
      If[!AllTrue[{occ, eig, shellId, moMap}, Dimensions[#] === {nMo} &], refuse["unsupported", "native_orbitals", "native C1 occupation/energy/map lengths disagree"]];
      If[!(AllTrue[occ, realQ] && AllTrue[eig, realQ] && Min[occ] >= -1.*^-12 && Max[occ] <= 1. + 1.*^-12),
        refuse["fail", "native_orbitals", "native SCF occupations or eigenvalues are invalid"]];
      If[!(VectorQ[moMap, IntegerQ] && Min[moMap] >= 1 && Max[moMap] <= nMo && Length[DeleteDuplicates[moMap]] === nMo),
        refuse["fail", "native_orbitals", "native mo_index_C1 is not a 1-based permutation"]];
      electronMask = Map[# =!= -2 &, shellId];
      If[Count[electronMask, False] =!= nPo, refuse["fail", "native_orbitals", "native shell_id_C1 positronic mask disagrees with n_po"]];
      nPairs = Count[electronMask, True];
      If[nPairs =!= Length[w["pair_ids"]], refuse["fail", "native_orbitals", "native and WFX Kramers-pair counts differ"]];
      Do[
        orbmom = pair[[1]]["orbmom"];
        If[Min[orbmom] < 1 || Max[orbmom] > 7, refuse["unsupported", "native_basis_groups", "unsupported " <> pair[[2]] <> " basis angular momentum"]],
        {pair, {{lg, "large"}, {sg, "small"}}}];
      geomRaw = h5Read[checkpoint, "/input/molecule/geometry"];
      chargesRaw = h5Read[checkpoint, "/input/molecule/nuc_charge"];
      If[MissingQ[geomRaw] || MissingQ[chargesRaw],
        refuse["unsupported", "native_geometry", "checkpoint lacks " <> If[MissingQ[geomRaw], "/input/molecule/geometry", "/input/molecule/nuc_charge"]]];
      If[Mod[Length[Flatten[{geomRaw}]], 3] =!= 0, refuse["fail", "native_geometry", "checkpoint molecule geometry length is not a multiple of 3"]];
      geometry = Partition[Flatten[{geomRaw}], 3]/$bohrAngstrom;
      charges = Flatten[{chargesRaw}];
      If[Length[geometry] =!= Length[charges], refuse["fail", "native_geometry", "checkpoint molecule geometry and charges disagree"]];
      aligned = aimDiracSCFAlignGeometry[geometry, Partition[lg["center"], 3]];
      If[aligned === $Failed, refuse["unsupported", "native_geometry", "unsupported geometry/basis-center alignment"]];
      primL = aimDiracSCFUnfold[lg, aligned];
      If[FailureQ[primL], refuse["fail", "native_unfold", "cannot unfold the large basis: " <> ToString[primL[[1]]]]];
      primS = aimDiracSCFUnfold[sg, aligned];
      If[FailureQ[primS], refuse["fail", "native_unfold", "cannot unfold the small basis: " <> ToString[primS[[1]]]]];
      If[primL["n_prim"] =!= Length[w["prim_l"]["centers"]] || primS["n_prim"] =!= Length[w["prim_s"]["centers"]],
        refuse["fail", "basis_matches_wfx", "native and WFX primitive counts differ"]];
      Do[
        Module[{wb = pair[[1]], nb = pair[[2]], label = pair[[3]]},
          If[wb["centers"] =!= nb["centers"] || wb["types"] =!= nb["types"],
            refuse["fail", "basis_matches_wfx", "WFX " <> label <> " primitive " <> If[wb["centers"] =!= nb["centers"], "centers", "types"] <> " differ from the checkpoint basis"]];
          If[relativeError[wb["exponents"], nb["exponents"], 1.*^-13, 1.*^-13]["max_scaled_difference"] > 1.,
            refuse["fail", "basis_matches_wfx", "WFX " <> label <> " exponents differ from the checkpoint basis"]]],
        {pair, {{w["prim_l"], primL, "large"}, {w["prim_s"], primS, "small"}}}];
      add["basis_matches_wfx", <|"large_primitives" -> primL["n_prim"], "small_primitives" -> primS["n_prim"]|>];
      If[w["atomic_numbers"] =!= Round[charges], refuse["fail", "native_geometry", "native and WFX atomic numbers differ"]];
      geometryCheck = relativeError[Flatten[w["coords"]], Flatten[aligned], 1.*^-10, 1.*^-12];
      If[geometryCheck["max_scaled_difference"] > 1., refuse["fail", "native_geometry", "native and WFX nuclear coordinates differ"]];
      expectedElectrons = Total[charges] - w["net_charge"];
      If[!atMost[Abs[expectedElectrons - w["n_electrons"]], 1.*^-8],
        refuse["fail", "native_geometry", "WFX electron count does not match native nuclear charges/net charge"]];
      add["native_geometry", <|"max_abs_difference_bohr" -> geometryCheck["max_abs_difference"]|>];

      h5Energy = h5First[h5Read[checkpoint, "/result/wavefunctions/scf/energy"]];
      If[MissingQ[h5Energy] || !realQ[h5Energy], refuse["unsupported", "native_energy", "checkpoint lacks the native SCF energy"]];
      If[!atMost[Abs[w["ensemble_energy"] - h5Energy], 1.*^-8], refuse["fail", "native_energy", "WFX ensemble energy differs from the native SCF energy"]];
      If[nativeOutputCheck =!= Null && !atMost[Abs[nativeOutputCheck["energy_hartree"] - h5Energy], 1.*^-8],
        refuse["fail", "native_energy", "native output total energy differs from the checkpoint SCF energy"]];
      add["native_energy"];

      (* the native orbitals on the shared primitives *)
      elCount = Flatten[Position[electronMask, True]];
      qNativeL = Transpose[Table[cAll[[q, elCount, 1 ;; nAoL]] . Transpose[primL["prim_to_ao"]], {q, 4}], {3, 1, 2}];
      qNativeS = Transpose[Table[cAll[[q, elCount, nAoL + 1 ;; nAoL + nAoS]] . Transpose[primS["prim_to_ao"]], {q, 4}], {3, 1, 2}];
      occNative = 2. occ[[elCount]];
      eigNative = eig[[elCount]];
      If[!atMost[Abs[Total[occNative] - w["n_electrons"]], 1.*^-8],
        refuse["fail", "native_orbitals", "native Kramers occupations do not sum to the WFX electron count"]];

      (* the fixed probe points and the primitives at them *)
      probes = aimDiracSCFProbePoints[aligned];
      nProbe = Length[probes];
      chiL = primitiveValues[probes, primL["centers"], primL["lmn"], primL["exponents"], aligned];
      chiS = primitiveValues[probes, primS["centers"], primS["lmn"], primS["exponents"], aligned];

      (* the check, by libaim and by the native Wolfram code, and the phase-gauge regression by the same check *)
      native = scfCheck[useC, nPairs, primL["n_prim"], primS["n_prim"], nProbe, w["pair_occupations"], occNative, w["pair_energies"], eigNative,
        w["q_l"], qNativeL, w["q_s"], qNativeS, chiL, chiS];
      report = native["report"];
      If[!AssociationQ[report], refuse["fail", "state_check_ran", "the SCF check returned " <> ToString[report, InputForm]]];
      ag = reportAgreement[native["native"], native["c"], <|
        "large_max_abs" -> Max[1.*^-10, 16 nPairs $MachineEpsilon gramScale[w["pair_occupations"], w["q_l"]]],
        "small_max_abs" -> Max[1.*^-10, 16 nPairs $MachineEpsilon gramScale[w["pair_occupations"], w["q_s"]]]|>];
      If[useC && !TrueQ[ag["ok"]], refuse["fail", "native_wolfram_agrees_with_c", "the native Wolfram check and libaim disagree: " <>
        If[KeyExistsQ[ag, "reason"], ag["reason"], ToString[ag["fields_differing"]]]]];
      If[report["occupations_match"] =!= 1, refuse["fail", "pair_occupations", "WFX pair occupations differ from native SCF occupations", KeyTake[report, {"occupation_max_abs", "occupation_max_scaled", "energy_max_abs", "energy_max_scaled", "large_max_abs", "large_relative_frobenius", "small_max_abs", "small_relative_frobenius", "density_max_abs", "density_max_scaled"}]]];
      If[report["energies_match"] =!= 1, refuse["fail", "pair_eigenvalues", "WFX pair eigenvalues differ from native SCF eigenvalues", KeyTake[report, {"occupation_max_abs", "occupation_max_scaled", "energy_max_abs", "energy_max_scaled", "large_max_abs", "large_relative_frobenius", "small_max_abs", "small_relative_frobenius", "density_max_abs", "density_max_scaled"}]]];
      If[report["rdm_match"] =!= 1, refuse["fail", "primitive_1rdm", "WFX large/small primitive 1-RDMs differ from the native checkpoint", KeyTake[report, {"occupation_max_abs", "occupation_max_scaled", "energy_max_abs", "energy_max_scaled", "large_max_abs", "large_relative_frobenius", "small_max_abs", "small_relative_frobenius", "density_max_abs", "density_max_scaled"}]]];
      phases = fixedPhases[nPairs];
      wRotL = rotatePairs[w["q_l"], phases]; wRotS = rotatePairs[w["q_s"], phases];
      phaseReport = scfCheck[useC, nPairs, primL["n_prim"], primS["n_prim"], nProbe, w["pair_occupations"], w["pair_occupations"], w["pair_energies"], w["pair_energies"],
        wRotL, w["q_l"], wRotS, w["q_s"], chiL, chiS]["report"];
      If[!AssociationQ[phaseReport] || !(phaseReport["large_relative_frobenius"] <= 1.*^-12 && phaseReport["small_relative_frobenius"] <= 1.*^-12),
        refuse["fail", "phase_gauge", "Kramers phase-gauge regression changed the one-particle density"]];
      If[report["density_match"] =!= 1, refuse["fail", "density_probes", "native and WFX total density differ at deterministic probes", KeyTake[report, {"occupation_max_abs", "occupation_max_scaled", "energy_max_abs", "energy_max_scaled", "large_max_abs", "large_relative_frobenius", "small_max_abs", "small_relative_frobenius", "density_max_abs", "density_max_scaled"}]]];
      add["numerical_check", KeyTake[report, {"occupation_max_scaled", "energy_max_scaled", "large_relative_frobenius", "small_relative_frobenius", "density_max_scaled"}]];
      add["native_wolfram_agrees_with_c", If[useC, ag, <|"ok" -> True, "compared" -> False|>]];

      (* the identity of the native reference *)
      fractional = Select[occNative, # > 1.*^-10 && # < 2. - 1.*^-10 &];
      deck = ToUpperCase[StringRiffle[embeddedInput, "\n"]];
      (* DIRAC compares the first seven characters of a keyword (src/dirac/dirrdn.F, the table with '.OPEN S'), so that
         ".OPEN SHEL" is the open-shell directive as well *)
      aoc = fractional =!= {} && StringContainsQ[deck, ".OPEN S"];
      refKind = If[method =!= Null, If[aoc, "KS_PBE_AOC_REFERENCE", "KS_PBE_REFERENCE"], If[aoc, "SCF_AOC_REFERENCE", "SCF_REFERENCE"]];
      occupationMode = If[aoc, "average_of_configuration", "closed_or_integer_occupation"];
      datasets = <|"orbitals_C1_sha256" -> sha256Bytes[raw, "Real64"], "occupations_C1_sha256" -> sha256Bytes[occ, "Real64"],
        "eigenvalues_C1_sha256" -> sha256Bytes[eig, "Real64"], "mo_index_C1_sha256" -> sha256Bytes[moMap, "Integer64"]|>;
      captureInfo = checkCapture[capturePath, ckHash, wfxHash, nativeOutputPath];
      If[captureInfo =!= Null, add["capture_binding", KeyTake[captureInfo, {"checkpoint_digest_bound", "wfx_digest_bound"}]]];
      schema = If[method =!= Null, $schemaKS, $schemaPlain];
      verifierSchema = If[method =!= Null, $verifierSchemaKS, $verifierSchemaPlain];
      claimScope = If[method =!= Null, "ordinary DIRAC Kohn-Sham PBE reference; no resolved COSCI root is asserted",
        "ordinary DIRAC SCF reference; no resolved COSCI root is asserted"];
      identity = Join[<|"reference_kind" -> refKind, "source_program" -> If[method =!= Null, "DIRAC_KS_DFT", "DIRAC_SCF"]|>,
        If[method =!= Null, <|"method" -> method|>, <||>],
        <|"occupation_mode" -> occupationMode, "root" -> Null, "symmetry" -> Null, "hamiltonian" -> w["hamiltonian"], "kramers_mode" -> w["kramers_mode"],
        "native_scf" -> <|"group" -> "/result/wavefunctions/scf", "energy_dataset" -> "/result/wavefunctions/scf/energy",
          "orbital_dataset" -> "result/wavefunctions/scf/mobasis/orbitals_C1", "occupation_dataset" -> "result/wavefunctions/scf/mobasis/occupations_C1",
          "eigenvalue_dataset" -> "result/wavefunctions/scf/mobasis/eigenvalues_C1", "c1_mo_map_dataset" -> "result/wavefunctions/scf/mobasis/mo_index_C1",
          "large_basis_group" -> largePath, "small_basis_group" -> smallPath, "energy_hartree" -> h5Energy, "electron_count" -> w["n_electrons"],
          "electron_kramers_pairs" -> nPairs, "positronic_kramers_pairs_excluded" -> nPo, "occupation_mode" -> occupationMode,
          "fractional_pair_occupations" -> fractional, "native_c1_column_to_source_mo" -> moMap, "dataset_sha256" -> datasets|>,
        "wfx" -> <|"path" -> ExpandFileName[wfx], "sha256" -> wfxHash, "ordinal" -> 1, "container_density_kind" -> "CI_UNRELAXED",
          "ensemble_row_raw" -> w["ensemble"], "ensemble_label" -> StringRiffle[Drop[w["ensemble"], 5], " "], "title" -> StringTrim[w["title"]]|>|>];
      sourcesRec = Join[<|"checkpoint" -> <|"path" -> ExpandFileName[checkpoint], "sha256" -> ckHash|>,
        "input" -> <|"path" -> ExpandFileName[input], "sha256" -> AIMDirac`aimDiracDigest[input]|>,
        "molecule" -> <|"path" -> ExpandFileName[molecule], "sha256" -> AIMDirac`aimDiracDigest[molecule]|>,
        "capture_result" -> captureInfo,
        "basis_helper" -> <|"path" -> $packagePath, "sha256" -> AIMDirac`aimDiracDigest[$packagePath]|>|>,
        If[method =!= Null, <|"native_output" -> captureInfo["native_output"]|>, <||>]];
      checks = Join[<|"embedded_input_and_molecule_match" -> True, "hamiltonian_picture" -> "4C-DC without picture change",
        "container_tag_interpretation" -> "CI_UNRELAXED is the WFX container tag; native source is SCF, not a COSCI root",
        "native_wfx_energy_abs_difference_hartree" -> Abs[w["ensemble_energy"] - h5Energy],
        "native_to_wfx_pair_occupations" -> <|"max_abs_difference" -> report["occupation_max_abs"], "max_scaled_difference" -> report["occupation_max_scaled"], "atol" -> 1.*^-13, "rtol" -> 1.*^-13|>,
        "native_to_wfx_pair_eigenvalues" -> <|"max_abs_difference" -> report["energy_max_abs"], "max_scaled_difference" -> report["energy_max_scaled"], "atol" -> 1.*^-10, "rtol" -> 1.*^-12|>,
        "native_to_wfx_large_primitive_1rdm" -> <|"max_abs_difference" -> report["large_max_abs"], "relative_frobenius_difference" -> report["large_relative_frobenius"], "relative_tolerance" -> 1.*^-12|>,
        "native_to_wfx_small_primitive_1rdm" -> <|"max_abs_difference" -> report["small_max_abs"], "relative_frobenius_difference" -> report["small_relative_frobenius"], "relative_tolerance" -> 1.*^-12|>,
        "kramers_phase_rdm_invariance_large" -> <|"max_abs_difference" -> phaseReport["large_max_abs"], "relative_frobenius_difference" -> phaseReport["large_relative_frobenius"], "relative_tolerance" -> 1.*^-12|>,
        "kramers_phase_rdm_invariance_small" -> <|"max_abs_difference" -> phaseReport["small_max_abs"], "relative_frobenius_difference" -> phaseReport["small_relative_frobenius"], "relative_tolerance" -> 1.*^-12|>,
        "native_to_wfx_total_density_probes" -> <|"max_abs_difference" -> report["density_max_abs"], "max_scaled_difference" -> report["density_max_scaled"], "atol" -> 2.*^-10, "rtol" -> 2.*^-11|>,
        "density_probe_count" -> nProbe, "geometry_abs_difference_bohr" -> geometryCheck["max_abs_difference"]|>,
        If[method =!= Null, <|"native_output_method_and_weights_match" -> True,
          "native_output_energy_abs_difference_hartree" -> Abs[nativeOutputCheck["energy_hartree"] - h5Energy]|>, <||>]];
      receipt = <|"schema" -> schema, "verified" -> True,
        "verifier" -> verifierRecord[verifierSchema, script],
        "claim_scope" -> claimScope, "identity" -> identity, "sources" -> sourcesRec, "checks" -> checks,
        "aim_wolfram" -> <|"library" -> AIMDirac`aimDiracLibrary[],
          "verifier_files" -> Association[(FileNameTake[#] -> AIMDirac`aimDiracDigest[#]) & /@ verifierFiles[script]],
          "probe_points" -> "4 offsets per atom, 3 about the midpoint of atoms 1 and 2, 64 of the R3 Kronecker sequence; no random numbers",
          "phase_gauge" -> "fixed phases phi_k = pi (2 frac(k (sqrt(5) - 1)/2) - 1), the rotated WFX against the WFX, by the same check",
          "native_wolfram_agrees_with_c" -> If[useC, ag, <|"ok" -> True, "compared" -> False|>],
          "wolfram_version" -> $Version|>|>;
      <|"verdict" -> "PASS", "message" -> "", "receipt" -> receipt, "numbers" -> KeyTake[report, {"occupation_max_scaled", "energy_max_scaled",
        "large_relative_frobenius", "small_relative_frobenius", "density_max_scaled", "large_max_abs", "small_max_abs"}]|>],
    "scfRefusal"];
  If[AssociationQ[result] && TrueQ[result["refusal"]],
    AppendTo[clauses, cl[result["name"], result["status"], result["message"]]];
    result = <|"verdict" -> Switch[result["status"], "not-run", "NOT-RUN", "unsupported", "UNSUPPORTED", _, "FAIL"], "message" -> result["message"],
      "numbers" -> result["numbers"]|>];
  result = Join[result, <|"verdict_strict" -> result["verdict"], "clauses" -> clauses, "elapsed_seconds" -> Round[AbsoluteTime[] - t0, 0.001]|>];
  result
];

End[];
EndPackage[];
