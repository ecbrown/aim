(* ::Package:: *)
(* Copyright (C) 2026 Eric Brown *)
(*
 * AIMDirac.wl - State identification for DIRAC: the readers and the verifiers for the selected states
 *
 * A DIRAC calculation leaves a native checkpoint (HDF5) and, for AIM, a WFX file that carries one selected state's
 * spinor one-particle reduced density matrix (1-RDM). A verifier here reads both files, rebuilds the native matrix in
 * the WFX spinor order, hands the two matrices to the state checks of libaim (aim_state_check_rdm, through
 * AIMC.wl) and to their native Wolfram versions (AIM.wl), and returns a receipt: every acceptance clause is
 * recorded by name with its status, and the verdict follows from the clauses by a fixed rule.
 *
 * Clause status: "pass"; "fail" (the data were read and the clause is false); "unsupported" (the file layout or model
 * lies outside what the verifier can compare, so the comparison was not made); "unrecorded" (the clause needs a record
 * that older files do not carry); "limit" (the verifier accepts a different but readable form of the record).
 * Verdict, in this order: NOT-RUN (an input file is missing), UNSUPPORTED, FAIL, PASS-LIMITED (all clauses hold, but at
 * least one is "limit" or "unrecorded"), PASS. The receipt also gives the strict verdict, the one of the Python
 * verifiers in tools/ (dirac_cosci_state.py, dirac_mp2_state.py, dirac_ccsdg_lambda_state.py): there "limit" and
 * "unrecorded" clauses count as the refusal that each Python verifier made, and clauses it never tested are ignored.
 *
 * PASS-LIMITED is not PASS. The matrices agree and every clause that was evaluated holds; what is missing is a record
 * of how a file was produced or labeled, or the record is in a form that the Python verifier did not read: the
 * provenance of a COSCI WFX (wfx_provenance_names_requested_state), the column map of an MP2 or CCSDG WFX
 * (provenance_c1_map_equals_native), the export flags of a CCSDG checkpoint that predates them (native_export_flags),
 * the model tag and the basis order of a newer CCSDG WFX (wfx_model_is_4c_dhf, wfx_basis_order), and the white space of
 * the density_basis text (native_density_basis_text). These six clauses are the only ones that may be "limit" or
 * "unrecorded": any other clause with such a status counts as "fail", so the clauses that compare the matrices, their
 * Hermiticity and trace, the electron count, the convergence and the rejection of the SCF reference are always decided,
 * and a matrix that differs cannot give PASS-LIMITED. What a PASS-LIMITED receipt does not show is the producer's own
 * statement of the pairing; the evidence for it is the agreement of the matrices. A gate that needs every clause must test
 * for the verdict "PASS" exactly: the scripts in wolfram/verifiers exit with status 0 for PASS only and 3 for PASS-LIMITED.
 *
 * The scripts in wolfram/verifiers/ load AIM.wl, AIMC.wl and then this file.
 *
 * SPDX-License-Identifier: MIT
 *)

BeginPackage["AIMDirac`"];

aimDiracDigest::usage = "aimDiracDigest[path] gives the SHA-256 of a file as 64 lowercase hexadecimal digits.";
aimDiracLibrary::usage = "aimDiracLibrary[] gives the identity of the libaim that AIMC.wl has loaded: its path, SHA-256 and version, or an Association with \"loaded\" -> False.";
aimDiracClearCache::usage = "aimDiracClearCache[] empties the HDF5 datasets that the readers keep between calls. Call it between cases.";
aimDiracHDF5::usage = "aimDiracHDF5[file, dataset] reads one dataset of an HDF5 file as Import gives it, or Missing[\"NoDataset\", dataset]. The result is kept until aimDiracClearCache[].";
aimDiracSection::usage = "aimDiracSection[text, tag] gives the text between <tag> and </tag> when both occur exactly once, in that order, and Missing otherwise.";
aimDiracReals::usage = "aimDiracReals[string] reads the whitespace-separated numbers of a WFX block, with D or E exponents, as a packed list of machine reals, or $Failed when the text holds any character that a decimal number does not or a token that is not a finite number.";
aimDiracParseNumber::usage = "aimDiracParseNumber[string] reads a decimal number such as 1e-12, 2.5E-3 or 0.001 as a machine real and gives $Failed for anything else. The string is evaluated only after it has matched the pattern of a decimal number with an exponent of at most four digits.";
aimDiracKRDMBlock::usage = "aimDiracKRDMBlock[text] reads the single <KRDM Block> of the <Kramers State Specific Spinor 1-RDMs> section of a WFX text: an Association with \"ok\" -> True, \"ordinal\", \"kind\", \"dimension\", \"re\" and \"im\" (n x n arrays), or \"ok\" -> False and a \"reason\".";
aimDiracVerdict::usage = "aimDiracVerdict[clauses, strict] gives the verdict that the clauses imply under the rule in the header of AIMDirac.wl.";
aimDiracWriteReceipt::usage = "aimDiracWriteReceipt[path, receipt] writes a receipt as JSON, keys in the order of the receipt, creating the directory if needed, and returns the path. NaN and infinite numbers are written as strings, a Missing as null.";
aimDiracVerifyCOSCI::usage = "aimDiracVerifyCOSCI[checkpoint, wfx, symmetry, root, options] compares the COSCI state of the given symmetry and root in a DIRAC checkpoint with the spinor 1-RDM of a WFX file and gives a receipt. Options: \"Tolerance\" (1*^-12, the largest allowed absolute difference of an element), \"Controls\" (False; True also tests every other state of the checkpoint as a deliberately wrong source, which must be rejected), \"C\" (True; False omits the libaim check and uses the native Wolfram check alone), \"Loader\" (True; also reads the matrix through libaim's four-component loader when it accepts the file), \"Replay\" (None; the path of the density.json of an AIM replay of the state: its natural occupations and spinors are then tested with the spectral check, in the receipt's \"spectral\" record, with a verdict of its own), \"VerifierScript\" (None; the path of the script to record).";
aimDiracVerifyMP2::usage = "aimDiracVerifyMP2[checkpoint, wfx, options] compares the unrelaxed MP2 density of a DIRAC checkpoint with the spinor 1-RDM of a WFX file and gives a receipt. Options: \"Tolerance\" (1*^-15; at most 1*^-12), \"C\", \"Loader\" and \"VerifierScript\" as for COSCI.";
aimDiracVerifyCCSDG::usage = "aimDiracVerifyCCSDG[checkpoint, wfx, options] compares the unrelaxed CCSDG Lambda density of a DIRAC checkpoint with the spinor 1-RDM of a WFX file and gives a receipt. Options: \"Tolerance\" (1*^-12; at most 1*^-10), \"C\", \"Loader\" and \"VerifierScript\" as for COSCI.";

Begin["`Private`"];

(* the file being read, which a receipt names as part of the verifier *)
$packagePath = $InputFileName;

(* ------------------------------------------------------------------------------------------------------------ *)
(* Small utilities                                                                                              *)
(* ------------------------------------------------------------------------------------------------------------ *)

aimDiracDigest[path_String] := IntegerString[FileHash[path, "SHA256"], 16, 64];

realQ[x_] := Head[x] === Real && MachineNumberQ[x] && TrueQ[-$MaxMachineNumber <= x <= $MaxMachineNumber];

(* a <= b on the doubles themselves: LessEqual lets numbers that differ in their last bits count as equal, while the
   sign of the difference is exact for finite doubles *)
atMost[a_, b_] := Sign[a - b] <= 0;

(* A source file: its path, size and digest, or the path alone when the file is absent *)
sourceRecord[path_] := If[StringQ[path] && FileExistsQ[path],
  <|"path" -> path, "sha256" -> aimDiracDigest[path], "bytes" -> FileByteCount[path]|>,
  <|"path" -> path, "sha256" -> Null, "bytes" -> Null|>];

aimDiracLibrary[] := Module[{p = AIMC`Private`$ffiLibPath, v},
  If[!StringQ[p] || !FileExistsQ[p], Return[<|"name" -> "libaim", "loaded" -> False|>, Module]];
  v = Quiet[Check[AIMC`aimCVersion[], $Failed]];
  <|"name" -> "libaim", "loaded" -> True, "path" -> p, "sha256" -> aimDiracDigest[p],
    "version" -> If[AssociationQ[v], StringRiffle[ToString /@ {v["major"], v["minor"], v["patch"]}, "."], Null]|>
];

(* ------------------------------------------------------------------------------------------------------------ *)
(* HDF5 datasets                                                                                                *)
(* ------------------------------------------------------------------------------------------------------------ *)

$cacheData = <||>;
aimDiracClearCache[] := ($cacheData = <||>; Null);

aimDiracHDF5[file_String, name_String] := Module[{key = {file, name}, r},
  If[KeyExistsQ[$cacheData, key], Return[$cacheData[key], Module]];
  r = Quiet[Check[Import[file, {"HDF5", "Datasets", name}], $Failed]];
  If[r === $Failed || Head[r] === Import, r = Missing["NoDataset", name]];
  $cacheData[key] = r;
  r
];

(* a dataset of one element, or a bare value, as that value; anything else is Missing *)
h5Scalar[x_] := Which[
  MissingQ[x], x,
  ListQ[x], With[{f = Flatten[x]}, If[Length[f] === 1, First[f], Missing["NotScalar"]]],
  True, x];

h5Integer[x_] := With[{s = h5Scalar[x]}, If[IntegerQ[s], s, Missing["NotInteger"]]];
h5Real[x_] := With[{s = h5Scalar[x]}, If[NumberQ[s] && !MissingQ[s], N[s], Missing["NotNumber"]]];
h5String[x_] := With[{s = h5Scalar[x]}, If[StringQ[s], s, Missing["NotString"]]];

(* a vector of integers (every entry an Integer), flattened; Missing otherwise *)
h5IntVector[x_] := If[MissingQ[x], x, With[{f = Flatten[x]}, If[VectorQ[f, IntegerQ], f, Missing["NotIntegerVector"]]]];

(* the elements of a dataset read in Fortran (first index fastest) order, as numpy does for reshape(..., order="F") *)
fortranFlatten[a_] := Flatten[Transpose[a, Reverse[Range[ArrayDepth[a]]]]];

(* ------------------------------------------------------------------------------------------------------------ *)
(* WFX text                                                                                                     *)
(* ------------------------------------------------------------------------------------------------------------ *)

(* the characters a through b of a string, and the empty string when b < a *)
slice[s_String, a_Integer, b_Integer] := If[b < a, "", StringTake[s, {a, b}]];

aimDiracSection[text_String, tag_String] := Module[{po, pc},
  po = StringPosition[text, "<" <> tag <> ">"];
  pc = StringPosition[text, "</" <> tag <> ">"];
  If[Length[po] =!= 1 || Length[pc] =!= 1 || po[[1, 2]] >= pc[[1, 1]],
    Return[Missing["NotExactlyOne", tag], Module]];
  slice[text, po[[1, 2]] + 1, pc[[1, 1]] - 1]
];

wfxInteger[text_String, tag_String] := Module[{s = aimDiracSection[text, tag], t},
  If[MissingQ[s], Return[s, Module]];
  t = StringTrim[s];
  If[StringMatchQ[t, RegularExpression["[0-9]+"]], ToExpression[t], Missing["NotInteger", tag]]
];

whiteQ[s_String] := StringMatchQ[s, RegularExpression["\\s*"]];

(* a decimal number given on a command line: digits, an optional point and an optional exponent of at most four digits;
   the string is evaluated only after it has matched this pattern *)
aimDiracParseNumber[s_String] := Module[{t = StringTrim[s], v},
  If[!StringMatchQ[t, RegularExpression["[+-]?([0-9]+\\.?[0-9]*|\\.[0-9]+)([eE][+-]?[0-9]{1,4})?"]], Return[$Failed, Module]];
  v = Quiet[Check[N[ToExpression[StringReplace[t, RegularExpression["[eE]"] -> "*^"]]], $Failed]];
  If[NumberQ[v] && realQ[v], v, $Failed]
];

aimDiracReals[s_String] := Module[{t, r},
  t = StringReplace[s, RegularExpression["(?<=[0-9.])[DdEe](?=[+-]?[0-9])"] -> "E"];
  (* only the characters of a decimal number reach the table reader: no letter but an exponent mark, no operator *)
  If[StringContainsQ[t, RegularExpression["[^0-9E+.\\s-]"]], Return[$Failed, Module]];
  r = Quiet[Check[Flatten[ImportString[t, "Table"]], $Failed]];
  If[!ListQ[r] || !AllTrue[r, NumberQ], Return[$Failed, Module]];
  r = Developer`ToPackedArray[N[r]];
  If[AllTrue[r, realQ], r, $Failed]
];

aimDiracKRDMBlock[text_String] := Module[
  {sec, po, pc, inner, rp, rpc, ip, ipc, header, m, n, re, im},
  sec = aimDiracSection[text, "Kramers State Specific Spinor 1-RDMs"];
  If[MissingQ[sec],
    Return[<|"ok" -> False, "reason" -> "the file does not hold exactly one <Kramers State Specific Spinor 1-RDMs> section"|>, Module]];
  po = StringPosition[sec, "<KRDM Block>"];
  pc = StringPosition[sec, "</KRDM Block>"];
  If[Length[po] =!= 1 || Length[pc] =!= 1 || po[[1, 2]] >= pc[[1, 1]] ||
      !whiteQ[slice[sec, 1, po[[1, 1]] - 1]] || !whiteQ[slice[sec, pc[[1, 2]] + 1, StringLength[sec]]],
    Return[<|"ok" -> False, "reason" -> "the section does not hold exactly one <KRDM Block>"|>, Module]];
  inner = slice[sec, po[[1, 2]] + 1, pc[[1, 1]] - 1];
  rp = StringPosition[inner, "<Real Part>"]; rpc = StringPosition[inner, "</Real Part>"];
  ip = StringPosition[inner, "<Imag Part>"]; ipc = StringPosition[inner, "</Imag Part>"];
  If[Length[rp] =!= 1 || Length[rpc] =!= 1 || Length[ip] =!= 1 || Length[ipc] =!= 1 ||
      !(rp[[1, 2]] < rpc[[1, 1]] && rpc[[1, 2]] < ip[[1, 1]] && ip[[1, 2]] < ipc[[1, 1]]) ||
      !whiteQ[slice[inner, rpc[[1, 2]] + 1, ip[[1, 1]] - 1]] || !whiteQ[slice[inner, ipc[[1, 2]] + 1, StringLength[inner]]],
    Return[<|"ok" -> False, "reason" -> "the block does not hold one real part followed by one imaginary part"|>, Module]];
  header = slice[inner, 1, rp[[1, 1]] - 1];
  m = StringCases[header, RegularExpression["\\A\\s*([0-9]+)\\s+(\\S+)\\s+([0-9]+)\\s*\\z"] -> {"$1", "$2", "$3"}];
  If[Length[m] =!= 1,
    Return[<|"ok" -> False, "reason" -> "the block header is not: ordinal, density kind, dimension"|>, Module]];
  n = ToExpression[m[[1, 3]]];
  If[ToExpression[m[[1, 1]]] < 1 || n < 1,
    Return[<|"ok" -> False, "reason" -> "the block ordinal and dimension must be positive"|>, Module]];
  re = aimDiracReals[slice[inner, rp[[1, 2]] + 1, rpc[[1, 1]] - 1]];
  im = aimDiracReals[slice[inner, ip[[1, 2]] + 1, ipc[[1, 1]] - 1]];
  If[re === $Failed || im === $Failed || Length[re] =!= n n || Length[im] =!= n n,
    Return[<|"ok" -> False, "reason" -> "the block has non-numeric or non-finite values, or its size is not dimension squared"|>, Module]];
  <|"ok" -> True, "ordinal" -> ToExpression[m[[1, 1]]], "kind" -> m[[1, 2]], "dimension" -> n,
    "re" -> ArrayReshape[re, {n, n}], "im" -> ArrayReshape[im, {n, n}]|>
];

(* The key-value lines of a plain provenance section ("key value", one pair per line) as strings *)
wfxKeyValues[s_] := If[!StringQ[s], <||>,
  Association[Rule @@@ Flatten[StringCases[StringSplit[s, "\n"],
    RegularExpression["\\A\\s*(\\S+)\\s+(.*?)\\s*\\z"] -> {"$1", "$2"}], 1]]];

(* ------------------------------------------------------------------------------------------------------------ *)
(* Clauses, verdicts and receipts                                                                               *)
(* ------------------------------------------------------------------------------------------------------------ *)

(* name, status, class ("identity" compares the matrix or the electron count, "record" compares two records,
   "layout" concerns what can be read, "input" the presence of files), a detail, and how the strict verdict of the
   Python verifier treats it: inStrict False means that the Python verifier does not test the clause, and strictAs
   is the status that a "limit" or "unrecorded" clause had there *)
cl[name_String, status_String, class_String, detail_ : Null, strictAs_String : "fail", inStrict_ : True] :=
  <|"name" -> name, "status" -> status, "class" -> class, "detail" -> detail, "in_strict" -> inStrict, "strict_as" -> strictAs|>;

(* the only clauses that may be "limit" or "unrecorded": records of how a file was produced or labeled. Any other clause
   with one of these statuses counts as a failure, so that the clauses that compare the matrices cannot be limited. *)
$limitable = {"wfx_provenance_names_requested_state", "provenance_c1_map_equals_native", "native_density_basis_text",
  "native_export_flags", "wfx_model_is_4c_dhf", "wfx_basis_order"};

effectiveStatus[c_Association, strict_] := Module[{s = c["status"]},
  Which[
    strict && !TrueQ[c["in_strict"]], "ignored",
    MemberQ[{"limit", "unrecorded"}, s] && !MemberQ[$limitable, c["name"]], "fail",
    strict && MemberQ[{"limit", "unrecorded"}, s], c["strict_as"],
    True, s]
];

aimDiracVerdict[clauses_List, strict_ : False] := Module[{st = effectiveStatus[#, strict] & /@ clauses},
  Which[
    MemberQ[st, "not-run"], "NOT-RUN",
    MemberQ[st, "unsupported"], "UNSUPPORTED",
    MemberQ[st, "fail"], "FAIL",
    MemberQ[st, "limit"] || MemberQ[st, "unrecorded"], "PASS-LIMITED",
    True, "PASS"]
];

(* two reports of the same check, from the native Wolfram code and from libaim: equal integers, and reals within a
   relative 1e-14, with an absolute 1e-14 for the traces (sums of terms of either sign) and a quarter of the library's
   roundoff bound for the rebuild residuals of the spectral check (the two stacks sum in different orders), as in
   wolfram/TestAIMStateChecks.wls *)
agreement[nat_, cc_] := Module[{bad = {}, keys, maxRel = 0.},
  If[!(AssociationQ[nat] && AssociationQ[cc]),
    Return[<|"ok" -> False, "reason" -> "a report is missing"|>, Module]];
  If[Keys[nat] =!= Keys[cc], Return[<|"ok" -> False, "reason" -> "the reports have different keys"|>, Module]];
  KeyValueMap[Function[{k, a},
    With[{b = cc[k]},
      Which[
        IntegerQ[a] || IntegerQ[b], If[a =!= b, AppendTo[bad, k]],
        True, With[{floor = Which[StringContainsQ[k, "trace"], 1.*^-14,
            MemberQ[{"residual_max", "residual_frobenius"}, k], Lookup[cc, "residual_bound", 0.]/4, True, 0.], d = Abs[a - b]},
          maxRel = Max[maxRel, If[d == 0., 0., d/Max[Abs[b], $MinMachineNumber]]];
          If[!TrueQ[d <= floor + 1.*^-14 Abs[b]], AppendTo[bad, k]]]]]], nat];
  <|"ok" -> (bad === {}), "fields_differing" -> bad, "max_relative_difference" -> maxRel|>
];

(* The 1-RDM check by both stacks: libaim through the bridge (when useC) and the native Wolfram code *)
rdmCheck[n_, wRe_, wIm_, form_, nRe_, nIm_, cRe_, cIm_, tol_, useC_] := Module[{nat, cc = Missing["NotRun"], ag},
  nat = AIM`aimStateCheckRDM[n, wRe, wIm, form, nRe, nIm, cRe, cIm, tol];
  If[useC, cc = AIMC`aimCStateCheckRDM[n, wRe, wIm, form, nRe, nIm, cRe, cIm, tol]];
  ag = If[useC, agreement[nat, cc], <|"ok" -> True, "compared" -> False|>];
  <|"native" -> nat, "c" -> cc, "agreement" -> ag,
    "report" -> If[useC && AssociationQ[cc], cc, nat]|>
];

(* the verifier named in a receipt: this package and, when given, the script that called it *)
verifierRecord[script_] := <|
  "schema" -> "aim.state-verifier.v1",
  "package" -> <|"basename" -> FileNameTake[$packagePath], "sha256" -> aimDiracDigest[$packagePath]|>,
  "script" -> If[StringQ[script] && FileExistsQ[script],
    <|"basename" -> FileNameTake[script], "sha256" -> aimDiracDigest[script]|>, Null]|>;

assembleReceipt[route_String, claimed_, clauses_List, numbers_, extra_Association, files_Association, t0_, script_] :=
  Join[<|
    "schema" -> "aim.state-receipt.v1",
    "program" -> "DIRAC",
    "route" -> route,
    "verdict" -> aimDiracVerdict[clauses, False],
    "verdict_strict" -> aimDiracVerdict[clauses, True],
    "claimed_state" -> claimed,
    "clauses" -> clauses,
    "numbers" -> numbers|>,
    extra,
    <|"sources" -> files,
      "library" -> aimDiracLibrary[],
      "verifier" -> verifierRecord[script],
      "wolfram_version" -> $Version,
      "elapsed_seconds" -> Round[AbsoluteTime[] - t0, 0.001]|>];

(* the missing input files of a case, as a "not-run" clause list; {} when all are present *)
missingInputs[paths_List] := With[{m = Select[paths, !(StringQ[#] && FileExistsQ[#]) &]},
  If[m === {}, {},
    {cl["input_files_present", "not-run", "input", "missing or unreadable: " <> StringRiffle[ToString /@ m, ", "], "fail"]}]];

(* the report numbers that go into a receipt, from the check that drove the verdict *)
rdmNumbers[rep_Association] := KeyTake[rep, {"max_abs_difference", "wfx_hermiticity", "native_hermiticity",
  "wfx_trace_re", "wfx_trace_im", "native_trace_re", "native_trace_im"}];

(* the libaim four-component loader's copy of the matrix against the one this verifier parsed. The loader accepts
   only files with small-component primitives, so a refusal is information, not a failure. *)
loaderCrossCheck[wfx_String, ordinal_Integer, kind_String, wRe_, wIm_, useLoader_] := Module[{r},
  If[!useLoader, Return[<|"status" -> "not-requested"|>, Module]];
  r = Quiet[Check[AIMC`aimCWFX4CDensityGetRDM[wfx, ordinal, kind], $Failed]];
  Which[
    r === $Failed || !AssociationQ[r] && !FailureQ[r], <|"status" -> "unavailable"|>,
    FailureQ[r], <|"status" -> "refused", "reason" -> ToString[r[[1]]],
      "detail" -> If[AssociationQ[r[[2]]], KeyTake[r[[2]], {"Code", "Stage"}], Null]|>,
    True, <|"status" -> "loaded", "dimension" -> r["nSpinors"],
      "max_abs_difference_to_parsed" -> N[Max[Max[Abs[r["re"] - wRe]], Max[Abs[r["im"] - wIm]]]],
      "identical" -> (Max[Max[Abs[r["re"] - wRe]], Max[Abs[r["im"] - wIm]]] == 0.)|>]
];

(* ------------------------------------------------------------------------------------------------------------ *)
(* JSON receipts                                                                                                *)
(* ------------------------------------------------------------------------------------------------------------ *)

(* Values that JSON cannot hold become strings or null: NaN, infinities and Missing *)
jsonSafe[x_] := Which[
  AssociationQ[x], Association[KeyValueMap[ToString[#1] -> jsonSafe[#2] &, x]],
  ListQ[x], jsonSafe /@ x,
  x === True || x === False || x === Null, x,
  MissingQ[x], Null,
  IntegerQ[x], x,
  Head[x] === Real, If[realQ[x], x, ToString[x]],
  StringQ[x], x,
  FailureQ[x], <|"failure" -> ToString[x[[1]]]|>,
  True, ToString[x, InputForm]];

aimDiracWriteReceipt[path_String, receipt_Association] := (
  If[!DirectoryQ[DirectoryName[path]], CreateDirectory[DirectoryName[path], CreateIntermediateDirectories -> True]];
  Export[path, jsonSafe[receipt], "RawJSON", "Compact" -> False];
  path);

(* ------------------------------------------------------------------------------------------------------------ *)
(* COSCI                                                                                                        *)
(* ------------------------------------------------------------------------------------------------------------ *)

$cosciKind = "COSCI_GOSCIP_UNRELAXED";
$cosciBase = "/result/cosci_trdm/";

(* indices (1-based) of the spinors that belong to Kramers pairs of the given class: each pair holds two spinors *)
pairSpinors[pairClass_List, c_Integer] := With[{m = Boole[# == c] & /@ pairClass}, Flatten[Position[Flatten[Transpose[{m, m}]], 1]]];

(* The maps shared by all states of the checkpoint: the active spinors and the classes of the Kramers pairs *)
cosciNativeCommon[checkpoint_String, size_Integer] := Module[{maps, pc, active, inactive},
  maps = h5IntVector[aimDiracHDF5[checkpoint, $cosciBase <> "active_to_spinor"]];
  pc = h5IntVector[aimDiracHDF5[checkpoint, $cosciBase <> "kp_class"]];
  If[MissingQ[maps] || MissingQ[pc],
    Return[<|"ok" -> False, "clause" -> cl["native_layout", "unsupported", "layout",
      "the checkpoint lacks integer vectors /result/cosci_trdm/active_to_spinor and kp_class", "fail"]|>, Module]];
  If[Length[maps] == 0 || 2 Length[pc] =!= size || Min[maps] < 1 || Max[maps] > size || !SubsetQ[{-1, 0, 1}, pc],
    Return[<|"ok" -> False, "clause" -> cl["native_maps_match_wfx_basis", "unsupported", "layout",
      "the native orbital maps do not match the WFX spinor basis (WFX dimension " <> ToString[size] <> ")", "fail"]|>, Module]];
  active = maps;
  If[Sort[active] =!= pairSpinors[pc, 1],
    Return[<|"ok" -> False, "clause" -> cl["native_active_spinors_match_pairs", "fail", "layout",
      "the native active spinors and the Kramers pair map disagree", "fail"]|>, Module]];
  inactive = pairSpinors[pc, -1];
  <|"ok" -> True, "active" -> active, "inactive" -> inactive|>
];

(* The native matrix of one state in the WFX spinor order: the inactive spinors have occupation 1, the active block is
   the stored 1-RDM, and everything else is 0. The result is {re, im} or an association with ok False. *)
cosciNativeMatrix[checkpoint_String, common_Association, size_Integer, symmetry_Integer, root_Integer] := Module[
  {grp = $cosciBase <> "symmetry_results/" <> ToString[symmetry] <> "/", roots, re, im, na = Length[common["active"]],
   match, nr, nRe, nIm, a = common["active"]},
  roots = h5IntVector[aimDiracHDF5[checkpoint, grp <> "state_root"]];
  re = aimDiracHDF5[checkpoint, grp <> "dm1_re"];
  im = aimDiracHDF5[checkpoint, grp <> "dm1_im"];
  If[MissingQ[roots] || MissingQ[re] || MissingQ[im],
    Return[<|"ok" -> False, "clause" -> cl["native_state_readable", "unsupported", "layout",
      "cannot read symmetry " <> ToString[symmetry] <> " (state_root, dm1_re, dm1_im) from the checkpoint", "fail"]|>, Module]];
  match = Flatten[Position[roots, root]];
  If[Length[match] =!= 1,
    Return[<|"ok" -> False, "clause" -> cl["native_root_unique", "fail", "identity",
      "the checkpoint does not hold exactly one root " <> ToString[root] <> " in symmetry " <> ToString[symmetry], "fail"]|>, Module]];
  nr = Length[roots];
  re = Flatten[re]; im = Flatten[im];
  If[Length[re] =!= nr na na || Length[im] =!= nr na na || !AllTrue[re, realQ] || !AllTrue[im, realQ],
    Return[<|"ok" -> False, "clause" -> cl["native_state_shape", "fail", "layout",
      "dm1_re and dm1_im are not finite arrays of shape (roots, active, active)", "fail"]|>, Module]];
  nRe = ConstantArray[0., {size, size}];
  nIm = ConstantArray[0., {size, size}];
  Do[nRe[[i, i]] = 1., {i, common["inactive"]}];
  nRe[[a, a]] = ArrayReshape[re, {nr, na, na}][[match[[1]]]];
  nIm[[a, a]] = ArrayReshape[im, {nr, na, na}][[match[[1]]]];
  <|"ok" -> True, "re" -> nRe, "im" -> nIm|>
];

(* every other state of the checkpoint, as {symmetry, root}, in the order the checkpoint lists them *)
cosciOtherStates[checkpoint_String, symmetry_Integer, root_Integer] := Module[{s, r},
  s = h5IntVector[aimDiracHDF5[checkpoint, $cosciBase <> "state_symmetry"]];
  r = h5IntVector[aimDiracHDF5[checkpoint, $cosciBase <> "state_root"]];
  If[MissingQ[s] || MissingQ[r] || Length[s] =!= Length[r], Return[{}, Module]];
  DeleteCases[Transpose[{s, r}], {symmetry, root}]
];

(* The spectral check on the evidence that an AIM replay of the state archived (a density.json with the blocks
   cosci_trdm_density and cosci_signed_channel_evidence): the natural occupations and spinors must rebuild the source
   1-RDM within the roundoff bound, and the counts of negative occupations and channel weights must be the recorded ones.
   Whether the replay's source matrix is the WFX matrix is the first test. The result is its own record, with its own
   verdict; it does not enter the clauses of the state comparison. *)
spectralFromReplay[replay_, wRe_, wIm_, useC_] := Module[
  {d, co, ev, dRe, dIm, vRe, vIm, occ, wts, bound, n, support, nat, cc, rep, ag, link, counts, recorded, parts},
  If[!(StringQ[replay] && FileExistsQ[replay]), Return[<|"verdict" -> "NOT-RUN", "reason" -> "no replay file"|>, Module]];
  d = Quiet[Check[Import[replay, "RawJSON"], $Failed]];
  If[!AssociationQ[d] || !AssociationQ[Lookup[d, "cosci_trdm_density", Null]] ||
      !AssociationQ[Lookup[d, "cosci_signed_channel_evidence", Null]],
    Return[<|"verdict" -> "NOT-RUN", "reason" -> "the replay carries no cosci_signed_channel_evidence", "replay" -> sourceRecord[replay]|>, Module]];
  co = d["cosci_trdm_density"]; ev = d["cosci_signed_channel_evidence"];
  {dRe, dIm, vRe, vIm, occ, wts} = Lookup[ev, {"full_source_rdm_real", "full_source_rdm_imag", "natural_vectors_real",
    "natural_vectors_imag", "natural_occupations_e", "effective_signed_channel_weights_e"}, Null];
  bound = Lookup[co, "occupation_bound_tolerance", Null];
  If[!(ArrayQ[dRe, 2, NumberQ] && ArrayQ[dIm, 2, NumberQ] && ArrayQ[vRe, 2, NumberQ] && ArrayQ[vIm, 2, NumberQ] &&
      ArrayQ[occ, 1, NumberQ] && ArrayQ[wts, 1, NumberQ] && NumberQ[bound]),
    Return[<|"verdict" -> "FAIL", "reason" -> "the replay evidence is not made of numeric arrays", "replay" -> sourceRecord[replay]|>, Module]];
  n = Length[dRe]; support = Length[occ];
  nat = AIM`aimStateCheckSpectral[n, support, dRe, dIm, vRe, vIm, occ, bound, Length[wts], wts];
  cc = If[useC, AIMC`aimCStateCheckSpectral[n, support, dRe, dIm, vRe, vIm, occ, bound, Length[wts], wts], Missing["NotRun"]];
  rep = If[useC && AssociationQ[cc], cc, nat];
  If[!AssociationQ[rep], Return[<|"verdict" -> "FAIL", "reason" -> "the spectral check returned " <> ToString[rep, InputForm],
    "replay" -> sourceRecord[replay]|>, Module]];
  ag = If[useC, agreement[nat, cc], <|"ok" -> True, "compared" -> False|>];
  link = If[Dimensions[N[dRe]] === Dimensions[wRe], Max[Abs[(N[dRe] + I N[dIm]) - (wRe + I wIm)]], Missing["DifferentSize"]];
  counts = <|"negative_occupations" -> rep["n_negative_occupations"] === Lookup[co, "negative_occupation_count", Null],
    "negative_channel_weights" -> rep["n_negative_weights"] === Lookup[ev, "negative_channel_count", Null]|>;
  recorded = <|"natural_occupation_min" -> {Lookup[co, "natural_occupation_min", Null], rep["occupation_min"]},
    "natural_occupation_max" -> {Lookup[co, "natural_occupation_max", Null], rep["occupation_max"]},
    "negative_occupation_l1" -> {Lookup[co, "negative_occupation_l1", Null], rep["negative_occupation_l1"]},
    "negative_channel_weight_sum" -> {Lookup[ev, "negative_channel_weight_sum_e", Null], rep["negative_weight_sum"]},
    "reconstruction_max_abs" -> {Lookup[co, "rdm_spectral_reconstruction_max_abs", Null], rep["residual_max"]},
    "reconstruction_frobenius" -> {Lookup[co, "rdm_spectral_reconstruction_frobenius", Null], rep["residual_frobenius"]}|>;
  parts = <|"replay_source_equals_wfx" -> (NumberQ[link] && atMost[link, 1.*^-12]),
    "occupations_admissible" -> (rep["occupations_admissible"] === 1), "rebuilds_source_rdm" -> (rep["within_bound"] === 1),
    "recorded_counts_equal" -> And @@ Values[counts], "native_wolfram_agrees_with_c" -> TrueQ[ag["ok"]]|>;
  <|"verdict" -> If[And @@ Values[parts], "PASS", "FAIL"], "parts" -> parts, "report" -> rep, "agreement" -> ag,
    "replay_source_to_wfx_max_abs_difference" -> link, "recorded_and_recomputed" -> recorded, "counts_equal" -> counts,
    "replay" -> sourceRecord[replay]|>
];

Options[aimDiracVerifyCOSCI] = {"Tolerance" -> 1.*^-12, "Controls" -> False, "C" -> True, "Loader" -> True,
  "Replay" -> None, "VerifierScript" -> None};

aimDiracVerifyCOSCI[checkpoint_String, wfx_String, symmetry_Integer, root_Integer, OptionsPattern[]] := Module[
  {t0 = AbsoluteTime[], tol = N[OptionValue["Tolerance"]], useC = TrueQ[OptionValue["C"]],
   script = OptionValue["VerifierScript"], claimed, files, clauses = {}, numbers = <||>, extra = <||>,
   text, kr, n, wRe, wIm, common, state, chk, rep, prov, loader, controls, others},
  claimed = <|"kind" -> $cosciKind, "symmetry" -> symmetry, "root" -> root, "wfx_state" -> 1|>;
  files = <|"checkpoint" -> sourceRecord[checkpoint], "wfx" -> sourceRecord[wfx]|>;
  clauses = missingInputs[{checkpoint, wfx}];
  If[clauses =!= {}, Return[assembleReceipt["COSCI", claimed, clauses, numbers, extra, files, t0, script], Module]];

  text = ReadString[wfx];
  kr = aimDiracKRDMBlock[text];
  If[!TrueQ[kr["ok"]] || kr["kind"] =!= $cosciKind,
    AppendTo[clauses, cl["wfx_krdm_block", "fail", "layout",
      If[TrueQ[kr["ok"]], "the selected block is of kind " <> kr["kind"] <> ", not " <> $cosciKind, kr["reason"]]]];
    Return[assembleReceipt["COSCI", claimed, clauses, numbers, extra, files, t0, script], Module]];
  AppendTo[clauses, cl["wfx_krdm_block", "pass", "layout", <|"ordinal" -> kr["ordinal"], "dimension" -> kr["dimension"]|>]];
  n = kr["dimension"]; wRe = kr["re"]; wIm = kr["im"];
  AppendTo[extra, "wfx" -> <|"ordinal" -> kr["ordinal"], "kind" -> kr["kind"], "dimension" -> n,
    "hamiltonian" -> With[{h = aimDiracSection[text, "Relativistic Hamiltonian"]}, If[MissingQ[h], Null, First[StringSplit[h <> " x"]]]]|>];

  (* the state that the WFX itself names, against the one requested *)
  prov = wfxKeyValues[aimDiracSection[text, "COSCI TRDM Density Provenance"]];
  AppendTo[clauses, If[prov === <||>,
    cl["wfx_provenance_names_requested_state", "unrecorded", "record", "no <COSCI TRDM Density Provenance> block", "pass", False],
    cl["wfx_provenance_names_requested_state",
      If[Lookup[prov, "state_symmetry", ""] === ToString[symmetry] && Lookup[prov, "state_root", ""] === ToString[root], "pass", "fail"],
      "record", KeyTake[prov, {"state_symmetry", "state_root", "density_kind", "symmetry_label"}], "fail", False]]];

  common = cosciNativeCommon[checkpoint, n];
  If[!TrueQ[common["ok"]], AppendTo[clauses, common["clause"]];
    Return[assembleReceipt["COSCI", claimed, clauses, numbers, extra, files, t0, script], Module]];
  state = cosciNativeMatrix[checkpoint, common, n, symmetry, root];
  If[!TrueQ[state["ok"]], AppendTo[clauses, state["clause"]];
    Return[assembleReceipt["COSCI", claimed, clauses, numbers, extra, files, t0, script], Module]];

  chk = rdmCheck[n, wRe, wIm, 1, state["re"], state["im"], None, None, tol, useC];
  rep = chk["report"];
  If[!AssociationQ[rep],
    AppendTo[clauses, cl["state_check_ran", "fail", "layout", "the 1-RDM check returned " <> ToString[rep, InputForm], "fail", False]];
    Return[assembleReceipt["COSCI", claimed, clauses, numbers, extra, files, t0, script], Module]];
  AppendTo[clauses, cl["matrix_within_tolerance", If[rep["matches"] == 1, "pass", "fail"], "identity",
    <|"max_abs_difference" -> rep["max_abs_difference"], "tolerance" -> tol|>]];
  AppendTo[clauses, cl["native_wolfram_agrees_with_c", If[TrueQ[chk["agreement"]["ok"]], "pass", "fail"], "identity",
    chk["agreement"], "fail", False]];
  numbers = Join[<|"dimension" -> n, "absolute_tolerance" -> tol|>, rdmNumbers[rep]];

  loader = loaderCrossCheck[wfx, kr["ordinal"], $cosciKind, wRe, wIm, TrueQ[OptionValue["Loader"]] && useC];
  AppendTo[extra, "loader" -> loader];
  If[loader["status"] === "loaded",
    AppendTo[clauses, cl["loader_matrix_equals_parsed", If[TrueQ[loader["identical"]], "pass", "fail"], "identity",
      loader["max_abs_difference_to_parsed"], "fail", False]]];

  If[StringQ[OptionValue["Replay"]],
    AppendTo[extra, "spectral" -> spectralFromReplay[OptionValue["Replay"], wRe, wIm, useC]]];

  If[TrueQ[OptionValue["Controls"]],
    others = cosciOtherStates[checkpoint, symmetry, root];
    controls = Map[Function[{sr}, Module[{cs = cosciNativeMatrix[checkpoint, common, n, sr[[1]], sr[[2]]], cc},
      If[!TrueQ[cs["ok"]], <|"symmetry" -> sr[[1]], "root" -> sr[[2]], "status" -> "unreadable", "max_abs_difference" -> Null|>,
        cc = rdmCheck[n, wRe, wIm, 1, state["re"], state["im"], cs["re"], cs["im"], tol, useC]["report"];
        <|"symmetry" -> sr[[1]], "root" -> sr[[2]], "status" -> If[cc["control_rejected"] == 1, "rejected", "accepted"],
          "max_abs_difference" -> cc["control_max_abs_difference"]|>]]], others];
    AppendTo[extra, "controls" -> <|"count" -> Length[controls],
      "rejected" -> Count[controls, c_ /; c["status"] === "rejected"],
      "accepted" -> Select[controls, #["status"] === "accepted" &],
      "all" -> controls|>]];

  assembleReceipt["COSCI", claimed, clauses, numbers, extra, files, t0, script]
];

(* ------------------------------------------------------------------------------------------------------------ *)
(* MP2                                                                                                          *)
(* ------------------------------------------------------------------------------------------------------------ *)

$mp2Kind = "MP2_UNRELAXED";
$mp2DensityKind = "MP2 unrelaxed total spinor 1-RDM";
$mp2Layout = "Fortran DMO(i,j,k); scalar k=IPQTOQ(1,0); full size";
$mp2TraceTolerance = 1.*^-8;

(* json.loads on a provenance section: an Association, or $Failed *)
parseJSONObject[s_] := If[!StringQ[s], $Failed,
  With[{r = Quiet[Check[ImportString[s, "RawJSON"], $Failed]]}, If[AssociationQ[r], r, $Failed]]];

(* Python's "type(x) is int": a JSON integer, and not a bool *)
isInt[x_] := IntegerQ[x];
(* A JSON number that Wolfram reads as an integer, a rational (1e-06 has no decimal point) or a real; N makes it a real *)
isNum[x_] := NumberQ[x] && realQ[N[x]];

(* The native MP2 density in pair form. Returns <|"ok" -> True, "pair" -> P (n_mo x n_mo), "info" -> ...|>, or the
   clauses that stop the comparison. *)
mp2Native[checkpoint_String, spinorDimension_Integer] := Module[
  {base = "/result/wavefunctions/mbpt/", d, method, nMo, nFsym, nz, added, kind, layout, basisPath, basis, basisId,
   mobasisId, dens, dmo, c1, mapSource, pair, occ, refEl, repTrace, calcTrace, stop},
  d = base <> "mp2_density/";
  stop[name_, status_, detail_] := <|"ok" -> False, "clause" -> cl[name, status, "layout", detail, "unsupported"]|>;
  method = h5String[aimDiracHDF5[checkpoint, base <> "method"]];
  If[MissingQ[method], Return[stop["native_has_mp2_density", "unsupported", "the checkpoint has no MP2 density (no /result/wavefunctions/mbpt/method)"], Module]];
  If[method =!= "MP2", Return[stop["native_method_is_mp2", "fail", "the native wavefunction method is " <> method], Module]];
  nMo = h5Integer[aimDiracHDF5[checkpoint, d <> "n_mo"]];
  nFsym = h5Integer[aimDiracHDF5[checkpoint, d <> "n_fsym"]];
  nz = h5Integer[aimDiracHDF5[checkpoint, d <> "nz"]];
  added = h5Integer[aimDiracHDF5[checkpoint, d <> "reference_density_added"]];
  kind = h5String[aimDiracHDF5[checkpoint, d <> "density_kind"]];
  layout = h5String[aimDiracHDF5[checkpoint, d <> "matrix_layout"]];
  If[AnyTrue[{nMo, nFsym, nz, added, kind, layout}, MissingQ],
    Return[stop["native_layout", "unsupported", "the MP2 density group lacks one of n_mo, n_fsym, nz, reference_density_added, density_kind, matrix_layout"], Module]];
  If[nMo < 1 || nFsym < 1, Return[stop["native_layout", "unsupported", "n_mo and n_fsym must be positive"], Module]];
  If[2 nMo =!= spinorDimension,
    Return[stop["native_dimension_matches_wfx", "unsupported", "2 n_mo = " <> ToString[2 nMo] <> ", the WFX dimension is " <> ToString[spinorDimension]], Module]];
  If[nz =!= 1,
    Return[stop["native_density_is_scalar", "unsupported", "the native MP2 density has nz = " <> ToString[nz] <>
      " (complex channels); only the scalar nz = 1 layout is supported, layout " <> layout], Module]];
  If[added =!= 1 || kind =!= $mp2DensityKind || layout =!= $mp2Layout,
    Return[stop["native_layout", "unsupported", <|"reference_density_added" -> added, "density_kind" -> kind, "matrix_layout" -> layout|>], Module]];
  basisPath = h5String[aimDiracHDF5[checkpoint, d <> "basis_group"]];
  If[MissingQ[basisPath] || StringTrim[basisPath, "/"] === "",
    Return[stop["native_basis_group", "unsupported", "the linked native basis path is invalid"], Module]];
  basis = "/" <> StringTrim[basisPath, "/"] <> "/";
  basisId = h5Integer[aimDiracHDF5[checkpoint, d <> "basis_mobasis_id"]];
  mobasisId = h5Integer[aimDiracHDF5[checkpoint, basis <> "mobasis_id"]];
  If[MissingQ[basisId] || MissingQ[mobasisId],
    Return[stop["native_basis_group", "unsupported", "the linked native basis group or its mobasis_id is absent"], Module]];
  If[basisId =!= mobasisId,
    Return[stop["native_basis_identity", "fail", "the linked basis identity does not match the MP2 density"], Module]];
  dens = aimDiracHDF5[checkpoint, d <> "density_mo"];
  If[MissingQ[dens] || !(ArrayQ[dens, _, realQ]) || Length[Flatten[dens]] =!= nMo nMo nz,
    Return[stop["native_density_array", "unsupported", "density_mo is absent, not finite real, or has the wrong size"], Module]];
  (* reshape(n_mo, n_mo, nz, order="F")[:, :, 0] *)
  dmo = Transpose[ArrayReshape[Take[fortranFlatten[dens], nMo nMo], {nMo, nMo}]];
  c1 = h5IntVector[aimDiracHDF5[checkpoint, basis <> "mo_index_C1"]];
  Which[
    !MissingQ[c1],
      If[Length[c1] =!= nMo || Min[c1] < 1 || Max[c1] > nMo || Length[DeleteDuplicates[c1]] =!= nMo,
        Return[stop["native_c1_map", "fail", "the native C1 MO map is not a permutation of 1..n_mo"], Module]];
      mapSource = "native mo_index_C1",
    nFsym === 1, c1 = Range[nMo]; mapSource = "single-irrep identity",
    True, Return[stop["native_c1_map", "unsupported", "a multi-irrep basis (n_fsym = " <> ToString[nFsym] <>
      ") without the native mo_index_C1 map"], Module]];
  pair = dmo[[c1, c1]];
  occ = aimDiracHDF5[checkpoint, basis <> "occupations_C1"];
  refEl = h5Real[aimDiracHDF5[checkpoint, d <> "reference_electrons"]];
  repTrace = h5Real[aimDiracHDF5[checkpoint, d <> "density_trace"]];
  If[MissingQ[occ] || MissingQ[refEl] || MissingQ[repTrace] || !AllTrue[Flatten[occ], realQ] || Length[Flatten[occ]] =!= nMo,
    Return[stop["native_counts_readable", "unsupported", "the reference occupations or electron counts are absent or invalid"], Module]];
  calcTrace = Tr[pair];
  If[!(atMost[Abs[calcTrace - repTrace], $mp2TraceTolerance] && atMost[Abs[2. Total[Flatten[occ]] - refEl], $mp2TraceTolerance]),
    Return[stop["native_counts_agree", "fail", <|"calculated_trace" -> calcTrace, "reported_trace" -> repTrace,
      "twice_reference_occupation_sum" -> 2. Total[Flatten[occ]], "reference_electrons" -> refEl|>], Module]];
  <|"ok" -> True, "pair" -> pair, "info" -> <|"native_mo_count" -> nMo, "native_irrep_count" -> nFsym,
    "native_c1_map_source" -> mapSource, "native_c1_map" -> c1, "basis_mobasis_id" -> basisId,
    "reference_electrons" -> refEl, "density_trace" -> repTrace, "scf_reference_kramers_pairs" -> Total[Flatten[occ]]|>|>
];

Options[aimDiracVerifyMP2] = {"Tolerance" -> 1.*^-15, "C" -> True, "Loader" -> True, "VerifierScript" -> None};

aimDiracVerifyMP2[checkpoint_, wfx_String, OptionsPattern[]] := Module[
  {t0 = AbsoluteTime[], tol = N[OptionValue["Tolerance"]], useC = TrueQ[OptionValue["C"]],
   script = OptionValue["VerifierScript"], claimed, files, clauses = {}, numbers = <||>, extra = <||>,
   text, electrons, kr, n, wRe, wIm, prov, nat, info, chk, rep, loader, pm, c1, rt, ref, repT},
  claimed = <|"kind" -> $mp2Kind, "wfx_state" -> 1|>;
  files = <|"checkpoint" -> sourceRecord[checkpoint], "wfx" -> sourceRecord[wfx]|>;
  If[!(NumericQ[tol] && 0. < tol <= 1.*^-12),
    Return[Failure["InvalidTolerance", <|"Tolerance" -> tol|>], Module]];
  clauses = missingInputs[{checkpoint, wfx}];
  If[clauses =!= {}, Return[assembleReceipt["MP2", claimed, clauses, numbers, extra, files, t0, script], Module]];

  text = ReadString[wfx];
  electrons = wfxInteger[text, "Number of Electrons"];
  kr = aimDiracKRDMBlock[text];
  If[MissingQ[electrons] || !TrueQ[kr["ok"]],
    AppendTo[clauses, cl["wfx_krdm_block", "fail", "layout",
      If[MissingQ[electrons], "invalid electron count", kr["reason"]]]];
    Return[assembleReceipt["MP2", claimed, clauses, numbers, extra, files, t0, script], Module]];
  n = kr["dimension"]; wRe = kr["re"]; wIm = kr["im"];
  If[kr["ordinal"] =!= 1 || kr["kind"] =!= $mp2Kind || n < 2 || OddQ[n],
    AppendTo[clauses, cl["wfx_krdm_block", "fail", "layout",
      "expected the MP2_UNRELAXED block of state ordinal 1 with an even dimension of at least 2; got " <>
        ToString[<|"ordinal" -> kr["ordinal"], "kind" -> kr["kind"], "dimension" -> n|>, InputForm]]];
    Return[assembleReceipt["MP2", claimed, clauses, numbers, extra, files, t0, script], Module]];
  AppendTo[clauses, cl["wfx_krdm_block", "pass", "layout", <|"ordinal" -> 1, "dimension" -> n|>]];
  prov = parseJSONObject[aimDiracSection[text, "MP2 Unrelaxed Density Provenance"]];
  If[prov === $Failed || Lookup[prov, "kind", Null] =!= $mp2Kind,
    AppendTo[clauses, cl["wfx_provenance_block", "fail", "layout", "missing or malformed MP2_UNRELAXED density provenance"]];
    Return[assembleReceipt["MP2", claimed, clauses, numbers, extra, files, t0, script], Module]];
  AppendTo[extra, "wfx" -> <|"ordinal" -> 1, "kind" -> $mp2Kind, "dimension" -> n, "electrons" -> electrons,
    "model" -> With[{m = aimDiracSection[text, "Model"]}, If[MissingQ[m], Null, StringTrim[m]]],
    "hamiltonian" -> With[{h = aimDiracSection[text, "Relativistic Hamiltonian"]}, If[MissingQ[h], Null, First[StringSplit[h <> " x"]]]]|>];

  nat = mp2Native[checkpoint, n];
  If[!TrueQ[nat["ok"]], AppendTo[clauses, nat["clause"]];
    Return[assembleReceipt["MP2", claimed, clauses, numbers, extra, files, t0, script], Module]];
  info = nat["info"];

  chk = rdmCheck[n, wRe, wIm, 2, nat["pair"], None, None, None, tol, useC];
  rep = chk["report"];
  If[!AssociationQ[rep],
    AppendTo[clauses, cl["state_check_ran", "fail", "layout", "the 1-RDM check returned " <> ToString[rep, InputForm], "fail", False]];
    Return[assembleReceipt["MP2", claimed, clauses, numbers, extra, files, t0, script], Module]];
  ref = info["reference_electrons"];
  AppendTo[clauses, cl["matrix_within_tolerance", If[rep["matches"] == 1, "pass", "fail"], "identity",
    <|"max_abs_difference" -> rep["max_abs_difference"], "tolerance" -> tol|>]];
  AppendTo[clauses, cl["wfx_hermitian", If[atMost[rep["wfx_hermiticity"], tol], "pass", "fail"], "identity", rep["wfx_hermiticity"]]];
  AppendTo[clauses, cl["native_hermitian", If[atMost[rep["native_hermiticity"], tol], "pass", "fail"], "identity", rep["native_hermiticity"]]];
  AppendTo[clauses, cl["trace_is_real", If[atMost[Abs[rep["wfx_trace_im"]], tol], "pass", "fail"], "identity", rep["wfx_trace_im"]]];
  AppendTo[clauses, cl["wfx_electrons_equal_native_reference", If[atMost[Abs[electrons - ref], $mp2TraceTolerance], "pass", "fail"], "identity",
    <|"wfx" -> electrons, "native" -> ref|>]];
  AppendTo[clauses, cl["trace_equals_native_reference", If[atMost[Abs[rep["wfx_trace_re"] - ref], $mp2TraceTolerance], "pass", "fail"], "identity",
    <|"trace" -> rep["wfx_trace_re"], "native" -> ref|>]];

  (* the WFX provenance against the native file; an older export need not carry every key *)
  pm = prov;
  AppendTo[clauses, cl["provenance_wfx_state", If[isInt[Lookup[pm, "wfx_state", Null]] && pm["wfx_state"] === 1, "pass", "fail"], "record", Lookup[pm, "wfx_state", Null]]];
  AppendTo[clauses, cl["provenance_electron_count", If[isInt[Lookup[pm, "electron_count", Null]] && pm["electron_count"] === electrons, "pass", "fail"], "record", Lookup[pm, "electron_count", Null]]];
  AppendTo[clauses, cl["provenance_basis_mobasis_id", If[isInt[Lookup[pm, "basis_mobasis_id", Null]] && pm["basis_mobasis_id"] === info["basis_mobasis_id"], "pass", "fail"], "record",
    <|"wfx" -> Lookup[pm, "basis_mobasis_id", Null], "native" -> info["basis_mobasis_id"]|>]];
  rt = Lookup[pm, "reference_electrons", Null];
  AppendTo[clauses, cl["provenance_reference_electrons", If[isNum[rt] && rt == electrons, "pass", "fail"], "record", rt]];
  c1 = Lookup[pm, "c1_column_to_native_mo", Missing["Absent"]];
  AppendTo[clauses, Which[
    MissingQ[c1], cl["provenance_c1_map_equals_native", "unrecorded", "record",
      "the WFX provenance lists no c1_column_to_native_mo (older export); the comparison used the native map (" <> info["native_c1_map_source"] <> ")", "fail"],
    ListQ[c1] && VectorQ[c1, IntegerQ] && c1 === info["native_c1_map"], cl["provenance_c1_map_equals_native", "pass", "record", Length[c1]],
    True, cl["provenance_c1_map_equals_native", "fail", "record",
      <|"wfx_entries" -> If[ListQ[c1], Length[c1], Null], "native_entries" -> Length[info["native_c1_map"]]|>]]];
  repT = Lookup[pm, "density_trace", Null];
  AppendTo[clauses, cl["provenance_density_trace", If[isNum[repT] && atMost[Abs[N[repT] - info["density_trace"]], $mp2TraceTolerance], "pass", "fail"], "record",
    <|"wfx" -> repT, "native" -> info["density_trace"]|>]];
  AppendTo[clauses, cl["native_wolfram_agrees_with_c", If[TrueQ[chk["agreement"]["ok"]], "pass", "fail"], "identity", chk["agreement"], "fail", False]];
  numbers = Join[<|"dimension" -> n, "absolute_tolerance" -> tol|>, rdmNumbers[rep], KeyTake[info, {"native_mo_count", "native_irrep_count",
    "native_c1_map_source", "basis_mobasis_id", "reference_electrons", "density_trace", "scf_reference_kramers_pairs"}]];

  loader = loaderCrossCheck[wfx, 1, $mp2Kind, wRe, wIm, TrueQ[OptionValue["Loader"]] && useC];
  AppendTo[extra, "loader" -> loader];
  If[loader["status"] === "loaded",
    AppendTo[clauses, cl["loader_matrix_equals_parsed", If[TrueQ[loader["identical"]], "pass", "fail"], "identity",
      loader["max_abs_difference_to_parsed"], "fail", False]]];
  assembleReceipt["MP2", claimed, clauses, numbers, extra, files, t0, script]
];

(* ------------------------------------------------------------------------------------------------------------ *)
(* CCSDG Lambda                                                                                                 *)
(* ------------------------------------------------------------------------------------------------------------ *)

$ccsdgKind = "CCSDG_LAMBDA_UNRELAXED";
$ccsdgDensityBasis = "DIRAC Kramers-spinor MO basis (quaternion-expanded)";
$ccsdgOrbitalOrder = "DIRAC MO order: irrep-major Kramers pairs; unbarred then barred spinors per pair";
$ccsdgBasisOrderLegacy = {"DIRAC quaternion MO order: irrep-major Kramers pairs", "Spinor index 2p-1 is unbarred; 2p is barred",
  "Exported C1 pair p maps to source pair mo_index_C1[p]; positronic pairs excluded"};
$ccsdgBasisOrderJSON = "WFX spinor index order: C1 orbital pair p maps through mo_index_C1[p] to the original irrep-major DIRAC MO order; each pair expands to unbarred then barred spinor. Positronic pairs are excluded after applying the same C1-to-native map.";
$ccsdgTraceTolerance = 1.*^-8;
$ccsdgMaxMatrixTolerance = 1.*^-10;

normalizeSpace[s_String] := StringRiffle[StringSplit[s], " "];

(* numpy.isclose(a, b, rtol, atol) *)
isClose[a_, b_, rtol_, atol_] := atMost[Abs[a - b], atol + rtol Abs[b]];

(* The native CCSDG Lambda 1-RDM, reduced to the electron sector in the WFX order, and every value that the WFX
   provenance is compared with. Returns <|"ok" -> True, ...|> or the clause that stops the comparison. *)
ccsdgNative[checkpoint_String, wfxPairCount_Integer] := Module[
  {d = "/result/wavefunctions/ccsdg/", b = "/result/wavefunctions/scf/mobasis/", stop, nMo, nSp, nPos, nFsym, nOpen,
   nRef, active, kind, basis, order, irr, flags = {}, flagStatus, ampRms, ampTol, lamRms, lamTol, ampIt, lamIt, re, im,
   mat, c1, shell, el, src, sp, electronMatrix, occ, refOcc, refEl, repCount, repErr, fullTrace, selTrace, occTrace,
   repHerm, measHerm, elHerm, notes = {}, limits = {}},
  stop[name_, status_, detail_, strictAs_ : "unsupported"] := <|"ok" -> False, "clause" -> cl[name, status, "layout", detail, strictAs]|>;
  nMo = h5Integer[aimDiracHDF5[checkpoint, d <> "n_mo"]];
  nSp = h5Integer[aimDiracHDF5[checkpoint, d <> "n_spinors"]];
  nPos = h5Integer[aimDiracHDF5[checkpoint, d <> "n_positronic"]];
  nFsym = h5Integer[aimDiracHDF5[checkpoint, d <> "n_fsym"]];
  nOpen = h5Integer[aimDiracHDF5[checkpoint, d <> "n_open_shells"]];
  nRef = h5Integer[aimDiracHDF5[checkpoint, d <> "n_electrons_reference"]];
  If[AnyTrue[{nMo, nSp, nPos, nFsym, nOpen, nRef}, MissingQ],
    Return[stop["native_has_ccsdg_density", "unsupported", "the checkpoint lacks /result/wavefunctions/ccsdg or one of its dimension datasets"], Module]];
  If[!(nMo >= 1 && nSp === 2 nMo && 0 <= nPos < nMo && nFsym >= 1 && nOpen === 0 && nRef >= 1 && 2 (nMo - nPos) === 2 wfxPairCount),
    Return[stop["native_dimensions_supported", "unsupported", <|"n_mo" -> nMo, "n_spinors" -> nSp, "n_positronic" -> nPos, "n_fsym" -> nFsym,
      "n_open_shells" -> nOpen, "n_electrons_reference" -> nRef, "wfx_pairs" -> wfxPairCount|>], Module]];
  active = h5Integer[aimDiracHDF5[checkpoint, d <> "active"]];
  kind = h5String[aimDiracHDF5[checkpoint, d <> "density_kind"]];
  basis = h5String[aimDiracHDF5[checkpoint, d <> "density_basis"]];
  order = h5String[aimDiracHDF5[checkpoint, d <> "orbital_order"]];
  If[AnyTrue[{active, kind, basis, order}, MissingQ] || active =!= 1 || StringTrim[kind] =!= $ccsdgKind ||
      StringTrim[order] =!= $ccsdgOrbitalOrder,
    Return[stop["native_density_is_lambda", "unsupported", "the native density is not the supported CCSDG Lambda 1-RDM"], Module]];
  (* the density-basis text, compared exactly; the same words with other white space are a limit, not a refusal *)
  Which[
    StringTrim[basis] === $ccsdgDensityBasis, Null,
    normalizeSpace[basis] === normalizeSpace[$ccsdgDensityBasis],
      AppendTo[limits, cl["native_density_basis_text", "limit", "layout", "the density_basis text differs from the expected only in white space: " <> ToString[basis, InputForm], "unsupported"]],
    True, Return[stop["native_density_is_lambda", "unsupported", "the native density basis text is " <> ToString[basis, InputForm]], Module]];
  irr = h5IntVector[aimDiracHDF5[checkpoint, d <> "n_mo_per_irrep"]];
  If[MissingQ[irr] || Length[irr] =!= nFsym || Min[irr] < 0 || Total[irr] =!= nMo,
    Return[stop["native_irrep_dimensions", "unsupported", "the native irrep dimensions are inconsistent"], Module]];

  (* the convergence flags: the two convergence flags are required; the three export flags exist in newer checkpoints *)
  Do[
    With[{v = h5Integer[aimDiracHDF5[checkpoint, d <> f]]},
      If[MissingQ[v], Return[stop["native_" <> f, "unsupported", "the checkpoint lacks " <> f, "unsupported"], Module]];
      If[v =!= 1, Return[stop["native_" <> f, "fail", f <> " is " <> ToString[v], "fail"], Module]]],
    {f, {"amplitude_converged", "lambda_converged"}}];
  flagStatus = Table[With[{v = h5Integer[aimDiracHDF5[checkpoint, d <> f]]}, f -> v],
    {f, {"lambda_export_requested", "lambda_export_attempted", "lambda_export_refined"}}];
  Which[
    AllTrue[flagStatus[[All, 2]], # === 1 &], Null,
    AllTrue[flagStatus[[All, 2]], MissingQ],
      AppendTo[limits, cl["native_export_flags", "unrecorded", "record",
        "the checkpoint (an older layout) records none of lambda_export_requested, lambda_export_attempted, lambda_export_refined; the refinement of the exported Lambda density is not recorded", "unsupported"]],
    True, Return[stop["native_export_flags", "fail", "export flags: " <> ToString[flagStatus, InputForm], "fail"], Module]];

  ampRms = h5Real[aimDiracHDF5[checkpoint, d <> "amplitude_rms"]];
  ampTol = h5Real[aimDiracHDF5[checkpoint, d <> "amplitude_tolerance"]];
  lamRms = h5Real[aimDiracHDF5[checkpoint, d <> "lambda_rms"]];
  lamTol = h5Real[aimDiracHDF5[checkpoint, d <> "lambda_tolerance"]];
  ampIt = h5Integer[aimDiracHDF5[checkpoint, d <> "amplitude_iterations"]];
  lamIt = h5Integer[aimDiracHDF5[checkpoint, d <> "lambda_iterations"]];
  If[AnyTrue[{ampRms, ampTol, lamRms, lamTol, ampIt, lamIt}, MissingQ] || !AllTrue[{ampRms, ampTol, lamRms, lamTol}, realQ] ||
      !(ampTol > 0. && lamTol > 0. && atMost[ampRms, ampTol] && atMost[lamRms, lamTol] && ampIt >= 1 && lamIt >= 1),
    Return[stop["native_converged", "fail", <|"amplitude_rms" -> ampRms, "amplitude_tolerance" -> ampTol, "lambda_rms" -> lamRms,
      "lambda_tolerance" -> lamTol, "amplitude_iterations" -> ampIt, "lambda_iterations" -> lamIt|>, "fail"], Module]];

  re = Flatten[aimDiracHDF5[checkpoint, d <> "rdm_re"]];
  im = Flatten[aimDiracHDF5[checkpoint, d <> "rdm_im"]];
  If[Length[re] =!= nSp nSp || Length[im] =!= nSp nSp || !AllTrue[re, realQ] || !AllTrue[im, realQ],
    Return[stop["native_matrix_readable", "fail", "the native CCSDG matrix has an invalid shape or value", "fail"], Module]];
  (* STORE_CCSDG_RDM writes a full row-major matrix *)
  mat = ArrayReshape[re, {nSp, nSp}] + I ArrayReshape[im, {nSp, nSp}];

  c1 = h5IntVector[aimDiracHDF5[checkpoint, b <> "mo_index_C1"]];
  If[MissingQ[c1] || Length[c1] =!= nMo || Min[c1] < 1 || Max[c1] > nMo || Length[DeleteDuplicates[c1]] =!= nMo,
    Return[stop["native_c1_map", "fail", "the native C1 pair-to-MO map is not a permutation", "fail"], Module]];
  shell = h5IntVector[aimDiracHDF5[checkpoint, b <> "shell_id_C1"]];
  If[MissingQ[shell] || Length[shell] =!= nMo,
    Return[stop["native_c1_pair_types", "fail", "the native C1 pair type map has an invalid shape or type", "fail"], Module]];
  If[Count[shell, -2] =!= nPos,
    Return[stop["native_positronic_count", "fail", "the native positronic pair count disagrees with the C1 map", "fail"], Module]];
  el = Select[Range[Length[shell]], shell[[#]] =!= -2 &];
  If[Length[el] =!= wfxPairCount,
    Return[stop["native_electron_pairs_match_wfx", "fail", "the electron pair count does not match the WFX basis", "fail"], Module]];
  src = c1[[el]];
  sp = Flatten[Transpose[{2 src - 1, 2 src}]];
  electronMatrix = mat[[sp, sp]];
  elHerm = Max[Abs[electronMatrix - ConjugateTranspose[electronMatrix]]];

  occ = aimDiracHDF5[checkpoint, b <> "occupations_C1"];
  occ = If[MissingQ[occ], occ, Flatten[occ]];
  If[MissingQ[occ] || Length[occ] =!= nMo || !AllTrue[occ, realQ],
    Return[stop["native_reference_occupations", "fail", "the native reference occupations have an invalid shape or value", "fail"], Module]];
  refOcc = occ[[el]];
  refEl = N[nRef];
  repCount = h5Real[aimDiracHDF5[checkpoint, d <> "electron_count"]];
  repErr = h5Real[aimDiracHDF5[checkpoint, d <> "electron_count_error"]];
  fullTrace = Re[Tr[mat]];
  selTrace = Re[Tr[electronMatrix]];
  occTrace = 2. Total[refOcc];
  If[MissingQ[repCount] || MissingQ[repErr] ||
      !(atMost[Abs[repCount - nRef], $ccsdgTraceTolerance] && atMost[Abs[fullTrace - nRef], $ccsdgTraceTolerance] &&
        atMost[Abs[selTrace - nRef], $ccsdgTraceTolerance] && atMost[Abs[occTrace - nRef], $ccsdgTraceTolerance] &&
        atMost[Abs[repErr - (repCount - nRef)], $ccsdgTraceTolerance]),
    Return[stop["native_electron_counts_agree", "fail", <|"reported" -> repCount, "full_trace" -> fullTrace, "electron_trace" -> selTrace,
      "reference_occupation_trace" -> occTrace, "reference" -> nRef|>, "fail"], Module]];
  repHerm = h5Real[aimDiracHDF5[checkpoint, d <> "hermiticity_residual"]];
  measHerm = Max[Abs[mat - ConjugateTranspose[mat]]];
  If[MissingQ[repHerm] || !(atMost[measHerm, $ccsdgMaxMatrixTolerance] && atMost[elHerm, $ccsdgMaxMatrixTolerance] && atMost[repHerm, $ccsdgMaxMatrixTolerance]),
    Return[stop["native_matrix_hermitian", "fail", <|"measured" -> measHerm, "electron_sector" -> elHerm, "reported" -> repHerm|>, "fail"], Module]];

  <|"ok" -> True, "re" -> Re[electronMatrix], "im" -> Im[electronMatrix], "limits" -> limits,
    "scfReference" -> N[DiagonalMatrix[Flatten[Transpose[{refOcc, refOcc}]]]],
    "info" -> <|"native_pair_count" -> nMo, "native_spinor_count" -> nSp, "native_positronic_pair_count" -> nPos,
      "native_electron_pair_count" -> Length[el], "native_irrep_count" -> nFsym, "native_c1_map" -> c1,
      "reference_electrons" -> refEl, "native_full_trace" -> fullTrace, "native_electron_sector_trace" -> selTrace,
      "reference_occupation_trace" -> occTrace, "amplitude_rms" -> ampRms, "amplitude_tolerance" -> ampTol,
      "amplitude_iterations" -> ampIt, "lambda_rms" -> lamRms, "lambda_tolerance" -> lamTol, "lambda_iterations" -> lamIt,
      "native_hermiticity_error" -> measHerm, "native_electron_sector_hermiticity_error" -> elHerm,
      "native_reported_hermiticity_error" -> repHerm, "native_export_flags" -> flagStatus|>|>
];

Options[aimDiracVerifyCCSDG] = {"Tolerance" -> 1.*^-12, "C" -> True, "Loader" -> True, "VerifierScript" -> None};

aimDiracVerifyCCSDG[checkpoint_, wfx_String, OptionsPattern[]] := Module[
  {t0 = AbsoluteTime[], tol = N[OptionValue["Tolerance"]], useC = TrueQ[OptionValue["C"]],
   script = OptionValue["VerifierScript"], claimed, files, clauses = {}, numbers = <||>, extra = <||>,
   text, electrons, model, hamiltonian, spinorCount, pairCount, orderText, order, orderKind, kr, n, wRe, wIm, provText, prov,
   provKind, nat, info, chk, scfChk, rep, loader, native, pv, jsonProv, legacyValues, lines, v},
  claimed = <|"kind" -> $ccsdgKind, "wfx_state" -> 1|>;
  files = <|"checkpoint" -> sourceRecord[checkpoint], "wfx" -> sourceRecord[wfx]|>;
  If[!(NumericQ[tol] && 0. < tol <= $ccsdgMaxMatrixTolerance),
    Return[Failure["InvalidTolerance", <|"Tolerance" -> tol|>], Module]];
  clauses = missingInputs[{checkpoint, wfx}];
  If[clauses =!= {}, Return[assembleReceipt["CCSDG", claimed, clauses, numbers, extra, files, t0, script], Module]];

  text = ReadString[wfx];
  electrons = wfxInteger[text, "Number of Electrons"];
  model = With[{m = aimDiracSection[text, "Model"]}, If[MissingQ[m], m, StringTrim[m]]];
  hamiltonian = With[{h = aimDiracSection[text, "Relativistic Hamiltonian"]}, If[MissingQ[h], Null, First[StringSplit[h <> " x"]]]];
  If[MissingQ[electrons] || MissingQ[model],
    AppendTo[clauses, cl["wfx_header", "fail", "layout", "the WFX lacks a valid <Number of Electrons> or <Model>"]];
    Return[assembleReceipt["CCSDG", claimed, clauses, numbers, extra, files, t0, script], Module]];
  (* the Python verifier read only the four-component 4C-DHF export *)
  AppendTo[clauses, If[model === "4C-DHF", cl["wfx_model_is_4c_dhf", "pass", "layout", model],
    cl["wfx_model_is_4c_dhf", "limit", "layout", <|"model" -> model, "hamiltonian" -> hamiltonian|>, "unsupported"]]];
  spinorCount = wfxInteger[text, "Kramers Spinor Count"];
  pairCount = wfxInteger[text, "Kramers Pair Spinor Count"];
  If[MissingQ[spinorCount] || MissingQ[pairCount] || spinorCount =!= 2 pairCount || pairCount < 1,
    AppendTo[clauses, cl["wfx_spinor_counts", "fail", "layout", "invalid Kramers spinor counts"]];
    Return[assembleReceipt["CCSDG", claimed, clauses, numbers, extra, files, t0, script], Module]];
  order = aimDiracSection[text, "CCSDG Density Basis Order"];
  If[MissingQ[order],
    AppendTo[clauses, cl["wfx_basis_order", "unsupported", "layout", "the WFX has no <CCSDG Density Basis Order> section"]];
    Return[assembleReceipt["CCSDG", claimed, clauses, numbers, extra, files, t0, script], Module]];
  lines = Select[StringTrim /@ StringSplit[order, "\n"], # =!= "" &];
  orderKind = Which[
    lines === $ccsdgBasisOrderLegacy, "legacy",
    Length[lines] === 1 && normalizeSpace[First[lines]] === normalizeSpace[$ccsdgBasisOrderJSON], "json",
    True, "unknown"];
  AppendTo[clauses, Switch[orderKind,
    "legacy", cl["wfx_basis_order", "pass", "layout", "legacy three-line order"],
    "json", cl["wfx_basis_order", "limit", "layout", "single-line order of the newer export", "unsupported"],
    _, cl["wfx_basis_order", "unsupported", "layout", "unsupported CCSDG density basis ordering"]]];
  If[orderKind === "unknown", Return[assembleReceipt["CCSDG", claimed, clauses, numbers, extra, files, t0, script], Module]];

  kr = aimDiracKRDMBlock[text];
  If[!TrueQ[kr["ok"]] || kr["ordinal"] =!= 1 || kr["kind"] =!= $ccsdgKind || kr["dimension"] =!= spinorCount,
    AppendTo[clauses, cl["wfx_krdm_block", "fail", "layout",
      If[TrueQ[kr["ok"]], "expected root 1 CCSDG_LAMBDA_UNRELAXED in the " <> ToString[spinorCount] <> "-spinor basis; got " <>
        ToString[<|"ordinal" -> kr["ordinal"], "kind" -> kr["kind"], "dimension" -> kr["dimension"]|>, InputForm], kr["reason"]]]];
    Return[assembleReceipt["CCSDG", claimed, clauses, numbers, extra, files, t0, script], Module]];
  AppendTo[clauses, cl["wfx_krdm_block", "pass", "layout", <|"ordinal" -> 1, "dimension" -> spinorCount|>]];
  n = kr["dimension"]; wRe = kr["re"]; wIm = kr["im"];

  (* provenance: two lines of text (legacy) or a JSON object (newer export) *)
  provText = aimDiracSection[text, "CCSDG Density Provenance"];
  If[MissingQ[provText],
    AppendTo[clauses, cl["wfx_provenance_block", "fail", "layout", "the WFX has no <CCSDG Density Provenance> section"]];
    Return[assembleReceipt["CCSDG", claimed, clauses, numbers, extra, files, t0, script], Module]];
  jsonProv = StringStartsQ[StringTrim[provText], "{"];
  If[jsonProv,
    prov = parseJSONObject[provText];
    If[prov === $Failed || Lookup[prov, "kind", Null] =!= $ccsdgKind || !isNum[Lookup[prov, "n_electrons_reference", Null]] ||
        prov["n_electrons_reference"] =!= electrons || !(isNum[Lookup[prov, "amplitude_tolerance", Null]] && prov["amplitude_tolerance"] > 0) ||
        !(isNum[Lookup[prov, "lambda_tolerance", Null]] && prov["lambda_tolerance"] > 0) ||
        !(isInt[Lookup[prov, "amplitude_iterations", Null]] && prov["amplitude_iterations"] >= 1) ||
        !(isInt[Lookup[prov, "lambda_iterations", Null]] && prov["lambda_iterations"] >= 1),
      AppendTo[clauses, cl["wfx_provenance_block", "fail", "layout", "malformed, method-mismatched or inconsistent JSON CCSDG density provenance"]];
      Return[assembleReceipt["CCSDG", claimed, clauses, numbers, extra, files, t0, script], Module]],
    lines = Select[StringTrim /@ StringSplit[provText, "\n"], # =!= "" &];
    legacyValues = If[Length[lines] === 2, aimDiracReals[lines[[2]]], $Failed];
    If[Length[lines] =!= 2 || lines[[1]] =!= $ccsdgKind || legacyValues === $Failed || Length[legacyValues] =!= 9 ||
        !TrueQ[legacyValues[[{1, 2, 8, 9}]] == Floor[legacyValues[[{1, 2, 8, 9}]]]],
      AppendTo[clauses, cl["wfx_provenance_block", "fail", "layout", "malformed or method-mismatched CCSDG density provenance"]];
      Return[assembleReceipt["CCSDG", claimed, clauses, numbers, extra, files, t0, script], Module]];
    v = legacyValues;
    prov = <|"kind" -> $ccsdgKind, "n_electrons_reference" -> Round[v[[1]]], "n_open_shells" -> Round[v[[2]]], "density_trace" -> v[[3]],
      "amplitude_rms" -> v[[4]], "amplitude_tolerance" -> v[[5]], "lambda_rms" -> v[[6]], "lambda_tolerance" -> v[[7]],
      "amplitude_iterations" -> Round[v[[8]]], "lambda_iterations" -> Round[v[[9]]]|>;
    If[prov["n_electrons_reference"] =!= electrons || !(prov["amplitude_tolerance"] > 0. && prov["lambda_tolerance"] > 0. &&
        prov["amplitude_iterations"] >= 1 && prov["lambda_iterations"] >= 1),
      AppendTo[clauses, cl["wfx_provenance_block", "fail", "layout", "inconsistent CCSDG density provenance"]];
      Return[assembleReceipt["CCSDG", claimed, clauses, numbers, extra, files, t0, script], Module]]];
  AppendTo[clauses, cl["wfx_provenance_block", "pass", "layout", If[jsonProv, "JSON", "legacy two-line text"]]];
  AppendTo[extra, "wfx" -> <|"ordinal" -> 1, "kind" -> $ccsdgKind, "dimension" -> n, "electrons" -> electrons, "model" -> model,
    "hamiltonian" -> hamiltonian, "provenance_format" -> If[jsonProv, "json", "legacy"], "basis_order_format" -> orderKind|>];

  nat = ccsdgNative[checkpoint, pairCount];
  If[!TrueQ[nat["ok"]], AppendTo[clauses, nat["clause"]];
    Return[assembleReceipt["CCSDG", claimed, clauses, numbers, extra, files, t0, script], Module]];
  clauses = Join[clauses, nat["limits"]];
  info = nat["info"];

  chk = rdmCheck[n, wRe, wIm, 1, nat["re"], nat["im"], None, None, tol, useC];
  (* the discriminating control: the SCF reference matrix of the same trace must not be accepted for the WFX *)
  scfChk = rdmCheck[n, wRe, wIm, 1, nat["re"], nat["im"], Re[nat["scfReference"]], ConstantArray[0., {n, n}], tol, useC];
  rep = chk["report"];
  If[!AssociationQ[rep] || !AssociationQ[scfChk["report"]],
    AppendTo[clauses, cl["state_check_ran", "fail", "layout", "the 1-RDM check did not return a report", "fail", False]];
    Return[assembleReceipt["CCSDG", claimed, clauses, numbers, extra, files, t0, script], Module]];
  AppendTo[clauses, cl["matrix_within_tolerance", If[rep["matches"] == 1, "pass", "fail"], "identity",
    <|"max_abs_difference" -> rep["max_abs_difference"], "tolerance" -> tol|>]];
  AppendTo[clauses, cl["wfx_hermitian", If[atMost[rep["wfx_hermiticity"], tol], "pass", "fail"], "identity", rep["wfx_hermiticity"]]];
  AppendTo[clauses, cl["trace_is_real", If[atMost[Abs[rep["wfx_trace_im"]], tol], "pass", "fail"], "identity", rep["wfx_trace_im"]]];
  AppendTo[clauses, cl["wfx_electrons_equal_native_reference", If[atMost[Abs[electrons - info["reference_electrons"]], $ccsdgTraceTolerance], "pass", "fail"], "identity",
    <|"wfx" -> electrons, "native" -> info["reference_electrons"]|>]];
  AppendTo[clauses, cl["trace_equals_native_reference", If[atMost[Abs[rep["wfx_trace_re"] - info["reference_electrons"]], $ccsdgTraceTolerance], "pass", "fail"], "identity",
    <|"trace" -> rep["wfx_trace_re"], "native" -> info["reference_electrons"]|>]];
  (* the provenance against the native file, field by field *)
  AppendTo[clauses, cl["provenance_reference_electrons", If[isNum[prov["n_electrons_reference"]] && prov["n_electrons_reference"] == info["reference_electrons"], "pass", "fail"], "record", prov["n_electrons_reference"]]];
  AppendTo[clauses, cl["provenance_open_shells", If[Lookup[prov, "n_open_shells", 0] === 0, "pass", "fail"], "record", Lookup[prov, "n_open_shells", 0]]];
  AppendTo[clauses, cl["provenance_iterations", If[prov["amplitude_iterations"] === info["amplitude_iterations"] && prov["lambda_iterations"] === info["lambda_iterations"], "pass", "fail"], "record",
    <|"wfx" -> {prov["amplitude_iterations"], prov["lambda_iterations"]}, "native" -> {info["amplitude_iterations"], info["lambda_iterations"]}|>]];
  pv = If[jsonProv, Lookup[prov, "electron_count", Null], Lookup[prov, "density_trace", Null]];
  AppendTo[clauses, cl["provenance_electron_trace", If[isNum[pv] && atMost[Abs[N[pv] - info["native_electron_sector_trace"]], $ccsdgTraceTolerance], "pass", "fail"], "record",
    <|"wfx" -> pv, "native" -> info["native_electron_sector_trace"]|>]];
  AppendTo[clauses, cl["provenance_rms_and_tolerances",
    If[And @@ (isNum[Lookup[prov, #[[1]], Null]] && isClose[N[prov[#[[1]]]], #[[2]], 1.*^-12, 1.*^-25] & /@ {
        {"amplitude_rms", info["amplitude_rms"]}, {"amplitude_tolerance", info["amplitude_tolerance"]},
        {"lambda_rms", info["lambda_rms"]}, {"lambda_tolerance", info["lambda_tolerance"]}}), "pass", "fail"], "record",
    KeyTake[prov, {"amplitude_rms", "amplitude_tolerance", "lambda_rms", "lambda_tolerance"}]]];
  If[jsonProv,
    With[{m = Lookup[prov, "c1_column_to_native_mo", Missing["Absent"]]},
      AppendTo[clauses, Which[
        MissingQ[m], cl["provenance_c1_map_equals_native", "unrecorded", "record", "the JSON provenance lists no c1_column_to_native_mo", "pass", False],
        ListQ[m] && m === info["native_c1_map"], cl["provenance_c1_map_equals_native", "pass", "record", Length[m], "pass", False],
        True, cl["provenance_c1_map_equals_native", "fail", "record",
          <|"wfx_entries" -> If[ListQ[m], Length[m], Null], "native_entries" -> Length[info["native_c1_map"]]|>, "fail", False]]]]];
  AppendTo[clauses, cl["scf_reference_is_rejected", If[scfChk["report"]["control_rejected"] == 1, "pass", "fail"], "identity",
    <|"scf_reference_same_trace_max_abs_difference" -> scfChk["report"]["control_max_abs_difference"]|>, "fail", False]];
  AppendTo[clauses, cl["native_wolfram_agrees_with_c", If[TrueQ[chk["agreement"]["ok"]] && TrueQ[scfChk["agreement"]["ok"]], "pass", "fail"], "identity",
    chk["agreement"], "fail", False]];
  numbers = Join[<|"dimension" -> n, "absolute_tolerance" -> tol, "wfx_trace" -> rep["wfx_trace_re"],
    "scf_reference_same_trace_max_abs_difference" -> scfChk["report"]["control_max_abs_difference"]|>, rdmNumbers[rep],
    KeyTake[info, {"native_pair_count", "native_spinor_count", "native_positronic_pair_count", "native_electron_pair_count",
      "native_irrep_count", "reference_electrons", "native_full_trace", "native_electron_sector_trace", "reference_occupation_trace",
      "amplitude_rms", "amplitude_tolerance", "amplitude_iterations", "lambda_rms", "lambda_tolerance", "lambda_iterations",
      "native_hermiticity_error", "native_electron_sector_hermiticity_error", "native_reported_hermiticity_error"}]];

  loader = loaderCrossCheck[wfx, 1, $ccsdgKind, wRe, wIm, TrueQ[OptionValue["Loader"]] && useC];
  AppendTo[extra, "loader" -> loader];
  If[loader["status"] === "loaded",
    AppendTo[clauses, cl["loader_matrix_equals_parsed", If[TrueQ[loader["identical"]], "pass", "fail"], "identity",
      loader["max_abs_difference_to_parsed"], "fail", False]]];
  assembleReceipt["CCSDG", claimed, clauses, numbers, extra, files, t0, script]
];

End[];
EndPackage[];
