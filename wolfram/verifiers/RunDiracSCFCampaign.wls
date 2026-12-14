#!/usr/bin/env wolframscript
(* Copyright (C) 2026 Eric Brown *)
(* RunDiracSCFCampaign.wls - run the SCF reference verifier over a manifest of archived cases and compare the receipts
   with those of the Python verifier

   Usage: RunDiracSCFCampaign.wls <libaim> <manifest.json> <outdir> [--force] [--native-only]

   The manifest is the JSON file of RunDiracStateCampaign.wls (schema "aim.state-case-manifest.v1"). The cases of route
   "SCF" and "SCF-CAPTURE" are run; a case has "job", "checkpoint", "wfx", "input", "molecule", optionally
   "capture_result", "expected_checkpoint_sha256" and "expected_wfx_sha256", and "baseline_receipt_rerun" (the path of
   the receipt of tools/verify_dirac_scf_reference.py, which does not exist when that tool refused the case) and
   "baseline": {"rc", "stderr"}. Every path in the manifest is read; none is written.

   For each case the script writes <outdir>/<job>.receipt.json when the reference is verified, and always
   <outdir>/<job>.result.json with the verdict, the first failed clause and the clause list. A result that exists is not
   recomputed unless --force is given. With --native-only the numerical check is made by the native Wolfram code alone
   (libaim is not loaded). At the end it writes <outdir>/compare-scf.tsv, one row per case, and
   <outdir>/differences-scf.tsv, every field in which a Wolfram receipt differs from its Python receipt, classified:

     by design   the verifier record, the basis helper, and the Wolfram extension block: the code differs;
     not comparable   the density-probe record and the two phase-gauge records: the Python tool used random points and
                 phases, this one fixed ones, so only the bounds can be compared;
     roundoff    the largest element of a primitive 1-RDM difference, which is the roundoff of entries of the order of
                 1e5 (both stacks give zero to 1e-9);
     unexpected  anything else that is not equal: identity fields, digests, lists and strings must be equal and
                 numbers must agree within 1e-12 (absolute) ("noise" is a difference below that).

   Bit equality of the numbers is not expected: the Python numbers themselves move at 1e-18 with the BLAS thread count.

   It takes one license seat for the whole run; see wolfram/run_seat_guarded_wolfram.sh. *)

args = If[Length[$ScriptCommandLine] >= 2, Rest[$ScriptCommandLine],
  Replace[$CommandLine, {___, "-script", _, rest___} :> {rest}]];
flags = Select[args, StringStartsQ[#, "--"] &];
args = Select[args, !StringStartsQ[#, "--"] &];
If[Length[args] < 3,
  WriteString["stderr", "usage: RunDiracSCFCampaign.wls <libaim> <manifest.json> <outdir> [--force] [--native-only]\n"];
  Exit[1]];
force = MemberQ[flags, "--force"];
nativeOnly = MemberQ[flags, "--native-only"];
outDir = ExpandFileName[args[[3]]];
srcDir = DirectoryName[ExpandFileName[$InputFileName], 3];
Get[FileNameJoin[{srcDir, "wolfram", "AIM.wl"}]];
Get[FileNameJoin[{srcDir, "wolfram", "AIMC.wl"}]];
Get[FileNameJoin[{srcDir, "wolfram", "AIMDirac.wl"}]];
Get[FileNameJoin[{srcDir, "wolfram", "AIMDiracSCF.wl"}]];
If[!nativeOnly,
  loadInfo = AIMC`aimCLoadLibrary[args[[1]]];
  If[!(AssociationQ[loadInfo] && loadInfo["status"] === "loaded"),
    WriteString["stderr", "cannot load libaim: " <> ToString[loadInfo] <> "\n"]; Exit[1]]];
manifest = Import[args[[2]], "RawJSON"];
If[!AssociationQ[manifest] || Lookup[manifest, "schema", ""] =!= "aim.state-case-manifest.v1",
  WriteString["stderr", "the manifest is not aim.state-case-manifest.v1\n"]; Exit[1]];
If[!DirectoryQ[outDir], CreateDirectory[outDir, CreateIntermediateDirectories -> True]];
(* the receipts name the verifier script, not this runner, which holds none of the verification: with this record a receipt from
   the runner and one from the script differ in no field that depends on how the package was called *)
script = FileNameJoin[{srcDir, "wolfram", "verifiers", "VerifyDiracSCFReference.wls"}];
(* a number as plain text that Python and a spreadsheet read: the exponent with e, a rational as a real *)
fmt[x_] := Which[x === Null || MissingQ[x], "", IntegerQ[x], ToString[x], NumberQ[x], StringReplace[ToString[N[x], InputForm], "*^" -> "e"], True, ToString[x]];
tsv[path_String, header_List, rows_List] := Export[path, Prepend[rows, header], "TSV"];

(* the fields in which two receipts differ: {kind, path, wolfram, baseline[, difference]} *)
diff[a_, b_, path_String] := Which[
  AssociationQ[a] && AssociationQ[b],
    Join @@ (diff[Lookup[a, #, Missing["absent"]], Lookup[b, #, Missing["absent"]], path <> "/" <> #] & /@ Union[Keys[a], Keys[b]]),
  ListQ[a] && ListQ[b],
    If[Length[a] =!= Length[b], {{"length", path, Length[a], Length[b]}},
      Join @@ MapIndexed[diff[#1, b[[First[#2]]], path <> "[" <> ToString[First[#2]] <> "]"] &, a]],
  MissingQ[a] || MissingQ[b], {{If[MissingQ[a], "only-baseline", "only-wolfram"], path, a, b}},
  NumberQ[a] && NumberQ[b],
    If[IntegerQ[a] && IntegerQ[b], If[a =!= b, {{"differs", path, a, b}}, {}],
      With[{d = Abs[N[a] - N[b]]}, If[d == 0., {}, {{"number", path, a, b, d}}]]],
  True, If[a === b, {}, {{"differs", path, a, b}}]];

classify[row_List] := Module[{path = row[[2]]},
  Which[
    StringStartsQ[path, "/verifier"] || StringStartsQ[path, "/sources/basis_helper"] || StringStartsQ[path, "/aim_wolfram"], "by design",
    StringStartsQ[path, "/checks/native_to_wfx_total_density_probes"] || StringStartsQ[path, "/checks/kramers_phase_rdm_invariance"], "not comparable",
    row[[1]] === "number" && row[[5]] <= 1.*^-12, "noise",
    (* the largest element of a primitive 1-RDM is of the order of 1e5, so its roundoff is 1e-11; both values are zero to that precision *)
    row[[1]] === "number" && StringEndsQ[path, "/max_abs_difference"] && StringContainsQ[path, "primitive_1rdm"] && Max[Abs[row[[3]]], Abs[row[[4]]]] <= 1.*^-9, "roundoff",
    True, "unexpected"]];

cases = Select[manifest["cases"], MemberQ[{"SCF", "SCF-CAPTURE"}, #["route"]] &];
compareRows = {}; differenceRows = {};
Do[
  Module[{resultPath = FileNameJoin[{outDir, c["job"] <> ".result.json"}], receiptPath = FileNameJoin[{outDir, c["job"] <> ".receipt.json"}],
      r, summary, baseReceipt, rows, base = Lookup[c, "baseline", <||>], baseMessage, unexpected = 0, maxNoise = 0., notComparable = 0},
    If[FileExistsQ[resultPath] && !force,
      summary = Import[resultPath, "RawJSON"],
      r = Quiet[Check[AIMDiracSCF`aimDiracSCFVerify[c["checkpoint"], c["wfx"], c["input"], c["molecule"],
        "CaptureResult" -> Lookup[c, "capture_result", None], "ExpectedCheckpointSHA256" -> Lookup[c, "expected_checkpoint_sha256", None],
        "ExpectedWFXSHA256" -> Lookup[c, "expected_wfx_sha256", None], "C" -> !nativeOnly, "VerifierScript" -> script], $Failed]];
      If[!AssociationQ[r], r = <|"verdict" -> "ERROR", "message" -> ToString[r, InputForm], "clauses" -> {}, "elapsed_seconds" -> Null|>];
      If[KeyExistsQ[r, "receipt"], AIMDiracSCF`aimDiracSCFWriteReceipt[receiptPath, r["receipt"]]];
      summary = <|"job" -> c["job"], "verdict" -> r["verdict"], "message" -> r["message"], "clauses" -> r["clauses"],
        "elapsed_seconds" -> Lookup[r, "elapsed_seconds", Null]|>;
      AIMDiracSCF`aimDiracSCFWriteReceipt[resultPath, summary]];
    baseReceipt = With[{p = Lookup[c, "baseline_receipt_rerun", Null]}, If[StringQ[p] && FileExistsQ[p], Import[p, "RawJSON"], Null]];
    baseMessage = StringReplace[StringTrim[Lookup[base, "stderr", ""]], "verification failed: " -> ""];
    If[summary["verdict"] === "PASS" && baseReceipt =!= Null && FileExistsQ[receiptPath],
      rows = diff[Import[receiptPath, "RawJSON"], baseReceipt, ""];
      Do[
        With[{k = classify[row]},
          If[k === "unexpected", unexpected++];
          If[k === "noise", maxNoise = Max[maxNoise, row[[5]]]];
          If[k === "not comparable", notComparable++];
          AppendTo[differenceRows, {c["job"], k, row[[1]], row[[2]], fmt[row[[3]]], fmt[row[[4]]], If[Length[row] >= 5, fmt[row[[5]]], ""]}]],
        {row, rows}]];
    AppendTo[compareRows, {c["route"], c["job"], summary["verdict"], If[baseReceipt =!= Null, "receipt", "refused: " <> baseMessage],
      If[summary["verdict"] === "PASS" && baseReceipt =!= Null, ToString[unexpected], ""],
      If[summary["verdict"] === "PASS" && baseReceipt =!= Null, fmt[maxNoise], ""],
      If[summary["verdict"] === "PASS" && baseReceipt =!= Null, ToString[notComparable], ""],
      If[summary["verdict"] =!= "PASS", summary["message"], ""],
      If[summary["verdict"] =!= "PASS" && baseReceipt === Null, If[summary["message"] === baseMessage, "same", "different"], ""],
      fmt[Lookup[summary, "elapsed_seconds", Null]]}]],
  {c, cases}];
tsv[FileNameJoin[{outDir, "compare-scf.tsv"}], {"route", "job", "verdict", "python", "unexpected_differences", "largest_noise_difference",
  "not_comparable_fields", "refusal_message", "same_refusal_as_python", "seconds"}, compareRows];
tsv[FileNameJoin[{outDir, "differences-scf.tsv"}], {"job", "class", "kind", "path", "wolfram", "python", "difference"}, differenceRows];
WriteString["stdout", "SCF cases " <> ToString[Length[cases]] <> "; verdicts " <> ToString[Counts[#[[3]] & /@ compareRows], InputForm] <>
  "; unexpected differences " <> ToString[Total[ToExpression /@ Select[#[[5]] & /@ compareRows, # =!= "" &]]] <> "\n"];
WriteString["stdout", "results in " <> outDir <> "\n"];
