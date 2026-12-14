#!/usr/bin/env wolframscript
(* Copyright (C) 2026 Eric Brown *)
(* RunDiracStateCampaign.wls - run the DIRAC state verifiers over a manifest of archived cases

   Usage: RunDiracStateCampaign.wls <libaim> <manifest.json> <outdir> [COSCI] [MP2] [CCSDG] [--force]

   The manifest is a JSON file, schema "aim.state-case-manifest.v1": {"cases": [...], "controls": [...]}.
   A case has "case", "route" (COSCI, MP2 or CCSDG), "job" (a unique name), "checkpoint" and "wfx" (paths; the
   checkpoint may be null for a state whose native file was not kept), "symmetry" and "root" for COSCI, and
   optionally "baseline": {"verdict", "max_abs_difference"}, the result of an earlier verifier, to be compared;
   "tier" ("recorded" when a receipt or a manifest names the checkpoint of the WFX, "inferred" when only the directory
   they share does; it goes into the receipt as binding.checkpoint_binding); and, for a COSCI case, "replay": {"density",
   "evidence"} (paths of the AIM replay's density.json record) so that the optional spectral check runs.
   A control is either {"kind": "cosci-crossed", "job", "controls": [{"symmetry", "root", "status", "delta"}]},
   the other states of the case's checkpoint, or {"kind": "mp2-wrong-checkpoint" or "ccsdg-wrong-checkpoint",
   "job", "checkpoint", "wfx", "baseline": {"status", "delta"}}, a WFX paired with the checkpoint of another state.
   Every file path in the manifest is read; none is written.

   The script writes <outdir>/<route>/<job>.json, one receipt per case, and <outdir>/progress.tsv as it goes; a
   receipt that exists is not recomputed unless --force is given, so an interrupted run resumes. At the end it
   writes <outdir>/compare-<route>.tsv (one row per case: the verdicts, the matrix difference and its baseline),
   <outdir>/controls-cosci.tsv and <outdir>/controls-wrong-checkpoint.tsv, and prints the counts.

   It takes one license seat for the whole run; see wolfram/run_seat_guarded_wolfram.sh. *)

args = If[Length[$ScriptCommandLine] >= 2, Rest[$ScriptCommandLine],
  Replace[$CommandLine, {___, "-script", _, rest___} :> {rest}]];
flags = Select[args, StringStartsQ[#, "--"] &];
args = Select[args, !StringStartsQ[#, "--"] &];
If[Length[args] < 3,
  WriteString["stderr", "usage: RunDiracStateCampaign.wls <libaim> <manifest.json> <outdir> [COSCI] [MP2] [CCSDG] [--force]\n"];
  Exit[1]];
force = MemberQ[flags, "--force"];
routes = With[{r = Intersection[args[[4 ;;]], {"COSCI", "MP2", "CCSDG"}]}, If[r === {}, {"COSCI", "MP2", "CCSDG"}, r]];
outDir = ExpandFileName[args[[3]]];
srcDir = DirectoryName[ExpandFileName[$InputFileName], 3];
Get[FileNameJoin[{srcDir, "wolfram", "AIM.wl"}]];
Get[FileNameJoin[{srcDir, "wolfram", "AIMC.wl"}]];
Get[FileNameJoin[{srcDir, "wolfram", "AIMDirac.wl"}]];
loadInfo = AIMC`aimCLoadLibrary[args[[1]]];
If[!(AssociationQ[loadInfo] && loadInfo["status"] === "loaded"),
  WriteString["stderr", "cannot load libaim: " <> ToString[loadInfo] <> "\n"]; Exit[1]];
manifest = Import[args[[2]], "RawJSON"];
If[!AssociationQ[manifest] || Lookup[manifest, "schema", ""] =!= "aim.state-case-manifest.v1",
  WriteString["stderr", "the manifest is not aim.state-case-manifest.v1\n"]; Exit[1]];
If[!DirectoryQ[outDir], CreateDirectory[outDir, CreateIntermediateDirectories -> True]];
script = ExpandFileName[$InputFileName];
progressFile = FileNameJoin[{outDir, "progress.tsv"}];
log[line_String] := Module[{s = OpenAppend[progressFile]}, WriteString[s, line <> "\n"]; Close[s]];
tsv[path_String, header_List, rows_List] := Export[path, Prepend[rows, header], "TSV"];
fmt[x_] := Which[x === Null || MissingQ[x], "", NumberQ[x], StringReplace[ToString[x, InputForm], "*^" -> "e"], True, ToString[x]];

(* the receipt of one case: read when it exists, otherwise computed and written *)
receiptFor[c_Association] := Module[{path, r},
  path = FileNameJoin[{outDir, c["route"], c["job"] <> ".json"}];
  If[FileExistsQ[path] && !force, Return[Import[path, "RawJSON"], Module]];
  AIMDirac`aimDiracClearCache[];
  r = Quiet[Check[
    Switch[c["route"],
      "COSCI", AIMDirac`aimDiracVerifyCOSCI[c["checkpoint"], c["wfx"], c["symmetry"], c["root"],
        "Controls" -> True, "Replay" -> Lookup[c, "replay", None], "VerifierScript" -> script],
      "MP2", AIMDirac`aimDiracVerifyMP2[c["checkpoint"], c["wfx"], "VerifierScript" -> script],
      "CCSDG", AIMDirac`aimDiracVerifyCCSDG[c["checkpoint"], c["wfx"], "VerifierScript" -> script]],
    $Failed]];
  If[!AssociationQ[r],
    r = <|"schema" -> "aim.state-receipt.v1", "route" -> c["route"], "verdict" -> "ERROR", "verdict_strict" -> "ERROR",
      "numbers" -> <||>, "clauses" -> {}, "error" -> ToString[r, InputForm]|>];
  (* how the manifest tied the checkpoint to the WFX: "recorded" when a receipt or a manifest names the pair, "inferred"
     when only the directory they share does *)
  r = Append[r, "binding" -> <|"case" -> c["case"], "job" -> c["job"], "checkpoint_binding" -> Lookup[c, "tier", Null]|>];
  AIMDirac`aimDiracWriteReceipt[path, r];
  log[StringRiffle[{DateString["ISODateTime"], c["route"], c["job"], r["verdict"], r["verdict_strict"],
    fmt[Lookup[r["numbers"], "max_abs_difference", Null]], fmt[Lookup[r, "elapsed_seconds", Null]]}, "\t"]];
  Import[path, "RawJSON"]
];

cases = Select[manifest["cases"], MemberQ[routes, #["route"]] &];
receipts = <||>;
Do[receipts[c["job"]] = receiptFor[c], {c, cases}];

(* one row per case: the verdicts of this verifier under both rules, and the earlier verifier's verdict *)
caseRow[c_Association] := Module[{r = receipts[c["job"]], b = Lookup[c, "baseline", <||>], mine, theirs, failing},
  mine = Lookup[r["numbers"], "max_abs_difference", Null];
  theirs = Lookup[b, "max_abs_difference", Null];
  failing = Cases[r["clauses"], k_ /; !MemberQ[{"pass"}, k["status"]] :> k["name"] <> ":" <> k["status"]];
  {c["route"], c["case"], c["job"], Lookup[b, "verdict", ""], r["verdict_strict"], r["verdict"],
    fmt[theirs], fmt[mine],
    fmt[If[NumberQ[mine] && NumberQ[theirs], Abs[mine - theirs], Null]],
    StringRiffle[failing, "; "], fmt[Lookup[Lookup[r, "spectral", <||>], "verdict", ""]], fmt[Lookup[c, "tier", Null]]}];
Do[
  With[{cs = Select[cases, #["route"] === route &]},
    If[cs =!= {}, tsv[FileNameJoin[{outDir, "compare-" <> route <> ".tsv"}],
      {"route", "case", "job", "baseline_verdict", "strict_verdict", "verdict", "baseline_max_abs_difference",
        "max_abs_difference", "abs_difference", "clauses_not_pass", "spectral_verdict", "checkpoint_binding"}, caseRow /@ cs]]],
  {route, routes}];

(* COSCI crossed-state controls, against the earlier list of states and statuses *)
If[MemberQ[routes, "COSCI"],
  Module[{rows = {}, nBase = 0, nMine = 0, nRejectedMine = 0, nRejectedBase = 0, setMismatch = 0, statusMismatch = 0, maxDelta = 0.},
    Do[With[{c = ctl, r = Lookup[receipts, ctl["job"], Missing[]]},
      If[AssociationQ[r] && KeyExistsQ[r, "controls"],
        Module[{mine = Association[(({#["symmetry"], #["root"]}) -> #) & /@ r["controls"]["all"]],
                base = Association[(({#["symmetry"], #["root"]}) -> #) & /@ c["controls"]]},
          nBase += Length[base]; nMine += Length[mine];
          If[Sort[Keys[mine]] =!= Sort[Keys[base]], setMismatch++];
          Do[
            With[{m = Lookup[mine, Key[k], <||>], b = Lookup[base, Key[k], <||>]},
              If[m["status"] === "rejected", nRejectedMine++];
              If[b["status"] === "rejected", nRejectedBase++];
              If[(m["status"] === "rejected") =!= (b["status"] === "rejected"), statusMismatch++];
              If[NumberQ[m["max_abs_difference"]] && NumberQ[b["delta"]], maxDelta = Max[maxDelta, Abs[m["max_abs_difference"] - b["delta"]]]];
              AppendTo[rows, {c["job"], k[[1]], k[[2]], b["status"], m["status"], fmt[b["delta"]], fmt[m["max_abs_difference"]]}]],
            {k, Keys[base]}]]]],
      {ctl, Select[Lookup[manifest, "controls", {}], #["kind"] === "cosci-crossed" &]}];
    tsv[FileNameJoin[{outDir, "controls-cosci.tsv"}], {"job", "symmetry", "root", "baseline_status", "status", "baseline_delta", "max_abs_difference"}, rows];
    Print["COSCI crossed controls: baseline ", nBase, " (rejected ", nRejectedBase, "), here ", nMine, " (rejected ", nRejectedMine,
      "); case lists that differ ", setMismatch, "; rejection statuses that differ ", statusMismatch,
      "; largest difference of a delta ", maxDelta]]];

(* MP2 and CCSDG: a WFX against the checkpoint of another state. A control is rejected numerically when the
   comparison of the matrices ran and an acceptance clause failed (verdict FAIL under the strict rule), and rejected
   on other grounds when it was refused earlier. *)
controlClass[r_Association, strict_] := Module[{v = If[strict, r["verdict_strict"], r["verdict"]],
    compared = AnyTrue[Lookup[r, "clauses", {}], #["name"] === "matrix_within_tolerance" &]},
  Which[MemberQ[{"PASS", "PASS-LIMITED"}, v], "accepted", v === "FAIL" && compared, "rejected-numerical", True, "rejected-unrelated-grounds"]];
Module[{rows = {}, counts = <||>},
  Do[
    If[MemberQ[routes, If[c["kind"] === "mp2-wrong-checkpoint", "MP2", "CCSDG"]],
      With[{r = Module[{route = If[c["kind"] === "mp2-wrong-checkpoint", "MP2", "CCSDG"], rr},
        AIMDirac`aimDiracClearCache[];
        rr = Quiet[Check[If[route === "MP2", AIMDirac`aimDiracVerifyMP2[c["checkpoint"], c["wfx"]],
          AIMDirac`aimDiracVerifyCCSDG[c["checkpoint"], c["wfx"]]], $Failed]];
        If[AssociationQ[rr], rr, <|"verdict" -> "ERROR", "verdict_strict" -> "ERROR", "numbers" -> <||>|>]]},
        With[{route = If[c["kind"] === "mp2-wrong-checkpoint", "MP2", "CCSDG"], strictClass = controlClass[r, True], defaultClass = controlClass[r, False]},
          counts[{route, "baseline " <> c["baseline"]["status"], "strict " <> strictClass, "default " <> defaultClass}] =
            Lookup[counts, Key[{route, "baseline " <> c["baseline"]["status"], "strict " <> strictClass, "default " <> defaultClass}], 0] + 1;
          AppendTo[rows, {route, c["job"], c["baseline"]["status"], strictClass, defaultClass, r["verdict_strict"], r["verdict"],
            fmt[Lookup[c["baseline"], "delta", Null]], fmt[Lookup[r["numbers"], "max_abs_difference", Null]]}]]]],
    {c, Select[Lookup[manifest, "controls", {}], MemberQ[{"mp2-wrong-checkpoint", "ccsdg-wrong-checkpoint"}, #["kind"]] &]}];
  tsv[FileNameJoin[{outDir, "controls-wrong-checkpoint.tsv"}], {"route", "job", "baseline_status", "strict_class", "class",
    "strict_verdict", "verdict", "baseline_delta", "max_abs_difference"}, rows];
  Print["wrong-checkpoint controls (route, baseline, strict class, class): ", counts]];

(* counts per route and verdict *)
Do[
  With[{cs = Select[cases, #["route"] === route &]},
    Print[route, " cases ", Length[cs], "; strict verdicts ", Counts[receipts[#["job"]]["verdict_strict"] & /@ cs],
      "; verdicts ", Counts[receipts[#["job"]]["verdict"] & /@ cs],
      "; baseline ", Counts[Lookup[Lookup[#, "baseline", <||>], "verdict", ""] & /@ cs]]],
  {route, routes}];
Print["receipts in ", outDir];
