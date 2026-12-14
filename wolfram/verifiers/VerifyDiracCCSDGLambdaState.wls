#!/usr/bin/env wolframscript
(* Copyright (C) 2026 Eric Brown *)
(* VerifyDiracCCSDGLambdaState.wls - compare a DIRAC unrelaxed CCSDG Lambda density with its WFX spinor 1-RDM

   Usage: VerifyDiracCCSDGLambdaState.wls <libaim> <checkpoint.h5> <wfx> [<receipt.json>] [--tolerance=<x>]

   The checkpoint is a DIRAC HDF5 file with /result/wavefunctions/ccsdg; the WFX holds the density as its
   CCSDG_LAMBDA_UNRELAXED block. The script reduces the native matrix to the electron sector in the WFX spinor order,
   compares the two through libaim (aim_state_check_rdm) and through the native Wolfram check, tests that the
   SCF reference matrix of the same trace is rejected, tests the WFX provenance record against the checkpoint, and
   writes a receipt. The default tolerance is 1e-12 and may be set up to 1e-10.

   Both WFX export forms are read: the older four-component form (Model 4C-DHF, a two-line provenance) and the newer
   form with a JSON provenance (Model CCSDG, also for X2C, spin-free and Levy-Leblond files). Checkpoints that
   predate the lambda_export flags are read too, and the receipt records that the flags are absent. The Python script
   refuses each of these. Here each is a clause of status "limit" or "unrecorded": the verdict is PASS-LIMITED when the
   matrices agree and every other clause holds, and "verdict_strict" is the Python script's verdict (UNSUPPORTED).

   Exit status: 0 for PASS, 3 for PASS-LIMITED (the matrices agree; a record is absent or in another readable form, and
   the output names it), 2 for FAIL, UNSUPPORTED or NOT-RUN, 1 for a usage error.

   This script supersedes tools/dirac_ccsdg_lambda_state.py: the verdict under its rule is "verdict_strict" in the
   receipt. It takes one license seat; see wolfram/run_seat_guarded_wolfram.sh. *)

args = If[Length[$ScriptCommandLine] >= 2, Rest[$ScriptCommandLine],
  Replace[$CommandLine, {___, "-script", _, rest___} :> {rest}]];
flags = Select[args, StringStartsQ[#, "--"] &];
args = Select[args, !StringStartsQ[#, "--"] &];
If[Length[args] < 3,
  WriteString["stderr", "usage: VerifyDiracCCSDGLambdaState.wls <libaim> <checkpoint.h5> <wfx> [<receipt.json>] [--tolerance=<x>]\n"];
  Exit[1]];
srcDir = DirectoryName[ExpandFileName[$InputFileName], 3];
Get[FileNameJoin[{srcDir, "wolfram", "AIM.wl"}]];
Get[FileNameJoin[{srcDir, "wolfram", "AIMC.wl"}]];
Get[FileNameJoin[{srcDir, "wolfram", "AIMDirac.wl"}]];
tolerance = With[{t = Select[flags, StringStartsQ[#, "--tolerance="] &]},
  If[t === {}, 1.*^-12, AIMDirac`aimDiracParseNumber[StringReplace[First[t], "--tolerance=" -> ""]]]];
If[!(NumberQ[tolerance] && tolerance > 0),
  WriteString["stderr", "the tolerance must be a positive decimal number such as 1e-12\n"]; Exit[1]];

loadInfo = AIMC`aimCLoadLibrary[args[[1]]];
If[!(AssociationQ[loadInfo] && loadInfo["status"] === "loaded"),
  WriteString["stderr", "cannot load libaim: " <> ToString[loadInfo] <> "\n"]; Exit[1]];

receipt = AIMDirac`aimDiracVerifyCCSDG[args[[2]], args[[3]], "Tolerance" -> tolerance,
  "VerifierScript" -> ExpandFileName[$InputFileName]];
If[FailureQ[receipt], WriteString["stderr", "invalid arguments: " <> ToString[receipt] <> "\n"]; Exit[1]];
If[Length[args] >= 4, AIMDirac`aimDiracWriteReceipt[args[[4]], receipt]];
Print["CCSDG Lambda: ", receipt["verdict"], " (strict ", receipt["verdict_strict"], ")"];
Print["  max abs difference ", Lookup[receipt["numbers"], "max_abs_difference", "n/a"]];
Scan[If[#["status"] =!= "pass", Print["  clause ", #["name"], ": ", #["status"], " ", #["detail"]]] &, receipt["clauses"]];
Exit[Switch[receipt["verdict"], "PASS", 0, "PASS-LIMITED", 3, _, 2]];
