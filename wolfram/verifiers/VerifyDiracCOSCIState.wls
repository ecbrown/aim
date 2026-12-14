#!/usr/bin/env wolframscript
(* Copyright (C) 2026 Eric Brown *)
(* VerifyDiracCOSCIState.wls - compare a selected DIRAC COSCI state with its WFX spinor 1-RDM

   Usage: VerifyDiracCOSCIState.wls <libaim> <checkpoint.h5> <wfx> <symmetry> <root> [<receipt.json>] [--controls]

   The checkpoint is a DIRAC HDF5 file with /result/cosci_trdm; symmetry and root name the state that the WFX is
   claimed to hold. The script rebuilds the native matrix in the WFX spinor order, compares it with the WFX matrix
   through libaim (aim_state_check_rdm) and through the native Wolfram check, and writes a receipt. With
   --controls it also feeds every other state of the checkpoint to the check as a deliberately wrong source; each
   must be rejected.

   Exit status: 0 for PASS, 3 for PASS-LIMITED (the matrices agree; a record is absent or in another readable form, and
   the output names it), 2 for FAIL, UNSUPPORTED or NOT-RUN, 1 for a usage error.

   This script supersedes tools/dirac_cosci_state.py: the verdict under its rule is "verdict_strict" in the receipt.
   The default verdict also tests the provenance block of the WFX, which the Python module does not read: a WFX without
   the block gives PASS-LIMITED, and one whose block names another state gives FAIL.
   It takes one license seat; see wolfram/run_seat_guarded_wolfram.sh. *)

args = If[Length[$ScriptCommandLine] >= 2, Rest[$ScriptCommandLine],
  Replace[$CommandLine, {___, "-script", _, rest___} :> {rest}]];
flags = Select[args, StringStartsQ[#, "--"] &];
args = Select[args, !StringStartsQ[#, "--"] &];
If[Length[args] < 5 || !StringMatchQ[args[[4]], DigitCharacter ..] || !StringMatchQ[args[[5]], DigitCharacter ..],
  WriteString["stderr", "usage: VerifyDiracCOSCIState.wls <libaim> <checkpoint.h5> <wfx> <symmetry> <root> [<receipt.json>] [--controls]\n"];
  Exit[1]];
srcDir = DirectoryName[ExpandFileName[$InputFileName], 3];
Get[FileNameJoin[{srcDir, "wolfram", "AIM.wl"}]];
Get[FileNameJoin[{srcDir, "wolfram", "AIMC.wl"}]];
Get[FileNameJoin[{srcDir, "wolfram", "AIMDirac.wl"}]];

loadInfo = AIMC`aimCLoadLibrary[args[[1]]];
If[!(AssociationQ[loadInfo] && loadInfo["status"] === "loaded"),
  WriteString["stderr", "cannot load libaim: " <> ToString[loadInfo] <> "\n"]; Exit[1]];

receipt = AIMDirac`aimDiracVerifyCOSCI[args[[2]], args[[3]], FromDigits[args[[4]]], FromDigits[args[[5]]],
  "Controls" -> MemberQ[flags, "--controls"], "VerifierScript" -> ExpandFileName[$InputFileName]];
If[Length[args] >= 6, AIMDirac`aimDiracWriteReceipt[args[[6]], receipt]];
Print["COSCI symmetry ", args[[4]], " root ", args[[5]], ": ", receipt["verdict"], " (strict ", receipt["verdict_strict"], ")"];
Print["  max abs difference ", Lookup[receipt["numbers"], "max_abs_difference", "n/a"]];
Scan[If[#["status"] =!= "pass", Print["  clause ", #["name"], ": ", #["status"], " ", #["detail"]]] &, receipt["clauses"]];
If[KeyExistsQ[receipt, "controls"],
  Print["  controls: ", receipt["controls"]["rejected"], " of ", receipt["controls"]["count"], " rejected"]];
Exit[Switch[receipt["verdict"], "PASS", 0, "PASS-LIMITED", 3, _, 2]];
