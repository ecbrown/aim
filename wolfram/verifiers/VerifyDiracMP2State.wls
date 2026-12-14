#!/usr/bin/env wolframscript
(* Copyright (C) 2026 Eric Brown *)
(* VerifyDiracMP2State.wls - compare a DIRAC unrelaxed MP2 density with its WFX spinor 1-RDM

   Usage: VerifyDiracMP2State.wls <libaim> <checkpoint.h5> <wfx> [<receipt.json>] [--tolerance=<x>]

   The checkpoint is a DIRAC HDF5 file with /result/wavefunctions/mbpt/mp2_density; the WFX holds the density as its
   MP2_UNRELAXED block. The script rebuilds the native Kramers-pair matrix, expands it to the WFX spinor order,
   compares the two through libaim (aim_state_check_rdm) and through the native Wolfram check, tests the WFX
   provenance record against the checkpoint, and writes a receipt. The default tolerance is 1e-15 and may be set up
   to 1e-12.

   Exit status: 0 for PASS, 3 for PASS-LIMITED (the matrices agree; a record is absent or in another readable form, and
   the output names it), 2 for FAIL, UNSUPPORTED or NOT-RUN, 1 for a usage error.

   This script supersedes tools/dirac_mp2_state.py: the verdict under its rule is "verdict_strict" in the receipt. The
   default verdict differs in one input class. A WFX whose provenance lists no c1_column_to_native_mo (an older export)
   is refused by the Python script; here the comparison uses the native map, the clause is "unrecorded", and the verdict
   is PASS-LIMITED when the matrices agree. The agreement of the full matrix under the native map is supporting
   evidence that the export used that map, not a proof: a density that is invariant under the permutation of its columns
   would agree under another map as well.
   It takes one license seat; see wolfram/run_seat_guarded_wolfram.sh. *)

args = If[Length[$ScriptCommandLine] >= 2, Rest[$ScriptCommandLine],
  Replace[$CommandLine, {___, "-script", _, rest___} :> {rest}]];
flags = Select[args, StringStartsQ[#, "--"] &];
args = Select[args, !StringStartsQ[#, "--"] &];
If[Length[args] < 3,
  WriteString["stderr", "usage: VerifyDiracMP2State.wls <libaim> <checkpoint.h5> <wfx> [<receipt.json>] [--tolerance=<x>]\n"];
  Exit[1]];
srcDir = DirectoryName[ExpandFileName[$InputFileName], 3];
Get[FileNameJoin[{srcDir, "wolfram", "AIM.wl"}]];
Get[FileNameJoin[{srcDir, "wolfram", "AIMC.wl"}]];
Get[FileNameJoin[{srcDir, "wolfram", "AIMDirac.wl"}]];
tolerance = With[{t = Select[flags, StringStartsQ[#, "--tolerance="] &]},
  If[t === {}, 1.*^-15, AIMDirac`aimDiracParseNumber[StringReplace[First[t], "--tolerance=" -> ""]]]];
If[!(NumberQ[tolerance] && tolerance > 0),
  WriteString["stderr", "the tolerance must be a positive decimal number such as 1e-12\n"]; Exit[1]];

loadInfo = AIMC`aimCLoadLibrary[args[[1]]];
If[!(AssociationQ[loadInfo] && loadInfo["status"] === "loaded"),
  WriteString["stderr", "cannot load libaim: " <> ToString[loadInfo] <> "\n"]; Exit[1]];

receipt = AIMDirac`aimDiracVerifyMP2[args[[2]], args[[3]], "Tolerance" -> tolerance,
  "VerifierScript" -> ExpandFileName[$InputFileName]];
If[FailureQ[receipt], WriteString["stderr", "invalid arguments: " <> ToString[receipt] <> "\n"]; Exit[1]];
If[Length[args] >= 4, AIMDirac`aimDiracWriteReceipt[args[[4]], receipt]];
Print["MP2: ", receipt["verdict"], " (strict ", receipt["verdict_strict"], ")"];
Print["  max abs difference ", Lookup[receipt["numbers"], "max_abs_difference", "n/a"]];
Scan[If[#["status"] =!= "pass", Print["  clause ", #["name"], ": ", #["status"], " ", #["detail"]]] &, receipt["clauses"]];
Exit[Switch[receipt["verdict"], "PASS", 0, "PASS-LIMITED", 3, _, 2]];
