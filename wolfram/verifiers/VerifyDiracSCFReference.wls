#!/usr/bin/env wolframscript
(* Copyright (C) 2026 Eric Brown *)
(* VerifyDiracSCFReference.wls - verify a native DIRAC SCF reference against its WFX file

   Usage: VerifyDiracSCFReference.wls <libaim> --checkpoint <h5> --wfx <wfx> --input <inp> --molecule <mol>
            --output <receipt.json> [--capture-result <result.json>] [--expected-checkpoint-sha256 <hex>]
            [--expected-wfx-sha256 <hex>] [--ks-pbe-native-output <dirac.out>]

   Each option may also be written --name=value. The arguments are those of tools/verify_dirac_scf_reference.py,
   except that the library comes first and that no basis helper is named: the unfolding of DIRAC's contracted C1 basis
   onto primitives is in wolfram/AIMDiracSCF.wl.

   The script reconstructs the native C1 orbitals of the checkpoint on the WFX primitives and compares the pair
   occupations and energies, the large and small primitive 1-RDMs and the total density at fixed probe points,
   through libaim (aim_state_check_scf) and through the native Wolfram check. It supports 4C-DC, Kramers-restricted
   SCF references. An input with an explicit .DFT directive is accepted only for the PBE functional and only with the
   captured native DIRAC output, and its receipt is typed Kohn-Sham PBE (schema dirac.scf-native-wfx-verification.v3).

   On success it writes the receipt (schema dirac.scf-native-wfx-verification.v2 or v3, in the form of Python's
   json.dumps(indent=2, sort_keys=True)) and prints "verified <reference kind>: <receipt path>". Otherwise it writes
   nothing and prints "verification failed: <the first failed clause>" to the error stream.

   Exit status: 0 for a verified reference, 2 for a refusal (FAIL, UNSUPPORTED or NOT-RUN), 1 for a usage error.

   The Kohn-Sham PBE typing and its receipt (schema v3) have run on synthetic fixtures only: no archived case is a PBE
   reference and no real DIRAC output has met the parser of the native output.

   This script supersedes tools/verify_dirac_scf_reference.py. It takes one license seat; see
   wolfram/run_seat_guarded_wolfram.sh. *)

args = If[Length[$ScriptCommandLine] >= 2, Rest[$ScriptCommandLine],
  Replace[$CommandLine, {___, "-script", _, rest___} :> {rest}]];
usage[] := (WriteString["stderr", "usage: VerifyDiracSCFReference.wls <libaim> --checkpoint <h5> --wfx <wfx> --input <inp> --molecule <mol> --output <receipt.json> [--capture-result <json>] [--expected-checkpoint-sha256 <hex>] [--expected-wfx-sha256 <hex>] [--ks-pbe-native-output <out>]\n"]; Exit[1]);
If[args === {}, usage[]];
libPath = First[args];
rest = Rest[args];
options = <||>;
i = 1;
While[i <= Length[rest],
  With[{token = rest[[i]]},
    If[!StringStartsQ[token, "--"], usage[]];
    If[StringContainsQ[token, "="],
      options[StringTake[token, {3, First[First[StringPosition[token, "="]]] - 1}]] = StringDrop[token, First[First[StringPosition[token, "="]]]]; i++,
      If[i == Length[rest], usage[]];
      options[StringDrop[token, 2]] = rest[[i + 1]]; i += 2]]];
If[!SubsetQ[{"checkpoint", "wfx", "input", "molecule", "output", "capture-result", "expected-checkpoint-sha256",
    "expected-wfx-sha256", "ks-pbe-native-output"}, Keys[options]] ||
    !SubsetQ[Keys[options], {"checkpoint", "wfx", "input", "molecule", "output"}], usage[]];

srcDir = DirectoryName[ExpandFileName[$InputFileName], 3];
Get[FileNameJoin[{srcDir, "wolfram", "AIM.wl"}]];
Get[FileNameJoin[{srcDir, "wolfram", "AIMC.wl"}]];
Get[FileNameJoin[{srcDir, "wolfram", "AIMDirac.wl"}]];
Get[FileNameJoin[{srcDir, "wolfram", "AIMDiracSCF.wl"}]];

loadInfo = AIMC`aimCLoadLibrary[libPath];
If[!(AssociationQ[loadInfo] && loadInfo["status"] === "loaded"),
  WriteString["stderr", "cannot load libaim: " <> ToString[loadInfo] <> "\n"]; Exit[1]];

result = AIMDiracSCF`aimDiracSCFVerify[options["checkpoint"], options["wfx"], options["input"], options["molecule"],
  "CaptureResult" -> Lookup[options, "capture-result", None],
  "ExpectedCheckpointSHA256" -> Lookup[options, "expected-checkpoint-sha256", None],
  "ExpectedWFXSHA256" -> Lookup[options, "expected-wfx-sha256", None],
  "NativeOutput" -> Lookup[options, "ks-pbe-native-output", None],
  "VerifierScript" -> ExpandFileName[$InputFileName]];
If[result["verdict"] =!= "PASS",
  WriteString["stderr", "verification failed: " <> result["message"] <> " [" <> result["verdict"] <> "]\n"];
  Exit[2]];
AIMDiracSCF`aimDiracSCFWriteReceipt[options["output"], result["receipt"]];
WriteString["stdout", "verified " <> result["receipt"]["identity"]["reference_kind"] <> ": " <> options["output"] <> "\n"];
Exit[0];
