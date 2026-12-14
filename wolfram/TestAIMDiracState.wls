#!/usr/bin/env wolframscript
(* Copyright (C) 2026 Eric Brown *)
(* TestAIMDiracState.wls - the DIRAC state verifiers of AIMDirac.wl on fixtures that the test writes

   Usage: TestAIMDiracState.wls <srcDir> <libaim> <case>      <case> is cosci, mp2 or ccsdg

   Each case writes a small DIRAC-like HDF5 checkpoint and WFX files in a temporary directory, runs one verifier on
   them, and checks the receipt against values that the test computes from the fixture by plain Wolfram: the
   verdicts under both rules, every clause, the matrix difference, the verdict of the native Wolfram check against
   libaim's, the loader's copy of the matrix, and the rejections of the controls. The fixtures hold numbers that a
   double represents exactly (halves, quarters and eighths), written in Fortran E format, so that a difference in
   how a number is read would show as a difference in the matrix.

   The cases that must fail are real failures of the clause that the case is named for; the test checks the name. *)

args = If[Length[$ScriptCommandLine] >= 2, Rest[$ScriptCommandLine],
  Replace[$CommandLine, {___, "-script", _, rest___} :> {rest}]];
srcDir = args[[1]];
libPath = args[[2]];
testCase = args[[3]];

Get[FileNameJoin[{srcDir, "wolfram", "AIM.wl"}]];
Get[FileNameJoin[{srcDir, "wolfram", "AIMC.wl"}]];
Get[FileNameJoin[{srcDir, "wolfram", "AIMDirac.wl"}]];

fixtureDir = FileNameJoin[{$TemporaryDirectory, "aim-dirac-state-test-" <> ToString[$ProcessID] <> "-" <> testCase}];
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

loadInfo = AIMC`aimCLoadLibrary[libPath];
assertTrue[AssociationQ[loadInfo] && loadInfo["status"] === "loaded", "ForeignFunctionLoad libaim"];

(* ------------------------------------------------------------------------------------------------------------ *)
(* Fixture writers                                                                                              *)
(* ------------------------------------------------------------------------------------------------------------ *)

(* a real as Fortran E format with 17 significant digits, so that the reader meets what DIRAC writes *)
sci[x_] := Module[{v = N[x], q, k, m, s},
  If[v == 0., Return[" 0.0000000000000000E+00", Module]];
  q = Rationalize[Abs[v], 0];  (* the exact value of the double *)
  k = Floor[Log[10, N[q, 30]]];
  m = Round[q 10^(16 - k)];
  If[m >= 10^17, k++; m = Round[q 10^(16 - k)]];
  If[m < 10^16, k--; m = Round[q 10^(16 - k)]];
  s = IntegerString[m];  (* seventeen digits, rounded: enough to restore any double *)
  StringJoin[If[v < 0., "-", " "], StringTake[s, 1], ".", StringTake[s, {2, 17}], "E", If[k < 0, "-", "+"],
    IntegerString[Abs[k], 10, 2]]
];
numbers[m_] := StringRiffle[sci /@ Flatten[m], " "];

(* a HDF5 file from an association of dataset paths and values; Export reads a list of rules, not an association *)
writeH5[name_String, data_Association] := Module[{path = FileNameJoin[{fixtureDir, name}]},
  If[FileExistsQ[path], DeleteFile[path]];
  Export[path, Normal[data], "HDF5"];
  assertTrue[FileExistsQ[path], "write the HDF5 fixture " <> name];
  path
];

writeText[name_String, text_String] := Module[{path = FileNameJoin[{fixtureDir, name}]},
  Export[path, text, "Text"];
  path
];

(* a WFX text that the libaim four-component loader accepts (two primitives, one small-component primitive and n
   spinors, each a unit large-component function), with one selected spinor 1-RDM block and extra sections *)
wfx4C[n_Integer, electrons_Integer, kind_String, re_, im_, extra_String : "", model_String : ""] := StringJoin[
  "<Number of Nuclei>\n1\n</Number of Nuclei>\n",
  "<Number of Primitives>\n2\n</Number of Primitives>\n",
  "<Number of Electrons>\n", ToString[electrons], "\n</Number of Electrons>\n",
  If[model === "", "", "<Model>\n" <> model <> "\n</Model>\n"],
  "<Nuclear Charges>\n1.0\n</Nuclear Charges>\n",
  "<Nuclear Cartesian Coordinates>\n0 0 0\n</Nuclear Cartesian Coordinates>\n",
  "<Primitive Centers>\n1 1\n</Primitive Centers>\n",
  "<Primitive Types>\n1 2\n</Primitive Types>\n",
  "<Primitive Exponents>\n1.0 1.0\n</Primitive Exponents>\n",
  "<Relativistic 4c and X2C Spinor Blocks>\n",
  "<Relativistic Hamiltonian>\n4C-DC 137.0\n</Relativistic Hamiltonian>\n",
  "<Small Component Primitive Count>\n1\n</Small Component Primitive Count>\n",
  "</Relativistic 4c and X2C Spinor Blocks>\n",
  "<Small Component Primitive Centers>\n1\n</Small Component Primitive Centers>\n",
  "<Small Component Primitive Types>\n1\n</Small Component Primitive Types>\n",
  "<Small Component Primitive Exponents>\n1.0\n</Small Component Primitive Exponents>\n",
  "<Kramers Spinor Count>\n", ToString[n], "\n</Kramers Spinor Count>\n",
  "<Kramers Pair Spinor Count>\n", ToString[n/2], "\n</Kramers Pair Spinor Count>\n",
  "<Quaternion Kramers Spinor Basis>\n",
  Table["<Spinor Number>\n" <> ToString[k] <> "\n</Spinor Number>\n" <>
    "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n1 0 0 0 0 0 0 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n" <>
    "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 0 0\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n", {k, n}],
  "</Quaternion Kramers Spinor Basis>\n",
  extra,
  "<Kramers State Specific Spinor 1-RDMs>\n<KRDM Block>\n1 ", kind, " ", ToString[n], "\n",
  "<Real Part>\n", numbers[re], "\n</Real Part>\n<Imag Part>\n", numbers[im], "\n</Imag Part>\n",
  "</KRDM Block>\n</Kramers State Specific Spinor 1-RDMs>\n"];

(* the same file for a two-component (X2C) export: no small-component primitives, which libaim's loader refuses *)
wfx2C[n_Integer, electrons_Integer, kind_String, re_, im_, extra_String : "", model_String : ""] := StringJoin[
  "<Number of Electrons>\n", ToString[electrons], "\n</Number of Electrons>\n",
  If[model === "", "", "<Model>\n" <> model <> "\n</Model>\n"],
  "<Relativistic Hamiltonian>\n2C-X2C 137.0\n</Relativistic Hamiltonian>\n",
  "<Kramers Spinor Count>\n", ToString[n], "\n</Kramers Spinor Count>\n",
  "<Kramers Pair Spinor Count>\n", ToString[n/2], "\n</Kramers Pair Spinor Count>\n",
  extra,
  "<Kramers State Specific Spinor 1-RDMs>\n<KRDM Block>\n1 ", kind, " ", ToString[n], "\n",
  "<Real Part>\n", numbers[re], "\n</Real Part>\n<Imag Part>\n", numbers[im], "\n</Imag Part>\n",
  "</KRDM Block>\n</Kramers State Specific Spinor 1-RDMs>\n"];

(* the largest modulus of a complex matrix, the way the check measures a difference *)
maxMod[a_] := Max[Abs[a]];

(* ------------------------------------------------------------------------------------------------------------ *)
(* Assertions on receipts                                                                                       *)
(* ------------------------------------------------------------------------------------------------------------ *)

clauseOf[r_, name_] := SelectFirst[r["clauses"], #["name"] === name &, <|"name" -> name, "status" -> "absent"|>];
statusOf[r_, name_] := clauseOf[r, name]["status"];
allPass[r_, names_List] := AllTrue[names, statusOf[r, #] === "pass" &];

expectVerdict[label_String, r_, verdict_String, strict_String] := (
  assertTrue[AssociationQ[r], label <> ": the verifier must return a receipt, not " <> ToString[r, InputForm]];
  assertTrue[r["verdict"] === verdict && r["verdict_strict"] === strict,
    label <> ": verdict " <> ToString[r["verdict"]] <> ", strict " <> ToString[r["verdict_strict"]] <> "; expected " <> verdict <> ", " <>
      strict <> "; clauses not passing: " <> ToString[Select[r["clauses"], #["status"] =!= "pass" &][[All, {"name", "status", "detail"}]], InputForm]]);

(* two values agree to a relative 1e-14 or to an absolute floor *)
closeTo[a_, b_, floor_ : 1.*^-300] := TrueQ[Abs[a - b] <= floor + 1.*^-14 Abs[b]];

(* a receipt survives writing and reading as JSON, and carries the identity of its inputs and of the library *)
expectReceiptIdentity[label_String, r_, checkpoint_String, wfx_String] := Module[{path, back},
  path = FileNameJoin[{fixtureDir, StringReplace[label, Except[WordCharacter] -> "_"] <> ".json"}];
  AIMDirac`aimDiracWriteReceipt[path, r];
  back = Import[path, "RawJSON"];
  assertTrue[AssociationQ[back] && back["schema"] === "aim.state-receipt.v1" && back["verdict"] === r["verdict"] &&
      back["verdict_strict"] === r["verdict_strict"], label <> ": the written receipt reads back with its schema and verdicts"];
  assertTrue[back["sources"]["wfx"]["sha256"] === IntegerString[FileHash[wfx, "SHA256"], 16, 64] &&
      back["sources"]["checkpoint"]["sha256"] === IntegerString[FileHash[checkpoint, "SHA256"], 16, 64],
    label <> ": the receipt gives the SHA-256 of the checkpoint and the WFX"];
  assertTrue[back["library"]["loaded"] === True && back["library"]["sha256"] === IntegerString[FileHash[libPath, "SHA256"], 16, 64] &&
      StringMatchQ[back["library"]["version"], RegularExpression["[0-9]+\\.[0-9]+\\.[0-9]+"]],
    label <> ": the receipt gives the libaim version and SHA-256"];
];

(* ------------------------------------------------------------------------------------------------------------ *)
(* The readers                                                                                                  *)
(* ------------------------------------------------------------------------------------------------------------ *)

testReaders[] := Module[{v, block},
  v = AIMDirac`aimDiracReals["1.0D+00 -2.5E-01 7.5d-1\n 3 4.0000000000000000E+02 -0.0"];
  assertTrue[v === {1., -0.25, 0.75, 3., 400., -0.}, "D and E exponents, integers and negative zero read as machine reals: " <> ToString[v, InputForm]];
  assertTrue[AIMDirac`aimDiracReals["1.0 NaN"] === $Failed && AIMDirac`aimDiracReals["1.0 x"] === $Failed,
    "a token that is not a number is refused"];
  assertTrue[AllTrue[{"1/2", "Pi", "2*3", "1.0 Infinity", "0x10", "1.0 (2.0)", "1.0E", "1.0 + 2", "1,0"},
      AIMDirac`aimDiracReals[#] === $Failed &],
    "text with a character that a decimal number does not have, or a token that is not a number, is refused"];
  assertTrue[AllTrue[{"1e-12", "1E-12", "+5", ".5", "5.", "2.5E-3", "0.001", " 7 ", "1e4"},
      NumberQ[AIMDirac`aimDiracParseNumber[#]] &] &&
      Abs[AIMDirac`aimDiracParseNumber["1e-12"] - 1.*^-12] <= 1.*^-27 && AIMDirac`aimDiracParseNumber["2.5E-3"] === 0.0025 &&
      AIMDirac`aimDiracParseNumber["1e4"] === 10000. && AIMDirac`aimDiracParseNumber["-3"] === -3.,
    "a decimal number on a command line is read as a machine real"];
  assertTrue[AllTrue[{"", "abc", "1e", "e5", "1;Quit[]", "Quit[]", "1/2", "1 2", "--1", "1e-0.5", "1e99999", "0x10", "1.0.0", "Pi", "1*^5"},
      AIMDirac`aimDiracParseNumber[#] === $Failed &],
    "a string that is not a decimal number, or that would be evaluated, is refused without evaluation"];
  assertTrue[AIMDirac`aimDiracSection["<A> x </A>", "A"] === " x " && MissingQ[AIMDirac`aimDiracSection["<A> x </A><A> y </A>", "A"]] &&
      MissingQ[AIMDirac`aimDiracSection["</A> x <A>", "A"]] && AIMDirac`aimDiracSection["<A></A>", "A"] === "",
    "a section must occur exactly once, opened before it is closed"];
  block = AIMDirac`aimDiracKRDMBlock[wfx4C[2, 1, "STATE_TEST", {{0.5, 0.3}, {0.3, 0.5}}, {{0., 0.2}, {-0.2, 0.}}]];
  assertTrue[block["ok"] && block["ordinal"] === 1 && block["kind"] === "STATE_TEST" && block["dimension"] === 2 &&
      block["re"] === {{0.5, 0.3}, {0.3, 0.5}} && block["im"] === {{0., 0.2}, {-0.2, 0.}},
    "the selected block is read row by row: " <> ToString[block, InputForm]];
  assertTrue[!AIMDirac`aimDiracKRDMBlock["<Kramers State Specific Spinor 1-RDMs>\n</Kramers State Specific Spinor 1-RDMs>"]["ok"] &&
      !AIMDirac`aimDiracKRDMBlock[StringReplace[wfx4C[2, 1, "K", {{1, 0}, {0, 0}}, {{0, 0}, {0, 0}}], "2\n<Real Part>" -> "3\n<Real Part>"]]["ok"],
    "a block that is missing, or whose size is not its dimension squared, is refused"];
  assertTrue[AIMDirac`aimDiracVerdict[{<|"name" -> "a", "status" -> "pass", "in_strict" -> True, "strict_as" -> "fail"|>}, False] === "PASS" &&
      AIMDirac`aimDiracVerdict[{<|"name" -> "native_export_flags", "status" -> "unrecorded", "in_strict" -> True, "strict_as" -> "fail"|>}, False] === "PASS-LIMITED" &&
      AIMDirac`aimDiracVerdict[{<|"name" -> "native_export_flags", "status" -> "unrecorded", "in_strict" -> True, "strict_as" -> "fail"|>}, True] === "FAIL" &&
      AIMDirac`aimDiracVerdict[{<|"name" -> "wfx_basis_order", "status" -> "limit", "in_strict" -> True, "strict_as" -> "unsupported"|>}, True] === "UNSUPPORTED" &&
      AIMDirac`aimDiracVerdict[{<|"name" -> "a", "status" -> "fail", "in_strict" -> False, "strict_as" -> "fail"|>}, True] === "PASS" &&
      AIMDirac`aimDiracVerdict[{<|"name" -> "a", "status" -> "unsupported", "in_strict" -> True, "strict_as" -> "fail"|>,
        <|"name" -> "b", "status" -> "fail", "in_strict" -> True, "strict_as" -> "fail"|>}, False] === "UNSUPPORTED" &&
      AIMDirac`aimDiracVerdict[{<|"name" -> "a", "status" -> "not-run", "in_strict" -> True, "strict_as" -> "fail"|>,
        <|"name" -> "b", "status" -> "unsupported", "in_strict" -> True, "strict_as" -> "fail"|>}, False] === "NOT-RUN",
    "the verdict rule: not-run, unsupported, fail, pass-limited, pass; strict maps limit and unrecorded, and ignores clauses the Python verifier did not test"];
  (* a clause that compares the matrices cannot be limited: with that status it fails, in both rules *)
  assertTrue[AllTrue[{"matrix_within_tolerance", "wfx_hermitian", "native_hermitian", "trace_equals_native_reference", "scf_reference_is_rejected",
      "native_wolfram_agrees_with_c", "provenance_density_trace"},
      Function[name, AllTrue[{"limit", "unrecorded"}, Function[st, AllTrue[{True, False},
        AIMDirac`aimDiracVerdict[{<|"name" -> name, "status" -> st, "in_strict" -> True, "strict_as" -> "unsupported"|>}, #] === "FAIL" &]]]]],
    "a clause outside the six provenance clauses with the status limit or unrecorded gives FAIL, not PASS-LIMITED"];
];

(* ------------------------------------------------------------------------------------------------------------ *)
(* COSCI                                                                                                        *)
(* ------------------------------------------------------------------------------------------------------------ *)

(* six spinors: pair 1 inactive, pair 2 active, pair 3 virtual; two symmetries with two roots each *)
cosciDm[sym_, root_] := Switch[{sym, root},
  {1, 1}, {{{0.75, 0.125}, {0.125, 0.25}}, {{0., 0.25}, {-0.25, 0.}}},
  {1, 2}, {{{0.5, 0.}, {0., 0.5}}, {{0., 0.}, {0., 0.}}},
  {2, 1}, {{{0.25, 0.0625}, {0.0625, 0.75}}, {{0., -0.125}, {0.125, 0.}}},
  {2, 2}, {{{0.875, 0.}, {0., 0.125}}, {{0., 0.}, {0., 0.}}}];

cosciNative[sym_, root_] := Module[{re = ConstantArray[0., {6, 6}], im = ConstantArray[0., {6, 6}], dm = cosciDm[sym, root]},
  re[[1, 1]] = 1.; re[[2, 2]] = 1.;
  re[[{3, 4}, {3, 4}]] = dm[[1]];
  im[[{3, 4}, {3, 4}]] = dm[[2]];
  {re, im}];

(* the largest modulus of the difference between the native matrices of state (1, 1) and of the state s *)
stateDifference[s_List] := Module[{a = cosciNative[1, 1], b = cosciNative[s[[1]], s[[2]]]},
  maxMod[(a[[1]] + I a[[2]]) - (b[[1]] + I b[[2]])]];

cosciCheckpoint[name_String, drop_List : {}] := Module[{data},
  data = <|
    "/result/cosci_trdm/active_to_spinor" -> {3, 4},
    "/result/cosci_trdm/kp_class" -> {-1, 1, 0},
    "/result/cosci_trdm/n_states" -> {4},
    "/result/cosci_trdm/state_symmetry" -> {1, 1, 2, 2},
    "/result/cosci_trdm/state_root" -> {1, 2, 1, 2},
    "/result/cosci_trdm/symmetry_results/1/state_root" -> {1, 2},
    "/result/cosci_trdm/symmetry_results/1/dm1_re" -> Flatten[{cosciDm[1, 1][[1]], cosciDm[1, 2][[1]]}],
    "/result/cosci_trdm/symmetry_results/1/dm1_im" -> Flatten[{cosciDm[1, 1][[2]], cosciDm[1, 2][[2]]}],
    "/result/cosci_trdm/symmetry_results/2/state_root" -> {1, 2},
    "/result/cosci_trdm/symmetry_results/2/dm1_re" -> Flatten[{cosciDm[2, 1][[1]], cosciDm[2, 2][[1]]}],
    "/result/cosci_trdm/symmetry_results/2/dm1_im" -> Flatten[{cosciDm[2, 1][[2]], cosciDm[2, 2][[2]]}]|>;
  writeH5[name, KeyDrop[data, drop]]
];

cosciWFX[name_String, sym_, root_, opts_List : {}] := Module[{nat = cosciNative[sym, root], prov, re, im, mode, shift},
  mode = Lookup[Association[opts], "Mode", "4C"];
  shift = Lookup[Association[opts], "Shift", 0.];
  re = nat[[1]]; im = nat[[2]];
  re[[3, 3]] += shift;
  prov = "<COSCI TRDM Density Provenance>\nsource_program PAMGOS\ndensity_kind COSCI_GOSCIP_UNRELAXED\nwfx_state 1\nstate_root " <>
    ToString[root] <> "\nstate_symmetry " <> ToString[sym] <> "\nsymmetry_label test\n</COSCI TRDM Density Provenance>\n";
  If[mode === "NoProvenance", prov = ""];
  writeText[name, If[mode === "2C", wfx2C, wfx4C][6, 3, "COSCI_GOSCIP_UNRELAXED", re, im, prov]]
];

(* An AIM replay's density.json for state (1, 1): the natural occupations and spinors of the source matrix and some
   signed channel weights, as the replay archives them. The natural spinors are the eigenvectors of the 2 x 2 active
   block and unit vectors elsewhere. The options spoil one thing each. *)
replayFixture[name_String, opts_List : {}] := Module[
  {o = Association[opts], nat, d, a, vals, vecs, v, occ, dRe, dIm, negOcc, path},
  nat = cosciNative[1, 1];
  d = nat[[1]] + I nat[[2]];
  a = d[[{3, 4}, {3, 4}]];
  {vals, vecs} = Eigensystem[a];
  vecs = Normalize /@ vecs;
  v = ConstantArray[0. + 0. I, {6, 6}];
  v[[1, 1]] = 1.; v[[2, 2]] = 1.; v[[5, 5]] = 1.; v[[6, 6]] = 1.;
  v[[{3, 4}, 3]] = vecs[[1]]; v[[{3, 4}, 4]] = vecs[[2]];
  occ = {1., 1., vals[[1]], vals[[2]], 0., 0.} + Lookup[o, "occupationShift", ConstantArray[0., 6]];
  dRe = Re[d]; dIm = Im[d];
  dRe[[1, 1]] += Lookup[o, "sourceShift", 0.];
  v[[1, 2]] += Lookup[o, "vectorShift", 0.];
  negOcc = Select[occ, # < 0. &];
  path = FileNameJoin[{fixtureDir, name}];
  Export[path, <|
    "cosci_trdm_density" -> <|"occupation_bound_tolerance" -> 1.*^-13, "negative_occupation_count" -> Length[negOcc],
      "natural_occupation_min" -> Min[occ], "natural_occupation_max" -> Max[occ], "negative_occupation_l1" -> -Total[negOcc]|>,
    "cosci_signed_channel_evidence" -> <|"full_source_rdm_real" -> dRe, "full_source_rdm_imag" -> dIm,
      "natural_vectors_real" -> Re[v], "natural_vectors_imag" -> Im[v], "natural_occupations_e" -> occ,
      "effective_signed_channel_weights_e" -> {0.5, -0.125, 0.25}, "negative_channel_count" -> 1,
      "negative_channel_weight_sum_e" -> -0.125|>|>, "RawJSON"];
  path
];

testReplay[ck_, wfx_] := Module[{r, s},
  r = AIMDirac`aimDiracVerifyCOSCI[ck, wfx, 1, 1, "Replay" -> replayFixture["density.json"]];
  s = r["spectral"];
  assertTrue[AssociationQ[s] && s["verdict"] === "PASS", "cosci replay: the spectral check passes: " <> ToString[s, InputForm]];
  assertTrue[s["replay_source_to_wfx_max_abs_difference"] == 0. && s["counts_equal"]["negative_channel_weights"] === True &&
      s["report"]["n_negative_weights"] === 1 && closeTo[s["report"]["negative_weight_sum"], -0.125],
    "cosci replay: the replay's source matrix is the WFX matrix and one channel weight is negative: " <> ToString[s, InputForm]];
  assertTrue[s["report"]["residual_max"] <= s["report"]["residual_bound"] && s["report"]["residual_bound"] > 0.,
    "cosci replay: the natural spinors rebuild the matrix within the roundoff bound"];
  (* a replay of another source matrix, a corrupted spinor, an occupation outside the bound, and no evidence *)
  s = AIMDirac`aimDiracVerifyCOSCI[ck, wfx, 1, 1, "Replay" -> replayFixture["density-source.json", {"sourceShift" -> 1.*^-6}]]["spectral"];
  assertTrue[s["verdict"] === "FAIL" && s["parts"]["replay_source_equals_wfx"] === False,
    "cosci replay of another source matrix: " <> ToString[s["parts"], InputForm]];
  s = AIMDirac`aimDiracVerifyCOSCI[ck, wfx, 1, 1, "Replay" -> replayFixture["density-vectors.json", {"vectorShift" -> 1.*^-3}]]["spectral"];
  assertTrue[s["verdict"] === "FAIL" && s["parts"]["rebuilds_source_rdm"] === False,
    "cosci replay with a corrupted spinor: " <> ToString[s["parts"], InputForm]];
  s = AIMDirac`aimDiracVerifyCOSCI[ck, wfx, 1, 1,
    "Replay" -> replayFixture["density-negative.json", {"occupationShift" -> {0., 0., 0., 0., 0., -1.*^-9}}]]["spectral"];
  assertTrue[s["verdict"] === "FAIL" && s["parts"]["occupations_admissible"] === False,
    "cosci replay with a negative occupation beyond the bound: " <> ToString[s["parts"], InputForm]];
  s = AIMDirac`aimDiracVerifyCOSCI[ck, wfx, 1, 1, "Replay" -> writeText["density-none.json", "{}"]]["spectral"];
  assertTrue[s["verdict"] === "NOT-RUN", "cosci replay without the evidence is not run"];
];

testCOSCI[] := Module[{ck, wfx, r, rn, others, expectedOthers, bad, tol},
  ck = cosciCheckpoint["cosci.h5"];
  wfx = cosciWFX["cosci-s1r1.wfx", 1, 1];

  r = AIMDirac`aimDiracVerifyCOSCI[ck, wfx, 1, 1, "Controls" -> True];
  expectVerdict["cosci match", r, "PASS", "PASS"];
  assertTrue[allPass[r, {"wfx_krdm_block", "wfx_provenance_names_requested_state", "matrix_within_tolerance",
      "native_wolfram_agrees_with_c", "loader_matrix_equals_parsed"}], "cosci match: every clause passes, loader included"];
  assertTrue[r["numbers"]["max_abs_difference"] === 0. && r["numbers"]["dimension"] === 6, "cosci match: the matrices are identical: " <>
    ToString[r["numbers"], InputForm]];
  assertTrue[r["loader"]["status"] === "loaded" && r["loader"]["identical"] === True, "cosci match: libaim's loader gives the matrix that was read"];
  assertTrue[closeTo[r["numbers"]["wfx_trace_re"], 3., 1.*^-14] && r["numbers"]["wfx_trace_im"] == 0.,
    "cosci match: the trace is the electron count"];
  expectReceiptIdentity["cosci match", r, ck, wfx];

  (* the other three states are rejected, by the amounts that plain Wolfram gives *)
  others = {{1, 2}, {2, 1}, {2, 2}};
  assertTrue[r["controls"]["count"] === 3 && r["controls"]["rejected"] === 3 && r["controls"]["accepted"] === {},
    "cosci controls: all three other states are rejected: " <> ToString[r["controls"], InputForm]];
  expectedOthers = Association[Table[s -> stateDifference[s], {s, others}]];
  Do[
    With[{c = SelectFirst[r["controls"]["all"], #["symmetry"] === s[[1]] && #["root"] === s[[2]] &]},
      assertTrue[c["status"] === "rejected" && closeTo[c["max_abs_difference"], expectedOthers[s]],
        "cosci controls: state " <> ToString[s] <> " differs by " <> ToString[c["max_abs_difference"], InputForm] <> ", expected " <>
          ToString[expectedOthers[s], InputForm]]],
    {s, others}];

  (* the native Wolfram check alone gives the same verdict and number *)
  rn = AIMDirac`aimDiracVerifyCOSCI[ck, wfx, 1, 1, "C" -> False];
  expectVerdict["cosci without libaim", rn, "PASS", "PASS"];
  assertTrue[rn["numbers"]["max_abs_difference"] === r["numbers"]["max_abs_difference"], "cosci without libaim: the same difference"];

  (* a claim that names another state is a failure of the matrix clause and of the provenance record *)
  r = AIMDirac`aimDiracVerifyCOSCI[ck, wfx, 1, 2];
  expectVerdict["cosci wrong root", r, "FAIL", "FAIL"];
  assertTrue[statusOf[r, "matrix_within_tolerance"] === "fail" && statusOf[r, "wfx_provenance_names_requested_state"] === "fail",
    "cosci wrong root: the matrix clause and the provenance clause fail"];
  assertTrue[closeTo[r["numbers"]["max_abs_difference"], expectedOthers[{1, 2}]], "cosci wrong root: the difference is that of the other state"];
  r = AIMDirac`aimDiracVerifyCOSCI[ck, wfx, 2, 1];
  expectVerdict["cosci wrong symmetry", r, "FAIL", "FAIL"];
  r = AIMDirac`aimDiracVerifyCOSCI[ck, wfx, 1, 7];
  expectVerdict["cosci absent root", r, "FAIL", "FAIL"];
  assertTrue[statusOf[r, "native_root_unique"] === "fail", "cosci absent root: the root is not in the checkpoint"];

  (* a matrix element off by 2e-12 fails the tolerance 1e-12; one off by 5e-13 passes *)
  bad = cosciWFX["cosci-high.wfx", 1, 1, {"Shift" -> 2.*^-12}];
  r = AIMDirac`aimDiracVerifyCOSCI[ck, bad, 1, 1];
  expectVerdict["cosci element 2e-12 off", r, "FAIL", "FAIL"];
  assertTrue[closeTo[r["numbers"]["max_abs_difference"], 2.*^-12, 1.*^-15], "cosci element 2e-12 off: the difference is " <>
    ToString[r["numbers"]["max_abs_difference"], InputForm]];
  bad = cosciWFX["cosci-low.wfx", 1, 1, {"Shift" -> 5.*^-13}];
  expectVerdict["cosci element 5e-13 off", AIMDirac`aimDiracVerifyCOSCI[ck, bad, 1, 1], "PASS", "PASS"];
  tol = AIMDirac`aimDiracVerifyCOSCI[ck, bad, 1, 1, "Tolerance" -> 1.*^-13];
  expectVerdict["cosci element 5e-13 off, tolerance 1e-13", tol, "FAIL", "FAIL"];

  (* a file that is not there is NOT-RUN; a checkpoint without the maps is UNSUPPORTED; an old WFX has no provenance *)
  r = AIMDirac`aimDiracVerifyCOSCI[FileNameJoin[{fixtureDir, "absent.h5"}], wfx, 1, 1];
  expectVerdict["cosci missing checkpoint", r, "NOT-RUN", "NOT-RUN"];
  r = AIMDirac`aimDiracVerifyCOSCI[cosciCheckpoint["cosci-nomap.h5", {"/result/cosci_trdm/kp_class"}], wfx, 1, 1];
  expectVerdict["cosci checkpoint without kp_class", r, "UNSUPPORTED", "UNSUPPORTED"];
  r = AIMDirac`aimDiracVerifyCOSCI[ck, cosciWFX["cosci-noprov.wfx", 1, 1, {"Mode" -> "NoProvenance"}], 1, 1];
  expectVerdict["cosci WFX without provenance", r, "PASS-LIMITED", "PASS"];
  assertTrue[statusOf[r, "wfx_provenance_names_requested_state"] === "unrecorded", "cosci WFX without provenance: the record is unrecorded"];

  (* a two-component file: libaim's loader refuses it, and the verdict is unchanged *)
  r = AIMDirac`aimDiracVerifyCOSCI[ck, cosciWFX["cosci-x2c.wfx", 1, 1, {"Mode" -> "2C"}], 1, 1];
  expectVerdict["cosci X2C file", r, "PASS", "PASS"];
  assertTrue[r["loader"]["status"] === "refused", "cosci X2C file: the loader refuses a file without small-component primitives: " <>
    ToString[r["loader"], InputForm]];

  testReplay[ck, wfx];
];

(* ------------------------------------------------------------------------------------------------------------ *)
(* MP2                                                                                                          *)
(* ------------------------------------------------------------------------------------------------------------ *)

mp2Pair = {{1.75, 0.25, 0.125}, {0.25, 1.5, 0.0625}, {0.125, 0.0625, 0.75}};

(* the WFX matrix for a pair matrix under the C1 map c1: N(2p, 2q) = N(2p+1, 2q+1) = P(c1 p, c1 q)/2 *)
mp2Expected[c1_List] := KroneckerProduct[mp2Pair[[c1, c1]]/2, IdentityMatrix[2]];

mp2Checkpoint[name_String, opts_List : {}] := Module[{nz, nFsym, c1, data, drop},
  nz = Lookup[Association[opts], "nz", 1];
  nFsym = Lookup[Association[opts], "nFsym", 1];
  c1 = Lookup[Association[opts], "c1", {1, 2, 3}];
  drop = Lookup[Association[opts], "drop", {}];
  data = <|
    "/result/wavefunctions/mbpt/method" -> "MP2",
    "/result/wavefunctions/mbpt/mp2_density/n_mo" -> {3},
    "/result/wavefunctions/mbpt/mp2_density/n_fsym" -> {nFsym},
    "/result/wavefunctions/mbpt/mp2_density/nz" -> {nz},
    "/result/wavefunctions/mbpt/mp2_density/reference_density_added" -> {1},
    "/result/wavefunctions/mbpt/mp2_density/density_kind" -> "MP2 unrelaxed total spinor 1-RDM",
    "/result/wavefunctions/mbpt/mp2_density/matrix_layout" -> "Fortran DMO(i,j,k); scalar k=IPQTOQ(1,0); full size",
    "/result/wavefunctions/mbpt/mp2_density/basis_group" -> "/result/wavefunctions/scf/mobasis",
    "/result/wavefunctions/mbpt/mp2_density/basis_mobasis_id" -> {1},
    "/result/wavefunctions/mbpt/mp2_density/reference_electrons" -> {4.},
    "/result/wavefunctions/mbpt/mp2_density/density_trace" -> {4.},
    "/result/wavefunctions/mbpt/mp2_density/density_mo" -> Join[Flatten[Transpose[mp2Pair]], ConstantArray[0., 9 (nz - 1)]],
    "/result/wavefunctions/scf/mobasis/mobasis_id" -> {1},
    "/result/wavefunctions/scf/mobasis/mo_index_C1" -> c1,
    "/result/wavefunctions/scf/mobasis/occupations_C1" -> {1., 1., 0.}|>;
  writeH5[name, KeyDrop[data, drop]]
];

mp2Provenance[opts_List : {}] := Module[{o = Association[opts], p},
  p = <|"wfx_state" -> 1, "kind" -> "MP2_UNRELAXED", "electron_count" -> 4, "reference_electrons" -> 4, "density_trace" -> 4.,
    "basis_mobasis_id" -> 1, "c1_column_to_native_mo" -> {1, 2, 3}|>;
  p = KeyDrop[Join[p, Lookup[o, "set", <||>]], Lookup[o, "drop", {}]];
  "<MP2 Unrelaxed Density Provenance>\n" <> ExportString[p, "RawJSON"] <> "\n</MP2 Unrelaxed Density Provenance>\n"
];

mp2WFX[name_String, opts_List : {}] := Module[{o = Association[opts], c1, m, re, im, n},
  c1 = Lookup[o, "c1", {1, 2, 3}];
  m = If[TrueQ[Lookup[o, "blocked", False]],
    KroneckerProduct[IdentityMatrix[2], mp2Pair[[c1, c1]]/2],  (* the two spinors of every pair in two blocks, not next to each other *)
    mp2Expected[c1]];
  m = Lookup[o, "scale", 1.] m;
  m[[1, 1]] += Lookup[o, "shift", 0.];
  n = Length[m];
  writeText[name, If[Lookup[o, "mode", "4C"] === "2C", wfx2C, wfx4C][n, 4, "MP2_UNRELAXED", m, ConstantArray[0., {n, n}],
    mp2Provenance[{"set" -> Lookup[o, "provSet", <||>], "drop" -> Lookup[o, "provDrop", {}]}], "MP2"]]
];

testMP2[] := Module[{ck, wfx, r, rn, perm, bad},
  ck = mp2Checkpoint["mp2.h5"];
  wfx = mp2WFX["mp2.wfx"];
  r = AIMDirac`aimDiracVerifyMP2[ck, wfx];
  expectVerdict["mp2 match", r, "PASS", "PASS"];
  assertTrue[allPass[r, {"wfx_krdm_block", "matrix_within_tolerance", "wfx_hermitian", "native_hermitian", "trace_is_real",
      "wfx_electrons_equal_native_reference", "trace_equals_native_reference", "provenance_wfx_state", "provenance_electron_count",
      "provenance_basis_mobasis_id", "provenance_reference_electrons", "provenance_c1_map_equals_native", "provenance_density_trace",
      "native_wolfram_agrees_with_c", "loader_matrix_equals_parsed"}], "mp2 match: every clause passes: " <>
    ToString[Select[r["clauses"], #["status"] =!= "pass" &], InputForm]];
  assertTrue[r["numbers"]["max_abs_difference"] === 0. && r["numbers"]["native_c1_map_source"] === "native mo_index_C1" &&
      r["numbers"]["dimension"] === 6, "mp2 match: the matrices are identical: " <> ToString[r["numbers"], InputForm]];
  assertTrue[r["loader"]["status"] === "loaded" && r["loader"]["identical"] === True, "mp2 match: the loader gives the matrix that was read"];
  expectReceiptIdentity["mp2 match", r, ck, wfx];
  rn = AIMDirac`aimDiracVerifyMP2[ck, wfx, "C" -> False];
  expectVerdict["mp2 without libaim", rn, "PASS", "PASS"];

  (* a permuted C1 map: the native matrix is reordered into the WFX order *)
  perm = AIMDirac`aimDiracVerifyMP2[mp2Checkpoint["mp2-perm.h5", {"c1" -> {2, 3, 1}}],
    mp2WFX["mp2-perm.wfx", {"c1" -> {2, 3, 1}, "provSet" -> <|"c1_column_to_native_mo" -> {2, 3, 1}|>}]];
  expectVerdict["mp2 permuted map", perm, "PASS", "PASS"];
  r = AIMDirac`aimDiracVerifyMP2[mp2Checkpoint["mp2-perm2.h5", {"c1" -> {2, 3, 1}}], wfx];
  expectVerdict["mp2 the identity WFX against a permuted native map", r, "FAIL", "FAIL"];
  assertTrue[statusOf[r, "matrix_within_tolerance"] === "fail" && statusOf[r, "provenance_c1_map_equals_native"] === "fail",
    "mp2 the identity WFX against a permuted native map: the matrix and the map disagree"];

  (* an older export lists no map: the comparison used the native map; the Python verifier refused the file *)
  r = AIMDirac`aimDiracVerifyMP2[ck, mp2WFX["mp2-oldexport.wfx", {"provDrop" -> {"c1_column_to_native_mo"}}]];
  expectVerdict["mp2 older export without the map", r, "PASS-LIMITED", "FAIL"];
  assertTrue[statusOf[r, "provenance_c1_map_equals_native"] === "unrecorded" && statusOf[r, "matrix_within_tolerance"] === "pass",
    "mp2 older export without the map: the matrix passes and the map is unrecorded"];

  (* the expansion of the Kramers-pair matrix: N(2p-1, 2q-1) = N(2p, 2q) = P(p, q)/2, the two spinors of a pair next to each other.
     P itself on both spinors has twice the trace and differs from the native matrix by its largest element, P(1, 1)/2 = 0.875; the
     two spinors in two blocks keep the trace and differ in the matrix alone *)
  r = AIMDirac`aimDiracVerifyMP2[ck, mp2WFX["mp2-twice.wfx", {"scale" -> 2.}]];
  expectVerdict["mp2 the pair matrix without the factor one half", r, "FAIL", "FAIL"];
  assertTrue[statusOf[r, "matrix_within_tolerance"] === "fail" && statusOf[r, "trace_equals_native_reference"] === "fail" &&
      closeTo[r["numbers"]["max_abs_difference"], 0.875],
    "mp2 without the factor one half: the matrix and the trace fail, by " <> ToString[r["numbers"]["max_abs_difference"], InputForm]];
  r = AIMDirac`aimDiracVerifyMP2[ck, mp2WFX["mp2-blocked.wfx", {"blocked" -> True}]];
  expectVerdict["mp2 the two spinors of a pair in two blocks", r, "FAIL", "FAIL"];
  assertTrue[statusOf[r, "matrix_within_tolerance"] === "fail" && statusOf[r, "trace_equals_native_reference"] === "pass",
    "mp2 the two spinors in two blocks: the matrix fails and the trace holds"];

  (* one element off by 1e-12 exceeds the default tolerance 1e-15; the tolerance may be raised to 1e-12 and no further *)
  bad = mp2WFX["mp2-shift.wfx", {"shift" -> 1.*^-12}];
  r = AIMDirac`aimDiracVerifyMP2[ck, bad];
  expectVerdict["mp2 element 1e-12 off", r, "FAIL", "FAIL"];
  assertTrue[closeTo[r["numbers"]["max_abs_difference"], 1.*^-12, 1.*^-15], "mp2 element 1e-12 off: " <> ToString[r["numbers"]["max_abs_difference"], InputForm]];
  assertTrue[FailureQ[AIMDirac`aimDiracVerifyMP2[ck, bad, "Tolerance" -> 1.*^-11]], "mp2: a tolerance above 1e-12 is refused"];
  expectVerdict["mp2 element 5e-13 off at tolerance 1e-12",
    AIMDirac`aimDiracVerifyMP2[ck, mp2WFX["mp2-shift-small.wfx", {"shift" -> 5.*^-13}], "Tolerance" -> 1.*^-12], "PASS", "PASS"];

  (* provenance that names another basis fails the record *)
  r = AIMDirac`aimDiracVerifyMP2[ck, mp2WFX["mp2-id.wfx", {"provSet" -> <|"basis_mobasis_id" -> 2|>}]];
  expectVerdict["mp2 provenance basis id", r, "FAIL", "FAIL"];
  assertTrue[statusOf[r, "provenance_basis_mobasis_id"] === "fail", "mp2 provenance basis id: the clause fails"];

  (* native layouts that the verifier does not read are UNSUPPORTED, and no number is compared *)
  r = AIMDirac`aimDiracVerifyMP2[mp2Checkpoint["mp2-nz2.h5", {"nz" -> 2}], wfx];
  expectVerdict["mp2 complex density (nz = 2)", r, "UNSUPPORTED", "UNSUPPORTED"];
  assertTrue[statusOf[r, "native_density_is_scalar"] === "unsupported" && !KeyExistsQ[r["numbers"], "max_abs_difference"],
    "mp2 complex density: refused before the comparison"];
  r = AIMDirac`aimDiracVerifyMP2[mp2Checkpoint["mp2-nomap.h5", {"nFsym" -> 2, "drop" -> {"/result/wavefunctions/scf/mobasis/mo_index_C1"}}], wfx];
  expectVerdict["mp2 two irreps without a map", r, "UNSUPPORTED", "UNSUPPORTED"];
  r = AIMDirac`aimDiracVerifyMP2[mp2Checkpoint["mp2-single.h5", {"drop" -> {"/result/wavefunctions/scf/mobasis/mo_index_C1"}}], wfx];
  expectVerdict["mp2 one irrep without a map", r, "PASS", "PASS"];
  assertTrue[r["numbers"]["native_c1_map_source"] === "single-irrep identity", "mp2 one irrep without a map: the identity map"];

  (* a checkpoint that does not exist: NOT-RUN, as for an MP2 export whose native file was not kept *)
  r = AIMDirac`aimDiracVerifyMP2[Null, wfx];
  expectVerdict["mp2 no checkpoint", r, "NOT-RUN", "NOT-RUN"];

  (* a two-component file is read by the verifier alone *)
  r = AIMDirac`aimDiracVerifyMP2[ck, mp2WFX["mp2-x2c.wfx", {"mode" -> "2C"}]];
  expectVerdict["mp2 X2C file", r, "PASS", "PASS"];
  assertTrue[r["loader"]["status"] === "refused", "mp2 X2C file: the loader refuses it"];
];

(* ------------------------------------------------------------------------------------------------------------ *)
(* CCSDG Lambda                                                                                                 *)
(* ------------------------------------------------------------------------------------------------------------ *)

(* the native matrix: six spinors (three Kramers pairs, the third positronic); the electron sector is the first two *)
ccsdgFull = Module[{re, im},
  re = {{0.875, 0.0625, 0.125, 0., 0.03125, 0.}, {0.0625, 0.875, 0., 0.125, 0., 0.03125}, {0.125, 0., 0.125, 0.0625, 0., 0.},
    {0., 0.125, 0.0625, 0.125, 0., 0.}, {0.03125, 0., 0., 0., 0., 0.}, {0., 0.03125, 0., 0., 0., 0.}};
  im = {{0., 0.03125, 0., -0.0625, 0., 0.}, {-0.03125, 0., 0.0625, 0., 0., 0.}, {0., -0.0625, 0., 0.25, 0., 0.}, {0.0625, 0., -0.25, 0., 0., 0.},
    {0., 0., 0., 0., 0., 0.}, {0., 0., 0., 0., 0., 0.}};
  re + I im];

(* the electron sector in the WFX order for a native C1 map c1 (positronic pair last in the C1 order) *)
ccsdgElectron[c1_List] := Module[{src = c1[[{1, 2}]], sp},
  sp = Flatten[Transpose[{2 src - 1, 2 src}]];
  ccsdgFull[[sp, sp]]];

ccsdgDensityBasis = "DIRAC Kramers-spinor MO basis (quaternion-expanded)";
ccsdgOrbitalOrder = "DIRAC MO order: irrep-major Kramers pairs; unbarred then barred spinors per pair";

ccsdgCheckpoint[name_String, opts_List : {}] := Module[{o = Association[opts], c1, full, flags, data, drop, set},
  c1 = Lookup[o, "c1", {1, 2, 3}];
  full = ccsdgFull;
  flags = If[Lookup[o, "flags", True],
    <|"lambda_export_requested" -> {1}, "lambda_export_attempted" -> {1}, "lambda_export_refined" -> {1}|>, <||>];
  data = Join[<|
    "/result/wavefunctions/ccsdg/n_mo" -> {3}, "/result/wavefunctions/ccsdg/n_spinors" -> {6},
    "/result/wavefunctions/ccsdg/n_positronic" -> {1}, "/result/wavefunctions/ccsdg/n_fsym" -> {1},
    "/result/wavefunctions/ccsdg/n_open_shells" -> {0}, "/result/wavefunctions/ccsdg/n_electrons_reference" -> {2},
    "/result/wavefunctions/ccsdg/active" -> {1},
    "/result/wavefunctions/ccsdg/density_kind" -> "CCSDG_LAMBDA_UNRELAXED",
    "/result/wavefunctions/ccsdg/density_basis" -> Lookup[o, "densityBasis", ccsdgDensityBasis],
    "/result/wavefunctions/ccsdg/orbital_order" -> ccsdgOrbitalOrder,
    "/result/wavefunctions/ccsdg/n_mo_per_irrep" -> {3},
    "/result/wavefunctions/ccsdg/amplitude_converged" -> {1}, "/result/wavefunctions/ccsdg/lambda_converged" -> {1},
    "/result/wavefunctions/ccsdg/amplitude_rms" -> {5.*^-13}, "/result/wavefunctions/ccsdg/amplitude_tolerance" -> {1.*^-12},
    "/result/wavefunctions/ccsdg/lambda_rms" -> {6.*^-13}, "/result/wavefunctions/ccsdg/lambda_tolerance" -> {1.*^-12},
    "/result/wavefunctions/ccsdg/amplitude_iterations" -> {5}, "/result/wavefunctions/ccsdg/lambda_iterations" -> {6},
    "/result/wavefunctions/ccsdg/electron_count" -> {2.}, "/result/wavefunctions/ccsdg/electron_count_error" -> {0.},
    "/result/wavefunctions/ccsdg/hermiticity_residual" -> {0.},
    "/result/wavefunctions/ccsdg/rdm_re" -> Flatten[Re[full]], "/result/wavefunctions/ccsdg/rdm_im" -> Flatten[Im[full]],
    "/result/wavefunctions/scf/mobasis/mo_index_C1" -> c1, "/result/wavefunctions/scf/mobasis/shell_id_C1" -> Lookup[o, "shell", {1, 1, -2}],
    "/result/wavefunctions/scf/mobasis/occupations_C1" -> {1., 0., 0.}|>,
    KeyMap["/result/wavefunctions/ccsdg/" <> # &, flags]];
  writeH5[name, data]
];

(* legacy provenance: the kind and nine numbers; the newer export: a JSON object *)
ccsdgLegacyProvenance = "<CCSDG Density Provenance>\nCCSDG_LAMBDA_UNRELAXED\n 2 0 2.0 5.0E-13 1.0E-12 6.0E-13 1.0E-12 5 6\n</CCSDG Density Provenance>\n" <>
  "<CCSDG Density Basis Order>\nDIRAC quaternion MO order: irrep-major Kramers pairs\n Spinor index 2p-1 is unbarred; 2p is barred\n" <>
  " Exported C1 pair p maps to source pair mo_index_C1[p]; positronic pairs excluded\n</CCSDG Density Basis Order>\n";

ccsdgJSONProvenance[set_Association : <||>, drop_List : {}] := "<CCSDG Density Provenance>\n" <> ExportString[KeyDrop[Join[<|
  "wfx_state" -> 1, "kind" -> "CCSDG_LAMBDA_UNRELAXED", "method" -> "CCSDG", "n_electrons_reference" -> 2, "n_open_shells" -> 0,
  "electron_count" -> 2., "amplitude_rms" -> 5.*^-13, "amplitude_tolerance" -> 1.*^-12, "amplitude_iterations" -> 5,
  "lambda_rms" -> 6.*^-13, "lambda_tolerance" -> 1.*^-12, "lambda_iterations" -> 6, "n_mo" -> 3, "n_spinors" -> 6,
  "n_fsym" -> 1, "n_positronic" -> 1, "c1_column_to_native_mo" -> {1, 2, 3}|>, set], drop], "RawJSON"] <>
  "\n</CCSDG Density Provenance>\n<CCSDG Density Basis Order>\nWFX spinor index order: C1 orbital pair p maps through mo_index_C1[p] to the original irrep-major DIRAC MO order; each pair expands to unbarred then barred spinor. Positronic pairs are excluded after applying the same C1-to-native map.\n</CCSDG Density Basis Order>\n";

ccsdgWFX[name_String, opts_List : {}] := Module[{o = Association[opts], m, shift, extra, model},
  m = ccsdgElectron[Lookup[o, "c1", {1, 2, 3}]];
  m[[1, 1]] += Lookup[o, "shift", 0.];
  model = Lookup[o, "model", "4C-DHF"];
  extra = If[Lookup[o, "json", False], ccsdgJSONProvenance[Lookup[o, "provSet", <||>], Lookup[o, "provDrop", {}]], ccsdgLegacyProvenance];
  writeText[name, If[Lookup[o, "mode", "4C"] === "2C", wfx2C, wfx4C][4, 2, "CCSDG_LAMBDA_UNRELAXED", Re[m], Im[m], extra, model]]
];

testCCSDG[] := Module[{ck, wfx, r, rn, scf, expected, bad},
  ck = ccsdgCheckpoint["ccsdg.h5"];
  wfx = ccsdgWFX["ccsdg.wfx"];
  r = AIMDirac`aimDiracVerifyCCSDG[ck, wfx];
  expectVerdict["ccsdg match", r, "PASS", "PASS"];
  assertTrue[allPass[r, {"wfx_model_is_4c_dhf", "wfx_basis_order", "wfx_krdm_block", "wfx_provenance_block", "matrix_within_tolerance",
      "wfx_hermitian", "trace_is_real", "wfx_electrons_equal_native_reference", "trace_equals_native_reference", "provenance_reference_electrons",
      "provenance_open_shells", "provenance_iterations", "provenance_electron_trace", "provenance_rms_and_tolerances",
      "scf_reference_is_rejected", "native_wolfram_agrees_with_c", "loader_matrix_equals_parsed"}], "ccsdg match: every clause passes: " <>
    ToString[Select[r["clauses"], #["status"] =!= "pass" &], InputForm]];
  assertTrue[r["numbers"]["max_abs_difference"] === 0. && r["numbers"]["dimension"] === 4 && r["numbers"]["native_electron_pair_count"] === 2,
    "ccsdg match: the electron sector is the WFX matrix: " <> ToString[r["numbers"], InputForm]];
  (* the SCF reference of the same trace differs from the state by the amount that plain Wolfram gives *)
  scf = DiagonalMatrix[{1., 1., 0., 0.}];
  expected = maxMod[ccsdgElectron[{1, 2, 3}] - scf];
  assertTrue[closeTo[r["numbers"]["scf_reference_same_trace_max_abs_difference"], expected],
    "ccsdg match: the SCF reference is rejected by " <> ToString[expected, InputForm] <> ", got " <>
      ToString[r["numbers"]["scf_reference_same_trace_max_abs_difference"], InputForm]];
  assertTrue[r["loader"]["status"] === "loaded" && r["loader"]["identical"] === True, "ccsdg match: the loader gives the matrix that was read"];
  expectReceiptIdentity["ccsdg match", r, ck, wfx];
  rn = AIMDirac`aimDiracVerifyCCSDG[ck, wfx, "C" -> False];
  expectVerdict["ccsdg without libaim", rn, "PASS", "PASS"];

  (* a permuted C1 map reorders the native electron sector *)
  r = AIMDirac`aimDiracVerifyCCSDG[ccsdgCheckpoint["ccsdg-perm.h5", {"c1" -> {2, 1, 3}}], ccsdgWFX["ccsdg-perm.wfx", {"c1" -> {2, 1, 3}}]];
  expectVerdict["ccsdg permuted map", r, "PASS", "PASS"];
  r = AIMDirac`aimDiracVerifyCCSDG[ccsdgCheckpoint["ccsdg-perm2.h5", {"c1" -> {2, 1, 3}}], wfx];
  expectVerdict["ccsdg the identity WFX against a permuted native map", r, "FAIL", "FAIL"];

  (* a positronic pair between the electron pairs in the C1 order: the electron pairs are those whose shell_id_C1 is not -2, wherever
     they stand. Here C1 pair 1 is native pair 2, C1 pair 2 is the positronic native pair 3 and C1 pair 3 is native pair 1, so
     the electron sector is native pairs 2 and 1, the matrix of the permuted map {2, 1, 3}. Taking the first two C1 pairs as the
     electron pairs would give native pairs 2 and 3 and a different matrix. *)
  r = AIMDirac`aimDiracVerifyCCSDG[ccsdgCheckpoint["ccsdg-mixed.h5", {"c1" -> {2, 3, 1}, "shell" -> {1, -2, 1}}],
    ccsdgWFX["ccsdg-mixed.wfx", {"c1" -> {2, 1, 3}}]];
  expectVerdict["ccsdg a positronic pair between the electron pairs", r, "PASS", "PASS"];
  assertTrue[r["numbers"]["max_abs_difference"] === 0. && r["numbers"]["native_electron_pair_count"] === 2,
    "ccsdg a positronic pair between the electron pairs: the electron sector is native pairs 2 and 1: " <> ToString[r["numbers"], InputForm]];
  r = AIMDirac`aimDiracVerifyCCSDG[ccsdgCheckpoint["ccsdg-mixed2.h5", {"c1" -> {2, 3, 1}, "shell" -> {1, -2, 1}}],
    ccsdgWFX["ccsdg-mixed2.wfx", {"c1" -> {2, 3, 1}}]];
  expectVerdict["ccsdg the first two C1 pairs taken as the electron pairs", r, "FAIL", "FAIL"];
  assertTrue[statusOf[r, "matrix_within_tolerance"] === "fail",
    "ccsdg the first two C1 pairs taken as the electron pairs: the matrix clause fails"];

  (* a checkpoint that predates the export flags: the matrix is compared, the flags are unrecorded, the Python verifier refused *)
  r = AIMDirac`aimDiracVerifyCCSDG[ccsdgCheckpoint["ccsdg-old.h5", {"flags" -> False}], wfx];
  expectVerdict["ccsdg older checkpoint without the export flags", r, "PASS-LIMITED", "UNSUPPORTED"];
  assertTrue[statusOf[r, "native_export_flags"] === "unrecorded" && statusOf[r, "matrix_within_tolerance"] === "pass",
    "ccsdg older checkpoint: the flags are unrecorded and the matrix passes"];
  (* a density_basis text with doubled white space: the same words, a limit *)
  r = AIMDirac`aimDiracVerifyCCSDG[ccsdgCheckpoint["ccsdg-space.h5", {"densityBasis" -> "DIRAC Kramers-spinor MO basis  (quaternion-expanded)"}], wfx];
  expectVerdict["ccsdg density basis with doubled white space", r, "PASS-LIMITED", "UNSUPPORTED"];

  (* the newer export: a JSON provenance and the model CCSDG, also for a two-component file *)
  r = AIMDirac`aimDiracVerifyCCSDG[ck, ccsdgWFX["ccsdg-json.wfx", {"json" -> True, "model" -> "CCSDG"}]];
  expectVerdict["ccsdg newer export", r, "PASS-LIMITED", "UNSUPPORTED"];
  assertTrue[statusOf[r, "provenance_c1_map_equals_native"] === "pass" && statusOf[r, "wfx_model_is_4c_dhf"] === "limit" &&
      statusOf[r, "wfx_basis_order"] === "limit", "ccsdg newer export: the map in the provenance equals the native map, model and order are limits"];
  r = AIMDirac`aimDiracVerifyCCSDG[ck, ccsdgWFX["ccsdg-json-x2c.wfx", {"json" -> True, "model" -> "CCSDG", "mode" -> "2C"}]];
  expectVerdict["ccsdg newer two-component export", r, "PASS-LIMITED", "UNSUPPORTED"];
  assertTrue[r["loader"]["status"] === "refused", "ccsdg newer two-component export: the loader refuses it"];
  r = AIMDirac`aimDiracVerifyCCSDG[ck, ccsdgWFX["ccsdg-json-map.wfx", {"json" -> True, "model" -> "CCSDG", "provSet" -> <|"c1_column_to_native_mo" -> {1, 3, 2}|>}]];
  expectVerdict["ccsdg newer export with another map", r, "FAIL", "UNSUPPORTED"];
  assertTrue[statusOf[r, "provenance_c1_map_equals_native"] === "fail", "ccsdg newer export with another map: the map disagrees with the native map"];

  (* a model tag that is not 4C-DHF with the older provenance and a flagged checkpoint: a limit *)
  r = AIMDirac`aimDiracVerifyCCSDG[ck, ccsdgWFX["ccsdg-x2cscf.wfx", {"model" -> "X2C-SCF"}]];
  expectVerdict["ccsdg model X2C-SCF", r, "PASS-LIMITED", "UNSUPPORTED"];

  (* an element off by 1e-11 fails the tolerance 1e-12 *)
  bad = ccsdgWFX["ccsdg-shift.wfx", {"shift" -> 1.*^-11}];
  r = AIMDirac`aimDiracVerifyCCSDG[ck, bad];
  expectVerdict["ccsdg element 1e-11 off", r, "FAIL", "FAIL"];
  assertTrue[closeTo[r["numbers"]["max_abs_difference"], 1.*^-11, 1.*^-15], "ccsdg element 1e-11 off: " <> ToString[r["numbers"]["max_abs_difference"], InputForm]];
  assertTrue[FailureQ[AIMDirac`aimDiracVerifyCCSDG[ck, bad, "Tolerance" -> 1.*^-9]], "ccsdg: a tolerance above 1e-10 is refused"];

  (* the SCF reference matrix offered as the WFX: the matrix clause fails and the substitution is not rejected *)
  r = AIMDirac`aimDiracVerifyCCSDG[ck, writeText["ccsdg-scf.wfx", wfx4C[4, 2, "CCSDG_LAMBDA_UNRELAXED", scf, ConstantArray[0., {4, 4}],
    ccsdgLegacyProvenance, "4C-DHF"]]];
  expectVerdict["ccsdg SCF reference as the WFX", r, "FAIL", "FAIL"];
  assertTrue[statusOf[r, "scf_reference_is_rejected"] === "fail", "ccsdg SCF reference as the WFX: the substitution control is not rejected"];

  (* a model other than the two readable layouts of the basis order *)
  r = AIMDirac`aimDiracVerifyCCSDG[ck, writeText["ccsdg-order.wfx", StringReplace[Import[wfx, "Text"], "irrep-major Kramers pairs\n Spinor" -> "irrep-major Kramers pairs\n Other"]]];
  expectVerdict["ccsdg unknown basis order", r, "UNSUPPORTED", "UNSUPPORTED"];
  r = AIMDirac`aimDiracVerifyCCSDG[FileNameJoin[{fixtureDir, "absent.h5"}], wfx];
  expectVerdict["ccsdg missing checkpoint", r, "NOT-RUN", "NOT-RUN"];
];

(* ------------------------------------------------------------------------------------------------------------ *)

Switch[testCase,
  "cosci", testReaders[]; testCOSCI[],
  "mp2", testMP2[],
  "ccsdg", testCCSDG[],
  _, WriteString["stderr", "unknown case " <> testCase <> "\n"]; cleanup[]; Exit[1]];

cleanup[];
Print["PASS: DIRAC state verifier, case " <> testCase];
