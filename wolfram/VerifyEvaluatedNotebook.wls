#!/usr/bin/env wolframscript
(* Copyright (C) 2026 Eric Brown *)
(*
 * VerifyEvaluatedNotebook.wls — Independent Disk Audit & Clean-Kernel Replay of Out-of-Source .nb
 *
 * Follows dual-lualatex-wolfram-book Section 4:
 *   - Verifies zero .nb files inside ${CMAKE_SOURCE_DIR};
 *   - Imports ${CMAKE_BINARY_DIR}/notebooks/AIM_Reference.nb from $TemporaryDirectory;
 *   - Verifies Head === Notebook, InitializationCell -> True, Input == Output paired cells,
 *     zero ErrorBox, zero AIM`Private` / AIMC`Private` symbol leaks;
 *   - Re-executes every Input cell sequentially in a clean Global` session without NotebookEvaluate.
 *)

Begin["AIM`NBVerifierPrivate`"];

args   = If[Length[$ScriptCommandLine] >= 2, Rest[$ScriptCommandLine], Replace[$CommandLine, {___, "-script", _, rest___} :> {rest}]];
srcDir = ExpandFileName[args[[1]]];
libP   = ExpandFileName[args[[2]]];
nbPath = ExpandFileName[args[[3]]];

fail[msg_String] := (WriteString["stderr", "FAIL: " <> msg <> "\n"]; Exit[1]);

(* 1. Assert zero .nb files in git source directories *)
Do[
  hits = FileNames["*.nb", FileNameJoin[{srcDir, sub}], Infinity];
  If[hits =!= {}, fail["Found forbidden .nb inside source directory: " <> ToString[hits]]],
  {sub, {"include", "src", "wolfram", "tests", "examples", "site"}}
];

If[!FileExistsQ[nbPath], fail["Missing out-of-source notebook: " <> nbPath]];
If[!FileExistsQ[libP], fail["Missing shared library: " <> libP]];

SetDirectory[$TemporaryDirectory];
nbExpr = Quiet[Get[nbPath]];
If[Head[nbExpr] =!= Notebook, nbExpr = Quiet[Import[nbPath, "NB"]]];
If[Head[nbExpr] =!= Notebook, fail["Invalid Notebook expression in " <> nbPath]];

(* 2. Structural & leak checks *)
nbStr = Import[nbPath, "Text", CharacterEncoding -> "UTF-8"];
If[StringContainsQ[nbStr, RegularExpression["(?:AIM|AIMC)`(?:[A-Za-z]+`)?(?:Private|Internal)`"]],
  fail["Private/Internal context leak in persisted .nb"]
];
If[!FreeQ[nbExpr, ErrorBox], fail["ErrorBox present in persisted .nb"]];

initCells = Cases[nbExpr, Cell[_, "Input", ___, InitializationCell -> True, ___], Infinity];
If[Length[initCells] < 1, fail["Missing standalone InitializationCell -> True cell"]];

groups = Cases[nbExpr, Cell[CellGroupData[{Cell[_, "Input", ___], Cell[_, "Output", ___]}, _]], Infinity];
inAll  = Cases[nbExpr, Cell[_, "Input", ___], Infinity];
outAll = Cases[nbExpr, Cell[_, "Output", ___], Infinity];
If[Length[groups] =!= Length[inAll] || Length[inAll] =!= Length[outAll] || Length[inAll] < 5,
  fail["Mismatched or orphan Input/Output cells: groups=" <> ToString[Length[groups]] <>
       " in=" <> ToString[Length[inAll]] <> " out=" <> ToString[Length[outAll]]]
];

(* 3. Replay every Input cell sequentially from $TemporaryDirectory *)
Do[
  rawIn = inAll[[k, 1]];
  val = Block[{$Context = "Global`"},
    If[StringQ[rawIn],
      ToExpression[rawIn],
      ReleaseHold[MakeExpression[Replace[rawIn, BoxData[x_] :> x], StandardForm]]
    ]
  ];
  If[val === $Failed || val === $Aborted || !FreeQ[val, _Failure | _Missing],
    fail["Replay failed on Input cell " <> ToString[k]]
  ],
  {k, 1, Length[inAll]}
];

WriteString["stdout", "PASS: Out-of-source evaluated Wolfram Notebook verified (" <>
  ToString[Length[inAll]] <> " paired Input/Output cells, 0 leaks, clean disk replay).\n"];
Exit[0];

End[];
