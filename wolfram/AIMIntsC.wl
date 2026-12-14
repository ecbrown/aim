(* ::Package:: *)
(* Copyright (C) 2026 Eric Brown *)
(*
 * AIMIntsC.wl — Stack 3: ForeignFunctionLoad bridge for the integrals routines of include/aim.h (section 4).
 * Every function takes the wavefunction specification of AIM`aimCreateGTOWfn and creates and releases the C
 * handles itself. Load a library first with aimCIntsLoad[libPath]. AO and shell indices are 1-based here.
 *
 * SPDX-License-Identifier: MIT
 *)

BeginPackage["AIMIntsC`"];

aimCIntsLoad::usage = "aimCIntsLoad[libPath] selects the libaim shared library.";
aimCIntsInt1e::usage = "aimCIntsInt1e[spec] calls aim_md_int1e.";
aimCIntsERIFull::usage = "aimCIntsERIFull[spec, nThreads] calls aim_md_int2e_full.";
aimCIntsShells::usage = "aimCIntsShells[spec] calls aim_ints_nao, aim_ints_nshells and aim_ints_shell.";
aimCIntsSchwarz::usage = "aimCIntsSchwarz[spec] calls aim_ints_schwarz.";
aimCIntsERIShells::usage = "aimCIntsERIShells[spec, {a, b, c, d}] calls aim_ints_eri_shells.";
aimCIntsERIDense::usage = "aimCIntsERIDense[spec, tau, nThreads] calls aim_ints_eri_dense.";
aimCIntsJK::usage = "aimCIntsJK[spec, dms, tau, nThreads] calls aim_ints_jk.";
aimCInts2C::usage = "aimCInts2C[auxSpec] calls aim_ints_2c.";
aimCInts3C::usage = "aimCInts3C[spec, auxSpec, nThreads] calls aim_ints_3c.";
aimCIntsDensityFit::usage = "aimCIntsDensityFit[spec, auxSpec, lindep, dms, nThreads] calls aim_df_create, aim_df_residual and aim_df_jk.";
aimCIntsBoys::usage = "aimCIntsBoys[spec, mMax, t] calls aim_ints_boys.";
aimCIntsProvider::usage = "aimCIntsProvider[spec, providerLibrary] loads an external provider and gives <|\"name\", \"S\", \"T\", \"Vnuc\", \"eri\"|> computed by it.";
aimCIntsFromGeometry::usage = "aimCIntsFromGeometry[atomicZ, atomXYZ] runs the geometry-only HF SCF in neutral lowest-spin Auto mode and returns its energy. aimCIntsFromGeometry[atomicZ, atomXYZ, netCharge, multiplicity] selects them explicitly.";

Begin["`Private`"];

pd = "RawPointer"::["CDouble"];
pi = "RawPointer"::["CInt"];
op = "OpaqueRawPointer";
pc = "RawPointer"::["UnsignedInteger8"];

(* NUL-terminated UTF-8 *)
cstring[s_String] := RawMemoryExport[Join[ToCharacterCode[s, "UTF-8"], {0}], "UnsignedInteger8"];

signatures = <|
  "wfnCreate" -> {"aim_wfn_create_gto", {"CInt", pd, pd, "CInt", pi, pi, pi, pd, pd, "CInt", "CInt", "CInt", pd, pd} -> op},
  "wfnNAO" -> {"aim_wfn_nao", {op} -> "CInt"},
  "wfnDestroy" -> {"aim_wfn_destroy", {op} -> "Void"},
  "ctxCreate" -> {"aim_ctx_create", {"CInt", "CInt"} -> op},
  "ctxDestroy" -> {"aim_ctx_destroy", {op} -> "Void"},
  "int1e" -> {"aim_md_int1e", {op, pd, pd, pd} -> "CInt"},
  "int2e" -> {"aim_md_int2e_full", {op, op, pd} -> "CInt"},
  "create" -> {"aim_ints_create", {op} -> op},
  "destroy" -> {"aim_ints_destroy", {op} -> "Void"},
  "nao" -> {"aim_ints_nao", {op} -> "CInt"},
  "nsh" -> {"aim_ints_nshells", {op} -> "CInt"},
  "shell" -> {"aim_ints_shell", {op, "CInt", pi, pi, pi, pi} -> "CInt"},
  "schwarz" -> {"aim_ints_schwarz", {op, pd} -> "CInt"},
  "eriShells" -> {"aim_ints_eri_shells", {op, "CInt", "CInt", "CInt", "CInt", pd} -> "CInt"},
  "eriDense" -> {"aim_ints_eri_dense", {op, op, "CDouble", pd, pd} -> "CInt"},
  "jk" -> {"aim_ints_jk", {op, op, "CInt", pd, "CDouble", pd, pd, pd} -> "CInt"},
  "i2c" -> {"aim_ints_2c", {op, pd} -> "CInt"},
  "i3c" -> {"aim_ints_3c", {op, op, op, pd} -> "CInt"},
  "dfCreate" -> {"aim_df_create", {op, op, op, "CDouble", pd} -> op},
  "dfDestroy" -> {"aim_df_destroy", {op} -> "Void"},
  "dfResidual" -> {"aim_df_residual", {op, pd} -> "CInt"},
  "dfJK" -> {"aim_df_jk", {op, op, "CInt", pd, pd, pd} -> "CInt"},
  "boys" -> {"aim_ints_boys", {op, "CInt", "CDouble", pd} -> "CInt"},
  "provLoad" -> {"aim_ints_provider_load", {pc, pc, op, pi} -> op},
  "provUnload" -> {"aim_ints_provider_unload", {op} -> "Void"},
  "provCreate" -> {"aim_ints_create_with_provider", {op, op, pi} -> op},
  "provName" -> {"aim_ints_provider_name", {op} -> pc},
  "handle1e" -> {"aim_ints_int1e", {op, pd, pd, pd} -> "CInt"},
  "geometry" -> {"aim_wfn_from_geometry", {op, "CInt", pd, pd, "CInt", "CInt", pd} -> op}
|>;

loadFunction[key_] := ForeignFunctionLoad[lib, signatures[key][[1]], signatures[key][[2]]];

aimCIntsLoad[path_String] := (lib = path; ClearAll[f]; f[key_] := f[key] = loadFunction[key]; path);

doubles[list_] := RawMemoryExport[N[Flatten[{list}]], "CDouble"];
ints[list_] := RawMemoryExport[Round[Flatten[{list}]], "CInt"];
zeros[n_] := doubles[ConstantArray[0., Max[1, n]]];
read[ptr_, n_] := RawMemoryImport[ptr, {"List", n}];
check[rc_] := If[rc =!= 0, Throw[Failure["AIMIntsC", <|"Code" -> rc|>], "aimCInts"]];

withWfn[spec_Association, body_] := Module[{sh = spec["shells"], w, res},
  w = f["wfnCreate"][
    Length[spec["atomicZ"]], doubles[spec["atomicZ"]], doubles[spec["atomXYZ"]],
    Length[sh], ints[Map[#["atom"] - 1 &, sh]], ints[Map[#["l"] &, sh]], ints[Map[Length[#["exponents"]] &, sh]],
    doubles[Map[#["exponents"] &, sh]], doubles[Map[#["coeffs"] &, sh]],
    Lookup[spec, "cart", 0], Lookup[spec, "coeffsAreNorm", 1],
    Length[spec["noOcc"]], doubles[spec["noOcc"]], doubles[spec["noC"]]];
  res = body[w];
  f["wfnDestroy"][w];
  res
];

withInts[spec_, body_] := withWfn[spec, Function[{w}, Module[{h = f["create"][w], res},
  res = body[h, f["nao"][h]];
  f["destroy"][h];
  res]]];

(* backend 2 = AIM_EXEC_OPENMP *)
withCtx[nThreads_, body_] := Module[{c = f["ctxCreate"][2, nThreads], res},
  res = body[c];
  f["ctxDestroy"][c];
  res
];

(* aim_ints_stats: three int64, one double and char[40], read through the bytes of nine doubles *)
statsOf[ptr_] := Module[{d = read[ptr, 4], i},
  i = ImportByteArray[ExportByteArray[d[[1 ;; 3]], "Real64"], "Integer64"];
  <|"nQuartets" -> i[[1]], "nScreened" -> i[[2]], "nPrimScreened" -> i[[3]], "screenedBound" -> d[[4]],
    "provider" -> FromCharacterCode[TakeWhile[Normal[ExportByteArray[read[ptr, 9][[5 ;;]], "Real64"]], # != 0 &]]|>
];

square[x_, n_] := Partition[x, n];

aimCIntsInt1e[spec_] := Catch[withWfn[spec, Function[{w}, Module[{n = f["wfnNAO"][w], s, t, v},
  {s, t, v} = Table[zeros[n^2], 3];
  check[f["int1e"][w, s, t, v]];
  <|"S" -> square[read[s, n^2], n], "T" -> square[read[t, n^2], n], "Vnuc" -> square[read[v, n^2], n]|>]]], "aimCInts"];

aimCIntsERIFull[spec_, nThreads_ : 2] := Catch[withWfn[spec, Function[{w}, withCtx[nThreads, Function[{c},
  Module[{n = f["wfnNAO"][w], e},
    e = zeros[n^4];
    check[f["int2e"][c, w, e]];
    ArrayReshape[read[e, n^4], {n, n, n, n}]]]]]], "aimCInts"];

shellInfo[h_, s_] := Module[{l = ints[0], nf = ints[0], np = ints[0], ao},
  check[f["shell"][h, s, l, nf, np, ints[ConstantArray[0, 64]] // (ao = #) &]];
  <|"l" -> read[l, 1][[1]], "nfunc" -> read[nf, 1][[1]], "nprim" -> read[np, 1][[1]],
    "ao" -> read[ao, read[nf, 1][[1]]] + 1|>
];

aimCIntsShells[spec_] := Catch[withInts[spec, Function[{h, n},
  <|"nao" -> n, "shells" -> Table[shellInfo[h, s], {s, 0, f["nsh"][h] - 1}]|>]], "aimCInts"];

aimCIntsSchwarz[spec_] := Catch[withInts[spec, Function[{h, n}, Module[{ns = f["nsh"][h], q},
  q = zeros[ns^2];
  check[f["schwarz"][h, q]];
  square[read[q, ns^2], ns]]]], "aimCInts"];

aimCIntsERIShells[spec_, quartet : {_, _, _, _}] := Catch[withInts[spec, Function[{h, n},
  Module[{dims = Map[shellInfo[h, # - 1]["nfunc"] &, quartet], e},
    e = zeros[Times @@ dims];
    check[f["eriShells"][h, quartet[[1]] - 1, quartet[[2]] - 1, quartet[[3]] - 1, quartet[[4]] - 1, e]];
    ArrayReshape[read[e, Times @@ dims], dims]]]], "aimCInts"];

aimCIntsERIDense[spec_, tau_, nThreads_ : 2] := Catch[withInts[spec, Function[{h, n}, withCtx[nThreads, Function[{c},
  Module[{e = zeros[n^4], st = zeros[9]},
    check[f["eriDense"][c, h, N[tau], e, st]];
    <|"eri" -> ArrayReshape[read[e, n^4], {n, n, n, n}], "stats" -> statsOf[st]|>]]]]], "aimCInts"];

aimCIntsJK[spec_, dms_List, tau_, nThreads_ : 2] := Catch[withInts[spec, Function[{h, n}, withCtx[nThreads, Function[{c},
  Module[{m = Length[dms], j, k, st = zeros[9]},
    j = zeros[m n^2]; k = zeros[m n^2];
    check[f["jk"][c, h, m, doubles[dms], N[tau], j, k, st]];
    <|"J" -> ArrayReshape[read[j, m n^2], {m, n, n}], "K" -> ArrayReshape[read[k, m n^2], {m, n, n}],
      "stats" -> statsOf[st]|>]]]]], "aimCInts"];

aimCInts2C[aux_] := Catch[withInts[aux, Function[{h, n}, Module[{v = zeros[n^2]},
  check[f["i2c"][h, v]];
  square[read[v, n^2], n]]]], "aimCInts"];

aimCInts3C[spec_, aux_, nThreads_ : 2] := Catch[withInts[spec, Function[{h, n}, withInts[aux, Function[{a, na},
  withCtx[nThreads, Function[{c}, Module[{t = zeros[n^2 na]},
    check[f["i3c"][c, h, a, t]];
    ArrayReshape[read[t, n^2 na], {n, n, na}]]]]]]]], "aimCInts"];

aimCIntsDensityFit[spec_, aux_, lindep_, dms_List, nThreads_ : 2] := Catch[
  withInts[spec, Function[{h, n}, withInts[aux, Function[{a, na}, withCtx[nThreads, Function[{c},
    Module[{rep = zeros[5], df, res = zeros[n^2], m = Length[dms], j, k, d, i, out},
      df = f["dfCreate"][c, h, a, N[lindep], rep];
      d = read[rep, 5];
      (* aim_df_report: two int32 and four doubles; a failed creation leaves n_aux = 0 *)
      i = ImportByteArray[ExportByteArray[d[[1 ;; 1]], "Real64"], "Integer32"];
      If[i[[1]] =!= na, Throw[Failure["AIMIntsC", <|"Code" -> "df"|>], "aimCInts"]];
      check[f["dfResidual"][df, res]];
      j = zeros[m n^2]; k = zeros[m n^2];
      check[f["dfJK"][c, df, m, doubles[dms], j, k]];
      out = <|"nAux" -> i[[1]], "nFit" -> i[[2]], "smallestPivot" -> d[[2]], "largestDroppedPivot" -> d[[3]],
        "maxResidual" -> d[[4]], "minResidual" -> d[[5]], "residual" -> square[read[res, n^2], n],
        "J" -> ArrayReshape[read[j, m n^2], {m, n, n}], "K" -> ArrayReshape[read[k, m n^2], {m, n, n}]|>;
      f["dfDestroy"][df];
      out]]]]]]], "aimCInts"];

aimCIntsBoys[spec_, mMax_Integer, t_] := Catch[withInts[spec, Function[{h, n}, Module[{o = zeros[mMax + 1]},
  check[f["boys"][h, mMax, N[t], o]];
  read[o, mMax + 1]]]], "aimCInts"];

(* the provider table (7 pointer-sized members) is kept in opaque storage of 16 doubles *)
aimCIntsProvider[spec_, path_String, symbol_ : "aim_ints_provider_init"] := Catch[
  Module[{table = zeros[16], status = ints[0], dso, tablePtr, out},
    dso = f["provLoad"][cstring[path], cstring[symbol], table, status];
    check[read[status, 1][[1]]];
    out = withWfn[spec, Function[{w}, Module[{h, n, s, t, v, e, res},
      h = f["provCreate"][w, table, status];
      check[read[status, 1][[1]]];
      n = f["nao"][h];
      {s, t, v} = Table[zeros[n^2], 3];
      e = zeros[n^4];
      check[f["handle1e"][h, s, t, v]];
      withCtx[2, Function[{c}, check[f["eriDense"][c, h, 0., e, zeros[9]]]]];
      res = <|"name" -> RawMemoryImport[f["provName"][h], "String"], "S" -> square[read[s, n^2], n], "T" -> square[read[t, n^2], n],
        "Vnuc" -> square[read[v, n^2], n], "eri" -> ArrayReshape[read[e, n^4], {n, n, n, n}]|>;
      f["destroy"][h];
      res]]];
    f["provUnload"][dso];
    out], "aimCInts"];

aimCIntsFromGeometry[z_List, xyz_List] := aimCIntsFromGeometry[z, xyz, 0, 0];

aimCIntsFromGeometry[z_List, xyz_List, charge_Integer, mult_Integer] := withCtx[2, Function[{c},
  Module[{e = zeros[1], w},
    e = doubles[1.*^300];
    w = f["geometry"][c, Length[z], doubles[z], doubles[xyz], charge, mult, e];
    If[read[e, 1][[1]] > 1.*^299, Failure["AIMIntsC", <|"Code" -> "scf"|>],
      f["wfnDestroy"][w]; read[e, 1][[1]]]]]];


End[];
EndPackage[];
