#!/usr/bin/env wolframscript
(* Copyright (C) 2026 Eric Brown *)
(* GchemCore.wls: a symbolic check, in the library's reference algebra (wolfram/AIM.wl), of the identities
   that lean/AimProofs/Gchem.lean proves for Mathlib's Clifford algebra. Run it from the source directory:

     wolfram/run_seat_guarded_wolfram.sh /usr/local/bin/wolfram wolfram/checks/GchemCore.wls <source directory>

   A line "PASS" or "FAIL" is printed for each group; the exit code is 1 if any group fails. The generators are
   g_i = aimMV44Blade[2^i] (bit i of the mask), the blades are the ascending products of the generators, and
   the signature is {1, -1, -1, -1, 1, -1, 1, 1}, as in $ga44Sig. *)

args = If[Length[$ScriptCommandLine] >= 2, Rest[$ScriptCommandLine],
  Replace[$CommandLine, {___, "-script", _, rest___} :> {rest}]];
srcDir = If[Length[args] >= 1, args[[1]], Directory[]];
Get[FileNameJoin[{srcDir, "wolfram", "AIM.wl"}]];

allOk = True;
report[name_String, cond_] := (
  Print[If[TrueQ[cond], "PASS  ", "FAIL  "], name];
  If[! TrueQ[cond], allOk = False]);

mv[m_Integer] := aimMV44Blade[m, 1];
gp = aimMV44GP;
rev = aimMV44Reverse;
zero = ConstantArray[0, 256];
g[i_Integer] := mv[2^i];
one = mv[0];
sigList = {1, -1, -1, -1, 1, -1, 1, 1};
(* the tables of the reference algebra are private to the package context *)
privateValue[name_String] := ToExpression["AIM`Private`" <> name];
ga44SignTable = privateValue["$ga44SignTable"];
staEvenMasks = privateValue["$staEvenMasks"];
staEvenSigns = privateValue["$staEvenSigns"];
report["the library's signature $ga44Sig is {1,-1,-1,-1,1,-1,1,1}", privateValue["$ga44Sig"] === sigList];
(* all entries of a list of polynomials vanish *)
vanishes[a_List] := AllTrue[Expand[a], # === 0 &];
eq[a_List, b_List] := vanishes[a - b];

(* ---------------------------------------------------------------------------------------------------------
   A. The table of signs against independent real 16 x 16 matrices.
   Eight pairwise anticommuting generators from Kronecker products of x, z (square +1) and ee (square -1). *)
x2 = {{0, 1}, {1, 0}}; z2 = {{1, 0}, {0, -1}}; ee = {{0, 1}, {-1, 0}}; id2 = IdentityMatrix[2];
kp[a_, b_, c_, d_] := KroneckerProduct[a, b, c, d];
bigG = {kp[x2, id2, id2, id2], kp[z2, id2, id2, id2], kp[ee, x2, id2, id2], kp[ee, z2, id2, id2],
  kp[ee, ee, x2, id2], kp[ee, ee, z2, id2], kp[ee, ee, ee, x2], kp[ee, ee, ee, z2]};
(* g_0 -> + , g_1 -> - , g_2 -> - , g_3 -> - , g_4 -> + , g_5 -> - , g_6 -> + , g_7 -> + *)
perm = {1, 3, 4, 7, 2, 8, 5, 6};
gm = bigG[[perm]];
report["matrix generators: squares equal the signature",
  And @@ Table[gm[[i + 1]] . gm[[i + 1]] === sigList[[i + 1]] IdentityMatrix[16], {i, 0, 7}]];
report["matrix generators: pairwise anticommute",
  And @@ Flatten[Table[gm[[i + 1]] . gm[[j + 1]] + gm[[j + 1]] . gm[[i + 1]] === ConstantArray[0, {16, 16}],
    {i, 0, 7}, {j, i + 1, 7}]]];
bitsOf[m_] := Select[Range[0, 7], BitGet[m, #] == 1 &];
bladeMat[m_] := If[m == 0, IdentityMatrix[16], Dot @@ (gm[[# + 1]] & /@ bitsOf[m])];
bladeMatRev[m_] := If[m == 0, IdentityMatrix[16], Dot @@ Reverse[gm[[# + 1]] & /@ bitsOf[m]]];
bm = Table[bladeMat[m], {m, 0, 255}];
bmr = Table[bladeMatRev[m], {m, 0, 255}];
tableOk = True;
Do[
  prodM = bm[[a + 1]] . bm[[b + 1]];
  s = ga44SignTable[[a + 1, b + 1]];
  If[prodM =!= s bm[[BitXor[a, b] + 1]], tableOk = False],
  {a, 0, 255}, {b, 0, 255}];
report["sign table: blade(a).blade(b) = sign(a,b) blade(a xor b) for all 65536 pairs, against matrices", tableOk];
gpOk = True;
Do[
  r = gp[mv[a], mv[b]];
  If[r =!= aimMV44Blade[BitXor[a, b], ga44SignTable[[a + 1, b + 1]]], gpOk = False],
  {a, 0, 255}, {b, 0, 255}];
report["aimMV44GP of two blades is the table entry on the xor blade (65536 pairs)", gpOk];
report["reversion: reversed ordered product = aimMV44Reverse sign, for all 256 blades",
  And @@ Table[bmr[[m + 1]] === rev[mv[m]][[m + 1]] bm[[m + 1]], {m, 0, 255}]];
report["reversion sign is (-1)^(k(k-1)/2)",
  And @@ Table[rev[mv[m]][[m + 1]] === (-1)^(Binomial[DigitCount[m, 2, 1], 2]), {m, 0, 255}]];

(* ---------------------------------------------------------------------------------------------------------
   B. The Pauli generators and the pseudoscalar of the even spacetime algebra. e_k = g_k g_0 (k = 1, 2, 3). *)
ee1 = gp[g[1], g[0]]; ee2 = gp[g[2], g[0]]; ee3 = gp[g[3], g[0]];
ek = {ee1, ee2, ee3};
I4 = mv[15];
report["e_k = -blade{0,k} (masks 3, 5, 9)", ee1 == -mv[3] && ee2 == -mv[5] && ee3 == -mv[9]];
report["I4 = g0 g1 g2 g3 = blade 15, I4^2 = -1", gp[gp[gp[g[0], g[1]], g[2]], g[3]] == I4 && gp[I4, I4] == -one];
report["e_k^2 = 1", And @@ (gp[#, #] == one & /@ ek)];
report["e_j e_k = - e_k e_j for j != k",
  And @@ Flatten[Table[If[j == k, True, gp[ek[[j]], ek[[k]]] == -gp[ek[[k]], ek[[j]]]], {j, 3}, {k, 3}]]];
report["I4 commutes with e_k", And @@ (gp[I4, #] == gp[#, I4] & /@ ek)];
report["I4 anticommutes with g_0 .. g_3", And @@ Table[gp[I4, g[i]] == -gp[g[i], I4], {i, 0, 3}]];
report["I4 = e_1 e_2 e_3 and e_1 e_2 = I4 e_3 (cyclic)",
  gp[gp[ee1, ee2], ee3] == I4 && gp[ee1, ee2] == gp[I4, ee3] && gp[ee2, ee3] == gp[I4, ee1]
    && gp[ee3, ee1] == gp[I4, ee2]];
(* the Pauli product (a.e)(b.e) = a.b + I (a x b).e with symbolic vectors *)
av = {a1, a2, a3}; bv = {b1, b2, b3};
pe[v_List] := Total[Table[v[[k]] ek[[k]], {k, 3}]];
report["Pauli product (a.e)(b.e) = a.b + I4 (a x b).e",
  eq[gp[pe[av], pe[bv]], (av . bv) one + gp[I4, pe[Cross[av, bv]]]]];

(* ---------------------------------------------------------------------------------------------------------
   C. The Faraday bivector, as in aimMaxwellFaradayStress44: F = sum_k E_k (g_k g_0) + I4 sum_k B_k (g_k g_0)
   (the field B is c_au B_au; the check uses c_au = 1). *)
ev = {E1, E2, E3}; bf = {B1, B2, B3};
fMV = pe[ev] + gp[I4, pe[bf]];
lib = aimMaxwellFaradayStress44[ev, bf, 1];
report["Faraday bivector of the library = E.e + I4 B.e", eq[lib["faradayMV"], fMV]];
report["Faraday square F^2 = (E^2 - B^2) + 2 (E.B) I4",
  eq[gp[fMV, fMV], (ev . ev - bf . bf) one + 2 (ev . bf) I4]];
report["library Lagrangian density = (E^2 - B^2)/(8 Pi)",
  Simplify[lib["lagrangianEM"] - (ev . ev - bf . bf)/(8 Pi)] === 0];
(* duality rotation F -> cos t F + sin t I4 F, with cc^2 + ss^2 = 1 *)
fRot = cc fMV + ss gp[I4, fMV];
vv = a0 g[0] + a1 g[1] + a2 g[2] + a3 g[3];
dStress = Expand[gp[gp[fRot, vv], fRot] - gp[gp[fMV, vv], fMV]];
report["duality rotation leaves F v F unchanged for every spacetime vector v",
  AllTrue[dStress, PolynomialReduce[#, {cc^2 + ss^2 - 1}, {cc, ss}][[2]] === 0 &]];
dSq = Expand[gp[fRot, fRot] - ((cc^2 - ss^2) gp[fMV, fMV] + 2 cc ss gp[I4, gp[fMV, fMV]])];
report["duality rotation rotates F^2: F'^2 = cos 2t F^2 + sin 2t I4 F^2",
  AllTrue[dSq, PolynomialReduce[#, {cc^2 + ss^2 - 1}, {cc, ss}][[2]] === 0 &]];
fE = pe[ev]; fB = gp[I4, pe[ev]];
report["pure electric and pure magnetic field of the same vector: same F v F, opposite squares",
  eq[gp[gp[fE, vv], fE], gp[gp[fB, vv], fB]] && eq[gp[fE, fE], (ev . ev) one] && eq[gp[fB, fB], -(ev . ev) one]];

(* ---------------------------------------------------------------------------------------------------------
   D. The Dirac bilinears of the eight-coordinate spinor of aimDiracPolarMTH. *)
cv = Table[Symbol["c" <> ToString[i]], {i, 1, 8}];
psi = Total[Table[staEvenSigns[[a]] cv[[a]] mv[staEvenMasks[[a]]], {a, 1, 8}]];
sigma8 = cv[[1]]^2 + cv[[2]]^2 + cv[[3]]^2 + cv[[4]]^2 - cv[[5]]^2 - cv[[6]]^2 - cv[[7]]^2 - cv[[8]]^2;
omega8 = 2 (cv[[1]] cv[[8]] - cv[[4]] cv[[6]] + cv[[3]] cv[[7]] - cv[[2]] cv[[5]]);
j08 = Total[cv^2];
jvec8 = {2 (cv[[1]] cv[[6]] + cv[[4]] cv[[8]] + cv[[2]] cv[[7]] + cv[[3]] cv[[5]]),
  2 (cv[[1]] cv[[7]] - cv[[3]] cv[[8]] + cv[[4]] cv[[5]] - cv[[2]] cv[[6]]),
  2 (cv[[1]] cv[[5]] + cv[[2]] cv[[8]] - cv[[3]] cv[[6]] - cv[[4]] cv[[7]])};
report["even spinor masks and signs: {0,6,10,12,9,3,5,15}, {1,-1,-1,-1,-1,-1,-1,1}",
  staEvenMasks === {0, 6, 10, 12, 9, 3, 5, 15} && staEvenSigns === {1, -1, -1, -1, -1, -1, -1, 1}];
report["psi psi~ = sigma8 + omega8 I4", eq[gp[psi, rev[psi]], sigma8 one + omega8 I4]];
report["psi~ psi = sigma8 + omega8 I4", eq[gp[rev[psi], psi], sigma8 one + omega8 I4]];
curr = gp[gp[psi, g[0]], rev[psi]];
report["psi g0 psi~ = J0 g0 + J.g, with J0 = sum of squares",
  eq[curr, j08 g[0] + jvec8[[1]] g[1] + jvec8[[2]] g[2] + jvec8[[3]] g[3]]];
report["(psi g0 psi~)^2 = sigma8^2 + omega8^2 and J0^2 - |J|^2 = sigma8^2 + omega8^2",
  eq[gp[curr, curr], (sigma8^2 + omega8^2) one] && Expand[j08^2 - jvec8 . jvec8 - sigma8^2 - omega8^2] === 0];
(* the library's own function at random rational points *)
SeedRandom[20261211];
numOk = True;
Do[
  cr = RandomInteger[{-9, 9}, 8]/RandomInteger[{1, 5}, 8];
  rep = Thread[cv -> cr];
  mth = aimDiracPolarMTH[cr];
  If[mth["sigmaBar"] =!= (sigma8 /. rep) || mth["omegaPS"] =!= (omega8 /. rep)
      || mth["current4"] =!= (Join[{j08}, jvec8] /. rep), numOk = False],
  {20}];
report["aimDiracPolarMTH: sigmaBar, omegaPS and current4 equal the formulas (20 random rational spinors)", numOk];

(* ---------------------------------------------------------------------------------------------------------
   E. Two square roots of -1: I4 (central in the even algebra) and Is = g_2 g_1 (the spin plane). *)
isP = gp[g[2], g[1]];
report["Is = g2 g1 = I4 e_3, Is^2 = -1", isP == gp[I4, ee3] && gp[isP, isP] == -one];
report["Is anticommutes with e_1 and e_2 and is not zero",
  gp[isP, ee1] == -gp[ee1, isP] && gp[isP, ee1] =!= zero && gp[isP, ee2] == -gp[ee2, isP]];
report["I4 commutes with Is, e_1, e_2, e_3", And @@ (gp[I4, #] == gp[#, I4] & /@ {isP, ee1, ee2, ee3})];

(* ---------------------------------------------------------------------------------------------------------
   F. The sectors share g_4: w_1 ^ w^1 = g_1 g_4 and D_vir = g_4 g_5 anticommute. *)
wd = aimMV44NullConformal[];
report["D_vir of the library = g4 g5", wd["dvir"] == gp[g[4], g[5]]];
report["g1 g4 and g4 g5 anticommute and their product g1 g5 is not zero",
  gp[gp[g[1], g[4]], gp[g[4], g[5]]] == -gp[gp[g[4], g[5]], gp[g[1], g[4]]]
    && gp[gp[g[1], g[4]], gp[g[4], g[5]]] == gp[g[1], g[5]] && gp[g[1], g[5]] =!= zero];

(* ---------------------------------------------------------------------------------------------------------
   F2. Spatial vectors: the zero-flux condition is the grade 0 part of n b; a unit n loses nothing. *)
sv[v_List] := Total[Table[v[[k]] g[k], {k, 3}]];
report["spatial vectors: (a.g)(b.g) + (b.g)(a.g) = -2 a.b, and the scalar part of (a.g)(b.g) is -a.b",
  eq[gp[sv[av], sv[bv]] + gp[sv[bv], sv[av]], -2 (av . bv) one] && Expand[gp[sv[av], sv[bv]][[1]] + av . bv] === 0];
report["a spatial vector squares to -a.a",  eq[gp[sv[av], sv[av]], -(av . av) one]];
hs = {{h11, h12, h13}, {h12, h22, h23}, {h13, h23, h33}};
gradgrad = Total[Flatten[Table[hs[[i, j]] gp[g[i], g[j]], {i, 3}, {j, 3}], 1]];
report["grad grad rho for a symmetric Hessian is -(Laplacian), with no bivector part",
  eq[gradgrad, -Tr[hs] one]];
mx = Table[Symbol["m" <> ToString[i]], {i, 0, 255}];
report["unit spatial vector n = g_1: n (n M) = -M for a generic multivector M", gp[g[1], gp[g[1], mx]] == -mx];

(* ---------------------------------------------------------------------------------------------------------
   G. Regional number operators in a finite basis. B_M = aimDyadic3x3ToWitt44 (three modes); the matrices of
   the Lean theorem finite_basis_noncommuting, padded to 3 x 3. *)
u1 = {1/3, 2/3, 0}; u2 = {2/3, 1/3, 0}; u3 = {2/3, -2/3, 0};
s1 = Outer[Times, u1, u1]; s2 = Outer[Times, u2, u2]; s3 = Outer[Times, u3, u3];
report["tight frame: S1 + S2 + S3 = identity on the first two orbitals",
  s1 + s2 + s3 == DiagonalMatrix[{1, 1, 0}]];
b1 = aimDyadic3x3ToWitt44[s1]; b2 = aimDyadic3x3ToWitt44[s2];
report["B[S1] and B[S2] do not commute", gp[b1, b2] - gp[b2, b1] =!= zero];
report["[B[S1], B[S2]] = B[[S1, S2]]",
  eq[gp[b1, b2] - gp[b2, b1], aimDyadic3x3ToWitt44[s1 . s2 - s2 . s1]]];
amat = Table[Symbol["a" <> ToString[i] <> ToString[j]], {i, 3}, {j, 3}];
cmat = Table[Symbol["k" <> ToString[i] <> ToString[j]], {i, 3}, {j, 3}];
bA = aimDyadic3x3ToWitt44[amat]; bC = aimDyadic3x3ToWitt44[cmat];
report["symbolic 3 x 3: [B_A, B_C] = B_[A,C]",
  eq[gp[bA, bC] - gp[bC, bA], aimDyadic3x3ToWitt44[amat . cmat - cmat . amat]]];
(* grade structure of the product of two dyadic bivectors (three modes only; stated in the plan, not in Lean) *)
gradeOfIndex[m_] := DigitCount[m, 2, 1];
part[v_List, k_] := Table[If[gradeOfIndex[m - 1] == k, v[[m]], 0], {m, 1, 256}];
prodAC = gp[bA, bC];
report["B_A B_C has components only in grades 0, 2 and 4",
  AllTrue[{1, 3, 5, 6, 7, 8}, vanishes[part[prodAC, #]] &]];
report["grade 2 part of B_A B_C is (1/2) B_[A,C]",
  eq[part[prodAC, 2], (1/2) aimDyadic3x3ToWitt44[amat . cmat - cmat . amat]]];
report["grade 0 part of B_A B_C is (1/4) tr(A C)", Expand[prodAC[[1]] - (1/4) Tr[amat . cmat]] === 0];
Print["INFO  the grade 4 part of B_A B_C has ", Count[Expand[part[prodAC, 4]], x_ /; x =!= 0], " nonzero blades"];

Print[If[allOk, "ALL PASS", "SOME FAILED"]];
Exit[If[allOk, 0, 1]];
