(* ::Package:: *)
(* Copyright (C) 2026 Eric Brown *)
(*
 * AIMInts.wl — Stack 2: native Wolfram Language 15 McMurchie-Davidson integrals, mirroring section 4 of
 * include/aim.h. Wavefunctions are the Associations of AIM`aimCreateGTOWfn. Everything is unscreened and
 * written for clarity and cross-checking, not speed. Not mirrored natively: screening, threading, the shell handle
 * bookkeeping and the geometry-only HF SCF. The ForeignFunctionLoad bridge exposes it as
 * aimCIntsFromGeometry; its default net charge and multiplicity select neutral lowest-spin Auto mode.
 *
 * SPDX-License-Identifier: MIT
 *)

BeginPackage["AIMInts`", {"AIM`"}];

aimIntsInt1e::usage = "aimIntsInt1e[wfn] gives <|\"S\", \"T\", \"Vnuc\"|> analytically.";
aimIntsERIElement::usage = "aimIntsERIElement[wfn, {m, n, k, l}] gives (mn|kl), 1-based AO indices.";
aimIntsERIDense::usage = "aimIntsERIDense[wfn] gives all (mn|kl) as an nao^4 array using the 8-fold symmetry.";
aimIntsJK::usage = "aimIntsJK[eri, dms] gives <|\"J\", \"K\"|> for a list of densities, J_mn = (mn|kl) D_kl, K_mn = (mk|nl) D_kl.";
aimInts2C::usage = "aimInts2C[aux] gives the Coulomb metric (P|Q).";
aimInts3C::usage = "aimInts3C[wfn, aux] gives (mn|P) as an array of dimensions {nao, nao, naux}.";
aimIntsDensityFit::usage = "aimIntsDensityFit[wfn, aux, lindep] fits in the Coulomb metric by pivoted Cholesky and gives <|\"B\", \"nFit\", \"residual\"|>.";

Begin["`Private`"];

(* Hermite expansion of one direction: tab[[i+1, j+1, t+1]] *)
e1d[la_, lb_, p_, pa_, pb_, k0_] := Module[{tab, h = 1/(2 p), step},
  tab = ConstantArray[0. , {la + 1, lb + 1, la + lb + 2}];
  tab[[1, 1, 1]] = N[k0];
  step[row_, x_, top_] := Table[
    If[t <= top,
      x row[[t + 1]] + (t + 1) If[t + 2 <= Length[row], row[[t + 2]], 0] + If[t > 0, h row[[t]], 0],
      0.], {t, 0, Length[row] - 1}];
  Do[tab[[i + 2, 1]] = step[tab[[i + 1, 1]], pa, i + 1], {i, 0, la - 1}];
  Do[Do[tab[[i + 1, j + 2]] = step[tab[[i + 1, j + 1]], pb, i + j + 1], {j, 0, lb - 1}], {i, 0, la}];
  tab
];

tuvList[l_] := tuvList[l] = Flatten[Table[{s - u - v, u, v} , {s, 0, l}, {r, 0, s}, {v, 0, r}, {u, {r - v}}], 3];

unitTerm[center_] := <|"center" -> center, "alpha" -> 0., "weight" -> 1., "expXYZ" -> {0, 0, 0}|>;

(* the AO product a(r) b(r) as a list of {p, P, L, Hermite coefficients over tuvList[L]} *)
aoPair[ta_List, tb_List] := Module[{groups, l},
  l = Total[ta[[1]]["expXYZ"]] + Total[tb[[1]]["expXYZ"]];
  groups = GatherBy[Tuples[{ta, tb}], {#[[1]]["alpha"], #[[1]]["center"], #[[2]]["alpha"], #[[2]]["center"]} &];
  Map[Function[{g},
    Module[{a, b, al, be, p, pc, kab, coef},
      {a, b} = g[[1]];
      al = N[a["alpha"]]; be = N[b["alpha"]]; p = al + be;
      pc = (al N[a["center"]] + be N[b["center"]])/p;
      kab = Exp[-al be/p Total[(a["center"] - b["center"])^2]];
      coef = Total[Map[Function[{pr},
        Module[{x, y, z, ea = pr[[1]]["expXYZ"], eb = pr[[2]]["expXYZ"]},
          {x, y, z} = Table[
            e1d[ea[[k]], eb[[k]], p, pc[[k]] - a["center"][[k]], pc[[k]] - b["center"][[k]], If[k == 1, kab, 1.]][[
              ea[[k]] + 1, eb[[k]] + 1]], {k, 3}];
          pr[[1]]["weight"] pr[[2]]["weight"] Map[
            Function[{h}, If[h[[1]] <= ea[[1]] + eb[[1]] && h[[2]] <= ea[[2]] + eb[[2]] && h[[3]] <= ea[[3]] + eb[[3]],
              x[[h[[1]] + 1]] y[[h[[2]] + 1]] z[[h[[3]] + 1]], 0.]], tuvList[l]]
        ]], g]];
      {p, pc, l, coef}
    ]], groups]
];

tuvIndex[{t_, u_, v_}] := Module[{s = t + u + v, r = u + v}, s (s + 1) (s + 2)/6 + r (r + 1)/2 + v + 1];

sumTable[l1_, l2_] := sumTable[l1, l2] = Outer[tuvIndex[#1 + #2] &, tuvList[l1], tuvList[l2], 1];
signs[l_] := signs[l] = Map[(-1.)^Total[#] &, tuvList[l]];

coulomb[bra_List, ket_List] := Total[Flatten[Table[
  Module[{p, pc, l1, c1, q, qc, l2, c2, r, theta},
    {p, pc, l1, c1} = b; {q, qc, l2, c2} = k;
    theta = p q/(p + q);
    (* aimHermiteCoulombR0 returns (2 Pi / theta) R *)
    r = N[aimHermiteCoulombR0[l1 + l2, theta, N[pc - qc]]];
    (Pi/(p + q))^(3/2) c1 . (Map[r[[#]] &, sumTable[l1, l2], {1}] . (signs[l2] c2))
  ], {b, bra}, {k, ket}]]];

aimIntsInt1e[wfn_Association] := Module[{ao = wfn["aoTerms"], z = wfn["atomicZ"], xyz = wfn["atomXYZ"], n, s, t, v},
  n = Length[ao];
  s = t = v = ConstantArray[0., {n, n}];
  Do[
    Module[{pair = aoPair[ao[[m]], ao[[k]]], kin},
      s[[m, k]] = s[[k, m]] = Total[Map[(Pi/#[[1]])^(3/2) #[[4, 1]] &, pair]];
      v[[m, k]] = v[[k, m]] = Total[Flatten[Table[
        -N[z[[c]]] pp[[4]] . N[aimHermiteCoulombR0[pp[[3]], pp[[1]], N[pp[[2]] - xyz[[c]]]]],
        {pp, pair}, {c, Length[z]}]]];
      kin = Total[Flatten[Table[
        Module[{al = a["alpha"], be = b["alpha"], p, pc, ea = a["expXYZ"], eb = b["expXYZ"], s1, t1},
          p = al + be; pc = (al a["center"] + be b["center"])/p;
          {s1, t1} = Transpose[Table[
            Module[{tab, j = eb[[d]]},
              tab = e1d[ea[[d]], j + 2, p, pc[[d]] - a["center"][[d]], pc[[d]] - b["center"][[d]],
                Exp[-al be/p (a["center"][[d]] - b["center"][[d]])^2]][[ea[[d]] + 1]];
              {tab[[j + 1, 1]],
               be (2 j + 1) tab[[j + 1, 1]] - 2 be^2 tab[[j + 3, 1]] - If[j >= 2, j (j - 1)/2 tab[[j - 1, 1]], 0.]}
            ], {d, 3}]];
          a["weight"] b["weight"] (Pi/p)^(3/2) (t1[[1]] s1[[2]] s1[[3]] + s1[[1]] t1[[2]] s1[[3]] + s1[[1]] s1[[2]] t1[[3]])
        ], {a, ao[[m]]}, {b, ao[[k]]}]]];
      t[[m, k]] = t[[k, m]] = kin;
    ], {m, n}, {k, m, n}];
  <|"S" -> s, "T" -> t, "Vnuc" -> v|>
];

aimIntsERIElement[wfn_Association, {m_, n_, k_, l_}] := Module[{ao = wfn["aoTerms"]},
  coulomb[aoPair[ao[[m]], ao[[n]]], aoPair[ao[[k]], ao[[l]]]]
];

aimIntsERIDense[wfn_Association] := Module[{ao = wfn["aoTerms"], n, ij, pairs, e, val},
  n = Length[ao];
  ij = Flatten[Table[{m, k}, {m, n}, {k, m}], 1];
  pairs = Map[aoPair[ao[[#[[1]]]], ao[[#[[2]]]]] &, ij];
  e = ConstantArray[0., {n, n, n, n}];
  Do[
    val = coulomb[pairs[[a]], pairs[[b]]];
    Module[{m, q, r, s},
      {m, q} = ij[[a]]; {r, s} = ij[[b]];
      e[[m, q, r, s]] = e[[q, m, r, s]] = e[[m, q, s, r]] = e[[q, m, s, r]] = val;
      e[[r, s, m, q]] = e[[s, r, m, q]] = e[[r, s, q, m]] = e[[s, r, q, m]] = val;
    ], {a, Length[ij]}, {b, a}];
  e
];

aimIntsJK[eri_List, dms_List] := Module[{n = Length[eri], ex},
  ex = Transpose[eri, {1, 3, 2, 4}]; (* ex[[m, n, k, l]] = (m k | n l) *)
  <|"J" -> Map[Function[{d}, Table[Total[eri[[m, q]] d, 2], {m, n}, {q, n}]], dms],
    "K" -> Map[Function[{d}, Table[Total[ex[[m, q]] d, 2], {m, n}, {q, n}]], dms]|>
];

auxPairs[aux_Association] := Map[aoPair[#, {unitTerm[#[[1]]["center"]]}] &, aux["aoTerms"]];

aimInts2C[aux_Association] := Module[{p = auxPairs[aux], n, v},
  n = Length[p];
  v = ConstantArray[0., {n, n}];
  Do[v[[i, j]] = v[[j, i]] = coulomb[p[[i]], p[[j]]], {i, n}, {j, i}];
  v
];

aimInts3C[wfn_Association, aux_Association] := Module[{ao = wfn["aoTerms"], p = auxPairs[aux], n, t},
  n = Length[ao];
  t = ConstantArray[0., {n, n, Length[p]}];
  Do[
    Module[{pair = aoPair[ao[[m]], ao[[k]]]},
      t[[m, k]] = t[[k, m]] = Map[coulomb[pair, #] &, p]], {m, n}, {k, m}];
  t
];

aimIntsDensityFit[wfn_Association, aux_Association, lindep_?NumericQ] := Module[
  {v, t, na, scale, vs, d, used, piv = {}, lmat, best, b, n, diag, res, ao = wfn["aoTerms"]},
  v = aimInts2C[aux]; t = aimInts3C[wfn, aux];
  na = Length[v]; n = Length[ao];
  scale = 1/Sqrt[Diagonal[v]];
  vs = v KroneckerProduct[scale, scale];
  d = ConstantArray[1., na];
  used = ConstantArray[False, na];
  lmat = ConstantArray[0., {na, na}];
  While[Length[piv] < na,
    best = First[SortBy[Select[Range[na], ! used[[#]] &], -d[[#]] &]];
    If[! d[[best]] > lindep, Break[]];
    AppendTo[piv, best]; used[[best]] = True;
    Module[{r = Length[piv], root = Sqrt[d[[best]]]},
      lmat[[best, r]] = root;
      Do[If[! used[[p]],
        lmat[[p, r]] = (vs[[p, best]] - Take[lmat[[p]], r - 1] . Take[lmat[[best]], r - 1])/root;
        d[[p]] -= lmat[[p, r]]^2], {p, na}]
    ]
  ];
  b = Table[LinearSolve[lmat[[piv, 1 ;; Length[piv]]], (scale t[[m, k]])[[piv]]], {m, n}, {k, n}];
  diag = Table[aimIntsERIElement[wfn, {m, k, m, k}], {m, n}, {k, n}];
  res = diag - Map[# . # &, b, {2}];
  <|"B" -> b, "nFit" -> Length[piv], "residual" -> res|>
];

End[];
EndPackage[];
