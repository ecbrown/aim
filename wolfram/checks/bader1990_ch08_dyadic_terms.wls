#!/usr/bin/env wolframscript
(* Copyright (C) 2026 Eric Brown *)
(* bader1990_ch08_dyadic_terms.wls

   Term-by-term symbolic check of the dyadic expressions in R. F. W. Bader, Atoms in Molecules: A Quantum Theory
   (Oxford, 1990), chapter 8, section 8.4: the variation of the atomic Lagrangian integral under a translation
   (8.163)-(8.173) and under a scaling (8.186)-(8.192) of the coordinate of one electron.

   What is computed.
   - Two electrons in three dimensions. Psi(r1, r2, t) and its conjugate Psi*(r1, r2, t) are independent undefined
     functions, and the potential V(r1, r2) is an undefined function. Electron 1 carries the coordinate r that
     Bader integrates over the region; "nabla" is the gradient in r1 and "nabla_i" the gradient in r_i, so that the
     dyadic notation (nabla nabla_i Psic).nabla_i Psi of (8.167) is exercised with i = 1 and i = 2.
   - The number of electrons N is a free symbol (nn). The integration over the other electrons, written dtau' in the
     text, is never carried out: every density is an integrand in dtau', and rho, J and the stress tensor
     carry the weight N that the text gives them, rho = N int dtau' Psi* Psi.
   - The left side of each equation is computed independently: the Lagrangian density (8.100) is evaluated on the
     varied state, Psi_eps(r) = Psi(r - eps) for (8.163) and Psi_eps(r) = Psi(zeta r), zeta = 1 + eps for (8.186),
     and differentiated with respect to eps. The potential is not varied. The right side is typed as printed on the
     page images (pp. 394-395 and 398-400 of the book), not from the OCR text.
   - "On shell" means that every time derivative is replaced by the Schroedinger equation, i hbar dPsi/dt = H Psi
     and -i hbar dPsi*/dt = H Psi*, with H = -(hbar^2/2m) sum_i nabla_i^2 + V; each identity is then a test that a
     difference expands to zero.

   Integration by parts. A surface integral over the boundary of the region, written with a normal n, stands for the
   divergence theorem. For each such term the check states the vector field F whose divergence is meant, verifies
   that the integrand equals div F plus remainders, and uses the divergence theorem only for the divergence in r1
   (a theorem, not tested here). A divergence in r_i with i >= 2 integrates to zero over dtau' when Psi and its
   first derivatives decay: that is the only physical assumption, and it is printed where it is used.

   Output. One line per equation: PASS if the equation as printed holds, FAIL if it does not. After a FAIL the corrected
   form that does hold is tested and printed. The nature of each failure is named: "N bookkeeping" (a missing or
   misplaced factor N or 1/N) or "coefficient" (a wrong number). Negative controls perturb a coefficient and must be
   rejected. Exit status 0 means that the script ran and the controls behaved; it does not mean that every printed
   equation passed.

   Run (four license seats are shared, so use the guard):
     wolfram/run_seat_guarded_wolfram.sh /usr/local/bin/wolfram wolfram/checks/bader1990_ch08_dyadic_terms.wls *)

(* ------------------------------------------------------------------------------------------------------------ *)
(* bookkeeping                                                                                                   *)
(* ------------------------------------------------------------------------------------------------------------ *)

results = {};
controlsOK = True;

record[label_String, status_String, note_String] := (
  AppendTo[results, {label, status, note}];
  Print[status <> "  " <> label <> "  " <> note]);

zeroQ[e_] := TrueQ[Expand[e] === 0];
allZeroQ[l_List] := AllTrue[Flatten[l], zeroQ];

verdict[label_String, ok_, note_String] := record[label, If[TrueQ[ok], "PASS", "FAIL"], note];

(* a negative control: the perturbed identity must be rejected *)
control[label_String, rejected_] := (
  If[TrueQ[rejected],
    record[label, "PASS", "negative control: the perturbed identity is rejected"],
    controlsOK = False;
    record[label, "FAIL", "negative control: the perturbed identity was accepted"]]);

(* ------------------------------------------------------------------------------------------------------------ *)
(* two electrons, one generic time-dependent state                                                               *)
(* ------------------------------------------------------------------------------------------------------------ *)

r1 = {x1, y1, z1}; r2 = {x2, y2, z2}; rr = {r1, r2};
P  = psi[x1, y1, z1, x2, y2, z2, t];     (* Psi  *)
Pc = psic[x1, y1, z1, x2, y2, z2, t];    (* Psic *)
Vv = Vp[x1, y1, z1, x2, y2, z2];         (* V, real and multiplicative *)

grad[i_, f_] := D[f, #] & /@ rr[[i]];
lap[i_, f_] := Total[D[f, {#, 2}] & /@ rr[[i]]];
div[i_, w_List] := Total[MapThread[D, {w, rr[[i]]}]];

(* the Schroedinger equation as a rule for every first time derivative of Psi and of Psic *)
ham[f_] := -(hbar^2/(2 mm)) (lap[1, f] + lap[2, f]) + Vv f;
pdotOn  = (-I/hbar) ham[P];
pcdotOn = (I/hbar) ham[Pc];
timeRules = {
  Derivative[a1_, a2_, a3_, a4_, a5_, a6_, 1][psi][x1, y1, z1, x2, y2, z2, t] :>
    D[pdotOn, {x1, a1}, {y1, a2}, {z1, a3}, {x2, a4}, {y2, a5}, {z2, a6}],
  Derivative[a1_, a2_, a3_, a4_, a5_, a6_, 1][psic][x1, y1, z1, x2, y2, z2, t] :>
    D[pcdotOn, {x1, a1}, {y1, a2}, {z1, a3}, {x2, a4}, {y2, a5}, {z2, a6}]};
onShell[e_] := e /. timeRules;

(* complex conjugation of an expression built from Psi, Psic and explicit I *)
conj[e_] := (e /. {psi -> psic, psic -> psi}) /. Complex[a_, b_] :> Complex[a, -b];

(* the Lagrangian density (8.100) of a state Pe and its conjugate Pce, written for N = 2 *)
lagOf[Pe_, Pce_] := (I hbar/2) (Pce D[Pe, t] - D[Pce, t] Pe) -
   (hbar^2/(2 mm)) Sum[grad[i, Pce] . grad[i, Pe], {i, 2}] - Vv Pce Pe;

rhoInt = nn Pc P;                          (* integrand of rho = N int dtau' Psic Psi *)
pd  = D[P, t];  pcd = D[Pc, t];            (* Psi-dot and Psic-dot, kept generic until on shell *)

(* ---- the dyadic notation of (8.167) ---- *)
(* (nabla nabla_i A).nabla_i B, component k: sum_j (d^2 A / d r_k d r_j^(i)) (d B / d r_j^(i)) *)
dyad[i_, A_, B_] := Table[Sum[D[A, r1[[k]], rr[[i, j]]] D[B, rr[[i, j]]], {j, 3}], {k, 3}];

(* F_{i,j}^{(k)} = (d_j^(i) Psi)(d_k Psic) + (d_j^(i) Psic)(d_k Psi): the vector field whose i-th divergence appears *)
Fv[i_, k_] := Table[D[P, rr[[i, j]]] D[Pc, r1[[k]]] + D[Pc, rr[[i, j]]] D[P, r1[[k]]], {j, 3}];

(* the printed integrand of (8.166), component k, with the weight of the text:
   (1/2) i hbar ((nabla Psic) Psid + Psic nabla Psid - (nabla Psicd) Psi - Psicd nabla Psi)
   - (hbar^2/2m) sum_i ((nabla nabla_i Psic).nabla_i Psi + (nabla nabla_i Psi).nabla_i Psic)
   - V ((nabla Psic) Psi + Psic nabla Psi) *)
bracket166 = Table[
   (I hbar/2) (D[Pc, r1[[k]]] pd + Pc D[pd, r1[[k]]] - D[pcd, r1[[k]]] P - pcd D[P, r1[[k]]])
   - (hbar^2/(2 mm)) Sum[dyad[i, Pc, P][[k]] + dyad[i, P, Pc][[k]], {i, 2}]
   - Vv (D[Pc, r1[[k]]] P + Pc D[P, r1[[k]]]), {k, 3}];

(* ------------------------------------------------------------------------------------------------------------ *)
Print["Checks of Bader (1990), chapter 8, section 8.4. Two electrons in three dimensions; N = nn is symbolic."];
Print["Divergences in r_i, i >= 2, are dropped under the assumption that Psi and its first derivatives decay."];
Print[""];

(* ---- (8.167) and (8.168) ---- *)

ok167 = allZeroQ[Table[
   D[grad[i, Pc] . grad[i, P], r1[[k]]] - (dyad[i, Pc, P][[k]] + dyad[i, P, Pc][[k]]), {i, 2}, {k, 3}]];
verdict["(8.167)", ok167,
  "component form sum_j d_k d_j^(i) Psi* d_j^(i) Psi; the two dyadic terms of (8.166) are the product rule of d_k on nabla_i Psi*.nabla_i Psi (i = 1, 2)"];

ok168 = allZeroQ[Table[
   dyad[i, Pc, P][[k]] - (div[i, Table[D[P, rr[[i, j]]] D[Pc, r1[[k]]], {j, 3}]] - D[Pc, r1[[k]]] lap[i, P]),
   {i, 2}, {k, 3}]];
verdict["(8.168)", ok168,
  "(nabla nabla_i Psi*).nabla_i Psi = nabla_i.(nabla_i Psi nabla Psi*) - nabla Psi* nabla_i^2 Psi (i = 1, 2, all components)"];

control["(8.168) control",
  !zeroQ[dyad[1, Pc, P][[1]] - (div[1, Table[D[P, rr[[1, j]]] D[Pc, r1[[1]]], {j, 3}]] + D[Pc, r1[[1]]] lap[1, P])]];

(* ---- (8.166): translation, Psi_eps(r) = Psi(r - eps) ---- *)

unit[k_] := Table[KroneckerDelta[k, j], {j, 3}];
Ptr[k_]  := psi[x1 - lam unit[k][[1]], y1 - lam unit[k][[2]], z1 - lam unit[k][[3]], x2, y2, z2, t];
Pctr[k_] := psic[x1 - lam unit[k][[1]], y1 - lam unit[k][[2]], z1 - lam unit[k][[3]], x2, y2, z2, t];
lhs166[k_] := (D[lagOf[Ptr[k], Pctr[k]], lam] /. lam -> 0);

ok166bulk = allZeroQ[Table[lhs166[k] + bracket166[[k]], {k, 3}]];
verdict["(8.166) bulk", ok166bulk,
  "d/d eps of L[Psi_eps] at eps = 0, computed from (8.100), equals minus the printed bracket (all three components)"];

(* the printed bracket with the kinetic coefficient doubled must be rejected *)
kin[k_] := (hbar^2/(2 mm)) Sum[dyad[i, Pc, P][[k]] + dyad[i, P, Pc][[k]], {i, 2}];
control["(8.166) control", !allZeroQ[Table[lhs166[k] + (bracket166[[k]] - kin[k]), {k, 3}]]];

(* the value of the density on shell: (8.104)-(8.105), and its one-electron reduction (8.106)-(8.107) *)
lagOn = onShell[lagOf[P, Pc]];
ok104 = zeroQ[lagOn + (hbar^2/(4 mm)) Sum[lap[i, Pc P], {i, 2}]];
verdict["(8.104)-(8.105)", ok104,
  "on shell L = -(hbar^2/4m) sum_i nabla_i^2 (Psi* Psi)"];

surfaceDensity = -(hbar^2/(4 mm nn)) lap[1, rhoInt];     (* the printed coefficient of (8.166): -(hbar^2/4 m N) nabla^2 rho *)
ok107 = zeroQ[lagOn - (surfaceDensity + div[2, -(hbar^2/(4 mm)) grad[2, Pc P]])];
verdict["(8.107) and the last term of (8.166)", ok107,
  "L on shell = -(hbar^2/4mN) nabla^2 rho_integrand + div_2(...); the surface term of (8.166) is L times the shift eps.n, N cancels"];

(* (8.166) after (8.168), the Schroedinger equation and its conjugate: the second display *)
rewritten[k_] := (I hbar/2) (pcd D[P, r1[[k]]] + Pc D[pd, r1[[k]]] - D[pcd, r1[[k]]] P - D[Pc, r1[[k]]] pd) -
   (hbar^2/(2 mm)) Sum[div[i, Fv[i, k]], {i, 2}];
ok166b = allZeroQ[Table[onShell[bracket166[[k]] - rewritten[k]], {k, 3}]];
verdict["(8.166) second display", ok166b,
  "on shell, bracket = (1/2) i hbar (Psid* nabla Psi + Psi* nabla Psid - (nabla Psid*) Psi - (nabla Psi*) Psid) - (hbar^2/2m) sum_i nabla_i.{...}; the i = 1 divergence is the surface term +(hbar^2/2m) {nabla Psi* nabla Psi + nabla Psi nabla Psi*}.n; i = 2 is dropped (decay)"];

(* ---- (8.169): the current J ---- *)
Jint[k_] := (nn hbar/(2 mm I)) (Pc D[P, r1[[k]]] - P D[Pc, r1[[k]]]);   (* integrand of J, (8.140) with F = 1 *)
(* sign convention: (m/N) dJ/dt = -(1/2) i hbar (Psicd nabla Psi + Psic nabla Psid - (nabla Psicd) Psi - (nabla Psic) Psid) *)
ok169a = allZeroQ[Table[(mm/nn) D[Jint[k], t]
     + (I hbar/2) (pcd D[P, r1[[k]]] + Pc D[pd, r1[[k]]] - D[pcd, r1[[k]]] P - D[Pc, r1[[k]]] pd), {k, 3}]];
verdict["(8.169) first term", ok169a,
  "(m/N) dJ/dt = -(1/2) i hbar (Psid* nabla Psi + Psi* nabla Psid - (nabla Psid*) Psi - (nabla Psi*) Psid), J = (N hbar/2mi) int dtau' (Psi* nabla Psi - Psi nabla Psi*)"];

ok169 = allZeroQ[Table[onShell[-bracket166[[k]] - ((mm/nn) D[Jint[k], t] + (hbar^2/(2 mm)) Sum[div[i, Fv[i, k]], {i, 2}])], {k, 3}]];
verdict["(8.169)", ok169 && ok107,
  "eps.grad_eps L = eps.{(m/N) dJ/dt + (hbar^2/2m) div_1{...}} + L eps.n with the surface term -(hbar^2/4mN) nabla^2 rho n; the three printed terms are the J term, the kinetic surface term and the Laplacian term"];

(* ---- (8.170) and (8.171): the constraint for a translation ---- *)
hessBr[k_, j_] := D[Pc, r1[[k]], r1[[j]]] P + D[Pc, r1[[k]]] D[P, r1[[j]]] + D[P, r1[[k]]] D[Pc, r1[[j]]] + Pc D[P, r1[[k]], r1[[j]]];
okHess = allZeroQ[Table[D[rhoInt, r1[[k]], r1[[j]]] - nn hessBr[k, j], {k, 3}, {j, 3}]];

(* eps.(hbar^2/4m) grad_eps of the net flux integral of the varied state over the region shifted by eps:
   the volume part d/d eps of nabla^2 rho_eps, plus the moving surface eps.n nabla^2 rho in volume form *)
direct171[k_] := (hbar^2/(4 mm)) ((D[lap[1, nn Pctr[k] Ptr[k]], lam] /. lam -> 0) + D[lap[1, rhoInt], r1[[k]]]);
printed171[k_] := -(hbar^2/(4 mm)) Sum[D[nn hessBr[k, j], r1[[j]]], {j, 3}] + (hbar^2/(4 mm)) D[lap[1, rhoInt], r1[[k]]];
ok171 = okHess && allZeroQ[Table[direct171[k] - printed171[k], {k, 3}]] && allZeroQ[Table[printed171[k], {k, 3}]];
verdict["(8.170)-(8.171)", ok171,
  "printed constraint, written as a volume integrand, equals the derivative of the net flux of the translated state over the translated region, and both vanish identically (for every closed surface)"];

(* ---- (8.172) and (8.173): the stress tensor, and the multiplier of the constraint ---- *)
S169[k_, j_] := (hbar^2/(2 mm)) (D[P, r1[[j]]] D[Pc, r1[[k]]] + D[Pc, r1[[j]]] D[P, r1[[k]]]) - (hbar^2/(4 mm nn)) KroneckerDelta[k, j] lap[1, rhoInt];
S171[k_, j_] := -(hbar^2/(4 mm)) nn hessBr[k, j] + (hbar^2/(4 mm)) KroneckerDelta[k, j] lap[1, rhoInt];
sigmaInt[k_, j_] := (nn hbar^2/(4 mm)) (D[Pc, r1[[k]], r1[[j]]] P + Pc D[P, r1[[k]], r1[[j]]] - D[Pc, r1[[k]]] D[P, r1[[j]]] - D[P, r1[[k]]] D[Pc, r1[[j]]]);
tensorEqs[c_] := Flatten[Table[Expand[S169[k, j] + c S171[k, j] + sigmaInt[k, j]/nn], {k, 3}, {j, 3}]];
(* the combination is linear in the multiplier, so it is unique when the constraint tensor S171 is not zero *)
okMultiplier = !allZeroQ[Table[S171[k, j], {k, 3}, {j, 3}]];
verdict["(8.172)-(8.173), (8.171) added to (8.169) with multiplier 1/N", allZeroQ[tensorEqs[1/nn]] && okMultiplier,
  "(8.169) + (1/N)(8.171) = (1/N){m int dJ/dt - closed integral of sigma.n}, sigma = (N hbar^2/4m){nabla(nabla Psi*)Psi + Psi* nabla(nabla Psi) - nabla Psi* nabla Psi - nabla Psi nabla Psi*}; the multiplier 1/N is the only one that cancels the nabla^2 rho n terms"];
verdict["(8.172) with (8.171) added unscaled", allZeroQ[tensorEqs[1]],
  "N bookkeeping: (8.171) as printed carries the weight N and (8.169) does not; the sum is (8.172) only for N = 1 (the constraint may be rescaled, it is zero)"];

(* ---- (8.186)-(8.188): scaling, Psi_eps(r) = Psi(zeta r), zeta = 1 + eps ---- *)

Psc  = psi[(1 + eps) x1, (1 + eps) y1, (1 + eps) z1, x2, y2, z2, t];
Pcsc = psic[(1 + eps) x1, (1 + eps) y1, (1 + eps) z1, x2, y2, z2, t];
lhs187 = (D[lagOf[Psc, Pcsc], eps] /. eps -> 0);

(* (8.187) as printed: r.[the bracket of (8.166) with the plus sign] + (-hbar^2/2m) nabla Psic.nabla Psi *)
printed187[c_] := r1 . bracket166 + c grad[1, Pc] . grad[1, P];
res187 = Expand[lhs187 - printed187[-hbar^2/(2 mm)]];
residualIsPredicted = zeroQ[res187 + (hbar^2/(2 mm)) grad[1, Pc] . grad[1, P]];
verdict["(8.187) as printed", zeroQ[res187],
  "coefficient: the last term is printed (-hbar^2/2m) nabla Psi*.nabla Psi; direct differentiation of (8.100) leaves " <>
    If[residualIsPredicted, "the difference -(hbar^2/2m) nabla Psi*.nabla Psi, so the printed coefficient is half of the one required", "an unexplained difference"]];
verdict["(8.187) corrected", zeroQ[lhs187 - printed187[-hbar^2/mm]] && residualIsPredicted,
  "with (-hbar^2/m) nabla Psi*.nabla Psi, equivalently (-hbar^2/2m)(nabla Psi*.nabla Psi + nabla Psi.nabla Psi*), the direct derivative is reproduced: nabla_1 of r.nabla Psi gives nabla Psi + r.nabla nabla Psi in each of the two factors"];

control["(8.187) control", !zeroQ[lhs187 - printed187[-hbar^2/(4 mm)]]];

(* (8.159)-(8.162) and (8.186): the normalized scaling zeta^(3/2) Psi(zeta r). The text drops the constant 3/2 (p. 398).
   The factor adds three times the density, 3 L; on shell 3 L = -(3 hbar^2/4m) sum_i nabla_i^2 (Psic Psi), a net flux. *)
Psn  = (1 + eps)^(3/2) Psc;
Pcsn = (1 + eps)^(3/2) Pcsc;
lhs187n = (D[lagOf[Psn, Pcsn], eps] /. eps -> 0);
verdict["(8.186) the dropped factor zeta^(3/2)", zeroQ[lhs187n - lhs187 - 3 lagOf[P, Pc]],
  "d/d eps of L[zeta^(3/2) Psi(zeta r)] is the derivative for Psi(zeta r) plus 3 L; on shell 3 L integrates over dtau' to -(3 hbar^2/4mN) nabla^2 rho, a net flux, so the constant term may be dropped only for a region of zero net flux"];

(* (8.188): the identities used are (8.168), the Schroedinger equation and
   nabla_i.(nabla_i Psic nabla Psi).r = nabla_i.[(nabla_i Psic nabla Psi).r] - (nabla_i Psic nabla Psi).nabla_i r *)
Gv[i_] := Table[Sum[r1[[k]] Fv[i, k][[j]], {k, 3}], {j, 3}];
rewritten188 = -(mm/nn) (r1 . Table[D[Jint[k], t], {k, 3}]) - (hbar^2/(2 mm)) Sum[div[i, Gv[i]], {i, 2}];
ok188 = zeroQ[onShell[printed187[-hbar^2/mm] - rewritten188]];
verdict["(8.188) from the corrected (8.187)", ok188,
  "bulk = -(m/N) r.dJ/dt - (hbar^2/2m) div_1{r.[nabla Psi* nabla Psi + nabla Psi nabla Psi*]}; the surface motion adds +(hbar^2/4mN) nabla^2 rho r.n; i = 2 dropped (decay)"];
res188 = Expand[onShell[printed187[-hbar^2/(2 mm)] - rewritten188]];
res188Predicted = zeroQ[res188 - (hbar^2/(2 mm)) grad[1, Pc] . grad[1, P]];
verdict["(8.188) from (8.187) as printed", zeroQ[res188],
  "coefficient: the printed (8.187) leaves " <> If[res188Predicted, "+(hbar^2/2m) nabla Psi*.nabla Psi", "an unexplained term"] <> " that (8.188) does not contain"];

(* ---- (8.189): the constraint for the scaling generator ---- *)
rhoSc = nn Pcsc Psc;
trueConstraint = (D[lap[1, rhoSc], eps] /. eps -> 0) - div[1, r1 lap[1, rhoInt]];     (* d/d eps of nabla^2 rho_eps, and the surface motion -eps r.n *)
hessR = Table[Sum[r1[[k]] D[rhoInt, r1[[k]], r1[[j]]], {k, 3}], {j, 3}];             (* N r.[...] as a vector in the index j *)
printed189[wFirst_] := wFirst div[1, hessR]/nn + lap[1, rhoInt] - div[1, r1 lap[1, rhoInt]];
(* wFirst = N reproduces the book's first term with its weight restored; wFirst = 1 is the text as printed *)
verdict["(8.189) with the weight N on the first term", zeroQ[printed189[nn] - trueConstraint],
  "N bookkeeping: with N restored the printed bracket equals the derivative of the net flux integral of the scaled state over the scaled region"];
verdict["(8.189) as printed", zeroQ[printed189[1] - trueConstraint],
  "N bookkeeping: the first term of the printed bracket lacks the weight N that rho carries in the other two terms (it is a surface integral of dtau' integrands)"];
verdict["(8.189) value", zeroQ[trueConstraint + lap[1, rhoInt]],
  "the constraint variation equals minus the net flux integrand, -nabla^2 rho: it vanishes for the scaling family exactly when the net flux of the region vanishes, not identically"];

(* ---- (8.190) and (8.191) ---- *)
S188[k_, j_] := -(hbar^2/(2 mm)) (D[P, r1[[j]]] D[Pc, r1[[k]]] + D[Pc, r1[[j]]] D[P, r1[[k]]]) + (hbar^2/(4 mm nn)) KroneckerDelta[k, j] lap[1, rhoInt];
S189[k_, j_] := (hbar^2/(4 mm)) (nn hessBr[k, j] - KroneckerDelta[k, j] lap[1, rhoInt]);
tensor190[c_] := Flatten[Table[Expand[S188[k, j] + c S189[k, j] - sigmaInt[k, j]/nn], {k, 3}, {j, 3}]];
okMultiplier190 = !allZeroQ[Table[S189[k, j], {k, 3}, {j, 3}]];
verdict["(8.190) with the constraint multiplied by 1/N", allZeroQ[tensor190[1/nn]] && okMultiplier190,
  "N d/d eps L = -m int r.dJ/dt + closed integral of r.sigma.n + (hbar^2/4m) int nabla^2 rho: the surface terms combine into r.sigma.n; the multiplier 1/N is the only one that cancels the nabla^2 rho r.n terms; the volume term (hbar^2/4m) int nabla^2 rho is the constraint's"];
verdict["(8.190) as printed", allZeroQ[tensor190[1]],
  "N bookkeeping: the printed right side has the weight 1/N on the first term only; with the left side N d/d eps L the three terms agree"];

(* (8.191): the commutator *)
rp[f_] := -I hbar (r1 . grad[1, f]);                 (* r.p acting on electron 1 *)
hop[f_] := -(hbar^2/(2 mm)) (lap[1, f] + lap[2, f]) + Vv f;
comm[f_] := hop[rp[f]] - rp[hop[f]];
xcomm = Pc (I/hbar) comm[P];
ok191a = zeroQ[xcomm - (2 Pc (-(hbar^2/(2 mm)) lap[1, P]) + Pc (-(r1 . grad[1, Vv])) P)];
Kint = -(nn hbar^2/(4 mm)) (Pc lap[1, P] + P lap[1, Pc]);        (* K(r), (5.48)-(5.49), weight N *)
Vbint = nn (-(r1 . grad[1, Vv])) Pc P;                            (* V_b density (6.19), (8.192), weight N *)
ok191b = zeroQ[nn (-1/2) (xcomm + conj[xcomm]) - (-2 Kint - Vbint)];
verdict["(8.191)", ok191a && ok191b,
  "<(i/hbar)[H, r.p]> = 2<Psi*, -(hbar^2/2m) nabla^2 Psi> + <Psi*, -r.nabla V Psi>, hence N d/d eps L = -2 T_K - V_b with the weight N on both"];
verdict["(8.192) as printed", zeroQ[(-(r1 . grad[1, Vv])) Pc P - Vbint],
  "N bookkeeping: V_b is printed without the weight N, which (6.19), the K-form of T_K and (8.191) carry"];

(* ------------------------------------------------------------------------------------------------------------ *)
(* one electron: the same chain closes exactly, with nothing dropped, in the virial theorem                       *)
(* ------------------------------------------------------------------------------------------------------------ *)

ra = {xa, ya, za};
Ph = phi[xa, ya, za, t];  Phc = phic[xa, ya, za, t];  Va = Vq[xa, ya, za];
gradA[f_] := D[f, #] & /@ ra;
lapA[f_] := Total[D[f, {#, 2}] & /@ ra];
divA[w_List] := Total[MapThread[D, {w, ra}]];
hamA[f_] := -(hbar^2/(2 mm)) lapA[f] + Va f;
timeRulesA = {
  Derivative[a1_, a2_, a3_, 1][phi][xa, ya, za, t] :> D[(-I/hbar) hamA[Ph], {xa, a1}, {ya, a2}, {za, a3}],
  Derivative[a1_, a2_, a3_, 1][phic][xa, ya, za, t] :> D[(I/hbar) hamA[Phc], {xa, a1}, {ya, a2}, {za, a3}]};
JA = (hbar/(2 mm I)) (Phc gradA[Ph] - Ph gradA[Phc]);
sigmaA = Table[(hbar^2/(4 mm)) (D[Phc, ra[[k]], ra[[j]]] Ph + Phc D[Ph, ra[[k]], ra[[j]]]
     - D[Phc, ra[[k]]] D[Ph, ra[[j]]] - D[Ph, ra[[k]]] D[Phc, ra[[j]]]), {k, 3}, {j, 3}];
KA = -(hbar^2/(4 mm)) (Phc lapA[Ph] + Ph lapA[Phc]);
VbA = (-(ra . gradA[Va])) Phc Ph;
virialLHS = -2 KA - VbA;
virialRHS = -mm (ra . (D[JA, t])) + divA[Table[Sum[ra[[k]] sigmaA[[k, j]], {k, 3}], {j, 3}]] + (hbar^2/(4 mm)) lapA[Phc Ph];
okVirial = zeroQ[(virialLHS - virialRHS) /. timeRulesA];
verdict["(8.190)=(8.191), virial theorem of a region (one electron)", okVirial,
  "-2 K - V_b = -m r.dJ/dt + div(r.sigma) + (hbar^2/4m) nabla^2 rho at every point, on shell: the unnumbered equation of p. 400; -2 T_K = V_b + V_s + V_pdot + (hbar^2/4m) int_Omega nabla^2 rho for every region"];
control["virial control", !zeroQ[(virialLHS - (virialRHS - (hbar^2/(4 mm)) lapA[Phc Ph])) /. timeRulesA]];

(* (8.179): the differential force law, which fixes the sign and weight of J and of sigma together *)
okForce = allZeroQ[Table[(mm D[JA[[k]], t] - Sum[D[sigmaA[[k, j]], ra[[j]]], {j, 3}] + Phc Ph D[Va, ra[[k]]]) /. timeRulesA, {k, 3}]];
verdict["(8.179) differential force law (one electron)", okForce,
  "m dJ/dt - div sigma = -rho nabla V at every point, on shell, with J and sigma as printed in (8.140) and (8.173)"];

(* ------------------------------------------------------------------------------------------------------------ *)
Print[""];
Print["Table (one line per check; FAIL means the equation as printed does not hold, see the note above):"];
Scan[Print[StringPadRight[#[[1]], 80], #[[2]]] &, results];
Print[""];
npass = Count[results, {_, "PASS", _}]; nfail = Count[results, {_, "FAIL", _}];
Print["Summary: ", npass, " PASS, ", nfail, " FAIL (a FAIL is a finding about the printed equation; the corrected form is the line after it)."];
Print["Negative controls: ", If[controlsOK, "all rejected the perturbed identities", "AT LEAST ONE WAS ACCEPTED"]];
Exit[If[controlsOK, 0, 2]];
