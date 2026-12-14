(* Copyright (C) 2026 Eric Brown *)
(* Checks of two identities in the Lovelock/dyadic derivation (concordance/lovelock-dyadic-selector.md).
   Run through the seat guard: wolfram/run_seat_guarded_wolfram.sh <kernel> this-file <root>
   1. Lemma 4.2: the closed form of the Weingarten dyadic W at a BCP, as pasted and as corrected.
   2. Lemma 3.3: inc(phi I) = (laplacian phi) I - Hessian phi  (Beltrami incompatibility of a scalar multiple of I). *)

(* 1. Sylvester equation  l W - H W - W H = -T  on a 2D plane, H and T symmetric 2x2 *)
H = {{h1, h2}, {h2, h3}}; T = {{t1, t2}, {t2, t3}};
tau = Tr[H]; del = Det[H];
numPasted = (l (l - 2 tau) + 2 del) T + (l - 2 tau) (H.T + T.H) + 2 H.T.H;
denPasted = (l - 2 tau) (l^2 - 2 l tau + 4 del);
numFixed = (l^2 - 3 tau l + 2 tau^2 + 2 del) T + (l - 2 tau) (H.T + T.H) + 2 H.T.H;
denFixed = (l - tau) (l^2 - 2 l tau + 4 del);
resid[W_] := Flatten[Simplify[l W - H.W - W.H + T]];
zeroQ[v_] := AllTrue[v, PossibleZeroQ];
Print["pasted closed form residual zero: ", zeroQ[resid[-numPasted/denPasted]]];
Print["corrected closed form residual zero: ", zeroQ[resid[-numFixed/denFixed]]];

(* 2. Beltrami incompatibility of phi I in R^3 *)
vars = {x, y, z}; phi = Function[{x, y, z}, f[x, y, z]];
ph = f[x, y, z];
lap[u_] := Sum[D[u, {v, 2}], {v, vars}];
Phi = ph IdentityMatrix[3];
divPhi = Table[Sum[D[Phi[[i, j]], vars[[j]]], {j, 3}], {i, 3}];
gradDiv = Table[D[divPhi[[j]], vars[[i]]], {i, 3}, {j, 3}];
symm[M_] := (M + Transpose[M])/2;
trPhi = Tr[Phi];
ddiv = Sum[D[divPhi[[i]], vars[[i]]], {i, 3}];
inc = -Map[lap, Phi, {2}] + 2 symm[gradDiv] - Table[D[trPhi, vars[[i]], vars[[j]]], {i, 3}, {j, 3}] +
   (lap[trPhi] - ddiv) IdentityMatrix[3];
hess = Table[D[ph, vars[[i]], vars[[j]]], {i, 3}, {j, 3}];
Print["inc(phi I) = lap(phi) I - Hessian(phi): ", Simplify[inc - (lap[ph] IdentityMatrix[3] - hess)] === ConstantArray[0, {3, 3}]];

(* 3. The Beltrami identity in four Lorentzian dimensions, for both signature conventions: the project's (+,-,-,-) and the
      opposite (-,+,+,+), in lowered components:
      inc(phi eta)_{mn} = -(d-2) (d_m d_n phi - (box phi) eta_{mn}) with d = 4, its divergence vanishes, and the trace of
      (dd s - box s eta) is -3 box s. *)
Clear[f];
X = {t, x, y, z};
Do[
  eta = DiagonalMatrix[sig]; etaInv = Inverse[eta];
  phi4 = f[t, x, y, z];
  box[u_] := Sum[etaInv[[a, b]] D[u, X[[a]], X[[b]]], {a, 4}, {b, 4}];
  Phi4 = phi4 eta;
  w4 = Table[Sum[etaInv[[a, b]] D[Phi4[[b, n]], X[[a]]], {a, 4}, {b, 4}], {n, 4}];
  trPhi4 = Sum[etaInv[[a, b]] Phi4[[a, b]], {a, 4}, {b, 4}];
  divw4 = Sum[etaInv[[a, b]] D[w4[[b]], X[[a]]], {a, 4}, {b, 4}];
  inc4 = Table[-box[Phi4[[m, n]]] + D[w4[[n]], X[[m]]] + D[w4[[m]], X[[n]]] - D[trPhi4, X[[m]], X[[n]]] +
       (box[trPhi4] - divw4) eta[[m, n]], {m, 4}, {n, 4}];
  claim4 = Table[-2 (D[phi4, X[[m]], X[[n]]] - box[phi4] eta[[m, n]]), {m, 4}, {n, 4}];
  Print["signature ", sig, ": inc(phi eta) = -2(dd phi - box phi eta): ", Simplify[inc4 - claim4] === ConstantArray[0, {4, 4}]];
  divInc = Table[Sum[etaInv[[a, b]] D[inc4[[b, n]], X[[a]]], {a, 4}, {b, 4}], {n, 4}];
  Print["signature ", sig, ": divergence of inc(phi eta) vanishes identically: ", Simplify[divInc] === ConstantArray[0, 4]];
  trShift = Sum[etaInv[[a, b]] (D[phi4, X[[a]], X[[b]]] - box[phi4] eta[[a, b]]), {a, 4}, {b, 4}];
  Print["signature ", sig, ": trace of (dd s - box s eta) equals -3 box s: ", Simplify[trShift + 3 box[phi4]] === 0],
  {sig, {{1, -1, -1, -1}, {-1, 1, 1, 1}}}];

(* 4. Hydrogen 1s (hbar = m = 1): regional kinetic energies of {r > R} in the gradient and the Laplacian forms.
      psi = Exp[-r]/Sqrt[Pi], G = |grad psi|^2/2, K = -psi lap(psi)/2 = -(psi^2/2)(1 - 2/r). *)
Clear[r, R]; psi = Exp[-r]/Sqrt[Pi];
gG = (1/2) D[psi, r]^2; kK = -(1/2) psi (D[psi, {r, 2}] + (2/r) D[psi, r]);
TG = Integrate[4 Pi r^2 gG, {r, R, Infinity}, Assumptions -> R > 0];
TK = Integrate[4 Pi r^2 kK, {r, R, Infinity}, Assumptions -> R > 0];
Print["T_G(R) = (1/2) E^(-2R) (2R^2+2R+1): ", Simplify[TG - (1/2) Exp[-2 R] (2 R^2 + 2 R + 1)] === 0];
Print["T_K(R) = -E^(-2R) (R^2-R-1/2): ", Simplify[TK + Exp[-2 R] (R^2 - R - 1/2)] === 0];
Print["T_K - T_G = -2 R^2 E^(-2R) = -(1/4) surface integral of grad(rho).n: ", Simplify[TK - TG + 2 R^2 Exp[-2 R]] === 0];
Print["T_K(R) < 0 exactly for R > (1+Sqrt[3])/2: ", Reduce[(R^2 - R - 1/2 > 0) && R > 0, R] === (R > (1 + Sqrt[3])/2) // TrueQ];
Print["T_G(R) > 0 for all R >= 0: ", Reduce[(2 R^2 + 2 R + 1 <= 0) && R >= 0, R] === False];
