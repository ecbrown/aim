/- Copyright (C) 2026 Eric Brown -/
/-
Lengyel's Point-Based 3D RGA (G_{3,0,1}), Cl_{4,4} subalgebra generators, and 0D Dual Numbers G_{0,0,1} (A1).

Formalizes:
1. Homogeneous 3D RGA primitives (`Point4`, `Line6`, `Plane4`), `join_pp` antisymmetry and Plücker orthogonality
   `dot v m = 0`, `join_lp` three-point plane incidence, and `meet_lp` plane and line incidence under the
   Plücker condition.
2. Concrete `Cl_{4,4}` generators (`gVec`) in Mathlib's `CliffordAlgebra`, proving `e_k = g_k g_0` satisfy
   `e_k^2 = +1` and `e_k e_j = -e_j e_k`, and the null vector `e_o = (g_4 + g_5)/2` satisfies `e_o^2 = 0`
   and `(e_o g_0)^2 = 0`.
3. `0D` dual numbers `Dual0D` (`ε² = 0`), with exact sum, product, and chain rules.
-/
import Mathlib.LinearAlgebra.CliffordAlgebra.Contraction
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Comp

open CliffordAlgebra

namespace AimProofs.Aim

section PointBasedRGA

/-- 3D Euclidean dot product on `Fin 3 → ℝ`. -/
def vec3Dot (a b : Fin 3 → ℝ) : ℝ :=
  a 0 * b 0 + a 1 * b 1 + a 2 * b 2

/-- 3D cross product on `Fin 3 → ℝ`. -/
def vec3Cross (a b : Fin 3 → ℝ) : Fin 3 → ℝ :=
  ![a 1 * b 2 - a 2 * b 1,
    a 2 * b 0 - a 0 * b 2,
    a 0 * b 1 - a 1 * b 0]

/-- Homogeneous 3D point `(x, y, z, w)` in `G_{3,0,1}`. -/
structure Point4 where
  /-- Spatial coordinates `(x, y, z)`. -/
  xyz : Fin 3 → ℝ
  /-- Homogeneous weight `w`. -/
  w : ℝ

/-- Plücker 6-component line `(v, m)` in `G_{3,0,1}`. -/
structure Line6 where
  /-- Direction vector `v`. -/
  v : Fin 3 → ℝ
  /-- Moment vector `m`. -/
  m : Fin 3 → ℝ

/-- Homogeneous plane `(n, nw)` in `G_{3,0,1}`. -/
structure Plane4 where
  /-- Normal vector `n`. -/
  n : Fin 3 → ℝ
  /-- Plane offset `nw`. -/
  nw : ℝ

/-- Negation of a `Line6`. -/
def negLine6 (l : Line6) : Line6 :=
  ⟨-l.v, -l.m⟩

/-- Point-point join `p ∨ q` in Lengyel's point-based 3D RGA. -/
def join_pp (p q : Point4) : Line6 :=
  ⟨p.w • q.xyz - q.w • p.xyz, vec3Cross p.xyz q.xyz⟩

/-- **Antisymmetry of `join_pp`**: `join_pp q p = -join_pp p q`. -/
theorem join_pp_antisymm (p q : Point4) : join_pp q p = negLine6 (join_pp p q) := by
  unfold join_pp negLine6 vec3Cross
  congr 1
  · funext i
    fin_cases i <;> simp
  · funext i
    fin_cases i <;> simp <;> ring

/-- **Plücker orthogonality**: for all homogeneous points `p, q`, `(join_pp p q).v · (join_pp p q).m = 0`. -/
theorem join_pp_plucker (p q : Point4) :
    vec3Dot (join_pp p q).v (join_pp p q).m = 0 := by
  unfold join_pp vec3Dot vec3Cross
  simp
  ring

/-- Line-point join `l ∨ r` yielding a `Plane4`. -/
def join_lp (l : Line6) (r : Point4) : Plane4 :=
  ⟨vec3Cross l.v r.xyz + r.w • l.m, -vec3Dot l.m r.xyz⟩

/-- Point `p` lies on plane `f = join_lp (join_pp p q) r`. -/
theorem join_lp_incidence_p (p q r : Point4) :
    let f := join_lp (join_pp p q) r
    vec3Dot f.n p.xyz + f.nw * p.w = 0 := by
  dsimp only [join_lp, join_pp, vec3Dot, vec3Cross]
  simp
  ring

/-- Point `q` lies on plane `f = join_lp (join_pp p q) r`. -/
theorem join_lp_incidence_q (p q r : Point4) :
    let f := join_lp (join_pp p q) r
    vec3Dot f.n q.xyz + f.nw * q.w = 0 := by
  dsimp only [join_lp, join_pp, vec3Dot, vec3Cross]
  simp
  ring

/-- Point `r` lies on plane `f = join_lp (join_pp p q) r`. -/
theorem join_lp_incidence_r (p q r : Point4) :
    let f := join_lp (join_pp p q) r
    vec3Dot f.n r.xyz + f.nw * r.w = 0 := by
  dsimp only [join_lp, join_pp, vec3Dot, vec3Cross]
  simp
  ring

/-- Line-plane meet `l ∧ f` yielding a homogeneous `Point4`. -/
def meet_lp (l : Line6) (f : Plane4) : Point4 :=
  ⟨vec3Cross f.n l.m - f.nw • l.v, vec3Dot f.n l.v⟩

/-- **`meet_lp` lies on the plane `f`**: `f.n · out.xyz + f.nw * out.w = 0`. -/
theorem meet_lp_on_plane (l : Line6) (f : Plane4) (_hplucker : vec3Dot l.v l.m = 0) :
    let out := meet_lp l f
    vec3Dot f.n out.xyz + f.nw * out.w = 0 := by
  dsimp only [meet_lp, vec3Dot, vec3Cross]
  simp
  ring

/-- **`meet_lp` lies on the line `l`**: whenever `vec3Dot l.v l.m = 0`, `l.v × out.xyz + out.w • l.m = 0`. -/
theorem meet_lp_on_line (l : Line6) (f : Plane4) (hplucker : vec3Dot l.v l.m = 0) :
    let out := meet_lp l f
    vec3Cross l.v out.xyz + out.w • l.m = 0 := by
  dsimp only [meet_lp, vec3Cross]
  have hpl : l.v 0 * l.m 0 + l.v 1 * l.m 1 + l.v 2 * l.m 2 = 0 := hplucker
  funext i
  fin_cases i
  · simp [vec3Dot]
    linear_combination (f.n 0) * hpl
  · simp [vec3Dot]
    linear_combination (f.n 1) * hpl
  · simp [vec3Dot]
    linear_combination (f.n 2) * hpl

end PointBasedRGA

section Cl44Subalgebra

/-- Bilinear form on `ℝ^8` with split signature `(+, -, -, -, +, -, +, +)` for `Cl_{4,4}`. -/
def cl44Bilin : LinearMap.BilinForm ℝ (Fin 8 → ℝ) :=
  LinearMap.mk₂ ℝ
    (fun a b => a 0 * b 0 - a 1 * b 1 - a 2 * b 2 - a 3 * b 3
      + a 4 * b 4 - a 5 * b 5 + a 6 * b 6 + a 7 * b 7)
    (fun a a' b => by simp only [Pi.add_apply]; ring)
    (fun c a b => by simp only [Pi.smul_apply, smul_eq_mul]; ring)
    (fun a b b' => by simp only [Pi.add_apply]; ring)
    (fun c a b => by simp only [Pi.smul_apply, smul_eq_mul]; ring)

/-- Split quadratic form `Q_{4,4}` on `ℝ^8`. -/
def cl44Form : QuadraticForm ℝ (Fin 8 → ℝ) :=
  LinearMap.BilinMap.toQuadraticMap cl44Bilin

theorem cl44Form_apply (a : Fin 8 → ℝ) :
    cl44Form a = a 0 * a 0 - a 1 * a 1 - a 2 * a 2 - a 3 * a 3
      + a 4 * a 4 - a 5 * a 5 + a 6 * a 6 + a 7 * a 7 := rfl

theorem polar_cl44Form (a b : Fin 8 → ℝ) :
    QuadraticMap.polar cl44Form a b
      = (a 0 * b 0 - a 1 * b 1 - a 2 * b 2 - a 3 * b 3
          + a 4 * b 4 - a 5 * b 5 + a 6 * b 6 + a 7 * b 7)
        + (b 0 * a 0 - b 1 * a 1 - b 2 * a 2 - b 3 * a 3
          + b 4 * a 4 - b 5 * a 5 + b 6 * a 6 + b 7 * a 7) := by
  unfold cl44Form
  rw [LinearMap.BilinMap.polar_toQuadraticMap]
  rfl

/-- Orthogonal basis generators `g_i` (`i : Fin 8`) of `Cl_{4,4}`. -/
def gVec (i : Fin 8) : CliffordAlgebra cl44Form :=
  CliffordAlgebra.ι cl44Form (Pi.single i 1)

theorem gVec_sq_0 : gVec 0 * gVec 0 = 1 := by
  unfold gVec
  rw [ι_sq_scalar, cl44Form_apply]
  simp

theorem gVec_sq_spatial (k : Fin 3) :
    gVec ⟨k.1 + 1, by omega⟩ * gVec ⟨k.1 + 1, by omega⟩ = -1 := by
  unfold gVec
  rw [ι_sq_scalar, cl44Form_apply]
  fin_cases k <;> simp

theorem gVec_sq_4 : gVec 4 * gVec 4 = 1 := by
  unfold gVec
  rw [ι_sq_scalar, cl44Form_apply]
  simp

theorem gVec_sq_5 : gVec 5 * gVec 5 = -1 := by
  unfold gVec
  rw [ι_sq_scalar, cl44Form_apply]
  simp

theorem gVec_anticomm {i j : Fin 8} (hij : i ≠ j) :
    gVec i * gVec j + gVec j * gVec i = 0 := by
  unfold gVec
  rw [ι_mul_ι_add_swap, polar_cl44Form]
  fin_cases i <;> fin_cases j <;> simp_all

/-- Spatial split generators `e_k = g_k g_0` for `k = 1, 2, 3`. -/
def eSpatial (k : Fin 3) : CliffordAlgebra cl44Form :=
  gVec ⟨k.1 + 1, by omega⟩ * gVec 0

/-- **`e_k² = +1`** from `g_0² = +1`, `g_k² = -1`, and `g_0 g_k = -g_k g_0`. -/
theorem eSpatial_sq (k : Fin 3) : eSpatial k * eSpatial k = 1 := by
  unfold eSpatial
  have hne : (0 : Fin 8) ≠ ⟨k.1 + 1, by omega⟩ := by fin_cases k <;> decide
  have hanti : gVec 0 * gVec ⟨k.1 + 1, by omega⟩ = -(gVec ⟨k.1 + 1, by omega⟩ * gVec 0) :=
    eq_neg_of_add_eq_zero_left (gVec_anticomm hne)
  calc
    (gVec ⟨k.1 + 1, by omega⟩ * gVec 0) * (gVec ⟨k.1 + 1, by omega⟩ * gVec 0)
      = gVec ⟨k.1 + 1, by omega⟩ * ((gVec 0 * gVec ⟨k.1 + 1, by omega⟩) * gVec 0) := by
          simp only [mul_assoc]
    _ = gVec ⟨k.1 + 1, by omega⟩ * ((-(gVec ⟨k.1 + 1, by omega⟩ * gVec 0)) * gVec 0) := by
          rw [hanti]
    _ = -(gVec ⟨k.1 + 1, by omega⟩ * gVec ⟨k.1 + 1, by omega⟩) * (gVec 0 * gVec 0) := by
          simp only [neg_mul, mul_neg, mul_assoc]
    _ = -(-1 : CliffordAlgebra cl44Form) * 1 := by rw [gVec_sq_spatial k, gVec_sq_0]
    _ = 1 := by simp

/-- **Spatial anticommutation**: `e_j e_k + e_k e_j = 0` for `j ≠ k`. -/
theorem eSpatial_anticomm {j k : Fin 3} (hjk : j ≠ k) :
    eSpatial j * eSpatial k + eSpatial k * eSpatial j = 0 := by
  unfold eSpatial
  have hne0j : (0 : Fin 8) ≠ ⟨j.1 + 1, by omega⟩ := by fin_cases j <;> decide
  have hne0k : (0 : Fin 8) ≠ ⟨k.1 + 1, by omega⟩ := by fin_cases k <;> decide
  have hnejk : (⟨j.1 + 1, by omega⟩ : Fin 8) ≠ ⟨k.1 + 1, by omega⟩ := by
    intro h
    apply hjk
    exact Fin.ext (Nat.succ.inj (congrArg Fin.val h))
  have h0j : gVec 0 * gVec ⟨j.1 + 1, by omega⟩ = -(gVec ⟨j.1 + 1, by omega⟩ * gVec 0) :=
    eq_neg_of_add_eq_zero_left (gVec_anticomm hne0j)
  have h0k : gVec 0 * gVec ⟨k.1 + 1, by omega⟩ = -(gVec ⟨k.1 + 1, by omega⟩ * gVec 0) :=
    eq_neg_of_add_eq_zero_left (gVec_anticomm hne0k)
  have hjk' : gVec ⟨j.1 + 1, by omega⟩ * gVec ⟨k.1 + 1, by omega⟩
      + gVec ⟨k.1 + 1, by omega⟩ * gVec ⟨j.1 + 1, by omega⟩ = 0 :=
    gVec_anticomm hnejk
  have hmul1 : (gVec ⟨j.1 + 1, by omega⟩ * gVec 0) * (gVec ⟨k.1 + 1, by omega⟩ * gVec 0)
      = -(gVec ⟨j.1 + 1, by omega⟩ * gVec ⟨k.1 + 1, by omega⟩) := by
    calc
      (gVec ⟨j.1 + 1, by omega⟩ * gVec 0) * (gVec ⟨k.1 + 1, by omega⟩ * gVec 0)
        = gVec ⟨j.1 + 1, by omega⟩ * ((gVec 0 * gVec ⟨k.1 + 1, by omega⟩) * gVec 0) := by
            simp only [mul_assoc]
      _ = gVec ⟨j.1 + 1, by omega⟩ * ((-(gVec ⟨k.1 + 1, by omega⟩ * gVec 0)) * gVec 0) := by
            rw [h0k]
      _ = -(gVec ⟨j.1 + 1, by omega⟩ * gVec ⟨k.1 + 1, by omega⟩) * (gVec 0 * gVec 0) := by
            simp only [neg_mul, mul_neg, mul_assoc]
      _ = -(gVec ⟨j.1 + 1, by omega⟩ * gVec ⟨k.1 + 1, by omega⟩) := by rw [gVec_sq_0, mul_one]
  have hmul2 : (gVec ⟨k.1 + 1, by omega⟩ * gVec 0) * (gVec ⟨j.1 + 1, by omega⟩ * gVec 0)
      = -(gVec ⟨k.1 + 1, by omega⟩ * gVec ⟨j.1 + 1, by omega⟩) := by
    calc
      (gVec ⟨k.1 + 1, by omega⟩ * gVec 0) * (gVec ⟨j.1 + 1, by omega⟩ * gVec 0)
        = gVec ⟨k.1 + 1, by omega⟩ * ((gVec 0 * gVec ⟨j.1 + 1, by omega⟩) * gVec 0) := by
            simp only [mul_assoc]
      _ = gVec ⟨k.1 + 1, by omega⟩ * ((-(gVec ⟨j.1 + 1, by omega⟩ * gVec 0)) * gVec 0) := by
            rw [h0j]
      _ = -(gVec ⟨k.1 + 1, by omega⟩ * gVec ⟨j.1 + 1, by omega⟩) * (gVec 0 * gVec 0) := by
            simp only [neg_mul, mul_neg, mul_assoc]
      _ = -(gVec ⟨k.1 + 1, by omega⟩ * gVec ⟨j.1 + 1, by omega⟩) := by rw [gVec_sq_0, mul_one]
  rw [hmul1, hmul2, ← neg_add, hjk', neg_zero]

/-- Null generator `e_o = (g_4 + g_5)/2` inside `Cl_{4,4}`. -/
noncomputable def eNull : CliffordAlgebra cl44Form :=
  (1 / 2 : ℝ) • (gVec 4 + gVec 5)

/-- **`e_o² = 0`** from `g_4² = +1`, `g_5² = -1`, and `g_4 g_5 = -g_5 g_4`. -/
theorem eNull_sq : eNull * eNull = 0 := by
  unfold eNull
  rw [smul_mul_assoc, mul_smul_comm, smul_smul, add_mul, mul_add, mul_add]
  have h45 : gVec 4 * gVec 5 + gVec 5 * gVec 4 = 0 := gVec_anticomm (by decide)
  rw [gVec_sq_4, gVec_sq_5]
  have hsum : ((1 : CliffordAlgebra cl44Form) + gVec 4 * gVec 5) + (gVec 5 * gVec 4 + -1) = 0 := by
    calc
      ((1 : CliffordAlgebra cl44Form) + gVec 4 * gVec 5) + (gVec 5 * gVec 4 + -1)
        = (gVec 4 * gVec 5 + gVec 5 * gVec 4) + (1 + -1) := by abel
      _ = 0 := by rw [h45]; simp
  rw [hsum, smul_zero]

/-- **`(e_o g_0)² = 0`**: multiplying the null generator by `g_0` preserves nilpotency. -/
theorem eNull_g0_sq : (eNull * gVec 0) * (eNull * gVec 0) = 0 := by
  have hcomm : gVec 0 * eNull = -(eNull * gVec 0) := by
    unfold eNull
    rw [mul_smul_comm, smul_mul_assoc, ← smul_neg, mul_add, add_mul]
    have h04 : gVec 0 * gVec 4 = -(gVec 4 * gVec 0) :=
      eq_neg_of_add_eq_zero_left (gVec_anticomm (by decide))
    have h05 : gVec 0 * gVec 5 = -(gVec 5 * gVec 0) :=
      eq_neg_of_add_eq_zero_left (gVec_anticomm (by decide))
    rw [h04, h05, ← neg_add]
  calc
    (eNull * gVec 0) * (eNull * gVec 0)
      = eNull * ((gVec 0 * eNull) * gVec 0) := by simp only [mul_assoc]
    _ = eNull * ((-(eNull * gVec 0)) * gVec 0) := by rw [hcomm]
    _ = -(eNull * eNull) * (gVec 0 * gVec 0) := by simp only [neg_mul, mul_neg, mul_assoc]
    _ = 0 := by rw [eNull_sq, neg_zero, zero_mul]

end Cl44Subalgebra

section Dual0D

/-- `0D` dual number `(f, df)` in `G_{0,0,1}` representing `f + ε df` with `ε² = 0`. -/
structure Dual0D where
  /-- Primal scalar value `f`. -/
  f : ℝ
  /-- Dual infinitesimal derivative part `df`. -/
  df : ℝ

/-- Dual unit `ε = (0, 1)` in `G_{0,0,1}`. -/
def Dual0D.eps : Dual0D := ⟨0, 1⟩

/-- Addition of `0D` dual numbers. -/
def Dual0D.add (a b : Dual0D) : Dual0D :=
  ⟨a.f + b.f, a.df + b.df⟩

/-- Multiplication of `0D` dual numbers (`ε² = 0`). -/
def Dual0D.mul (a b : Dual0D) : Dual0D :=
  ⟨a.f * b.f, a.f * b.df + a.df * b.f⟩

/-- Composition of a differentiable scalar function `(g, g')` with a dual number `a`. -/
def Dual0D.comp (g g' : ℝ → ℝ) (a : Dual0D) : Dual0D :=
  ⟨g a.f, g' a.f * a.df⟩

/-- Nilpotency of the `0D` dual unit: `ε² = (0, 0)`. -/
theorem Dual0D.eps_sq : Dual0D.mul Dual0D.eps Dual0D.eps = ⟨0, 0⟩ := by
  simp [Dual0D.mul, Dual0D.eps]

/-- Commutativity of `Dual0D` multiplication. -/
theorem Dual0D.mul_comm (a b : Dual0D) : Dual0D.mul a b = Dual0D.mul b a := by
  unfold Dual0D.mul
  congr 1 <;> ring

/-- Associativity of `Dual0D` multiplication. -/
theorem Dual0D.mul_assoc (a b c : Dual0D) :
    Dual0D.mul (Dual0D.mul a b) c = Dual0D.mul a (Dual0D.mul b c) := by
  unfold Dual0D.mul
  congr 1 <;> ring

/-- Left distributivity of `Dual0D` multiplication over addition. -/
theorem Dual0D.left_distrib (a b c : Dual0D) :
    Dual0D.mul a (Dual0D.add b c) = Dual0D.add (Dual0D.mul a b) (Dual0D.mul a c) := by
  unfold Dual0D.mul Dual0D.add
  congr 1 <;> ring

/-- **Sum rule for `Dual0D`**: if `u, v` realize dual values at `t`, `Dual0D.add` yields `(u+v, u'+v')`. -/
theorem Dual0D.hasDerivAt_add {u v : ℝ → ℝ} {a b : Dual0D} {t : ℝ}
    (hu : u t = a.f ∧ HasDerivAt u a.df t) (hv : v t = b.f ∧ HasDerivAt v b.df t) :
    (u t + v t) = (Dual0D.add a b).f ∧ HasDerivAt (fun s => u s + v s) (Dual0D.add a b).df t :=
  ⟨by rw [hu.1, hv.1]; rfl, hu.2.add hv.2⟩

/-- **Product rule for `Dual0D`**: if `u, v` realize dual values at `t`, `Dual0D.mul` yields `(u v, u v' + u' v)`. -/
theorem Dual0D.hasDerivAt_mul {u v : ℝ → ℝ} {a b : Dual0D} {t : ℝ}
    (hu : u t = a.f ∧ HasDerivAt u a.df t) (hv : v t = b.f ∧ HasDerivAt v b.df t) :
    (u t * v t) = (Dual0D.mul a b).f ∧ HasDerivAt (fun s => u s * v s) (Dual0D.mul a b).df t := by
  refine ⟨by rw [hu.1, hv.1]; rfl, ?_⟩
  have h := hu.2.mul hv.2
  have hring : a.df * v t + u t * b.df = (Dual0D.mul a b).df := by
    rw [hu.1, hv.1]
    unfold Dual0D.mul
    dsimp only
    ring
  rwa [hring] at h

/-- **Chain rule for `Dual0D`**: `Dual0D.comp g g' a` realizes `(g ∘ u, (g' ∘ u) * u')` at `t`. -/
theorem Dual0D.hasDerivAt_comp {g g' u : ℝ → ℝ} {a : Dual0D} {t : ℝ}
    (hu : u t = a.f ∧ HasDerivAt u a.df t) (hg : HasDerivAt g (g' a.f) a.f) :
    g (u t) = (Dual0D.comp g g' a).f ∧ HasDerivAt (fun s => g (u s)) (Dual0D.comp g g' a).df t := by
  refine ⟨by rw [hu.1]; rfl, ?_⟩
  have hg' : HasDerivAt g (g' a.f) (u t) := by rwa [hu.1]
  exact hg'.comp t hu.2

end Dual0D

end AimProofs.Aim
