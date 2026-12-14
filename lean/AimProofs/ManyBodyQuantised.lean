/- Copyright (C) 2026 Eric Brown -/
/-
Truncated quantised-field models (register D3): finitely many field states. Every statement is about the truncated
model. A finite model cannot satisfy the canonical commutation relation; the defect of a cutoff in the photon number
is given exactly. Regional balance is an operator identity. Pauli-Fierz type continuity holds for a matrix-valued
vector potential on the truncated field space.
-/
import Mathlib.LinearAlgebra.Matrix.Kronecker
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Analysis.Real.Sqrt
import AimProofs.ManyBodyConfig
import AimProofs.ManyBodyNoPair

open Matrix Complex ComplexConjugate Finset
open scoped Kronecker

namespace AimProofs.ManyBody

/-- No finite matrices satisfy `A B - B A = 1`: a finite-dimensional field has no canonical commutation relation. -/
theorem no_finite_ccr {m : Type*} [Fintype m] [DecidableEq m] [Nonempty m] (A B : Matrix m m ℂ) :
    A * B - B * A ≠ 1 := by
  intro h
  have k := congrArg Matrix.trace h
  rw [trace_sub, trace_mul_comm, sub_self, trace_one] at k
  exact Fintype.card_ne_zero (Nat.cast_eq_zero.1 k.symm)

section ladder

variable (M : ℕ)

/-- The annihilation matrix with photon numbers `0, ..., M`. -/
noncomputable def lower : Matrix (Fin (M + 1)) (Fin (M + 1)) ℂ :=
  Matrix.of fun i j => if (j : ℕ) = i + 1 then (Real.sqrt j : ℂ) else 0

/-- The photon number. -/
def numberOp : Matrix (Fin (M + 1)) (Fin (M + 1)) ℂ :=
  diagonal fun i => ((i : ℕ) : ℂ)

/-- The projector on the highest photon number kept. -/
def topProj : Matrix (Fin (M + 1)) (Fin (M + 1)) ℂ :=
  diagonal fun i => if (i : ℕ) = M then 1 else 0

theorem sqrt_sq_c (k : ℕ) : (Real.sqrt k : ℂ) * (Real.sqrt k : ℂ) = (k : ℂ) := by
  rw [← ofReal_mul, Real.mul_self_sqrt (Nat.cast_nonneg k), ofReal_natCast]

theorem lower_mul_conj : lower M * (lower M)ᴴ = diagonal fun i : Fin (M + 1) => if (i : ℕ) < M then ((i : ℕ) : ℂ) + 1 else 0 := by
  refine Matrix.ext fun i j => ?_
  simp only [Matrix.mul_apply, conjTranspose_apply, lower, of_apply, diagonal_apply]
  by_cases hi : (i : ℕ) < M
  · rw [sum_eq_single (⟨i + 1, by omega⟩ : Fin (M + 1))]
    · by_cases hij : i = j
      · subst hij
        simp only [if_true, if_pos hi, RCLike.star_def, conj_ofReal]
        rw [sqrt_sq_c]
        push_cast
        ring
      · have : ¬ ((i : ℕ) + 1 = j + 1) := fun h => hij (Fin.ext (by omega))
        have v : ¬ (i : ℕ) = j := fun h => hij (Fin.ext h)
        simp [hij, v]
    · intro k _ hk
      have : ¬ (k : ℕ) = i + 1 := fun h => hk (Fin.ext h)
      rw [if_neg this, zero_mul]
    · exact fun h => absurd (mem_univ _) h
  · rw [sum_eq_zero]
    · simp [if_neg hi]
    · intro k _
      have : ¬ (k : ℕ) = i + 1 := by have := k.isLt; omega
      rw [if_neg this, zero_mul]

theorem conj_mul_lower : (lower M)ᴴ * lower M = numberOp M := by
  refine Matrix.ext fun i j => ?_
  simp only [Matrix.mul_apply, conjTranspose_apply, lower, of_apply, numberOp, diagonal_apply]
  by_cases hi : (i : ℕ) = 0
  · rw [sum_eq_zero]
    · split_ifs <;> simp [hi]
    · intro k _
      have : ¬ (i : ℕ) = k + 1 := by omega
      rw [if_neg this, star_zero, zero_mul]
  · rw [sum_eq_single (⟨i - 1, by omega⟩ : Fin (M + 1))]
    · have a : (i : ℕ) = (i - 1) + 1 := by omega
      by_cases hij : i = j
      · subst hij
        simp only [if_pos a, if_true, RCLike.star_def, conj_ofReal]
        rw [sqrt_sq_c]
      · have : ¬ (j : ℕ) = (i - 1) + 1 := fun h => hij (Fin.ext (by omega))
        simp [if_neg hij, this]
    · intro k _ hk
      have : ¬ (i : ℕ) = k + 1 := fun h => hk (Fin.ext (by change (k : ℕ) = i - 1; omega))
      rw [if_neg this, star_zero, zero_mul]
    · exact fun h => absurd (mem_univ _) h

/-- **The commutator with a cutoff**: `[a, a†] = 1 - (M + 1) Π_top`. -/
theorem ladder_commutator : lower M * (lower M)ᴴ - (lower M)ᴴ * lower M = 1 - ((M : ℂ) + 1) • topProj M := by
  rw [lower_mul_conj, conj_mul_lower, numberOp, topProj, ← diagonal_one, ← diagonal_smul, diagonal_sub,
    diagonal_sub]
  congr 1
  funext i
  have := i.isLt
  by_cases h : (i : ℕ) < M
  · have n : ¬ (i : ℕ) = M := by omega
    simp [if_pos h, if_neg n]
  · have e : (i : ℕ) = M := by omega
    simp [e]

/-- The number operator lowers exactly in the truncation: `[N, a] = -a`. -/
theorem number_commutator : numberOp M * lower M - lower M * numberOp M = -lower M := by
  refine Matrix.ext fun i j => ?_
  simp only [numberOp, Matrix.sub_apply, Matrix.neg_apply, diagonal_mul, mul_diagonal, lower, of_apply]
  split_ifs with h
  · rw [h]
    push_cast
    ring
  · ring

variable {m : Type*} [Fintype m] [DecidableEq m]

/-- Matter plus one field mode: `H = H_m + ω a†a + J (a + a†)`, with `J` a matter operator (it contains the
coupling constant). -/
noncomputable def modeH (Hm J : Matrix m m ℂ) (ω : ℝ) : Matrix (m × Fin (M + 1)) (m × Fin (M + 1)) ℂ :=
  Hm ⊗ₖ (1 : Matrix (Fin (M + 1)) (Fin (M + 1)) ℂ) + (ω : ℂ) • ((1 : Matrix m m ℂ) ⊗ₖ numberOp M)
    + J ⊗ₖ (lower M + (lower M)ᴴ)

/-- **The field equation of one mode with a cutoff**, an operator identity:
`i [H, a] = -i ω a - i J + i (M + 1) J Π_top`. The last term is the defect of the truncation. -/
theorem mode_equation (Hm J : Matrix m m ℂ) (ω : ℝ) :
    I • (modeH M Hm J ω * ((1 : Matrix m m ℂ) ⊗ₖ lower M) - ((1 : Matrix m m ℂ) ⊗ₖ lower M) * modeH M Hm J ω)
      = -(I * ω) • ((1 : Matrix m m ℂ) ⊗ₖ lower M) - I • (J ⊗ₖ (1 : Matrix (Fin (M + 1)) (Fin (M + 1)) ℂ))
        + (I * ((M : ℂ) + 1)) • (J ⊗ₖ topProj M) := by
  have n : numberOp M * lower M = lower M * numberOp M - lower M := by
    rw [sub_eq_add_neg, ← number_commutator]; abel
  have c : (lower M)ᴴ * lower M = lower M * (lower M)ᴴ - 1 + ((M : ℂ) + 1) • topProj M := by
    have k := ladder_commutator M
    rw [sub_eq_iff_eq_add] at k
    rw [k]
    abel
  have k1 : (Hm ⊗ₖ (1 : Matrix (Fin (M + 1)) (Fin (M + 1)) ℂ)) * ((1 : Matrix m m ℂ) ⊗ₖ lower M) = Hm ⊗ₖ lower M := by
    rw [← mul_kronecker_mul, mul_one, one_mul]
  have k2 : ((1 : Matrix m m ℂ) ⊗ₖ lower M) * (Hm ⊗ₖ (1 : Matrix (Fin (M + 1)) (Fin (M + 1)) ℂ)) = Hm ⊗ₖ lower M := by
    rw [← mul_kronecker_mul, mul_one, one_mul]
  have k3 : ((1 : Matrix m m ℂ) ⊗ₖ numberOp M) * ((1 : Matrix m m ℂ) ⊗ₖ lower M)
      = (1 : Matrix m m ℂ) ⊗ₖ (lower M * numberOp M) - (1 : Matrix m m ℂ) ⊗ₖ lower M := by
    rw [← mul_kronecker_mul, one_mul, n]
    ext ⟨a, b⟩ ⟨c', d⟩
    simp [kroneckerMap_apply, mul_sub]
  have k4 : ((1 : Matrix m m ℂ) ⊗ₖ lower M) * ((1 : Matrix m m ℂ) ⊗ₖ numberOp M)
      = (1 : Matrix m m ℂ) ⊗ₖ (lower M * numberOp M) := by
    rw [← mul_kronecker_mul, one_mul]
  have k5 : (J ⊗ₖ (lower M + (lower M)ᴴ)) * ((1 : Matrix m m ℂ) ⊗ₖ lower M)
      = J ⊗ₖ (lower M * lower M) + J ⊗ₖ (lower M * (lower M)ᴴ) - J ⊗ₖ (1 : Matrix (Fin (M + 1)) (Fin (M + 1)) ℂ)
        + ((M : ℂ) + 1) • (J ⊗ₖ topProj M) := by
    rw [← mul_kronecker_mul, mul_one, add_mul, c]
    ext ⟨a, b⟩ ⟨c', d⟩
    simp only [kroneckerMap_apply, Matrix.add_apply, Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul]
    ring
  have k6 : ((1 : Matrix m m ℂ) ⊗ₖ lower M) * (J ⊗ₖ (lower M + (lower M)ᴴ))
      = J ⊗ₖ (lower M * lower M) + J ⊗ₖ (lower M * (lower M)ᴴ) := by
    rw [← mul_kronecker_mul, one_mul, mul_add, kronecker_add]
  unfold modeH
  simp only [add_mul, mul_add, Matrix.smul_mul, Matrix.mul_smul, k1, k2, k3, k4, k5, k6]
  module

end ladder

/-! ### Regions as operator identities -/

section region

variable {S F : Type*} [Fintype S] [DecidableEq S] [Fintype F] [DecidableEq F]

/-- The projector on a set `R` of matter sites, the field untouched. -/
def regionProj (R : Finset S) : Matrix (S × F) (S × F) ℂ :=
  diagonal fun x => if x.1 ∈ R then 1 else 0

/-- **Regional population, operator identity**: `i [H, Π_R]` has only the matrix elements of `H` that cross the
boundary of `R`, with the sign of the direction. Any `H` on sites times field states. -/
theorem region_current (H : Matrix (S × F) (S × F) ℂ) (R : Finset S) (x y : S × F) :
    (I • (H * (regionProj R : Matrix (S × F) (S × F) ℂ) - (regionProj R : Matrix (S × F) (S × F) ℂ) * H)) x y
      = if x.1 ∈ R then (if y.1 ∈ R then 0 else -I * H x y) else (if y.1 ∈ R then I * H x y else 0) := by
  simp only [regionProj, Matrix.smul_apply, Matrix.sub_apply, mul_diagonal, diagonal_mul, smul_eq_mul]
  split_ifs <;> ring

theorem regionProj_union {R T : Finset S} (h : Disjoint R T) :
    (regionProj (R ∪ T) : Matrix (S × F) (S × F) ℂ) = regionProj R + regionProj T := by
  unfold regionProj
  rw [diagonal_add]
  congr 1
  funext x
  by_cases a : x.1 ∈ R
  · have b : x.1 ∉ T := Finset.disjoint_left.1 h a
    simp [a, b]
  · simp [a]

theorem regionProj_univ : (regionProj (Finset.univ : Finset S) : Matrix (S × F) (S × F) ℂ) = 1 := by
  unfold regionProj
  rw [← diagonal_one]
  congr 1
  funext x
  simp

/-- **Regional balance of any observable**: `i [H, Π O Π] = Π (i [H, O]) Π` (inside) plus the two boundary terms
`(i [H, Π]) O Π + Π O (i [H, Π])`. -/
theorem region_balance {m : Type*} [Fintype m] (H O Q : Matrix m m ℂ) :
    I • (H * (Q * O * Q) - (Q * O * Q) * H)
      = Q * (I • (H * O - O * H)) * Q + (I • (H * Q - Q * H)) * O * Q + Q * O * (I • (H * Q - Q * H)) := by
  simp only [Matrix.mul_smul, Matrix.smul_mul, ← smul_add]
  congr 1
  simp only [mul_sub, sub_mul, mul_assoc]
  abel

/-- The rate of any expectation under `i ∂_t ψ = H ψ` is the expectation of `i [H, O]`. -/
theorem heisenberg {m : Type*} [Fintype m] [DecidableEq m] {H O : Matrix m m ℂ} (hH : H.IsHermitian)
    (ψ : ℝ → m → ℂ) (t : ℝ) (h : HasDerivAt ψ (-I • (H *ᵥ ψ t)) t) :
    HasDerivAt (fun s => expect O (ψ s)) (expect (I • (H * O - O * H)) (ψ t)) t := by
  refine (hasDerivAt_expect O h).congr_deriv ?_
  unfold expect
  rw [star_smul, smul_dotProduct, mulVec_smul, dotProduct_smul, star_mulVec, hH.eq, ← dotProduct_mulVec,
    mulVec_mulVec, mulVec_mulVec, smul_mulVec, sub_mulVec, dotProduct_smul, dotProduct_sub]
  simp only [RCLike.star_def, map_neg, conj_I, neg_neg, smul_eq_mul]
  ring

end region

section moderegion

variable {S : Type*} [Fintype S] [DecidableEq S] (M : ℕ)

theorem regionProj_eq_kronecker (R : Finset S) :
    (regionProj R : Matrix (S × Fin (M + 1)) (S × Fin (M + 1)) ℂ)
      = (diagonal fun s => if s ∈ R then (1 : ℂ) else 0) ⊗ₖ (1 : Matrix (Fin (M + 1)) (Fin (M + 1)) ℂ) := by
  rw [← diagonal_one, diagonal_kronecker_diagonal]
  simp only [mul_one]
  rfl

/-- **Regional population with one field mode**: the field energy gives no current across a boundary of matter sites;
only the matter operator and the coupling do. No cutoff term appears. -/
theorem mode_region_current (Hm J : Matrix S S ℂ) (ω : ℝ) (R : Finset S) :
    modeH M Hm J ω * regionProj R - regionProj R * modeH M Hm J ω
      = (Hm ⊗ₖ (1 : Matrix (Fin (M + 1)) (Fin (M + 1)) ℂ) + J ⊗ₖ (lower M + (lower M)ᴴ)) * regionProj R
        - regionProj R * (Hm ⊗ₖ (1 : Matrix (Fin (M + 1)) (Fin (M + 1)) ℂ) + J ⊗ₖ (lower M + (lower M)ᴴ)) := by
  have c : ((1 : Matrix S S ℂ) ⊗ₖ numberOp M) * regionProj R = regionProj R * ((1 : Matrix S S ℂ) ⊗ₖ numberOp M) := by
    rw [regionProj_eq_kronecker, ← mul_kronecker_mul, ← mul_kronecker_mul, one_mul, mul_one, one_mul, mul_one]
  unfold modeH
  simp only [add_mul, mul_add, Matrix.smul_mul, Matrix.mul_smul, c]
  abel

/-- If the coupling is diagonal in the matter sites (a density coupling), the current across the boundary is that of
the matter operator alone. -/
theorem mode_region_current_diagonal (Hm : Matrix S S ℂ) (j : S → ℂ) (ω : ℝ) (R : Finset S) :
    modeH M Hm (diagonal j) ω * regionProj R - regionProj R * modeH M Hm (diagonal j) ω
      = (Hm ⊗ₖ (1 : Matrix (Fin (M + 1)) (Fin (M + 1)) ℂ)) * regionProj R
        - regionProj R * (Hm ⊗ₖ (1 : Matrix (Fin (M + 1)) (Fin (M + 1)) ℂ)) := by
  have c : (diagonal j ⊗ₖ (lower M + (lower M)ᴴ)) * regionProj R
      = regionProj R * (diagonal j ⊗ₖ (lower M + (lower M)ᴴ)) := by
    rw [regionProj_eq_kronecker, ← mul_kronecker_mul, ← mul_kronecker_mul, mul_one, one_mul, diagonal_mul_diagonal,
      diagonal_mul_diagonal]
    simp only [mul_comm]
  rw [mode_region_current]
  simp only [add_mul, mul_add, c]
  abel

end moderegion

/-! ### Pauli-Fierz type continuity on a truncated field space -/

section paulifierz

variable {P : Type*} [NormedAddCommGroup P] [NormedSpace ℝ P] {F κ : Type*} [Fintype F] [Fintype κ]

/-- `i ∂_τ ψ = -(1/2) Δψ - (i / 2c) ∑ₗ (∂ₗ (Aₗ ψ) + Aₗ ∂ₗ ψ) + U ψ`: minimal coupling written out, with the
components of the vector potential Hermitian matrices on the field states. `U` holds the scalar potential, the term
quadratic in `A`, the field energy and any spin coupling to the field. -/
def PauliFierzEq (τ : P) (e : κ → P) (c : ℝ) (A : κ → P → Matrix F F ℂ) (U : P → Matrix F F ℂ) (ψ : F → P → ℂ) :
    Prop :=
  ∀ p a, I * D τ (ψ a) p
    = -(1 / 2) * (∑ l, D (e l) (D (e l) (ψ a)) p)
      - I / (2 * c) * (∑ l, ∑ b, (D (e l) (fun q => A l q a b * ψ b q) p + A l p a b * D (e l) (ψ b) p))
      + ∑ b, U p a b * ψ b p

/-- The current `Im ψ† ∂ₗψ + (1/c) Re ψ† Aₗ ψ`, traced over the field states. -/
noncomputable def pfCur (e : κ → P) (c : ℝ) (A : κ → P → Matrix F F ℂ) (ψ : F → P → ℂ) (l : κ) (p : P) : ℝ :=
  cmom ψ (e l) p + 1 / c * (bil (A l p) (fun a => ψ a p) (fun a => ψ a p)).re

/-- **Local conservation of electron probability with a quantised field on a truncated space**: the truncation does
not spoil it. -/
theorem pauliFierz_continuity {τ : P} {e : κ → P} {c : ℝ} {A : κ → P → Matrix F F ℂ} {U : P → Matrix F F ℂ}
    {ψ : F → P → ℂ} (hA : ∀ l p, (A l p).IsHermitian) (hAd : ∀ l a b, Differentiable ℝ (fun p => A l p a b))
    (hU : ∀ p, (U p).IsHermitian) (hψ : ∀ a, ContDiff ℝ 2 (ψ a)) (h : PauliFierzEq τ e c A U ψ) (p : P) :
    D τ (cdens ψ) p + ∑ l, D (e l) (pfCur e c A ψ l) p = 0 := by
  have h1 : ∀ a, Differentiable ℝ (ψ a) := fun a => (hψ a).differentiable two_ne_zero
  have d1 : ∀ a v, Differentiable ℝ (D v (ψ a)) := fun a v =>
    (contDiff_D (hψ a) (m := 1) (by norm_num) v).differentiable one_ne_zero
  have hAψ : ∀ l a b, DifferentiableAt ℝ (fun q => A l q a b * ψ b q) p := fun l a b => (hAd l a b p).mul (h1 b p)
  set X := ∑ a, conj (ψ a p) * D τ (ψ a) p with hX
  set L := ∑ a, conj (ψ a p) * ∑ l, D (e l) (D (e l) (ψ a)) p with hL
  set W := fun l => ∑ a, conj (ψ a p) * ∑ b, (D (e l) (fun q => A l q a b * ψ b q) p + A l p a b * D (e l) (ψ b) p)
    with hW
  set R := bil (U p) (fun a => ψ a p) (fun a => ψ a p) with hR
  have rR : conj R = R := conj_bil (hU p) _ _
  have hd : ∀ a, DifferentiableAt ℝ (fun q => conj (ψ a q) * ψ a q) p := fun a =>
    (differentiable_conj (h1 a) p).mul (h1 a p)
  have t : D τ (cdens ψ) p = (conj X + X).re := by
    unfold cdens
    rw [D_re τ (DifferentiableAt.fun_sum fun a _ => hd a), D_sum τ _ fun a _ => hd a, hX, map_sum,
      ← sum_add_distrib]
    congr 1
    refine sum_congr rfl fun a _ => ?_
    rw [D_mul τ (differentiable_conj (h1 a) p) (h1 a p), D_conj τ (h1 a p), map_mul, conj_conj]
    ring
  have eX : X = I / 2 * L - 1 / (2 * c) * (∑ l, W l) - I * R := by
    have time : ∀ a, D τ (ψ a) p = I / 2 * (∑ l, D (e l) (D (e l) (ψ a)) p)
        - 1 / (2 * c) * (∑ l, ∑ b, (D (e l) (fun q => A l q a b * ψ b q) p + A l p a b * D (e l) (ψ b) p))
        - I * ∑ b, U p a b * ψ b p := by
      intro a
      have k := h p a
      linear_combination (-I) * k + (D τ (ψ a) p
        + 1 / (2 * c) * (∑ l, ∑ b, (D (e l) (fun q => A l q a b * ψ b q) p + A l p a b * D (e l) (ψ b) p))) * I_mul_I
    have eW : ∑ l, W l = ∑ a, conj (ψ a p)
        * ∑ l, ∑ b, (D (e l) (fun q => A l q a b * ψ b q) p + A l p a b * D (e l) (ψ b) p) := by
      simp only [hW]
      rw [sum_comm]
      simp only [← mul_sum]
    have eR : R = ∑ a, conj (ψ a p) * ∑ b, U p a b * ψ b p := by
      rw [hR]
      unfold bil
      exact sum_congr rfl fun a _ => by rw [mul_sum]; exact sum_congr rfl fun b _ => by ring
    have each : ∀ a, conj (ψ a p) * D τ (ψ a) p
        = I / 2 * (conj (ψ a p) * ∑ l, D (e l) (D (e l) (ψ a)) p)
          - 1 / (2 * c) * (conj (ψ a p)
            * ∑ l, ∑ b, (D (e l) (fun q => A l q a b * ψ b q) p + A l p a b * D (e l) (ψ b) p))
          - I * (conj (ψ a p) * ∑ b, U p a b * ψ b p) := by
      intro a
      rw [time a]
      ring
    rw [hX, hL, eW, eR, sum_congr rfl fun a _ => each a, sum_sub_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum,
      ← mul_sum]
  have s : ∀ l, D (e l) (pfCur e c A ψ l) p
      = (∑ a, conj (ψ a p) * D (e l) (D (e l) (ψ a)) p).im + 1 / c * (W l).re := by
    intro l
    have dm : ∀ a, DifferentiableAt ℝ (fun q => conj (ψ a q) * D (e l) (ψ a) q) p := fun a =>
      (differentiable_conj (h1 a) p).mul (d1 a _ p)
    have db : DifferentiableAt ℝ (fun q => bil (A l q) (fun a => ψ a q) (fun a => ψ a q)) p := by
      unfold bil
      exact DifferentiableAt.fun_sum fun a _ => DifferentiableAt.fun_sum fun b _ =>
        ((differentiable_conj (h1 a) p).mul (hAd l a b p)).mul (h1 b p)
    have m : DifferentiableAt ℝ (fun q => cmom ψ (e l) q) p :=
      imCLM.differentiableAt.comp p (DifferentiableAt.fun_sum fun a _ => dm a)
    have r : DifferentiableAt ℝ (fun q => (bil (A l q) (fun a => ψ a q) (fun a => ψ a q)).re) p :=
      reCLM.differentiableAt.comp p db
    have first : D (e l) (cmom ψ (e l)) p = (∑ a, conj (ψ a p) * D (e l) (D (e l) (ψ a)) p).im := by
      change D (e l) (fun q => (∑ a, conj (ψ a q) * D (e l) (ψ a) q).im) p = _
      rw [D_im _ (DifferentiableAt.fun_sum fun a _ => dm a), D_sum _ _ fun a _ => dm a, im_sum, im_sum]
      refine sum_congr rfl fun a _ => ?_
      rw [D_mul _ (differentiable_conj (h1 a) p) (d1 a _ p), D_conj _ (h1 a p), add_im]
      have z : (conj (D (e l) (ψ a) p) * D (e l) (ψ a) p).im = 0 := by
        simp [mul_im]
        ring
      rw [z, zero_add]
    set Ap := A l p with hAp
    set dA : Matrix F F ℂ := Matrix.of fun a b => D (e l) (fun q => A l q a b) p with hdA
    set f : F → ℂ := fun a => ψ a p with hf
    set g : F → ℂ := fun a => D (e l) (ψ a) p with hg
    have Db : D (e l) (fun q => bil (A l q) (fun a => ψ a q) (fun a => ψ a q)) p
        = bil dA f f + (bil Ap g f + bil Ap f g) := by
      have t2 : ∀ a b, DifferentiableAt ℝ (fun q => conj (ψ a q) * A l q a b * ψ b q) p := fun a b =>
        ((differentiable_conj (h1 a) p).mul (hAd l a b p)).mul (h1 b p)
      unfold bil
      rw [D_sum _ _ fun a _ => DifferentiableAt.fun_sum fun b _ => t2 a b]
      simp only [← sum_add_distrib]
      refine sum_congr rfl fun a _ => ?_
      rw [D_sum _ _ fun b _ => t2 a b]
      refine sum_congr rfl fun b _ => ?_
      have u : DifferentiableAt ℝ (fun q => conj (ψ a q) * A l q a b) p :=
        (differentiable_conj (h1 a) p).mul (hAd l a b p)
      rw [D_mul _ u (h1 b p), D_mul _ (differentiable_conj (h1 a) p) (hAd l a b p), D_conj _ (h1 a p)]
      simp only [hdA, hAp, hf, hg, of_apply]
      ring
    have eWl : W l = bil dA f f + (bil Ap f g + bil Ap f g) := by
      simp only [hW]
      unfold bil
      simp only [← sum_add_distrib]
      refine sum_congr rfl fun a _ => ?_
      rw [mul_sum]
      refine sum_congr rfl fun b _ => ?_
      rw [D_mul _ (hAd l a b p) (h1 b p)]
      simp only [hdA, hAp, hf, hg, of_apply]
      ring
    have sw : (bil Ap g f).re = (bil Ap f g).re := by
      rw [← conj_bil (hA l p) f g, conj_re]
    unfold pfCur
    rw [D_add _ m (r.const_mul _), D_const_mul _ _ r, D_re _ db, Db, first, eWl]
    simp only [add_re, sw]
  have eL : L.im = ∑ l, (∑ a, conj (ψ a p) * D (e l) (D (e l) (ψ a)) p).im := by
    rw [← im_sum, sum_comm, hL]
    simp only [mul_sum]
  rw [t]
  simp only [s]
  rw [sum_add_distrib, ← eL, ← mul_sum, ← re_sum, eX]
  simp only [map_sub, map_mul, map_div₀, conj_I, map_one, map_ofNat, conj_ofReal, rR]
  rw [show (1 : ℂ) / (2 * c) = ((1 / (2 * c) : ℝ) : ℂ) by push_cast; ring]
  simp only [add_re, sub_re, mul_re, mul_im, div_ofNat_re, div_ofNat_im, I_re, I_im, neg_re, neg_im, ofReal_re,
    ofReal_im, conj_re, conj_im, neg_div]
  ring

end paulifierz

end AimProofs.ManyBody
