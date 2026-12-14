/- Copyright (C) 2026 Eric Brown -/
/-
Local laws of a wave function on configuration space, written without coordinates: `P` is any real normed space
(spacetime of all particles), `τ : P` the time direction and `e l : P` the spatial directions.

Two kinds of wave equation: first order with Hermitian matrices (the unprojected first-quantised Dirac equation of
any number of electrons, with any Hermitian multiplication operator, so Coulomb, Gaunt and Breit terms included
where they are regular), and the Schroedinger equation. Smooth solutions are assumed; nothing is constructed.
-/
import Mathlib.Analysis.Calculus.FDeriv.Symmetric
import Mathlib.Analysis.Calculus.FDeriv.Mul
import Mathlib.Analysis.Calculus.ContDiff.Operations
import Mathlib.Analysis.Complex.RealDeriv
import Mathlib.LinearAlgebra.Matrix.Hermitian
import Mathlib.Tactic.LinearCombination
import AimProofs.ManyBodyMarginal

open Complex ComplexConjugate Matrix

namespace AimProofs.ManyBody

variable {P : Type*} [NormedAddCommGroup P] [NormedSpace ℝ P]

theorem D_add {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] (v : P) {f g : P → F} {p : P}
    (hf : DifferentiableAt ℝ f p) (hg : DifferentiableAt ℝ g p) :
    D v (fun q => f q + g q) p = D v f p + D v g p := by
  unfold D
  rw [fderiv_fun_add hf hg]
  rfl

theorem D_sub {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] (v : P) {f g : P → F} {p : P}
    (hf : DifferentiableAt ℝ f p) (hg : DifferentiableAt ℝ g p) :
    D v (fun q => f q - g q) p = D v f p - D v g p := by
  unfold D
  rw [fderiv_fun_sub hf hg]
  rfl

theorem D_sum {F ι : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] (v : P) (s : Finset ι) {f : ι → P → F} {p : P}
    (hf : ∀ i ∈ s, DifferentiableAt ℝ (f i) p) : D v (fun q => ∑ i ∈ s, f i q) p = ∑ i ∈ s, D v (f i) p := by
  unfold D
  rw [fderiv_fun_sum hf, _root_.sum_apply]

theorem D_mul {A : Type*} [NormedCommRing A] [NormedAlgebra ℝ A] (v : P) {f g : P → A} {p : P}
    (hf : DifferentiableAt ℝ f p) (hg : DifferentiableAt ℝ g p) :
    D v (fun q => f q * g q) p = D v f p * g p + f p * D v g p := by
  unfold D
  rw [fderiv_fun_mul hf hg]
  simp only [_root_.add_apply, _root_.smul_apply, smul_eq_mul]
  ring

theorem D_const_mul {A : Type*} [NormedCommRing A] [NormedAlgebra ℝ A] (v : P) (c : A) {f : P → A} {p : P}
    (hf : DifferentiableAt ℝ f p) : D v (fun q => c * f q) p = c * D v f p := by
  unfold D
  rw [fderiv_const_mul hf]
  rfl

theorem D_const {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] (v : P) (c : F) (p : P) :
    D v (fun _ => c) p = 0 := by
  simp [D]

theorem D_clm {F G : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] [NormedAddCommGroup G] [NormedSpace ℝ G]
    (L : F →L[ℝ] G) (v : P) {f : P → F} {p : P} (hf : DifferentiableAt ℝ f p) :
    D v (fun q => L (f q)) p = L (D v f p) := by
  have h : HasFDerivAt (fun q => L (f q)) (L.comp (fderiv ℝ f p)) p := L.hasFDerivAt.comp p hf.hasFDerivAt
  unfold D
  rw [h.fderiv]
  rfl

theorem D_conj (v : P) {f : P → ℂ} {p : P} (hf : DifferentiableAt ℝ f p) :
    D v (fun q => conj (f q)) p = conj (D v f p) :=
  D_clm conjCLE.toContinuousLinearMap v hf

theorem D_re (v : P) {f : P → ℂ} {p : P} (hf : DifferentiableAt ℝ f p) : D v (fun q => (f q).re) p = (D v f p).re :=
  D_clm reCLM v hf

theorem D_im (v : P) {f : P → ℂ} {p : P} (hf : DifferentiableAt ℝ f p) : D v (fun q => (f q).im) p = (D v f p).im :=
  D_clm imCLM v hf

theorem differentiable_conj {f : P → ℂ} (hf : Differentiable ℝ f) : Differentiable ℝ (fun q => conj (f q)) :=
  conjCLE.toContinuousLinearMap.differentiable.comp hf

theorem contDiff_conj {f : P → ℂ} {m : WithTop ℕ∞} (hf : ContDiff ℝ m f) : ContDiff ℝ m (fun q => conj (f q)) :=
  conjCLE.toContinuousLinearMap.contDiff.comp hf

theorem contDiff_D {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] {f : P → F} {m k : WithTop ℕ∞}
    (hf : ContDiff ℝ k f) (hk : m + 1 ≤ k) (v : P) : ContDiff ℝ m (D v f) :=
  (hf.fderiv_right hk).clm_apply contDiff_const

/-- Second derivatives along two directions commute. -/
theorem D_comm {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] {f : P → F} (hf : ContDiff ℝ 2 f) (v w p : P) :
    D v (D w f) p = D w (D v f) p := by
  have hd : DifferentiableAt ℝ (fderiv ℝ f) p :=
    ((hf.fderiv_right (m := 1) (by norm_num)).differentiable one_ne_zero) p
  have key : ∀ a b : P, D a (D b f) p = fderiv ℝ (fderiv ℝ f) p a b := by
    intro a b
    exact D_clm (ContinuousLinearMap.apply ℝ F b) a hd
  rw [key, key]
  exact (hf.contDiffAt.isSymmSndFDerivAt (by simp)).eq v w

/-! ### First-order equations with Hermitian matrices -/

variable {σ κ : Type*} [Fintype σ] [Fintype κ]

/-- The sesquilinear form `∑ conj fₐ Aₐᵦ gᵦ`. -/
def bil (A : Matrix σ σ ℂ) (f g : σ → ℂ) : ℂ :=
  ∑ a, ∑ b, conj (f a) * A a b * g b

theorem conj_bil {A : Matrix σ σ ℂ} (hA : A.IsHermitian) (f g : σ → ℂ) : conj (bil A f g) = bil A g f := by
  unfold bil
  rw [map_sum]
  simp only [map_sum, map_mul, conj_conj]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => ?_
  have h : conj (A b a) = A a b := hA.apply a b
  rw [h]
  ring

/-- The wave equation `i ∂_τ Ψ = -i c ∑ₗ αₗ ∂ₗ Ψ + M Ψ` on all of `P`. -/
def FirstOrderEq (τ : P) (e : κ → P) (c : ℝ) (α : κ → Matrix σ σ ℂ) (M : P → Matrix σ σ ℂ) (Ψ : σ → P → ℂ) : Prop :=
  ∀ p a, I * D τ (Ψ a) p = ∑ l, -I * c * (∑ b, α l a b * D (e l) (Ψ b) p) + ∑ b, M p a b * Ψ b p

/-- The configuration-space density `Ψ†Ψ`. -/
def cdens (Ψ : σ → P → ℂ) (p : P) : ℝ :=
  (∑ a, conj (Ψ a p) * Ψ a p).re

/-- The configuration-space current `c Ψ†αₗΨ` along the spatial direction `l`. -/
def ccur (c : ℝ) (α : κ → Matrix σ σ ℂ) (Ψ : σ → P → ℂ) (l : κ) (p : P) : ℝ :=
  (c * bil (α l) (fun a => Ψ a p) (fun b => Ψ b p)).re

/-- Canonical momentum density along the direction `w`: `Im Ψ† ∂_w Ψ`. -/
noncomputable def cmom (Ψ : σ → P → ℂ) (w : P) (p : P) : ℝ :=
  (∑ a, conj (Ψ a p) * D w (Ψ a) p).im

/-- Canonical momentum flux: momentum along `w` carried along the spatial direction `l`, `c Im Ψ†αₗ ∂_w Ψ`. -/
noncomputable def cflux (c : ℝ) (α : κ → Matrix σ σ ℂ) (Ψ : σ → P → ℂ) (w : P) (l : κ) (p : P) : ℝ :=
  (c * bil (α l) (fun a => Ψ a p) (fun b => D w (Ψ b) p)).im

/-- The force density of the multiplication operator: `-Re Ψ† (∂_w M) Ψ`. -/
noncomputable def cforce (M : P → Matrix σ σ ℂ) (Ψ : σ → P → ℂ) (w : P) (p : P) : ℝ :=
  -(bil (Matrix.of fun a b => D w (fun q => M q a b) p) (fun a => Ψ a p) (fun b => Ψ b p)).re

theorem contDiff_bil {A : Matrix σ σ ℂ} {f g : σ → P → ℂ} {m : WithTop ℕ∞} (hf : ∀ a, ContDiff ℝ m (f a))
    (hg : ∀ a, ContDiff ℝ m (g a)) : ContDiff ℝ m (fun p => bil A (fun a => f a p) (fun b => g b p)) :=
  ContDiff.sum fun a _ => ContDiff.sum fun b _ => ((contDiff_conj (hf a)).mul contDiff_const).mul (hg b)

theorem D_bil (A : Matrix σ σ ℂ) {f g : σ → P → ℂ} {p : P} (hf : ∀ a, Differentiable ℝ (f a))
    (hg : ∀ a, Differentiable ℝ (g a)) (v : P) :
    D v (fun q => bil A (fun a => f a q) (fun b => g b q)) p
      = bil A (fun a => D v (f a) p) (fun b => g b p) + bil A (fun a => f a p) (fun b => D v (g b) p) := by
  have h1 : ∀ a b, DifferentiableAt ℝ (fun q => conj (f a q) * A a b) p := fun a b =>
    ((differentiable_conj (hf a)) p).mul_const _
  have h2 : ∀ a b, DifferentiableAt ℝ (fun q => conj (f a q) * A a b * g b q) p := fun a b =>
    (h1 a b).mul (hg b p)
  unfold bil
  rw [D_sum v _ fun a _ => DifferentiableAt.fun_sum fun b _ => h2 a b, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [D_sum v _ fun b _ => h2 a b, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun b _ => ?_
  rw [D_mul v (h1 a b) (hg b p), D_mul v (differentiable_conj (hf a) p) (differentiableAt_const _), D_const,
    D_conj v (hf a p)]
  ring

variable {τ : P} {e : κ → P} {c : ℝ} {α : κ → Matrix σ σ ℂ} {M : P → Matrix σ σ ℂ} {Ψ : σ → P → ℂ}

theorem FirstOrderEq.time (h : FirstOrderEq τ e c α M Ψ) (p : P) (a : σ) :
    D τ (Ψ a) p = -c * (∑ l, ∑ b, α l a b * D (e l) (Ψ b) p) - I * ∑ b, M p a b * Ψ b p := by
  have h' := h p a
  rw [← Finset.mul_sum] at h'
  linear_combination (-I) * h' + (D τ (Ψ a) p + c * (∑ l, ∑ b, α l a b * D (e l) (Ψ b) p)) * I_mul_I

/-- The pairing of `Φ` with the equation: `∑ₐ conj Φₐ ∂_τ Ψₐ` in terms of the space derivatives. -/
theorem FirstOrderEq.pair (h : FirstOrderEq τ e c α M Ψ) (p : P) (Φ : σ → ℂ) :
    ∑ a, conj (Φ a) * D τ (Ψ a) p
      = -c * (∑ l, bil (α l) Φ (fun b => D (e l) (Ψ b) p)) - I * bil (M p) Φ (fun b => Ψ b p) := by
  have e1 : ∑ l, bil (α l) Φ (fun b => D (e l) (Ψ b) p)
      = ∑ a, conj (Φ a) * ∑ l, ∑ b, α l a b * D (e l) (Ψ b) p := by
    unfold bil
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun l _ => by
      rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun b _ => by ring
  have e2 : bil (M p) Φ (fun b => Ψ b p) = ∑ a, conj (Φ a) * ∑ b, M p a b * Ψ b p := by
    unfold bil
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun b _ => by ring
  rw [e1, e2, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [h.time p a]
  ring

/-- **Configuration-space continuity** for a first-order equation with Hermitian `αₗ` and `M`:
`∂_τ (Ψ†Ψ) + ∑ₗ ∂ₗ (c Ψ†αₗΨ) = 0`. -/
theorem firstOrder_continuity (hα : ∀ l, (α l).IsHermitian) (hM : ∀ p, (M p).IsHermitian)
    (hΨ : ∀ a, Differentiable ℝ (Ψ a)) (h : FirstOrderEq τ e c α M Ψ) (p : P) :
    D τ (cdens Ψ) p + ∑ l, D (e l) (ccur c α Ψ l) p = 0 := by
  set X := ∑ a, conj (Ψ a p) * D τ (Ψ a) p with hX
  set Z := fun l => bil (α l) (fun a => Ψ a p) (fun b => D (e l) (Ψ b) p) with hZ
  have hd : ∀ a, DifferentiableAt ℝ (fun q => conj (Ψ a q) * Ψ a q) p := fun a =>
    (differentiable_conj (hΨ a) p).mul (hΨ a p)
  have t : D τ (cdens Ψ) p = (conj X + X).re := by
    unfold cdens
    rw [D_re τ (DifferentiableAt.fun_sum fun a _ => hd a), D_sum τ _ fun a _ => hd a, hX, map_sum,
      ← Finset.sum_add_distrib]
    congr 1
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [D_mul τ (differentiable_conj (hΨ a) p) (hΨ a p), D_conj τ (hΨ a p), map_mul, conj_conj]
    ring
  have s : ∀ l, D (e l) (ccur c α Ψ l) p = (c * (conj (Z l) + Z l)).re := by
    intro l
    have db : DifferentiableAt ℝ (fun q => bil (α l) (fun a => Ψ a q) (fun b => Ψ b q)) p := by
      unfold bil
      exact DifferentiableAt.fun_sum fun a _ => DifferentiableAt.fun_sum fun b _ =>
        ((differentiable_conj (hΨ a) p).mul_const _).mul (hΨ b p)
    unfold ccur
    rw [D_re (e l) (db.const_mul _), D_const_mul (e l) _ db, D_bil (α l) hΨ hΨ, hZ]
    simp only
    rw [conj_bil (hα l)]
  have eX : X = -c * (∑ l, Z l) - I * bil (M p) (fun a => Ψ a p) (fun b => Ψ b p) := h.pair p _
  have rM : conj (bil (M p) (fun a => Ψ a p) (fun b => Ψ b p)) = bil (M p) (fun a => Ψ a p) (fun b => Ψ b p) :=
    conj_bil (hM p) _ _
  rw [t]
  simp only [s]
  rw [← re_sum, ← add_re, ← Finset.mul_sum, Finset.sum_add_distrib, ← map_sum, eX]
  simp only [map_sub, map_mul, map_neg, conj_ofReal, conj_I, rM]
  rw [show ∀ z m : ℂ, -(c : ℂ) * conj z - -I * m + (-(c : ℂ) * z - I * m) + (c : ℂ) * (conj z + z) = 0 from
    fun z m => by ring, zero_re]

/-- **Configuration-space force balance** (canonical tensor) for a first-order equation:
`∂_τ g_w + ∑ₗ ∂ₗ Π_wl = -Re Ψ†(∂_w M)Ψ`, for any direction `w`. -/
theorem firstOrder_force (hα : ∀ l, (α l).IsHermitian) (hM : ∀ p, (M p).IsHermitian)
    (hMd : ∀ a b, Differentiable ℝ (fun q => M q a b)) (hΨ : ∀ a, ContDiff ℝ 2 (Ψ a))
    (h : FirstOrderEq τ e c α M Ψ) (w : P) (p : P) :
    D τ (cmom Ψ w) p + ∑ l, D (e l) (cflux c α Ψ w l) p = cforce M Ψ w p := by
  have hΨ1 : ∀ a, Differentiable ℝ (Ψ a) := fun a => (hΨ a).differentiable two_ne_zero
  have hDw : ∀ a, Differentiable ℝ (D w (Ψ a)) := fun a =>
    (contDiff_D (hΨ a) (m := 1) (by norm_num) w).differentiable one_ne_zero
  have hMΨ : ∀ a b, DifferentiableAt ℝ (fun q => M q a b * Ψ b q) p := fun a b => (hMd a b p).mul (hΨ1 b p)
  set X := ∑ a, conj (Ψ a p) * D τ (D w (Ψ a)) p with hX
  set Y := ∑ a, conj (D τ (Ψ a) p) * D w (Ψ a) p with hY
  set Z := fun l => bil (α l) (fun a => D (e l) (Ψ a) p) (fun b => D w (Ψ b) p) with hZ
  set W := fun l => bil (α l) (fun a => Ψ a p) (fun b => D (e l) (D w (Ψ b)) p) with hW
  set N := bil (Matrix.of fun a b => D w (fun q => M q a b) p) (fun a => Ψ a p) (fun b => Ψ b p) with hN
  set R := bil (M p) (fun a => Ψ a p) (fun b => D w (Ψ b) p) with hR
  have hd : ∀ a, DifferentiableAt ℝ (fun q => conj (Ψ a q) * D w (Ψ a) q) p := fun a =>
    (differentiable_conj (hΨ1 a) p).mul (hDw a p)
  have t : D τ (cmom Ψ w) p = (Y + X).im := by
    unfold cmom
    rw [D_im τ (DifferentiableAt.fun_sum fun a _ => hd a), D_sum τ _ fun a _ => hd a, hX, hY,
      ← Finset.sum_add_distrib]
    congr 1
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [D_mul τ (differentiable_conj (hΨ1 a) p) (hDw a p), D_conj τ (hΨ1 a p)]
  have s : ∀ l, D (e l) (cflux c α Ψ w l) p = (c * (Z l + W l)).im := by
    intro l
    have db : DifferentiableAt ℝ (fun q => bil (α l) (fun a => Ψ a q) (fun b => D w (Ψ b) q)) p := by
      unfold bil
      exact DifferentiableAt.fun_sum fun a _ => DifferentiableAt.fun_sum fun b _ =>
        ((differentiable_conj (hΨ1 a) p).mul_const _).mul (hDw b p)
    unfold cflux
    rw [D_im (e l) (db.const_mul _), D_const_mul (e l) _ db, D_bil (α l) hΨ1 hDw]
  -- the derivative of the equation along `w`
  have dEq : ∀ a, D τ (D w (Ψ a)) p
      = -c * (∑ l, ∑ b, α l a b * D (e l) (D w (Ψ b)) p)
        - I * ∑ b, (D w (fun q => M q a b) p * Ψ b p + M p a b * D w (Ψ b) p) := by
    intro a
    have de : ∀ l b, DifferentiableAt ℝ (D (e l) (Ψ b)) p := fun l b =>
      ((contDiff_D (hΨ b) (m := 1) (by norm_num) (e l)).differentiable one_ne_zero) p
    have d1 : ∀ l b, DifferentiableAt ℝ (fun q => α l a b * D (e l) (Ψ b) q) p := fun l b => (de l b).const_mul _
    have d2 : DifferentiableAt ℝ (fun q => ∑ l, ∑ b, α l a b * D (e l) (Ψ b) q) p :=
      DifferentiableAt.fun_sum fun l _ => DifferentiableAt.fun_sum fun b _ => d1 l b
    have d3 : DifferentiableAt ℝ (fun q => ∑ b, M q a b * Ψ b q) p := DifferentiableAt.fun_sum fun b _ => hMΨ a b
    have f : D τ (Ψ a) = fun q => -c * (∑ l, ∑ b, α l a b * D (e l) (Ψ b) q) - I * ∑ b, M q a b * Ψ b q :=
      funext fun q => h.time q a
    rw [D_comm (hΨ a) τ w, f, D_sub w (d2.const_mul _) (d3.const_mul _), D_const_mul w _ d2, D_const_mul w _ d3,
      D_sum w _ fun l _ => DifferentiableAt.fun_sum fun b _ => d1 l b, D_sum w _ fun b _ => hMΨ a b]
    congr 2
    · refine Finset.sum_congr rfl fun l _ => ?_
      rw [D_sum w _ fun b _ => d1 l b]
      refine Finset.sum_congr rfl fun b _ => ?_
      rw [D_const_mul w _ (de l b), D_comm (hΨ b) w (e l)]
    · exact Finset.sum_congr rfl fun b _ => D_mul w (hMd a b p) (hΨ1 b p)
  have eX : X = -c * (∑ l, W l) - I * (N + R) := by
    have e1 : ∑ l, W l = ∑ a, conj (Ψ a p) * ∑ l, ∑ b, α l a b * D (e l) (D w (Ψ b)) p := by
      simp only [hW, bil]
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun a _ => ?_
      rw [Finset.mul_sum]
      exact Finset.sum_congr rfl fun l _ => by
        rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun b _ => by ring
    have e2 : N + R = ∑ a, conj (Ψ a p) * ∑ b, (D w (fun q => M q a b) p * Ψ b p + M p a b * D w (Ψ b) p) := by
      simp only [hN, hR, bil, of_apply]
      rw [← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun a _ => ?_
      rw [Finset.mul_sum, ← Finset.sum_add_distrib]
      exact Finset.sum_congr rfl fun b _ => by ring
    rw [hX, e1, e2, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [dEq a]
    ring
  have eY : Y = -c * (∑ l, Z l) + I * R := by
    have k := congrArg conj (h.pair p (fun a => D w (Ψ a) p))
    simp only [map_sum, map_mul, conj_conj, map_sub, map_neg, conj_ofReal, conj_I] at k
    rw [conj_bil (hM p), ← hR] at k
    rw [hY]
    refine (Finset.sum_congr rfl fun a _ => mul_comm _ _).trans (k.trans ?_)
    simp only [conj_bil (hα _), hZ]
    ring
  rw [t]
  simp only [s]
  rw [← im_sum, ← add_im, ← Finset.mul_sum, Finset.sum_add_distrib, eX, eY]
  unfold cforce
  rw [← hN, show ∀ z u : ℂ, -(c : ℂ) * z + I * R + (-(c : ℂ) * u - I * (N + R)) + (c : ℂ) * (z + u) = -(I * N) from
    fun z u => by ring, neg_im, I_mul_im]

/-! ### The Schroedinger equation -/

/-- `i ∂_τ ψ_a = -(1/2) ∑ₗ ∂ₗ∂ₗ ψ_a + V ψ_a` for every spin component `a`, with a spin-independent real `V`. -/
def SchroedingerEq (τ : P) (e : κ → P) (V : P → ℝ) (ψ : σ → P → ℂ) : Prop :=
  ∀ a p, I * D τ (ψ a) p = -(1 / 2) * (∑ l, D (e l) (D (e l) (ψ a)) p) + V p * ψ a p

/-- Configuration-space current `Im ψ† ∂ₗ ψ`. -/
noncomputable def scur (e : κ → P) (ψ : σ → P → ℂ) (l : κ) (p : P) : ℝ :=
  cmom ψ (e l) p

/-- The stress `σ(w, l) = (1/4) ∂_w ∂ₗ ρ - Re ∂_w ψ† ∂ₗ ψ`. -/
noncomputable def sstress (e : κ → P) (ψ : σ → P → ℂ) (w : P) (l : κ) (p : P) : ℝ :=
  1 / 4 * D w (D (e l) (cdens ψ)) p - (∑ a, conj (D w (ψ a) p) * D (e l) (ψ a) p).re

variable {V : P → ℝ} {ψ : σ → P → ℂ}

theorem SchroedingerEq.time (h : SchroedingerEq τ e V ψ) (a : σ) :
    D τ (ψ a) = fun p => I / 2 * (∑ l, D (e l) (D (e l) (ψ a)) p) - I * (V p * ψ a p) := by
  funext p
  linear_combination (-I) * h a p + (D τ (ψ a) p) * I_mul_I

theorem contDiff_cdens {m : WithTop ℕ∞} (hψ : ∀ a, ContDiff ℝ m (ψ a)) : ContDiff ℝ m (cdens ψ) :=
  reCLM.contDiff.comp (ContDiff.sum fun a _ => (contDiff_conj (hψ a)).mul (hψ a))

/-- **Configuration-space continuity** for the Schroedinger equation. -/
theorem schroedinger_continuity (hψ : ∀ a, ContDiff ℝ 2 (ψ a)) (h : SchroedingerEq τ e V ψ) (p : P) :
    D τ (cdens ψ) p + ∑ l, D (e l) (scur e ψ l) p = 0 := by
  have hψ1 : ∀ a, Differentiable ℝ (ψ a) := fun a => (hψ a).differentiable two_ne_zero
  have hD : ∀ a w, Differentiable ℝ (D w (ψ a)) := fun a w =>
    (contDiff_D (hψ a) (m := 1) (by norm_num) w).differentiable one_ne_zero
  have hd : ∀ a, DifferentiableAt ℝ (fun q => conj (ψ a q) * ψ a q) p := fun a =>
    (differentiable_conj (hψ1 a) p).mul (hψ1 a p)
  have t : D τ (cdens ψ) p = ∑ a, (conj (D τ (ψ a) p) * ψ a p + conj (ψ a p) * D τ (ψ a) p).re := by
    unfold cdens
    rw [D_re τ (DifferentiableAt.fun_sum fun a _ => hd a), D_sum τ _ fun a _ => hd a, re_sum]
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [D_mul τ (differentiable_conj (hψ1 a) p) (hψ1 a p), D_conj τ (hψ1 a p)]
  have s : ∀ l, D (e l) (scur e ψ l) p
      = ∑ a, (conj (D (e l) (ψ a) p) * D (e l) (ψ a) p + conj (ψ a p) * D (e l) (D (e l) (ψ a)) p).im := by
    intro l
    have d1 : ∀ a, DifferentiableAt ℝ (fun q => conj (ψ a q) * D (e l) (ψ a) q) p := fun a =>
      (differentiable_conj (hψ1 a) p).mul (hD a _ p)
    change D (e l) (fun q => (∑ a, conj (ψ a q) * D (e l) (ψ a) q).im) p = _
    rw [D_im (e l) (DifferentiableAt.fun_sum fun a _ => d1 a), D_sum (e l) _ fun a _ => d1 a, im_sum]
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [D_mul (e l) (differentiable_conj (hψ1 a) p) (hD a _ p), D_conj (e l) (hψ1 a p)]
  rw [t]
  simp only [s]
  rw [Finset.sum_comm, ← Finset.sum_add_distrib]
  refine Finset.sum_eq_zero fun a _ => ?_
  rw [h.time a]
  simp only
  rw [← im_sum, Finset.sum_add_distrib, ← Finset.mul_sum]
  set L := ∑ l, D (e l) (D (e l) (ψ a)) p with hL
  have z : (∑ l, conj (D (e l) (ψ a) p) * D (e l) (ψ a) p).im = 0 := by
    rw [im_sum]
    refine Finset.sum_eq_zero fun l _ => ?_
    simp [mul_im]
    ring
  rw [add_im, z, zero_add]
  simp only [map_sub, map_mul, conj_I, conj_ofReal, map_div₀, map_ofNat]
  simp [mul_re, mul_im, add_re, sub_re]
  ring

/-- **Configuration-space force balance** for the Schroedinger equation, along any direction `w`:
`∂_τ Im ψ†∂_wψ = -ρ ∂_w V + ∑ₗ ∂ₗ σ(w, l)`. -/
theorem schroedinger_force (hψ : ∀ a, ContDiff ℝ 3 (ψ a)) (hV : Differentiable ℝ V)
    (h : SchroedingerEq τ e V ψ) (w p : P) :
    D τ (cmom ψ w) p = -(cdens ψ p * D w V p) + ∑ l, D (e l) (sstress e ψ w l) p := by
  have h1 : ∀ a, Differentiable ℝ (ψ a) := fun a => (hψ a).differentiable (by norm_num)
  have c2 : ∀ a v, ContDiff ℝ 2 (D v (ψ a)) := fun a v => contDiff_D (hψ a) (by norm_num) v
  have d1 : ∀ a v, Differentiable ℝ (D v (ψ a)) := fun a v => (c2 a v).differentiable two_ne_zero
  have c11 : ∀ a v u, ContDiff ℝ 1 (D u (D v (ψ a))) := fun a v u => contDiff_D (c2 a v) (by norm_num) u
  have d2 : ∀ a v u, Differentiable ℝ (D u (D v (ψ a))) := fun a v u => (c11 a v u).differentiable one_ne_zero
  have dV : Differentiable ℝ (fun q => (V q : ℂ)) := ofRealCLM.differentiable.comp hV
  have DV : D w (fun q => (V q : ℂ)) p = ((D w V p : ℝ) : ℂ) := D_clm ofRealCLM w (hV p)
  -- second derivatives of the density
  have rho1 : ∀ l q, D (e l) (cdens ψ) q
      = (∑ a, (conj (D (e l) (ψ a) q) * ψ a q + conj (ψ a q) * D (e l) (ψ a) q)).re := by
    intro l q
    have d : ∀ a, DifferentiableAt ℝ (fun q => conj (ψ a q) * ψ a q) q := fun a =>
      (differentiable_conj (h1 a) q).mul (h1 a q)
    unfold cdens
    rw [D_re _ (DifferentiableAt.fun_sum fun a _ => d a), D_sum _ _ fun a _ => d a]
    congr 1
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [D_mul _ (differentiable_conj (h1 a) q) (h1 a q), D_conj _ (h1 a q)]
  have rho2 : ∀ l q, D w (D (e l) (cdens ψ)) q
      = (∑ a, (conj (D w (D (e l) (ψ a)) q) * ψ a q + conj (D (e l) (ψ a) q) * D w (ψ a) q
          + (conj (D w (ψ a) q) * D (e l) (ψ a) q + conj (ψ a q) * D w (D (e l) (ψ a)) q))).re := by
    intro l q
    have f : D (e l) (cdens ψ)
        = fun q => (∑ a, (conj (D (e l) (ψ a) q) * ψ a q + conj (ψ a q) * D (e l) (ψ a) q)).re := funext (rho1 l)
    have m1 : ∀ a, DifferentiableAt ℝ (fun q => conj (D (e l) (ψ a) q) * ψ a q) q := fun a =>
      (differentiable_conj (d1 a _) q).mul (h1 a q)
    have m2 : ∀ a, DifferentiableAt ℝ (fun q => conj (ψ a q) * D (e l) (ψ a) q) q := fun a =>
      (differentiable_conj (h1 a) q).mul (d1 a _ q)
    rw [f, D_re _ (DifferentiableAt.fun_sum fun a _ => (m1 a).fun_add (m2 a)),
      D_sum w (f := fun a q => conj (D (e l) (ψ a) q) * ψ a q + conj (ψ a q) * D (e l) (ψ a) q) _
        fun a _ => (m1 a).fun_add (m2 a)]
    congr 1
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [D_add w (m1 a) (m2 a), D_mul w (differentiable_conj (d1 a _) q) (h1 a q),
      D_mul w (differentiable_conj (h1 a) q) (d1 a _ q), D_conj w (d1 a _ q), D_conj w (h1 a q)]
  -- the flux term for one direction and one spin component
  set T : κ → σ → ℂ := fun l a =>
      1 / 4 * (D (e l) (fun q => conj (D w (D (e l) (ψ a)) q) * ψ a q + conj (D (e l) (ψ a) q) * D w (ψ a) q
          + (conj (D w (ψ a) q) * D (e l) (ψ a) q + conj (ψ a q) * D w (D (e l) (ψ a)) q)) p)
        - D (e l) (fun q => conj (D w (ψ a) q) * D (e l) (ψ a) q) p with hT
  have flux : ∀ l, D (e l) (sstress e ψ w l) p = ∑ a, (T l a).re := by
    intro l
    have g : ∀ a, DifferentiableAt ℝ (fun q => conj (D w (D (e l) (ψ a)) q) * ψ a q
        + conj (D (e l) (ψ a) q) * D w (ψ a) q
        + (conj (D w (ψ a) q) * D (e l) (ψ a) q + conj (ψ a q) * D w (D (e l) (ψ a)) q)) p := fun a =>
      (((differentiable_conj (d2 a (e l) w) p).mul (h1 a p)).add
        ((differentiable_conj (d1 a _) p).mul (d1 a w p))).add
        (((differentiable_conj (d1 a w) p).mul (d1 a _ p)).add
          ((differentiable_conj (h1 a) p).mul (d2 a (e l) w p)))
    have k : ∀ a, DifferentiableAt ℝ (fun q => conj (D w (ψ a) q) * D (e l) (ψ a) q) p := fun a =>
      (differentiable_conj (d1 a w) p).mul (d1 a _ p)
    have f : sstress e ψ w l = fun q => 1 / 4 * (∑ a, (conj (D w (D (e l) (ψ a)) q) * ψ a q
          + conj (D (e l) (ψ a) q) * D w (ψ a) q
          + (conj (D w (ψ a) q) * D (e l) (ψ a) q + conj (ψ a q) * D w (D (e l) (ψ a)) q))).re
        - (∑ a, conj (D w (ψ a) q) * D (e l) (ψ a) q).re := by
      funext q
      unfold sstress
      rw [rho2]
    have G := DifferentiableAt.fun_sum (u := Finset.univ) fun a _ => g a
    have K := DifferentiableAt.fun_sum (u := Finset.univ) fun a _ => k a
    have Gr : DifferentiableAt ℝ (fun q => (∑ a, (conj (D w (D (e l) (ψ a)) q) * ψ a q
          + conj (D (e l) (ψ a) q) * D w (ψ a) q
          + (conj (D w (ψ a) q) * D (e l) (ψ a) q + conj (ψ a q) * D w (D (e l) (ψ a)) q))).re) p :=
      reCLM.differentiableAt.comp p G
    have Kr : DifferentiableAt ℝ (fun q => (∑ a, conj (D w (ψ a) q) * D (e l) (ψ a) q).re) p :=
      reCLM.differentiableAt.comp p K
    rw [f, D_sub _ (Gr.const_mul _) Kr, D_const_mul _ _ Gr, D_re _ G, D_re _ K, D_sum _ _ fun a _ => g a,
      D_sum _ _ fun a _ => k a, re_sum, re_sum, Finset.mul_sum, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun a _ => ?_
    simp only [hT, sub_re]
    congr 1
    rw [show (1 / 4 : ℂ) = ((1 / 4 : ℝ) : ℂ) by norm_num, re_ofReal_mul]
  have dm : ∀ a, DifferentiableAt ℝ (fun q => conj (ψ a q) * D w (ψ a) q) p := fun a =>
    (differentiable_conj (h1 a) p).mul (d1 a w p)
  have t : D τ (cmom ψ w) p
      = ∑ a, (conj (D τ (ψ a) p) * D w (ψ a) p + conj (ψ a p) * D τ (D w (ψ a)) p).im := by
    change D τ (fun q => (∑ a, conj (ψ a q) * D w (ψ a) q).im) p = _
    rw [D_im _ (DifferentiableAt.fun_sum fun a _ => dm a), D_sum _ _ fun a _ => dm a, im_sum]
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [D_mul _ (differentiable_conj (h1 a) p) (d1 a w p), D_conj _ (h1 a p)]
  have rho0 : cdens ψ p * D w V p = ∑ a, ((conj (ψ a p) * ψ a p).re * D w V p) := by
    unfold cdens
    rw [re_sum, Finset.sum_mul]
  rw [t, rho0]
  simp only [flux]
  rw [Finset.sum_comm, ← Finset.sum_neg_distrib, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun a _ => ?_
  -- one spin component
  have lapd : ∀ l, DifferentiableAt ℝ (D (e l) (D (e l) (ψ a))) p := fun l => d2 a (e l) (e l) p
  have vd : DifferentiableAt ℝ (fun q => (V q : ℂ) * ψ a q) p := (dV p).mul (h1 a p)
  have lsum : DifferentiableAt ℝ (fun q => ∑ l, D (e l) (D (e l) (ψ a)) q) p :=
    DifferentiableAt.fun_sum fun l _ => lapd l
  have timew : D τ (D w (ψ a)) p = I / 2 * (∑ l, D w (D (e l) (D (e l) (ψ a))) p)
      - I * (((D w V p : ℝ) : ℂ) * ψ a p + (V p : ℂ) * D w (ψ a) p) := by
    rw [D_comm ((hψ a).of_le (by norm_num)) τ w, h.time a, D_sub w (lsum.const_mul _) (vd.const_mul _),
      D_const_mul w _ lsum, D_const_mul w _ vd, D_sum w _ fun l _ => lapd l, D_mul w (dV p) (h1 a p), DV]
  have Tl : ∀ l, T l a = 1 / 4 * (conj (D w (D (e l) (D (e l) (ψ a))) p) * ψ a p
        - conj (D (e l) (D (e l) (ψ a)) p) * D w (ψ a) p
        - conj (D w (ψ a) p) * D (e l) (D (e l) (ψ a)) p
        + conj (ψ a p) * D w (D (e l) (D (e l) (ψ a))) p)
      + (1 / 2 : ℂ) * (conj (D (e l) (ψ a) p) * D w (D (e l) (ψ a)) p
          - conj (D w (D (e l) (ψ a)) p) * D (e l) (ψ a) p
          + (conj (D (e l) (D (e l) (ψ a)) p) * D w (ψ a) p
            - conj (D w (ψ a) p) * D (e l) (D (e l) (ψ a)) p)) := by
    intro l
    have comm1 : D (e l) (D w (D (e l) (ψ a))) p = D w (D (e l) (D (e l) (ψ a))) p :=
      D_comm (c2 a (e l)) (e l) w p
    have comm2 : D (e l) (D w (ψ a)) p = D w (D (e l) (ψ a)) p := D_comm ((hψ a).of_le (by norm_num)) (e l) w p
    have a1 : DifferentiableAt ℝ (fun q => conj (D w (D (e l) (ψ a)) q) * ψ a q) p :=
      (differentiable_conj (d2 a (e l) w) p).mul (h1 a p)
    have a2 : DifferentiableAt ℝ (fun q => conj (D (e l) (ψ a) q) * D w (ψ a) q) p :=
      (differentiable_conj (d1 a _) p).mul (d1 a w p)
    have a3 : DifferentiableAt ℝ (fun q => conj (D w (ψ a) q) * D (e l) (ψ a) q) p :=
      (differentiable_conj (d1 a w) p).mul (d1 a _ p)
    have a4 : DifferentiableAt ℝ (fun q => conj (ψ a q) * D w (D (e l) (ψ a)) q) p :=
      (differentiable_conj (h1 a) p).mul (d2 a (e l) w p)
    simp only [hT]
    rw [D_add _ (a1.fun_add a2) (a3.fun_add a4), D_add _ a1 a2, D_add _ a3 a4,
      D_mul _ (differentiable_conj (d2 a (e l) w) p) (h1 a p),
      D_mul _ (differentiable_conj (d1 a _) p) (d1 a w p),
      D_mul _ (differentiable_conj (d1 a w) p) (d1 a _ p),
      D_mul _ (differentiable_conj (h1 a) p) (d2 a (e l) w p), D_conj _ (d2 a (e l) w p), D_conj _ (d1 a _ p),
      D_conj _ (d1 a w p), D_conj _ (h1 a p), comm1, comm2]
    ring
  set A := ∑ l, D (e l) (D (e l) (ψ a)) p with hA
  set B := ∑ l, D w (D (e l) (D (e l) (ψ a))) p with hB
  have skew : ∀ x y : ℂ, (conj x * y - conj y * x).re = 0 := by
    intro x y
    simp only [sub_re, mul_re, conj_re, conj_im]
    ring
  have sumT : ∑ l, (T l a).re = (1 / 4 * (conj B * ψ a p - conj A * D w (ψ a) p - conj (D w (ψ a) p) * A
      + conj (ψ a p) * B)).re := by
    have k : ∀ l, (T l a).re = (1 / 4 * (conj (D w (D (e l) (D (e l) (ψ a))) p) * ψ a p
        - conj (D (e l) (D (e l) (ψ a)) p) * D w (ψ a) p
        - conj (D w (ψ a) p) * D (e l) (D (e l) (ψ a)) p
        + conj (ψ a p) * D w (D (e l) (D (e l) (ψ a))) p)).re := by
      intro l
      rw [Tl l, add_re, show (1 / 2 : ℂ) = ((1 / 2 : ℝ) : ℂ) by norm_num, re_ofReal_mul, add_re, skew, skew,
        add_zero, mul_zero, add_zero]
    simp only [k, hA, hB, map_sum, Finset.sum_mul, Finset.mul_sum, ← Finset.sum_sub_distrib,
      ← Finset.sum_add_distrib, re_sum]
  have eτ : D τ (ψ a) p = I / 2 * A - I * (V p * ψ a p) := by rw [h.time a]
  rw [sumT, eτ, timew]
  simp only [map_sub, map_mul, conj_I, conj_ofReal, map_div₀, map_ofNat]
  rw [show (1 / 4 : ℂ) = ((1 / 4 : ℝ) : ℂ) by norm_num, re_ofReal_mul]
  simp only [div_ofNat, mul_re, mul_im, add_re, add_im, sub_re, sub_im, neg_re, neg_im, I_re, I_im, conj_re,
    conj_im, ofReal_re, ofReal_im, div_ofNat_re, div_ofNat_im]
  ring

end AimProofs.ManyBody
