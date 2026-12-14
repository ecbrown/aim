/- Copyright (C) 2026 Eric Brown -/
/-
Partial derivatives of complex fields on coordinate space, used by the other files in `AimProofs/Core/`.

Points are `Fin (n+1) → ℝ` (Cartesian coordinates, any dimension of at least one). Derivatives are real
(Fréchet) derivatives; no complex differentiability is assumed anywhere.
-/
import Mathlib.Analysis.Calculus.FDeriv.Symmetric
import Mathlib.Analysis.Complex.RealDeriv
import AimProofs.BoxFlux

open Complex ComplexConjugate Filter
open scoped Topology

namespace AimProofs.Core

variable {n : ℕ} {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F]

/-- Points of coordinate space. -/
abbrev Pt (n : ℕ) := Fin (n + 1) → ℝ

theorem contDiff_coord (k : Fin (n + 1)) {m : WithTop ℕ∞} : ContDiff ℝ m (fun x : Pt n => x k) :=
  (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin (n + 1) => ℝ) k).contDiff

/-- Partial derivative along coordinate `i` of a field with values in a real normed space. -/
noncomputable def pd (i : Fin (n + 1)) (f : Pt n → F) (x : Pt n) : F :=
  fderiv ℝ f x (Pi.single i 1)

theorem pd_eq_partialD (i : Fin (n + 1)) (f : Pt n → ℝ) : pd i f = partialD i f := rfl

theorem pd_congr {f g : Pt n → F} {x : Pt n} (h : f =ᶠ[𝓝 x] g) (i : Fin (n + 1)) : pd i f x = pd i g x := by
  unfold pd
  rw [h.fderiv_eq]

theorem pd_eventuallyEq {f g : Pt n → F} {x : Pt n} (h : f =ᶠ[𝓝 x] g) (i : Fin (n + 1)) :
    pd i f =ᶠ[𝓝 x] pd i g := by
  filter_upwards [h.eventuallyEq_nhds] with y hy
  exact pd_congr hy i

theorem pd_add {f g : Pt n → F} {x : Pt n} (hf : DifferentiableAt ℝ f x) (hg : DifferentiableAt ℝ g x)
    (i : Fin (n + 1)) : pd i (fun y => f y + g y) x = pd i f x + pd i g x := by
  unfold pd
  rw [fderiv_fun_add hf hg]
  rfl

theorem pd_sub {f g : Pt n → F} {x : Pt n} (hf : DifferentiableAt ℝ f x) (hg : DifferentiableAt ℝ g x)
    (i : Fin (n + 1)) : pd i (fun y => f y - g y) x = pd i f x - pd i g x := by
  unfold pd
  rw [fderiv_fun_sub hf hg]
  rfl

theorem pd_sum {ι : Type*} (s : Finset ι) {f : ι → Pt n → F} {x : Pt n}
    (hf : ∀ a ∈ s, DifferentiableAt ℝ (f a) x) (i : Fin (n + 1)) :
    pd i (fun y => ∑ a ∈ s, f a y) x = ∑ a ∈ s, pd i (f a) x := by
  unfold pd
  rw [fderiv_fun_sum hf]
  simp

theorem pd_mul {𝔸 : Type*} [NormedCommRing 𝔸] [NormedAlgebra ℝ 𝔸] {f g : Pt n → 𝔸} {x : Pt n}
    (hf : DifferentiableAt ℝ f x) (hg : DifferentiableAt ℝ g x) (i : Fin (n + 1)) :
    pd i (fun y => f y * g y) x = pd i f x * g x + f x * pd i g x := by
  unfold pd
  rw [fderiv_fun_mul hf hg]
  simp [mul_comm]
  ring

theorem pd_const_mul {𝔸 : Type*} [NormedCommRing 𝔸] [NormedAlgebra ℝ 𝔸] {f : Pt n → 𝔸} {x : Pt n}
    (hf : DifferentiableAt ℝ f x) (a : 𝔸) (i : Fin (n + 1)) :
    pd i (fun y => a * f y) x = a * pd i f x := by
  unfold pd
  rw [fderiv_const_mul hf]
  rfl

/-- A continuous real-linear map commutes with a partial derivative. -/
theorem pd_clm {G : Type*} [NormedAddCommGroup G] [NormedSpace ℝ G] (L : F →L[ℝ] G) {f : Pt n → F} {x : Pt n}
    (hf : DifferentiableAt ℝ f x) (i : Fin (n + 1)) : pd i (fun y => L (f y)) x = L (pd i f x) := by
  unfold pd
  rw [show (fun y => L (f y)) = L ∘ f from rfl, (L.hasFDerivAt.comp x hf.hasFDerivAt).fderiv]
  rfl

theorem pd_re {f : Pt n → ℂ} {x : Pt n} (hf : DifferentiableAt ℝ f x) (i : Fin (n + 1)) :
    pd i (fun y => (f y).re) x = (pd i f x).re :=
  pd_clm reCLM hf i

theorem pd_conj {f : Pt n → ℂ} {x : Pt n} (hf : DifferentiableAt ℝ f x) (i : Fin (n + 1)) :
    pd i (fun y => conj (f y)) x = conj (pd i f x) :=
  pd_clm (conjCLE : ℂ →L[ℝ] ℂ) hf i

theorem pd_ofReal {f : Pt n → ℝ} {x : Pt n} (hf : DifferentiableAt ℝ f x) (i : Fin (n + 1)) :
    pd i (fun y => (f y : ℂ)) x = ((pd i f x : ℝ) : ℂ) :=
  pd_clm ofRealCLM hf i

theorem differentiableAt_conj' {f : Pt n → ℂ} {x : Pt n} (hf : DifferentiableAt ℝ f x) :
    DifferentiableAt ℝ (fun y => conj (f y)) x :=
  (conjCLE : ℂ →L[ℝ] ℂ).differentiableAt.comp x hf

theorem differentiableAt_re' {f : Pt n → ℂ} {x : Pt n} (hf : DifferentiableAt ℝ f x) :
    DifferentiableAt ℝ (fun y => (f y).re) x :=
  reCLM.differentiableAt.comp x hf

theorem differentiableAt_ofReal' {f : Pt n → ℝ} {x : Pt n} (hf : DifferentiableAt ℝ f x) :
    DifferentiableAt ℝ (fun y => (f y : ℂ)) x :=
  ofRealCLM.differentiableAt.comp x hf

theorem contDiffAt_pd {m k : WithTop ℕ∞} {f : Pt n → F} {x : Pt n} (hf : ContDiffAt ℝ k f x) (h : m + 1 ≤ k)
    (i : Fin (n + 1)) : ContDiffAt ℝ m (pd i f) x :=
  (hf.fderiv_right (m := m) h).clm_apply contDiffAt_const

theorem contDiff_pd {m k : WithTop ℕ∞} {f : Pt n → F} (hf : ContDiff ℝ k f) (h : m + 1 ≤ k)
    (i : Fin (n + 1)) : ContDiff ℝ m (pd i f) :=
  (hf.fderiv_right (m := m) h).clm_apply contDiff_const

theorem eventually_differentiableAt {f : Pt n → F} {x : Pt n} {k : WithTop ℕ∞} (hf : ContDiffAt ℝ k f x)
    (hk : 1 ≤ k) : ∀ᶠ y in 𝓝 x, DifferentiableAt ℝ f y := by
  filter_upwards [(hf.of_le hk).eventually (by simp)] with y hy
  exact hy.differentiableAt (by simp)

/-- Mixed partial derivatives of a twice continuously differentiable field commute. -/
theorem pd_comm {f : Pt n → F} {x : Pt n} (hf : ContDiffAt ℝ 2 f x) (i j : Fin (n + 1)) :
    pd i (pd j f) x = pd j (pd i f) x := by
  have hd : DifferentiableAt ℝ (fderiv ℝ f) x :=
    (hf.fderiv_right (m := 1) (by norm_num)).differentiableAt (by simp)
  have key : ∀ a b : Fin (n + 1), pd a (pd b f) x
      = fderiv ℝ (fderiv ℝ f) x (Pi.single a 1) (Pi.single b 1) := by
    intro a b
    change fderiv ℝ (fun y => fderiv ℝ f y (Pi.single b 1)) x (Pi.single a 1) = _
    rw [fderiv_clm_apply hd (differentiableAt_const _)]
    simp
  rw [key, key]
  exact (hf.isSymmSndFDerivAt (by simp)).eq _ _

/-- The derivative of `Re (conj f * g)`. -/
theorem pd_re_conj_mul {f g : Pt n → ℂ} {x : Pt n} (hf : DifferentiableAt ℝ f x) (hg : DifferentiableAt ℝ g x)
    (i : Fin (n + 1)) :
    pd i (fun y => (conj (f y) * g y).re) x = (conj (pd i f x) * g x + conj (f x) * pd i g x).re := by
  have hc : DifferentiableAt ℝ (fun y => conj (f y)) x := differentiableAt_conj' hf
  rw [pd_re (f := fun y => conj (f y) * g y) (hc.mul hg), pd_mul (f := fun y => conj (f y)) hc hg, pd_conj hf]

/-- First derivative of `|ψ|²`. -/
theorem pd_normSq {ψ : Pt n → ℂ} {x : Pt n} (hψ : DifferentiableAt ℝ ψ x) (i : Fin (n + 1)) :
    pd i (fun y => normSq (ψ y)) x = 2 * (conj (ψ x) * pd i ψ x).re := by
  have : (fun y => normSq (ψ y)) = fun y => (conj (ψ y) * ψ y).re := by
    funext y
    simp [normSq_apply, mul_re]
  rw [this, pd_re_conj_mul hψ hψ]
  simp [mul_re]
  ring

/-- Second derivative of `|ψ|²`. -/
theorem pd_pd_normSq {ψ : Pt n → ℂ} {x : Pt n} (hψ : ContDiffAt ℝ 2 ψ x) (i j : Fin (n + 1)) :
    pd i (pd j (fun y => normSq (ψ y))) x
      = 2 * (conj (pd i ψ x) * pd j ψ x + conj (ψ x) * pd i (pd j ψ) x).re := by
  have h1 : pd j (fun y => normSq (ψ y)) =ᶠ[𝓝 x] fun y => 2 * (conj (ψ y) * pd j ψ y).re := by
    filter_upwards [eventually_differentiableAt hψ (by norm_num)] with y hy
    exact pd_normSq hy j
  have hd : DifferentiableAt ℝ ψ x := hψ.differentiableAt (by simp)
  have hdj : DifferentiableAt ℝ (pd j ψ) x :=
    (contDiffAt_pd (m := 1) hψ (by norm_num) j).differentiableAt (by simp)
  have hm : DifferentiableAt ℝ (fun y => (conj (ψ y) * pd j ψ y).re) x :=
    differentiableAt_re' (f := fun y => conj (ψ y) * pd j ψ y) ((differentiableAt_conj' hd).mul hdj)
  rw [pd_congr h1, pd_const_mul hm, pd_re_conj_mul hd hdj]

end AimProofs.Core
