/- Copyright (C) 2026 Eric Brown -/
import AimProofs.SurfaceLaw
import Mathlib.Analysis.InnerProductSpace.LinearMap
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-!
# Lovelock-style uniqueness of the selector action and the zero-flux surface: the steps that are plain algebra

Gemini's coordinate-free dyadic derivation (`concordance/lovelock-dyadic-selector.md`, unreviewed) rests on a few
steps that are algebra and can be checked in Lean. This file proves those, and ties them to the surface law
(`SurfaceLaw`). It does not prove the derivation: the Bianchi-closure chain, Gleason/Busch and Haar, the
Melnikov formula and Poincaré–Hopf are not here (see the concordance for the list and the findings).

* `isotropic_vector_eq_zero`: **Lemma 1.4 of the derivation, stated correctly.** A vector built from a scalar and a
  linear map (the curvature dyadic) and equivariant under every isometry vanishes. The point reflection fixes the
  dyadic (even rank) and reverses the vector. It generalises `SurfaceLaw.covariant_at_zero`, which is the case
  with no dyadic.
* `kinetic_coefficients_unique`: **Lemma 2.1, the coefficient step.** If `κ₀ N + κ₂ g = g` on two states whose
  (particle number, kinetic integral) vectors are independent, then `κ₀ = 0` and `κ₂ = 1`.
* `critical_point_attractor_iff`, `critical_point_cage_iff`: **section 4.1.** For the three eigenvalues of a
  symmetric Hessian, all negative is equivalent to `I₁ < 0 ∧ I₂ > 0 ∧ I₃ < 0`, all positive to `I₁ > 0 ∧ I₂ > 0 ∧ I₃ > 0`.
* `zeroFlux_iff_J0`: **section 2.1.** `J⁰ = −(ħ²/4m) ∇ρ`, so `J⁰·n = 0 ↔ ∇ρ·n = 0` (a case of
  `SurfaceLaw.flux_iff_of_parallel`).
-/

namespace AimProofs.SelectorUniqueness

open InnerProductSpace

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- **Lemma 1.4, correctly stated.** A vector `V q F` built from a scalar `q` and a linear map `F` (the curvature
dyadic) that is equivariant under every linear isometry (`V q (R F R⁻¹) = R (V q F)`) is zero: the point reflection
`-1` fixes `F` (`(-1) F (-1)⁻¹ = F`) and sends the vector to its negative. -/
theorem isotropic_vector_eq_zero (V : ℝ → (E →ₗ[ℝ] E) → E)
    (hV : ∀ (R : E ≃ₗᵢ[ℝ] E) (q : ℝ) (F : E →ₗ[ℝ] E),
      V q (R.toLinearEquiv.toLinearMap ∘ₗ F ∘ₗ R.toLinearEquiv.symm.toLinearMap) = R (V q F))
    (q : ℝ) (F : E →ₗ[ℝ] E) : V q F = 0 := by
  have h := hV (LinearIsometryEquiv.neg ℝ) q F
  have hF : ((LinearIsometryEquiv.neg ℝ).toLinearEquiv.toLinearMap ∘ₗ F ∘ₗ
      (LinearIsometryEquiv.neg ℝ).toLinearEquiv.symm.toLinearMap) = F := by
    ext x
    simp
  rw [hF] at h
  simp only [LinearIsometryEquiv.coe_neg] at h
  have h2 : (2 : ℝ) • V q F = 0 := by
    rw [two_smul]
    nth_rewrite 2 [h]
    exact add_neg_cancel _
  exact (smul_eq_zero.mp h2).resolve_left (by norm_num)

/-- **Lemma 2.1, the coefficient step.** `T = κ₀ ρ + κ₂ G` with `∫T = ∫G` on all states: on two states whose
(particle number, kinetic integral) vectors `(N₁, g₁)`, `(N₂, g₂)` are independent, the coefficients are
`κ₀ = 0`, `κ₂ = 1`. -/
theorem kinetic_coefficients_unique {κ₀ κ₂ N₁ g₁ N₂ g₂ : ℝ}
    (hdet : N₁ * g₂ - N₂ * g₁ ≠ 0)
    (h₁ : κ₀ * N₁ + κ₂ * g₁ = g₁) (h₂ : κ₀ * N₂ + κ₂ * g₂ = g₂) : κ₀ = 0 ∧ κ₂ = 1 := by
  have e1 : κ₀ * (N₁ * g₂ - N₂ * g₁) = 0 := by linear_combination g₂ * h₁ - g₁ * h₂
  have e2 : (κ₂ - 1) * (N₁ * g₂ - N₂ * g₁) = 0 := by linear_combination N₁ * h₂ - N₂ * h₁
  refine ⟨(mul_eq_zero.mp e1).resolve_right hdet, ?_⟩
  have := (mul_eq_zero.mp e2).resolve_right hdet
  linarith

/-- **Section 4.1, attractors.** The three real eigenvalues of a symmetric Hessian are all negative exactly when the
invariants satisfy `I₁ < 0`, `I₂ > 0`, `I₃ < 0`. -/
theorem critical_point_attractor_iff (a b c : ℝ) :
    (a < 0 ∧ b < 0 ∧ c < 0) ↔
      (a + b + c < 0 ∧ a * b + b * c + c * a > 0 ∧ a * b * c < 0) := by
  constructor
  · rintro ⟨ha, hb, hc⟩
    refine ⟨by linarith, ?_, ?_⟩
    · nlinarith [mul_pos_of_neg_of_neg ha hb, mul_pos_of_neg_of_neg hb hc, mul_pos_of_neg_of_neg hc ha]
    · have := mul_pos_of_neg_of_neg ha hb
      nlinarith
  · rintro ⟨h1, h2, h3⟩
    -- the cubic (x-a)(x-b)(x-c) = x³ - I₁x² + I₂x - I₃ is positive for x ≥ 0
    have key : ∀ x : ℝ, 0 ≤ x → 0 < (x - a) * (x - b) * (x - c) := by
      intro x hx
      have : (x - a) * (x - b) * (x - c) =
          x ^ 3 - (a + b + c) * x ^ 2 + (a * b + b * c + c * a) * x - a * b * c := by ring
      rw [this]
      have hx2 : 0 ≤ x ^ 2 := sq_nonneg x
      have hx3 : 0 ≤ x ^ 3 := pow_nonneg hx 3
      nlinarith [mul_nonneg (le_of_lt (neg_pos.mpr h1)) hx2, mul_nonneg (le_of_lt h2) hx]
    refine ⟨?_, ?_, ?_⟩
    · by_contra h
      have := key a (not_lt.mp h)
      simp at this
    · by_contra h
      have := key b (not_lt.mp h)
      simp at this
    · by_contra h
      have := key c (not_lt.mp h)
      simp at this

/-- **Section 4.1, cages.** All three eigenvalues positive exactly when `I₁ > 0`, `I₂ > 0`, `I₃ > 0`. -/
theorem critical_point_cage_iff (a b c : ℝ) :
    (0 < a ∧ 0 < b ∧ 0 < c) ↔
      (0 < a + b + c ∧ 0 < a * b + b * c + c * a ∧ 0 < a * b * c) := by
  have h := critical_point_attractor_iff (-a) (-b) (-c)
  constructor
  · rintro ⟨ha, hb, hc⟩
    obtain ⟨h1, h2, h3⟩ := h.mp ⟨by linarith, by linarith, by linarith⟩
    refine ⟨by linarith, ?_, ?_⟩
    · nlinarith
    · nlinarith
  · rintro ⟨h1, h2, h3⟩
    obtain ⟨ha, hb, hc⟩ := h.mpr ⟨by linarith, by nlinarith, by nlinarith⟩
    exact ⟨by linarith, by linarith, by linarith⟩

/-- **Section 2.1.** With `J⁰ = −(ħ²/4m) ∇ρ` and a nonzero constant `ħ²/4m`, the zero-flux condition for `J⁰` is the
zero-flux condition for the gradient: a case of `SurfaceLaw.flux_iff_of_parallel`. -/
theorem zeroFlux_iff_J0 {c : ℝ} (hc : c ≠ 0) (g n : E) :
    ⟪(-c) • g, n⟫_ℝ = 0 ↔ ⟪g, n⟫_ℝ = 0 :=
  SurfaceLaw.flux_iff_of_parallel (h := -c) rfl (neg_ne_zero.mpr hc)

/-- **Spacetime, the first-order Dirac action (concordance, section 6).** The boundary term that a real local scaling
`ψ ↦ (1 + ε) ψ` leaves in the symmetrised first-order Dirac Lagrangian `(i/2)(ψ̄ γ^μ ∂_μ ψ − ∂_μ ψ̄ γ^μ ψ)` is
`(i/2)(∂_μ ε)(J^μ − conj J^μ)` with `J^μ = ψ̄ γ^μ ψ` real. It is zero: the amplitude channel is invisible to the
first-order action, so the condition `∇ρ·n = 0` cannot come from it. The phase channel leaves `α J^μ n_μ`. -/
theorem dirac_amplitude_boundary_term_vanishes (r : ℝ) :
    (Complex.I / 2) * ((r : ℂ) - (starRingEnd ℂ) (r : ℂ)) = 0 := by
  simp

end AimProofs.SelectorUniqueness
