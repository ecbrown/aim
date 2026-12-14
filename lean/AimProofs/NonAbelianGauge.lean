/- Copyright (C) 2026 Eric Brown -/
import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith

open scoped ComplexInnerProductSpace

namespace AimProofs

/-- **Non-Abelian gauge cancellation.** For any Hermitian gauge connection component `A`
(`inner ℂ (A u) (v) = inner ℂ (u) (A v)`, representing `𝒜_μ = g_a A_μ^a T^a` in any unitary representation
of a compact gauge group) and covariant derivative `D_μ Φ = Φ' - i A Φ`, the gauge potential
cancels identically from `inner ℂ (Φ) (D_μ Φ) + inner ℂ (D_μ Φ) (Φ)`. -/
theorem nonabelian_gauge_cancels
    {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℂ V]
    (A : V →ₗ[ℂ] V) (hA : ∀ u v : V, inner ℂ (A u) (v) = inner ℂ (u) (A v))
    (Φ Φ' : V) :
    inner ℂ (Φ) (Φ' - Complex.I • A Φ) + inner ℂ (Φ' - Complex.I • A Φ) (Φ) =
      inner ℂ (Φ) (Φ') + inner ℂ (Φ') (Φ) := by
  have hI : (starRingEnd ℂ) Complex.I = -Complex.I := by
    apply Complex.ext <;> simp
  rw [inner_sub_right, inner_sub_left, inner_smul_right, inner_smul_left, hI, hA Φ Φ]
  ring

/-- **The non-Abelian amplitude channel (K3).** Under a local real rescaling `δΦ = ε Φ`,
every Hermitian non-Abelian gauge field drops out of the second-order boundary integrand
`inner ℂ (δΦ) (D_μ Φ) + inner ℂ (D_μ Φ) (δΦ)`, leaving `2 ε Reinner ℂ (Φ) (Φ') = ε ∂_μ(‖Φ‖²)`. -/
theorem nonabelian_scaling_channel
    {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℂ V]
    (A : V →ₗ[ℂ] V) (hA : ∀ u v : V, inner ℂ (A u) (v) = inner ℂ (u) (A v))
    (ε : ℝ) (Φ Φ' : V) :
    inner ℂ ((ε : ℂ) • Φ) (Φ' - Complex.I • A Φ) +
      inner ℂ (Φ' - Complex.I • A Φ) ((ε : ℂ) • Φ) =
      ((2 * ε * (inner ℂ (Φ) (Φ')).re : ℝ) : ℂ) := by
  have hε : (starRingEnd ℂ) (ε : ℂ) = (ε : ℂ) := by
    apply Complex.ext <;> simp
  rw [inner_smul_left, inner_smul_right, hε, ← mul_add,
    nonabelian_gauge_cancels A hA Φ Φ']
  have hre : inner ℂ (Φ) (Φ') + inner ℂ (Φ') (Φ) = ((2 * (inner ℂ (Φ) (Φ')).re : ℝ) : ℂ) := by
    rw [← inner_conj_symm Φ' Φ]
    apply Complex.ext <;> simp only [Complex.add_re, Complex.add_im, Complex.ofReal_re, Complex.ofReal_im, Complex.mul_re, Complex.mul_im, Complex.conj_re, Complex.conj_im, Complex.I_re, Complex.I_im, Complex.neg_re, Complex.neg_im] <;> ring
  rw [hre]
  push_cast
  ring

/-- **Non-Abelian gauge invariance of the modulus density.** Any local Hermitian generator
`T = θ^a(x) T^a` acting via `δΦ = -i T Φ` leaves `ρ = inner ℂ (Φ) (Φ)` pointwise invariant. -/
theorem nonabelian_gauge_preserves_density
    {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℂ V]
    (T : V →ₗ[ℂ] V) (hT : ∀ u v : V, inner ℂ (T u) (v) = inner ℂ (u) (T v)) (Φ : V) :
    inner ℂ ((-Complex.I) • T Φ) (Φ) + inner ℂ (Φ) ((-Complex.I) • T Φ) = 0 := by
  have hI : (starRingEnd ℂ) (-Complex.I) = Complex.I := by
    apply Complex.ext <;> simp
  rw [inner_smul_left, inner_smul_right, hI, hT Φ Φ]
  ring

/-- **The non-Abelian gauge/phase channel.** For `δΦ = -i T Φ`, the boundary integrand is
`-2 Iminner ℂ (T Φ) (D_μ Φ)`, the covariant Yang-Mills Noether current along generator `T`. -/
theorem nonabelian_gauge_channel
    {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℂ V]
    (T : V →ₗ[ℂ] V) (Φ DΦ : V) :
    inner ℂ ((-Complex.I) • T Φ) (DΦ) + inner ℂ (DΦ) ((-Complex.I) • T Φ) =
      ((-(2 * (inner ℂ (T Φ) (DΦ)).im) : ℝ) : ℂ) := by
  have hI : (starRingEnd ℂ) (-Complex.I) = Complex.I := by
    apply Complex.ext <;> simp
  rw [inner_smul_left, inner_smul_right, hI, ← inner_conj_symm DΦ (T Φ)]
  apply Complex.ext <;> simp only [Complex.add_re, Complex.add_im, Complex.ofReal_re, Complex.ofReal_im, Complex.mul_re, Complex.mul_im, Complex.conj_re, Complex.conj_im, Complex.I_re, Complex.I_im, Complex.neg_re, Complex.neg_im] <;> ring

/-- **Two-component Pauli Z0 parity-violation amplitude cancellation.** For a Hermitian spin
component `σ` and the real amplitude scaling `δψ = ε ψ`, the contact boundary flux
`(i/2)(⟪ψ, σ δψ⟫ - ⟪σ δψ, ψ⟫)` vanishes identically. -/
theorem pauli_pv_amplitude_cancels
    {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℂ V]
    (σ : V →ₗ[ℂ] V) (hσ : ∀ u v : V, inner ℂ (σ u) v = inner ℂ u (σ v))
    (ε : ℝ) (ψ : V) :
    (Complex.I / 2) * (inner ℂ ψ (σ ((ε : ℂ) • ψ)) - inner ℂ (σ ((ε : ℂ) • ψ)) ψ) = 0 := by
  have hε : (starRingEnd ℂ) (ε : ℂ) = (ε : ℂ) := by
    apply Complex.ext <;> simp
  rw [map_smul, inner_smul_right, inner_smul_left, hε, hσ ψ ψ]
  ring

/-- **Chiral Weyl states annihilate the scalar and pseudoscalar densities.** For `γ₅` Hermitian
anticommuting with `γ₀`, a chiral eigenstate `γ₅ ψ = s ψ` (`s = ±1`) has `⟪ψ, γ₀ ψ⟫ = 0` and
`i ⟪ψ, γ₀ γ₅ ψ⟫ = 0`, hence `ρ_prop = 0`, while `‖ψ‖² > 0` for `ψ ≠ 0`. -/
theorem chiral_proper_density_vanishes
    {W : Type*} [NormedAddCommGroup W] [InnerProductSpace ℂ W]
    (γ₀ γ₅ : W →ₗ[ℂ] W)
    (hγ₅ : ∀ u v : W, inner ℂ (γ₅ u) v = inner ℂ u (γ₅ v))
    (hanti : ∀ u : W, γ₀ (γ₅ u) = -γ₅ (γ₀ u))
    (ψ : W) (s : ℝ) (hs : s = 1 ∨ s = -1)
    (hchiral : γ₅ ψ = (s : ℂ) • ψ) :
    inner ℂ ψ (γ₀ ψ) = 0 ∧ Complex.I * inner ℂ ψ (γ₀ (γ₅ ψ)) = 0 ∧ (ψ ≠ 0 → 0 < ‖ψ‖ ^ 2) := by
  have hs_conj : (starRingEnd ℂ) (s : ℂ) = (s : ℂ) := by
    apply Complex.ext <;> simp
  have h1 : (s : ℂ) * inner ℂ ψ (γ₀ ψ) = -((s : ℂ) * inner ℂ ψ (γ₀ ψ)) := by
    calc (s : ℂ) * inner ℂ ψ (γ₀ ψ)
        = inner ℂ ψ ((s : ℂ) • γ₀ ψ) := (inner_smul_right ψ (γ₀ ψ) (s : ℂ)).symm
      _ = inner ℂ ψ (γ₀ ((s : ℂ) • ψ)) := by rw [map_smul]
      _ = inner ℂ ψ (γ₀ (γ₅ ψ)) := by rw [hchiral]
      _ = inner ℂ ψ (-γ₅ (γ₀ ψ)) := by rw [hanti ψ]
      _ = -inner ℂ ψ (γ₅ (γ₀ ψ)) := inner_neg_right ψ (γ₅ (γ₀ ψ))
      _ = -inner ℂ (γ₅ ψ) (γ₀ ψ) := by rw [hγ₅ ψ (γ₀ ψ)]
      _ = -inner ℂ ((s : ℂ) • ψ) (γ₀ ψ) := by rw [hchiral]
      _ = -((starRingEnd ℂ) (s : ℂ) * inner ℂ ψ (γ₀ ψ)) := by rw [inner_smul_left]
      _ = -((s : ℂ) * inner ℂ ψ (γ₀ ψ)) := by rw [hs_conj]
  have hs2 : (s : ℂ) * (s : ℂ) = 1 := by
    rcases hs with rfl | rfl <;> push_cast <;> ring
  have hneg : inner ℂ ψ (γ₀ ψ) = -inner ℂ ψ (γ₀ ψ) := by
    calc inner ℂ ψ (γ₀ ψ)
        = ((s : ℂ) * (s : ℂ)) * inner ℂ ψ (γ₀ ψ) := by rw [hs2, one_mul]
      _ = (s : ℂ) * ((s : ℂ) * inner ℂ ψ (γ₀ ψ)) := mul_assoc _ _ _
      _ = (s : ℂ) * -((s : ℂ) * inner ℂ ψ (γ₀ ψ)) := by rw [← h1]
      _ = -(((s : ℂ) * (s : ℂ)) * inner ℂ ψ (γ₀ ψ)) := by ring
      _ = -inner ℂ ψ (γ₀ ψ) := by rw [hs2, one_mul]
  have hS : inner ℂ ψ (γ₀ ψ) = 0 := by
    have h2 : (2 : ℂ) * inner ℂ ψ (γ₀ ψ) = 0 := by
      calc (2 : ℂ) * inner ℂ ψ (γ₀ ψ) = inner ℂ ψ (γ₀ ψ) - -inner ℂ ψ (γ₀ ψ) := by ring
        _ = 0 := by rw [← hneg]; ring
    exact (mul_eq_zero.mp h2).resolve_left (by norm_num)
  have hP : Complex.I * inner ℂ ψ (γ₀ (γ₅ ψ)) = 0 := by
    rw [hchiral, map_smul, inner_smul_right, hS, mul_zero, mul_zero]
  exact ⟨hS, hP, fun hψ => pow_pos (norm_pos_iff.mpr hψ) 2⟩

end AimProofs
