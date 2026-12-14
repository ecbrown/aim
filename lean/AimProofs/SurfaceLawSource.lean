/- Copyright (C) 2026 Eric Brown -/
import AimProofs.DiracActionVariations

/-!
# The surface law, part 5: the electron source of the potential is `ψ†ψ`

For the minimally coupled Dirac field the coupling to the potential in the first-order Lagrangian density is
`-q Σ_μ A_μ ψ̄ γ^μ ψ` (`diracLagrangian`). Two statements follow, by algebra and by one integral.

* **The time component of the current.** If `γ⁰` squares to the identity, `ψ̄ γ⁰ ψ = ψ† ψ = Σ_a |ψ_a|²`: a
  nonnegative real number, zero only for the zero spinor (a node of the density).
* **The variation of the action with respect to the potential.** Along `A_μ + ε δA_μ` the Dirac action of a box is
  exactly affine in `ε`, with slope `-q ∫ Σ_μ δA_μ ψ̄ γ^μ ψ`. For a variation of the time component alone,
  `δA_μ = χ` at the time index and `0` elsewhere, the slope is `∫ χ (-q ψ† ψ)`: the source that the variation
  of the matter action with respect to the time component of the potential contributes, in the frame whose time
  direction is the index of `γ⁰`, is `-q ψ†ψ`, minus the charge density `q ψ†ψ`.

This is the matter action only. No action for the electromagnetic field is formalized here, so Gauss's law itself
is not derived: that the stationarity of the full action with respect to `A_0` equates `∇·E/4π` with `q ψ†ψ` is the
statement of the Maxwell equations with the Dirac current as source (register entries D1 and E6). That the atoms
are the basins of this source density is the selector postulate (E9), which is not proved.
-/

open MeasureTheory Set Matrix Complex
open AimProofs AimProofs.Action

namespace AimProofs.SurfaceLaw

section Algebra

variable {s : Type*} [Fintype s]

/-- **`ψ̄ γ⁰ ψ = ψ† ψ`.** If `γ⁰ γ⁰ = 1`, the Dirac adjoint `ψ† γ⁰` contracted with `γ⁰ ψ` is `ψ† ψ`. -/
theorem diracBar_dotProduct_self [DecidableEq s] (γ0 : Matrix s s ℂ) (C1_sq : γ0 * γ0 = 1) (v : s → ℂ) :
    diracBar γ0 v ⬝ᵥ (γ0 *ᵥ v) = star v ⬝ᵥ v := by
  rw [diracBar, ← Matrix.dotProduct_mulVec, Matrix.mulVec_mulVec, C1_sq, Matrix.one_mulVec]

/-- **`ψ† ψ` is the sum of the squared moduli of the components**, a real number. -/
theorem star_dotProduct_self_eq (v : s → ℂ) : star v ⬝ᵥ v = ((∑ a, ‖v a‖ ^ 2 : ℝ) : ℂ) := by
  rw [dotProduct]
  push_cast
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [Pi.star_apply, Complex.star_def]
  exact Complex.conj_mul' (v a)

/-- **The density is a nonnegative real number.** -/
theorem star_dotProduct_self_nonneg (v : s → ℂ) : (star v ⬝ᵥ v).im = 0 ∧ 0 ≤ (star v ⬝ᵥ v).re := by
  rw [star_dotProduct_self_eq, Complex.ofReal_im, Complex.ofReal_re]
  exact ⟨rfl, Finset.sum_nonneg fun a _ => sq_nonneg _⟩

/-- **The density vanishes only for the zero spinor.** -/
theorem star_dotProduct_self_eq_zero_iff (v : s → ℂ) : star v ⬝ᵥ v = 0 ↔ v = 0 := by
  rw [star_dotProduct_self_eq, Complex.ofReal_eq_zero,
    Finset.sum_eq_zero_iff_of_nonneg fun a _ => sq_nonneg ‖v a‖]
  simp [funext_iff]

/-- **The time component of the Dirac current is the density.** If the time index `i₀` carries `γ⁰`
(`γ i₀ = γ0`, `γ0 γ0 = 1`), then `ψ̄ γ^{i₀} ψ = ψ† ψ = Σ_a |ψ_a|²` at every point. -/
theorem diracCurrent_time_eq [DecidableEq s] {d : Type*} (γ0 : Matrix s s ℂ) (γ : d → Matrix s s ℂ) (i₀ : d)
    (hγ : γ i₀ = γ0) (C1_sq : γ0 * γ0 = 1) (ψ : (d → ℝ) → s → ℂ) (x : d → ℝ) :
    diracCurrent γ0 γ ψ i₀ x = ((∑ a, ‖ψ x a‖ ^ 2 : ℝ) : ℂ) := by
  unfold diracCurrent
  rw [hγ, diracBar_dotProduct_self γ0 C1_sq, star_dotProduct_self_eq]

end Algebra

section Potential

variable {n : ℕ} {s : Type*} [Fintype s]
  (γ0 : Matrix s s ℂ) (γ : Fin (n + 1) → Matrix s s ℂ)
  (A δA : Fin (n + 1) → (Fin (n + 1) → ℝ) → ℝ) (q m : ℝ)

/-- The Dirac current `ψ̄ γ^μ ψ` of a continuous spinor field is continuous. -/
theorem continuous_diracCurrent {ψ : (Fin (n + 1) → ℝ) → s → ℂ} (F1_psi : Continuous ψ) (μ : Fin (n + 1)) :
    Continuous (diracCurrent γ0 γ ψ μ) :=
  (continuous_diracBar γ0 F1_psi).dotProduct (continuous_const.matrix_mulVec F1_psi)

/-- **The Lagrangian density is affine in the potential.** Replacing `A_μ` by `A_μ + ε δA_μ` changes the density by
`-ε q Σ_μ δA_μ ψ̄ γ^μ ψ`, at every point. -/
theorem lag_potential_shift (ψ : (Fin (n + 1) → ℝ) → s → ℂ) (ε : ℝ) (x : Fin (n + 1) → ℝ) :
    lag γ0 γ (fun ν y => A ν y + ε * δA ν y) q m ψ x
      = lag γ0 γ A q m ψ x - (ε : ℂ) * q * ∑ ν, (δA ν x : ℂ) * diracCurrent γ0 γ ψ ν x := by
  unfold lag crossL diracLagrangian diracCurrent
  have key : ∀ μ : Fin (n + 1),
      ((q * (A μ x + ε * δA μ x) : ℝ) : ℂ) * (diracBar γ0 (ψ x) ⬝ᵥ (γ μ *ᵥ ψ x))
        = ((q * A μ x : ℝ) : ℂ) * (diracBar γ0 (ψ x) ⬝ᵥ (γ μ *ᵥ ψ x))
          + (ε : ℂ) * q * ((δA μ x : ℂ) * (diracBar γ0 (ψ x) ⬝ᵥ (γ μ *ᵥ ψ x))) := by
    intro μ
    push_cast
    ring
  simp only [key, Finset.sum_add_distrib, ← Finset.mul_sum]
  ring

/-- **The Dirac action of a box is exactly affine in the potential.** Along `A + ε δA` it equals its value at `A` minus
`ε q ∫ Σ_μ δA_μ ψ̄ γ^μ ψ`. -/
theorem diracAction_potential_shift (F1_A : ∀ ν, Continuous (A ν)) (F1_dA : ∀ ν, Continuous (δA ν))
    (a b : Fin (n + 1) → ℝ) (ψ : (Fin (n + 1) → ℝ) → s → ℂ) (F1_psi : ContDiff ℝ 1 ψ) (ε : ℝ) :
    diracAction γ0 γ (fun ν y => A ν y + ε * δA ν y) q m a b ψ
      = diracAction γ0 γ A q m a b ψ
        - (ε : ℂ) * q * ∫ x in Icc a b, ∑ ν, (δA ν x : ℂ) * diracCurrent γ0 γ ψ ν x := by
  have c0 : Continuous (lag γ0 γ A q m ψ) := continuous_crossL γ0 γ A q m F1_A F1_psi F1_psi
  have c1 : Continuous (fun x => ∑ ν, (δA ν x : ℂ) * diracCurrent γ0 γ ψ ν x) :=
    continuous_finsetSum _ fun ν _ =>
      (continuous_ofReal.comp (F1_dA ν)).mul (continuous_diracCurrent γ0 γ F1_psi.continuous ν)
  unfold diracAction
  rw [setIntegral_congr_fun measurableSet_Icc fun x _ => lag_potential_shift γ0 γ A δA q m ψ ε x,
    integral_sub c0.integrableOn_Icc (c1.integrableOn_Icc.const_mul ((ε : ℂ) * q)), integral_const_mul]

/-- **The slope of the Dirac action in the direction `δA` of the potential.** At every `ε` the derivative of
`ε ↦ S[A + ε δA]` is `-q ∫ Σ_μ δA_μ ψ̄ γ^μ ψ`. -/
theorem hasDerivAt_diracAction_potential (F1_A : ∀ ν, Continuous (A ν)) (F1_dA : ∀ ν, Continuous (δA ν))
    (a b : Fin (n + 1) → ℝ) (ψ : (Fin (n + 1) → ℝ) → s → ℂ) (F1_psi : ContDiff ℝ 1 ψ) (ε : ℝ) :
    HasDerivAt (fun t : ℝ => diracAction γ0 γ (fun ν y => A ν y + t * δA ν y) q m a b ψ)
      (-(q : ℂ) * ∫ x in Icc a b, ∑ ν, (δA ν x : ℂ) * diracCurrent γ0 γ ψ ν x) ε := by
  set K : ℂ := ∫ x in Icc a b, ∑ ν, (δA ν x : ℂ) * diracCurrent γ0 γ ψ ν x with hK
  have e : (fun t : ℝ => diracAction γ0 γ (fun ν y => A ν y + t * δA ν y) q m a b ψ)
      = fun t : ℝ => diracAction γ0 γ A q m a b ψ - (t : ℂ) * ((q : ℂ) * K) := by
    funext t
    rw [diracAction_potential_shift γ0 γ A δA q m F1_A F1_dA a b ψ F1_psi t, mul_assoc]
  rw [e]
  have h1 : HasDerivAt (fun t : ℝ => (t : ℂ)) 1 ε := by
    simpa using (hasDerivAt_id ε).ofReal_comp
  have h2 := (h1.mul_const ((q : ℂ) * K)).const_sub (diracAction γ0 γ A q m a b ψ)
  refine h2.congr_deriv ?_
  ring

/-- **The source of the time component.** Let the index `i₀` carry `γ⁰` (`γ i₀ = γ0`, `γ0 γ0 = 1`) and vary only
`A_{i₀}`, by `ε χ`. At every `ε` the slope of the Dirac action of the box is `∫ χ (-q ψ† ψ)`: the source that the
action contributes to the equation for the time component of the potential is `-q ψ† ψ`, proportional to the density
`ψ† ψ`, with the factor `-q` (minus the charge). -/
theorem hasDerivAt_diracAction_timeComponent [DecidableEq s] (i₀ : Fin (n + 1)) (hγ : γ i₀ = γ0)
    (C1_sq : γ0 * γ0 = 1) (F1_A : ∀ ν, Continuous (A ν)) (χ : (Fin (n + 1) → ℝ) → ℝ) (F1_chi : Continuous χ)
    (a b : Fin (n + 1) → ℝ) (ψ : (Fin (n + 1) → ℝ) → s → ℂ) (F1_psi : ContDiff ℝ 1 ψ) (ε : ℝ) :
    HasDerivAt
      (fun t : ℝ => diracAction γ0 γ (fun ν y => A ν y + t * (if ν = i₀ then χ y else 0)) q m a b ψ)
      (∫ x in Icc a b, (χ x : ℂ) * (-(q : ℂ) * (star (ψ x) ⬝ᵥ ψ x))) ε := by
  have F1_dA : ∀ ν, Continuous (fun y : Fin (n + 1) → ℝ => if ν = i₀ then χ y else 0) := fun ν => by
    by_cases h : ν = i₀
    · simpa [h] using F1_chi
    · simpa [h] using continuous_const
  have h := hasDerivAt_diracAction_potential γ0 γ A (fun ν y => if ν = i₀ then χ y else 0) q m F1_A F1_dA a b
    ψ F1_psi ε
  have pt : ∀ x, ∑ ν, (((if ν = i₀ then χ x else 0 : ℝ)) : ℂ) * diracCurrent γ0 γ ψ ν x
      = (χ x : ℂ) * (star (ψ x) ⬝ᵥ ψ x) := by
    intro x
    rw [Finset.sum_eq_single i₀]
    · simp only [↓reduceIte]
      unfold diracCurrent
      rw [hγ, diracBar_dotProduct_self γ0 C1_sq]
    · intro ν _ hν
      simp only [hν, ↓reduceIte]
      simp
    · intro hi
      exact absurd (Finset.mem_univ i₀) hi
  refine h.congr_deriv ?_
  rw [setIntegral_congr_fun measurableSet_Icc fun x _ => pt x, ← integral_const_mul]
  refine setIntegral_congr_fun measurableSet_Icc fun x _ => ?_
  ring

end Potential

end AimProofs.SurfaceLaw
