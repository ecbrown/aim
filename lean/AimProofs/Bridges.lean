/- Copyright (C) 2026 Eric Brown -/
/-
Bridges between the layers: the Dirac equation in atomic units (`Open.DiracAt`) implies the covariant equation
used for the Lagrangian (`diracOp`), and the density of the J0 selector is the charge density of layer 0.
-/
import AimProofs.OpenRegion
import AimProofs.SelectorJ0

open MeasureTheory Filter Matrix Complex
open scoped Topology

namespace AimProofs.Bridge

open AimProofs.Open

variable {n : ℕ} {s : Type*} [Fintype s] [DecidableEq s]

/-- The covariant matrices built from `α` and `β`: `γ⁰ = β`, `γ^k = β α_k`. -/
def gammaOf (α : Fin (n + 1) → Matrix s s ℂ) (β : Matrix s s ℂ) : Option (Fin (n + 1)) → Matrix s s ℂ
  | none => β
  | some k => β * α k

/-- The covariant potential: `A_0 = φ`, `A_k = -A_k`, to be used with charge `-1`. -/
def potentialOf (A : Fin (n + 1) → ℝ × (Fin (n + 1) → ℝ) → ℝ) (φ : ℝ × (Fin (n + 1) → ℝ) → ℝ)
    (p : ℝ × (Fin (n + 1) → ℝ)) : Option (Fin (n + 1)) → ℝ
  | none => φ p
  | some k => -A k p

/-- The derivative values with respect to `x⁰ = t` and `x^k / c`. -/
noncomputable def derivativesOf (c : ℝ) (ψ : ℝ × (Fin (n + 1) → ℝ) → s → ℂ) (p : ℝ × (Fin (n + 1) → ℝ)) :
    Option (Fin (n + 1)) → s → ℂ
  | none => dt ψ p
  | some k => (c : ℂ) • dx k ψ p

/-- The atomic-unit Dirac equation implies the covariant equation, with mass term `c²` and charge `-1`. -/
theorem diracOp_of_diracAt (c : ℝ) (α : Fin (n + 1) → Matrix s s ℂ) (β : Matrix s s ℂ) (hβ2 : β * β = 1)
    (A : Fin (n + 1) → ℝ × (Fin (n + 1) → ℝ) → ℝ) (φ : ℝ × (Fin (n + 1) → ℝ) → ℝ)
    (ψ : ℝ × (Fin (n + 1) → ℝ) → s → ℂ) (p : ℝ × (Fin (n + 1) → ℝ)) (h : DiracAt c α β A φ ψ p) :
    diracOp (gammaOf α β) (potentialOf A φ p) (-1) (c ^ 2) (ψ p) (derivativesOf c ψ p) = 0 := by
  have hb := congrArg (fun v => β *ᵥ v) h
  simp only [mulVec_smul, mulVec_add, mulVec_sub, mulVec_sum, mulVec_mulVec, hβ2, one_mulVec] at hb
  unfold diracOp
  rw [Fintype.sum_option]
  simp only [gammaOf, potentialOf, derivativesOf, mulVec_sub, mulVec_smul]
  have e : ∀ k, I • (c : ℂ) • (β * α k) *ᵥ dx k ψ p - (((-1) * -A k p : ℝ) : ℂ) • (β * α k) *ᵥ ψ p
      = -((-(I * c)) • (β * α k) *ᵥ dx k ψ p + (A k p : ℂ) • (β * α k) *ᵥ ψ p) := by
    intro k
    rw [smul_smul, neg_one_mul, neg_neg, neg_smul]
    abel
  simp only [e, Finset.sum_neg_distrib]
  rw [hb]
  have f : (((-1) * φ p : ℝ) : ℂ) • β *ᵥ ψ p = -((φ p : ℂ) • β *ᵥ ψ p) := by
    rw [neg_one_mul, ofReal_neg, neg_smul]
  rw [f, ofReal_pow]
  abel

/-- The covariant matrices satisfy the condition used by the Lagrangian theorems when `α_k`, `β` are Hermitian
and `β² = 1`. -/
theorem gammaOf_condition (α : Fin (n + 1) → Matrix s s ℂ) (β : Matrix s s ℂ) (hα : ∀ k, (α k)ᴴ = α k)
    (hβ : βᴴ = β) (hβ2 : β * β = 1) (ν : Option (Fin (n + 1))) :
    (gammaOf α β ν)ᴴ * β = β * gammaOf α β ν := by
  cases ν with
  | none => simp [gammaOf, hβ]
  | some k =>
    simp only [gammaOf, conjTranspose_mul, hα, hβ]
    rw [Matrix.mul_assoc, hβ2, Matrix.mul_one, ← Matrix.mul_assoc, hβ2, Matrix.one_mul]

/-- **Regional Lagrangian under the atomic-unit equation**: on any set where the Dirac equation holds, the integral
of the symmetrised first-order Lagrangian density (written covariantly) is zero, for any measure. -/
theorem lagrangian_zero_of_diracAt (c : ℝ) (α : Fin (n + 1) → Matrix s s ℂ) (β : Matrix s s ℂ)
    (hα : ∀ k, (α k)ᴴ = α k) (hβ : βᴴ = β) (hβ2 : β * β = 1)
    (A : Fin (n + 1) → ℝ × (Fin (n + 1) → ℝ) → ℝ) (φ : ℝ × (Fin (n + 1) → ℝ) → ℝ)
    (ψ : ℝ × (Fin (n + 1) → ℝ) → s → ℂ) (μ : Measure (ℝ × (Fin (n + 1) → ℝ)))
    (Ω : Set (ℝ × (Fin (n + 1) → ℝ))) (_hψ : ∀ p ∈ Ω, DifferentiableAt ℝ ψ p)
    (heq : ∀ p ∈ Ω, DiracAt c α β A φ ψ p) :
    ∫ p in Ω, diracLagrangian (gammaOf α β) (potentialOf A φ p) (-1) (c ^ 2) (ψ p) (derivativesOf c ψ p)
      (diracBar β (ψ p)) (fun ν => diracBar β (derivativesOf c ψ p ν)) ∂μ = 0 :=
  setIntegral_eq_zero_of_forall_eq_zero fun p hp =>
    diracLagrangian_eq_zero_of_dirac β (gammaOf α β) (gammaOf_condition α β hα hβ hβ2) _ _ _ _ _
      (diracOp_of_diracAt c α β hβ2 A φ ψ p (heq p hp))

/-- The density of the J0 selector is the layer-0 number density of the spinor made of the two parts (the electron charge
density is its negative). -/
theorem j0_eq_density {m : ℕ} (st : Select.DiracState m) (t : ℝ) (x : Select.Space) :
    Select.j0 st x
      = Open.density (n := 2) (fun p => Sum.elim (st.large p.2) (st.small p.2)) (t, x) := by
  have h : ∀ z : ℂ, (star z * z).re = ‖z‖ ^ 2 := by
    intro z
    rw [Complex.sq_norm, Complex.normSq_apply]
    simp
  unfold Select.j0 Select.sqDensity Open.density dotProduct
  rw [re_sum, Fintype.sum_sum_type]
  simp only [Pi.star_apply, Sum.elim_inl, Sum.elim_inr, h]

end AimProofs.Bridge

namespace AimProofs.Select

variable {m : ℕ}

/-- **Zero flux passes to the limit at moving points**: if `∇J⁰` converges locally uniformly to `∇(φ†φ)` (assumed
here, not derived), points `x_c → x` and normals `n_c → n` satisfy `∇J⁰(x_c) · n_c = 0` for large `c`, then
`∇(φ†φ)(x) · n = 0`. -/
theorem zero_flux_limit_moving (family : ℝ → DiracState m) (φ : {φ : Two // ContDiff ℝ 2 φ})
    (h : TendstoLocallyUniformly (fun c => grad (j0 (family c))) (grad (sqDensity φ.1)) atTop)
    (xc : ℝ → Space) (x : Space) (hx : Tendsto xc atTop (𝓝 x))
    (nc : ℝ → Space) (n : Space) (hn : Tendsto nc atTop (𝓝 n))
    (hz : ∀ᶠ c in atTop, ∑ k, grad (j0 (family c)) (xc c) k * nc c k = 0) :
    ∑ k, grad (sqDensity φ.1) x k * n k = 0 := by
  have g : Tendsto (fun c => grad (j0 (family c)) (xc c)) atTop (𝓝 (grad (sqDensity φ.1) x)) :=
    h.tendsto_comp (contDiff_grad (contDiff_sqDensity φ.2)).continuous.continuousAt hx
  have t : Tendsto (fun c => ∑ k, grad (j0 (family c)) (xc c) k * nc c k) atTop
      (𝓝 (∑ k, grad (sqDensity φ.1) x k * n k)) :=
    tendsto_finsetSum _ fun k _ => (tendsto_pi_nhds.1 g k).mul (tendsto_pi_nhds.1 hn k)
  exact tendsto_nhds_unique t (tendsto_const_nhds.congr' (hz.mono fun c hc => hc.symm))

/-- The locally uniform hypothesis is met by the family with small part of order `1/c`. -/
theorem decayingState_locally_uniform :
    TendstoLocallyUniformly (fun c => grad (j0 (decayingState c))) (grad (sqDensity linearState.large)) atTop := by
  set g := grad (sqDensity linearState.large) with hg
  have cg : Continuous g := (contDiff_grad (contDiff_sqDensity linearState.large_smooth)).continuous
  have form : ∀ c x, grad (j0 (decayingState c)) x = g x + (c⁻¹ ^ 2 : ℝ) • g x := by
    intro c x
    have e : j0 (decayingState c) = fun y => sqDensity linearState.large y
        + c⁻¹ ^ 2 * sqDensity linearState.large y := by
      funext y
      change sqDensity linearState.large y + sqDensity (decayingState c).small y = _
      congr 1
      unfold sqDensity
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun a _ => ?_
      change ‖((c⁻¹ : ℝ) : ℂ) * linearState.large y a‖ ^ 2 = _
      rw [norm_mul, Complex.norm_real, Real.norm_eq_abs, mul_pow, sq_abs]
    have d : DifferentiableAt ℝ (sqDensity linearState.large) x :=
      (contDiff_sqDensity linearState.large_smooth).differentiable two_ne_zero x
    funext k
    unfold grad partialD
    rw [e, fderiv_fun_add d (d.const_mul _), fderiv_const_mul d]
    rfl
  rw [Metric.tendstoLocallyUniformly_iff]
  intro ε hε x
  refine ⟨{y | ‖g y‖ < ‖g x‖ + 1}, (isOpen_lt cg.norm continuous_const).mem_nhds (by rw [Set.mem_ofPred_eq]; exact lt_add_one _), ?_⟩
  have z : Tendsto (fun c : ℝ => c⁻¹ ^ 2 * (‖g x‖ + 1)) atTop (𝓝 0) := by
    simpa using ((tendsto_inv_atTop_zero (𝕜 := ℝ)).pow 2).mul_const (‖g x‖ + 1)
  refine (z.eventually (gt_mem_nhds hε)).mono fun c hc y hy => ?_
  rw [form, dist_self_add_right, norm_smul, Real.norm_eq_abs, abs_of_nonneg (sq_nonneg _)]
  exact lt_of_le_of_lt (mul_le_mul_of_nonneg_left (le_of_lt hy) (sq_nonneg _)) hc

end AimProofs.Select
