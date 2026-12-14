/- Copyright (C) 2026 Eric Brown -/
/-
The hypotheses of the basin integral theorems are met by the two-centre density of `Basins/Examples`
(`exp(-((x₀² - 1)² + x₁² + x₂²))`, two atoms of positive volume); and three of the hypotheses cannot be
dropped: two shown on the density `(1 + |x|²)^(-1/2)`, completeness of the flow on `x' = x²`.
These densities are mathematical examples, not solutions of a molecular Schroedinger equation.
-/
import Mathlib.Analysis.SpecialFunctions.Gaussian.GaussianIntegral
import Mathlib.MeasureTheory.Integral.Pi
import Mathlib.Analysis.SpecialFunctions.JapaneseBracket
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import AimProofs.BasinsExamples
import AimProofs.BasinIntState

open MeasureTheory Filter Set Metric
open scoped Topology NNReal
open AimProofs.Basins AimProofs.OpenAtom
open AimProofs.Select (Space)

namespace AimProofs.BasinInt

/-! ### Two tools -/

theorem opNorm_le_sum {n : ℕ} (L : (Fin n → ℝ) →L[ℝ] (Fin n → ℝ)) {c : ℝ} (c0 : 0 ≤ c)
    (h : ∀ i j, |L (Pi.single j 1) i| ≤ c) : ‖L‖ ≤ n * c := by
  refine ContinuousLinearMap.opNorm_le_bound _ (mul_nonneg (Nat.cast_nonneg n) c0) fun v => ?_
  refine (pi_norm_le_iff_of_nonneg (mul_nonneg (mul_nonneg (Nat.cast_nonneg n) c0) (norm_nonneg v))).2 fun i => ?_
  have e : L v i = ∑ j, v j * L (Pi.single j 1) i := by
    conv_lhs => rw [pi_eq_sum_univ' v]
    simp only [map_sum, map_smul, Finset.sum_apply, Pi.smul_apply, smul_eq_mul]
  rw [e]
  refine (norm_sum_le _ _).trans ?_
  have : ∀ j : Fin n, ‖v j * L (Pi.single j 1) i‖ ≤ ‖v‖ * c := fun j => by
    rw [norm_mul]
    exact mul_le_mul (norm_le_pi_norm v j) (by rw [Real.norm_eq_abs]; exact h i j) (norm_nonneg _) (norm_nonneg _)
  refine (Finset.sum_le_sum fun j _ => this j).trans_eq ?_
  rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
  ring

theorem tame_of_entries {n : ℕ} {V : (Fin n → ℝ) → (Fin n → ℝ)} (s : ContDiff ℝ 1 V) {M c : ℝ} (c0 : 0 ≤ c)
    (hM : ∀ x, ‖V x‖ ≤ M) (hc : ∀ x i j, |fderiv ℝ V x (Pi.single j 1) i| ≤ c) : Tame V := by
  refine ⟨s, ⟨M, hM⟩, (n * c).toNNReal, lipschitzWith_of_nnNorm_fderiv_le (s.differentiable one_ne_zero) fun x => ?_⟩
  have p : (0 : ℝ) ≤ n * c := mul_nonneg (Nat.cast_nonneg n) c0
  rw [← NNReal.coe_le_coe, coe_nnNorm, Real.coe_toNNReal _ p]
  exact opNorm_le_sum _ c0 (hc x)

theorem fderiv_pi_entry {n : ℕ} {V : (Fin n → ℝ) → (Fin n → ℝ)} {x : Fin n → ℝ} (h : DifferentiableAt ℝ V x)
    {i : Fin n} {L : (Fin n → ℝ) →L[ℝ] ℝ} (d : HasFDerivAt (fun y => V y i) L x) (v : Fin n → ℝ) :
    fderiv ℝ V x v i = L v := by
  have : HasFDerivAt (fun y => V y i) ((ContinuousLinearMap.proj i).comp (fderiv ℝ V x)) x :=
    (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin n => ℝ) i).hasFDerivAt.comp x h.hasFDerivAt
  exact congrArg (fun L : (Fin n → ℝ) →L[ℝ] ℝ => L v) (this.unique d)

/-! ### The two-centre density -/

/-- The components of `∇ρ / ρ`. -/
def twoP (x : Space) : Fin 3 → ℝ :=
  ![-(4 * x 0 * (x 0 ^ 2 - 1)), -(2 * x 1), -(2 * x 2)]

theorem two_component (i : Fin 3) : (fun x => Basins.gradient twoDensity x i) = fun x => twoDensity x * twoP x i := by
  funext x
  rw [gradient_two]
  rfl

theorem contDiff_twoP (i : Fin 3) : ContDiff ℝ 2 fun x => twoP x i := by
  have c := Basins.contDiff_coord
  fin_cases i
  · exact ((contDiff_const.mul (c 0)).mul (((c 0).pow 2).sub contDiff_const)).neg
  · exact (contDiff_const.mul (c 1)).neg
  · exact (contDiff_const.mul (c 2)).neg

theorem contDiff_gradient_two : ContDiff ℝ 1 (Basins.gradient twoDensity) :=
  Basins.contDiff_gradient contDiff_twoDensity

/-- The Gaussian that bounds the two-centre density and its derivatives. -/
noncomputable def gaussW (x : Space) : ℝ :=
  Real.exp (-ballQ x / 2)

theorem integrable_gaussW : Integrable gaussW := by
  have one : Integrable fun t : ℝ => Real.exp (-(1 / 2) * t ^ 2) := integrable_exp_neg_mul_sq (by norm_num)
  have := MeasureTheory.Integrable.fintype_prod (ι := Fin 3) (f := fun _ t => Real.exp (-(1 / 2) * t ^ 2))
    (μ := fun _ => volume) fun _ => one
  refine this.congr (Eventually.of_forall fun x => ?_)
  dsimp only
  rw [gaussW, ← Real.exp_sum, Fin.sum_univ_three, ballQ]
  ring_nf

theorem gaussW_le_one (x : Space) : gaussW x ≤ 1 := by
  rw [gaussW, Real.exp_le_one_iff]
  unfold ballQ
  nlinarith [sq_nonneg (x 0), sq_nonneg (x 1), sq_nonneg (x 2)]

theorem two_weight : ∃ C : ℝ, 0 ≤ C ∧ ∀ x, (1 + ballQ x) ^ 4 * twoDensity x ≤ C * gaussW x := by
  refine ⟨4096 * Real.exp (1 / 2) * Real.exp (5 / 4), by positivity, fun x => ?_⟩
  have S : 0 ≤ ballQ x := by
    unfold ballQ
    positivity
  have a : (1 + ballQ x) ^ 4 ≤ 4096 * (Real.exp (1 / 2) * Real.exp (ballQ x / 2)) := by
    have l : (1 + ballQ x) / 8 ≤ Real.exp ((1 + ballQ x) / 8) := by
      linarith [Real.add_one_le_exp ((1 + ballQ x) / 8)]
    have p := pow_le_pow_left₀ (by positivity) l 4
    rw [← Real.exp_nat_mul, div_pow] at p
    have e : ((4 : ℕ) : ℝ) * ((1 + ballQ x) / 8) = 1 / 2 + ballQ x / 2 := by
      push_cast
      ring
    rw [e, Real.exp_add, div_le_iff₀ (by norm_num)] at p
    linarith [p]
  have b : twoDensity x ≤ Real.exp (5 / 4) * Real.exp (-ballQ x) := by
    unfold twoDensity
    rw [← Real.exp_add, Real.exp_le_exp]
    unfold twoQ ballQ
    nlinarith [sq_nonneg (x 0 ^ 2 - 3 / 2)]
  have c : Real.exp (ballQ x / 2) * Real.exp (-ballQ x) = gaussW x := by
    rw [gaussW, ← Real.exp_add]
    ring_nf
  refine (mul_le_mul a b (Real.exp_pos _).le (by positivity)).trans_eq ?_
  rw [← c]
  ring

theorem abs_coord_le (x : Space) (i : Fin 3) : |x i| ≤ 1 + ballQ x ∧ x i ^ 2 ≤ ballQ x := by
  have s : x i ^ 2 ≤ ballQ x := by
    unfold ballQ
    fin_cases i <;> simp <;> nlinarith [sq_nonneg (x 0), sq_nonneg (x 1), sq_nonneg (x 2)]
  refine ⟨?_, s⟩
  nlinarith [sq_abs (x i), sq_nonneg (|x i| - 1), abs_nonneg (x i)]

theorem abs_twoP_le (x : Space) (i : Fin 3) : |twoP x i| ≤ 4 * (1 + ballQ x) ^ 2 := by
  have S : 0 ≤ ballQ x := by
    unfold ballQ
    positivity
  have h0 := abs_coord_le x 0
  have q : |x 0 ^ 2 - 1| ≤ 1 + ballQ x := by
    rw [abs_le]
    constructor <;> nlinarith [sq_nonneg (x 0), h0.2]
  have lin : ∀ k : Fin 3, |-(2 * x k)| ≤ 4 * (1 + ballQ x) ^ 2 := by
    intro k
    rw [abs_neg, abs_mul, abs_two]
    nlinarith [(abs_coord_le x k).1]
  fin_cases i
  · change |-(4 * x 0 * (x 0 ^ 2 - 1))| ≤ _
    rw [abs_neg, abs_mul, abs_mul, show |(4 : ℝ)| = 4 by norm_num]
    nlinarith [mul_le_mul h0.1 q (abs_nonneg _) (by linarith : (0 : ℝ) ≤ 1 + ballQ x)]
  · exact lin 1
  · exact lin 2

/-- The derivative of a component of `∇ρ / ρ`. -/
theorem fderiv_twoP (x : Space) (i j : Fin 3) :
    |fderiv ℝ (fun y => twoP y i) x (Pi.single j 1)| ≤ 12 * (1 + ballQ x) := by
  have S : 0 ≤ ballQ x := by
    unfold ballQ
    positivity
  have c : ∀ k : Fin 3, HasFDerivAt (fun y : Space => y k) (ContinuousLinearMap.proj k) x :=
    fun k => (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) k).hasFDerivAt
  have one : ∀ k : Fin 3, |(Pi.single j 1 : Space) k| ≤ 1 := by
    intro k
    by_cases e : k = j
    · subst e
      simp
    · simp [e]
  have lin : ∀ k : Fin 3, |fderiv ℝ (fun y : Space => -(2 * y k)) x (Pi.single j 1)| ≤ 12 * (1 + ballQ x) := by
    intro k
    have d : HasFDerivAt (fun y : Space => -(2 * y k)) (-((2 : ℝ) • ContinuousLinearMap.proj k)) x :=
      ((c k).const_mul 2).neg
    rw [d.fderiv, _root_.neg_apply, _root_.smul_apply, ContinuousLinearMap.proj_apply, smul_eq_mul, abs_neg,
      abs_mul, abs_two]
    nlinarith [one k]
  fin_cases i
  · change |fderiv ℝ (fun y : Space => -(4 * y 0 * (y 0 ^ 2 - 1))) x (Pi.single j 1)| ≤ _
    have e : (fun y : Space => -(4 * y 0 * (y 0 ^ 2 - 1))) = fun y => 4 * y 0 - 4 * y 0 ^ 3 := by
      funext y
      ring
    have d : HasFDerivAt (fun y : Space => 4 * y 0 - 4 * y 0 ^ 3) _ x :=
      ((c 0).const_mul 4).sub (((c 0).pow 3).const_mul 4)
    have f : fderiv ℝ (fun y : Space => 4 * y 0 - 4 * y 0 ^ 3) x (Pi.single j 1)
        = (4 - 12 * x 0 ^ 2) * (Pi.single j 1 : Space) 0 := by
      rw [d.fderiv]
      simp [_root_.sub_apply, _root_.smul_apply]
      ring
    rw [e, f, abs_mul]
    have a : |4 - 12 * x 0 ^ 2| ≤ 12 * (1 + ballQ x) := by
      rw [abs_le]
      constructor <;> nlinarith [sq_nonneg (x 0), (abs_coord_le x 0).2]
    nlinarith [mul_le_mul a (one 0) (abs_nonneg _) (by linarith : (0 : ℝ) ≤ 12 * (1 + ballQ x))]
  · exact lin 1
  · exact lin 2

theorem two_bounds : ∃ C : ℝ, 0 ≤ C ∧ (∀ x, ‖Basins.gradient twoDensity x‖ ≤ C * gaussW x) ∧
    ∀ x i j, |fderiv ℝ (Basins.gradient twoDensity) x (Pi.single j 1) i| ≤ C * gaussW x := by
  obtain ⟨C, C0, hC⟩ := two_weight
  have S : ∀ x : Space, 1 ≤ 1 + ballQ x := fun x => by
    unfold ballQ
    nlinarith [sq_nonneg (x 0), sq_nonneg (x 1), sq_nonneg (x 2)]
  have ρ : ∀ x, 0 < twoDensity x := fun x => Real.exp_pos _
  have w : ∀ x, 0 ≤ gaussW x := fun x => (Real.exp_pos _).le
  refine ⟨28 * C, by linarith, fun x => ?_, fun x i j => ?_⟩
  · refine (pi_norm_le_iff_of_nonneg (mul_nonneg (by linarith) (w x))).2 fun i => ?_
    rw [congrFun (two_component i) x, Real.norm_eq_abs, abs_mul, abs_of_pos (ρ x)]
    have a : |twoP x i| ≤ 28 * (1 + ballQ x) ^ 4 :=
      (abs_twoP_le x i).trans (mul_le_mul (by norm_num) (pow_le_pow_right₀ (S x) (by norm_num))
        (by positivity) (by norm_num))
    have := mul_le_mul_of_nonneg_left a (ρ x).le
    linarith [hC x]
  · have dρ : HasFDerivAt twoDensity (fderiv ℝ twoDensity x) x :=
      (contDiff_twoDensity.differentiable two_ne_zero x).hasFDerivAt
    have dP : HasFDerivAt (fun y => twoP y i) (fderiv ℝ (fun y => twoP y i) x) x :=
      ((contDiff_twoP i).differentiable two_ne_zero x).hasFDerivAt
    have d : HasFDerivAt (fun y => Basins.gradient twoDensity y i)
        (twoDensity x • fderiv ℝ (fun y => twoP y i) x + twoP x i • fderiv ℝ twoDensity x) x := by
      rw [two_component]
      exact dρ.mul dP
    rw [fderiv_pi_entry (contDiff_gradient_two.differentiable one_ne_zero x) d]
    have g : fderiv ℝ twoDensity x (Pi.single j 1) = twoDensity x * twoP x j := congrFun (two_component j) x
    rw [_root_.add_apply, _root_.smul_apply, _root_.smul_apply, smul_eq_mul, smul_eq_mul, g]
    have e : twoDensity x * fderiv ℝ (fun y => twoP y i) x (Pi.single j 1) + twoP x i * (twoDensity x * twoP x j)
        = twoDensity x * (fderiv ℝ (fun y => twoP y i) x (Pi.single j 1) + twoP x i * twoP x j) := by ring
    rw [e, abs_mul, abs_of_pos (ρ x)]
    have a : |fderiv ℝ (fun y => twoP y i) x (Pi.single j 1) + twoP x i * twoP x j| ≤ 28 * (1 + ballQ x) ^ 4 := by
      refine (abs_add_le _ _).trans ?_
      have p : 1 + ballQ x ≤ (1 + ballQ x) ^ 4 := le_self_pow₀ (S x) (by norm_num)
      have q : |twoP x i * twoP x j| ≤ 16 * (1 + ballQ x) ^ 4 := by
        rw [abs_mul]
        refine (mul_le_mul (abs_twoP_le x i) (abs_twoP_le x j) (abs_nonneg _) (by positivity)).trans_eq ?_
        ring
      linarith [fderiv_twoP x i j]
    have := mul_le_mul_of_nonneg_left a (ρ x).le
    linarith [hC x]

theorem two_tame : Tame (Basins.gradient twoDensity) := by
  obtain ⟨C, C0, hg, hh⟩ := two_bounds
  have w : ∀ x, C * gaussW x ≤ C := fun x => mul_le_of_le_one_right C0 (gaussW_le_one x)
  exact tame_of_entries contDiff_gradient_two C0 (fun x => (hg x).trans (w x)) fun x i j => (hh x i j).trans (w x)

theorem two_integrable_gradient : Integrable (Basins.gradient twoDensity) := by
  obtain ⟨C, _, hg, _⟩ := two_bounds
  exact (integrable_gaussW.const_mul C).mono' contDiff_gradient_two.continuous.aestronglyMeasurable
    (Eventually.of_forall hg)

theorem two_integrable_laplacian : Integrable (laplacian twoDensity) := by
  obtain ⟨C, _, _, hh⟩ := two_bounds
  refine (integrable_gaussW.const_mul (3 * C)).mono'
    (continuous_divg contDiff_gradient_two).aestronglyMeasurable (Eventually.of_forall fun x => ?_)
  change ‖∑ i, fderiv ℝ (Basins.gradient twoDensity) x (Pi.single i 1) i‖ ≤ _
  refine (norm_sum_le _ _).trans ?_
  refine (Finset.sum_le_sum fun i _ => (show ‖fderiv ℝ (Basins.gradient twoDensity) x (Pi.single i 1) i‖
    ≤ C * gaussW x by rw [Real.norm_eq_abs]; exact hh x i i)).trans_eq ?_
  rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
  push_cast
  ring

/-- **Zero flux on the basins of the two-centre density**, tested against any bounded `g` with bounded
derivative. -/
theorem two_basin_zero_flux (a : Space) {g : Space → ℝ} (cg : ContDiff ℝ 1 g) {A B : ℝ} (hA : ∀ x, |g x| ≤ A)
    (hB : ∀ x, ‖fderiv ℝ g x‖ ≤ B) :
    ∫ x in basin (Basins.gradient twoDensity) a, divg (fun y => g y • Basins.gradient twoDensity y) x = 0 := by
  have i1 : Integrable fun x => g x • Basins.gradient twoDensity x :=
    two_integrable_gradient.bdd_smul (φ := g) A cg.continuous.aestronglyMeasurable
      (Eventually.of_forall fun x => by rw [Real.norm_eq_abs]; exact hA x)
  have i2 : Integrable fun x => fderiv ℝ g x (Basins.gradient twoDensity x) := by
    refine (two_integrable_gradient.norm.const_mul B).mono' ((cg.continuous_fderiv one_ne_zero).clm_apply
      contDiff_gradient_two.continuous).aestronglyMeasurable (Eventually.of_forall fun x => ?_)
    exact ((fderiv ℝ g x).le_opNorm _).trans (mul_le_mul_of_nonneg_right (hB x) (norm_nonneg _))
  have i3 : Integrable fun x => g x * laplacian twoDensity x :=
    two_integrable_laplacian.bdd_mul (c := A) cg.continuous.aestronglyMeasurable
      (Eventually.of_forall fun x => by rw [Real.norm_eq_abs]; exact hA x)
  have i4 : Integrable (divg fun y => g y • Basins.gradient twoDensity y) :=
    (i2.add i3).congr (Eventually.of_forall fun x =>
      (divg_smul (cg.differentiable one_ne_zero x) (contDiff_gradient_two.differentiable one_ne_zero x)).symm)
  exact basin_integral_divg_smul two_tame a cg (integrableOn_weight i1.integrableOn) i4.integrableOn

/-- **Not vacuous: two atoms.** The two basins are disjoint, each has positive volume, and on each the Laplacian
of the density integrates to zero. -/
theorem two_atoms_laplacian :
    Disjoint (basin (Basins.gradient twoDensity) ![1, 0, 0]) (basin (Basins.gradient twoDensity) ![-1, 0, 0]) ∧
      ∀ s : ℝ, s = 1 ∨ s = -1 → 0 < volume (basin (Basins.gradient twoDensity) ![s, 0, 0]) ∧
        ∫ x in basin (Basins.gradient twoDensity) ![s, 0, 0], laplacian twoDensity x = 0 := by
  refine ⟨basin_disjoint contDiff_gradient_two fun e => ?_, fun s hs => ⟨two_atoms_positive s hs, ?_⟩⟩
  · have := congrFun e 0
    norm_num at this
  · exact basin_integral_laplacian two_tame _ (integrableOn_weight two_integrable_gradient.integrableOn)
      two_integrable_laplacian.integrableOn

/-! ### The kinetic energies and the virial balance on the two atoms -/

/-- The real orbital as a complex wave function. -/
noncomputable def twoPsi (x : Space) : ℂ :=
  (Real.exp (-twoQ x / 2) : ℂ)

theorem contDiff_twoExp {k : WithTop ℕ∞} : ContDiff ℝ k fun x : Space => Real.exp (-twoQ x / 2) := by
  have c : ∀ i : Fin 3, ContDiff ℝ k fun x : Space => x i := fun i => contDiff_apply ℝ (fun _ : Fin 3 => ℝ) i
  have q : ContDiff ℝ k twoQ := ((((c 0).pow 2).sub contDiff_const).pow 2 |>.add ((c 1).pow 2)).add ((c 2).pow 2)
  exact (q.neg.div_const 2).exp

theorem contDiff_twoPsi {k : WithTop ℕ∞} : ContDiff ℝ k twoPsi :=
  Complex.ofRealCLM.contDiff.comp contDiff_twoExp

theorem normSq_twoPsi : (fun y => Complex.normSq (twoPsi y)) = twoDensity := by
  funext y
  rw [twoPsi, Complex.normSq_ofReal, twoDensity, ← Real.exp_add, add_halves]

theorem pd_twoPsi (k : Fin 3) (x : Space) :
    Core.pd k twoPsi x = ((twoP x k / 2 * Real.exp (-twoQ x / 2) : ℝ) : ℂ) := by
  have d : DifferentiableAt ℝ (fun x : Space => Real.exp (-twoQ x / 2)) x :=
    (contDiff_twoExp (k := 1)).differentiable one_ne_zero x
  have a : Core.pd k twoPsi x = ((fderiv ℝ (fun x : Space => Real.exp (-twoQ x / 2)) x (Pi.single k 1) : ℝ) : ℂ) := by
    unfold Core.pd
    have : HasFDerivAt twoPsi (Complex.ofRealCLM.comp (fderiv ℝ (fun x : Space => Real.exp (-twoQ x / 2)) x)) x :=
      Complex.ofRealCLM.hasFDerivAt.comp x d.hasFDerivAt
    rw [this.fderiv]
    rfl
  have sq : (fun x : Space => Real.exp (-twoQ x / 2) * Real.exp (-twoQ x / 2)) = twoDensity := by
    funext y
    rw [← Real.exp_add, add_halves, twoDensity]
  have g : fderiv ℝ twoDensity x (Pi.single k 1) = twoDensity x * twoP x k := congrFun (two_component k) x
  rw [← sq, fderiv_fun_mul d d] at g
  simp only [_root_.add_apply, _root_.smul_apply, smul_eq_mul] at g
  rw [a]
  congr 1
  have p : Real.exp (-twoQ x / 2) ≠ 0 := (Real.exp_pos _).ne'
  refine mul_left_cancel₀ (mul_ne_zero two_ne_zero p) ?_
  linear_combination g

theorem two_integrable_G (c : ℝ) :
    Integrable (Core.ckineticG c (fun _ _ => 0) (fun _ : Fin 1 => 1) fun _ => twoPsi) := by
  obtain ⟨C, C0, hC⟩ := two_weight
  have e : Core.ckineticG c (fun _ _ => 0) (fun _ : Fin 1 => 1) (fun _ => twoPsi)
      = fun x => (1 / 2) * ∑ k : Fin 3, (twoP x k / 2) ^ 2 * twoDensity x := by
    funext x
    unfold Core.ckineticG
    rw [Fin.sum_univ_one, one_mul]
    congr 1
    refine Finset.sum_congr rfl fun k _ => ?_
    have : Core.kinMom c (fun _ _ => 0) k twoPsi x = -Complex.I * Core.pd k twoPsi x := by
      unfold Core.kinMom
      simp
    rw [this, map_mul, Complex.normSq_neg, Complex.normSq_I, one_mul, pd_twoPsi, Complex.normSq_ofReal,
      twoDensity, show -twoQ x = -twoQ x / 2 + -twoQ x / 2 by ring, Real.exp_add]
    ring_nf
  have cont : Continuous fun x : Space => (1 / 2) * ∑ k : Fin 3, (twoP x k / 2) ^ 2 * twoDensity x :=
    by
      have a : ∀ k, Continuous fun x : Space => twoP x k := fun k => (contDiff_twoP k).continuous
      have b : Continuous twoDensity := contDiff_twoDensity.continuous
      fun_prop
  rw [e]
  refine (integrable_gaussW.const_mul (6 * C)).mono' cont.aestronglyMeasurable (Eventually.of_forall fun x => ?_)
  have S : 0 ≤ ballQ x := by
    unfold ballQ
    positivity
  have ρ : 0 ≤ twoDensity x := (Real.exp_pos _).le
  have each : ∀ k : Fin 3, (twoP x k / 2) ^ 2 * twoDensity x ≤ 4 * (C * gaussW x) := by
    intro k
    have a : (twoP x k / 2) ^ 2 ≤ 4 * (1 + ballQ x) ^ 4 := by
      have := pow_le_pow_left₀ (abs_nonneg _) (abs_twoP_le x k) 2
      rw [sq_abs] at this
      nlinarith [this]
    refine (mul_le_mul_of_nonneg_right a ρ).trans ?_
    rw [mul_assoc]
    exact mul_le_mul_of_nonneg_left (hC x) (by norm_num)
  have nonneg : 0 ≤ ∑ k : Fin 3, (twoP x k / 2) ^ 2 * twoDensity x :=
    Finset.sum_nonneg fun k _ => mul_nonneg (sq_nonneg _) ρ
  rw [Real.norm_of_nonneg (mul_nonneg (by norm_num) nonneg)]
  have := Finset.sum_le_sum fun k (_ : k ∈ Finset.univ) => each k
  rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul] at this
  push_cast at this
  linarith

/-- **`∫ K = ∫ G` on each of the two atoms**, both integrals existing. -/
theorem two_atoms_kinetic (c : ℝ) (a : Space) :
    IntegrableOn (Core.ckineticK c (fun _ _ => 0) (fun _ : Fin 1 => 1) fun _ => twoPsi)
        (basin (Basins.gradient twoDensity) a) ∧
      ∫ x in basin (Basins.gradient twoDensity) a,
          Core.ckineticK c (fun _ _ => 0) (fun _ : Fin 1 => 1) (fun _ => twoPsi) x
        = ∫ x in basin (Basins.gradient twoDensity) a,
          Core.ckineticG c (fun _ _ => 0) (fun _ : Fin 1 => 1) (fun _ => twoPsi) x := by
  have r : Core.cdensity (fun _ : Fin 1 => (1 : ℝ)) (fun _ => twoPsi) = twoDensity := by
    rw [← normSq_twoPsi]
    funext x
    simp [Core.cdensity]
  refine setIntegral_kineticK_eq_kineticG (n := 2) c _ _ _ (fun _ => contDiff_twoPsi)
    (fun _ => differentiable_const 0) (by rw [r]; exact two_tame)
    (measurableSet_basin contDiff_gradient_two a) (by rw [r]; exact invariant_basin two_tame a)
    (by rw [r]; exact integrableOn_weight two_integrable_gradient.integrableOn)
    (by rw [r]; exact two_integrable_laplacian.integrableOn) (two_integrable_G c).integrableOn

/-- The potential for which the two-centre orbital is stationary at energy zero. -/
noncomputable def twoW (x : Space) : ℝ :=
  2 * x 0 ^ 2 * (x 0 ^ 2 - 1) ^ 2 + (x 1 ^ 2 + x 2 ^ 2) / 2 - 3 * x 0 ^ 2

theorem contDiff_twoW {k : WithTop ℕ∞} : ContDiff ℝ k twoW := by
  have c : ∀ i : Fin 3, ContDiff ℝ k fun x : Space => x i := fun i => contDiff_apply ℝ (fun _ : Fin 3 => ℝ) i
  exact (((contDiff_const.mul ((c 0).pow 2)).mul ((((c 0).pow 2).sub contDiff_const).pow 2)).add
    ((((c 1).pow 2).add ((c 2).pow 2)).div_const 2)).sub (contDiff_const.mul ((c 0).pow 2))

theorem pd_pd_twoPsi (k : Fin 3) (x : Space) :
    Core.pd k (Core.pd k twoPsi) x
      = (((fderiv ℝ (fun y => twoP y k) x (Pi.single k 1) / 2 + (twoP x k / 2) ^ 2)
          * Real.exp (-twoQ x / 2) : ℝ) : ℂ) := by
  have e : Core.pd k twoPsi = fun y => (twoP y k / 2) • twoPsi y := by
    funext y
    rw [pd_twoPsi, twoPsi, Complex.real_smul, ← Complex.ofReal_mul]
  have a : DifferentiableAt ℝ (fun y : Space => twoP y k) x := (contDiff_twoP k).differentiable two_ne_zero x
  have dP : DifferentiableAt ℝ (fun y : Space => twoP y k / 2) x := by
    simp only [div_eq_mul_inv]
    exact a.mul_const ((2 : ℝ)⁻¹)
  have dψ : DifferentiableAt ℝ twoPsi x := (contDiff_twoPsi (k := 1)).differentiable one_ne_zero x
  have h : fderiv ℝ (fun y : Space => twoP y k / 2) x (Pi.single k 1)
      = fderiv ℝ (fun y : Space => twoP y k) x (Pi.single k 1) / 2 := by
    have : HasFDerivAt (fun y : Space => twoP y k / 2) ((2 : ℝ)⁻¹ • fderiv ℝ (fun y : Space => twoP y k) x) x := by
      simpa only [div_eq_mul_inv] using a.hasFDerivAt.mul_const ((2 : ℝ)⁻¹)
    rw [this.fderiv, _root_.smul_apply, smul_eq_mul]
    ring
  have p : Core.pd k twoPsi x = ((twoP x k / 2 * Real.exp (-twoQ x / 2) : ℝ) : ℂ) := pd_twoPsi k x
  rw [e]
  unfold Core.pd at p ⊢
  rw [fderiv_fun_smul dP dψ, _root_.add_apply, _root_.smul_apply, ContinuousLinearMap.smulRight_apply, p, h,
    twoPsi, Complex.real_smul, Complex.real_smul, ← Complex.ofReal_mul, ← Complex.ofReal_mul, ← Complex.ofReal_add]
  congr 1
  ring

theorem two_ham (y : Space) : Core.ham twoW twoPsi y = ((0 : ℝ) : ℂ) * twoPsi y := by
  have c : ∀ k : Fin 3, HasFDerivAt (fun z : Space => z k) (ContinuousLinearMap.proj k) y :=
    fun k => (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) k).hasFDerivAt
  have d0 : fderiv ℝ (fun z => twoP z 0) y (Pi.single 0 1) = 4 - 12 * y 0 ^ 2 := by
    have e : (fun z : Space => twoP z 0) = fun z => 4 * z 0 - 4 * z 0 ^ 3 := by
      funext z
      change -(4 * z 0 * (z 0 ^ 2 - 1)) = _
      ring
    have d : HasFDerivAt (fun z : Space => 4 * z 0 - 4 * z 0 ^ 3) _ y :=
      ((c 0).const_mul 4).sub (((c 0).pow 3).const_mul 4)
    rw [e, d.fderiv]
    simp [_root_.sub_apply, _root_.smul_apply]
    ring
  have lin : ∀ k : Fin 3, fderiv ℝ (fun z : Space => -(2 * z k)) y (Pi.single k 1) = -2 := by
    intro k
    have d : HasFDerivAt (fun z : Space => -(2 * z k)) (-((2 : ℝ) • ContinuousLinearMap.proj k)) y :=
      ((c k).const_mul 2).neg
    rw [d.fderiv]
    simp [_root_.neg_apply, _root_.smul_apply]
  have d1 : fderiv ℝ (fun z => twoP z 1) y (Pi.single 1 1) = -2 := lin 1
  have d2 : fderiv ℝ (fun z => twoP z 2) y (Pi.single 2 1) = -2 := lin 2
  have p0 : twoP y 0 = -(4 * y 0 * (y 0 ^ 2 - 1)) := rfl
  have p1 : twoP y 1 = -(2 * y 1) := rfl
  have p2 : twoP y 2 = -(2 * y 2) := rfl
  unfold Core.ham
  rw [Fin.sum_univ_three, pd_pd_twoPsi, pd_pd_twoPsi, pd_pd_twoPsi, d0, d1, d2, p0, p1, p2,
    Complex.ofReal_zero, zero_mul, twoPsi]
  unfold twoW
  push_cast
  ring

theorem two_x_grad_W (x : Space) : ∑ k : Fin 3, x k * Core.pd k twoW x
    = 4 * x 0 ^ 2 * (x 0 ^ 2 - 1) ^ 2 + 8 * x 0 ^ 4 * (x 0 ^ 2 - 1) - 6 * x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2 := by
  have c : ∀ k : Fin 3, HasFDerivAt (fun z : Space => z k) (ContinuousLinearMap.proj k) x :=
    fun k => (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) k).hasFDerivAt
  have d : HasFDerivAt twoW _ x :=
    (((((c 0).pow 2).const_mul 2).mul ((((c 0).pow 2).sub_const 1).pow 2)).add
      ((((c 1).pow 2).add ((c 2).pow 2)).mul_const ((2 : ℝ)⁻¹))).sub (((c 0).pow 2).const_mul 3)
  unfold Core.pd
  rw [d.fderiv, Fin.sum_univ_three]
  simp [_root_.add_apply, _root_.sub_apply, _root_.smul_apply]
  ring

/-- **The virial balance on each of the two atoms**, for the stationary state `twoPsi` in the potential `twoW`.
All the integrability asked by `setIntegral_virial` holds. -/
theorem two_atoms_virial (a : Space) :
    ∫ x in basin (Basins.gradient twoDensity) a,
        (2 * Core.gradKinetic twoPsi x - Complex.normSq (twoPsi x) * ∑ k, x k * Core.pd k twoW x)
      = -∫ x in basin (Basins.gradient twoDensity) a, ∑ l, Core.pd l (Core.virialFlux twoPsi l) x := by
  have W : Differentiable ℝ twoW := (contDiff_twoW (k := 1)).differentiable one_ne_zero
  have T : Integrable fun x => Core.gradKinetic twoPsi x := by
    refine (two_integrable_G 1).congr (Eventually.of_forall fun x => ?_)
    unfold Core.ckineticG Core.gradKinetic
    rw [Fin.sum_univ_one, one_mul]
    congr 1
    refine Finset.sum_congr rfl fun k _ => ?_
    have : Core.kinMom 1 (fun _ _ => 0) k twoPsi x = -Complex.I * Core.pd k twoPsi x := by
      unfold Core.kinMom
      simp
    rw [this, map_mul, Complex.normSq_neg, Complex.normSq_I, one_mul]
  have P : Integrable fun x => Complex.normSq (twoPsi x) * ∑ k, x k * Core.pd k twoW x := by
    obtain ⟨C, C0, hC⟩ := two_weight
    have cont : Continuous fun x => Complex.normSq (twoPsi x) * ∑ k, x k * Core.pd k twoW x := by
      refine (Complex.continuous_normSq.comp (contDiff_twoPsi (k := 0)).continuous).mul
        (continuous_finsetSum _ fun k _ => (continuous_apply k).mul ?_)
      exact ((contDiff_twoW (k := 1)).continuous_fderiv one_ne_zero).clm_apply continuous_const
    refine (integrable_gaussW.const_mul (30 * C)).mono' cont.aestronglyMeasurable
      (Eventually.of_forall fun x => ?_)
    have S : 0 ≤ ballQ x := by
      unfold ballQ
      positivity
    have ρ : 0 ≤ twoDensity x := (Real.exp_pos _).le
    have n : Complex.normSq (twoPsi x) = twoDensity x := congrFun normSq_twoPsi x
    have bound : |∑ k, x k * Core.pd k twoW x| ≤ 30 * (1 + ballQ x) ^ 4 := by
      rw [two_x_grad_W]
      set t := x 0 ^ 2 with ht
      have t0 : 0 ≤ t := sq_nonneg _
      have tS : t ≤ ballQ x := (abs_coord_le x 0).2
      have e : x 0 ^ 4 = t ^ 2 := by rw [ht]; ring
      have r : x 1 ^ 2 + x 2 ^ 2 = ballQ x - t := by
        rw [ht]
        unfold ballQ
        ring
      set u := 1 + ballQ x with hu
      have u1 : 1 ≤ u := by linarith
      have tu : t ≤ u := by linarith
      have q : |t - 1| ≤ u := by
        rw [abs_le]
        constructor <;> linarith
      have q2 : (t - 1) ^ 2 ≤ u ^ 2 := by
        rw [← sq_abs]
        exact pow_le_pow_left₀ (abs_nonneg _) q 2
      have p2 : u ≤ u ^ 4 := le_self_pow₀ u1 (by norm_num)
      have p3 : u ^ 3 ≤ u ^ 4 := pow_le_pow_right₀ u1 (by norm_num)
      have A : 4 * t * (t - 1) ^ 2 ≤ 4 * u ^ 3 := by
        have := mul_le_mul tu q2 (sq_nonneg _) (by linarith : (0 : ℝ) ≤ u)
        nlinarith [this]
      have B : |8 * t ^ 2 * (t - 1)| ≤ 8 * u ^ 3 := by
        rw [abs_mul, abs_of_nonneg (by positivity : (0 : ℝ) ≤ 8 * t ^ 2)]
        have := mul_le_mul (pow_le_pow_left₀ t0 tu 2) q (abs_nonneg _) (sq_nonneg u)
        nlinarith [this]
      have A0 : 0 ≤ 4 * t * (t - 1) ^ 2 := mul_nonneg (by linarith) (sq_nonneg _)
      rw [e, show 4 * t * (t - 1) ^ 2 + 8 * t ^ 2 * (t - 1) - 6 * t + x 1 ^ 2 + x 2 ^ 2
        = 4 * t * (t - 1) ^ 2 + 8 * t ^ 2 * (t - 1) - 6 * t + (ballQ x - t) by rw [← r]; ring]
      have B' := abs_le.1 B
      rw [abs_le]
      constructor <;> linarith [B'.1, B'.2]
    rw [n, norm_mul, Real.norm_of_nonneg ρ, Real.norm_eq_abs]
    refine (mul_le_mul_of_nonneg_left bound ρ).trans ?_
    have := mul_le_mul_of_nonneg_left (hC x) (by norm_num : (0 : ℝ) ≤ 30)
    linarith
  have L : Integrable (laplacian twoDensity) := two_integrable_laplacian
  have V : Integrable fun x => ∑ l, Core.pd l (Core.virialFlux twoPsi l) x := by
    have c2 : ContDiff ℝ 2 twoDensity := contDiff_twoDensity
    have e : (fun x => ∑ l, Core.pd l (Core.virialFlux twoPsi l) x)
        = fun x => (Complex.normSq (twoPsi x) * ∑ k, x k * Core.pd k twoW x - 2 * Core.gradKinetic twoPsi x)
          + (1 / 4) * laplacian twoDensity x := by
      funext x
      have := Core.stationary_local_virial twoW 0 twoPsi x contDiff_twoPsi.contDiffAt (W x)
        (Eventually.of_forall two_ham)
      rw [normSq_twoPsi, ← laplacian_eq_lap _ c2] at this
      linarith
    rw [e]
    exact (P.sub (T.const_mul 2)).add (L.const_mul _)
  refine setIntegral_virial (n := 2) twoW 0 twoPsi contDiff_twoPsi W two_ham (by rw [normSq_twoPsi]; exact two_tame)
    (measurableSet_basin contDiff_gradient_two a) (by rw [normSq_twoPsi]; exact invariant_basin two_tame a)
    (by rw [normSq_twoPsi]; exact integrableOn_weight two_integrable_gradient.integrableOn)
    (by rw [normSq_twoPsi]; exact L.integrableOn) V.integrableOn

/-! ### The hypotheses of the variation over atoms -/

theorem tame_const_smul {n : ℕ} {V : (Fin n → ℝ) → (Fin n → ℝ)} (h : Tame V) (c : ℝ) : Tame fun x => c • V x := by
  obtain ⟨M, hM⟩ := h.bounded
  obtain ⟨K, hK⟩ := h.lipschitz
  refine ⟨h.smooth.const_smul c, ⟨‖c‖ * M, fun x => ?_⟩, ‖c‖₊ * K, (lipschitzWith_smul c).comp hK⟩
  rw [norm_smul]
  exact mul_le_mul_of_nonneg_left (hM x) (norm_nonneg _)

/-- Rescaling the field by a nonzero constant preserves the invariant regions. -/
theorem invariant_const_smul {n : ℕ} {V : (Fin n → ℝ) → (Fin n → ℝ)} {Ω : Set (Fin n → ℝ)} (i : Invariant V Ω)
    {c : ℝ} (c0 : c ≠ 0) : Invariant (fun x => c • V x) Ω := by
  intro γ hγ h0 t
  have s : Sol V fun r => γ (c⁻¹ * r) := fun r => by
    have d : HasDerivAt (fun r : ℝ => c⁻¹ * r) c⁻¹ r := by simpa using (hasDerivAt_id r).const_mul c⁻¹
    have := (hγ (c⁻¹ * r)).scomp r d
    rwa [smul_smul, inv_mul_cancel₀ c0, one_smul] at this
  have := i _ s (by simpa using h0) (c * t)
  rwa [← mul_assoc, inv_mul_cancel₀ c0, one_mul] at this

/-- The real orbital whose density is the two-centre density. -/
noncomputable def twoOrbital (x : Space) : ℝ :=
  Real.exp (-twoQ x / 2)

/-- The potential minus energy for which `twoOrbital` is a stationary state. -/
noncomputable def twoPotential (x : Space) : ℝ :=
  lap twoOrbital x / (2 * twoOrbital x)

theorem contDiff_twoOrbital : ContDiff ℝ 3 twoOrbital := by
  have c : ∀ i : Fin 3, ContDiff ℝ 3 fun x : Space => x i := fun i => contDiff_apply ℝ (fun _ : Fin 3 => ℝ) i
  have q : ContDiff ℝ 3 twoQ := ((((c 0).pow 2).sub contDiff_const).pow 2 |>.add ((c 1).pow 2)).add ((c 2).pow 2)
  exact (q.neg.div_const 2).exp

theorem two_stationary (x : Space) : StatAt twoPotential twoOrbital (fun _ => 0) x := by
  have z : lap (fun _ : Space => (0 : ℝ)) x = 0 := by
    unfold lap partialD
    simp
  have p : twoOrbital x ≠ 0 := (Real.exp_pos _).ne'
  refine ⟨?_, by rw [z]; ring⟩
  unfold twoPotential
  field_simp
  ring

/-- **The hypotheses of the variation over atoms can be met**: the two-centre state with the rescaling variation
`η = ψ` and the basin of either centre. The derivative is zero here, so this shows satisfiability and nothing
about a moving boundary. -/
theorem two_variation_scaling (a : Space) :
    HasDerivAt (fun s => ∫ _x in basin (Basins.gradient twoDensity) a,
      gDens twoPotential (fun y => twoOrbital y + s * twoOrbital y) (fun _ => 0 + s * 0) _x)
      (∫ x in basin (Basins.gradient twoDensity) a,
        OpenAtom.divg (halfCur twoOrbital (fun _ => 0) twoOrbital fun _ => 0) x) 0 := by
  set u := twoOrbital with hu
  set z : Space → ℝ := fun _ => 0 with hz
  have cu : ContDiff ℝ 3 u := contDiff_twoOrbital
  have cz : ContDiff ℝ 3 z := contDiff_const
  have r : rhoS u z = twoDensity := by
    funext x
    have : twoOrbital x ^ 2 = twoDensity x := by
      unfold twoOrbital twoDensity
      rw [sq, ← Real.exp_add, add_halves]
    simp [rhoS, hu, hz, this]
  have dr : deltaRhoS u z u z = fun x => 2 * twoDensity x := by
    funext x
    rw [← r]
    simp only [deltaRhoS, rhoS, hz]
    ring
  have trial : ∀ s : ℝ, rhoS (fun y => u y + s * u y) (fun y => z y + s * z y) = fun x => (1 + s) ^ 2 * twoDensity x := by
    intro s
    funext x
    rw [← r]
    simp only [rhoS, hz]
    ring
  have scale : ∀ c : ℝ, Basins.gradient (fun x => c * twoDensity x) = fun x => c • Basins.gradient twoDensity x := by
    intro c
    funext x i
    unfold Basins.gradient
    rw [fderiv_const_mul (contDiff_twoDensity.differentiable two_ne_zero x)]
    rfl
  have c2 : ContDiff ℝ 2 twoDensity := contDiff_twoDensity
  have lsc : ∀ c : ℝ, lap (fun x => c * twoDensity x) = fun x => c * laplacian twoDensity x := by
    intro c
    funext x
    have := lap_add_mul (f := fun _ => (0 : ℝ)) (g := twoDensity) contDiff_const c2 c x
    have z0 : lap (fun _ : Space => (0 : ℝ)) x = 0 := by
      unfold lap partialD
      simp
    rw [z0, zero_add] at this
    simp only [zero_add] at this
    rw [this, laplacian_eq_lap _ c2]
  have l1 : lap twoDensity = laplacian twoDensity := (laplacian_eq_lap _ c2).symm
  have stat : ∀ x, StatAt twoPotential u z x := two_stationary
  have gd : ∀ x, gDens twoPotential u z x = (1 / 4) * laplacian twoDensity x := by
    intro x
    rw [gDens_on_solution (cu.of_le (by norm_num)) (cz.of_le (by norm_num)) (stat x), r, l1]
  have gl : gLin twoPotential u z u z = fun x => 2 * gDens twoPotential u z x := by
    funext x
    unfold gLin gDens
    simp only [Finset.mul_sum, mul_add]
    have : ∑ k, (partialD k u x * partialD k u x + partialD k z x * partialD k z x)
        = 2 * ((1 / 2) * ∑ k, (partialD k u x ^ 2 + partialD k z x ^ 2)) := by
      rw [← mul_assoc]
      norm_num
      exact Finset.sum_congr rfl fun k _ => by ring
    rw [this]
    simp only [Finset.mul_sum, mul_add]
    ring_nf
  have zero : OpenAtom.divg (halfCur u z u z) = fun _ => 0 := by
    have : halfCur u z u z = fun _ => 0 := by
      funext x k
      simp only [halfCur, Pi.zero_apply]
      ring
    funext x
    rw [this]
    unfold OpenAtom.divg
    simp
  refine hasDerivAt_G_over_atoms (W := twoPotential) cu cz cu cz stat (fun _ => basin (Basins.gradient twoDensity) a)
    ?_ ?_ ?_ ?_ ?_ ?_ ?_ ?_ ?_ ?_
  · filter_upwards [Ioi_mem_nhds (show (-1 : ℝ) < 0 by norm_num)] with s hs
    have p : (1 + s) ^ 2 ≠ 0 := pow_ne_zero 2 (by
      have : -1 < s := hs
      linarith)
    refine ⟨?_, measurableSet_basin contDiff_gradient_two a, ?_⟩
    · rw [trial, scale]
      exact tame_const_smul two_tame _
    · rw [trial, scale]
      exact invariant_const_smul (invariant_basin two_tame a) p
  · rw [r]
    exact two_integrable_gradient
  · rw [dr, scale]
    exact two_integrable_gradient.smul (2 : ℝ)
  · rw [r]
    exact two_integrable_gradient
  · rw [r, l1]
    exact two_integrable_laplacian
  · rw [dr, lsc]
    exact two_integrable_laplacian.const_mul 2
  · rw [r, l1]
    exact two_integrable_laplacian
  · rw [gl]
    simp only [gd]
    exact (two_integrable_laplacian.const_mul _).const_mul _
  · have : gDens twoPotential u z = fun x => (1 / 4) * laplacian twoDensity x := funext gd
    rw [this]
    exact two_integrable_laplacian.const_mul _
  · rw [zero]
    exact tendsto_const_nhds

/-! ### What cannot be dropped -/

/-- `f = 1 + |x|²`. -/
def quad (x : Space) : ℝ :=
  1 + ballQ x

theorem one_le_quad (x : Space) : 1 ≤ quad x := by
  unfold quad ballQ
  nlinarith [sq_nonneg (x 0), sq_nonneg (x 1), sq_nonneg (x 2)]

theorem quad_pos (x : Space) : 0 < quad x :=
  lt_of_lt_of_le one_pos (one_le_quad x)

theorem contDiff_quad {k : WithTop ℕ∞} : ContDiff ℝ k quad := by
  have c : ∀ i : Fin 3, ContDiff ℝ k fun x : Space => x i := fun i => contDiff_apply ℝ (fun _ : Fin 3 => ℝ) i
  exact contDiff_const.add ((((c 0).pow 2).add ((c 1).pow 2)).add ((c 2).pow 2))

theorem hasFDerivAt_quad (x : Space) :
    HasFDerivAt quad (∑ k : Fin 3, (2 * x k) • (ContinuousLinearMap.proj k : Space →L[ℝ] ℝ)) x := by
  have c : ∀ k : Fin 3, HasFDerivAt (fun y : Space => y k ^ 2)
      ((2 * x k) • (ContinuousLinearMap.proj k : Space →L[ℝ] ℝ)) x := fun k => by
    have := ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) k).hasFDerivAt (x := x)).pow 2
    simpa using this
  rw [Fin.sum_univ_three]
  exact (((c 0).add (c 1)).add (c 2)).const_add 1

theorem quad_deriv_single (x : Space) (j : Fin 3) :
    (∑ k : Fin 3, (2 * x k) • (ContinuousLinearMap.proj k : Space →L[ℝ] ℝ)) (Pi.single j 1) = 2 * x j := by
  rw [_root_.sum_apply]
  simp only [_root_.smul_apply, ContinuousLinearMap.proj_apply, smul_eq_mul, Pi.single_apply, mul_ite, mul_one,
    mul_zero, Finset.sum_ite_eq', Finset.mem_univ, ite_true]

/-- The slowly decaying density `(1 + |x|²)^(-1/2)`. -/
noncomputable def slowDensity (x : Space) : ℝ :=
  quad x ^ (-(1 / 2) : ℝ)

theorem contDiff_quad_rpow (p : ℝ) {k : WithTop ℕ∞} : ContDiff ℝ k fun x => quad x ^ p :=
  contDiff_quad.rpow_const_of_ne fun x => (quad_pos x).ne'

theorem hasFDerivAt_quad_rpow (p : ℝ) (x : Space) :
    HasFDerivAt (fun y => quad y ^ p)
      ((p * quad x ^ (p - 1)) • ∑ k : Fin 3, (2 * x k) • (ContinuousLinearMap.proj k : Space →L[ℝ] ℝ)) x :=
  (hasFDerivAt_quad x).rpow_const (Or.inl (quad_pos x).ne')

theorem gradient_slow : Basins.gradient slowDensity = fun x i => -(x i * quad x ^ (-(3 / 2) : ℝ)) := by
  funext x i
  unfold Basins.gradient slowDensity
  rw [(hasFDerivAt_quad_rpow _ x).fderiv, _root_.smul_apply, quad_deriv_single, smul_eq_mul,
    show (-(1 / 2) : ℝ) - 1 = -(3 / 2) by norm_num]
  ring

theorem slow_entry (x : Space) (i j : Fin 3) :
    fderiv ℝ (Basins.gradient slowDensity) x (Pi.single j 1) i
      = -((Pi.single j 1 : Space) i * quad x ^ (-(3 / 2) : ℝ)) + 3 * x i * x j * quad x ^ (-(5 / 2) : ℝ) := by
  have s : ContDiff ℝ 2 slowDensity := contDiff_quad_rpow _
  have c : HasFDerivAt (fun y : Space => y i) (ContinuousLinearMap.proj i) x :=
    (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) i).hasFDerivAt
  have d : HasFDerivAt (fun y => Basins.gradient slowDensity y i)
      (-(x i • (((-(3 / 2)) * quad x ^ ((-(3 / 2) : ℝ) - 1))
          • ∑ k : Fin 3, (2 * x k) • (ContinuousLinearMap.proj k : Space →L[ℝ] ℝ))
        + quad x ^ (-(3 / 2) : ℝ) • (ContinuousLinearMap.proj i : Space →L[ℝ] ℝ))) x := by
    rw [gradient_slow]
    exact (c.mul (hasFDerivAt_quad_rpow _ x)).neg
  rw [fderiv_pi_entry ((Basins.contDiff_gradient s).differentiable one_ne_zero x) d, _root_.neg_apply,
    _root_.add_apply, _root_.smul_apply, _root_.smul_apply, _root_.smul_apply, quad_deriv_single,
    ContinuousLinearMap.proj_apply, show (-(3 / 2) : ℝ) - 1 = -(5 / 2) by norm_num]
  simp only [smul_eq_mul]
  ring

theorem quad_rpow_split (x : Space) : quad x ^ (-(3 / 2) : ℝ) = quad x * quad x ^ (-(5 / 2) : ℝ) := by
  rw [show (-(3 / 2) : ℝ) = -(5 / 2) + 1 by norm_num, Real.rpow_add_one (quad_pos x).ne', mul_comm]

theorem laplacian_slow (x : Space) : laplacian slowDensity x = -3 * quad x ^ (-(5 / 2) : ℝ) := by
  change ∑ i, fderiv ℝ (Basins.gradient slowDensity) x (Pi.single i 1) i = _
  simp only [slow_entry, Pi.single_eq_same, one_mul, Fin.sum_univ_three]
  rw [quad_rpow_split]
  unfold quad ballQ
  ring

theorem slow_tame : Tame (Basins.gradient slowDensity) := by
  have s : ContDiff ℝ 2 slowDensity := contDiff_quad_rpow _
  have le1 : ∀ x : Space, ∀ p : ℝ, p ≤ 0 → quad x ^ p ≤ 1 := fun x p hp =>
    Real.rpow_le_one_of_one_le_of_nonpos (one_le_quad x) hp
  have pos : ∀ x : Space, ∀ p : ℝ, 0 ≤ quad x ^ p := fun x p => Real.rpow_nonneg (quad_pos x).le p
  have coord : ∀ (x : Space) i, |x i| ≤ quad x ∧ ∀ j, |x i * x j| ≤ quad x := by
    intro x i
    have h := fun k => abs_coord_le x k
    refine ⟨(h i).1, fun j => ?_⟩
    rw [abs_mul]
    unfold quad
    nlinarith [sq_nonneg (|x i| - |x j|), sq_abs (x i), sq_abs (x j), (h i).2, (h j).2]
  have shift : ∀ x : Space, quad x * quad x ^ (-(3 / 2) : ℝ) ≤ 1 := by
    intro x
    have : quad x * quad x ^ (-(3 / 2) : ℝ) = quad x ^ (-(1 / 2) : ℝ) := by
      rw [show (-(1 / 2) : ℝ) = -(3 / 2) + 1 by norm_num, Real.rpow_add_one (quad_pos x).ne', mul_comm]
    rw [this]
    exact le1 x _ (by norm_num)
  refine tame_of_entries (Basins.contDiff_gradient s) (M := 1) (c := 4) (by norm_num) (fun x => ?_) fun x i j => ?_
  · refine (pi_norm_le_iff_of_nonneg zero_le_one).2 fun i => ?_
    rw [gradient_slow, norm_neg, Real.norm_eq_abs, abs_mul, abs_of_nonneg (pos x _)]
    exact (mul_le_mul_of_nonneg_right (coord x i).1 (pos x _)).trans (shift x)
  · rw [slow_entry]
    refine (abs_add_le _ _).trans ?_
    have a : |-((Pi.single j 1 : Space) i * quad x ^ (-(3 / 2) : ℝ))| ≤ 1 := by
      rw [abs_neg, abs_mul, abs_of_nonneg (pos x _)]
      refine (mul_le_mul ?_ (le1 x _ (by norm_num)) (pos x _) zero_le_one).trans_eq (one_mul 1)
      by_cases e : i = j
      · subst e
        simp
      · simp [e]
    have b : |3 * x i * x j * quad x ^ (-(5 / 2) : ℝ)| ≤ 3 := by
      rw [mul_assoc 3, abs_mul, abs_mul, abs_of_nonneg (pos x _), show |(3 : ℝ)| = 3 by norm_num, mul_assoc]
      have : |x i * x j| * quad x ^ (-(5 / 2) : ℝ) ≤ 1 := by
        refine (mul_le_mul_of_nonneg_right ((coord x i).2 j) (pos x _)).trans ?_
        rw [← quad_rpow_split]
        exact le1 x _ (by norm_num)
      linarith
    linarith

theorem slow_integrable_laplacian : Integrable (laplacian slowDensity) := by
  have base : Integrable fun x : Space => (1 + ‖x‖ ^ 2) ^ (-(5 : ℝ) / 2) :=
    integrable_rpow_neg_one_add_norm_sq (by norm_num)
  have s : ContDiff ℝ 2 slowDensity := contDiff_quad_rpow _
  refine (base.const_mul 3).mono' (continuous_divg (Basins.contDiff_gradient s)).aestronglyMeasurable
    (Eventually.of_forall fun x => ?_)
  rw [laplacian_slow, norm_mul, Real.norm_of_nonneg (Real.rpow_nonneg (quad_pos x).le _),
    show ‖(-3 : ℝ)‖ = 3 by norm_num, show (-(5 : ℝ) / 2) = -(5 / 2) by norm_num]
  refine mul_le_mul_of_nonneg_left (Real.rpow_le_rpow_of_nonpos (by positivity) ?_ (by norm_num)) (by norm_num)
  have : ‖x‖ ≤ Real.sqrt (ballQ x) := by
    refine (pi_norm_le_iff_of_nonneg (Real.sqrt_nonneg _)).2 fun i => ?_
    rw [Real.norm_eq_abs]
    exact Real.abs_le_sqrt (abs_coord_le x i).2
  have b : 0 ≤ ballQ x := by
    unfold ballQ
    positivity
  have := pow_le_pow_left₀ (norm_nonneg x) this 2
  rw [Real.sq_sqrt b] at this
  unfold quad
  linarith

theorem slow_basin : basin (Basins.gradient slowDensity) 0 = univ := by
  have s : ContDiff ℝ 2 slowDensity := contDiff_quad_rpow _
  have dec : Tendsto slowDensity (cocompact Space) (𝓝 0) := by
    have q : Tendsto quad (cocompact Space) atTop := by
      have l : ∀ x : Space, ‖x‖ ≤ quad x := fun x =>
        (pi_norm_le_iff_of_nonneg (quad_pos x).le).2 fun i => by
          rw [Real.norm_eq_abs]
          exact (abs_coord_le x i).1
      exact tendsto_atTop_mono l tendsto_norm_cocompact_atTop
    exact (tendsto_rpow_neg_atTop (by norm_num : (0 : ℝ) < 1 / 2)).comp q
  have only : criticalSet slowDensity ⊆ {0} := by
    rintro p ⟨h, _⟩
    funext i
    have := congrFun h i
    rw [gradient_slow] at this
    have p0 : quad p ^ (-(3 / 2) : ℝ) ≠ 0 := (Real.rpow_pos_of_pos (quad_pos p) _).ne'
    simpa [p0] using this
  exact eq_univ_of_forall fun x => unimodal_basin s dec only (Real.rpow_pos_of_pos (quad_pos x) _)

theorem slow_integral_neg {Ω : Set Space} (v : 0 < volume Ω) : ∫ x in Ω, laplacian slowDensity x < 0 := by
  have p : ∀ x, 0 < -laplacian slowDensity x := fun x => by
    rw [laplacian_slow]
    have := Real.rpow_pos_of_pos (quad_pos x) (-(5 / 2))
    linarith
  have : 0 < ∫ x in Ω, -laplacian slowDensity x := by
    rw [setIntegral_pos_iff_support_of_nonneg_ae (Eventually.of_forall fun x => (p x).le)
      slow_integrable_laplacian.neg.integrableOn]
    have : Function.support (fun x => -laplacian slowDensity x) = univ :=
      eq_univ_of_forall fun x => (p x).ne'
    rwa [this, univ_inter]
  rw [integral_neg] at this
  linarith

/-- **The integrability of `‖∇ρ‖ / (1 + ‖x‖)` cannot be dropped.** For `ρ = (1 + |x|²)^(-1/2)` every other
hypothesis of `basin_integral_laplacian` holds on the basin of the origin, which is all of space, and yet the
integral of the Laplacian over it is negative. -/
theorem weight_needed : Tame (Basins.gradient slowDensity) ∧
    basin (Basins.gradient slowDensity) 0 = univ ∧
    IntegrableOn (laplacian slowDensity) (basin (Basins.gradient slowDensity) 0) ∧
    ∫ x in basin (Basins.gradient slowDensity) 0, laplacian slowDensity x < 0 ∧
    ¬ IntegrableOn (fun x => ‖Basins.gradient slowDensity x‖ / (1 + ‖x‖))
      (basin (Basins.gradient slowDensity) 0) := by
  have neg : ∫ x in basin (Basins.gradient slowDensity) 0, laplacian slowDensity x < 0 := by
    refine slow_integral_neg ?_
    rw [slow_basin]
    exact isOpen_univ.measure_pos volume univ_nonempty
  refine ⟨slow_tame, slow_basin, slow_integrable_laplacian.integrableOn, neg, fun i => ?_⟩
  rw [basin_integral_laplacian slow_tame 0 i slow_integrable_laplacian.integrableOn] at neg
  exact lt_irrefl _ neg

/-- **Invariance cannot be dropped.** On the unit cube both integrability hypotheses hold and the integral of the
Laplacian is negative; so the cube is not preserved by the flow. -/
theorem invariance_needed :
    IntegrableOn (fun x => ‖Basins.gradient slowDensity x‖ / (1 + ‖x‖)) (Icc (0 : Space) 1) ∧
    IntegrableOn (laplacian slowDensity) (Icc (0 : Space) 1) ∧
    ∫ x in Icc (0 : Space) 1, laplacian slowDensity x < 0 ∧
    ¬ Invariant (Basins.gradient slowDensity) (Icc (0 : Space) 1) := by
  have i : IntegrableOn (fun x => ‖Basins.gradient slowDensity x‖ / (1 + ‖x‖)) (Icc (0 : Space) 1) :=
    integrableOn_weight slow_tame.smooth.continuous.integrableOn_Icc
  have neg : ∫ x in Icc (0 : Space) 1, laplacian slowDensity x < 0 := by
    refine slow_integral_neg ?_
    refine lt_of_lt_of_le ?_ (measure_mono (pi_univ_Ioo_subset (0 : Space) 1 |>.trans Ioo_subset_Icc_self))
    exact (isOpen_set_pi finite_univ fun _ _ => isOpen_Ioo).measure_pos volume
      ⟨fun _ => 1 / 2, fun _ _ => by norm_num⟩
  refine ⟨i, slow_integrable_laplacian.integrableOn, neg, fun inv => ?_⟩
  rw [setIntegral_laplacian_eq_zero slow_tame measurableSet_Icc inv i slow_integrable_laplacian.integrableOn] at neg
  exact lt_irrefl _ neg

/-- The field `x' = x²` on the line, whose solutions through positive points leave every bounded set in finite
time. -/
def squareField (x : Fin 1 → ℝ) : Fin 1 → ℝ :=
  fun _ => x 0 ^ 2

/-- **Completeness of the flow cannot be dropped.** For `x' = x²` and the region `1 < x < 2`, no solution defined
for all times starts in the region, so `Invariant` holds with nothing to check; both integrability conditions hold;
and the divergence of the field integrates to a positive number. -/
theorem completeness_needed : ContDiff ℝ 1 squareField ∧
    Invariant squareField {x | x 0 ∈ Ioo (1 : ℝ) 2} ∧
    IntegrableOn (fun x => ‖squareField x‖ / (1 + ‖x‖)) {x | x 0 ∈ Ioo (1 : ℝ) 2} ∧
    IntegrableOn (divg squareField) {x | x 0 ∈ Ioo (1 : ℝ) 2} ∧
    0 < ∫ x in {x : Fin 1 → ℝ | x 0 ∈ Ioo (1 : ℝ) 2}, divg squareField x := by
  set Ω : Set (Fin 1 → ℝ) := {x | x 0 ∈ Ioo (1 : ℝ) 2} with hΩ
  have c : ContDiff ℝ 1 squareField := contDiff_pi.2 fun _ => (contDiff_apply ℝ (fun _ : Fin 1 => ℝ) 0).pow 2
  have inv : Invariant squareField Ω := by
    intro γ hγ h0
    exfalso
    have d : ∀ t, HasDerivAt (fun s => γ s 0) (γ t 0 ^ 2) t := fun t => hasDerivAt_pi.1 (hγ t) 0
    have mono : Monotone fun s => γ s 0 :=
      monotone_of_deriv_nonneg (fun t => (d t).differentiableAt) fun t => by
        rw [(d t).deriv]
        exact sq_nonneg _
    have pos : ∀ t, 0 ≤ t → 0 < γ t 0 := fun t ht => lt_of_lt_of_le (lt_trans one_pos h0.1) (mono ht)
    have inverse : ∀ t, 0 ≤ t → HasDerivAt (fun s => (γ s 0)⁻¹ + s) 0 t := by
      intro t ht
      have := ((d t).inv (pos t ht).ne').add (hasDerivAt_id t)
      refine this.congr_deriv ?_
      have := (pos t ht).ne'
      field_simp
      ring
    have const := constant_of_has_deriv_right_zero (f := fun s => (γ s 0)⁻¹ + s) (a := 0) (b := 1)
      (fun t ht => (inverse t ht.1).continuousAt.continuousWithinAt)
      (fun t ht => (inverse t ht.1).hasDerivWithinAt) 1 (right_mem_Icc.2 zero_le_one)
    have a : (γ 0 0)⁻¹ < 1 := inv_lt_one_of_one_lt₀ h0.1
    have b : 0 < (γ 1 0)⁻¹ := inv_pos.2 (pos 1 zero_le_one)
    linarith
  have sub : Ω ⊆ Icc (fun _ => 1) fun _ => 2 := fun x hx =>
    ⟨fun i => by rw [Subsingleton.elim i 0]; exact hx.1.le,
      fun i => by rw [Subsingleton.elim i 0]; exact hx.2.le⟩
  have open_ : IsOpen Ω := isOpen_Ioo.preimage (continuous_apply 0)
  have i1 : IntegrableOn (fun x => ‖squareField x‖ / (1 + ‖x‖)) Ω :=
    integrableOn_weight (c.continuous.integrableOn_Icc.mono_set sub)
  have i2 : IntegrableOn (divg squareField) Ω := (continuous_divg c).integrableOn_Icc.mono_set sub
  have value : ∀ x, divg squareField x = 2 * x 0 := by
    intro x
    have d : HasFDerivAt (fun y => squareField y 0) _ x := (hasFDerivAt_apply (𝕜 := ℝ) (0 : Fin 1) x).pow 2
    unfold divg
    rw [Fin.sum_univ_one, fderiv_pi_entry (c.differentiable one_ne_zero x) d]
    simp
  refine ⟨c, inv, i1, i2, ?_⟩
  have nonneg : ∀ᵐ x ∂volume.restrict Ω, 0 ≤ divg squareField x := by
    filter_upwards [ae_restrict_mem open_.measurableSet] with x hx
    rw [value]
    linarith [hx.1]
  rw [setIntegral_pos_iff_support_of_nonneg_ae nonneg i2]
  have all : Ω ⊆ Function.support (divg squareField) ∩ Ω := fun x hx => ⟨by
    rw [Function.mem_support, value]
    linarith [hx.1], hx⟩
  refine lt_of_lt_of_le (open_.measure_pos volume ⟨fun _ => 3 / 2, ?_⟩) (measure_mono all)
  exact ⟨by norm_num, by norm_num⟩

end AimProofs.BasinInt
