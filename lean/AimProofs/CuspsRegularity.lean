/- Copyright (C) 2026 Eric Brown -/
/-
Regularity of one-particle stationary states in a potential given by an integrable Fourier transform: finite
(smeared) nuclei.

No elliptic regularity theory is used. The Schroedinger equation is posed on the Fourier side,
`(2π²|ξ|² - E) u + W * u = 0`, with `u` and `W` integrable. If `W` has moments up to order `K`, then `u` has
moments up to order `K+2`, so the wave function `ψ = F⁻u` is `K+2` times continuously differentiable and solves
`H ψ = E ψ` at every point with `V = F⁻W`. A Gaussian nucleus has moments of every order.

What is assumed: that the Fourier transform `u` of the state is integrable (in three dimensions this follows from
two square-integrable derivatives; that implication is not proved here), and the equation. No existence of
eigenstates for a nuclear potential is proved.

Register entries: C4, C5, C6, F1, F3.
-/
import AimProofs.CuspsNucleus
import Mathlib.Analysis.Convolution
import Mathlib.Analysis.SpecialFunctions.Gaussian.FourierTransform

open Complex MeasureTheory Filter Set
open scoped Topology
open AimProofs.Core

namespace AimProofs.Cusps

variable {n : ℕ}

/-- `exp (2π i ξ·x)`. -/
noncomputable def phase (x ξ : Pt n) : ℂ := Complex.exp (((2 * Real.pi * ∑ k, ξ k * x k : ℝ) : ℂ) * I)

/-- The inverse Fourier transform on coordinate space. -/
noncomputable def invF (u : Pt n → ℂ) (x : Pt n) : ℂ := ∫ ξ, phase x ξ * u ξ

/-- `u` has absolute moments up to order `K`. -/
def Moments (K : ℕ) (u : Pt n → ℂ) : Prop := ∀ k ≤ K, Integrable (fun ξ => ‖ξ‖ ^ k * ‖u ξ‖)

theorem norm_phase (x ξ : Pt n) : ‖phase x ξ‖ = 1 := Complex.norm_exp_ofReal_mul_I _

theorem continuous_phase (x : Pt n) : Continuous (phase x) := by
  unfold phase
  fun_prop

theorem Moments.mono {K L : ℕ} {u : Pt n → ℂ} (h : Moments L u) (le : K ≤ L) : Moments K u :=
  fun k hk => h k (hk.trans le)

theorem Moments.norm_integrable {K : ℕ} {u : Pt n → ℂ} (h : Moments K u) : Integrable (fun ξ => ‖u ξ‖) := by
  simpa using h 0 (Nat.zero_le _)

theorem integrable_phase_mul {u : Pt n → ℂ} (hu : Integrable u) (x : Pt n) :
    Integrable (fun ξ => phase x ξ * u ξ) :=
  hu.bdd_mul (c := 1) (continuous_phase x).aestronglyMeasurable
    (Eventually.of_forall fun ξ => (norm_phase x ξ).le)

/-- A multiplier of growth `|ξ|^j` costs `j` moments. -/
theorem Moments.mul {K j : ℕ} {u m : Pt n → ℂ} (h : Moments (K + j) u) (um : AEStronglyMeasurable u volume)
    (cm : Continuous m) (C : ℝ) (le : ∀ ξ, ‖m ξ‖ ≤ C * ‖ξ‖ ^ j) : Moments K (fun ξ => m ξ * u ξ) := by
  intro k hk
  refine ((h (k + j) (by omega)).const_mul C).mono'
    ((continuous_norm.pow k).aestronglyMeasurable.mul (cm.aestronglyMeasurable.mul um).norm)
    (Eventually.of_forall fun ξ => ?_)
  rw [Real.norm_of_nonneg (by positivity), norm_mul, pow_add]
  have := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right (le ξ) (norm_nonneg (u ξ)))
    (pow_nonneg (norm_nonneg ξ) k)
  exact this.trans_eq (by ring)

/-- The linear form `y ↦ 2πi ξ·y`. -/
noncomputable def slope (ξ : Pt n) : Pt n →L[ℝ] ℂ :=
  ∑ k, ξ k • ((2 * Real.pi * I) • ofRealCLM.comp (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin (n + 1) => ℝ) k))

theorem slope_apply (ξ y : Pt n) : slope ξ y = 2 * Real.pi * I * ((∑ k, ξ k * y k : ℝ) : ℂ) := by
  unfold slope
  rw [_root_.sum_apply, ofReal_sum, Finset.mul_sum]
  refine Finset.sum_congr rfl fun k _ => ?_
  change (ξ k : ℝ) • (2 * Real.pi * I * ((y k : ℝ) : ℂ)) = 2 * Real.pi * I * ((ξ k * y k : ℝ) : ℂ)
  rw [Complex.real_smul]
  push_cast
  ring

theorem norm_sum_mul_le (ξ y : Pt n) : |∑ k, ξ k * y k| ≤ (n + 1) * ‖ξ‖ * ‖y‖ := by
  refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
  have : ∀ k, |ξ k * y k| ≤ ‖ξ‖ * ‖y‖ := fun k => by
    rw [abs_mul, ← Real.norm_eq_abs, ← Real.norm_eq_abs]
    exact mul_le_mul (norm_le_pi_norm ξ k) (norm_le_pi_norm y k) (norm_nonneg _) (norm_nonneg _)
  refine (Finset.sum_le_sum fun k _ => this k).trans_eq ?_
  simp [mul_assoc]

theorem norm_slope_apply (ξ y : Pt n) : ‖slope ξ y‖ ≤ 2 * Real.pi * (n + 1) * ‖y‖ * ‖ξ‖ := by
  have e : ‖slope ξ y‖ = 2 * Real.pi * |∑ k, ξ k * y k| := by
    rw [slope_apply, norm_mul, norm_mul, norm_mul, Complex.norm_I, mul_one, Complex.norm_real, Complex.norm_real]
    simp only [Real.norm_eq_abs, abs_of_pos Real.pi_pos, show ‖(2:ℂ)‖ = 2 by norm_num]
  rw [e]
  refine (mul_le_mul_of_nonneg_left (norm_sum_mul_le ξ y) (by positivity)).trans_eq ?_
  ring

theorem continuous_slope : Continuous (slope : Pt n → Pt n →L[ℝ] ℂ) := by
  unfold slope
  exact continuous_finsetSum _ fun k _ => (continuous_apply k).smul continuous_const

theorem continuous_invF {u : Pt n → ℂ} (hu : Integrable u) : Continuous (invF u) := by
  refine continuous_of_dominated (fun x => (integrable_phase_mul hu x).aestronglyMeasurable)
    (fun x => Eventually.of_forall fun ξ => ?_) hu.norm (Eventually.of_forall fun ξ => ?_)
  · rw [norm_mul, norm_phase, one_mul]
  · unfold phase
    fun_prop

theorem hasFDerivAt_invF {u : Pt n → ℂ} (hu : Integrable u) (h1 : Integrable (fun ξ => ‖ξ‖ * ‖u ξ‖)) (x : Pt n) :
    Integrable (fun ξ => (phase x ξ * u ξ) • slope ξ) ∧
      HasFDerivAt (invF u) (∫ ξ, (phase x ξ * u ξ) • slope ξ) x := by
  have sl : ∀ ξ : Pt n, ‖slope ξ‖ ≤ 2 * Real.pi * (n + 1) * ‖ξ‖ := by
    intro ξ
    refine ContinuousLinearMap.opNorm_le_bound _ (by positivity) fun y => ?_
    exact (norm_slope_apply ξ y).trans_eq (by ring)
  have bd : ∀ (z ξ : Pt n), ‖(phase z ξ * u ξ) • slope ξ‖ ≤ 2 * Real.pi * (n + 1) * (‖ξ‖ * ‖u ξ‖) := by
    intro z ξ
    rw [norm_smul, norm_mul, norm_phase, one_mul]
    exact (mul_le_mul_of_nonneg_left (sl ξ) (norm_nonneg _)).trans_eq (by ring)
  have meas : ∀ z : Pt n, AEStronglyMeasurable (fun ξ => (phase z ξ * u ξ) • slope ξ) volume := fun z =>
    (integrable_phase_mul hu z).aestronglyMeasurable.smul continuous_slope.aestronglyMeasurable
  have int := (h1.const_mul (2 * Real.pi * (n + 1))).mono' (meas x) (Eventually.of_forall (bd x))
  refine ⟨int, ?_⟩
  refine hasFDerivAt_integral_of_dominated_of_fderiv_le (F := fun z ξ => phase z ξ * u ξ)
    (F' := fun z ξ => (phase z ξ * u ξ) • slope ξ) (bound := fun ξ => 2 * Real.pi * (n + 1) * (‖ξ‖ * ‖u ξ‖))
    univ_mem (Eventually.of_forall fun z => (integrable_phase_mul hu z).aestronglyMeasurable)
    (integrable_phase_mul hu x) (meas x) (Eventually.of_forall fun ξ z _ => bd z ξ)
    (h1.const_mul _) (Eventually.of_forall fun ξ z _ => ?_)
  have lin : HasFDerivAt (fun z : Pt n => (2 * Real.pi * ∑ k, ξ k * z k : ℝ))
      ((2 * Real.pi) • ∑ k, ξ k • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin (n + 1) => ℝ) k) z := by
    have : HasFDerivAt (fun z : Pt n => ∑ k, ξ k * z k)
        (∑ k, ξ k • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin (n + 1) => ℝ) k) z := by
      refine HasFDerivAt.fun_sum fun k _ => ?_
      exact ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin (n + 1) => ℝ) k).hasFDerivAt).const_mul (ξ k)
    exact this.const_mul _
  have c := ((ofRealCLM.hasFDerivAt.comp z lin).mul_const I).cexp.mul_const (u ξ)
  refine c.congr_fderiv (ContinuousLinearMap.ext fun y => ?_)
  have l : (∑ k, ξ k • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin (n + 1) => ℝ) k) y = ∑ k, ξ k * y k := by
    rw [_root_.sum_apply]
    rfl
  change u ξ * (phase z ξ * (I * ((2 * Real.pi * (∑ k, ξ k • ContinuousLinearMap.proj
        (R := ℝ) (φ := fun _ : Fin (n + 1) => ℝ) k) y : ℝ) : ℂ)))
    = phase z ξ * u ξ * slope ξ y
  rw [l, slope_apply]
  push_cast
  ring

theorem fderiv_invF_apply {u : Pt n → ℂ} (hu : Integrable u) (h1 : Integrable (fun ξ => ‖ξ‖ * ‖u ξ‖)) (x y : Pt n) :
    fderiv ℝ (invF u) x y = invF (fun ξ => slope ξ y * u ξ) x := by
  obtain ⟨int, d⟩ := hasFDerivAt_invF hu h1 x
  rw [d.fderiv, ContinuousLinearMap.integral_apply int]
  refine integral_congr_ae (Eventually.of_forall fun ξ => ?_)
  simp only [ContinuousLinearMap.smul_apply, smul_eq_mul]
  ring

/-- **`K` moments give `K` continuous derivatives.** -/
theorem contDiff_invF (K : ℕ) : ∀ u : Pt n → ℂ, AEStronglyMeasurable u volume → Moments K u →
    ContDiff ℝ K (invF u) := by
  induction K with
  | zero =>
    intro u um h
    have hu : Integrable u := (integrable_norm_iff um).1 h.norm_integrable
    exact contDiff_zero.2 (continuous_invF hu)
  | succ K ih =>
    intro u um h
    have hu : Integrable u := (integrable_norm_iff um).1 h.norm_integrable
    have h1 : Integrable (fun ξ => ‖ξ‖ * ‖u ξ‖) := by simpa using h 1 (by omega)
    push_cast
    refine (contDiff_succ_iff_fderiv_apply (n := (K : WithTop ℕ∞))).2
      ⟨fun x => (hasFDerivAt_invF hu h1 x).2.differentiableAt, by simp, fun y => ?_⟩
    rw [show (fun x => fderiv ℝ (invF u) x y) = invF (fun ξ => slope ξ y * u ξ) from
      funext fun x => fderiv_invF_apply hu h1 x y]
    have cm : Continuous (fun ξ : Pt n => slope ξ y) := (continuous_slope.clm_apply continuous_const)
    refine ih _ (cm.aestronglyMeasurable.mul um) (Moments.mul (j := 1) h um cm (2 * Real.pi * (n + 1) * ‖y‖)
      fun ξ => ?_)
    rw [pow_one]
    exact norm_slope_apply ξ y

theorem pd_invF {u : Pt n → ℂ} (hu : Integrable u) (h1 : Integrable (fun ξ => ‖ξ‖ * ‖u ξ‖)) (i : Fin (n + 1)) :
    pd i (invF u) = invF (fun ξ => 2 * Real.pi * I * (ξ i : ℂ) * u ξ) := by
  funext x
  unfold pd
  rw [fderiv_invF_apply hu h1]
  refine congrArg (fun f => invF f x) (funext fun ξ => ?_)
  rw [slope_apply]
  have : ∑ k, ξ k * (Pi.single i 1 : Pt n) k = ξ i := by
    simp [Pi.single_apply]
  rw [this]

/-! ### The product with a potential, and the bootstrap -/

/-- `(W * u)(ξ) = ∫ W(η) u(ξ - η) dη`. -/
noncomputable def conv (W u : Pt n → ℂ) (ξ : Pt n) : ℂ := ∫ η, W η * u (ξ - η)

theorem integrable_conv {W u : Pt n → ℂ} (hW : Integrable W) (hu : Integrable u) : Integrable (conv W u) :=
  hW.integrable_convolution (ContinuousLinearMap.mul ℝ ℂ) hu

/-- **The product of the potential and the wave function** is the transform of the convolution. -/
theorem invF_conv {W u : Pt n → ℂ} (hW : Integrable W) (hu : Integrable u) (x : Pt n) :
    invF (conv W u) x = invF W x * invF u x := by
  have base : Integrable (fun q : Pt n × Pt n => W q.2 * u (q.1 - q.2)) (volume.prod volume) :=
    hW.convolution_integrand (ContinuousLinearMap.mul ℝ ℂ) hu
  have prod : Integrable (Function.uncurry fun ξ η : Pt n => phase x ξ * (W η * u (ξ - η)))
      (volume.prod volume) :=
    base.bdd_mul (c := 1) ((continuous_phase x).comp continuous_fst).aestronglyMeasurable
      (Eventually.of_forall fun q => (norm_phase x q.1).le)
  have add : ∀ ξ η : Pt n, phase x (ξ + η) = phase x ξ * phase x η := by
    intro ξ η
    unfold phase
    rw [← Complex.exp_add]
    congr 1
    simp only [Pi.add_apply, add_mul, Finset.sum_add_distrib]
    push_cast
    ring
  calc invF (conv W u) x = ∫ ξ, ∫ η, phase x ξ * (W η * u (ξ - η)) :=
        integral_congr_ae (Eventually.of_forall fun ξ => (integral_const_mul _ _).symm)
    _ = ∫ η, ∫ ξ, phase x ξ * (W η * u (ξ - η)) := integral_integral_swap prod
    _ = ∫ η, (phase x η * W η) * invF u x := by
        refine integral_congr_ae (Eventually.of_forall fun η => ?_)
        change ∫ ξ, phase x ξ * (W η * u (ξ - η)) = phase x η * W η * invF u x
        rw [← integral_add_right_eq_self (fun ξ => phase x ξ * (W η * u (ξ - η))) η]
        unfold invF
        rw [← integral_const_mul]
        refine integral_congr_ae (Eventually.of_forall fun ξ => ?_)
        simp only [add_sub_cancel_right, add]
        ring
    _ = invF W x * invF u x := by rw [integral_mul_const]; rfl

/-- Moments of a convolution. -/
theorem integrable_moment_conv {W u : Pt n → ℂ} (hW : Integrable W) (hu : Integrable u) (j : ℕ)
    (mW : Integrable (fun ξ => ‖ξ‖ ^ j * ‖W ξ‖)) (mu : Integrable (fun ξ => ‖ξ‖ ^ j * ‖u ξ‖)) :
    Integrable (fun ξ => ‖ξ‖ ^ j * ‖conv W u ξ‖) := by
  have both : ∀ f g : Pt n → ℝ, Integrable f → Integrable g →
      Integrable (fun ξ => ∫ η, f η * g (ξ - η)) ∧ ∀ᵐ ξ : Pt n, Integrable (fun η => f η * g (ξ - η)) := by
    intro f g hf hg
    have c := hf.convolution_integrand (ContinuousLinearMap.mul ℝ ℝ) hg (μ := volume) (ν := volume)
    simp only [ContinuousLinearMap.mul_apply'] at c
    exact ⟨c.integral_prod_left, c.prod_right_ae⟩
  have mu' : Integrable (fun ξ => ‖u ξ‖) := hu.norm
  have mW' : Integrable (fun ξ => ‖W ξ‖) := hW.norm
  obtain ⟨a, ea⟩ := both (fun η => ‖η‖ ^ j * ‖W η‖) (fun η => ‖u η‖) mW mu'
  obtain ⟨b, eb⟩ := both (fun η => ‖W η‖) (fun η => ‖η‖ ^ j * ‖u η‖) mW' mu
  refine ((a.add b).const_mul (2 ^ j)).mono'
    ((continuous_norm.pow j).aestronglyMeasurable.mul (integrable_conv hW hu).aestronglyMeasurable.norm) ?_
  filter_upwards [ea, eb] with ξ ha hb
  rw [Real.norm_of_nonneg (by positivity), Pi.add_apply, ← integral_add ha hb, ← integral_const_mul]
  refine (mul_le_mul_of_nonneg_left (norm_integral_le_integral_norm _) (by positivity)).trans ?_
  rw [← integral_const_mul]
  refine integral_mono_of_nonneg (Eventually.of_forall fun η => by positivity) ((ha.add hb).const_mul _)
    (Eventually.of_forall fun η => ?_)
  have tri : ‖ξ‖ ≤ ‖η‖ + ‖ξ - η‖ := by
    have := norm_add_le η (ξ - η)
    rwa [add_sub_cancel] at this
  have pw : ‖ξ‖ ^ j ≤ 2 ^ j * (‖η‖ ^ j + ‖ξ - η‖ ^ j) := by
    have m : ‖ξ‖ ≤ 2 * max ‖η‖ ‖ξ - η‖ := by
      linarith [le_max_left ‖η‖ ‖ξ - η‖, le_max_right ‖η‖ ‖ξ - η‖]
    refine (pow_le_pow_left₀ (norm_nonneg _) m j).trans ?_
    rw [mul_pow]
    refine mul_le_mul_of_nonneg_left ?_ (by positivity)
    rcases max_cases ‖η‖ ‖ξ - η‖ with h | h <;> rw [h.1]
    · exact le_add_of_nonneg_right (by positivity)
    · exact le_add_of_nonneg_left (by positivity)
  change ‖ξ‖ ^ j * ‖W η * u (ξ - η)‖ ≤ 2 ^ j * (‖η‖ ^ j * ‖W η‖ * ‖u (ξ - η)‖ + ‖W η‖ * (‖ξ - η‖ ^ j * ‖u (ξ - η)‖))
  rw [norm_mul]
  exact (mul_le_mul_of_nonneg_right pw (by positivity)).trans_eq (by ring)

/-- `|ξ|²`, the sum of squares. -/
noncomputable def freq2 (ξ : Pt n) : ℝ := ∑ k, ξ k ^ 2

theorem sq_norm_le_freq2 (ξ : Pt n) : ‖ξ‖ ^ 2 ≤ freq2 ξ := by
  have f0 : 0 ≤ freq2 ξ := Finset.sum_nonneg fun _ _ => sq_nonneg _
  have : ‖ξ‖ ≤ Real.sqrt (freq2 ξ) := by
    refine (pi_norm_le_iff_of_nonneg (Real.sqrt_nonneg _)).2 fun k => ?_
    rw [Real.norm_eq_abs, ← Real.sqrt_sq_eq_abs]
    exact Real.sqrt_le_sqrt (Finset.single_le_sum (f := fun i => ξ i ^ 2) (fun _ _ => sq_nonneg _)
      (Finset.mem_univ k))
  refine (pow_le_pow_left₀ (norm_nonneg _) this 2).trans_eq (Real.sq_sqrt f0)

/-- The Schroedinger equation on the Fourier side: `(2π²|ξ|² - E) u + W * u = 0` almost everywhere. -/
def FourierEquation (W u : Pt n → ℂ) (E : ℝ) : Prop :=
  ∀ᵐ ξ : Pt n, ((2 * Real.pi ^ 2 * freq2 ξ - E : ℝ) : ℂ) * u ξ + conv W u ξ = 0

/-- **Two moments are gained.** If `u` and `W` are integrable, `W` has moments up to order `K` and the equation
holds, then `u` has moments up to order `K+2`.

Hypotheses: `hu` is the a priori regularity of the state; `heq` is F3. Register: F1, F3. -/
theorem moments_of_equation {W u : Pt n → ℂ} {E : ℝ} {K : ℕ} (hu : Integrable u) (hW : Integrable W)
    (mW : Moments K W) (heq : FourierEquation W u E) : Moments (K + 2) u := by
  have step : ∀ j ≤ K, Integrable (fun ξ => ‖ξ‖ ^ j * ‖u ξ‖) → Integrable (fun ξ => ‖ξ‖ ^ (j + 2) * ‖u ξ‖) := by
    intro j hj mu
    have mc := integrable_moment_conv hW hu j (mW j hj) mu
    refine (((mu.const_mul |E|).add mc).const_mul (2 * Real.pi ^ 2)⁻¹).mono'
      ((continuous_norm.pow _).aestronglyMeasurable.mul hu.aestronglyMeasurable.norm) ?_
    filter_upwards [heq] with ξ h
    have f0 : 0 ≤ freq2 ξ := Finset.sum_nonneg fun _ _ => sq_nonneg _
    have eq : ((2 * Real.pi ^ 2 * freq2 ξ : ℝ) : ℂ) * u ξ = (E : ℂ) * u ξ - conv W u ξ := by
      have : ((2 * Real.pi ^ 2 * freq2 ξ - E : ℝ) : ℂ) * u ξ = -conv W u ξ := eq_neg_of_add_eq_zero_left h
      rw [ofReal_sub, sub_mul] at this
      linear_combination this
    have bound : 2 * Real.pi ^ 2 * ‖ξ‖ ^ 2 * ‖u ξ‖ ≤ |E| * ‖u ξ‖ + ‖conv W u ξ‖ := by
      have a : 2 * Real.pi ^ 2 * ‖ξ‖ ^ 2 * ‖u ξ‖ ≤ 2 * Real.pi ^ 2 * freq2 ξ * ‖u ξ‖ :=
        mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left (sq_norm_le_freq2 ξ) (by positivity))
          (norm_nonneg _)
      have b := congrArg (‖·‖) eq
      rw [norm_mul, Complex.norm_real,
        Real.norm_of_nonneg (mul_nonneg (by positivity : (0:ℝ) ≤ 2 * Real.pi ^ 2) f0)] at b
      refine a.trans (b.le.trans ((norm_sub_le _ _).trans ?_))
      rw [norm_mul, Complex.norm_real, Real.norm_eq_abs]
    rw [Real.norm_of_nonneg (by positivity), Pi.add_apply, ← div_eq_inv_mul, le_div_iff₀ (by positivity)]
    have := mul_le_mul_of_nonneg_left bound (pow_nonneg (norm_nonneg ξ) j)
    calc ‖ξ‖ ^ (j + 2) * ‖u ξ‖ * (2 * Real.pi ^ 2) = ‖ξ‖ ^ j * (2 * Real.pi ^ 2 * ‖ξ‖ ^ 2 * ‖u ξ‖) := by ring
      _ ≤ ‖ξ‖ ^ j * (|E| * ‖u ξ‖ + ‖conv W u ξ‖) := this
      _ = |E| * (‖ξ‖ ^ j * ‖u ξ‖) + ‖ξ‖ ^ j * ‖conv W u ξ‖ := by ring
  have zero : Integrable (fun ξ => ‖ξ‖ ^ 0 * ‖u ξ‖) := by simpa using hu.norm
  have two := step 0 (Nat.zero_le _) zero
  have one : Integrable (fun ξ => ‖ξ‖ ^ 1 * ‖u ξ‖) := by
    refine (zero.add two).mono' ((continuous_norm.pow _).aestronglyMeasurable.mul hu.aestronglyMeasurable.norm)
      (Eventually.of_forall fun ξ => ?_)
    rw [Real.norm_of_nonneg (by positivity), Pi.add_apply, ← add_mul]
    refine mul_le_mul_of_nonneg_right ?_ (norm_nonneg _)
    rw [pow_zero, pow_one, zero_add]
    nlinarith [sq_nonneg (‖ξ‖ - 1), norm_nonneg ξ]
  intro k
  induction k using Nat.strong_induction_on with
  | _ k ih =>
    intro hk
    match k, hk with
    | 0, _ => exact zero
    | 1, _ => exact one
    | j + 2, hk => exact step j (by omega) (ih j (by omega) (by omega))

/-- **Regularity of stationary states for a potential with integrable Fourier transform.** Let `u`, `W` be
integrable on `R^d`, `W` with moments up to order `K`, the potential `F⁻W` real, and the Fourier-side equation hold.
Then `ψ = F⁻u` is `K+2` times continuously differentiable, `V = F⁻W` is `K` times, and `H ψ = E ψ` holds at every
point in the sense of `AimProofs.Core.ham`.

Hypotheses: `hu` is the a priori regularity; `heq` is F3. Register: C6, F1, F3. -/
theorem fourier_regularity {W u : Pt n → ℂ} {E : ℝ} {K : ℕ} (hu : Integrable u) (hW : Integrable W)
    (mW : Moments K W) (real : ∀ x, (invF W x).im = 0) (heq : FourierEquation W u E) :
    ContDiff ℝ (K + 2 : ℕ) (invF u) ∧ ContDiff ℝ K (fun x => (invF W x).re) ∧
      ∀ x, ham (fun y => (invF W y).re) (invF u) x = (E : ℂ) * invF u x := by
  have mu := moments_of_equation hu hW mW heq
  have um := hu.aestronglyMeasurable
  refine ⟨contDiff_invF _ u um mu, reCLM.contDiff.comp (contDiff_invF K W hW.aestronglyMeasurable mW), fun x => ?_⟩
  have h1 : Integrable (fun ξ => ‖ξ‖ * ‖u ξ‖) := by simpa using mu 1 (by omega)
  set m : Fin (n + 1) → Pt n → ℂ := fun l ξ => 2 * Real.pi * I * (ξ l : ℂ) with hm
  have cm : ∀ l, Continuous (m l) := fun l => by
    simp only [hm]
    fun_prop
  have bm : ∀ l ξ, ‖m l ξ‖ ≤ 2 * Real.pi * ‖ξ‖ ^ 1 := by
    intro l ξ
    simp only [hm, norm_mul, Complex.norm_I, mul_one, Complex.norm_real, Real.norm_of_nonneg Real.pi_pos.le,
      show ‖(2:ℂ)‖ = 2 by norm_num, pow_one]
    exact mul_le_mul_of_nonneg_left (norm_le_pi_norm ξ l) (by positivity)
  have mu1 : ∀ l, Moments 1 (fun ξ => m l ξ * u ξ) := fun l =>
    Moments.mul (K := 1) (j := 1) (mu.mono (by omega)) um (cm l) _ (bm l)
  have i1 : ∀ l, Integrable (fun ξ => m l ξ * u ξ) := fun l =>
    (integrable_norm_iff ((cm l).aestronglyMeasurable.mul um)).1 (mu1 l).norm_integrable
  have i2 : ∀ l, Integrable (fun ξ => m l ξ * (m l ξ * u ξ)) := by
    intro l
    have : Moments 0 (fun ξ => m l ξ * (m l ξ * u ξ)) :=
      Moments.mul (K := 0) (j := 1) (mu1 l) ((cm l).aestronglyMeasurable.mul um) (cm l) _ (bm l)
    exact (integrable_norm_iff ((cm l).aestronglyMeasurable.mul ((cm l).aestronglyMeasurable.mul um))).1
      this.norm_integrable
  have second : ∀ l, pd l (pd l (invF u)) x = invF (fun ξ => m l ξ * (m l ξ * u ξ)) x := by
    intro l
    rw [pd_invF hu h1 l, pd_invF (i1 l) (by simpa using mu1 l 1 le_rfl) l]
  have term : ∀ ξ, -(1 / 2) * ∑ l, phase x ξ * (m l ξ * (m l ξ * u ξ))
      = phase x ξ * (((2 * Real.pi ^ 2 * freq2 ξ : ℝ) : ℂ) * u ξ) := by
    intro ξ
    have : ∀ l, phase x ξ * (m l ξ * (m l ξ * u ξ))
        = (phase x ξ * u ξ * (-4 * (Real.pi : ℂ) ^ 2)) * (ξ l : ℂ) ^ 2 := by
      intro l
      simp only [hm]
      linear_combination (phase x ξ * u ξ * 4 * (Real.pi : ℂ) ^ 2 * (ξ l : ℂ) ^ 2) * Complex.I_sq
    simp only [this]
    rw [← Finset.mul_sum]
    unfold freq2
    push_cast
    ring
  have kin : -(1 / 2) * ∑ l, pd l (pd l (invF u)) x
      = ∫ ξ, phase x ξ * (((2 * Real.pi ^ 2 * freq2 ξ : ℝ) : ℂ) * u ξ) := by
    simp only [second]
    unfold invF
    rw [← integral_finsetSum _ fun l _ => integrable_phase_mul (i2 l) x, ← integral_const_mul]
    exact integral_congr_ae (Eventually.of_forall term)
  have ic := integrable_conv hW hu
  have rhs : Integrable (fun ξ => (E : ℂ) * u ξ - conv W u ξ) := (hu.const_mul _).sub ic
  have eq : (fun ξ => ((2 * Real.pi ^ 2 * freq2 ξ : ℝ) : ℂ) * u ξ) =ᵐ[volume] fun ξ => (E : ℂ) * u ξ - conv W u ξ := by
    filter_upwards [heq] with ξ h
    have : ((2 * Real.pi ^ 2 * freq2 ξ - E : ℝ) : ℂ) * u ξ = -conv W u ξ := eq_neg_of_add_eq_zero_left h
    rw [ofReal_sub, sub_mul] at this
    linear_combination this
  have kin2 : ∫ ξ, phase x ξ * (((2 * Real.pi ^ 2 * freq2 ξ : ℝ) : ℂ) * u ξ)
      = (E : ℂ) * invF u x - invF (conv W u) x := by
    have e : (fun ξ => phase x ξ * (((2 * Real.pi ^ 2 * freq2 ξ : ℝ) : ℂ) * u ξ))
        =ᵐ[volume] fun ξ => (E : ℂ) * (phase x ξ * u ξ) - phase x ξ * conv W u ξ := by
      filter_upwards [eq] with ξ h
      rw [h]
      ring
    rw [integral_congr_ae e, integral_sub ((integrable_phase_mul hu x).const_mul _) (integrable_phase_mul ic x),
      integral_const_mul]
    rfl
  have V : (((invF W x).re : ℝ) : ℂ) = invF W x := Complex.ext rfl (by simp [real x])
  unfold ham
  rw [kin, kin2, invF_conv hW hu, V]
  ring

/-- With moments of every order the state and the potential are infinitely differentiable. -/
theorem fourier_regularity_smooth {W u : Pt n → ℂ} {E : ℝ} (hu : Integrable u) (hW : Integrable W)
    (mW : ∀ K, Moments K W) (real : ∀ x, (invF W x).im = 0) (heq : FourierEquation W u E) (m : ℕ) :
    ContDiff ℝ m (invF u) ∧ ContDiff ℝ m (fun x => (invF W x).re) := by
  obtain ⟨a, b, _⟩ := fourier_regularity hu hW (mW m) real heq
  exact ⟨a.of_le (by exact_mod_cast Nat.le_add_right m 2), b⟩

/-- **The smoothness assumed by the box virial theorem is discharged** when `W` has a first moment.

Register: C6, E4, F1, F3. -/
theorem fourier_box_virial {W u : Pt n → ℂ} {E : ℝ} (hu : Integrable u) (hW : Integrable W) (mW : Moments 1 W)
    (real : ∀ x, (invF W x).im = 0) (heq : FourierEquation W u E) (a b : Pt n) (hab : a ≤ b) :
    (∫ x in Icc a b, (2 * gradKinetic (invF u) x
          - normSq (invF u x) * ∑ k, x k * pd k (fun y => (invF W y).re) x))
      - (1 / 4) * AimProofs.Open.boxFlux a b (fun l => pd l (fun y => normSq (invF u y)))
      + AimProofs.Open.boxFlux a b (virialFlux (invF u)) = 0 := by
  obtain ⟨s, v, h⟩ := fourier_regularity hu hW mW real heq
  exact box_virial_stationary _ E _ (s.of_le (by norm_num)) (v.of_le (by norm_num)) a b hab h

end AimProofs.Cusps
