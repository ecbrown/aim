/- Copyright (C) 2026 Eric Brown -/
/-
The default instance of `POSTULATES.md` E2: the selector whose flow is the gradient of `J⁰ = ψ†ψ` of a Dirac
spinor in the nuclear rest frame, at one time.

A state is a twice continuously differentiable spinor, written as a large and a small two-component part, together
with the nuclear positions that label the attractors. This excludes point nuclei. S3 (the basins partition space)
is not proved for this instance; it stays a named hypothesis of whatever uses it.
-/
import Mathlib.Analysis.InnerProductSpace.Calculus
import Mathlib.Analysis.Calculus.LocalExtr.Basic
import Mathlib.Analysis.Complex.Basic
import AimProofs.Selector
import AimProofs.BoxFlux

open MeasureTheory Filter Set
open scoped Topology RealInnerProductSpace

namespace AimProofs.Select

/-- A two-component field on space. -/
abbrev Two := Space → Fin 2 → ℂ

/-- `f†f` of a two-component field. -/
noncomputable def sqDensity (f : Two) : Space → ℝ :=
  fun x => ∑ a, ‖f x a‖ ^ 2

theorem contDiff_comp2 {f : Two} (hf : ContDiff ℝ 2 f) (a : Fin 2) : ContDiff ℝ 2 (fun x => f x a) :=
  contDiff_pi.1 hf a

theorem contDiff_sqDensity {f : Two} (hf : ContDiff ℝ 2 f) : ContDiff ℝ 2 (sqDensity f) :=
  ContDiff.sum fun a _ => (contDiff_comp2 hf a).norm_sq ℝ

/-- The state of the J0 selector: large and small parts and nuclear positions. -/
structure DiracState (m : ℕ) where
  large : Two
  small : Two
  nuclei : Fin m → Space
  large_smooth : ContDiff ℝ 2 large
  small_smooth : ContDiff ℝ 2 small

variable {m : ℕ}

/-- `J⁰ = ψ†ψ`. -/
noncomputable def j0 (s : DiracState m) : Space → ℝ :=
  fun x => sqDensity s.large x + sqDensity s.small x

theorem contDiff_j0 (s : DiracState m) : ContDiff ℝ 2 (j0 s) :=
  (contDiff_sqDensity s.large_smooth).add (contDiff_sqDensity s.small_smooth)

/-- The gradient of a real function in coordinates. -/
noncomputable def grad (ρ : Space → ℝ) : Space → Space :=
  fun x k => partialD k ρ x

theorem contDiff_grad {ρ : Space → ℝ} (h : ContDiff ℝ 2 ρ) : ContDiff ℝ 1 (grad ρ) :=
  contDiff_pi.2 fun k => contDiff_partialD h k

/-- Local gauge change `ψ ↦ e^{iθ} ψ` of a two-component field. -/
noncomputable def phase (θ : Space → ℝ) (f : Two) : Two :=
  fun x a => Complex.exp (Complex.I * θ x) * f x a

theorem contDiff_phase {θ : Space → ℝ} {f : Two} (hθ : ContDiff ℝ 2 θ) (hf : ContDiff ℝ 2 f) :
    ContDiff ℝ 2 (phase θ f) := by
  refine contDiff_pi.2 fun a => ContDiff.mul ?_ (contDiff_comp2 hf a)
  exact (contDiff_const.mul (Complex.ofRealCLM.contDiff.comp hθ)).cexp

theorem sqDensity_phase (θ : Space → ℝ) (f : Two) : sqDensity (phase θ f) = sqDensity f := by
  funext x
  unfold sqDensity phase
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [norm_mul, mul_comm Complex.I, Complex.norm_exp_ofReal_mul_I, one_mul]

/-- A gauge change of the state. -/
noncomputable def gaugeState (θ : {θ : Space → ℝ // ContDiff ℝ 2 θ}) (s : DiracState m) : DiracState m where
  large := phase θ.1 s.large
  small := phase θ.1 s.small
  nuclei := s.nuclei
  large_smooth := contDiff_phase θ.2 s.large_smooth
  small_smooth := contDiff_phase θ.2 s.small_smooth

/-- A translation of the state, nuclei included. -/
def shiftState (a : Space) (s : DiracState m) : DiracState m where
  large x := s.large (x - a)
  small x := s.small (x - a)
  nuclei i := s.nuclei i + a
  large_smooth := s.large_smooth.comp (contDiff_id.sub contDiff_const)
  small_smooth := s.small_smooth.comp (contDiff_id.sub contDiff_const)

theorem partialD_shift (ρ : Space → ℝ) (a x : Space) (k : Fin 3) :
    partialD k (fun y => ρ (y - a)) (x + a) = partialD k ρ x := by
  unfold partialD
  rw [fderiv_comp_sub, add_sub_cancel_right]

theorem partialD_sqDensity {f : Two} (hf : ContDiff ℝ 2 f) (x : Space) (k : Fin 3) :
    partialD k (sqDensity f) x = ∑ a, 2 * ⟪f x a, fderiv ℝ (fun y => f y a) x (Pi.single k 1)⟫ := by
  have h : HasFDerivAt (sqDensity f)
      (∑ a, (2 : ℕ) • (innerSL ℝ (f x a)).comp (fderiv ℝ (fun y => f y a) x)) x := by
    refine HasFDerivAt.fun_sum fun a _ => ?_
    exact (((contDiff_comp2 hf a).differentiable two_ne_zero x).hasFDerivAt).norm_sq
  unfold partialD
  rw [h.fderiv, _root_.sum_apply]
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [_root_.smul_apply, ContinuousLinearMap.comp_apply, innerSL_apply_apply, nsmul_eq_mul, Nat.cast_ofNat]

/-- The hypotheses of the nonrelativistic limit, at every point: the large part and its first derivatives converge
to those of `φ`; the small part tends to zero and its first derivative stays bounded. -/
def LargeComponentLimit (family : ℝ → DiracState m) (φ : {φ : Two // ContDiff ℝ 2 φ}) : Prop :=
  ∀ (x : Space) (a : Fin 2),
    Tendsto (fun c => (family c).large x a) atTop (𝓝 (φ.1 x a)) ∧
    (∀ v, Tendsto (fun c => fderiv ℝ (fun y => (family c).large y a) x v) atTop
      (𝓝 (fderiv ℝ (fun y => φ.1 y a) x v))) ∧
    Tendsto (fun c => (family c).small x a) atTop (𝓝 0) ∧
    (∀ v, ∃ M : ℝ, ∀ᶠ c in atTop, ‖fderiv ℝ (fun y => (family c).small y a) x v‖ ≤ M)

/-- **The limit of the J0 flow**: under those hypotheses `∇J⁰` tends to `∇(φ†φ)` at every point. -/
theorem grad_j0_tendsto (family : ℝ → DiracState m) (φ : {φ : Two // ContDiff ℝ 2 φ})
    (h : LargeComponentLimit family φ) (x : Space) :
    Tendsto (fun c => grad (j0 (family c)) x) atTop (𝓝 (grad (sqDensity φ.1) x)) := by
  refine tendsto_pi_nhds.2 fun k => ?_
  have split : ∀ c, grad (j0 (family c)) x k
      = partialD k (sqDensity (family c).large) x + partialD k (sqDensity (family c).small) x := by
    intro c
    change fderiv ℝ (fun y => sqDensity (family c).large y + sqDensity (family c).small y) x (Pi.single k 1) = _
    rw [fderiv_fun_add ((contDiff_sqDensity (family c).large_smooth).differentiable two_ne_zero x)
      ((contDiff_sqDensity (family c).small_smooth).differentiable two_ne_zero x)]
    rfl
  have large : Tendsto (fun c => partialD k (sqDensity (family c).large) x) atTop
      (𝓝 (partialD k (sqDensity φ.1) x)) := by
    rw [partialD_sqDensity φ.2]
    simp only [partialD_sqDensity (family _).large_smooth]
    refine tendsto_finsetSum _ fun a _ => Tendsto.const_mul 2 ?_
    exact (h x a).1.inner ((h x a).2.1 _)
  have small : Tendsto (fun c => partialD k (sqDensity (family c).small) x) atTop (𝓝 0) := by
    simp only [partialD_sqDensity (family _).small_smooth]
    rw [show (0 : ℝ) = ∑ a : Fin 2, 2 * 0 by simp]
    refine tendsto_finsetSum _ fun a _ => Tendsto.const_mul 2 ?_
    obtain ⟨M, hM⟩ := (h x a).2.2.2 (Pi.single k 1)
    have z : Tendsto (fun c => ‖(family c).small x a‖ * M) atTop (𝓝 0) := by
      simpa using ((h x a).2.2.1.norm).mul_const M
    refine squeeze_zero_norm' (hM.mono fun c hc => ?_) z
    exact (norm_inner_le_norm _ _).trans (mul_le_mul_of_nonneg_left hc (norm_nonneg _))
  have := large.add small
  rw [add_zero] at this
  exact this.congr fun c => (split c).symm

/-- **Zero flux passes to the limit**: if `∇J⁰ · n_c = 0` at `x` for all large `c`, and the normals `n_c` tend to
`n`, then `∇(φ†φ) · n = 0` at `x`. The converse, and convergence of surfaces or basins, are not claimed. -/
theorem zero_flux_limit (family : ℝ → DiracState m) (φ : {φ : Two // ContDiff ℝ 2 φ})
    (h : LargeComponentLimit family φ) (x : Space) (nc : ℝ → Space) (n : Space) (hn : Tendsto nc atTop (𝓝 n))
    (hz : ∀ᶠ c in atTop, ∑ k, grad (j0 (family c)) x k * nc c k = 0) :
    ∑ k, grad (sqDensity φ.1) x k * n k = 0 := by
  have t : Tendsto (fun c => ∑ k, grad (j0 (family c)) x k * nc c k) atTop
      (𝓝 (∑ k, grad (sqDensity φ.1) x k * n k)) :=
    tendsto_finsetSum _ fun k _ => (tendsto_pi_nhds.1 (grad_j0_tendsto family φ h x) k).mul
      (tendsto_pi_nhds.1 hn k)
  exact tendsto_nhds_unique t (tendsto_const_nhds.congr' (hz.mono fun c hc => hc.symm))

/-- The state with constant zero fields. -/
def zeroState : DiracState m where
  large _ _ := 0
  small _ _ := 0
  nuclei _ _ := 0
  large_smooth := contDiff_const
  small_smooth := contDiff_const

/-- At a node of `J⁰` its gradient vanishes. -/
theorem grad_j0_at_node (s : DiracState m) (x : Space) (h : j0 s x = 0) : grad (j0 s) x = 0 := by
  have nonneg : ∀ y, 0 ≤ j0 s y := fun y =>
    add_nonneg (Finset.sum_nonneg fun _ _ => sq_nonneg _) (Finset.sum_nonneg fun _ _ => sq_nonneg _)
  have min : IsLocalMin (j0 s) x := Eventually.of_forall fun y => h ▸ nonneg y
  funext k
  unfold grad partialD
  rw [min.fderiv_eq_zero]
  rfl

/-- **The J0 selector** (`POSTULATES.md` E2, default instance), with attractors labelled by the nuclei. -/
noncomputable def j0Selector (m : ℕ) :
    Selector (DiracState m) {θ : Space → ℝ // ContDiff ℝ 2 θ} Space (Fin m) where
  V s := grad (j0 s)
  attractor s := s.nuclei
  gaugeAct := gaugeState
  s1_flow θ s := by
    change grad (fun x => sqDensity (phase θ.1 s.large) x + sqDensity (phase θ.1 s.small) x) = _
    simp only [sqDensity_phase]
    rfl
  s1_attractor _ _ := rfl
  singular _ := ∅
  s2_regular s x _ := (contDiff_grad (contDiff_j0 s)).contDiffAt
  s2_null _ := measure_empty
  frameName := "nuclear rest frame; translations only are claimed here, and no boost covariance"
  moveState := shiftState
  movePoint a x := x + a
  moveVector _ v := v
  s4_frame a s x := by
    funext k
    exact partialD_shift (j0 s) a x k
  LimitData := {φ : Two // ContDiff ℝ 2 φ}
  admissible := LargeComponentLimit
  limitV φ := grad (sqDensity φ.1)
  s5_limit family φ h x := grad_j0_tendsto family φ h x
  s5_nonempty := by
    refine ⟨fun _ => zeroState, ⟨fun _ _ => 0, contDiff_const⟩, fun x a => ⟨tendsto_const_nhds, fun v => ?_,
      tendsto_const_nhds, fun v => ⟨0, Eventually.of_forall fun c => ?_⟩⟩⟩
    · exact tendsto_const_nhds
    · simp [zeroState]
  nodes s := {x | j0 s x = 0}
  nodeLaw _ _ v := v = 0
  s6_nodes s x hx _ := grad_j0_at_node s x hx

/-- The linear state `ψ = (x₀, 0; 0, 0)`. -/
noncomputable def linearState : DiracState 0 where
  large x := ![(x 0 : ℂ), 0]
  small _ _ := 0
  nuclei := Fin.elim0
  large_smooth := by
    refine contDiff_pi.2 fun a => ?_
    fin_cases a
    · exact Complex.ofRealCLM.contDiff.comp (contDiff_apply ℝ (fun _ : Fin 3 => ℝ) (0 : Fin 3))
    · exact contDiff_const
  small_smooth := contDiff_const

/-- The instance is not trivial: for the linear state the flow is not zero at `(1,0,0)`, and `x₀ = 0` is a plane
of nodes. -/
theorem j0_linearState : (j0Selector 0).V linearState ![1, 0, 0] 0 = 2 ∧
    (![0, 0, 0] : Space) ∈ (j0Selector 0).nodes linearState := by
  have e : j0 linearState = fun x => x 0 ^ 2 := by
    funext x
    simp [j0, sqDensity, linearState, Fin.sum_univ_two]
  constructor
  · change partialD 0 (j0 linearState) ![1, 0, 0] = 2
    rw [e]
    unfold partialD
    rw [fderiv_fun_pow 2 (differentiableAt_apply (0 : Fin 3) _), (hasFDerivAt_apply (𝕜 := ℝ) (0 : Fin 3) _).fderiv]
    simp
  · change j0 linearState ![0, 0, 0] = 0
    rw [e]
    simp

/-- A state with a small part of order `1/c`: large part `(x₀, 0)`, small part `(x₀/c, 0)`. -/
noncomputable def decayingState (c : ℝ) : DiracState 0 where
  large := linearState.large
  small x a := ((c⁻¹ : ℝ) : ℂ) * linearState.large x a
  nuclei := Fin.elim0
  large_smooth := linearState.large_smooth
  small_smooth := contDiff_pi.2 fun a => contDiff_const.mul (contDiff_comp2 linearState.large_smooth a)

/-- The S5 hypotheses are met by a family with a nonzero small part and a nonzero limit. -/
theorem decayingState_limit :
    LargeComponentLimit decayingState ⟨linearState.large, linearState.large_smooth⟩ := by
  intro x a
  have inv : Tendsto (fun c : ℝ => ((c⁻¹ : ℝ) : ℂ)) atTop (𝓝 0) := by
    have := (Complex.continuous_ofReal.tendsto 0).comp (tendsto_inv_atTop_zero (𝕜 := ℝ))
    simpa [Function.comp_def] using this
  refine ⟨tendsto_const_nhds, fun v => tendsto_const_nhds, ?_, fun v => ?_⟩
  · have := inv.mul_const (linearState.large x a)
    rw [zero_mul] at this
    exact this
  · refine ⟨‖fderiv ℝ (fun y => linearState.large y a) x v‖, (eventually_ge_atTop (1 : ℝ)).mono fun c hc => ?_⟩
    have d : DifferentiableAt ℝ (fun y => linearState.large y a) x :=
      (contDiff_comp2 linearState.large_smooth a).differentiable two_ne_zero x
    change ‖fderiv ℝ (fun y => ((c⁻¹ : ℝ) : ℂ) * linearState.large y a) x v‖ ≤ _
    rw [fderiv_const_mul d, _root_.smul_apply, norm_smul]
    refine mul_le_of_le_one_left (norm_nonneg _) ?_
    rw [Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (inv_nonneg.2 (zero_le_one.trans hc))]
    exact inv_le_one_of_one_le₀ hc

end AimProofs.Select
