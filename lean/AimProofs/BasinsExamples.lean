/- Copyright (C) 2026 Eric Brown -/
/-
The hypotheses of the S3 theorems can be met by states of the J0 selector: a spherical Gaussian (one atom) and a
density with two maxima and a saddle (two atoms). These are mathematical states, not solutions of any field
equation.
-/
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.Normed.Group.CocompactMap
import AimProofs.BasinsPartition

open MeasureTheory Filter Set Metric Matrix
open scoped Topology

namespace AimProofs.Basins

open AimProofs.Select (Space)

/-- The state with large part `(exp(-q/2), 0)` and vanishing small part, so that `J⁰ = exp(-q)`. -/
noncomputable def expState {m : ℕ} (q : Space → ℝ) (hq : ContDiff ℝ 2 q) (R : Fin m → Space) :
    Select.DiracState m where
  large x := ![(Real.exp (-q x / 2) : ℂ), 0]
  small _ _ := 0
  nuclei := R
  large_smooth := by
    refine contDiff_pi.2 fun a => ?_
    fin_cases a
    · exact Complex.ofRealCLM.contDiff.comp ((hq.neg.div_const 2).exp)
    · exact contDiff_const
  small_smooth := contDiff_const

theorem j0_expState {m : ℕ} (q : Space → ℝ) (hq : ContDiff ℝ 2 q) (R : Fin m → Space) :
    Select.j0 (expState q hq R) = fun x => Real.exp (-q x) := by
  funext x
  have : Real.exp (-q x / 2) ^ 2 = Real.exp (-q x) := by
    rw [sq, ← Real.exp_add, add_halves]
  simp only [Select.j0, Select.sqDensity, expState, Fin.sum_univ_two, Matrix.cons_val_zero, Matrix.cons_val_one,
    Matrix.cons_val_fin_one, Complex.norm_real, Real.norm_eq_abs, sq_abs, norm_zero, this]
  ring

/-- `exp(-q)` vanishes at infinity when `q` grows at least like the square of the norm. -/
theorem tendsto_exp_neg_of_le {n : ℕ} (q : (Fin n → ℝ) → ℝ) (C : ℝ) (h : ∀ x, ‖x‖ ^ 2 - C ≤ q x) :
    Tendsto (fun x => Real.exp (-q x)) (cocompact (Fin n → ℝ)) (𝓝 0) := by
  refine Real.tendsto_exp_neg_atTop_nhds_zero.comp (tendsto_atTop_mono h ?_)
  have : Tendsto (fun x : Fin n → ℝ => ‖x‖ ^ 2) (cocompact _) atTop :=
    (tendsto_pow_atTop two_ne_zero).comp tendsto_norm_cocompact_atTop
  exact tendsto_atTop_add_const_right _ (-C) this

/-! ### One atom -/

/-- The exponent of the spherical Gaussian. -/
def ballQ (x : Space) : ℝ :=
  x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2

theorem contDiff_coord (i : Fin 3) : ContDiff ℝ 2 (fun x : Space => x i) :=
  contDiff_apply ℝ (fun _ : Fin 3 => ℝ) i

theorem contDiff_ballQ : ContDiff ℝ 2 ballQ :=
  (((contDiff_coord 0).pow 2).add ((contDiff_coord 1).pow 2)).add ((contDiff_coord 2).pow 2)

/-- The spherical Gaussian density. -/
noncomputable def ballDensity (x : Space) : ℝ :=
  Real.exp (-ballQ x)

theorem contDiff_ballDensity : ContDiff ℝ 2 ballDensity :=
  contDiff_ballQ.neg.exp

theorem gradient_ball (x : Space) :
    gradient ballDensity x = ballDensity x • ![-(2 * x 0), -(2 * x 1), -(2 * x 2)] := by
  have c : ∀ i : Fin 3, HasFDerivAt (fun y : Space => y i) (ContinuousLinearMap.proj i) x :=
    fun i => (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) i).hasFDerivAt
  have q := (((c 0).pow 2).add ((c 1).pow 2)).add ((c 2).pow 2)
  have d : HasFDerivAt ballDensity _ x := q.neg.exp
  funext k
  unfold gradient
  rw [d.fderiv]
  fin_cases k <;> simp [ballDensity, ballQ]

theorem critical_ball {p : Space} (h : gradient ballDensity p = 0) : p = 0 := by
  rw [gradient_ball, smul_eq_zero] at h
  rcases h with h | h
  · exact absurd h (Real.exp_pos _).ne'
  · funext k
    have := congrFun h k
    fin_cases k <;> simpa using this

theorem ball_decay : Tendsto ballDensity (cocompact Space) (𝓝 0) := by
  refine tendsto_exp_neg_of_le ballQ 0 fun x => ?_
  rw [sub_zero]
  refine (sq_norm_le_sum x).trans (le_of_eq ?_)
  rw [Fin.sum_univ_three]
  rfl

theorem ball_count : (criticalSet ballDensity).Countable :=
  (countable_singleton (0 : Space)).mono fun _ hp => critical_ball hp.1

/-- Every point of space flows to the origin. -/
theorem ball_basin : basin (gradient ballDensity) 0 = univ :=
  eq_univ_of_forall fun _ =>
    unimodal_basin contDiff_ballDensity ball_decay (fun _ hp => critical_ball hp.1) (Real.exp_pos _)

/-- The one-nucleus Gaussian state. -/
noncomputable def ballState : Select.DiracState 1 :=
  expState ballQ contDiff_ballQ ![0]

/-- **S3 holds for a state of the J0 selector with one atom.** -/
theorem ball_partition : (Select.j0Selector 1).Partition ballState := by
  have e : Select.j0 ballState = ballDensity := j0_expState _ _ _
  refine j0_partition ballState ?_ ?_ ?_ ?_ ?_
  · rw [e]
    exact Eventually.of_forall fun x => Real.exp_pos _
  · rw [e]
    exact ball_decay
  · rw [e]
    exact ball_count
  · exact fun i j _ => Subsingleton.elim i j
  · rw [e]
    intro p hp
    exact ⟨0, (critical_ball hp.1.1).symm⟩

/-! ### Two atoms and a saddle -/

/-- The exponent of the two-centre density. -/
def twoQ (x : Space) : ℝ :=
  (x 0 ^ 2 - 1) ^ 2 + x 1 ^ 2 + x 2 ^ 2

theorem contDiff_twoQ : ContDiff ℝ 2 twoQ :=
  (((((contDiff_coord 0).pow 2).sub contDiff_const).pow 2).add ((contDiff_coord 1).pow 2)).add
    ((contDiff_coord 2).pow 2)

/-- A density with two centres, `(±1,0,0)` (maxima, `two_maxima`), and a saddle at the origin. -/
noncomputable def twoDensity (x : Space) : ℝ :=
  Real.exp (-twoQ x)

theorem contDiff_twoDensity : ContDiff ℝ 2 twoDensity :=
  contDiff_twoQ.neg.exp

theorem gradient_two (x : Space) :
    gradient twoDensity x = twoDensity x • ![-(4 * x 0 * (x 0 ^ 2 - 1)), -(2 * x 1), -(2 * x 2)] := by
  have c : ∀ i : Fin 3, HasFDerivAt (fun y : Space => y i) (ContinuousLinearMap.proj i) x :=
    fun i => (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) i).hasFDerivAt
  have q := (((((c 0).pow 2).sub_const 1).pow 2).add ((c 1).pow 2)).add ((c 2).pow 2)
  have d : HasFDerivAt twoDensity _ x := q.neg.exp
  funext k
  unfold gradient
  rw [d.fderiv]
  fin_cases k <;> simp [twoDensity, twoQ] <;> ring

/-- The two centres. -/
def twoNuclei : Fin 2 → Space :=
  ![![1, 0, 0], ![-1, 0, 0]]

theorem critical_two {p : Space} (h : gradient twoDensity p = 0) : p = 0 ∨ p = ![1, 0, 0] ∨ p = ![-1, 0, 0] := by
  rw [gradient_two, smul_eq_zero] at h
  rcases h with h | h
  · exact absurd h (Real.exp_pos _).ne'
  have h0 : 4 * p 0 * (p 0 ^ 2 - 1) = 0 := by simpa using congrFun h 0
  have h1 : p 1 = 0 := by simpa using congrFun h 1
  have h2 : p 2 = 0 := by simpa using congrFun h 2
  have form : p = ![p 0, 0, 0] := by
    funext k
    fin_cases k <;> simp [h1, h2]
  rcases mul_eq_zero.1 h0 with c | c
  · have c' : p 0 = 0 := by linarith
    left
    rw [form, c']
    funext k
    fin_cases k <;> simp
  · have : (p 0 - 1) * (p 0 + 1) = 0 := by
      rw [← c]
      ring
    rcases mul_eq_zero.1 this with d | d
    · have d' : p 0 = 1 := by linarith
      exact Or.inr (Or.inl (by rw [form, d']))
    · have d' : p 0 = -1 := by linarith
      exact Or.inr (Or.inr (by rw [form, d']))

/-- The density attains its largest value at both centres. -/
theorem two_maxima (i : Fin 2) (x : Space) : twoDensity x ≤ twoDensity (twoNuclei i) := by
  have z : twoQ (twoNuclei i) = 0 := by
    fin_cases i <;> simp [twoQ, twoNuclei]
  unfold twoDensity
  rw [z]
  refine Real.exp_le_exp.2 (neg_le_neg ?_)
  unfold twoQ
  positivity

/-- The origin is critical and has a direction of positive curvature. -/
theorem two_saddle : gradient twoDensity 0 = 0 ∧ ∃ v, 0 < v ⬝ᵥ hessian twoDensity 0 *ᵥ v := by
  refine ⟨?_, Pi.single 0 1, ?_⟩
  · rw [gradient_two]
    funext k
    fin_cases k <;> simp
  have e : Pi.single 0 1 ⬝ᵥ hessian twoDensity 0 *ᵥ Pi.single 0 1
      = fderiv ℝ (gradient twoDensity) 0 (Pi.single 0 1) 0 := by
    rw [single_one_dotProduct, fderiv_gradient]
  rw [e]
  have d : DifferentiableAt ℝ (gradient twoDensity) 0 :=
    (contDiff_gradient contDiff_twoDensity).differentiable one_ne_zero 0
  have line : HasDerivAt (fun t : ℝ => (Pi.single 0 t : Space)) (Pi.single 0 1) 0 := by
    refine hasDerivAt_pi.2 fun k => ?_
    fin_cases k
    · exact (hasDerivAt_id (0 : ℝ)).congr_of_eventuallyEq (Eventually.of_forall fun t => by simp)
    · exact (hasDerivAt_const (0 : ℝ) (0 : ℝ)).congr_of_eventuallyEq (Eventually.of_forall fun t => by simp)
    · exact (hasDerivAt_const (0 : ℝ) (0 : ℝ)).congr_of_eventuallyEq (Eventually.of_forall fun t => by simp)
  have at0 : (Pi.single 0 (0 : ℝ) : Space) = 0 := Pi.single_zero 0
  have chain : HasDerivAt (fun t : ℝ => gradient twoDensity (Pi.single 0 t))
      (fderiv ℝ (gradient twoDensity) 0 (Pi.single 0 1)) 0 := by
    have := d.hasFDerivAt
    rw [← at0] at this
    have := this.comp_hasDerivAt (0 : ℝ) line
    rwa [at0] at this
  have first := hasDerivAt_pi.1 chain 0
  have f : (fun t : ℝ => gradient twoDensity (Pi.single 0 t) 0)
      = fun t => Real.exp (-(t ^ 2 - 1) ^ 2) * (-(4 * t * (t ^ 2 - 1))) := by
    funext t
    rw [gradient_two]
    simp [twoDensity, twoQ]
  rw [f] at first
  have direct : HasDerivAt (fun t : ℝ => Real.exp (-(t ^ 2 - 1) ^ 2) * (-(4 * t * (t ^ 2 - 1))))
      (Real.exp (-1) * 4) 0 := by
    have a : HasDerivAt (fun t : ℝ => t ^ 2 - 1) 0 0 := by
      simpa using ((hasDerivAt_pow 2 (0 : ℝ)).sub_const 1)
    have b : HasDerivAt (fun t : ℝ => Real.exp (-(t ^ 2 - 1) ^ 2)) 0 0 := by
      simpa using ((a.pow 2).neg).exp
    have c : HasDerivAt (fun t : ℝ => -(4 * t * (t ^ 2 - 1))) 4 0 := by
      have := (((hasDerivAt_id (0 : ℝ)).const_mul 4).mul a).neg
      refine (this.congr_of_eventuallyEq (Eventually.of_forall fun t => ?_)).congr_deriv ?_
      · simp
      · norm_num
    refine (b.mul c).congr_deriv ?_
    norm_num
  rw [first.unique direct]
  positivity

theorem two_decay : Tendsto twoDensity (cocompact Space) (𝓝 0) := by
  refine tendsto_exp_neg_of_le twoQ (5 / 4) fun x => ?_
  have := sq_norm_le_sum x
  rw [Fin.sum_univ_three] at this
  unfold twoQ
  nlinarith [sq_nonneg (x 0 ^ 2 - 3 / 2)]

theorem two_count : (criticalSet twoDensity).Countable := by
  refine (((countable_singleton (![-1, 0, 0] : Space)).insert ![1, 0, 0]).insert 0).mono fun p hp => ?_
  exact critical_two hp.1

theorem two_peaks : peaks twoDensity ⊆ range twoNuclei := by
  intro p hp
  rcases critical_two hp.1.1 with rfl | rfl | rfl
  · exact absurd two_saddle.2 hp.2
  · exact ⟨0, rfl⟩
  · exact ⟨1, rfl⟩

theorem twoNuclei_injective : Function.Injective twoNuclei := by
  intro i j h
  have := congrFun h 0
  fin_cases i <;> fin_cases j <;> first | rfl | (norm_num [twoNuclei] at this)

/-- The two-nucleus state. -/
noncomputable def twoState : Select.DiracState 2 :=
  expState twoQ contDiff_twoQ twoNuclei

/-- **S3 holds for a state of the J0 selector with two atoms** separated through a saddle. -/
theorem two_partition : (Select.j0Selector 2).Partition twoState := by
  have e : Select.j0 twoState = twoDensity := j0_expState _ _ _
  refine j0_partition twoState ?_ ?_ ?_ twoNuclei_injective ?_
  · rw [e]
    exact Eventually.of_forall fun x => Real.exp_pos _
  · rw [e]
    exact two_decay
  · rw [e]
    exact two_count
  · rw [e]
    exact two_peaks

/-- Both atoms of the example have positive volume: each contains the points on its side of the plane `x₀ = 0`
whose density exceeds that at the saddle. -/
theorem two_atoms_positive (s : ℝ) (hs : s = 1 ∨ s = -1) :
    0 < volume (basin (gradient twoDensity) ![s, 0, 0]) := by
  set U : Set Space := {x | 0 < s * x 0 ∧ Real.exp (-1) < twoDensity x} with hU
  have side : Continuous fun x : Space => s * x 0 := continuous_const.mul (continuous_apply 0)
  have open_ : IsOpen U := by
    have a : IsOpen {x : Space | 0 < s * x 0} := isOpen_lt (continuous_const : Continuous fun _ : Space => (0 : ℝ)) side
    have b : IsOpen {x : Space | Real.exp (-1) < twoDensity x} :=
      isOpen_lt (continuous_const : Continuous fun _ : Space => Real.exp (-1)) contDiff_twoDensity.continuous
    exact a.inter b
  have s2 : s * s = 1 := by rcases hs with rfl | rfl <;> norm_num
  have ne : U.Nonempty := by
    refine ⟨![s, 0, 0], ?_, ?_⟩
    · simp [s2]
    · have : twoQ ![s, 0, 0] = 0 := by
        simp [twoQ, sq s, s2]
      unfold twoDensity
      rw [this]
      exact Real.exp_lt_exp.2 (by norm_num)
  refine lt_of_lt_of_le (open_.measure_pos volume ne) (measure_mono fun x ⟨side, high⟩ => ?_)
  obtain ⟨p, hp, _, γ, hγ, hl⟩ := exists_basin_critical contDiff_twoDensity two_decay two_count
    (x := x) (Real.exp_pos _)
  have keep : ∀ t, 0 ≤ t → 0 < s * γ t 0 := by
    intro t ht
    by_contra c
    push Not at c
    have cont : ContinuousOn (fun u => s * γ u 0) (Icc 0 t) :=
      continuousOn_const.mul ((continuous_apply 0).comp_continuousOn (hγ.continuousOn.mono Icc_subset_Ici_self))
    have mem : (0 : ℝ) ∈ Icc (s * γ t 0) (s * γ 0 0) := ⟨c, by rw [hγ.1]; exact side.le⟩
    obtain ⟨u, hu, z⟩ := intermediate_value_Icc' ht cont mem
    have s0 : s ≠ 0 := by rcases hs with rfl | rfl <;> norm_num
    have g0 : γ u 0 = 0 := (mul_eq_zero.1 z).resolve_left s0
    have up : twoDensity (γ 0) ≤ twoDensity (γ u) := monotoneOn_density contDiff_twoDensity hγ self_mem_Ici hu.1 hu.1
    rw [hγ.1] at up
    have low : twoDensity (γ u) ≤ Real.exp (-1) := by
      refine Real.exp_le_exp.2 (neg_le_neg ?_)
      unfold twoQ
      rw [g0]
      nlinarith [sq_nonneg (γ u 1), sq_nonneg (γ u 2)]
    exact absurd (lt_of_lt_of_le high (up.trans low)) (lt_irrefl _)
  have lim : Tendsto (fun t => s * γ t 0) atTop (𝓝 (s * p 0)) := (tendsto_pi_nhds.1 hl 0).const_mul s
  have nonneg : 0 ≤ s * p 0 := ge_of_tendsto lim ((eventually_ge_atTop 0).mono fun t ht => (keep t ht).le)
  have high' : Real.exp (-1) < twoDensity p := lt_of_lt_of_le high (density_le_of_tendsto contDiff_twoDensity hγ hl)
  have target : p = ![s, 0, 0] := by
    rcases critical_two hp.1 with rfl | rfl | rfl
    · have : twoDensity 0 = Real.exp (-1) := by
        simp [twoDensity, twoQ]
      exact absurd (this ▸ high') (lt_irrefl _)
    · rcases hs with rfl | rfl
      · rfl
      · norm_num at nonneg
    · rcases hs with rfl | rfl
      · norm_num at nonneg
      · rfl
  exact ⟨γ, hγ, target ▸ hl⟩

end AimProofs.Basins
