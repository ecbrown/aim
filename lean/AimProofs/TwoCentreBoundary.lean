/- Copyright (C) 2026 Eric Brown -/
/-
Exact basins and their common boundary for the positive, decaying two-centre
model of BasinsExamples. The model is an explicit scalar density.
-/
import AimProofs.BasinsExamples

open Filter Set Matrix
open scoped Topology NNReal
open AimProofs.Select (Space)

namespace AimProofs.Basins

/-- A real scalar solution of `y' = k y` preserves the sign of `y`.
The coefficient can depend on time and only needs to be continuous on the
forward interval. -/
theorem linearFlow_zero_iff {y k : ℝ → ℝ} {T : ℝ} (hT : 0 ≤ T)
    (ck : ContinuousOn k (Ici 0)) (dy : ∀ t, 0 ≤ t → HasDerivAt y (k t * y t) t) :
    y T = 0 ↔ y 0 = 0 := by
  obtain ⟨M, bound⟩ := isCompact_Icc.exists_bound_of_continuousOn (ck.mono Icc_subset_Ici_self)
  let K : ℝ≥0 := ⟨max 0 M, le_max_left _ _⟩
  let v := fun t z : ℝ => k t * z
  have lip : ∀ t ∈ Icc 0 T, LipschitzOnWith K (v t) univ := by
    intro t ht
    apply LipschitzWith.lipschitzOnWith
    refine LipschitzWith.of_dist_le_mul fun u w => ?_
    have fact : k t * u - k t * w = k t * (u - w) := by ring
    simp only [v, Real.dist_eq, fact, abs_mul]
    exact mul_le_mul_of_nonneg_right ((by simpa [Real.norm_eq_abs] using bound t ht : |k t| ≤ M).trans
      (le_max_right 0 M)) (abs_nonneg _)
  have cy : ContinuousOn y (Icc 0 T) := fun t ht => (dy t ht.1).continuousAt.continuousWithinAt
  have dz (t : ℝ) : HasDerivAt (fun _ : ℝ => (0 : ℝ)) (v t 0) t := by
    simpa [v] using hasDerivAt_const t (0 : ℝ)
  constructor
  · intro atEnd
    have agrees := ODE_solution_unique_of_mem_Icc_left (v := v) (f := y) (g := fun _ => 0)
      (a := 0) (b := T) (K := K) (s := fun _ => univ)
      (fun t ht => lip t ⟨ht.1.le, ht.2⟩) cy
      (fun t ht => (dy t ht.1.le).hasDerivWithinAt) (fun _ _ => mem_univ _)
      continuousOn_const (fun t _ => (dz t).hasDerivWithinAt) (fun _ _ => mem_univ _) atEnd
    exact agrees (left_mem_Icc.mpr hT)
  · intro atStart
    have agrees := ODE_solution_unique_of_mem_Icc_right (v := v) (f := y) (g := fun _ => 0)
      (a := 0) (b := T) (K := K) (s := fun _ => univ)
      (fun t ht => lip t ⟨ht.1, ht.2.le⟩) cy
      (fun t ht => (dy t ht.1).hasDerivWithinAt) (fun _ _ => mem_univ _)
      continuousOn_const (fun t _ => (dz t).hasDerivWithinAt) (fun _ _ => mem_univ _) atStart
    exact agrees (right_mem_Icc.mpr hT)

theorem linearFlow_pos_iff {y k : ℝ → ℝ} {T : ℝ} (hT : 0 ≤ T)
    (ck : ContinuousOn k (Ici 0)) (dy : ∀ t, 0 ≤ t → HasDerivAt y (k t * y t) t) :
    0 < y T ↔ 0 < y 0 := by
  have cy : ContinuousOn y (Icc 0 T) := fun t ht => (dy t ht.1).continuousAt.continuousWithinAt
  constructor
  · intro atEnd
    by_contra hinit
    obtain ⟨t, ht, hzero⟩ := intermediate_value_Icc hT cy
      (show (0 : ℝ) ∈ Icc (y 0) (y T) from ⟨le_of_not_gt hinit, atEnd.le⟩)
    have initialZero := (linearFlow_zero_iff ht.1 ck dy).1 hzero
    exact atEnd.ne' ((linearFlow_zero_iff hT ck dy).2 initialZero)
  · intro atStart
    by_contra hfinal
    obtain ⟨t, ht, hzero⟩ := intermediate_value_Icc' hT cy
      (show (0 : ℝ) ∈ Icc (y T) (y 0) from ⟨le_of_not_gt hfinal, atStart.le⟩)
    exact atStart.ne' ((linearFlow_zero_iff ht.1 ck dy).1 hzero)

variable {x : Space} {γ : ℝ → Space}

theorem axial_derivative (hγ : Traj (gradient twoDensity) x γ) (s t : ℝ) (ht : 0 ≤ t) :
    HasDerivAt (fun u => s * γ u 0)
      ((4 * twoDensity (γ t) * (1 - (γ t 0)^2)) * (s * γ t 0)) t := by
  apply ((hasDerivAt_pi.1 (hγ.2 t ht) 0).const_mul s).congr_deriv
  rw [gradient_two]
  simp only [Pi.smul_apply, smul_eq_mul, Matrix.cons_val_zero]
  ring

theorem axial_coefficient_continuous (hγ : Traj (gradient twoDensity) x γ) :
    ContinuousOn (fun t => 4 * twoDensity (γ t) * (1 - (γ t 0)^2)) (Ici 0) := by
  have co := (continuous_apply (0 : Fin 3)).comp_continuousOn hγ.continuousOn
  exact (continuousOn_const.mul (contDiff_twoDensity.continuous.comp_continuousOn hγ.continuousOn)).mul
    (continuousOn_const.sub (co.pow 2))

theorem axial_sign (hγ : Traj (gradient twoDensity) x γ) (s t : ℝ) (ht : 0 ≤ t) :
    0 < s * γ t 0 ↔ 0 < s * x 0 := by
  rw [← hγ.1]
  exact linearFlow_pos_iff ht (axial_coefficient_continuous hγ) fun u hu => axial_derivative hγ s u hu

/-- Away from the plane, the unstable coordinate prevents an ascent path
from tending to the saddle. Once sufficiently near zero, the signed axial
coordinate would be positive and nondecreasing. -/
theorem not_tendsto_saddle (hγ : Traj (gradient twoDensity) x γ) (s : ℝ)
    (hs : s = 1 ∨ s = -1) (start : 0 < s * x 0) : ¬ Tendsto γ atTop (𝓝 0) := by
  intro limit
  let y := fun t : ℝ => s * γ t 0
  have lim : Tendsto y atTop (𝓝 0) := by
    simpa [y] using ((tendsto_pi_nhds.1 limit) 0).const_mul s
  have upper : ∀ᶠ t in atTop, y t < 1 := lim.eventually (Iio_mem_nhds zero_lt_one)
  obtain ⟨T, tail⟩ := eventually_atTop.1 (upper.and (eventually_ge_atTop (0 : ℝ)))
  have T0 := (tail T le_rfl).2
  have ysquare : ∀ t, (γ t 0)^2 = (y t)^2 := by
    intro t
    rcases hs with rfl | rfl <;> simp [y]
  have mono : MonotoneOn y (Ici T) := by
    refine monotoneOn_of_deriv_nonneg (convex_Ici T) ?_ ?_ ?_
    · exact ((continuous_apply (0 : Fin 3)).comp_continuousOn
        (hγ.continuousOn.mono (Ici_subset_Ici.2 T0))).const_mul s
    · intro t ht
      exact (axial_derivative hγ s t (T0.trans (interior_subset ht))).differentiableAt.differentiableWithinAt
    · intro t ht
      have htT : T ≤ t := interior_subset ht
      have ht0 := T0.trans htT
      rw [(axial_derivative hγ s t ht0).deriv, ysquare]
      have yp : 0 < y t := (axial_sign hγ s t ht0).2 start
      have yt : y t < 1 := (tail t htT).1
      have f : 0 ≤ 1 - y t ^ 2 := by nlinarith
      have dens : 0 < twoDensity (γ t) := Real.exp_pos _
      positivity
  have ypos : 0 < y T := (axial_sign hγ s T T0).2 start
  have ev : ∀ᶠ t in atTop, y T ≤ y t := by
    filter_upwards [eventually_ge_atTop T] with t ht
    exact mono (mem_Ici.mpr le_rfl) (mem_Ici.mpr ht) ht
  exact ypos.not_ge (ge_of_tendsto lim ev)

/-- The left and right basins are the full open half-spaces separated by the
saddle plane, including trajectories that start below the saddle density. -/
theorem twoDensity_attractor_basin (s : ℝ) (hs : s = 1 ∨ s = -1) :
    basin (gradient twoDensity) ![s, 0, 0] = {x | 0 < s * x 0} := by
  have s2 : s * s = 1 := by rcases hs with rfl | rfl <;> norm_num
  ext x
  constructor
  · rintro ⟨γ, hγ, lim⟩
    have limY : Tendsto (fun t => s * γ t 0) atTop (𝓝 1) := by
      simpa [s2] using ((tendsto_pi_nhds.1 lim) 0).const_mul s
    have e : ∀ᶠ t in atTop, s * γ t 0 ∈ Ioi 0 := limY.eventually (Ioi_mem_nhds zero_lt_one)
    obtain ⟨t, ht, ht0⟩ := (e.and (eventually_ge_atTop (0 : ℝ))).exists
    exact (axial_sign hγ s t ht0).1 ht
  · intro start
    change 0 < s * x 0 at start
    obtain ⟨p, cp, _, γ, hγ, lim⟩ := exists_basin_critical contDiff_twoDensity two_decay two_count
      (x := x) (Real.exp_pos _)
    have limY : Tendsto (fun t => s * γ t 0) atTop (𝓝 (s * p 0)) :=
      ((tendsto_pi_nhds.1 lim) 0).const_mul s
    have ynonneg : 0 ≤ s * p 0 := ge_of_tendsto limY
      ((eventually_ge_atTop 0).mono fun t ht => ((axial_sign hγ s t ht).2 start).le)
    rcases critical_two cp.1 with rfl | rfl | rfl
    · exact False.elim (not_tendsto_saddle hγ s hs start lim)
    · rcases hs with rfl | rfl
      · exact ⟨γ, hγ, lim⟩
      · norm_num at ynonneg
    · rcases hs with rfl | rfl
      · norm_num at ynonneg
      · exact ⟨γ, hγ, lim⟩

/-- The stable set of the central saddle is exactly the interatomic plane. -/
theorem twoDensity_saddle_basin : basin (gradient twoDensity) 0 = {x | x 0 = 0} := by
  ext x
  constructor
  · rintro ⟨γ, hγ, lim⟩
    change x 0 = 0
    rcases lt_trichotomy (x 0) 0 with neg | zero | pos
    · exact False.elim (not_tendsto_saddle hγ (-1) (Or.inr rfl) (by linarith) lim)
    · exact zero
    · exact False.elim (not_tendsto_saddle hγ 1 (Or.inl rfl) (by simpa using pos) lim)
  · intro initialZero
    change x 0 = 0 at initialZero
    obtain ⟨p, cp, _, γ, hγ, lim⟩ := exists_basin_critical contDiff_twoDensity two_decay two_count
      (x := x) (Real.exp_pos _)
    have always : ∀ t, 0 ≤ t → 1 * γ t 0 = 0 := by
      intro t ht
      apply (linearFlow_zero_iff ht (axial_coefficient_continuous hγ) (axial_derivative hγ 1)).2
      simp [hγ.1, initialZero]
    have limZero : Tendsto (fun t => γ t 0) atTop (𝓝 0) := by
      refine tendsto_const_nhds.congr' ?_
      exact (eventually_ge_atTop 0).mono fun t ht => by simpa using (always t ht).symm
    have pzero : p 0 = 0 := tendsto_nhds_unique (tendsto_pi_nhds.1 lim 0) limZero
    rcases critical_two cp.1 with rfl | rfl | rfl
    · exact ⟨γ, hγ, lim⟩
    · norm_num at pzero
    · norm_num at pzero

/-- Both attracting basins have the saddle's stable set as their entire
frontier. This identifies the IAS of this model as a set. -/
theorem twoDensity_attractor_frontier (s : ℝ) (hs : s = 1 ∨ s = -1) :
    frontier (basin (gradient twoDensity) ![s, 0, 0]) = basin (gradient twoDensity) 0 := by
  rw [twoDensity_attractor_basin s hs, twoDensity_saddle_basin]
  let f : Space → ℝ := fun x => x 0
  have of : IsOpenMap f := isOpenMap_eval 0
  have cf : Continuous f := continuous_apply 0
  rcases hs with rfl | rfl
  · have e : {x : Space | 0 < 1 * x 0} = f ⁻¹' Ioi 0 := by ext x; simp [f]
    rw [e, ← of.preimage_frontier_eq_frontier_preimage cf, frontier_Ioi]
    rfl
  · have e : {x : Space | 0 < -1 * x 0} = f ⁻¹' Iio 0 := by
      ext x
      simp [f]
    rw [e, ← of.preimage_frontier_eq_frontier_preimage cf, frontier_Iio]
    rfl

/-- The density-gradient normal component vanishes along the common plane. -/
theorem twoDensity_plane_zero_flux (x : Space) (hx : x 0 = 0) : gradient twoDensity x 0 = 0 := by
  simp [gradient_two, hx]

end AimProofs.Basins
