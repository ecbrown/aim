/- Copyright (C) 2026 Eric Brown -/
/-
Instances showing that hypotheses of the other files can be met together: zero flux on the faces of a box with a
cusp inside; a nucleus with a cusp that is not a maximum; and an unconditional finite-to-point nucleus limit.

The functions are mathematical, not solutions of wave equations.

Register entries: C4, C5, F1.
-/
import AimProofs.CuspsSmeared

open Complex MeasureTheory Filter Set Metric
open scoped Topology
open AimProofs.Open (boxFlux)
open AimProofs.Core

namespace AimProofs.Cusps

variable {n : ℕ} {S : Finset (Pt n)}

/-- The class of orbitals is closed under multiplication by a twice continuously differentiable function. -/
theorem CuspOrbital.smooth_mul {ψ χ : Pt n → ℂ} (h : CuspOrbital S 2 ψ) (hχ : ContDiff ℝ 2 χ) :
    CuspOrbital S 2 (fun x => χ x * ψ x) := by
  have c0 : SingBound S 0 χ := SingBound.of_continuous fun _ _ => hχ.continuous.continuousAt
  have c1 : ∀ i, SingBound S 0 (pd i χ) := fun i =>
    SingBound.of_continuous fun _ _ => (contDiff_pd (m := 1) hχ (by norm_num) i).continuous.continuousAt
  have c2 : ∀ i j, SingBound S 0 (pd i (pd j χ)) := fun i j => SingBound.of_continuous fun _ _ =>
    (contDiff_pd (m := 0) (contDiff_pd (m := 1) hχ (by norm_num) j) (by norm_num) i).continuous.continuousAt
  have dχ : ∀ x, DifferentiableAt ℝ χ x := fun x => hχ.differentiable two_ne_zero x
  have dψ : ∀ x, x ∉ S → DifferentiableAt ℝ ψ x := fun x hx => (h.smooth x hx).differentiableAt (by norm_num)
  have first : ∀ i x, x ∉ S → pd i (fun y => χ y * ψ y) x = pd i χ x * ψ x + χ x * pd i ψ x :=
    fun i x hx => pd_mul (dχ x) (dψ x hx) i
  have two : ∀ {f g : Pt n → ℂ}, SingBound S 0 f → SingBound S 0 g → SingBound S 0 (fun x => f x * g x) := by
    intro f g hf hg
    simpa only [add_zero] using hf.mul hg
  refine ⟨fun x hx => hχ.contDiffAt.mul (h.smooth x hx), two c0 h.value, fun i => ?_, fun i j => ?_⟩
  · exact ((two (c1 i) h.value).add (two c0 (h.grad i))).congr fun x hx => (first i x hx)
  · have a : SingBound S 1 (fun x => pd i (pd j χ) x * ψ x) := (two (c2 i j) h.value).weaken zero_le_one
    have b : SingBound S 1 (fun x => pd j χ x * pd i ψ x) := (two (c1 j) (h.grad i)).weaken zero_le_one
    have c : SingBound S 1 (fun x => pd i χ x * pd j ψ x) := (two (c1 i) (h.grad j)).weaken zero_le_one
    have d : SingBound S 1 (fun x => χ x * pd i (pd j ψ) x) := by
      have := c0.mul (h.hess i j)
      rwa [zero_add] at this
    refine ((a.add b).add (c.add d)).congr fun x hx => ?_
    have ev : pd j (fun y => χ y * ψ y) =ᶠ[𝓝 x] fun y => pd j χ y * ψ y + χ y * pd j ψ y :=
      (notMem_nhds hx).mono fun y hy => first j y hy
    have e1 : DifferentiableAt ℝ (pd j χ) x :=
      (contDiff_pd (m := 1) hχ (by norm_num) j).differentiable one_ne_zero x
    have e2 : DifferentiableAt ℝ (pd j ψ) x :=
      (contDiffAt_pd (m := 1) (h.smooth x hx) (by norm_num) j).differentiableAt one_ne_zero
    rw [pd_congr ev, pd_add (f := fun y => pd j χ y * ψ y) (g := fun y => χ y * pd j ψ y) (e1.mul (dψ x hx))
      ((dχ x).mul e2), pd_mul e1 (dψ x hx), pd_mul (dχ x) e2]

/-- A smooth cut-off at the origin of three-dimensional space: one within `1/2`, zero beyond `1`. -/
noncomputable def cut : ContDiffBump (0 : Pt 2) := ⟨1 / 2, 1, by norm_num, by norm_num⟩

/-- The 1s function cut off smoothly inside the cube of half-width two. -/
noncomputable def cutOrbital (x : Pt 2) : ℂ := (cut x : ℂ) * orbital1s 0 1 x

/-- **Zero flux and a cusp together**: for the cut-off 1s function the density has zero flux on the faces of the
cube `[-2,2]^3`, its cusp at the origin is untouched, and `∫K = ∫G` over the cube.

Register: C4, F1. -/
theorem cut_example :
    ZeroFluxOnFaces (cdensity (fun _ : Unit => 1) (fun _ => cutOrbital)) (fun _ => -2) (fun _ => 2) ∧
      (∀ x : Pt 2, ‖x‖ < 1 / 2 → cutOrbital x = orbital1s 0 1 x) ∧
      ∫ x in Icc (fun _ => -2 : Pt 2) (fun _ => 2),
          ckineticK 1 (fun _ _ => 0) (fun _ : Unit => 1) (fun _ => cutOrbital) x
        = ∫ x in Icc (fun _ => -2 : Pt 2) (fun _ => 2),
          ckineticG 1 (fun _ _ => 0) (fun _ : Unit => 1) (fun _ => cutOrbital) x := by
  have sm : ContDiff ℝ 2 (fun x : Pt 2 => (cut x : ℂ)) := ofRealCLM.contDiff.comp cut.contDiff
  have cls : CuspOrbital {0} 2 cutOrbital := (cuspOrbital_1s 0 1 2).smooth_mul sm
  have flux : ZeroFluxOnFaces (cdensity (fun _ : Unit => 1) (fun _ => cutOrbital)) (fun _ => -2) (fun _ => 2) := by
    have zero : ∀ x : Pt 2, 1 < ‖x‖ → ∀ i, partialD i (cdensity (fun _ : Unit => 1) (fun _ => cutOrbital)) x = 0 := by
      intro x hx i
      have ev : cdensity (fun _ : Unit => 1) (fun _ => cutOrbital) =ᶠ[𝓝 x] fun _ => 0 := by
        have : ∀ᶠ y in 𝓝 x, 1 < ‖y‖ := continuous_norm.continuousAt.eventually_const_lt hx
        refine this.mono fun y hy => ?_
        have : cut y = 0 := cut.zero_of_le_dist (by
          rw [dist_zero_right]
          exact hy.le)
        simp [cdensity, cutOrbital, this]
      unfold partialD
      rw [ev.fderiv_eq]
      simp
    intro i y _
    have far : ∀ t : ℝ, |t| = 2 → 1 < ‖(i.insertNth (α := fun _ => ℝ) t y : Pt 2)‖ := by
      intro t ht
      refine lt_of_lt_of_le one_lt_two ?_
      have := norm_le_pi_norm (i.insertNth (α := fun _ => ℝ) t y : Pt 2) i
      rwa [Fin.insertNth_apply_same, Real.norm_eq_abs, ht] at this
    exact ⟨zero _ (far _ (by norm_num)) i, zero _ (far _ (by norm_num)) i⟩
  refine ⟨flux, fun x hx => ?_, ?_⟩
  · have : cut x = 1 := cut.one_of_mem_closedBall (by
      rw [mem_closedBall, dist_zero_right]
      exact hx.le)
    simp [cutOrbital, this]
  refine box_integral_ckineticK_eq_ckineticG (S := {0}) (by norm_num) 1 _ (fun _ => contDiff_const) _
    (fun _ => cls) _ _ (fun _ => by norm_num) (fun q hq _ k => ?_) flux
  rw [Finset.mem_singleton.1 hq]
  norm_num

/-- **A cusp that is not a maximum.** For `exp(-5) exp(-2|x - A|) + exp(-2|x - B|)`, `|A - B| = 2`, the density has a
cusp of positive strength at `A` and still takes larger values arbitrarily close to `A`.

Register: C4, F1. -/
theorem nondominant_example :
    ¬ IsLocalMax (fun x => Real.exp (-5) * slater (centre true) 2 x + slater (centre false) 2 x) (centre true) := by
  have ne : centre true ≠ centre false := centre_ne
  refine not_isLocalMax_of_slater (ζ := 2) (c := Real.exp (-5)) (g := slater (centre false) 2) (fun _ => rfl)
    (contDiffAt_slater ne) (by positivity) ?_
  have dist : rad (centre false) (centre true) = 2 := by
    unfold rad
    rw [Fin.sum_univ_three]
    simp [centre]
    norm_num
  have grad : ∑ k, pd k (slater (centre false) 2) (centre true) ^ 2 = (2 * Real.exp (-4)) ^ 2 := by
    simp only [pd_slater ne, dist, slater]
    rw [Fin.sum_univ_three]
    simp [centre]
    norm_num
  rw [grad, Real.sqrt_sq (by positivity)]
  exact mul_lt_mul_of_pos_left (Real.exp_lt_exp.2 (by norm_num)) two_pos

/-- **The finite-to-point limit, unconditional for a fixed continuous density** on every box: potential-energy and
force integrals against a Gaussian nucleus tend to those against the point nucleus.

Register: C4, C5, F1. -/
theorem nucleus_limit_box (p : Pt 2) (Z : ℝ) {f : Pt 2 → ℝ} (hf : Continuous f) (a b : Pt 2) :
    Tendsto (fun s => ∫ x in Icc a b, f x * nucleusPot p Z s x) atTop (𝓝 (∫ x in Icc a b, f x * coulomb p Z x)) ∧
      ∀ i, Tendsto (fun s => ∫ x in Icc a b, f x * pd i (nucleusPot p Z s) x) atTop
        (𝓝 (∫ x in Icc a b, f x * pd i (coulomb p Z) x)) := by
  have int := integrableOn_div_rad_sq p (g := fun x => |f x|) hf.abs a b
  have m : ∀ᶠ _s : ℝ in atTop, AEStronglyMeasurable f (volume.restrict (Icc a b)) :=
    Eventually.of_forall fun _ => hf.aestronglyMeasurable
  have bd : ∀ᶠ _s : ℝ in atTop, ∀ᵐ x ∂volume.restrict (Icc a b), |f x| ≤ |f x| :=
    Eventually.of_forall fun _ => Eventually.of_forall fun _ => le_rfl
  have cv : ∀ᵐ x ∂volume.restrict (Icc a b), Tendsto (fun _ : ℝ => f x) atTop (𝓝 (f x)) :=
    Eventually.of_forall fun _ => tendsto_const_nhds
  exact ⟨tendsto_integral_nucleusPot p Z _ (fun _ => f) f _ m bd cv int.2,
    fun i => tendsto_integral_nucleusForce p Z i _ (fun _ => f) f _ m bd cv int.1⟩

end AimProofs.Cusps
