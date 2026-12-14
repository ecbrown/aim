/- Copyright (C) 2026 Eric Brown -/
/-
Affine maps `x ↦ A x + c` of coordinate space that carry a flow to itself, `V (A x + c) = A (V x)`. With `Aᵀ A = 1`
they are the isometries of Euclidean space (rotations, reflections, translations and their products): they carry
basins onto basins and keep volume, so integrals over the basin of `a` and over the basin of its image are related.
A point fixed by such a map stays fixed along the flow, and no trajectory from outside the fixed set reaches it. A
fixed plane need not be a boundary of a basin: an explicit density.

Isometries are written as matrices, because the norm that Lean gives `Fin n → ℝ` is the largest absolute coordinate,
whose isometries are only the permutations of coordinates with signs, followed by translations.
-/
import Mathlib.MeasureTheory.Measure.Lebesgue.Basic
import AimProofs.BasinsExamples
import AimProofs.BasinsSphere

open MeasureTheory Filter Set Metric Matrix
open scoped Topology

namespace AimProofs.Basins

variable {n : ℕ} {V : (Fin n → ℝ) → (Fin n → ℝ)} {A : Matrix (Fin n) (Fin n) ℝ} {c : Fin n → ℝ}

/-- An affine map that carries the field to itself carries trajectories to trajectories. -/
theorem Traj.affine (comm : ∀ x, V (A *ᵥ x + c) = A *ᵥ V x) {x : Fin n → ℝ} {γ : ℝ → (Fin n → ℝ)} (h : Traj V x γ) :
    Traj V (A *ᵥ x + c) fun t => A *ᵥ γ t + c := by
  refine ⟨by simp only [h.1], fun t ht => ?_⟩
  rw [comm]
  exact ((LinearMap.toContinuousLinearMap A.mulVecLin).hasFDerivAt.comp_hasDerivAt t (h.2 t ht)).add_const c

/-- It therefore carries the basin of `a` into the basin of the image of `a`. -/
theorem mapsTo_basin_affine (comm : ∀ x, V (A *ᵥ x + c) = A *ᵥ V x) (a : Fin n → ℝ) :
    MapsTo (fun x => A *ᵥ x + c) (basin V a) (basin V (A *ᵥ a + c)) := by
  rintro x ⟨γ, hγ, hl⟩
  have cg : Continuous fun y : Fin n → ℝ => A *ᵥ y + c :=
    (continuous_const.matrix_mulVec continuous_id).add continuous_const
  exact ⟨_, hγ.affine comm, (cg.tendsto a).comp hl⟩

/-- **An isometry that the flow commutes with maps basins onto basins.** -/
theorem image_basin_isometry (hA : Aᵀ * A = 1) (comm : ∀ x, V (A *ᵥ x + c) = A *ᵥ V x) (a : Fin n → ℝ) :
    (fun x => A *ᵥ x + c) '' basin V a = basin V (A *ᵥ a + c) := by
  have hA' : A * Aᵀ = 1 := mul_eq_one_comm.1 hA
  -- the inverse is `y ↦ Aᵀ y - Aᵀ c`, and it carries the field to itself too
  have back : ∀ y, A *ᵥ (Aᵀ *ᵥ y + -(Aᵀ *ᵥ c)) + c = y := fun y => by
    rw [mulVec_add, mulVec_neg, mulVec_mulVec, mulVec_mulVec, hA', one_mulVec, one_mulVec, neg_add_cancel_right]
  have comm' : ∀ y, V (Aᵀ *ᵥ y + -(Aᵀ *ᵥ c)) = Aᵀ *ᵥ V y := fun y => by
    have e := comm (Aᵀ *ᵥ y + -(Aᵀ *ᵥ c))
    rw [back] at e
    rw [e, mulVec_mulVec, hA, one_mulVec]
  refine Subset.antisymm (mapsTo_basin_affine comm a).image_subset fun y hy => ?_
  refine ⟨_, ?_, back y⟩
  have := mapsTo_basin_affine comm' (A *ᵥ a + c) hy
  have e : Aᵀ *ᵥ (A *ᵥ a + c) + -(Aᵀ *ᵥ c) = a := by
    rw [mulVec_add, mulVec_mulVec, hA, one_mulVec, add_neg_cancel_right]
  rwa [e] at this

/-- An isometry of Euclidean space keeps volume. -/
theorem measurePreserving_isometry (hA : Aᵀ * A = 1) (c : Fin n → ℝ) :
    MeasurePreserving fun x : Fin n → ℝ => A *ᵥ x + c := by
  have d : A.det * A.det = 1 := by
    have := congrArg Matrix.det hA
    rwa [det_mul, det_transpose, det_one] at this
  have d0 : A.det ≠ 0 := fun h => by
    rw [h, mul_zero] at d
    exact zero_ne_one d
  have one : |A.det| = 1 := by
    have : |A.det| * |A.det| = 1 := by rw [← abs_mul, d, abs_one]
    nlinarith [abs_nonneg A.det]
  have lin : MeasurePreserving fun x : Fin n → ℝ => A *ᵥ x := by
    refine ⟨(continuous_const.matrix_mulVec continuous_id).measurable, ?_⟩
    have := Real.map_matrix_volume_pi_eq_smul_volume_pi d0
    rw [abs_inv, one, inv_one, ENNReal.ofReal_one, one_smul] at this
    exact this
  exact (measurePreserving_add_right volume c).comp lin

/-- It is a measurable embedding. -/
theorem measurableEmbedding_isometry (hA : Aᵀ * A = 1) (c : Fin n → ℝ) :
    MeasurableEmbedding fun x : Fin n → ℝ => A *ᵥ x + c := by
  have hA' : A * Aᵀ = 1 := mul_eq_one_comm.1 hA
  let e : (Fin n → ℝ) ≃ₜ (Fin n → ℝ) :=
    { toFun := fun x => A *ᵥ x + c
      invFun := fun y => Aᵀ *ᵥ (y - c)
      left_inv := fun x => by
        change Aᵀ *ᵥ (A *ᵥ x + c - c) = x
        rw [add_sub_cancel_right, mulVec_mulVec, hA, one_mulVec]
      right_inv := fun y => by
        change A *ᵥ (Aᵀ *ᵥ (y - c)) + c = y
        rw [mulVec_mulVec, hA', one_mulVec, sub_add_cancel]
      continuous_toFun := (continuous_const.matrix_mulVec continuous_id).add continuous_const
      continuous_invFun := continuous_const.matrix_mulVec (continuous_id.sub continuous_const) }
  exact e.measurableEmbedding

/-- **Integrals over equivalent basins.** The integral over the basin of the image of `a` is the integral over the
basin of `a` of the composed function. -/
theorem setIntegral_basin_isometry (hA : Aᵀ * A = 1) (comm : ∀ x, V (A *ᵥ x + c) = A *ᵥ V x) (a : Fin n → ℝ)
    {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] (f : (Fin n → ℝ) → F) :
    ∫ x in basin V (A *ᵥ a + c), f x = ∫ x in basin V a, f (A *ᵥ x + c) := by
  rw [← image_basin_isometry hA comm a]
  exact (measurePreserving_isometry hA c).setIntegral_image_emb (measurableEmbedding_isometry hA c) f _

/-- **Quantities that the isometry carries along.** If `f (g x) = T (f x)` for an invertible continuous linear map
`T`, the integral of `f` over the basin of `g a` is `T` applied to its integral over the basin of `a`. -/
theorem setIntegral_basin_covariant (hA : Aᵀ * A = 1) (comm : ∀ x, V (A *ᵥ x + c) = A *ᵥ V x) (a : Fin n → ℝ)
    {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] (T : F ≃L[ℝ] F) {f : (Fin n → ℝ) → F}
    (cov : ∀ x, f (A *ᵥ x + c) = T (f x)) :
    ∫ x in basin V (A *ᵥ a + c), f x = T (∫ x in basin V a, f x) := by
  rw [setIntegral_basin_isometry hA comm]
  simp only [cov]
  exact T.integral_comp_comm _

/-- At a basin that the isometry keeps, the integral of such a quantity is left fixed by `T`. -/
theorem setIntegral_fixed_basin (hA : Aᵀ * A = 1) (comm : ∀ x, V (A *ᵥ x + c) = A *ᵥ V x) {a : Fin n → ℝ}
    (fixed : A *ᵥ a + c = a) {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] (T : F ≃L[ℝ] F)
    {f : (Fin n → ℝ) → F} (cov : ∀ x, f (A *ᵥ x + c) = T (f x)) :
    T (∫ x in basin V a, f x) = ∫ x in basin V a, f x := by
  have := setIntegral_basin_covariant hA comm a T cov
  rw [fixed] at this
  exact this.symm

/-! ### Gradient flows -/

/-- **The gradient of a function that an isometry keeps commutes with the isometry.** -/
theorem gradient_isometry (hA : Aᵀ * A = 1) {ρ : (Fin n → ℝ) → ℝ} (hρ : Differentiable ℝ ρ)
    (inv : ∀ x, ρ (A *ᵥ x + c) = ρ x) (x : Fin n → ℝ) : gradient ρ (A *ᵥ x + c) = A *ᵥ gradient ρ x := by
  have hA' : A * Aᵀ = 1 := mul_eq_one_comm.1 hA
  -- the chain rule gives the gradient at `x` as the transpose applied to the gradient at the image
  have chain : gradient ρ x = Aᵀ *ᵥ gradient ρ (A *ᵥ x + c) := by
    funext k
    have d : HasFDerivAt (fun y => ρ (A *ᵥ y + c))
        ((fderiv ℝ ρ (A *ᵥ x + c)).comp (LinearMap.toContinuousLinearMap A.mulVecLin)) x :=
      (hρ _).hasFDerivAt.comp x ((LinearMap.toContinuousLinearMap A.mulVecLin).hasFDerivAt.add_const c)
    simp only [inv] at d
    change fderiv ℝ ρ x (Pi.single k 1) = _
    rw [d.fderiv, ContinuousLinearMap.comp_apply, fderiv_apply_eq_sum]
    change ∑ j, (A *ᵥ Pi.single k 1) j * gradient ρ (A *ᵥ x + c) j = ∑ j, Aᵀ k j * gradient ρ (A *ᵥ x + c) j
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [mulVec_single_one]
    rfl
  rw [chain, mulVec_mulVec, hA', one_mulVec]

/-- **Atoms of a density map onto atoms** under an isometry that keeps the density. -/
theorem image_basin_gradient_isometry (hA : Aᵀ * A = 1) {ρ : (Fin n → ℝ) → ℝ} (hρ : Differentiable ℝ ρ)
    (inv : ∀ x, ρ (A *ᵥ x + c) = ρ x) (a : Fin n → ℝ) :
    (fun x => A *ᵥ x + c) '' basin (gradient ρ) a = basin (gradient ρ) (A *ᵥ a + c) :=
  image_basin_isometry hA (gradient_isometry hA hρ inv) a

/-! ### Fixed points of a symmetry -/

/-- **The fixed set of a symmetry is not left and not reached.** Along a trajectory of a once continuously
differentiable field that `x ↦ A x + c` carries to itself, the point at a time `T ≥ 0` is fixed by that map exactly
when the starting point is. -/
theorem Traj.fixed_iff (hV : ContDiff ℝ 1 V) (comm : ∀ x, V (A *ᵥ x + c) = A *ᵥ V x) {x : Fin n → ℝ}
    {γ : ℝ → (Fin n → ℝ)} (h : Traj V x γ) {T : ℝ} (hT : 0 ≤ T) : A *ᵥ γ T + c = γ T ↔ A *ᵥ x + c = x := by
  have h' := h.affine comm
  constructor
  · intro e
    obtain ⟨R, hR⟩ := h.exists_bound_Icc T
    obtain ⟨S, hS⟩ := h'.exists_bound_Icc T
    obtain ⟨K, hK⟩ := exists_lipschitzOnWith_ball hV (max R S)
    have := dist_backward hT hK (fun t ht => h'.2 t ht.1) (fun t ht => h.2 t ht.1)
      (fun t ht => closedBall_subset_closedBall (le_max_right R S) (hS t ht))
      (fun t ht => closedBall_subset_closedBall (le_max_left R S) (hR t ht))
    simp only [e, dist_self, zero_mul, h.1] at this
    exact dist_le_zero.1 this
  · intro e
    rw [e] at h'
    exact Traj.unique hV h' h hT

/-- An interior point of a basin is on the boundary of no basin. -/
theorem notMem_frontier_basin_of_mem_interior (hV : ContDiff ℝ 1 V) {a x : Fin n → ℝ} (h : x ∈ interior (basin V a))
    (b : Fin n → ℝ) : x ∉ frontier (basin V b) := by
  by_cases e : b = a
  · subst e
    exact fun f => f.2 h
  intro f
  obtain ⟨y, hy, hb⟩ := mem_closure_iff.1 f.1 _ isOpen_interior h
  exact disjoint_left.1 (basin_disjoint hV (Ne.symm e)) (interior_subset hy) hb

/-! ### A fixed plane that is not a boundary of a basin -/

/-- Near each of the two maxima of `twoDensity` the gradient points strictly inward. -/
theorem two_inward {s : ℝ} (s2 : s ^ 2 = 1) (x : Select.Space)
    (pos : 0 < ∑ k, (x k - (![s, 0, 0] : Select.Space) k) ^ 2)
    (le : ∑ k, (x k - (![s, 0, 0] : Select.Space) k) ^ 2 ≤ (1 / 2) ^ 2) :
    ∑ k, gradient twoDensity x k * (x k - (![s, 0, 0] : Select.Space) k) < 0 := by
  simp only [Fin.sum_univ_three, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
    Matrix.tail_cons, Matrix.head_cons, sub_zero] at pos le ⊢
  have g : gradient twoDensity x = twoDensity x • ![-(4 * x 0 * (x 0 ^ 2 - 1)), -(2 * x 1), -(2 * x 2)] :=
    gradient_two x
  simp only [g, Pi.smul_apply, smul_eq_mul, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
    Matrix.tail_cons, Matrix.head_cons]
  set e := x 0 - s with he
  have x0 : x 0 = s + e := by rw [he]; ring
  have small : (s * e) ^ 2 ≤ (1 / 2) ^ 2 := by
    rw [mul_pow, s2, one_mul]
    nlinarith [sq_nonneg (x 1), sq_nonneg (x 2)]
  have se : -(1 / 2) ≤ s * e := (abs_le_of_sq_le_sq' small (by norm_num)).1
  have factor : -(4 * x 0 * (x 0 ^ 2 - 1)) * e = -(4 * (2 + 3 * (s * e) + e ^ 2)) * e ^ 2 := by
    rw [x0]
    linear_combination (-4 * e * (s + 3 * e)) * s2
  have bound : -(4 * x 0 * (x 0 ^ 2 - 1)) * e ≤ -2 * e ^ 2 := by
    rw [factor]
    have : (1 : ℝ) / 2 ≤ 2 + 3 * (s * e) + e ^ 2 := by nlinarith [sq_nonneg e]
    exact mul_le_mul_of_nonneg_right (by linarith) (sq_nonneg e)
  have total : -(4 * x 0 * (x 0 ^ 2 - 1)) * e + -(2 * x 1) * x 1 + -(2 * x 2) * x 2 < 0 := by
    nlinarith [sq_nonneg (x 1), sq_nonneg (x 2)]
  have := mul_neg_of_pos_of_neg (show 0 < twoDensity x from Real.exp_pos _) total
  linarith

/-- **A plane fixed by a symmetry need not be a boundary of a basin.** The density `twoDensity`, with two maxima at
`(±1, 0, 0)`, is kept by the reflection `x₁ ↦ -x₁`, an isometry. The gradient has no component through the plane
`x₁ = 0`, and along its flow a point is on that plane at a later time exactly when it starts there. Yet both maxima
lie on the plane, each is an interior point of its own basin, and so neither is on the boundary of any basin. -/
theorem fixed_plane_not_boundary :
    (Matrix.diagonal ![(1 : ℝ), -1, 1])ᵀ * Matrix.diagonal ![(1 : ℝ), -1, 1] = 1 ∧
      (∀ x : Select.Space, twoDensity (Matrix.diagonal ![(1 : ℝ), -1, 1] *ᵥ x) = twoDensity x) ∧
      (∀ x : Select.Space, x 1 = 0 → gradient twoDensity x 1 = 0) ∧
      (∀ (x : Select.Space) (γ : ℝ → Select.Space), Traj (gradient twoDensity) x γ →
        ∀ t, 0 ≤ t → (γ t 1 = 0 ↔ x 1 = 0)) ∧
      ∀ i : Fin 2, twoNuclei i 1 = 0 ∧ twoNuclei i ∈ interior (basin (gradient twoDensity) (twoNuclei i)) ∧
        ∀ b : Select.Space, twoNuclei i ∉ frontier (basin (gradient twoDensity) b) := by
  have orth : (Matrix.diagonal ![(1 : ℝ), -1, 1])ᵀ * Matrix.diagonal ![(1 : ℝ), -1, 1] = 1 := by
    rw [diagonal_transpose, diagonal_mul_diagonal, ← diagonal_one]
    congr 1
    funext i
    fin_cases i <;> norm_num
  have act : ∀ (x : Select.Space) (i : Fin 3), (Matrix.diagonal ![(1 : ℝ), -1, 1] *ᵥ x) i = ![(1 : ℝ), -1, 1] i * x i :=
    fun x i => mulVec_diagonal _ _ _
  have keep : ∀ x : Select.Space, twoDensity (Matrix.diagonal ![(1 : ℝ), -1, 1] *ᵥ x) = twoDensity x := by
    intro x
    unfold twoDensity twoQ
    rw [act, act, act]
    simp
  have comm : ∀ x : Select.Space, gradient twoDensity (Matrix.diagonal ![(1 : ℝ), -1, 1] *ᵥ x + 0)
      = Matrix.diagonal ![(1 : ℝ), -1, 1] *ᵥ gradient twoDensity x :=
    gradient_isometry orth (contDiff_twoDensity.differentiable two_ne_zero) fun x => by rw [add_zero, keep]
  have fixed : ∀ x : Select.Space, Matrix.diagonal ![(1 : ℝ), -1, 1] *ᵥ x + 0 = x ↔ x 1 = 0 := by
    intro x
    rw [add_zero]
    constructor
    · intro h
      have := congrFun h 1
      rw [act] at this
      simp only [Matrix.cons_val_one, Matrix.cons_val_zero] at this
      linarith
    · intro h
      funext i
      rw [act]
      fin_cases i <;> simp [h]
  have cV : ContDiff ℝ 1 (gradient twoDensity) := contDiff_gradient contDiff_twoDensity
  refine ⟨orth, keep, fun x h => ?_, fun x γ hγ t ht => ?_, fun i => ?_⟩
  · rw [gradient_two]
    simp [h]
  · rw [← fixed, ← fixed]
    exact hγ.fixed_iff cV comm ht
  have centre : ∃ s : ℝ, s ^ 2 = 1 ∧ twoNuclei i = ![s, 0, 0] := by
    fin_cases i
    · exact ⟨1, one_pow 2, rfl⟩
    · exact ⟨-1, neg_one_sq, rfl⟩
  obtain ⟨s, s2, e⟩ := centre
  have rest : gradient twoDensity ![s, 0, 0] = 0 := by
    rw [gradient_two]
    funext k
    fin_cases k <;> simp [s2]
  have inside : twoNuclei i ∈ interior (basin (gradient twoDensity) (twoNuclei i)) := by
    rw [e]
    exact mem_interior_basin_of_inward (R := 1 / 2) cV rest (by norm_num) fun x pos le => two_inward s2 x pos le
  refine ⟨by rw [e]; simp, inside, fun b => notMem_frontier_basin_of_mem_interior cV inside b⟩

end AimProofs.Basins
