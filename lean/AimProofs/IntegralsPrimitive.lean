/- Copyright (C) 2026 Eric Brown -/
import AimProofs.IntegralsAssembly

/-! The overlap, kinetic, nuclear attraction and two-electron integrals of primitive Cartesian Gaussians, written
as the sums the integral code evaluates. -/

namespace AimProofs.Integrals

open Real MeasureTheory

/-- The coefficients are linear in the seed, so the whole pair factor may be put on one axis. -/
theorem ecoef_linear (p PA PB k : ℝ) (i j t : ℕ) : ecoef p PA PB k i j t = k * ecoef p PA PB 1 i j t := by
  have step : ∀ (c X : ℝ) (s s' : ℕ → ℝ), (∀ t, s t = k * s' t) → ∀ t, estep c X s t = k * estep c X s' t := by
    intro c X s s' h t
    simp only [estep, h]
    split <;> ring
  revert t
  induction j with
  | zero =>
    induction i with
    | zero => intro t; simp only [ecoef_zero_zero]; split <;> simp
    | succ i ih => simp only [ecoef_succ_i]; exact step _ _ _ _ ih
  | succ j ih => simp only [ecoef_succ_j]; exact step _ _ _ _ ih

/-- A primitive Cartesian Gaussian in three dimensions, without its normalisation constant. -/
noncomputable def prim (α : ℝ) (A : Fin 3 → ℝ) (i : Fin 3 → ℕ) (r : R3) : ℝ := ∏ d, cgauss α (A d) (i d) (r d)

/-- The product centre `P`. -/
noncomputable def centre (α β : ℝ) (A B : Fin 3 → ℝ) : Fin 3 → ℝ := fun d => (α * A d + β * B d) / (α + β)

/-- The expansion coefficient of the pair on axis `d`. -/
noncomputable def pairE (α β : ℝ) (A B : Fin 3 → ℝ) (i j : Fin 3 → ℕ) (d : Fin 3) (t : ℕ) : ℝ :=
  ecoef (α + β) (centre α β A B d - A d) (centre α β A B d - B d)
    (exp (-(α * β / (α + β)) * (A d - B d) ^ 2)) (i d) (j d) t

/-- The Hermite orders that occur in a pair. -/
def orders (i j : Fin 3 → ℕ) : Finset (Fin 3 → ℕ) := Fintype.piFinset fun d => Finset.range (i d + j d + 1)

theorem prim_mul_prim {α β : ℝ} (h : α + β ≠ 0) (A B : Fin 3 → ℝ) (i j : Fin 3 → ℕ) (r : R3) :
    prim α A i r * prim β B j r
      = ∑ n ∈ orders i j, (∏ d, pairE α β A B i j d (n d)) * lam (α + β) n (centre α β A B) r := by
  have e : ∀ d, cgauss α (A d) (i d) (r d) * cgauss β (B d) (j d) (r d)
      = ∑ t ∈ Finset.range (i d + j d + 1), pairE α β A B i j d t * hgauss (α + β) t (centre α β A B d) (r d) :=
    fun d => product_hermite h (A d) (B d) (r d) (i d) (j d)
  rw [prim, prim, ← Finset.prod_mul_distrib]
  simp_rw [e]
  rw [Finset.prod_univ_sum]
  exact Finset.sum_congr rfl fun n _ => Finset.prod_mul_distrib

lemma integrable_lam_inv {p : ℝ} (hp : 0 < p) (n : Fin 3 → ℕ) (P : Fin 3 → ℝ) (C : R3) :
    Integrable fun r : R3 => lam p n P r * ‖r - C‖⁻¹ := by
  obtain ⟨K, _, h⟩ := lam_bound hp n
  have p4 : 0 < p / 4 := by positivity
  refine ((integrable_gauss_inv p4 (WithLp.toLp 2 P) C).const_mul K).mono'
    (by fun_prop : Measurable fun r : R3 => lam p n P r * ‖r - C‖⁻¹).aestronglyMeasurable
    (Filter.Eventually.of_forall fun r => ?_)
  rw [norm_mul, Real.norm_eq_abs, Real.norm_eq_abs, ← mul_assoc]
  exact mul_le_mul_of_nonneg_right (h P P r fun _ => by simp) (abs_nonneg _)

/-- Nuclear attraction integral of two primitives and a unit point charge at `C`, in the code's form:
`(2π/p) Σ E_x E_y E_z R^0_{tuv}(P - C)`. -/
theorem nuclear_attraction_primitive {α β : ℝ} (h : 0 < α + β) (A B C : Fin 3 → ℝ) (i j : Fin 3 → ℕ) :
    ∫ r : R3, prim α A i r * prim β B j r * ‖r - WithLp.toLp 2 C‖⁻¹
      = 2 * π / (α + β) * ∑ n ∈ orders i j,
          (∏ d, pairE α β A B i j d (n d)) * rvec (α + β) n (centre α β A B - C) := by
  simp_rw [prim_mul_prim h.ne', Finset.sum_mul, mul_assoc]
  rw [integral_finsetSum _ fun n _ => (integrable_lam_inv h n _ _).const_mul _, Finset.mul_sum]
  refine Finset.sum_congr rfl fun n _ => ?_
  have hn : n = ![n 0, n 1, n 2] := by funext e; fin_cases e <;> rfl
  rw [integral_const_mul]
  conv_lhs => arg 2; arg 2; ext r; rw [hn]
  rw [integral_hermite_coulomb h, ← hn]
  ring

lemma integrable_lam_lam_inv {p q : ℝ} (hp : 0 < p) (hq : 0 < q) (n m : Fin 3 → ℕ) (P Q : Fin 3 → ℝ) :
    Integrable fun z : R3 × R3 => lam p n P z.1 * lam q m Q z.2 * ‖z.1 - z.2‖⁻¹ := by
  obtain ⟨K, hK, h⟩ := lam_bound hp n
  obtain ⟨L, _, h'⟩ := lam_bound hq m
  have p4 : 0 < p / 4 := by positivity
  have q4 : 0 < q / 4 := by positivity
  refine ((integrable_gauss_gauss_inv p4 q4 (WithLp.toLp 2 P) (WithLp.toLp 2 Q)).const_mul (K * L)).mono'
    (by fun_prop : Measurable fun z : R3 × R3 =>
      lam p n P z.1 * lam q m Q z.2 * ‖z.1 - z.2‖⁻¹).aestronglyMeasurable
    (Filter.Eventually.of_forall fun z => ?_)
  rw [norm_mul, norm_mul, Real.norm_eq_abs, Real.norm_eq_abs, Real.norm_of_nonneg (inv_nonneg.2 (norm_nonneg _))]
  have a := h P P z.1 fun _ => by simp
  have b := h' Q Q z.2 fun _ => by simp
  refine (mul_le_mul_of_nonneg_right (mul_le_mul a b (abs_nonneg _) (mul_nonneg hK (exp_pos _).le))
    (inv_nonneg.2 (norm_nonneg _))).trans (le_of_eq ?_)
  ring

/-- Two-electron integral of four primitives, in the code's form. -/
theorem eri_primitive {α β γ δ : ℝ} (h1 : 0 < α + β) (h2 : 0 < γ + δ) (A B C D : Fin 3 → ℝ)
    (i j k l : Fin 3 → ℕ) :
    ∫ z : R3 × R3, (prim α A i z.1 * prim β B j z.1) * (prim γ C k z.2 * prim δ D l z.2) * ‖z.1 - z.2‖⁻¹
      = 2 * π ^ 2 * √π / ((α + β) * (γ + δ) * √((α + β) + (γ + δ)))
        * ∑ n ∈ orders i j, ∑ m ∈ orders k l,
            (∏ d, pairE α β A B i j d (n d)) * (∏ d, pairE γ δ C D k l d (m d))
              * (-1) ^ (m 0 + m 1 + m 2)
              * rvec ((α + β) * (γ + δ) / ((α + β) + (γ + δ))) ![n 0 + m 0, n 1 + m 1, n 2 + m 2]
                  (centre α β A B - centre γ δ C D) := by
  have e : ∀ z : R3 × R3, (prim α A i z.1 * prim β B j z.1) * (prim γ C k z.2 * prim δ D l z.2) * ‖z.1 - z.2‖⁻¹
      = ∑ n ∈ orders i j, ∑ m ∈ orders k l,
          ((∏ d, pairE α β A B i j d (n d)) * (∏ d, pairE γ δ C D k l d (m d)))
            * (lam (α + β) n (centre α β A B) z.1 * lam (γ + δ) m (centre γ δ C D) z.2 * ‖z.1 - z.2‖⁻¹) := by
    intro z
    rw [prim_mul_prim h1.ne', prim_mul_prim h2.ne', Finset.sum_mul_sum, Finset.sum_mul]
    refine Finset.sum_congr rfl fun n _ => ?_
    rw [Finset.sum_mul]
    exact Finset.sum_congr rfl fun m _ => by ring
  simp_rw [e]
  have I := fun n m => (integrable_lam_lam_inv h1 h2 n m (centre α β A B) (centre γ δ C D)).const_mul
    ((∏ d, pairE α β A B i j d (n d)) * (∏ d, pairE γ δ C D k l d (m d)))
  rw [integral_finsetSum _ fun n _ => integrable_finsetSum _ fun m _ => I n m, Finset.mul_sum]
  refine Finset.sum_congr rfl fun n _ => ?_
  rw [integral_finsetSum _ fun m _ => I n m, Finset.mul_sum]
  refine Finset.sum_congr rfl fun m _ => ?_
  rw [integral_const_mul, eri_hermite h1 h2]
  ring

/-- The attraction integrand of two primitives is integrable, so the equality above is between convergent
quantities. -/
theorem integrable_prim_attraction {α β : ℝ} (h : 0 < α + β) (A B : Fin 3 → ℝ) (C : R3) (i j : Fin 3 → ℕ) :
    Integrable fun r : R3 => prim α A i r * prim β B j r * ‖r - C‖⁻¹ := by
  simp_rw [prim_mul_prim h.ne', Finset.sum_mul, mul_assoc]
  exact integrable_finsetSum _ fun n _ => (integrable_lam_inv h n _ _).const_mul _

/-- The two-electron integrand of four primitives is integrable. -/
theorem integrable_prim_eri {α β γ δ : ℝ} (h1 : 0 < α + β) (h2 : 0 < γ + δ) (A B C D : Fin 3 → ℝ)
    (i j k l : Fin 3 → ℕ) :
    Integrable fun z : R3 × R3 =>
      (prim α A i z.1 * prim β B j z.1) * (prim γ C k z.2 * prim δ D l z.2) * ‖z.1 - z.2‖⁻¹ := by
  have e : ∀ z : R3 × R3, (prim α A i z.1 * prim β B j z.1) * (prim γ C k z.2 * prim δ D l z.2) * ‖z.1 - z.2‖⁻¹
      = ∑ n ∈ orders i j, ∑ m ∈ orders k l,
          ((∏ d, pairE α β A B i j d (n d)) * (∏ d, pairE γ δ C D k l d (m d)))
            * (lam (α + β) n (centre α β A B) z.1 * lam (γ + δ) m (centre γ δ C D) z.2 * ‖z.1 - z.2‖⁻¹) := by
    intro z
    rw [prim_mul_prim h1.ne', prim_mul_prim h2.ne', Finset.sum_mul_sum, Finset.sum_mul]
    refine Finset.sum_congr rfl fun n _ => ?_
    rw [Finset.sum_mul]
    exact Finset.sum_congr rfl fun m _ => by ring
  simp_rw [e]
  exact integrable_finsetSum _ fun n _ => integrable_finsetSum _ fun m _ =>
    (integrable_lam_lam_inv h1 h2 n m _ _).const_mul _

/-- The overlap of two primitives over three-dimensional space is the product of the one-dimensional formulas. -/
theorem overlap_primitive {α β : ℝ} (h : 0 < α + β) (A B : Fin 3 → ℝ) (i j : Fin 3 → ℕ) :
    ∫ r : R3, prim α A i r * prim β B j r
      = ∏ d, pairE0 α β (A d) (B d) (i d) (j d) * √(π / (α + β)) := by
  rw [← overlap_3d h, ← (PiLp.volume_preserving_toLp (Fin 3)).integral_comp
    (MeasurableEquiv.toLp 2 (Fin 3 → ℝ)).measurableEmbedding]
  refine integral_congr_ae (Filter.Eventually.of_forall fun v => ?_)
  simp only [prim, ← Finset.prod_mul_distrib]

/-- Three-dimensional kinetic integral: one axis differentiated twice, the other two overlapping. -/
theorem kinetic_primitive {α β : ℝ} (h : 0 < α + β) (A B : Fin 3 → ℝ) (i j : Fin 3 → ℕ) :
    ∑ a : Fin 3, ∫ v : Fin 3 → ℝ, ∏ d, cgauss α (A d) (i d) (v d)
          * (if d = a then -(1 / 2) * deriv (deriv (cgauss β (B d) (j d))) (v d) else cgauss β (B d) (j d) (v d))
      = ∑ a : Fin 3, ∏ d, (if d = a then
            (β * (2 * j d + 1) * pairE0 α β (A d) (B d) (i d) (j d)
              - 2 * β ^ 2 * pairE0 α β (A d) (B d) (i d) (j d + 2)
              - (j d : ℝ) * (j d - 1) / 2 * pairE0 α β (A d) (B d) (i d) (j d - 2)) * √(π / (α + β))
          else pairE0 α β (A d) (B d) (i d) (j d) * √(π / (α + β))) := by
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [integral_fintype_prod_volume_eq_prod (fun d (x : ℝ) => cgauss α (A d) (i d) x
    * (if d = a then -(1 / 2) * deriv (deriv (cgauss β (B d) (j d))) x else cgauss β (B d) (j d) x))]
  refine Finset.prod_congr rfl fun d _ => ?_
  by_cases hd : d = a
  · simp only [if_pos hd]
    exact kinetic_1d h _ _ _ _
  · simp only [if_neg hd]
    exact overlap_1d h _ _ _ _

end AimProofs.Integrals
