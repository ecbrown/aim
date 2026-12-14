/- Copyright (C) 2026 Eric Brown -/
/-
Balance laws with a source in rectangular boxes at rest, and the virial form of any vector balance law. `t` is time
and `x ∈ ℝ^(n+1)` the position of one particle. A box is not an atomic basin.
-/
import AimProofs.OpenRegion
import AimProofs.ManyBodyConfig

open MeasureTheory Set
open AimProofs.Open

namespace AimProofs.ManyBody

variable {n : ℕ}

/-- **Balance with a source in a box.** If `∂_t ρ + div j = S` on the box, the content changes at the rate of the
integrated source minus the outward flux. -/
theorem source_balance_box (ρ S : ℝ × (Fin (n + 1) → ℝ) → ℝ) (j : Fin (n + 1) → ℝ × (Fin (n + 1) → ℝ) → ℝ)
    (hρ : ContDiff ℝ 1 ρ) (hj : ∀ i, ContDiff ℝ 1 (j i)) (a b : Fin (n + 1) → ℝ) (hab : a ≤ b) (t : ℝ)
    (hbal : ∀ x ∈ Icc a b, dt ρ (t, x) + ∑ i, dx i (j i) (t, x) = S (t, x)) :
    HasDerivAt (fun s => ∫ x in Icc a b, ρ (s, x))
      ((∫ x in Icc a b, S (t, x)) - boxFlux a b (fun i x => j i (t, x))) t := by
  have c1 : Continuous (fun x => dt ρ (t, x)) := (continuous_dt hρ).comp (Continuous.prodMk_right t)
  have c2 : Continuous (fun x => ∑ i, dx i (j i) (t, x)) :=
    continuous_finsetSum _ fun i _ => (continuous_dx (hj i) i).comp (Continuous.prodMk_right t)
  have e : ∫ x in Icc a b, S (t, x)
      = (∫ x in Icc a b, dt ρ (t, x)) + boxFlux a b (fun i x => j i (t, x)) := by
    rw [← integral_divergence_slice j hj a b hab t, ← integral_add c1.integrableOn_Icc c2.integrableOn_Icc]
    exact setIntegral_congr_fun measurableSet_Icc fun x hx => (hbal x hx).symm
  rw [e, add_sub_cancel_right]
  exact hasDerivAt_regionIntegral ρ hρ _ isCompact_Icc t

theorem dx_coord (k i : Fin (n + 1)) (p : ℝ × (Fin (n + 1) → ℝ)) :
    dx i (fun q : ℝ × (Fin (n + 1) → ℝ) => q.2 k) p = if k = i then 1 else 0 := by
  have h : HasFDerivAt (fun q : ℝ × (Fin (n + 1) → ℝ) => q.2 k)
      ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin (n + 1) => ℝ) k).comp
        (ContinuousLinearMap.snd ℝ ℝ (Fin (n + 1) → ℝ))) p :=
    ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin (n + 1) => ℝ) k).comp
      (ContinuousLinearMap.snd ℝ ℝ (Fin (n + 1) → ℝ))).hasFDerivAt
  unfold dx
  rw [h.fderiv]
  simp [Pi.single_apply]

theorem dt_coord (k : Fin (n + 1)) (p : ℝ × (Fin (n + 1) → ℝ)) :
    dt (fun q : ℝ × (Fin (n + 1) → ℝ) => q.2 k) p = 0 := by
  have h : HasFDerivAt (fun q : ℝ × (Fin (n + 1) → ℝ) => q.2 k)
      ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin (n + 1) => ℝ) k).comp
        (ContinuousLinearMap.snd ℝ ℝ (Fin (n + 1) → ℝ))) p :=
    ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin (n + 1) => ℝ) k).comp
      (ContinuousLinearMap.snd ℝ ℝ (Fin (n + 1) → ℝ))).hasFDerivAt
  unfold dt
  rw [h.fderiv]
  simp

theorem contDiff_coordx (k : Fin (n + 1)) : ContDiff ℝ 1 (fun q : ℝ × (Fin (n + 1) → ℝ) => q.2 k) :=
  ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin (n + 1) => ℝ) k).comp
    (ContinuousLinearMap.snd ℝ ℝ (Fin (n + 1) → ℝ))).contDiff

/-- **Virial balance in a box**, from any vector balance `∂_t J_k + ∑ᵢ ∂ᵢ Π_ki = F_k`: the moment `∫ x·J` changes at
the rate `∫ (x·F + tr Π)` minus the flux of `x·Π`. The origin of `x` is the coordinate origin. -/
theorem virial_balance_box (J F : Fin (n + 1) → ℝ × (Fin (n + 1) → ℝ) → ℝ)
    (Fl : Fin (n + 1) → Fin (n + 1) → ℝ × (Fin (n + 1) → ℝ) → ℝ) (hJ : ∀ k, ContDiff ℝ 1 (J k))
    (hFl : ∀ k i, ContDiff ℝ 1 (Fl k i)) (a b : Fin (n + 1) → ℝ) (hab : a ≤ b) (t : ℝ)
    (hbal : ∀ k, ∀ x ∈ Icc a b, dt (J k) (t, x) + ∑ i, dx i (Fl k i) (t, x) = F k (t, x)) :
    HasDerivAt (fun s => ∫ x in Icc a b, ∑ k, x k * J k (s, x))
      ((∫ x in Icc a b, ∑ k, (x k * F k (t, x) + Fl k k (t, x)))
        - boxFlux a b (fun i x => ∑ k, x k * Fl k i (t, x))) t := by
  refine source_balance_box (fun q => ∑ k, q.2 k * J k q) (fun q => ∑ k, (q.2 k * F k q + Fl k k q))
    (fun i q => ∑ k, q.2 k * Fl k i q) (ContDiff.sum fun k _ => (contDiff_coordx k).mul (hJ k))
    (fun i => ContDiff.sum fun k _ => (contDiff_coordx k).mul (hFl k i)) a b hab t fun x hx => ?_
  have dc : ∀ k, DifferentiableAt ℝ (fun q : ℝ × (Fin (n + 1) → ℝ) => q.2 k) (t, x) := fun k =>
    (contDiff_coordx k).differentiable one_ne_zero _
  have dJ : ∀ k, DifferentiableAt ℝ (J k) (t, x) := fun k => (hJ k).differentiable one_ne_zero _
  have dP : ∀ k i, DifferentiableAt ℝ (Fl k i) (t, x) := fun k i => (hFl k i).differentiable one_ne_zero _
  have e1 : dt (fun q => ∑ k, q.2 k * J k q) (t, x) = ∑ k, x k * dt (J k) (t, x) := by
    change D (1, 0) (fun q : ℝ × (Fin (n + 1) → ℝ) => ∑ k, q.2 k * J k q) (t, x) = _
    rw [D_sum _ _ fun k _ => (dc k).fun_mul (dJ k)]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [D_mul _ (dc k) (dJ k)]
    change dt (fun q : ℝ × (Fin (n + 1) → ℝ) => q.2 k) (t, x) * J k (t, x) + x k * dt (J k) (t, x) = _
    rw [dt_coord, zero_mul, zero_add]
  have e2 : ∀ i, dx i (fun q => ∑ k, q.2 k * Fl k i q) (t, x) = Fl i i (t, x) + ∑ k, x k * dx i (Fl k i) (t, x) := by
    intro i
    change D (0, Pi.single i 1) (fun q : ℝ × (Fin (n + 1) → ℝ) => ∑ k, q.2 k * Fl k i q) (t, x) = _
    rw [D_sum _ _ fun k _ => (dc k).fun_mul (dP k i)]
    have each : ∀ k, D (0, Pi.single i 1) (fun q : ℝ × (Fin (n + 1) → ℝ) => q.2 k * Fl k i q) (t, x)
        = (if k = i then Fl k i (t, x) else 0) + x k * dx i (Fl k i) (t, x) := by
      intro k
      rw [D_mul _ (dc k) (dP k i)]
      change dx i (fun q : ℝ × (Fin (n + 1) → ℝ) => q.2 k) (t, x) * Fl k i (t, x) + x k * dx i (Fl k i) (t, x) = _
      rw [dx_coord, ite_mul, one_mul, zero_mul]
    simp only [each, Finset.sum_add_distrib, Finset.sum_ite_eq', Finset.mem_univ, if_true]
  rw [e1]
  simp only [e2, Finset.sum_add_distrib]
  rw [Finset.sum_comm]
  have k : ∑ k, x k * dt (J k) (t, x) + ∑ k, ∑ i, x k * dx i (Fl k i) (t, x) = ∑ k, x k * F k (t, x) := by
    rw [← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun k _ => by rw [← Finset.mul_sum, ← mul_add, hbal k x hx]
  linear_combination k

end AimProofs.ManyBody
