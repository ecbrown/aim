/- Copyright (C) 2026 Eric Brown -/
/-
Moments of a local momentum balance in three space dimensions: torque and virial identities, pointwise and on a box
at rest. Nothing here refers to any particular matter or field: `g` is a momentum density, `P i k` the flux of
momentum component `i` in direction `k`, `f` a force density, with `∂_t g_i + Σ_k ∂_k P_ik = f_i`.
-/
import AimProofs.DiracMaxwell

open MeasureTheory Set
open AimProofs.Open AimProofs.Maxwell

namespace AimProofs.DiracStress

/-- The local balance of momentum component `i` at a spacetime point. -/
def BalanceAt (g : VF) (P : Fin 3 → VF) (f : VF) (p : ST) : Prop :=
  ∀ i, dt (g i) p + ∑ k, dx k (P i k) p = f i p

/-- Moment of momentum density `x_i g_j - x_j g_i` about the origin. -/
def angDensity (g : VF) (i j : Fin 3) (q : ST) : ℝ := q.2 i * g j q - q.2 j * g i q

/-- Its flux in direction `k`. -/
def angFlux (P : Fin 3 → VF) (i j k : Fin 3) (q : ST) : ℝ := q.2 i * P j k q - q.2 j * P i k q

/-- The virial density `x·g`. -/
def virDensity (g : VF) (q : ST) : ℝ := ∑ i, q.2 i * g i q

/-- Its flux in direction `k`. -/
def virFlux (P : Fin 3 → VF) (k : Fin 3) (q : ST) : ℝ := ∑ i, q.2 i * P i k q

theorem hasFDerivAt_coord (i : Fin 3) (p : ST) :
    HasFDerivAt (fun q : ST => q.2 i)
      ((ContinuousLinearMap.proj i).comp (ContinuousLinearMap.snd ℝ ℝ (Fin 3 → ℝ))) p :=
  ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) i).comp
    (ContinuousLinearMap.snd ℝ ℝ (Fin 3 → ℝ))).hasFDerivAt

theorem contDiff_coord (i : Fin 3) : ContDiff ℝ 1 (fun q : ST => q.2 i) :=
  ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) i).comp
    (ContinuousLinearMap.snd ℝ ℝ (Fin 3 → ℝ))).contDiff

theorem d_coord_mul {f : ST → ℝ} {p : ST} (hf : DifferentiableAt ℝ f p) (i : Fin 3) (w : ST) :
    fderiv ℝ (fun q => q.2 i * f q) p w = p.2 i * fderiv ℝ f p w + f p * w.2 i := by
  rw [d_mul (hasFDerivAt_coord i p).differentiableAt hf, (hasFDerivAt_coord i p).fderiv]
  rfl

theorem sum_mul_single (v : Fin 3 → ℝ) (i : Fin 3) :
    ∑ k, v k * (Pi.single k 1 : Fin 3 → ℝ) i = v i := by
  simp [Pi.single_apply]

/-- **Torque identity**: the moment of momentum is fed by the moment of the force and by the antisymmetric part of
the momentum flux. -/
theorem torque_at (g : VF) (P : Fin 3 → VF) (f : VF) (p : ST) (F1_g : ∀ i, DifferentiableAt ℝ (g i) p)
    (F1_P : ∀ i k, DifferentiableAt ℝ (P i k) p) (h : BalanceAt g P f p) (i j : Fin 3) :
    dt (angDensity g i j) p + ∑ k, dx k (angFlux P i j k) p
      = (p.2 i * f j p - p.2 j * f i p) + (P j i p - P i j p) := by
  have ht : dt (angDensity g i j) p = p.2 i * dt (g j) p - p.2 j * dt (g i) p := by
    unfold dt angDensity
    rw [d_sub (f := fun q => q.2 i * g j q) (g := fun q => q.2 j * g i q)
      ((hasFDerivAt_coord i p).differentiableAt.mul (F1_g j))
      ((hasFDerivAt_coord j p).differentiableAt.mul (F1_g i)), d_coord_mul (F1_g j), d_coord_mul (F1_g i)]
    simp
  have hx : ∀ k, dx k (angFlux P i j k) p
      = (p.2 i * dx k (P j k) p - p.2 j * dx k (P i k) p)
        + (P j k p * (Pi.single k 1 : Fin 3 → ℝ) i - P i k p * (Pi.single k 1 : Fin 3 → ℝ) j) := by
    intro k
    unfold dx angFlux
    rw [d_sub (f := fun q => q.2 i * P j k q) (g := fun q => q.2 j * P i k q)
      ((hasFDerivAt_coord i p).differentiableAt.mul (F1_P j k))
      ((hasFDerivAt_coord j p).differentiableAt.mul (F1_P i k)), d_coord_mul (F1_P j k), d_coord_mul (F1_P i k)]
    ring
  simp only [ht, hx, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum]
  rw [sum_mul_single (fun k => P j k p) i, sum_mul_single (fun k => P i k p) j]
  linear_combination p.2 i * h j - p.2 j * h i

/-- **Virial identity**: the virial density is fed by `x·f` and by the trace of the momentum flux. -/
theorem virial_at (g : VF) (P : Fin 3 → VF) (f : VF) (p : ST) (F1_g : ∀ i, DifferentiableAt ℝ (g i) p)
    (F1_P : ∀ i k, DifferentiableAt ℝ (P i k) p) (h : BalanceAt g P f p) :
    dt (virDensity g) p + ∑ k, dx k (virFlux P k) p = (∑ i, p.2 i * f i p) + ∑ i, P i i p := by
  have dg : ∀ i, DifferentiableAt ℝ (fun q : ST => q.2 i * g i q) p := fun i =>
    (hasFDerivAt_coord i p).differentiableAt.mul (F1_g i)
  have dP : ∀ i k, DifferentiableAt ℝ (fun q : ST => q.2 i * P i k q) p := fun i k =>
    (hasFDerivAt_coord i p).differentiableAt.mul (F1_P i k)
  have ht : dt (virDensity g) p = ∑ i, p.2 i * dt (g i) p := by
    unfold dt virDensity
    rw [fderiv_fun_sum (A := fun i (q : ST) => q.2 i * g i q) fun i _ => dg i, _root_.sum_apply]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [d_coord_mul (F1_g i)]
    simp
  have hx : ∀ k, dx k (virFlux P k) p
      = ∑ i, (p.2 i * dx k (P i k) p + P i k p * (Pi.single k 1 : Fin 3 → ℝ) i) := by
    intro k
    unfold dx virFlux
    rw [fderiv_fun_sum (A := fun i (q : ST) => q.2 i * P i k q) fun i _ => dP i k, _root_.sum_apply]
    exact Finset.sum_congr rfl fun i _ => by rw [d_coord_mul (F1_P i k)]
  rw [ht]
  simp only [hx]
  rw [Finset.sum_comm, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, sum_mul_single (fun k => P i k p) i]
  linear_combination p.2 i * h i

/-- **The balance law does not fix the flux**: adding `Σ_k ∂_k Z_ijk`, with `Z` twice continuously differentiable and
antisymmetric in `(j, k)`, leaves the balance of the same density with the same force. -/
theorem balance_add_superpotential (g : VF) (P : Fin 3 → VF) (f : VF) (Z : Fin 3 → Fin 3 → Fin 3 → ST → ℝ) (p : ST)
    (F1_P : ∀ i k, DifferentiableAt ℝ (P i k) p) (F1_Z : ∀ i j k, ContDiffAt ℝ 2 (Z i j k) p)
    (anti : ∀ i j k q, Z i j k q = -Z i k j q) (h : BalanceAt g P f p) :
    BalanceAt g (fun i j q => P i j q + ∑ k, dx k (Z i j k) q) f p := by
  intro i
  have dZ : ∀ j k, DifferentiableAt ℝ (fun q => fderiv ℝ (Z i j k) q (0, Pi.single k 1)) p := fun j k =>
    differentiable_d (F1_Z i j k) _
  have x : ∀ j, dx j (fun q => P i j q + ∑ k, dx k (Z i j k) q) p
      = dx j (P i j) p + ∑ k, fderiv ℝ (fun q => fderiv ℝ (Z i j k) q (0, Pi.single k 1)) p (0, Pi.single j 1) := by
    intro j
    unfold dx
    rw [d_add (F1_P i j) (DifferentiableAt.fun_sum fun k _ => dZ j k),
      fderiv_fun_sum (A := fun k q => fderiv ℝ (Z i j k) q (0, Pi.single k 1)) fun k _ => dZ j k, _root_.sum_apply]
  have a : ∀ j k, fderiv ℝ (fun q => fderiv ℝ (Z i j k) q (0, Pi.single k 1)) p (0, Pi.single j 1)
      = -fderiv ℝ (fun q => fderiv ℝ (Z i k j) q (0, Pi.single j 1)) p (0, Pi.single k 1) := by
    intro j k
    have e : (fun q => fderiv ℝ (Z i j k) q (0, Pi.single k 1))
        = fun q => -fderiv ℝ (Z i k j) q (0, Pi.single k 1) := by
      funext q
      rw [show Z i j k = fun r => -Z i k j r from funext fun r => anti i j k r, fderiv_fun_neg, _root_.neg_apply]
    rw [e, fderiv_fun_neg, _root_.neg_apply, d_comm (F1_Z i k j)]
  have zero : ∑ j, ∑ k, fderiv ℝ (fun q => fderiv ℝ (Z i j k) q (0, Pi.single k 1)) p (0, Pi.single j 1) = 0 := by
    have s : ∑ j, ∑ k, fderiv ℝ (fun q => fderiv ℝ (Z i j k) q (0, Pi.single k 1)) p (0, Pi.single j 1)
        = -∑ j, ∑ k, fderiv ℝ (fun q => fderiv ℝ (Z i j k) q (0, Pi.single k 1)) p (0, Pi.single j 1) := by
      conv_rhs => rw [Finset.sum_comm]
      simp only [← Finset.sum_neg_distrib]
      exact Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun k _ => a j k
    linarith
  simp only [x]
  rw [Finset.sum_add_distrib, zero, add_zero]
  exact h i

/-- Such an addition can change the flux: here `Σ_k ∂_k Z_00k = 1` everywhere. -/
example : ∃ Z : Fin 3 → Fin 3 → Fin 3 → ST → ℝ, (∀ i j k, ContDiff ℝ 2 (Z i j k)) ∧
    (∀ i j k q, Z i j k q = -Z i k j q) ∧ ∀ q, ∑ k, dx k (Z 0 0 k) q = 1 := by
  let w : Fin 3 → Fin 3 → Fin 3 → ℝ := fun i j k =>
    if i = 0 ∧ j = 0 ∧ k = 1 then 1 else if i = 0 ∧ j = 1 ∧ k = 0 then -1 else 0
  have cd : ContDiff ℝ 2 (fun q : ST => q.2 1) :=
    ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) 1).comp
      (ContinuousLinearMap.snd ℝ ℝ (Fin 3 → ℝ))).contDiff
  refine ⟨fun i j k q => w i j k * q.2 1, fun i j k => contDiff_const.mul cd, fun i j k q => ?_, fun q => ?_⟩
  · have : w i j k = -w i k j := by
      fin_cases i <;> fin_cases j <;> fin_cases k <;> simp [w]
    dsimp only
    rw [this, neg_mul]
  · have d : ∀ k, dx k (fun r : ST => w 0 0 k * r.2 1) q = w 0 0 k * (Pi.single k 1 : Fin 3 → ℝ) 1 := by
      intro k
      unfold dx
      rw [d_const_mul (hasFDerivAt_coord 1 q).differentiableAt, (hasFDerivAt_coord 1 q).fderiv]
      rfl
    simp only [d, Fin.sum_univ_three]
    simp [w]

theorem contDiff_angDensity (g : VF) (hg : ∀ i, ContDiff ℝ 1 (g i)) (i j : Fin 3) :
    ContDiff ℝ 1 (angDensity g i j) :=
  ((contDiff_coord i).mul (hg j)).sub ((contDiff_coord j).mul (hg i))

theorem contDiff_angFlux (P : Fin 3 → VF) (hP : ∀ i k, ContDiff ℝ 1 (P i k)) (i j k : Fin 3) :
    ContDiff ℝ 1 (angFlux P i j k) :=
  ((contDiff_coord i).mul (hP j k)).sub ((contDiff_coord j).mul (hP i k))

theorem contDiff_virDensity (g : VF) (hg : ∀ i, ContDiff ℝ 1 (g i)) : ContDiff ℝ 1 (virDensity g) :=
  ContDiff.sum fun i _ => (contDiff_coord i).mul (hg i)

theorem contDiff_virFlux (P : Fin 3 → VF) (hP : ∀ i k, ContDiff ℝ 1 (P i k)) (k : Fin 3) :
    ContDiff ℝ 1 (virFlux P k) :=
  ContDiff.sum fun i _ => (contDiff_coord i).mul (hP i k)

/-- **Momentum balance on a box at rest**: `d/dt ∫ g_i = ∫ f_i - ∮ P_ik n_k`. -/
theorem balance_box_momentum (g : VF) (P : Fin 3 → VF) (f : VF) (F1_g : ∀ i, ContDiff ℝ 1 (g i))
    (F1_P : ∀ i k, ContDiff ℝ 1 (P i k)) (a b : Fin 3 → ℝ) (hab : a ≤ b) (t : ℝ)
    (h : ∀ x ∈ Icc a b, BalanceAt g P f (t, x)) (i : Fin 3) :
    HasDerivAt (fun τ => ∫ x in Icc a b, g i (τ, x))
      ((∫ x in Icc a b, f i (t, x)) - boxFlux a b (fun k x => P i k (t, x))) t :=
  balance_box_source (g i) (P i) (fun x => f i (t, x)) (F1_g i) (F1_P i) a b hab t fun x hx => h x hx i

/-- **Torque on a box at rest**: the box content of `x_i g_j - x_j g_i` changes at the rate of the integrated moment
of the force and antisymmetric part of the flux, minus the flux of the moment through the faces. -/
theorem torque_box (g : VF) (P : Fin 3 → VF) (f : VF) (F1_g : ∀ i, ContDiff ℝ 1 (g i))
    (F1_P : ∀ i k, ContDiff ℝ 1 (P i k)) (a b : Fin 3 → ℝ) (hab : a ≤ b) (t : ℝ)
    (h : ∀ x ∈ Icc a b, BalanceAt g P f (t, x)) (i j : Fin 3) :
    HasDerivAt (fun τ => ∫ x in Icc a b, angDensity g i j (τ, x))
      ((∫ x in Icc a b, ((x i * f j (t, x) - x j * f i (t, x)) + (P j i (t, x) - P i j (t, x))))
        - boxFlux a b (fun k x => angFlux P i j k (t, x))) t :=
  balance_box_source _ (angFlux P i j) (fun x => (x i * f j (t, x) - x j * f i (t, x)) + (P j i (t, x) - P i j (t, x)))
    (contDiff_angDensity g F1_g i j) (contDiff_angFlux P F1_P i j) a b hab t fun x hx =>
      torque_at g P f (t, x) (fun i => (F1_g i).differentiable one_ne_zero _)
        (fun i k => (F1_P i k).differentiable one_ne_zero _) (h x hx) i j

/-- **Virial on a box at rest.** -/
theorem virial_box (g : VF) (P : Fin 3 → VF) (f : VF) (F1_g : ∀ i, ContDiff ℝ 1 (g i))
    (F1_P : ∀ i k, ContDiff ℝ 1 (P i k)) (a b : Fin 3 → ℝ) (hab : a ≤ b) (t : ℝ)
    (h : ∀ x ∈ Icc a b, BalanceAt g P f (t, x)) :
    HasDerivAt (fun τ => ∫ x in Icc a b, virDensity g (τ, x))
      ((∫ x in Icc a b, ((∑ i, x i * f i (t, x)) + ∑ i, P i i (t, x)))
        - boxFlux a b (fun k x => virFlux P k (t, x))) t :=
  balance_box_source _ (virFlux P) (fun x => (∑ i, x i * f i (t, x)) + ∑ i, P i i (t, x))
    (contDiff_virDensity g F1_g) (contDiff_virFlux P F1_P) a b hab t fun x hx =>
      virial_at g P f (t, x) (fun i => (F1_g i).differentiable one_ne_zero _)
        (fun i k => (F1_P i k).differentiable one_ne_zero _) (h x hx)

end AimProofs.DiracStress
