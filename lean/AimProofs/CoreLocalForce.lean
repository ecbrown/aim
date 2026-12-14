/- Copyright (C) 2026 Eric Brown -/
/-
The local force identity (Ehrenfest) and the local virial identity from the Schroedinger equation, and their
integrals over a rectangular box with the surface terms.

Atomic units, one particle of unit mass, one complex wave function `ψ` in a real multiplicative potential energy `V`:
  H ψ = -(1/2) ∇²ψ + V ψ,        i ∂_t ψ = H ψ        (or  H ψ = E ψ  with real E),
  ρ = |ψ|²,                       j_k = Im (conj ψ ∂_k ψ),
  σ_kl = (1/4) ∂_k ∂_l ρ - Re (conj (∂_k ψ) ∂_l ψ),     G = (1/2) Σ_k |∂_k ψ|².
Force identity:   ∂_t j_k = -ρ ∂_k V + Σ_l ∂_l σ_kl.
Virial identity:  ∂_t (Σ_k x_k j_k) = 2G - (1/4) ∇²ρ - ρ (x · ∇V) + Σ_l ∂_l (Σ_k x_k σ_kl).

No vector potential. Not a many-electron force density: there is no electron-electron correlation here, and the
sum over several orbitals of a common potential is not stated. A box is not an atomic basin.

Register entries (`POSTULATES.md`): B1 is not used; F3 (a solution of the wave equation is assumed to exist, with
the stated regularity); F1 (`ψ` three times continuously differentiable, which excludes point nuclei); C6 (the
potential is a fixed external function); E4 (the form of `σ` is one choice: adding a divergence-free tensor leaves
the identities unchanged).
-/
import AimProofs.OpenRegion
import AimProofs.CoreCalculus

open Complex ComplexConjugate Filter MeasureTheory Set
open scoped Topology
open AimProofs.Open (dt dx boxFlux)

namespace AimProofs.Core

variable {n : ℕ}

/-- `H ψ = -(1/2) ∇²ψ + V ψ`. -/
noncomputable def ham (V : Pt n → ℝ) (ψ : Pt n → ℂ) (x : Pt n) : ℂ :=
  -(1 / 2) * ∑ l, pd l (pd l ψ) x + (V x : ℂ) * ψ x

/-- The momentum density `j_k = Im (conj ψ ∂_k ψ)`. -/
noncomputable def momDens (k : Fin (n + 1)) (ψ : Pt n → ℂ) (x : Pt n) : ℝ :=
  (conj (ψ x) * pd k ψ x).im

/-- The stress tensor `σ_kl = (1/4) ∂_k ∂_l ρ - Re (conj (∂_k ψ) ∂_l ψ)`. -/
noncomputable def stress (k l : Fin (n + 1)) (ψ : Pt n → ℂ) (x : Pt n) : ℝ :=
  (1 / 4) * pd k (pd l (fun y => normSq (ψ y))) x - (conj (pd k ψ x) * pd l ψ x).re

/-- The gradient kinetic energy density of one wave function, no vector potential. -/
noncomputable def gradKinetic (ψ : Pt n → ℂ) (x : Pt n) : ℝ :=
  (1 / 2) * ∑ k, normSq (pd k ψ x)

/-- The vector field `Σ_k x_k σ_kl`, whose flux is the surface part of the virial. -/
noncomputable def virialFlux (ψ : Pt n → ℂ) (l : Fin (n + 1)) (x : Pt n) : ℝ :=
  ∑ k, x k * stress k l ψ x

theorem stress_eventuallyEq (k l : Fin (n + 1)) {ψ : Pt n → ℂ} {x : Pt n} (hψ : ContDiffAt ℝ 3 ψ x) :
    stress k l ψ =ᶠ[𝓝 x] fun y =>
      (1 / 2) * (conj (ψ y) * pd k (pd l ψ) y).re - (1 / 2) * (conj (pd k ψ y) * pd l ψ y).re := by
  filter_upwards [(hψ.of_le (m := 2) (by norm_num)).eventually (by simp)] with y hy
  unfold stress
  rw [pd_pd_normSq hy]
  simp only [add_re]
  ring

theorem differentiableAt_parts {ψ : Pt n → ℂ} {x : Pt n} (hψ : ContDiffAt ℝ 3 ψ x) :
    DifferentiableAt ℝ ψ x ∧ (∀ k, DifferentiableAt ℝ (pd k ψ) x) ∧
      (∀ k l, DifferentiableAt ℝ (pd k (pd l ψ)) x) := by
  refine ⟨hψ.differentiableAt (by simp), fun k => ?_, fun k l => ?_⟩
  · exact (contDiffAt_pd (m := 2) hψ (by norm_num) k).differentiableAt (by simp)
  · exact (contDiffAt_pd (m := 1) (contDiffAt_pd (m := 2) hψ (by norm_num) l) (by norm_num) k).differentiableAt
      (by simp)

theorem differentiableAt_stress (k l : Fin (n + 1)) {ψ : Pt n → ℂ} {x : Pt n} (hψ : ContDiffAt ℝ 3 ψ x) :
    DifferentiableAt ℝ (stress k l ψ) x := by
  obtain ⟨h0, h1, h2⟩ := differentiableAt_parts hψ
  refine DifferentiableAt.congr_of_eventuallyEq ?_ (stress_eventuallyEq k l hψ)
  have a : DifferentiableAt ℝ (fun y => (conj (ψ y) * pd k (pd l ψ) y).re) x :=
    differentiableAt_re' (f := fun y => conj (ψ y) * pd k (pd l ψ) y) ((differentiableAt_conj' h0).mul (h2 k l))
  have b : DifferentiableAt ℝ (fun y => (conj (pd k ψ y) * pd l ψ y).re) x :=
    differentiableAt_re' (f := fun y => conj (pd k ψ y) * pd l ψ y) ((differentiableAt_conj' (h1 k)).mul (h1 l))
  exact (a.const_mul _).sub (b.const_mul _)

/-- The divergence of the stress tensor in terms of third derivatives. -/
theorem pd_stress (k l : Fin (n + 1)) {ψ : Pt n → ℂ} {x : Pt n} (hψ : ContDiffAt ℝ 3 ψ x) :
    pd l (stress k l ψ) x
      = (1 / 2) * (conj (ψ x) * pd k (pd l (pd l ψ)) x).re
        - (1 / 2) * (conj (pd k ψ x) * pd l (pd l ψ) x).re := by
  obtain ⟨h0, h1, h2⟩ := differentiableAt_parts hψ
  have a : DifferentiableAt ℝ (fun y => (conj (ψ y) * pd k (pd l ψ) y).re) x :=
    differentiableAt_re' (f := fun y => conj (ψ y) * pd k (pd l ψ) y) ((differentiableAt_conj' h0).mul (h2 k l))
  have b : DifferentiableAt ℝ (fun y => (conj (pd k ψ y) * pd l ψ y).re) x :=
    differentiableAt_re' (f := fun y => conj (pd k ψ y) * pd l ψ y) ((differentiableAt_conj' (h1 k)).mul (h1 l))
  rw [pd_congr (stress_eventuallyEq k l hψ), pd_sub (a.const_mul _) (b.const_mul _), pd_const_mul a,
    pd_const_mul b, pd_re_conj_mul h0 (h2 k l), pd_re_conj_mul (h1 k) (h1 l)]
  have c1 : pd l (pd k ψ) x = pd k (pd l ψ) x := pd_comm (hψ.of_le (by norm_num)) l k
  have c2 : pd l (pd k (pd l ψ)) x = pd k (pd l (pd l ψ)) x :=
    pd_comm (contDiffAt_pd (m := 2) hψ (by norm_num) l) l k
  rw [c1, c2]
  have s : (conj (pd l ψ x) * pd k (pd l ψ) x).re = (conj (pd k (pd l ψ) x) * pd l ψ x).re := by
    simp only [mul_re, conj_re, conj_im]
    ring
  simp only [add_re]
  rw [s]
  ring

theorem differentiableAt_ham {V : Pt n → ℝ} {ψ : Pt n → ℂ} {x : Pt n} (hψ : ContDiffAt ℝ 3 ψ x)
    (hV : DifferentiableAt ℝ V x) : DifferentiableAt ℝ (ham V ψ) x := by
  obtain ⟨h0, _, h2⟩ := differentiableAt_parts hψ
  unfold ham
  exact ((DifferentiableAt.fun_sum fun l _ => h2 l l).const_mul _).add
    ((differentiableAt_ofReal' hV).mul h0)

theorem pd_ham (k : Fin (n + 1)) {V : Pt n → ℝ} {ψ : Pt n → ℂ} {x : Pt n} (hψ : ContDiffAt ℝ 3 ψ x)
    (hV : DifferentiableAt ℝ V x) :
    pd k (ham V ψ) x
      = -(1 / 2) * ∑ l, pd k (pd l (pd l ψ)) x + ((pd k V x : ℝ) * ψ x + (V x : ℂ) * pd k ψ x) := by
  obtain ⟨h0, _, h2⟩ := differentiableAt_parts hψ
  have s : DifferentiableAt ℝ (fun y => ∑ l, pd l (pd l ψ) y) x := DifferentiableAt.fun_sum fun l _ => h2 l l
  have v : DifferentiableAt ℝ (fun y => (V y : ℂ)) x := differentiableAt_ofReal' hV
  have e : ham V ψ = fun y => -(1 / 2) * (∑ l, pd l (pd l ψ) y) + (V y : ℂ) * ψ y := rfl
  rw [e, pd_add (f := fun y => -(1 / 2) * (∑ l, pd l (pd l ψ) y)) (g := fun y => (V y : ℂ) * ψ y)
    (s.const_mul _) (v.mul h0), pd_const_mul s, pd_sum (f := fun l y => pd l (pd l ψ) y) Finset.univ
    (fun l _ => h2 l l), pd_mul (f := fun y => (V y : ℂ)) v h0, pd_ofReal hV]

/-- **The identity behind both laws**, true for every wave function: no equation is assumed.

Hypotheses: `hψ`, `hV` are F1. No equation is assumed.
Register: F1. -/
theorem force_commutator (k : Fin (n + 1)) (V : Pt n → ℝ) (ψ : Pt n → ℂ) (x : Pt n) (hψ : ContDiffAt ℝ 3 ψ x)
    (hV : DifferentiableAt ℝ V x) :
    (conj (ψ x) * pd k (ham V ψ) x - conj (pd k ψ x) * ham V ψ x).re
      = normSq (ψ x) * pd k V x - ∑ l, pd l (stress k l ψ) x := by
  have hs : ∑ l, pd l (stress k l ψ) x
      = (1 / 2) * (conj (ψ x) * ∑ l, pd k (pd l (pd l ψ)) x).re
        - (1 / 2) * (conj (pd k ψ x) * ∑ l, pd l (pd l ψ) x).re := by
    simp only [pd_stress k _ hψ]
    rw [Finset.mul_sum, Finset.mul_sum, re_sum, re_sum, Finset.mul_sum, Finset.mul_sum, Finset.sum_sub_distrib]
  rw [hs, pd_ham k hψ hV]
  unfold ham
  generalize ∑ l, pd k (pd l (pd l ψ)) x = T
  generalize ∑ l, pd l (pd l ψ) x = S
  have h2 : ((1 : ℂ) / 2) = (((1 : ℝ) / 2 : ℝ) : ℂ) := by norm_num
  rw [h2]
  simp only [normSq_apply, sub_re, add_re, add_im, mul_re, mul_im, neg_re, neg_im, conj_re, conj_im,
    ofReal_re, ofReal_im]
  ring

/-- The divergence of `Σ_k x_k σ_kl`. -/
theorem sum_pd_virialFlux (ψ : Pt n → ℂ) (x : Pt n) (hψ : ContDiffAt ℝ 3 ψ x) :
    ∑ l, pd l (virialFlux ψ l) x
      = (∑ k, x k * ∑ l, pd l (stress k l ψ) x)
        + ((1 / 4) * lap (fun y => normSq (ψ y)) x - 2 * gradKinetic ψ x) := by
  have hx : ∀ k : Fin (n + 1), DifferentiableAt ℝ (fun y : Pt n => y k) x := fun k =>
    (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin (n + 1) => ℝ) k).differentiableAt
  have px : ∀ k l : Fin (n + 1), pd l (fun y : Pt n => y k) x = if k = l then 1 else 0 := by
    intro k l
    unfold pd
    rw [show (fun y : Pt n => y k)
      = ⇑(ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin (n + 1) => ℝ) k) from rfl,
      ContinuousLinearMap.fderiv]
    simp [Pi.single_apply]
  have h : ∀ l, pd l (virialFlux ψ l) x
      = ∑ k, ((if k = l then 1 else 0) * stress k l ψ x + x k * pd l (stress k l ψ) x) := by
    intro l
    have e : virialFlux ψ l = fun y => ∑ k, y k * stress k l ψ y := rfl
    rw [e, pd_sum (f := fun k y => y k * stress k l ψ y) Finset.univ
      (fun k _ => (hx k).mul (differentiableAt_stress k l hψ))]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [pd_mul (f := fun y : Pt n => y k) (hx k) (differentiableAt_stress k l hψ), px]
  have tr : ∑ l, stress l l ψ x = (1 / 4) * lap (fun y => normSq (ψ y)) x - 2 * gradKinetic ψ x := by
    have : ∀ l, stress l l ψ x
        = (1 / 4) * pd l (pd l (fun y => normSq (ψ y))) x - normSq (pd l ψ x) := by
      intro l
      unfold stress
      simp [normSq_apply, mul_re]
    simp only [this]
    rw [Finset.sum_sub_distrib, ← Finset.mul_sum]
    unfold gradKinetic lap
    simp only [pd_eq_partialD]
    ring
  simp only [h, Finset.sum_add_distrib]
  rw [add_comm, ← tr]
  congr 1
  · rw [Finset.sum_comm]
    exact Finset.sum_congr rfl fun k _ => (Finset.mul_sum _ _ _).symm
  · exact Finset.sum_congr rfl fun l _ => by simp

/-! ### Stationary states -/

/-- **Local force identity of a stationary state**: `0 = -ρ ∂_k V + Σ_l ∂_l σ_kl`.

Hypotheses: `hψ`, `hV` are F1; `heq` is F3. C6 (fixed external `V`) and E4 (this choice of `σ`) are in the setting and definitions.
Register: C6, E4, F1, F3. -/
theorem stationary_local_force (k : Fin (n + 1)) (V : Pt n → ℝ) (E : ℝ) (ψ : Pt n → ℂ) (x : Pt n)
    (hψ : ContDiffAt ℝ 3 ψ x) (hV : DifferentiableAt ℝ V x)
    (heq : ∀ᶠ y in 𝓝 x, ham V ψ y = (E : ℂ) * ψ y) :
    -(normSq (ψ x) * pd k V x) + ∑ l, pd l (stress k l ψ) x = 0 := by
  have h := force_commutator k V ψ x hψ hV
  have e1 : ham V ψ x = (E : ℂ) * ψ x := heq.self_of_nhds
  have e2 : pd k (ham V ψ) x = (E : ℂ) * pd k ψ x := by
    rw [pd_congr (g := fun y => (E : ℂ) * ψ y) heq, pd_const_mul (hψ.differentiableAt (by simp))]
  rw [e1, e2] at h
  have z : (conj (ψ x) * ((E : ℂ) * pd k ψ x) - conj (pd k ψ x) * ((E : ℂ) * ψ x)).re = 0 := by
    simp only [sub_re, mul_re, mul_im, conj_re, conj_im, ofReal_re, ofReal_im]
    ring
  rw [z] at h
  linarith

/-- **Local virial identity of a stationary state.**

Hypotheses: `hψ`, `hV` are F1; `heq` is F3. C6 and E4 are in the setting and definitions.
Register: C6, E4, F1, F3. -/
theorem stationary_local_virial (V : Pt n → ℝ) (E : ℝ) (ψ : Pt n → ℂ) (x : Pt n)
    (hψ : ContDiffAt ℝ 3 ψ x) (hV : DifferentiableAt ℝ V x)
    (heq : ∀ᶠ y in 𝓝 x, ham V ψ y = (E : ℂ) * ψ y) :
    2 * gradKinetic ψ x - (1 / 4) * lap (fun y => normSq (ψ y)) x
      - normSq (ψ x) * (∑ k, x k * pd k V x) + ∑ l, pd l (virialFlux ψ l) x = 0 := by
  have f : ∀ k, ∑ l, pd l (stress k l ψ) x = normSq (ψ x) * pd k V x := by
    intro k
    have := stationary_local_force k V E ψ x hψ hV heq
    linarith
  rw [sum_pd_virialFlux ψ x hψ]
  have : ∑ k, x k * ∑ l, pd l (stress k l ψ) x = normSq (ψ x) * ∑ k, x k * pd k V x := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [f]
    ring
  rw [this]
  ring

/-! ### Time-dependent states -/

/-- The wave function at time `t`. -/
def slice (ψ : ℝ × Pt n → ℂ) (t : ℝ) : Pt n → ℂ :=
  fun x => ψ (t, x)

theorem contDiff_slice {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] {ψ : ℝ × Pt n → F}
    {k : WithTop ℕ∞} (hψ : ContDiff ℝ k ψ) (t : ℝ) : ContDiff ℝ k (fun x => ψ (t, x)) :=
  hψ.comp (contDiff_const.prodMk contDiff_id)

theorem pd_slice {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] {ψ : ℝ × Pt n → F}
    (hψ : Differentiable ℝ ψ) (t : ℝ) (k : Fin (n + 1)) (x : Pt n) :
    pd k (fun y => ψ (t, y)) x = dx k ψ (t, x) := by
  have h := ((hψ (t, x)).hasFDerivAt.comp x (hasFDerivAt_prodMk_right t x)).fderiv
  change fderiv ℝ (ψ ∘ Prod.mk t) x (Pi.single k 1) = _
  rw [h]
  rfl

theorem hasDerivAt_time {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] {f : ℝ × Pt n → F}
    (hf : Differentiable ℝ f) (t : ℝ) (x : Pt n) : HasDerivAt (fun s => f (s, x)) (dt f (t, x)) t :=
  (hf (t, x)).hasFDerivAt.comp_hasDerivAt t ((hasDerivAt_id t).prodMk (hasDerivAt_const t x))

theorem dt_dx_comm {ψ : ℝ × Pt n → ℂ} (hψ : ContDiff ℝ 2 ψ) (k : Fin (n + 1)) (p : ℝ × Pt n) :
    dt (dx k ψ) p = dx k (dt ψ) p := by
  have hd : DifferentiableAt ℝ (fderiv ℝ ψ) p :=
    (hψ.fderiv_right (m := 1) (by norm_num)).differentiable one_ne_zero p
  have key : ∀ v w : ℝ × Pt n, fderiv ℝ (fun q => fderiv ℝ ψ q w) p v = fderiv ℝ (fderiv ℝ ψ) p v w := by
    intro v w
    rw [fderiv_clm_apply hd (differentiableAt_const _)]
    simp
  change fderiv ℝ (fun q => fderiv ℝ ψ q (0, Pi.single k 1)) p (1, 0)
    = fderiv ℝ (fun q => fderiv ℝ ψ q (1, 0)) p (0, Pi.single k 1)
  rw [key, key]
  exact (hψ.contDiffAt.isSymmSndFDerivAt (by simp)).eq _ _

/-- The momentum density of a solution, as a field on spacetime, is continuously differentiable. -/
theorem contDiff_momDens {ψ : ℝ × Pt n → ℂ} (hψ : ContDiff ℝ 3 ψ) (k : Fin (n + 1)) :
    ContDiff ℝ 1 (fun p : ℝ × Pt n => momDens k (slice ψ p.1) p.2) := by
  have hd : Differentiable ℝ ψ := hψ.differentiable (by norm_num)
  have e : (fun p : ℝ × Pt n => momDens k (slice ψ p.1) p.2) = fun p => imCLM (conj (ψ p) * dx k ψ p) := by
    funext p
    unfold momDens slice
    rw [pd_slice hd]
    rfl
  rw [e]
  have h2 : ContDiff ℝ 1 (dx k ψ) := (hψ.fderiv_right (m := 1) (by norm_num)).clm_apply contDiff_const
  have h1 : ContDiff ℝ 1 (fun p => conj (ψ p)) :=
    (conjCLE : ℂ →L[ℝ] ℂ).contDiff.comp (hψ.of_le (by norm_num))
  exact imCLM.contDiff.comp (h1.mul h2)

/-- **Local force identity (Ehrenfest)**: `∂_t j_k = -ρ ∂_k V + Σ_l ∂_l σ_kl` where the Schroedinger equation
holds at that time in a neighbourhood of the point.

Hypotheses: `hψ`, `hV` are F1; `heq` is F3. C6 and E4 are in the setting and definitions.
Register: C6, E4, F1, F3. -/
theorem local_ehrenfest (k : Fin (n + 1)) (V : Pt n → ℝ) (ψ : ℝ × Pt n → ℂ) (t : ℝ) (x : Pt n)
    (hψ : ContDiff ℝ 3 ψ) (hV : DifferentiableAt ℝ V x)
    (heq : ∀ᶠ y in 𝓝 x, I * dt ψ (t, y) = ham V (slice ψ t) y) :
    HasDerivAt (fun s => momDens k (slice ψ s) x)
      (-(normSq (ψ (t, x)) * pd k V x) + ∑ l, pd l (stress k l (slice ψ t)) x) t := by
  have hd : Differentiable ℝ ψ := hψ.differentiable (by norm_num)
  have h2 : ContDiff ℝ 2 (dx k ψ) := (hψ.fderiv_right (m := 2) (by norm_num)).clm_apply contDiff_const
  have hs : ContDiffAt ℝ 3 (slice ψ t) x := (contDiff_slice hψ t).contDiffAt
  have eψ : ∀ᶠ y in 𝓝 x, dt ψ (t, y) = -I * ham V (slice ψ t) y := by
    filter_upwards [heq] with y hy
    rw [← hy, ← mul_assoc, neg_mul, I_mul_I, neg_neg, one_mul]
  have dψ := hasDerivAt_time hd t x
  have dχ := hasDerivAt_time (h2.differentiable two_ne_zero) t x
  have eχ : dt (dx k ψ) (t, x) = -I * pd k (ham V (slice ψ t)) x := by
    have hdt : Differentiable ℝ (dt ψ) :=
      ((hψ.fderiv_right (m := 2) (by norm_num)).clm_apply contDiff_const).differentiable two_ne_zero
    rw [dt_dx_comm (hψ.of_le (by norm_num)), ← pd_slice hdt,
      pd_congr (g := fun y => -I * ham V (slice ψ t) y) eψ, pd_const_mul (differentiableAt_ham hs hV)]
  have hc : HasDerivAt (fun s => conj (ψ (s, x))) (conj (dt ψ (t, x))) t :=
    ((conjCLE : ℂ →L[ℝ] ℂ).hasFDerivAt.comp_hasDerivAt t dψ)
  have hp := imCLM.hasFDerivAt.comp_hasDerivAt t (hc.mul dχ)
  have efun : (fun s => momDens k (slice ψ s) x) = fun s => imCLM (conj (ψ (s, x)) * dx k ψ (s, x)) := by
    funext s
    unfold momDens slice
    rw [pd_slice hd]
    rfl
  rw [efun]
  refine hp.congr_deriv ?_
  have h := force_commutator k V (slice ψ t) x hs hV
  have ex : dx k ψ (t, x) = pd k (slice ψ t) x := (pd_slice hd t k x).symm
  rw [eψ.self_of_nhds, eχ, ex]
  have ev : slice ψ t x = ψ (t, x) := rfl
  rw [ev] at h
  have : imCLM (conj (-I * ham V (slice ψ t) x) * pd k (slice ψ t) x
        + conj (ψ (t, x)) * (-I * pd k (ham V (slice ψ t)) x))
      = -(conj (ψ (t, x)) * pd k (ham V (slice ψ t)) x
          - conj (pd k (slice ψ t) x) * ham V (slice ψ t) x).re := by
    simp only [imCLM_apply, map_mul, map_neg, conj_I, neg_neg, add_im, sub_re, mul_re, mul_im, neg_re, neg_im,
      I_re, I_im, conj_re, conj_im]
    ring
  rw [this, h]
  ring

/-- **Local virial identity** for a time-dependent solution.

Hypotheses: `hψ`, `hV` are F1; `heq` is F3. C6 and E4 are in the setting and definitions.
Register: C6, E4, F1, F3. -/
theorem local_virial (V : Pt n → ℝ) (ψ : ℝ × Pt n → ℂ) (t : ℝ) (x : Pt n)
    (hψ : ContDiff ℝ 3 ψ) (hV : DifferentiableAt ℝ V x)
    (heq : ∀ᶠ y in 𝓝 x, I * dt ψ (t, y) = ham V (slice ψ t) y) :
    HasDerivAt (fun s => ∑ k, x k * momDens k (slice ψ s) x)
      (2 * gradKinetic (slice ψ t) x - (1 / 4) * lap (fun y => normSq (ψ (t, y))) x
        - normSq (ψ (t, x)) * (∑ k, x k * pd k V x) + ∑ l, pd l (virialFlux (slice ψ t) l) x) t := by
  have h := HasDerivAt.fun_sum (u := Finset.univ) fun k _ =>
    (local_ehrenfest k V ψ t x hψ hV heq).const_mul (x k)
  refine h.congr_deriv ?_
  rw [sum_pd_virialFlux (slice ψ t) x (contDiff_slice hψ t).contDiffAt]
  have : ∑ k, x k * (-(normSq (ψ (t, x)) * pd k V x) + ∑ l, pd l (stress k l (slice ψ t)) x)
      = -(normSq (ψ (t, x)) * ∑ k, x k * pd k V x) + ∑ k, x k * ∑ l, pd l (stress k l (slice ψ t)) x := by
    rw [Finset.mul_sum, ← Finset.sum_neg_distrib, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun k _ => by ring
  rw [this]
  have e : (fun y => normSq (slice ψ t y)) = fun y => normSq (ψ (t, y)) := rfl
  rw [e]
  ring

/-! ### Boxes -/

/-- Gauss' theorem on a box for a continuously differentiable field. -/
theorem box_gauss (w : Fin (n + 1) → Pt n → ℝ) (hw : ∀ i, ContDiff ℝ 1 (w i)) (a b : Pt n) (hab : a ≤ b) :
    ∫ x in Icc a b, ∑ i, pd i (w i) x = boxFlux a b w :=
  integral_divergence_of_hasFDerivAt_off_countable' a b hab w (fun i x => fderiv ℝ (w i) x) ∅ countable_empty
    (fun i => (hw i).continuous.continuousOn)
    (fun x _ i => ((hw i).differentiable one_ne_zero x).hasFDerivAt)
    ((continuous_finsetSum _ fun i _ => (contDiff_pd (m := 0) (hw i) (by norm_num) i).continuous).integrableOn_Icc)

theorem contDiff_normSq {ψ : Pt n → ℂ} {k : WithTop ℕ∞} (hψ : ContDiff ℝ k ψ) :
    ContDiff ℝ k (fun y => normSq (ψ y)) := by
  have : (fun y => normSq (ψ y)) = fun y => (ψ y).re * (ψ y).re + (ψ y).im * (ψ y).im := by
    funext y
    exact normSq_apply _
  rw [this]
  have hr : ContDiff ℝ k (fun y => (ψ y).re) := reCLM.contDiff.comp hψ
  have hi : ContDiff ℝ k (fun y => (ψ y).im) := imCLM.contDiff.comp hψ
  exact (hr.mul hr).add (hi.mul hi)

theorem contDiff_stress {ψ : Pt n → ℂ} (hψ : ContDiff ℝ 3 ψ) (k l : Fin (n + 1)) :
    ContDiff ℝ 1 (stress k l ψ) := by
  have h1 : ∀ i, ContDiff ℝ 1 (pd i ψ) := fun i => contDiff_pd hψ (by norm_num) i
  have hρ : ContDiff ℝ 1 (pd k (pd l (fun y => normSq (ψ y)))) :=
    contDiff_pd (m := 1) (contDiff_pd (m := 2) (contDiff_normSq hψ) (by norm_num) l) (by norm_num) k
  have hm : ContDiff ℝ 1 (fun y => (conj (pd k ψ y) * pd l ψ y).re) :=
    reCLM.contDiff.comp (((conjCLE : ℂ →L[ℝ] ℂ).contDiff.comp (h1 k)).mul (h1 l))
  exact (contDiff_const.mul hρ).sub hm

theorem contDiff_virialFlux {ψ : Pt n → ℂ} (hψ : ContDiff ℝ 3 ψ) (l : Fin (n + 1)) :
    ContDiff ℝ 1 (virialFlux ψ l) :=
  ContDiff.sum fun k _ => (contDiff_coord k).mul (contDiff_stress hψ k l)

theorem continuous_gradKinetic {ψ : Pt n → ℂ} (hψ : ContDiff ℝ 3 ψ) : Continuous (gradKinetic ψ) := by
  have h : ∀ k, Continuous (fun x => normSq (pd k ψ x)) := fun k =>
    continuous_normSq.comp (contDiff_pd (m := 0) hψ (by norm_num) k).continuous
  have s : Continuous (fun x => ∑ k, normSq (pd k ψ x)) := continuous_finsetSum _ fun k _ => h k
  exact continuous_const.mul s

theorem continuous_forceDensity {ψ : Pt n → ℂ} {V : Pt n → ℝ} (hψ : Continuous ψ) (hV : ContDiff ℝ 1 V)
    (k : Fin (n + 1)) : Continuous (fun x => normSq (ψ x) * pd k V x) :=
  (continuous_normSq.comp hψ).mul (contDiff_pd (m := 0) hV (by norm_num) k).continuous

/-- **Force balance of a box, stationary state**: the integrated force from the potential equals minus the flux
of the stress through the faces.

Hypotheses: `hψ`, `hV` are F1; `heq` is F3; `hab` describes the box. C6 and E4 are in the setting and definitions.
Register: C6, E4, F1, F3. -/
theorem box_force_stationary (k : Fin (n + 1)) (V : Pt n → ℝ) (E : ℝ) (ψ : Pt n → ℂ) (hψ : ContDiff ℝ 3 ψ)
    (hV : ContDiff ℝ 1 V) (a b : Pt n) (hab : a ≤ b) (heq : ∀ y, ham V ψ y = (E : ℂ) * ψ y) :
    -(∫ x in Icc a b, normSq (ψ x) * pd k V x) + boxFlux a b (fun l => stress k l ψ) = 0 := by
  have h : ∀ x, ∑ l, pd l (stress k l ψ) x = normSq (ψ x) * pd k V x := by
    intro x
    have := stationary_local_force k V E ψ x hψ.contDiffAt (hV.differentiable one_ne_zero x)
      (Eventually.of_forall heq)
    linarith
  rw [← box_gauss _ (fun l => contDiff_stress hψ k l) a b hab]
  simp only [h]
  ring

/-- **Virial balance of a box, stationary state.**

Hypotheses: `hψ`, `hV` are F1; `heq` is F3; `hab` describes the box. C6 and E4 are in the setting and definitions.
Register: C6, E4, F1, F3. -/
theorem box_virial_stationary (V : Pt n → ℝ) (E : ℝ) (ψ : Pt n → ℂ) (hψ : ContDiff ℝ 3 ψ)
    (hV : ContDiff ℝ 1 V) (a b : Pt n) (hab : a ≤ b) (heq : ∀ y, ham V ψ y = (E : ℂ) * ψ y) :
    (∫ x in Icc a b, (2 * gradKinetic ψ x - normSq (ψ x) * ∑ k, x k * pd k V x))
      - (1 / 4) * boxFlux a b (fun l => pd l (fun y => normSq (ψ y)))
      + boxFlux a b (virialFlux ψ) = 0 := by
  have hρ : ContDiff ℝ 2 (fun y => normSq (ψ y)) := contDiff_normSq (hψ.of_le (by norm_num))
  have c1 : Continuous (fun x => 2 * gradKinetic ψ x - normSq (ψ x) * ∑ k, x k * pd k V x) :=
    (continuous_const.mul (continuous_gradKinetic hψ)).sub ((continuous_normSq.comp hψ.continuous).mul
      (continuous_finsetSum _ fun k _ => (continuous_apply k).mul
        (contDiff_pd (m := 0) hV (by norm_num) k).continuous))
  have c2 : Continuous (fun x => (1 / 4) * lap (fun y => normSq (ψ y)) x) := continuous_const.mul (continuous_lap hρ)
  have c3 : Continuous (fun x => ∑ l, pd l (virialFlux ψ l) x) :=
    continuous_finsetSum _ fun l _ => (contDiff_pd (m := 0) (contDiff_virialFlux hψ l) (by norm_num) l).continuous
  have flap : ∫ x in Icc a b, lap (fun y => normSq (ψ y)) x
      = boxFlux a b (fun l => pd l (fun y => normSq (ψ y))) :=
    box_gauss (fun l => pd l (fun y => normSq (ψ y))) (fun l => contDiff_pd hρ (by norm_num) l) a b hab
  have h : ∀ x, (2 * gradKinetic ψ x - normSq (ψ x) * ∑ k, x k * pd k V x)
      - (1 / 4) * lap (fun y => normSq (ψ y)) x + ∑ l, pd l (virialFlux ψ l) x = 0 := by
    intro x
    have := stationary_local_virial V E ψ x hψ.contDiffAt (hV.differentiable one_ne_zero x)
      (Eventually.of_forall heq)
    linarith
  rw [← flap, ← box_gauss _ (fun l => contDiff_virialFlux hψ l) a b hab, ← integral_const_mul,
    ← integral_sub c1.integrableOn_Icc c2.integrableOn_Icc]
  rw [← integral_add]
  · simp only [h, integral_zero]
  · exact (c1.sub c2).integrableOn_Icc
  · exact c3.integrableOn_Icc

/-- **Ehrenfest theorem for a box**, with the surface term: the momentum in the box changes at the rate of the
integrated force from the potential plus the flux of the stress through the faces.

Hypotheses: `hψ`, `hV` are F1; `heq` is F3; `hab` describes the box. C6 and E4 are in the setting and definitions.
Register: C6, E4, F1, F3. -/
theorem box_ehrenfest (k : Fin (n + 1)) (V : Pt n → ℝ) (ψ : ℝ × Pt n → ℂ) (t : ℝ)
    (hψ : ContDiff ℝ 3 ψ) (hV : ContDiff ℝ 1 V) (a b : Pt n) (hab : a ≤ b)
    (heq : ∀ y, I * dt ψ (t, y) = ham V (slice ψ t) y) :
    HasDerivAt (fun s => ∫ x in Icc a b, momDens k (slice ψ s) x)
      (-(∫ x in Icc a b, normSq (ψ (t, x)) * pd k V x) + boxFlux a b (fun l => stress k l (slice ψ t))) t := by
  have hj := contDiff_momDens hψ k
  have h := AimProofs.Open.hasDerivAt_regionIntegral _ hj (Icc a b) isCompact_Icc t
  refine h.congr_deriv ?_
  have e : ∀ x, dt (fun p : ℝ × Pt n => momDens k (slice ψ p.1) p.2) (t, x)
      = -(normSq (ψ (t, x)) * pd k V x) + ∑ l, pd l (stress k l (slice ψ t)) x := fun x =>
    (hasDerivAt_time (hj.differentiable one_ne_zero) t x).unique
      (local_ehrenfest k V ψ t x hψ (hV.differentiable one_ne_zero x) (Eventually.of_forall heq))
  have hs : ContDiff ℝ 3 (slice ψ t) := contDiff_slice hψ t
  have c1 : Continuous (fun x => normSq (ψ (t, x)) * pd k V x) := continuous_forceDensity hs.continuous hV k
  have c2 : Continuous (fun x => ∑ l, pd l (stress k l (slice ψ t)) x) :=
    continuous_finsetSum _ fun l _ => (contDiff_pd (m := 0) (contDiff_stress hs k l) (by norm_num) l).continuous
  simp only [e]
  rw [← box_gauss _ (fun l => contDiff_stress hs k l) a b hab, ← integral_neg]
  exact integral_add c1.neg.integrableOn_Icc c2.integrableOn_Icc

/-- **Virial theorem for a box**, time-dependent, with the surface terms.

Hypotheses: `hψ`, `hV` are F1; `heq` is F3; `hab` describes the box. C6 and E4 are in the setting and definitions.
Register: C6, E4, F1, F3. -/
theorem box_virial (V : Pt n → ℝ) (ψ : ℝ × Pt n → ℂ) (t : ℝ)
    (hψ : ContDiff ℝ 3 ψ) (hV : ContDiff ℝ 1 V) (a b : Pt n) (hab : a ≤ b)
    (heq : ∀ y, I * dt ψ (t, y) = ham V (slice ψ t) y) :
    HasDerivAt (fun s => ∫ x in Icc a b, ∑ k, x k * momDens k (slice ψ s) x)
      ((∫ x in Icc a b, (2 * gradKinetic (slice ψ t) x - normSq (ψ (t, x)) * ∑ k, x k * pd k V x))
        - (1 / 4) * boxFlux a b (fun l => pd l (fun y => normSq (ψ (t, y))))
        + boxFlux a b (virialFlux (slice ψ t))) t := by
  have hj : ContDiff ℝ 1 (fun p : ℝ × Pt n => ∑ k, p.2 k * momDens k (slice ψ p.1) p.2) :=
    ContDiff.sum fun k _ => ((contDiff_coord k).comp contDiff_snd).mul (contDiff_momDens hψ k)
  have h := AimProofs.Open.hasDerivAt_regionIntegral _ hj (Icc a b) isCompact_Icc t
  refine h.congr_deriv ?_
  have e : ∀ x, dt (fun p : ℝ × Pt n => ∑ k, p.2 k * momDens k (slice ψ p.1) p.2) (t, x)
      = (2 * gradKinetic (slice ψ t) x - normSq (ψ (t, x)) * ∑ k, x k * pd k V x)
        - (1 / 4) * lap (fun y => normSq (ψ (t, y))) x + ∑ l, pd l (virialFlux (slice ψ t) l) x := by
    intro x
    refine (hasDerivAt_time (hj.differentiable one_ne_zero) t x).unique ?_
    refine (local_virial V ψ t x hψ (hV.differentiable one_ne_zero x) (Eventually.of_forall heq)).congr_deriv ?_
    ring
  have hs : ContDiff ℝ 3 (slice ψ t) := contDiff_slice hψ t
  have hρ : ContDiff ℝ 2 (fun y => normSq (ψ (t, y))) := contDiff_normSq (hs.of_le (by norm_num))
  have c1 : Continuous (fun x => 2 * gradKinetic (slice ψ t) x - normSq (ψ (t, x)) * ∑ k, x k * pd k V x) :=
    (continuous_const.mul (continuous_gradKinetic hs)).sub ((continuous_normSq.comp hs.continuous).mul
      (continuous_finsetSum _ fun k _ => (continuous_apply k).mul
        (contDiff_pd (m := 0) hV (by norm_num) k).continuous))
  have c2 : Continuous (fun x => (1 / 4) * lap (fun y => normSq (ψ (t, y))) x) :=
    continuous_const.mul (continuous_lap hρ)
  have c3 : Continuous (fun x => ∑ l, pd l (virialFlux (slice ψ t) l) x) :=
    continuous_finsetSum _ fun l _ => (contDiff_pd (m := 0) (contDiff_virialFlux hs l) (by norm_num) l).continuous
  have flap : ∫ x in Icc a b, lap (fun y => normSq (ψ (t, y))) x
      = boxFlux a b (fun l => pd l (fun y => normSq (ψ (t, y)))) :=
    box_gauss (fun l => pd l (fun y => normSq (ψ (t, y)))) (fun l => contDiff_pd hρ (by norm_num) l) a b hab
  simp only [e]
  rw [← flap, ← box_gauss _ (fun l => contDiff_virialFlux hs l) a b hab, ← integral_const_mul,
    ← integral_sub c1.integrableOn_Icc c2.integrableOn_Icc]
  rw [← integral_add]
  · exact (c1.sub c2).integrableOn_Icc
  · exact c3.integrableOn_Icc

end AimProofs.Core
