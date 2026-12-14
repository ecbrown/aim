/- Copyright (C) 2026 Eric Brown -/
/-
The two kinetic energy densities for complex orbitals in a vector potential, and their gauge invariance.

Conventions of `CONVENTIONS.md` section 3 (Gaussian Hartree atomic units, electron charge -1):
  π = -i∇ + A/c,
  ρ = Σ n |ψ|²,
  G = (1/2) Σ n |π ψ|²,
  K = (1/2) Σ n Re (conj ψ  π² ψ),       π² ψ = Σ_k π_k (π_k ψ),
  K - G = -(1/4) ∇²ρ.
The gauge transformation that belongs to this sign of π is  A → A + ∇χ,  ψ → exp(-i χ / c) ψ.

Register entries (`POSTULATES.md`): C1 only for the sign of the coupling (charge -1); C4 and C6 are not used; D2
(a gauge is chosen, observables must be shown independent of it) is what the invariance theorems discharge for ρ,
G and K; E4 (the real part in K is the stated symmetrisation); F1 (differentiability as stated in each theorem).
The orbitals are arbitrary functions: no wave equation is assumed.
-/
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import AimProofs.CoreCalculus

open Complex ComplexConjugate Filter MeasureTheory Set
open scoped Topology

namespace AimProofs.Core

variable {n : ℕ} {ι : Type*} [Fintype ι]

/-- The density of complex orbitals `ψ a` with real occupations `occ a`. -/
noncomputable def cdensity (occ : ι → ℝ) (ψ : ι → Pt n → ℂ) (x : Pt n) : ℝ :=
  ∑ a, occ a * normSq (ψ a x)

/-- Component `k` of the kinetic momentum `π = -i∇ + A/c` applied to `ψ`. -/
noncomputable def kinMom (c : ℝ) (A : Fin (n + 1) → Pt n → ℝ) (k : Fin (n + 1)) (ψ : Pt n → ℂ) (x : Pt n) : ℂ :=
  -I * pd k ψ x + ((A k x / c : ℝ) : ℂ) * ψ x

/-- `π² ψ`, the sum of each component applied twice. -/
noncomputable def kinMomSq (c : ℝ) (A : Fin (n + 1) → Pt n → ℝ) (ψ : Pt n → ℂ) (x : Pt n) : ℂ :=
  ∑ k, kinMom c A k (kinMom c A k ψ) x

/-- The gradient form of the kinetic energy density, `(1/2) Σ n |π ψ|²`. -/
noncomputable def ckineticG (c : ℝ) (A : Fin (n + 1) → Pt n → ℝ) (occ : ι → ℝ) (ψ : ι → Pt n → ℂ) (x : Pt n) : ℝ :=
  (1 / 2) * ∑ a, occ a * ∑ k, normSq (kinMom c A k (ψ a) x)

/-- The Laplacian form of the kinetic energy density, `(1/2) Σ n Re (conj ψ π² ψ)`. -/
noncomputable def ckineticK (c : ℝ) (A : Fin (n + 1) → Pt n → ℝ) (occ : ι → ℝ) (ψ : ι → Pt n → ℂ) (x : Pt n) : ℝ :=
  (1 / 2) * ∑ a, occ a * (conj (ψ a x) * kinMomSq c A (ψ a) x).re

theorem differentiableAt_potential {c : ℝ} {A : Fin (n + 1) → Pt n → ℝ} {k : Fin (n + 1)} {x : Pt n}
    (hA : DifferentiableAt ℝ (A k) x) : DifferentiableAt ℝ (fun y => ((A k y / c : ℝ) : ℂ)) x := by
  refine differentiableAt_ofReal' (f := fun y => A k y / c) ?_
  simp only [div_eq_mul_inv]
  exact hA.mul_const _

theorem differentiableAt_kinMom {c : ℝ} {A : Fin (n + 1) → Pt n → ℝ} {k : Fin (n + 1)} {ψ : Pt n → ℂ} {x : Pt n}
    (hψ : ContDiffAt ℝ 2 ψ x) (hA : DifferentiableAt ℝ (A k) x) : DifferentiableAt ℝ (kinMom c A k ψ) x := by
  have hd : DifferentiableAt ℝ ψ x := hψ.differentiableAt (by simp)
  have hdk : DifferentiableAt ℝ (pd k ψ) x :=
    (contDiffAt_pd (m := 1) hψ (by norm_num) k).differentiableAt (by simp)
  exact (hdk.const_mul (-I)).add ((differentiableAt_potential hA).mul hd)

/-- One component of the identity: `Re (conj ψ π_k² ψ) - |π_k ψ|² = -(1/2) ∂_k² |ψ|²`. -/
theorem re_conj_mul_kinMom_sq (c : ℝ) (A : Fin (n + 1) → Pt n → ℝ) (k : Fin (n + 1)) (ψ : Pt n → ℂ) (x : Pt n)
    (hψ : ContDiffAt ℝ 2 ψ x) (hA : DifferentiableAt ℝ (A k) x) :
    (conj (ψ x) * kinMom c A k (kinMom c A k ψ) x).re - normSq (kinMom c A k ψ x)
      = -(1 / 2) * pd k (pd k (fun y => normSq (ψ y))) x := by
  have hd : DifferentiableAt ℝ ψ x := hψ.differentiableAt (by simp)
  have hdk : DifferentiableAt ℝ (pd k ψ) x :=
    (contDiffAt_pd (m := 1) hψ (by norm_num) k).differentiableAt (by simp)
  have ha : DifferentiableAt ℝ (fun y => A k y / c) x := by
    simp only [div_eq_mul_inv]
    exact hA.mul_const _
  have hac := differentiableAt_potential (c := c) hA
  have hg : pd k (kinMom c A k ψ) x
      = -I * pd k (pd k ψ) x
        + ((pd k (fun y => A k y / c) x : ℝ) * ψ x + ((A k x / c : ℝ) : ℂ) * pd k ψ x) := by
    have e : kinMom c A k ψ = fun y => -I * pd k ψ y + ((A k y / c : ℝ) : ℂ) * ψ y := rfl
    rw [e, pd_add (f := fun y => -I * pd k ψ y) (g := fun y => ((A k y / c : ℝ) : ℂ) * ψ y)
      (hdk.const_mul (-I)) (hac.mul hd), pd_const_mul hdk,
      pd_mul (f := fun y => ((A k y / c : ℝ) : ℂ)) hac hd, pd_ofReal ha]
  have e2 : kinMom c A k (kinMom c A k ψ) x
      = -I * pd k (kinMom c A k ψ) x + ((A k x / c : ℝ) : ℂ) * kinMom c A k ψ x := rfl
  rw [e2, hg, pd_pd_normSq hψ]
  simp only [kinMom, normSq_apply, mul_re, mul_im, add_re, add_im, neg_re, neg_im, I_re, I_im, conj_re,
    conj_im, ofReal_re, ofReal_im]
  ring

/-- The Laplacian of the density of complex orbitals, component by component. -/
theorem lap_cdensity (occ : ι → ℝ) (ψ : ι → Pt n → ℂ) (x : Pt n) (hψ : ∀ a, ContDiffAt ℝ 2 (ψ a) x) :
    lap (cdensity occ ψ) x = ∑ a, occ a * ∑ k, pd k (pd k (fun y => normSq (ψ a y))) x := by
  have hn : ∀ a, ContDiffAt ℝ 2 (fun y => normSq (ψ a y)) x := by
    intro a
    have : (fun y => normSq (ψ a y)) = fun y => (ψ a y).re * (ψ a y).re + (ψ a y).im * (ψ a y).im := by
      funext y
      exact normSq_apply _
    rw [this]
    have hr : ContDiffAt ℝ 2 (fun y => (ψ a y).re) x := reCLM.contDiff.contDiffAt.comp x (hψ a)
    have hi : ContDiffAt ℝ 2 (fun y => (ψ a y).im) x := imCLM.contDiff.contDiffAt.comp x (hψ a)
    exact (hr.mul hr).add (hi.mul hi)
  have h1 : ∀ k, pd k (cdensity occ ψ) =ᶠ[𝓝 x] fun y => ∑ a, occ a * pd k (fun z => normSq (ψ a z)) y := by
    intro k
    have : ∀ᶠ y in 𝓝 x, ∀ a, DifferentiableAt ℝ (fun z => normSq (ψ a z)) y :=
      eventually_all.2 fun a => eventually_differentiableAt (hn a) (by norm_num)
    filter_upwards [this] with y hy
    have e : cdensity occ ψ = fun z => ∑ a, occ a * normSq (ψ a z) := rfl
    rw [e, pd_sum (f := fun a z => occ a * normSq (ψ a z)) Finset.univ (fun a _ => (hy a).const_mul (occ a))]
    exact Finset.sum_congr rfl fun a _ => pd_const_mul (hy a) (occ a) k
  have h2 : ∀ k, pd k (pd k (cdensity occ ψ)) x
      = ∑ a, occ a * pd k (pd k (fun y => normSq (ψ a y))) x := by
    intro k
    have hd : ∀ a, DifferentiableAt ℝ (pd k (fun z => normSq (ψ a z))) x := fun a =>
      (contDiffAt_pd (m := 1) (hn a) (by norm_num) k).differentiableAt (by simp)
    rw [pd_congr (h1 k), pd_sum (f := fun a y => occ a * pd k (fun z => normSq (ψ a z)) y) Finset.univ
      (fun a _ => (hd a).const_mul (occ a))]
    exact Finset.sum_congr rfl fun a _ => pd_const_mul (hd a) (occ a) k
  change ∑ k, pd k (pd k (cdensity occ ψ)) x = _
  simp only [h2]
  rw [Finset.sum_comm]
  exact Finset.sum_congr rfl fun a _ => (Finset.mul_sum _ _ _).symm

/-- **`K - G = -(1/4) ∇²ρ` for complex orbitals in a vector potential.**

Hypotheses: `hψ`, `hA` are F1. No hypothesis for C1 (the sign of `π`) or E4 (the real part in `K`): both are in the definitions.
Register: C1 (charge -1), E4, F1. -/
theorem ckineticK_sub_ckineticG (c : ℝ) (A : Fin (n + 1) → Pt n → ℝ) (occ : ι → ℝ) (ψ : ι → Pt n → ℂ) (x : Pt n)
    (hψ : ∀ a, ContDiffAt ℝ 2 (ψ a) x) (hA : ∀ k, DifferentiableAt ℝ (A k) x) :
    ckineticK c A occ ψ x - ckineticG c A occ ψ x = -(1 / 4) * lap (cdensity occ ψ) x := by
  rw [lap_cdensity occ ψ x hψ]
  unfold ckineticK ckineticG
  rw [Finset.mul_sum, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun a _ => ?_
  have h : ∑ k, pd k (pd k (fun y => normSq (ψ a y))) x
      = -2 * ((conj (ψ a x) * kinMomSq c A (ψ a) x).re - ∑ k, normSq (kinMom c A k (ψ a) x)) := by
    unfold kinMomSq
    rw [Finset.mul_sum, re_sum, ← Finset.sum_sub_distrib, Finset.mul_sum]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [re_conj_mul_kinMom_sq c A k (ψ a) x (hψ a) (hA k)]
    ring
  rw [h]
  ring

/-! ### Gauge transformations -/

/-- The phase `exp(-i χ / c)`. -/
noncomputable def gaugePhase (c : ℝ) (χ : Pt n → ℝ) (x : Pt n) : ℂ :=
  Complex.exp (-I * ((χ x / c : ℝ) : ℂ))

/-- The transformed orbital `exp(-i χ / c) ψ`. -/
noncomputable def gaugeOrbital (c : ℝ) (χ : Pt n → ℝ) (ψ : Pt n → ℂ) : Pt n → ℂ :=
  fun x => gaugePhase c χ x * ψ x

/-- The transformed vector potential `A + ∇χ`. -/
noncomputable def gaugePotential (χ : Pt n → ℝ) (A : Fin (n + 1) → Pt n → ℝ) : Fin (n + 1) → Pt n → ℝ :=
  fun k x => A k x + pd k χ x

theorem normSq_gaugePhase (c : ℝ) (χ : Pt n → ℝ) (x : Pt n) : normSq (gaugePhase c χ x) = 1 := by
  rw [normSq_eq_norm_sq, gaugePhase, Complex.norm_exp]
  simp [mul_re]

theorem differentiableAt_phaseArg {c : ℝ} {χ : Pt n → ℝ} {x : Pt n} (hχ : DifferentiableAt ℝ χ x) :
    DifferentiableAt ℝ (fun y => -I * ((χ y / c : ℝ) : ℂ)) x := by
  refine (differentiableAt_ofReal' (f := fun y => χ y / c) ?_).const_mul (-I)
  simp only [div_eq_mul_inv]
  exact hχ.mul_const _

theorem differentiableAt_gaugePhase {c : ℝ} {χ : Pt n → ℝ} {x : Pt n} (hχ : DifferentiableAt ℝ χ x) :
    DifferentiableAt ℝ (gaugePhase c χ) x :=
  (differentiableAt_phaseArg hχ).cexp

theorem pd_gaugePhase {c : ℝ} {χ : Pt n → ℝ} {x : Pt n} (hχ : DifferentiableAt ℝ χ x) (k : Fin (n + 1)) :
    pd k (gaugePhase c χ) x = gaugePhase c χ x * (-I * ((pd k χ x / c : ℝ) : ℂ)) := by
  have hdiv : DifferentiableAt ℝ (fun y => χ y / c) x := by
    simp only [div_eq_mul_inv]
    exact hχ.mul_const _
  have h := differentiableAt_phaseArg (c := c) hχ
  have e : pd k (fun y => χ y / c) x = pd k χ x / c := by
    have : (fun y => χ y / c) = fun y => c⁻¹ * χ y := by
      funext y
      rw [div_eq_inv_mul]
    rw [this, pd_const_mul hχ, div_eq_inv_mul]
  have e2 : pd k (fun y => -I * ((χ y / c : ℝ) : ℂ)) x = -I * ((pd k χ x / c : ℝ) : ℂ) := by
    rw [pd_const_mul (f := fun y => ((χ y / c : ℝ) : ℂ)) (differentiableAt_ofReal' (f := fun y => χ y / c) hdiv),
      pd_ofReal hdiv, e]
  rw [← e2]
  unfold pd gaugePhase
  rw [h.hasFDerivAt.cexp.fderiv]
  rfl

/-- **Gauge covariance of the kinetic momentum**: `π'(U ψ) = U (π ψ)`.

Hypotheses: `hχ`, `hψ` are F1. D2 is what the statement concerns; C1 is in the definition of `π`.
Register: C1, D2, F1. -/
theorem kinMom_gauge (c : ℝ) (χ : Pt n → ℝ) (A : Fin (n + 1) → Pt n → ℝ) (k : Fin (n + 1)) (ψ : Pt n → ℂ)
    (x : Pt n) (hχ : DifferentiableAt ℝ χ x) (hψ : DifferentiableAt ℝ ψ x) :
    kinMom c (gaugePotential χ A) k (gaugeOrbital c χ ψ) x = gaugePhase c χ x * kinMom c A k ψ x := by
  unfold kinMom gaugeOrbital gaugePotential
  rw [pd_mul (differentiableAt_gaugePhase hχ) hψ, pd_gaugePhase hχ]
  have : ((A k x + pd k χ x) / c : ℝ) = A k x / c + pd k χ x / c := add_div _ _ _
  rw [this, ofReal_add]
  linear_combination (gaugePhase c χ x * ((pd k χ x / c : ℝ) : ℂ) * ψ x) * I_mul_I

/-- Gauge covariance of `π²`. -/
theorem kinMomSq_gauge (c : ℝ) (χ : Pt n → ℝ) (A : Fin (n + 1) → Pt n → ℝ) (ψ : Pt n → ℂ) (x : Pt n)
    (hχ : ContDiffAt ℝ 2 χ x) (hψ : ContDiffAt ℝ 2 ψ x) (hA : ∀ k, DifferentiableAt ℝ (A k) x) :
    kinMomSq c (gaugePotential χ A) (gaugeOrbital c χ ψ) x = gaugePhase c χ x * kinMomSq c A ψ x := by
  unfold kinMomSq
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun k _ => ?_
  have h : kinMom c (gaugePotential χ A) k (gaugeOrbital c χ ψ) =ᶠ[𝓝 x] gaugeOrbital c χ (kinMom c A k ψ) := by
    filter_upwards [eventually_differentiableAt hχ (by norm_num), eventually_differentiableAt hψ (by norm_num)]
      with y h1 h2
    exact kinMom_gauge c χ A k ψ y h1 h2
  have e : kinMom c (gaugePotential χ A) k (kinMom c (gaugePotential χ A) k (gaugeOrbital c χ ψ)) x
      = kinMom c (gaugePotential χ A) k (gaugeOrbital c χ (kinMom c A k ψ)) x := by
    unfold kinMom at h ⊢
    rw [pd_congr h, h.eq_of_nhds]
  rw [e]
  exact kinMom_gauge c χ A k _ x (hχ.differentiableAt (by simp)) (differentiableAt_kinMom hψ (hA k))

/-- **Gauge invariance of the density.** No differentiability is needed.

No hypotheses. D2 is what the statement concerns.
Register: D2. -/
theorem cdensity_gauge (c : ℝ) (χ : Pt n → ℝ) (occ : ι → ℝ) (ψ : ι → Pt n → ℂ) (x : Pt n) :
    cdensity occ (fun a => gaugeOrbital c χ (ψ a)) x = cdensity occ ψ x := by
  unfold cdensity gaugeOrbital
  simp [normSq_mul, normSq_gaugePhase]

/-- **Gauge invariance of `G`.**

Hypotheses: `hχ`, `hψ` are F1. D2 is what the statement concerns.
Register: D2, F1. -/
theorem ckineticG_gauge (c : ℝ) (χ : Pt n → ℝ) (A : Fin (n + 1) → Pt n → ℝ) (occ : ι → ℝ) (ψ : ι → Pt n → ℂ)
    (x : Pt n) (hχ : DifferentiableAt ℝ χ x) (hψ : ∀ a, DifferentiableAt ℝ (ψ a) x) :
    ckineticG c (gaugePotential χ A) occ (fun a => gaugeOrbital c χ (ψ a)) x = ckineticG c A occ ψ x := by
  unfold ckineticG
  simp only [fun a k => kinMom_gauge c χ A k (ψ a) x hχ (hψ a), normSq_mul, normSq_gaugePhase, one_mul]

theorem re_conj_gauge (c : ℝ) (χ : Pt n → ℝ) (x : Pt n) (u v : ℂ) :
    (conj (gaugePhase c χ x * u) * (gaugePhase c χ x * v)).re = (conj u * v).re := by
  have h : conj (gaugePhase c χ x) * gaugePhase c χ x = 1 := by
    rw [← normSq_eq_conj_mul_self, normSq_gaugePhase, ofReal_one]
  have : conj (gaugePhase c χ x * u) * (gaugePhase c χ x * v) = conj u * v := by
    rw [map_mul]
    linear_combination (conj u * v) * h
  rw [this]

/-- **Gauge invariance of `K`.**

Hypotheses: `hχ`, `hψ`, `hA` are F1. D2 is what the statement concerns; E4 is in the definition of `K`.
Register: D2, E4, F1. -/
theorem ckineticK_gauge (c : ℝ) (χ : Pt n → ℝ) (A : Fin (n + 1) → Pt n → ℝ) (occ : ι → ℝ) (ψ : ι → Pt n → ℂ)
    (x : Pt n) (hχ : ContDiffAt ℝ 2 χ x) (hψ : ∀ a, ContDiffAt ℝ 2 (ψ a) x) (hA : ∀ k, DifferentiableAt ℝ (A k) x) :
    ckineticK c (gaugePotential χ A) occ (fun a => gaugeOrbital c χ (ψ a)) x = ckineticK c A occ ψ x := by
  have key : ∀ a, (conj (gaugeOrbital c χ (ψ a) x)
      * kinMomSq c (gaugePotential χ A) (gaugeOrbital c χ (ψ a)) x).re
      = (conj (ψ a x) * kinMomSq c A (ψ a) x).re := by
    intro a
    rw [kinMomSq_gauge c χ A (ψ a) x hχ (hψ a) hA]
    exact re_conj_gauge c χ x (ψ a x) (kinMomSq c A (ψ a) x)
  exact congrArg (fun s : ℝ => (1 / 2) * s) (Finset.sum_congr rfl fun a _ => congrArg (fun t : ℝ => occ a * t) (key a))

/-! ### Box integrals -/

theorem contDiff_cdensity (occ : ι → ℝ) (ψ : ι → Pt n → ℂ) {k : WithTop ℕ∞} (hψ : ∀ a, ContDiff ℝ k (ψ a)) :
    ContDiff ℝ k (cdensity occ ψ) := by
  unfold cdensity
  refine ContDiff.sum fun a _ => contDiff_const.mul ?_
  have : (fun y => normSq (ψ a y)) = fun y => (ψ a y).re * (ψ a y).re + (ψ a y).im * (ψ a y).im := by
    funext y
    exact normSq_apply _
  rw [this]
  have hr : ContDiff ℝ k (fun y => (ψ a y).re) := reCLM.contDiff.comp (hψ a)
  have hi : ContDiff ℝ k (fun y => (ψ a y).im) := imCLM.contDiff.comp (hψ a)
  exact (hr.mul hr).add (hi.mul hi)

theorem continuous_ckineticG (c : ℝ) (A : Fin (n + 1) → Pt n → ℝ) (occ : ι → ℝ) (ψ : ι → Pt n → ℂ)
    (hψ : ∀ a, ContDiff ℝ 2 (ψ a)) (hA : ∀ k, Continuous (A k)) : Continuous (ckineticG c A occ ψ) := by
  unfold ckineticG kinMom
  have h : ∀ a k, Continuous (fun y => -I * pd k (ψ a) y + ((A k y / c : ℝ) : ℂ) * ψ a y) := by
    intro a k
    refine (continuous_const.mul (contDiff_pd (m := 1) (hψ a) (by norm_num) k).continuous).add ?_
    exact (continuous_ofReal.comp ((hA k).div_const c)).mul (hψ a).continuous
  have h2 : ∀ a, Continuous (fun y => ∑ k, normSq (-I * pd k (ψ a) y + ((A k y / c : ℝ) : ℂ) * ψ a y)) :=
    fun a => continuous_finsetSum _ fun k _ => continuous_normSq.comp (h a k)
  exact continuous_const.mul (continuous_finsetSum _ fun a _ => continuous_const.mul (h2 a))

/-- Over a box on whose faces the normal derivative of the density vanishes, the integrals of `K` and `G` agree.
A box is not an atomic basin.

Hypotheses: `hψ`, `hA` are F1; `hab` describes the box; `hflux` is the zero-flux condition on its faces (the surface condition of E1, on a box, which is not an atom). E4 is in the definition of `K`.
Register: E4, F1. -/
theorem integral_ckineticK_eq_integral_ckineticG (c : ℝ) (A : Fin (n + 1) → Pt n → ℝ) (occ : ι → ℝ)
    (ψ : ι → Pt n → ℂ) (hψ : ∀ a, ContDiff ℝ 2 (ψ a)) (hA : ∀ k, ContDiff ℝ 1 (A k))
    (a b : Pt n) (hab : a ≤ b) (hflux : ZeroFluxOnFaces (cdensity occ ψ) a b) :
    ∫ x in Icc a b, ckineticK c A occ ψ x = ∫ x in Icc a b, ckineticG c A occ ψ x := by
  have hρ : ContDiff ℝ 2 (cdensity occ ψ) := contDiff_cdensity occ ψ hψ
  have hdiff : ∀ x, ckineticK c A occ ψ x = -(1 / 4) * lap (cdensity occ ψ) x + ckineticG c A occ ψ x := by
    intro x
    rw [← ckineticK_sub_ckineticG c A occ ψ x (fun i => (hψ i).contDiffAt)
      (fun k => (hA k).differentiable one_ne_zero x)]
    ring
  have hG : Continuous (ckineticG c A occ ψ) :=
    continuous_ckineticG c A occ ψ hψ (fun k => (hA k).continuous)
  have hL : Continuous (fun x => -(1 / 4) * lap (cdensity occ ψ) x) := continuous_const.mul (continuous_lap hρ)
  simp only [hdiff]
  rw [integral_add hL.integrableOn_Icc hG.integrableOn_Icc, integral_const_mul,
    integral_lap_eq_zero hρ a b hab hflux, mul_zero, zero_add]

end AimProofs.Core
