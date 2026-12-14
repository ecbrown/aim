/- Copyright (C) 2026 Eric Brown -/
/-
Inverse-mass weighted kinetic densities on joint configuration space.

For each particle `a`, `e a k` is its configuration-space Cartesian direction and `κ a` is its
inverse-mass weight. The local identity is derived from the actual directional Fréchet derivatives
of the wavefunction. No Schrödinger equation is required.
-/
import AimProofs.ManyBodyConfig

open Complex ComplexConjugate

namespace AimProofs.ManyBody

variable {P : Type*} [NormedAddCommGroup P] [NormedSpace ℝ P]
variable {σ Particle : Type*} [Fintype σ] [Fintype Particle]
variable {d : ℕ}

/-- Derivatives commute with the finite component sum used in the joint density. -/
theorem D_fintype_sum {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F]
    (v : P) (f : σ → P → F) (p : P)
    (hf : ∀ s, DifferentiableAt ℝ (f s) p) :
    D v (fun x => ∑ s, f s x) p = ∑ s, D v (f s) p := by
  have h := D_sum v (Finset.univ) (f := f) (p := p) (fun s _ => hf s)
  simpa using h

/-- Derivative of the real part of a product, stated using the real-linear projection. -/
theorem D_re_mul (v : P) {f g : P → ℂ} (p : P)
    (hf : DifferentiableAt ℝ f p) (hg : DifferentiableAt ℝ g p) :
    D v (fun x => reCLM (f x * g x)) p =
      reCLM (D v f p * g p + f p * D v g p) := by
  calc
    D v (fun x => reCLM (f x * g x)) p = reCLM (D v (fun x => f x * g x) p) :=
      D_clm reCLM v (hf.mul hg)
    _ = reCLM (D v f p * g p + f p * D v g p) := by
      rw [D_mul v hf hg]

/-- The inverse-mass weighted Laplacian of the joint density, with
`Δₐ = ∑ₖ D_{eₐₖ} D_{eₐₖ}`. -/
noncomputable def jointMassLaplacian (κ : Particle → ℝ)
    (e : Particle → Fin (d + 1) → P) (ψ : σ → P → ℂ) (p : P) : ℝ :=
  ∑ a, ∑ k, κ a * D (e a k) (D (e a k) (cdens ψ)) p

/-- The gradient-form kinetic density on joint configuration space. -/
noncomputable def jointKineticG (hbar : ℝ) (κ : Particle → ℝ)
    (e : Particle → Fin (d + 1) → P) (ψ : σ → P → ℂ) (p : P) : ℝ :=
  ∑ a, ∑ k, (hbar ^ 2 / 2) * (κ a * ∑ s, normSq (D (e a k) (ψ s) p))

/-- The Laplacian-form kinetic density on joint configuration space. -/
noncomputable def jointKineticK (hbar : ℝ) (κ : Particle → ℝ)
    (e : Particle → Fin (d + 1) → P) (ψ : σ → P → ℂ) (p : P) : ℝ :=
  ∑ a, ∑ k, -(hbar ^ 2 / 2) * (κ a * ∑ s,
    (conj (ψ s p) * D (e a k) (D (e a k) (ψ s)) p).re)

/-- The second directional derivative of a many-component joint density. This is obtained by differentiating
`cdens`, rather than postulating a product-rule identity for the density. -/
theorem D_D_cdensity (v p : P) (ψ : σ → P → ℂ)
    (hψ : ∀ s, ContDiff ℝ 2 (ψ s)) :
    D v (D v (cdens ψ)) p =
      2 * ∑ s, (normSq (D v (ψ s) p) + (conj (ψ s p) * D v (D v (ψ s)) p).re) := by
  have hψ1 : ∀ s, Differentiable ℝ (ψ s) := fun s => (hψ s).differentiable two_ne_zero
  have hDv : ∀ s, Differentiable ℝ (D v (ψ s)) := fun s =>
    (contDiff_D (hψ s) (m := 1) (by norm_num) v).differentiable one_ne_zero
  have hρsum : cdens ψ = fun x => ∑ s, reCLM (conj (ψ s x) * ψ s x) := by
    funext x
    simp [cdens]
  have hfirst : D v (cdens ψ) = fun x =>
      2 * ∑ s, reCLM (conj (ψ s x) * D v (ψ s) x) := by
    funext x
    rw [hρsum]
    rw [D_fintype_sum v (fun s y => reCLM (conj (ψ s y) * ψ s y)) x fun s =>
      reCLM.differentiableAt.comp x ((differentiable_conj (hψ1 s) x).mul (hψ1 s x))]
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun s _ => ?_
    rw [D_re_mul v x (differentiable_conj (hψ1 s) x) (hψ1 s x), D_conj v (hψ1 s x)]
    change (conj (D v (ψ s) x) * ψ s x + conj (ψ s x) * D v (ψ s) x).re =
      2 * (conj (ψ s x) * D v (ψ s) x).re
    simp only [add_re, mul_re, conj_re, conj_im]
    ring
  have hterm : ∀ s, DifferentiableAt ℝ
      (fun x => reCLM (conj (ψ s x) * D v (ψ s) x)) p := fun s =>
    reCLM.differentiableAt.comp p
      ((differentiable_conj (hψ1 s) p).mul (hDv s p))
  rw [hfirst]
  rw [D_const_mul v _ (DifferentiableAt.fun_sum fun s _ => hterm s),
    D_fintype_sum v (fun s x => reCLM (conj (ψ s x) * D v (ψ s) x)) p hterm]
  congr 1
  refine Finset.sum_congr rfl fun s _ => ?_
  rw [D_re_mul v p (differentiable_conj (hψ1 s) p) (hDv s p), D_conj v (hψ1 s p)]
  change (conj (D v (ψ s) p) * D v (ψ s) p +
      conj (ψ s p) * D v (D v (ψ s)) p).re = _
  rw [normSq_apply]
  simp only [add_re, mul_re, conj_re, conj_im]
  ring

/-- **Joint inverse-mass kinetic identity.** For a smooth joint wavefunction, the difference of the
Laplacian-form and gradient-form kinetic densities is `−ℏ²/4` times the inverse-mass weighted
configuration-space Laplacian of its density. Here `κ a` can be chosen as `1 / mₐ`; taking
`Particle × Fin (d + 1)` as the directions gives the particle-wise Laplacian. -/
theorem jointKineticK_sub_jointKineticG (hbar : ℝ) (κ : Particle → ℝ)
    (e : Particle → Fin (d + 1) → P) (ψ : σ → P → ℂ) (p : P)
    (hψ : ∀ s, ContDiff ℝ 2 (ψ s)) :
    jointKineticK hbar κ e ψ p - jointKineticG hbar κ e ψ p =
      -(hbar ^ 2 / 4) * jointMassLaplacian κ e ψ p := by
  have hdir : ∀ a k,
      -(hbar ^ 2 / 2) * (κ a * ∑ s,
          (conj (ψ s p) * D (e a k) (D (e a k) (ψ s)) p).re)
        - (hbar ^ 2 / 2) * (κ a * ∑ s, normSq (D (e a k) (ψ s) p))
        = -(hbar ^ 2 / 4) *
          (κ a * D (e a k) (D (e a k) (cdens ψ)) p) := by
    intro a k
    rw [D_D_cdensity (e a k) p ψ hψ]
    rw [Finset.sum_add_distrib]
    ring
  unfold jointKineticK jointKineticG jointMassLaplacian
  rw [← Finset.sum_sub_distrib, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro a _
  rw [← Finset.sum_sub_distrib, Finset.mul_sum]
  exact Finset.sum_congr rfl fun k _ => hdir a k

end AimProofs.ManyBody
