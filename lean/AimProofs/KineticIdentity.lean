/- Copyright (C) 2026 Eric Brown -/
/-
The pointwise identity between the two kinetic energy densities and the Laplacian of the density.

Conventions as in CONVENTIONS.md of the AIM repository (atomic units, no vector potential, so that the
kinetic momentum is -i times the gradient):
  G(r) = (1/2) sum_i n_i |grad psi_i|^2,
  K(r) = -(1/2) sum_i n_i psi_i (laplacian psi_i)        (real orbitals),
  K(r) - G(r) = -(1/4) laplacian rho (r),   rho = sum_i n_i psi_i^2.

`Δ` is Mathlib's Laplacian on a finite-dimensional real inner product space and `gradient` is Mathlib's gradient.
-/
import Mathlib.Analysis.InnerProductSpace.Laplacian
import Mathlib.Analysis.Calculus.Gradient.Basic
import Mathlib.Analysis.Calculus.FDeriv.Pow

open scoped InnerProductSpace Laplacian Gradient

namespace AimProofs

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
variable {ι : Type*} [Fintype ι]

/-- The electron density of real orbitals `ψ i` with occupations `n i`. -/
def density (n : ι → ℝ) (ψ : ι → E → ℝ) : E → ℝ :=
  fun x => ∑ i, n i * ψ i x ^ 2

/-- The gradient form of the kinetic energy density. -/
noncomputable def kineticG (n : ι → ℝ) (ψ : ι → E → ℝ) (x : E) : ℝ :=
  (1 / 2) * ∑ i, n i * ‖∇ (ψ i) x‖ ^ 2

/-- The Laplacian form of the kinetic energy density. -/
noncomputable def kineticK (n : ι → ℝ) (ψ : ι → E → ℝ) (x : E) : ℝ :=
  -(1 / 2) * ∑ i, n i * (ψ i x * Δ (ψ i) x)

omit [FiniteDimensional ℝ E] in
/-- Second directional derivative of the square of a twice continuously differentiable function. -/
theorem iteratedFDeriv_two_sq {ψ : E → ℝ} {x : E} (hψ : ContDiffAt ℝ 2 ψ x) (v : E) :
    iteratedFDeriv ℝ 2 (fun y => ψ y ^ 2) x ![v, v]
      = 2 * ψ x * iteratedFDeriv ℝ 2 ψ x ![v, v] + 2 * (fderiv ℝ ψ x v) ^ 2 := by
  have hev : ∀ᶠ y in nhds x, DifferentiableAt ℝ ψ y := by
    filter_upwards [hψ.eventually (by simp)] with y hy
    exact hy.differentiableAt (by simp)
  have h1 : fderiv ℝ (fun y => ψ y ^ 2) =ᶠ[nhds x] fun y => (2 * ψ y) • fderiv ℝ ψ y := by
    filter_upwards [hev] with y hy
    rw [fderiv_fun_pow 2 hy]
    simp
  have hd : DifferentiableAt ℝ ψ x := hψ.differentiableAt (by simp)
  have hdd : DifferentiableAt ℝ (fderiv ℝ ψ) x :=
    (hψ.fderiv_right (m := 1) (by norm_num)).differentiableAt (by simp)
  rw [iteratedFDeriv_two_apply, iteratedFDeriv_two_apply, h1.fderiv_eq,
    fderiv_fun_smul (hd.const_mul 2) hdd, fderiv_const_mul hd]
  simp
  ring

/-- Product rule for the Laplacian of a square. -/
theorem laplacian_sq {ψ : E → ℝ} {x : E} (hψ : ContDiffAt ℝ 2 ψ x) :
    Δ (fun y => ψ y ^ 2) x = 2 * ψ x * Δ ψ x + 2 * ‖∇ ψ x‖ ^ 2 := by
  have hb := stdOrthonormalBasis ℝ E
  rw [InnerProductSpace.laplacian_eq_iteratedFDeriv_orthonormalBasis (fun y => ψ y ^ 2) hb,
    InnerProductSpace.laplacian_eq_iteratedFDeriv_orthonormalBasis ψ hb]
  simp only [iteratedFDeriv_two_sq hψ]
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum, ← hb.sum_sq_inner_right (∇ ψ x)]
  congr 2
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [real_inner_comm, inner_gradient_left]

/-- The Laplacian of the density of finitely many real orbitals. -/
theorem laplacian_density (n : ι → ℝ) (ψ : ι → E → ℝ) (x : E) (hψ : ∀ i, ContDiffAt ℝ 2 (ψ i) x) :
    Δ (density n ψ) x = ∑ i, n i * (2 * ψ i x * Δ (ψ i) x + 2 * ‖∇ (ψ i) x‖ ^ 2) := by
  have hterm : ∀ i, ContDiffAt ℝ 2 (n i • fun y => ψ i y ^ 2) x :=
    fun i => ((hψ i).pow 2).const_smul (n i)
  have hsum : ∀ s : Finset ι,
      ContDiffAt ℝ 2 (∑ i ∈ s, n i • fun y => ψ i y ^ 2) x ∧
      Δ (∑ i ∈ s, n i • fun y => ψ i y ^ 2) x
        = ∑ i ∈ s, n i * (2 * ψ i x * Δ (ψ i) x + 2 * ‖∇ (ψ i) x‖ ^ 2) := by
    intro s
    classical
    induction s using Finset.induction with
    | empty =>
      refine ⟨by rw [Finset.sum_empty]; exact contDiffAt_const (c := (0 : ℝ)), ?_⟩
      rw [Finset.sum_empty, Finset.sum_empty]
      exact congrFun InnerProductSpace.laplacian_const x
    | insert a s ha ih =>
      rw [Finset.sum_insert ha, Finset.sum_insert ha]
      refine ⟨(hterm a).add ih.1, ?_⟩
      rw [(hterm a).laplacian_add ih.1, ih.2, InnerProductSpace.laplacian_smul (n a) ((hψ a).pow 2),
        smul_eq_mul]
      congr 2
      exact laplacian_sq (hψ a)
  have hfun : density n ψ = ∑ i, n i • fun y => ψ i y ^ 2 := by
    funext y
    simp [density]
  rw [hfun]
  exact (hsum Finset.univ).2

/-- `K - G = -(1/4) Δρ` at every point where the real orbitals are twice continuously differentiable. -/
theorem kineticK_sub_kineticG (n : ι → ℝ) (ψ : ι → E → ℝ) (x : E) (hψ : ∀ i, ContDiffAt ℝ 2 (ψ i) x) :
    kineticK n ψ x - kineticG n ψ x = -(1 / 4) * Δ (density n ψ) x := by
  rw [laplacian_density n ψ x hψ]
  unfold kineticK kineticG
  rw [Finset.mul_sum, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib]
  exact Finset.sum_congr rfl fun i _ => by ring

/-- The same identity for one real orbital with unit occupation. -/
theorem kinetic_identity_one_orbital (ψ : E → ℝ) (x : E) (hψ : ContDiffAt ℝ 2 ψ x) :
    -(1 / 2) * (ψ x * Δ ψ x) - (1 / 2) * ‖∇ ψ x‖ ^ 2 = -(1 / 4) * Δ (fun y => ψ y ^ 2) x := by
  rw [laplacian_sq hψ]
  ring

end AimProofs
