/- Copyright (C) 2026 Eric Brown -/
/-
The cusp condition at a Coulomb centre for a spherically symmetric solution of the radial equation, under an
assumed bound on its first derivative.

Radial Schroedinger equation for angular momentum zero, atomic units, `V(r) = -Z/r + W(r)` with `W` bounded:
  -(1/2) (u'' + (2/r) u') + (-Z/r + W) u = E u   on (0, R).
If `u'` is bounded on (0, R) and `u(r) → u₀` as `r → 0+`, then `u'(r) → -Z u₀`.

This is not Kato's theorem: Kato's concerns every eigenfunction of a many-particle Coulomb Hamiltonian, through
spherical averages, and proves the regularity that is assumed here.

Register entries (`POSTULATES.md`): F3 (a solution is assumed), F1 (bounded derivative and limit assumed), C4 and
C6 (a clamped point charge `Z`).
-/
import Mathlib.Analysis.Calculus.LHopital
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow

open Filter Set
open scoped Topology

namespace AimProofs.Core

/-- **Cusp condition for a radial solution with bounded derivative.**

Hypotheses: `heq` is F3 with the clamped point charge `Z` (C4, C6); `_hu`, `hu'`, `hM`, `hW`, `h0` are F1; `hR` describes the interval.
Register: C4, C6, F1, F3. -/
theorem radial_cusp_of_bounded_derivative (Z E R M N u0 : ℝ) (hR : 0 < R) (W u u' u'' : ℝ → ℝ)
    (_hu : ∀ r ∈ Ioo 0 R, HasDerivAt u (u' r) r) (hu' : ∀ r ∈ Ioo 0 R, HasDerivAt u' (u'' r) r)
    (heq : ∀ r ∈ Ioo 0 R, -(1 / 2) * (u'' r + 2 / r * u' r) + (-Z / r + W r) * u r = E * u r)
    (hM : ∀ r ∈ Ioo 0 R, |u' r| ≤ M) (hW : ∀ r ∈ Ioo 0 R, |W r| ≤ N)
    (h0 : Tendsto u (𝓝[>] 0) (𝓝 u0)) : Tendsto u' (𝓝[>] 0) (𝓝 (-Z * u0)) := by
  have mem : ∀ᶠ r in 𝓝[>] (0 : ℝ), r ∈ Ioo 0 R := Ioo_mem_nhdsGT hR
  have id0 : Tendsto (fun r : ℝ => r) (𝓝[>] 0) (𝓝 0) := tendsto_nhdsWithin_of_tendsto_nhds tendsto_id
  have dh : ∀ r ∈ Ioo 0 R, HasDerivAt (fun s => s ^ 2 * u' s) (-(2 * Z * r * u r) + r ^ 2 * (2 * (W r - E) * u r)) r := by
    intro r hr
    have r0 : r ≠ 0 := hr.1.ne'
    refine ((hasDerivAt_pow 2 r).mul (hu' r hr)).congr_deriv ?_
    have e : u'' r = 2 * ((-Z / r + W r) * u r - E * u r) - 2 / r * u' r := by
      have := heq r hr
      linarith
    rw [e]
    field_simp
    ring
  have h0' : Tendsto (fun r => r ^ 2 * u' r) (𝓝[>] 0) (𝓝 0) := by
    have b : Tendsto (fun r : ℝ => r ^ 2 * M) (𝓝[>] 0) (𝓝 0) := by
      simpa using (id0.pow 2).mul_const M
    refine squeeze_zero_norm' ?_ b
    filter_upwards [mem] with r hr
    rw [norm_mul, Real.norm_of_nonneg (sq_nonneg r), Real.norm_eq_abs]
    exact mul_le_mul_of_nonneg_left (hM r hr) (sq_nonneg r)
  have g0 : Tendsto (fun r : ℝ => r ^ 2) (𝓝[>] 0) (𝓝 0) := by simpa using id0.pow 2
  have ratio : Tendsto (fun r => (-(2 * Z * r * u r) + r ^ 2 * (2 * (W r - E) * u r)) / (2 * r)) (𝓝[>] 0)
      (𝓝 (-Z * u0)) := by
    have small : Tendsto (fun r => r * (W r - E) * u r) (𝓝[>] 0) (𝓝 0) := by
      have a : Tendsto (fun r => r * (W r - E)) (𝓝[>] 0) (𝓝 0) := by
        have b : Tendsto (fun r : ℝ => r * (N + |E|)) (𝓝[>] 0) (𝓝 0) := by
          simpa using id0.mul_const (N + |E|)
        refine squeeze_zero_norm' ?_ b
        filter_upwards [mem] with r hr
        rw [norm_mul, Real.norm_of_nonneg hr.1.le, Real.norm_eq_abs]
        exact mul_le_mul_of_nonneg_left ((abs_sub _ _).trans (add_le_add (hW r hr) le_rfl)) hr.1.le
      simpa using a.mul h0
    have t := (h0.const_mul (-Z)).add small
    rw [add_zero] at t
    refine t.congr' ?_
    filter_upwards [mem] with r hr
    have r0 : r ≠ 0 := hr.1.ne'
    field_simp
  have lh : Tendsto (fun r => r ^ 2 * u' r / r ^ 2) (𝓝[>] 0) (𝓝 (-Z * u0)) := by
    refine HasDerivAt.lhopital_zero_nhdsGT (f' := fun r => -(2 * Z * r * u r) + r ^ 2 * (2 * (W r - E) * u r))
      (g' := fun r => 2 * r) ?_ ?_ ?_ h0' g0 ratio
    · filter_upwards [mem] with r hr
      exact dh r hr
    · filter_upwards [mem] with r hr
      exact (hasDerivAt_pow 2 r).congr_deriv (by simp)
    · filter_upwards [mem] with r hr
      exact mul_ne_zero two_ne_zero hr.1.ne'
  refine lh.congr' ?_
  filter_upwards [mem] with r hr
  have r0 : r ≠ 0 := hr.1.ne'
  field_simp

/-- The hydrogen 1s radial function satisfies the hypotheses, so they are not empty. -/
example : Tendsto (fun r : ℝ => -Real.exp (-r)) (𝓝[>] 0) (𝓝 (-1 * 1)) := by
  have d : ∀ r : ℝ, HasDerivAt (fun s => Real.exp (-s)) (-Real.exp (-r)) r := fun r =>
    (hasDerivAt_neg r).exp.congr_deriv (by ring)
  have d2 : ∀ r : ℝ, HasDerivAt (fun s => -Real.exp (-s)) (Real.exp (-r)) r := fun r =>
    (d r).neg.congr_deriv (by ring)
  refine radial_cusp_of_bounded_derivative 1 (-(1 / 2)) 1 1 0 1 one_pos (fun _ => 0)
    (fun s => Real.exp (-s)) (fun s => -Real.exp (-s)) (fun s => Real.exp (-s))
    (fun r _ => d r) (fun r _ => d2 r) (fun r hr => ?_) (fun r hr => ?_) (fun _ _ => by simp) ?_
  · have r0 : r ≠ 0 := hr.1.ne'
    field_simp
    ring
  · rw [abs_neg, abs_of_pos (Real.exp_pos _), Real.exp_le_one_iff]
    linarith [hr.1]
  · have : Tendsto (fun s : ℝ => Real.exp (-s)) (𝓝 0) (𝓝 (Real.exp (-0))) :=
      (Real.continuous_exp.comp continuous_neg).tendsto 0
    rw [neg_zero, Real.exp_zero] at this
    exact this.mono_left nhdsWithin_le_nhds

end AimProofs.Core
