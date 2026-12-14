/- Copyright (C) 2026 Eric Brown -/
/-
Relativistic AIM surface properties on curved F4 domains (C1, E2, E6, F1, F4).

1. Normal osmotic/diffusive flux `-D_osm (∇J0 · n)` vanishes pointwise and as an F4 surface integral
   on the relativistic AIM surface (`∇J0 · n = 0`, E2).
2. For any C² magnetization field `M : Fin 3 → (Fin 3 → ℝ) → ℝ`, `div (curl M) = 0` pointwise, so on
   any F4 curved Gauss domain `surfFlux (curl M) = volInt (div (curl M)) = 0` — circulating Gordon
   magnetization current `∇ × M` can cross the AIM surface locally while contributing zero net charge
   leak from every closed AIM basin.
-/
import Mathlib.Analysis.Calculus.FDeriv.Symmetric
import AimProofs.AimCurvedGauss

open scoped InnerProductSpace Gradient

namespace AimProofs.Aim

section Osmotic

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

/-- Normal osmotic/diffusive flux density `-D_osm (∇J0 · n)` at boundary point `x`. -/
noncomputable def osmoticFluxDensity (D_osm : ℝ) (J0 : E → ℝ) (n : E → E) (x : E) : ℝ :=
  -D_osm * inner ℝ (∇ J0 x) (n x)

/-- **Relativistic AIM osmotic flux vanishing**: on any boundary point satisfying the E2 AIM surface
condition `∇J0 · n = 0`, the osmotic normal flux vanishes identically. -/
theorem aim_osmotic_flux_zero (Ω : CurvedGaussDomain E) (D_osm : ℝ) (J0 : E → ℝ)
    (haim : AimSurface Ω J0) :
    ∀ x ∈ Ω.bdry, osmoticFluxDensity D_osm J0 Ω.normal x = 0 := by
  intro x hx
  unfold osmoticFluxDensity
  rw [haim x hx, mul_zero]

/-- On an F4 curved domain bounded by the E2 AIM surface of `J0`, the surface flux of `-D_osm ∇J0` vanishes. -/
theorem aim_osmotic_surfFlux_zero (Ω : CurvedGaussDomain E) (D_osm : ℝ) (J0 : E → ℝ)
    (haim : AimSurface Ω J0) :
    Ω.surfFlux (fun x => (-D_osm) • ∇ J0 x) = 0 := by
  refine Ω.surfFlux_eq_zero_of_normal _ fun x hx => ?_
  rw [inner_smul_left, real_inner_comm]
  have h0 := haim x hx
  rw [real_inner_comm] at h0
  rw [h0, mul_zero]

end Osmotic

section Magnetization

open AimProofs.Core

/-- 3D curl of a vector field `M : Fin 3 → (Fin 3 → ℝ) → ℝ`. -/
noncomputable def curl3 (M : Fin 3 → (Fin 3 → ℝ) → ℝ) : Fin 3 → (Fin 3 → ℝ) → ℝ :=
  ![fun x => pd 1 (M 2) x - pd 2 (M 1) x,
    fun x => pd 2 (M 0) x - pd 0 (M 2) x,
    fun x => pd 0 (M 1) x - pd 1 (M 0) x]

/-- 3D divergence of a vector field `V : Fin 3 → (Fin 3 → ℝ) → ℝ`. -/
noncomputable def div3 (V : Fin 3 → (Fin 3 → ℝ) → ℝ) (x : Fin 3 → ℝ) : ℝ :=
  ∑ i : Fin 3, pd i (V i) x

theorem contDiff_curl3 {M : Fin 3 → (Fin 3 → ℝ) → ℝ} (hM : ∀ i, ContDiff ℝ 2 (M i)) :
    ContDiff ℝ 1 (fun x : Pt 2 => fun i => curl3 M i x) := by
  refine contDiff_pi.2 fun i => ?_
  have hd : ∀ (k j : Fin 3), ContDiff ℝ 1 (pd k (M j)) :=
    fun k j => contDiff_pd (m := 1) (hM j) (by norm_num) k
  fin_cases i
  · exact (hd 1 2).sub (hd 2 1)
  · exact (hd 2 0).sub (hd 0 2)
  · exact (hd 0 1).sub (hd 1 0)

/-- **Pointwise solenoidality of Gordon magnetization current**: for any `C²` magnetization vector field
`M : Fin 3 → (Fin 3 → ℝ) → ℝ`, `div (curl M) = 0` everywhere. -/
theorem div3_curl3_eq_zero {M : Fin 3 → (Fin 3 → ℝ) → ℝ} (hM : ∀ i, ContDiff ℝ 2 (M i))
    (x : Fin 3 → ℝ) :
    div3 (curl3 M) x = 0 := by
  have hd : ∀ (k j : Fin 3), DifferentiableAt ℝ (pd k (M j)) x :=
    fun k j => (contDiff_pd (m := 1) (hM j) (by norm_num) k).differentiable one_ne_zero x
  have hcomm : ∀ (a b j : Fin 3), pd a (pd b (M j)) x = pd b (pd a (M j)) x := by
    intro a b j
    have h2 : ContDiffAt ℝ 2 (M j) x := (hM j).contDiffAt
    have hdd : DifferentiableAt ℝ (fderiv ℝ (M j)) x :=
      (h2.fderiv_right (m := 1) (by norm_num)).differentiableAt (by norm_num)
    have hpd : ∀ u v : Fin 3, pd u (pd v (M j)) x
        = fderiv ℝ (fderiv ℝ (M j)) x (Pi.single u 1) (Pi.single v 1) := by
      intro u v
      unfold pd
      rw [fderiv_clm_apply hdd (differentiableAt_const _)]
      simp
    rw [hpd a b, hpd b a]
    exact (h2.isSymmSndFDerivAt (by simp)).eq _ _
  unfold div3 curl3
  rw [Fin.sum_univ_three]
  simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val]
  rw [pd_sub (hd 1 2) (hd 2 1), pd_sub (hd 2 0) (hd 0 2), pd_sub (hd 0 1) (hd 1 0),
    hcomm 0 1 2, hcomm 1 2 0, hcomm 2 0 1]
  ring

/-- **Zero net charge leak from Gordon magnetization current**: on any F4 curved Gauss domain `Ω`,
`surfFlux (curl M) = volInt (div (curl M)) = 0` for any `C²` magnetization field `M`. -/
theorem aim_magnetization_curl_closed_flux_zero (Ω : CurvedGaussCoord 2)
    {M : Fin 3 → (Fin 3 → ℝ) → ℝ} (hM : ∀ i, ContDiff ℝ 2 (M i)) :
    Ω.surfFlux (fun x i => curl3 M i x) = 0 := by
  have hdiv : coordDiv (fun x i => curl3 M i x) = fun _ => 0 := by
    funext x
    exact div3_curl3_eq_zero hM x
  rw [← Ω.gauss_div (fun x i => curl3 M i x) (contDiff_curl3 hM), hdiv]
  have h0 := Ω.volInt_smul 0 (fun _ => 0)
  simpa using h0

end Magnetization

end AimProofs.Aim
