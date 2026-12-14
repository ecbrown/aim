/- Copyright (C) 2026 Eric Brown -/
/-
Multiorbital N-spinor conditional Fubini-Study quantum metric and Berry curvature (B1, C1, E8, F1).

Formalizes the conditional quantum geometric tensor
  `Q_{ij} = K_{ij} / J0 - conj(Π_i) * Π_j / J0²` (for `J0 > 0`),
the conditional Fubini-Study metric `g(v, v) = Re (∑ i j, v_i Q_{ij} v_j)`, and the Berry curvature
`Ω_{ij} = -2 Im Q_{ij}` (E8). Proves:
1. Positive semidefiniteness `g(v, v) ≥ 0` via the conditional covariant derivative norm identity
   `J0 * ∑_p ‖D_v ψ_p - (Π_v / J0) ψ_p‖² = J0² g(v, v)`.
2. Exact multiorbital Berry curvature curl identity `Ω_{ij} = -(∂_i A_j - ∂_j A_i)` from `C²` spinors,
   where `Π_i = (1/2) ∂_i J0 + i J0 A_i`.
-/
import Mathlib.Analysis.Calculus.FDeriv.Symmetric
import AimProofs.CoreCalculus

open Complex ComplexConjugate Filter
open scoped Topology

namespace AimProofs.Aim

section PointwiseMetric

variable {ι s : Type*} [Fintype ι] [Fintype s]

/-- Spinor inner product `⟨u, w⟩ = ∑ α, conj (u α) * w α`. -/
def spinorInner (u w : s → ℂ) : ℂ :=
  ∑ α, conj (u α) * w α

/-- Multiorbital spinor probability density `J0 = ∑ p, ∑ α, |ψ_p α|²`. -/
def spinorJ0 (ψ : ι → s → ℂ) : ℝ :=
  ∑ p, ∑ α, Complex.normSq (ψ p α)

/-- Multiorbital orbital-current contraction `Π_i = ∑ p, ⟨ψ_p, D_i ψ_p⟩`. -/
def spinorPi (ψ Dψ : ι → s → ℂ) : ℂ :=
  ∑ p, spinorInner (ψ p) (Dψ p)

/-- Multiorbital kinetic contraction `K_{ij} = ∑ p, ⟨D_i ψ_p, D_j ψ_p⟩`. -/
def spinorK (Dψ1 Dψ2 : ι → s → ℂ) : ℂ :=
  ∑ p, spinorInner (Dψ1 p) (Dψ2 p)

/-- Multiorbital conditional quantum geometric tensor `Q_{ij} = K_{ij} / J0 - conj(Π_i) Π_j / J0²`. -/
noncomputable def quantumGeometricTensor {d : ℕ} (ψ : ι → s → ℂ) (Dψ : Fin d → ι → s → ℂ)
    (i j : Fin d) : ℂ :=
  spinorK (Dψ i) (Dψ j) / (spinorJ0 ψ : ℂ)
    - conj (spinorPi ψ (Dψ i)) * spinorPi ψ (Dψ j) / ((spinorJ0 ψ : ℂ) ^ 2)

/-- E8: conditional Fubini-Study quantum metric quadratic form `g(v, v) = Re (∑ i j, v_i Q_{ij} v_j)`. -/
noncomputable def quantumMetricForm {d : ℕ} (ψ : ι → s → ℂ) (Dψ : Fin d → ι → s → ℂ)
    (v : Fin d → ℝ) : ℝ :=
  (∑ i, ∑ j, (v i : ℂ) * quantumGeometricTensor ψ Dψ i j * (v j : ℂ)).re

/-- E8: conditional Berry curvature `Ω_{ij} = -2 Im Q_{ij}`. -/
noncomputable def berryCurvature {d : ℕ} (ψ : ι → s → ℂ) (Dψ : Fin d → ι → s → ℂ)
    (i j : Fin d) : ℝ :=
  -2 * (quantumGeometricTensor ψ Dψ i j).im

theorem spinorInner_conj_symm (u w : s → ℂ) :
    spinorInner w u = conj (spinorInner u w) := by
  unfold spinorInner
  rw [map_sum]
  refine Finset.sum_congr rfl fun α _ => ?_
  rw [map_mul, RingHomCompTriple.comp_apply, RingHom.id_apply, mul_comm]

theorem spinorJ0_nonneg (ψ : ι → s → ℂ) : 0 ≤ spinorJ0 ψ := by
  unfold spinorJ0
  exact Finset.sum_nonneg fun _ _ => Finset.sum_nonneg fun _ _ => Complex.normSq_nonneg _

/-- **Positive semidefiniteness of the conditional Fubini-Study metric (E8)**:
for any `J0 > 0` and any real tangent vector `v`, `0 ≤ g(v, v)`. -/
theorem quantumMetric_nonneg {d : ℕ} (ψ : ι → s → ℂ) (Dψ : Fin d → ι → s → ℂ)
    (hJ0 : 0 < spinorJ0 ψ) (v : Fin d → ℝ) :
    0 ≤ quantumMetricForm ψ Dψ v := by
  let J0 : ℝ := spinorJ0 ψ
  have hJ0_ne : (J0 : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr (ne_of_gt hJ0)
  let Dv : ι → s → ℂ := fun p α => ∑ i, (v i : ℂ) * Dψ i p α
  let Piv : ℂ := spinorPi ψ Dv
  let lam : ℂ := Piv / (J0 : ℂ)
  have hK_bilin : ∑ i, ∑ j, (v i : ℂ) * spinorK (Dψ i) (Dψ j) * (v j : ℂ) = spinorK Dv Dv := by
    unfold spinorK spinorInner
    have hL : ∀ p α, conj (Dv p α) * Dv p α
        = ∑ i, ∑ j, (v i : ℂ) * (conj (Dψ i p α) * Dψ j p α) * (v j : ℂ) := by
      intro p α
      dsimp only [Dv]
      rw [map_sum, Finset.sum_mul]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun j _ => ?_
      rw [map_mul, Complex.conj_ofReal]
      ring
    simp_rw [hL]
    have h1 : (∑ i, ∑ j, (v i : ℂ) * (∑ p, ∑ α, conj (Dψ i p α) * Dψ j p α) * (v j : ℂ))
        = ∑ i, ∑ j, ∑ p, ∑ α, (v i : ℂ) * (conj (Dψ i p α) * Dψ j p α) * (v j : ℂ) := by
      refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
      rw [Finset.mul_sum, Finset.sum_mul]
      refine Finset.sum_congr rfl fun p _ => ?_
      rw [Finset.mul_sum, Finset.sum_mul]
    rw [h1]
    calc
      ∑ i, ∑ j, ∑ p, ∑ α, (v i : ℂ) * (conj (Dψ i p α) * Dψ j p α) * (v j : ℂ)
        = ∑ i, ∑ p, ∑ j, ∑ α, (v i : ℂ) * (conj (Dψ i p α) * Dψ j p α) * (v j : ℂ) :=
            Finset.sum_congr rfl fun i _ => Finset.sum_comm
      _ = ∑ p, ∑ i, ∑ j, ∑ α, (v i : ℂ) * (conj (Dψ i p α) * Dψ j p α) * (v j : ℂ) :=
            Finset.sum_comm
      _ = ∑ p, ∑ i, ∑ α, ∑ j, (v i : ℂ) * (conj (Dψ i p α) * Dψ j p α) * (v j : ℂ) :=
            Finset.sum_congr rfl fun p _ => Finset.sum_congr rfl fun i _ => Finset.sum_comm
      _ = ∑ p, ∑ α, ∑ i, ∑ j, (v i : ℂ) * (conj (Dψ i p α) * Dψ j p α) * (v j : ℂ) :=
            Finset.sum_congr rfl fun p _ => Finset.sum_comm
  have hPi_lin : ∑ i, (v i : ℂ) * spinorPi ψ (Dψ i) = Piv := by
    unfold Piv spinorPi spinorInner
    simp only [Dv, Finset.mul_sum]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun p _ => ?_
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun α _ => ?_
    refine Finset.sum_congr rfl fun i _ => ?_
    ring
  have hPi_conj : ∑ i, (v i : ℂ) * conj (spinorPi ψ (Dψ i)) = conj Piv := by
    rw [← hPi_lin, map_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [map_mul, Complex.conj_ofReal]
  have hQ_eq : (∑ i, ∑ j, (v i : ℂ) * quantumGeometricTensor ψ Dψ i j * (v j : ℂ))
      = spinorK Dv Dv / (J0 : ℂ) - conj Piv * Piv / ((J0 : ℂ) ^ 2) := by
    have hsplit : ∀ i j, (v i : ℂ) * quantumGeometricTensor ψ Dψ i j * (v j : ℂ)
        = ((v i : ℂ) * spinorK (Dψ i) (Dψ j) * (v j : ℂ)) / (J0 : ℂ)
          - (((v i : ℂ) * conj (spinorPi ψ (Dψ i))) * ((v j : ℂ) * spinorPi ψ (Dψ j))) / ((J0 : ℂ) ^ 2) := by
      intro i j
      unfold quantumGeometricTensor
      change (v i : ℂ) * (spinorK (Dψ i) (Dψ j) / (J0 : ℂ)
          - conj (spinorPi ψ (Dψ i)) * spinorPi ψ (Dψ j) / ((J0 : ℂ) ^ 2)) * (v j : ℂ) = _
      ring
    simp_rw [hsplit, Finset.sum_sub_distrib, ← Finset.sum_div, hK_bilin]
    congr 1
    have hprod : ∑ i, ∑ j, ((v i : ℂ) * conj (spinorPi ψ (Dψ i))) * ((v j : ℂ) * spinorPi ψ (Dψ j))
        = (∑ i, (v i : ℂ) * conj (spinorPi ψ (Dψ i))) * (∑ j, (v j : ℂ) * spinorPi ψ (Dψ j)) := by
      rw [Finset.sum_mul]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [← Finset.mul_sum]
    rw [hprod, hPi_conj, hPi_lin]
  have hproj_nonneg : 0 ≤ ∑ p, ∑ α, Complex.normSq (Dv p α - lam * ψ p α) :=
    Finset.sum_nonneg fun _ _ => Finset.sum_nonneg fun _ _ => Complex.normSq_nonneg _
  have hexp : ∑ p, ∑ α, Complex.normSq (Dv p α - lam * ψ p α)
      = (spinorK Dv Dv).re - Complex.normSq Piv / J0 := by
    have hpt : ∀ p α, Complex.normSq (Dv p α - lam * ψ p α)
        = Complex.normSq (Dv p α)
          - 2 * (conj lam * (conj (ψ p α) * Dv p α)).re
          + Complex.normSq lam * Complex.normSq (ψ p α) := by
      intro p α
      have hsq : ∀ z : ℂ, Complex.normSq z = (conj z * z).re := fun z => by
        simp [Complex.normSq_apply, Complex.mul_re]
      rw [hsq, hsq (Dv p α), hsq lam, hsq (ψ p α)]
      have hre : conj (Dv p α - lam * ψ p α) * (Dv p α - lam * ψ p α)
          = conj (Dv p α) * Dv p α
            - (conj lam * (conj (ψ p α) * Dv p α) + conj (conj lam * (conj (ψ p α) * Dv p α)))
            + (conj lam * lam) * (conj (ψ p α) * ψ p α) := by
        simp only [map_sub, map_mul, RingHomCompTriple.comp_apply, RingHom.id_apply]
        ring
      rw [hre, Complex.add_re, Complex.sub_re, Complex.add_re, Complex.conj_re]
      have him_mul : ((conj lam * lam) * (conj (ψ p α) * ψ p α)).re
          = (conj lam * lam).re * (conj (ψ p α) * ψ p α).re := by
        simp only [Complex.mul_re, Complex.mul_im, Complex.conj_re, Complex.conj_im]
        ring
      rw [him_mul]
      ring
    simp_rw [hpt, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum]
    have hK_re : (∑ p, ∑ α, Complex.normSq (Dv p α)) = (spinorK Dv Dv).re := by
      unfold spinorK spinorInner
      rw [Complex.re_sum]
      refine Finset.sum_congr rfl fun p _ => ?_
      rw [Complex.re_sum]
      refine Finset.sum_congr rfl fun α _ => ?_
      simp [Complex.normSq_apply, Complex.mul_re]
    have hPi_re : (∑ p, ∑ α, (conj lam * (conj (ψ p α) * Dv p α)).re)
        = (conj lam * Piv).re := by
      unfold Piv spinorPi spinorInner
      simp_rw [← Complex.re_sum, ← Finset.mul_sum]
    have hJ_sum : (∑ p, ∑ α, Complex.normSq (ψ p α)) = J0 := rfl
    rw [hK_re, hPi_re, hJ_sum]
    have hlam1 : (conj lam * Piv).re = Complex.normSq Piv / J0 := by
      dsimp only [lam]
      rw [map_div₀, Complex.conj_ofReal, div_mul_eq_mul_div, Complex.div_ofReal_re]
      congr 1
      simp [Complex.normSq_apply, Complex.mul_re]
    have hlam2 : Complex.normSq lam * J0 = Complex.normSq Piv / J0 := by
      dsimp only [lam]
      rw [Complex.normSq_div, Complex.normSq_ofReal]
      have hne : J0 ≠ 0 := ne_of_gt hJ0
      field_simp [hne]
    rw [hlam1, hlam2]
    ring
  have hident : J0 * quantumMetricForm ψ Dψ v = (spinorK Dv Dv).re - Complex.normSq Piv / J0 := by
    unfold quantumMetricForm
    rw [hQ_eq, Complex.sub_re]
    have h1 : (spinorK Dv Dv / (J0 : ℂ)).re = (spinorK Dv Dv).re / J0 := by
      simp [Complex.div_ofReal_re]
    have h2 : (conj Piv * Piv / ((J0 : ℂ) ^ 2)).re = Complex.normSq Piv / J0 ^ 2 := by
      rw [← Complex.ofReal_pow, Complex.div_ofReal_re]
      congr 1
      simp [Complex.normSq_apply, Complex.mul_re]
    rw [h1, h2]
    have hne : J0 ≠ 0 := ne_of_gt hJ0
    field_simp [hne]
  have hnonneg : 0 ≤ J0 * quantumMetricForm ψ Dψ v := by
    rw [hident, ← hexp]
    exact hproj_nonneg
  exact nonneg_of_mul_nonneg_right hnonneg hJ0

end PointwiseMetric

section BerryCurvature

open AimProofs.Core

/-- Algebraic core of the multiorbital Berry curvature curl identity:
when `Π_i = (1/2) dJ0_i + i J0 A_i` and `2 Im K_{ij} = dJ0_i A_j + J0 dA_{ij} - dJ0_j A_i - J0 dA_{ji}`,
`-2 Im (K_{ij} / J0 - conj(Π_i) Π_j / J0²) = -(dA_{ij} - dA_{ji})`. -/
theorem berry_curvature_eq_neg_curl_alg {J0 dJ0_i dJ0_j A_i A_j dA_ij dA_ji : ℝ}
    (hJ0 : J0 ≠ 0) (K_ij Pi_i Pi_j : ℂ)
    (hPi_i : Pi_i = ((1 / 2 : ℝ) * dJ0_i : ℂ) + Complex.I * (J0 : ℂ) * (A_i : ℂ))
    (hPi_j : Pi_j = ((1 / 2 : ℝ) * dJ0_j : ℂ) + Complex.I * (J0 : ℂ) * (A_j : ℂ))
    (hK : 2 * K_ij.im = dJ0_i * A_j + J0 * dA_ij - dJ0_j * A_i - J0 * dA_ji) :
    -2 * (K_ij / (J0 : ℂ) - conj Pi_i * Pi_j / ((J0 : ℂ) ^ 2)).im = -(dA_ij - dA_ji) := by
  have h1 : (K_ij / (J0 : ℂ)).im = K_ij.im / J0 := by
    rw [Complex.div_ofReal_im]
  have h2 : (conj Pi_i * Pi_j / ((J0 : ℂ) ^ 2)).im = (conj Pi_i * Pi_j).im / J0 ^ 2 := by
    rw [← Complex.ofReal_pow, Complex.div_ofReal_im]
  have h3 : (conj Pi_i * Pi_j).im = (J0 / 2) * (dJ0_i * A_j - dJ0_j * A_i) := by
    rw [hPi_i, hPi_j]
    simp [Complex.conj_ofReal, Complex.conj_I]
    ring
  rw [Complex.sub_im, h1, h2, h3]
  field_simp [hJ0]
  linear_combination -hK

/-- **Multiorbital Berry curvature curl theorem (E8)**: for `C²` spinors `ψ_p` with `J0(x) > 0`,
setting `D_i ψ_p = ∂_i ψ_p`, `Π_i = ∑_p ⟨ψ_p, ∂_i ψ_p⟩`, and `A_i = Im(Π_i) / J0`,
the conditional Berry curvature satisfies `-2 Im Q_{ij}(x) = -(∂_i A_j(x) - ∂_j A_i(x))`. -/
theorem berry_curvature_eq_neg_curl {ι s : Type*} [Fintype ι] [Fintype s] {d : ℕ}
    (ψ : ι → Pt d → s → ℂ) (x : Pt d) (hψ : ∀ p, ContDiffAt ℝ 2 (ψ p) x)
    (hJ0 : 0 < spinorJ0 (fun p => ψ p x)) (i j : Fin d.succ) :
    let Dψ : Fin d.succ → ι → Pt d → s → ℂ := fun k p y => pd k (ψ p) y
    let J0 : Pt d → ℝ := fun y => spinorJ0 (fun p => ψ p y)
    let PiVec : Fin d.succ → Pt d → ℂ := fun k y => spinorPi (fun p => ψ p y) (fun p => Dψ k p y)
    let A : Fin d.succ → Pt d → ℝ := fun k y => (PiVec k y).im / J0 y
    berryCurvature (fun p => ψ p x) (fun k p => Dψ k p x) i j
      = -(pd i (A j) x - pd j (A i) x) := by
  intro Dψ J0 PiVec A
  have hJ0_ne : J0 x ≠ 0 := ne_of_gt hJ0
  have hψ_C1_ev : ∀ p, ∀ᶠ y in 𝓝 x, DifferentiableAt ℝ (ψ p) y := fun p =>
    ((hψ p).eventually (by norm_num)).mono fun y hy => hy.differentiableAt (by norm_num)
  have hcomp_C2 : ∀ p α, ContDiffAt ℝ 2 (fun y => ψ p y α) x := fun p α =>
    (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : s => ℂ) α).contDiff.contDiffAt.comp x (hψ p)
  have hcomp_d1 : ∀ p α, ∀ᶠ y in 𝓝 x, DifferentiableAt ℝ (fun z => ψ p z α) y := fun p α =>
    ((hcomp_C2 p α).eventually (by norm_num)).mono fun y hy => hy.differentiableAt (by norm_num)
  have hpd_comm : ∀ p α (a b : Fin d.succ),
      pd a (fun y => pd b (fun z => ψ p z α) y) x = pd b (fun y => pd a (fun z => ψ p z α) y) x := by
    intro p α a b
    have hdd : DifferentiableAt ℝ (fderiv ℝ (fun z => ψ p z α)) x :=
      ((hcomp_C2 p α).fderiv_right (m := 1) (by norm_num)).differentiableAt (by norm_num)
    have hpd_eq : ∀ u v : Fin d.succ, pd u (fun y => pd v (fun z => ψ p z α) y) x
        = fderiv ℝ (fderiv ℝ (fun z => ψ p z α)) x (Pi.single u 1) (Pi.single v 1) := by
      intro u v
      unfold pd
      rw [fderiv_clm_apply hdd (differentiableAt_const _)]
      simp
    rw [hpd_eq a b, hpd_eq b a]
    exact ((hcomp_C2 p α).isSymmSndFDerivAt (by simp)).eq _ _
  have hpd_psi_comp : ∀ p (k : Fin d.succ) α,
      (fun y => Dψ k p y α) =ᶠ[𝓝 x] fun y => pd k (fun z => ψ p z α) y := by
    intro p k α
    filter_upwards [hψ_C1_ev p] with y hy
    dsimp only [Dψ]
    unfold pd
    have hL : (fun z => ψ p z α)
        = (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : s => ℂ) α) ∘ (ψ p) := rfl
    rw [hL, ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : s => ℂ) α).hasFDerivAt.comp y
      hy.hasFDerivAt).fderiv]
    rfl
  have hcomp_pd_d1 : ∀ p α k, DifferentiableAt ℝ (fun y => pd k (fun z => ψ p z α) y) x :=
    fun p α k => (contDiffAt_pd (m := 1) (hcomp_C2 p α) (by norm_num) k).differentiableAt (by simp)
  have hcomp_pd_ev : ∀ p α k, ∀ᶠ y in 𝓝 x, DifferentiableAt ℝ (fun z => pd k (fun w => ψ p w α) z) y :=
    fun p α k => ((contDiffAt_pd (m := 1) (hcomp_C2 p α) (by norm_num) k).eventually (by simp)).mono
      fun y hy => hy.differentiableAt (by simp)
  have hPi_eq_sum : ∀ k, PiVec k =ᶠ[𝓝 x]
      fun y => ∑ p, ∑ α, conj (ψ p y α) * pd k (fun z => ψ p z α) y := by
    intro k
    have hall : ∀ᶠ y in 𝓝 x, ∀ p α, Dψ k p y α = pd k (fun z => ψ p z α) y :=
      eventually_all.2 fun p => eventually_all.2 fun α => hpd_psi_comp p k α
    filter_upwards [hall] with y hy
    dsimp only [PiVec, spinorPi, spinorInner]
    refine Finset.sum_congr rfl fun p _ => Finset.sum_congr rfl fun α _ => ?_
    rw [hy p α]
  have hPi_diff : ∀ k, DifferentiableAt ℝ (PiVec k) x := by
    intro k
    refine DifferentiableAt.congr_of_eventuallyEq ?_ (hPi_eq_sum k)
    refine DifferentiableAt.fun_sum fun p _ => DifferentiableAt.fun_sum fun α _ => ?_
    exact (differentiableAt_conj' ((hcomp_C2 p α).differentiableAt (by simp))).mul (hcomp_pd_d1 p α k)
  have hJ0_diff : DifferentiableAt ℝ J0 x := by
    refine DifferentiableAt.fun_sum fun p _ => DifferentiableAt.fun_sum fun α _ => ?_
    have hsq : (fun y => Complex.normSq (ψ p y α))
        = fun y => (ψ p y α).re * (ψ p y α).re + (ψ p y α).im * (ψ p y α).im := by
      funext y; exact Complex.normSq_apply _
    rw [hsq]
    have hr : DifferentiableAt ℝ (fun y => (ψ p y α).re) x :=
      reCLM.differentiableAt.comp x ((hcomp_C2 p α).differentiableAt (by simp))
    have hi : DifferentiableAt ℝ (fun y => (ψ p y α).im) x :=
      imCLM.differentiableAt.comp x ((hcomp_C2 p α).differentiableAt (by simp))
    exact (hr.mul hr).add (hi.mul hi)
  have hA_diff : ∀ k, DifferentiableAt ℝ (A k) x := by
    intro k
    have hIm : DifferentiableAt ℝ (fun y => (PiVec k y).im) x :=
      imCLM.differentiableAt.comp x (hPi_diff k)
    exact hIm.mul (hJ0_diff.inv hJ0_ne)
  have hpd_J0 : ∀ k, pd k J0 x = 2 * (PiVec k x).re := by
    intro k
    have hnorm : ∀ p α, DifferentiableAt ℝ (fun y => Complex.normSq (ψ p y α)) x := by
      intro p α
      have hsq : (fun y => Complex.normSq (ψ p y α))
          = fun y => (ψ p y α).re * (ψ p y α).re + (ψ p y α).im * (ψ p y α).im := by
        funext y; exact Complex.normSq_apply _
      rw [hsq]
      have hr : DifferentiableAt ℝ (fun y => (ψ p y α).re) x :=
        reCLM.differentiableAt.comp x ((hcomp_C2 p α).differentiableAt (by simp))
      have hi : DifferentiableAt ℝ (fun y => (ψ p y α).im) x :=
        imCLM.differentiableAt.comp x ((hcomp_C2 p α).differentiableAt (by simp))
      exact (hr.mul hr).add (hi.mul hi)
    have hsum1 : pd k J0 x = ∑ p, pd k (fun y => ∑ α, Complex.normSq (ψ p y α)) x := by
      dsimp only [J0, spinorJ0]
      exact pd_sum Finset.univ (fun p _ => DifferentiableAt.fun_sum fun α _ => hnorm p α) k
    rw [hsum1]
    have hsum2 : ∀ p, pd k (fun y => ∑ α, Complex.normSq (ψ p y α)) x
        = ∑ α, pd k (fun y => Complex.normSq (ψ p y α)) x :=
      fun p => pd_sum Finset.univ (fun α _ => hnorm p α) k
    simp_rw [hsum2]
    have hPi_re : (PiVec k x).re = ∑ p, ∑ α, (conj (ψ p x α) * pd k (fun z => ψ p z α) x).re := by
      rw [hPi_eq_sum k |>.self_of_nhds, Complex.re_sum]
      refine Finset.sum_congr rfl fun p _ => ?_
      rw [Complex.re_sum]
    rw [hPi_re, Finset.mul_sum]
    refine Finset.sum_congr rfl fun p _ => ?_
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun α _ => ?_
    rw [pd_normSq ((hcomp_C2 p α).differentiableAt (by simp)) k]
  have hPi_form : ∀ k, PiVec k x = ((1 / 2 : ℝ) * pd k J0 x : ℂ) + Complex.I * (J0 x : ℂ) * (A k x : ℂ) := by
    intro k
    have hre : (PiVec k x).re = (1 / 2 : ℝ) * pd k J0 x := by rw [hpd_J0 k]; ring
    have him : (PiVec k x).im = J0 x * A k x := by
      dsimp only [A]
      field_simp [hJ0_ne]
    apply Complex.ext
    · simp [hre]
    · simp [him]
  have hpd_Pi_im : ∀ a b, pd a (fun y => (PiVec b y).im) x
      = ∑ p, ∑ α, (conj (pd a (fun z => ψ p z α) x) * pd b (fun z => ψ p z α) x
          + conj (ψ p x α) * pd a (fun y => pd b (fun z => ψ p z α) y) x).im := by
    intro a b
    have heq_im : (fun y => (PiVec b y).im) =ᶠ[𝓝 x]
        fun y => ∑ p, ∑ α, (conj (ψ p y α) * pd b (fun z => ψ p z α) y).im := by
      filter_upwards [hPi_eq_sum b] with y hy
      rw [hy, Complex.im_sum]
      refine Finset.sum_congr rfl fun p _ => ?_
      rw [Complex.im_sum]
    rw [pd_congr heq_im a]
    have hterm_d : ∀ p α, DifferentiableAt ℝ (fun y => (conj (ψ p y α) * pd b (fun z => ψ p z α) y).im) x := by
      intro p α
      exact imCLM.differentiableAt.comp x
        ((differentiableAt_conj' ((hcomp_C2 p α).differentiableAt (by simp))).mul (hcomp_pd_d1 p α b))
    rw [pd_sum Finset.univ (fun p _ => DifferentiableAt.fun_sum fun α _ => hterm_d p α) a]
    refine Finset.sum_congr rfl fun p _ => ?_
    rw [pd_sum Finset.univ (fun α _ => hterm_d p α) a]
    refine Finset.sum_congr rfl fun α _ => ?_
    have hmul_d : DifferentiableAt ℝ (fun y => conj (ψ p y α) * pd b (fun z => ψ p z α) y) x :=
      (differentiableAt_conj' ((hcomp_C2 p α).differentiableAt (by simp))).mul (hcomp_pd_d1 p α b)
    change pd a (fun y => imCLM (conj (ψ p y α) * pd b (fun z => ψ p z α) y)) x = _
    rw [pd_clm imCLM hmul_d a, pd_mul (differentiableAt_conj' ((hcomp_C2 p α).differentiableAt (by simp)))
      (hcomp_pd_d1 p α b) a, pd_conj ((hcomp_C2 p α).differentiableAt (by simp)) a]
    rfl
  have hK_im : 2 * (spinorK (fun p => Dψ i p x) (fun p => Dψ j p x)).im
      = pd i (fun y => (PiVec j y).im) x - pd j (fun y => (PiVec i y).im) x := by
    rw [hpd_Pi_im i j, hpd_Pi_im j i]
    have hK_eq : spinorK (fun p => Dψ i p x) (fun p => Dψ j p x)
        = ∑ p, ∑ α, conj (pd i (fun z => ψ p z α) x) * pd j (fun z => ψ p z α) x := by
      unfold spinorK spinorInner
      refine Finset.sum_congr rfl fun p _ => Finset.sum_congr rfl fun α _ => ?_
      have hi : Dψ i p x α = pd i (fun z => ψ p z α) x := (hpd_psi_comp p i α).self_of_nhds
      have hj : Dψ j p x α = pd j (fun z => ψ p z α) x := (hpd_psi_comp p j α).self_of_nhds
      exact congrArg₂ (fun a b => conj a * b) hi hj
    rw [hK_eq, Complex.im_sum, Finset.mul_sum, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun p _ => ?_
    rw [Complex.im_sum, Finset.mul_sum, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun α _ => ?_
    rw [Complex.add_im, Complex.add_im, hpd_comm p α i j]
    have hantisym : (conj (pd j (fun z => ψ p z α) x) * pd i (fun z => ψ p z α) x).im
        = -(conj (pd i (fun z => ψ p z α) x) * pd j (fun z => ψ p z α) x).im := by
      simp only [Complex.mul_im, Complex.conj_re, Complex.conj_im]
      ring
    rw [hantisym]
    ring
  have hprod_rule : ∀ a b, pd a (fun y => (PiVec b y).im) x = pd a J0 x * A b x + J0 x * pd a (A b) x := by
    intro a b
    have hJ0_ev : ∀ᶠ y in 𝓝 x, J0 y ≠ 0 := by
      have hcont : ContinuousAt J0 x := hJ0_diff.continuousAt
      exact hcont.eventually_ne hJ0_ne
    have heq : (fun y => (PiVec b y).im) =ᶠ[𝓝 x] fun y => J0 y * A b y := by
      filter_upwards [hJ0_ev] with y hy
      dsimp only [A]
      field_simp [hy]
    rw [pd_congr heq a, pd_mul hJ0_diff (hA_diff b) a]
  rw [hprod_rule i j, hprod_rule j i, sub_add_eq_sub_sub] at hK_im
  unfold berryCurvature quantumGeometricTensor
  exact berry_curvature_eq_neg_curl_alg hJ0_ne
    (spinorK (fun p => Dψ i p x) (fun p => Dψ j p x)) (PiVec i x) (PiVec j x)
    (hPi_form i) (hPi_form j) hK_im

end BerryCurvature

end AimProofs.Aim
