/- Copyright (C) 2026 Eric Brown -/
import AimProofs.BasinsGradient
import AimProofs.BKChartCrossingStrict

open Filter Set Metric
open scoped Topology NNReal

namespace AimProofs.BKCoreBasin

variable {n : ℕ}

/-- The closed core selected by a signed chart. -/
def signedCore (q : (Fin n → ℝ) → ℝ) : Set (Fin n → ℝ) := {x | q x ≤ 0}

/-- A strictly inward Lie derivative at the boundary makes the signed core
forward invariant. The strict post-zero result also rules out a first departure and
every later recrossing. -/
theorem signedCore_forward_invariant
    {V : (Fin n → ℝ) → (Fin n → ℝ)}
    (q : (Fin n → ℝ) → ℝ)
    (hq : Differentiable ℝ q)
    (htrans : ∀ z, q z = 0 → (fderiv ℝ q z) (V z) < 0)
    {x : Fin n → ℝ} {γ : ℝ → (Fin n → ℝ)}
    (hγ : AimProofs.Basins.Traj V x γ)
    (hx : x ∈ signedCore q) :
    ∀ t, 0 ≤ t → γ t ∈ signedCore q := by
  let f : ℝ → ℝ := fun s => q (γ s)
  let f' : ℝ → ℝ := fun s => (fderiv ℝ q (γ s)) (V (γ s))
  have hfderiv : ∀ s, 0 ≤ s → HasDerivAt f (f' s) s := by
    intro s hs
    have hc := (hq (γ s)).hasFDerivAt.comp_hasDerivAt s (hγ.2 s hs)
    simpa [f, f', Function.comp_def] using hc
  have hfcont : ∀ a b, 0 ≤ a → a ≤ b → ContinuousOn f (Icc a b) := by
    intro a b ha hab s hs
    exact (hfderiv s (le_trans ha hs.1)).continuousAt.continuousWithinAt
  have hftrans : ∀ s, 0 ≤ s → f s = 0 → f' s < 0 := by
    intro s _ hs
    exact htrans (γ s) hs
  have hpost : ∀ s, 0 ≤ s → f s = 0 → ∀ u, s < u → f u < 0 := by
    intro s hs hz u hsu
    exact AimProofs.BKChartCrossing.negative_after_zero_of_deriv_neg
      f f' hfcont hfderiv hftrans (t := s) hs hz u hsu
  have hf0 : f 0 = q x := by simp [f, hγ.1]
  intro t ht
  change q (γ t) ≤ 0
  by_contra hnot
  have htpos : 0 < f t := by
    change ¬ q (γ t) ≤ 0 at hnot
    exact lt_of_not_ge hnot
  change q x ≤ 0 at hx
  rcases lt_or_eq_of_le hx with hxneg | hxzero
  · have htstrict : 0 < t := by
      by_contra hn
      have ht0 : t = 0 := (le_antisymm ht (le_of_not_gt hn)).symm
      subst t
      have : f 0 < 0 := by simpa [hf0] using hxneg
      linarith [htpos]
    have hcont0t := hfcont 0 t le_rfl htstrict.le
    have hzero_mem : (0 : ℝ) ∈ Icc (f 0) (f t) := by
      constructor
      · simpa [hf0] using hxneg.le
      · exact htpos.le
    have hzero_img : 0 ∈ f '' Icc 0 t :=
      (intermediate_value_Icc htstrict.le hcont0t) hzero_mem
    rcases hzero_img with ⟨s, hsI, hfs⟩
    have hst : s < t := by
      by_contra hn
      have hse : s = t := le_antisymm hsI.2 (le_of_not_gt hn)
      subst s
      linarith
    have hpostst : f t < 0 := hpost s hsI.1 hfs t hst
    linarith
  · have hstart : f 0 = 0 := by simpa [hf0] using hxzero
    have htstrict : 0 < t := by
      by_contra hn
      have ht0 : t = 0 := (le_antisymm ht (le_of_not_gt hn)).symm
      subst t
      linarith [htpos, hstart]
    have hpost0t : f t < 0 := hpost 0 le_rfl hstart t htstrict
    linarith

/-- Every point in a compact signed core containing exactly one stationary
point of a C² density lies in that point's gradient basin, provided the chart's
Lie derivative is strictly inward on its boundary.

Compactness supplies global forward existence through a compactly supported
cutoff of the gradient. The cutoff equals the true gradient throughout the
invariant core. Convergence follows from compactness and uniqueness of the
critical point among cluster points; no global countability assumption on
critical points outside the core is needed. -/
theorem signedCore_subset_basin
    {ρ q : (Fin n → ℝ) → ℝ} {a : Fin n → ℝ}
    (hρ : ContDiff ℝ 2 ρ)
    (hq : Differentiable ℝ q)
    (hcoreCompact : IsCompact (signedCore q))
    (ha : a ∈ signedCore q)
    (hastationary : AimProofs.Basins.gradient ρ a = 0)
    (hsole : ∀ z ∈ signedCore q, AimProofs.Basins.gradient ρ z = 0 → z = a)
    (htrans : ∀ z, q z = 0 → (fderiv ℝ q z) (AimProofs.Basins.gradient ρ z) < 0) :
    signedCore q ⊆ AimProofs.Basins.basin (AimProofs.Basins.gradient ρ) a := by
  intro x hx
  obtain ⟨R₀, hR₀⟩ := hcoreCompact.isBounded.subset_closedBall (0 : Fin n → ℝ)
  let R : ℝ := max R₀ 0
  have hRnonneg : 0 ≤ R := le_max_right R₀ 0
  have hcoreBall : signedCore q ⊆ closedBall (0 : Fin n → ℝ) R := by
    intro y hy
    exact closedBall_subset_closedBall (le_max_left R₀ 0) (hR₀ hy)
  let χ : ContDiffBump (0 : Fin n → ℝ) := ⟨R + 1, R + 2, by linarith, by linarith⟩
  let W : (Fin n → ℝ) → (Fin n → ℝ) := fun y => χ y • AimProofs.Basins.gradient ρ y
  have hWcont : ContDiff ℝ 1 W := by
    dsimp [W]
    exact χ.contDiff.smul (AimProofs.Basins.contDiff_gradient hρ)
  have hWcompact : HasCompactSupport W := by
    dsimp [W]
    exact χ.hasCompactSupport.smul_right
  obtain ⟨γ, hWtraj⟩ := AimProofs.Basins.exists_traj_of_compactSupport hWcont hWcompact x
  have hχcore : ∀ z ∈ signedCore q, χ z = 1 := by
    intro z hz
    apply χ.one_of_mem_closedBall
    exact closedBall_subset_closedBall (le_add_of_nonneg_right zero_le_one) (hcoreBall hz)
  have hWtrans : ∀ z, q z = 0 → (fderiv ℝ q z) (W z) < 0 := by
    intro z hz
    have hzcore : z ∈ signedCore q := by
      change q z ≤ 0
      rw [hz]
    have hzχ := hχcore z hzcore
    simpa [W, hzχ] using htrans z hz
  have hcoreInv := signedCore_forward_invariant q hq hWtrans hWtraj hx
  have hγ : AimProofs.Basins.Traj (AimProofs.Basins.gradient ρ) x γ := by
    refine ⟨hWtraj.1, ?_⟩
    intro t ht
    have hχ := χ.one_of_mem_closedBall
      (closedBall_subset_closedBall (le_add_of_nonneg_right zero_le_one)
        (hcoreBall (hcoreInv t ht)))
    have hWval : W (γ t) = AimProofs.Basins.gradient ρ (γ t) := by
      simp [W, hχ]
    simpa [hWval] using hWtraj.2 t ht
  have hγR : ∀ t, 0 ≤ t → γ t ∈ closedBall (0 : Fin n → ℝ) R := by
    intro t ht
    exact hcoreBall (hcoreInv t ht)
  have hcriticalCore : {z | z ∈ signedCore q ∧ AimProofs.Basins.gradient ρ z = 0} = {a} := by
    ext z
    simp only [mem_ofPred_eq, mem_singleton_iff]
    constructor
    · rintro ⟨hz, hz0⟩
      exact hsole z hz hz0
    · intro hza
      subst z
      exact ⟨ha, hastationary⟩
  have hmem : ∀ᶠ t in atTop, γ t ∈ signedCore q :=
    (eventually_ge_atTop 0).mono hcoreInv
  have hlimit : Tendsto γ atTop (𝓝 a) :=
    hcoreCompact.tendsto_nhds_of_unique_mapClusterPt hmem (by
      intro p hp hcluster
      have hcritical := AimProofs.Basins.gradient_eq_zero_of_mapClusterPt hρ hγ hγR hcluster
      have hpcritical : p ∈ {z | z ∈ signedCore q ∧ AimProofs.Basins.gradient ρ z = 0} :=
        ⟨hp, hcritical.1⟩
      have hpsingleton : p ∈ ({a} : Set (Fin n → ℝ)) := by
        rw [← hcriticalCore]
        exact hpcritical
      exact mem_singleton_iff.mp hpsingleton)
  exact ⟨γ, hγ, hlimit⟩

end AimProofs.BKCoreBasin
