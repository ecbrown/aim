/- Copyright (C) 2026 Eric Brown -/
import Mathlib.MeasureTheory.Measure.Hausdorff
import Mathlib.MeasureTheory.Measure.Lebesgue.Basic
import Mathlib.Analysis.SpecificLimits.Basic
import AimProofs.BasinIntFlow

/-!
# The surface law, part 3: the orbits through a set of zero area fill no volume

The determination statement for a region whose boundary is regular off a singular set `S` needs the points whose orbit
meets `S`, the saturation of `S`, to have volume zero. This module proves that this holds when `S` has zero
`(n - 1)`-dimensional Hausdorff measure (zero area), for the flow of every tame field on `Fin n → ℝ`.

The argument is a covering argument. A set of zero `d`-dimensional Hausdorff measure has countable covers by sets `U_i`
with `∑ diam(U_i)^d` as small as desired (`exists_cover_of_hausdorffMeasure_eq_zero`). Replace `diam(U_i)` by a radius
`ρ_i` that is positive and at most one, with `∑ ρ_i^d` still small. The orbit pieces `{φ_s y : s ∈ [a, a + ρ_i], y ∈ U_i}`
have diameter at most `(exp (K T) + M) ρ_i` (`ediam_flow_piece_le`), where `K` is a Lipschitz constant and `M` a bound
of the field, and times in `[-m, m]` need at most `2 m / ρ_i + 1` of them (`exists_volume_saturation_le`). Their
volumes are at most the `n`-th power of the diameter, so the volume of the points whose orbit meets `S` within time `m`
is at most a constant times `∑ ρ_i^(n-1)`. A union over `m` finishes (`volume_saturation_eq_zero`).

* `volume_saturation_eq_zero`: for a tame field on `Fin n → ℝ` with `1 ≤ n` and a set `S` with
  `μH[n - 1] S = 0`, the set of points whose orbit meets `S` has volume zero.
* `volume_saturation_eq_zero_of_countable`: the case of a countable set when `2 ≤ n`.
-/

open MeasureTheory Filter Set Metric
open scoped Topology NNReal ENNReal

namespace AimProofs.SurfaceLaw

open AimProofs.BasinInt

/-- A set of zero `d`-dimensional Hausdorff measure, with `d > 0`, has countable covers by sets of diameter at most `r`
for which the sum of the `d`-th powers of the diameters is as small as desired. -/
theorem exists_cover_of_hausdorffMeasure_eq_zero {X : Type*} [EMetricSpace X] [MeasurableSpace X]
    [BorelSpace X] {d : ℝ} (hd : 0 < d) {S : Set X} (hS : μH[d] S = 0) {r ε : ℝ≥0∞} (hr : 0 < r)
    (hε : 0 < ε) :
    ∃ U : ℕ → Set X, S ⊆ ⋃ i, U i ∧ (∀ i, ediam (U i) ≤ r) ∧ ∑' i, ediam (U i) ^ d < ε := by
  rw [Measure.hausdorffMeasure_apply] at hS
  have h0 : (⨅ (t : ℕ → Set X) (_ : S ⊆ ⋃ n, t n) (_ : ∀ n, ediam (t n) ≤ r),
      ∑' n, ⨆ _ : (t n).Nonempty, ediam (t n) ^ d) = 0 :=
    le_antisymm (hS ▸ le_iSup₂ (f := fun (r : ℝ≥0∞) (_ : 0 < r) => ⨅ (t : ℕ → Set X) (_ : S ⊆ ⋃ n, t n)
      (_ : ∀ n, ediam (t n) ≤ r), ∑' n, ⨆ _ : (t n).Nonempty, ediam (t n) ^ d) r hr) zero_le
  have hlt : (⨅ (t : ℕ → Set X) (_ : S ⊆ ⋃ n, t n) (_ : ∀ n, ediam (t n) ≤ r),
      ∑' n, ⨆ _ : (t n).Nonempty, ediam (t n) ^ d) < ε := by
    rw [h0]
    exact hε
  simp only [iInf_lt_iff] at hlt
  obtain ⟨t, hSt, htr, hsum⟩ := hlt
  refine ⟨t, hSt, htr, lt_of_le_of_lt (tsum_le_tsum fun i => ?_) hsum⟩
  by_cases hne : (t i).Nonempty
  · simp [hne]
  · rw [Set.not_nonempty_iff_eq_empty] at hne
    simp [hne, ENNReal.zero_rpow_of_pos hd]

section Flow

variable {k : ℕ} {V : (Fin (k + 1) → ℝ) → (Fin (k + 1) → ℝ)}

/-- **An orbit piece is small.** For a tame field with Lipschitz constant `K` and bound `M`, the set of points `φ_s y`
with `s ∈ [a, a + ρ]` and `y` in a set `U` of diameter at most `ρ` has diameter at most `(exp (K T) + M) ρ`, when the
times `a` and `a + ρ` lie in `[-T, T]`. -/
theorem ediam_flow_piece_le (h : Tame V) {K : ℝ≥0} (hK : LipschitzWith K V) {M : ℝ} (hM : ∀ x, ‖V x‖ ≤ M)
    {U : Set (Fin (k + 1) → ℝ)} {ρ a T : ℝ} (hρ : 0 ≤ ρ) (hU : ediam U ≤ ENNReal.ofReal ρ) (ha : |a| ≤ T)
    (hb : |a + ρ| ≤ T) :
    ediam {x | ∃ s ∈ Icc a (a + ρ), ∃ y ∈ U, x = flow h s y} ≤
      ENNReal.ofReal ((Real.exp (K * T) + M) * ρ) := by
  have hM0 : 0 ≤ M := (norm_nonneg _).trans (hM 0)
  refine ediam_le ?_
  rintro _ ⟨s, hs, y, hy, rfl⟩ _ ⟨s', hs', y', hy', rfl⟩
  rw [edist_dist]
  refine ENNReal.ofReal_le_ofReal ?_
  have hyy : dist y y' ≤ ρ := by
    have h1 : edist y y' ≤ ediam U := edist_le_ediam_of_mem hy hy'
    rw [edist_dist] at h1
    exact (ENNReal.ofReal_le_ofReal_iff hρ).1 (h1.trans hU)
  have hss : ‖s - s'‖ ≤ ρ := by
    rw [Real.norm_eq_abs, abs_le]
    constructor <;> linarith [hs.1, hs.2, hs'.1, hs'.2]
  have hsT : |s| ≤ T := by
    rw [abs_le] at ha hb ⊢
    constructor <;> linarith [hs.1, hs.2]
  have hL : dist (flow h s y) (flow h s y') ≤ Real.exp (K * |s|) * dist y y' := by
    have := (lipschitzWith_flow h hK s).dist_le_mul y y'
    rwa [Real.coe_toNNReal _ (Real.exp_pos _).le] at this
  have hexp : Real.exp (K * |s|) ≤ Real.exp (K * T) :=
    Real.exp_le_exp.2 (mul_le_mul_of_nonneg_left hsT K.coe_nonneg)
  have hT : dist (flow h s y') (flow h s' y') ≤ M * ρ := by
    rw [dist_eq_norm]
    exact (norm_flow_sub_le h hM s' s y').trans (mul_le_mul_of_nonneg_left hss hM0)
  calc dist (flow h s y) (flow h s' y')
      ≤ dist (flow h s y) (flow h s y') + dist (flow h s y') (flow h s' y') := dist_triangle _ _ _
    _ ≤ Real.exp (K * T) * ρ + M * ρ := by
        refine add_le_add ?_ hT
        calc dist (flow h s y) (flow h s y') ≤ Real.exp (K * |s|) * dist y y' := hL
          _ ≤ Real.exp (K * T) * ρ :=
              mul_le_mul hexp hyy dist_nonneg (Real.exp_pos _).le
    _ = (Real.exp (K * T) + M) * ρ := by ring

/-- **The orbits of a set that has a small cover fill little volume.** For a tame field on `Fin (k + 1) → ℝ` and a time
bound `m` there is a constant `c > 0` such that, whenever a set `S` is covered by sets `U i` with
`ediam (U i) ≤ ρ i`, `0 < ρ i ≤ 1`, the set of points whose orbit meets `S` at a time of absolute value at most `m` has
volume at most `c ∑ ρ i ^ k`. -/
theorem exists_volume_saturation_le (h : Tame V) (m : ℕ) :
    ∃ c : ℝ, 0 < c ∧ ∀ (S : Set (Fin (k + 1) → ℝ)) (U : ℕ → Set (Fin (k + 1) → ℝ)) (ρ : ℕ → ℝ),
      (∀ i, 0 < ρ i) → (∀ i, ρ i ≤ 1) → (∀ i, ediam (U i) ≤ ENNReal.ofReal (ρ i)) → S ⊆ ⋃ i, U i →
      volume {x | ∃ t : ℝ, |t| ≤ m ∧ flow h t x ∈ S} ≤ ENNReal.ofReal c * ∑' i, ENNReal.ofReal (ρ i ^ k) := by
  obtain ⟨K, hK⟩ := h.lipschitz
  obtain ⟨M, hM⟩ := h.bounded
  have hM0 : 0 ≤ M := (norm_nonneg _).trans (hM 0)
  have key : ∀ a c r : ℝ, a * (c * r) ^ (k + 1) = (a * r) * (c ^ (k + 1) * r ^ k) := fun a c r => by ring
  set C : ℝ := Real.exp (K * ((m : ℝ) + 1)) + M with hC
  have hCpos : 0 < C := add_pos_of_pos_of_nonneg (Real.exp_pos _) hM0
  have hm0 : (0 : ℝ) ≤ m := Nat.cast_nonneg m
  refine ⟨C ^ (k + 1) * (2 * m + 1), by positivity, ?_⟩
  intro S U ρ hρ0 hρ1 hU hcov
  set N : ℕ → ℕ := fun i => ⌊2 * (m : ℝ) / ρ i⌋₊ + 1 with hN
  set T : ℕ → ℕ → Set (Fin (k + 1) → ℝ) := fun i j =>
    {x | ∃ s ∈ Icc (-(m : ℝ) + j * ρ i) (-(m : ℝ) + j * ρ i + ρ i), ∃ y ∈ U i, x = flow h s y} with hT
  have hsub : {x | ∃ t : ℝ, |t| ≤ m ∧ flow h t x ∈ S} ⊆ ⋃ i, ⋃ j ∈ Finset.range (N i), T i j := by
    rintro x ⟨t, ht, hSx⟩
    obtain ⟨i, hi⟩ := mem_iUnion.1 (hcov hSx)
    have hρ := hρ0 i
    rw [abs_le] at ht
    have hs0 : 0 ≤ (-t + m) / ρ i := div_nonneg (by linarith [ht.1, ht.2]) hρ.le
    set j : ℕ := ⌊(-t + m) / ρ i⌋₊ with hj
    have hj1 : (j : ℝ) ≤ (-t + m) / ρ i := Nat.floor_le hs0
    have hj2 : (-t + m) / ρ i < j + 1 := Nat.lt_floor_add_one _
    have hj1' : j * ρ i ≤ -t + m := (le_div_iff₀ hρ).1 hj1
    have hj2' : -t + m < (j + 1) * ρ i := (div_lt_iff₀ hρ).1 hj2
    have hjN : j < N i := by
      have : j ≤ ⌊2 * (m : ℝ) / ρ i⌋₊ := by
        apply Nat.floor_le_floor
        exact div_le_div_of_nonneg_right (by linarith [ht.1, ht.2]) hρ.le
      simp only [hN]
      omega
    refine mem_iUnion.2 ⟨i, mem_iUnion₂.2 ⟨j, Finset.mem_range.2 hjN, ?_⟩⟩
    refine ⟨-t, ⟨by linarith, by nlinarith⟩, flow h t x, hi, ?_⟩
    exact (flow_neg_flow h t x).symm
  have hpiece : ∀ i, ∀ j ∈ Finset.range (N i), volume (T i j) ≤ ENNReal.ofReal ((C * ρ i) ^ (k + 1)) := by
    intro i j hj
    have hρ := hρ0 i
    have hjle : (j : ℝ) ≤ 2 * m / ρ i := by
      have h1 : j ≤ ⌊2 * (m : ℝ) / ρ i⌋₊ := by
        have := Finset.mem_range.1 hj
        simp only [hN] at this
        omega
      exact (Nat.cast_le.2 h1).trans (Nat.floor_le (div_nonneg (by positivity) hρ.le))
    have hjρ : j * ρ i ≤ 2 * m := (le_div_iff₀ hρ).1 hjle
    have hj0 : 0 ≤ (j : ℝ) * ρ i := mul_nonneg (Nat.cast_nonneg j) hρ.le
    have hed := ediam_flow_piece_le h hK hM hρ.le (hU i) (a := -(m : ℝ) + j * ρ i) (T := (m : ℝ) + 1)
      (by rw [abs_le]; constructor <;> linarith) (by rw [abs_le]; constructor <;> linarith [hρ1 i])
    calc volume (T i j) ≤ ediam (T i j) ^ Fintype.card (Fin (k + 1)) := Real.volume_pi_le_diam_pow _
      _ = ediam (T i j) ^ (k + 1) := by rw [Fintype.card_fin]
      _ ≤ (ENNReal.ofReal ((Real.exp (K * ((m : ℝ) + 1)) + M) * ρ i)) ^ (k + 1) := pow_le_pow_left' hed _
      _ = ENNReal.ofReal ((C * ρ i) ^ (k + 1)) := (ENNReal.ofReal_pow (by positivity) _).symm
  have hterm : ∀ i, ∑ j ∈ Finset.range (N i), volume (T i j) ≤
      ENNReal.ofReal (C ^ (k + 1) * (2 * m + 1) * ρ i ^ k) := by
    intro i
    have hρ := hρ0 i
    calc ∑ j ∈ Finset.range (N i), volume (T i j)
        ≤ (Finset.range (N i)).card • ENNReal.ofReal ((C * ρ i) ^ (k + 1)) :=
          Finset.sum_le_card_nsmul _ _ _ (hpiece i)
      _ = ENNReal.ofReal ((N i : ℝ) * (C * ρ i) ^ (k + 1)) := by
          rw [Finset.card_range, nsmul_eq_mul, ENNReal.ofReal_mul (Nat.cast_nonneg _),
            ENNReal.ofReal_natCast]
      _ ≤ ENNReal.ofReal (C ^ (k + 1) * (2 * m + 1) * ρ i ^ k) := by
          apply ENNReal.ofReal_le_ofReal
          have hN1 : (N i : ℝ) * ρ i ≤ 2 * m + 1 := by
            have h1 : ((N i : ℕ) : ℝ) ≤ 2 * m / ρ i + 1 := by
              simp only [hN]
              push_cast
              have := Nat.floor_le (div_nonneg (by positivity : (0 : ℝ) ≤ 2 * m) hρ.le)
              linarith
            calc (N i : ℝ) * ρ i ≤ (2 * m / ρ i + 1) * ρ i := mul_le_mul_of_nonneg_right h1 hρ.le
              _ = 2 * m + ρ i := by field_simp
              _ ≤ 2 * m + 1 := by linarith [hρ1 i]
          calc (N i : ℝ) * (C * ρ i) ^ (k + 1)
              = ((N i : ℝ) * ρ i) * (C ^ (k + 1) * ρ i ^ k) := key _ _ _
            _ ≤ (2 * m + 1) * (C ^ (k + 1) * ρ i ^ k) := mul_le_mul_of_nonneg_right hN1 (by positivity)
            _ = C ^ (k + 1) * (2 * m + 1) * ρ i ^ k := by ring
  calc volume {x | ∃ t : ℝ, |t| ≤ m ∧ flow h t x ∈ S}
      ≤ volume (⋃ i, ⋃ j ∈ Finset.range (N i), T i j) := measure_mono hsub
    _ ≤ ∑' i, volume (⋃ j ∈ Finset.range (N i), T i j) := measure_iUnion_le _
    _ ≤ ∑' i, ∑ j ∈ Finset.range (N i), volume (T i j) :=
        tsum_le_tsum fun i => measure_biUnion_finset_le _ _
    _ ≤ ∑' i, ENNReal.ofReal (C ^ (k + 1) * (2 * m + 1) * ρ i ^ k) := tsum_le_tsum hterm
    _ = ENNReal.ofReal (C ^ (k + 1) * (2 * m + 1)) * ∑' i, ENNReal.ofReal (ρ i ^ k) := by
        rw [← ENNReal.tsum_mul_left]
        refine tsum_congr fun i => ?_
        rw [ENNReal.ofReal_mul (by positivity)]

/-- **Zero area has no saturation, dimension at least two.** For a tame field on `Fin (k + 1) → ℝ` with `k > 0` and a set
`S` of zero `k`-dimensional Hausdorff measure, the set of points whose orbit meets `S` has volume zero. -/
theorem volume_saturation_eq_zero_of_pos (h : Tame V) (hk : 0 < k) {S : Set (Fin (k + 1) → ℝ)}
    (hS : μH[(k : ℝ)] S = 0) : volume {x | ∃ t : ℝ, flow h t x ∈ S} = 0 := by
  have hd : (0 : ℝ) < k := Nat.cast_pos.2 hk
  have hA : {x | ∃ t : ℝ, flow h t x ∈ S} = ⋃ m : ℕ, {x | ∃ t : ℝ, |t| ≤ m ∧ flow h t x ∈ S} := by
    ext x
    simp only [mem_ofPred_eq, mem_iUnion]
    constructor
    · rintro ⟨t, ht⟩
      obtain ⟨m, hm⟩ := exists_nat_ge |t|
      exact ⟨m, t, hm, ht⟩
    · rintro ⟨m, t, _, ht⟩
      exact ⟨t, ht⟩
  rw [hA]
  refine measure_iUnion_null fun m => ?_
  obtain ⟨c, hc, hbound⟩ := exists_volume_saturation_le h m
  refine le_antisymm ?_ zero_le
  refine ENNReal.le_of_forall_pos_le_add fun ε hε _ => ?_
  set τ : ℝ := (ε : ℝ) / c with hτ
  have hτpos : 0 < τ := div_pos (by exact_mod_cast hε) hc
  set σ : ℝ := min (τ / 2) 1 with hσ
  have hσpos : 0 < σ := lt_min (by linarith) one_pos
  have hσ1 : σ ≤ 1 := min_le_right _ _
  have hσ2 : 2 * σ ≤ τ := by
    have := min_le_left (τ / 2) 1
    linarith
  have hσne : ENNReal.ofReal σ ≠ 0 := (ENNReal.ofReal_pos.2 hσpos).ne'
  obtain ⟨U, hcov, hUd, hUsum⟩ := exists_cover_of_hausdorffMeasure_eq_zero hd hS
    (r := ENNReal.ofReal (1 / 2)) (ε := ENNReal.ofReal σ) (ENNReal.ofReal_pos.2 (by norm_num))
    (ENNReal.ofReal_pos.2 hσpos)
  obtain ⟨ε', hε'pos, hε'sum⟩ := ENNReal.exists_pos_sum_of_countable hσne ℕ
  -- the radii: the diameter, or a small positive number if that is zero
  set b : ℕ → ℝ := fun i => ((ε' i : ℝ≥0) : ℝ) ^ ((k : ℝ)⁻¹) with hb
  have hbpos : ∀ i, 0 < b i := fun i => Real.rpow_pos_of_pos (by exact_mod_cast hε'pos i) _
  have hbk : ∀ i, b i ^ k = ε' i := fun i =>
    Real.rpow_inv_natCast_pow (NNReal.coe_nonneg _) hk.ne'
  have hε'1 : ∀ i, ((ε' i : ℝ≥0) : ℝ) ≤ 1 := by
    intro i
    have h1 : (ε' i : ℝ≥0∞) ≤ 1 :=
      (le_tsum (fun i => (ε' i : ℝ≥0∞)) i).trans (hε'sum.le.trans (ENNReal.ofReal_le_one.2 hσ1))
    exact_mod_cast ENNReal.coe_le_one_iff.1 h1
  have hb1 : ∀ i, b i ≤ 1 := fun i => Real.rpow_le_one (NNReal.coe_nonneg _) (hε'1 i) (by positivity)
  have hdne : ∀ i, ediam (U i) ≠ ⊤ := fun i =>
    ne_top_of_le_ne_top ENNReal.ofReal_ne_top (hUd i)
  set ρ : ℕ → ℝ := fun i => max (ediam (U i)).toReal (b i) with hρ
  have hρpos : ∀ i, 0 < ρ i := fun i => lt_max_of_lt_right (hbpos i)
  have hd2 : ∀ i, (ediam (U i)).toReal ≤ 1 / 2 := fun i =>
    ENNReal.toReal_le_of_le_ofReal (by norm_num) (hUd i)
  have hρ1 : ∀ i, ρ i ≤ 1 := fun i => max_le (by linarith [hd2 i]) (hb1 i)
  have hρU : ∀ i, ediam (U i) ≤ ENNReal.ofReal (ρ i) := fun i =>
    calc ediam (U i) = ENNReal.ofReal (ediam (U i)).toReal := (ENNReal.ofReal_toReal (hdne i)).symm
      _ ≤ ENNReal.ofReal (ρ i) := ENNReal.ofReal_le_ofReal (le_max_left _ _)
  have hterm : ∀ i, ENNReal.ofReal (ρ i ^ k) ≤ ediam (U i) ^ k + (ε' i : ℝ≥0∞) := by
    intro i
    have ha : 0 ≤ (ediam (U i)).toReal := ENNReal.toReal_nonneg
    have hbn : 0 ≤ b i := (hbpos i).le
    have h1 : ρ i ^ k ≤ (ediam (U i)).toReal ^ k + b i ^ k := by
      rcases le_total (ediam (U i)).toReal (b i) with hle | hle
      · have : ρ i = b i := max_eq_right hle
        rw [this]
        exact le_add_of_nonneg_left (pow_nonneg ha k)
      · have : ρ i = (ediam (U i)).toReal := max_eq_left hle
        rw [this]
        exact le_add_of_nonneg_right (pow_nonneg hbn k)
    calc ENNReal.ofReal (ρ i ^ k)
        ≤ ENNReal.ofReal ((ediam (U i)).toReal ^ k + b i ^ k) := ENNReal.ofReal_le_ofReal h1
      _ = ediam (U i) ^ k + (ε' i : ℝ≥0∞) := by
          rw [ENNReal.ofReal_add (pow_nonneg ha k) (pow_nonneg hbn k), ENNReal.ofReal_pow ha,
            ENNReal.ofReal_toReal (hdne i), hbk i, ENNReal.ofReal_coe_nnreal]
  have hsum : ∑' i, ENNReal.ofReal (ρ i ^ k) ≤ ENNReal.ofReal τ := by
    calc ∑' i, ENNReal.ofReal (ρ i ^ k) ≤ ∑' i, (ediam (U i) ^ k + (ε' i : ℝ≥0∞)) := tsum_le_tsum hterm
      _ = ∑' i, ediam (U i) ^ k + ∑' i, (ε' i : ℝ≥0∞) := tsum_add
      _ ≤ ENNReal.ofReal σ + ENNReal.ofReal σ := by
          refine add_le_add ?_ hε'sum.le
          simpa only [ENNReal.rpow_natCast] using hUsum.le
      _ = ENNReal.ofReal (2 * σ) := by
          rw [two_mul, ENNReal.ofReal_add hσpos.le hσpos.le]
      _ ≤ ENNReal.ofReal τ := ENNReal.ofReal_le_ofReal hσ2
  calc volume {x | ∃ t : ℝ, |t| ≤ m ∧ flow h t x ∈ S}
      ≤ ENNReal.ofReal c * ∑' i, ENNReal.ofReal (ρ i ^ k) := hbound S U ρ hρpos hρ1 hρU hcov
    _ ≤ ENNReal.ofReal c * ENNReal.ofReal τ := by gcongr
    _ = (ε : ℝ≥0∞) := by
        rw [← ENNReal.ofReal_mul hc.le, hτ, mul_div_cancel₀ _ hc.ne', ENNReal.ofReal_coe_nnreal]
    _ = 0 + ε := (zero_add _).symm

end Flow

section Dimension

variable {n : ℕ} {V : (Fin n → ℝ) → (Fin n → ℝ)}

/-- **The saturation of a set of zero area has volume zero.** Let `V` be a tame field on `Fin n → ℝ`, `n ≥ 1`, and let `S`
have zero `(n - 1)`-dimensional Hausdorff measure (Mathlib's `μH[d]`, for the supremum metric). Then the set of
points whose orbit meets `S` has volume zero. For `n = 1` this says that the empty set is the only set of zero
`0`-dimensional measure. -/
theorem volume_saturation_eq_zero (h : Tame V) (hn : 1 ≤ n) {S : Set (Fin n → ℝ)}
    (hS : μH[(n : ℝ) - 1] S = 0) : volume {x | ∃ t : ℝ, flow h t x ∈ S} = 0 := by
  obtain ⟨k, rfl⟩ : ∃ k, n = k + 1 := ⟨n - 1, by omega⟩
  have hd : ((k + 1 : ℕ) : ℝ) - 1 = k := by
    push_cast
    ring
  rw [hd] at hS
  rcases Nat.eq_zero_or_pos k with rfl | hk
  · have hSe : S = ∅ := by
      by_contra hne
      have h1 := Measure.one_le_hausdorffMeasure_zero_of_nonempty (Set.nonempty_iff_ne_empty.2 hne)
      rw [Nat.cast_zero] at hS
      rw [hS] at h1
      exact absurd h1 (by simp)
    simp [hSe]
  · exact volume_saturation_eq_zero_of_pos h hk hS

/-- **A countable set has no saturation of positive volume, dimension at least two.** The points whose orbit meets a
countable set `S` form a set of volume zero, for a tame field on `Fin n → ℝ` with `n ≥ 2`. -/
theorem volume_saturation_eq_zero_of_countable (h : Tame V) (hn : 2 ≤ n) {S : Set (Fin n → ℝ)}
    (hS : S.Countable) : volume {x | ∃ t : ℝ, flow h t x ∈ S} = 0 := by
  have hd : (0 : ℝ) < (n : ℝ) - 1 := by
    have : (2 : ℝ) ≤ n := by exact_mod_cast hn
    linarith
  have := Measure.nullSingletonClass_hausdorff (Fin n → ℝ) hd
  exact volume_saturation_eq_zero h (by omega) (hS.measure_zero _)

/-- The points whose orbit meets `S` form the union of the images of `S` under the flow maps. -/
theorem setOf_flow_mem_eq_iUnion_image (h : Tame V) (S : Set (Fin n → ℝ)) :
    {x | ∃ t : ℝ, flow h t x ∈ S} = ⋃ t : ℝ, flow h t '' S := by
  ext x
  simp only [mem_ofPred_eq, mem_iUnion, mem_image]
  constructor
  · rintro ⟨t, ht⟩
    exact ⟨-t, flow h t x, ht, flow_neg_flow h t x⟩
  · rintro ⟨t, y, hy, rfl⟩
    exact ⟨-t, by rwa [flow_neg_flow]⟩

end Dimension

end AimProofs.SurfaceLaw
