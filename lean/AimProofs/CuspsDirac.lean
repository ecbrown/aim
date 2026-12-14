/- Copyright (C) 2026 Eric Brown -/
/-
What a Dirac point nucleus does to the smooth-density statements, for the model power `J(r) = r^(-b)`.

The density of the lowest Dirac-Coulomb level of one electron behaves like `r^(2γ-2)` at the nucleus,
`γ = √(1 - (Zα)²)`. That is a literature statement used only to read the exponent `b = 2 - 2γ`; it is not proved
here, and the exponential factor of that density is left out. Everything below is about the pure power in three
dimensions. Departure from the approved default (`POSTULATES.md` C4, C5): point nucleus.

Register entries: C4, E2, F1.
-/
import AimProofs.CuspsExamples

open MeasureTheory Filter Set Metric
open scoped Topology
open AimProofs.Open (boxFlux)
open AimProofs.Core

namespace AimProofs.Cusps

variable {n : ℕ} {p : Pt n} {b : ℝ}

/-- The model density `|x - p|^(-b)`. -/
noncomputable def powerDensity (p : Pt n) (b : ℝ) (x : Pt n) : ℝ := rad p x ^ (-b)

theorem contDiffAt_powerDensity {x : Pt n} (hx : x ≠ p) {m : WithTop ℕ∞} : ContDiffAt ℝ m (powerDensity p b) x :=
  (contDiffAt_rad hx).rpow_const_of_ne (rad_pos hx).ne'

theorem pd_rad_rpow {x : Pt n} (hx : x ≠ p) (q : ℝ) (i : Fin (n + 1)) :
    pd i (fun y => rad p y ^ q) x = q * rad p x ^ (q - 2) * (x i - p i) := by
  have r := rad_pos hx
  have dr := differentiableAt_rad hx
  have h := (dr.hasFDerivAt.rpow_const (p := q) (Or.inl r.ne')).fderiv
  unfold pd
  rw [h]
  change q * rad p x ^ (q - 1) * pd i (rad p) x = _
  rw [pd_rad hx, show q - 1 = (q - 2) + 1 by ring, Real.rpow_add_one r.ne']
  field_simp

theorem pd_powerDensity {x : Pt n} (hx : x ≠ p) (i : Fin (n + 1)) :
    pd i (powerDensity p b) x = -b * rad p x ^ (-b - 2) * (x i - p i) :=
  pd_rad_rpow hx (-b) i

theorem pd_pd_powerDensity {x : Pt n} (hx : x ≠ p) (i j : Fin (n + 1)) :
    pd i (pd j (powerDensity p b)) x
      = -b * ((-b - 2) * rad p x ^ (-b - 4) * (x i - p i) * (x j - p j)
          + rad p x ^ (-b - 2) * (if j = i then 1 else 0)) := by
  have r := rad_pos hx
  have ev : pd j (powerDensity p b) =ᶠ[𝓝 x] fun y => -b * (rad p y ^ (-b - 2) * (y j - p j)) := by
    filter_upwards [isOpen_ne.mem_nhds hx] with y hy
    rw [pd_powerDensity hy]
    ring
  have d1 : DifferentiableAt ℝ (fun y => rad p y ^ (-b - 2)) x :=
    (differentiableAt_rad hx).rpow_const (Or.inl r.ne')
  have d2 : DifferentiableAt ℝ (fun y : Pt n => y j - p j) x :=
    ((contDiff_coord j (m := 1)).differentiable one_ne_zero x).sub_const _
  have pc : pd i (fun y : Pt n => y j - p j) x = if j = i then 1 else 0 := by
    unfold pd
    rw [fderiv_sub_const,
      show (fun y : Pt n => y j) = ⇑(ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin (n + 1) => ℝ) j) from rfl,
      ContinuousLinearMap.fderiv]
    simp [Pi.single_apply]
  have d3 : DifferentiableAt ℝ (fun y => rad p y ^ (-b - 2) * (y j - p j)) x := d1.mul d2
  rw [pd_congr ev, pd_const_mul d3, pd_mul d1 d2, pc, pd_rad_rpow hx, show -b - 2 - 2 = -b - 4 by ring]

/-- The model power belongs to the singular class with strength `b + 1`. (That its gradient is unbounded for
`b > 0`, which would put it outside the cusp class, is not stated here.) -/
theorem singular_powerDensity (p : Pt n) (b : ℝ) : Singular {p} (b + 1) (powerDensity p b) := by
  have out : ∀ x : Pt n, x ∉ ({p} : Finset (Pt n)) → x ≠ p := fun x h c => h (Finset.mem_singleton.2 c)
  have pw : ∀ q : ℝ, SingBound {p} q (fun x => rad p x ^ (-q)) := by
    intro q s hs
    rw [Finset.mem_singleton.1 hs]
    refine ⟨1, Eventually.of_forall fun x => ?_⟩
    rw [one_mul, Real.norm_of_nonneg (Real.rpow_nonneg (rad_nonneg _ _) _)]
  refine ⟨fun x hx => contDiffAt_powerDensity (out x hx), fun i => ?_, fun i j => ?_⟩
  · refine (pw (b + 1)).of_le |b| (abs_nonneg _) fun x hx => ?_
    have ne := out x hx
    have r := rad_pos ne
    rw [pd_powerDensity ne, norm_mul, norm_mul, norm_neg, Real.norm_of_nonneg (Real.rpow_nonneg r.le _),
      Real.norm_of_nonneg (Real.rpow_nonneg r.le _), Real.norm_eq_abs, Real.norm_eq_abs, mul_assoc]
    refine mul_le_mul_of_nonneg_left ?_ (abs_nonneg _)
    refine (mul_le_mul_of_nonneg_left (abs_sub_le_rad p x i) (Real.rpow_nonneg r.le _)).trans_eq ?_
    rw [← Real.rpow_add_one r.ne']
    ring_nf
  · refine (pw (b + 1 + 1)).of_le (|b| * (|(-b - 2)| + 1)) (by positivity) fun x hx => ?_
    have ne := out x hx
    have r := rad_pos ne
    rw [pd_pd_powerDensity ne, norm_mul, norm_neg, Real.norm_of_nonneg (Real.rpow_nonneg r.le (-(b + 1 + 1))),
      Real.norm_eq_abs b]
    suffices h : ‖(-b - 2) * rad p x ^ (-b - 4) * (x i - p i) * (x j - p j)
        + rad p x ^ (-b - 2) * (if j = i then (1:ℝ) else 0)‖ ≤ (|(-b - 2)| + 1) * rad p x ^ (-(b + 1 + 1)) by
      exact (mul_le_mul_of_nonneg_left h (abs_nonneg _)).trans_eq (by ring)
    have R : (0 : ℝ) ≤ rad p x ^ (-(b + 1 + 1)) := Real.rpow_nonneg r.le _
    have e2 : rad p x ^ (-b - 2) = rad p x ^ (-(b + 1 + 1)) := by ring_nf
    have e4 : rad p x ^ (-b - 4) * (rad p x * rad p x) = rad p x ^ (-(b + 1 + 1)) := by
      rw [← mul_assoc, ← Real.rpow_add_one r.ne', ← Real.rpow_add_one r.ne']
      ring_nf
    refine (norm_add_le _ _).trans ?_
    have A : ‖(-b - 2) * rad p x ^ (-b - 4) * (x i - p i) * (x j - p j)‖
        ≤ |(-b - 2)| * rad p x ^ (-(b + 1 + 1)) := by
      rw [norm_mul, norm_mul, norm_mul, Real.norm_of_nonneg (Real.rpow_nonneg r.le _), ← e4]
      simp only [Real.norm_eq_abs]
      rw [mul_assoc, mul_assoc]
      refine mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left ?_ (Real.rpow_nonneg r.le _)) (abs_nonneg _)
      exact mul_le_mul (abs_sub_le_rad p x i) (abs_sub_le_rad p x j) (abs_nonneg _) r.le
    have B : ‖rad p x ^ (-b - 2) * (if j = i then (1:ℝ) else 0)‖ ≤ rad p x ^ (-(b + 1 + 1)) := by
      rw [norm_mul, Real.norm_of_nonneg (Real.rpow_nonneg r.le _), e2]
      refine mul_le_of_le_one_right R ?_
      split_ifs <;> simp
    refine (add_le_add A B).trans_eq ?_
    ring

/-- The model density is unbounded at the nucleus: it has no value there to be a maximum. -/
theorem tendsto_powerDensity_atTop (p : Pt n) (hb : 0 < b) :
    Tendsto (powerDensity p b) (𝓝[≠] p) atTop := by
  have a : Tendsto (rad p) (𝓝[≠] p) (𝓝[>] 0) :=
    tendsto_nhdsWithin_iff.2 ⟨(tendsto_rad p).mono_left nhdsWithin_le_nhds,
      eventually_nhdsWithin_of_forall fun x hx => rad_pos hx⟩
  have := (tendsto_rpow_neg_nhdsGT_zero (neg_neg_of_pos hb)).comp a
  exact this

theorem tendsto_powerDensity (p : Pt n) (hb : 0 < b) : Tendsto (powerDensity p b) (cocompact (Pt n)) (𝓝 0) := by
  have far : Tendsto (rad p) (cocompact (Pt n)) atTop :=
    tendsto_atTop_mono (rad_ge_dist p) (tendsto_dist_right_cocompact_atTop p)
  exact (tendsto_rpow_neg_atTop hb).comp far

/-- **The atom survives the singularity**: for `0 < b < 2` (every `0 < γ < 1`) the atom of the singular nucleus,
defined through the weighted field, is all of space. -/
theorem power_atom_univ (p : Pt n) (hb : 0 < b) (hb2 : b < 2) :
    AimProofs.Cusps.cuspAtom {p} (powerDensity p b) p = univ := by
  refine eq_univ_of_forall fun x => ?_
  by_cases hx : x = p
  · rw [hx]
    exact self_mem_atom (Finset.mem_singleton_self p)
  refine atom_of_unimodal (singular_powerDensity p b) (by linarith) (tendsto_powerDensity p hb) (fun y hy h => ?_)
    (Real.rpow_pos_of_pos (rad_pos hx) _)
  obtain ⟨k, hk⟩ := Function.ne_iff.1 hy
  have : pd k (powerDensity p b) y = 0 := congrFun h k
  rw [pd_powerDensity hy] at this
  exact (mul_ne_zero (mul_ne_zero (neg_ne_zero.2 hb.ne') (Real.rpow_pos_of_pos (rad_pos hy) _).ne')
    (sub_ne_zero.2 hk)) this

theorem lap_powerDensity {p x : Pt 2} (hx : x ≠ p) :
    lap (powerDensity p b) x = b * (b - 1) * rad p x ^ (-b - 2) := by
  have r := rad_pos hx
  change ∑ i : Fin 3, pd i (pd i (powerDensity p b)) x = _
  simp only [pd_pd_powerDensity hx, ite_true]
  rw [Fin.sum_univ_three]
  have s3 : (x 0 - p 0) ^ 2 + (x 1 - p 1) ^ 2 + (x 2 - p 2) ^ 2 = rad p x ^ 2 := by
    rw [← sqDist_eq_rad_sq, sqDist, Fin.sum_univ_three]
  have e : rad p x ^ (-b - 4) * rad p x ^ 2 = rad p x ^ (-b - 2) := by
    rw [← Real.rpow_natCast (rad p x) 2, ← Real.rpow_add r]
    congr 1
    push_cast
    ring
  linear_combination (-b * (-b - 2) * rad p x ^ (-b - 4)) * s3 + (-b * (-b - 2)) * e

/-- The flux of the model through a cube about the nucleus is at most a negative multiple of `ε^(1-b)`. -/
theorem boxFlux_power_le (p : Pt 2) (hb : 0 < b) {ε : ℝ} (hε : 0 < ε) :
    boxFlux (p - fun _ => ε) (p + fun _ => ε) (fun i => pd i (powerDensity p b))
      ≤ -(24 * b * Real.sqrt 3 ^ (-b - 2) * ε ^ (1 - b)) := by
  set K : ℝ := b * ((Real.sqrt 3 * ε) ^ (-b - 2) * ε) with hK
  have s3 : (0 : ℝ) < Real.sqrt 3 := Real.sqrt_pos.2 (by norm_num)
  have key : K * (2 * ε) ^ 2 = 4 * b * Real.sqrt 3 ^ (-b - 2) * ε ^ (1 - b) := by
    have : ε ^ (1 - b) = ε ^ (-b - 2) * ε ^ 3 := by
      rw [← Real.rpow_natCast ε 3, ← Real.rpow_add hε]
      congr 1
      push_cast
      ring
    rw [hK, Real.mul_rpow s3.le hε.le, this]
    ring
  have each : ∀ i : Fin 3,
      (∫ y in Icc ((p - fun _ => ε) ∘ i.succAbove) ((p + fun _ => ε) ∘ i.succAbove),
          pd i (powerDensity p b) (i.insertNth ((p + fun _ => ε : Pt 2) i) y))
        - (∫ y in Icc ((p - fun _ => ε) ∘ i.succAbove) ((p + fun _ => ε) ∘ i.succAbove),
          pd i (powerDensity p b) (i.insertNth ((p - fun _ => ε : Pt 2) i) y))
      ≤ -(2 * (K * (2 * ε) ^ 2)) := by
    intro i
    set lo : Fin 2 → ℝ := (p - fun _ => ε) ∘ i.succAbove with hlo
    set hi : Fin 2 → ℝ := (p + fun _ => ε) ∘ i.succAbove with hhi
    have vol : volume.real (Icc lo hi) = (2 * ε) ^ 2 := by
      have le : lo ≤ hi := by
        intro k
        simp only [hlo, hhi, Function.comp, Pi.sub_apply, Pi.add_apply]
        linarith
      have e : ∀ k, hi k - lo k = 2 * ε := by
        intro k
        simp only [hlo, hhi, Function.comp, Pi.sub_apply, Pi.add_apply]
        ring
      rw [measureReal_def, Real.volume_Icc_pi_toReal le]
      simp only [e]
      rw [Finset.prod_const, Finset.card_univ, Fintype.card_fin]
    have face : ∀ t : ℝ, (t = p i + ε ∨ t = p i - ε) →
        ContinuousOn (fun y => pd i (powerDensity p b) (i.insertNth t y)) (Icc lo hi) ∧
        ∀ y ∈ Icc lo hi, K ≤ |pd i (powerDensity p b) (i.insertNth t y)| ∧
          pd i (powerDensity p b) (i.insertNth t y) = -b * rad p (i.insertNth t y) ^ (-b - 2) * (t - p i) := by
      intro t ht
      have at_i : ∀ y : Fin 2 → ℝ, i.insertNth (α := fun _ => ℝ) t y i = t := fun y => Fin.insertNth_apply_same _ _ _
      have ab : |t - p i| = ε := by
        rcases ht with rfl | rfl <;> simp [abs_of_pos hε]
      have ne : ∀ y : Fin 2 → ℝ, i.insertNth (α := fun _ => ℝ) t y ≠ p := by
        intro y h
        have := at_i y
        rw [h] at this
        rw [← this, sub_self, abs_zero] at ab
        exact hε.ne ab
      refine ⟨fun y _ => ?_, fun y hy => ?_⟩
      · have c : ContinuousAt (pd i (powerDensity p b)) (i.insertNth t y) :=
          (contDiffAt_pd (m := 0) (contDiffAt_powerDensity (ne y) (m := 1)) (by norm_num) i).continuousAt
        have ci : Continuous (fun y : Fin 2 → ℝ => i.insertNth (α := fun _ => ℝ) t y) :=
          Continuous.finInsertNth i continuous_const continuous_id
        exact (c.comp (f := fun y : Fin 2 → ℝ => i.insertNth (α := fun _ => ℝ) t y)
          ci.continuousAt).continuousWithinAt
      have val : pd i (powerDensity p b) (i.insertNth t y)
          = -b * rad p (i.insertNth t y) ^ (-b - 2) * (t - p i) := by
        rw [pd_powerDensity (ne y), at_i]
      refine ⟨?_, val⟩
      have r := rad_pos (ne y)
      have near : ∀ k, |i.insertNth (α := fun _ => ℝ) t y k - p k| ≤ ε := by
        intro k
        rcases eq_or_ne k i with rfl | hk
        · rw [at_i, ab]
        · obtain ⟨k', rfl⟩ := Fin.exists_succAbove_eq hk
          rw [Fin.insertNth_apply_succAbove]
          have l := hy.1 k'
          have u := hy.2 k'
          simp only [hlo, hhi, Function.comp, Pi.sub_apply, Pi.add_apply] at l u
          rw [abs_le]
          constructor <;> linarith
      have rle : rad p (i.insertNth t y) ≤ Real.sqrt 3 * ε := by
        have : ∑ k, (i.insertNth (α := fun _ => ℝ) t y k - p k) ^ 2 ≤ 3 * ε ^ 2 := by
          have h : ∀ k, (i.insertNth (α := fun _ => ℝ) t y k - p k) ^ 2 ≤ ε ^ 2 := fun k => by
            rw [← sq_abs]
            exact pow_le_pow_left₀ (abs_nonneg _) (near k) 2
          refine (Finset.sum_le_sum fun k _ => h k).trans_eq ?_
          simp
        unfold rad
        refine (Real.sqrt_le_sqrt this).trans_eq ?_
        rw [Real.sqrt_mul (by norm_num), Real.sqrt_sq hε.le]
      rw [val, abs_mul, abs_mul, abs_neg, abs_of_pos hb, abs_of_pos (Real.rpow_pos_of_pos r _), ab, hK, mul_assoc]
      refine mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right ?_ hε.le) hb.le
      exact Real.rpow_le_rpow_of_nonpos r rle (by linarith)
    obtain ⟨c1, v1⟩ := face _ (Or.inl rfl)
    obtain ⟨c2, v2⟩ := face _ (Or.inr rfl)
    have up : ∫ y in Icc lo hi, pd i (powerDensity p b) (i.insertNth (p i + ε) y) ≤ -(K * (2 * ε) ^ 2) := by
      have : ∫ y in Icc lo hi, pd i (powerDensity p b) (i.insertNth (p i + ε) y)
          ≤ ∫ _y in Icc lo hi, -K := by
        refine setIntegral_mono_on c1.integrableOn_Icc (integrableOn_const isCompact_Icc.measure_lt_top.ne)
          measurableSet_Icc fun y hy => ?_
        obtain ⟨big, val⟩ := v1 y hy
        have neg : pd i (powerDensity p b) (i.insertNth (p i + ε) y) ≤ 0 := by
          rw [val, add_sub_cancel_left]
          exact mul_nonpos_of_nonpos_of_nonneg
            (mul_nonpos_of_nonpos_of_nonneg (by linarith) (Real.rpow_nonneg (rad_nonneg _ _) _)) hε.le
        rw [abs_of_nonpos neg] at big
        linarith
      rw [setIntegral_const, vol, smul_eq_mul] at this
      linarith
    have down : K * (2 * ε) ^ 2 ≤ ∫ y in Icc lo hi, pd i (powerDensity p b) (i.insertNth (p i - ε) y) := by
      have : ∫ _y in Icc lo hi, K ≤ ∫ y in Icc lo hi, pd i (powerDensity p b) (i.insertNth (p i - ε) y) := by
        refine setIntegral_mono_on (integrableOn_const isCompact_Icc.measure_lt_top.ne) c2.integrableOn_Icc
          measurableSet_Icc fun y hy => ?_
        obtain ⟨big, val⟩ := v2 y hy
        have pos : 0 ≤ pd i (powerDensity p b) (i.insertNth (p i - ε) y) := by
          rw [val, show p i - ε - p i = -ε by ring, neg_mul, neg_mul, mul_neg, neg_neg]
          exact mul_nonneg (mul_nonneg hb.le (Real.rpow_nonneg (rad_nonneg _ _) _)) hε.le
        rwa [abs_of_nonneg pos] at big
      rw [setIntegral_const, vol, smul_eq_mul] at this
      linarith
    change (∫ y in Icc lo hi, pd i (powerDensity p b) (i.insertNth (p i + ε) y))
      - (∫ y in Icc lo hi, pd i (powerDensity p b) (i.insertNth (p i - ε) y)) ≤ _
    linarith
  unfold boxFlux
  refine (Finset.sum_le_sum fun i _ => each i).trans_eq ?_
  rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, key]
  ring

/-- **Gauss at a Dirac-type singularity: exactly for `b < 1`.** For `J = r^(-b)`, `b > 0`, on the cube of
half-width one about the singularity, the statement "the Laplacian of `J` is integrable and its integral is the flux
of `∇J` through the faces" holds if and only if `b < 1`. At `b = 1` the Laplacian vanishes away from the point but
the flux does not (the point carries a source); for `b > 1` the Laplacian is not integrable.

Register: C4, E2, F1. -/
theorem power_gauss_iff (p : Pt 2) (hb : 0 < b) :
    (IntegrableOn (lap (powerDensity p b)) (Icc (p - fun _ => 1) (p + fun _ => 1)) ∧
      ∫ x in Icc (p - fun _ => 1) (p + fun _ => 1), lap (powerDensity p b) x
        = boxFlux (p - fun _ => 1) (p + fun _ => 1) (fun i => pd i (powerDensity p b))) ↔ b < 1 := by
  set a : Pt 2 := p - fun _ => 1 with ha
  set c : Pt 2 := p + fun _ => 1 with hc
  have inside : ∀ k, a k < p k ∧ p k < c k := fun k => by
    simp only [ha, hc, Pi.sub_apply, Pi.add_apply]
    constructor <;> linarith
  have flux := boxFlux_power_le p hb one_pos
  rw [← ha, ← hc, Real.one_rpow, mul_one] at flux
  have s3 : (0 : ℝ) < Real.sqrt 3 ^ (-b - 2) := Real.rpow_pos_of_pos (Real.sqrt_pos.2 (by norm_num)) _
  have C0 : 0 < 24 * b * Real.sqrt 3 ^ (-b - 2) := mul_pos (mul_pos (by norm_num) hb) s3
  constructor
  · rintro ⟨int, eq⟩
    by_contra big
    rcases eq_or_lt_of_le (not_lt.1 big) with one | gt
    · have z : ∫ x in Icc a c, lap (powerDensity p b) x = 0 := by
        refine integral_eq_zero_of_ae (ae_restrict_of_ae ?_)
        have ne : ∀ᵐ y : Pt 2, y ≠ p := measure_eq_zero_iff_ae_notMem.1 (measure_singleton p)
        filter_upwards [ne] with x hx
        rw [lap_powerDensity hx, ← one]
        simp
      rw [z] at eq
      linarith
    -- not integrable beyond `b = 1`
    set M := ∫ x in Icc a c, ‖lap (powerDensity p b) x‖ with hM
    have grow : Tendsto (fun ε : ℝ => 24 * b * Real.sqrt 3 ^ (-b - 2) * ε ^ (1 - b)) (𝓝[>] 0) atTop :=
      (tendsto_rpow_neg_nhdsGT_zero (show 1 - b < 0 by linarith)).const_mul_atTop C0
    have bound : ∀ᶠ ε in 𝓝[>] (0 : ℝ),
        24 * b * Real.sqrt 3 ^ (-b - 2) * ε ^ (1 - b)
          ≤ M - boxFlux a c (fun i => pd i (powerDensity p b)) := by
      filter_upwards [Ioo_mem_nhdsGT one_pos] with ε hε
      have g := punctured_box_gauss (fun i => pd i (powerDensity p b)) a c (p - fun _ => ε) (p + fun _ => ε)
        (fun k => by
          simp only [ha, Pi.sub_apply]
          linarith [hε.2])
        (fun k => by
          simp only [Pi.sub_apply, Pi.add_apply]
          linarith [hε.1])
        (fun k => by
          simp only [hc, Pi.add_apply]
          linarith [hε.2])
        (fun i x _ out => by
          refine contDiffAt_pd (m := 1) (contDiffAt_powerDensity (m := 2) fun e => out ?_) (by norm_num) i
          subst e
          intro k _
          simp only [Pi.sub_apply, Pi.add_apply]
          exact ⟨by linarith [hε.1], by linarith [hε.1]⟩)
      have le : ‖∫ x in Icc a c \ Icc (p - fun _ => ε) (p + fun _ => ε), lap (powerDensity p b) x‖ ≤ M :=
        (norm_integral_le_integral_norm _).trans
          (setIntegral_mono_set int.norm (Eventually.of_forall fun _ => norm_nonneg _)
            (Eventually.of_forall fun x hx => hx.1))
      have g' : ∫ x in Icc a c \ Icc (p - fun _ => ε) (p + fun _ => ε), lap (powerDensity p b) x
          = boxFlux a c (fun i => pd i (powerDensity p b))
            - boxFlux (p - fun _ => ε) (p + fun _ => ε) (fun i => pd i (powerDensity p b)) := g
      rw [g'] at le
      have := (le_abs_self _).trans ((Real.norm_eq_abs _).symm.le.trans le)
      linarith [boxFlux_power_le p hb hε.1]
    obtain ⟨ε, h1, h2⟩ := ((grow.eventually_gt_atTop (M - boxFlux a c (fun i => pd i (powerDensity p b)))).and
      bound).exists
    linarith
  · intro lt
    have s := singular_powerDensity p b
    have β : b + 1 < ((2 : ℕ) : ℝ) := by
      push_cast
      linarith
    refine ⟨s.integrableOn_lap (by linarith) β a c, s.box_gauss (by linarith) β a c
      (fun k => ((inside k).1.trans (inside k).2).le) fun q hq _ k => ?_⟩
    rw [Finset.mem_singleton.1 hq]
    exact inside k

/-- The threshold in terms of `Zα = s`: with `b = 2 - 2√(1 - s²)`, `b < 1` exactly when `s² < 3/4`. -/
theorem dirac_threshold {s : ℝ} : 2 - 2 * Real.sqrt (1 - s ^ 2) < 1 ↔ s ^ 2 < 3 / 4 := by
  have : (1 : ℝ) / 2 < Real.sqrt (1 - s ^ 2) ↔ (1 / 2 : ℝ) ^ 2 < 1 - s ^ 2 := Real.lt_sqrt (by norm_num)
  constructor
  · intro h
    have := this.1 (by linarith)
    linarith
  · intro h
    have := this.2 (by linarith)
    linarith

end AimProofs.Cusps
