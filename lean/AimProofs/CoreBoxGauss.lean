/- Copyright (C) 2026 Eric Brown -/
/-
Additivity of box integrals and box fluxes under a cut by a coordinate hyperplane; Gauss' theorem on a box with a
smaller box removed; and the limit in which the removed box shrinks to a singular point.

A box is not an atomic basin: its faces are flat and chosen in advance.

Register entries (`POSTULATES.md`): F1 only (differentiability, boundedness and integrability as stated). E3 and F4
are not discharged: nothing here concerns basins or curved boundaries.
-/
import Mathlib.MeasureTheory.Measure.Lebesgue.VolumeOfBalls
import AimProofs.OpenRegion
import AimProofs.CoreCalculus

open Filter MeasureTheory Set
open scoped Topology
open AimProofs.Open (boxFlux)

namespace AimProofs.Core

variable {n : ℕ}

/-- A box integral is the sum of the integrals over the two parts into which the hyperplane `x_j = s` cuts it.

Hypotheses: `hf` is F1; `h1`, `h2` place the cut.
Register: F1. -/
theorem integral_box_split {m : Type*} [Fintype m] [DecidableEq m] {E : Type*} [NormedAddCommGroup E]
    [NormedSpace ℝ E] (a b : m → ℝ) (j : m) (s : ℝ) (h1 : a j ≤ s) (h2 : s ≤ b j) (f : (m → ℝ) → E)
    (hf : IntegrableOn f (Icc a b)) :
    ∫ x in Icc a b, f x
      = (∫ x in Icc a (Function.update b j s), f x) + ∫ x in Icc (Function.update a j s) b, f x := by
  have lower : Icc a (Function.update b j s) ⊆ Icc a b := by
    refine Icc_subset_Icc le_rfl fun k => ?_
    rcases eq_or_ne k j with rfl | h
    · simpa using h2
    · simp [h]
  have upper : Icc (Function.update a j s) b ⊆ Icc a b := by
    refine Icc_subset_Icc (fun k => ?_) le_rfl
    rcases eq_or_ne k j with rfl | h
    · simpa using h1
    · simp [h]
  have union : Icc a b = Icc a (Function.update b j s) ∪ Icc (Function.update a j s) b := by
    refine Subset.antisymm (fun x hx => ?_) (union_subset lower upper)
    rcases le_total (x j) s with h | h
    · refine Or.inl ⟨hx.1, fun k => ?_⟩
      rcases eq_or_ne k j with rfl | hk
      · simpa using h
      · simpa [hk] using hx.2 k
    · refine Or.inr ⟨fun k => ?_, hx.2⟩
      rcases eq_or_ne k j with rfl | hk
      · simpa using h
      · simpa [hk] using hx.1 k
  have null : volume (Icc a (Function.update b j s) ∩ Icc (Function.update a j s) b) = 0 := by
    refine measure_mono_null (t := {x : m → ℝ | x j = s}) (fun x hx => ?_) ?_
    · have u := hx.1.2 j
      have l := hx.2.1 j
      simp only [Function.update_self] at u l
      exact le_antisymm u l
    · rw [volume_pi]
      exact Measure.pi_hyperplane (fun _ : m => (volume : Measure ℝ)) j s
  conv_lhs => rw [union]
  exact setIntegral_union₀ null measurableSet_Icc.nullMeasurableSet (hf.mono_set lower) (hf.mono_set upper)

/-- **Fluxes add under a cut**: the two fluxes through the shared face cancel. Only continuity on the faces of the
whole box that are cut is needed.

Hypotheses: `hw` is F1; `h1`, `h2` place the cut.
Register: F1. -/
theorem boxFlux_split (w : Fin (n + 1) → Pt n → ℝ) (a b : Pt n) (j : Fin (n + 1)) (s : ℝ)
    (h1 : a j ≤ s) (h2 : s ≤ b j)
    (hw : ∀ i, i ≠ j →
      ContinuousOn (fun y => w i (i.insertNth (a i) y)) (Icc (a ∘ i.succAbove) (b ∘ i.succAbove)) ∧
      ContinuousOn (fun y => w i (i.insertNth (b i) y)) (Icc (a ∘ i.succAbove) (b ∘ i.succAbove))) :
    boxFlux a b w = boxFlux a (Function.update b j s) w + boxFlux (Function.update a j s) b w := by
  unfold boxFlux
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  rcases eq_or_ne i j with rfl | hij
  · have e1 : (Function.update b i s) ∘ i.succAbove = b ∘ i.succAbove := by
      funext k
      simp
    have e2 : (Function.update a i s) ∘ i.succAbove = a ∘ i.succAbove := by
      funext k
      simp
    rw [e1, e2, Function.update_self, Function.update_self]
    ring
  · obtain ⟨j', hj'⟩ := Fin.exists_succAbove_eq hij.symm
    have e1 : (Function.update b j s) ∘ i.succAbove = Function.update (b ∘ i.succAbove) j' s := by
      rw [← hj']
      exact Function.update_comp_eq_of_injective b Fin.succAbove_right_injective j' s
    have e2 : (Function.update a j s) ∘ i.succAbove = Function.update (a ∘ i.succAbove) j' s := by
      rw [← hj']
      exact Function.update_comp_eq_of_injective a Fin.succAbove_right_injective j' s
    have l1 : (a ∘ i.succAbove) j' ≤ s := by simpa [hj'] using h1
    have l2 : s ≤ (b ∘ i.succAbove) j' := by simpa [hj'] using h2
    rw [e1, e2, Function.update_of_ne hij, Function.update_of_ne hij,
      integral_box_split _ _ j' s l1 l2 _ (hw i hij).2.integrableOn_Icc,
      integral_box_split _ _ j' s l1 l2 _ (hw i hij).1.integrableOn_Icc]
    ring

/-- Gauss on a box for a field continuously differentiable at every point of the closed box. -/
theorem box_gauss_at (w : Fin (n + 1) → Pt n → ℝ) (a b : Pt n) (hab : a ≤ b)
    (hw : ∀ i, ∀ x ∈ Icc a b, ContDiffAt ℝ 1 (w i) x) :
    ∫ x in Icc a b, ∑ i, pd i (w i) x = boxFlux a b w := by
  have c : ContinuousOn (fun x => ∑ i, pd i (w i) x) (Icc a b) := by
    refine continuousOn_finsetSum _ fun i _ x hx => ?_
    exact (contDiffAt_pd (m := 0) (hw i x hx) (by norm_num) i).continuousAt.continuousWithinAt
  exact integral_divergence_of_hasFDerivAt_off_countable' a b hab w (fun i x => fderiv ℝ (w i) x) ∅ countable_empty
    (fun i x hx => (hw i x hx).continuousAt.continuousWithinAt)
    (fun x hx i => ((hw i x (by
      rw [← pi_univ_Icc]
      exact fun k hk => Ioo_subset_Icc_self (hx.1 k hk))).differentiableAt one_ne_zero).hasFDerivAt)
    c.integrableOn_Icc

/-- The open box with corners `c`, `d`. -/
def openBox (c d : Pt n) : Set (Pt n) :=
  Set.pi univ fun k => Ioo (c k) (d k)

theorem openBox_subset (c d : Pt n) : openBox c d ⊆ Icc c d := by
  rw [← pi_univ_Icc]
  exact pi_mono fun _ _ => Ioo_subset_Icc_self

theorem integrableOn_div_punctured (w : Fin (n + 1) → Pt n → ℝ) (a b c d : Pt n)
    (hw : ∀ i, ∀ x ∈ Icc a b, x ∉ openBox c d → ContDiffAt ℝ 1 (w i) x) :
    IntegrableOn (fun x => ∑ i, pd i (w i) x) (Icc a b \ openBox c d) := by
  have k : IsCompact (Icc a b \ openBox c d) :=
    isCompact_Icc.diff (isOpen_set_pi finite_univ fun _ _ => isOpen_Ioo)
  have cont : ContinuousOn (fun x => ∑ i, pd i (w i) x) (Icc a b \ openBox c d) := by
    refine continuousOn_finsetSum _ fun i _ x hx => ?_
    exact (contDiffAt_pd (m := 0) (hw i x hx.1 hx.2) (by norm_num) i).continuousAt.continuousWithinAt
  exact cont.integrableOn_compact k

/-- **Gauss on a box with a box removed.** The field need be continuously differentiable only outside the open
inner box, so anything may happen inside it. The volume integral is the flux through the outer faces minus the
flux through the inner faces (both counted along the outward normals of their own boxes).

Hypotheses: `hw` is F1; `hac`, `hcd`, `hdb` nest the boxes.
Register: F1. -/
theorem punctured_box_gauss (w : Fin (n + 1) → Pt n → ℝ) (a b c d : Pt n) (hac : a ≤ c) (hcd : c ≤ d)
    (hdb : d ≤ b) (hw : ∀ i, ∀ x ∈ Icc a b, x ∉ openBox c d → ContDiffAt ℝ 1 (w i) x) :
    ∫ x in Icc a b \ Icc c d, ∑ i, pd i (w i) x = boxFlux a b w - boxFlux c d w := by
  have main : ∀ (s : Finset (Fin (n + 1))) (a b : Pt n), a ≤ c → d ≤ b →
      (∀ k, k ∉ s → a k = c k ∧ b k = d k) →
      (∀ i, ∀ x ∈ Icc a b, x ∉ openBox c d → ContDiffAt ℝ 1 (w i) x) →
      ∫ x in Icc a b \ Icc c d, ∑ i, pd i (w i) x = boxFlux a b w - boxFlux c d w := by
    intro s
    induction s using Finset.induction with
    | empty =>
      intro a b _ _ h _
      have ea : a = c := funext fun k => (h k (Finset.notMem_empty k)).1
      have eb : b = d := funext fun k => (h k (Finset.notMem_empty k)).2
      rw [ea, eb, sdiff_self, sub_self]
      exact setIntegral_empty
    | insert j s _ ih =>
      intro a b hac hdb h hw
      set g : Pt n → ℝ := fun x => ∑ i, pd i (w i) x with hg
      have hab : a ≤ b := hac.trans (hcd.trans hdb)
      have faces : ∀ (a' : Pt n), a' ≤ c → a ≤ a' → ∀ i, i ≠ j →
          ContinuousOn (fun y => w i (i.insertNth (a' i) y)) (Icc (a' ∘ i.succAbove) (b ∘ i.succAbove)) ∧
          ContinuousOn (fun y => w i (i.insertNth (b i) y)) (Icc (a' ∘ i.succAbove) (b ∘ i.succAbove)) := by
        intro a' ha' haa i _
        have hab' : a' ≤ b := ha'.trans (hcd.trans hdb)
        have key : ∀ t : ℝ, (t = a' i ∨ t = b i) →
            ContinuousOn (fun y => w i (i.insertNth t y)) (Icc (a' ∘ i.succAbove) (b ∘ i.succAbove)) := by
          intro t ht y hy
          have mem : i.insertNth t y ∈ Icc a' b := by
            refine Fin.insertNth_mem_Icc.2 ⟨?_, hy⟩
            rcases ht with rfl | rfl
            · exact ⟨le_rfl, hab' i⟩
            · exact ⟨hab' i, le_rfl⟩
          have out : i.insertNth t y ∉ openBox c d := by
            intro hm
            have := hm i (mem_univ i)
            rw [Fin.insertNth_apply_same] at this
            rcases ht with rfl | rfl
            · exact absurd (this.1.trans_le (ha' i)) (lt_irrefl _)
            · exact absurd ((hdb i).trans_lt this.2) (lt_irrefl _)
          have cw := (hw i _ ⟨haa.trans mem.1, mem.2⟩ out).continuousAt
          have ci : Continuous (fun y : Fin n → ℝ => i.insertNth (α := fun _ => ℝ) t y) :=
            Continuous.finInsertNth i continuous_const continuous_id
          exact (cw.comp (f := fun y : Fin n → ℝ => i.insertNth (α := fun _ => ℝ) t y)
            ci.continuousAt).continuousWithinAt
        exact ⟨key _ (Or.inl rfl), key _ (Or.inr rfl)⟩
      -- the three slabs
      set a1 : Pt n := Function.update a j (c j) with ha1
      set bl : Pt n := Function.update b j (c j) with hbl
      set bm : Pt n := Function.update b j (d j) with hbm
      set au : Pt n := Function.update a j (d j) with hau
      have aa1 : a ≤ a1 := by
        intro k
        rcases eq_or_ne k j with rfl | hk
        · simpa [ha1] using hac k
        · simp [ha1, hk]
      have a1c : a1 ≤ c := by
        intro k
        rcases eq_or_ne k j with rfl | hk
        · simp [ha1]
        · simpa [ha1, hk] using hac k
      have dbm : d ≤ bm := by
        intro k
        rcases eq_or_ne k j with rfl | hk
        · simp [hbm]
        · simpa [hbm, hk] using hdb k
      have bmb : bm ≤ b := by
        intro k
        rcases eq_or_ne k j with rfl | hk
        · simpa [hbm] using hdb k
        · simp [hbm, hk]
      have abl : a ≤ bl := by
        intro k
        rcases eq_or_ne k j with rfl | hk
        · simpa [hbl] using hac k
        · simpa [hbl, hk] using hab k
      have blb : bl ≤ b := by
        intro k
        rcases eq_or_ne k j with rfl | hk
        · simpa [hbl] using (hcd k).trans (hdb k)
        · simp [hbl, hk]
      have aau : a ≤ au := by
        intro k
        rcases eq_or_ne k j with rfl | hk
        · simpa [hau] using (hac k).trans (hcd k)
        · simp [hau, hk]
      have aub : au ≤ b := by
        intro k
        rcases eq_or_ne k j with rfl | hk
        · simpa [hau] using hdb k
        · simpa [hau, hk] using hab k
      have outL : ∀ x ∈ Icc a bl, x ∉ openBox c d := by
        intro x hx hm
        have u := hx.2 j
        simp only [hbl, Function.update_self] at u
        exact absurd ((hm j (mem_univ j)).1.trans_le u) (lt_irrefl _)
      have outU : ∀ x ∈ Icc au b, x ∉ openBox c d := by
        intro x hx hm
        have l := hx.1 j
        simp only [hau, Function.update_self] at l
        exact absurd (l.trans_lt (hm j (mem_univ j)).2) (lt_irrefl _)
      have gL : ∫ x in Icc a bl, g x = boxFlux a bl w :=
        box_gauss_at w a bl abl fun i x hx => hw i x ⟨hx.1, hx.2.trans blb⟩ (outL x hx)
      have gU : ∫ x in Icc au b, g x = boxFlux au b w :=
        box_gauss_at w au b aub fun i x hx => hw i x ⟨aau.trans hx.1, hx.2⟩ (outU x hx)
      have gM : ∫ x in Icc a1 bm \ Icc c d, g x = boxFlux a1 bm w - boxFlux c d w := by
        refine ih a1 bm a1c dbm (fun k hk => ?_) fun i x hx => hw i x ⟨aa1.trans hx.1, hx.2.trans bmb⟩
        rcases eq_or_ne k j with rfl | hkj
        · simp [ha1, hbm]
        · have := h k (by simp [hkj, hk])
          simp [ha1, hbm, hkj, this]
      -- the integrand with the inner box removed
      set f : Pt n → ℝ := (Icc c d)ᶜ.indicator g with hf
      have fint : IntegrableOn f (Icc a b) := by
        rw [IntegrableOn, hf, integrable_indicator_iff measurableSet_Icc.compl, IntegrableOn,
          Measure.restrict_restrict measurableSet_Icc.compl]
        exact (integrableOn_div_punctured w a b c d hw).mono_set
          fun x hx => ⟨hx.2, fun hm => hx.1 (openBox_subset c d hm)⟩
      have toF : ∀ S : Set (Pt n), ∫ x in S, f x = ∫ x in S \ Icc c d, g x := by
        intro S
        rw [hf, setIntegral_indicator measurableSet_Icc.compl, Set.sdiff_eq]
      have noCut : ∀ (S : Set (Pt n)) (t : ℝ), MeasurableSet S → (∀ x ∈ S, x ∈ Icc c d → x j = t) →
          ∫ x in S, f x = ∫ x in S, g x := by
        intro S t hS hx
        refine setIntegral_congr_ae hS ?_
        have z : volume {x : Pt n | x j = t} = 0 := by
          rw [volume_pi]
          exact Measure.pi_hyperplane (fun _ : Fin (n + 1) => (volume : Measure ℝ)) j t
        filter_upwards [measure_eq_zero_iff_ae_notMem.1 z] with x h1 h2
        exact indicator_of_mem (fun hm => h1 (hx x h2 hm)) g
      have fL : ∫ x in Icc a bl, f x = ∫ x in Icc a bl, g x := by
        refine noCut _ (c j) measurableSet_Icc fun x hx hm => ?_
        have u := hx.2 j
        simp only [hbl, Function.update_self] at u
        exact le_antisymm u (hm.1 j)
      have fU : ∫ x in Icc au b, f x = ∫ x in Icc au b, g x := by
        refine noCut _ (d j) measurableSet_Icc fun x hx hm => ?_
        have l := hx.1 j
        simp only [hau, Function.update_self] at l
        exact le_antisymm (hm.2 j) l
      have s1 := integral_box_split a b j (c j) (hac j) ((hcd j).trans (hdb j)) f fint
      have j1 : a1 j ≤ d j := by simpa [ha1] using hcd j
      have s2 := integral_box_split a1 b j (d j) j1 (hdb j) f (fint.mono_set (Icc_subset_Icc aa1 le_rfl))
      have eau : Function.update a1 j (d j) = au := by rw [ha1, hau, Function.update_idem]
      rw [eau, ← hbm] at s2
      rw [← hbl, ← ha1, s2, fL, fU, toF, toF, gL, gU, gM] at s1
      have t1 := boxFlux_split w a b j (c j) (hac j) ((hcd j).trans (hdb j)) (faces a hac le_rfl)
      have t2 := boxFlux_split w a1 b j (d j) j1 (hdb j) (faces a1 a1c aa1)
      rw [eau, ← hbm] at t2
      rw [← hbl, ← ha1, t2] at t1
      rw [s1, t1]
      ring
  exact main Finset.univ a b hac hdb (fun k hk => absurd (Finset.mem_univ k) hk) hw

/-- A field bounded near a point sends no flux through a cube shrinking to that point, in dimension two or more. -/
theorem boxFlux_cube_tendsto_zero (w : Fin (n + 2) → Pt (n + 1) → ℝ) (p : Pt (n + 1)) (M : ℝ)
    (hM : ∀ᶠ x in 𝓝 p, x ≠ p → ∀ i, ‖w i x‖ ≤ M) :
    Tendsto (fun ε : ℝ => boxFlux (p - fun _ => ε) (p + fun _ => ε) w) (𝓝[>] 0) (𝓝 0) := by
  obtain ⟨δ, δ0, hδ⟩ := Metric.eventually_nhds_iff.1 hM
  have bound : ∀ᶠ ε in 𝓝[>] (0 : ℝ),
      ‖boxFlux (p - fun _ => ε) (p + fun _ => ε) w‖ ≤ ∑ _i : Fin (n + 2), 2 * (M * (2 * ε) ^ (n + 1)) := by
    filter_upwards [Ioo_mem_nhdsGT δ0] with ε hε
    unfold boxFlux
    refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ => ?_)
    set a : Pt (n + 1) := p - fun _ => ε with ha
    set b : Pt (n + 1) := p + fun _ => ε with hb
    have vol : volume.real (Icc (a ∘ i.succAbove) (b ∘ i.succAbove)) = (2 * ε) ^ (n + 1) := by
      have le : a ∘ i.succAbove ≤ b ∘ i.succAbove := by
        intro k
        simp only [Function.comp, ha, hb, Pi.sub_apply, Pi.add_apply]
        linarith [hε.1]
      have e : ∀ k, (b ∘ i.succAbove) k - (a ∘ i.succAbove) k = 2 * ε := by
        intro k
        simp only [Function.comp, ha, hb, Pi.sub_apply, Pi.add_apply]
        ring
      rw [measureReal_def, Real.volume_Icc_pi_toReal le]
      simp only [e]
      rw [Finset.prod_const, Finset.card_univ, Fintype.card_fin]
    have face : ∀ t : ℝ, (t = p i - ε ∨ t = p i + ε) →
        ‖∫ y in Icc (a ∘ i.succAbove) (b ∘ i.succAbove), w i (i.insertNth t y)‖ ≤ M * (2 * ε) ^ (n + 1) := by
      intro t ht
      rw [← vol]
      refine norm_setIntegral_le_of_norm_le_const isCompact_Icc.measure_lt_top fun y hy => ?_
      have near : ∀ k, |i.insertNth (α := fun _ => ℝ) t y k - p k| ≤ ε := by
        intro k
        rcases eq_or_ne k i with rfl | hk
        · rw [Fin.insertNth_apply_same]
          rcases ht with rfl | rfl
          · simp [abs_of_pos hε.1]
          · simp [abs_of_pos hε.1]
        · obtain ⟨k', rfl⟩ := Fin.exists_succAbove_eq hk
          rw [Fin.insertNth_apply_succAbove]
          have l := hy.1 k'
          have u := hy.2 k'
          simp only [Function.comp, ha, hb, Pi.sub_apply, Pi.add_apply] at l u
          rw [abs_le]
          constructor <;> linarith
      refine hδ ?_ ?_ i
      · refine lt_of_le_of_lt ((dist_pi_le_iff hε.1.le).2 fun k => ?_) hε.2
        rw [Real.dist_eq]
        exact near k
      · intro h
        have := congrFun h i
        rw [Fin.insertNth_apply_same] at this
        rcases ht with rfl | rfl
        · linarith [hε.1]
        · linarith [hε.1]
    have e1 : b i = p i + ε := rfl
    have e2 : a i = p i - ε := rfl
    rw [e1, e2, two_mul]
    exact (norm_sub_le _ _).trans (add_le_add (face _ (Or.inr rfl)) (face _ (Or.inl rfl)))
  refine squeeze_zero_norm' bound ?_
  have c : Continuous (fun ε : ℝ => ∑ _i : Fin (n + 2), 2 * (M * (2 * ε) ^ (n + 1))) := by fun_prop
  have := c.tendsto 0
  simp only [mul_zero, zero_pow (Nat.succ_ne_zero n), Finset.sum_const_zero] at this
  exact this.mono_left nhdsWithin_le_nhds

/-- **Gauss around a bounded singularity.** For a field continuously differentiable on the box except at an interior
point `p`, and bounded near `p`, the integral of the divergence over the box with a cube of half-width `ε` about
`p` removed tends to the flux through the outer faces alone: the point contributes nothing.

Hypotheses: `hw`, `hM` are F1; `hp` places the point inside the box.
Register: F1. -/
theorem punctured_box_gauss_tendsto (w : Fin (n + 2) → Pt (n + 1) → ℝ) (a b p : Pt (n + 1))
    (hp : ∀ k, a k < p k ∧ p k < b k) (hw : ∀ i, ∀ x ∈ Icc a b, x ≠ p → ContDiffAt ℝ 1 (w i) x)
    (M : ℝ) (hM : ∀ᶠ x in 𝓝 p, x ≠ p → ∀ i, ‖w i x‖ ≤ M) :
    Tendsto (fun ε : ℝ => ∫ x in Icc a b \ Icc (p - fun _ => ε) (p + fun _ => ε), ∑ i, pd i (w i) x)
      (𝓝[>] 0) (𝓝 (boxFlux a b w)) := by
  have lim := (boxFlux_cube_tendsto_zero w p M hM).const_sub (boxFlux a b w)
  rw [sub_zero] at lim
  refine lim.congr' ?_
  have small : ∀ᶠ ε in 𝓝 (0 : ℝ), ∀ k, ε < p k - a k ∧ ε < b k - p k :=
    eventually_all.2 fun k => (eventually_lt_nhds (sub_pos.2 (hp k).1)).and
      (eventually_lt_nhds (sub_pos.2 (hp k).2))
  filter_upwards [small.filter_mono nhdsWithin_le_nhds, self_mem_nhdsWithin] with ε h (ε0 : 0 < ε)
  refine (punctured_box_gauss w a b _ _ (fun k => ?_) (fun k => ?_) (fun k => ?_) fun i x hx out => ?_).symm
  · simp only [Pi.sub_apply]
    linarith [(h k).1]
  · simp only [Pi.sub_apply, Pi.add_apply]
    linarith
  · simp only [Pi.add_apply]
    linarith [(h k).2]
  · refine hw i x hx fun e => out ?_
    subst e
    intro k _
    simp only [Pi.sub_apply, Pi.add_apply]
    exact ⟨by linarith, by linarith⟩

/-- If moreover the divergence is integrable on the whole box, its integral is the flux through the faces.

Hypotheses: `hw`, `hM`, `hint` are F1; `hp` places the point inside the box.
Register: F1. -/
theorem box_gauss_bounded_singularity (w : Fin (n + 2) → Pt (n + 1) → ℝ) (a b p : Pt (n + 1))
    (hp : ∀ k, a k < p k ∧ p k < b k) (hw : ∀ i, ∀ x ∈ Icc a b, x ≠ p → ContDiffAt ℝ 1 (w i) x)
    (M : ℝ) (hM : ∀ᶠ x in 𝓝 p, x ≠ p → ∀ i, ‖w i x‖ ≤ M)
    (hint : IntegrableOn (fun x => ∑ i, pd i (w i) x) (Icc a b)) :
    ∫ x in Icc a b, ∑ i, pd i (w i) x = boxFlux a b w := by
  set g : Pt (n + 1) → ℝ := fun x => ∑ i, pd i (w i) x with hg
  refine tendsto_nhds_unique ?_ (punctured_box_gauss_tendsto w a b p hp hw M hM)
  have e : ∀ ε : ℝ, ∫ x in Icc a b \ Icc (p - fun _ => ε) (p + fun _ => ε), g x
      = ∫ x in Icc a b, (Icc (p - fun _ => ε) (p + fun _ => ε))ᶜ.indicator g x := by
    intro ε
    rw [setIntegral_indicator measurableSet_Icc.compl, Set.sdiff_eq]
  change Tendsto (fun ε : ℝ => ∫ x in Icc a b \ Icc (p - fun _ => ε) (p + fun _ => ε), g x) (𝓝[>] 0)
    (𝓝 (∫ x in Icc a b, g x))
  simp only [e]
  refine tendsto_integral_filter_of_dominated_convergence (fun x => ‖g x‖)
    (Eventually.of_forall fun ε => hint.aestronglyMeasurable.indicator measurableSet_Icc.compl)
    (Eventually.of_forall fun ε => Eventually.of_forall fun x => norm_indicator_le_norm_self _ _) hint.norm ?_
  have z : volume ({p} : Set (Pt (n + 1))) = 0 := measure_singleton p
  filter_upwards [ae_restrict_of_ae (measure_eq_zero_iff_ae_notMem.1 z)] with x hx
  have : x ≠ p := hx
  obtain ⟨k, hk⟩ := Function.ne_iff.1 this
  refine tendsto_const_nhds.congr' ?_
  have small : ∀ᶠ ε in 𝓝 (0 : ℝ), ε < |x k - p k| := eventually_lt_nhds (abs_pos.2 (sub_ne_zero.2 hk))
  filter_upwards [small.filter_mono nhdsWithin_le_nhds] with ε h
  refine (indicator_of_mem (fun hm => ?_) g).symm
  have l := hm.1 k
  have u := hm.2 k
  simp only [Pi.sub_apply, Pi.add_apply] at l u
  exact absurd h (not_lt.2 (abs_le.2 ⟨by linarith, by linarith⟩))

end AimProofs.Core
