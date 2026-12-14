/- Copyright (C) 2026 Eric Brown -/
/-
The certificate checker of `AimProofs.Certify.Checker`, over any field with interval enclosures of its value and
Jacobian. The far field is not part of the checker: that every zero lies in the certificate's domain is a hypothesis
of soundness, proved separately for each class of densities.
-/
import AimProofs.CertifyChecker

open Matrix Set

namespace AimProofs.Densities

open AimProofs.Certify

variable {n : ℕ}

/-- A vector field with symmetric Jacobian and verified enclosures over rational boxes. -/
structure Field (n : ℕ) where
  grad : (Fin n → ℝ) → Fin n → ℝ
  hess : (Fin n → ℝ) → Matrix (Fin n) (Fin n) ℝ
  gradIv : QBox n → Fin n → Iv
  hessIv : QBox n → Fin n → Fin n → Iv
  deriv : ∀ x, HasFDerivAt grad (jac (hess x)) x
  mem_grad : ∀ (B : QBox n) (x), x ∈ B.set → ∀ i, Iv.Mem (grad x i) (gradIv B i)
  mem_hess : ∀ (B : QBox n) (x), x ∈ B.set → ∀ i j, Iv.Mem (hess x i j) (hessIv B i j)

namespace Field

variable (F : Field n)

/-- `q` times an enclosure, without evaluating the enclosure when `q = 0`. -/
def lin (q : ℚ) (I : Unit → Iv) : Iv := if q = 0 then Iv.pt 0 else Iv.smul q (I ())

theorem mem_lin (q : ℚ) {x : ℝ} {I : Unit → Iv} (h : Iv.Mem x (I ())) : Iv.Mem ((q : ℝ) * x) (lin q I) := by
  unfold lin
  split_ifs with c
  · simpa [c] using Iv.mem_pt 0
  · exact Iv.mem_smul q h

/-- Enclosure of `Σ u k grad k` at a rational point. -/
def combIv (u c : Fin n → ℚ) : Iv := Iv.sum fun k => lin (u k) fun _ => F.gradIv (QBox.point c) k

/-- Enclosure of `Σ u k hess k j` over a box. -/
def rowIv (u : Fin n → ℚ) (B : QBox n) (j : Fin n) : Iv := Iv.sum fun k => lin (u k) fun _ => F.hessIv B k j

/-- The spread term of the mean value test; directions of zero width are not evaluated. -/
def spread (u : Fin n → ℚ) (B : QBox n) : ℚ := ∑ j, if B.rad j = 0 then 0 else Iv.mag (F.rowIv u B j) * B.rad j

theorem spread_eq (u : Fin n → ℚ) (B : QBox n) : F.spread u B = ∑ j, Iv.mag (F.rowIv u B j) * B.rad j := by
  refine Finset.sum_congr rfl fun j _ => ?_
  split_ifs with h
  · rw [h, mul_zero]
  · rfl

theorem mem_combIv (C : Fin n → Fin n → ℚ) (c : Fin n → ℚ) (i : Fin n) :
    Iv.Mem ((rm C *ᵥ F.grad (rv c)) i) (F.combIv (C i) c) :=
  Iv.mem_sum fun k => mem_lin (C i k) (F.mem_grad _ _ (QBox.mid_mem_point c) k)

theorem mem_rowIv (C : Fin n → Fin n → ℚ) {B : QBox n} {x : Fin n → ℝ} (hx : x ∈ B.set) (i j : Fin n) :
    Iv.Mem ((rm C * F.hess x) i j) (F.rowIv (C i) B j) :=
  Iv.mem_sum fun k => mem_lin (C i k) (F.mem_hess _ _ hx k j)

/-- The Krawczyk test. -/
def checkZero (K : KCert n) : Bool :=
  decide (∀ i, 0 < K.B.rad i ∧ Iv.mag (F.combIv (K.C i) K.B.mid) +
    ∑ j, Iv.mag (Iv.add (Iv.pt (if i = j then 1 else 0)) (Iv.neg (F.rowIv (K.C i) K.B j))) * K.B.rad j < K.B.rad i)

/-- Enclosure of `Pᵀ hess P` over the box. -/
def congIv (K : KCert n) (i j : Fin n) : Iv :=
  Iv.sum fun k => Iv.sum fun l => lin (K.P k i * K.P l j) fun _ => F.hessIv K.B k l

/-- The dominance test for the inertia. -/
def checkInertia (K : KCert n) : Bool :=
  decide (∀ i, ∑ j ∈ Finset.univ.erase i, Iv.mag (F.congIv K i j) < Iv.mig (F.congIv K i i))

def pos (K : KCert n) : ℕ := (Finset.univ.filter fun i => 0 < (F.congIv K i i).lo).card

def neg (K : KCert n) : ℕ := (Finset.univ.filter fun i => (F.congIv K i i).hi < 0).card

theorem checkZero_sound {K : KCert n} (h : F.checkZero K = true) : ∃! x, x ∈ K.B.set ∧ F.grad x = 0 := by
  have h' := of_decide_eq_true h
  rw [K.B.set_eq_box]
  refine (krawczyk (F := F.grad) (J := F.hess) (C := rm K.C) (y := rv fun i => Iv.mag (F.combIv (K.C i) K.B.mid))
    (M := rm fun i j => Iv.mag (Iv.add (Iv.pt (if i = j then 1 else 0)) (Iv.neg (F.rowIv (K.C i) K.B j))))
    (fun i => ?_) (fun x _ => F.deriv x) (fun i => ?_) (fun x hx i j => ?_) (fun i => ?_)).1
  · exact Rat.cast_pos.2 (h' i).1
  · exact Iv.abs_le_mag (F.mem_combIv K.C K.B.mid i)
  · rw [← K.B.set_eq_box] at hx
    have a := Iv.mem_add (Iv.mem_pt (if i = j then 1 else 0)) (Iv.mem_neg (F.mem_rowIv K.C hx i j))
    have e : (1 - rm K.C * F.hess x) i j = (((if i = j then 1 else 0) : ℚ) : ℝ) + -((rm K.C * F.hess x) i j) := by
      rw [Matrix.sub_apply, Matrix.one_apply, ← sub_eq_add_neg]
      split_ifs <;> simp
    rw [e]
    exact Iv.abs_le_mag a
  · have := Rat.cast_lt (K := ℝ).2 (h' i).2
    push_cast at this
    exact this

theorem checkInertia_sound {K : KCert n} (h : F.checkInertia K = true) {x : Fin n → ℝ} (hx : x ∈ K.B.set)
    (hH : (F.hess x).IsHermitian) : (F.hess x).det ≠ 0 ∧ numPos hH = F.pos K ∧ numNeg hH = F.neg K := by
  have h' := of_decide_eq_true h
  set Q := (rm K.P)ᵀ * F.hess x * rm K.P with hQ
  have mem : ∀ i j, Iv.Mem (Q i j) (F.congIv K i j) := by
    intro i j
    have e : Q i j = ∑ k, ∑ l, ((K.P k i * K.P l j : ℚ) : ℝ) * F.hess x k l := by
      simp only [hQ, Matrix.mul_apply, Matrix.transpose_apply, Finset.sum_mul]
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun l _ => ?_
      simp only [rm, Matrix.of_apply, Rat.cast_mul]
      ring
    rw [e]
    exact Iv.mem_sum fun k => Iv.mem_sum fun l => mem_lin _ (F.mem_hess _ _ hx k l)
  have dom : ∀ i, ∑ j ∈ Finset.univ.erase i, |Q i j| < |Q i i| := by
    intro i
    refine (Finset.sum_le_sum fun j _ => Iv.abs_le_mag (mem i j)).trans_lt ?_
    refine lt_of_lt_of_le ?_ (Iv.mig_le_abs (mem i i))
    have := Rat.cast_lt (K := ℝ).2 (h' i)
    rwa [Rat.cast_sum] at this
  have sign : ∀ i, (0 < Q i i ↔ 0 < (F.congIv K i i).lo) ∧ (Q i i < 0 ↔ (F.congIv K i i).hi < 0) := by
    intro i
    have hm : (0 : ℚ) < Iv.mig (F.congIv K i i) := by
      refine lt_of_le_of_lt (Finset.sum_nonneg fun j _ => ?_) (h' i)
      exact Rat.cast_nonneg.1 ((abs_nonneg _).trans (Iv.abs_le_mag (mem i j)))
    have hle : (F.congIv K i i).lo ≤ (F.congIv K i i).hi := Rat.cast_le.1 ((mem i i).1.trans (mem i i).2)
    rcases lt_max_iff.1 hm with hlo | hhi
    · have a : 0 < Q i i := lt_of_lt_of_le (Rat.cast_pos.2 hlo) (mem i i).1
      exact ⟨iff_of_true a hlo, iff_of_false (not_lt.2 a.le) (not_lt.2 (hlo.le.trans hle))⟩
    · have hhi' : (F.congIv K i i).hi < 0 := neg_pos.1 hhi
      have a : Q i i < 0 := lt_of_le_of_lt (mem i i).2 (by exact_mod_cast hhi')
      exact ⟨iff_of_false (not_lt.2 a.le) (not_lt.2 (hle.trans hhi'.le)), iff_of_true a hhi'⟩
  obtain ⟨-, h2, h3, h4⟩ := inertia_of_diagonally_dominant hH dom
  refine ⟨h2, ?_, ?_⟩
  · rw [h3, Field.pos, ← Set.ncard_coe_finset]
    refine congrArg Set.ncard (Set.ext fun i => ?_)
    rw [Finset.coe_filter]
    simpa using (sign i).1
  · rw [h4, Field.neg, ← Set.ncard_coe_finset]
    refine congrArg Set.ncard (Set.ext fun i => ?_)
    rw [Finset.coe_filter]
    simpa using (sign i).2

/-- The checker of a subdivision tree over the cell `B`. -/
def checkTree (ks : List (KCert n)) : QBox n → Tree n → Bool
  | B, .excl i => decide (0 < Iv.mig (F.gradIv B i))
  | B, .mv u => decide (F.spread u B < Iv.mig (F.combIv u B.mid))
  | B, .inK k =>
    match ks[k]? with
    | some K => decide (∀ i, K.B.lo i ≤ B.lo i ∧ B.hi i ≤ K.B.hi i)
    | none => false
  | B, .split d s l r =>
    checkTree ks ⟨B.lo, Function.update B.hi d s⟩ l && checkTree ks ⟨Function.update B.lo d s, B.hi⟩ r

theorem checkTree_sound (ks : List (KCert n)) :
    ∀ (T : Tree n) (B : QBox n), F.checkTree ks B T = true → ∀ x ∈ B.set, F.grad x = 0 → ∃ K ∈ ks, x ∈ K.B.set := by
  intro T
  induction T with
  | excl i =>
    intro B h x hx ex
    have h' : 0 < Iv.mig (F.gradIv B i) := of_decide_eq_true h
    have a := Iv.mig_le_abs (F.mem_grad B x hx i)
    rw [ex, Pi.zero_apply, abs_zero] at a
    exact absurd (Rat.cast_pos.2 h') (not_lt.2 a)
  | mv u =>
    intro B h x hx ex
    have h0 : F.spread u B < Iv.mig (F.combIv u B.mid) := of_decide_eq_true h
    rw [F.spread_eq] at h0
    have h' := Rat.cast_lt (K := ℝ).2 h0
    rw [Rat.cast_sum] at h'
    simp only [Rat.cast_mul] at h'
    rcases Nat.eq_zero_or_pos n with hn | hn
    · subst hn
      have a := Iv.mig_le_abs (show Iv.Mem 0 (F.combIv u B.mid) by simp [Field.combIv, Iv.sum, Iv.Mem])
      rw [abs_zero] at a
      simp only [Finset.univ_eq_empty, Finset.sum_empty] at h'
      exact absurd h' (not_lt.2 a)
    let C : Fin n → Fin n → ℚ := fun _ => u
    have hx' := hx
    rw [B.set_eq_box] at hx'
    refine absurd ex (no_zero_of_derivative_bound (F := F.grad) (J := F.hess) (c := rv B.mid) (r := rv B.rad)
      (C := rm C) (G := rm fun _ j => Iv.mag (F.rowIv u B j)) (fun w _ => F.deriv w)
      (fun w hw i j => ?_) ⟨0, hn⟩ ?_ x hx')
    · rw [← B.set_eq_box] at hw
      exact Iv.abs_le_mag (F.mem_rowIv C hw i j)
    · exact lt_of_lt_of_le h' (Iv.mig_le_abs (F.mem_combIv C B.mid ⟨0, hn⟩))
  | inK k =>
    intro B h x hx _
    simp only [checkTree] at h
    split at h
    · rename_i K hK
      refine ⟨K, List.mem_of_getElem? hK, fun i => ?_⟩
      have := (of_decide_eq_true h) i
      exact ⟨(Rat.cast_le.2 this.1).trans (hx i).1, (hx i).2.trans (Rat.cast_le.2 this.2)⟩
    · exact absurd h Bool.false_ne_true
  | split d s l r ihl ihr =>
    intro B h x hx ex
    simp only [checkTree, Bool.and_eq_true] at h
    rcases le_total (x d) (s : ℝ) with hs | hs
    · refine ihl _ h.1 x (fun i => ⟨(hx i).1, ?_⟩) ex
      by_cases hi : i = d
      · subst hi
        simpa using hs
      · simpa [Function.update_of_ne hi] using (hx i).2
    · refine ihr _ h.2 x (fun i => ⟨?_, (hx i).2⟩) ex
      by_cases hi : i = d
      · subst hi
        simpa using hs
      · simpa [Function.update_of_ne hi] using (hx i).1

/-- A split node is accepted if its two halves are: this lets a large tree be checked in pieces. -/
theorem checkTree_split {ks : List (KCert n)} {B : QBox n} {d : Fin n} {s : ℚ} {l r : Tree n} {hi lo : Fin n → ℚ}
    (e1 : Function.update B.hi d s = hi) (e2 : Function.update B.lo d s = lo)
    (h1 : F.checkTree ks ⟨B.lo, hi⟩ l = true) (h2 : F.checkTree ks ⟨lo, B.hi⟩ r = true) :
    F.checkTree ks B (.split d s l r) = true := by
  subst e1 e2
  simp only [checkTree, h1, h2, Bool.and_true]

/-- The isolating boxes: each passes the Krawczyk and the inertia test and they are pairwise disjoint. -/
def checkBoxes (ks : List (KCert n)) : Bool :=
  ks.all (fun K => F.checkZero K && F.checkInertia K) &&
  decide (∀ k l : Fin ks.length, k ≠ l → ∃ i, (ks.get k).B.hi i < (ks.get l).B.lo i ∨
    (ks.get l).B.hi i < (ks.get k).B.lo i)

/-- **Soundness.** If the boxes and the tree are accepted, then in the domain there is exactly one zero in each
isolating box and no other, nondegenerate with the stated inertia. -/
theorem sound {ks : List (KCert n)} {domain : QBox n} {T : Tree n} (hb : F.checkBoxes ks = true)
    (ht : F.checkTree ks domain T = true) (hH : ∀ x, (F.hess x).IsHermitian) :
    ∃ z : Fin ks.length → (Fin n → ℝ), Function.Injective z ∧
      (∀ x, x ∈ domain.set → F.grad x = 0 → ∃ k, x = z k) ∧
      ∀ k, z k ∈ (ks.get k).B.set ∧ F.grad (z k) = 0 ∧ (F.hess (z k)).det ≠ 0 ∧
        numPos (hH (z k)) = F.pos (ks.get k) ∧ numNeg (hH (z k)) = F.neg (ks.get k) := by
  simp only [checkBoxes, Bool.and_eq_true, decide_eq_true_eq, List.all_eq_true] at hb
  obtain ⟨hK, hdis⟩ := hb
  have one : ∀ k : Fin ks.length, ∃! x, x ∈ (ks.get k).B.set ∧ F.grad x = 0 := fun k =>
    F.checkZero_sound (hK _ (List.get_mem _ _)).1
  choose z hz uniq using fun k => (one k).exists.imp fun x hx =>
    (⟨hx, fun y hy => (one k).unique hy hx⟩ : (x ∈ (ks.get k).B.set ∧ F.grad x = 0) ∧
      ∀ y, y ∈ (ks.get k).B.set ∧ F.grad y = 0 → y = x)
  refine ⟨z, fun k l e => ?_, fun x hx ex => ?_, fun k => ?_⟩
  · by_contra ne
    obtain ⟨i, h | h⟩ := hdis k l ne
    · have a := (hz k).1 i
      have b := (hz l).1 i
      rw [← e] at b
      exact absurd (b.1.trans a.2) (not_le.2 (Rat.cast_lt.2 h))
    · have a := (hz k).1 i
      have b := (hz l).1 i
      rw [← e] at b
      exact absurd (a.1.trans b.2) (not_le.2 (Rat.cast_lt.2 h))
  · obtain ⟨K, hk, hxK⟩ := F.checkTree_sound ks T domain ht x hx ex
    obtain ⟨k, rfl⟩ := List.mem_iff_get.1 hk
    exact ⟨k, uniq k x ⟨hxK, ex⟩⟩
  · have i := F.checkInertia_sound (hK _ (List.get_mem ks k)).2 (hz k).1 (hH (z k))
    exact ⟨(hz k).1, (hz k).2, i.1, i.2⟩

/-- Accepted boxes alone (no tree, so no completeness): one zero in each, distinct, nondegenerate, of the stated
type. -/
theorem sound_boxes {ks : List (KCert n)} (hb : F.checkBoxes ks = true) (hH : ∀ x, (F.hess x).IsHermitian) :
    ∃ z : Fin ks.length → (Fin n → ℝ), Function.Injective z ∧
      ∀ k, z k ∈ (ks.get k).B.set ∧ (∀ x ∈ (ks.get k).B.set, F.grad x = 0 → x = z k) ∧ F.grad (z k) = 0 ∧
        (F.hess (z k)).det ≠ 0 ∧ numPos (hH (z k)) = F.pos (ks.get k) ∧ numNeg (hH (z k)) = F.neg (ks.get k) := by
  simp only [checkBoxes, Bool.and_eq_true, decide_eq_true_eq, List.all_eq_true] at hb
  obtain ⟨hK, hdis⟩ := hb
  have one : ∀ k : Fin ks.length, ∃! x, x ∈ (ks.get k).B.set ∧ F.grad x = 0 := fun k =>
    F.checkZero_sound (hK _ (List.get_mem _ _)).1
  choose z hz uniq using fun k => (one k).exists.imp fun x hx =>
    (⟨hx, fun y hy => (one k).unique hy hx⟩ : (x ∈ (ks.get k).B.set ∧ F.grad x = 0) ∧
      ∀ y, y ∈ (ks.get k).B.set ∧ F.grad y = 0 → y = x)
  refine ⟨z, fun k l e => ?_, fun k => ?_⟩
  · by_contra ne
    obtain ⟨i, h | h⟩ := hdis k l ne
    · have a := (hz k).1 i
      have b := (hz l).1 i
      rw [← e] at b
      exact absurd (b.1.trans a.2) (not_le.2 (Rat.cast_lt.2 h))
    · have a := (hz k).1 i
      have b := (hz l).1 i
      rw [← e] at b
      exact absurd (a.1.trans b.2) (not_le.2 (Rat.cast_lt.2 h))
  · have i := F.checkInertia_sound (hK _ (List.get_mem ks k)).2 (hz k).1 (hH (z k))
    exact ⟨(hz k).1, fun x hx e => uniq k x ⟨hx, e⟩, (hz k).2, i.1, i.2⟩

end Field

end AimProofs.Densities
