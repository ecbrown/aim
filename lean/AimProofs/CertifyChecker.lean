/- Copyright (C) 2026 Eric Brown -/
/-
A certificate for the complete set of critical points of a sum of spherical Gaussians with positive weights, a
checker that the Lean kernel can run, and its soundness. All data are rational; the program that produces a
certificate is not trusted, since the checker computes every enclosure itself.
-/
import AimProofs.CertifyInterval
import AimProofs.CertifyInertia
import AimProofs.CertifyGaussian
import Mathlib.Data.Fintype.Basic

open Matrix Set

namespace AimProofs.Certify

variable {m n : ℕ}

/-- A sum of Gaussians with rational weights, exponents and centres. -/
structure GModel (m n : ℕ) where
  w : Fin m → ℚ
  α : Fin m → ℚ
  A : Fin m → Fin n → ℚ

/-- A box with rational corners. -/
structure QBox (n : ℕ) where
  lo : Fin n → ℚ
  hi : Fin n → ℚ

/-- Casting a rational vector to a real one. -/
def rv (v : Fin n → ℚ) : Fin n → ℝ := fun i => (v i : ℝ)

/-- Casting a rational square array to a real matrix. -/
def rm (M : Fin n → Fin n → ℚ) : Matrix (Fin n) (Fin n) ℝ := Matrix.of fun i j => (M i j : ℝ)

namespace QBox

/-- The points of a box. -/
def set (B : QBox n) : Set (Fin n → ℝ) := {x | ∀ i, (B.lo i : ℝ) ≤ x i ∧ x i ≤ (B.hi i : ℝ)}

/-- The centre. -/
def mid (B : QBox n) : Fin n → ℚ := fun i => (B.lo i + B.hi i) / 2

/-- The half widths. -/
def rad (B : QBox n) : Fin n → ℚ := fun i => (B.hi i - B.lo i) / 2

/-- The box of a single point. -/
def point (c : Fin n → ℚ) : QBox n := ⟨c, c⟩

theorem set_eq_box (B : QBox n) : B.set = box (rv B.mid) (rv B.rad) := by
  ext x
  refine forall_congr' fun i => ?_
  simp only [rv, mid, rad]
  push_cast
  rw [abs_le]
  constructor <;> intro h <;> constructor <;> linarith [h.1, h.2]

theorem mid_mem_point (c : Fin n → ℚ) : rv c ∈ (point c).set := fun _ => ⟨le_rfl, le_rfl⟩

end QBox

namespace GModel

/-- The real weights. -/
def rw' (G : GModel m n) : Fin m → ℝ := fun a => (G.w a : ℝ)

/-- The real exponents. -/
def rα (G : GModel m n) : Fin m → ℝ := fun a => (G.α a : ℝ)

/-- The real centres. -/
def rA (G : GModel m n) : Fin m → Fin n → ℝ := fun a => rv (G.A a)

/-- The function of the model. -/
noncomputable def f (G : GModel m n) : (Fin n → ℝ) → ℝ := gsum G.rw' G.rα G.rA

/-- Its gradient. -/
noncomputable def grad (G : GModel m n) : (Fin n → ℝ) → Fin n → ℝ := ggrad G.rw' G.rα G.rA

/-- Its Hessian. -/
noncomputable def hess (G : GModel m n) : (Fin n → ℝ) → Matrix (Fin n) (Fin n) ℝ := ghess G.rw' G.rα G.rA

/-- Enclosure of `x i - A a i` over a box. -/
def dIv (G : GModel m n) (B : QBox n) (a : Fin m) (i : Fin n) : Iv :=
  Iv.add ⟨B.lo i, B.hi i⟩ (Iv.pt (-G.A a i))

/-- Enclosure of the Gaussian `a` over a box. -/
def gIv (G : GModel m n) (B : QBox n) (a : Fin m) : Iv :=
  Iv.exp (Iv.round (Iv.neg (Iv.smul (G.α a) (Iv.sum fun i => Iv.sq (G.dIv B a i)))))

/-- Enclosure of the gradient over a box. -/
def gradIv (G : GModel m n) (B : QBox n) (i : Fin n) : Iv :=
  Iv.round (Iv.sum fun a => Iv.smul (-(2 * G.w a * G.α a)) (Iv.mul (G.dIv B a i) (G.gIv B a)))

/-- Enclosure of the Hessian over a box. -/
def hessIv (G : GModel m n) (B : QBox n) (i j : Fin n) : Iv :=
  Iv.round (Iv.sum fun a => Iv.mul (Iv.smul (G.w a) (G.gIv B a))
    (Iv.add (Iv.smul (4 * G.α a ^ 2) (if i = j then Iv.sq (G.dIv B a i) else Iv.mul (G.dIv B a i) (G.dIv B a j)))
      (Iv.pt (if i = j then -(2 * G.α a) else 0))))

theorem mem_dIv (G : GModel m n) {B : QBox n} {x : Fin n → ℝ} (hx : x ∈ B.set) (a : Fin m) (i : Fin n) :
    Iv.Mem (x i - G.rA a i) (G.dIv B a i) := by
  have h : Iv.Mem (x i) ⟨B.lo i, B.hi i⟩ := hx i
  have := Iv.mem_add h (Iv.mem_pt (-G.A a i))
  rwa [Rat.cast_neg, ← sub_eq_add_neg] at this

theorem mem_gIv (G : GModel m n) {B : QBox n} {x : Fin n → ℝ} (hx : x ∈ B.set) (a : Fin m) :
    Iv.Mem (gfac G.rα G.rA x a) (G.gIv B a) :=
  Iv.mem_exp (Iv.mem_round (Iv.mem_neg (Iv.mem_smul (G.α a) (Iv.mem_sum fun i => Iv.mem_sq (G.mem_dIv hx a i)))))

theorem mem_gradIv (G : GModel m n) {B : QBox n} {x : Fin n → ℝ} (hx : x ∈ B.set) (i : Fin n) :
    Iv.Mem (G.grad x i) (G.gradIv B i) := by
  refine Iv.mem_round (Iv.mem_sum fun a => ?_)
  have h := Iv.mem_smul (-(2 * G.w a * G.α a)) (Iv.mem_mul (G.mem_dIv hx a i) (G.mem_gIv hx a))
  simpa only [Rat.cast_neg, Rat.cast_mul, Rat.cast_ofNat, GModel.rw', GModel.rα] using h

theorem mem_hessIv (G : GModel m n) {B : QBox n} {x : Fin n → ℝ} (hx : x ∈ B.set) (i j : Fin n) :
    Iv.Mem (G.hess x i j) (G.hessIv B i j) := by
  refine Iv.mem_round (Iv.mem_sum fun a => ?_)
  have d : Iv.Mem ((x i - G.rA a i) * (x j - G.rA a j))
      (if i = j then Iv.sq (G.dIv B a i) else Iv.mul (G.dIv B a i) (G.dIv B a j)) := by
    split_ifs with h
    · subst h
      rw [← pow_two]
      exact Iv.mem_sq (G.mem_dIv hx a i)
    · exact Iv.mem_mul (G.mem_dIv hx a i) (G.mem_dIv hx a j)
  have c : Iv.Mem (if i = j then -(2 * G.rα a) else 0) (Iv.pt (if i = j then -(2 * G.α a) else 0)) := by
    have e : (if i = j then -(2 * G.rα a) else 0) = (((if i = j then -(2 * G.α a) else 0) : ℚ) : ℝ) := by
      split_ifs <;> simp [GModel.rα]
    rw [e]
    exact Iv.mem_pt _
  have h := Iv.mem_mul (Iv.mem_smul (G.w a) (G.mem_gIv hx a)) (Iv.mem_add (Iv.mem_smul (4 * G.α a ^ 2) d) c)
  simpa only [Rat.cast_mul, Rat.cast_pow, Rat.cast_ofNat, GModel.rw', GModel.rα] using h

theorem hasFDerivAt_grad (G : GModel m n) (x : Fin n → ℝ) : HasFDerivAt G.grad (jac (G.hess x)) x :=
  hasFDerivAt_ggrad _ _ _ x

/-- Enclosure of the combination `Σ u k grad k` at a rational point. -/
def combIv (G : GModel m n) (u c : Fin n → ℚ) : Iv :=
  Iv.sum fun k => Iv.smul (u k) (G.gradIv (QBox.point c) k)

/-- Enclosure of the entry `Σ u k hess k j` over a box. -/
def rowIv (G : GModel m n) (u : Fin n → ℚ) (B : QBox n) (j : Fin n) : Iv :=
  Iv.sum fun k => Iv.smul (u k) (G.hessIv B k j)

theorem mem_combIv (G : GModel m n) (C : Fin n → Fin n → ℚ) (c : Fin n → ℚ) (i : Fin n) :
    Iv.Mem ((rm C *ᵥ G.grad (rv c)) i) (G.combIv (C i) c) :=
  Iv.mem_sum fun k => Iv.mem_smul (C i k) (G.mem_gradIv (QBox.mid_mem_point c) k)

theorem mem_rowIv (G : GModel m n) (C : Fin n → Fin n → ℚ) {B : QBox n} {x : Fin n → ℝ} (hx : x ∈ B.set)
    (i j : Fin n) : Iv.Mem ((rm C * G.hess x) i j) (G.rowIv (C i) B j) :=
  Iv.mem_sum fun k => Iv.mem_smul (C i k) (G.mem_hessIv hx k j)

end GModel

/-- One isolating box: the box, the preconditioner `C` of the Krawczyk test and the congruence `P` for the inertia. -/
structure KCert (n : ℕ) where
  B : QBox n
  C : Fin n → Fin n → ℚ
  P : Fin n → Fin n → ℚ

namespace KCert

/-- Bound for `|C grad|` at the centre. -/
def yb (G : GModel m n) (K : KCert n) (i : Fin n) : ℚ := Iv.mag (G.combIv (K.C i) K.B.mid)

/-- Bound for `|1 - C hess|` over the box. -/
def Mb (G : GModel m n) (K : KCert n) (i j : Fin n) : ℚ :=
  Iv.mag (Iv.add (Iv.pt (if i = j then 1 else 0)) (Iv.neg (G.rowIv (K.C i) K.B j)))

/-- The Krawczyk test. -/
def checkZero (G : GModel m n) (K : KCert n) : Bool :=
  decide (∀ i, 0 < K.B.rad i ∧ K.yb G i + ∑ j, K.Mb G i j * K.B.rad j < K.B.rad i)

/-- Enclosure of `Pᵀ hess P` over the box. -/
def congIv (G : GModel m n) (K : KCert n) (i j : Fin n) : Iv :=
  Iv.sum fun k => Iv.sum fun l => Iv.smul (K.P k i * K.P l j) (G.hessIv K.B k l)

/-- The dominance test for the inertia. -/
def checkInertia (G : GModel m n) (K : KCert n) : Bool :=
  decide (∀ i, ∑ j ∈ Finset.univ.erase i, Iv.mag (K.congIv G i j) < Iv.mig (K.congIv G i i))

/-- Number of positive eigenvalues read from the enclosure. -/
def pos (G : GModel m n) (K : KCert n) : ℕ := (Finset.univ.filter fun i => 0 < (K.congIv G i i).lo).card

/-- Number of negative eigenvalues read from the enclosure. -/
def neg (G : GModel m n) (K : KCert n) : ℕ := (Finset.univ.filter fun i => (K.congIv G i i).hi < 0).card

theorem checkZero_sound {G : GModel m n} {K : KCert n} (h : K.checkZero G = true) :
    ∃! x, x ∈ K.B.set ∧ G.grad x = 0 := by
  have h' := of_decide_eq_true h
  rw [K.B.set_eq_box]
  refine (krawczyk (F := G.grad) (J := G.hess) (C := rm K.C) (y := rv fun i => K.yb G i)
    (M := rm fun i j => K.Mb G i j) (fun i => ?_) (fun x _ => G.hasFDerivAt_grad x) (fun i => ?_)
    (fun x hx i j => ?_) (fun i => ?_)).1
  · exact Rat.cast_pos.2 (h' i).1
  · exact Iv.abs_le_mag (G.mem_combIv K.C K.B.mid i)
  · rw [← K.B.set_eq_box] at hx
    have a := Iv.mem_add (Iv.mem_pt (if i = j then 1 else 0)) (Iv.mem_neg (G.mem_rowIv K.C hx i j))
    have e : (1 - rm K.C * G.hess x) i j = (((if i = j then 1 else 0) : ℚ) : ℝ) + -((rm K.C * G.hess x) i j) := by
      rw [Matrix.sub_apply, Matrix.one_apply, ← sub_eq_add_neg]
      split_ifs <;> simp
    rw [e]
    exact Iv.abs_le_mag a
  · have := Rat.cast_lt (K := ℝ).2 (h' i).2
    push_cast at this
    exact this

theorem checkInertia_sound {G : GModel m n} {K : KCert n} (h : K.checkInertia G = true) {x : Fin n → ℝ}
    (hx : x ∈ K.B.set) (hH : (G.hess x).IsHermitian) :
    (G.hess x).det ≠ 0 ∧ numPos hH = K.pos G ∧ numNeg hH = K.neg G := by
  have h' := of_decide_eq_true h
  set Q := (rm K.P)ᵀ * G.hess x * rm K.P with hQ
  have mem : ∀ i j, Iv.Mem (Q i j) (K.congIv G i j) := by
    intro i j
    have e : Q i j = ∑ k, ∑ l, ((K.P k i * K.P l j : ℚ) : ℝ) * G.hess x k l := by
      simp only [hQ, Matrix.mul_apply, Matrix.transpose_apply, Finset.sum_mul]
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun l _ => ?_
      simp only [rm, Matrix.of_apply, Rat.cast_mul]
      ring
    rw [e]
    exact Iv.mem_sum fun k => Iv.mem_sum fun l => Iv.mem_smul _ (G.mem_hessIv hx k l)
  have dom : ∀ i, ∑ j ∈ Finset.univ.erase i, |Q i j| < |Q i i| := by
    intro i
    refine (Finset.sum_le_sum fun j _ => Iv.abs_le_mag (mem i j)).trans_lt ?_
    refine lt_of_lt_of_le ?_ (Iv.mig_le_abs (mem i i))
    have := Rat.cast_lt (K := ℝ).2 (h' i)
    rwa [Rat.cast_sum] at this
  have sign : ∀ i, (0 < Q i i ↔ 0 < (K.congIv G i i).lo) ∧ (Q i i < 0 ↔ (K.congIv G i i).hi < 0) := by
    intro i
    have hm : (0 : ℚ) < Iv.mig (K.congIv G i i) := by
      refine lt_of_le_of_lt (Finset.sum_nonneg fun j _ => ?_) (h' i)
      exact Rat.cast_nonneg.1 ((abs_nonneg _).trans (Iv.abs_le_mag (mem i j)))
    have hle : (K.congIv G i i).lo ≤ (K.congIv G i i).hi := Rat.cast_le.1 ((mem i i).1.trans (mem i i).2)
    rcases lt_max_iff.1 hm with hlo | hhi
    · have a : 0 < Q i i := lt_of_lt_of_le (Rat.cast_pos.2 hlo) (mem i i).1
      exact ⟨iff_of_true a hlo, iff_of_false (not_lt.2 a.le) (not_lt.2 (hlo.le.trans hle))⟩
    · have hhi' : (K.congIv G i i).hi < 0 := neg_pos.1 hhi
      have a : Q i i < 0 := lt_of_le_of_lt (mem i i).2 (by exact_mod_cast hhi')
      exact ⟨iff_of_false (not_lt.2 a.le) (not_lt.2 (hle.trans hhi'.le)), iff_of_true a hhi'⟩
  obtain ⟨-, h2, h3, h4⟩ := inertia_of_diagonally_dominant hH dom
  refine ⟨h2, ?_, ?_⟩
  · rw [h3, KCert.pos, ← Set.ncard_coe_finset]
    refine congrArg Set.ncard (Set.ext fun i => ?_)
    rw [Finset.coe_filter]
    simpa using (sign i).1
  · rw [h4, KCert.neg, ← Set.ncard_coe_finset]
    refine congrArg Set.ncard (Set.ext fun i => ?_)
    rw [Finset.coe_filter]
    simpa using (sign i).2

end KCert

/-- A subdivision tree. Every leaf says why no zero is lost in its cell. -/
inductive Tree (n : ℕ) where
  /-- the enclosure of gradient component `i` over the cell excludes zero -/
  | excl (i : Fin n)
  /-- the mean value test for the combination `u` of gradient components excludes zero -/
  | mv (u : Fin n → ℚ)
  /-- the cell lies inside isolating box number `k` -/
  | inK (k : ℕ)
  /-- the cell is cut at `x d = s` -/
  | split (d : Fin n) (s : ℚ) (left right : Tree n)

namespace Tree

/-- The checker of a tree over the cell `B`. -/
def check (G : GModel m n) (ks : List (KCert n)) : QBox n → Tree n → Bool
  | B, .excl i => decide (0 < Iv.mig (G.gradIv B i))
  | B, .mv u => decide ((∑ j, Iv.mag (G.rowIv u B j) * B.rad j) < Iv.mig (G.combIv u B.mid))
  | B, .inK k =>
    match ks[k]? with
    | some K => decide (∀ i, K.B.lo i ≤ B.lo i ∧ B.hi i ≤ K.B.hi i)
    | none => false
  | B, .split d s l r =>
    check G ks ⟨B.lo, Function.update B.hi d s⟩ l && check G ks ⟨Function.update B.lo d s, B.hi⟩ r

/-- Every zero of the gradient in a checked cell lies in one of the isolating boxes. -/
theorem check_sound (G : GModel m n) (ks : List (KCert n)) :
    ∀ (T : Tree n) (B : QBox n), check G ks B T = true → ∀ x ∈ B.set, G.grad x = 0 → ∃ K ∈ ks, x ∈ K.B.set := by
  intro T
  induction T with
  | excl i =>
    intro B h x hx ex
    have h' : 0 < Iv.mig (G.gradIv B i) := of_decide_eq_true h
    have a := Iv.mig_le_abs (G.mem_gradIv hx i)
    rw [ex, Pi.zero_apply, abs_zero] at a
    exact absurd (Rat.cast_pos.2 h') (not_lt.2 a)
  | mv u =>
    intro B h x hx ex
    have h' := Rat.cast_lt (K := ℝ).2 (of_decide_eq_true h)
    rw [Rat.cast_sum] at h'
    simp only [Rat.cast_mul] at h'
    rcases Nat.eq_zero_or_pos n with hn | hn
    · subst hn
      have a := Iv.mig_le_abs (show Iv.Mem 0 (G.combIv u B.mid) by simp [GModel.combIv, Iv.sum, Iv.Mem])
      rw [abs_zero] at a
      simp only [Finset.univ_eq_empty, Finset.sum_empty] at h'
      exact absurd h' (not_lt.2 a)
    let C : Fin n → Fin n → ℚ := fun _ => u
    have hx' := hx
    rw [B.set_eq_box] at hx'
    refine absurd ex (no_zero_of_derivative_bound (F := G.grad) (J := G.hess) (c := rv B.mid) (r := rv B.rad)
      (C := rm C) (G := rm fun _ j => Iv.mag (G.rowIv u B j)) (fun w _ => G.hasFDerivAt_grad w)
      (fun w hw i j => ?_) ⟨0, hn⟩ ?_ x hx')
    · rw [← B.set_eq_box] at hw
      exact Iv.abs_le_mag (G.mem_rowIv C hw i j)
    · exact lt_of_lt_of_le h' (Iv.mig_le_abs (G.mem_combIv C B.mid ⟨0, hn⟩))
  | inK k =>
    intro B h x hx _
    simp only [check] at h
    split at h
    · rename_i K hK
      refine ⟨K, List.mem_of_getElem? hK, fun i => ?_⟩
      have := (of_decide_eq_true h) i
      exact ⟨(Rat.cast_le.2 this.1).trans (hx i).1, (hx i).2.trans (Rat.cast_le.2 this.2)⟩
    · exact absurd h Bool.false_ne_true
  | split d s l r ihl ihr =>
    intro B h x hx ex
    simp only [check, Bool.and_eq_true] at h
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

end Tree

/-- A certificate for all critical points of a model: a box containing the centres, the isolating boxes and a tree. -/
structure Certificate (n : ℕ) where
  domain : QBox n
  ks : List (KCert n)
  tree : Tree n

/-- The checker. -/
def Certificate.check (G : GModel m n) (c : Certificate n) : Bool :=
  decide (0 < m) && decide (∀ a, 0 < G.w a ∧ 0 < G.α a) &&
  decide (∀ a i, c.domain.lo i ≤ G.A a i ∧ G.A a i ≤ c.domain.hi i) &&
  c.ks.all (fun K => K.checkZero G && K.checkInertia G) &&
  decide (∀ k l : Fin c.ks.length, k ≠ l → ∃ i, (c.ks.get k).B.hi i < (c.ks.get l).B.lo i ∨
    (c.ks.get l).B.hi i < (c.ks.get k).B.lo i) &&
  c.tree.check G c.ks c.domain

/-- **Soundness of a certificate.** If the checker accepts, the critical points of the model on all of `R^n` are
exactly one in each isolating box: there are as many as boxes, each is nondegenerate, and its numbers of positive and
negative Hessian eigenvalues are those the checker reads. -/
theorem Certificate.sound (G : GModel m n) (c : Certificate n) (h : c.check G = true) :
    {x | fderiv ℝ G.f x = 0}.ncard = c.ks.length ∧
    (∀ x, fderiv ℝ G.f x = 0 → ∃ K ∈ c.ks, x ∈ K.B.set) ∧
    ∀ K ∈ c.ks, ∃ x ∈ K.B.set, fderiv ℝ G.f x = 0 ∧ (∀ z ∈ K.B.set, fderiv ℝ G.f z = 0 → z = x) ∧
      HasFDerivAt G.grad (jac (G.hess x)) x ∧ (G.hess x).det ≠ 0 ∧
      ∃ hH : (G.hess x).IsHermitian, numPos hH = K.pos G ∧ numNeg hH = K.neg G := by
  simp only [Certificate.check, Bool.and_eq_true, decide_eq_true_eq, List.all_eq_true] at h
  obtain ⟨⟨⟨⟨⟨hm, hpos⟩, hA⟩, hK⟩, hdis⟩, htree⟩ := h
  have : NeZero m := ⟨hm.ne'⟩
  have crit : ∀ x, fderiv ℝ G.f x = 0 ↔ G.grad x = 0 := fun x => fderiv_gsum_eq_zero_iff _ _ _ x
  have inD : ∀ x, G.grad x = 0 → x ∈ c.domain.set := by
    intro x hx
    have := mem_Icc_of_ggrad_eq_zero (w := G.rw') (α := G.rα) (A := G.rA) (lo := rv c.domain.lo)
      (hi := rv c.domain.hi) (fun a => Rat.cast_pos.2 (hpos a).1) (fun a => Rat.cast_pos.2 (hpos a).2)
      (fun a => ⟨fun i => Rat.cast_le.2 (hA a i).1, fun i => Rat.cast_le.2 (hA a i).2⟩) hx
    exact fun i => ⟨this.1 i, this.2 i⟩
  have cover : ∀ x, G.grad x = 0 → ∃ K ∈ c.ks, x ∈ K.B.set := fun x hx =>
    Tree.check_sound G c.ks c.tree c.domain htree x (inD x hx) hx
  have one : ∀ K ∈ c.ks, ∃! x, x ∈ K.B.set ∧ G.grad x = 0 := fun K hk => KCert.checkZero_sound (hK K hk).1
  refine ⟨?_, fun x hx => cover x ((crit x).1 hx), fun K hk => ?_⟩
  · have e : {x | fderiv ℝ G.f x = 0} = {x | x ∈ univ ∧ G.grad x = 0} := by
      ext x
      simp [crit]
    rw [e, ncard_zeros_of_cover (E := fun _ : Unit => (⋃ k : Fin c.ks.length, (c.ks.get k).B.set)ᶜ)
      (K := fun k : Fin c.ks.length => (c.ks.get k).B.set), Fintype.card_fin]
    · intro x _
      rcases em (x ∈ ⋃ k : Fin c.ks.length, (c.ks.get k).B.set) with h | h
      · exact Or.inr h
      · exact Or.inl (mem_iUnion.2 ⟨(), h⟩)
    · intro _ x hx ex
      obtain ⟨K, hk, hxK⟩ := cover x ex
      obtain ⟨k, rfl⟩ := List.mem_iff_get.1 hk
      exact hx (mem_iUnion.2 ⟨k, hxK⟩)
    · exact fun k => one _ (List.get_mem _ _)
    · intro k l hkl
      refine Set.disjoint_left.2 fun x hk hl => ?_
      obtain ⟨i, h | h⟩ := hdis k l hkl
      · exact absurd ((hl i).1.trans (hk i).2) (not_le.2 (Rat.cast_lt.2 h))
      · exact absurd ((hk i).1.trans (hl i).2) (not_le.2 (Rat.cast_lt.2 h))
    · exact fun _ => subset_univ _
  · obtain ⟨x, hx, huniq⟩ := (one K hk).exists.imp fun x hx =>
      (⟨hx, fun z hz => (one K hk).unique hz hx⟩ : (x ∈ K.B.set ∧ G.grad x = 0) ∧
        ∀ z, z ∈ K.B.set ∧ G.grad z = 0 → z = x)
    have hH : (G.hess x).IsHermitian := ghess_isHermitian _ _ _ x
    have hi := KCert.checkInertia_sound (hK K hk).2 hx.1 hH
    exact ⟨x, hx.1, (crit x).2 hx.2, fun z hz ez => huniq z ⟨hz, (crit z).1 ez⟩, G.hasFDerivAt_grad x, hi.1,
      hH, hi.2⟩

end AimProofs.Certify
