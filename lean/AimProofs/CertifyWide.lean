/- Copyright (C) 2026 Eric Brown -/
/-
The checker for sums of spherical Gaussians with a wider exponential. `Certify.Iv.exp`, used by
`Certify.Certificate.check`, is sharp only down to `exp (-8)` and gives `[0, 1]` below it, which is too wide once a
Gaussian is that small at a point where an enclosure is needed. The enclosures here are those of `CertifyChecker`
with `Densities.expI` (sharp down to `exp (-64)`) in its place, packaged as a field of the checker of
`DensitiesChecker`. These are new definitions beside the old ones; nothing existing changes.
-/
import AimProofs.DensitiesEnclosure

open Matrix Set

namespace AimProofs.Certify.Wide

open AimProofs.Densities (Field expI mem_expI)

variable {m n : ℕ}

/-- Enclosure of the Gaussian `a` over a box, with the wider exponential. -/
def gIv (G : GModel m n) (B : QBox n) (a : Fin m) : Iv :=
  expI (Iv.round (Iv.neg (Iv.smul (G.α a) (Iv.sum fun i => Iv.sq (G.dIv B a i)))))

/-- Enclosure of the gradient over a box. -/
def gradIv (G : GModel m n) (B : QBox n) (i : Fin n) : Iv :=
  Iv.round (Iv.sum fun a => Iv.smul (-(2 * G.w a * G.α a)) (Iv.mul (G.dIv B a i) (gIv G B a)))

/-- Enclosure of the Hessian over a box. -/
def hessIv (G : GModel m n) (B : QBox n) (i j : Fin n) : Iv :=
  Iv.round (Iv.sum fun a => Iv.mul (Iv.smul (G.w a) (gIv G B a))
    (Iv.add (Iv.smul (4 * G.α a ^ 2) (if i = j then Iv.sq (G.dIv B a i) else Iv.mul (G.dIv B a i) (G.dIv B a j)))
      (Iv.pt (if i = j then -(2 * G.α a) else 0))))

theorem mem_gIv (G : GModel m n) {B : QBox n} {x : Fin n → ℝ} (hx : x ∈ B.set) (a : Fin m) :
    Iv.Mem (gfac G.rα G.rA x a) (gIv G B a) :=
  mem_expI (Iv.mem_round (Iv.mem_neg (Iv.mem_smul (G.α a) (Iv.mem_sum fun i => Iv.mem_sq (G.mem_dIv hx a i)))))

theorem mem_gradIv (G : GModel m n) {B : QBox n} {x : Fin n → ℝ} (hx : x ∈ B.set) (i : Fin n) :
    Iv.Mem (G.grad x i) (gradIv G B i) := by
  refine Iv.mem_round (Iv.mem_sum fun a => ?_)
  have h := Iv.mem_smul (-(2 * G.w a * G.α a)) (Iv.mem_mul (G.mem_dIv hx a i) (mem_gIv G hx a))
  simpa only [Rat.cast_neg, Rat.cast_mul, Rat.cast_ofNat, GModel.rw', GModel.rα] using h

theorem mem_hessIv (G : GModel m n) {B : QBox n} {x : Fin n → ℝ} (hx : x ∈ B.set) (i j : Fin n) :
    Iv.Mem (G.hess x i j) (hessIv G B i j) := by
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
  have h := Iv.mem_mul (Iv.mem_smul (G.w a) (mem_gIv G hx a)) (Iv.mem_add (Iv.mem_smul (4 * G.α a ^ 2) d) c)
  simpa only [Rat.cast_mul, Rat.cast_pow, Rat.cast_ofNat, GModel.rw', GModel.rα] using h

/-- A sum of Gaussians as a field of the checker of `DensitiesChecker`, with the wider exponential. -/
noncomputable def field (G : GModel m n) : Field n where
  grad := G.grad
  hess := G.hess
  gradIv := gradIv G
  hessIv := hessIv G
  deriv := G.hasFDerivAt_grad
  mem_grad _ _ hx i := mem_gradIv G hx i
  mem_hess _ _ hx i j := mem_hessIv G hx i j

/-- The decidable conditions on a model and a domain: at least one Gaussian, positive weights and exponents, every
centre in the domain. -/
def checkDomain (G : GModel m n) (domain : QBox n) : Bool :=
  decide (0 < m) && decide (∀ a, 0 < G.w a ∧ 0 < G.α a) &&
  decide (∀ a i, domain.lo i ≤ G.A a i ∧ G.A a i ≤ domain.hi i)

/-- Under those conditions every zero of the gradient lies in the domain. -/
theorem mem_domain (G : GModel m n) {domain : QBox n} (h : checkDomain G domain = true) {x : Fin n → ℝ}
    (hx : G.grad x = 0) : x ∈ domain.set := by
  simp only [checkDomain, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨hm, hpos⟩, hA⟩ := h
  have : NeZero m := ⟨hm.ne'⟩
  have c := mem_Icc_of_ggrad_eq_zero (w := G.rw') (α := G.rα) (A := G.rA) (lo := rv domain.lo)
    (hi := rv domain.hi) (fun a => Rat.cast_pos.2 (hpos a).1) (fun a => Rat.cast_pos.2 (hpos a).2)
    (fun a => ⟨fun i => Rat.cast_le.2 (hA a i).1, fun i => Rat.cast_le.2 (hA a i).2⟩) hx
  exact fun i => ⟨c.1 i, c.2 i⟩

/-- **Accepted boxes, without completeness**: in each box exactly one critical point of the sum, the points distinct,
nondegenerate, with the numbers of positive and negative Hessian eigenvalues that the checker reads. -/
theorem sound_boxes (G : GModel m n) (ks : List (KCert n)) (hb : (field G).checkBoxes ks = true) :
    ∃ z : Fin ks.length → (Fin n → ℝ), Function.Injective z ∧
      ∀ k, z k ∈ (ks.get k).B.set ∧ (∀ x ∈ (ks.get k).B.set, fderiv ℝ G.f x = 0 → x = z k) ∧
        fderiv ℝ G.f (z k) = 0 ∧ (G.hess (z k)).det ≠ 0 ∧
        ∃ hH : (G.hess (z k)).IsHermitian, numPos hH = (field G).pos (ks.get k) ∧
          numNeg hH = (field G).neg (ks.get k) := by
  have H : ∀ x, ((field G).hess x).IsHermitian := fun x => ghess_isHermitian _ _ _ x
  obtain ⟨z, inj, each⟩ := (field G).sound_boxes hb H
  have crit : ∀ x, fderiv ℝ G.f x = 0 ↔ G.grad x = 0 := fun x => fderiv_gsum_eq_zero_iff _ _ _ x
  refine ⟨z, inj, fun k => ?_⟩
  obtain ⟨h1, h2, h3, h4, h5⟩ := each k
  exact ⟨h1, fun x hx e => h2 x hx ((crit x).1 e), (crit _).2 h3, h4, H (z k), h5⟩

/-- **Soundness of a certificate with the wider exponential**: the conclusion of `Certify.Certificate.sound`. If the
domain conditions, the boxes and the tree are accepted, the critical points of the sum on all of `R^n` are exactly one
in each isolating box: there are as many as boxes, each is nondegenerate, and its numbers of positive and negative
Hessian eigenvalues are those the checker reads. -/
theorem sound (G : GModel m n) (c : Certificate n) (hd : checkDomain G c.domain = true)
    (hb : (field G).checkBoxes c.ks = true) (ht : (field G).checkTree c.ks c.domain c.tree = true) :
    {x | fderiv ℝ G.f x = 0}.ncard = c.ks.length ∧
    (∀ x, fderiv ℝ G.f x = 0 → ∃ K ∈ c.ks, x ∈ K.B.set) ∧
    ∀ K ∈ c.ks, ∃ x ∈ K.B.set, fderiv ℝ G.f x = 0 ∧ (∀ z ∈ K.B.set, fderiv ℝ G.f z = 0 → z = x) ∧
      HasFDerivAt G.grad (jac (G.hess x)) x ∧ (G.hess x).det ≠ 0 ∧
      ∃ hH : (G.hess x).IsHermitian, numPos hH = (field G).pos K ∧ numNeg hH = (field G).neg K := by
  have H : ∀ x, ((field G).hess x).IsHermitian := fun x => ghess_isHermitian _ _ _ x
  obtain ⟨z, inj, cover, each⟩ := (field G).sound hb ht H
  obtain ⟨y, -, only⟩ := (field G).sound_boxes hb H
  have crit : ∀ x, fderiv ℝ G.f x = 0 ↔ G.grad x = 0 := fun x => fderiv_gsum_eq_zero_iff _ _ _ x
  have all : ∀ x, fderiv ℝ G.f x = 0 → ∃ k, x = z k := fun x e =>
    cover x (mem_domain G hd ((crit x).1 e)) ((crit x).1 e)
  have e : {x | fderiv ℝ G.f x = 0} = range z := by
    ext x
    exact ⟨fun h => (all x h).imp fun _ h => h.symm, fun ⟨k, h⟩ => h ▸ (crit _).2 (each k).2.1⟩
  refine ⟨?_, fun x h => ?_, fun K hK => ?_⟩
  · rw [e, ncard_range_of_injective inj, Nat.card_fin]
  · obtain ⟨k, rfl⟩ := all x h
    exact ⟨c.ks.get k, List.get_mem _ _, (each k).1⟩
  · obtain ⟨k, rfl⟩ := List.mem_iff_get.1 hK
    obtain ⟨h1, h2, h3, h4⟩ := each k
    refine ⟨z k, h1, (crit _).2 h2, fun w hw ew => ?_, G.hasFDerivAt_grad _, h3, H (z k), h4⟩
    rw [(only k).2.1 w hw ((crit w).1 ew), (only k).2.1 (z k) h1 h2]

end AimProofs.Certify.Wide
