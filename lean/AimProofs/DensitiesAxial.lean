/- Copyright (C) 2026 Eric Brown -/
/-
Densities of s and p_z functions on the z axis (linear molecules, sigma orbitals): a critical point off the axis
rotates to a critical point in the half plane `y = 0`, `x ≥ 0`. So a tree over that half plane controls a solid
cylinder.
-/
import AimProofs.DensitiesComplete

open Matrix Set

namespace AimProofs.Densities

variable {P M : ℕ}

/-- All primitives are centred on the third axis and have no power of the first two coordinates. -/
def Orbitals.Axial (S : Orbitals 3 P M) : Prop :=
  ∀ p, (S.g p).A 0 = 0 ∧ (S.g p).A 1 = 0 ∧ (S.g p).l 0 = 0 ∧ (S.g p).l 1 = 0

theorem Prim.eval_grad_of_l_zero {g : Prim 3} {k : Fin 3} (hl : g.l k = 0) (hA : g.A k = 0) (x : Fin 3 → ℝ) :
    g.value (bump 0 k) x = -(2 * g.α * x k) * g.value 0 x := by
  have f : fac (g.l k) g.α (bump 0 k k) (x k - g.A k) =
      -(2 * g.α * x k) * fac (g.l k) g.α ((0 : Fin 3 → ℕ) k) (x k - g.A k) := by
    rw [bump, Function.update_self, hA, sub_zero]
    simp only [hl, Pi.zero_apply, zero_add, fac, CharP.cast_eq_zero, zero_mul, zero_sub, pow_zero, pow_one]
    ring
  rw [Prim.value, Prim.value, ← Finset.prod_erase_mul _ _ (Finset.mem_univ k),
    ← Finset.prod_erase_mul _ (fun j => fac (g.l j) g.α ((0 : Fin 3 → ℕ) j) (x j - g.A j)) (Finset.mem_univ k)]
  have e : ∏ j ∈ Finset.univ.erase k, fac (g.l j) g.α (bump 0 k j) (x j - g.A j) =
      ∏ j ∈ Finset.univ.erase k, fac (g.l j) g.α ((0 : Fin 3 → ℕ) j) (x j - g.A j) :=
    Finset.prod_congr rfl fun j hj => by rw [bump, Function.update_of_ne (Finset.ne_of_mem_erase hj)]
  rw [e, f]
  ring

namespace Orbitals.Axial

variable {S : Orbitals 3 P M}

/-- The primitive and its derivative along the axis depend only on `x² + y²` and `z`. -/
theorem eval_congr (h : S.Axial) (p : Fin P) {d : Fin 3 → ℕ} (d0 : d 0 = 0) (d1 : d 1 = 0) {x y : Fin 3 → ℝ}
    (r : x 0 ^ 2 + x 1 ^ 2 = y 0 ^ 2 + y 1 ^ 2) (z : x 2 = y 2) : (S.g p).value d x = (S.g p).value d y := by
  obtain ⟨a0, a1, l0, l1⟩ := h p
  have e : ∀ w : Fin 3 → ℝ, (S.g p).value d w =
      Real.exp (-((S.g p).α * (w 0 ^ 2 + w 1 ^ 2))) * fac ((S.g p).l 2) (S.g p).α (d 2) (w 2 - (S.g p).A 2) := by
    intro w
    rw [Prim.value, Fin.prod_univ_three, d0, d1, l0, l1, a0, a1, sub_zero, sub_zero]
    simp only [fac, pow_zero, one_mul]
    rw [← Real.exp_add]
    ring_nf
  rw [e, e, r, z]

/-- The transverse derivatives are the coordinate times a common factor. -/
theorem exists_factor (h : S.Axial) {x y : Fin 3 → ℝ} (r : x 0 ^ 2 + x 1 ^ 2 = y 0 ^ 2 + y 1 ^ 2)
    (z : x 2 = y 2) : ∃ G : ℝ, S.drho x 0 = x 0 * G ∧ S.drho x 1 = x 1 * G ∧ S.drho y 0 = y 0 * G ∧
      S.drho y 1 = y 1 * G ∧ S.drho y 2 = S.drho x 2 := by
  have o : ∀ (i : Fin M) (d : Fin 3 → ℕ), d 0 = 0 → d 1 = 0 → S.orb i d y = S.orb i d x := fun i d d0 d1 =>
    Finset.sum_congr rfl fun p _ => by rw [h.eval_congr p d0 d1 r z]
  set H : Fin M → ℝ := fun i => ∑ p, S.c i p * (-(2 * (S.g p).α) * (S.g p).value 0 x) with hH
  have tr : ∀ (w : Fin 3 → ℝ), w 0 ^ 2 + w 1 ^ 2 = x 0 ^ 2 + x 1 ^ 2 → w 2 = x 2 → ∀ k : Fin 3, k = 0 ∨ k = 1 →
      ∀ i, S.orb i (bump 0 k) w = w k * H i := by
    intro w wr wz k hk i
    rw [Orbitals.orb, hH, Finset.mul_sum]
    refine Finset.sum_congr rfl fun p _ => ?_
    have l : (S.g p).l k = 0 ∧ (S.g p).A k = 0 := by
      obtain ⟨a0, a1, l0, l1⟩ := h p
      rcases hk with rfl | rfl
      exacts [⟨l0, a0⟩, ⟨l1, a1⟩]
    rw [Prim.eval_grad_of_l_zero l.1 l.2, h.eval_congr p rfl rfl wr wz]
    ring
  have d : ∀ (w : Fin 3 → ℝ), w 0 ^ 2 + w 1 ^ 2 = x 0 ^ 2 + x 1 ^ 2 → w 2 = x 2 → (∀ i, S.orb i 0 w = S.orb i 0 x) →
      ∀ k : Fin 3, k = 0 ∨ k = 1 → S.drho w k = w k * ∑ i, 2 * S.occ i * (S.orb i 0 x * H i) := by
    intro w wr wz ow k hk
    rw [Orbitals.drho, Finset.mul_sum]
    exact Finset.sum_congr rfl fun i _ => by rw [tr w wr wz k hk, ow]; ring
  refine ⟨_, d x rfl rfl (fun _ => rfl) 0 (Or.inl rfl), d x rfl rfl (fun _ => rfl) 1 (Or.inr rfl),
    d y r.symm z.symm (fun i => o i 0 rfl rfl) 0 (Or.inl rfl),
    d y r.symm z.symm (fun i => o i 0 rfl rfl) 1 (Or.inr rfl), ?_⟩
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [o i 0 rfl rfl, o i (bump 0 2) rfl rfl]

/-- A critical point rotates to one in the half plane. -/
theorem drho_meridian (h : S.Axial) {x : Fin 3 → ℝ} (hx : S.drho x = 0) :
    S.drho ![√(x 0 ^ 2 + x 1 ^ 2), 0, x 2] = 0 := by
  set y : Fin 3 → ℝ := ![√(x 0 ^ 2 + x 1 ^ 2), 0, x 2] with hy
  have r : x 0 ^ 2 + x 1 ^ 2 = y 0 ^ 2 + y 1 ^ 2 := by
    simp [hy, Real.sq_sqrt (add_nonneg (sq_nonneg (x 0)) (sq_nonneg (x 1)))]
  obtain ⟨G, a, b, c, d, e⟩ := h.exists_factor r (show x 2 = y 2 by simp [hy])
  rw [hx, Pi.zero_apply] at a b e
  have g : y 0 * G = 0 := by
    rcases mul_eq_zero.1 a.symm with x0 | g
    · rcases mul_eq_zero.1 b.symm with x1 | g
      · simp [hy, x0, x1]
      · rw [g, mul_zero]
    · rw [g, mul_zero]
  funext k
  fin_cases k
  · exact c.trans g
  · exact d.trans (by simp [hy])
  · exact e

/-- The half turn about the axis keeps critical points. -/
theorem drho_halfturn (h : S.Axial) {x : Fin 3 → ℝ} (hx : S.drho x = 0) : S.drho ![-x 0, -x 1, x 2] = 0 := by
  set y : Fin 3 → ℝ := ![-x 0, -x 1, x 2] with hy
  have r : x 0 ^ 2 + x 1 ^ 2 = y 0 ^ 2 + y 1 ^ 2 := by simp [hy]
  obtain ⟨G, a, b, c, d, e⟩ := h.exists_factor r (show x 2 = y 2 by simp [hy])
  rw [hx, Pi.zero_apply] at a b e
  funext k
  fin_cases k
  · exact c.trans (by simp [hy, ← a])
  · exact d.trans (by simp [hy, ← b])
  · exact e

end Orbitals.Axial

namespace QOrbitals

variable (S : QOrbitals 3 P M)

/-- **All critical points in a solid cylinder** `x² + y² ≤ L²`, `z₁ ≤ z ≤ z₂`, from accepted boxes (symmetric about
the axis) and a tree over the half plane. -/
theorem complete_in_cylinder (h : S.toReal.Axial) {ks : List (Certify.KCert 3)} {T : Certify.Tree 3} {L z₁ z₂ : ℚ}
    (hb : S.field.checkBoxes ks = true) (ht : S.field.checkTree ks ⟨![0, 0, z₁], ![L, 0, z₂]⟩ T = true)
    (sym : ∀ K ∈ ks, K.B.lo 0 = -K.B.hi 0 ∧ K.B.lo 1 = -K.B.hi 1)
    {x : Fin 3 → ℝ} (hx : S.toReal.drho x = 0) (hr : x 0 ^ 2 + x 1 ^ 2 ≤ (L : ℝ) ^ 2) (L0 : 0 ≤ L)
    (h1 : (z₁ : ℝ) ≤ x 2) (h2 : x 2 ≤ z₂) :
    x 0 = 0 ∧ x 1 = 0 ∧ ∃ K ∈ ks, x ∈ K.B.set := by
  set y : Fin 3 → ℝ := ![√(x 0 ^ 2 + x 1 ^ 2), 0, x 2] with hy
  have ey := h.drho_meridian hx
  have mem : y ∈ (⟨![0, 0, z₁], ![L, 0, z₂]⟩ : Certify.QBox 3).set := by
    have le : √(x 0 ^ 2 + x 1 ^ 2) ≤ (L : ℝ) :=
      (Real.sqrt_le_left (by exact_mod_cast L0)).2 hr
    intro i
    fin_cases i
    · simpa [hy] using le
    · simp [hy]
    · simpa [hy] using ⟨h1, h2⟩
  obtain ⟨K, hK, yK⟩ := S.field.checkTree_sound ks T _ ht y mem ey
  have hb' := hb
  simp only [Field.checkBoxes, Bool.and_eq_true, List.all_eq_true] at hb'
  have one := S.field.checkZero_sound (hb'.1 K hK).1
  -- the zero in a box that is symmetric about the axis lies on the axis
  have half : (![-y 0, -y 1, y 2] : Fin 3 → ℝ) ∈ K.B.set := by
    intro i
    obtain ⟨s0, s1⟩ := sym K hK
    have c0 : (K.B.lo 0 : ℝ) = -(K.B.hi 0 : ℝ) := by rw [s0]; push_cast; ring
    have c1 : (K.B.lo 1 : ℝ) = -(K.B.hi 1 : ℝ) := by rw [s1]; push_cast; ring
    fin_cases i
    · have := yK 0
      simp only [Fin.zero_eta, Matrix.cons_val_zero]
      constructor <;> linarith [this.1, this.2]
    · have := yK 1
      simp only [Fin.mk_one, Matrix.cons_val_one, Matrix.cons_val_zero]
      constructor <;> linarith [this.1, this.2]
    · exact yK 2
  have same := one.unique ⟨yK, ey⟩ ⟨half, h.drho_halfturn ey⟩
  have y0 : √(x 0 ^ 2 + x 1 ^ 2) = 0 := by
    have := congrFun same 0
    simp only [Matrix.cons_val_zero] at this
    have e : y 0 = √(x 0 ^ 2 + x 1 ^ 2) := rfl
    linarith
  have s : x 0 ^ 2 + x 1 ^ 2 = 0 :=
    (Real.sqrt_eq_zero (add_nonneg (sq_nonneg _) (sq_nonneg _))).1 y0
  have z0 : x 0 = 0 := pow_eq_zero_iff two_ne_zero |>.1 (by nlinarith [sq_nonneg (x 0), sq_nonneg (x 1)])
  have z1 : x 1 = 0 := pow_eq_zero_iff two_ne_zero |>.1 (by nlinarith [sq_nonneg (x 0), sq_nonneg (x 1)])
  refine ⟨z0, z1, K, hK, ?_⟩
  have : y = x := by
    funext i
    fin_cases i
    · simp [hy, z0, z1]
    · simp [hy, z1]
    · simp [hy]
  rwa [this] at yK

end QOrbitals

end AimProofs.Densities
