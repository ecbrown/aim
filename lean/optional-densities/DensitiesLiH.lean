/- Copyright (C) 2026 Eric Brown -/
/-
LiH at 3 bohr in RHF/STO-3G (Li at the origin): the density of the rounded rational model in `Data/LiH.lean` (the
certified object, not the exact molecule). It has orbital coefficients of both signs and p functions.

Discharged: smoothness, positivity almost everywhere, decay, register F7 (radius not explicit), three isolated
nondegenerate critical points with their types, and that these are all the critical points in the solid cylinder of
radius 2 about the axis between `z = -2` and `z = 5`. **Not discharged:** that there are none outside that cylinder;
hence neither countability of the whole critical set, nor the basin partition, nor the Poincare-Hopf relation.
-/
import AimProofs.DensitiesComplete
import AimProofs.DensitiesDataLiH
import AimProofs.DensitiesAxial
import AimProofs.DensitiesLiHTree0
import AimProofs.DensitiesLiHTree1
import AimProofs.DensitiesLiHTree2
import AimProofs.DensitiesLiHTree3
import AimProofs.DensitiesLiHTree4
import AimProofs.DensitiesLiHTree5
import AimProofs.DensitiesLiHTree6
import AimProofs.DensitiesLiHTree7

open MeasureTheory Set Filter Matrix
open scoped Topology

namespace AimProofs.Densities.LiH

open AimProofs.Certify

theorem boxes_accepted : model.field.checkBoxes boxes = true := by decide +kernel

theorem types_read : (boxes.map fun K => (model.field.pos K, model.field.neg K)) = [(0, 3), (0, 3), (1, 2)] := by
  decide +kernel

/-- **Three certified critical points**: one in each box and none other inside the boxes; two with three negative
eigenvalues (at the lithium and the hydrogen) and one with two negative and one positive (between them). -/
theorem three_critical_points :
    ∃ z : Fin 3 → (Fin 3 → ℝ), Function.Injective z ∧
      ∀ k : Fin 3, z k ∈ (boxes.get k).B.set ∧
        (∀ x ∈ (boxes.get k).B.set, fderiv ℝ model.toReal.rho x = 0 → x = z k) ∧
        fderiv ℝ model.toReal.rho (z k) = 0 ∧ (Topo.hess (n := 2) model.toReal.rho (z k)).det ≠ 0 ∧
        Topo.negIndex (n := 2) model.toReal.rho (z k) = ![3, 3, 2] k := by
  obtain ⟨z, inj, each⟩ := model.field.sound_boxes boxes_accepted model.ddrho_isHermitian
  have h : ∀ x, Topo.hess (n := 2) model.toReal.rho x = model.toReal.ddrho x :=
    topo_hess_eq (m := 2) (H := model.toReal.ddrho) model.toReal.hasFDerivAt_rho model.toReal.hasFDerivAt_drho
  have neg : ∀ k : Fin 3, model.field.neg (boxes.get k) = ![3, 3, 2] k := by
    intro k
    have t := types_read
    simp only [boxes, List.map_cons, List.map_nil, List.cons.injEq, Prod.mk.injEq, and_true] at t
    fin_cases k
    · exact t.1.2
    · exact t.2.1.2
    · exact t.2.2.2
  refine ⟨z, inj, fun k => ?_⟩
  obtain ⟨a, b, c, d, -, f⟩ := each k
  refine ⟨a, fun x hx e => b x hx ((model.toReal.fderiv_rho_eq_zero_iff x).1 e),
    (model.toReal.fderiv_rho_eq_zero_iff _).2 c, ?_, ?_⟩
  · rw [h]; exact d
  · exact (negIndex_eq_numNeg (m := 2) (h (z k)) (model.ddrho_isHermitian (z k))).trans (f.trans (neg k))

/-- The density is not identically zero, since it has a nondegenerate critical point. -/
theorem rho_ne_zero : ∃ x, model.toReal.rho x ≠ 0 := by
  by_contra c
  push Not at c
  obtain ⟨z, -, each⟩ := three_critical_points
  have h := (each 0).2.2.2.1
  have e : model.toReal.rho = fun _ => 0 := funext c
  apply h
  have g : Topo.grad (n := 2) model.toReal.rho = fun _ => 0 := by
    funext x k
    simp [Topo.grad, e]
  have : Topo.hess (n := 2) model.toReal.rho (z 0) = 0 := by
    ext i j
    simp [Topo.hess, Topo.jac, g]
  rw [this, Matrix.det_fin_three]
  simp

theorem rho_ae_pos : ∀ᵐ x : Fin 3 → ℝ, 0 < model.toReal.rho x :=
  model.toReal.rho_ae_pos (fun i => by
    change (0 : ℝ) ≤ (model.occ i : ℝ)
    have : ∀ i, 0 ≤ model.occ i := by decide
    exact_mod_cast this i) rho_ne_zero

theorem exp_pos' : ∀ p, 0 < (model.toReal.g p).α := fun p => by
  change (0 : ℝ) < ((model.g p).α : ℝ)
  have : ∀ p, 0 < (model.g p).α := by decide +kernel
  exact_mod_cast this p

theorem rho_tendsto_zero : Tendsto model.toReal.rho (cocompact (Fin 3 → ℝ)) (𝓝 0) :=
  model.toReal.rho_tendsto_zero exp_pos' (by norm_num)

/-! ### Completeness in a solid cylinder -/

def t4 : Tree 3 := .split 2 (269173/200000) t5 t6

theorem ok4 : model.field.checkTree boxes ⟨![0, 0, 317/200000], ![1/50, 0, 740073/250000]⟩ t4 = true :=
  model.field.checkTree_split (hi := ![1/50, 0, 269173/200000]) (lo := ![0, 0, 269173/200000])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok5 ok6

def t2 : Tree 3 := .split 2 (317/200000) t3 t4

theorem ok2 : model.field.checkTree boxes ⟨![0, 0, -2], ![1/50, 0, 740073/250000]⟩ t2 = true :=
  model.field.checkTree_split (hi := ![1/50, 0, 317/200000]) (lo := ![0, 0, 317/200000])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok3 ok4

def t14 : Tree 3 := .split 0 (503/400) t15 t16

theorem ok14 : model.field.checkTree boxes ⟨![101/100, 0, -2], ![301/200, 0, -6759927/4000000]⟩ t14 = true :=
  model.field.checkTree_split (hi := ![503/400, 0, -6759927/4000000]) (lo := ![503/400, 0, -2])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok15 ok16

def t13 : Tree 3 := .split 2 (-6759927/4000000) t14 t17

theorem ok13 : model.field.checkTree boxes ⟨![101/100, 0, -2], ![301/200, 0, -2759927/2000000]⟩ t13 = true :=
  model.field.checkTree_split (hi := ![301/200, 0, -6759927/4000000]) (lo := ![101/100, 0, -6759927/4000000])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok14 ok17

def t20 : Tree 3 := .split 2 (-14759927/8000000) t21 t22

theorem ok20 : model.field.checkTree boxes ⟨![301/200, 0, -2], ![701/400, 0, -6759927/4000000]⟩ t20 = true :=
  model.field.checkTree_split (hi := ![701/400, 0, -14759927/8000000]) (lo := ![301/200, 0, -14759927/8000000])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok21 ok22

def t23 : Tree 3 := .split 2 (-14759927/8000000) t24 t25

theorem ok23 : model.field.checkTree boxes ⟨![701/400, 0, -2], ![2, 0, -6759927/4000000]⟩ t23 = true :=
  model.field.checkTree_split (hi := ![2, 0, -14759927/8000000]) (lo := ![701/400, 0, -14759927/8000000])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok24 ok25

def t19 : Tree 3 := .split 0 (701/400) t20 t23

theorem ok19 : model.field.checkTree boxes ⟨![301/200, 0, -2], ![2, 0, -6759927/4000000]⟩ t19 = true :=
  model.field.checkTree_split (hi := ![701/400, 0, -6759927/4000000]) (lo := ![701/400, 0, -2])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok20 ok23

def t18 : Tree 3 := .split 2 (-6759927/4000000) t19 t26

theorem ok18 : model.field.checkTree boxes ⟨![301/200, 0, -2], ![2, 0, -2759927/2000000]⟩ t18 = true :=
  model.field.checkTree_split (hi := ![2, 0, -6759927/4000000]) (lo := ![301/200, 0, -6759927/4000000])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok19 ok26

def t12 : Tree 3 := .split 0 (301/200) t13 t18

theorem ok12 : model.field.checkTree boxes ⟨![101/100, 0, -2], ![2, 0, -2759927/2000000]⟩ t12 = true :=
  model.field.checkTree_split (hi := ![301/200, 0, -2759927/2000000]) (lo := ![301/200, 0, -2])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok13 ok18

def t11 : Tree 3 := .split 2 (-2759927/2000000) t12 t27

theorem ok11 : model.field.checkTree boxes ⟨![101/100, 0, -2], ![2, 0, -759927/1000000]⟩ t11 = true :=
  model.field.checkTree_split (hi := ![2, 0, -2759927/2000000]) (lo := ![101/100, 0, -2759927/2000000])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok12 ok27

def t9 : Tree 3 := .split 0 (101/100) t10 t11

theorem ok9 : model.field.checkTree boxes ⟨![1/50, 0, -2], ![2, 0, -759927/1000000]⟩ t9 = true :=
  model.field.checkTree_split (hi := ![101/100, 0, -759927/1000000]) (lo := ![101/100, 0, -2])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok10 ok11

def t28 : Tree 3 := .split 0 (101/100) t29 t30

theorem ok28 : model.field.checkTree boxes ⟨![1/50, 0, -759927/1000000], ![2, 0, 240073/500000]⟩ t28 = true :=
  model.field.checkTree_split (hi := ![101/100, 0, 240073/500000]) (lo := ![101/100, 0, -759927/1000000])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok29 ok30

def t8 : Tree 3 := .split 2 (-759927/1000000) t9 t28

theorem ok8 : model.field.checkTree boxes ⟨![1/50, 0, -2], ![2, 0, 240073/500000]⟩ t8 = true :=
  model.field.checkTree_split (hi := ![2, 0, -759927/1000000]) (lo := ![1/50, 0, -759927/1000000])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok9 ok28

def t36 : Tree 3 := .split 2 (5640803/4000000) t37 t38

theorem ok36 : model.field.checkTree boxes ⟨![1/50, 0, 440073/400000], ![103/200, 0, 1720219/1000000]⟩ t36 = true :=
  model.field.checkTree_split (hi := ![103/200, 0, 5640803/4000000]) (lo := ![1/50, 0, 5640803/4000000])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok37 ok38

def t35 : Tree 3 := .split 0 (103/200) t36 t39

theorem ok35 : model.field.checkTree boxes ⟨![1/50, 0, 440073/400000], ![101/100, 0, 1720219/1000000]⟩ t35 = true :=
  model.field.checkTree_split (hi := ![103/200, 0, 1720219/1000000]) (lo := ![103/200, 0, 440073/400000])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok36 ok39

def t33 : Tree 3 := .split 2 (440073/400000) t34 t35

theorem ok33 : model.field.checkTree boxes ⟨![1/50, 0, 240073/500000], ![101/100, 0, 1720219/1000000]⟩ t33 = true :=
  model.field.checkTree_split (hi := ![101/100, 0, 440073/400000]) (lo := ![1/50, 0, 440073/400000])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok34 ok35

def t32 : Tree 3 := .split 0 (101/100) t33 t40

theorem ok32 : model.field.checkTree boxes ⟨![1/50, 0, 240073/500000], ![2, 0, 1720219/1000000]⟩ t32 = true :=
  model.field.checkTree_split (hi := ![101/100, 0, 1720219/1000000]) (lo := ![101/100, 0, 240073/500000])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok33 ok40

def t31 : Tree 3 := .split 2 (1720219/1000000) t32 t41

theorem ok31 : model.field.checkTree boxes ⟨![1/50, 0, 240073/500000], ![2, 0, 740073/250000]⟩ t31 = true :=
  model.field.checkTree_split (hi := ![2, 0, 1720219/1000000]) (lo := ![1/50, 0, 1720219/1000000])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok32 ok41

def t7 : Tree 3 := .split 2 (240073/500000) t8 t31

theorem ok7 : model.field.checkTree boxes ⟨![1/50, 0, -2], ![2, 0, 740073/250000]⟩ t7 = true :=
  model.field.checkTree_split (hi := ![2, 0, 240073/500000]) (lo := ![1/50, 0, 240073/500000])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok8 ok31

def t1 : Tree 3 := .split 0 (1/50) t2 t7

theorem ok1 : model.field.checkTree boxes ⟨![0, 0, -2], ![2, 0, 740073/250000]⟩ t1 = true :=
  model.field.checkTree_split (hi := ![1/50, 0, 740073/250000]) (lo := ![1/50, 0, -2])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok2 ok7

def t0 : Tree 3 := .split 2 (740073/250000) t1 t42

theorem ok0 : model.field.checkTree boxes ⟨![0, 0, -2], ![2, 0, 5]⟩ t0 = true :=
  model.field.checkTree_split (hi := ![2, 0, 740073/250000]) (lo := ![0, 0, 740073/250000])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok1 ok42

theorem tree_accepted : model.field.checkTree boxes ⟨![0, 0, -2], ![2, 0, 5]⟩ t0 = true := ok0

theorem axial : model.toReal.Axial := by
  intro p
  have : ∀ p, (model.g p).A 0 = 0 ∧ (model.g p).A 1 = 0 ∧ (model.g p).l 0 = 0 ∧ (model.g p).l 1 = 0 := by
    decide +kernel
  obtain ⟨a, b, c, d⟩ := this p
  refine ⟨?_, ?_, c, d⟩
  · change ((model.g p).A 0 : ℝ) = 0
    rw [a, Rat.cast_zero]
  · change ((model.g p).A 1 : ℝ) = 0
    rw [b, Rat.cast_zero]

theorem boxes_symmetric : ∀ K ∈ boxes, K.B.lo 0 = -K.B.hi 0 ∧ K.B.lo 1 = -K.B.hi 1 := by
  have : boxes.all (fun K => decide (K.B.lo 0 = -K.B.hi 0 ∧ K.B.lo 1 = -K.B.hi 1)) = true := by decide +kernel
  exact fun K h => of_decide_eq_true (List.all_eq_true.1 this K h)

/-- **All critical points in the cylinder** of radius 2 about the molecular axis from `z = -2` to `z = 5` (both
nuclei, at 0 and 3): they lie on the axis, in one of the three boxes. So there are exactly the three certified ones
there. Nothing is claimed outside the cylinder. -/
theorem complete_in_cylinder {x : Fin 3 → ℝ} (hx : fderiv ℝ model.toReal.rho x = 0)
    (hr : x 0 ^ 2 + x 1 ^ 2 ≤ 2 ^ 2) (h1 : -2 ≤ x 2) (h2 : x 2 ≤ 5) :
    x 0 = 0 ∧ x 1 = 0 ∧ ∃ K ∈ boxes, x ∈ K.B.set :=
  model.complete_in_cylinder axial (L := 2) (z₁ := -2) (z₂ := 5) boxes_accepted tree_accepted boxes_symmetric
    ((model.toReal.fderiv_rho_eq_zero_iff x).1 hx) (by simpa using hr) (by norm_num) (by simpa using h1)
    (by simpa using h2)

/-! ### Register F7 -/

/-- The most diffuse exponent (lithium 2sp). -/
def a : ℚ := 480887 / 10000000

/-- The other primitives: the two diffuse ones (numbers 5 and 8) are removed. -/
noncomputable def tight : Orbitals 3 12 2 :=
  ⟨fun p => if p = 5 ∨ p = 8 then ⟨0, 1, 0⟩ else model.toReal.g p,
    fun i p => if p = 5 ∨ p = 8 then 0 else model.toReal.c i p, model.toReal.occ⟩

/-- Coefficients of the diffuse s and p functions. -/
noncomputable def sc (i : Fin 2) : ℝ := (model.c i 5 : ℝ)

noncomputable def pc (i : Fin 2) : ℝ := (model.c i 8 : ℝ)

theorem diffuse : model.toReal.Diffuse (a : ℝ) 0 sc (fun i => ![0, 0, pc i]) tight := by
  refine ⟨by norm_num [a], fun p => ?_, fun i x => ?_⟩
  · simp only [tight]
    split_ifs with h
    · norm_num [a]
    · change (a : ℝ) < ((model.g p).α : ℝ)
      have : ∀ p : Fin 12, ¬ (p = 5 ∨ p = 8) → a < (model.g p).α := by decide +kernel
      exact_mod_cast this p h
  · have e5 : (model.toReal.g 5).value 0 x = Real.exp (-((a : ℝ) * ∑ k, x k ^ 2)) := by
      have A : (model.g 5).A = 0 ∧ (model.g 5).α = a ∧ (model.g 5).l = 0 := by decide +kernel
      rw [Prim.eval_zero]
      simp [QOrbitals.toReal, QPrim.toReal, rv, A.1, A.2.1, A.2.2]
    have e8 : (model.toReal.g 8).value 0 x = x 2 * Real.exp (-((a : ℝ) * ∑ k, x k ^ 2)) := by
      have A : (model.g 8).A = 0 ∧ (model.g 8).α = a ∧ (model.g 8).l = ![0, 0, 1] := by decide +kernel
      rw [Prim.eval_zero]
      simp [QOrbitals.toReal, QPrim.toReal, rv, A.1, A.2.1, A.2.2, Fin.prod_univ_three]
    have split : model.toReal.orb i 0 x = (sc i * (model.toReal.g 5).value 0 x +
        pc i * (model.toReal.g 8).value 0 x) + tight.orb i 0 x := by
      have two : ∑ p ∈ ({5, 8} : Finset (Fin 12)), model.toReal.c i p * (model.toReal.g p).value 0 x =
          sc i * (model.toReal.g 5).value 0 x + pc i * (model.toReal.g 8).value 0 x := by
        rw [Finset.sum_pair (by decide)]
        rfl
      rw [← two, Orbitals.orb, Orbitals.orb, ← Finset.sum_add_sum_compl ({5, 8} : Finset (Fin 12))]
      congr 1
      rw [← Finset.sum_add_sum_compl ({5, 8} : Finset (Fin 12)) fun p => tight.c i p * (tight.g p).value 0 x]
      rw [Finset.sum_eq_zero (s := ({5, 8} : Finset (Fin 12))), zero_add]
      · refine Finset.sum_congr rfl fun p hp => ?_
        have : ¬ (p = 5 ∨ p = 8) := by simpa using hp
        simp only [tight, if_neg this]
      · intro p hp
        have : p = 5 ∨ p = 8 := by simpa using hp
        simp only [tight, if_pos this, zero_mul]
    rw [split, e5, e8]
    simp only [Pi.zero_apply, sub_zero, Fin.sum_univ_three (f := fun k => ![0, 0, pc i] k * x k),
      Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, zero_mul, zero_add]
    ring

/-- The diffuse polynomial is bounded below: the s coefficients are not proportional to the p coefficients. -/
theorem sq_sum_lower (s0 s1 p0 p1 y : ℝ) (h : 0 < p0 ^ 2 + p1 ^ 2) :
    (s0 * p1 - s1 * p0) ^ 2 / (p0 ^ 2 + p1 ^ 2) ≤ (s0 + p0 * y) ^ 2 + (s1 + p1 * y) ^ 2 := by
  rw [div_le_iff₀ h]
  nlinarith [sq_nonneg (p0 * (s0 + p0 * y) + p1 * (s1 + p1 * y))]

/-- **Register F7 for LiH/STO-3G**: the gradient of the density points inward outside some ball about the lithium
nucleus. The radius is not computed. -/
theorem inwardAtInfinity : Topo.InwardAtInfinity (n := 2) (Topo.grad model.toReal.rho) := by
  have p2 : (0 : ℚ) < model.c 0 8 ^ 2 + model.c 1 8 ^ 2 := by decide +kernel
  have det : model.c 0 5 * model.c 1 8 - model.c 1 5 * model.c 0 8 ≠ 0 := by decide +kernel
  have P : 0 < pc 0 ^ 2 + pc 1 ^ 2 := by
    have := Rat.cast_pos (K := ℝ).2 p2
    push_cast at this
    exact this
  have D : sc 0 * pc 1 - sc 1 * pc 0 ≠ 0 := by
    have := Rat.cast_ne_zero (α := ℝ).2 det
    push_cast at this
    exact this
  have occ : ∀ i, model.toReal.occ i = 2 := fun i => by
    change ((model.occ i : ℚ) : ℝ) = 2
    have : ∀ i, model.occ i = 2 := by decide +kernel
    rw [this]; norm_num
  set m := 2 * ((sc 0 * pc 1 - sc 1 * pc 0) ^ 2 / (pc 0 ^ 2 + pc 1 ^ 2)) with hm
  have m0 : 0 < m := mul_pos two_pos (div_pos (lt_of_le_of_ne (sq_nonneg _) (pow_ne_zero 2 D).symm) P)
  obtain ⟨R, h⟩ := model.toReal.inward_of_diffuse diffuse (by norm_num) (fun i => by rw [occ]; norm_num) m0
    (fun y => by
      have s : ∀ i : Fin 2, ∑ k, ![0, 0, pc i] k * y k = pc i * y 2 := fun i => by
        simp [Fin.sum_univ_three]
      simp only [Fin.sum_univ_two, occ, s]
      have := sq_sum_lower (sc 0) (sc 1) (pc 0) (pc 1) (y 2) P
      rw [hm]
      linarith)
  refine ⟨R, fun x hx => ?_⟩
  have g : Topo.grad (n := 2) model.toReal.rho = model.toReal.drho :=
    topo_grad_eq (m := 2) model.toReal.hasFDerivAt_rho
  rw [g]
  simpa using h x (by simpa [Topo.sq] using hx)

end AimProofs.Densities.LiH
