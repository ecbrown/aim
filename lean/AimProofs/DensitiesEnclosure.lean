/- Copyright (C) 2026 Eric Brown -/
/-
Interval enclosures, computable by the kernel, of Gaussian-basis densities with rational data: polynomial factors of
either sign, orbital coefficients of either sign.
-/
import AimProofs.DensitiesChecker
import AimProofs.DensitiesModel

open Matrix Set

namespace AimProofs.Densities

open AimProofs.Certify

variable {n P M : ℕ}

/-- Enclosure of `exp q` for rational `q`, usable down to `q = -64`; below, `[0, 10⁻⁹]`. -/
def expQ (q : ℚ) : Iv :=
  if -8 ≤ q then Iv.expPt q
  else if -64 ≤ q then Iv.square (Iv.square (Iv.square (Iv.expPt (q / 8))))
  else ⟨0, 1 / 1000000000⟩

theorem mem_expQ (q : ℚ) : Iv.Mem (Real.exp q) (expQ q) := by
  unfold expQ
  split_ifs with h1 h2
  · exact Iv.mem_expPt q
  · have a := Iv.mem_expPt (q / 8)
    have b := Iv.mem_square (Real.exp_pos _).le a
    have c := Iv.mem_square (sq_nonneg _) b
    have d := Iv.mem_square (sq_nonneg _) c
    have e : Real.exp q = ((Real.exp ((q / 8 : ℚ) : ℝ) ^ 2) ^ 2) ^ 2 := by
      rw [← pow_mul, ← pow_mul, ← Real.exp_nat_mul]
      push_cast
      ring_nf
    rw [e]
    exact d
  · refine ⟨by simpa using (Real.exp_pos _).le, ?_⟩
    have le : (q : ℝ) ≤ -64 := by exact_mod_cast (not_le.1 h2).le
    have a : Real.exp q ≤ Real.exp (-64) := Real.exp_le_exp.2 le
    have b : Real.exp (-64) ≤ 1 / 1000000000 := by
      rw [Real.exp_neg, one_div]
      refine inv_anti₀ (by norm_num) ?_
      have two : (2 : ℝ) ≤ Real.exp 1 := by have := Real.add_one_le_exp (1 : ℝ); linarith
      have := pow_le_pow_left₀ (by norm_num) two 64
      rw [← Real.exp_nat_mul] at this
      norm_num at this ⊢
      exact le_trans (by norm_num) this
    refine (a.trans b).trans (le_of_eq ?_)
    norm_num

/-- Enclosure of the exponential over an interval. -/
def expI (I : Iv) : Iv := ⟨(expQ I.lo).lo, (expQ I.hi).hi⟩

theorem mem_expI {x : ℝ} {I : Iv} (h : Iv.Mem x I) : Iv.Mem (Real.exp x) (expI I) :=
  ⟨(mem_expQ I.lo).1.trans (Real.exp_le_exp.2 h.1), (Real.exp_le_exp.2 h.2).trans (mem_expQ I.hi).2⟩

/-- Enclosure of a power. -/
def powI (I : Iv) : ℕ → Iv
  | 0 => Iv.pt 1
  | 1 => I
  | m + 2 => Iv.mul (Iv.sq I) (powI I m)

theorem mem_powI {x : ℝ} {I : Iv} (h : Iv.Mem x I) : ∀ m, Iv.Mem (x ^ m) (powI I m)
  | 0 => by simpa [powI] using Iv.mem_pt 1
  | 1 => by simpa [powI] using h
  | m + 2 => by
    rw [powI, add_comm, pow_add]
    exact Iv.mem_mul (Iv.mem_sq h) (mem_powI h m)

/-- The polynomial part of `fac`. -/
noncomputable def facPoly (l : ℕ) (α : ℝ) (d : ℕ) (t : ℝ) : ℝ :=
  match d with
    | 0 => t ^ l
    | 1 => l * t ^ (l - 1) - 2 * α * t ^ (l + 1)
    | _ => l * (l - 1 : ℕ) * t ^ (l - 2) - 2 * α * (2 * l + 1) * t ^ l + 4 * α ^ 2 * t ^ (l + 2)

theorem fac_eq (l : ℕ) (α : ℝ) (d : ℕ) (t : ℝ) : fac l α d t = facPoly l α d t * Real.exp (-(α * t ^ 2)) := rfl

/-- Its enclosure. -/
def facIv (l : ℕ) (α : ℚ) (d : ℕ) (I : Iv) : Iv :=
  match d with
    | 0 => powI I l
    | 1 => Iv.add (Iv.smul l (powI I (l - 1))) (Iv.smul (-(2 * α)) (powI I (l + 1)))
    | _ => Iv.add (Iv.add (Iv.smul (l * (l - 1 : ℕ)) (powI I (l - 2))) (Iv.smul (-(2 * α * (2 * l + 1))) (powI I l)))
        (Iv.smul (4 * α ^ 2) (powI I (l + 2)))

theorem mem_facIv (l : ℕ) (α : ℚ) (d : ℕ) {x : ℝ} {I : Iv} (h : Iv.Mem x I) :
    Iv.Mem (facPoly l α d x) (facIv l α d I) := by
  rcases d with _ | _ | d
  · exact mem_powI h l
  · have a := Iv.mem_add (Iv.mem_smul (l : ℚ) (mem_powI h (l - 1))) (Iv.mem_smul (-(2 * α)) (mem_powI h (l + 1)))
    have e : facPoly l α 1 x = ((l : ℚ) : ℝ) * x ^ (l - 1) + ((-(2 * α) : ℚ) : ℝ) * x ^ (l + 1) := by
      simp only [facPoly]; push_cast; ring
    rw [e]; exact a
  · have a := Iv.mem_add (Iv.mem_add (Iv.mem_smul ((l : ℚ) * ((l - 1 : ℕ) : ℚ)) (mem_powI h (l - 2)))
      (Iv.mem_smul (-(2 * α * (2 * (l : ℚ) + 1))) (mem_powI h l))) (Iv.mem_smul (4 * α ^ 2) (mem_powI h (l + 2)))
    have e : facPoly l α (d + 2) x = (((l : ℚ) * ((l - 1 : ℕ) : ℚ) : ℚ) : ℝ) * x ^ (l - 2) +
        ((-(2 * α * (2 * (l : ℚ) + 1)) : ℚ) : ℝ) * x ^ l + ((4 * α ^ 2 : ℚ) : ℝ) * x ^ (l + 2) := by
      simp only [facPoly]; push_cast; ring
    rw [e]; exact a

/-- Enclosure of a finite product. -/
def prodI : List Iv → Iv
  | [] => Iv.pt 1
  | I :: L => Iv.mul I (prodI L)

theorem mem_prodI {ι : Type*} (f : ι → ℝ) (F : ι → Iv) :
    ∀ L : List ι, (∀ i ∈ L, Iv.Mem (f i) (F i)) → Iv.Mem (L.map f).prod (prodI (L.map F))
  | [], _ => by simpa [prodI] using Iv.mem_pt 1
  | i :: L, h => by
    rw [List.map_cons, List.prod_cons, List.map_cons, prodI]
    exact Iv.mem_mul (h i (List.mem_cons_self ..)) (mem_prodI f F L fun j hj => h j (List.mem_cons_of_mem _ hj))

/-- A primitive with rational data. -/
structure QPrim (n : ℕ) where
  A : Fin n → ℚ
  α : ℚ
  l : Fin n → ℕ

/-- Orbitals with rational data. -/
structure QOrbitals (n P M : ℕ) where
  g : Fin P → QPrim n
  c : Fin M → Fin P → ℚ
  occ : Fin M → ℚ

def QPrim.toReal (g : QPrim n) : Prim n := ⟨rv g.A, g.α, g.l⟩

namespace QOrbitals

variable (S : QOrbitals n P M)

/-- The real model. -/
def toReal : Orbitals n P M := ⟨fun p => (S.g p).toReal, fun i p => (S.c i p : ℝ), fun i => (S.occ i : ℝ)⟩

end QOrbitals

/-- `x k - A k` over a box. -/
def QPrim.dIv (g : QPrim n) (B : QBox n) (k : Fin n) : Iv := Iv.add ⟨B.lo k, B.hi k⟩ (Iv.pt (-g.A k))

/-- Enclosure of a differentiated primitive over a box: one exponential for all coordinates. -/
def QPrim.evalIv (g : QPrim n) (d : Fin n → ℕ) (B : QBox n) : Iv :=
  Iv.round (Iv.mul (prodI ((List.finRange n).map fun k => facIv (g.l k) g.α (d k) (g.dIv B k)))
    (expI (Iv.round (Iv.neg (Iv.smul g.α (Iv.sum fun k => Iv.sq (g.dIv B k)))))))

theorem QPrim.mem_evalIv (g : QPrim n) (d : Fin n → ℕ) {B : QBox n} {x : Fin n → ℝ} (hx : x ∈ B.set) :
    Iv.Mem (g.toReal.value d x) (g.evalIv d B) := by
  have t : ∀ k, Iv.Mem (x k - (g.A k : ℝ)) (g.dIv B k) := by
    intro k
    have h : Iv.Mem (x k) ⟨B.lo k, B.hi k⟩ := hx k
    have := Iv.mem_add h (Iv.mem_pt (-g.A k))
    rwa [Rat.cast_neg, ← sub_eq_add_neg] at this
  have e : g.toReal.value d x =
      ((List.finRange n).map fun k => facPoly (g.l k) g.α (d k) (x k - g.A k)).prod *
        Real.exp (-((g.α : ℝ) * ∑ k, (x k - g.A k) ^ 2)) := by
    rw [← List.ofFn_eq_map, List.prod_ofFn, Finset.mul_sum, ← Finset.sum_neg_distrib, Real.exp_sum,
      ← Finset.prod_mul_distrib]
    rfl
  rw [e]
  refine Iv.mem_round (Iv.mem_mul (mem_prodI _ _ _ fun k _ => mem_facIv _ _ _ (t k)) (mem_expI (Iv.mem_round ?_)))
  exact Iv.mem_neg (Iv.mem_smul g.α (Iv.mem_sum fun k => Iv.mem_sq (t k)))

namespace QOrbitals

variable (S : QOrbitals n P M)

/-- Enclosure of orbital `i`, differentiated according to `d`. Primitives with coefficient zero are skipped. -/
def orbIv (i : Fin M) (d : Fin n → ℕ) (B : QBox n) : Iv :=
  Iv.round (Iv.sum fun p => if S.c i p = 0 then Iv.pt 0 else Iv.smul (S.c i p) ((S.g p).evalIv d B))

theorem mem_orbIv (i : Fin M) (d : Fin n → ℕ) {B : QBox n} {x : Fin n → ℝ} (hx : x ∈ B.set) :
    Iv.Mem (S.toReal.orb i d x) (S.orbIv i d B) := by
  refine Iv.mem_round (Iv.mem_sum fun p => ?_)
  split_ifs with h
  · simpa [toReal, h] using Iv.mem_pt 0
  · exact Iv.mem_smul (S.c i p) ((S.g p).mem_evalIv d hx)

/-- Enclosure of the gradient of the density. -/
def drhoIv (B : QBox n) (k : Fin n) : Iv :=
  Iv.round (Iv.sum fun i => Iv.smul (2 * S.occ i) (Iv.mul (S.orbIv i 0 B) (S.orbIv i (bump 0 k) B)))

/-- Enclosure of the Hessian of the density. -/
def ddrhoIv (B : QBox n) (k j : Fin n) : Iv :=
  Iv.round (Iv.sum fun i => Iv.smul (2 * S.occ i)
    (Iv.add (Iv.mul (S.orbIv i (bump 0 j) B) (S.orbIv i (bump 0 k) B))
      (Iv.mul (S.orbIv i 0 B) (S.orbIv i (bump (bump 0 k) j) B))))

/-- The checker's field of a rational orbital model. -/
noncomputable def field : Field n where
  grad := S.toReal.drho
  hess := S.toReal.ddrho
  gradIv := S.drhoIv
  hessIv := S.ddrhoIv
  deriv := S.toReal.hasFDerivAt_drho
  mem_grad B x hx k := by
    refine Iv.mem_round (Iv.mem_sum fun i => ?_)
    have h := Iv.mem_smul (2 * S.occ i) (Iv.mem_mul (S.mem_orbIv i 0 hx) (S.mem_orbIv i (bump 0 k) hx))
    simpa only [Rat.cast_mul, Rat.cast_ofNat, toReal] using h
  mem_hess B x hx k j := by
    refine Iv.mem_round (Iv.mem_sum fun i => ?_)
    have h := Iv.mem_smul (2 * S.occ i) (Iv.mem_add
      (Iv.mem_mul (S.mem_orbIv i (bump 0 j) hx) (S.mem_orbIv i (bump 0 k) hx))
      (Iv.mem_mul (S.mem_orbIv i 0 hx) (S.mem_orbIv i (bump (bump 0 k) j) hx)))
    simpa only [Rat.cast_mul, Rat.cast_ofNat, toReal] using h

theorem ddrho_isHermitian (x : Fin n → ℝ) : (S.toReal.ddrho x).IsHermitian := by
  refine Matrix.IsHermitian.ext fun k j => ?_
  simp only [Orbitals.ddrho, Matrix.of_apply, star_trivial]
  refine Finset.sum_congr rfl fun i _ => ?_
  have e : bump (bump (0 : Fin n → ℕ) j) k = bump (bump 0 k) j := by
    rcases eq_or_ne j k with h | h
    · subst h; rfl
    · unfold bump
      rw [Function.update_of_ne h.symm, Function.update_of_ne h, Function.update_comm h]
  rw [e, mul_comm (S.toReal.orb i (bump 0 k) x)]

end QOrbitals

end AimProofs.Densities
