/- Copyright (C) 2026 Eric Brown -/
/-
From an accepted certificate to the AIM statements: the complete set of critical points, nondegeneracy, the basin
partition (property S3) and the Poincare-Hopf relation. Two facts about the far field enter as hypotheses and are
proved here for orbitals that are nonnegative combinations of s primitives.
-/
import AimProofs.DensitiesEnclosure
import AimProofs.DensitiesFar

open Matrix Set Filter MeasureTheory
open scoped Topology

namespace AimProofs.Densities

open AimProofs.Certify

variable {P M : ℕ}

theorem card_filter_eq_length_filter_ofFn {n : ℕ} (f : Fin n → ℕ) (j : ℕ) :
    (Finset.univ.filter fun k => f k = j).card = ((List.ofFn f).filter (· = j)).length := by
  rw [List.ofFn_eq_map, List.filter_map, List.length_map, Finset.card_def, Finset.filter_val]
  rfl

/-- The data of a certificate. -/
structure Cert where
  domain : QBox 3
  ks : List (KCert 3)
  tree : Tree 3

namespace QOrbitals

variable (S : QOrbitals 3 P M)

/-- Everything established for a molecule's density from one accepted certificate. -/
structure Topology (c : Cert) (z : Fin c.ks.length → (Fin 3 → ℝ)) : Prop where
  /-- the critical points are distinct -/
  injective : Function.Injective z
  /-- there are no others, on all of space -/
  complete : ∀ x, fderiv ℝ S.toReal.rho x = 0 ↔ x ∈ range z
  /-- each lies in its box, is nondegenerate and has the type the checker reads -/
  type : ∀ k, z k ∈ (c.ks.get k).B.set ∧ (Topo.hess (n := 2) S.toReal.rho (z k)).det ≠ 0 ∧
    Topo.negIndex (n := 2) S.toReal.rho (z k) = S.field.neg (c.ks.get k)
  /-- register F6 -/
  morse : Basins.Morse S.toReal.rho
  countable : (Basins.criticalSet S.toReal.rho).Countable
  /-- the number of critical points with `j` negative eigenvalues -/
  count : ∀ j, Topo.countType (n := 2) S.toReal.rho (Finset.univ.image z) j =
    (Finset.univ.filter fun k => S.field.neg (c.ks.get k) = j).card
  /-- Poincare-Hopf: maxima - bond points + ring points - cage points = 1 -/
  poincareHopf : (Topo.countType (n := 2) S.toReal.rho (Finset.univ.image z) 3 : ℤ) -
    Topo.countType (n := 2) S.toReal.rho (Finset.univ.image z) 2 +
    Topo.countType (n := 2) S.toReal.rho (Finset.univ.image z) 1 -
    Topo.countType (n := 2) S.toReal.rho (Finset.univ.image z) 0 = 1
  /-- property S3: the basins of the maxima are Borel, disjoint and cover almost every point -/
  partition : Basins.BasinPartition (Basins.gradient S.toReal.rho)
    (fun k : {k // S.field.neg (c.ks.get k) = 3} => z k.1)

/-- The checks the kernel runs. -/
noncomputable def accepts (c : Cert) : Bool := S.field.checkBoxes c.ks && S.field.checkTree c.ks c.domain c.tree

/-- **From a certificate to the topology.** Hypotheses besides the accepted certificate: positive exponents,
nonnegative occupations, a point of nonzero density, all zeros of the gradient in the certificate's domain, the
inward gradient at infinity (register F7), and every box without three negative eigenvalues has a positive one. -/
theorem topology (c : Cert) (hb : S.field.checkBoxes c.ks = true)
    (ht : S.field.checkTree c.ks c.domain c.tree = true)
    (types : ∀ k : Fin c.ks.length, S.field.neg (c.ks.get k) = 3 ∨ 0 < S.field.pos (c.ks.get k))
    (hα : ∀ p, 0 < (S.g p).α) (occ : ∀ i, 0 ≤ S.occ i) (ne : ∃ x, S.toReal.rho x ≠ 0)
    (far : ∀ x, S.toReal.drho x = 0 → x ∈ c.domain.set)
    (f7 : Topo.InwardAtInfinity (n := 2) (Topo.grad S.toReal.rho)) :
    ∃ z, S.Topology c z := by
  set R := S.toReal with hR
  have H : ∀ x, (S.field.hess x).IsHermitian := S.ddrho_isHermitian
  obtain ⟨z, inj, cover, each⟩ := S.field.sound hb ht H
  have g : Topo.grad (n := 2) R.rho = R.drho := topo_grad_eq (m := 2) R.hasFDerivAt_rho
  have h : ∀ x, Topo.hess (n := 2) R.rho x = R.ddrho x :=
    topo_hess_eq (m := 2) (H := R.ddrho) R.hasFDerivAt_rho R.hasFDerivAt_drho
  have bg : Basins.gradient R.rho = R.drho := basins_gradient_eq R.hasFDerivAt_rho
  have bh : ∀ x, Basins.hessian R.rho x = R.ddrho x := basins_hessian_eq R.hasFDerivAt_rho R.hasFDerivAt_drho
  have zero : ∀ x, R.drho x = 0 ↔ x ∈ range z := by
    intro x
    constructor
    · intro e
      obtain ⟨k, rfl⟩ := cover x (far x e) e
      exact mem_range_self k
    · rintro ⟨k, rfl⟩
      exact (each k).2.1
  have det : ∀ k, (R.ddrho (z k)).det ≠ 0 := fun k => (each k).2.2.1
  have idx : ∀ k, Topo.negIndex (n := 2) R.rho (z k) = S.field.neg (c.ks.get k) := fun k =>
    (negIndex_eq_numNeg (m := 2) (h (z k)) (H (z k))).trans (each k).2.2.2.2
  have morse : Basins.Morse R.rho := by
    intro p hp v hv
    obtain ⟨k, rfl⟩ := (zero p).1 (by rw [← bg]; exact hp.1)
    rw [bh] at hv
    exact eq_zero_of_mulVec_eq_zero (det k) hv
  have smooth : ContDiff ℝ 2 R.rho := R.rho_contDiff
  have countable := Basins.countable_criticalSet_of_morse smooth morse
  have count : ∀ j, Topo.countType (n := 2) R.rho (Finset.univ.image z) j =
      (Finset.univ.filter fun k => S.field.neg (c.ks.get k) = j).card := by
    intro j
    rw [Topo.countType, Finset.filter_image, Finset.card_image_of_injective _ inj]
    simp only [idx]
  have ph := Topo.poincare_hopf_molecule (ρ := R.rho) R.rho_contDiff f7 (Finset.univ.image z)
    (fun x => by
      rw [g, zero]
      simp)
    (fun y hy => by
      obtain ⟨k, -, rfl⟩ := Finset.mem_image.1 hy
      rw [h]
      exact det k)
  have pos := R.rho_ae_pos (fun i => by change (0 : ℝ) ≤ (S.occ i : ℝ); exact_mod_cast occ i) ne
  have dec := R.rho_tendsto_zero (fun p => by
    change (0 : ℝ) < ((S.g p).α : ℝ)
    exact_mod_cast hα p) (by norm_num)
  have peaks : Basins.peaks R.rho ⊆ range (fun k : {k // S.field.neg (c.ks.get k) = 3} => z k.1) := by
    intro p hp
    obtain ⟨k, rfl⟩ := (zero p).1 (by rw [← bg]; exact hp.1.1)
    rcases types k with t | t
    · exact ⟨⟨k, t⟩, rfl⟩
    · refine absurd ?_ hp.2
      rw [bh]
      exact exists_pos_dir (H (z k)) (lt_of_lt_of_eq t (each k).2.2.2.1.symm)
  refine ⟨z, inj, fun x => ?_, fun k => ⟨(each k).1, ?_, idx k⟩, morse, countable, count, ph, ?_⟩
  · rw [R.fderiv_rho_eq_zero_iff, zero]
  · rw [h]
    exact det k
  · exact Basins.basinPartition_of_peaks smooth pos dec countable
      (fun a b e => Subtype.ext (inj e)) peaks

end QOrbitals

/-! ### The far field for nonnegative s combinations -/

namespace Orbitals

variable {n P M : ℕ} {S : Orbitals n P M}

/-- Beyond all centres in one coordinate the density strictly decreases in that coordinate. -/
theorem PositiveS.drho_ne_zero_of_beyond (h : S.PositiveS) {x : Fin n → ℝ} {k : Fin n} {σ : ℝ}
    (hk : ∀ p, 0 < σ * (x k - (S.g p).A k)) : S.drho x k ≠ 0 := by
  have prim : ∀ p, σ * (S.g p).value (bump 0 k) x < 0 := by
    intro p
    have e : σ * (S.g p).value (bump 0 k) x =
        -(2 * (S.g p).α * (S.g p).value 0 x * (σ * (x k - (S.g p).A k))) := by
      rw [Prim.eval_grad_s (h.s p)]; ring
    rw [e]
    refine neg_neg_of_pos (mul_pos (mul_pos (mul_pos two_pos (h.exp p)) ?_) (hk p))
    rw [Prim.eval_zero_s (h.s p)]
    exact Real.exp_pos _
  have orb : ∀ i, σ * S.orb i (bump 0 k) x < 0 := by
    intro i
    have e : σ * S.orb i (bump 0 k) x = ∑ p, S.c i p * (σ * (S.g p).value (bump 0 k) x) := by
      rw [Orbitals.orb, Finset.mul_sum]
      exact Finset.sum_congr rfl fun _ _ => by ring
    rw [e]
    obtain ⟨p, hp⟩ := h.some i
    exact Finset.sum_neg' (fun q _ => mul_nonpos_of_nonneg_of_nonpos (h.coef i q) (prim q).le)
      ⟨p, Finset.mem_univ p, mul_neg_of_pos_of_neg hp (prim p)⟩
  have total : σ * S.drho x k < 0 := by
    have e : σ * S.drho x k = ∑ i, 2 * S.occ i * S.orb i 0 x * (σ * S.orb i (bump 0 k) x) := by
      rw [Orbitals.drho, Finset.mul_sum]
      exact Finset.sum_congr rfl fun _ _ => by ring
    rw [e]
    have : Nonempty (Fin M) := ⟨⟨0, h.orbital⟩⟩
    exact Finset.sum_neg (fun i _ => mul_neg_of_pos_of_neg
      (mul_pos (mul_pos two_pos (h.occ i)) (h.orb_pos i x)) (orb i)) Finset.univ_nonempty
  intro z
  rw [z, mul_zero] at total
  exact lt_irrefl _ total

/-- Every critical point lies in every coordinate box that contains the centres. -/
theorem PositiveS.mem_box_of_drho_eq_zero (h : S.PositiveS) (hP : 0 < P) {lo hi : Fin n → ℝ}
    (hA : ∀ p k, lo k ≤ (S.g p).A k ∧ (S.g p).A k ≤ hi k) {x : Fin n → ℝ} (hx : S.drho x = 0) (k : Fin n) :
    lo k ≤ x k ∧ x k ≤ hi k := by
  constructor
  · by_contra c
    refine h.drho_ne_zero_of_beyond (k := k) (σ := -1) (x := x) (fun p => ?_) (congrFun hx k)
    have := (hA p k).1
    linarith [not_le.1 c]
  · by_contra c
    refine h.drho_ne_zero_of_beyond (k := k) (σ := 1) (x := x) (fun p => ?_) (congrFun hx k)
    have := (hA p k).2
    linarith [not_le.1 c]

end Orbitals

namespace QOrbitals

variable (S : QOrbitals 3 P M)

/-- The decidable conditions of the positive-s class, with a rational radius containing all centres. -/
def checkPositiveS (c : Cert) (R : ℚ) : Bool :=
  decide (0 < M) && decide (0 < P) && decide (∀ p, (S.g p).l = 0 ∧ 0 < (S.g p).α) &&
  decide (∀ i p, 0 ≤ S.c i p) && decide (∀ i, (∃ p, 0 < S.c i p) ∧ 0 < S.occ i) &&
  decide (∀ p k, c.domain.lo k ≤ (S.g p).A k ∧ (S.g p).A k ≤ c.domain.hi k) &&
  decide (0 ≤ R) && decide (∀ p, ∑ k, (S.g p).A k ^ 2 < R ^ 2)

/-- The kernel check of the type condition. -/
noncomputable def checkTypes (c : Cert) : Bool :=
  c.ks.all fun K => decide (S.field.neg K = 3 ∨ 0 < S.field.pos K)

/-- **A complete end-to-end statement for the positive-s class.** Three kernel checks give the whole topology; every
hypothesis of the basin and counting theorems is discharged. -/
theorem topology_of_positiveS (c : Cert) (R : ℚ) (hs : S.checkPositiveS c R = true)
    (hb : S.field.checkBoxes c.ks = true) (ht : S.field.checkTree c.ks c.domain c.tree = true)
    (hty : S.checkTypes c = true) :
    S.toReal.PositiveS ∧ (∀ x, 0 < S.toReal.rho x) ∧
    Topo.InwardAtInfinity (n := 2) (Topo.grad S.toReal.rho) ∧ ∃ z, S.Topology c z := by
  simp only [checkPositiveS, Bool.and_eq_true, decide_eq_true_eq] at hs
  obtain ⟨⟨⟨⟨⟨⟨⟨hM, hP⟩, hs⟩, hc⟩, hsome⟩, hA⟩, R0⟩, hR⟩ := hs
  have pos : S.toReal.PositiveS := by
    refine ⟨fun p => (hs p).1, fun p => ?_, fun i p => ?_, fun i => ?_, fun i => ?_, hM⟩
    · change (0 : ℝ) < ((S.g p).α : ℝ)
      exact_mod_cast (hs p).2
    · change (0 : ℝ) ≤ (S.c i p : ℝ)
      exact_mod_cast hc i p
    · obtain ⟨p, hp⟩ := (hsome i).1
      exact ⟨p, by change (0 : ℝ) < (S.c i p : ℝ); exact_mod_cast hp⟩
    · change (0 : ℝ) < (S.occ i : ℝ)
      exact_mod_cast (hsome i).2
  have f7 : Topo.InwardAtInfinity (n := 2) (Topo.grad S.toReal.rho) := by
    refine ⟨(R : ℝ), fun x hx => ?_⟩
    have g : Topo.grad (n := 2) S.toReal.rho = S.toReal.drho := topo_grad_eq (m := 2) S.toReal.hasFDerivAt_rho
    rw [g]
    refine pos.inward (R := (R : ℝ)) (by exact_mod_cast R0) (fun p => ?_) hx
    have := Rat.cast_lt (K := ℝ).2 (hR p)
    push_cast at this
    exact this
  refine ⟨pos, pos.rho_pos, f7, ?_⟩
  refine S.topology c hb ht (fun k => ?_) (fun p => (hs p).2) (fun i => (hsome i).2.le)
    ⟨0, (pos.rho_pos 0).ne'⟩ (fun x e k => ?_) f7
  · exact of_decide_eq_true (List.all_eq_true.1 hty _ (List.get_mem _ _))
  · refine pos.mem_box_of_drho_eq_zero hP (lo := rv c.domain.lo) (hi := rv c.domain.hi) (fun p k => ?_) e k
    exact ⟨Rat.cast_le.2 (hA p k).1, Rat.cast_le.2 (hA p k).2⟩

end QOrbitals

end AimProofs.Densities
