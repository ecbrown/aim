/- Copyright (C) 2026 Eric Brown -/
/-
H2 at 1.4 bohr in RHF/STO-3G: the density of the rounded rational model in `Data/H2.lean` (the certified object, not the
exact molecule). Complete critical points, basin partition and Poincare-Hopf, every hypothesis discharged.
Assembled by the script mk.py; the subdivision tree comes from the untrusted generator gen.py.
-/
import AimProofs.DensitiesComplete
import AimProofs.DensitiesDataH2
import AimProofs.DensitiesH2Tree0

open MeasureTheory Set Filter

namespace AimProofs.Densities.H2

open AimProofs.Certify

def t2 : Tree 3 := .split 2 (-3/100) t3 t4

theorem ok2 : model.field.checkTree boxes ⟨![0, 0, -7/10], ![0, 0, 587167/1000000]⟩ t2 = true :=
  model.field.checkTree_split (hi := ![0, 0, -3/100]) (lo := ![0, 0, -3/100])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok3 ok4

def t1 : Tree 3 := .split 2 (587167/1000000) t2 t5

theorem ok1 : model.field.checkTree boxes ⟨![0, 0, -7/10], ![0, 0, 647167/1000000]⟩ t1 = true :=
  model.field.checkTree_split (hi := ![0, 0, 587167/1000000]) (lo := ![0, 0, 587167/1000000])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok2 ok5

def t0 : Tree 3 := .split 2 (647167/1000000) t1 t6

theorem ok0 : model.field.checkTree boxes ⟨![0, 0, -7/10], ![0, 0, 7/10]⟩ t0 = true :=
  model.field.checkTree_split (hi := ![0, 0, 647167/1000000]) (lo := ![0, 0, 647167/1000000])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok1 ok6


/-- The certificate: the box containing all centres, the isolating boxes and the tree. -/
def cert : Cert := ⟨⟨![0, 0, -7/10], ![0, 0, 7/10]⟩, boxes, t0⟩

theorem positiveS_accepted : model.checkPositiveS cert 1 = true := by
  unfold QOrbitals.checkPositiveS; decide +kernel

theorem boxes_accepted : model.field.checkBoxes cert.ks = true := by decide +kernel

theorem tree_accepted : model.field.checkTree cert.ks cert.domain cert.tree = true := ok0

theorem types_accepted : model.checkTypes cert = true := by decide +kernel

/-- The numbers of negative eigenvalues the checker reads, box by box. -/
theorem types_read : (List.ofFn fun k : Fin cert.ks.length => model.field.neg (cert.ks.get k)) =
    [3, 3, 2] := by decide +kernel

/-- **H2 at 1.4 bohr, end to end.** The density is positive everywhere, satisfies register F7, and one accepted
certificate gives its complete topology. -/
theorem topology :
    (∀ x, 0 < model.toReal.rho x) ∧ Topo.InwardAtInfinity (n := 2) (Topo.grad model.toReal.rho) ∧
    ∃ z, model.Topology cert z :=
  (model.topology_of_positiveS cert 1 positiveS_accepted boxes_accepted tree_accepted types_accepted).2

/-- There are exactly 3 critical points on all of space: 2 maxima, 1 bond points, 0 ring points
and no cage point. -/
theorem census :
    ∃ S : Finset (Fin 3 → ℝ), (∀ x, fderiv ℝ model.toReal.rho x = 0 ↔ x ∈ S) ∧ S.card = 3 ∧
      Topo.countType (n := 2) model.toReal.rho S 3 = 2 ∧
      Topo.countType (n := 2) model.toReal.rho S 2 = 1 ∧
      Topo.countType (n := 2) model.toReal.rho S 1 = 0 ∧
      Topo.countType (n := 2) model.toReal.rho S 0 = 0 := by
  obtain ⟨-, -, z, t⟩ := topology
  have count : ∀ j, (Finset.univ.filter fun k : Fin cert.ks.length => model.field.neg (cert.ks.get k) = j).card =
      ((List.ofFn fun k : Fin cert.ks.length => model.field.neg (cert.ks.get k)).filter (· = j)).length := by
    intro j
    exact card_filter_eq_length_filter_ofFn _ j
  refine ⟨Finset.univ.image z, fun x => ?_, ?_, ?_, ?_, ?_, ?_⟩
  · rw [t.complete]
    simp
  · rw [Finset.card_image_of_injective _ t.injective, Finset.card_univ, Fintype.card_fin]
    rfl
  all_goals rw [t.count, count, types_read]; rfl

end AimProofs.Densities.H2
