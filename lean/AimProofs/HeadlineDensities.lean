/- Copyright (C) 2026 Eric Brown -/
/-
The rounded H2 model, end to end, in one statement: positivity, inward gradient at infinity, the complete list of
critical points by type, and the partition of space into the basins of the two maxima.
-/
import AimProofs.DensitiesH2

open MeasureTheory Set Filter

namespace AimProofs.Densities.H2

open AimProofs.Certify

/-- **H2 (rounded RHF/STO-3G model), end to end.** The density is positive everywhere, its gradient points inward
outside some ball, it has exactly 3 critical points (2 with three negative Hessian eigenvalues, 1 with two), and the
basins of the two maxima are Borel, disjoint and cover almost every point. -/
theorem positive_inward_census_partition :
    (∀ x, 0 < model.toReal.rho x) ∧ Topo.InwardAtInfinity (n := 2) (Topo.grad model.toReal.rho) ∧
    ∃ S : Finset (Fin 3 → ℝ), (∀ x, fderiv ℝ model.toReal.rho x = 0 ↔ x ∈ S) ∧ S.card = 3 ∧
      Topo.countType (n := 2) model.toReal.rho S 3 = 2 ∧
      Topo.countType (n := 2) model.toReal.rho S 2 = 1 ∧
      Topo.countType (n := 2) model.toReal.rho S 1 = 0 ∧
      Topo.countType (n := 2) model.toReal.rho S 0 = 0 ∧
      Basins.BasinPartition (Basins.gradient model.toReal.rho)
        (fun p : {p // p ∈ S ∧ Topo.negIndex (n := 2) model.toReal.rho p = 3} => p.1) := by
  obtain ⟨pos, inward, z, t⟩ := topology
  have count : ∀ j, (Finset.univ.filter fun k : Fin cert.ks.length => model.field.neg (cert.ks.get k) = j).card =
      ((List.ofFn fun k : Fin cert.ks.length => model.field.neg (cert.ks.get k)).filter (· = j)).length :=
    fun j => card_filter_eq_length_filter_ofFn _ j
  refine ⟨pos, inward, Finset.univ.image z, fun x => ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · rw [t.complete]; simp
  · rw [Finset.card_image_of_injective _ t.injective, Finset.card_univ, Fintype.card_fin]
    rfl
  iterate 4 rw [t.count, count, types_read]; rfl
  have back : ∀ p : {p // p ∈ Finset.univ.image z ∧ Topo.negIndex (n := 2) model.toReal.rho p = 3},
      ∃ k : {k // model.field.neg (cert.ks.get k) = 3}, z k.1 = p.1 := by
    rintro ⟨p, hp, h3⟩
    obtain ⟨k, -, rfl⟩ := Finset.mem_image.1 hp
    exact ⟨⟨k, (t.type k).2.2.symm.trans h3⟩, rfl⟩
  have fwd : ∀ k : {k // model.field.neg (cert.ks.get k) = 3},
      ∃ p : {p // p ∈ Finset.univ.image z ∧ Topo.negIndex (n := 2) model.toReal.rho p = 3}, p.1 = z k.1 :=
    fun k => ⟨⟨z k.1, Finset.mem_image_of_mem z (Finset.mem_univ _), (t.type k.1).2.2.trans k.2⟩, rfl⟩
  refine ⟨fun p => ?_, fun p q hpq => ?_, ?_⟩
  · obtain ⟨k, hk⟩ := back p
    simp only [← hk]
    exact t.partition.measurable k
  · obtain ⟨k, hk⟩ := back p
    obtain ⟨l, hl⟩ := back q
    simp only [← hk, ← hl]
    refine t.partition.disjoint fun h => hpq ?_
    exact Subtype.ext (hk.symm.trans (h ▸ hl))
  · refine t.partition.covers.mono fun x ⟨k, hk⟩ => ?_
    obtain ⟨p, hp⟩ := fwd k
    exact ⟨p, by simp only [hp]; exact hk⟩

end AimProofs.Densities.H2
