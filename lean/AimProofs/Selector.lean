/- Copyright (C) 2026 Eric Brown -/
/-
Layer 1 of `POSTULATES.md` section S: a selector is a flow built from the state, and its attraction basins are the
atoms. The required properties S1, S2, S4, S5 and S6 are fields of the structure; S3, that the basins cover space
without overlap up to measure zero, is a separate named hypothesis (`Selector.Partition`), assumed where used.
-/
import Mathlib.Analysis.Calculus.ContDiff.Basic
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Shift
import Mathlib.MeasureTheory.Integral.Bochner.Set
import Mathlib.MeasureTheory.Measure.Lebesgue.Basic
import Mathlib.MeasureTheory.Constructions.Pi

open MeasureTheory Filter Set
open scoped Topology

namespace AimProofs.Select

/-- Points of space. -/
abbrev Space := Fin 3 → ℝ

/-- The basin of the point `a` under the flow `V`: starting points of trajectories `x' = V x`, defined for all
later times, that tend to `a`. -/
def basinOf (V : Space → Space) (a : Space) : Set Space :=
  {x | ∃ γ : ℝ → Space, γ 0 = x ∧ (∀ t, 0 ≤ t → HasDerivAt γ (V (γ t)) t) ∧ Tendsto γ atTop (𝓝 a)}

/-- A selector. `State` is what the flow is built from (fields and nuclear data), `G` labels gauge changes, `T`
labels the changes of frame under which a behaviour is claimed, and `I` labels attractors. -/
structure Selector (State G T I : Type*) where
  /-- The flow built from the state. -/
  V : State → Space → Space
  /-- The point attracting basin `i`. -/
  attractor : State → I → Space
  /-- S1: the action of a gauge change on states. -/
  gaugeAct : G → State → State
  /-- S1: the flow is gauge invariant. -/
  s1_flow : ∀ g s, V (gaugeAct g s) = V s
  /-- S1: so are the attractors. -/
  s1_attractor : ∀ g s, attractor (gaugeAct g s) = attractor s
  /-- S2: the singular set. -/
  singular : State → Set Space
  /-- S2: away from it the flow is once continuously differentiable. -/
  s2_regular : ∀ s x, x ∉ singular s → ContDiffAt ℝ 1 (V s) x
  /-- S2: the singular set has measure zero. -/
  s2_null : ∀ s, volume (singular s) = 0
  /-- S4: the name of the frame the selector is tied to. -/
  frameName : String
  /-- S4: action of a change of frame on states. -/
  moveState : T → State → State
  /-- S4: action on points. -/
  movePoint : T → Space → Space
  /-- S4: action on vectors. -/
  moveVector : T → Space → Space
  /-- S4: the flow transforms accordingly. Nothing is claimed for other changes of frame. -/
  s4_frame : ∀ τ s x, V (moveState τ s) (movePoint τ x) = moveVector τ (V s x)
  /-- S5: data describing a limit as `c` grows. -/
  LimitData : Type*
  /-- S5: the hypotheses under which a family of states indexed by `c` has that limit. -/
  admissible : (ℝ → State) → LimitData → Prop
  /-- S5: the limiting flow. -/
  limitV : LimitData → Space → Space
  /-- S5: the flow tends to the limiting flow at every point. -/
  s5_limit : ∀ family d, admissible family d → ∀ x, Tendsto (fun c => V (family c) x) atTop (𝓝 (limitV d x))
  /-- S5: the hypotheses can be met. -/
  s5_nonempty : ∃ family d, admissible family d
  /-- S6: the nodes of a state. -/
  nodes : State → Set Space
  /-- S6: what the selector says about its flow at a node. -/
  nodeLaw : State → Space → Space → Prop
  /-- S6: the flow obeys it at every regular node. -/
  s6_nodes : ∀ s x, x ∈ nodes s → x ∉ singular s → nodeLaw s x (V s x)

namespace Selector

variable {State G T I : Type*} (sel : Selector State G T I)

/-- The atom `i` of a state: the basin of its attractor. -/
def basin (s : State) (i : I) : Set Space :=
  basinOf (sel.V s) (sel.attractor s i)

/-- S3, a named hypothesis: the basins are measurable, overlap only in sets of measure zero, and cover space up to
a set of measure zero. -/
structure Partition (s : State) : Prop where
  measurable : ∀ i, MeasurableSet (sel.basin s i)
  disjoint : Pairwise fun i j => AEDisjoint volume (sel.basin s i) (sel.basin s j)
  covers : ∀ᵐ x : Space, ∃ i, x ∈ sel.basin s i

/-- Basins are forward invariant: a trajectory that starts in a basin stays in it. -/
theorem basinOf_invariant (V : Space → Space) (a : Space) (γ : ℝ → Space)
    (h : ∀ t, 0 ≤ t → HasDerivAt γ (V (γ t)) t) (hl : Tendsto γ atTop (𝓝 a)) (τ : ℝ) (hτ : 0 ≤ τ) :
    γ τ ∈ basinOf V a := by
  refine ⟨fun t => γ (t + τ), by simp, fun t ht => ?_, hl.comp (tendsto_atTop_add_const_right _ τ tendsto_id)⟩
  exact HasDerivAt.comp_add_const t τ (h (t + τ) (add_nonneg ht hτ))

/-- Atoms are gauge invariant, for every selector. -/
theorem basin_gauge (g : G) (s : State) (i : I) : sel.basin (sel.gaugeAct g s) i = sel.basin s i := by
  unfold basin
  rw [sel.s1_flow, sel.s1_attractor]

/-- **Additivity** for any selector whose basins partition space: the integral of an integrable quantity over all
space is the sum of its integrals over the atoms. -/
theorem additivity [Fintype I] {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {s : State}
    (hP : sel.Partition s) (f : Space → E) (hf : Integrable f) :
    ∫ x, f x = ∑ i, ∫ x in sel.basin s i, f x := by
  have cover : (⋃ i, sel.basin s i) =ᵐ[volume] (univ : Set Space) := by
    refine ae_eq_univ.2 ?_
    have := hP.covers
    rw [ae_iff] at this
    refine measure_mono_null ?_ this
    intro x hx
    simpa using hx
  rw [← setIntegral_univ, ← setIntegral_congr_set cover,
    integral_iUnion_ae (fun i => (hP.measurable i).nullMeasurableSet) hP.disjoint hf.integrableOn, tsum_fintype]

/-- **Net flux**: if the total of a source density (for instance the divergence of a current) vanishes over all
space, the totals over the atoms sum to zero. -/
theorem net_sum_zero [Fintype I] {s : State} (hP : sel.Partition s) (g : Space → ℝ) (hg : Integrable g)
    (h0 : ∫ x, g x = 0) : ∑ i, ∫ x in sel.basin s i, g x = 0 := by
  rw [← sel.additivity hP g hg, h0]

/-- With two atoms, what one loses the other gains. -/
theorem two_atom_transfer {s : State} (sel : Selector State G T (Fin 2)) (hP : sel.Partition s) (g : Space → ℝ)
    (hg : Integrable g) (h0 : ∫ x, g x = 0) :
    ∫ x in sel.basin s 0, g x = -∫ x in sel.basin s 1, g x := by
  have := sel.net_sum_zero hP g hg h0
  rw [Fin.sum_univ_two] at this
  exact eq_neg_of_add_eq_zero_left this

end Selector

end AimProofs.Select
