/- Copyright (C) 2026 Eric Brown -/
import Mathlib.MeasureTheory.Constructions.BorelSpace.Metric
import Mathlib.MeasureTheory.Measure.Continuity
import AimProofs.BasinIntTransport
import AimProofs.OpenAtomTransport

/-!
# The surface law, part 4: a conserved current has no basin of positive volume

The atoms of a selector are the attraction basins of its flow. A flow that preserves volume, as the flow of a
divergence-free field does (Liouville), carries a set of positive volume to sets of the same volume at every time, so
it cannot send a set of positive volume into a shrinking ball. The argument is Egorov's, written for this case: the sets
`S_N` of points that stay in a ball from time `N` on increase to the points that converge, and each has at most the
volume of the ball.

* `measure_setOf_tendsto_eq_zero`: for maps `f_k` that preserve a measure, the set of points with `f_k x → a` has
  measure at most that of every ball about `a`, hence measure zero when `a` carries no mass and a ball about it has
  finite measure.
* `measurePreserving_flow`: the flow of a divergence-free tame field preserves volume. Liouville's theorem in the
  integral form of `BasinInt.hasDerivAt_integral_comp_flow` makes `t ↦ ∫ f ∘ φ_t` constant.
* `volume_basin_eq_zero`: for such a field in positive dimension, no basin has positive volume.
* `not_partition_of_divg_eq_zero`: a selector whose flow is such a field, with countably many attractors, does not
  satisfy the partition requirement: its atoms have volume zero and cannot cover space. The same holds when the flow
  is the current of a Dirac field whose density has zero time derivative (`not_partition_of_stationary_current`);
  that this current is tame is a hypothesis.
-/

open MeasureTheory Filter Set Metric
open scoped Topology ENNReal Matrix

namespace AimProofs.SurfaceLaw

/-! ### Measure-preserving maps cannot concentrate a set of positive measure at a point -/

section Abstract

variable {X : Type*} [MetricSpace X] [MeasurableSpace X] [OpensMeasurableSpace X] {μ : Measure X}

/-- **Measure-preserving maps do not converge to a point on a set of positive measure.** Let each `f k` preserve `μ`,
let the point `a` carry no mass and let some closed ball about `a` have finite measure. Then the set of points `x` with
`f k x → a` has measure zero. No measurability of that set is needed. -/
theorem measure_setOf_tendsto_eq_zero {a : X} (ha : μ {a} = 0) (hfin : ∃ r > 0, μ (closedBall a r) ≠ ⊤)
    {f : ℕ → X → X} (hf : ∀ k, MeasurePreserving (f k) μ μ) :
    μ {x | Tendsto (fun k => f k x) atTop (𝓝 a)} = 0 := by
  set B : Set X := {x | Tendsto (fun k => f k x) atTop (𝓝 a)} with hB
  -- the set is no larger than any closed ball about `a`
  have key : ∀ r > 0, μ B ≤ μ (closedBall a r) := by
    intro r hr
    set S : ℕ → Set X := fun N => {x | ∀ k ≥ N, f k x ∈ closedBall a r} with hS
    have mono : Monotone S := fun N M hNM x hx k hk => hx k (hNM.trans hk)
    have cover : B ⊆ ⋃ N, S N := by
      intro x hx
      obtain ⟨N, hN⟩ := eventually_atTop.1 (hx.eventually (closedBall_mem_nhds a hr))
      exact mem_iUnion.2 ⟨N, hN⟩
    calc μ B ≤ μ (⋃ N, S N) := measure_mono cover
      _ = ⨆ N, μ (S N) := mono.measure_iUnion
      _ ≤ μ (closedBall a r) := iSup_le fun N => by
          calc μ (S N) ≤ μ (f N ⁻¹' closedBall a r) := measure_mono fun x hx => hx N le_rfl
            _ = μ (closedBall a r) := (hf N).measure_preimage measurableSet_closedBall.nullMeasurableSet
  -- the balls shrink to `{a}`
  obtain ⟨r₀, hr₀, hfin₀⟩ := hfin
  have lim : Tendsto (fun r : ℝ => μ (cthickening r {a})) (𝓝 0) (𝓝 (μ {a})) := by
    refine tendsto_measure_cthickening_of_isClosed ⟨r₀, hr₀, ?_⟩ isClosed_singleton
    rwa [cthickening_singleton a hr₀.le]
  rw [ha] at lim
  have lim' : Tendsto (fun r : ℝ => μ (cthickening r {a})) (𝓝[>] 0) (𝓝 0) := lim.mono_left nhdsWithin_le_nhds
  refine le_antisymm (ge_of_tendsto lim' ?_) zero_le
  filter_upwards [self_mem_nhdsWithin] with r hr
  rw [cthickening_singleton a (le_of_lt hr)]
  exact key r hr

end Abstract

/-! ### The flow of a divergence-free tame field preserves volume -/

section Flow

open AimProofs.BasinInt AimProofs.Basins

variable {n : ℕ} {V : (Fin n → ℝ) → (Fin n → ℝ)}

/-- **Liouville's theorem, integral form.** If a tame field has zero divergence, the integral of any integrable
function along the flow does not depend on the time. At time zero the derivative is `-∫ f div V`
(`hasDerivAt_integral_comp_flow`); the group law moves it to every time. -/
theorem integral_comp_flow_eq_of_divg_eq_zero (h : Tame V) (hdiv : ∀ x, divg V x = 0) {f : (Fin n → ℝ) → ℝ}
    (hf : Integrable f) (t : ℝ) : ∫ x, f (flow h t x) = ∫ x, f x := by
  have hderiv : ∀ t₀ : ℝ, HasDerivAt (fun t => ∫ x, f (flow h t x)) 0 t₀ := by
    intro t₀
    have hg : Integrable fun x => f (flow h t₀ x) := integrable_comp_flow h hf t₀
    have h0 : HasDerivAt (fun s => ∫ x, f (flow h (t₀ + s) x)) 0 0 := by
      have := hasDerivAt_integral_comp_flow h hg
      simp only [hdiv, mul_zero, integral_zero, neg_zero, flow_add] at this
      exact this
    have h0' : HasDerivAt (fun s => ∫ x, f (flow h (t₀ + s) x)) 0 (t₀ - t₀) := by rwa [sub_self]
    have h1 := h0'.comp_sub_const t₀ t₀
    simpa only [add_sub_cancel] using h1
  have hconst := is_const_of_deriv_eq_zero (f := fun t => ∫ x, f (flow h t x))
    (fun t => (hderiv t).differentiableAt) (fun t => (hderiv t).deriv) t 0
  simpa only [flow_zero] using hconst

/-- The flow of a divergence-free tame field does not increase the volume of a preimage. -/
theorem volume_preimage_flow_le (h : Tame V) (hdiv : ∀ x, divg V x = 0) (t : ℝ) {A : Set (Fin n → ℝ)}
    (hA : MeasurableSet A) : volume (flow h t ⁻¹' A) ≤ volume A := by
  by_cases hAtop : volume A = ⊤
  · rw [hAtop]
    exact le_top
  have hAfin : volume A < ⊤ := lt_top_iff_ne_top.2 hAtop
  set f : (Fin n → ℝ) → ℝ := A.indicator (1 : (Fin n → ℝ) → ℝ) with hf
  have hint : Integrable f := (integrable_indicator_iff hA).2 (integrableOn_const hAfin.ne)
  have hmeas : MeasurableSet (flow h t ⁻¹' A) := (continuous_flow_right h t).measurable hA
  have hfl : ∀ x, f (flow h t x) = (flow h t ⁻¹' A).indicator (1 : (Fin n → ℝ) → ℝ) x := by
    intro x
    by_cases hx : flow h t x ∈ A
    · simp [hf, hx]
    · simp [hf, hx]
  have hint' : Integrable (fun x => f (flow h t x)) := integrable_comp_flow h hint t
  have hint'' : Integrable ((flow h t ⁻¹' A).indicator (1 : (Fin n → ℝ) → ℝ)) := by
    simpa only [hfl] using hint'
  have hfin' : volume (flow h t ⁻¹' A) < ⊤ := by
    have := (integrable_indicator_iff hmeas).1 hint''
    exact ((integrableOn_const_iff (by simp)).1 this).resolve_left fun h0 => one_ne_zero (eNorm_eq_zero.1 h0)
  have h1 := integral_comp_flow_eq_of_divg_eq_zero h hdiv hint t
  simp only [hfl] at h1
  rw [integral_indicator_one hmeas, hf, integral_indicator_one hA] at h1
  rw [measureReal_def, measureReal_def] at h1
  exact ((ENNReal.toReal_eq_toReal_iff' hfin'.ne hAfin.ne).1 h1).le

/-- **The flow of a divergence-free tame field preserves volume**, as an equality for every measurable set. -/
theorem volume_preimage_flow_eq (h : Tame V) (hdiv : ∀ x, divg V x = 0) (t : ℝ) {A : Set (Fin n → ℝ)}
    (hA : MeasurableSet A) : volume (flow h t ⁻¹' A) = volume A := by
  refine le_antisymm (volume_preimage_flow_le h hdiv t hA) ?_
  have hmeas : MeasurableSet (flow h t ⁻¹' A) := (continuous_flow_right h t).measurable hA
  have e : flow h (-t) ⁻¹' (flow h t ⁻¹' A) = A := by
    ext x
    simp only [mem_preimage, flow_flow_neg]
  calc volume A = volume (flow h (-t) ⁻¹' (flow h t ⁻¹' A)) := by rw [e]
    _ ≤ volume (flow h t ⁻¹' A) := volume_preimage_flow_le h hdiv (-t) hmeas

/-- **Each map of the flow preserves volume.** -/
theorem measurePreserving_flow (h : Tame V) (hdiv : ∀ x, divg V x = 0) (t : ℝ) :
    MeasurePreserving (flow h t) volume volume :=
  ⟨(continuous_flow_right h t).measurable,
    Measure.ext fun A hA => by rw [Measure.map_apply (continuous_flow_right h t).measurable hA,
      volume_preimage_flow_eq h hdiv t hA]⟩

end Flow

/-! ### No basin of positive volume -/

section Basin

open AimProofs.BasinInt AimProofs.Basins

variable {n : ℕ}

/-- **No basin of positive volume for a complete flow that preserves volume.** Let `V` be once continuously
differentiable on space of positive dimension, and let `φ t` take each `x` along its solution of `x' = V x` for
`t ≥ 0` and preserve volume. Then the basin of every point `a` has volume zero. The preservation is taken as a
hypothesis here; `volume_basin_eq_zero` derives it from `div V = 0` for tame fields. -/
theorem volume_basin_eq_zero_of_measurePreserving {V : (Fin n → ℝ) → (Fin n → ℝ)} (hV : ContDiff ℝ 1 V)
    (hn : 0 < n) {φ : ℝ → (Fin n → ℝ) → (Fin n → ℝ)} (htraj : ∀ x, Traj V x fun t => φ t x)
    (hφ : ∀ t, 0 ≤ t → MeasurePreserving (φ t) volume volume) (a : Fin n → ℝ) : volume (basin V a) = 0 := by
  have : Nonempty (Fin n) := ⟨⟨0, hn⟩⟩
  have hsub : basin V a ⊆ {x | Tendsto (fun k : ℕ => φ k x) atTop (𝓝 a)} := by
    rintro x ⟨γ, hγ, hlim⟩
    have e : EqOn γ (fun t => φ t x) (Ici 0) := Traj.unique hV hγ (htraj x)
    have hlim' : Tendsto (fun t => φ t x) atTop (𝓝 a) :=
      hlim.congr' ((eventually_ge_atTop 0).mono fun t ht => e ht)
    exact hlim'.comp tendsto_natCast_atTop_atTop
  refine measure_mono_null hsub ?_
  exact measure_setOf_tendsto_eq_zero (measure_singleton a) ⟨1, one_pos, measure_closedBall_lt_top.ne⟩
    fun k => hφ k (Nat.cast_nonneg k)

/-- **A divergence-free tame field has no basin of positive volume.** Let `V` be once continuously differentiable,
bounded and Lipschitz (`Tame`), with zero divergence, on space of positive dimension. Its flow preserves volume
(`measurePreserving_flow`), so the basin of every point has volume zero. -/
theorem volume_basin_eq_zero {V : (Fin n → ℝ) → (Fin n → ℝ)} (h : Tame V) (hdiv : ∀ x, divg V x = 0) (hn : 0 < n)
    (a : Fin n → ℝ) : volume (basin V a) = 0 :=
  volume_basin_eq_zero_of_measurePreserving h.smooth hn (φ := flow h)
    (fun x => ⟨flow_zero h x, fun t _ => sol_flow h x t⟩) (fun t _ => measurePreserving_flow h hdiv t) a

/-- **The basins of countably many points do not cover space.** For a divergence-free tame field in positive
dimension, it is not true that almost every point lies in the basin of one of countably many points. -/
theorem not_ae_exists_mem_basin {V : (Fin n → ℝ) → (Fin n → ℝ)} (h : Tame V) (hdiv : ∀ x, divg V x = 0)
    (hn : 0 < n) {ι : Type*} [Countable ι] (a : ι → Fin n → ℝ) : ¬ ∀ᵐ x, ∃ i, x ∈ basin V (a i) := by
  intro hcov
  have hnull : volume (⋃ i, basin V (a i)) = 0 :=
    measure_iUnion_null fun i => volume_basin_eq_zero h hdiv hn (a i)
  have hcompl : volume (⋃ i, basin V (a i))ᶜ = 0 := by
    rw [ae_iff] at hcov
    convert hcov using 2
    ext x
    simp
  have hall : volume (univ : Set (Fin n → ℝ)) = 0 := by
    refine le_antisymm ?_ zero_le
    calc volume (univ : Set (Fin n → ℝ))
        = volume ((⋃ i, basin V (a i)) ∪ (⋃ i, basin V (a i))ᶜ) := by rw [union_compl_self]
      _ ≤ volume (⋃ i, basin V (a i)) + volume (⋃ i, basin V (a i))ᶜ := measure_union_le _ _
      _ = 0 := by rw [hnull, hcompl, add_zero]
  exact (Measure.IsOpenPosMeasure.open_pos (μ := (volume : Measure (Fin n → ℝ))) univ isOpen_univ
    ⟨fun _ => 0, mem_univ _⟩) hall

/-- **Each atom of a selector with a divergence-free tame flow has volume zero.** The atoms of a selector are the
basins of its attractors (`Select.Selector.basin`). -/
theorem volume_selector_basin_eq_zero {State G T I : Type*} (sel : Select.Selector State G T I) (s : State)
    (h : Tame (sel.V s)) (hdiv : ∀ x, divg (sel.V s) x = 0) (i : I) : volume (sel.basin s i) = 0 := by
  rw [Select.Selector.basin, basinOf_eq_basin]
  exact volume_basin_eq_zero h hdiv (by norm_num : 0 < 3) _

/-- **The atoms of such a selector do not cover space when they are countably many.** It is not true that almost
every point lies in an atom. -/
theorem not_ae_exists_mem_selector_basin {State G T I : Type*} [Countable I] (sel : Select.Selector State G T I)
    (s : State) (h : Tame (sel.V s)) (hdiv : ∀ x, divg (sel.V s) x = 0) :
    ¬ ∀ᵐ x : Select.Space, ∃ i, x ∈ sel.basin s i := by
  intro hcov
  refine not_ae_exists_mem_basin h hdiv (by norm_num : 0 < 3) (sel.attractor s) ?_
  filter_upwards [hcov] with x hx
  obtain ⟨i, hi⟩ := hx
  exact ⟨i, by rwa [Select.Selector.basin, basinOf_eq_basin] at hi⟩

/-- **A selector whose flow is divergence-free and tame, with countably many attractors, fails the partition
requirement.** The covering clause of `Select.Selector.Partition` (property S3) fails, by
`not_ae_exists_mem_selector_basin`. -/
theorem not_partition_of_divg_eq_zero {State G T I : Type*} [Countable I] (sel : Select.Selector State G T I)
    (s : State) (h : Tame (sel.V s)) (hdiv : ∀ x, divg (sel.V s) x = 0) : ¬ sel.Partition s :=
  fun hP => not_ae_exists_mem_selector_basin sel s h hdiv hP.covers

/-- **The dimension must be positive.** In dimension zero space is one point of volume one, every field on it is tame
with zero divergence, and the basin of the point is all of space. -/
theorem volume_basin_ne_zero_of_dim_zero :
    ∃ (V : (Fin 0 → ℝ) → (Fin 0 → ℝ)) (_ : Tame V), (∀ x, divg V x = 0) ∧
      ∀ a : Fin 0 → ℝ, volume (basin V a) ≠ 0 := by
  have hsub : ∀ x y : Fin 0 → ℝ, x = y := fun x y => Subsingleton.elim x y
  refine ⟨fun x => x, ⟨contDiff_id, ⟨0, fun x => by rw [hsub x 0]; simp⟩, 0,
    LipschitzWith.of_dist_le_mul fun x y => by rw [hsub x y, dist_self]; simp⟩, fun x => by simp [divg], fun a => ?_⟩
  have hall : basin (fun x : Fin 0 → ℝ => x) a = univ := by
    refine eq_univ_of_forall fun x => ⟨fun _ => x, ⟨rfl, fun t _ => ?_⟩, ?_⟩
    · rw [hsub x 0]
      simpa using hasDerivAt_const t (0 : Fin 0 → ℝ)
    · rw [hsub x a]
      exact tendsto_const_nhds
  rw [hall]
  exact (Measure.IsOpenPosMeasure.open_pos (μ := (volume : Measure (Fin 0 → ℝ))) univ isOpen_univ
    ⟨fun _ => 0, mem_univ _⟩)

end Basin

/-! ### The current of a stationary state -/

section Stationary

open AimProofs.OpenAtom

variable {n : ℕ} {s : Type*} [Fintype s] [DecidableEq s]

/-- **The current of a Dirac field with a time-independent density has zero divergence.** Let the Dirac equation
hold at every point of the time `t` and let the density `ψ†ψ` have zero time derivative there. Local conservation
(`dirac_continuity`), `∂_t ρ + div j = 0`, leaves `div j = 0` for the current `j_k = c ψ†α_kψ` at that time. -/
theorem divg_current_eq_zero_of_stationary (c : ℝ) (α : Fin (n + 1) → Matrix s s ℂ) (β : Matrix s s ℂ)
    (hα : ∀ k, (α k)ᴴ = α k) (hβ : βᴴ = β) (A : Fin (n + 1) → ℝ × (Fin (n + 1) → ℝ) → ℝ)
    (φ : ℝ × (Fin (n + 1) → ℝ) → ℝ) (ψ : ℝ × (Fin (n + 1) → ℝ) → s → ℂ) (F1_psi : ContDiff ℝ 1 ψ) (t : ℝ)
    (heq : ∀ x, Open.DiracAt c α β A φ ψ (t, x)) (hstat : ∀ x, Open.dt (Open.density ψ) (t, x) = 0)
    (x : Fin (n + 1) → ℝ) :
    AimProofs.BasinInt.divg (curAt (Open.current c α ψ) t) x = 0 := by
  have h1 := Open.dirac_continuity c α β hα hβ A φ ψ (t, x) (F1_psi.differentiable one_ne_zero _) (heq x)
  rw [hstat x, zero_add] at h1
  have h2 : OpenAtom.divg (curAt (Open.current c α ψ) t) x = ∑ k, Open.dx k (Open.current c α ψ k) (t, x) :=
    divg_curAt (Open.contDiff_current c α ψ F1_psi) t x
  exact h2.trans h1

/-- **A selector whose flow is the current of a Dirac field with a time-independent density fails the partition
requirement.** Let a selector in three-space have, at the state `st`, the flow `V = (j_k)`, the current of a Dirac field
at the time `t` whose density has zero time derivative there (as for a stationary state), and let that flow be tame
and the attractors countably many. Then the covering clause of `Partition` fails. -/
theorem not_partition_of_stationary_current {State G T I : Type*} [Countable I] (sel : Select.Selector State G T I)
    (st : State) (c : ℝ) (α : Fin 3 → Matrix s s ℂ) (β : Matrix s s ℂ) (hα : ∀ k, (α k)ᴴ = α k) (hβ : βᴴ = β)
    (A : Fin 3 → ℝ × (Fin 3 → ℝ) → ℝ) (φ : ℝ × (Fin 3 → ℝ) → ℝ) (ψ : ℝ × (Fin 3 → ℝ) → s → ℂ)
    (F1_psi : ContDiff ℝ 1 ψ) (t : ℝ) (heq : ∀ x, Open.DiracAt c α β A φ ψ (t, x))
    (hstat : ∀ x, Open.dt (Open.density ψ) (t, x) = 0) (hV : sel.V st = curAt (Open.current c α ψ) t)
    (h : AimProofs.BasinInt.Tame (sel.V st)) : ¬ sel.Partition st :=
  not_partition_of_divg_eq_zero sel st h fun x => by
    rw [hV]
    exact divg_current_eq_zero_of_stationary c α β hα hβ A φ ψ F1_psi t heq hstat x

end Stationary

end AimProofs.SurfaceLaw
