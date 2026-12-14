/- Copyright (C) 2026 Eric Brown -/
/-
A selector determines the atoms under stated hypotheses; the regional-value and flux criteria tested here do not.

**Determination.** For a tame field, let an open region that no solution enters or leaves contain a point `a`, and let
every point of a set `P` (the peaks) that lies in its closure equal `a`. A point that ascends to a point of `P` lies in
the region exactly when it lies in the basin of `a`; with coverage almost everywhere (register S3, which
`ae_basin_peak` gives for J⁰) the region and the basin agree almost everywhere. The basin of an attracting peak meets
these hypotheses itself.

**Criteria that do not determine the atom.**
1. For a fixed region of finite positive volume, a constant added to a Lagrangian density (in positive dimension the
   divergence of `x ↦ c x₀ e₀`) changes no field variation on that region, yet sets its regional value to any number.
   Variations that move the region are changed, by `c` times the change of volume.
2. For the periodic density `2 + cos x` on the line, several intervals have zero net flux of `ρ'`, and an interval with
   zero flux at both ends can hold a maximum on its boundary.
3. Where a Lagrangian density vanishes, as the first-order Dirac matter Lagrangian does on its solutions
   (`Bridge.lagrangian_zero_of_diracAt`), every region inside has regional value zero.
No general impossibility theorem for boundary selection from the full Dirac-Maxwell action is established.
-/
import AimProofs.BasinBoundaryFlux
import AimProofs.BasinsPartition

open MeasureTheory Filter Set Real
open scoped Topology

namespace AimProofs.Determination

open AimProofs.Basins AimProofs.BasinInt

variable {n : ℕ} {V : (Fin n → ℝ) → (Fin n → ℝ)}

/-- A trajectory of a tame field follows its flow. -/
theorem traj_eq_flow (h : Tame V) {x : Fin n → ℝ} {γ : ℝ → (Fin n → ℝ)} (hγ : Traj V x γ) {t : ℝ}
    (ht : 0 ≤ t) : γ t = flow h t x := by
  have hf : Traj V x (fun s => flow h s x) := ⟨flow_zero h x, fun s _ => sol_flow h x s⟩
  exact Traj.unique h.smooth hγ hf (mem_Ici.2 ht)

/-- **Determination.** For a tame field, let `Ω` be an open region that no solution enters or leaves, `a` a point of
`Ω`, and `P` a set of points (the peaks) such that every point of `P` in the closure of `Ω` equals `a`. A point that
ascends to some point of `P` lies in `Ω` exactly when it lies in the basin of `a`. -/
theorem mem_iff_mem_basin (h : Tame V) {Ω : Set (Fin n → ℝ)} (inv : Invariant V Ω) (hΩ : IsOpen Ω)
    {P : Set (Fin n → ℝ)} {a : Fin n → ℝ} (ha : a ∈ Ω) (only : ∀ b ∈ P, b ∈ closure Ω → b = a)
    {x : Fin n → ℝ} (hx : ∃ b ∈ P, x ∈ basin V b) : x ∈ Ω ↔ x ∈ basin V a := by
  constructor
  · intro hxΩ
    obtain ⟨b, hbP, γ, hγ, hlim⟩ := hx
    have stay : ∀ t, 0 ≤ t → γ t ∈ Ω := fun t ht => by
      rw [traj_eq_flow h hγ ht]
      exact (inv.flow_mem_iff h t x).2 hxΩ
    have hb : b ∈ closure Ω := mem_closure_of_tendsto hlim (eventually_atTop.2 ⟨0, stay⟩)
    obtain rfl := only b hbP hb
    exact ⟨γ, hγ, hlim⟩
  · rintro ⟨γ, hγ, hlim⟩
    obtain ⟨T, hT⟩ := eventually_atTop.1 (hlim.eventually (hΩ.mem_nhds ha))
    have hin : γ (max T 0) ∈ Ω := hT _ (le_max_left _ _)
    rw [traj_eq_flow h hγ (le_max_right _ _)] at hin
    exact (inv.flow_mem_iff h _ x).1 hin

/-- **Determination, almost everywhere.** With the hypotheses of `mem_iff_mem_basin`, if almost every point ascends to
some point of `P` (coverage, register S3), the region and the basin of `a` agree almost everywhere: the atom is fixed
by the field and its peak. -/
theorem ae_mem_iff_mem_basin (h : Tame V) {Ω : Set (Fin n → ℝ)} (inv : Invariant V Ω) (hΩ : IsOpen Ω)
    {P : Set (Fin n → ℝ)} {a : Fin n → ℝ} (ha : a ∈ Ω) (only : ∀ b ∈ P, b ∈ closure Ω → b = a)
    (cover : ∀ᵐ x : Fin n → ℝ, ∃ b ∈ P, x ∈ basin V b) :
    ∀ᵐ x : Fin n → ℝ, (x ∈ Ω ↔ x ∈ basin V a) :=
  cover.mono fun _ hx => mem_iff_mem_basin h inv hΩ ha only hx

/-- Two regions of the kind in `mem_iff_mem_basin` around the same peak agree almost everywhere: the determination is
unique. -/
theorem ae_unique (h : Tame V) {Ω Ω' : Set (Fin n → ℝ)} (inv : Invariant V Ω) (inv' : Invariant V Ω')
    (hΩ : IsOpen Ω) (hΩ' : IsOpen Ω') {P : Set (Fin n → ℝ)} {a : Fin n → ℝ} (ha : a ∈ Ω) (ha' : a ∈ Ω')
    (only : ∀ b ∈ P, b ∈ closure Ω → b = a) (only' : ∀ b ∈ P, b ∈ closure Ω' → b = a)
    (cover : ∀ᵐ x : Fin n → ℝ, ∃ b ∈ P, x ∈ basin V b) : ∀ᵐ x : Fin n → ℝ, (x ∈ Ω ↔ x ∈ Ω') := by
  filter_upwards [ae_mem_iff_mem_basin h inv hΩ ha only cover,
    ae_mem_iff_mem_basin h inv' hΩ' ha' only' cover] with x h1 h2
  exact h1.trans h2.symm

/-- Two basins of a tame field with different limits are disjoint. -/
theorem disjoint_basin (h : Tame V) {a b : Fin n → ℝ} (hab : a ≠ b) : Disjoint (basin V a) (basin V b) := by
  rw [Set.disjoint_left]
  rintro x ⟨γ, hγ, la⟩ ⟨δ, hδ, lb⟩
  have e : EqOn γ δ (Ici 0) := Traj.unique h.smooth hγ hδ
  have lb' : Tendsto γ atTop (𝓝 b) := lb.congr' ((eventually_ge_atTop 0).mono fun t ht => (e ht).symm)
  exact hab (tendsto_nhds_unique la lb')

/-- **The hypotheses are met, by the basin itself.** For a tame field, let every point of `P` be attracting: it has an
open neighbourhood inside its basin (as a nondegenerate maximum does). Then the basin of a point `a` of `P` is open,
invariant, contains `a`, and holds no other point of `P` in its closure: it satisfies the hypotheses of
`mem_iff_mem_basin`, so with `ae_unique` it is, up to measure zero, the only region that does. -/
theorem basin_meets_hypotheses (h : Tame V) {P : Set (Fin n → ℝ)}
    (attract : ∀ b ∈ P, ∃ U, IsOpen U ∧ b ∈ U ∧ U ⊆ basin V b) {a : Fin n → ℝ} (ha : a ∈ P) :
    IsOpen (basin V a) ∧ Invariant V (basin V a) ∧ a ∈ basin V a ∧
      ∀ b ∈ P, b ∈ closure (basin V a) → b = a := by
  have openB : ∀ b ∈ P, IsOpen (basin V b) := fun b hb => by
    obtain ⟨U, oU, bU, sub⟩ := attract b hb
    exact isOpen_basin_of_attracting_neighborhood h oU bU sub
  have memB : ∀ b ∈ P, b ∈ basin V b := fun b hb => by
    obtain ⟨U, _, bU, sub⟩ := attract b hb
    exact sub bU
  refine ⟨openB a ha, invariant_basin h a, memB a ha, fun b hb hcl => ?_⟩
  by_contra hne
  obtain ⟨x, hxb, hxa⟩ := mem_closure_iff.1 hcl (basin V b) (openB b hb) (memB b hb)
  exact Set.disjoint_left.1 (disjoint_basin h (Ne.symm hne)) hxa hxb

/-! ### The J⁰ selector -/

/-- **The atom of the J⁰ selector is determined.** Take a Dirac state whose `J⁰ = ψ†ψ` (`Select.j0`, the number density
of the spinor made of its two parts, `Bridge.j0_eq_density`) is positive almost everywhere, vanishes at infinity and has
countably many critical points at positive density, with a tame gradient field. The peaks are the critical points at
positive density where no direction has positive curvature; they need not be maxima. An open region that no ascent of
`J⁰` enters or leaves, containing `a`, in whose closure every peak equals `a`, agrees almost everywhere with the basin of
`a`. Coverage comes from `ae_basin_peak`, the result under `j0_partition`. -/
theorem j0_atom_determined {m : ℕ} (s : Select.DiracState m) (pos : ∀ᵐ x : Select.Space, 0 < Select.j0 s x)
    (dec : Tendsto (Select.j0 s) (cocompact Select.Space) (𝓝 0)) (count : (criticalSet (Select.j0 s)).Countable)
    (tame : Tame (gradient (Select.j0 s))) {Ω : Set Select.Space} (inv : Invariant (gradient (Select.j0 s)) Ω)
    (hΩ : IsOpen Ω) {a : Select.Space} (ha : a ∈ Ω) (only : ∀ b ∈ peaks (Select.j0 s), b ∈ closure Ω → b = a) :
    ∀ᵐ x : Select.Space, (x ∈ Ω ↔ x ∈ basin (gradient (Select.j0 s)) a) :=
  ae_mem_iff_mem_basin tame inv hΩ ha only (ae_basin_peak (Select.contDiff_j0 s) pos dec count)

/-- **With the nuclei as labels.** Under the hypotheses of `j0_atom_determined`, a region containing nucleus `i`, in
whose closure every peak of `J⁰` equals that nucleus, agrees almost everywhere with the atom that the J⁰ selector gives
nucleus `i`. -/
theorem j0_selector_atom_determined {m : ℕ} (s : Select.DiracState m)
    (pos : ∀ᵐ x : Select.Space, 0 < Select.j0 s x) (dec : Tendsto (Select.j0 s) (cocompact Select.Space) (𝓝 0))
    (count : (criticalSet (Select.j0 s)).Countable) (tame : Tame (gradient (Select.j0 s))) {Ω : Set Select.Space}
    (inv : Invariant (gradient (Select.j0 s)) Ω) (hΩ : IsOpen Ω) (i : Fin m) (hi : s.nuclei i ∈ Ω)
    (only : ∀ b ∈ peaks (Select.j0 s), b ∈ closure Ω → b = s.nuclei i) :
    ∀ᵐ x : Select.Space, (x ∈ Ω ↔ x ∈ (Select.j0Selector m).basin s i) := by
  refine (j0_atom_determined s pos dec count tame inv hΩ hi only).mono fun x hx => ?_
  rw [hx]
  change x ∈ basin _ _ ↔ x ∈ Select.basinOf (gradient (Select.j0 s)) (s.nuclei i)
  rw [basinOf_eq_basin]

/-! ### The action does not determine a region -/

/-- The field `x ↦ c x₀ e₀`, whose divergence is the constant `c`. -/
noncomputable def linearField (c : ℝ) : (Fin (n + 1) → ℝ) →L[ℝ] (Fin (n + 1) → ℝ) :=
  (ContinuousLinearMap.single ℝ (fun _ : Fin (n + 1) => ℝ) 0).comp (c • ContinuousLinearMap.proj 0)

/-- In positive dimension a constant is a divergence: `div (x ↦ c x₀ e₀) = c`. -/
theorem divg_linearField (c : ℝ) (x : Fin (n + 1) → ℝ) : divg (linearField (n := n) c) x = c := by
  unfold divg
  rw [ContinuousLinearMap.fderiv]
  simp [linearField, Pi.single_apply, Finset.sum_ite_eq']

/-- A constant added to a function of a variation parameter changes no derivative. Applied to the action on a fixed
region, the field equations are those of the action without the constant. -/
theorem hasDerivAt_add_const_iff {A : ℝ → ℝ} {d C : ℝ} :
    HasDerivAt (fun ε => A ε + C) d 0 ↔ HasDerivAt A d 0 :=
  ⟨fun hd => by simpa using hd.add_const (-C), fun hd => hd.add_const C⟩

/-- **The regional value of a fixed region is not fixed by the field equations.** For a region of finite positive
volume and a Lagrangian density integrable on it, adding a suitable constant gives the region any regional value `t`.
In positive dimension the constant is a divergence (`divg_linearField`), and on the fixed region it changes no field
variation (`hasDerivAt_add_const_iff`); variations that move the region are changed. -/
theorem exists_const_regional_value (L : (Fin n → ℝ) → ℝ) {Ω : Set (Fin n → ℝ)} (hΩ : volume Ω ≠ ⊤)
    (hpos : 0 < volume.real Ω) (hL : IntegrableOn L Ω) (t : ℝ) : ∃ c : ℝ, ∫ x in Ω, (L x + c) = t := by
  refine ⟨(t - ∫ x in Ω, L x) / volume.real Ω, ?_⟩
  have hc : IntegrableOn (fun _ : Fin n → ℝ => (t - ∫ x in Ω, L x) / volume.real Ω) Ω :=
    integrableOn_const hΩ
  rw [integral_add hL hc, setIntegral_const, smul_eq_mul]
  field_simp
  ring

/-- The periodic model density `ρ = 2 + cos x` on the line, with maxima at the multiples of `2π` and minima at the odd
multiples of `π`. -/
noncomputable def cosDensity (x : ℝ) : ℝ := 2 + cos x

theorem hasDerivAt_cosDensity (x : ℝ) : HasDerivAt cosDensity (-sin x) x := by
  show HasDerivAt (fun y => 2 + cos y) (-sin x) x
  exact (hasDerivAt_cos x).const_add 2

theorem deriv_cosDensity : deriv cosDensity = fun x => -sin x := by
  funext x
  exact (hasDerivAt_cosDensity x).deriv

/-- The net outward flux of `ρ'` through the ends of `[a, b]`. -/
noncomputable def netFlux (a b : ℝ) : ℝ := deriv cosDensity b - deriv cosDensity a

/-- **Zero net flux does not fix the region.** Both `[-π, π]`, the closure of the basin `(-π, π)` of the maximum at
`0`, and the interval `[1/10, π - 1/10]`, which contains no maximum, have zero net flux. -/
theorem netFlux_zero_not_unique : netFlux (-π) π = 0 ∧ netFlux (1 / 10) (π - 1 / 10) = 0 := by
  constructor
  · simp [netFlux, deriv_cosDensity]
  · simp [netFlux, deriv_cosDensity, sin_pi_sub]

/-- **Zero flux at both ends needs an interior attractor.** `ρ'` vanishes at both ends of `[0, π]`, as at both ends of
`[-π, π]`, the closure of the basin of `0`, yet `[0, π]` holds the maximum `0` on its boundary. -/
theorem pointwise_flux_zero_boundary_peak :
    deriv cosDensity 0 = 0 ∧ deriv cosDensity π = 0 ∧ deriv cosDensity (-π) = 0 ∧
      ∀ x, cosDensity x ≤ cosDensity 0 := by
  refine ⟨by simp [deriv_cosDensity], by simp [deriv_cosDensity], by simp [deriv_cosDensity], fun x => ?_⟩
  simp only [cosDensity, cos_zero]
  linarith [cos_le_one x]

/-- **Where the Lagrangian vanishes, every region passes.** If a Lagrangian density vanishes on `K`, as the
first-order Dirac matter Lagrangian does wherever its field solves the Dirac equation
(`Bridge.lagrangian_zero_of_diracAt`), every region inside `K` has regional value zero, so a criterion on that value
cannot tell one region from another. -/
theorem regional_value_zero_of_vanishing {L : (Fin n → ℝ) → ℝ} {K Ω : Set (Fin n → ℝ)}
    (hK : ∀ x ∈ K, L x = 0) (hΩ : Ω ⊆ K) : ∫ x in Ω, L x = 0 :=
  setIntegral_eq_zero_of_forall_eq_zero fun x hx => hK x (hΩ hx)

end AimProofs.Determination
