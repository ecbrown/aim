/- Copyright (C) 2026 Eric Brown -/
/-
Pointwise zero density-gradient flux on a regular patch of an actual basin
boundary. The basin is defined by forward attraction. A regular defining
function for the patch is a hypothesis.
-/
import AimProofs.BasinIntZeroFlux

open Filter MeasureTheory Set
open scoped Topology
open AimProofs.Basins

namespace AimProofs.BasinInt

variable {n : ℕ} {V : (Fin n → ℝ) → (Fin n → ℝ)}

/-- Each time map has the opposite-time map as a continuous inverse. -/
noncomputable def flowHomeomorph (h : Tame V) (t : ℝ) : (Fin n → ℝ) ≃ₜ (Fin n → ℝ) where
  toFun := flow h t
  invFun := flow h (-t)
  left_inv := flow_neg_flow h t
  right_inv := flow_flow_neg h t
  continuous_toFun := continuous_flow_right h t
  continuous_invFun := continuous_flow_right h (-t)

/-- The frontier of an invariant region is invariant because every time map
is a homeomorphism preserving the whole region. -/
theorem Invariant.invariant_frontier {Ω : Set (Fin n → ℝ)} (h : Tame V) (hΩ : Invariant V Ω) :
    Invariant V (frontier Ω) := by
  intro γ hγ h₀ t
  rw [congrFun (hγ.eq_flow h) t]
  let e := flowHomeomorph h t
  have preimage : e ⁻¹' Ω = Ω := by
    ext x
    exact hΩ.flow_mem_iff h t x
  change e (γ 0) ∈ frontier Ω
  change γ 0 ∈ e ⁻¹' frontier Ω
  rwa [e.preimage_frontier, preimage]

/-- If an open neighborhood of the attractor lies in the basin, the entire
basin is open. Its points are exactly those that enter that neighborhood. -/
theorem isOpen_basin_of_attracting_neighborhood (h : Tame V) {a : Fin n → ℝ}
    {U : Set (Fin n → ℝ)} (openU : IsOpen U) (ha : a ∈ U) (inside : U ⊆ basin V a) :
    IsOpen (basin V a) := by
  have region : basin V a = ⋃ t : ℝ, flow h t ⁻¹' U := by
    ext x
    constructor
    · rintro ⟨γ, trajectory, limit⟩
      have reference : Traj V x (fun t => flow h t x) := ⟨flow_zero h x, fun t _ => sol_flow h x t⟩
      have agrees := Traj.unique h.smooth trajectory reference
      have eventuallyIn : ∀ᶠ t in atTop, γ t ∈ U := limit.eventually (openU.mem_nhds ha)
      obtain ⟨t, htU, ht⟩ := (eventuallyIn.and (eventually_ge_atTop (0 : ℝ))).exists
      have eq : γ t = flow h t x := agrees ht
      refine mem_iUnion.2 ⟨t, ?_⟩
      change flow h t x ∈ U
      rwa [← eq]
    · intro into
      obtain ⟨t, ht⟩ := mem_iUnion.1 into
      exact ((invariant_basin h a).flow_mem_iff h t x).1 (inside ht)
  rw [region]
  exact isOpen_iUnion fun t => openU.preimage (continuous_flow_right h t)

/-- The derivative of any local defining function for the frontier vanishes
along the vector field. The patch may be curved and may be specified only
near `x`. -/
theorem Invariant.fderiv_boundary_eq_zero {Ω : Set (Fin n → ℝ)} (h : Tame V)
    (hΩ : Invariant V Ω) {x : Fin n → ℝ} (hx : x ∈ frontier Ω) (q : (Fin n → ℝ) → ℝ)
    (hq : DifferentiableAt ℝ q x)
    (hpatch : ∀ᶠ y in 𝓝 x, y ∈ frontier Ω → q y = 0) :
    fderiv ℝ q x (V x) = 0 := by
  have dh : HasDerivAt (fun t => flow h t x) (V x) 0 := by
    simpa only [flow_zero] using sol_flow h x 0
  have dv : HasDerivAt (fun t => q (flow h t x)) (fderiv ℝ q x (V x)) 0 := by
    exact (show HasFDerivAt q (fderiv ℝ q x) (flow h 0 x) by
      simpa only [flow_zero] using hq.hasFDerivAt).comp_hasDerivAt 0 dh
  have near : ∀ᶠ t in 𝓝 (0 : ℝ), q (flow h t x) = 0 := by
    have lim : Tendsto (fun t => flow h t x) (𝓝 0) (𝓝 x) := by
      simpa only [flow_zero] using dh.continuousAt.tendsto
    filter_upwards [lim.eventually hpatch] with t ht
    exact ht (hΩ.invariant_frontier h _ (sol_flow h x) (by simpa only [flow_zero] using hx) t)
  exact dv.unique ((hasDerivAt_const (0 : ℝ) (0 : ℝ)).congr_of_eventuallyEq near)

/-- At a regular patch of a gradient basin's frontier, the density gradient
has zero component along any normal represented by a multiple of the
patch's defining gradient. -/
theorem basin_boundary_gradient_flux_zero (ρ q : (Fin n → ℝ) → ℝ)
    (h : Tame (gradient ρ)) (a x : Fin n → ℝ)
    (hx : x ∈ frontier (basin (gradient ρ) a)) (hq : DifferentiableAt ℝ q x)
    (hpatch : ∀ᶠ y in 𝓝 x, y ∈ frontier (basin (gradient ρ) a) → q y = 0)
    (c : ℝ) : ∑ k, gradient ρ x k * (c * gradient q x k) = 0 := by
  have hz := (invariant_basin h a).fderiv_boundary_eq_zero h hx q hq hpatch
  rw [fderiv_apply_eq_sum] at hz
  calc
    _ = c * ∑ k, gradient ρ x k * gradient q x k := by
      rw [Finset.mul_sum]
      exact Finset.sum_congr rfl fun _ _ => by ring
    _ = 0 := by rw [hz, mul_zero]

/-- The pointwise boundary identity for the electron-sector Dirac density
on a fixed time slice, with local surface and tame flow hypotheses. -/
theorem j0_basin_boundary_flux_zero {m : ℕ} (s : Select.DiracState m)
    (h : Tame (gradient (Select.j0 s))) (q : (Fin 3 → ℝ) → ℝ) (a x : Fin 3 → ℝ)
    (hx : x ∈ frontier (basin (gradient (Select.j0 s)) a)) (hq : DifferentiableAt ℝ q x)
    (hpatch : ∀ᶠ y in 𝓝 x, y ∈ frontier (basin (gradient (Select.j0 s)) a) → q y = 0)
    (c : ℝ) : ∑ k, gradient (Select.j0 s) x k * (c * gradient q x k) = 0 :=
  basin_boundary_gradient_flux_zero (Select.j0 s) q h a x hx hq hpatch c

/-- Label a smooth Morse `J⁰` partition by its peaks. Peak labels are coordinates,
so a nonnuclear maximum participates in the same way as a nuclear maximum. -/
theorem j0_allPeak_partition {m : ℕ} (s : Select.DiracState m)
    (pos : ∀ᵐ x : Select.Space, 0 < Select.j0 s x)
    (dec : Tendsto (Select.j0 s) (cocompact Select.Space) (𝓝 0)) (morse : Morse (Select.j0 s)) :
    BasinPartition (gradient (Select.j0 s)) (Subtype.val : ↥(peaks (Select.j0 s)) → Select.Space) := by
  have smooth := Select.contDiff_j0 s
  refine basinPartition_of_peaks smooth pos dec (countable_criticalSet_of_morse smooth morse)
    Subtype.val_injective ?_
  exact fun p hp => ⟨⟨p, hp⟩, rfl⟩

end AimProofs.BasinInt
