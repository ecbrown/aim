/- Copyright (C) 2026 Eric Brown -/
/-
What the weak zero-flux identity gives for a quantum state on regions that the gradient of its density preserves,
in particular on basins: equality of the two kinetic energies, the virial balance with the surface virial kept as a
volume integral, and the first variation of Schroedinger's functional over a family of basins, with no
differentiability of the family.
-/
import AimProofs.BasinIntReynolds
import AimProofs.CoreComplexKinetic
import AimProofs.CoreLocalForce
import AimProofs.OpenAtomAction

open MeasureTheory Filter Set Complex
open scoped Topology NNReal
open AimProofs.Basins AimProofs.Core AimProofs.OpenAtom

namespace AimProofs.BasinInt

variable {n : ℕ}

/-! ### The two kinetic energies -/

/-- **`∫_Ω K = ∫_Ω G`** for complex orbitals in a vector potential, over a region that the gradient flow of the
density preserves. Equivalently the atomic Lagrangian vanishes. -/
theorem setIntegral_kineticK_eq_kineticG {ι : Type*} [Fintype ι] (c : ℝ) (A : Fin (n + 1) → Pt n → ℝ)
    (occ : ι → ℝ) (ψ : ι → Pt n → ℂ) (hψ : ∀ a, ContDiff ℝ 2 (ψ a)) (hA : ∀ k, Differentiable ℝ (A k))
    (h : Tame (Basins.gradient (cdensity occ ψ))) {Ω : Set (Pt n)} (mΩ : MeasurableSet Ω)
    (inv : Invariant (Basins.gradient (cdensity occ ψ)) Ω)
    (ig : IntegrableOn (fun x => ‖Basins.gradient (cdensity occ ψ) x‖ / (1 + ‖x‖)) Ω)
    (il : IntegrableOn (laplacian (cdensity occ ψ)) Ω) (iG : IntegrableOn (ckineticG c A occ ψ) Ω) :
    IntegrableOn (ckineticK c A occ ψ) Ω ∧ ∫ x in Ω, ckineticK c A occ ψ x = ∫ x in Ω, ckineticG c A occ ψ x := by
  have cρ : ContDiff ℝ 2 (cdensity occ ψ) :=
    ContDiff.sum fun a _ => contDiff_const.mul (contDiff_normSq (hψ a))
  have e : ckineticK c A occ ψ = fun x => ckineticG c A occ ψ x + -(1 / 4) * laplacian (cdensity occ ψ) x := by
    funext x
    rw [laplacian_eq_lap _ cρ, ← ckineticK_sub_ckineticG c A occ ψ x (fun a => (hψ a).contDiffAt)
      (fun k => hA k x)]
    ring
  have i : IntegrableOn (fun x => -(1 / 4) * laplacian (cdensity occ ψ) x) Ω := il.const_mul _
  rw [e]
  refine ⟨iG.add i, ?_⟩
  rw [integral_add iG i, integral_const_mul, setIntegral_laplacian_eq_zero h mΩ inv ig il, mul_zero, add_zero]

/-! ### The virial balance of one orbital -/

/-- **The virial balance on a basin**, one particle in a stationary state:
`∫_Ω (2G - |ψ|² x·∇W) = -∫_Ω div (virial flux)`. The right side is the surface virial written as a volume
integral; nothing here turns it into an integral over the boundary or shows that it vanishes. -/
theorem setIntegral_virial (W : Pt n → ℝ) (E : ℝ) (ψ : Pt n → ℂ) (hψ : ContDiff ℝ 3 ψ) (hW : Differentiable ℝ W)
    (heq : ∀ y, ham W ψ y = (E : ℂ) * ψ y) (h : Tame (Basins.gradient fun y => normSq (ψ y))) {Ω : Set (Pt n)}
    (mΩ : MeasurableSet Ω) (inv : Invariant (Basins.gradient fun y => normSq (ψ y)) Ω)
    (ig : IntegrableOn (fun x => ‖Basins.gradient (fun y => normSq (ψ y)) x‖ / (1 + ‖x‖)) Ω)
    (il : IntegrableOn (laplacian fun y => normSq (ψ y)) Ω)
    (iS : IntegrableOn (fun x => ∑ l, pd l (virialFlux ψ l) x) Ω) :
    ∫ x in Ω, (2 * gradKinetic ψ x - normSq (ψ x) * ∑ k, x k * pd k W x)
      = -∫ x in Ω, ∑ l, pd l (virialFlux ψ l) x := by
  have cρ : ContDiff ℝ 2 fun y => normSq (ψ y) := contDiff_normSq (hψ.of_le (by norm_num))
  have e : (fun x => 2 * gradKinetic ψ x - normSq (ψ x) * ∑ k, x k * pd k W x)
      = fun x => (1 / 4) * laplacian (fun y => normSq (ψ y)) x - ∑ l, pd l (virialFlux ψ l) x := by
    funext x
    have := stationary_local_virial W E ψ x hψ.contDiffAt (hW x) (Eventually.of_forall heq)
    rw [laplacian_eq_lap _ cρ]
    linarith
  have i : IntegrableOn (fun x => (1 / 4) * laplacian (fun y => normSq (ψ y)) x) Ω := il.const_mul _
  rw [e, integral_sub i iS, integral_const_mul, setIntegral_laplacian_eq_zero h mΩ inv ig il, mul_zero, zero_sub]

/-! ### Schwinger's variation over basins -/

theorem lap_add_mul {f g : Pt n → ℝ} (hf : ContDiff ℝ 2 f) (hg : ContDiff ℝ 2 g) (r : ℝ) (x : Pt n) :
    lap (fun y => f y + r * g y) x = lap f x + r * lap g x := by
  unfold lap
  rw [Finset.mul_sum, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun k _ => ?_
  have p : partialD k (fun z => f z + r * g z) = fun z => partialD k f z + r * partialD k g z := by
    funext z
    exact partialD_add_smul' (hf.differentiable two_ne_zero z) (hg.differentiable two_ne_zero z) r k
  rw [p]
  exact partialD_add_smul' ((contDiff_partialD hf k).differentiable one_ne_zero x)
    ((contDiff_partialD hg k).differentiable one_ne_zero x) r k

theorem rhoS_expand (u v α β : Pt n → ℝ) (s : ℝ) :
    rhoS (fun y => u y + s * α y) (fun y => v y + s * β y)
      = fun y => (rhoS u v y + s * deltaRhoS u v α β y) + s ^ 2 * rhoS α β y := by
  funext y
  unfold rhoS deltaRhoS
  ring

theorem lap_rhoS_expand {u v α β : Pt n → ℝ} (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v)
    (hα : ContDiff ℝ 2 α) (hβ : ContDiff ℝ 2 β) (hd : ContDiff ℝ 2 (deltaRhoS u v α β)) (s : ℝ) (x : Pt n) :
    lap (rhoS (fun y => u y + s * α y) (fun y => v y + s * β y)) x
      = lap (rhoS u v) x + s * lap (deltaRhoS u v α β) x + s ^ 2 * lap (rhoS α β) x := by
  have a : ContDiff ℝ 2 (rhoS u v) := contDiff_rhoS hu hv
  have b : ContDiff ℝ 2 (rhoS α β) := contDiff_rhoS hα hβ
  rw [rhoS_expand, lap_add_mul (a.add (contDiff_const.mul hd)) b, lap_add_mul a hd]

/-- On a stationary solution, the term of `G - (1/4) ∇²ρ` linear in the variation is the divergence of the
generator current `(1/2)(α∇u - u∇α + β∇v - v∇β)`. -/
theorem gLin_sub_lap_on_solution {W u v α β : Pt n → ℝ} (hu : ContDiff ℝ 3 u) (hv : ContDiff ℝ 3 v)
    (hα : ContDiff ℝ 3 α) (hβ : ContDiff ℝ 3 β) {x : Pt n} (st : StatAt W u v x) :
    gLin W u v α β x - (1 / 4) * lap (deltaRhoS u v α β) x = OpenAtom.divg (halfCur u v α β) x := by
  have two : ∀ f : Pt n → ℝ, ContDiff ℝ 3 f → ContDiff ℝ 2 f := fun f hf => hf.of_le (by norm_num)
  have one : ∀ f : Pt n → ℝ, ContDiff ℝ 3 f → ContDiff ℝ 1 f := fun f hf => hf.of_le (by norm_num)
  have cd : ContDiff ℝ 3 (deltaRhoS u v α β) := contDiff_const.mul ((hu.mul hα).add (hv.mul hβ))
  have ch : ContDiff ℝ 1 (halfCur u v α β) := by
    refine contDiff_pi.2 fun k => contDiff_const.mul ?_
    exact ((((one α hα).mul (contDiff_partialD (two u hu) k)).sub ((one u hu).mul (contDiff_partialD (two α hα) k))).add
      ((one β hβ).mul (contDiff_partialD (two v hv) k))).sub ((one v hv).mul (contDiff_partialD (two β hβ) k))
  have cg : ContDiff ℝ 1 (gradVec (deltaRhoS u v α β)) := contDiff_gradVec (two _ cd)
  have split : flowVec u v α β
      = fun y => halfCur u v α β y + (1 / 4 : ℝ) • gradVec (deltaRhoS u v α β) y := by
    funext y k
    have du := (one u hu).differentiable one_ne_zero y
    have dv := (one v hv).differentiable one_ne_zero y
    have dα := (one α hα).differentiable one_ne_zero y
    have dβ := (one β hβ).differentiable one_ne_zero y
    have g : partialD k (deltaRhoS u v α β) y
        = 2 * (u y * partialD k α y + α y * partialD k u y + (v y * partialD k β y + β y * partialD k v y)) := by
      have s : partialD k (deltaRhoS u v α β) y
          = 2 * (partialD k (fun z => u z * α z) y + partialD k (fun z => v z * β z) y) := by
        unfold partialD deltaRhoS
        have m1 : DifferentiableAt ℝ (fun z => u z * α z) y := du.mul dα
        have m2 : DifferentiableAt ℝ (fun z => v z * β z) y := dv.mul dβ
        rw [fderiv_const_mul (m1.fun_add m2), fderiv_fun_add m1 m2]
        rfl
      rw [s, partialD_mul' du dα, partialD_mul' dv dβ]
    change α y * partialD k u y + β y * partialD k v y
      = halfCur u v α β y k + (1 / 4) * partialD k (deltaRhoS u v α β) y
    rw [g]
    unfold halfCur
    ring
  have dv : OpenAtom.divg (flowVec u v α β) x
      = OpenAtom.divg (halfCur u v α β) x + (1 / 4) * lap (deltaRhoS u v α β) x := by
    rw [← divg_gradVec (two _ cd), split]
    unfold OpenAtom.divg
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [fderiv_fun_add (ch.differentiable one_ne_zero x)
      (by exact (cg.differentiable one_ne_zero x).const_smul (1 / 4 : ℝ)),
      fderiv_fun_const_smul (cg.differentiable one_ne_zero x)]
    rfl
  rw [gLin_on_solution (two u hu) (two v hv) (one α hα) (one β hβ) st, dv]
  ring

/-- What is asked of the regions at the parameter value `s`: the trial density `|ψ + s η|²` has a bounded
Lipschitz gradient, and the region is measurable and preserved by that gradient flow. A basin of the trial density
is such a region. -/
def AtomAt (u v α β : Pt n → ℝ) (Ω : Set (Pt n)) (s : ℝ) : Prop :=
  Tame (Basins.gradient (rhoS (fun y => u y + s * α y) (fun y => v y + s * β y))) ∧ MeasurableSet Ω ∧
    Invariant (Basins.gradient (rhoS (fun y => u y + s * α y) (fun y => v y + s * β y))) Ω

theorem atomAt_basin {u v α β : Pt n → ℝ} {s : ℝ}
    (h : Tame (Basins.gradient (rhoS (fun y => u y + s * α y) (fun y => v y + s * β y)))) (a : Pt n) :
    AtomAt u v α β (basin (Basins.gradient (rhoS (fun y => u y + s * α y) (fun y => v y + s * β y))) a) s :=
  ⟨h, measurableSet_basin h.smooth a, invariant_basin h a⟩

/-- **Schwinger's variation over atoms.** `ψ = u + i v` is a stationary solution everywhere, `ψ + s (α + i β)` a
trial family, and `Ω s` any family of regions preserved by the gradient flow of the trial density (for instance
basins), such that the integral of the divergence of the generator current over `Ω s` tends to its value over
`Ω 0`. Then `G(s) = ∫_{Ω s} (|∇ψ_s|²/2 + W |ψ_s|²)` is differentiable at `s = 0` with derivative
`∫_{Ω 0} div (generator current)`. No derivative of the family of regions is assumed and no surface term occurs. -/
theorem hasDerivAt_G_over_atoms {W u v α β : Pt n → ℝ} (hu : ContDiff ℝ 3 u) (hv : ContDiff ℝ 3 v)
    (hα : ContDiff ℝ 3 α) (hβ : ContDiff ℝ 3 β) (st : ∀ x, StatAt W u v x) (Ω : ℝ → Set (Pt n))
    (atom : ∀ᶠ s in 𝓝 0, AtomAt u v α β (Ω s) s)
    (g0 : Integrable (Basins.gradient (rhoS u v))) (g1 : Integrable (Basins.gradient (deltaRhoS u v α β)))
    (g2 : Integrable (Basins.gradient (rhoS α β)))
    (l0 : Integrable (lap (rhoS u v))) (l1 : Integrable (lap (deltaRhoS u v α β)))
    (l2 : Integrable (lap (rhoS α β)))
    (G1 : Integrable (gLin W u v α β)) (G2 : Integrable (gDens W α β))
    (cont : Tendsto (fun s => ∫ x in Ω s, OpenAtom.divg (halfCur u v α β) x) (𝓝 0)
      (𝓝 (∫ x in Ω 0, OpenAtom.divg (halfCur u v α β) x))) :
    HasDerivAt (fun s => ∫ x in Ω s, gDens W (fun y => u y + s * α y) (fun y => v y + s * β y) x)
      (∫ x in Ω 0, OpenAtom.divg (halfCur u v α β) x) 0 := by
  have two : ∀ f : Pt n → ℝ, ContDiff ℝ 3 f → ContDiff ℝ 2 f := fun f hf => hf.of_le (by norm_num)
  have one : ∀ f : Pt n → ℝ, ContDiff ℝ 3 f → ContDiff ℝ 1 f := fun f hf => hf.of_le (by norm_num)
  have cd : ContDiff ℝ 3 (deltaRhoS u v α β) := contDiff_const.mul ((hu.mul hα).add (hv.mul hβ))
  set d := fun x => gLin W u v α β x - (1 / 4) * lap (deltaRhoS u v α β) x with hd
  set k := fun x => gDens W α β x - (1 / 4) * lap (rhoS α β) x with hk
  have id : Integrable d := G1.sub (l1.const_mul _)
  have ik : Integrable k := G2.sub (l2.const_mul _)
  have dd : d = OpenAtom.divg (halfCur u v α β) := funext fun x => gLin_sub_lap_on_solution hu hv hα hβ (st x)
  rw [← dd] at cont ⊢
  have value : ∀ s, AtomAt u v α β (Ω s) s →
      ∫ x in Ω s, gDens W (fun y => u y + s * α y) (fun y => v y + s * β y) x
        = s * (∫ x in Ω s, d x) + s ^ 2 * ∫ x in Ω s, k x := by
    rintro s ⟨tame, mΩ, inv⟩
    set ρs := rhoS (fun y => u y + s * α y) (fun y => v y + s * β y) with hρs
    have cρ : ContDiff ℝ 2 ρs :=
      contDiff_rhoS ((two u hu).add (contDiff_const.mul (two α hα))) ((two v hv).add (contDiff_const.mul (two β hβ)))
    have gr : Basins.gradient ρs = fun x => Basins.gradient (rhoS u v) x
        + s • Basins.gradient (deltaRhoS u v α β) x + s ^ 2 • Basins.gradient (rhoS α β) x := by
      funext x i
      have a : ContDiff ℝ 2 (rhoS u v) := contDiff_rhoS (two u hu) (two v hv)
      have b : ContDiff ℝ 2 (rhoS α β) := contDiff_rhoS (two α hα) (two β hβ)
      have da := a.differentiable two_ne_zero x
      have db := b.differentiable two_ne_zero x
      have dc := (two _ cd).differentiable two_ne_zero x
      change partialD i ρs x = partialD i (rhoS u v) x + s * partialD i (deltaRhoS u v α β) x
        + s ^ 2 * partialD i (rhoS α β) x
      rw [hρs, rhoS_expand, partialD_add_smul' (f := fun y => rhoS u v y + s * deltaRhoS u v α β y)
        (by exact da.add (dc.const_mul s)) db, partialD_add_smul' da dc]
    have ig : Integrable (Basins.gradient ρs) := by
      rw [gr]
      exact (g0.add (g1.smul s)).add (g2.smul (s ^ 2))
    have lρ : laplacian ρs = fun x => lap (rhoS u v) x + s * lap (deltaRhoS u v α β) x
        + s ^ 2 * lap (rhoS α β) x := by
      rw [laplacian_eq_lap _ cρ]
      funext x
      exact lap_rhoS_expand (two u hu) (two v hv) (two α hα) (two β hβ) (two _ cd) s x
    have il : Integrable (laplacian ρs) := by
      rw [lρ]
      exact (l0.add (l1.const_mul s)).add (l2.const_mul (s ^ 2))
    have zero := setIntegral_laplacian_eq_zero tame mΩ inv (integrableOn_weight ig.integrableOn) il.integrableOn
    have point : ∀ x, gDens W (fun y => u y + s * α y) (fun y => v y + s * β y) x
        = (s * d x + s ^ 2 * k x) + (1 / 4) * laplacian ρs x := by
      intro x
      rw [gDens_expand W ((one u hu).differentiable one_ne_zero) ((one v hv).differentiable one_ne_zero)
        ((one α hα).differentiable one_ne_zero) ((one β hβ).differentiable one_ne_zero), lρ,
        gDens_on_solution (two u hu) (two v hv) (st x)]
      simp only [hd, hk]
      ring
    have i1 : IntegrableOn (fun x => s * d x) (Ω s) := (id.const_mul s).integrableOn
    have i2 : IntegrableOn (fun x => s ^ 2 * k x) (Ω s) := (ik.const_mul (s ^ 2)).integrableOn
    rw [integral_congr_ae (Eventually.of_forall point),
      integral_add (by exact i1.add i2) (il.integrableOn.const_mul _), integral_add i1 i2,
      integral_const_mul, integral_const_mul, integral_const_mul, zero, mul_zero, add_zero]
  have at0 : ∫ x in Ω 0, gDens W (fun y => u y + 0 * α y) (fun y => v y + 0 * β y) x = 0 := by
    rw [value 0 atom.self_of_nhds]
    ring
  rw [hasDerivAt_iff_tendsto_slope_zero]
  have small : Tendsto (fun s => s * ∫ x in Ω s, k x) (𝓝 0) (𝓝 0) := by
    refine squeeze_zero_norm (a := fun s => ‖s‖ * ∫ x, ‖k x‖) (fun s => ?_) ?_
    · rw [norm_mul]
      exact mul_le_mul_of_nonneg_left ((norm_integral_le_integral_norm _).trans
        (setIntegral_le_integral ik.norm (Eventually.of_forall fun _ => norm_nonneg _))) (norm_nonneg _)
    · simpa using (tendsto_norm_zero (E := ℝ)).mul_const (∫ x, ‖k x‖)
  have lim := (cont.add small).mono_left (nhdsWithin_le_nhds (s := {0}ᶜ))
  rw [add_zero] at lim
  refine lim.congr' ?_
  filter_upwards [atom.filter_mono nhdsWithin_le_nhds, self_mem_nhdsWithin] with s hs ne
  have s0 : s ≠ 0 := ne
  rw [zero_add, at0, sub_zero, value s hs, smul_eq_mul]
  field_simp

/-- The convergence asked of the regions holds if membership of almost every point settles as `s → 0`. -/
theorem tendsto_setIntegral_of_eventually_mem {Ω : ℝ → Set (Fin n → ℝ)} (m : ∀ᶠ s in 𝓝 0, MeasurableSet (Ω s))
    (m0 : MeasurableSet (Ω 0)) (settle : ∀ᵐ x : Fin n → ℝ, ∀ᶠ s in 𝓝 0, (x ∈ Ω s ↔ x ∈ Ω 0))
    {f : (Fin n → ℝ) → ℝ} (hf : Integrable f) :
    Tendsto (fun s => ∫ x in Ω s, f x) (𝓝 0) (𝓝 (∫ x in Ω 0, f x)) := by
  rw [← integral_indicator m0]
  have : Tendsto (fun s => ∫ x, (Ω s).indicator f x) (𝓝 0) (𝓝 (∫ x, (Ω 0).indicator f x)) := by
    refine tendsto_integral_filter_of_dominated_convergence (fun x => ‖f x‖) ?_
      (Eventually.of_forall fun s => Eventually.of_forall fun x => norm_indicator_le_norm_self _ _) hf.norm ?_
    · exact m.mono fun s hs => hf.aestronglyMeasurable.indicator hs
    · filter_upwards [settle] with x hx
      refine tendsto_const_nhds.congr' (hx.mono fun s hs => ?_)
      dsimp only
      by_cases c : x ∈ Ω 0
      · rw [indicator_of_mem c, indicator_of_mem (hs.2 c)]
      · rw [indicator_of_notMem c, indicator_of_notMem (mt hs.1 c)]
  refine this.congr' (m.mono fun s hs => ?_)
  exact integral_indicator hs

end AimProofs.BasinInt
