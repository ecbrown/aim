/- Copyright (C) 2026 Eric Brown -/
/-
The virial balance on smooth images of boxes for one particle obeying the Schroedinger equation. The local virial
identities are those of `AimProofs/Core/LocalForce.lean` (a parallel proof stream); this file only integrates
them over the regions of `BoxImage.lean`.

Atomic units, one complex wave function, a real multiplicative potential, no vector potential, smooth fields on all
of space, which excludes point nuclei. A smooth image of a box is not an atomic basin; the origin of `x` is the
coordinate origin; the surface virial stays.

Register entries (`POSTULATES.md`): C6, E1, E4, F1, F3, F4.
-/
import AimProofs.CoreLocalForce
import AimProofs.OpenAtomVirial

open MeasureTheory Set Complex
open AimProofs.Open (dt dx boxFlux)
open AimProofs.Core (ham momDens virialFlux gradKinetic slice pd)

namespace AimProofs.OpenAtom

variable {n : ℕ}

/-- `2G - ρ (x · ∇V)`. -/
noncomputable def virialSource (V : Vec n → ℝ) (ψ : Vec n → ℂ) : Vec n → ℝ :=
  fun x => 2 * gradKinetic ψ x - normSq (ψ x) * ∑ k, x k * pd k V x

/-- The vector `Σ_k x_k σ_kl`, whose flux is the surface virial. -/
noncomputable def surfaceVirialField (ψ : Vec n → ℂ) : Vec n → Vec n :=
  fun x l => virialFlux ψ l x

theorem contDiff_surfaceVirialField {ψ : Vec n → ℂ} (hψ : ContDiff ℝ 3 ψ) : ContDiff ℝ 1 (surfaceVirialField ψ) :=
  contDiff_pi.2 fun l => AimProofs.Core.contDiff_virialFlux hψ l

theorem divg_surfaceVirialField {ψ : Vec n → ℂ} (hψ : ContDiff ℝ 3 ψ) (x : Vec n) :
    divg (surfaceVirialField ψ) x = ∑ l, pd l (virialFlux ψ l) x := by
  unfold divg
  refine Finset.sum_congr rfl fun k _ => ?_
  have hd : ∀ i, DifferentiableAt ℝ (fun y => surfaceVirialField ψ y i) x :=
    fun i => (contDiff_pi.1 (contDiff_surfaceVirialField hψ) i).differentiable one_ne_zero x
  have : fderiv ℝ (surfaceVirialField ψ) x = ContinuousLinearMap.pi fun i => fderiv ℝ (fun y => surfaceVirialField ψ y i) x :=
    (hasFDerivAt_pi.2 fun i => (hd i).hasFDerivAt).fderiv
  rw [this]
  rfl

theorem continuous_virialSource {V : Vec n → ℝ} {ψ : Vec n → ℂ} (hψ : ContDiff ℝ 3 ψ) (hV : ContDiff ℝ 1 V) :
    Continuous (virialSource V ψ) := by
  refine (continuous_const.mul (AimProofs.Core.continuous_gradKinetic hψ)).sub
    ((continuous_normSq.comp hψ.continuous).mul (continuous_finsetSum _ fun k _ => (continuous_apply k).mul ?_))
  exact (hV.continuous_fderiv one_ne_zero).clm_apply continuous_const

/-- **The virial theorem of a zero-flux region** (smooth image of a box), stationary state: with zero pulled-back
flux of `∇ρ` on the faces, `∫ (2G - ρ x·∇V)` over the region equals minus the surface virial. -/
theorem schroedinger_virial_zero_flux {V : Vec n → ℝ} {ψ : Vec n → ℂ} (E : ℝ) (hψ : ContDiff ℝ 3 ψ)
    (hV : ContDiff ℝ 1 V) (heq : ∀ y, ham V ψ y = (E : ℂ) * ψ y) {Φ : Vec n → Vec n} (hΦ : ContDiff ℝ 2 Φ)
    (a b : Vec n) (hab : a ≤ b) (hflux : ZeroPullFlux Φ (gradVec (fun y => normSq (ψ y)) ∘ Φ) a b) :
    ∫ ξ in Icc a b, jac Φ ξ * virialSource V ψ (Φ ξ)
      = -boxFlux a b (pullFlux Φ (surfaceVirialField ψ ∘ Φ)) := by
  have hρ : ContDiff ℝ 2 (fun y => normSq (ψ y)) := AimProofs.Core.contDiff_normSq (hψ.of_le (by norm_num))
  refine virial_image_zero_flux hΦ (contDiff_surfaceVirialField hψ) hρ a b hab (fun ξ _ => ?_) hflux
  rw [divg_surfaceVirialField hψ]
  have h := AimProofs.Core.stationary_local_virial V E ψ (Φ ξ) hψ.contDiffAt
    (hV.differentiable one_ne_zero _) (Filter.Eventually.of_forall heq)
  unfold virialSource
  linear_combination h

/-- **The virial balance of a moving region** for a time-dependent state. -/
theorem schroedinger_virial_moving {V : Vec n → ℝ} {ψ : ℝ × Vec n → ℂ} (hψ : ContDiff ℝ 3 ψ)
    (hV : ContDiff ℝ 1 V) (heq : ∀ t y, I * dt ψ (t, y) = ham V (slice ψ t) y) {Φ : ℝ × Vec n → Vec n}
    (hΦ : ContDiff ℝ 2 Φ) (a b : Vec n) (hab : a ≤ b) (t : ℝ) :
    HasDerivAt (content Φ (fun p => ∑ k, p.2 k * momDens k (slice ψ p.1) p.2) a b)
      ((∫ ξ in Icc a b, jac (slc Φ t) ξ * virialSource V (slice ψ t) (slc Φ t ξ))
        - (1 / 4) * boxFlux a b (pullFlux (slc Φ t) (gradx (fun p => normSq (ψ p)) t ∘ slc Φ t))
        + boxFlux a b (pullFlux (slc Φ t) (surfaceVirialField (slice ψ t) ∘ slc Φ t))
        + boxFlux a b (fun i ξ => (∑ k, slc Φ t ξ k * momDens k (slice ψ t) (slc Φ t ξ))
            * pullFlux (slc Φ t) (vel Φ t) i ξ)) t := by
  have hm : ContDiff ℝ 1 (fun p : ℝ × Vec n => ∑ k, p.2 k * momDens k (slice ψ p.1) p.2) :=
    ContDiff.sum fun k _ => ((AimProofs.Core.contDiff_coord k).comp contDiff_snd).mul
      (AimProofs.Core.contDiff_momDens hψ k)
  have hρ : ContDiff ℝ 2 (fun p : ℝ × Vec n => normSq (ψ p)) := by
    have e : (fun p : ℝ × Vec n => normSq (ψ p)) = fun p => (ψ p).re * (ψ p).re + (ψ p).im * (ψ p).im := by
      funext p
      exact normSq_apply _
    have h2 : ContDiff ℝ 2 ψ := hψ.of_le (by norm_num)
    have r : ContDiff ℝ 2 (fun p => (ψ p).re) := reCLM.contDiff.comp h2
    have i : ContDiff ℝ 2 (fun p => (ψ p).im) := imCLM.contDiff.comp h2
    rw [e]
    exact (r.mul r).add (i.mul i)
  have s3 : ContDiff ℝ 3 (slice ψ t) := AimProofs.Core.contDiff_slice hψ t
  refine virial_moving_image hΦ hm hρ (continuous_virialSource s3 hV) (contDiff_surfaceVirialField s3) a b hab t
    fun ξ _ => ?_
  have h := AimProofs.Core.local_virial V ψ t (Φ (t, ξ)) hψ (hV.differentiable one_ne_zero _)
    (Filter.Eventually.of_forall fun y => heq t y)
  rw [dt_eq_of_hasDerivAt (hm.differentiable one_ne_zero _) h, divg_surfaceVirialField s3, ← lap_slc hρ]
  change _ = 2 * gradKinetic (slice ψ t) (Φ (t, ξ))
      - normSq (ψ (t, Φ (t, ξ))) * (∑ k, Φ (t, ξ) k * pd k V (Φ (t, ξ)))
    - (1 / 4) * lap (fun y => normSq (ψ (t, y))) (Φ (t, ξ)) + ∑ l, pd l (virialFlux (slice ψ t) l) (Φ (t, ξ))
  ring

end AimProofs.OpenAtom
