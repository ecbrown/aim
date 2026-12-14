/- Copyright (C) 2026 Eric Brown -/
/-
Maxwell's equations in the coupled balances. With free external sources they restrict nothing; with sources given in
advance they force continuity of those sources. Then the total force balance for a static external charge given in
advance, and one explicit stationary solution: a massive spinor and a static potential depending on one coordinate,
a positive external charge periodic in that coordinate, units with `c = 1`.

The explicit solution was obtained by choosing the spinor first and reading the potential and the external charge off
the equations. Its densities are not integrable: it is not a finite nucleus and not a normalisable electron.

Register entries (`POSTULATES.md`): A3, B2, C1, C5, D1, E4, E5, F1, F3. One c-number spinor, no projector (departs
from C2).
-/
import AimProofs.DiracStressCoupled
import AimProofs.SquaredDiracFields

open MeasureTheory Set Matrix Complex ComplexConjugate Filter
open AimProofs.Open AimProofs.Maxwell AimProofs.Squared
open scoped Topology
open Real (pi pi_ne_zero)

namespace AimProofs.DiracStress

/-- **With free external sources Maxwell's equations restrict nothing**: for any `C²` potentials and any spinor there
are external sources satisfying them everywhere. -/
theorem coupled_with_free_sources {s : Type*} [Fintype s] [DecidableEq s] (c : ℝ) (hc : c ≠ 0)
    (α : Fin 3 → Matrix s s ℂ) (A : Fin 3 → ST → ℝ) (φ : ST → ℝ) (ψ : ST → s → ℂ)
    (hA : ∀ k, ContDiff ℝ 2 (A k)) (hφ : ContDiff ℝ 2 φ) :
    ∃ (ρx : ST → ℝ) (Jx : VF), ∀ p, CoupledAt c α A φ ψ ρx Jx p := by
  refine ⟨fun p => dvg (elec c A φ) p / (4 * Real.pi) + Open.density (n := 2) ψ p,
    fun k p => c / (4 * Real.pi) * (curl (mag A) k p - AimProofs.Open.dt (elec c A φ k) p / c) + Open.current (n := 2) c α ψ k p,
    fun p => ?_⟩
  have π0 := Real.pi_ne_zero
  have d2 : ∀ f : ST → ℝ, ContDiff ℝ 2 f → ∀ v, DifferentiableAt ℝ (fun q => fderiv ℝ f q v) p := fun f hf v =>
    (((hf.fderiv_right (m := 1) (by norm_num)).clm_apply contDiff_const).differentiable one_ne_zero) p
  have comm : ∀ f : ST → ℝ, ContDiff ℝ 2 f → ∀ v w, fderiv ℝ (fun q => fderiv ℝ f q v) p w
      = fderiv ℝ (fun q => fderiv ℝ f q w) p v := fun f hf v w => d_comm hf.contDiffAt w v
  have sub : ∀ (f g : ST → ℝ), DifferentiableAt ℝ f p → DifferentiableAt ℝ g p → ∀ w,
      fderiv ℝ (fun q => f q - g q) p w = fderiv ℝ f p w - fderiv ℝ g p w := by
    intro f g hf hg w; rw [fderiv_fun_sub hf hg]; rfl
  constructor
  · show dvg (elec c A φ) p = 4 * Real.pi * (-Open.density (n := 2) ψ p
      + (dvg (elec c A φ) p / (4 * Real.pi) + Open.density (n := 2) ψ p))
    field_simp
    ring
  · unfold mag curl dvg AimProofs.Open.dx
    simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val]
    rw [sub _ _ (d2 _ (hA 2) _) (d2 _ (hA 1) _), sub _ _ (d2 _ (hA 0) _) (d2 _ (hA 2) _),
      sub _ _ (d2 _ (hA 1) _) (d2 _ (hA 0) _), comm _ (hA 2) (0, Pi.single 1 1) (0, Pi.single 0 1),
      comm _ (hA 1) (0, Pi.single 2 1) (0, Pi.single 0 1), comm _ (hA 0) (0, Pi.single 2 1) (0, Pi.single 1 1)]
    ring
  · intro i
    have key : ∀ (j k : Fin 3), fderiv ℝ (elec c A φ k) p (0, Pi.single j 1)
        = -fderiv ℝ (fun q => fderiv ℝ φ q (0, Pi.single k 1)) p (0, Pi.single j 1)
          - fderiv ℝ (fun q => fderiv ℝ (A k) q (1, 0)) p (0, Pi.single j 1) / c := by
      intro j k
      have a := d2 _ hφ (0, Pi.single k 1)
      have b := d2 _ (hA k) (1, 0)
      have e : elec c A φ k = fun q => -(fderiv ℝ φ q (0, Pi.single k 1)) - c⁻¹ * fderiv ℝ (A k) q (1, 0) := by
        funext q; unfold elec AimProofs.Open.dx AimProofs.Open.dt; ring
      rw [e, sub _ _ a.fun_neg (b.const_mul _), fderiv_fun_neg, fderiv_const_mul b]
      simp; ring
    have bt : ∀ (j k : Fin 3), fderiv ℝ (fun q => fderiv ℝ (A k) q (0, Pi.single j 1)) p (1, 0)
        = fderiv ℝ (fun q => fderiv ℝ (A k) q (1, 0)) p (0, Pi.single j 1) := fun j k => comm _ (hA k) _ _
    fin_cases i <;>
      simp only [mag, curl, AimProofs.Open.dx, AimProofs.Open.dt, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val,
        Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, key]
    · rw [sub _ _ (d2 _ (hA 2) _) (d2 _ (hA 1) _), bt, bt, comm _ hφ (0, Pi.single 2 1) (0, Pi.single 1 1)]; ring
    · rw [sub _ _ (d2 _ (hA 0) _) (d2 _ (hA 2) _), bt, bt, comm _ hφ (0, Pi.single 0 1) (0, Pi.single 2 1)]; ring
    · rw [sub _ _ (d2 _ (hA 1) _) (d2 _ (hA 0) _), bt, bt, comm _ hφ (0, Pi.single 1 1) (0, Pi.single 0 1)]; ring
  · intro i
    field_simp
    ring

/-- **External sources given in advance must satisfy continuity.** If the coupled Maxwell equations and the Dirac
equation hold near a point, the external charge and current satisfy `∂_t ρx + div Jx = 0` there; so data that violate
it have no solution. -/
theorem external_source_continuity {s : Type*} [Fintype s] [DecidableEq s] (c : ℝ) (A3_c : c ≠ 0)
    (α : Fin 3 → Matrix s s ℂ) (β : Matrix s s ℂ) (C1_herm : ∀ k, (α k)ᴴ = α k) (C1_herm_beta : βᴴ = β)
    (A : Fin 3 → ST → ℝ) (φ : ST → ℝ) (ψ : ST → s → ℂ) (ρx : ST → ℝ) (Jx : VF) (p : ST)
    (F1_psi : DifferentiableAt ℝ ψ p) (F1_E : ∀ k, ContDiffAt ℝ 2 (elec c A φ k) p)
    (F1_B : ∀ k, ContDiffAt ℝ 2 (mag A k) p) (F1_rho : DifferentiableAt ℝ ρx p)
    (F1_J : ∀ k, DifferentiableAt ℝ (Jx k) p) (C1_dirac : DiracAt (n := 2) c α β A φ ψ p)
    (D1_maxwell : ∀ᶠ q in 𝓝 p, CoupledAt c α A φ ψ ρx Jx q) : dt ρx p + dvg Jx p = 0 := by
  have total := source_continuity c A3_c (elec c A φ) (mag A) _ _ p F1_E F1_B D1_maxwell
  have el := electron_source_continuity c α β C1_herm C1_herm_beta A φ ψ p F1_psi C1_dirac
  have dρ : DifferentiableAt ℝ (fun q => -density (n := 2) ψ q) p :=
    (hasFDerivAt_bilinear (1 : Matrix s s ℂ) ψ p F1_psi).1 |> fun h => by
      have := (reCLM.differentiableAt.comp p h).fun_neg
      simpa [density, Function.comp_def, one_mulVec] using this
  have dJ : ∀ k, DifferentiableAt ℝ (fun q => -current (n := 2) c α ψ k q) p := by
    intro k
    have h := (hasFDerivAt_bilinear (α k) ψ p F1_psi).1
    have := (reCLM.differentiableAt.comp p (h.const_mul (c : ℂ))).fun_neg
    simpa [current, Function.comp_def] using this
  have add : ∀ (f g : ST → ℝ), DifferentiableAt ℝ f p → DifferentiableAt ℝ g p → ∀ w,
      fderiv ℝ (fun q => f q + g q) p w = fderiv ℝ f p w + fderiv ℝ g p w := by
    intro f g hf hg w; rw [fderiv_fun_add hf hg]; rfl
  unfold dt dvg AimProofs.Open.dx at total el ⊢
  rw [add _ _ dρ F1_rho, add _ _ (dJ 0) (F1_J 0), add _ _ (dJ 1) (F1_J 1), add _ _ (dJ 2) (F1_J 2)] at total
  linear_combination total - el

/-- **Total force balance on a box with a static external charge given in advance** and no external current: the total
symmetrised momentum in the box changes by minus the integral of `ρn E` and minus the flux of `Π^sym - T`. -/
theorem total_force_box_static_charge {s : Type*} [Fintype s] [DecidableEq s] (c : ℝ) (α : Fin 3 → Matrix s s ℂ)
    (β : Matrix s s ℂ) (A : Fin 3 → ST → ℝ) (φ : ST → ℝ) (ψ : ST → s → ℂ) (ρn : (Fin 3 → ℝ) → ℝ) (A3_c : c ≠ 0)
    (C1_herm : ∀ k, (α k)ᴴ = α k) (C1_herm_beta : βᴴ = β) (S : Fin 3 → Matrix s s ℂ)
    (C1_matrices : DiracMatrices α β S) (F1_psi : ContDiff ℝ 2 ψ) (F1_A : ∀ k, ContDiff ℝ 2 (A k))
    (F1_phi : ContDiff ℝ 2 φ) (a b : Fin 3 → ℝ) (hab : a ≤ b) (t : ℝ)
    (C1_dirac : ∀ x ∈ Icc a b, ∀ᶠ q in 𝓝 ((t, x) : ST), DiracAt (n := 2) c α β A φ ψ q)
    (D1_maxwell : ∀ x ∈ Icc a b, CoupledAt c α A φ ψ (fun q => ρn q.2) (fun _ _ => 0) (t, x)) (i : Fin 3) :
    HasDerivAt (fun τ => ∫ x in Icc a b, totMom c α A φ ψ i (τ, x))
      ((∫ x in Icc a b, -(ρn x * elec c A φ i (t, x)))
        - boxFlux a b (fun j x => totFlux c α A φ ψ i j (t, x))) t := by
  have h := total_force_box c α β A φ ψ (fun q => ρn q.2) (fun _ _ => 0) A3_c C1_herm C1_herm_beta S C1_matrices
    F1_psi F1_A F1_phi a b hab t C1_dirac D1_maxwell i
  have z : (fun x : Fin 3 → ℝ => -lorentz c (elec c A φ) (mag A) (fun q => ρn q.2) (fun _ _ => 0) i (t, x))
      = fun x => -(ρn x * elec c A φ i (t, x)) := by
    funext x
    unfold lorentz
    fin_cases i <;> simp [cross]
  rwa [z] at h

/-! ### One explicit stationary solution -/

/-- The envelope `exp(-sin 2z / 2)`. -/
noncomputable def slabEnv (z : ℝ) : ℝ := Real.exp (-Real.sin (2 * z) / 2)

/-- The upper component `f = R (cos z + sin z) / 2`. -/
noncomputable def slabF (z : ℝ) : ℝ := slabEnv z * (Real.cos z + Real.sin z) / 2

/-- The lower component `g = R (cos z - sin z) / 2`. -/
noncomputable def slabG (z : ℝ) : ℝ := slabEnv z * (Real.cos z - Real.sin z) / 2

/-- The stationary spinor `(f, 0, i g, 0)` of the third coordinate. -/
noncomputable def slabPsi (q : ST) : Fin 4 → ℂ := ![(slabF (q.2 2) : ℂ), 0, I * (slabG (q.2 2) : ℂ), 0]

/-- The static potential `sin 2z - 1`. -/
noncomputable def slabPhi (q : ST) : ℝ := Real.sin (2 * q.2 2) - 1

/-- The external charge `exp(-sin 2z)/2 + sin 2z / π`, given as a function of position only. -/
noncomputable def slabCharge (x : Fin 3 → ℝ) : ℝ := Real.exp (-Real.sin (2 * x 2)) / 2 + Real.sin (2 * x 2) / Real.pi

theorem hasDerivAt_slabEnv (z : ℝ) : HasDerivAt slabEnv (-Real.cos (2 * z) * slabEnv z) z := by
  have h := ((((hasDerivAt_id z).const_mul 2).sin.fun_neg).div_const 2).exp
  refine h.congr_deriv ?_
  simp only [slabEnv, id_eq]
  ring

theorem hasDerivAt_slabF (z : ℝ) : HasDerivAt slabF (-(Real.sin (2 * z)) * slabG z) z := by
  have h := ((hasDerivAt_slabEnv z).mul ((Real.hasDerivAt_cos z).add (Real.hasDerivAt_sin z))).div_const 2
  refine h.congr_deriv ?_
  simp only [slabG, Pi.add_apply, Real.cos_two_mul', Real.sin_two_mul]
  linear_combination (-(slabEnv z * (Real.cos z - Real.sin z)) / 2) * (Real.sin_sq_add_cos_sq z)

theorem hasDerivAt_slabG (z : ℝ) : HasDerivAt slabG (-(2 - Real.sin (2 * z)) * slabF z) z := by
  have h := ((hasDerivAt_slabEnv z).mul ((Real.hasDerivAt_cos z).sub (Real.hasDerivAt_sin z))).div_const 2
  refine h.congr_deriv ?_
  simp only [slabF, Pi.sub_apply, Real.cos_two_mul', Real.sin_two_mul]
  linear_combination (-(slabEnv z * (Real.cos z + Real.sin z)) / 2) * (Real.sin_sq_add_cos_sq z)

theorem contDiff_slabEnv {k : WithTop ℕ∞} : ContDiff ℝ k slabEnv :=
  (((Real.contDiff_sin.comp (contDiff_const.mul contDiff_id)).neg).div_const 2).exp

/-- The third coordinate as a continuous linear map on spacetime. -/
noncomputable def zCoord : ST →L[ℝ] ℝ :=
  (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) 2).comp (ContinuousLinearMap.snd ℝ ℝ (Fin 3 → ℝ))

theorem contDiff_slabPsi : ContDiff ℝ 2 slabPsi := by
  have hz : ContDiff ℝ 2 (fun q : ST => q.2 2) := zCoord.contDiff
  have hf : ContDiff ℝ 2 slabF :=
    (contDiff_slabEnv.mul (Real.contDiff_cos.add Real.contDiff_sin)).div_const 2
  have hg : ContDiff ℝ 2 slabG :=
    (contDiff_slabEnv.mul (Real.contDiff_cos.sub Real.contDiff_sin)).div_const 2
  refine contDiff_pi.2 fun i => ?_
  fin_cases i
  · exact ofRealCLM.contDiff.comp (hf.comp hz)
  · exact contDiff_const
  · exact contDiff_const.mul (ofRealCLM.contDiff.comp (hg.comp hz))
  · exact contDiff_const

theorem contDiff_slabPhi : ContDiff ℝ 2 slabPhi := by
  have hz : ContDiff ℝ 2 (fun q : ST => q.2 2) := zCoord.contDiff
  exact (Real.contDiff_sin.comp (contDiff_const.mul hz)).sub contDiff_const

theorem fderiv_slabPsi (q w : ST) :
    fderiv ℝ slabPsi q w = (w.2 2) • ![((-(Real.sin (2 * q.2 2)) * slabG (q.2 2) : ℝ) : ℂ), 0,
      I * ((-(2 - Real.sin (2 * q.2 2)) * slabF (q.2 2) : ℝ) : ℂ), 0] := by
  have hz : HasFDerivAt (fun q : ST => q.2 2) zCoord q := zCoord.hasFDerivAt
  have h : HasFDerivAt slabPsi (zCoord.smulRight ![((-(Real.sin (2 * q.2 2)) * slabG (q.2 2) : ℝ) : ℂ), 0,
      I * ((-(2 - Real.sin (2 * q.2 2)) * slabF (q.2 2) : ℝ) : ℂ), 0]) q := by
    refine hasFDerivAt_pi'.2 fun i => ?_
    fin_cases i
    · refine ((hasDerivAt_slabF (q.2 2)).ofReal_comp.hasFDerivAt.comp q hz).congr_fderiv ?_
      refine ContinuousLinearMap.ext fun v => ?_
      simp
    · refine (hasFDerivAt_const (0 : ℂ) q).congr_fderiv ?_
      refine ContinuousLinearMap.ext fun v => ?_
      simp
    · refine (((hasDerivAt_slabG (q.2 2)).ofReal_comp.const_mul I).hasFDerivAt.comp q hz).congr_fderiv ?_
      refine ContinuousLinearMap.ext fun v => ?_
      simp
    · refine (hasFDerivAt_const (0 : ℂ) q).congr_fderiv ?_
      refine ContinuousLinearMap.ext fun v => ?_
      simp
  rw [h.fderiv]
  rfl

theorem slab_dirac (q : ST) : DiracAt (n := 2) 1 stdAlpha stdBeta 0 slabPhi slabPsi q := by
  have d : ∀ w, fderiv ℝ slabPsi q w = (w.2 2) • ![((-(Real.sin (2 * q.2 2)) * slabG (q.2 2) : ℝ) : ℂ), 0,
      I * ((-(2 - Real.sin (2 * q.2 2)) * slabF (q.2 2) : ℝ) : ℂ), 0] := fderiv_slabPsi q
  have t : AimProofs.Open.dt (n := 2) slabPsi q = 0 := by
    refine (d (1, 0)).trans ?_
    simp
  have x0 : AimProofs.Open.dx (n := 2) 0 slabPsi q = 0 := by
    refine (d (0, Pi.single 0 1)).trans ?_
    simp
  have x1 : AimProofs.Open.dx (n := 2) 1 slabPsi q = 0 := by
    refine (d (0, Pi.single 1 1)).trans ?_
    simp
  have x2 : AimProofs.Open.dx (n := 2) 2 slabPsi q = ![((-(Real.sin (2 * q.2 2)) * slabG (q.2 2) : ℝ) : ℂ), 0,
      I * ((-(2 - Real.sin (2 * q.2 2)) * slabF (q.2 2) : ℝ) : ℂ), 0] := by
    refine (d (0, Pi.single 2 1)).trans ?_
    simp
  unfold DiracAt
  rw [Fin.sum_univ_three, t, x0, x1, x2]
  funext i
  fin_cases i <;>
    simp [stdAlpha, stdBeta, slabPsi, slabPhi, mulVec, dotProduct, Fin.sum_univ_four] <;>
    ring_nf <;> simp [I_sq] <;> ring

theorem slab_density (q : ST) : density (n := 2) slabPsi q = Real.exp (-Real.sin (2 * q.2 2)) / 2 := by
  have e : density (n := 2) slabPsi q = slabF (q.2 2) ^ 2 + slabG (q.2 2) ^ 2 := by
    simp [density, slabPsi, dotProduct, Fin.sum_univ_four, pow_two]
  have s : slabEnv (q.2 2) ^ 2 = Real.exp (-Real.sin (2 * q.2 2)) := by
    unfold slabEnv; rw [pow_two, ← Real.exp_add]; ring_nf
  rw [e, ← s]
  unfold slabF slabG
  linear_combination (slabEnv (q.2 2) ^ 2 / 2) * (Real.sin_sq_add_cos_sq (q.2 2))

theorem slab_current (k : Fin 3) (q : ST) : current (n := 2) 1 stdAlpha slabPsi k q = 0 := by
  unfold current
  fin_cases k <;> simp [stdAlpha, slabPsi, mulVec, dotProduct, Fin.sum_univ_four] <;> ring

theorem fderiv_slabPhi (q w : ST) : fderiv ℝ slabPhi q w = 2 * Real.cos (2 * q.2 2) * w.2 2 := by
  have hz : HasFDerivAt (fun q : ST => q.2 2) zCoord q := zCoord.hasFDerivAt
  have h : HasFDerivAt slabPhi (Real.cos (2 * q.2 2) • ((2 : ℝ) • zCoord)) q :=
    ((hz.const_mul 2).sin).sub_const 1
  rw [h.fderiv]
  simp [zCoord]
  ring

theorem slab_elec (k : Fin 3) :
    elec 1 0 slabPhi k = fun q => if k = 2 then -(2 * Real.cos (2 * q.2 2)) else 0 := by
  funext q
  have z : AimProofs.Open.dt ((0 : Fin 3 → ST → ℝ) k) q = 0 := by
    unfold AimProofs.Open.dt
    simp
  unfold elec
  rw [z]
  unfold AimProofs.Open.dx
  rw [fderiv_slabPhi]
  fin_cases k <;> simp

theorem slab_mag (k : Fin 3) : mag (0 : Fin 3 → ST → ℝ) k = fun _ => 0 := by
  funext q
  fin_cases k <;> simp [mag, curl, AimProofs.Open.dx]

theorem fderiv_slabField (q w : ST) :
    fderiv ℝ (fun q : ST => -(2 * Real.cos (2 * q.2 2))) q w = 4 * Real.sin (2 * q.2 2) * w.2 2 := by
  have hz : HasFDerivAt (fun q : ST => q.2 2) zCoord q := zCoord.hasFDerivAt
  have h : HasFDerivAt (fun q : ST => -(2 * Real.cos (2 * q.2 2)))
      (-((2 : ℝ) • (-Real.sin (2 * q.2 2) • ((2 : ℝ) • zCoord)))) q :=
    (((hz.const_mul 2).cos).const_mul 2).fun_neg
  rw [h.fderiv]
  simp [zCoord]
  ring

theorem slab_coupled (q : ST) :
    CoupledAt 1 stdAlpha 0 slabPhi slabPsi (fun q => slabCharge q.2) (fun _ _ => 0) q := by
  have e0 : elec 1 0 slabPhi 0 = fun _ => 0 := by rw [slab_elec]; rfl
  have e1 : elec 1 0 slabPhi 1 = fun _ => 0 := by rw [slab_elec]; rfl
  have e2 : elec 1 0 slabPhi 2 = fun q => -(2 * Real.cos (2 * q.2 2)) := by rw [slab_elec]; rfl
  constructor
  · unfold dvg AimProofs.Open.dx
    rw [e0, e1, e2, fderiv_slabField, slab_density]
    simp only [fderiv_fun_const, Pi.zero_apply, zero_apply, zero_add, slabCharge, Pi.single_eq_same]
    field_simp
    ring
  · unfold dvg AimProofs.Open.dx
    simp only [slab_mag, fderiv_fun_const, Pi.zero_apply, zero_apply, add_zero]
  · have z : ∀ w : ST, w.2 2 = 0 → fderiv ℝ (elec 1 0 slabPhi 2) q w = 0 := by
      intro w hw; rw [e2, fderiv_slabField, hw, mul_zero]
    have z0 := z (1, 0) rfl
    have z1 := z (0, Pi.single 0 1) (by simp)
    have z2 := z (0, Pi.single 1 1) (by simp)
    intro i
    unfold curl AimProofs.Open.dx AimProofs.Open.dt
    fin_cases i <;> simp [e0, e1, z0, z1, z2, slab_mag]
  · have z : ∀ w : ST, w.2 2 = 0 → fderiv ℝ (elec 1 0 slabPhi 2) q w = 0 := by
      intro w hw; rw [e2, fderiv_slabField, hw, mul_zero]
    have z0 := z (1, 0) rfl
    intro i
    rw [slab_current]
    unfold curl AimProofs.Open.dx AimProofs.Open.dt
    fin_cases i <;> simp [e0, e1, z0, slab_mag]

theorem slabCharge_pos (x : Fin 3 → ℝ) : 0 < slabCharge x := by
  unfold slabCharge
  set s := Real.sin (2 * x 2) with hs
  rcases le_or_gt 0 s with h | h
  · have := Real.exp_pos (-s)
    have : 0 ≤ s / Real.pi := div_nonneg h Real.pi_pos.le
    linarith
  · have a : 1 ≤ Real.exp (-s) := Real.one_le_exp (by linarith)
    have b : -(1 / 2) < s / Real.pi := by
      rw [lt_div_iff₀ Real.pi_pos]
      have := Real.neg_one_le_sin (2 * x 2)
      have := Real.pi_gt_three
      linarith
    linarith

/-- The force density on the external charge along the third coordinate is negative for `0 ≤ z ≤ π/8`, so its
integral over a box there is negative. -/
theorem slab_force_negative :
    ∫ x in Icc (0 : Fin 3 → ℝ) ![1, 1, Real.pi / 8], slabCharge x * elec 1 0 slabPhi 2 (0, x) < 0 := by
  have e : (fun x : Fin 3 → ℝ => slabCharge x * elec 1 0 slabPhi 2 (0, x))
      = fun x => slabCharge x * -(2 * Real.cos (2 * x 2)) := by
    funext x; rw [slab_elec]; rfl
  rw [e]
  have hab : (0 : Fin 3 → ℝ) ≤ ![1, 1, Real.pi / 8] := by
    intro i; fin_cases i <;> simp; positivity
  have c : Continuous (fun x : Fin 3 → ℝ => slabCharge x * -(2 * Real.cos (2 * x 2))) := by
    unfold slabCharge; fun_prop
  have vol : 0 < volume (Icc (0 : Fin 3 → ℝ) ![1, 1, Real.pi / 8]) := by
    rw [Real.volume_Icc_pi]
    simp [Fin.prod_univ_three, Real.pi_pos]
  have neg : ∀ x ∈ Icc (0 : Fin 3 → ℝ) ![1, 1, Real.pi / 8], slabCharge x * -(2 * Real.cos (2 * x 2)) < 0 := by
    intro x hx
    have l : 0 ≤ x 2 := hx.1 2
    have u : x 2 ≤ Real.pi / 8 := by simpa using hx.2 2
    have := Real.pi_pos
    have co : 0 < Real.cos (2 * x 2) := Real.cos_pos_of_mem_Ioo ⟨by linarith, by linarith⟩
    exact mul_neg_of_pos_of_neg (slabCharge_pos x) (by linarith)
  have pos : 0 < ∫ x in Icc (0 : Fin 3 → ℝ) ![1, 1, Real.pi / 8], -(slabCharge x * -(2 * Real.cos (2 * x 2))) := by
    rw [setIntegral_pos_iff_support_of_nonneg_ae]
    · refine lt_of_lt_of_le vol (measure_mono fun x hx => ⟨?_, hx⟩)
      exact (neg_pos.2 (neg x hx)).ne'
    · exact (ae_restrict_mem measurableSet_Icc).mono fun x hx => (neg_pos.2 (neg x hx)).le
    · exact c.neg.continuousOn.integrableOn_compact isCompact_Icc
  rw [integral_neg] at pos
  linarith

/-- **A solution with nonzero fields satisfies every hypothesis of the static-charge force balance**: the matrices of
the standard representation, a `C²` spinor and static potential solving the Dirac equation everywhere, Maxwell's
equations everywhere with the positive external charge `slabCharge` and no external current, and a nonzero force on
that charge in a box. -/
theorem slab_solution :
    (∀ k, (stdAlpha k)ᴴ = stdAlpha k) ∧ stdBetaᴴ = stdBeta ∧ DiracMatrices stdAlpha stdBeta stdSigma
    ∧ ContDiff ℝ 2 slabPsi ∧ ContDiff ℝ 2 slabPhi
    ∧ (∀ q, DiracAt (n := 2) 1 stdAlpha stdBeta 0 slabPhi slabPsi q)
    ∧ (∀ q, CoupledAt 1 stdAlpha 0 slabPhi slabPsi (fun q => slabCharge q.2) (fun _ _ => 0) q)
    ∧ (∀ x, 0 < slabCharge x) ∧ (∀ q, 0 < density (n := 2) slabPsi q)
    ∧ ∫ x in Icc (0 : Fin 3 → ℝ) ![1, 1, Real.pi / 8], slabCharge x * elec 1 0 slabPhi 2 (0, x) < 0 := by
  refine ⟨fun k => ?_, ?_, stdDiracMatrices, contDiff_slabPsi, contDiff_slabPhi, slab_dirac, slab_coupled,
    slabCharge_pos, fun q => ?_, slab_force_negative⟩
  · ext i j
    fin_cases k <;> fin_cases i <;> fin_cases j <;> simp [stdAlpha]
  · ext i j
    fin_cases i <;> fin_cases j <;> simp [stdBeta]
  · rw [slab_density]; positivity

end AimProofs.DiracStress
