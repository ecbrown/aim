/- Copyright (C) 2026 Eric Brown -/
/-
The polymomentum rows of a Lagrangian density, set beside Schroedinger's and Dirac's regional statements.

A row of a variation `δ` of the fields is the polymomentum pairing: the derivative of the Lagrangian density in each
derivative slot of the fields, taken along `δ`. The displacement of a region is not part of a row. The lines of
`JET_MAPPING.md` that are marked proved rest on these statements and on the older ones they cite.

Schroedinger: atomic units, `ψ = u + i v`, the representative `lagDens` of `OpenAtomAction`. Dirac: natural units, the
covariant form of `DiracRegionalAction`. Nothing here derives an atomic surface, extends a principle of the whole
system to regions, or says which representative is right.
-/
import Mathlib.Analysis.SpecialFunctions.Trigonometric.InverseDeriv
import AimProofs.OpenAtomOneDim
import AimProofs.OpenAtomSchwinger
import AimProofs.CoreLocalForce
import AimProofs.BasinsSymmetry
import AimProofs.BasinIntReynolds
import AimProofs.DiracBoundary

open MeasureTheory Filter Set Matrix Complex ComplexConjugate
open scoped Topology
open AimProofs.Open (dt dx boxFlux)
open AimProofs.OpenAtom

namespace AimProofs.Jet

variable {n : ℕ}

/-! ### The rows of the Schroedinger representative -/

/-- The Lagrangian density `lagDens` at a jet: the values `u, v`, the time derivatives `ut, vt`, the space derivatives
`ux, vx` and the potential `W`. -/
noncomputable def schrJet (W u v ut vt : ℝ) (ux vx : Fin (n + 1) → ℝ) : ℝ :=
  v * ut - u * vt - (1 / 2) * ∑ k, (ux k ^ 2 + vx k ^ 2) - W * (u ^ 2 + v ^ 2)

theorem lagDens_eq_schrJet (W u v : ℝ × Vec n → ℝ) (p : ℝ × Vec n) :
    OpenAtom.lagDens W u v p
      = schrJet (W p) (u p) (v p) (dt u p) (dt v p) (fun k => dx k u p) (fun k => dx k v p) := rfl

/-- The time component of the row of a variation `(δu, δv)`. -/
def rowT (u v δu δv : ℝ) : ℝ := v * δu - u * δv

/-- The space components of the row. -/
def rowX (ux vx : Fin (n + 1) → ℝ) (δu δv : ℝ) (j : Fin (n + 1)) : ℝ := -(ux j * δu + vx j * δv)

/-- **The rows are the polymomentum pairings**: the derivatives of the Lagrangian density in its derivative slots,
taken along the variation of the fields. -/
theorem rows_are_polymomenta (W u v ut vt : ℝ) (ux vx : Fin (n + 1) → ℝ) (δu δv : ℝ) :
    HasDerivAt (fun ε : ℝ => schrJet W u v (ut + ε * δu) (vt + ε * δv) ux vx) (rowT u v δu δv) 0 ∧
      ∀ j, HasDerivAt (fun ε : ℝ => schrJet W u v ut vt (fun k => ux k + ε * Pi.single (M := fun _ => ℝ) j δu k)
        (fun k => vx k + ε * Pi.single (M := fun _ => ℝ) j δv k)) (rowX ux vx δu δv j) 0 := by
  have line : ∀ a b : ℝ, HasDerivAt (fun ε : ℝ => a + ε * b) b 0 := fun a b => by
    simpa using ((hasDerivAt_id (0 : ℝ)).mul_const b).const_add a
  constructor
  · unfold schrJet rowT
    exact ((((line ut δu).const_mul v).sub ((line vt δv).const_mul u)).sub_const _).sub_const _
  · intro j
    unfold schrJet rowX
    have s : HasDerivAt (fun ε : ℝ => ∑ k, ((ux k + ε * Pi.single (M := fun _ => ℝ) j δu k) ^ 2
          + (vx k + ε * Pi.single (M := fun _ => ℝ) j δv k) ^ 2))
        (∑ k, (2 * ux k * Pi.single (M := fun _ => ℝ) j δu k + 2 * vx k * Pi.single (M := fun _ => ℝ) j δv k)) 0 := by
      refine HasDerivAt.fun_sum fun k _ => ?_
      refine (((line (ux k) _).pow 2).add ((line (vx k) _).pow 2)).congr_deriv ?_
      norm_num
    refine (((s.const_mul (1 / 2)).const_sub (v * ut - u * vt)).sub_const _).congr_deriv ?_
    have : ∑ k, (2 * ux k * Pi.single (M := fun _ => ℝ) j δu k + 2 * vx k * Pi.single (M := fun _ => ℝ) j δv k)
        = 2 * ux j * δu + 2 * vx j * δv := by
      rw [Finset.sum_add_distrib]
      simp [Pi.single_apply]
    rw [this]
    ring

theorem dx_rho {u v : ℝ × Vec n → ℝ} {p : ℝ × Vec n} (hu : DifferentiableAt ℝ u p) (hv : DifferentiableAt ℝ v p)
    (j : Fin (n + 1)) : dx j (rho u v) p = 2 * (u p * dx j u p + v p * dx j v p) := by
  have h : HasFDerivAt (rho u v) ((2 * u p) • fderiv ℝ u p + (2 * v p) • fderiv ℝ v p) p := by
    refine ((hu.hasFDerivAt.pow 2).add (hv.hasFDerivAt.pow 2)).congr_fderiv ?_
    norm_num
  unfold dx
  rw [h.fderiv]
  simp only [_root_.add_apply, _root_.smul_apply, smul_eq_mul]
  ring

theorem dt_rho {u v : ℝ × Vec n → ℝ} {p : ℝ × Vec n} (hu : DifferentiableAt ℝ u p) (hv : DifferentiableAt ℝ v p) :
    dt (rho u v) p = 2 * (u p * dt u p + v p * dt v p) := by
  have h : HasFDerivAt (rho u v) ((2 * u p) • fderiv ℝ u p + (2 * v p) • fderiv ℝ v p) p := by
    refine ((hu.hasFDerivAt.pow 2).add (hv.hasFDerivAt.pow 2)).congr_fderiv ?_
    norm_num
  unfold dt
  rw [h.fderiv]
  simp only [_root_.add_apply, _root_.smul_apply, smul_eq_mul]
  ring

/-- **The amplitude row** (variation `δψ = ψ/2`): no time component, and space components `-(1/4) ∂_j ρ`. -/
theorem amplitude_row {u v : ℝ × Vec n → ℝ} {p : ℝ × Vec n} (hu : DifferentiableAt ℝ u p)
    (hv : DifferentiableAt ℝ v p) :
    rowT (u p) (v p) (u p / 2) (v p / 2) = 0 ∧
      ∀ j, rowX (fun k => dx k u p) (fun k => dx k v p) (u p / 2) (v p / 2) j = -(1 / 4) * dx j (rho u v) p := by
  refine ⟨by unfold rowT; ring, fun j => ?_⟩
  rw [dx_rho hu hv]
  unfold rowX
  ring

/-- **The phase row** (variation `δψ = -iψ`): the density and the probability current. -/
theorem phase_row (u v : ℝ × Vec n → ℝ) (p : ℝ × Vec n) :
    rowT (u p) (v p) (v p) (-u p) = rho u v p ∧
      ∀ j, rowX (fun k => dx k u p) (fun k => dx k v p) (v p) (-u p) j = u p * dx j v p - v p * dx j u p := by
  refine ⟨by unfold rowT rho; ring, fun j => ?_⟩
  unfold rowX
  ring

/-- **The divergence of the amplitude row is the Lagrangian density on solutions.** -/
theorem divergence_amplitude_row {W u v : ℝ × Vec n → ℝ} (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v)
    {p : ℝ × Vec n} (h : SchrAt W u v p) :
    dt (fun q => rowT (u q) (v q) (u q / 2) (v q / 2)) p
        + ∑ j, dx j (fun q => rowX (fun k => dx k u q) (fun k => dx k v q) (u q / 2) (v q / 2) j) p
      = OpenAtom.lagDens W u v p := by
  have du : Differentiable ℝ u := hu.differentiable two_ne_zero
  have dv : Differentiable ℝ v := hv.differentiable two_ne_zero
  have t : (fun q => rowT (u q) (v q) (u q / 2) (v q / 2)) = fun _ => (0 : ℝ) :=
    funext fun q => (amplitude_row (du q) (dv q)).1
  have x : ∀ j, (fun q => rowX (fun k => dx k u q) (fun k => dx k v q) (u q / 2) (v q / 2) j)
      = fun q => -(1 / 4) * dx j (rho u v) q := fun j => funext fun q => (amplitude_row (du q) (dv q)).2 j
  have d : ∀ j, DifferentiableAt ℝ (dx j (rho u v)) p := fun j =>
    (contDiff_dx' (contDiff_rho hu hv) (m := 1) (by norm_num) j).differentiable one_ne_zero p
  have s : ∀ j, dx j (fun q => -(1 / 4) * dx j (rho u v) q) p = -(1 / 4) * dx j (dx j (rho u v)) p := by
    intro j
    unfold dx
    rw [fderiv_const_mul (by exact d j)]
    rfl
  have z : dt (fun _ : ℝ × Vec n => (0 : ℝ)) p = 0 := by
    unfold dt
    rw [fderiv_fun_const]
    rfl
  rw [t, z, zero_add, lagDens_on_solution hu hv h]
  simp only [x, s, ← Finset.mul_sum, lapx]

/-- **The phase row is conserved on solutions**: `∂_t ρ + div j = 0`. -/
theorem phase_row_conserved {W u v : ℝ × Vec n → ℝ} (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v) {p : ℝ × Vec n}
    (h : SchrAt W u v p) : dt (rho u v) p + ∑ j, dx j (fun q => u q * dx j v q - v q * dx j u q) p = 0 := by
  have du : Differentiable ℝ u := hu.differentiable two_ne_zero
  have dv : Differentiable ℝ v := hv.differentiable two_ne_zero
  have xu : ∀ j, DifferentiableAt ℝ (dx j u) p := fun j =>
    (contDiff_dx' hu (m := 1) (by norm_num) j).differentiable one_ne_zero p
  have xv : ∀ j, DifferentiableAt ℝ (dx j v) p := fun j =>
    (contDiff_dx' hv (m := 1) (by norm_num) j).differentiable one_ne_zero p
  have term : ∀ j, dx j (fun q => u q * dx j v q - v q * dx j u q) p
      = u p * dx j (dx j v) p - v p * dx j (dx j u) p := by
    intro j
    unfold dx
    rw [fderiv_fun_sub (by exact (du p).mul (xv j)) (by exact (dv p).mul (xu j)),
      fderiv_fun_mul (du p) (by exact xv j), fderiv_fun_mul (dv p) (by exact xu j)]
    simp only [_root_.sub_apply, _root_.add_apply, _root_.smul_apply, smul_eq_mul]
    ring
  have sum : ∑ j, dx j (fun q => u q * dx j v q - v q * dx j u q) p = u p * lapx v p - v p * lapx u p := by
    simp only [term, Finset.sum_sub_distrib, ← Finset.mul_sum, lapx]
  have a : lapx v p = 2 * (W p * v p - dt u p) := by linarith [h.1]
  have b : lapx u p = 2 * (W p * u p + dt v p) := by linarith [h.2]
  rw [sum, dt_rho (du p) (dv p), a, b]
  ring

/-- **The wall condition of the amplitude row is that of zero flux of `∇ρ`, whatever the speed of the wall**: for any
vector `ν` (the spatial unit normal of the wall), normal speed `s` and factor `γ`, the contraction of the row with the
covector `γ (-s/c, ν)`, written with `x⁰ = c t`, is `-(γ/4) ∇ρ · ν`. -/
theorem amplitude_wall {u v : ℝ × Vec n → ℝ} {p : ℝ × Vec n} (hu : DifferentiableAt ℝ u p)
    (hv : DifferentiableAt ℝ v p) (ν : Vec n) (s c γ : ℝ) :
    γ * ((∑ j, rowX (fun k => dx k u p) (fun k => dx k v p) (u p / 2) (v p / 2) j * ν j)
        - (s / c) * (c * rowT (u p) (v p) (u p / 2) (v p / 2)))
      = -(γ / 4) * ∑ j, dx j (rho u v) p * ν j := by
  obtain ⟨t, x⟩ := amplitude_row hu hv
  simp only [t, x, mul_zero, sub_zero, Finset.mul_sum]
  exact Finset.sum_congr rfl fun j _ => by ring

/-- **The wall condition of the phase row contains the speed of the wall**: its contraction with `γ (-s/c, ν)` is
`γ (j · ν - s ρ)`, `j` the probability current. -/
theorem phase_wall (u v : ℝ × Vec n → ℝ) (p : ℝ × Vec n) (ν : Vec n) (s c γ : ℝ) (hc : c ≠ 0) :
    γ * ((∑ j, rowX (fun k => dx k u p) (fun k => dx k v p) (v p) (-u p) j * ν j)
        - (s / c) * (c * rowT (u p) (v p) (v p) (-u p)))
      = γ * ((∑ j, (u p * dx j v p - v p * dx j u p) * ν j) - s * rho u v p) := by
  obtain ⟨t, x⟩ := phase_row u v p
  have w : s / c * (c * rho u v p) = s * rho u v p := by field_simp
  simp only [t, x, w]

/-- **The phase row gives the balance of a moving region**: on solutions, the content of `ρ` over a smooth image of a
box changes at the rate of the pulled-back flux of `ρ` times the velocity of the wall minus the probability
current. -/
theorem phase_balance_moving_image {W u v : ℝ × Vec n → ℝ} (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v)
    {Φ : ℝ × Vec n → Vec n} (hΦ : ContDiff ℝ 2 Φ) (a b : Vec n) (hab : a ≤ b) (t : ℝ)
    (heq : ∀ ξ ∈ Icc a b, SchrAt W u v (t, Φ (t, ξ))) :
    HasDerivAt (content Φ (rho u v) a b)
      (boxFlux a b (fun i ξ => rho u v (t, slc Φ t ξ) * pullFlux (slc Φ t) (vel Φ t) i ξ
        - pullFlux (slc Φ t) (curAt (fun j q => u q * dx j v q - v q * dx j u q) t ∘ slc Φ t) i ξ)) t := by
  refine balance_moving_image hΦ ((contDiff_rho hu hv).of_le (by norm_num)) (fun k => ?_) a b hab t
    fun ξ hξ => phase_row_conserved hu hv (heq ξ hξ)
  exact ((hu.of_le (by norm_num)).mul (contDiff_dx' hv (m := 1) (by norm_num) k)).sub
    ((hv.of_le (by norm_num)).mul (contDiff_dx' hu (m := 1) (by norm_num) k))

/-! ### Schroedinger's surface term of a moving region -/

/-- The space rows of a variation `(α, β)` of a state `(u, v)`, as a field at the time `t`. -/
noncomputable def rowField (u v α β : ℝ × Vec n → ℝ) (t : ℝ) : Vec n → Vec n :=
  fun x k => rowX (fun j => dx j u (t, x)) (fun j => dx j v (t, x)) (α (t, x)) (β (t, x)) k

theorem rowField_eq_neg_flowx {u v : ℝ × Vec n → ℝ} (hu : Differentiable ℝ u) (hv : Differentiable ℝ v)
    (α β : ℝ × Vec n → ℝ) (t : ℝ) : rowField u v α β t = fun x => (-1 : ℝ) • flowx u v α β t x := by
  funext x k
  simp only [rowField, rowX, flowx, flowVec, Pi.smul_apply, smul_eq_mul, partialD_slc hu, partialD_slc hv]
  simp only [slc]
  ring

/-- **Schroedinger's surface term is the rows on the moving wall plus the displacement term.** In the first variation
of the action over a moving region (`OpenAtom.hasDerivAt_action`), the surface term at the time `t` is the flux through
the faces, pulled back, of: the Lagrangian density times the displacement of the region under the variation, plus the
space rows, minus the time row times the velocity of the wall. -/
theorem surfTerm_eq_rows {W u v α β : ℝ × Vec n → ℝ} (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v)
    {Θ : ℝ × (ℝ × Vec n) → Vec n} (a b : Vec n) (hab : a ≤ b) (t : ℝ)
    (heq : ∀ ξ ∈ Icc a b, SchrAt W u v (t, Θ (0, (t, ξ)))) :
    surfTerm u v α β Θ a b t = boxFlux a b (fun i ξ =>
      OpenAtom.lagDens W u v (t, atZero Θ (t, ξ)) * pullFlux (slc (atZero Θ) t) (vel (atTime Θ t) 0) i ξ
        + pullFlux (slc (atZero Θ) t) (rowField u v α β t ∘ slc (atZero Θ) t) i ξ
        - rowT (u (t, atZero Θ (t, ξ))) (v (t, atZero Θ (t, ξ))) (α (t, atZero Θ (t, ξ))) (β (t, atZero Θ (t, ξ)))
          * pullFlux (slc (atZero Θ) t) (vel (atZero Θ) t) i ξ) := by
  unfold surfTerm
  refine boxFlux_congr_on hab fun i ξ hξ => ?_
  have H : SchrAt W u v (t, atZero Θ (t, ξ)) := heq ξ hξ
  have r : pullFlux (slc (atZero Θ) t) (rowField u v α β t ∘ slc (atZero Θ) t) i ξ
      = -pullFlux (slc (atZero Θ) t) (flowx u v α β t ∘ slc (atZero Θ) t) i ξ := by
    rw [rowField_eq_neg_flowx (hu.differentiable two_ne_zero) (hv.differentiable two_ne_zero),
      show ((fun x => (-1 : ℝ) • flowx u v α β t x) ∘ slc (atZero Θ) t)
        = fun y => (-1 : ℝ) • (flowx u v α β t ∘ slc (atZero Θ) t) y from rfl, pullFlux_smul]
    ring
  have s0 : slc (atTime Θ t) 0 = slc (atZero Θ) t := rfl
  rw [lagDens_on_solution hu hv H, r, s0]
  unfold genDens rowT
  ring

/-! ### The pairing of the stationary functional and the generator current -/

/-- **The pairing of the stationary functional `gDens` is the generator current plus `(1/4) ∇δρ`**, and its row is the
space row of `lagDens` with the opposite sign. -/
theorem flowVec_eq_halfCur_add {u v α β : Vec n → ℝ} {x : Vec n} (du : DifferentiableAt ℝ u x)
    (dv : DifferentiableAt ℝ v x) (dα : DifferentiableAt ℝ α x) (dβ : DifferentiableAt ℝ β x) (j : Fin (n + 1)) :
    flowVec u v α β x j = halfCur u v α β x j + (1 / 4) * partialD j (deltaRhoS u v α β) x ∧
      flowVec u v α β x j = -rowX (fun k => partialD k u x) (fun k => partialD k v x) (α x) (β x) j := by
  have g : partialD j (deltaRhoS u v α β) x
      = 2 * (u x * partialD j α x + α x * partialD j u x + (v x * partialD j β x + β x * partialD j v x)) := by
    have s : partialD j (deltaRhoS u v α β) x
        = 2 * (partialD j (fun z => u z * α z) x + partialD j (fun z => v z * β z) x) := by
      unfold partialD deltaRhoS
      have m1 : DifferentiableAt ℝ (fun z => u z * α z) x := du.mul dα
      have m2 : DifferentiableAt ℝ (fun z => v z * β z) x := dv.mul dβ
      rw [fderiv_const_mul (m1.fun_add m2), fderiv_fun_add m1 m2]
      rfl
    rw [s, partialD_mul' du dα, partialD_mul' dv dβ]
  constructor
  · rw [g]
    unfold flowVec halfCur
    ring
  · unfold flowVec rowX
    ring

/-- For the amplitude variation `(α, β) = r (u, v)` the generator current vanishes and the pairing is
`(r/2) ∇ρ`. -/
theorem flowVec_amplitude {u v : Vec n → ℝ} {x : Vec n} (du : DifferentiableAt ℝ u x) (dv : DifferentiableAt ℝ v x)
    (r : ℝ) (j : Fin (n + 1)) :
    halfCur u v (fun y => r * u y) (fun y => r * v y) x j = 0 ∧
      flowVec u v (fun y => r * u y) (fun y => r * v y) x j = (r / 2) * partialD j (rhoS u v) x := by
  have a : partialD j (fun y => r * u y) x = r * partialD j u x := by
    unfold partialD
    rw [fderiv_const_mul du]
    rfl
  have b : partialD j (fun y => r * v y) x = r * partialD j v x := by
    unfold partialD
    rw [fderiv_const_mul dv]
    rfl
  constructor
  · unfold halfCur
    rw [a, b]
    ring
  · unfold flowVec
    rw [partialD_rhoS du dv]
    ring

/-! ### Added total derivatives -/

/-- A total derivative `∂_t g(ρ) + div (f ρ)` at a jet: `g'` the derivative of `g` at `ρ`, `divf` the divergence of
`f`. -/
def addedJet (g' divf : ℝ) (f : Fin (n + 1) → ℝ) (u v ut vt : ℝ) (ux vx : Fin (n + 1) → ℝ) : ℝ :=
  g' * (2 * (u * ut + v * vt)) + divf * (u ^ 2 + v ^ 2) + ∑ k, f k * (2 * (u * ux k + v * vx k))

/-- It is that total derivative. -/
theorem added_is_total_derivative {g : ℝ → ℝ} {f : Fin (n + 1) → ℝ × Vec n → ℝ} {u v : ℝ × Vec n → ℝ}
    {p : ℝ × Vec n} (hg : DifferentiableAt ℝ g (rho u v p)) (hf : ∀ k, DifferentiableAt ℝ (f k) p)
    (hu : DifferentiableAt ℝ u p) (hv : DifferentiableAt ℝ v p) :
    addedJet (deriv g (rho u v p)) (∑ k, dx k (f k) p) (fun k => f k p) (u p) (v p) (dt u p) (dt v p)
        (fun k => dx k u p) (fun k => dx k v p)
      = dt (fun q => g (rho u v q)) p + ∑ k, dx k (fun q => f k q * rho u v q) p := by
  have dr : DifferentiableAt ℝ (rho u v) p := (hu.pow 2).add (hv.pow 2)
  have t : dt (fun q => g (rho u v q)) p = deriv g (rho u v p) * dt (rho u v) p := by
    have h := hg.hasDerivAt.comp_hasFDerivAt p dr.hasFDerivAt
    unfold dt
    rw [show (fun q => g (rho u v q)) = g ∘ rho u v from rfl, h.fderiv]
    rfl
  have x : ∀ k, dx k (fun q => f k q * rho u v q) p = f k p * dx k (rho u v) p + rho u v p * dx k (f k) p := by
    intro k
    unfold dx
    rw [fderiv_fun_mul (hf k) dr]
    rfl
  rw [t, dt_rho hu hv]
  simp only [x, dx_rho hu hv, Finset.sum_add_distrib, ← Finset.mul_sum]
  unfold addedJet rho
  ring

/-- **Added total derivatives change the amplitude row.** For the density `lagDens` plus
`∂_t g(ρ) + div (f ρ)`, the amplitude row has the time component `ρ g'(ρ)` and the space components
`-(1/4) ∂_j ρ + f_j ρ`, written at a jet. -/
theorem amplitude_row_added (W u v ut vt g' divf : ℝ) (ux vx f : Fin (n + 1) → ℝ) :
    HasDerivAt (fun ε : ℝ => schrJet W u v (ut + ε * (u / 2)) (vt + ε * (v / 2)) ux vx
        + addedJet g' divf f u v (ut + ε * (u / 2)) (vt + ε * (v / 2)) ux vx) (g' * (u ^ 2 + v ^ 2)) 0 ∧
      ∀ j, HasDerivAt (fun ε : ℝ =>
          schrJet W u v ut vt (fun k => ux k + ε * Pi.single (M := fun _ => ℝ) j (u / 2) k)
              (fun k => vx k + ε * Pi.single (M := fun _ => ℝ) j (v / 2) k)
            + addedJet g' divf f u v ut vt (fun k => ux k + ε * Pi.single (M := fun _ => ℝ) j (u / 2) k)
              (fun k => vx k + ε * Pi.single (M := fun _ => ℝ) j (v / 2) k))
        (rowX ux vx (u / 2) (v / 2) j + f j * (u ^ 2 + v ^ 2)) 0 := by
  have line : ∀ a b : ℝ, HasDerivAt (fun ε : ℝ => a + ε * b) b 0 := fun a b => by
    simpa using ((hasDerivAt_id (0 : ℝ)).mul_const b).const_add a
  have rows := rows_are_polymomenta W u v ut vt ux vx (u / 2) (v / 2)
  constructor
  · have a : HasDerivAt (fun ε : ℝ => addedJet g' divf f u v (ut + ε * (u / 2)) (vt + ε * (v / 2)) ux vx)
        (g' * (2 * (u * (u / 2) + v * (v / 2)))) 0 := by
      unfold addedJet
      exact (((((line ut (u / 2)).const_mul u).add ((line vt (v / 2)).const_mul v)).const_mul 2).const_mul g'
        |>.add_const _).add_const _
    refine (rows.1.add a).congr_deriv ?_
    unfold rowT
    ring
  · intro j
    have a : HasDerivAt (fun ε : ℝ => addedJet g' divf f u v ut vt
          (fun k => ux k + ε * Pi.single (M := fun _ => ℝ) j (u / 2) k)
          (fun k => vx k + ε * Pi.single (M := fun _ => ℝ) j (v / 2) k))
        (∑ k, f k * (2 * (u * Pi.single (M := fun _ => ℝ) j (u / 2) k
          + v * Pi.single (M := fun _ => ℝ) j (v / 2) k))) 0 := by
      unfold addedJet
      refine HasDerivAt.const_add _ (HasDerivAt.fun_sum fun k _ => ?_)
      exact (((((line (ux k) _).const_mul u).add ((line (vx k) _).const_mul v)).const_mul 2).const_mul (f k))
    refine ((rows.2 j).add a).congr_deriv ?_
    have : ∑ k, f k * (2 * (u * Pi.single (M := fun _ => ℝ) j (u / 2) k + v * Pi.single (M := fun _ => ℝ) j (v / 2) k))
        = f j * (2 * (u * (u / 2) + v * (v / 2))) := by
      rw [Finset.sum_eq_single j]
      · rw [Pi.single_eq_same, Pi.single_eq_same]
      · intro k _ hk
        rw [Pi.single_eq_of_ne hk, Pi.single_eq_of_ne hk]
        ring
      · exact fun h => absurd (Finset.mem_univ j) h
    rw [this]
    ring

/-- **With an added `∂_t g(ρ)` the wall condition of the amplitude row depends on the speed**: with the time
component `ρ g'` of `amplitude_row_added` (`f = 0`) and the space components of `amplitude_row`, the contraction with
`γ (-s/c, ν)` is `-(γ/4) ∇ρ · ν - γ s ρ g'`. -/
theorem amplitude_wall_added_time {u v : ℝ × Vec n → ℝ} {p : ℝ × Vec n} (hu : DifferentiableAt ℝ u p)
    (hv : DifferentiableAt ℝ v p) (g' : ℝ) (ν : Vec n) (s c γ : ℝ) (hc : c ≠ 0) :
    γ * ((∑ j, rowX (fun k => dx k u p) (fun k => dx k v p) (u p / 2) (v p / 2) j * ν j)
        - (s / c) * (c * (g' * (u p ^ 2 + v p ^ 2))))
      = -(γ / 4) * (∑ j, dx j (rho u v) p * ν j) - γ * s * (g' * rho u v p) := by
  have x := (amplitude_row hu hv).2
  have w : s / c * (c * (g' * (u p ^ 2 + v p ^ 2))) = s * (g' * rho u v p) := by
    unfold rho
    field_simp
  have e : ∑ j, -(1 / 4) * dx j (rho u v) p * ν j = -(1 / 4) * ∑ j, dx j (rho u v) p * ν j := by
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun j _ => by ring
  simp only [x, w, e]
  ring

open AimProofs.Basins in
/-- **An added divergence moves the zero-flux plane of a stationary state.** `ψ = e^{-|x|²/2}` solves
`-(1/2) ∇²ψ + (|x|²/2 - 3/2) ψ = 0`. For the density `lagDens + div (c e_0 |ψ|²)` the component of the amplitude row
along `e_0`, in the form of `amplitude_row_added`, vanishes exactly where `x₀ = -2c`, while `∂₀ |ψ|²` vanishes exactly
where `x₀ = 0`. -/
theorem added_divergence_moves_zero_flux (c : ℝ) (x : Select.Space) :
    StatAt (fun y : Select.Space => ballQ y / 2 - 3 / 2) (fun y => Real.exp (-ballQ y / 2)) (fun _ => 0) x ∧
      (rowX (fun k => partialD k (fun y : Select.Space => Real.exp (-ballQ y / 2)) x)
            (fun k => partialD k (fun _ : Select.Space => (0 : ℝ)) x) (Real.exp (-ballQ x / 2) / 2) (0 / 2) 0
          + c * (Real.exp (-ballQ x / 2) ^ 2 + 0 ^ 2) = 0 ↔ x 0 = -(2 * c)) ∧
      (partialD 0 (rhoS (fun y : Select.Space => Real.exp (-ballQ y / 2)) (fun _ => 0)) x = 0 ↔ x 0 = 0) := by
  have pos : 0 < Real.exp (-ballQ x / 2) := Real.exp_pos _
  have e : ∀ y : Select.Space, HasFDerivAt (fun z : Select.Space => Real.exp (-ballQ z / 2))
        (Real.exp (-ballQ y / 2) • ((-(y 0)) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) 0
          + (-(y 1)) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) 1
          + (-(y 2)) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) 2)) y := by
      intro y
      have p : ∀ i : Fin 3, HasFDerivAt (fun z : Select.Space => z i)
          (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) i) y := fun i => hasFDerivAt_apply i y
      have q := ((((p 0).pow 2).add ((p 1).pow 2)).add ((p 2).pow 2)).neg.mul_const (2 : ℝ)⁻¹
      have := q.exp
      refine this.congr_fderiv ?_
      refine ContinuousLinearMap.ext fun w => ?_
      simp [ballQ, div_eq_mul_inv]
      ring
  have d1 : ∀ i : Fin 3, partialD i (fun z : Select.Space => Real.exp (-ballQ z / 2))
      = fun y => -(y i) * Real.exp (-ballQ y / 2) := by
    intro i
    funext y
    unfold partialD
    rw [(e y).fderiv]
    fin_cases i <;> simp [mul_comm]
  have d2 : ∀ i : Fin 3, partialD i (partialD i (fun z : Select.Space => Real.exp (-ballQ z / 2))) x
      = (x i ^ 2 - 1) * Real.exp (-ballQ x / 2) := by
    intro i
    rw [d1]
    have h := ((hasFDerivAt_apply (𝕜 := ℝ) i x).neg).mul (e x)
    unfold partialD
    rw [show (fun y : Select.Space => -(y i) * Real.exp (-ballQ y / 2))
      = (-fun y : Select.Space => y i) * fun y => Real.exp (-ballQ y / 2) from rfl, h.fderiv]
    fin_cases i <;> simp <;> ring
  have z0 : ∀ i : Fin 3, partialD i (fun _ : Select.Space => (0 : ℝ)) x = 0 := by
    intro i
    unfold partialD
    simp
  refine ⟨⟨?_, ?_⟩, ?_, ?_⟩
  · unfold lap
    rw [Fin.sum_univ_three, d2, d2, d2]
    unfold ballQ
    ring
  · have z : lap (fun _ : Select.Space => (0 : ℝ)) x = 0 := by
      unfold lap partialD
      simp
    rw [z]
    ring
  · have n : rowX (fun k => partialD k (fun y : Select.Space => Real.exp (-ballQ y / 2)) x)
          (fun k => partialD k (fun _ : Select.Space => (0 : ℝ)) x) (Real.exp (-ballQ x / 2) / 2) (0 / 2) 0
          + c * (Real.exp (-ballQ x / 2) ^ 2 + 0 ^ 2)
        = (x 0 / 2 + c) * Real.exp (-ballQ x / 2) ^ 2 := by
      dsimp only [rowX]
      rw [d1, z0]
      ring
    rw [n, mul_eq_zero, or_iff_left (pow_ne_zero 2 pos.ne')]
    constructor <;> intro h <;> linarith
  · have du : DifferentiableAt ℝ (fun y : Select.Space => Real.exp (-ballQ y / 2)) x := (e x).differentiableAt
    have n : partialD 0 (rhoS (fun y : Select.Space => Real.exp (-ballQ y / 2)) (fun _ => 0)) x
        = -(2 * x 0) * Real.exp (-ballQ x / 2) ^ 2 := by
      rw [partialD_rhoS du (differentiableAt_const _), d1, z0]
      ring
    rw [n, mul_eq_zero, or_iff_left (pow_ne_zero 2 pos.ne')]
    constructor <;> intro h <;> linarith

/-! ### The translation rows -/

/-- **The translation rows**: for `δψ = -∂_k ψ`, written with `z = ψ`, `c j = ∂_j ψ` and `b = ∂_k ψ`, the time row
is `Im (conj ψ ∂_k ψ)`, the momentum density, and the space row in the direction `l` is `Re (conj(∂_l ψ) ∂_k ψ)`. -/
theorem translation_rows (z b : ℂ) (c : Fin (n + 1) → ℂ) (l : Fin (n + 1)) :
    rowT z.re z.im (-b.re) (-b.im) = (conj z * b).im ∧
      rowX (fun j => (c j).re) (fun j => (c j).im) (-b.re) (-b.im) l = (conj (c l) * b).re := by
  constructor
  · unfold rowT
    rw [mul_im, conj_re, conj_im]
    ring
  · unfold rowX
    rw [mul_re, conj_re, conj_im]
    ring

/-- **The space rows alone differ from minus the stress tensor by a term that has a divergence.** The row
`Re (conj(∂_l ψ) ∂_k ψ)` is minus the tensor `σ` of `CoreLocalForce` plus `(1/4) ∂_k ∂_l ρ`, and the divergence of
that term is `(1/4) ∂_k ∇²ρ`. -/
theorem translation_row_vs_stress (ψ : Core.Pt n → ℂ) (x : Core.Pt n) (k : Fin (n + 1))
    (hψ : ContDiffAt ℝ 3 ψ x) :
    (∀ l, (conj (Core.pd l ψ x) * Core.pd k ψ x).re
        = -Core.stress k l ψ x + (1 / 4) * Core.pd k (Core.pd l fun y => normSq (ψ y)) x) ∧
      ∑ l, Core.pd l (fun y => (1 / 4) * Core.pd k (Core.pd l fun z => normSq (ψ z)) y) x
        = (1 / 4) * Core.pd k (lap fun y => normSq (ψ y)) x := by
  constructor
  · intro l
    have s : (conj (Core.pd l ψ x) * Core.pd k ψ x).re = (conj (Core.pd k ψ x) * Core.pd l ψ x).re := by
      rw [← conj_re, map_mul, conj_conj, mul_comm]
    unfold Core.stress
    rw [s]
    ring
  · have cn : ContDiff ℝ 3 (fun z : ℂ => normSq z) := by
      rw [show (fun z : ℂ => normSq z) = fun z => z.re * z.re + z.im * z.im from funext normSq_apply]
      exact (reCLM.contDiff.mul reCLM.contDiff).add (imCLM.contDiff.mul imCLM.contDiff)
    have hρ : ContDiffAt ℝ 3 (fun y => normSq (ψ y)) x := cn.contDiffAt.comp x hψ
    set ρ := fun y => normSq (ψ y) with hr
    have two : ∀ i : Fin (n + 1), ContDiffAt ℝ 2 (Core.pd i ρ) x := fun i =>
      Core.contDiffAt_pd (m := 2) hρ (by norm_num) i
    have dd : ∀ i j : Fin (n + 1), DifferentiableAt ℝ (Core.pd i (Core.pd j ρ)) x := fun i j =>
      (Core.contDiffAt_pd (m := 1) (two j) (by norm_num) i).differentiableAt (by norm_num)
    have c : ∀ l, Core.pd l (fun y => (1 / 4) * Core.pd k (Core.pd l ρ) y) x
        = (1 / 4) * Core.pd k (Core.pd l (Core.pd l ρ)) x := by
      intro l
      rw [← Core.pd_comm (two l) l k]
      unfold Core.pd
      rw [fderiv_const_mul (by exact dd k l)]
      rfl
    have total : Core.pd k (lap ρ) x = ∑ l, Core.pd k (Core.pd l (Core.pd l ρ)) x := by
      rw [show lap ρ = fun y => ∑ i, Core.pd i (Core.pd i ρ) y from rfl]
      exact Core.pd_sum Finset.univ (fun i _ => dd i i) k
    simp only [c, total, Finset.mul_sum]

/-- The space rows of `δψ = -∂_k ψ` with their displacement term on a stationary solution: the row
`Re (conj(∂_l ψ) ∂_k ψ)` in the direction `l` and `δ_kl` times the on-shell Lagrangian density `-(1/4) ∇²ρ`. -/
noncomputable def canonicalFlux (k l : Fin (n + 1)) (ψ : Core.Pt n → ℂ) (x : Core.Pt n) : ℝ :=
  (conj (Core.pd l ψ x) * Core.pd k ψ x).re
    - if k = l then (1 / 4) * lap (fun y => normSq (ψ y)) x else 0

/-- For `H ψ = E ψ` at a point, `E ρ - (1/2) Σ|∂ψ|² - V ρ`, the representative's density on the stationary state, is
`-(1/4) ∇²ρ`. -/
theorem stationary_lagrangian (V : Core.Pt n → ℝ) (E : ℝ) (ψ : Core.Pt n → ℂ) (x : Core.Pt n)
    (hψ : ContDiffAt ℝ 2 ψ x) (heq : Core.ham V ψ x = (E : ℂ) * ψ x) :
    E * normSq (ψ x) - (1 / 2) * ∑ k, normSq (Core.pd k ψ x) - V x * normSq (ψ x)
      = -(1 / 4) * lap (fun y => normSq (ψ y)) x := by
  have l : lap (fun y => normSq (ψ y)) x
      = 2 * ∑ k, normSq (Core.pd k ψ x) + 2 * (conj (ψ x) * ∑ k, Core.pd k (Core.pd k ψ) x).re := by
    unfold lap
    rw [Finset.mul_sum, Finset.mul_sum, re_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun k _ => ?_
    change Core.pd k (Core.pd k fun y => normSq (ψ y)) x = _
    rw [Core.pd_pd_normSq hψ, add_re, ← normSq_eq_conj_mul_self, ofReal_re]
    ring
  have s : ∑ k, Core.pd k (Core.pd k ψ) x = 2 * ((V x : ℂ) - E) * ψ x := by
    unfold Core.ham at heq
    linear_combination (-2 : ℂ) * heq
  have r : (conj (ψ x) * (2 * ((V x : ℂ) - E) * ψ x)).re = 2 * (V x - E) * normSq (ψ x) := by
    have : conj (ψ x) * (2 * ((V x : ℂ) - E) * ψ x) = ((2 * (V x - E) * normSq (ψ x) : ℝ) : ℂ) := by
      push_cast
      rw [normSq_eq_conj_mul_self]
      ring
    rw [this, ofReal_re]
  rw [l, s, r]
  ring

/-- **With the displacement term the translation rows give the stress tensor up to a term without divergence.** Minus
`canonicalFlux` is the tensor `σ` of `CoreLocalForce` plus `(1/4)(δ_kl ∇²ρ - ∂_k ∂_l ρ)`. -/
theorem canonicalFlux_eq_stress (k l : Fin (n + 1)) (ψ : Core.Pt n → ℂ) (x : Core.Pt n) :
    -canonicalFlux k l ψ x = Core.stress k l ψ x
      + (1 / 4) * ((if k = l then lap (fun y => normSq (ψ y)) x else 0)
        - Core.pd k (Core.pd l fun y => normSq (ψ y)) x) := by
  have s : (conj (Core.pd l ψ x) * Core.pd k ψ x).re = (conj (Core.pd k ψ x) * Core.pd l ψ x).re := by
    rw [← conj_re, map_mul, conj_conj, mul_comm]
  unfold canonicalFlux Core.stress
  rw [s]
  split_ifs <;> ring

/-- That term has no divergence, for a three times continuously differentiable function. -/
theorem divergence_free_difference (ρ : Core.Pt n → ℝ) (x : Core.Pt n) (hρ : ContDiffAt ℝ 3 ρ x)
    (k : Fin (n + 1)) :
    ∑ l, Core.pd l (fun y => (if k = l then lap ρ y else 0) - Core.pd k (Core.pd l ρ) y) x = 0 := by
  have two : ∀ i : Fin (n + 1), ContDiffAt ℝ 2 (Core.pd i ρ) x := fun i =>
    Core.contDiffAt_pd (m := 2) hρ (by norm_num) i
  have dd : ∀ i j : Fin (n + 1), DifferentiableAt ℝ (Core.pd i (Core.pd j ρ)) x := fun i j =>
    (Core.contDiffAt_pd (m := 1) (two j) (by norm_num) i).differentiableAt (by norm_num)
  have lp : lap ρ = fun y => ∑ i, Core.pd i (Core.pd i ρ) y := rfl
  have dl : DifferentiableAt ℝ (lap ρ) x := by
    rw [lp]
    exact DifferentiableAt.fun_sum fun i _ => dd i i
  have term : ∀ l, Core.pd l (fun y => (if k = l then lap ρ y else 0) - Core.pd k (Core.pd l ρ) y) x
      = (if k = l then Core.pd l (lap ρ) x else 0) - Core.pd l (Core.pd k (Core.pd l ρ)) x := by
    intro l
    by_cases h : k = l
    · simp only [h, if_true]
      exact Core.pd_sub dl (dd l l) l
    · simp only [h, if_false, zero_sub]
      unfold Core.pd
      rw [fderiv_fun_neg]
      rfl
  have swap : ∀ l, Core.pd l (Core.pd k (Core.pd l ρ)) x = Core.pd k (Core.pd l (Core.pd l ρ)) x := fun l =>
    Core.pd_comm (two l) l k
  have total : Core.pd k (lap ρ) x = ∑ l, Core.pd k (Core.pd l (Core.pd l ρ)) x := by
    rw [lp]
    exact Core.pd_sum Finset.univ (fun i _ => dd i i) k
  simp only [term, swap, Finset.sum_sub_distrib, Finset.sum_ite_eq, Finset.mem_univ, if_true, total, sub_self]

/-! ### Two rules for a moving wall -/

/-- The free wave `1 + a cos x e^{-it/2}` on the line: real part. -/
noncomputable def sloshU (a : ℝ) : ℝ × ℝ → ℝ :=
  fun p => 1 + a * Real.cos p.2 * Real.cos (p.1 / 2)

/-- Its imaginary part. -/
noncomputable def sloshV (a : ℝ) : ℝ × ℝ → ℝ :=
  fun p => -(a * Real.cos p.2 * Real.sin (p.1 / 2))

theorem fderiv_slosh (a : ℝ) (p : ℝ × ℝ) :
    HasFDerivAt (sloshU a)
        ((-(a * Real.cos p.2 * Real.sin (p.1 / 2) / 2)) • ContinuousLinearMap.fst ℝ ℝ ℝ
          + (-(a * Real.sin p.2 * Real.cos (p.1 / 2))) • ContinuousLinearMap.snd ℝ ℝ ℝ) p ∧
      HasFDerivAt (sloshV a)
        ((-(a * Real.cos p.2 * Real.cos (p.1 / 2) / 2)) • ContinuousLinearMap.fst ℝ ℝ ℝ
          + (a * Real.sin p.2 * Real.sin (p.1 / 2)) • ContinuousLinearMap.snd ℝ ℝ ℝ) p := by
  have t : HasFDerivAt (fun q : ℝ × ℝ => q.1 / 2) ((2 : ℝ)⁻¹ • ContinuousLinearMap.fst ℝ ℝ ℝ) p := by
    simpa [div_eq_inv_mul] using (hasFDerivAt_fst (𝕜 := ℝ) (p := p)).const_mul (2 : ℝ)⁻¹
  have x : HasFDerivAt (fun q : ℝ × ℝ => Real.cos q.2) (-(Real.sin p.2) • ContinuousLinearMap.snd ℝ ℝ ℝ) p :=
    (hasFDerivAt_snd (𝕜 := ℝ) (p := p)).cos
  constructor
  · refine (((x.const_mul a).mul t.cos).const_add 1).congr_fderiv ?_
    refine ContinuousLinearMap.ext fun w => ?_
    simp
    ring
  · refine (((x.const_mul a).mul t.sin).neg).congr_fderiv ?_
    refine ContinuousLinearMap.ext fun w => ?_
    simp
    ring

theorem dX_slosh (a : ℝ) :
    Line.dX (sloshU a) = (fun p => -(a * Real.sin p.2 * Real.cos (p.1 / 2))) ∧
      Line.dX (sloshV a) = (fun p => a * Real.sin p.2 * Real.sin (p.1 / 2)) ∧
      Line.dT (sloshU a) = (fun p => -(a * Real.cos p.2 * Real.sin (p.1 / 2) / 2)) ∧
      Line.dT (sloshV a) = (fun p => -(a * Real.cos p.2 * Real.cos (p.1 / 2) / 2)) := by
  refine ⟨funext fun p => ?_, funext fun p => ?_, funext fun p => ?_, funext fun p => ?_⟩
  · unfold Line.dX
    rw [(fderiv_slosh a p).1.fderiv]
    simp
  · unfold Line.dX
    rw [(fderiv_slosh a p).2.fderiv]
    simp
  · unfold Line.dT
    rw [(fderiv_slosh a p).1.fderiv]
    simp
  · unfold Line.dT
    rw [(fderiv_slosh a p).2.fderiv]
    simp

/-- It solves the free equation. -/
theorem slosh_solves (a : ℝ) (p : ℝ × ℝ) : Line.SchrAt (fun _ => 0) (sloshU a) (sloshV a) p := by
  obtain ⟨xu, xv, tu, tv⟩ := dX_slosh a
  have xxu : Line.dX (Line.dX (sloshU a)) p = -(a * Real.cos p.2 * Real.cos (p.1 / 2)) := by
    rw [xu]
    have h : HasFDerivAt (fun q : ℝ × ℝ => -(a * Real.sin q.2 * Real.cos (q.1 / 2)))
        (-((a * Real.sin p.2) • (-(Real.sin (p.1 / 2)) • ((2 : ℝ)⁻¹ • ContinuousLinearMap.fst ℝ ℝ ℝ))
          + Real.cos (p.1 / 2) • (a • (Real.cos p.2 • ContinuousLinearMap.snd ℝ ℝ ℝ)))) p := by
      have t : HasFDerivAt (fun q : ℝ × ℝ => q.1 / 2) ((2 : ℝ)⁻¹ • ContinuousLinearMap.fst ℝ ℝ ℝ) p := by
        simpa [div_eq_inv_mul] using (hasFDerivAt_fst (𝕜 := ℝ) (p := p)).const_mul (2 : ℝ)⁻¹
      exact ((((hasFDerivAt_snd (𝕜 := ℝ) (p := p)).sin).const_mul a).mul t.cos).neg
    unfold Line.dX
    rw [h.fderiv]
    simp
    ring
  have xxv : Line.dX (Line.dX (sloshV a)) p = a * Real.cos p.2 * Real.sin (p.1 / 2) := by
    rw [xv]
    have h : HasFDerivAt (fun q : ℝ × ℝ => a * Real.sin q.2 * Real.sin (q.1 / 2))
        ((a * Real.sin p.2) • (Real.cos (p.1 / 2) • ((2 : ℝ)⁻¹ • ContinuousLinearMap.fst ℝ ℝ ℝ))
          + Real.sin (p.1 / 2) • (a • (Real.cos p.2 • ContinuousLinearMap.snd ℝ ℝ ℝ))) p := by
      have t : HasFDerivAt (fun q : ℝ × ℝ => q.1 / 2) ((2 : ℝ)⁻¹ • ContinuousLinearMap.fst ℝ ℝ ℝ) p := by
        simpa [div_eq_inv_mul] using (hasFDerivAt_fst (𝕜 := ℝ) (p := p)).const_mul (2 : ℝ)⁻¹
      exact (((hasFDerivAt_snd (𝕜 := ℝ) (p := p)).sin).const_mul a).mul t.sin
    unfold Line.dX
    rw [h.fderiv]
    simp
    ring
  unfold Line.SchrAt
  rw [tu, tv, xxu, xxv]
  constructor <;> ring

/-- **Zero flux of `∇ρ` and the current give different walls.** For the free wave `1 + a cos x e^{-it/2}`, `a ≠ 0`,
there is a path `x*(t)` of zero-flux points of `ρ`, minima of `ρ` in `x`, with `x*(π) = π/2` and
`x*'(π) = -1/(2a)`, while the velocity `j/ρ` of the probability current there is `a`. -/
theorem zero_flux_wall_is_not_current_wall (a : ℝ) (ha : a ≠ 0) :
    (∀ p, Line.SchrAt (fun _ => 0) (sloshU a) (sloshV a) p) ∧
      (∃ w : ℝ → ℝ, w Real.pi = Real.pi / 2 ∧
        (∀ᶠ t in 𝓝 Real.pi, Line.dX (Line.rho (sloshU a) (sloshV a)) (t, w t) = 0 ∧
          0 < Line.dX (Line.dX (Line.rho (sloshU a) (sloshV a))) (t, w t)) ∧
        HasDerivAt w (-1 / (2 * a)) Real.pi) ∧
      (sloshU a (Real.pi, Real.pi / 2) * Line.dX (sloshV a) (Real.pi, Real.pi / 2)
          - sloshV a (Real.pi, Real.pi / 2) * Line.dX (sloshU a) (Real.pi, Real.pi / 2))
        / Line.rho (sloshU a) (sloshV a) (Real.pi, Real.pi / 2) = a ∧
      -1 / (2 * a) ≠ a := by
  obtain ⟨xu, xv, _, _⟩ := dX_slosh a
  have du : ∀ p, DifferentiableAt ℝ (sloshU a) p := fun p => (fderiv_slosh a p).1.differentiableAt
  have dv : ∀ p, DifferentiableAt ℝ (sloshV a) p := fun p => (fderiv_slosh a p).2.differentiableAt
  have r1 : Line.dX (Line.rho (sloshU a) (sloshV a))
      = fun p => -(2 * a * Real.sin p.2 * (Real.cos (p.1 / 2) + a * Real.cos p.2)) := by
    funext p
    rw [Line.dX_rho (du p) (dv p), xu, xv]
    unfold sloshU sloshV
    have h := Real.sin_sq_add_cos_sq (p.1 / 2)
    linear_combination (-(2 * a ^ 2 * Real.sin p.2 * Real.cos p.2)) * h
  have r2 : ∀ p, Line.dX (Line.dX (Line.rho (sloshU a) (sloshV a))) p
      = -(2 * a * Real.cos p.2 * (Real.cos (p.1 / 2) + a * Real.cos p.2)) + 2 * a ^ 2 * Real.sin p.2 ^ 2 := by
    intro p
    rw [r1]
    have t : HasFDerivAt (fun q : ℝ × ℝ => q.1 / 2) ((2 : ℝ)⁻¹ • ContinuousLinearMap.fst ℝ ℝ ℝ) p := by
      simpa [div_eq_inv_mul] using (hasFDerivAt_fst (𝕜 := ℝ) (p := p)).const_mul (2 : ℝ)⁻¹
    have h := ((((hasFDerivAt_snd (𝕜 := ℝ) (p := p)).sin).const_mul (2 * a)).mul
      (t.cos.add (((hasFDerivAt_snd (𝕜 := ℝ) (p := p)).cos).const_mul a))).neg
    unfold Line.dX
    rw [show (fun q : ℝ × ℝ => -(2 * a * Real.sin q.2 * (Real.cos (q.1 / 2) + a * Real.cos q.2)))
      = -((fun q : ℝ × ℝ => 2 * a * Real.sin q.2)
          * ((fun q : ℝ × ℝ => Real.cos (q.1 / 2)) + fun q : ℝ × ℝ => a * Real.cos q.2)) from rfl, h.fderiv]
    simp
    ring
  set z : ℝ → ℝ := fun t => -(Real.cos (t / 2)) / a with hz
  set w : ℝ → ℝ := fun t => Real.arccos (z t) with hw
  have z0 : z Real.pi = 0 := by simp [hz, Real.cos_pi_div_two]
  have dz : HasDerivAt z (1 / (2 * a)) Real.pi := by
    have h := ((((hasDerivAt_id Real.pi).div_const 2).cos).neg).div_const a
    refine h.congr_deriv ?_
    simp [Real.sin_pi_div_two]
    field_simp
  have near : ∀ᶠ t in 𝓝 Real.pi, |z t| < 1 := by
    have c := (continuous_abs.continuousAt.comp dz.continuousAt)
    refine c.eventually_lt_const ?_
    simp [z0]
  refine ⟨slosh_solves a, ⟨w, ?_, ?_, ?_⟩, ?_, ?_⟩
  · simp [hw, z0, Real.arccos_zero]
  · filter_upwards [near] with t ht
    obtain ⟨l, u⟩ := abs_lt.1 ht
    have cw : Real.cos (w t) = z t := Real.cos_arccos l.le u.le
    have zero : Real.cos (t / 2) + a * Real.cos (w t) = 0 := by
      rw [cw]
      simp only [hz]
      field_simp
      ring
    have sw : Real.sin (w t) ^ 2 = 1 - z t ^ 2 := by
      rw [Real.sin_sq, cw]
    have sp : 0 < Real.sin (w t) ^ 2 := by
      rw [sw]
      have := mul_pos (show 0 < 1 - z t by linarith) (show 0 < 1 + z t by linarith)
      nlinarith
    constructor
    · rw [r1]
      change -(2 * a * Real.sin (w t) * (Real.cos (t / 2) + a * Real.cos (w t))) = 0
      rw [zero, mul_zero, neg_zero]
    · rw [r2]
      change 0 < -(2 * a * Real.cos (w t) * (Real.cos (t / 2) + a * Real.cos (w t))) + 2 * a ^ 2 * Real.sin (w t) ^ 2
      rw [zero, mul_zero, neg_zero, zero_add]
      exact mul_pos (mul_pos two_pos (sq_pos_of_ne_zero ha)) sp
  · have h := (Real.hasDerivAt_arccos (x := z Real.pi) (by rw [z0]; norm_num) (by rw [z0]; norm_num)).comp
      Real.pi dz
    refine h.congr_deriv ?_
    rw [z0]
    simp
    ring
  · rw [xu, xv]
    unfold Line.rho sloshU sloshV
    simp [Real.cos_pi_div_two, Real.sin_pi_div_two]
  · intro h
    rw [div_eq_iff (mul_ne_zero two_ne_zero ha)] at h
    nlinarith [sq_nonneg a]

/-! ### The speed of a zero-flux wall is not that of a level set -/

open AimProofs.Basins

/-- Each basin of a maximum of `twoDensity` is a half space. -/
theorem basin_two_half_space {s : ℝ} (s2 : s ^ 2 = 1) {x : Select.Space} (hx : 0 < s * x 0) :
    x ∈ basin (Basins.gradient twoDensity) ![s, 0, 0] := by
  obtain ⟨p, cp, _, mem⟩ := exists_basin_critical contDiff_twoDensity two_decay two_count (x := x) (Real.exp_pos _)
  obtain ⟨γ, hγ, hl⟩ := mem
  set e := min (s * x 0) (1 / 2) with he
  have e0 : 0 < e := lt_min hx one_half_pos
  have e1 : e ≤ 1 / 2 := min_le_right _ _
  have keep : ∀ T, 0 ≤ T → e ≤ s * γ T 0 := by
    intro T hT
    have D : ∀ t, 0 ≤ t → HasDerivAt (fun r => -(s * γ r 0)) (-(s * Basins.gradient twoDensity (γ t) 0)) t :=
      fun t ht => ((hasDerivAt_pi.1 (hγ.2 t ht) 0).const_mul s).neg
    have := image_le_of_deriv_right_lt_deriv_boundary (f := fun r => -(s * γ r 0))
      (f' := fun t => -(s * Basins.gradient twoDensity (γ t) 0)) (a := 0) (b := T) (B := fun _ => -e) (B' := fun _ => 0)
      (fun t ht => (D t ht.1).continuousAt.continuousWithinAt) (fun t ht => (D t ht.1).hasDerivWithinAt)
      (by
        simp only [hγ.1]
        exact neg_le_neg (min_le_left _ _)) (fun t => hasDerivAt_const t _) (fun t _ on => by
        have v : s * γ t 0 = e := neg_inj.1 on
        have sq : γ t 0 ^ 2 = e ^ 2 := by
          rw [← v, mul_pow, s2, one_mul]
        have g : Basins.gradient twoDensity (γ t) 0 = twoDensity (γ t) * -(4 * γ t 0 * (γ t 0 ^ 2 - 1)) := by
          rw [gradient_two]
          simp
        have : s * Basins.gradient twoDensity (γ t) 0 = twoDensity (γ t) * (4 * e * (1 - e ^ 2)) := by
          rw [g, sq, ← v]
          ring
        rw [this, neg_lt_zero]
        have : e ^ 2 < 1 := by nlinarith
        exact mul_pos (Real.exp_pos _) (mul_pos (mul_pos (by norm_num) e0) (by linarith)))
      (right_mem_Icc.2 hT)
    exact neg_le_neg_iff.1 this
  have lim : Tendsto (fun t => s * γ t 0) atTop (𝓝 (s * p 0)) := (tendsto_pi_nhds.1 hl 0).const_mul s
  have pe : e ≤ s * p 0 := ge_of_tendsto lim ((eventually_ge_atTop 0).mono keep)
  have target : p = ![s, 0, 0] := by
    have s0 : s ≠ 0 := fun h => by rw [h] at s2; norm_num at s2
    rcases critical_two cp.1 with rfl | rfl | rfl
    · simp at pe
      linarith
    · have : s = 1 := by
        have : 0 < s * 1 := by simpa using e0.trans_le pe
        have h : (s - 1) * (s + 1) = 0 := by linear_combination s2
        rcases mul_eq_zero.1 h with c | c
        · linarith
        · linarith
      rw [this]
    · have : s = -1 := by
        have : 0 < s * -1 := by simpa using e0.trans_le pe
        have h : (s - 1) * (s + 1) = 0 := by linear_combination s2
        rcases mul_eq_zero.1 h with c | c
        · linarith
        · linarith
      rw [this]
  exact ⟨γ, hγ, target ▸ hl⟩

theorem basin_two_eq : basin (Basins.gradient twoDensity) ![1, 0, 0] = {x : Select.Space | 0 < x 0} := by
  have cV : ContDiff ℝ 1 (Basins.gradient twoDensity) := contDiff_gradient contDiff_twoDensity
  refine Subset.antisymm (fun x hx => ?_) fun x hx => basin_two_half_space (s := 1) (one_pow 2) (by simpa using hx)
  show 0 < x 0
  rcases lt_trichotomy (x 0) 0 with c | c | c
  · have other := basin_two_half_space (s := -1) neg_one_sq (x := x) (by simpa using c)
    have ne : (![1, 0, 0] : Select.Space) ≠ ![-1, 0, 0] := fun h => by
      have := congrFun h 0
      norm_num at this
    exact absurd other (disjoint_left.1 (basin_disjoint cV ne) hx)
  · obtain ⟨γ, hγ, hl⟩ := hx
    have orth : (Matrix.diagonal ![(-1 : ℝ), 1, 1])ᵀ * Matrix.diagonal ![(-1 : ℝ), 1, 1] = 1 := by
      rw [diagonal_transpose, diagonal_mul_diagonal, ← diagonal_one]
      congr 1
      funext i
      fin_cases i <;> norm_num
    have act : ∀ (y : Select.Space) (i : Fin 3),
        (Matrix.diagonal ![(-1 : ℝ), 1, 1] *ᵥ y) i = ![(-1 : ℝ), 1, 1] i * y i := fun y i => mulVec_diagonal _ _ _
    have keep : ∀ y : Select.Space, twoDensity (Matrix.diagonal ![(-1 : ℝ), 1, 1] *ᵥ y) = twoDensity y := by
      intro y
      unfold twoDensity twoQ
      rw [act, act, act]
      simp
    have comm : ∀ y : Select.Space, Basins.gradient twoDensity (Matrix.diagonal ![(-1 : ℝ), 1, 1] *ᵥ y + 0)
        = Matrix.diagonal ![(-1 : ℝ), 1, 1] *ᵥ Basins.gradient twoDensity y :=
      gradient_isometry orth (contDiff_twoDensity.differentiable two_ne_zero) fun y => by rw [add_zero, keep]
    have fixed : ∀ y : Select.Space, Matrix.diagonal ![(-1 : ℝ), 1, 1] *ᵥ y + 0 = y ↔ y 0 = 0 := by
      intro y
      rw [add_zero]
      constructor
      · intro h
        have := congrFun h 0
        rw [act] at this
        simp only [Matrix.cons_val_zero] at this
        linarith
      · intro h
        funext i
        rw [act]
        fin_cases i <;> simp [h]
    have zero : ∀ t, 0 ≤ t → γ t 0 = 0 := fun t ht => (fixed _).1 ((hγ.fixed_iff cV comm ht).2 ((fixed x).2 c))
    have lim : Tendsto (fun t => γ t 0) atTop (𝓝 ((![1, 0, 0] : Select.Space) 0)) := tendsto_pi_nhds.1 hl 0
    have lim0 : Tendsto (fun t => γ t 0) atTop (𝓝 0) :=
      tendsto_const_nhds.congr' ((eventually_ge_atTop 0).mono fun t ht => (zero t ht).symm)
    have := tendsto_nhds_unique lim lim0
    norm_num at this
  · exact c

/-- **The speed of a zero-flux wall is not the speed of a level set.** For `twoDensity` translated along the first
axis with speed `s`, the basin of the moving maximum is the half space `x₀ > t s`, whose frontier is the plane
`x₀ = t s`. At every point of that plane the time derivative of the density is zero, its derivative along the first
axis, the normal of the plane, is zero, and away from `x₁ = 0` its gradient is not zero: the quotient
`-∂_t ρ / |∇ρ|` is zero there, whatever `s`. -/
theorem zero_flux_wall_speed_is_not_level_set_speed (s : ℝ) :
    (∀ t, basin (Basins.gradient fun y => twoDensity (y - t • ![s, 0, 0])) (![1, 0, 0] + t • ![s, 0, 0])
        = {x : Select.Space | t * s < x 0}) ∧
      (∀ t, frontier (basin (Basins.gradient fun y => twoDensity (y - t • ![s, 0, 0])) (![1, 0, 0] + t • ![s, 0, 0]))
        = {x : Select.Space | x 0 = t * s}) ∧
      ∀ (t : ℝ) (x : Select.Space), x 0 = t * s →
        HasDerivAt (fun r => twoDensity (x - r • ![s, 0, 0])) 0 t ∧
          Basins.gradient (fun y => twoDensity (y - t • ![s, 0, 0])) x 0 = 0 ∧
            (x 1 ≠ 0 → Basins.gradient (fun y => twoDensity (y - t • ![s, 0, 0])) x ≠ 0) := by
  have half : ∀ t, basin (Basins.gradient fun y => twoDensity (y - t • ![s, 0, 0])) (![1, 0, 0] + t • ![s, 0, 0])
      = {x : Select.Space | t * s < x 0} := by
    intro t
    rw [BasinInt.basin_translate, basin_two_eq]
    ext x
    constructor
    · rintro ⟨y, hy, rfl⟩
      show t * s < (y + t • ![s, 0, 0] : Select.Space) 0
      have : 0 < y 0 := hy
      simp
      linarith
    · intro hx
      refine ⟨x - t • ![s, 0, 0], ?_, sub_add_cancel _ _⟩
      show 0 < (x - t • ![s, 0, 0] : Select.Space) 0
      have : t * s < x 0 := hx
      simp
      linarith
  refine ⟨half, fun t => ?_, ?_⟩
  · rw [half t, show {x : Select.Space | t * s < x 0} = (fun x : Select.Space => x 0) ⁻¹' Ioi (t * s) from rfl,
      ← (isOpenMap_eval (0 : Fin 3)).preimage_frontier_eq_frontier_preimage (continuous_apply 0), frontier_Ioi]
    rfl
  · intro t x hx
    have y0 : (x - t • ![s, 0, 0] : Select.Space) 0 = 0 := by simp [hx]
    have g0 : Basins.gradient twoDensity (x - t • ![s, 0, 0]) 0 = 0 := by
      rw [gradient_two]
      simp only [Pi.smul_apply, Matrix.cons_val_zero, smul_eq_mul, y0]
      ring
    refine ⟨?_, by rw [BasinInt.gradient_translate]; exact g0, ?_⟩
    · have e : (fun r : ℝ => twoDensity (x - r • ![s, 0, 0]))
          = fun r => Real.exp (-(((x 0 - r * s) ^ 2 - 1) ^ 2 + x 1 ^ 2 + x 2 ^ 2)) := by
        funext r
        simp [twoDensity, twoQ]
      have u : HasDerivAt (fun r : ℝ => x 0 - r * s) (-s) t := by
        have h := ((hasDerivAt_id t).mul_const s).const_sub (x 0)
        rwa [one_mul] at h
      have w := (((((u.pow 2).sub_const 1).pow 2).add_const (x 1 ^ 2)).add_const (x 2 ^ 2)).neg.exp
      have z : x 0 - t * s = 0 := by
        rw [hx]
        ring
      rw [e]
      refine w.congr_deriv ?_
      simp [z]
    · intro h1 hz
      rw [BasinInt.gradient_translate] at hz
      have y1 : (x - t • ![s, 0, 0] : Select.Space) 1 = x 1 := by simp
      have c1 : Basins.gradient twoDensity (x - t • ![s, 0, 0]) 1
          = Real.exp (-twoQ (x - t • ![s, 0, 0])) * -(2 * x 1) := by
        rw [gradient_two, ← y1]
        rfl
      have h := congrFun hz 1
      rw [c1, Pi.zero_apply] at h
      have : -(2 * x 1) = 0 := (mul_eq_zero.1 h).resolve_left (Real.exp_pos _).ne'
      exact h1 (by linarith)

/-! ### The rows of the first-order Dirac Lagrangian -/

variable {d s : Type*} [Fintype d] [Fintype s] [DecidableEq d]

/-- **The polymomentum pairing of the symmetrised first-order Dirac density is the boundary current** of
`DiracRegionalAction`: the derivative of the density in its derivative slots of direction `μ`, of the spinor and of its
adjoint, along the variation `η`. -/
theorem dirac_pairing_is_boundaryCurrent (γ0 : Matrix s s ℂ) (γ : d → Matrix s s ℂ) (A : d → ℝ) (q m : ℝ)
    (ψ η : (d → ℝ) → s → ℂ) (x : d → ℝ) (μ : d) :
    HasDerivAt (fun ε : ℝ => diracLagrangian γ A q m (ψ x)
        (Function.update (spinorPartial ψ x) μ (spinorPartial ψ x μ + (ε : ℂ) • η x)) (diracBar γ0 (ψ x))
        (Function.update (fun ν => diracBar γ0 (spinorPartial ψ x ν)) μ
          (diracBar γ0 (spinorPartial ψ x μ + (ε : ℂ) • η x))))
      (Action.boundaryCurrent γ0 γ ψ η μ x) 0 := by
  set D := Action.boundaryCurrent γ0 γ ψ η μ x with hD
  set L0 := diracLagrangian γ A q m (ψ x) (spinorPartial ψ x) (diracBar γ0 (ψ x))
    (fun ν => diracBar γ0 (spinorPartial ψ x ν)) with hL0
  have e : ∀ ε : ℝ, diracLagrangian γ A q m (ψ x)
      (Function.update (spinorPartial ψ x) μ (spinorPartial ψ x μ + (ε : ℂ) • η x)) (diracBar γ0 (ψ x))
      (Function.update (fun ν => diracBar γ0 (spinorPartial ψ x ν)) μ
        (diracBar γ0 (spinorPartial ψ x μ + (ε : ℂ) • η x))) = L0 + (ε : ℂ) * D := by
    intro ε
    have term : ∀ ν, diracBar γ0 (ψ x) ⬝ᵥ (γ ν *ᵥ
          Function.update (spinorPartial ψ x) μ (spinorPartial ψ x μ + (ε : ℂ) • η x) ν)
        - Function.update (fun ν => diracBar γ0 (spinorPartial ψ x ν)) μ
            (diracBar γ0 (spinorPartial ψ x μ + (ε : ℂ) • η x)) ν ⬝ᵥ (γ ν *ᵥ ψ x)
        = (diracBar γ0 (ψ x) ⬝ᵥ (γ ν *ᵥ spinorPartial ψ x ν)
            - diracBar γ0 (spinorPartial ψ x ν) ⬝ᵥ (γ ν *ᵥ ψ x))
          + if ν = μ then (ε : ℂ) * (diracBar γ0 (ψ x) ⬝ᵥ (γ μ *ᵥ η x) - diracBar γ0 (η x) ⬝ᵥ (γ μ *ᵥ ψ x))
            else 0 := by
      intro ν
      by_cases h : ν = μ
      · subst h
        rw [Function.update_self, Function.update_self, if_pos rfl, Action.diracBar_add_smul]
        simp only [mulVec_add, mulVec_smul, dotProduct_add, dotProduct_smul, add_dotProduct, smul_dotProduct,
          smul_eq_mul]
        ring
      · rw [Function.update_of_ne h, Function.update_of_ne h, if_neg h, add_zero]
    rw [hL0, hD]
    unfold diracLagrangian Action.boundaryCurrent
    rw [Finset.sum_congr rfl fun ν _ => term ν, Finset.sum_add_distrib, Finset.sum_ite_eq' Finset.univ μ]
    simp only [Finset.mem_univ, if_true]
    ring
  simp only [e]
  have h : HasDerivAt (fun ε : ℝ => (ε : ℂ)) 1 0 := by
    simpa using (hasDerivAt_id (0 : ℝ)).ofReal_comp
  simpa using (h.mul_const D).const_add L0

omit [Fintype d] [DecidableEq d] in
/-- **The amplitude row of the first-order Dirac density vanishes identically**: for a real multiple of the field as
variation, the boundary current is zero at every point, whether or not the field solves any equation. -/
theorem dirac_amplitude_row (γ0 : Matrix s s ℂ) (γ : d → Matrix s s ℂ) (ψ : (d → ℝ) → s → ℂ) (r : ℝ) (μ : d)
    (x : d → ℝ) : Action.boundaryCurrent γ0 γ ψ (fun y => (r : ℂ) • ψ y) μ x = 0 := by
  have b : diracBar γ0 ((r : ℂ) • ψ x) = (r : ℂ) • diracBar γ0 (ψ x) := by
    unfold diracBar
    rw [star_smul, smul_vecMul, Complex.star_def, conj_ofReal]
  unfold Action.boundaryCurrent
  rw [b, mulVec_smul, dotProduct_smul, smul_dotProduct, sub_self, mul_zero]

omit [DecidableEq d] in
/-- **The phase row is the Dirac current.** -/
theorem dirac_phase_row (γ0 : Matrix s s ℂ) (γ : d → Matrix s s ℂ) (ψ : (d → ℝ) → s → ℂ) (μ : d) (x : d → ℝ) :
    Action.boundaryCurrent γ0 γ ψ (fun y => (-I) • ψ y) μ x = diracCurrent γ0 γ ψ μ x := by
  rw [Action.boundaryCurrent_generator]
  unfold diracCurrent
  ring

/-- In the standard representation the time component of the Dirac current is `psi^dagger psi`. -/
theorem dirac_current_time_component (ψ : (Fin 4 → ℝ) → Fin 4 → ℂ) (x : Fin 4 → ℝ) :
    diracCurrent (Lorentz.gam 0) Lorentz.gam ψ 0 x = (DiracBoundary.frameDensity 1 ψ x : ℂ) := by
  unfold diracCurrent DiracBoundary.frameDensity
  simp only [← normSq_eq_norm_sq]
  simp [diracBar, Lorentz.gam, Matrix.mulVec, Matrix.vecMul, dotProduct, Fin.sum_univ_four, normSq_eq_conj_mul_self]
  ring

/-- **On a standing wave the Dirac current vanishes where the slope of `J⁰` does not.** For the standing wave of the
free Dirac equation with `E² = m² + p²`, `m ≠ 0`, `p > 0`: every space component of the current, the space part of the
phase row, is zero everywhere, so zero flux of the phase row puts no condition on a static wall; yet the derivative of
`J⁰ = psi^dagger psi` along the third axis is nonzero on the plane `x₃ = π/(4p)`. -/
theorem dirac_current_vanishes_where_density_slope_does_not {E p m : ℝ} (hE : E ^ 2 = m ^ 2 + p ^ 2) (hp : 0 < p) (hm : m ≠ 0) :
    (∀ (μ : Fin 4) (x : Fin 4 → ℝ), μ ≠ 0 →
        diracCurrent (Lorentz.gam 0) Lorentz.gam (DiracBoundary.standing E p m) μ x = 0) ∧
      (∀ x : Fin 4 → ℝ, diracCurrent (Lorentz.gam 0) Lorentz.gam (DiracBoundary.standing E p m) 0 x
        = (DiracBoundary.frameDensity 1 (DiracBoundary.standing E p m) x : ℂ)) ∧
      ∀ (t : ℝ) (y : Fin 3 → ℝ), y 2 = Real.pi / (4 * p) →
        partialD 2 (fun z => DiracBoundary.frameDensity 1 (DiracBoundary.standing E p m) (Fin.cons t z)) y ≠ 0 := by
  refine ⟨fun μ x hμ => ?_, fun x => ?_, fun t y hy => ?_⟩
  · unfold diracCurrent DiracBoundary.standing
    rw [DiracBoundary.bar_phase]
    generalize Real.cos (p * x 3) = C
    generalize Real.sin (p * x 3) = T
    fin_cases μ
    · exact absurd rfl hμ
    all_goals simp [diracBar, Lorentz.gam, Matrix.mulVec, Matrix.vecMul, dotProduct, Fin.sum_univ_four, conj_ofReal]
    ring
  · exact dirac_current_time_component _ x
  · have h := DiracBoundary.density_net_flux_zero_not_pointwise hE hp hm t ![0, 0, Real.pi / (4 * p)]
      ![0, 0, Real.pi / (4 * p) + Real.pi / p] (by simp) (by simp)
    exact h.2.2 y (Or.inl (by simpa using hy))

/-- **The scalar part of the product of two spacetime vectors is the contraction**: in the standard representation,
with `N = Σ N^μ γ_μ` and `Γ = Σ Γ^μ γ_μ` where `γ_μ = g_μμ γ^μ`, minus a quarter of the trace of `N Γ` is
`Σ_μ Γ^μ ν_μ` with `ν_μ = -g_μμ N^μ`. -/
theorem scalar_part_contraction (N Γ : Fin 4 → ℂ) :
    -(1 / 4) * ((∑ μ, N μ • (Lorentz.metric μ μ • Lorentz.gam μ))
        * (∑ ν, Γ ν • (Lorentz.metric ν ν • Lorentz.gam ν))).trace
      = ∑ μ, Γ μ * (-(Lorentz.metric μ μ) * N μ) := by
  simp [Matrix.trace, Fin.sum_univ_four, Lorentz.gam, Lorentz.metric]
  ring_nf
  rw [I_sq]
  ring

end AimProofs.Jet
