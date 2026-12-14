/- Copyright (C) 2026 Eric Brown -/
/-
Explicit examples: that the defects of projected dynamics are really there, and that the hypotheses of the marginal
laws can be met. Also the box form of the projected many-electron balance.
-/
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Gaussian.GaussianIntegral
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.Analysis.Normed.Operator.Prod
import AimProofs.ManyBodyProjected
import AimProofs.ManyBodyElectrons
import AimProofs.ManyBodyNoPair

open MeasureTheory Set Complex ComplexConjugate Matrix Finset Filter
open AimProofs.Open AimProofs.Indices
open scoped ComplexOrder Topology

namespace AimProofs.ManyBody

/-! ### The box form of the projected many-electron balance -/

/-- **Population of a box in a projected many-electron calculation**: it changes at the rate of the integrated source
minus the flux of the one-particle current. -/
theorem manyElectron_population_box {X σ : Type*} [Fintype X] [DecidableEq X] [Fintype σ] {c : ℝ} {m n : ℕ}
    {α : Fin (m + 1) → Matrix σ σ ℂ} {M : ℝ × (Fin (m + 1) → ℝ) → Matrix σ σ ℂ}
    {φ w : X → σ → ℝ × (Fin (m + 1) → ℝ) → ℂ} {K : Matrix X X ℂ} {Ψ : ℝ → (Fin (n + 2) → X) → ℂ}
    {W : Matrix (X × X) (X × X) ℂ} (hα : ∀ l, (α l).IsHermitian) (hM : ∀ p, (M p).IsHermitian) (hK : K.IsHermitian)
    (hW : W.IsHermitian) (hφ : ∀ p a, Differentiable ℝ (φ p a)) (hA : ∀ t, Antisym (Ψ t))
    (heq : ∀ t x, HasDerivAt (fun s => Ψ s x) (-I * manyH K W (n + 2) (Ψ t) x) t)
    (hρ : ContDiff ℝ 1 (pdens (fun p q z => rdm1 (Ψ z.1) p q) φ))
    (hj : ∀ l, ContDiff ℝ 1 (pcur c α (fun p q z => rdm1 (Ψ z.1) p q) φ l))
    (lo hi : Fin (m + 1) → ℝ) (hab : lo ≤ hi) (t : ℝ) :
    HasDerivAt (fun s => ∫ x in Icc lo hi, pdens (fun p q z => rdm1 (Ψ z.1) p q) φ (s, x))
      ((∫ x in Icc lo hi,
          (leakSrc (rdm1 (Ψ t)) (fun q a => φ q a (t, x))
              (resid c (1, 0) (fun l => (0, Pi.single l 1)) α (M (t, x)) φ w K (t, x))
            + nonlocalSrc (rdm1 (Ψ t)) (fun q a => φ q a (t, x)) (fun p a => w p a (t, x))
            + pairSrc (Matrix.of fun p q => pairTerm W (rdm2 (Ψ t)) p q) (fun q a => φ q a (t, x))))
        - boxFlux lo hi (fun l x => pcur c α (fun p q z => rdm1 (Ψ z.1) p q) φ l (t, x))) t := by
  refine source_balance_box _ (fun z => leakSrc (rdm1 (Ψ z.1)) (fun q a => φ q a z)
      (resid c (1, 0) (fun l => (0, Pi.single l 1)) α (M z) φ w K z)
    + nonlocalSrc (rdm1 (Ψ z.1)) (fun q a => φ q a z) (fun p a => w p a z)
    + pairSrc (Matrix.of fun p q => pairTerm W (rdm2 (Ψ z.1)) p q) (fun q a => φ q a z)) _ hρ hj lo hi hab t
    fun x _ => ?_
  exact manyElectron_balance (e := fun l => Pi.single l 1) (M := M (t, x)) t x hα (hM _) hK hW hφ (hA t) (heq t)

/-! ### Coulomb-Breit through the two-particle matrix, and the virial with pair terms -/

/-- The Coulomb-Breit operator on the pair of spinor indices of two electrons. -/
noncomputable def breitOnPairs {s : Type*} [Fintype s] [DecidableEq s] (α : Fin 3 → Matrix s s ℂ) (u g b : ℝ)
    (n : Fin 3 → ℝ) : Matrix (s × s) (s × s) ℂ :=
  (breitPair (N := 2) α 0 1 u g b n).submatrix (finTwoArrowEquiv s).symm (finTwoArrowEquiv s).symm

/-- **The two-body charge source for Coulomb, Gaunt or Breit interaction** through the two-particle matrix: what the
projected matrix `W` misses of the interaction at the point, with real kernel `u` and direction `n`. -/
theorem pairSrc_breit {X s Z : Type*} [Fintype X] [Fintype s] [DecidableEq s] [MeasurableSpace Z] (μ : Measure Z)
    {α : Fin 3 → Matrix s s ℂ} (hα : ∀ d, (α d).IsHermitian) (u : Z → Z → ℝ) (g b : ℝ) (n : Z → Z → Fin 3 → ℝ)
    {W Γ : Matrix (X × X) (X × X) ℂ} (hW : W.IsHermitian) (hΓ : Γ.IsHermitian) (φ : X → Z → s → ℂ) (x : Z) :
    pairSrc (Matrix.of fun p q => pairTerm W Γ p q) (fun q => φ q x)
      = -2 * (∑ q, ∑ r, ∑ s', ∑ t, Γ (s', t) (q, r)
          * (interactionAt μ (fun x y => breitOnPairs α (u x y) g b (n x y)) φ x q r s' t
            - ∑ p, ov (φ q x) (φ p x) * W (p, r) (s', t))).im :=
  pairSrc_interaction W Γ μ
    (fun x y => (isHermitian_breitPair hα (by decide) (u x y) g b (n x y)).submatrix _) hW hΓ φ x

/-- **Regional virial with pair interactions.** As `schroedinger_virial_box`, when the derivative of the potential
along each direction of the kept particle is a one-body term plus one pair term for each of the others: the force in
the virial is the one-body force on the density plus the pair force against the pair density. -/
theorem schroedinger_virial_box_pairs {m n : ℕ} {Z : Type*} [NormedAddCommGroup Z] [NormedSpace ℝ Z]
    [FiniteDimensional ℝ Z] [MeasureSpace Z] [BorelSpace Z] [SigmaFinite (volume : Measure Z)]
    [(volume : Measure (Fin (n + 1) → Z)).IsAddHaarMeasure] {σ β : Type*} [Fintype σ] [Fintype β]
    {e2 : β → Fin (n + 1) → Z} {V : (ℝ × (Fin (m + 1) → ℝ)) × (Fin (n + 1) → Z) → ℝ}
    {ψ : σ → (ℝ × (Fin (m + 1) → ℝ)) × (Fin (n + 1) → Z) → ℂ} (hψ : ∀ s, ContDiff ℝ 3 (ψ s))
    (hV : Differentiable ℝ V) (h : SchroedingerEq ((1, 0), 0) (dirs spaceDir e2) V ψ)
    (hg : ∀ k, DomC1 volume (cmom ψ (spaceDir k, 0)))
    (hs : ∀ k l, DomC1 volume (sstress (dirs spaceDir e2) ψ (spaceDir k, 0) l))
    (lo hi : Fin (m + 1) → ℝ) (hab : lo ≤ hi) (t : ℝ)
    (dv : Fin (m + 1) → (Fin (m + 1) → ℝ) → ℝ) (dw : Fin (m + 1) → (Fin (m + 1) → ℝ) → Z → ℝ)
    (split : ∀ k x y, D (spaceDir k, 0) V ((t, x), y) = dv k x + ∑ j, dw k x (y j))
    (symm : ∀ x (π : Equiv.Perm (Fin (n + 1))) y, cdens ψ ((t, x), y ∘ π) = cdens ψ ((t, x), y))
    (int : ∀ x, Integrable (fun y => cdens ψ ((t, x), y)))
    (intw : ∀ k x j, Integrable (fun y => cdens ψ ((t, x), y) * dw k x (y j))) :
    HasDerivAt (fun s => ∫ x in Icc lo hi, ∑ k, x k * marg volume (cmom ψ (spaceDir k, 0)) (s, x))
      ((∫ x in Icc lo hi, ∑ k, (x k * -(dv k x * marg volume (cdens ψ) (t, x)
              + ∫ z, dw k x z * pairDensity (fun y => cdens ψ ((t, x), y)) z)
          + -marg volume (sstress (dirs spaceDir e2) ψ (spaceDir k, 0) (Sum.inl k)) (t, x)))
        - boxFlux lo hi (fun i x => ∑ k, x k
          * -marg volume (sstress (dirs spaceDir e2) ψ (spaceDir k, 0) (Sum.inl i)) (t, x))) t := by
  refine (schroedinger_virial_box hψ hV h hg hs lo hi hab t).congr_deriv ?_
  congr 1
  refine setIntegral_congr_fun measurableSet_Icc fun x _ => sum_congr rfl fun k _ => ?_
  have e : ∫ y, cdens ψ ((t, x), y) * D (spaceDir k, 0) V ((t, x), y)
      = dv k x * marg volume (cdens ψ) (t, x) + ∫ z, dw k x z * pairDensity (fun y => cdens ψ ((t, x), y)) z := by
    simp only [split]
    rw [integral_pair_terms (fun y => cdens ψ ((t, x), y)) (symm x) (dv k x) (dw k x) (int x) (intw k x)]
    rfl
  rw [e]

/-! ### A finite basis does not conserve charge locally -/

/-- The Dirac matrices `α_k` in the standard representation. -/
def alphaD : Fin 3 → Matrix (Fin 4) (Fin 4) ℂ :=
  ![!![0, 0, 0, 1; 0, 0, 1, 0; 0, 1, 0, 0; 1, 0, 0, 0],
    !![0, 0, 0, -I; 0, 0, I, 0; 0, -I, 0, 0; I, 0, 0, 0],
    !![0, 0, 1, 0; 0, 0, 0, -1; 1, 0, 0, 0; 0, -1, 0, 0]]

/-- A Gaussian. -/
noncomputable def gauss3 (p : ℝ × (Fin 3 → ℝ)) : ℝ :=
  Real.exp (-(p.2 0 ^ 2 + p.2 1 ^ 2 + p.2 2 ^ 2))

/-- One real Gaussian spinor orbital, upper and lower spin-up components equal. -/
noncomputable def gaussOrb (_ : Unit) (a : Fin 4) (p : ℝ × (Fin 3 → ℝ)) : ℂ :=
  ![1, 0, 1, 0] a * (gauss3 p : ℂ)

theorem differentiable_gauss3 : Differentiable ℝ gauss3 := by
  unfold gauss3
  fun_prop

/-- The derivative of the Gaussian along `x₃`. -/
theorem D_gauss3 (p : ℝ × (Fin 3 → ℝ)) :
    D ((0, Pi.single 2 1) : ℝ × (Fin 3 → ℝ)) gauss3 p = -2 * p.2 2 * gauss3 p := by
  have line : HasDerivAt (fun s : ℝ => gauss3 (p + s • ((0, Pi.single 2 1) : ℝ × (Fin 3 → ℝ))))
      (-2 * p.2 2 * gauss3 p) 0 := by
    have e : (fun s : ℝ => gauss3 (p + s • ((0, Pi.single 2 1) : ℝ × (Fin 3 → ℝ))))
        = fun s => Real.exp (-(p.2 0 ^ 2 + p.2 1 ^ 2 + (p.2 2 + s) ^ 2)) := by
      funext s
      simp [gauss3, Pi.single_apply]
    rw [e]
    have h := (((((hasDerivAt_id (0 : ℝ)).const_add (p.2 2)).pow 2).const_add (p.2 0 ^ 2 + p.2 1 ^ 2)).neg).exp
    refine h.congr_deriv ?_
    simp [gauss3]
    ring
  have h : HasDerivAt (fun s : ℝ => gauss3 (p + s • ((0, Pi.single 2 1) : ℝ × (Fin 3 → ℝ))))
      (fderiv ℝ gauss3 p (0, Pi.single 2 1)) 0 := (differentiable_gauss3 p).hasFDerivAt.hasLineDerivAt _
  exact h.unique line

/-- **A finite basis does not conserve charge locally.** For one Gaussian orbital with coefficient `γ = 1` (the
solution of the one-orbital equation, where every commutator with a 1x1 matrix vanishes),
`∂_t ρ + div j = -8 c x₃ exp(-2 |x|²)`, not zero where `c x₃ ≠ 0`. The orbital is not normalised. -/
theorem finite_basis_defect (c : ℝ) (p : ℝ × (Fin 3 → ℝ)) :
    D ((1, 0) : ℝ × (Fin 3 → ℝ)) (pdens (fun _ _ _ => 1) gaussOrb) p
        + ∑ l, D ((0, Pi.single l 1) : ℝ × (Fin 3 → ℝ)) (pcur c alphaD (fun _ _ _ => 1) gaussOrb l) p
      = -8 * c * p.2 2 * gauss3 p ^ 2 := by
  have rho : pdens (fun _ _ _ => 1) gaussOrb = fun p => 2 * (gauss3 p * gauss3 p) := by
    funext q
    simp [pdens, ov, gaussOrb, Fin.sum_univ_four]
    ring
  have j0 : pcur c alphaD (fun _ _ _ => 1) gaussOrb 0 = fun _ => 0 := by
    funext q
    simp [pcur, bil, gaussOrb, alphaD, Fin.sum_univ_four]
  have j1 : pcur c alphaD (fun _ _ _ => 1) gaussOrb 1 = fun _ => 0 := by
    funext q
    simp [pcur, bil, gaussOrb, alphaD, Fin.sum_univ_four]
  have j2 : pcur c alphaD (fun _ _ _ => 1) gaussOrb 2 = fun p => (2 * c) * (gauss3 p * gauss3 p) := by
    funext q
    simp [pcur, bil, gaussOrb, alphaD, Fin.sum_univ_four]
    ring
  have dg := differentiable_gauss3 p
  have sq : ∀ v : ℝ × (Fin 3 → ℝ), ∀ k : ℝ, D v (fun q => k * (gauss3 q * gauss3 q)) p
      = k * (2 * gauss3 p * D v gauss3 p) := by
    intro v k
    rw [D_const_mul v k (dg.fun_mul dg), D_mul v dg dg]
    ring
  have t : D ((1, 0) : ℝ × (Fin 3 → ℝ)) gauss3 p = 0 := by
    have line : HasDerivAt (fun s : ℝ => gauss3 (p + s • ((1, 0) : ℝ × (Fin 3 → ℝ)))) 0 0 := by
      have e : (fun s : ℝ => gauss3 (p + s • ((1, 0) : ℝ × (Fin 3 → ℝ)))) = fun _ => gauss3 p := by
        funext s
        simp [gauss3]
      rw [e]
      exact hasDerivAt_const _ _
    have h : HasDerivAt (fun s : ℝ => gauss3 (p + s • ((1, 0) : ℝ × (Fin 3 → ℝ))))
        (fderiv ℝ gauss3 p (1, 0)) 0 := dg.hasFDerivAt.hasLineDerivAt _
    exact h.unique line
  rw [Fin.sum_univ_three, rho, j0, j1, j2, sq, sq, D_const, D_const, t, D_gauss3]
  ring

/-! ### The positive-energy projector itself does not conserve charge locally -/

variable {m : Type*} [Fintype m] [DecidableEq m]

/-- An eigenvector of positive eigenvalue is kept by the positive projector. -/
theorem posProj_eigen_pos {F : Matrix m m ℂ} (hF : F.IsHermitian) {v : m → ℂ} {k : ℝ} (hk : 0 < k)
    (h : F *ᵥ v = (k : ℂ) • v) : posProj F *ᵥ v = v := by
  set u := v - posProj F *ᵥ v with hu
  have fu : F *ᵥ u = (k : ℂ) • u := by
    rw [hu, mulVec_sub, mulVec_mulVec, ← (commute_posProj F).eq, ← mulVec_mulVec, h, mulVec_smul, smul_sub]
  have pu : posProj F *ᵥ u = 0 := by
    rw [hu, mulVec_sub, mulVec_mulVec, posProj_idem, sub_self]
  by_contra c
  have u0 : u ≠ 0 := fun z => c (sub_eq_zero.1 z).symm
  have a := qform_nonpos_on_ker hF pu
  unfold qform at a
  rw [fu, dotProduct_smul, smul_eq_mul, re_ofReal_mul] at a
  exact absurd (mul_pos hk (re_dot_self_pos u0)) (not_lt.2 a)

/-- An eigenvector of negative eigenvalue is removed. -/
theorem posProj_eigen_neg {F : Matrix m m ℂ} (hF : F.IsHermitian) {v : m → ℂ} {k : ℝ} (hk : k < 0)
    (h : F *ᵥ v = (k : ℂ) • v) : posProj F *ᵥ v = 0 := by
  set u := posProj F *ᵥ v with hu
  have fu : F *ᵥ u = (k : ℂ) • u := by
    rw [hu, mulVec_mulVec, ← (commute_posProj F).eq, ← mulVec_mulVec, h, mulVec_smul]
  have pu : posProj F *ᵥ u = u := by
    rw [hu, mulVec_mulVec, posProj_idem]
  by_contra u0
  have a := qform_pos_on_range hF pu u0
  unfold qform at a
  rw [fu, dotProduct_smul, smul_eq_mul, re_ofReal_mul] at a
  exact absurd (mul_neg_of_neg_of_pos hk (re_dot_self_pos u0)) (not_lt.2 a.le)

/-- `σ_x`. -/
def sigmaX : Matrix (Fin 2) (Fin 2) ℂ :=
  !![0, 1; 1, 0]

/-- The positive projector of the massless one-dimensional Dirac symbol `k σ_x` on the spinor `(1, 1)`. -/
theorem posProj_massless (k : ℝ) :
    (0 < k → posProj ((k : ℂ) • sigmaX) *ᵥ ![1, 1] = ![1, 1])
      ∧ (k < 0 → posProj ((k : ℂ) • sigmaX) *ᵥ ![1, 1] = 0) := by
  have hF : ((k : ℂ) • sigmaX).IsHermitian := by
    refine Matrix.IsHermitian.ext fun i j => ?_
    fin_cases i <;> fin_cases j <;> simp [sigmaX]
  have e : ((k : ℂ) • sigmaX) *ᵥ ![1, 1] = (k : ℂ) • ![1, 1] := by
    funext i
    fin_cases i <;> simp [sigmaX, mulVec, dotProduct]
  exact ⟨fun h => posProj_eigen_pos hF h e, fun h => posProj_eigen_neg hF h e⟩

/-- The plane wave `(1, 1) exp(i k x)`. -/
noncomputable def wave (k x : ℝ) : Fin 2 → ℂ :=
  fun _ => Complex.exp (I * k * x)

theorem deriv_wave (k x : ℝ) (a : Fin 2) : HasDerivAt (fun y => wave k y a) (I * k * wave k x a) x := by
  have h : HasDerivAt (fun y : ℝ => I * k * (y : ℂ)) (I * k) x := by
    simpa using (hasDerivAt_id x).ofReal_comp.const_mul (I * k)
  refine h.cexp.congr_deriv ?_
  unfold wave
  ring

/-- Each plane wave is an eigenfunction of `h = -i σ_x ∂_x` with energy `k`. -/
theorem wave_eigen (k x : ℝ) (a : Fin 2) :
    -I * ∑ b, sigmaX a b * deriv (fun y => wave k y b) x = k * wave k x a := by
  simp only [(deriv_wave k x _).deriv]
  have : ∀ b, wave k x b = wave k x a := fun _ => rfl
  simp only [this]
  have s : ∑ b, sigmaX a b = 1 := by
    fin_cases a <;> simp [sigmaX]
  rw [← sum_mul, s, one_mul]
  linear_combination (-(k : ℂ) * wave k x a) * I_mul_I

/-- The potential `2 cos 2x` carries the wave of momentum 1 into momenta 3 and -1: the first has positive energy,
the second negative. -/
theorem potential_splits (x : ℝ) (a : Fin 2) :
    (2 * Real.cos (2 * x) : ℝ) * wave 1 x a = wave 3 x a + wave (-1) x a := by
  unfold wave
  push_cast
  rw [Complex.cos]
  have a1 : Complex.exp (I * 3 * x) = Complex.exp (2 * x * I) * Complex.exp (I * 1 * x) := by
    rw [← Complex.exp_add]; ring_nf
  have a2 : Complex.exp (I * -1 * x) = Complex.exp (-(2 * x) * I) * Complex.exp (I * 1 * x) := by
    rw [← Complex.exp_add]; ring_nf
  rw [a1, a2]
  ring

/-- The balance with the projected rate written out as `-i (ψ + wave 3)`: `∂_t ρ + ∂_x j = 4 sin 2x`; with the
unprojected rate it vanishes. -/
theorem massless_rate_balance (x : ℝ) :
    2 * (ov (wave 1 x) (fun a => -I * (wave 1 x a + wave 3 x a))).re
        + deriv (fun y => (bil sigmaX (wave 1 y) (wave 1 y)).re) x = 4 * Real.sin (2 * x)
      ∧ 2 * (ov (wave 1 x) (fun a => -I * (wave 1 x a + (2 * Real.cos (2 * x) : ℝ) * wave 1 x a))).re
        + deriv (fun y => (bil sigmaX (wave 1 y) (wave 1 y)).re) x = 0 := by
  have unit : ∀ y : ℝ, conj (Complex.exp (I * y)) * Complex.exp (I * y) = 1 := by
    intro y
    rw [← Complex.exp_conj, ← Complex.exp_add, map_mul, conj_I, conj_ofReal, neg_mul, neg_add_cancel, Complex.exp_zero]
  have one : ∀ y a, conj (wave 1 y a) * wave 1 y a = 1 := by
    intro y a
    simpa [wave] using unit y
  have three : ∀ a, conj (wave 1 x a) * wave 3 x a = Complex.exp ((2 * x : ℝ) * I) := by
    intro a
    have a1 : wave 3 x a = Complex.exp ((2 * x : ℝ) * I) * wave 1 x a := by
      unfold wave
      rw [← Complex.exp_add]
      push_cast
      ring_nf
    rw [a1, mul_left_comm, one, mul_one]
  have j : (fun y => (bil sigmaX (wave 1 y) (wave 1 y)).re) = fun _ => 2 := by
    funext y
    have s : bil sigmaX (wave 1 y) (wave 1 y)
        = conj (wave 1 y 0) * wave 1 y 1 + conj (wave 1 y 1) * wave 1 y 0 := by
      simp [bil, sigmaX, Fin.sum_univ_two]
    rw [s, show wave 1 y 1 = wave 1 y 0 from rfl, one]
    norm_num
  rw [j, deriv_const, add_zero, add_zero]
  constructor
  · have e : ov (wave 1 x) (fun a => -I * (wave 1 x a + wave 3 x a))
        = -I * (2 + 2 * Complex.exp ((2 * x : ℝ) * I)) := by
      unfold ov
      simp only [mul_left_comm (conj _), mul_add, one, three, Fin.sum_univ_two]
      ring
    rw [e]
    simp only [mul_re, neg_re, I_re, neg_zero, zero_mul, neg_im, I_im, add_im, mul_im, exp_ofReal_mul_I_im,
      exp_ofReal_mul_I_re]
    norm_num
    ring
  · have e : ov (wave 1 x) (fun a => -I * (wave 1 x a + (2 * Real.cos (2 * x) : ℝ) * wave 1 x a))
        = -I * ((2 + 4 * Real.cos (2 * x) : ℝ)) := by
      unfold ov
      simp only [mul_left_comm (conj _), mul_add, one, Fin.sum_univ_two, mul_one]
      push_cast
      ring
    rw [e]
    simp [mul_re, -Complex.ofReal_add, -Complex.ofReal_mul, -Complex.ofReal_cos]

/-- **The free-particle positive-energy projector breaks local charge conservation.** Massless one-dimensional Dirac
operator, the positive-energy plane wave of momentum 1, an external potential `2 cos 2x` that is not part of the
operator defining the projector, and the positive projector `posProj (k σ_x)` applied to each plane-wave component of
`Vψ` (momenta 3 and -1); no basis is truncated. With the projector of `h + V` itself, the default of register C2, this
one-body leak would be absent (`leak_from_rest`). Then
`∂_t ρ + ∂_x j = 4 sin 2x`. Plane waves are not normalisable on the line, and the projector on functions is taken to
act component by component on plane waves; it is not constructed as an operator on a Hilbert space. -/
theorem no_pair_defect (x : ℝ) :
    2 * (ov (wave 1 x) (fun a => -I * (wave 1 x a
          + ((posProj (((3 : ℝ) : ℂ) • sigmaX) *ᵥ ![1, 1]) a * Complex.exp (I * ((3 : ℝ) : ℂ) * x)
            + (posProj (((-1 : ℝ) : ℂ) • sigmaX) *ᵥ ![1, 1]) a * Complex.exp (I * ((-1 : ℝ) : ℂ) * x))))).re
        + deriv (fun y => (bil sigmaX (wave 1 y) (wave 1 y)).re) x = 4 * Real.sin (2 * x) := by
  rw [(posProj_massless 3).1 (by norm_num), (posProj_massless (-1)).2 (by norm_num)]
  have e : (fun a : Fin 2 => -I * (wave 1 x a + ((![1, 1] : Fin 2 → ℂ) a * Complex.exp (I * ((3 : ℝ) : ℂ) * x)
        + (0 : Fin 2 → ℂ) a * Complex.exp (I * ((-1 : ℝ) : ℂ) * x))))
      = fun a => -I * (wave 1 x a + wave 3 x a) := by
    funext a
    have one : (![1, 1] : Fin 2 → ℂ) a = 1 := by fin_cases a <;> rfl
    rw [one, one_mul, Pi.zero_apply, zero_mul, add_zero]
    rfl
  rw [e]
  exact (massless_rate_balance x).1

/-! ### A nonzero projection correction in finite dimensions -/

/-- For `F = diag(1, -1)`, `Q = posProj F`, a coupling of the two levels and the observable `σ_x`, the correction of
`projected_rate` is not zero: the constant state `(1, 0)` solves the projected equation, while the unprojected
expression `i ψ†[H, O]ψ` equals `2`. -/
theorem projected_correction_nonzero :
    let F : Matrix (Fin 2) (Fin 2) ℂ := !![1, 0; 0, -1]
    let H : Matrix (Fin 2) (Fin 2) ℂ := !![0, -I; I, 0]
    let ψ : Fin 2 → ℂ := ![1, 0]
    posProj F *ᵥ ψ = ψ ∧ (posProj F * H * posProj F) *ᵥ ψ = 0
      ∧ I * expect (H * sigmaX - sigmaX * H) ψ = 2
      ∧ (star (sigmaX *ᵥ ψ) ⬝ᵥ ((1 - posProj F) *ᵥ (H *ᵥ ψ))).im = 1 := by
  intro F H ψ
  have hF : F.IsHermitian := by
    refine Matrix.IsHermitian.ext fun i j => ?_
    fin_cases i <;> fin_cases j <;> simp [F]
  have up : posProj F *ᵥ ψ = ψ := by
    refine posProj_eigen_pos hF one_pos ?_
    funext i
    fin_cases i <;> simp [F, ψ, mulVec, dotProduct]
  have down : posProj F *ᵥ ![0, 1] = 0 := by
    refine posProj_eigen_neg hF (k := -1) (by norm_num) ?_
    funext i
    fin_cases i <;> simp [F, mulVec, dotProduct]
  have hψ : H *ᵥ ψ = I • ![0, 1] := by
    funext i
    fin_cases i <;> simp [H, ψ, mulVec, dotProduct]
  have gone : posProj F *ᵥ (H *ᵥ ψ) = 0 := by
    rw [hψ, mulVec_smul, down, smul_zero]
  refine ⟨up, ?_, ?_, ?_⟩
  · rw [← mulVec_mulVec, ← mulVec_mulVec, up, gone]
  · have c : H * sigmaX - sigmaX * H = !![-(2 * I), 0; 0, 2 * I] := by
      refine Matrix.ext fun i j => ?_
      fin_cases i <;> fin_cases j <;> simp [H, sigmaX, Matrix.mul_apply, Fin.sum_univ_two] <;> ring
    rw [c]
    simp [expect, ψ, mulVec, dotProduct, Fin.sum_univ_two]
    linear_combination (-2 : ℂ) * I_mul_I
  · have o : sigmaX *ᵥ ψ = ![0, 1] := by
      funext i
      fin_cases i <;> simp [sigmaX, ψ, mulVec, dotProduct]
    rw [sub_mulVec, one_mulVec, gone, sub_zero, o, hψ]
    simp [dotProduct, Fin.sum_univ_two]

/-! ### The two-body defect on a lattice -/

/-- On a finite set of points, orbitals that form a complete set are closed under any interaction that multiplies:
the hypothesis `closed` of `pairSrc_eq_zero_of_closed`. -/
theorem lattice_closed {X Z : Type*} [Fintype X] [Fintype Z] [DecidableEq Z] (e : X → Z → ℂ) (w : Z → Z → ℂ)
    (complete : ∀ x z, ∑ p, e p x * conj (e p z) = if x = z then 1 else 0) (q r s t : X) (x : Z) :
    conj (e q x) * e s x * (∑ y, conj (e r y) * w x y * e t y)
      = ∑ p, conj (e q x) * e p x * (∑ z, ∑ y, conj (e p z) * conj (e r y) * w z y * e s z * e t y) := by
  have k : ∑ p, e p x * (∑ z, ∑ y, conj (e p z) * conj (e r y) * w z y * e s z * e t y)
      = e s x * ∑ y, conj (e r y) * w x y * e t y := by
    have a : ∑ p, e p x * (∑ z, ∑ y, conj (e p z) * conj (e r y) * w z y * e s z * e t y)
        = ∑ z, (∑ p, e p x * conj (e p z)) * (e s z * ∑ y, conj (e r y) * w z y * e t y) := by
      simp only [mul_sum, sum_mul]
      rw [sum_comm]
      refine sum_congr rfl fun z _ => ?_
      rw [sum_comm]
      exact sum_congr rfl fun p _ => sum_congr rfl fun y _ => by ring
    rw [a]
    simp only [complete, ite_mul, one_mul, zero_mul, sum_ite_eq, Finset.mem_univ, if_true]
  rw [mul_assoc, ← k, mul_sum]
  exact sum_congr rfl fun p _ => by ring

/-- Three orthonormal orbitals on four points. -/
noncomputable def latOrb : Fin 3 → Fin 4 → ℂ :=
  ![![1, 0, 0, 0], ![0, 2 / 3, 1 / 3, 2 / 3], ![0, 1 / 3, 2 / 3, -2 / 3]]

/-- A multiplication interaction between the first two points. -/
def latW (z y : Fin 4) : ℂ :=
  if (z = 0 ∧ y = 1) ∨ (z = 1 ∧ y = 0) then 1 else 0

/-- Its matrix between the three orbitals (the projected interaction). -/
noncomputable def latMat : Matrix (Fin 3 × Fin 3) (Fin 3 × Fin 3) ℂ :=
  Matrix.of fun a b => ∑ z, ∑ y, conj (latOrb a.1 z) * conj (latOrb a.2 y) * latW z y * latOrb b.1 z * latOrb b.2 y

/-- A two-electron state: `(|01> + i |02>) / √2`, antisymmetrised. -/
noncomputable def latState (x : Fin 2 → Fin 3) : ℂ :=
  !![0, 1 / 2, I / 2; -(1 / 2), 0, 0; -(I / 2), 0, 0] (x 0) (x 1)

theorem latState_antisym : Antisym latState := by
  intro i j hij x
  have s : ∀ a b : Fin 3, !![0, 1 / 2, I / 2; -(1 / 2), 0, 0; -(I / 2), 0, 0] b a
      = -!![0, 1 / 2, I / 2; -(1 / 2), 0, 0; -(I / 2), 0, 0] a b := by
    intro a b
    fin_cases a <;> fin_cases b <;> simp
  unfold latState
  fin_cases i <;> fin_cases j
  · exact absurd rfl hij
  · simpa using s (x 0) (x 1)
  · simpa [Equiv.swap_comm] using s (x 0) (x 1)
  · exact absurd rfl hij

theorem latOrb_orthonormal (p q : Fin 3) : ∑ z, conj (latOrb p z) * latOrb q z = if p = q then 1 else 0 := by
  fin_cases p <;> fin_cases q <;> simp [latOrb, Fin.sum_univ_four, map_ofNat] <;> norm_num

theorem latMat_isHermitian : latMat.IsHermitian := by
  refine Matrix.IsHermitian.ext fun a b => ?_
  simp only [latMat, of_apply, star_sum]
  refine sum_congr rfl fun z _ => sum_congr rfl fun y _ => ?_
  have w : conj (latW z y) = latW z y := by
    unfold latW; split_ifs <;> simp
  simp only [RCLike.star_def, map_mul, conj_conj, w]
  ring

theorem latMat_eq (a b : Fin 3 × Fin 3) :
    latMat a b = (![1, 0, 0] a.1 * ![0, 2 / 3, 1 / 3] a.2) * (![1, 0, 0] b.1 * ![0, 2 / 3, 1 / 3] b.2)
      + (![0, 2 / 3, 1 / 3] a.1 * ![1, 0, 0] a.2) * (![0, 2 / 3, 1 / 3] b.1 * ![1, 0, 0] b.2) := by
  have u : ∀ p : Fin 3, latOrb p 0 = ![1, 0, 0] p := by
    intro p; fin_cases p <;> simp [latOrb]
  have v : ∀ p : Fin 3, latOrb p 1 = ![0, 2 / 3, 1 / 3] p := by
    intro p; fin_cases p <;> simp [latOrb]
  have cu : ∀ p : Fin 3, conj (![(1 : ℂ), 0, 0] p) = ![1, 0, 0] p := by
    intro p; fin_cases p <;> simp
  have cv : ∀ p : Fin 3, conj (![(0 : ℂ), 2 / 3, 1 / 3] p) = ![0, 2 / 3, 1 / 3] p := by
    intro p; fin_cases p <;> simp [map_ofNat]
  have s : latMat a b = conj (latOrb a.1 0) * conj (latOrb a.2 1) * latOrb b.1 0 * latOrb b.2 1
      + conj (latOrb a.1 1) * conj (latOrb a.2 0) * latOrb b.1 1 * latOrb b.2 0 := by
    simp [latMat, latW, Fin.sum_univ_four]
  rw [s]
  simp only [u, v, cu, cv]
  ring

theorem latRdm2 (a b : Fin 3 × Fin 3) :
    rdm2 (n := 0) latState a b = 2 * (!![0, 1 / 2, I / 2; -(1 / 2), 0, 0; -(I / 2), 0, 0] a.1 a.2
      * conj (!![0, 1 / 2, I / 2; -(1 / 2), 0, 0; -(I / 2), 0, 0] b.1 b.2)) := by
  simp only [rdm2, of_apply, latState, Fin.cons_zero, Fin.cons_one, Finset.univ_unique, sum_singleton]
  norm_num

/-- **The two-body source of a truncated orbital set is not zero**: for the three orbitals, the interaction `latW`
and the state `latState`, the two-body source at the third point is `-4/27`. -/
theorem lattice_pair_defect :
    pairSrc (Matrix.of fun p q => pairTerm latMat (rdm2 (n := 0) latState) p q) (fun q (_ : Unit) => latOrb q 2)
      = -4 / 27 := by
  have o : ∀ p q : Fin 3, ov (fun _ : Unit => latOrb q 2) (fun _ => latOrb p 2)
      = ![0, 1 / 3, 2 / 3] q * ![0, 1 / 3, 2 / 3] p := by
    intro p q
    have v : ∀ p : Fin 3, latOrb p 2 = ![0, 1 / 3, 2 / 3] p := by
      intro p; fin_cases p <;> simp [latOrb]
    have c : conj (![(0 : ℂ), 1 / 3, 2 / 3] q) = ![0, 1 / 3, 2 / 3] q := by
      fin_cases q <;> simp [map_ofNat]
    unfold ov
    simp only [v, Finset.univ_unique, sum_singleton, c]
  have e : ∑ p : Fin 3, ∑ q : Fin 3, pairTerm latMat (rdm2 (n := 0) latState) p q
      * (![0, 1 / 3, 2 / 3] q * ![0, 1 / 3, 2 / 3] p) = -(4 / 27) * I := by
    simp only [pairTerm, latMat_eq, latRdm2, Fin.sum_univ_three]
    simp [map_ofNat]
    ring_nf
  unfold pairSrc
  simp only [of_apply, o]
  rw [e]
  have : -I * (-(4 / 27) * I) = ((-4 / 27 : ℝ) : ℂ) := by
    push_cast
    linear_combination (4 / 27 : ℂ) * I_mul_I
  rw [this, ofReal_re]

/-! ### The marginal laws can be met -/

/-- A field that factorises is dominated if the factor in the removed coordinate and its derivative are integrable. -/
theorem domC1_mul {Q : Type*} [NormedAddCommGroup Q] [NormedSpace ℝ Q] [FiniteDimensional ℝ Q] (a : Q → ℝ)
    (b : ℝ → ℝ) (ha : ContDiff ℝ 1 a) (hb : ContDiff ℝ 1 b) (ib : Integrable b) (ib' : Integrable (deriv b)) :
    DomC1 volume (fun p : Q × ℝ => a p.1 * b p.2) := by
  refine ⟨(ha.comp contDiff_fst).mul (hb.comp contDiff_snd), fun q => ?_⟩
  have hB := isCompact_closedBall q 1
  obtain ⟨M, hM⟩ := hB.exists_bound_of_continuousOn ha.continuous.continuousOn
  obtain ⟨N, hN⟩ := hB.exists_bound_of_continuousOn (ha.continuous_fderiv one_ne_zero).continuousOn
  set C := max (max M N) 0 with hC
  refine ⟨Metric.ball q 1, Metric.ball_mem_nhds q one_pos, fun y => (2 * C) * ‖b y‖ + C * ‖deriv b y‖,
    (ib.norm.const_mul _).add (ib'.norm.const_mul _), fun q' hq' y => ?_⟩
  have m := Metric.ball_subset_closedBall hq'
  have A : ‖a q'‖ ≤ C := (hM _ m).trans ((le_max_left M N).trans (le_max_left _ _))
  have A' : ‖fderiv ℝ a q'‖ ≤ C := (hN _ m).trans ((le_max_right M N).trans (le_max_left _ _))
  have C0 : 0 ≤ C := le_max_right _ _
  have h1 : HasFDerivAt (fun p : Q × ℝ => a p.1) ((fderiv ℝ a q').comp (ContinuousLinearMap.fst ℝ Q ℝ)) (q', y) :=
    ((ha.differentiable one_ne_zero) q').hasFDerivAt.comp (q', y) hasFDerivAt_fst
  have h2 : HasFDerivAt (fun p : Q × ℝ => b p.2)
      ((ContinuousLinearMap.toSpanSingleton ℝ (deriv b y)).comp (ContinuousLinearMap.snd ℝ Q ℝ)) (q', y) :=
    ((hb.differentiable one_ne_zero) y).hasDerivAt.hasFDerivAt.comp (q', y) hasFDerivAt_snd
  have h := h1.mul h2
  have e : fderiv ℝ (fun p : Q × ℝ => a p.1 * b p.2) (q', y) = _ := h.fderiv
  constructor
  · rw [norm_mul]
    have := mul_le_mul_of_nonneg_right A (norm_nonneg (b y))
    nlinarith [norm_nonneg (b y), norm_nonneg (deriv b y), mul_nonneg C0 (norm_nonneg (b y)),
      mul_nonneg C0 (norm_nonneg (deriv b y))]
  · rw [e]
    refine (norm_add_le _ _).trans ?_
    rw [norm_smul, norm_smul]
    have f : ‖(ContinuousLinearMap.toSpanSingleton ℝ (deriv b y)).comp (ContinuousLinearMap.snd ℝ Q ℝ)‖
        ≤ ‖deriv b y‖ := by
      refine (ContinuousLinearMap.opNorm_comp_le _ _).trans ?_
      rw [ContinuousLinearMap.norm_toSpanSingleton]
      exact mul_le_of_le_one_right (norm_nonneg _) (ContinuousLinearMap.norm_snd_le ℝ Q ℝ)
    have g : ‖(fderiv ℝ a q').comp (ContinuousLinearMap.fst ℝ Q ℝ)‖ ≤ C := by
      refine (ContinuousLinearMap.opNorm_comp_le _ _).trans ?_
      exact (mul_le_of_le_one_right (norm_nonneg _) (ContinuousLinearMap.norm_fst_le ℝ Q ℝ)).trans A'
    have p1 := mul_le_mul A f (norm_nonneg _) C0
    have p2 := mul_le_mul_of_nonneg_left g (norm_nonneg (b y))
    nlinarith [mul_nonneg C0 (norm_nonneg (b y))]

/-- A Gaussian in the removed coordinate, times any continuously differentiable factor in the kept ones, meets the
domination condition. -/
theorem domC1_gaussian {Q : Type*} [NormedAddCommGroup Q] [NormedSpace ℝ Q] [FiniteDimensional ℝ Q] (a : Q → ℝ)
    (ha : ContDiff ℝ 1 a) : DomC1 volume (fun p : Q × ℝ => a p.1 * Real.exp (-1 * p.2 ^ 2)) := by
  refine domC1_mul a (fun y => Real.exp (-1 * y ^ 2)) ha (by fun_prop) (integrable_exp_neg_mul_sq one_pos) ?_
  have e : deriv (fun y : ℝ => Real.exp (-1 * y ^ 2)) = fun y => -2 * (y * Real.exp (-1 * y ^ 2)) := by
    funext y
    have h := (((hasDerivAt_id y).pow 2).const_mul (-1 : ℝ)).exp
    refine (h.congr_deriv ?_).deriv
    simp
    ring
  rw [e]
  exact (integrable_mul_exp_neg_mul_sq one_pos).const_mul _

/-- A moving wave of one particle times a fixed bump of another solves a first-order equation with Hermitian
matrices, and meets all hypotheses of the one-particle continuity law. -/
theorem dirac_marginal_instance (f g : ℝ → ℝ) (hf : ContDiff ℝ 2 f) (hg : ContDiff ℝ 2 g) (hc : HasCompactSupport g)
    (q : ℝ × ℝ) :
    D ((1, 0) : ℝ × ℝ) (marg volume (fun p : (ℝ × ℝ) × ℝ => (f (p.1.2 - p.1.1) * g p.2) ^ 2)) q
      + D ((0, 1) : ℝ × ℝ) (marg volume (fun p : (ℝ × ℝ) × ℝ => (f (p.1.2 - p.1.1) * g p.2) ^ 2)) q = 0 := by
  set R : (ℝ × ℝ) × ℝ → ℝ := fun p => (f (p.1.2 - p.1.1) * g p.2) ^ 2 with hR
  set Ψ : Unit → (ℝ × ℝ) × ℝ → ℂ := fun _ p => ((f (p.1.2 - p.1.1) * g p.2 : ℝ) : ℂ) with hΨ
  set a : Unit ⊕ Unit → Matrix Unit Unit ℂ := Sum.elim (fun _ => 1) (fun _ => 0) with ha
  have cu : ContDiff ℝ 2 (fun p : (ℝ × ℝ) × ℝ => f (p.1.2 - p.1.1) * g p.2) :=
    (hf.comp ((contDiff_snd.comp contDiff_fst).sub (contDiff_fst.comp contDiff_fst))).mul (hg.comp contDiff_snd)
  have dΨ : ∀ s, Differentiable ℝ (Ψ s) := fun _ =>
    ofRealCLM.differentiable.comp (cu.differentiable two_ne_zero)
  have ρ : cdens Ψ = R := by
    funext p
    simp only [cdens, hΨ, hR, Finset.univ_unique, sum_singleton, conj_ofReal, ← ofReal_mul, ofReal_re]
    ring
  have j1 : ccur 1 a Ψ (Sum.inl ()) = R := by
    funext p
    simp only [ccur, bil, ha, Sum.elim_inl, hΨ, hR, Finset.univ_unique, sum_singleton, conj_ofReal, one_apply_eq, mul_one,
      ofReal_one, one_mul, ← ofReal_mul, ofReal_re]
    ring
  have j2 : ccur 1 a Ψ (Sum.inr ()) = fun _ => 0 := by
    funext p
    simp [ccur, bil, ha]
  -- the transport equation
  have move : ∀ p : (ℝ × ℝ) × ℝ, D (((1, 0), 0) : (ℝ × ℝ) × ℝ) (Ψ ()) p
      = -D (((0, 1), 0) : (ℝ × ℝ) × ℝ) (Ψ ()) p := by
    intro p
    have line : ∀ (v : (ℝ × ℝ) × ℝ) (k : ℝ), (∀ s : ℝ, (p + s • v).1.2 - (p + s • v).1.1 = p.1.2 - p.1.1 + k * s) →
        (∀ s : ℝ, (p + s • v).2 = p.2) → D v (Ψ ()) p = ((deriv f (p.1.2 - p.1.1) * k * g p.2 : ℝ) : ℂ) := by
      intro v k h1 h2
      have l : HasDerivAt (fun s : ℝ => Ψ () (p + s • v)) ((deriv f (p.1.2 - p.1.1) * k * g p.2 : ℝ) : ℂ) 0 := by
        have e : (fun s : ℝ => Ψ () (p + s • v)) = fun s => ((f (p.1.2 - p.1.1 + k * s) * g p.2 : ℝ) : ℂ) := by
          funext s
          simp only [hΨ, h1, h2]
        rw [e]
        have inner : HasDerivAt (fun s : ℝ => p.1.2 - p.1.1 + k * s) k 0 := by
          simpa using ((hasDerivAt_id (0 : ℝ)).const_mul k).const_add (p.1.2 - p.1.1)
        have outer : HasDerivAt f (deriv f (p.1.2 - p.1.1)) (p.1.2 - p.1.1 + k * 0) := by
          rw [mul_zero, add_zero]
          exact ((hf.differentiable two_ne_zero) _).hasDerivAt
        exact ((outer.comp (0 : ℝ) inner).mul_const (g p.2)).ofReal_comp
      have h : HasDerivAt (fun s : ℝ => Ψ () (p + s • v)) (fderiv ℝ (Ψ ()) p v) 0 :=
        (dΨ () p).hasFDerivAt.hasLineDerivAt v
      exact h.unique l
    rw [line _ (-1) (fun s => by simp; ring) (fun s => by simp), line _ 1 (fun s => by simp; ring) (fun s => by simp)]
    push_cast
    ring
  have eq : FirstOrderEq (((1, 0), 0) : (ℝ × ℝ) × ℝ) (dirs (fun _ : Unit => ((0, 1) : ℝ × ℝ)) fun _ : Unit => (1 : ℝ))
      1 a (fun _ => 0) Ψ := by
    intro p s
    simp only [ha, Fintype.sum_sum_type, Finset.univ_unique, sum_singleton, Sum.elim_inl, Sum.elim_inr, one_apply_eq,
      one_mul, Matrix.zero_apply, zero_mul, mul_zero, add_zero, ofReal_one, mul_one, dirs]
    rw [move p]
    ring
  have dom : DomC1 volume R := by
    refine domC1_of_compact ((cu.of_le (by norm_num)).pow 2) (tsupport g) hc fun q y hy => ?_
    simp [hR, image_eq_zero_of_notMem_tsupport hy]
  have zero : DomC1 volume (fun _ : (ℝ × ℝ) × ℝ => (0 : ℝ)) :=
    domC1_of_compact contDiff_const ∅ isCompact_empty fun _ _ _ => rfl
  have k := dirac_marginal_continuity (μ := volume) (τ1 := ((1, 0) : ℝ × ℝ)) (e1 := fun _ : Unit => ((0, 1) : ℝ × ℝ))
    (e2 := fun _ : Unit => (1 : ℝ)) (c := 1) (a := a) (M := fun _ => 0) (Ψ := Ψ)
    (fun l => by cases l <;> simp [ha]) (fun _ => isHermitian_zero) dΨ eq (ρ ▸ dom)
    (fun l => by
      rcases l with ⟨⟩ | ⟨⟩
      · exact j1 ▸ dom
      · exact j2 ▸ zero) q
  rw [ρ] at k
  simpa only [Finset.univ_unique, sum_singleton, PUnit.default_eq_unit, j1] using k

end AimProofs.ManyBody

namespace AimProofs.ManyBody

/-- The density rate of the lattice example, from the hierarchy equation: any coefficient history through
`latState` at time 0 with the velocity of the projected Schroedinger equation. -/
theorem lattice_density_rate :
    HasDerivAt (fun τ : ℝ => (∑ p, ∑ q, rdm1 (n := 1)
          (fun x => latState x + τ • (-I * manyH 0 latMat 2 latState x)) p q
        * ov (fun _ : Unit => latOrb q 2) (fun _ => latOrb p 2)).re) (-4 / 27) 0 := by
  have heq : ∀ x, HasDerivAt (fun τ : ℝ => latState x + τ • (-I * manyH 0 latMat 2 latState x))
      (-I * manyH 0 latMat 2 (fun y => latState y + (0 : ℝ) • (-I * manyH 0 latMat 2 latState y)) x) 0 := by
    intro x
    simp only [zero_smul, add_zero]
    simpa using ((hasDerivAt_id (0 : ℝ)).smul_const (-I * manyH 0 latMat 2 latState x)).const_add (latState x)
  have z : (fun y => latState y + (0 : ℝ) • (-I * manyH 0 latMat 2 latState y)) = latState := by
    funext y
    rw [zero_smul, add_zero]
  have d : ∀ p q, HasDerivAt (fun τ : ℝ => rdm1 (n := 1)
      (fun x => latState x + τ • (-I * manyH 0 latMat 2 latState x)) p q)
      (-I * pairTerm latMat (rdm2 (n := 0) latState) p q) 0 := by
    intro p q
    have k := hasDerivAt_rdm1 (n := 0) (h := 0) isHermitian_zero latMat_isHermitian
      (fun τ x => latState x + τ • (-I * manyH 0 latMat 2 latState x)) 0 (z.symm ▸ latState_antisym) heq p q
    rw [z] at k
    simpa using k
  have s : HasDerivAt (fun τ : ℝ => ∑ p, ∑ q, rdm1 (n := 1)
        (fun x => latState x + τ • (-I * manyH 0 latMat 2 latState x)) p q
      * ov (fun _ : Unit => latOrb q 2) (fun _ => latOrb p 2))
      (∑ p, ∑ q, -I * pairTerm latMat (rdm2 (n := 0) latState) p q
        * ov (fun _ : Unit => latOrb q 2) (fun _ => latOrb p 2)) 0 :=
    HasDerivAt.fun_sum fun p _ => HasDerivAt.fun_sum fun q _ => (d p q).mul_const _
  have r := (reCLM.hasFDerivAt.comp_hasDerivAt (0 : ℝ) s)
  refine r.congr_deriv ?_
  rw [← lattice_pair_defect]
  unfold pairSrc
  simp only [of_apply, reCLM_apply, mul_sum, mul_assoc]

end AimProofs.ManyBody
