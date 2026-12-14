/- Copyright (C) 2026 Eric Brown -/
/-
The no-pair projector of a given Hermitian mean-field matrix in a finite spinor basis (register C2): the projector
onto the positive eigenvalues. Its laws, its uniqueness, its behaviour under a change of orthonormal basis, the
invariance of its range under projected dynamics, and what projection changes in a rate of change.

That a self-consistent mean field exists is not proved: it is a hypothesis wherever it is used.
-/
import Mathlib.Analysis.Matrix.HermitianFunctionalCalculus
import Mathlib.Analysis.Matrix.Order
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Star
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Prod
import AimProofs.ManyBodyHierarchy

open Matrix Complex ComplexConjugate Finset
open AimProofs.Indices
open scoped ComplexOrder MatrixOrder

namespace AimProofs.ManyBody

variable {m : Type*} [Fintype m] [DecidableEq m]

/-- The projector onto the positive eigenvalues of a Hermitian matrix. -/
noncomputable def posProj (F : Matrix m m ℂ) : Matrix m m ℂ :=
  cfc (fun x : ℝ => if 0 < x then (1 : ℝ) else 0) F

theorem contOn (F : Matrix m m ℂ) (f : ℝ → ℝ) : ContinuousOn f (spectrum ℝ F) :=
  (Matrix.finite_real_spectrum (A := F)).continuousOn f

theorem isHermitian_posProj (F : Matrix m m ℂ) : (posProj F).IsHermitian :=
  cfc_predicate _ F

theorem posProj_idem (F : Matrix m m ℂ) : posProj F * posProj F = posProj F := by
  unfold posProj
  rw [← cfc_mul _ _ F (contOn F _) (contOn F _)]
  exact cfc_congr fun x _ => by split_ifs <;> simp

theorem commute_posProj (F : Matrix m m ℂ) : Commute (posProj F) F :=
  Commute.cfc_real (Commute.refl F) _

theorem mul_posProj_eq_cfc {F : Matrix m m ℂ} (hF : F.IsHermitian) :
    F * posProj F = cfc (fun x : ℝ => x * if 0 < x then (1 : ℝ) else 0) F := by
  have h : IsSelfAdjoint F := hF
  unfold posProj
  rw [cfc_mul (fun x : ℝ => x) (fun x : ℝ => if 0 < x then (1 : ℝ) else 0) F (contOn F _) (contOn F _), cfc_id' ℝ F]

/-- A positive gap: the positive eigenvalues of a finite matrix stay away from zero. -/
theorem exists_gap (F : Matrix m m ℂ) : ∃ δ : ℝ, 0 < δ ∧ ∀ x ∈ spectrum ℝ F, 0 < x → δ ≤ x := by
  set S := (Matrix.finite_real_spectrum (A := F)).toFinset.filter fun x : ℝ => 0 < x with hS
  by_cases h : S.Nonempty
  · refine ⟨S.min' h, (mem_filter.1 (S.min'_mem h)).2, fun x hx p => S.min'_le x ?_⟩
    exact mem_filter.2 ⟨(Set.Finite.mem_toFinset _).2 hx, p⟩
  · exact ⟨1, one_pos, fun x hx p => absurd ⟨x, mem_filter.2 ⟨(Set.Finite.mem_toFinset _).2 hx, p⟩⟩ h⟩

/-- The quadratic form `Re v†Av`. -/
noncomputable def qform (A : Matrix m m ℂ) (v : m → ℂ) : ℝ :=
  (star v ⬝ᵥ (A *ᵥ v)).re

theorem qform_nonneg {A : Matrix m m ℂ} (hA : A.PosSemidef) (v : m → ℂ) : 0 ≤ qform A v :=
  hA.re_dotProduct_nonneg v

theorem re_dot_self_pos {v : m → ℂ} (hv : v ≠ 0) : 0 < (star v ⬝ᵥ v).re := by
  have h := (Matrix.PosDef.one (n := m) (R := ℂ)).re_dotProduct_pos hv
  rwa [one_mulVec] at h

/-- On its range the projector's matrix has positive energy. -/
theorem qform_pos_on_range {F : Matrix m m ℂ} (hF : F.IsHermitian) {v : m → ℂ} (hv : posProj F *ᵥ v = v)
    (h0 : v ≠ 0) : 0 < qform F v := by
  obtain ⟨δ, hδ, gap⟩ := exists_gap F
  have h : IsSelfAdjoint F := hF
  have nn : (0 : Matrix m m ℂ) ≤ F * posProj F - δ • posProj F := by
    have e : F * posProj F - δ • posProj F
        = cfc (fun x : ℝ => (x * if 0 < x then (1 : ℝ) else 0) - δ • if 0 < x then (1 : ℝ) else 0) F := by
      rw [mul_posProj_eq_cfc hF, posProj,
        cfc_sub (fun x : ℝ => x * if 0 < x then (1 : ℝ) else 0) (fun x : ℝ => δ • if 0 < x then (1 : ℝ) else 0) F
          (contOn F _) (contOn F _), cfc_smul δ (fun x : ℝ => if 0 < x then (1 : ℝ) else 0) F (contOn F _)]
    rw [e]
    refine cfc_nonneg fun x hx => ?_
    split_ifs with p
    · simpa using gap x hx p
    · simp
  have q := qform_nonneg (Matrix.nonneg_iff_posSemidef.1 nn) v
  have e : (F * posProj F - δ • posProj F) *ᵥ v = F *ᵥ v - (δ : ℂ) • v := by
    rw [sub_mulVec, ← mulVec_mulVec, hv, smul_mulVec, hv, Complex.coe_smul]
  unfold qform at q ⊢
  rw [e, dotProduct_sub, dotProduct_smul, sub_re, smul_eq_mul, re_ofReal_mul] at q
  have := mul_pos hδ (re_dot_self_pos h0)
  linarith

/-- On the kernel of the projector the energy is not positive. -/
theorem qform_nonpos_on_ker {F : Matrix m m ℂ} (hF : F.IsHermitian) {v : m → ℂ} (hv : posProj F *ᵥ v = 0) :
    qform F v ≤ 0 := by
  have h : IsSelfAdjoint F := hF
  have nn : (0 : Matrix m m ℂ) ≤ F * posProj F - F := by
    have e : F * posProj F - F = cfc (fun x : ℝ => (x * if 0 < x then (1 : ℝ) else 0) - x) F := by
      rw [mul_posProj_eq_cfc hF, cfc_sub (fun x : ℝ => x * if 0 < x then (1 : ℝ) else 0) (fun x : ℝ => x) F
        (contOn F _) (contOn F _), cfc_id' ℝ F]
    rw [e]
    refine cfc_nonneg fun x _ => ?_
    split_ifs with p
    · simp
    · simpa using not_lt.1 p
  have q := qform_nonneg (Matrix.nonneg_iff_posSemidef.1 nn) v
  have e : (F * posProj F - F) *ᵥ v = -(F *ᵥ v) := by
    rw [sub_mulVec, ← mulVec_mulVec, hv, mulVec_zero, zero_sub]
  unfold qform at q ⊢
  rw [e, dotProduct_neg, neg_re] at q
  linarith

/-- What characterises the projector onto the positive part: Hermitian, idempotent, commuting with `F`, with
positive energy on its range and non-positive energy on its kernel. -/
structure IsPosProj (F Q : Matrix m m ℂ) : Prop where
  herm : Q.IsHermitian
  idem : Q * Q = Q
  comm : Commute Q F
  pos : ∀ v, Q *ᵥ v = v → v ≠ 0 → 0 < qform F v
  nonpos : ∀ v, Q *ᵥ v = 0 → qform F v ≤ 0

theorem isPosProj_posProj {F : Matrix m m ℂ} (hF : F.IsHermitian) : IsPosProj F (posProj F) :=
  ⟨isHermitian_posProj F, posProj_idem F, commute_posProj F, fun _ => qform_pos_on_range hF,
    fun _ => qform_nonpos_on_ker hF⟩

theorem mul_eq_of_isPosProj {F Q R : Matrix m m ℂ} (hQ : IsPosProj F Q) (hR : IsPosProj F R) (c : Commute Q R) :
    Q * (1 - R) = 0 := by
  refine Matrix.ext_iff_mulVec.mpr fun w => ?_
  rw [zero_mulVec]
  set v := (Q * (1 - R)) *ᵥ w with hv
  have q : Q *ᵥ v = v := by rw [hv, mulVec_mulVec, ← mul_assoc, hQ.idem]
  have r : R *ᵥ v = 0 := by
    rw [hv, mulVec_mulVec, ← mul_assoc, ← c.eq, mul_assoc, mul_sub, mul_one, hR.idem, sub_self, mul_zero,
      zero_mulVec]
  by_contra h
  exact absurd (hQ.pos v q h) (not_lt.2 (hR.nonpos v r))

/-- **Uniqueness**: a matrix with these properties is the projector onto the positive eigenvalues. -/
theorem eq_posProj {F Q : Matrix m m ℂ} (hF : F.IsHermitian) (hQ : IsPosProj F Q) : Q = posProj F := by
  have c : Commute Q (posProj F) := (Commute.cfc_real hQ.comm.symm _).symm
  have a := mul_eq_of_isPosProj hQ (isPosProj_posProj hF) c
  have b := mul_eq_of_isPosProj (isPosProj_posProj hF) hQ c.symm
  rw [mul_sub, mul_one, sub_eq_zero] at a b
  exact a.trans (c.eq.trans b.symm)

/-- **A change of orthonormal basis** transforms the projector with the matrix. -/
theorem posProj_unitary {F U : Matrix m m ℂ} (hF : F.IsHermitian) (h1 : Uᴴ * U = 1) (h2 : U * Uᴴ = 1) :
    posProj (Uᴴ * F * U) = Uᴴ * posProj F * U := by
  have hF' : (Uᴴ * F * U).IsHermitian := isHermitian_conjTranspose_mul_mul U hF
  have mul : ∀ A B : Matrix m m ℂ, (Uᴴ * A * U) * (Uᴴ * B * U) = Uᴴ * (A * B) * U := by
    intro A B
    simp only [mul_assoc]
    rw [← mul_assoc U Uᴴ, h2, one_mul]
  have form : ∀ (A : Matrix m m ℂ) (v : m → ℂ), qform (Uᴴ * A * U) v = qform A (U *ᵥ v) := by
    intro A v
    unfold qform
    rw [← mulVec_mulVec, ← mulVec_mulVec, dotProduct_mulVec (star v) Uᴴ, star_mulVec]
  have P := isPosProj_posProj hF
  refine (eq_posProj hF' ⟨isHermitian_conjTranspose_mul_mul U P.herm, ?_, ?_, fun v hv h0 => ?_, fun v hv => ?_⟩).symm
  · rw [mul, P.idem]
  · unfold Commute SemiconjBy
    rw [mul, mul, P.comm.eq]
  · rw [form]
    refine P.pos _ ?_ fun z => h0 ?_
    · have k := congrArg (U *ᵥ ·) hv
      simp only [mulVec_mulVec, ← mul_assoc, h2, one_mul] at k
      rw [← mulVec_mulVec] at k
      exact k
    · have k := congrArg (Uᴴ *ᵥ ·) z
      simpa only [mulVec_mulVec, h1, one_mulVec, mulVec_zero] using k
  · rw [form]
    refine P.nonpos _ ?_
    have k := congrArg (U *ᵥ ·) hv
    simp only [mulVec_mulVec, ← mul_assoc, h2, one_mul, mulVec_zero] at k
    rw [← mulVec_mulVec] at k
    exact k

/-- **A self-consistent mean-field no-pair solution** (register C2, the default projector): `P` is the positive
projector of the mean-field matrix `F D` built from the density matrix `D` itself, `D` is a projector inside the
range of `P`, stationary under `F D`. Existence is not claimed. -/
structure MeanFieldNoPair (F : Matrix m m ℂ → Matrix m m ℂ) (D P : Matrix m m ℂ) : Prop where
  herm : (F D).IsHermitian
  proj : P = posProj (F D)
  occHerm : D.IsHermitian
  occIdem : D * D = D
  inside : P * D = D
  stationary : Commute D (F D)

theorem MeanFieldNoPair.laws {F : Matrix m m ℂ → Matrix m m ℂ} {D P : Matrix m m ℂ} (h : MeanFieldNoPair F D P) :
    IsPosProj (F D) P ∧ D * P = D ∧ Commute D P := by
  have a : IsPosProj (F D) P := h.proj ▸ isPosProj_posProj h.herm
  have b : D * P = D := by
    have k := congrArg conjTranspose h.inside
    rwa [conjTranspose_mul, h.occHerm.eq, a.herm.eq] at k
  exact ⟨a, b, by unfold Commute SemiconjBy; rw [b, h.inside]⟩

/-- The hypotheses can be met: for a mean field that does not depend on the density, with all positive orbitals
occupied. -/
theorem meanFieldNoPair_constant {F : Matrix m m ℂ} (hF : F.IsHermitian) :
    MeanFieldNoPair (fun _ => F) (posProj F) (posProj F) :=
  ⟨hF, rfl, isHermitian_posProj F, posProj_idem F, posProj_idem F, commute_posProj F⟩

/-! ### Dynamics in the range of a projector -/

/-- The expectation `ψ†Oψ`. -/
def expect (O : Matrix m m ℂ) (ψ : m → ℂ) : ℂ :=
  star ψ ⬝ᵥ (O *ᵥ ψ)

theorem hasDerivAt_mulVec (A : Matrix m m ℂ) {ψ : ℝ → m → ℂ} {v : m → ℂ} {t : ℝ} (h : HasDerivAt ψ v t) :
    HasDerivAt (fun s => A *ᵥ ψ s) (A *ᵥ v) t := by
  refine hasDerivAt_pi.2 fun i => ?_
  exact HasDerivAt.fun_sum fun j _ => (hasDerivAt_pi.1 h j).const_mul (A i j)

theorem hasDerivAt_expect (O : Matrix m m ℂ) {ψ : ℝ → m → ℂ} {v : m → ℂ} {t : ℝ} (h : HasDerivAt ψ v t) :
    HasDerivAt (fun s => expect O (ψ s)) (star v ⬝ᵥ (O *ᵥ ψ t) + star (ψ t) ⬝ᵥ (O *ᵥ v)) t := by
  have o := hasDerivAt_mulVec O h
  unfold expect dotProduct
  rw [← sum_add_distrib]
  exact HasDerivAt.fun_sum fun i _ => ((hasDerivAt_pi.1 h i).star).mul (hasDerivAt_pi.1 o i)

/-- **The range of the projector is invariant** under `i ∂_t ψ = Q H Q ψ`. -/
theorem projected_stays {H Q : Matrix m m ℂ} (hQ : Q * Q = Q) (ψ : ℝ → m → ℂ)
    (h : ∀ t, HasDerivAt ψ (-I • ((Q * H * Q) *ᵥ ψ t)) t) (h0 : Q *ᵥ ψ 0 = ψ 0) (t : ℝ) : Q *ᵥ ψ t = ψ t := by
  have d : ∀ s, HasDerivAt (fun s => (1 - Q) *ᵥ ψ s) 0 s := by
    intro s
    have k := hasDerivAt_mulVec (1 - Q) (h s)
    refine k.congr_deriv ?_
    rw [mulVec_smul, mulVec_mulVec]
    have z : (1 - Q) * (Q * H * Q) = 0 := by
      rw [sub_mul, one_mul, ← mul_assoc, ← mul_assoc, hQ, sub_self]
    rw [z, zero_mulVec, smul_zero]
  have c := is_const_of_deriv_eq_zero (fun s => (d s).differentiableAt) (fun s => (d s).deriv) t 0
  rw [sub_mulVec, sub_mulVec, one_mulVec, one_mulVec, h0, sub_self, sub_eq_zero] at c
  exact c.symm

/-- **What projection changes.** For `ψ` in the range of `Q` evolving with `Q H Q`, the rate of `ψ†Oψ` is the
unprojected expression `i ψ†[H,O]ψ` minus `2 Im (Oψ)†(1-Q)Hψ`, the overlap with what the projector removes. -/
theorem projected_rate {H Q O : Matrix m m ℂ} (hH : H.IsHermitian) (hQ : Q.IsHermitian) (hO : O.IsHermitian)
    (ψ : ℝ → m → ℂ) (t : ℝ) (h : HasDerivAt ψ (-I • ((Q * H * Q) *ᵥ ψ t)) t) (hr : Q *ᵥ ψ t = ψ t) :
    HasDerivAt (fun s => expect O (ψ s))
      (I * expect (H * O - O * H) (ψ t)
        - 2 * ((star (O *ᵥ ψ t) ⬝ᵥ ((1 - Q) *ᵥ (H *ᵥ ψ t))).im : ℝ)) t := by
  refine (hasDerivAt_expect O h).congr_deriv ?_
  set p := ψ t with hp
  set L := (1 - Q) *ᵥ (H *ᵥ p) with hL
  have e : (Q * H * Q) *ᵥ p = H *ᵥ p - L := by
    rw [hL, ← mulVec_mulVec, hr, ← mulVec_mulVec, sub_mulVec, one_mulVec, sub_sub_cancel]
  have adj : ∀ (A : Matrix m m ℂ), A.IsHermitian → ∀ u w : m → ℂ, star (A *ᵥ u) ⬝ᵥ w = star u ⬝ᵥ (A *ᵥ w) := by
    intro A hA u w
    rw [star_mulVec, hA.eq, dotProduct_mulVec]
  have sw : ∀ u w : m → ℂ, star u ⬝ᵥ w = conj (star w ⬝ᵥ u) := by
    intro u w
    exact star_dotProduct u w
  set z := star (O *ᵥ p) ⬝ᵥ L with hz
  have a : star L ⬝ᵥ (O *ᵥ p) = conj z := sw _ _
  have b : star p ⬝ᵥ (O *ᵥ L) = z := (adj O hO p L).symm
  have c : expect (H * O - O * H) p = star (H *ᵥ p) ⬝ᵥ (O *ᵥ p) - star p ⬝ᵥ (O *ᵥ (H *ᵥ p)) := by
    unfold expect
    rw [sub_mulVec, dotProduct_sub, ← mulVec_mulVec, ← mulVec_mulVec, adj H hH]
  have s : conj z - z = -(2 * (z.im : ℂ) * I) := by
    apply Complex.ext <;> simp [two_mul]
    ring
  rw [e, c]
  simp only [star_smul, star_sub, smul_dotProduct, mulVec_smul, dotProduct_smul, mulVec_sub, sub_dotProduct,
    dotProduct_sub, smul_eq_mul, a, b, star_neg, RCLike.star_def, conj_I, neg_neg]
  linear_combination (-I) * s + (2 * (z.im : ℂ)) * I_mul_I

/-- The correction vanishes for every observable that commutes with the projector (the total particle number among
them), and for every observable when `Hψ` stays in the range. -/
theorem projected_defect_zero {H Q O : Matrix m m ℂ} (hQ : Q.IsHermitian) (hQ2 : Q * Q = Q) (p : m → ℂ)
    (hr : Q *ᵥ p = p) (h : Commute O Q ∨ Q *ᵥ (H *ᵥ p) = H *ᵥ p) :
    star (O *ᵥ p) ⬝ᵥ ((1 - Q) *ᵥ (H *ᵥ p)) = 0 := by
  rcases h with h | h
  · have o : Q *ᵥ (O *ᵥ p) = O *ᵥ p := by rw [mulVec_mulVec, ← h.eq, ← mulVec_mulVec, hr]
    have k : star (O *ᵥ p) ᵥ* (1 - Q) = 0 := by
      have e : (1 - Q)ᴴ = 1 - Q := by rw [conjTranspose_sub, conjTranspose_one, hQ.eq]
      rw [← e, ← star_mulVec, sub_mulVec, one_mulVec, o, sub_self, star_zero]
    rw [dotProduct_mulVec, k, zero_dotProduct]
  · rw [sub_mulVec, one_mulVec, h, sub_self, dotProduct_zero]

/-! ### The projector on many electrons -/

variable {X : Type*} [Fintype X] [DecidableEq X] {N : ℕ}

/-- The projector `P ⊗ ... ⊗ P` on the coefficients of `N` electrons. -/
def tensorProj (P : Matrix X X ℂ) (N : ℕ) : Matrix (Fin N → X) (Fin N → X) ℂ :=
  Matrix.of fun x y => ∏ i, P (x i) (y i)

theorem isHermitian_tensorProj {P : Matrix X X ℂ} (h : P.IsHermitian) : (tensorProj P N).IsHermitian := by
  refine Matrix.IsHermitian.ext fun x y => ?_
  simp only [tensorProj, of_apply, star_prod]
  exact prod_congr rfl fun i _ => h.apply _ _

theorem tensorProj_mul (A B : Matrix X X ℂ) : tensorProj A N * tensorProj B N = tensorProj (A * B) N := by
  refine Matrix.ext fun x z => ?_
  simp only [tensorProj, Matrix.mul_apply, of_apply, ← prod_mul_distrib]
  exact (Fintype.prod_sum fun i s => A (x i) s * B s (z i)).symm

/-- Projected many-electron states are invariant under projecting any one electron, so their one-particle density
matrix lies in the range of the projector. -/
theorem rdm1_of_projected {P : Matrix X X ℂ} (hP : P * P = P) (hh : P.IsHermitian) {n : ℕ}
    (Ψ : (Fin (n + 1) → X) → ℂ) (h : tensorProj P (n + 1) *ᵥ Ψ = Ψ) :
    P * rdm1 Ψ = rdm1 Ψ ∧ rdm1 Ψ * P = rdm1 Ψ := by
  have first : ∀ p (u : Fin n → X), ∑ s, P p s * Ψ (Fin.cons s u) = Ψ (Fin.cons p u) := by
    intro p u
    have row : ∀ s, Ψ (Fin.cons s u) = ∑ y : Fin (n + 1) → X, tensorProj P (n + 1) (Fin.cons s u) y * Ψ y :=
      fun s => (congrFun h _).symm
    conv_rhs => rw [row p]
    simp only [row, mul_sum]
    rw [sum_comm]
    refine sum_congr rfl fun y _ => ?_
    simp only [tensorProj, of_apply, Fin.prod_univ_succ, Fin.cons_zero, Fin.cons_succ, ← mul_assoc, ← sum_mul]
    congr 2
    exact congrFun (congrFun hP p) (y 0)
  have l : P * rdm1 Ψ = rdm1 Ψ := by
    refine Matrix.ext fun p q => ?_
    simp only [Matrix.mul_apply, rdm1, of_apply, mul_sum]
    rw [sum_comm]
    refine sum_congr rfl fun u _ => ?_
    rw [← first p u, sum_mul, mul_sum]
    exact sum_congr rfl fun s _ => by ring
  refine ⟨l, ?_⟩
  have k := congrArg conjTranspose l
  rwa [conjTranspose_mul, (rdm1_posSemidef Ψ).isHermitian.eq, hh.eq] at k

/-- **With the projector of the operator itself nothing leaks from it**: if `Q` commutes with `H₀` and `ψ` is in the
range of `Q`, only the rest `R = H - H₀` of the Hamiltonian carries `ψ` out of the range. For the positive projector
of a mean-field matrix (register C2) the one-body defect therefore comes from `H - F` alone. -/
theorem leak_from_rest {H₀ R Q : Matrix m m ℂ} (hQ : Q * Q = Q) (hc : Commute Q H₀) (p : m → ℂ) (hr : Q *ᵥ p = p) :
    (1 - Q) *ᵥ ((H₀ + R) *ᵥ p) = (1 - Q) *ᵥ (R *ᵥ p) := by
  have z : (1 - Q) *ᵥ (H₀ *ᵥ p) = 0 := by
    have k : H₀ *ᵥ p = Q *ᵥ (H₀ *ᵥ p) := by
      rw [mulVec_mulVec, hc.eq, ← mulVec_mulVec, hr]
    rw [k, mulVec_mulVec, sub_mul, one_mul, hQ, sub_self, zero_mulVec]
  rw [add_mulVec, mulVec_add, z, zero_add]

/-- **N electrons with the no-pair projector of a mean-field matrix** `F`: under `i ∂_t ψ = Q H Q ψ` with
`Q = posProj F ⊗ ... ⊗ posProj F`, a state that starts in the range of `Q` stays in it. -/
theorem noPair_electrons_stay (F : Matrix X X ℂ) (H : Matrix (Fin N → X) (Fin N → X) ℂ) (ψ : ℝ → (Fin N → X) → ℂ)
    (h : ∀ t, HasDerivAt ψ (-I • ((tensorProj (posProj F) N * H * tensorProj (posProj F) N) *ᵥ ψ t)) t)
    (h0 : tensorProj (posProj F) N *ᵥ ψ 0 = ψ 0) (t : ℝ) : tensorProj (posProj F) N *ᵥ ψ t = ψ t :=
  projected_stays (by rw [tensorProj_mul, posProj_idem]) ψ h h0 t

/-- **What the no-pair projector changes for N electrons**: the rate of any Hermitian observable is the unprojected
commutator expectation minus `2 Im (Oψ)†(1-Q)Hψ`, with `Q` the N-fold positive projector of `F`. -/
theorem noPair_electrons_rate (F : Matrix X X ℂ) {H O : Matrix (Fin N → X) (Fin N → X) ℂ} (hH : H.IsHermitian)
    (hO : O.IsHermitian) (ψ : ℝ → (Fin N → X) → ℂ) (t : ℝ)
    (h : HasDerivAt ψ (-I • ((tensorProj (posProj F) N * H * tensorProj (posProj F) N) *ᵥ ψ t)) t)
    (hr : tensorProj (posProj F) N *ᵥ ψ t = ψ t) :
    HasDerivAt (fun s => expect O (ψ s))
      (I * expect (H * O - O * H) (ψ t)
        - 2 * ((star (O *ᵥ ψ t) ⬝ᵥ ((1 - tensorProj (posProj F) N) *ᵥ (H *ᵥ ψ t))).im : ℝ)) t :=
  projected_rate hH (isHermitian_tensorProj (isHermitian_posProj F)) hO ψ t h hr

end AimProofs.ManyBody
