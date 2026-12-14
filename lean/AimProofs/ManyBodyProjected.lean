/- Copyright (C) 2026 Eric Brown -/
/-
Local charge balance when the many-electron dynamics runs in a space spanned by a finite or restricted set of
orbitals (a no-pair projected or basis-set calculation).

The orbitals `φ p a` (orbital `p`, spinor component `a`) are fields on `P`; they may depend on time. The one-body
operator is `h = -i c ∑ αₗ ∂ₗ + M + (nonlocal part)`, the nonlocal part (exchange of a mean field, a projector) being
given only through its values `w p a` on the orbitals. The coefficients evolve with the matrix `K` and a two-body
term `T`. What local conservation then misses is one explicit source with three parts.
-/
import AimProofs.ManyBodyConfig
import AimProofs.ManyBodyHierarchy

open Finset Complex ComplexConjugate Matrix MeasureTheory
open AimProofs.Indices
open scoped ComplexOrder

namespace AimProofs.ManyBody

variable {P : Type*} [NormedAddCommGroup P] [NormedSpace ℝ P]
variable {X σ κ : Type*} [Fintype X] [Fintype σ] [Fintype κ]

/-- The spinor overlap at a point, `∑ₐ conj uₐ vₐ`. -/
def ov (u v : σ → ℂ) : ℂ :=
  ∑ a, conj (u a) * v a

theorem conj_ov (u v : σ → ℂ) : conj (ov u v) = ov v u := by
  unfold ov
  rw [map_sum]
  exact sum_congr rfl fun a _ => by rw [map_mul, conj_conj, mul_comm]

/-- The one-body density `∑ γ_pq φ_q† φ_p`. -/
def pdens (γ : X → X → P → ℂ) (φ : X → σ → P → ℂ) (x : P) : ℝ :=
  (∑ p, ∑ q, γ p q x * ov (fun a => φ q a x) (fun a => φ p a x)).re

/-- The one-body current `c ∑ γ_pq φ_q† αₗ φ_p`. -/
def pcur (c : ℝ) (α : κ → Matrix σ σ ℂ) (γ : X → X → P → ℂ) (φ : X → σ → P → ℂ) (l : κ) (x : P) : ℝ :=
  (c * ∑ p, ∑ q, γ p q x * bil (α l) (fun a => φ q a x) (fun a => φ p a x)).re

/-- The local differential part of the one-body operator applied to the orbital `p`. -/
noncomputable def hloc (c : ℝ) (e : κ → P) (α : κ → Matrix σ σ ℂ) (M : Matrix σ σ ℂ) (φ : X → σ → P → ℂ) (x : P)
    (p : X) (a : σ) : ℂ :=
  -I * c * (∑ l, ∑ b, α l a b * D (e l) (φ p b) x) + ∑ b, M a b * φ p b x

/-- The part of `(h - i ∂_τ) φ_p` that leaves the span of the orbitals: `(h - i ∂_τ) φ_p - ∑ₛ φₛ K_sp`. -/
noncomputable def resid (c : ℝ) (τ : P) (e : κ → P) (α : κ → Matrix σ σ ℂ) (M : Matrix σ σ ℂ)
    (φ w : X → σ → P → ℂ) (K : Matrix X X ℂ) (x : P) (p : X) (a : σ) : ℂ :=
  hloc c e α M φ x p a + w p a x - I * D τ (φ p a) x - ∑ s, φ s a x * K s p

/-- The source from the one-body residual. -/
def leakSrc (γ : Matrix X X ℂ) (u r : X → σ → ℂ) : ℝ :=
  -2 * (∑ p, ∑ q, γ p q * ov (u q) (r p)).im

/-- The source from a nonlocal part of the one-body operator. -/
def nonlocalSrc (γ : Matrix X X ℂ) (u w : X → σ → ℂ) : ℝ :=
  2 * (∑ p, ∑ q, γ p q * ov (u q) (w p)).im

/-- The source from the two-body term of the coefficient dynamics. -/
def pairSrc (T : Matrix X X ℂ) (u : X → σ → ℂ) : ℝ :=
  (-I * ∑ p, ∑ q, T p q * ov (u q) (u p)).re

/-- The pointwise identity behind current conservation: for Hermitian `αₗ` and `M`. -/
theorem ov_hloc (c : ℝ) (e : κ → P) {α : κ → Matrix σ σ ℂ} {M : Matrix σ σ ℂ} (hα : ∀ l, (α l).IsHermitian)
    (hM : M.IsHermitian) (φ : X → σ → P → ℂ) (x : P) (p q : X) :
    ov (fun a => φ q a x) (hloc c e α M φ x p) - ov (hloc c e α M φ x q) (fun a => φ p a x)
      = -I * c * ∑ l, (bil (α l) (fun a => φ q a x) (fun b => D (e l) (φ p b) x)
          + bil (α l) (fun a => D (e l) (φ q a) x) (fun b => φ p b x)) := by
  have one : ∀ (u : σ → ℂ) (s : X), ov u (hloc c e α M φ x s)
      = -I * c * (∑ l, bil (α l) u (fun b => D (e l) (φ s b) x)) + bil M u (fun b => φ s b x) := by
    intro u s
    have e1 : ∑ l, bil (α l) u (fun b => D (e l) (φ s b) x)
        = ∑ a, conj (u a) * ∑ l, ∑ b, α l a b * D (e l) (φ s b) x := by
      unfold bil
      rw [sum_comm]
      refine sum_congr rfl fun a _ => ?_
      rw [mul_sum]
      exact sum_congr rfl fun l _ => by rw [mul_sum]; exact sum_congr rfl fun b _ => by ring
    have e2 : bil M u (fun b => φ s b x) = ∑ a, conj (u a) * ∑ b, M a b * φ s b x := by
      unfold bil
      refine sum_congr rfl fun a _ => ?_
      rw [mul_sum]; exact sum_congr rfl fun b _ => by ring
    rw [e1, e2, mul_sum, ← sum_add_distrib]
    exact sum_congr rfl fun a _ => by unfold hloc; ring
  rw [← conj_ov (fun a => φ p a x) (hloc c e α M φ x q), one, one]
  simp only [map_add, map_mul, map_neg, map_sum, conj_I, conj_ofReal, conj_bil hM, conj_bil (hα _),
    sum_add_distrib]
  ring

/-- **Local charge balance of dynamics restricted to orbitals, with its source.** For any finite set of orbitals,
Hermitian `αₗ`, `M`, `K` and Hermitian coefficients `γ` uniform in space whose time derivative is `-i ([K, γ] + T)`:
`∂_τ ρ + ∑ ∂ₗ jₗ = leakSrc + nonlocalSrc + pairSrc`. A projector is one choice of orbitals; none is named here. The
values `w` enter both `leakSrc` (through the residual) and `nonlocalSrc` and cancel between them: the split is a way
of writing, with the sum independent of `w`. -/
theorem projected_continuity {c : ℝ} {τ : P} {e : κ → P} {α : κ → Matrix σ σ ℂ} {M : Matrix σ σ ℂ}
    {φ w : X → σ → P → ℂ} {γ : X → X → P → ℂ} {K T : Matrix X X ℂ} {x : P}
    (hα : ∀ l, (α l).IsHermitian) (hM : M.IsHermitian) (hK : K.IsHermitian)
    (hφ : ∀ p a, Differentiable ℝ (φ p a)) (hγ : ∀ p q, DifferentiableAt ℝ (γ p q) x)
    (hherm : ∀ p q, conj (γ p q x) = γ q p x) (hunif : ∀ p q l, D (e l) (γ p q) x = 0)
    (hrate : ∀ p q, D τ (γ p q) x
      = -I * ((∑ s, K p s * γ s q x - ∑ s, γ p s x * K s q) + T p q)) :
    D τ (pdens γ φ) x + ∑ l, D (e l) (pcur c α γ φ l) x
      = leakSrc (Matrix.of fun p q => γ p q x) (fun q a => φ q a x) (resid c τ e α M φ w K x)
        + nonlocalSrc (Matrix.of fun p q => γ p q x) (fun q a => φ q a x) (fun p a => w p a x)
        + pairSrc T (fun q a => φ q a x) := by
  have dov : ∀ p q, DifferentiableAt ℝ (fun y => ov (fun a => φ q a y) (fun a => φ p a y)) x := fun p q =>
    DifferentiableAt.fun_sum fun a _ => (differentiable_conj (hφ q a) x).mul (hφ p a x)
  have dbil : ∀ l p q, DifferentiableAt ℝ (fun y => bil (α l) (fun a => φ q a y) (fun a => φ p a y)) x :=
    fun l p q => DifferentiableAt.fun_sum fun a _ => DifferentiableAt.fun_sum fun b _ =>
      ((differentiable_conj (hφ q a) x).mul_const _).mul (hφ p b x)
  have t1 : ∀ p q, DifferentiableAt ℝ (fun y => γ p q y * ov (fun a => φ q a y) (fun a => φ p a y)) x :=
    fun p q => (hγ p q).mul (dov p q)
  have t2 : ∀ l p q, DifferentiableAt ℝ (fun y => γ p q y * bil (α l) (fun a => φ q a y) (fun a => φ p a y)) x :=
    fun l p q => (hγ p q).mul (dbil l p q)
  set u : X → σ → ℂ := fun q a => φ q a x with hu
  set ut : X → σ → ℂ := fun q a => D τ (φ q a) x with hut
  have Dov : ∀ p q, D τ (fun y => ov (fun a => φ q a y) (fun a => φ p a y)) x = ov (ut q) (u p) + ov (u q) (ut p) := by
    intro p q
    have d : ∀ a, DifferentiableAt ℝ (fun y => conj (φ q a y) * φ p a y) x := fun a =>
      (differentiable_conj (hφ q a) x).mul (hφ p a x)
    unfold ov
    rw [D_sum τ _ fun a _ => d a, ← sum_add_distrib]
    refine sum_congr rfl fun a _ => ?_
    rw [D_mul τ (differentiable_conj (hφ q a) x) (hφ p a x), D_conj τ (hφ q a x)]
  have time : D τ (pdens γ φ) x
      = (∑ p, ∑ q, (D τ (γ p q) x * ov (u q) (u p) + γ p q x * (ov (ut q) (u p) + ov (u q) (ut p)))).re := by
    unfold pdens
    rw [D_re τ (DifferentiableAt.fun_sum fun p _ => DifferentiableAt.fun_sum fun q _ => t1 p q),
      D_sum τ _ fun p _ => DifferentiableAt.fun_sum fun q _ => t1 p q]
    congr 1
    refine sum_congr rfl fun p _ => ?_
    rw [D_sum τ _ fun q _ => t1 p q]
    exact sum_congr rfl fun q _ => by rw [D_mul τ (hγ p q) (dov p q), Dov]
  have space : ∀ l, D (e l) (pcur c α γ φ l) x
      = (c * ∑ p, ∑ q, γ p q x * (bil (α l) (u q) (fun b => D (e l) (φ p b) x)
          + bil (α l) (fun a => D (e l) (φ q a) x) (u p))).re := by
    intro l
    have s2 : DifferentiableAt ℝ (fun y => ∑ p, ∑ q, γ p q y * bil (α l) (fun a => φ q a y) (fun a => φ p a y)) x :=
      DifferentiableAt.fun_sum fun p _ => DifferentiableAt.fun_sum fun q _ => t2 l p q
    unfold pcur
    rw [D_re _ (s2.const_mul _), D_const_mul _ _ s2, D_sum _ _ fun p _ => DifferentiableAt.fun_sum fun q _ => t2 l p q]
    congr 2
    refine sum_congr rfl fun p _ => ?_
    rw [D_sum _ _ fun q _ => t2 l p q]
    refine sum_congr rfl fun q _ => ?_
    rw [D_mul _ (hγ p q) (dbil l p q), hunif, zero_mul, zero_add,
      D_bil (α l) (hφ q) (hφ p), add_comm]
  set r := resid c τ e α M φ w K x with hr
  set wx : X → σ → ℂ := fun p a => w p a x with hwx
  -- the flux of one pair of orbitals
  have flux : ∀ p q, (c : ℂ) * ∑ l, (bil (α l) (u q) (fun b => D (e l) (φ p b) x)
        + bil (α l) (fun a => D (e l) (φ q a) x) (u p))
      = I * (ov (u q) (r p) - ov (r q) (u p)) - I * (ov (u q) (wx p) - ov (wx q) (u p))
        - (ov (ut q) (u p) + ov (u q) (ut p))
        + I * (∑ s, ov (u q) (u s) * K s p - ∑ s, K q s * ov (u s) (u p)) := by
    intro p q
    have k := ov_hloc c e hα hM φ x p q
    have split : ∀ s, hloc c e α M φ x s = fun a => r s a - wx s a + I * ut s a + ∑ t, u t a * K t s := by
      intro s
      funext a
      simp only [hr, resid, hwx, hut, hu]
      ring
    have left : ∀ (v : σ → ℂ) (p : X), ov v (fun a => r p a - wx p a + I * ut p a + ∑ t, u t a * K t p)
        = ov v (r p) - ov v (wx p) + I * ov v (ut p) + ∑ t, ov v (u t) * K t p := by
      intro v p
      unfold ov
      simp only [mul_add, mul_sub, sum_add_distrib, sum_sub_distrib]
      congr 1
      · congr 1
        rw [mul_sum]
        exact sum_congr rfl fun a _ => by ring
      · simp only [mul_sum, sum_mul]
        rw [sum_comm]
        exact sum_congr rfl fun t _ => sum_congr rfl fun a _ => by ring
    have right : ov (hloc c e α M φ x q) (u p)
        = ov (r q) (u p) - ov (wx q) (u p) - I * ov (ut q) (u p) + ∑ t, K q t * ov (u t) (u p) := by
      rw [← conj_ov, split, left]
      simp only [map_add, map_sub, map_mul, map_sum, conj_I, conj_ov]
      have h : ∀ t, conj (K t q) = K q t := fun t => hK.apply q t
      simp only [h]
      rw [neg_mul, ← sub_eq_add_neg]
      congr 1
      exact sum_congr rfl fun t _ => mul_comm _ _
    change ov (u q) (hloc c e α M φ x p) - ov (hloc c e α M φ x q) (u p) = _ at k
    rw [right, split p, left] at k
    linear_combination (-I) * k
      + (c * ∑ l, (bil (α l) (u q) (fun b => D (e l) (φ p b) x) + bil (α l) (fun a => D (e l) (φ q a) x) (u p))
        + (ov (ut q) (u p) + ov (u q) (ut p))) * I_mul_I
  have div : ∑ l, D (e l) (pcur c α γ φ l) x
      = (∑ p, ∑ q, γ p q x * ((c : ℂ) * ∑ l, (bil (α l) (u q) (fun b => D (e l) (φ p b) x)
          + bil (α l) (fun a => D (e l) (φ q a) x) (u p)))).re := by
    simp only [space]
    rw [← re_sum, ← mul_sum, sum_comm]
    congr 1
    rw [mul_sum]
    refine sum_congr rfl fun p _ => ?_
    rw [sum_comm, mul_sum]
    refine sum_congr rfl fun q _ => ?_
    simp only [mul_sum]
    exact sum_congr rfl fun l _ => by ring
  -- the matrix term cancels against the commutator
  have comm : ∑ p, ∑ q, (∑ s, K p s * γ s q x - ∑ s, γ p s x * K s q) * ov (u q) (u p)
      = ∑ p, ∑ q, γ p q x * (∑ s, ov (u q) (u s) * K s p - ∑ s, K q s * ov (u s) (u p)) := by
    simp only [sub_mul, mul_sub, sum_sub_distrib, sum_mul, mul_sum]
    congr 1
    · -- K γ term
      have l : ∑ p, ∑ q, ∑ s, K p s * γ s q x * ov (u q) (u p)
          = ∑ s, ∑ q, ∑ p, K p s * γ s q x * ov (u q) (u p) := by
        calc ∑ p, ∑ q, ∑ s, K p s * γ s q x * ov (u q) (u p)
            = ∑ p, ∑ s, ∑ q, K p s * γ s q x * ov (u q) (u p) := sum_congr rfl fun p _ => sum_comm
          _ = ∑ s, ∑ p, ∑ q, K p s * γ s q x * ov (u q) (u p) := sum_comm
          _ = ∑ s, ∑ q, ∑ p, K p s * γ s q x * ov (u q) (u p) := sum_congr rfl fun s _ => sum_comm
      rw [l]
      exact sum_congr rfl fun s _ => sum_congr rfl fun q _ => sum_congr rfl fun p _ => by ring
    · have l : ∑ p, ∑ q, ∑ s, γ p s x * K s q * ov (u q) (u p)
          = ∑ p, ∑ s, ∑ q, γ p s x * K s q * ov (u q) (u p) := sum_congr rfl fun p _ => sum_comm
      rw [l]
      exact sum_congr rfl fun p _ => sum_congr rfl fun s _ => sum_congr rfl fun q _ => by ring
  have adj : ∀ v : X → σ → ℂ, ∑ p, ∑ q, γ p q x * ov (v q) (u p) = conj (∑ p, ∑ q, γ p q x * ov (u q) (v p)) := by
    intro v
    simp only [map_sum, map_mul, conj_ov, hherm]
    rw [sum_comm]
  set Z := ∑ p, ∑ q, γ p q x * ov (u q) (r p) with hZ
  set W := ∑ p, ∑ q, γ p q x * ov (u q) (wx p) with hW
  set U := ∑ p, ∑ q, T p q * ov (u q) (u p) with hU
  have total : ∑ p, ∑ q, (D τ (γ p q) x * ov (u q) (u p) + γ p q x * (ov (ut q) (u p) + ov (u q) (ut p)))
      + ∑ p, ∑ q, γ p q x * ((c : ℂ) * ∑ l, (bil (α l) (u q) (fun b => D (e l) (φ p b) x)
          + bil (α l) (fun a => D (e l) (φ q a) x) (u p)))
      = -I * U + I * (Z - conj Z) - I * (W - conj W) := by
    have each : ∀ p q, (D τ (γ p q) x * ov (u q) (u p) + γ p q x * (ov (ut q) (u p) + ov (u q) (ut p)))
        + γ p q x * ((c : ℂ) * ∑ l, (bil (α l) (u q) (fun b => D (e l) (φ p b) x)
          + bil (α l) (fun a => D (e l) (φ q a) x) (u p)))
        = -I * (T p q * ov (u q) (u p))
          + (I * (γ p q x * ov (u q) (r p) - γ p q x * ov (r q) (u p))
            - I * (γ p q x * ov (u q) (wx p) - γ p q x * ov (wx q) (u p)))
          + (-I * ((∑ s, K p s * γ s q x - ∑ s, γ p s x * K s q) * ov (u q) (u p))
            + I * (γ p q x * (∑ s, ov (u q) (u s) * K s p - ∑ s, K q s * ov (u s) (u p)))) := by
      intro p q
      rw [flux, hrate]
      ring
    simp only [← sum_add_distrib]
    simp only [each]
    simp only [sum_add_distrib, sum_sub_distrib, ← mul_sum]
    rw [comm, adj r, adj wx, ← hZ, ← hW, ← hU]
    ring
  rw [time, div, ← add_re, total]
  have im2 : ∀ z : ℂ, (I * (z - conj z)).re = -2 * z.im := by
    intro z
    simp [mul_re]
    ring
  have eZ : (∑ p, ∑ q, (Matrix.of fun p q => γ p q x) p q * ov (u q) (r p)) = Z := rfl
  have eW : (∑ p, ∑ q, (Matrix.of fun p q => γ p q x) p q * ov (u q) (wx p)) = W := rfl
  unfold leakSrc nonlocalSrc pairSrc
  rw [eZ, eW, ← hU, sub_re, add_re, im2, im2]
  ring

/-- When the orbitals are closed under the one-body operator, there is no nonlocal part and no two-body term,
local conservation holds exactly. -/
theorem sources_vanish_of_closed (γ : Matrix X X ℂ) (u : X → σ → ℂ) :
    leakSrc γ u 0 + nonlocalSrc γ u 0 + pairSrc 0 u = 0 := by
  simp [leakSrc, nonlocalSrc, pairSrc, ov]

/-! ### The two-body source -/

variable (W Γ : Matrix (X × X) (X × X) ℂ)

/-- **The two-body source through the two-particle matrix.** For any numbers `V q r s t` with the Hermitian symmetry
`conj V_qrst = V_stqr`, the source equals `-2 Im ∑ Γ (V - ∑ₚ φ_q†φ_p W_(pr,st))`; the identity holds because
`∑ Γ V` is real. The intended `V` is the exact interaction at the point (`pairSrc_interaction`). -/
theorem pairSrc_eq_residual (hW : W.IsHermitian) (hΓ : Γ.IsHermitian) (u : X → σ → ℂ) (V : X → X → X → X → ℂ)
    (hV : ∀ q r s t, conj (V q r s t) = V s t q r) :
    pairSrc (Matrix.of fun p q => pairTerm W Γ p q) u
      = -2 * (∑ q, ∑ r, ∑ s, ∑ t, Γ (s, t) (q, r)
          * (V q r s t - ∑ p, ov (u q) (u p) * W (p, r) (s, t))).im := by
  obtain ⟨Z, hZ⟩ : ∃ Z : ℂ, Z = ∑ p, ∑ q, ∑ r, ∑ s, ∑ t, ov (u q) (u p) * (W (p, r) (s, t) * Γ (s, t) (q, r)) :=
    ⟨_, rfl⟩
  obtain ⟨G, hG⟩ : ∃ G : ℂ, G = ∑ q, ∑ r, ∑ s, ∑ t, Γ (s, t) (q, r) * V q r s t := ⟨_, rfl⟩
  have hw : ∀ a b, conj (W a b) = W b a := fun a b => hW.apply b a
  have hg : ∀ a b, conj (Γ a b) = Γ b a := fun a b => hΓ.apply b a
  have other : ∑ p, ∑ q, ∑ r, ∑ s, ∑ t, ov (u q) (u p) * (Γ (p, r) (s, t) * W (s, t) (q, r)) = conj Z := by
    simp only [hZ, map_sum, map_mul, conj_ov, hw, hg]
    rw [sum_comm]
    exact sum_congr rfl fun p _ => sum_congr rfl fun q _ => sum_congr rfl fun r _ => sum_congr rfl fun s _ =>
      sum_congr rfl fun t _ => by ring
  have expand : ∑ p, ∑ q, pairTerm W Γ p q * ov (u q) (u p) = Z - conj Z := by
    rw [← other, hZ]
    simp only [pairTerm, sum_mul, ← sum_sub_distrib]
    exact sum_congr rfl fun p _ => sum_congr rfl fun q _ => sum_congr rfl fun r _ => sum_congr rfl fun s _ =>
      sum_congr rfl fun t _ => by ring
  have real : G.im = 0 := by
    have e : G = ∑ a : X × X, ∑ b : X × X, Γ (b.1, b.2) (a.1, a.2) * V a.1 a.2 b.1 b.2 := by
      simp only [Fintype.sum_prod_type, hG]
    have k : conj G = G := by
      rw [e]
      simp only [map_sum, map_mul, hg, hV, Prod.mk.eta]
      exact sum_comm
    exact conj_eq_iff_im.1 k
  have rest : ∑ q, ∑ r, ∑ s, ∑ t, Γ (s, t) (q, r) * (V q r s t - ∑ p, ov (u q) (u p) * W (p, r) (s, t))
      = G - Z := by
    have split : ∑ q, ∑ r, ∑ s, ∑ t, Γ (s, t) (q, r) * (V q r s t - ∑ p, ov (u q) (u p) * W (p, r) (s, t))
        = G - ∑ q, ∑ r, ∑ s, ∑ t, Γ (s, t) (q, r) * ∑ p, ov (u q) (u p) * W (p, r) (s, t) := by
      simp only [hG, mul_sub, sum_sub_distrib]
    rw [split]
    refine congrArg (fun z => G - z) ?_
    rw [hZ]
    symm
    rw [sum_comm]
    refine sum_congr rfl fun q _ => ?_
    rw [sum_comm]
    refine sum_congr rfl fun r _ => ?_
    rw [sum_comm]
    refine sum_congr rfl fun s _ => ?_
    rw [sum_comm]
    refine sum_congr rfl fun t _ => ?_
    rw [mul_sum]
    exact sum_congr rfl fun p _ => by ring
  have d : pairSrc (Matrix.of fun p q => pairTerm W Γ p q) u = (-I * ∑ p, ∑ q, pairTerm W Γ p q * ov (u q) (u p)).re :=
    rfl
  rw [d, expand, rest, sub_im, real]
  simp [mul_re]
  ring

/-- If the orbitals are closed under the interaction seen at the point (the interaction does not leave their span
there), the two-body source vanishes. -/
theorem pairSrc_eq_zero_of_closed (hW : W.IsHermitian) (hΓ : Γ.IsHermitian) (u : X → σ → ℂ)
    (V : X → X → X → X → ℂ) (hV : ∀ q r s t, conj (V q r s t) = V s t q r)
    (closed : ∀ q r s t, V q r s t = ∑ p, ov (u q) (u p) * W (p, r) (s, t)) :
    pairSrc (Matrix.of fun p q => pairTerm W Γ p q) u = 0 := by
  rw [pairSrc_eq_residual W Γ hW hΓ u V hV]
  simp [closed]

/-- The exact interaction seen at the point `x`, for a multiplication operator `M(x,y)` on pairs of spinor
components (Coulomb, Gaunt, Breit where the integrals exist) and a measure on the position of the other electron. -/
noncomputable def interactionAt {Z : Type*} [MeasurableSpace Z] (μ : Measure Z)
    (M : Z → Z → Matrix (σ × σ) (σ × σ) ℂ) (u : X → Z → σ → ℂ) (x : Z) (q r s t : X) : ℂ :=
  ∫ y, ∑ a : σ × σ, ∑ b : σ × σ, conj (u q x a.1 * u r y a.2) * M x y a b * (u s x b.1 * u t y b.2) ∂μ

theorem conj_interactionAt {Z : Type*} [MeasurableSpace Z] (μ : Measure Z)
    {M : Z → Z → Matrix (σ × σ) (σ × σ) ℂ} (hM : ∀ x y, (M x y).IsHermitian) (u : X → Z → σ → ℂ) (x : Z)
    (q r s t : X) : conj (interactionAt μ M u x q r s t) = interactionAt μ M u x s t q r := by
  unfold interactionAt
  rw [← integral_conj]
  refine integral_congr_ae (Filter.Eventually.of_forall fun y => ?_)
  simp only [map_sum]
  rw [sum_comm]
  refine sum_congr rfl fun b _ => sum_congr rfl fun a _ => ?_
  have k : conj (M x y a b) = M x y b a := (hM x y).apply b a
  simp only [map_mul, conj_conj, k]
  ring

/-- The two-body source with `V` the multiplication interaction at the point: what the projected matrix misses of
`φ_q(x)† ∫ φ_r(y)† M(x,y) φ_s(x) φ_t(y) dμ(y)`. -/
theorem pairSrc_interaction {Z : Type*} [MeasurableSpace Z] (μ : Measure Z)
    {M : Z → Z → Matrix (σ × σ) (σ × σ) ℂ} (hM : ∀ x y, (M x y).IsHermitian) (hW : W.IsHermitian)
    (hΓ : Γ.IsHermitian) (u : X → Z → σ → ℂ) (x : Z) :
    pairSrc (Matrix.of fun p q => pairTerm W Γ p q) (fun q => u q x)
      = -2 * (∑ q, ∑ r, ∑ s, ∑ t, Γ (s, t) (q, r)
          * (interactionAt μ M u x q r s t - ∑ p, ov (u q x) (u p x) * W (p, r) (s, t))).im :=
  pairSrc_eq_residual W Γ hW hΓ (fun q => u q x) _ (conj_interactionAt μ hM u x)

/-! ### The sources integrate to zero over all space -/

variable [DecidableEq X] {Z : Type*} [MeasurableSpace Z] {μ : Measure Z}

/-- For orthonormal orbitals and `K` the matrix of the operator between them (a Galerkin projection), the one-body
residual source integrates to zero: the number of particles is conserved although it is not conserved locally. -/
theorem integral_leakSrc_eq_zero (u v : X → Z → σ → ℂ) (γ : Matrix X X ℂ) (K : Matrix X X ℂ)
    (hu : ∀ q p, Integrable (fun x => ov (u q x) (u p x)) μ)
    (hv : ∀ q p, Integrable (fun x => ov (u q x) (v p x)) μ)
    (ortho : ∀ q p, ∫ x, ov (u q x) (u p x) ∂μ = if q = p then 1 else 0)
    (hK : ∀ q p, K q p = ∫ x, ov (u q x) (v p x) ∂μ) :
    ∫ x, leakSrc γ (fun q => u q x) (fun p a => v p x a - ∑ s, u s x a * K s p) ∂μ = 0 := by
  have e : ∀ q p x, ov (u q x) (fun a => v p x a - ∑ s, u s x a * K s p)
      = ov (u q x) (v p x) - ∑ s, ov (u q x) (u s x) * K s p := by
    intro q p x
    unfold ov
    simp only [mul_sub, sum_sub_distrib, mul_sum, sum_mul]
    congr 1
    rw [sum_comm]
    exact sum_congr rfl fun s _ => sum_congr rfl fun a _ => by ring
  have i : ∀ q p, Integrable (fun x => ov (u q x) (v p x) - ∑ s, ov (u q x) (u s x) * K s p) μ := fun q p =>
    (hv q p).sub (integrable_finsetSum _ fun s _ => (hu q s).mul_const _)
  have z : ∀ q p, ∫ x, (ov (u q x) (v p x) - ∑ s, ov (u q x) (u s x) * K s p) ∂μ = 0 := by
    intro q p
    rw [integral_sub (hv q p) (integrable_finsetSum _ fun s _ => (hu q s).mul_const _),
      integral_finsetSum _ fun s _ => (hu q s).mul_const _]
    simp only [integral_mul_const, ortho, ite_mul, one_mul, zero_mul, sum_ite_eq, mem_univ, if_true, ← hK, sub_self]
  have I1 : Integrable (fun x => ∑ p, ∑ q, γ p q * (ov (u q x) (v p x) - ∑ s, ov (u q x) (u s x) * K s p)) μ :=
    integrable_finsetSum _ fun p _ => integrable_finsetSum _ fun q _ => (i q p).const_mul _
  have total : ∫ x, ∑ p, ∑ q, γ p q * (ov (u q x) (v p x) - ∑ s, ov (u q x) (u s x) * K s p) ∂μ = 0 := by
    refine (integral_finsetSum _ fun p _ => integrable_finsetSum _ fun q _ => (i q p).const_mul _).trans
      (sum_eq_zero fun p _ => ?_)
    refine (integral_finsetSum _ fun q _ => (i q p).const_mul _).trans (sum_eq_zero fun q _ => ?_)
    rw [integral_const_mul, z, mul_zero]
  unfold leakSrc
  simp only [e]
  rw [integral_const_mul]
  have k := integral_im I1
  simp only [RCLike.im_to_complex] at k
  rw [k, total, zero_im, mul_zero]

/-- The same for the two-body source, with `W` the Galerkin matrix of the interaction. -/
theorem integral_pairResidual_eq_zero (u : X → Z → σ → ℂ) (V : Z → X → X → X → X → ℂ)
    (hu : ∀ q p, Integrable (fun x => ov (u q x) (u p x)) μ)
    (hV : ∀ q r s t, Integrable (fun x => V x q r s t) μ)
    (ortho : ∀ q p, ∫ x, ov (u q x) (u p x) ∂μ = if q = p then 1 else 0)
    (hW : ∀ q r s t, W (q, r) (s, t) = ∫ x, V x q r s t ∂μ) :
    ∫ x, (∑ q, ∑ r, ∑ s, ∑ t, Γ (s, t) (q, r) * (V x q r s t - ∑ p, ov (u q x) (u p x) * W (p, r) (s, t))) ∂μ
      = 0 := by
  have i : ∀ q r s t, Integrable (fun x => Γ (s, t) (q, r) * (V x q r s t - ∑ p, ov (u q x) (u p x) * W (p, r) (s, t))) μ :=
    fun q r s t => ((hV q r s t).sub (integrable_finsetSum _ fun p _ => (hu q p).mul_const _)).const_mul _
  have z : ∀ q r s t, ∫ x, Γ (s, t) (q, r) * (V x q r s t - ∑ p, ov (u q x) (u p x) * W (p, r) (s, t)) ∂μ = 0 := by
    intro q r s t
    rw [integral_const_mul, integral_sub (hV q r s t) (integrable_finsetSum _ fun p _ => (hu q p).mul_const _),
      integral_finsetSum _ fun p _ => (hu q p).mul_const _]
    simp only [integral_mul_const, ortho, ite_mul, one_mul, zero_mul, sum_ite_eq, mem_univ, if_true, ← hW, sub_self,
      mul_zero]
  refine (integral_finsetSum _ fun q _ => integrable_finsetSum _ fun r _ => integrable_finsetSum _ fun s _ =>
    integrable_finsetSum _ fun t _ => i q r s t).trans (sum_eq_zero fun q _ => ?_)
  refine (integral_finsetSum _ fun r _ => integrable_finsetSum _ fun s _ => integrable_finsetSum _ fun t _ =>
    i q r s t).trans (sum_eq_zero fun r _ => ?_)
  refine (integral_finsetSum _ fun s _ => integrable_finsetSum _ fun t _ => i q r s t).trans
    (sum_eq_zero fun s _ => ?_)
  exact (integral_finsetSum _ fun t _ => i q r s t).trans (sum_eq_zero fun t _ => z q r s t)

/-- For orthonormal orbitals and `W` the matrix of the multiplication interaction between them, the two-body
residual integrates to zero over all space. -/
theorem integral_interaction_residual_eq_zero {M : Z → Z → Matrix (σ × σ) (σ × σ) ℂ} (u : X → Z → σ → ℂ)
    (hu : ∀ q p, Integrable (fun x => ov (u q x) (u p x)) μ)
    (hV : ∀ q r s t, Integrable (fun x => interactionAt μ M u x q r s t) μ)
    (ortho : ∀ q p, ∫ x, ov (u q x) (u p x) ∂μ = if q = p then 1 else 0)
    (hW : ∀ q r s t, W (q, r) (s, t) = ∫ x, interactionAt μ M u x q r s t ∂μ) :
    ∫ x, (∑ q, ∑ r, ∑ s, ∑ t, Γ (s, t) (q, r)
      * (interactionAt μ M u x q r s t - ∑ p, ov (u q x) (u p x) * W (p, r) (s, t))) ∂μ = 0 :=
  integral_pairResidual_eq_zero W Γ u (fun x => interactionAt μ M u x) hu hV ortho hW

/-! ### Many electrons -/

/-- **Many electrons in orbitals.** (Any finite set of orbitals; `K`, `W` any Hermitian matrices.) For `n + 2`
electrons whose coefficients solve `i ∂_t Ψ = H Ψ`, antisymmetric,
with `H` built from Hermitian `K` and `W`: the one-body density and current of the two-particle and one-particle
matrices obey the balance with the three sources. Spacetime is `ℝ × E`; time is the first coordinate. -/
theorem manyElectron_balance {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {c : ℝ} {e : κ → E}
    {α : κ → Matrix σ σ ℂ} {M : Matrix σ σ ℂ} {φ w : X → σ → ℝ × E → ℂ} {K : Matrix X X ℂ} {n : ℕ}
    {Ψ : ℝ → (Fin (n + 2) → X) → ℂ} {W : Matrix (X × X) (X × X) ℂ} (t : ℝ) (y : E)
    (hα : ∀ l, (α l).IsHermitian) (hM : M.IsHermitian) (hK : K.IsHermitian) (hW : W.IsHermitian)
    (hφ : ∀ p a, Differentiable ℝ (φ p a)) (hA : Antisym (Ψ t))
    (heq : ∀ x, HasDerivAt (fun s => Ψ s x) (-I * manyH K W (n + 2) (Ψ t) x) t) :
    D ((1, 0) : ℝ × E) (pdens (fun p q z => rdm1 (Ψ z.1) p q) φ) (t, y)
        + ∑ l, D ((0, e l) : ℝ × E) (pcur c α (fun p q z => rdm1 (Ψ z.1) p q) φ l) (t, y)
      = leakSrc (rdm1 (Ψ t)) (fun q a => φ q a (t, y)) (resid c (1, 0) (fun l => (0, e l)) α M φ w K (t, y))
        + nonlocalSrc (rdm1 (Ψ t)) (fun q a => φ q a (t, y)) (fun p a => w p a (t, y))
        + pairSrc (Matrix.of fun p q => pairTerm W (rdm2 (Ψ t)) p q) (fun q a => φ q a (t, y)) := by
  have d : ∀ p q, HasFDerivAt (fun z : ℝ × E => rdm1 (Ψ z.1) p q)
      ((ContinuousLinearMap.fst ℝ ℝ E).smulRight
        (-I * ((K * rdm1 (Ψ t) - rdm1 (Ψ t) * K) p q + pairTerm W (rdm2 (Ψ t)) p q))) (t, y) := by
    intro p q
    have k := (hasDerivAt_rdm1 hK hW Ψ t hA heq p q).hasFDerivAt
    refine (k.comp (t, y) (hasFDerivAt_fst (𝕜 := ℝ) (E := ℝ) (F := E))).congr_fderiv ?_
    ext <;> simp
  refine projected_continuity (T := Matrix.of fun p q => pairTerm W (rdm2 (Ψ t)) p q) hα hM hK hφ
    (fun p q => (d p q).differentiableAt) (fun p q => ?_) (fun p q l => ?_) (fun p q => ?_)
  · exact (rdm1_posSemidef (Ψ t)).isHermitian.apply q p
  · unfold D
    rw [(d p q).fderiv]
    simp
  · unfold D
    rw [(d p q).fderiv]
    simp [Matrix.mul_apply]

end AimProofs.ManyBody
