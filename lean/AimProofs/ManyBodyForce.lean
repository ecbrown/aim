/- Copyright (C) 2026 Eric Brown -/
/-
Local force balance of projected dynamics, and the two-body force through the two-particle matrix. As in
`Projected`, the orbitals evolve in a restricted space; `r p` is what the local operator on the orbital `p` has
outside the span: `r_p = (-i c ∑ αₗ ∂ₗ + M - i ∂_τ) φ_p - ∑ₛ φₛ K_sp`. A nonlocal part of the one-body operator is
contained in `-r`.
-/
import AimProofs.ManyBodyProjected
import AimProofs.ManyBodyRegions

open Finset Complex ComplexConjugate Matrix
open AimProofs.Indices
open scoped ComplexOrder

namespace AimProofs.ManyBody

variable {P : Type*} [NormedAddCommGroup P] [NormedSpace ℝ P]
variable {X σ κ : Type*} [Fintype X] [Fintype σ] [Fintype κ]

/-- A commutator in the coefficient matrix moves onto the one-body quantity it is traced against. -/
theorem trace_commutator (K g n : Matrix X X ℂ) :
    ∑ p, ∑ q, (∑ s, K p s * g s q - ∑ s, g p s * K s q) * n q p
      = ∑ p, ∑ q, g p q * (∑ s, n q s * K s p - ∑ s, K q s * n s p) := by
  have t : ((K * g - g * K) * n).trace = (g * (n * K - K * n)).trace := by
    rw [Matrix.sub_mul, Matrix.mul_sub, trace_sub, trace_sub, Matrix.mul_assoc K g n, trace_mul_comm K (g * n),
      Matrix.mul_assoc g n K, Matrix.mul_assoc g K n]
  simpa only [Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.sub_apply] using t

/-- **Local force balance of projected dynamics** along a direction `w`:
`∂_τ g_w + ∑ ∂ₗ Π_wl = -∑ γ Re φ†(∂_w M)φ + (defect from r and ∂_w r) + (two-body term)`. -/
theorem projected_force {c : ℝ} {τ w : P} {e : κ → P} {α : κ → Matrix σ σ ℂ} {M : P → Matrix σ σ ℂ}
    {φ r : X → σ → P → ℂ} {γ : X → X → P → ℂ} {K T : Matrix X X ℂ} {x : P}
    (hα : ∀ l, (α l).IsHermitian) (hM : (M x).IsHermitian) (hK : K.IsHermitian)
    (hMd : ∀ a b, Differentiable ℝ (fun y => M y a b)) (hφ : ∀ p a, ContDiff ℝ 2 (φ p a))
    (hr : ∀ p a, Differentiable ℝ (r p a))
    (heq : ∀ p a y, D τ (φ p a) y = -c * (∑ l, ∑ b, α l a b * D (e l) (φ p b) y) - I * (∑ b, M y a b * φ p b y)
      + I * r p a y + I * ∑ s, φ s a y * K s p)
    (hγ : ∀ p q, DifferentiableAt ℝ (γ p q) x) (hunif : ∀ p q l, D (e l) (γ p q) x = 0)
    (hrate : ∀ p q, D τ (γ p q) x = -I * ((∑ s, K p s * γ s q x - ∑ s, γ p s x * K s q) + T p q)) :
    D τ (fun y => (∑ p, ∑ q, γ p q y * ov (fun a => φ q a y) (fun a => D w (φ p a) y)).im) x
        + ∑ l, D (e l) (fun y => ((c : ℂ) * ∑ p, ∑ q, γ p q y
            * bil (α l) (fun a => φ q a y) (fun a => D w (φ p a) y)).im) x
      = -(∑ p, ∑ q, γ p q x * bil (Matrix.of fun a b => D w (fun y => M y a b) x) (fun a => φ q a x)
            (fun a => φ p a x)).re
        + (∑ p, ∑ q, γ p q x * (ov (fun a => φ q a x) (fun a => D w (r p a) x)
            - ov (fun a => r q a x) (fun a => D w (φ p a) x))).re
        + (-I * ∑ p, ∑ q, T p q * ov (fun a => φ q a x) (fun a => D w (φ p a) x)).im := by
  have h1 : ∀ p a, Differentiable ℝ (φ p a) := fun p a => (hφ p a).differentiable two_ne_zero
  have hD : ∀ p a v, Differentiable ℝ (D v (φ p a)) := fun p a v =>
    (contDiff_D (hφ p a) (m := 1) (by norm_num) v).differentiable one_ne_zero
  set u : X → σ → ℂ := fun q a => φ q a x with hu
  set uw : X → σ → ℂ := fun q a => D w (φ q a) x with huw
  set n : Matrix X X ℂ := Matrix.of fun q p => ov (u q) (uw p) with hn
  set N : X → X → ℂ := fun q p => bil (Matrix.of fun a b => D w (fun y => M y a b) x) (u q) (u p) with hN
  set R : X → X → ℂ := fun q p => ov (u q) (fun a => D w (r p a) x) - ov (fun a => r q a x) (uw p) with hR
  have dn : ∀ p q, DifferentiableAt ℝ (fun y => ov (fun a => φ q a y) (fun a => D w (φ p a) y)) x := fun p q =>
    DifferentiableAt.fun_sum fun a _ => (differentiable_conj (h1 q a) x).mul (hD p a w x)
  have db : ∀ l p q, DifferentiableAt ℝ (fun y => bil (α l) (fun a => φ q a y) (fun a => D w (φ p a) y)) x :=
    fun l p q => DifferentiableAt.fun_sum fun a _ => DifferentiableAt.fun_sum fun b _ =>
      ((differentiable_conj (h1 q a) x).mul_const _).mul (hD p b w x)
  have t1 : ∀ p q, DifferentiableAt ℝ (fun y => γ p q y * ov (fun a => φ q a y) (fun a => D w (φ p a) y)) x :=
    fun p q => (hγ p q).mul (dn p q)
  have t2 : ∀ l p q, DifferentiableAt ℝ
      (fun y => γ p q y * bil (α l) (fun a => φ q a y) (fun a => D w (φ p a) y)) x := fun l p q => (hγ p q).mul (db l p q)
  set nt : X → X → ℂ := fun q p => ov (fun a => D τ (φ q a) x) (uw p) + ov (u q) (fun a => D τ (D w (φ p a)) x)
    with hnt
  set fl : X → X → ℂ := fun q p => ∑ l, (bil (α l) (fun a => D (e l) (φ q a) x) (uw p)
      + bil (α l) (u q) (fun a => D (e l) (D w (φ p a)) x)) with hfl
  have Dn : ∀ p q, D τ (fun y => ov (fun a => φ q a y) (fun a => D w (φ p a) y)) x = nt q p := by
    intro p q
    have d : ∀ a, DifferentiableAt ℝ (fun y => conj (φ q a y) * D w (φ p a) y) x := fun a =>
      (differentiable_conj (h1 q a) x).mul (hD p a w x)
    unfold ov
    rw [D_sum τ _ fun a _ => d a]
    simp only [hnt, ov, hu, huw, ← sum_add_distrib]
    refine sum_congr rfl fun a _ => ?_
    rw [D_mul τ (differentiable_conj (h1 q a) x) (hD p a w x), D_conj τ (h1 q a x)]
  have time : D τ (fun y => (∑ p, ∑ q, γ p q y * ov (fun a => φ q a y) (fun a => D w (φ p a) y)).im) x
      = (∑ p, ∑ q, (D τ (γ p q) x * n q p + γ p q x * nt q p)).im := by
    rw [D_im τ (DifferentiableAt.fun_sum fun p _ => DifferentiableAt.fun_sum fun q _ => t1 p q),
      D_sum τ _ fun p _ => DifferentiableAt.fun_sum fun q _ => t1 p q]
    congr 1
    refine sum_congr rfl fun p _ => ?_
    rw [D_sum τ _ fun q _ => t1 p q]
    exact sum_congr rfl fun q _ => by rw [D_mul τ (hγ p q) (dn p q), Dn]; rfl
  have space : ∑ l, D (e l) (fun y => ((c : ℂ) * ∑ p, ∑ q, γ p q y
        * bil (α l) (fun a => φ q a y) (fun a => D w (φ p a) y)).im) x
      = (∑ p, ∑ q, γ p q x * ((c : ℂ) * fl q p)).im := by
    have one : ∀ l, D (e l) (fun y => ((c : ℂ) * ∑ p, ∑ q, γ p q y
          * bil (α l) (fun a => φ q a y) (fun a => D w (φ p a) y)).im) x
        = ((c : ℂ) * ∑ p, ∑ q, γ p q x * (bil (α l) (fun a => D (e l) (φ q a) x) (uw p)
            + bil (α l) (u q) (fun a => D (e l) (D w (φ p a)) x))).im := by
      intro l
      have s2 : DifferentiableAt ℝ (fun y => ∑ p, ∑ q, γ p q y
          * bil (α l) (fun a => φ q a y) (fun a => D w (φ p a) y)) x :=
        DifferentiableAt.fun_sum fun p _ => DifferentiableAt.fun_sum fun q _ => t2 l p q
      rw [D_im _ (s2.const_mul _), D_const_mul _ _ s2,
        D_sum _ _ fun p _ => DifferentiableAt.fun_sum fun q _ => t2 l p q]
      congr 2
      refine sum_congr rfl fun p _ => ?_
      rw [D_sum _ _ fun q _ => t2 l p q]
      refine sum_congr rfl fun q _ => ?_
      rw [D_mul _ (hγ p q) (db l p q), hunif, zero_mul, zero_add, D_bil (α l) (h1 q) (fun a => hD p a w)]
    simp only [one]
    rw [← im_sum, ← mul_sum, sum_comm]
    congr 1
    rw [mul_sum]
    refine sum_congr rfl fun p _ => ?_
    rw [sum_comm, mul_sum]
    refine sum_congr rfl fun q _ => ?_
    simp only [hfl, mul_sum]
    exact sum_congr rfl fun l _ => by ring
  -- the equation of the orbitals and its derivative along `w`
  have eqw : ∀ p a, D τ (D w (φ p a)) x
      = -c * (∑ l, ∑ b, α l a b * D (e l) (D w (φ p b)) x)
        - I * (∑ b, (D w (fun y => M y a b) x * φ p b x + M x a b * D w (φ p b) x))
        + I * D w (r p a) x + I * ∑ s, D w (φ s a) x * K s p := by
    intro p a
    have de : ∀ l b, DifferentiableAt ℝ (D (e l) (φ p b)) x := fun l b => hD p b (e l) x
    have d1 : ∀ l b, DifferentiableAt ℝ (fun y => α l a b * D (e l) (φ p b) y) x := fun l b => (de l b).const_mul _
    have d2 : DifferentiableAt ℝ (fun y => ∑ l, ∑ b, α l a b * D (e l) (φ p b) y) x :=
      DifferentiableAt.fun_sum fun l _ => DifferentiableAt.fun_sum fun b _ => d1 l b
    have dm : ∀ b, DifferentiableAt ℝ (fun y => M y a b * φ p b y) x := fun b => (hMd a b x).mul (h1 p b x)
    have d3 : DifferentiableAt ℝ (fun y => ∑ b, M y a b * φ p b y) x := DifferentiableAt.fun_sum fun b _ => dm b
    have d4 : DifferentiableAt ℝ (r p a) x := hr p a x
    have ds : ∀ s, DifferentiableAt ℝ (fun y => φ s a y * K s p) x := fun s => (h1 s a x).mul_const _
    have d5 : DifferentiableAt ℝ (fun y => ∑ s, φ s a y * K s p) x := DifferentiableAt.fun_sum fun s _ => ds s
    have f : D τ (φ p a) = fun y => -c * (∑ l, ∑ b, α l a b * D (e l) (φ p b) y) - I * (∑ b, M y a b * φ p b y)
        + I * r p a y + I * ∑ s, φ s a y * K s p := funext fun y => heq p a y
    have s1 : ∀ l, D w (fun y => ∑ b, α l a b * D (e l) (φ p b) y) x = ∑ b, α l a b * D (e l) (D w (φ p b)) x := by
      intro l
      rw [D_sum w _ fun b _ => d1 l b]
      refine sum_congr rfl fun b _ => ?_
      rw [D_const_mul w _ (de l b), D_comm (hφ p b) w (e l)]
    have s2 : ∀ b, D w (fun y => M y a b * φ p b y) x = D w (fun y => M y a b) x * φ p b x + M x a b * D w (φ p b) x :=
      fun b => D_mul w (hMd a b x) (h1 p b x)
    have s3 : ∀ s, D w (fun y => φ s a y * K s p) x = D w (φ s a) x * K s p := by
      intro s
      rw [D_mul w (h1 s a x) (differentiableAt_const _), D_const, mul_zero, add_zero]
    rw [D_comm (hφ p a) τ w, f,
      D_add w (((d2.const_mul _).fun_sub (d3.const_mul _)).fun_add (d4.const_mul _)) (d5.const_mul _),
      D_add w ((d2.const_mul _).fun_sub (d3.const_mul _)) (d4.const_mul _),
      D_sub w (d2.const_mul _) (d3.const_mul _), D_const_mul w _ d2, D_const_mul w _ d3, D_const_mul w _ d4,
      D_const_mul w _ d5, D_sum w _ fun l _ => DifferentiableAt.fun_sum fun b _ => d1 l b,
      D_sum w _ fun b _ => dm b, D_sum w _ fun s _ => ds s, sum_congr rfl fun l _ => s1 l,
      sum_congr rfl fun b _ => s2 b, sum_congr rfl fun s _ => s3 s]
  -- one pair of orbitals
  have pair : ∀ q p, nt q p + (c : ℂ) * fl q p
      = -I * N q p + I * R q p + I * (∑ s, n q s * K s p - ∑ s, K q s * n s p) := by
    intro q p
    have conjα : ∀ l, bil (α l) (fun a => D (e l) (φ q a) x) (uw p)
        = ∑ a, conj (∑ b, α l a b * D (e l) (φ q b) x) * uw p a := by
      intro l
      unfold bil
      rw [sum_comm]
      refine sum_congr rfl fun a _ => ?_
      rw [map_sum, sum_mul]
      refine sum_congr rfl fun b _ => ?_
      have h : conj (α l a b) = α l b a := (hα l).apply b a
      rw [map_mul, h]
      ring
    have left : ∀ (A : Matrix σ σ ℂ) (f g : σ → ℂ), bil A f g = ∑ a, conj (f a) * ∑ b, A a b * g b := by
      intro A f g
      unfold bil
      exact sum_congr rfl fun a _ => by rw [mul_sum]; exact sum_congr rfl fun b _ => by ring
    have conjM : bil (M x) (u q) (uw p) = ∑ a, conj (∑ b, M x a b * u q b) * uw p a := by
      unfold bil
      rw [sum_comm]
      refine sum_congr rfl fun a _ => ?_
      rw [map_sum, sum_mul]
      refine sum_congr rfl fun b _ => ?_
      have h : conj (M x a b) = M x b a := hM.apply b a
      rw [map_mul, h]
      ring
    have A : ov (fun a => D τ (φ q a) x) (uw p)
        = -c * (∑ l, bil (α l) (fun a => D (e l) (φ q a) x) (uw p)) + I * bil (M x) (u q) (uw p)
          - I * ov (fun a => r q a x) (uw p) - I * ∑ s, K q s * n s p := by
      have k : ∑ s, K q s * n s p = ∑ a, conj (∑ s, φ s a x * K s q) * uw p a := by
        simp only [hn, of_apply, ov, hu, mul_sum, map_sum, sum_mul]
        rw [sum_comm]
        refine sum_congr rfl fun a _ => sum_congr rfl fun s _ => ?_
        have h : conj (K s q) = K q s := hK.apply q s
        rw [map_mul, h]
        ring
      have l : ∑ l, bil (α l) (fun a => D (e l) (φ q a) x) (uw p)
          = ∑ a, conj (∑ l, ∑ b, α l a b * D (e l) (φ q b) x) * uw p a := by
        simp only [conjα, map_sum (g := starRingEnd ℂ) (s := (univ : Finset κ)), sum_mul]
        exact sum_comm
      rw [k, l, conjM]
      unfold ov
      simp only [mul_sum, ← sum_add_distrib, ← sum_sub_distrib]
      refine sum_congr rfl fun a _ => ?_
      rw [heq q a x]
      simp only [map_add, map_sub, map_mul, map_neg, conj_I, conj_ofReal, hu]
      ring
    have B : ov (u q) (fun a => D τ (D w (φ p a)) x)
        = -c * (∑ l, bil (α l) (u q) (fun a => D (e l) (D w (φ p a)) x)) - I * (N q p + bil (M x) (u q) (uw p))
          + I * ov (u q) (fun a => D w (r p a) x) + I * ∑ s, n q s * K s p := by
      have k : ∑ s, n q s * K s p = ∑ a, conj (u q a) * ∑ s, D w (φ s a) x * K s p := by
        simp only [hn, of_apply, ov, huw, mul_sum, sum_mul]
        rw [sum_comm]
        exact sum_congr rfl fun a _ => sum_congr rfl fun s _ => by ring
      have l : ∑ l, bil (α l) (u q) (fun a => D (e l) (D w (φ p a)) x)
          = ∑ a, conj (u q a) * ∑ l, ∑ b, α l a b * D (e l) (D w (φ p b)) x := by
        simp only [left, mul_sum (s := (univ : Finset κ))]
        exact sum_comm
      have m : N q p + bil (M x) (u q) (uw p)
          = ∑ a, conj (u q a) * ∑ b, (D w (fun y => M y a b) x * φ p b x + M x a b * D w (φ p b) x) := by
        simp only [hN, left, of_apply, ← sum_add_distrib, ← mul_add, hu, huw]
      rw [k, l, m]
      unfold ov
      simp only [mul_sum (s := (univ : Finset σ)) (a := (-c : ℂ)), mul_sum (s := (univ : Finset σ)) (a := I),
        ← sum_add_distrib, ← sum_sub_distrib]
      refine sum_congr rfl fun a _ => ?_
      rw [eqw p a]
      ring
    simp only [hnt, hfl, hR, sum_add_distrib]
    rw [A, B]
    ring
  have total : ∑ p, ∑ q, (D τ (γ p q) x * n q p + γ p q x * nt q p) + ∑ p, ∑ q, γ p q x * ((c : ℂ) * fl q p)
      = -I * (∑ p, ∑ q, γ p q x * N q p) + I * (∑ p, ∑ q, γ p q x * R q p) - I * ∑ p, ∑ q, T p q * n q p := by
    have each : ∀ p q, (D τ (γ p q) x * n q p + γ p q x * nt q p) + γ p q x * ((c : ℂ) * fl q p)
        = -I * (γ p q x * N q p) + I * (γ p q x * R q p) - I * (T p q * n q p)
          + (-I * ((∑ s, K p s * γ s q x - ∑ s, γ p s x * K s q) * n q p)
            + I * (γ p q x * (∑ s, n q s * K s p - ∑ s, K q s * n s p))) := by
      intro p q
      have k := pair q p
      rw [hrate]
      linear_combination (γ p q x) * k
    simp only [← sum_add_distrib]
    simp only [each]
    simp only [sum_add_distrib, sum_sub_distrib, ← mul_sum]
    have h := trace_commutator K (Matrix.of fun p q => γ p q x) n
    simp only [of_apply] at h
    rw [h]
    ring
  rw [time, space, ← add_im, total]
  have e : ∑ p, ∑ q, T p q * ov (fun a => φ q a x) (fun a => D w (φ p a) x) = ∑ p, ∑ q, T p q * n q p := rfl
  rw [e]
  simp only [sub_im, add_im, neg_mul, neg_im, I_mul_im, hN, hR, hu, huw]
  ring

/-- The two-body term against any Hermitian one-body quantity `o` of the orbitals. -/
theorem re_pairTerm {W Γ : Matrix (X × X) (X × X) ℂ} (hW : W.IsHermitian) (hΓ : Γ.IsHermitian) (o : X → X → ℂ)
    (ho : ∀ q p, conj (o q p) = o p q) :
    (-I * ∑ p, ∑ q, pairTerm W Γ p q * o q p).re
      = 2 * (∑ q, ∑ r, ∑ s, ∑ t, Γ (s, t) (q, r) * ∑ p, o q p * W (p, r) (s, t)).im := by
  obtain ⟨Z, hZ⟩ : ∃ Z : ℂ, Z = ∑ p, ∑ q, ∑ r, ∑ s, ∑ t, o q p * (W (p, r) (s, t) * Γ (s, t) (q, r)) :=
    ⟨_, rfl⟩
  have hw : ∀ a b, conj (W a b) = W b a := fun a b => hW.apply b a
  have hg : ∀ a b, conj (Γ a b) = Γ b a := fun a b => hΓ.apply b a
  have other : ∑ p, ∑ q, ∑ r, ∑ s, ∑ t, o q p * (Γ (p, r) (s, t) * W (s, t) (q, r)) = conj Z := by
    simp only [hZ, map_sum, map_mul, ho, hw, hg]
    rw [sum_comm]
    exact sum_congr rfl fun p _ => sum_congr rfl fun q _ => sum_congr rfl fun r _ => sum_congr rfl fun s _ =>
      sum_congr rfl fun t _ => by ring
  have expand : ∑ p, ∑ q, pairTerm W Γ p q * o q p = Z - conj Z := by
    rw [← other, hZ]
    simp only [pairTerm, sum_mul, ← sum_sub_distrib]
    exact sum_congr rfl fun p _ => sum_congr rfl fun q _ => sum_congr rfl fun r _ => sum_congr rfl fun s _ =>
      sum_congr rfl fun t _ => by ring
  have z : ∑ q, ∑ r, ∑ s, ∑ t, Γ (s, t) (q, r) * ∑ p, o q p * W (p, r) (s, t) = Z := by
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
  rw [expand, z]
  simp [mul_re]
  ring

/-- **An identity behind the two-body force.** For any `F`, `B`, `C` with `conj F_qrst = F_stqr` and
`conj B_qrst = C_stqr`, `2 Im ∑ Γ (F + B - C) / 2i = -Re ∑ Γ F`. Intended meaning, not formed in Lean: `F`, `B`, `C`
are the integrals over the other electron of `φ_q†φ_r† (∂M) φ_s φ_t`, `φ_q†φ_r† M (∂φ_s) φ_t` and
`(∂φ_q)†φ_r† M φ_s φ_t`, so that `(F + B - C) / 2i` is the symmetrised momentum form of the unprojected interaction
and `-∑ Γ F` the force. -/
theorem exact_pair_force {Γ : Matrix (X × X) (X × X) ℂ} (hΓ : Γ.IsHermitian) (F B C : X → X → X → X → ℂ)
    (hF : ∀ q r s t, conj (F q r s t) = F s t q r) (hBC : ∀ q r s t, conj (B q r s t) = C s t q r) :
    2 * (∑ q, ∑ r, ∑ s, ∑ t, Γ (s, t) (q, r) * ((F q r s t + B q r s t - C q r s t) / (2 * I))).im
      = -(∑ q, ∑ r, ∑ s, ∑ t, Γ (s, t) (q, r) * F q r s t).re := by
  have hg : ∀ a b, conj (Γ a b) = Γ b a := fun a b => hΓ.apply b a
  have pairs : ∀ G : X → X → X → X → ℂ, ∑ q, ∑ r, ∑ s, ∑ t, Γ (s, t) (q, r) * G q r s t
      = ∑ a : X × X, ∑ b : X × X, Γ (b.1, b.2) (a.1, a.2) * G a.1 a.2 b.1 b.2 := by
    intro G
    simp only [Fintype.sum_prod_type]
  have swap : ∀ G H : X → X → X → X → ℂ, (∀ q r s t, conj (G q r s t) = H s t q r) →
      conj (∑ q, ∑ r, ∑ s, ∑ t, Γ (s, t) (q, r) * G q r s t) = ∑ q, ∑ r, ∑ s, ∑ t, Γ (s, t) (q, r) * H q r s t := by
    intro G H h
    rw [pairs G, pairs H]
    simp only [map_sum, map_mul, hg, h, Prod.mk.eta]
    exact sum_comm
  obtain ⟨f, ef⟩ : ∃ f : ℂ, f = ∑ q, ∑ r, ∑ s, ∑ t, Γ (s, t) (q, r) * F q r s t := ⟨_, rfl⟩
  obtain ⟨b, eb⟩ : ∃ b : ℂ, b = ∑ q, ∑ r, ∑ s, ∑ t, Γ (s, t) (q, r) * B q r s t := ⟨_, rfl⟩
  have ec : conj b = ∑ q, ∑ r, ∑ s, ∑ t, Γ (s, t) (q, r) * C q r s t := eb ▸ swap B C hBC
  have fr : f.im = 0 := conj_eq_iff_im.1 (ef ▸ swap F F hF)
  have split : ∑ q, ∑ r, ∑ s, ∑ t, Γ (s, t) (q, r) * ((F q r s t + B q r s t - C q r s t) / (2 * I))
      = (f + b - conj b) / (2 * I) := by
    rw [ec, ef, eb]
    simp only [← sum_add_distrib, ← sum_sub_distrib, sum_div, mul_div_assoc', mul_sub, mul_add]
  have value : (f + b - conj b) / (2 * I) = -(I / 2) * f + (b.im : ℂ) := by
    have s : b - conj b = (2 * b.im : ℝ) * I := Complex.sub_conj b
    rw [add_sub_assoc, s]
    push_cast
    field_simp
    linear_combination f * I_mul_I
  rw [← ef, split, value]
  simp [mul_im, fr]

/-- **The two-body force of restricted dynamics through the two-particle matrix**: `-Re ∑ Γ F` plus
`2 Im ∑ Γ (∑ₚ o_qp W_(pr,st) - A_qrst)`, with `o_qp = (φ_q†∂φ_p - (∂φ_q)†φ_p) / 2i` and `A = (F + B - C) / 2i`, for
any `F`, `B`, `C` with the stated symmetries (see `exact_pair_force` for the intended meaning, under which the second
term is what the projected interaction misses). -/
theorem projected_pair_force {W Γ : Matrix (X × X) (X × X) ℂ} (hW : W.IsHermitian) (hΓ : Γ.IsHermitian)
    (u uw : X → σ → ℂ) (F B C : X → X → X → X → ℂ) (hF : ∀ q r s t, conj (F q r s t) = F s t q r)
    (hBC : ∀ q r s t, conj (B q r s t) = C s t q r) :
    (-I * ∑ p, ∑ q, pairTerm W Γ p q * ((ov (u q) (uw p) - ov (uw q) (u p)) / (2 * I))).re
      = -(∑ q, ∑ r, ∑ s, ∑ t, Γ (s, t) (q, r) * F q r s t).re
        + 2 * (∑ q, ∑ r, ∑ s, ∑ t, Γ (s, t) (q, r)
            * ((∑ p, (ov (u q) (uw p) - ov (uw q) (u p)) / (2 * I) * W (p, r) (s, t))
              - (F q r s t + B q r s t - C q r s t) / (2 * I))).im := by
  have ho : ∀ q p, conj ((ov (u q) (uw p) - ov (uw q) (u p)) / (2 * I))
      = (ov (u p) (uw q) - ov (uw p) (u q)) / (2 * I) := by
    intro q p
    simp only [map_div₀, map_sub, map_mul, conj_ov, conj_I, map_ofNat]
    rw [mul_neg, div_neg, ← neg_div, neg_sub]
  rw [re_pairTerm hW hΓ (fun q p => (ov (u q) (uw p) - ov (uw q) (u p)) / (2 * I)) ho,
    ← exact_pair_force hΓ F B C hF hBC]
  simp only [mul_sub (Γ _ _), sum_sub_distrib, sub_im]
  ring

/-- The two forms of the two-body term in the force balance agree: against a Hermitian rate, the imaginary part
with `φ†∂φ` equals the real part with the symmetrised form. -/
theorem im_pairTerm_eq {W Γ : Matrix (X × X) (X × X) ℂ} (hW : W.IsHermitian) (hΓ : Γ.IsHermitian)
    (u uw : X → σ → ℂ) :
    (-I * ∑ p, ∑ q, pairTerm W Γ p q * ov (u q) (uw p)).im
      = (-I * ∑ p, ∑ q, pairTerm W Γ p q * ((ov (u q) (uw p) - ov (uw q) (u p)) / (2 * I))).re := by
  have hw : ∀ a b, conj (W a b) = W b a := fun a b => hW.apply b a
  have hg : ∀ a b, conj (Γ a b) = Γ b a := fun a b => hΓ.apply b a
  have anti : ∀ p q, conj (pairTerm W Γ p q) = -pairTerm W Γ q p := by
    intro p q
    unfold pairTerm
    simp only [map_sum, map_sub, map_mul, hw, hg, ← sum_neg_distrib]
    -- exchange the summed indices `r` with the outer ones
    have a : ∑ r, ∑ s, ∑ t, (W (s, t) (p, r) * Γ (q, r) (s, t) - Γ (s, t) (p, r) * W (q, r) (s, t))
        = ∑ r, ∑ s, ∑ t, -(W (q, r) (s, t) * Γ (s, t) (p, r) - Γ (q, r) (s, t) * W (s, t) (p, r)) :=
      sum_congr rfl fun r _ => sum_congr rfl fun s _ => sum_congr rfl fun t _ => by ring
    exact a
  obtain ⟨S, eS⟩ : ∃ S : ℂ, S = ∑ p, ∑ q, pairTerm W Γ p q * ov (u q) (uw p) := ⟨_, rfl⟩
  have cS : conj S = -∑ p, ∑ q, pairTerm W Γ p q * ov (uw q) (u p) := by
    rw [eS]
    simp only [map_sum, map_mul, anti, conj_ov, neg_mul, sum_neg_distrib]
    rw [sum_comm]
  have e : ∑ p, ∑ q, pairTerm W Γ p q * ((ov (u q) (uw p) - ov (uw q) (u p)) / (2 * I))
      = (S + conj S) / (2 * I) := by
    rw [cS, ← sub_eq_add_neg, eS]
    simp only [← sum_sub_distrib, sum_div, mul_div_assoc', mul_sub]
  rw [← eS, e, add_conj]
  have v : -I * (((2 * S.re : ℝ) : ℂ) / (2 * I)) = ((-S.re : ℝ) : ℂ) := by
    push_cast
    field_simp
  rw [v, ofReal_re, neg_mul, neg_im, I_mul_im]

/-- **Many electrons in orbitals, local force balance** (canonical tensor), with the two-body term written through the
two-particle matrix. The residual `r` is defined by the equation `heq` of the orbitals; `F`, `B`, `C` are any numbers
with the symmetries of `exact_pair_force`. -/
theorem manyElectron_force {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {c : ℝ} {e : κ → E}
    [DecidableEq X] {α : κ → Matrix σ σ ℂ} {M : ℝ × E → Matrix σ σ ℂ} {φ r : X → σ → ℝ × E → ℂ} {K : Matrix X X ℂ}
    {n : ℕ} {Ψ : ℝ → (Fin (n + 2) → X) → ℂ} {W : Matrix (X × X) (X × X) ℂ} (t : ℝ) (y : E) (w : E)
    (hα : ∀ l, (α l).IsHermitian) (hM : (M (t, y)).IsHermitian) (hK : K.IsHermitian) (hW : W.IsHermitian)
    (hMd : ∀ a b, Differentiable ℝ (fun z => M z a b)) (hφ : ∀ p a, ContDiff ℝ 2 (φ p a))
    (hr : ∀ p a, Differentiable ℝ (r p a))
    (horb : ∀ p a z, D ((1, 0) : ℝ × E) (φ p a) z
      = -c * (∑ l, ∑ b, α l a b * D ((0, e l) : ℝ × E) (φ p b) z) - I * (∑ b, M z a b * φ p b z)
        + I * r p a z + I * ∑ s, φ s a z * K s p)
    (hA : Antisym (Ψ t)) (heq : ∀ x, HasDerivAt (fun s => Ψ s x) (-I * manyH K W (n + 2) (Ψ t) x) t)
    (F B C : X → X → X → X → ℂ) (hF : ∀ q r s t, conj (F q r s t) = F s t q r)
    (hBC : ∀ q r s t, conj (B q r s t) = C s t q r) :
    D ((1, 0) : ℝ × E) (fun z => (∑ p, ∑ q, rdm1 (Ψ z.1) p q
          * ov (fun a => φ q a z) (fun a => D ((0, w) : ℝ × E) (φ p a) z)).im) (t, y)
        + ∑ l, D ((0, e l) : ℝ × E) (fun z => ((c : ℂ) * ∑ p, ∑ q, rdm1 (Ψ z.1) p q
          * bil (α l) (fun a => φ q a z) (fun a => D ((0, w) : ℝ × E) (φ p a) z)).im) (t, y)
      = -(∑ p, ∑ q, rdm1 (Ψ t) p q * bil (Matrix.of fun a b => D ((0, w) : ℝ × E) (fun z => M z a b) (t, y))
            (fun a => φ q a (t, y)) (fun a => φ p a (t, y))).re
        + (∑ p, ∑ q, rdm1 (Ψ t) p q
            * (ov (fun a => φ q a (t, y)) (fun a => D ((0, w) : ℝ × E) (r p a) (t, y))
              - ov (fun a => r q a (t, y)) (fun a => D ((0, w) : ℝ × E) (φ p a) (t, y)))).re
        + (-(∑ q, ∑ r', ∑ s, ∑ u, rdm2 (Ψ t) (s, u) (q, r') * F q r' s u).re
          + 2 * (∑ q, ∑ r', ∑ s, ∑ u, rdm2 (Ψ t) (s, u) (q, r')
              * ((∑ p, (ov (fun a => φ q a (t, y)) (fun a => D ((0, w) : ℝ × E) (φ p a) (t, y))
                      - ov (fun a => D ((0, w) : ℝ × E) (φ q a) (t, y)) (fun a => φ p a (t, y))) / (2 * I)
                    * W (p, r') (s, u))
                - (F q r' s u + B q r' s u - C q r' s u) / (2 * I))).im) := by
  have d : ∀ p q, HasFDerivAt (fun z : ℝ × E => rdm1 (Ψ z.1) p q)
      ((ContinuousLinearMap.fst ℝ ℝ E).smulRight
        (-I * ((K * rdm1 (Ψ t) - rdm1 (Ψ t) * K) p q + pairTerm W (rdm2 (Ψ t)) p q))) (t, y) := by
    intro p q
    have k := (hasDerivAt_rdm1 hK hW Ψ t hA heq p q).hasFDerivAt
    refine (k.comp (t, y) (hasFDerivAt_fst (𝕜 := ℝ) (E := ℝ) (F := E))).congr_fderiv ?_
    ext <;> simp
  have h2 : (rdm2 (Ψ t)).IsHermitian := (rdm2_posSemidef (Ψ t)).isHermitian
  have k := projected_force (c := c) (τ := ((1, 0) : ℝ × E)) (w := (0, w)) (e := fun l => ((0, e l) : ℝ × E))
    (α := α) (M := M) (φ := φ) (r := r) (γ := fun p q z => rdm1 (Ψ z.1) p q) (K := K)
    (T := Matrix.of fun p q => pairTerm W (rdm2 (Ψ t)) p q) (x := (t, y)) hα hM hK hMd hφ hr horb
    (fun p q => (d p q).differentiableAt)
    (fun p q l => by unfold D; rw [(d p q).fderiv]; simp)
    (fun p q => by unfold D; rw [(d p q).fderiv]; simp [Matrix.mul_apply])
  rw [k]
  congr 1
  simp only [of_apply]
  rw [im_pairTerm_eq hW h2, projected_pair_force hW h2 _ _ F B C hF hBC]

/-- **Force on a box for many electrons in orbitals**: the momentum along `w` in the box changes at the rate of the
integral of the one-body force, the residual defect and the two-body term of the two-particle matrix, minus the flux
of momentum through the faces. -/
theorem manyElectron_momentum_box {m : ℕ} [DecidableEq X] {c : ℝ}
    {α : Fin (m + 1) → Matrix σ σ ℂ} {M : ℝ × (Fin (m + 1) → ℝ) → Matrix σ σ ℂ}
    {φ r : X → σ → ℝ × (Fin (m + 1) → ℝ) → ℂ} {K : Matrix X X ℂ} {n : ℕ} {Ψ : ℝ → (Fin (n + 2) → X) → ℂ}
    {W : Matrix (X × X) (X × X) ℂ} (w : Fin (m + 1) → ℝ)
    (hα : ∀ l, (α l).IsHermitian) (hM : ∀ z, (M z).IsHermitian) (hK : K.IsHermitian) (hW : W.IsHermitian)
    (hMd : ∀ a b, Differentiable ℝ (fun z => M z a b)) (hφ : ∀ p a, ContDiff ℝ 2 (φ p a))
    (hr : ∀ p a, Differentiable ℝ (r p a))
    (horb : ∀ p a z, D ((1, 0) : ℝ × (Fin (m + 1) → ℝ)) (φ p a) z
      = -c * (∑ l, ∑ b, α l a b * D ((0, Pi.single l 1) : ℝ × (Fin (m + 1) → ℝ)) (φ p b) z)
        - I * (∑ b, M z a b * φ p b z) + I * r p a z + I * ∑ s, φ s a z * K s p)
    (hA : ∀ t, Antisym (Ψ t)) (heq : ∀ t x, HasDerivAt (fun s => Ψ s x) (-I * manyH K W (n + 2) (Ψ t) x) t)
    (g : ℝ × (Fin (m + 1) → ℝ) → ℝ)
    (hgdef : g = fun z => (∑ p, ∑ q, rdm1 (Ψ z.1) p q
      * ov (fun a => φ q a z) (fun a => D ((0, w) : ℝ × (Fin (m + 1) → ℝ)) (φ p a) z)).im)
    (Fl : Fin (m + 1) → ℝ × (Fin (m + 1) → ℝ) → ℝ)
    (hFldef : Fl = fun l z => ((c : ℂ) * ∑ p, ∑ q, rdm1 (Ψ z.1) p q
      * bil (α l) (fun a => φ q a z) (fun a => D ((0, w) : ℝ × (Fin (m + 1) → ℝ)) (φ p a) z)).im)
    (hg : ContDiff ℝ 1 g) (hFl : ∀ i, ContDiff ℝ 1 (Fl i))
    (lo hi : Fin (m + 1) → ℝ) (hab : lo ≤ hi) (t : ℝ) :
    HasDerivAt (fun s => ∫ x in Set.Icc lo hi, g (s, x))
      ((∫ x in Set.Icc lo hi,
          (-(∑ p, ∑ q, rdm1 (Ψ t) p q
              * bil (Matrix.of fun a b => D ((0, w) : ℝ × (Fin (m + 1) → ℝ)) (fun z => M z a b) (t, x))
                (fun a => φ q a (t, x)) (fun a => φ p a (t, x))).re
            + (∑ p, ∑ q, rdm1 (Ψ t) p q
                * (ov (fun a => φ q a (t, x)) (fun a => D ((0, w) : ℝ × (Fin (m + 1) → ℝ)) (r p a) (t, x))
                  - ov (fun a => r q a (t, x))
                    (fun a => D ((0, w) : ℝ × (Fin (m + 1) → ℝ)) (φ p a) (t, x)))).re
            + (-I * ∑ p, ∑ q, pairTerm W (rdm2 (Ψ t)) p q
                * ov (fun a => φ q a (t, x))
                  (fun a => D ((0, w) : ℝ × (Fin (m + 1) → ℝ)) (φ p a) (t, x))).im))
        - AimProofs.Open.boxFlux lo hi (fun i x => Fl i (t, x))) t := by
  refine source_balance_box g (fun z => -(∑ p, ∑ q, rdm1 (Ψ z.1) p q
        * bil (Matrix.of fun a b => D ((0, w) : ℝ × (Fin (m + 1) → ℝ)) (fun y => M y a b) z)
          (fun a => φ q a z) (fun a => φ p a z)).re
      + (∑ p, ∑ q, rdm1 (Ψ z.1) p q
          * (ov (fun a => φ q a z) (fun a => D ((0, w) : ℝ × (Fin (m + 1) → ℝ)) (r p a) z)
            - ov (fun a => r q a z) (fun a => D ((0, w) : ℝ × (Fin (m + 1) → ℝ)) (φ p a) z))).re
      + (-I * ∑ p, ∑ q, pairTerm W (rdm2 (Ψ z.1)) p q
          * ov (fun a => φ q a z) (fun a => D ((0, w) : ℝ × (Fin (m + 1) → ℝ)) (φ p a) z)).im)
    Fl hg hFl lo hi hab t fun x _ => ?_
  have d : ∀ p q, HasFDerivAt (fun z : ℝ × (Fin (m + 1) → ℝ) => rdm1 (Ψ z.1) p q)
      ((ContinuousLinearMap.fst ℝ ℝ (Fin (m + 1) → ℝ)).smulRight
        (-I * ((K * rdm1 (Ψ t) - rdm1 (Ψ t) * K) p q + pairTerm W (rdm2 (Ψ t)) p q))) (t, x) := by
    intro p q
    have k := (hasDerivAt_rdm1 hK hW Ψ t (hA t) (heq t) p q).hasFDerivAt
    refine (k.comp (t, x) (hasFDerivAt_fst (𝕜 := ℝ) (E := ℝ) (F := Fin (m + 1) → ℝ))).congr_fderiv ?_
    ext <;> simp
  have k := projected_force (c := c) (τ := ((1, 0) : ℝ × (Fin (m + 1) → ℝ))) (w := (0, w))
    (e := fun l => ((0, Pi.single l 1) : ℝ × (Fin (m + 1) → ℝ))) (α := α) (M := M) (φ := φ) (r := r)
    (γ := fun p q z => rdm1 (Ψ z.1) p q) (K := K) (T := Matrix.of fun p q => pairTerm W (rdm2 (Ψ t)) p q)
    (x := (t, x)) hα (hM _) hK hMd hφ hr horb (fun p q => (d p q).differentiableAt)
    (fun p q l => by unfold D; rw [(d p q).fderiv]; simp)
    (fun p q => by unfold D; rw [(d p q).fderiv]; simp [Matrix.mul_apply])
  rw [hgdef, hFldef]
  simp only [of_apply] at k
  exact k

end AimProofs.ManyBody
