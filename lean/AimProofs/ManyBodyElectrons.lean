/- Copyright (C) 2026 Eric Brown -/
/-
One-particle laws of a many-electron wave function: the configuration-space laws of `Config` with all particles but
one integrated out (`Marginal`), the pair terms in the force, and the Dirac matrices of `N` electrons with the
Hermiticity of the Coulomb-Breit pair operator.

`P = Q × Y`: `Q` holds time and the position of the particle kept, `Y` the positions of the others. The spatial
directions are `e1 i` (kept particle) and `e2 l` (others). The regularity needed is `DomC1` for the quantities
named; it is assumed, not derived from the wave equation.
-/
import Mathlib.MeasureTheory.Integral.Prod
import Mathlib.MeasureTheory.Constructions.Pi
import Mathlib.Analysis.Calculus.BumpFunction.FiniteDimension
import AimProofs.ManyBodyRegions

open MeasureTheory Set Complex ComplexConjugate Matrix Filter
open scoped Topology
open AimProofs.Open

namespace AimProofs.ManyBody

section general

variable {Q Y : Type*} [NormedAddCommGroup Q] [NormedSpace ℝ Q] [FiniteDimensional ℝ Q]
  [NormedAddCommGroup Y] [NormedSpace ℝ Y] [FiniteDimensional ℝ Y] [MeasurableSpace Y] [BorelSpace Y]
  {μ : Measure Y} [μ.IsAddHaarMeasure] {σ α β : Type*} [Fintype σ] [Fintype α] [Fintype β]

/-- The spatial directions of the configuration space `Q × Y`. -/
def dirs (e1 : α → Q) (e2 : β → Y) : α ⊕ β → Q × Y :=
  Sum.elim (fun i => (e1 i, 0)) (fun l => (0, e2 l))

theorem DomC1.neg {f : Q × Y → ℝ} (hf : DomC1 μ f) : DomC1 μ (fun p => -f p) := by
  refine ⟨hf.contDiff.neg, fun q => ?_⟩
  obtain ⟨U, hU, g, hg, h⟩ := hf.dom q
  exact ⟨U, hU, g, hg, fun q' hq' y => by simpa [fderiv_fun_neg] using h q' hq' y⟩

/-- A continuously differentiable field that vanishes outside a compact set of removed coordinates is dominated. -/
theorem domC1_of_compact {f : Q × Y → ℝ} (hf : ContDiff ℝ 1 f) (K : Set Y) (hK : IsCompact K)
    (hz : ∀ q y, y ∉ K → f (q, y) = 0) : DomC1 μ f := by
  refine ⟨hf, fun q => ?_⟩
  have hB := isCompact_closedBall q 1
  obtain ⟨M, hM⟩ := (hB.prod hK).exists_bound_of_continuousOn hf.continuous.continuousOn
  obtain ⟨N, hN⟩ := (hB.prod hK).exists_bound_of_continuousOn (hf.continuous_fderiv one_ne_zero).continuousOn
  refine ⟨Metric.ball q 1, Metric.ball_mem_nhds q one_pos, K.indicator fun _ => max (max M N) 0, ?_,
    fun q' hq' y => ?_⟩
  · exact (integrableOn_const (hK.measure_lt_top.ne)).integrable_indicator hK.measurableSet
  by_cases hy : y ∈ K
  · rw [indicator_of_mem hy]
    have m : (q', y) ∈ Metric.closedBall q 1 ×ˢ K := ⟨Metric.ball_subset_closedBall hq', hy⟩
    exact ⟨(hM _ m).trans ((le_max_left M N).trans (le_max_left _ _)),
      (hN _ m).trans ((le_max_right M N).trans (le_max_left _ _))⟩
  · rw [indicator_of_notMem hy]
    have o : IsOpen {p : Q × Y | p.2 ∉ K} := hK.isClosed.isOpen_compl.preimage continuous_snd
    have e : f =ᶠ[𝓝 (q', y)] fun _ => 0 := by
      filter_upwards [o.mem_nhds hy] with p hp
      exact hz p.1 p.2 hp
    rw [hz q' y hy, e.fderiv_eq]
    simp

/-- **One-particle continuity** from a first-order wave equation of all the particles with any Hermitian
multiplication operator `M`: the density with the removed coordinates integrated out and its current are conserved,
where the stated regularity holds. -/
theorem dirac_marginal_continuity {τ1 : Q} {e1 : α → Q} {e2 : β → Y} {c : ℝ} {a : α ⊕ β → Matrix σ σ ℂ}
    {M : Q × Y → Matrix σ σ ℂ} {Ψ : σ → Q × Y → ℂ} (ha : ∀ l, (a l).IsHermitian) (hM : ∀ p, (M p).IsHermitian)
    (hΨ : ∀ s, Differentiable ℝ (Ψ s)) (h : FirstOrderEq (τ1, 0) (dirs e1 e2) c a M Ψ)
    (hd : DomC1 μ (cdens Ψ)) (hj : ∀ l, DomC1 μ (ccur c a Ψ l)) (q : Q) :
    D τ1 (marg μ (cdens Ψ)) q + ∑ i, D (e1 i) (marg μ (ccur c a Ψ (Sum.inl i))) q = 0 := by
  have k := marginal_law (μ := μ) (ι := Option α) (κ := β) (fun o => o.elim τ1 e1) e2
    (fun o => o.elim (cdens Ψ) fun i => ccur c a Ψ (Sum.inl i)) (fun l => ccur c a Ψ (Sum.inr l)) (fun _ => 0)
    (fun o => by cases o; exacts [hd, hj _]) (fun l => hj _) (fun p => by
      have z := firstOrder_continuity ha hM hΨ h p
      rw [Fintype.sum_sum_type] at z
      rw [Fintype.sum_option]
      simp only [Option.elim, dirs, Sum.elim_inl, Sum.elim_inr] at z ⊢
      rw [add_assoc]
      exact z) q
  rw [Fintype.sum_option] at k
  simpa using k

/-- **One-particle force balance** from the same equation, along a direction `w` of the kept particle: momentum
density, momentum flux (canonical tensor) and the force density integrated over the others. -/
theorem dirac_marginal_force {τ1 w : Q} {e1 : α → Q} {e2 : β → Y} {c : ℝ} {a : α ⊕ β → Matrix σ σ ℂ}
    {M : Q × Y → Matrix σ σ ℂ} {Ψ : σ → Q × Y → ℂ} (ha : ∀ l, (a l).IsHermitian) (hM : ∀ p, (M p).IsHermitian)
    (hMd : ∀ s s', Differentiable ℝ (fun p => M p s s')) (hΨ : ∀ s, ContDiff ℝ 2 (Ψ s))
    (h : FirstOrderEq (τ1, 0) (dirs e1 e2) c a M Ψ)
    (hg : DomC1 μ (cmom Ψ (w, 0))) (hf : ∀ l, DomC1 μ (cflux c a Ψ (w, 0) l)) (q : Q) :
    D τ1 (marg μ (cmom Ψ (w, 0))) q + ∑ i, D (e1 i) (marg μ (cflux c a Ψ (w, 0) (Sum.inl i))) q
      = ∫ y, cforce M Ψ (w, 0) (q, y) ∂μ := by
  have k := marginal_law (μ := μ) (ι := Option α) (κ := β) (fun o => o.elim τ1 e1) e2
    (fun o => o.elim (cmom Ψ (w, 0)) fun i => cflux c a Ψ (w, 0) (Sum.inl i))
    (fun l => cflux c a Ψ (w, 0) (Sum.inr l)) (cforce M Ψ (w, 0))
    (fun o => by cases o; exacts [hg, hf _]) (fun l => hf _) (fun p => by
      have z := firstOrder_force ha hM hMd hΨ h (w, 0) p
      rw [Fintype.sum_sum_type] at z
      rw [Fintype.sum_option]
      simp only [Option.elim, dirs, Sum.elim_inl, Sum.elim_inr] at z ⊢
      rw [add_assoc]
      exact z) q
  rw [Fintype.sum_option] at k
  simpa using k

/-- One-particle continuity of the many-particle Schroedinger equation. -/
theorem schroedinger_marginal_continuity {τ1 : Q} {e1 : α → Q} {e2 : β → Y} {V : Q × Y → ℝ} {ψ : σ → Q × Y → ℂ}
    (hψ : ∀ s, ContDiff ℝ 2 (ψ s)) (h : SchroedingerEq (τ1, 0) (dirs e1 e2) V ψ)
    (hd : DomC1 μ (cdens ψ)) (hj : ∀ l, DomC1 μ (scur (dirs e1 e2) ψ l)) (q : Q) :
    D τ1 (marg μ (cdens ψ)) q + ∑ i, D (e1 i) (marg μ (scur (dirs e1 e2) ψ (Sum.inl i))) q = 0 := by
  have k := marginal_law (μ := μ) (ι := Option α) (κ := β) (fun o => o.elim τ1 e1) e2
    (fun o => o.elim (cdens ψ) fun i => scur (dirs e1 e2) ψ (Sum.inl i))
    (fun l => scur (dirs e1 e2) ψ (Sum.inr l)) (fun _ => 0)
    (fun o => by cases o; exacts [hd, hj _]) (fun l => hj _) (fun p => by
      have z := schroedinger_continuity hψ h p
      rw [Fintype.sum_sum_type] at z
      rw [Fintype.sum_option]
      simp only [Option.elim, dirs, Sum.elim_inl, Sum.elim_inr] at z ⊢
      rw [add_assoc]
      exact z) q
  rw [Fintype.sum_option] at k
  simpa using k

theorem D_neg {P : Type*} [NormedAddCommGroup P] [NormedSpace ℝ P] (v : P) (f : P → ℝ) (p : P) :
    D v (fun q => -f q) p = -D v f p := by
  unfold D
  rw [fderiv_fun_neg]
  rfl

/-- **One-particle force balance** of the many-particle Schroedinger equation: `∂_τ J_w - ∑ᵢ ∂ᵢ Σ_wi = -∫ ρ_N ∂_w V`,
with `Σ` the configuration stress integrated over the other particles. -/
theorem schroedinger_marginal_force {τ1 w : Q} {e1 : α → Q} {e2 : β → Y} {V : Q × Y → ℝ} {ψ : σ → Q × Y → ℂ}
    (hψ : ∀ s, ContDiff ℝ 3 (ψ s)) (hV : Differentiable ℝ V) (h : SchroedingerEq (τ1, 0) (dirs e1 e2) V ψ)
    (hg : DomC1 μ (cmom ψ (w, 0))) (hs : ∀ l, DomC1 μ (sstress (dirs e1 e2) ψ (w, 0) l)) (q : Q) :
    D τ1 (marg μ (cmom ψ (w, 0))) q
        - ∑ i, D (e1 i) (marg μ (sstress (dirs e1 e2) ψ (w, 0) (Sum.inl i))) q
      = -∫ y, cdens ψ (q, y) * D (w, 0) V (q, y) ∂μ := by
  have k := marginal_law (μ := μ) (ι := Option α) (κ := β) (fun o => o.elim τ1 e1) e2
    (fun o => o.elim (cmom ψ (w, 0)) fun i p => -sstress (dirs e1 e2) ψ (w, 0) (Sum.inl i) p)
    (fun l p => -sstress (dirs e1 e2) ψ (w, 0) (Sum.inr l) p) (fun p => -(cdens ψ p * D (w, 0) V p))
    (fun o => by cases o; exacts [hg, (hs _).neg]) (fun l => (hs _).neg) (fun p => by
      have z := schroedinger_force hψ hV h (w, 0) p
      rw [Fintype.sum_sum_type] at z
      rw [Fintype.sum_option]
      simp only [Option.elim, dirs, Sum.elim_inl, Sum.elim_inr, D_neg, Finset.sum_neg_distrib] at z ⊢
      linear_combination z) q
  rw [Fintype.sum_option, integral_neg] at k
  have m : ∀ i, marg μ (fun p => -sstress (dirs e1 e2) ψ (w, 0) (Sum.inl i) p)
      = fun q => -marg μ (sstress (dirs e1 e2) ψ (w, 0) (Sum.inl i)) q := fun i => funext fun q => integral_neg _
  simp only [Option.elim, m, D_neg, Finset.sum_neg_distrib] at k
  rw [sub_eq_add_neg]
  exact k

end general

/-! ### Box forms for the kept particle -/

section box

variable {n : ℕ} {Y : Type*} [NormedAddCommGroup Y] [NormedSpace ℝ Y] [FiniteDimensional ℝ Y] [MeasurableSpace Y]
  [BorelSpace Y] {μ : Measure Y} [μ.IsAddHaarMeasure] {σ β : Type*} [Fintype σ] [Fintype β]

/-- Spacetime directions of the kept particle: `(0, eᵢ)`. -/
def spaceDir (i : Fin (n + 1)) : ℝ × (Fin (n + 1) → ℝ) :=
  (0, Pi.single i 1)

/-- **Population of a box, unprojected Dirac equation of all electrons**: it changes at the rate minus the flux of
the one-particle current. -/
theorem dirac_population_box {e2 : β → Y} {c : ℝ} {a : Fin (n + 1) ⊕ β → Matrix σ σ ℂ}
    {M : (ℝ × (Fin (n + 1) → ℝ)) × Y → Matrix σ σ ℂ} {Ψ : σ → (ℝ × (Fin (n + 1) → ℝ)) × Y → ℂ}
    (ha : ∀ l, (a l).IsHermitian) (hM : ∀ p, (M p).IsHermitian) (hΨ : ∀ s, Differentiable ℝ (Ψ s))
    (h : FirstOrderEq ((1, 0), 0) (dirs spaceDir e2) c a M Ψ)
    (hd : DomC1 μ (cdens Ψ)) (hj : ∀ l, DomC1 μ (ccur c a Ψ l))
    (lo hi : Fin (n + 1) → ℝ) (hab : lo ≤ hi) (t : ℝ) :
    HasDerivAt (fun s => ∫ x in Icc lo hi, marg μ (cdens Ψ) (s, x))
      (-boxFlux lo hi (fun i x => marg μ (ccur c a Ψ (Sum.inl i)) (t, x))) t :=
  balance_box _ _ hd.contDiff_marg (fun i => (hj _).contDiff_marg) lo hi hab t fun x _ =>
    dirac_marginal_continuity (τ1 := (1, 0)) (e1 := spaceDir) ha hM hΨ h hd hj (t, x)

/-- **Force on a box, unprojected Dirac equation of all electrons** (canonical tensor): the momentum in the box
changes at the rate of the integrated force density minus the flux of momentum. -/
theorem dirac_force_box {e2 : β → Y} {c : ℝ} {a : Fin (n + 1) ⊕ β → Matrix σ σ ℂ}
    {M : (ℝ × (Fin (n + 1) → ℝ)) × Y → Matrix σ σ ℂ} {Ψ : σ → (ℝ × (Fin (n + 1) → ℝ)) × Y → ℂ}
    (ha : ∀ l, (a l).IsHermitian) (hM : ∀ p, (M p).IsHermitian) (hMd : ∀ s s', Differentiable ℝ (fun p => M p s s'))
    (hΨ : ∀ s, ContDiff ℝ 2 (Ψ s)) (h : FirstOrderEq ((1, 0), 0) (dirs spaceDir e2) c a M Ψ) (k : Fin (n + 1))
    (hg : DomC1 μ (cmom Ψ (spaceDir k, 0))) (hf : ∀ l, DomC1 μ (cflux c a Ψ (spaceDir k, 0) l))
    (lo hi : Fin (n + 1) → ℝ) (hab : lo ≤ hi) (t : ℝ) :
    HasDerivAt (fun s => ∫ x in Icc lo hi, marg μ (cmom Ψ (spaceDir k, 0)) (s, x))
      ((∫ x in Icc lo hi, ∫ y, cforce M Ψ (spaceDir k, 0) ((t, x), y) ∂μ)
        - boxFlux lo hi (fun i x => marg μ (cflux c a Ψ (spaceDir k, 0) (Sum.inl i)) (t, x))) t :=
  source_balance_box _ (fun q => ∫ y, cforce M Ψ (spaceDir k, 0) (q, y) ∂μ) _ hg.contDiff_marg
    (fun i => (hf _).contDiff_marg) lo hi hab t fun x _ =>
      dirac_marginal_force (τ1 := (1, 0)) (e1 := spaceDir) ha hM hMd hΨ h hg hf (t, x)

/-- **Regional virial of the many-particle Schroedinger equation**, with the whole potential (pair terms included)
inside the force: `d/dt ∫ x·J = ∫ (-∫ρ_N x·∇V - tr Σ) + flux of x·Σ`. -/
theorem schroedinger_virial_box {e2 : β → Y} {V : (ℝ × (Fin (n + 1) → ℝ)) × Y → ℝ}
    {ψ : σ → (ℝ × (Fin (n + 1) → ℝ)) × Y → ℂ} (hψ : ∀ s, ContDiff ℝ 3 (ψ s)) (hV : Differentiable ℝ V)
    (h : SchroedingerEq ((1, 0), 0) (dirs spaceDir e2) V ψ)
    (hg : ∀ k, DomC1 μ (cmom ψ (spaceDir k, 0)))
    (hs : ∀ k l, DomC1 μ (sstress (dirs spaceDir e2) ψ (spaceDir k, 0) l))
    (lo hi : Fin (n + 1) → ℝ) (hab : lo ≤ hi) (t : ℝ) :
    HasDerivAt (fun s => ∫ x in Icc lo hi, ∑ k, x k * marg μ (cmom ψ (spaceDir k, 0)) (s, x))
      ((∫ x in Icc lo hi, ∑ k, (x k * (-∫ y, cdens ψ ((t, x), y) * D (spaceDir k, 0) V ((t, x), y) ∂μ)
          + -marg μ (sstress (dirs spaceDir e2) ψ (spaceDir k, 0) (Sum.inl k)) (t, x)))
        - boxFlux lo hi (fun i x => ∑ k, x k
          * -marg μ (sstress (dirs spaceDir e2) ψ (spaceDir k, 0) (Sum.inl i)) (t, x))) t := by
  refine virial_balance_box (fun k => marg μ (cmom ψ (spaceDir k, 0)))
    (fun k q => -∫ y, cdens ψ (q, y) * D (spaceDir k, 0) V (q, y) ∂μ)
    (fun k i q => -marg μ (sstress (dirs spaceDir e2) ψ (spaceDir k, 0) (Sum.inl i)) q)
    (fun k => (hg k).contDiff_marg) (fun k i => (hs k _).contDiff_marg.neg) lo hi hab t fun k x _ => ?_
  have z := schroedinger_marginal_force (τ1 := (1, 0)) (e1 := spaceDir) hψ hV h (hg k) (hs k) (t, x)
  have m : ∀ i, dx i (fun q => -marg μ (sstress (dirs spaceDir e2) ψ (spaceDir k, 0) (Sum.inl i)) q) (t, x)
      = -D (spaceDir i) (marg μ (sstress (dirs spaceDir e2) ψ (spaceDir k, 0) (Sum.inl i))) (t, x) :=
    fun i => D_neg _ _ _
  simp only [m, Finset.sum_neg_distrib, ← sub_eq_add_neg]
  exact z

end box

/-! ### Pair terms and exchange symmetry -/

/-- If exchanging particles multiplies the wave function by a number of modulus one and permutes the spin indices,
the configuration density at the exchanged point equals the density at the point. -/
theorem cdens_exchange {P σ : Type*} [Fintype σ] (Ψ : σ → P → ℂ) (πs : σ ≃ σ) (πp : P → P) (ε : ℂ) (hε : conj ε * ε = 1)
    (h : ∀ a p, Ψ (πs a) (πp p) = ε * Ψ a p) (p : P) : cdens Ψ (πp p) = cdens Ψ p := by
  unfold cdens
  rw [← Equiv.sum_comp πs (fun a => conj (Ψ a (πp p)) * Ψ a (πp p))]
  congr 1
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [h, map_mul]
  linear_combination (conj (Ψ a p) * Ψ a p) * hε

section pairs

variable {Z : Type*} [MeasureSpace Z] [SigmaFinite (volume : Measure Z)] {n : ℕ}

/-- For a density symmetric in the other particles, each of them contributes the same pair integral. -/
theorem integral_pair_symm (ρ : (Fin (n + 1) → Z) → ℝ) (hρ : ∀ (π : Equiv.Perm (Fin (n + 1))) y, ρ (y ∘ π) = ρ y)
    (f : Z → ℝ) (j : Fin (n + 1)) : ∫ y, ρ y * f (y j) = ∫ y, ρ y * f (y 0) := by
  have mp := volume_measurePreserving_piCongrLeft (fun _ : Fin (n + 1) => Z) (Equiv.swap 0 j)
  rw [← mp.integral_comp' (fun y => ρ y * f (y 0))]
  refine integral_congr_ae (Eventually.of_forall fun y => ?_)
  have e : (MeasurableEquiv.piCongrLeft (fun _ : Fin (n + 1) => Z) (Equiv.swap 0 j)) y = y ∘ Equiv.swap 0 j := by
    funext k
    have a := MeasurableEquiv.piCongrLeft_apply_apply (β := fun _ : Fin (n + 1) => Z) (Equiv.swap 0 j) y
      (Equiv.swap 0 j k)
    rwa [Equiv.swap_apply_self] at a
  change ρ y * f (y j)
    = ρ ((MeasurableEquiv.piCongrLeft (fun _ : Fin (n + 1) => Z) (Equiv.swap 0 j)) y)
      * f ((MeasurableEquiv.piCongrLeft (fun _ : Fin (n + 1) => Z) (Equiv.swap 0 j)) y 0)
  rw [e, hρ, Function.comp_apply, Equiv.swap_apply_left]

/-- The pair density seen by the kept particle: the number of other particles times the density with one of them at
`z` and the rest integrated out. -/
noncomputable def pairDensity (ρ : (Fin (n + 1) → Z) → ℝ) (z : Z) : ℝ :=
  (n + 1) * ∫ r : Fin n → Z, ρ (Fin.cons z r)

/-- **Pair terms.** For a density symmetric in the `n + 1` other particles, a sum of a one-body function and one pair
function for each of them integrates to the one-body term times the density plus the pair function against the pair
density. -/
theorem integral_pair_terms (ρ : (Fin (n + 1) → Z) → ℝ)
    (hρ : ∀ (π : Equiv.Perm (Fin (n + 1))) y, ρ (y ∘ π) = ρ y) (v : ℝ) (w : Z → ℝ) (hi : Integrable ρ)
    (hw : ∀ j, Integrable (fun y => ρ y * w (y j))) :
    ∫ y, ρ y * (v + ∑ j, w (y j)) = v * (∫ y, ρ y) + ∫ z, w z * pairDensity ρ z := by
  have e : (fun y => ρ y * (v + ∑ j, w (y j))) = fun y => v * ρ y + ∑ j, ρ y * w (y j) := by
    funext y
    rw [mul_add, Finset.mul_sum, mul_comm]
  rw [e, integral_add (hi.const_mul v) (integrable_finsetSum _ fun j _ => hw j), integral_const_mul,
    integral_finsetSum _ fun j _ => hw j]
  simp only [integral_pair_symm ρ hρ w, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
  congr 1
  have mp := (volume_preserving_piFinSuccAbove (fun _ : Fin (n + 1) => Z) 0).symm
  have i2 : Integrable (fun q : Z × (Fin n → Z) => ρ (Fin.cons q.1 q.2) * w q.1) := by
    have k := (mp.integrable_comp_emb (MeasurableEquiv.measurableEmbedding _)).2 (hw 0)
    refine k.congr (Eventually.of_forall fun q => ?_)
    simp [MeasurableEquiv.piFinSuccAbove_symm_apply, Fin.insertNthEquiv, Fin.insertNth_zero']
  have f : ∫ y, ρ y * w (y 0) = ∫ q : Z × (Fin n → Z), ρ (Fin.cons q.1 q.2) * w q.1 := by
    rw [← mp.integral_comp' (fun y => ρ y * w (y 0))]
    refine integral_congr_ae (Eventually.of_forall fun q => ?_)
    simp [MeasurableEquiv.piFinSuccAbove_symm_apply, Fin.insertNthEquiv, Fin.insertNth_zero']
  rw [f, Measure.volume_eq_prod, integral_prod _ (by rwa [← Measure.volume_eq_prod]), ← integral_const_mul]
  refine integral_congr_ae (Eventually.of_forall fun z => ?_)
  simp only [pairDensity, integral_mul_const]
  push_cast
  ring

end pairs

/-! ### The Schroedinger force with pair interactions -/

/-- **One-particle force with pair terms.** If the derivative of the potential along the kept particle's direction
`w` is a one-body term plus one pair term for each of the `n + 1` other particles, and the configuration density is
symmetric in them, the force on the kept particle is the one-body force on its density plus the pair force against the
pair density. -/
theorem schroedinger_pair_force {Q : Type*} [NormedAddCommGroup Q] [NormedSpace ℝ Q] [FiniteDimensional ℝ Q]
    {Z : Type*} [NormedAddCommGroup Z] [NormedSpace ℝ Z] [FiniteDimensional ℝ Z] [MeasureSpace Z] [BorelSpace Z]
    [SigmaFinite (volume : Measure Z)] {n : ℕ} [(volume : Measure (Fin (n + 1) → Z)).IsAddHaarMeasure]
    {σ α β : Type*} [Fintype σ] [Fintype α] [Fintype β] {τ1 w : Q} {e1 : α → Q} {e2 : β → Fin (n + 1) → Z}
    {V : Q × (Fin (n + 1) → Z) → ℝ} {ψ : σ → Q × (Fin (n + 1) → Z) → ℂ}
    (hψ : ∀ s, ContDiff ℝ 3 (ψ s)) (hV : Differentiable ℝ V) (h : SchroedingerEq (τ1, 0) (dirs e1 e2) V ψ)
    (hg : DomC1 volume (cmom ψ (w, 0))) (hs : ∀ l, DomC1 volume (sstress (dirs e1 e2) ψ (w, 0) l)) (q : Q)
    (dv : ℝ) (dw : Z → ℝ) (split : ∀ y, D (w, 0) V (q, y) = dv + ∑ j, dw (y j))
    (symm : ∀ (π : Equiv.Perm (Fin (n + 1))) y, cdens ψ (q, y ∘ π) = cdens ψ (q, y))
    (int : Integrable (fun y => cdens ψ (q, y))) (intw : ∀ j, Integrable (fun y => cdens ψ (q, y) * dw (y j))) :
    D τ1 (marg volume (cmom ψ (w, 0))) q
        - ∑ i, D (e1 i) (marg volume (sstress (dirs e1 e2) ψ (w, 0) (Sum.inl i))) q
      = -(dv * marg volume (cdens ψ) q + ∫ z, dw z * pairDensity (fun y => cdens ψ (q, y)) z) := by
  rw [schroedinger_marginal_force hψ hV h hg hs q]
  simp only [split]
  rw [integral_pair_terms (fun y => cdens ψ (q, y)) symm dv dw int intw]
  rfl

/-! ### The Dirac matrices of N electrons -/

section matrices

variable {N : ℕ} {s : Type*} [Fintype s] [DecidableEq s]

/-- The matrix `A` acting on the spinor index of electron `i`. -/
def onElectron (i : Fin N) (A : Matrix s s ℂ) : Matrix (Fin N → s) (Fin N → s) ℂ :=
  Matrix.of fun a b => if ∀ j, j ≠ i → a j = b j then A (a i) (b i) else 0

theorem isHermitian_onElectron (i : Fin N) {A : Matrix s s ℂ} (hA : A.IsHermitian) :
    (onElectron i A).IsHermitian := by
  refine Matrix.IsHermitian.ext fun a b => ?_
  simp only [onElectron, of_apply]
  have c : (∀ j, j ≠ i → b j = a j) ↔ (∀ j, j ≠ i → a j = b j) :=
    ⟨fun h j hj => (h j hj).symm, fun h j hj => (h j hj).symm⟩
  by_cases h : ∀ j, j ≠ i → a j = b j
  · rw [if_pos (c.2 h), if_pos h, hA.apply]
  · rw [if_neg (mt c.1 h), if_neg h, star_zero]

theorem onElectron_mul_apply {i k : Fin N} (hik : i ≠ k) (A B : Matrix s s ℂ) (a b : Fin N → s) :
    (onElectron i A * onElectron k B) a b
      = if ∀ j, j ≠ i → j ≠ k → a j = b j then A (a i) (b i) * B (a k) (b k) else 0 := by
  rw [Matrix.mul_apply, Finset.sum_eq_single (Function.update a i (b i))]
  · have h1 : ∀ j, j ≠ i → a j = Function.update a i (b i) j := fun j hj => (Function.update_of_ne hj _ _).symm
    have h2 : (∀ j, j ≠ k → Function.update a i (b i) j = b j) ↔ (∀ j, j ≠ i → j ≠ k → a j = b j) := by
      refine ⟨fun h j hi hk => ?_, fun h j hk => ?_⟩
      · rw [← h j hk, Function.update_of_ne hi]
      · by_cases hi : j = i
        · rw [hi, Function.update_self]
        · rw [Function.update_of_ne hi]; exact h j hi hk
    simp only [onElectron, of_apply, if_pos h1, Function.update_self, h2, Function.update_of_ne hik.symm, mul_ite,
      mul_zero]
  · intro c _ hc
    simp only [onElectron, of_apply]
    by_cases h1 : ∀ j, j ≠ i → a j = c j
    · by_cases h2 : ∀ j, j ≠ k → c j = b j
      · refine absurd (funext fun j => ?_) hc
        by_cases hj : j = i
        · rw [hj, Function.update_self]; exact h2 i hik
        · rw [Function.update_of_ne hj]; exact (h1 j hj).symm
      · rw [if_neg h2, mul_zero]
    · rw [if_neg h1, zero_mul]
  · exact fun h => absurd (Finset.mem_univ _) h

theorem commute_onElectron {i k : Fin N} (hik : i ≠ k) (A B : Matrix s s ℂ) :
    Commute (onElectron i A) (onElectron k B) := by
  refine Matrix.ext fun a b => ?_
  rw [onElectron_mul_apply hik, onElectron_mul_apply hik.symm]
  have c : (∀ j, j ≠ i → j ≠ k → a j = b j) ↔ (∀ j, j ≠ k → j ≠ i → a j = b j) :=
    ⟨fun h j x y => h j y x, fun h j x y => h j y x⟩
  simp only [c, mul_comm]

/-- The Coulomb-Breit operator of the pair `(i, k)`: `u (1 - (g/2) ∑_d αᵢ_d αₖ_d - (b/2) (αᵢ·n)(αₖ·n))`, where `u`
is the Coulomb kernel, `n` the unit vector between the electrons, `g` and `b` real switches (`g = b = 1` Breit). -/
noncomputable def breitPair (α : Fin 3 → Matrix s s ℂ) (i k : Fin N) (u g b : ℝ) (n : Fin 3 → ℝ) :
    Matrix (Fin N → s) (Fin N → s) ℂ :=
  (u : ℂ) • (1 - ((g / 2 : ℝ) : ℂ) • ∑ d, onElectron i (α d) * onElectron k (α d)
    - ((b / 2 : ℝ) : ℂ) • (onElectron i (∑ d, (n d : ℂ) • α d) * onElectron k (∑ d, (n d : ℂ) • α d)))

theorem isHermitian_breitPair {α : Fin 3 → Matrix s s ℂ} (hα : ∀ d, (α d).IsHermitian) {i k : Fin N} (hik : i ≠ k)
    (u g b : ℝ) (n : Fin 3 → ℝ) : (breitPair α i k u g b n).IsHermitian := by
  have sa : ∀ r : ℝ, IsSelfAdjoint (r : ℂ) := fun r => Complex.conj_ofReal r
  have prod : ∀ A B : Matrix s s ℂ, A.IsHermitian → B.IsHermitian →
      IsSelfAdjoint (onElectron i A * onElectron k B) := fun A B hA hB =>
    (IsSelfAdjoint.commute_iff (isHermitian_onElectron i hA) (isHermitian_onElectron k hB)).1
      (commute_onElectron hik A B)
  have nα : (∑ d, (n d : ℂ) • α d).IsHermitian := by
    change IsSelfAdjoint _
    exact isSelfAdjoint_sum _ fun d _ => (sa (n d)).smul (hα d)
  change IsSelfAdjoint _
  refine (sa u).smul (((IsSelfAdjoint.one _).sub ((sa _).smul ?_)).sub ((sa _).smul (prod _ _ nα nα)))
  exact isSelfAdjoint_sum _ fun d _ => prod _ _ (hα d) (hα d)

/-- The multiplication operator of `N` electrons: a one-body matrix for each (mass term and external potentials) and
the Coulomb-Breit operator of each pair, with real kernel `u i k` and direction `n i k` at the point. -/
noncomputable def dcbM (α : Fin 3 → Matrix s s ℂ) (h : Fin N → Matrix s s ℂ) (u : Fin N → Fin N → ℝ) (g b : ℝ)
    (n : Fin N → Fin N → Fin 3 → ℝ) : Matrix (Fin N → s) (Fin N → s) ℂ :=
  ∑ i, onElectron i (h i) + ∑ i, ∑ k, if i < k then breitPair α i k (u i k) g b (n i k) else 0

theorem isHermitian_dcbM {α : Fin 3 → Matrix s s ℂ} (hα : ∀ d, (α d).IsHermitian) {h : Fin N → Matrix s s ℂ}
    (hh : ∀ i, (h i).IsHermitian) (u : Fin N → Fin N → ℝ) (g b : ℝ) (n : Fin N → Fin N → Fin 3 → ℝ) :
    (dcbM α h u g b n).IsHermitian := by
  change IsSelfAdjoint _
  unfold dcbM
  refine IsSelfAdjoint.add (isSelfAdjoint_sum _ fun i _ => isHermitian_onElectron i (hh i))
    (isSelfAdjoint_sum _ fun i _ => isSelfAdjoint_sum _ fun k _ => ?_)
  split_ifs with c
  · exact isHermitian_breitPair hα (ne_of_lt c) _ _ _ _
  · exact IsSelfAdjoint.zero _

/-- **Configuration-space continuity for `N` electrons with Coulomb, Gaunt or Breit interaction** (unprojected,
first quantised): with kernels regular where the equation is used, and a smooth solution assumed. -/
theorem dcb_continuity {P : Type*} [NormedAddCommGroup P] [NormedSpace ℝ P] {τ : P} {e : Fin N × Fin 3 → P} {c : ℝ}
    {α : Fin 3 → Matrix s s ℂ} (hα : ∀ d, (α d).IsHermitian) {h : P → Fin N → Matrix s s ℂ}
    (hh : ∀ p i, (h p i).IsHermitian) (u : P → Fin N → Fin N → ℝ) (g b : ℝ) (n : P → Fin N → Fin N → Fin 3 → ℝ)
    {Ψ : (Fin N → s) → P → ℂ} (hΨ : ∀ a, Differentiable ℝ (Ψ a))
    (eq : FirstOrderEq τ e c (fun l => onElectron l.1 (α l.2)) (fun p => dcbM α (h p) (u p) g b (n p)) Ψ) (p : P) :
    D τ (cdens Ψ) p + ∑ l, D (e l) (ccur c (fun l => onElectron l.1 (α l.2)) Ψ l) p = 0 := by
  have ha : ∀ l : Fin N × Fin 3, (onElectron l.1 (α l.2)).IsHermitian := fun l => isHermitian_onElectron l.1 (hα l.2)
  have hm : ∀ q, (dcbM α (h q) (u q) g b (n q)).IsHermitian := fun q => isHermitian_dcbM hα (hh q) (u q) g b (n q)
  exact firstOrder_continuity (τ := τ) (e := e) (c := c) (α := fun l : Fin N × Fin 3 => onElectron l.1 (α l.2))
    (M := fun q => dcbM α (h q) (u q) g b (n q)) (Ψ := Ψ) ha hm hΨ eq p

end matrices

end AimProofs.ManyBody
