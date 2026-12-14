/- Copyright (C) 2026 Eric Brown -/
/-
A function class for point nuclei, and Gauss, zero-flux, `K - G`, force and virial results for it on boxes that
may contain nuclei.

The class asks for classical differentiability away from finitely many points and for growth bounds at them. No
cusp condition is used in this file: the identities below do not need one.

Departure from the approved default (`POSTULATES.md` C4 and C5, finite nuclei): these statements allow point
nuclei. A box is not an atomic basin.

Register entries: F1, F3; C4, C6, E4 where stated.
-/
import AimProofs.CuspsWeak
import AimProofs.CoreComplexKinetic
import AimProofs.CoreLocalForce

open Complex ComplexConjugate Filter MeasureTheory Set
open scoped Topology
open AimProofs.Open (boxFlux)
open AimProofs.Core

namespace AimProofs.Cusps

variable {n : ℕ} {S : Finset (Pt n)} {α β : ℝ}

/-! ### Calculus of singularity bounds -/

section Bounds

variable {E F : Type*} [NormedAddCommGroup E] [NormedAddCommGroup F]

theorem SingBound.of_le {f : Pt n → E} {g : Pt n → F} (h : SingBound S α g) (C : ℝ) (hC : 0 ≤ C)
    (le : ∀ x, x ∉ S → ‖f x‖ ≤ C * ‖g x‖) : SingBound S α f := by
  intro p hp
  obtain ⟨M, hM⟩ := h p hp
  refine ⟨C * M, ?_⟩
  have out : ∀ᶠ x in 𝓝[≠] p, x ∉ S := by
    have cl : IsClosed ((S : Set (Pt n)) \ {p}) := (S.finite_toSet.sdiff).isClosed
    have : ∀ᶠ x in 𝓝 p, x ∉ (S : Set (Pt n)) \ {p} := cl.isOpen_compl.mem_nhds (by simp)
    filter_upwards [this.filter_mono nhdsWithin_le_nhds, self_mem_nhdsWithin] with x h1 h2 h3
    exact h1 ⟨h3, h2⟩
  filter_upwards [hM, out] with x h1 h2
  rw [mul_assoc]
  exact (le x h2).trans (mul_le_mul_of_nonneg_left h1 hC)

theorem SingBound.congr {f g : Pt n → E} (h : SingBound S α g) (e : ∀ x, x ∉ S → f x = g x) :
    SingBound S α f :=
  h.of_le 1 zero_le_one fun x hx => by rw [e x hx, one_mul]

theorem SingBound.add {f g : Pt n → E} (hf : SingBound S α f) (hg : SingBound S α g) :
    SingBound S α (fun x => f x + g x) := by
  intro p hp
  obtain ⟨M, hM⟩ := hf p hp
  obtain ⟨N, hN⟩ := hg p hp
  refine ⟨M + N, ?_⟩
  filter_upwards [hM, hN] with x a b
  rw [add_mul]
  exact (norm_add_le _ _).trans (add_le_add a b)

theorem SingBound.zero : SingBound S α (fun _ => (0 : E)) :=
  fun _ _ => ⟨0, Eventually.of_forall fun _ => by simp⟩

theorem SingBound.sum {ι : Type*} (s : Finset ι) {f : ι → Pt n → E} (h : ∀ i ∈ s, SingBound S α (f i)) :
    SingBound S α (fun x => ∑ i ∈ s, f i x) := by
  classical
  induction s using Finset.induction with
  | empty => simpa using SingBound.zero
  | insert a s ha ih =>
    simp only [Finset.sum_insert ha]
    exact (h a (Finset.mem_insert_self _ _)).add (ih fun i hi => h i (Finset.mem_insert_of_mem hi))

theorem SingBound.mul {𝔸 : Type*} [NormedRing 𝔸] {f g : Pt n → 𝔸} (hf : SingBound S α f)
    (hg : SingBound S β g) : SingBound S (α + β) (fun x => f x * g x) := by
  intro p hp
  obtain ⟨M, hM⟩ := hf p hp
  obtain ⟨N, hN⟩ := hg p hp
  refine ⟨M * N, ?_⟩
  filter_upwards [hM, hN, self_mem_nhdsWithin] with x a b (ne : x ≠ p)
  have r := rad_pos ne
  rw [neg_add, Real.rpow_add r, mul_mul_mul_comm]
  exact (norm_mul_le _ _).trans (mul_le_mul a b (norm_nonneg _) ((norm_nonneg _).trans a))

theorem SingBound.weaken {f : Pt n → E} (hf : SingBound S α f) (h : α ≤ β) : SingBound S β f := by
  intro p hp
  obtain ⟨M, hM⟩ := hf p hp
  refine ⟨max M 0, ?_⟩
  have small : ∀ᶠ x in 𝓝[≠] p, rad p x < 1 :=
    ((tendsto_rad p).eventually_lt_const one_pos).filter_mono nhdsWithin_le_nhds
  filter_upwards [hM, small, self_mem_nhdsWithin] with x a b (ne : x ≠ p)
  have r := rad_pos ne
  refine a.trans ((mul_le_mul_of_nonneg_right (le_max_left M 0) (Real.rpow_nonneg r.le _)).trans
    (mul_le_mul_of_nonneg_left ?_ (le_max_right M 0)))
  exact Real.rpow_le_rpow_of_exponent_ge r b.le (neg_le_neg h)

theorem SingBound.of_continuous {f : Pt n → E} (hf : ∀ p ∈ S, ContinuousAt f p) : SingBound S 0 f := by
  intro p hp
  refine ⟨‖f p‖ + 1, ?_⟩
  have : ∀ᶠ x in 𝓝 p, ‖f x‖ < ‖f p‖ + 1 := (hf p hp).norm.eventually_lt_const (lt_add_one _)
  filter_upwards [this.filter_mono nhdsWithin_le_nhds] with x h
  rw [neg_zero, Real.rpow_zero, mul_one]
  exact h.le

end Bounds

theorem notMem_nhds {x : Pt n} (hx : x ∉ S) : ∀ᶠ y in 𝓝 x, y ∉ S :=
  S.finite_toSet.isClosed.isOpen_compl.mem_nhds hx

theorem ae_notMem (S : Finset (Pt n)) : ∀ᵐ x : Pt n, x ∉ S :=
  (measure_eq_zero_iff_ae_notMem.1 (S.finite_toSet.measure_zero volume)).mono fun _ h => h

/-! ### The class -/

/-- A real function with singular points `S` of strength `β`: twice continuously differentiable away from `S`,
first derivatives `O(r^-β)` and second derivatives `O(r^-(β+1))` at each point of `S`. No condition on the values.
`β = 0` is the cusp class of nonrelativistic point nuclei (bounded gradient). -/
structure Singular (S : Finset (Pt n)) (β : ℝ) (ρ : Pt n → ℝ) : Prop where
  smooth : ∀ x, x ∉ S → ContDiffAt ℝ 2 ρ x
  grad : ∀ i, SingBound S β (pd i ρ)
  hess : ∀ i j, SingBound S (β + 1) (pd i (pd j ρ))

theorem Singular.contDiffAt_grad {ρ : Pt n → ℝ} (h : Singular S β ρ) {x : Pt n} (hx : x ∉ S) (i : Fin (n + 1)) :
    ContDiffAt ℝ 1 (pd i ρ) x :=
  contDiffAt_pd (m := 1) (h.smooth x hx) (by norm_num) i

theorem Singular.continuousAt_lap {ρ : Pt n → ℝ} (h : Singular S β ρ) {x : Pt n} (hx : x ∉ S) :
    ContinuousAt (lap ρ) x := by
  have : lap ρ = fun y => ∑ i, pd i (pd i ρ) y := rfl
  rw [this]
  exact tendsto_finsetSum _ fun i _ =>
    (contDiffAt_pd (m := 0) (h.contDiffAt_grad hx i) (by norm_num) i).continuousAt

theorem Singular.singBound_lap {ρ : Pt n → ℝ} (h : Singular S β ρ) : SingBound S (β + 1) (lap ρ) := by
  have : lap ρ = fun y => ∑ i, pd i (pd i ρ) y := rfl
  rw [this]
  exact SingBound.sum _ fun i _ => h.hess i i

/-- The Laplacian is integrable over every box although it may be unbounded at the points of `S`. -/
theorem Singular.integrableOn_lap {ρ : Pt n → ℝ} (h : Singular S β ρ) (h0 : 0 ≤ β) (hβ : β < n) (a b : Pt n) :
    IntegrableOn (lap ρ) (Icc a b) :=
  integrableOn_of_singBound S (α := β + 1) (by linarith) (by linarith) _ (fun _ hx => h.continuousAt_lap hx)
    h.singBound_lap a b

/-- **Gauss for the point-nucleus class**: the integral of the Laplacian over a box equals the flux of the gradient
through the faces, whatever singular points of the class lie inside. In dimension `n+1`, `β < n` is needed; for
three dimensions `β < 2`.

Hypotheses: `h` is F1; `off` keeps the points off the boundary. Register: C4, F1. -/
theorem Singular.box_gauss {ρ : Pt n → ℝ} (h : Singular S β ρ) (h0 : 0 ≤ β) (hβ : β < n) (a b : Pt n)
    (hab : a ≤ b) (off : OffBoundary S a b) :
    ∫ x in Icc a b, lap ρ x = boxFlux a b (fun i => pd i ρ) :=
  box_gauss_finite S (fun i => pd i ρ) h0 hβ h.grad a b hab off (fun i _ _ hx => h.contDiffAt_grad hx i)
    (h.integrableOn_lap h0 hβ a b)

theorem boxFlux_eq_zero_of_zeroFlux {ρ : Pt n → ℝ} {a b : Pt n} (hflux : ZeroFluxOnFaces ρ a b) :
    boxFlux a b (fun i => pd i ρ) = 0 := by
  unfold boxFlux
  refine Finset.sum_eq_zero fun i _ => ?_
  rw [setIntegral_eq_zero_of_forall_eq_zero fun y hy => ?_,
    setIntegral_eq_zero_of_forall_eq_zero fun y hy => ?_, sub_self]
  · exact (hflux i y hy).1
  · exact (hflux i y hy).2

/-- **Zero flux on the faces** makes the integral of the Laplacian vanish, with point singularities inside.

Hypotheses: `h` is F1; `off` keeps the points off the boundary; `hflux` is zero flux on flat faces.
Register: C4, F1. -/
theorem Singular.integral_lap_eq_zero {ρ : Pt n → ℝ} (h : Singular S β ρ) (h0 : 0 ≤ β) (hβ : β < n) (a b : Pt n)
    (hab : a ≤ b) (off : OffBoundary S a b) (hflux : ZeroFluxOnFaces ρ a b) :
    ∫ x in Icc a b, lap ρ x = 0 := by
  rw [h.box_gauss h0 hβ a b hab off, boxFlux_eq_zero_of_zeroFlux hflux]

/-- The part of space farther than `ε` from every point of `S`. -/
def outside (S : Finset (Pt n)) (ε : ℝ) : Set (Pt n) :=
  {x | ∀ p ∈ S, ε < rad p x}

theorem measurableSet_outside (S : Finset (Pt n)) (ε : ℝ) : MeasurableSet (outside S ε) := by
  have : outside S ε = ⋂ p ∈ S, {x | ε < rad p x} := by
    ext x
    simp [outside]
  rw [this]
  exact S.measurableSet_biInter fun p _ => measurableSet_lt measurable_const (continuous_rad p).measurable

/-- **Punctured-ball limit**: for an integrable function, the integral over the box with balls of radius `ε` about
the points removed tends to the integral over the box. -/
theorem tendsto_integral_punctured {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] (S : Finset (Pt n))
    (a b : Pt n) {f : Pt n → E} (hf : IntegrableOn f (Icc a b)) :
    Tendsto (fun ε => ∫ x in Icc a b ∩ outside S ε, f x) (𝓝[>] 0) (𝓝 (∫ x in Icc a b, f x)) := by
  have e : ∀ ε, ∫ x in Icc a b ∩ outside S ε, f x = ∫ x in Icc a b, (outside S ε).indicator f x :=
    fun ε => (setIntegral_indicator (measurableSet_outside S ε)).symm
  simp only [e]
  refine tendsto_integral_filter_of_dominated_convergence (fun x => ‖f x‖)
    (Eventually.of_forall fun ε => hf.aestronglyMeasurable.indicator (measurableSet_outside S ε))
    (Eventually.of_forall fun ε => Eventually.of_forall fun x => norm_indicator_le_norm_self _ _) hf.norm ?_
  filter_upwards [ae_restrict_of_ae (ae_notMem S)] with x hx
  refine tendsto_const_nhds.congr' ?_
  have : ∀ᶠ ε in 𝓝 (0 : ℝ), ∀ p ∈ S, ε < rad p x :=
    (Finset.eventually_all S).2 fun p hp => eventually_lt_nhds (rad_pos fun h => hx (h ▸ hp))
  filter_upwards [this.filter_mono nhdsWithin_le_nhds] with ε h
  exact (indicator_of_mem (show x ∈ outside S ε from h) f).symm

/-- The punctured-ball integrals of the Laplacian tend to the flux through the outer faces alone.

Hypotheses: `h` is F1; `off` keeps the points off the boundary. Register: C4, F1. -/
theorem Singular.tendsto_punctured_flux {ρ : Pt n → ℝ} (h : Singular S β ρ) (h0 : 0 ≤ β) (hβ : β < n)
    (a b : Pt n) (hab : a ≤ b) (off : OffBoundary S a b) :
    Tendsto (fun ε => ∫ x in Icc a b ∩ outside S ε, lap ρ x) (𝓝[>] 0) (𝓝 (boxFlux a b (fun i => pd i ρ))) := by
  rw [← h.box_gauss h0 hβ a b hab off]
  exact tendsto_integral_punctured S a b (h.integrableOn_lap h0 hβ a b)

/-! ### Orbitals -/

/-- An orbital of the cusp class: `k` times continuously differentiable away from `S`; value and first derivatives
bounded and second derivatives `O(1/r)` at each point of `S`. -/
structure CuspOrbital (S : Finset (Pt n)) (k : ℕ) (ψ : Pt n → ℂ) : Prop where
  smooth : ∀ x, x ∉ S → ContDiffAt ℝ k ψ x
  value : SingBound S 0 ψ
  grad : ∀ i, SingBound S 0 (pd i ψ)
  hess : ∀ i j, SingBound S 1 (pd i (pd j ψ))

theorem SingBound.conj {S : Finset (Pt n)} {α : ℝ} {f : Pt n → ℂ} (h : SingBound S α f) :
    SingBound S α (fun x => conj (f x)) :=
  h.of_le 1 zero_le_one fun x _ => by rw [Complex.norm_conj, one_mul]

theorem SingBound.re {S : Finset (Pt n)} {α : ℝ} {f : Pt n → ℂ} (h : SingBound S α f) :
    SingBound S α (fun x => (f x).re) :=
  h.of_le 1 zero_le_one fun x _ => by
    rw [one_mul, Real.norm_eq_abs]
    exact abs_re_le_norm _

theorem SingBound.const {S : Finset (Pt n)} {E : Type*} [NormedAddCommGroup E] (c : E) :
    SingBound S 0 (fun _ : Pt n => c) :=
  SingBound.of_continuous fun _ _ => continuousAt_const

theorem SingBound.const_mul {S : Finset (Pt n)} {α : ℝ} {𝔸 : Type*} [NormedRing 𝔸] {f : Pt n → 𝔸}
    (h : SingBound S α f) (c : 𝔸) : SingBound S α (fun x => c * f x) :=
  h.of_le ‖c‖ (norm_nonneg _) fun _ _ => norm_mul_le _ _

theorem contDiffAt_normSq {ψ : Pt n → ℂ} {x : Pt n} {k : WithTop ℕ∞} (h : ContDiffAt ℝ k ψ x) :
    ContDiffAt ℝ k (fun y => normSq (ψ y)) x := by
  have : (fun y => normSq (ψ y)) = fun y => (ψ y).re * (ψ y).re + (ψ y).im * (ψ y).im := by
    funext y
    exact normSq_apply _
  rw [this]
  have hr : ContDiffAt ℝ k (fun y => (ψ y).re) x := reCLM.contDiff.contDiffAt.comp x h
  have hi : ContDiffAt ℝ k (fun y => (ψ y).im) x := imCLM.contDiff.contDiffAt.comp x h
  exact (hr.mul hr).add (hi.mul hi)

theorem SingBound.normSq {S : Finset (Pt n)} {α : ℝ} {f : Pt n → ℂ} (h : SingBound S α f) :
    SingBound S (α + α) (fun x => Complex.normSq (f x)) := by
  refine (h.mul h.conj).of_le 1 zero_le_one fun x _ => ?_
  rw [mul_conj, Complex.norm_real, one_mul]

namespace CuspOrbital

variable {k : ℕ} {ψ : Pt n → ℂ}

theorem normSq_grad (h : CuspOrbital S k ψ) (hk : 2 ≤ k) (i : Fin (n + 1)) :
    SingBound S 0 (pd i (fun y => Complex.normSq (ψ y))) := by
  have b : SingBound S 0 (fun x => 2 * (conj (ψ x) * pd i ψ x).re) := by
    have := ((h.value.conj.mul (h.grad i)).re).const_mul (2 : ℝ)
    rwa [add_zero] at this
  refine b.congr fun x hx => ?_
  exact pd_normSq ((h.smooth x hx).differentiableAt (by
    have : k ≠ 0 := by omega
    exact_mod_cast this)) i

theorem normSq_hess (h : CuspOrbital S k ψ) (hk : 2 ≤ k) (i j : Fin (n + 1)) :
    SingBound S 1 (pd i (pd j (fun y => Complex.normSq (ψ y)))) := by
  have a : SingBound S 1 (fun x => conj (pd i ψ x) * pd j ψ x) := by
    have := (h.grad i).conj.mul (h.grad j)
    rw [add_zero] at this
    exact this.weaken zero_le_one
  have c : SingBound S 1 (fun x => conj (ψ x) * pd i (pd j ψ) x) := by
    have := h.value.conj.mul (h.hess i j)
    rwa [zero_add] at this
  refine (((a.add c).re).const_mul (2 : ℝ)).congr fun x hx => ?_
  exact pd_pd_normSq ((h.smooth x hx).of_le (by exact_mod_cast hk)) i j

/-- The density of one orbital of the class is a function of the cusp class. -/
theorem singular_normSq (h : CuspOrbital S k ψ) (hk : 2 ≤ k) : Singular S 0 (fun y => Complex.normSq (ψ y)) :=
  ⟨fun x hx => contDiffAt_normSq ((h.smooth x hx).of_le (by exact_mod_cast hk)), h.normSq_grad hk,
    fun i j => by simpa only [zero_add] using h.normSq_hess hk i j⟩

end CuspOrbital

theorem Singular.sum_const_mul {ι : Type*} [Fintype ι] (c : ι → ℝ) {f : ι → Pt n → ℝ}
    (h : ∀ a, Singular S β (f a)) : Singular S β (fun x => ∑ a, c a * f a x) := by
  have sm : ∀ x, x ∉ S → ContDiffAt ℝ 2 (fun x => ∑ a, c a * f a x) x := fun x hx =>
    ContDiffAt.sum fun a _ => contDiffAt_const.mul ((h a).smooth x hx)
  have g : ∀ i x, x ∉ S → pd i (fun x => ∑ a, c a * f a x) x = ∑ a, c a * pd i (f a) x := by
    intro i x hx
    have d : ∀ a, DifferentiableAt ℝ (f a) x := fun a => ((h a).smooth x hx).differentiableAt two_ne_zero
    rw [pd_sum (f := fun a y => c a * f a y) Finset.univ (fun a _ => (d a).const_mul _)]
    exact Finset.sum_congr rfl fun a _ => pd_const_mul (d a) _ i
  refine ⟨sm, fun i => ?_, fun i j => ?_⟩
  · exact (SingBound.sum Finset.univ fun a _ => ((h a).grad i).const_mul (c a)).congr (g i)
  · refine (SingBound.sum Finset.univ fun a _ => ((h a).hess i j).const_mul (c a)).congr fun x hx => ?_
    have ev : pd j (fun x => ∑ a, c a * f a x) =ᶠ[𝓝 x] fun y => ∑ a, c a * pd j (f a) y :=
      (notMem_nhds hx).mono fun y hy => g j y hy
    have d : ∀ a, DifferentiableAt ℝ (pd j (f a)) x := fun a =>
      ((h a).contDiffAt_grad hx j).differentiableAt one_ne_zero
    rw [pd_congr ev, pd_sum (f := fun a y => c a * pd j (f a) y) Finset.univ (fun a _ => (d a).const_mul _)]
    exact Finset.sum_congr rfl fun a _ => pd_const_mul (d a) _ i

/-- The density of finitely many orbitals of the class, with any real occupations, is in the cusp class. -/
theorem singular_cdensity {ι : Type*} [Fintype ι] (occ : ι → ℝ) {ψ : ι → Pt n → ℂ} {k : ℕ} (hk : 2 ≤ k)
    (h : ∀ a, CuspOrbital S k (ψ a)) : Singular S 0 (cdensity occ ψ) :=
  Singular.sum_const_mul occ fun a => (h a).singular_normSq hk

/-- `G` is bounded at the points of `S`, hence integrable over every box. -/
theorem integrableOn_ckineticG {ι : Type*} [Fintype ι] (c : ℝ) (A : Fin (n + 1) → Pt n → ℝ)
    (hA : ∀ k, Continuous (A k)) (occ : ι → ℝ) {ψ : ι → Pt n → ℂ} (h : ∀ a, CuspOrbital S 2 (ψ a))
    (a b : Pt n) : IntegrableOn (ckineticG c A occ ψ) (Icc a b) := by
  refine integrableOn_of_singBound S (α := 0) le_rfl (by positivity) _ (fun x hx => ?_) ?_ a b
  · unfold ckineticG kinMom
    refine tendsto_const_nhds.mul (tendsto_finsetSum _ fun o _ => tendsto_const_nhds.mul
      (tendsto_finsetSum _ fun k _ => continuous_normSq.continuousAt.tendsto.comp ?_))
    have s := (h o).smooth x hx
    exact (tendsto_const_nhds.mul (contDiffAt_pd (m := 1) s (by norm_num) k).continuousAt).add
      (((continuous_ofReal.comp ((hA k).div_const c)).continuousAt).mul s.continuousAt)
  · unfold ckineticG
    refine SingBound.const_mul (SingBound.sum _ fun o _ => SingBound.const_mul
      (SingBound.sum _ fun k _ => ?_) (occ o)) _
    have m : SingBound S 0 (kinMom c A k (ψ o)) := by
      unfold kinMom
      have p : SingBound S 0 (fun x => ((A k x / c : ℝ) : ℂ)) :=
        SingBound.of_continuous fun _ _ => (continuous_ofReal.comp ((hA k).div_const c)).continuousAt
      have q := p.mul (h o).value
      rw [add_zero] at q
      exact (((h o).grad k).const_mul (-I)).add q
    have := m.normSq
    rwa [add_zero] at this

/-- **`K` and `G` over a box with point singularities inside.** For finitely many complex orbitals of the cusp class
in a continuously differentiable vector potential, `K` and `G` are integrable over the box and
`∫K - ∫G = -(1/4)` times the flux of `∇ρ` through the faces. Dimension at least two.

Hypotheses: `h`, `hA` are F1; `off` keeps the points off the boundary. Register: C1, C4, E4, F1. -/
theorem box_ckineticK_sub_ckineticG {ι : Type*} [Fintype ι] (hn : 1 ≤ n) (c : ℝ) (A : Fin (n + 1) → Pt n → ℝ)
    (hA : ∀ k, ContDiff ℝ 1 (A k)) (occ : ι → ℝ) {ψ : ι → Pt n → ℂ} (h : ∀ a, CuspOrbital S 2 (ψ a))
    (a b : Pt n) (hab : a ≤ b) (off : OffBoundary S a b) :
    IntegrableOn (ckineticK c A occ ψ) (Icc a b) ∧ IntegrableOn (ckineticG c A occ ψ) (Icc a b) ∧
      (∫ x in Icc a b, ckineticK c A occ ψ x) - (∫ x in Icc a b, ckineticG c A occ ψ x)
        = -(1 / 4) * boxFlux a b (fun i => pd i (cdensity occ ψ)) := by
  have n0 : (0 : ℝ) < n := by exact_mod_cast hn
  have s := singular_cdensity occ le_rfl h
  have iG := integrableOn_ckineticG c A (fun k => (hA k).continuous) occ h a b
  have iL := s.integrableOn_lap le_rfl n0 a b
  have e : ∀ᵐ x ∂volume.restrict (Icc a b),
      ckineticG c A occ ψ x + -(1 / 4) * lap (cdensity occ ψ) x = ckineticK c A occ ψ x := by
    filter_upwards [ae_restrict_of_ae (ae_notMem S)] with x hx
    have := ckineticK_sub_ckineticG c A occ ψ x (fun o => (h o).smooth x hx)
      (fun k => (hA k).differentiable one_ne_zero x)
    linarith
  have iK : IntegrableOn (ckineticK c A occ ψ) (Icc a b) := (iG.add (iL.const_mul _)).congr e
  refine ⟨iK, iG, ?_⟩
  rw [← integral_congr_ae e, integral_add iG (iL.const_mul _), integral_const_mul,
    s.box_gauss le_rfl n0 a b hab off]
  ring

/-- With zero flux of `∇ρ` on the faces the box integrals of `K` and `G` agree, nuclei inside included.

Hypotheses: as before, and `hflux`. Register: C1, C4, E4, F1. -/
theorem box_integral_ckineticK_eq_ckineticG {ι : Type*} [Fintype ι] (hn : 1 ≤ n) (c : ℝ)
    (A : Fin (n + 1) → Pt n → ℝ) (hA : ∀ k, ContDiff ℝ 1 (A k)) (occ : ι → ℝ) {ψ : ι → Pt n → ℂ}
    (h : ∀ a, CuspOrbital S 2 (ψ a)) (a b : Pt n) (hab : a ≤ b) (off : OffBoundary S a b)
    (hflux : ZeroFluxOnFaces (cdensity occ ψ) a b) :
    ∫ x in Icc a b, ckineticK c A occ ψ x = ∫ x in Icc a b, ckineticG c A occ ψ x := by
  have := (box_ckineticK_sub_ckineticG hn c A hA occ h a b hab off).2.2
  rw [boxFlux_eq_zero_of_zeroFlux hflux, mul_zero] at this
  linarith

/-! ### Force and virial of a stationary state in a potential with point singularities -/

/-- A potential energy with point singularities of Coulomb strength: continuously differentiable away from `S`,
derivatives `O(1/r²)`. -/
structure CoulombLike (S : Finset (Pt n)) (V : Pt n → ℝ) : Prop where
  smooth : ∀ x, x ∉ S → ContDiffAt ℝ 1 V x
  grad : ∀ k, SingBound S 2 (pd k V)

namespace CuspOrbital

variable {ψ : Pt n → ℂ}

theorem stress_singBound (h : CuspOrbital S 3 ψ) (k l : Fin (n + 1)) : SingBound S 1 (stress k l ψ) := by
  have a := (h.normSq_hess (by norm_num) k l).const_mul (1 / 4 : ℝ)
  have b : SingBound S 1 (fun x => -(conj (pd k ψ x) * pd l ψ x).re) := by
    have := (h.grad k).conj.mul (h.grad l)
    rw [add_zero] at this
    exact ((this.weaken zero_le_one).re).of_le 1 zero_le_one fun x _ => by rw [norm_neg, one_mul]
  exact (a.add b).congr fun x _ => by
    unfold stress
    ring

theorem contDiffAt_stress (h : CuspOrbital S 3 ψ) (k l : Fin (n + 1)) {x : Pt n} (hx : x ∉ S) :
    ContDiffAt ℝ 1 (stress k l ψ) x := by
  have s : ContDiffAt ℝ 3 ψ x := h.smooth x hx
  have a : ContDiffAt ℝ 1 (pd k (pd l (fun y => Complex.normSq (ψ y)))) x :=
    contDiffAt_pd (m := 1) (contDiffAt_pd (m := 2) (contDiffAt_normSq s) (by norm_num) l) (by norm_num) k
  have p : ∀ j, ContDiffAt ℝ 1 (pd j ψ) x := fun j =>
    (contDiffAt_pd (m := 2) s (by norm_num) j).of_le (by norm_num)
  have b : ContDiffAt ℝ 1 (fun y => (conj (pd k ψ y) * pd l ψ y).re) x :=
    reCLM.contDiff.contDiffAt.comp x ((conjCLE.contDiff.contDiffAt.comp x (p k)).mul (p l))
  exact (contDiffAt_const.mul a).sub b

theorem virialFlux_singBound (h : CuspOrbital S 3 ψ) (l : Fin (n + 1)) : SingBound S 1 (virialFlux ψ l) := by
  refine SingBound.sum _ fun k _ => ?_
  have x : SingBound S 0 (fun y : Pt n => y k) := SingBound.of_continuous fun _ _ => (continuous_apply k).continuousAt
  have := x.mul (h.stress_singBound k l)
  rwa [zero_add] at this

theorem contDiffAt_virialFlux (h : CuspOrbital S 3 ψ) (l : Fin (n + 1)) {x : Pt n} (hx : x ∉ S) :
    ContDiffAt ℝ 1 (virialFlux ψ l) x :=
  ContDiffAt.sum fun k _ => (contDiff_coord k).contDiffAt.mul (h.contDiffAt_stress k l hx)

end CuspOrbital

variable {ψ : Pt n → ℂ} {V : Pt n → ℝ} {E : ℝ}

theorem integrableOn_force (hn : 2 ≤ n) (h : CuspOrbital S 3 ψ) (hV : CoulombLike S V) (k : Fin (n + 1))
    (a b : Pt n) : IntegrableOn (fun x => Complex.normSq (ψ x) * pd k V x) (Icc a b) := by
  have n2 : (2 : ℝ) ≤ n := by exact_mod_cast hn
  refine integrableOn_of_singBound S (α := 2) (by norm_num) (by linarith) _ (fun x hx => ?_) ?_ a b
  · exact (contDiffAt_normSq (h.smooth x hx)).continuousAt.mul
      (contDiffAt_pd (m := 0) (hV.smooth x hx) (by norm_num) k).continuousAt
  · have := h.value.normSq.mul (hV.grad k)
    simpa only [add_zero, zero_add] using this

/-- **Force balance of a box containing point nuclei, stationary state**: `-∫ρ ∂_k V + flux σ_k = 0`, the force
integral converging absolutely. No extra term arises at the nuclei. Dimension at least three.

Hypotheses: `h`, `hV` are F1; `heq` is F3; `off` keeps the points off the boundary.
Register: C4, C6, E4, F1, F3. -/
theorem point_box_force (hn : 2 ≤ n) (h : CuspOrbital S 3 ψ) (hV : CoulombLike S V)
    (heq : ∀ x, x ∉ S → ham V ψ x = (E : ℂ) * ψ x) (k : Fin (n + 1)) (a b : Pt n) (hab : a ≤ b)
    (off : OffBoundary S a b) :
    IntegrableOn (fun x => Complex.normSq (ψ x) * pd k V x) (Icc a b) ∧
      -(∫ x in Icc a b, Complex.normSq (ψ x) * pd k V x) + boxFlux a b (fun l => stress k l ψ) = 0 := by
  have n2 : (2 : ℝ) ≤ n := by exact_mod_cast hn
  have iF := integrableOn_force hn h hV k a b
  refine ⟨iF, ?_⟩
  have e : ∀ᵐ x ∂volume.restrict (Icc a b),
      Complex.normSq (ψ x) * pd k V x = ∑ l, pd l (stress k l ψ) x := by
    filter_upwards [ae_restrict_of_ae (ae_notMem S)] with x hx
    have := stationary_local_force k V E ψ x (h.smooth x hx) ((hV.smooth x hx).differentiableAt one_ne_zero)
      ((notMem_nhds hx).mono heq)
    linarith
  have g := box_gauss_finite S (fun l => stress k l ψ) (α := 1) zero_le_one (by linarith)
    (fun l => h.stress_singBound k l) a b hab off (fun l x _ hx => h.contDiffAt_stress k l hx) (iF.congr e)
  rw [← g, integral_congr_ae e]
  ring

/-- **Virial balance of a box containing point nuclei, stationary state**:
`∫(2G - ρ x·∇V) - (1/4) flux ∇ρ + flux (x·σ) = 0`, the volume integral converging absolutely. Dimension at least
three. The origin of `x` is the coordinate origin and need not be a nucleus.

Hypotheses: `h`, `hV` are F1; `heq` is F3; `off` keeps the points off the boundary.
Register: C4, C6, E4, F1, F3. -/
theorem point_box_virial (hn : 2 ≤ n) (h : CuspOrbital S 3 ψ) (hV : CoulombLike S V)
    (heq : ∀ x, x ∉ S → ham V ψ x = (E : ℂ) * ψ x) (a b : Pt n) (hab : a ≤ b) (off : OffBoundary S a b) :
    IntegrableOn (fun x => 2 * gradKinetic ψ x - Complex.normSq (ψ x) * ∑ k, x k * pd k V x) (Icc a b) ∧
      (∫ x in Icc a b, (2 * gradKinetic ψ x - Complex.normSq (ψ x) * ∑ k, x k * pd k V x))
        - (1 / 4) * boxFlux a b (fun l => pd l (fun y => Complex.normSq (ψ y)))
        + boxFlux a b (virialFlux ψ) = 0 := by
  have n2 : (2 : ℝ) ≤ n := by exact_mod_cast hn
  have n0 : (0 : ℝ) < n := by linarith
  have s := h.singular_normSq (by norm_num)
  have iG : IntegrableOn (gradKinetic ψ) (Icc a b) := by
    refine integrableOn_of_singBound S (α := 0) le_rfl (by positivity) _ (fun x hx => ?_) ?_ a b
    · unfold gradKinetic
      exact tendsto_const_nhds.mul (tendsto_finsetSum _ fun k _ => continuous_normSq.continuousAt.tendsto.comp
        (contDiffAt_pd (m := 2) (h.smooth x hx) (by norm_num) k).continuousAt)
    · unfold gradKinetic
      refine SingBound.const_mul (SingBound.sum _ fun k _ => ?_) _
      simpa only [add_zero] using (h.grad k).normSq
  have iX : IntegrableOn (fun x => Complex.normSq (ψ x) * ∑ k, x k * pd k V x) (Icc a b) := by
    have : (fun x => Complex.normSq (ψ x) * ∑ k, x k * pd k V x)
        = fun x => ∑ k, x k * (Complex.normSq (ψ x) * pd k V x) := by
      funext x
      rw [Finset.mul_sum]
      exact Finset.sum_congr rfl fun k _ => by ring
    rw [this]
    refine integrableOn_of_singBound S (α := 2) (by norm_num) (by linarith) _ (fun x hx => ?_) ?_ a b
    · exact tendsto_finsetSum _ fun k _ => (continuous_apply k).continuousAt.tendsto.mul
        ((contDiffAt_normSq (h.smooth x hx)).continuousAt.mul
          (contDiffAt_pd (m := 0) (hV.smooth x hx) (by norm_num) k).continuousAt)
    · refine SingBound.sum _ fun k _ => ?_
      have x : SingBound S 0 (fun y : Pt n => y k) :=
        SingBound.of_continuous fun _ _ => (continuous_apply k).continuousAt
      have := x.mul (h.value.normSq.mul (hV.grad k))
      simpa only [add_zero, zero_add] using this
  have iM : IntegrableOn (fun x => 2 * gradKinetic ψ x - Complex.normSq (ψ x) * ∑ k, x k * pd k V x) (Icc a b) :=
    (iG.const_mul 2).sub iX
  have iL := s.integrableOn_lap le_rfl n0 a b
  refine ⟨iM, ?_⟩
  have e : ∀ᵐ x ∂volume.restrict (Icc a b),
      (1 / 4) * lap (fun y => Complex.normSq (ψ y)) x
        - (2 * gradKinetic ψ x - Complex.normSq (ψ x) * ∑ k, x k * pd k V x)
      = ∑ l, pd l (virialFlux ψ l) x := by
    filter_upwards [ae_restrict_of_ae (ae_notMem S)] with x hx
    have := stationary_local_virial V E ψ x (h.smooth x hx) ((hV.smooth x hx).differentiableAt one_ne_zero)
      ((notMem_nhds hx).mono heq)
    linarith
  have iD := (iL.const_mul (1 / 4)).sub iM
  have g := box_gauss_finite S (virialFlux ψ) (α := 1) zero_le_one (by linarith)
    (fun l => h.virialFlux_singBound l) a b hab off (fun l x _ hx => h.contDiffAt_virialFlux l hx) (iD.congr e)
  rw [← g, ← integral_congr_ae e, integral_sub (iL.const_mul _) iM, integral_const_mul,
    s.box_gauss le_rfl n0 a b hab off]
  ring

end AimProofs.Cusps
