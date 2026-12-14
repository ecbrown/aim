/- Copyright (C) 2026 Eric Brown -/
import AimProofs.SurfaceLawAngle
import AimProofs.SurfaceLawSpiral
import AimProofs.SurfaceLawBridge
import AimProofs.SurfaceLawSaturation

/-!
# The surface law, part 3: rigidity and determination

A boundary condition `F s g m` on the value `s` of a scalar field, its gradient vector `g` and a unit normal `m` is
*covariant* when every linear isometry of Euclidean space (rotation or reflection) applied to `g` and `m` together
leaves it unchanged, *two-sided* when it does not distinguish `m` from `-m`, and *prescribes the angle* `α` when for a
positive field value and a nonzero gradient it holds for a unit normal exactly when `|⟨m, g⟩| = cos (α s ‖g‖) ‖g‖`.

This module proves the two halves of the surface law.

* **Rigidity** (`angle_eq_pi_div_two_of_const`). In dimension at least two, a condition that prescribes a constant
  angle in `[0, π / 2]` and is determining on a class containing `gauss 1 1` prescribes the right angle. The proof is
  the counterexample of `SurfaceLawLevel` and `SurfaceLawSpiral`.
* **Determination** (`isAtom_ae_eq_basin`). In dimension at least one, where the condition implies zero flux at
  positive field values, nonzero gradients and unit normals, every atom of a tame density agrees up to volume zero
  with the basin of its marked point. The proof is the bridge lemma of
  `SurfaceLawBridge`, with the saturation lemma of `SurfaceLawSaturation` supplying the null saturation of the
  singular frontier.
* **The right angle satisfies the hypotheses** (`zeroFlux_surfaceCondition`, `zeroFlux_determining`,
  `gauss_tameDensity`): the surface law is not vacuous.
* **Existence, beside the law.** The whole space is an atom of a field with one peak (`isAtom_univ`). For a
  nonnegative field with a tame gradient, the regularized basin of a peak is an atom of the right angle when every peak
  has an attracting neighborhood and the singular frontier of the regularized basin has zero `(n - 1)`-dimensional
  Hausdorff measure (`isAtom_regularizedBasin`). Whether the frontier of a basin has that regularity is not shown
  here.
* **The combined statement for a constant angle** (`surface_law_constant`): a prescription of a constant angle in
  `[0, π / 2]`, and the Gaussian `exp (-Σᵢ xᵢ²)` in the class. For a continuous angle function, with the hypotheses the
  proofs use (`AngleCondition`: one prescribed angle, continuous, in `[0, π / 2]`), see `SurfaceLawMain`.
  `SurfaceCondition` adds covariance and two-sidedness, as the answer lists them; they follow from the prescription
  and are not used.
-/

open MeasureTheory Filter Set
open scoped Topology InnerProductSpace Real

namespace AimProofs.SurfaceLaw

section Conditions

variable {n : ℕ}

/-- The hypotheses of the surface law that the proofs use. The boundary condition `F` is a relation of a field value, a
gradient vector and a normal (local, first order, one scalar field). It prescribes one angle function `α` whose
restriction to positive field values and positive gradient lengths is continuous and takes values in `[0, π / 2]`. -/
structure AngleCondition (F : ℝ → EuclideanSpace ℝ (Fin n) → EuclideanSpace ℝ (Fin n) → Prop)
    (α : ℝ → ℝ → ℝ) : Prop where
  angle : PrescribesAngle F α
  range : ∀ s γ : ℝ, 0 < s → 0 < γ → 0 ≤ α s γ ∧ α s γ ≤ π / 2
  continuous : ContinuousOn (fun p : ℝ × ℝ => α p.1 p.2) (Ioi 0 ×ˢ Ioi 0)

/-- The hypotheses of the surface law as the answer recommends them: an `AngleCondition` that is also covariant under
every linear isometry (rotation or reflection) and two-sided. Covariance and two-sidedness follow from the prescription
of the angle for a positive field value, a nonzero gradient and a unit normal (`PrescribesAngle.covariant_of_unit`,
`PrescribesAngle.twoSided_of_unit`); no proof here uses them. -/
structure SurfaceCondition (F : ℝ → EuclideanSpace ℝ (Fin n) → EuclideanSpace ℝ (Fin n) → Prop)
    (α : ℝ → ℝ → ℝ) : Prop extends AngleCondition F α where
  covariant : CovariantCondition F
  twoSided : ∀ (s : ℝ) (g m : EuclideanSpace ℝ (Fin n)), F s g (-m) ↔ F s g m

/-- A condition that prescribes an angle does not distinguish a unit normal from its opposite: the covariance and
two-sidedness fields of `SurfaceCondition` are consequences of the angle on the domain that the angle constrains. -/
theorem PrescribesAngle.twoSided_of_unit {F : ℝ → EuclideanSpace ℝ (Fin n) → EuclideanSpace ℝ (Fin n) → Prop}
    {α : ℝ → ℝ → ℝ} (hF : PrescribesAngle F α) {s : ℝ} (hs : 0 < s) {g m : EuclideanSpace ℝ (Fin n)}
    (hg : g ≠ 0) (hm : ‖m‖ = 1) : F s g (-m) ↔ F s g m := by
  rw [hF s hs g m hg hm, hF s hs g (-m) hg (by rw [norm_neg, hm]), inner_neg_left, abs_neg]

/-- A condition that prescribes an angle is unchanged by a linear isometry, on the domain that the angle constrains. -/
theorem PrescribesAngle.covariant_of_unit {F : ℝ → EuclideanSpace ℝ (Fin n) → EuclideanSpace ℝ (Fin n) → Prop}
    {α : ℝ → ℝ → ℝ} (hF : PrescribesAngle F α) (R : EuclideanSpace ℝ (Fin n) ≃ₗᵢ[ℝ] EuclideanSpace ℝ (Fin n))
    {s : ℝ} (hs : 0 < s) {g m : EuclideanSpace ℝ (Fin n)} (hg : g ≠ 0) (hm : ‖m‖ = 1) :
    F s (R g) (R m) ↔ F s g m := by
  have hRg : R g ≠ 0 := fun h => hg (R.map_eq_zero_iff.1 h)
  rw [hF s hs (R g) (R m) hRg (by rw [R.norm_map, hm]), hF s hs g m hg hm, R.inner_map_map, R.norm_map]

/-- If `F` is determining on a class containing `f`, then two atoms of the same peak `a` of `f` with
`0 < volume (Ω' \ Ω)` contradict determination. -/
theorem Determining.false_of_volume_pos {F : ℝ → EuclideanSpace ℝ (Fin n) → EuclideanSpace ℝ (Fin n) → Prop}
    {𝒜 : Set ((Fin n → ℝ) → ℝ)} (hdet : Determining F 𝒜) {f : (Fin n → ℝ) → ℝ} (hf : f ∈ 𝒜) {a : Fin n → ℝ}
    (ha : a ∈ AimProofs.Basins.peaks f) {Ω Ω' : Set (Fin n → ℝ)} (h : IsAtom F f a Ω) (h' : IsAtom F f a Ω')
    (hvol : 0 < volume (Ω' \ Ω)) : False := by
  have hae := hdet f hf a ha Ω Ω' h h'
  rw [ae_iff] at hae
  have hsub : Ω' \ Ω ⊆ {x | ¬ (x ∈ Ω ↔ x ∈ Ω')} := fun x hx hiff => hx.2 (hiff.2 hx.1)
  exact absurd (measure_mono_null hsub hae) hvol.ne'

/-- **Existence on a field with one peak.** If every peak of `f` equals `a` (in particular, if `a` is its only peak),
then the whole space is an atom of `a` under every boundary condition: its frontier is empty. -/
theorem isAtom_univ {F : ℝ → EuclideanSpace ℝ (Fin n) → EuclideanSpace ℝ (Fin n) → Prop}
    {f : (Fin n → ℝ) → ℝ} {a : Fin n → ℝ} (hpeaks : ∀ b ∈ AimProofs.Basins.peaks f, b = a) :
    IsAtom F f a Set.univ := by
  refine ⟨⟨by simp, mem_univ a, fun b hb _ => hpeaks b hb, ?_⟩, fun x hx => ?_⟩
  · have : SingularSet (Set.univ : Set (Fin n → ℝ)) = ∅ := by
      ext x
      simp [SingularSet]
    rw [this]
    exact measure_empty
  · simp at hx

end Conditions

section Rigidity

variable {n : ℕ}

/-- **Rigidity for a constant angle.** Let a boundary condition prescribe a constant angle `α₀` in `[0, π / 2]`, in
dimension at least two, and be determining on a class of fields that contains the one Gaussian `exp (-Σᵢ xᵢ²)`. Then
`α₀ = π / 2`: the condition is the right angle. Any smaller angle has two atoms of that Gaussian that differ in positive
volume. -/
theorem angle_eq_pi_div_two_of_const (hn : 2 ≤ n)
    {F : ℝ → EuclideanSpace ℝ (Fin n) → EuclideanSpace ℝ (Fin n) → Prop} {α₀ : ℝ}
    (hF : PrescribesAngle F (fun _ _ => α₀)) (h0 : 0 ≤ α₀) (h1 : α₀ ≤ π / 2)
    {𝒜 : Set ((Fin n → ℝ) → ℝ)} (hG : gauss (1 : ℝ) 1 ∈ 𝒜) (hdet : Determining F 𝒜) :
    α₀ = π / 2 := by
  by_contra hne
  have hlt : α₀ < π / 2 := lt_of_le_of_ne h1 hne
  obtain ⟨Ω, Ω', hΩ, hΩ', -, -, hang, hang', hvol⟩ :=
    constant_angle_not_determining (n := n) hn (A := 1) (a := 1) one_pos one_pos h0 hlt
  exact hdet.false_of_volume_pos hG (gauss_zero_mem_peaks one_pos one_pos)
    (IsAtom.of_twoSidedAngle hF (fun x => gauss_pos one_pos x) hΩ hang)
    (IsAtom.of_twoSidedAngle hF (fun x => gauss_pos one_pos x) hΩ' hang') hvol

/-- A prescription of an angle depends only on the values of the angle function at positive arguments. -/
theorem PrescribesAngle.congr {F : ℝ → EuclideanSpace ℝ (Fin n) → EuclideanSpace ℝ (Fin n) → Prop}
    {α α' : ℝ → ℝ → ℝ} (hF : PrescribesAngle F α) (h : ∀ s γ : ℝ, 0 < s → 0 < γ → α s γ = α' s γ) :
    PrescribesAngle F α' := by
  intro s hs g m hg hm
  rw [hF s hs g m hg hm, h s ‖g‖ hs (norm_pos_iff.2 hg)]

end Rigidity

section Determination

variable {n : ℕ}

/-- A continuous function that is positive almost everywhere is nonnegative everywhere. -/
theorem nonneg_of_ae_pos {f : (Fin n → ℝ) → ℝ} (hf : Continuous f) (pos : ∀ᵐ x : Fin n → ℝ, 0 < f x) :
    ∀ x, 0 ≤ f x := by
  by_contra hcon
  push Not at hcon
  obtain ⟨x₀, hx₀⟩ := hcon
  have hopen : IsOpen {x | f x < 0} := isOpen_lt hf continuous_const
  have hpos' : 0 < volume {x : Fin n → ℝ | f x < 0} := hopen.measure_pos volume ⟨x₀, hx₀⟩
  have hnull : volume {x : Fin n → ℝ | ¬ 0 < f x} = 0 := ae_iff.1 pos
  exact absurd (measure_mono_null (fun x hx => not_lt.2 (le_of_lt hx)) hnull) hpos'.ne'

/-- Where a nonnegative function has a nonzero `egrad`, it is positive: a zero would be a minimum. -/
theorem pos_of_egrad_ne_zero {f : (Fin n → ℝ) → ℝ} (hnn : ∀ x, 0 ≤ f x) {x : Fin n → ℝ} (hx : egrad f x ≠ 0) :
    0 < f x := by
  by_contra hle
  have hz : f x = 0 := le_antisymm (not_lt.1 hle) (hnn x)
  have hmin : IsLocalMin f x := Filter.Eventually.of_forall fun y => by rw [hz]; exact hnn y
  exact hx ((egrad_eq_zero_iff f x).2 hmin.fderiv_eq_zero)

/-- **A zero-flux atom is the basin, given coverage.** Let the condition `F`, for a positive field value, a nonzero
gradient and a unit normal, imply that the normal is orthogonal to the gradient (the right angle, one direction).
Let `f` be nonnegative with a tame gradient field, and let almost every point ascend to a peak of `f`. Then every atom of
a point `a` of `f` under `F` agrees with the basin of `a` up to a set of volume zero, in dimension at least one. -/
theorem isAtom_ae_eq_basin_of_cover (hn : 1 ≤ n)
    {F : ℝ → EuclideanSpace ℝ (Fin n) → EuclideanSpace ℝ (Fin n) → Prop}
    (hF : ∀ s : ℝ, 0 < s → ∀ g m : EuclideanSpace ℝ (Fin n), g ≠ 0 → ‖m‖ = 1 → (F s g m → ⟪g, m⟫_ℝ = 0))
    {f : (Fin n → ℝ) → ℝ} (hnn : ∀ x, 0 ≤ f x)
    (tame : AimProofs.BasinInt.Tame (AimProofs.Basins.gradient f))
    (cover : ∀ᵐ x : Fin n → ℝ, ∃ b ∈ AimProofs.Basins.peaks f, x ∈ AimProofs.Basins.basin
      (AimProofs.Basins.gradient f) b)
    {a : Fin n → ℝ} {Ω : Set (Fin n → ℝ)} (hΩ : IsAtom F f a Ω) :
    ∀ᵐ x : Fin n → ℝ, (x ∈ Ω ↔ x ∈ AimProofs.Basins.basin (AimProofs.Basins.gradient f) a) := by
  have hfpos : ∀ x, egrad f x ≠ 0 → 0 < f x := fun x hx => pos_of_egrad_ne_zero hnn hx
  have flux : ∀ x ∈ frontier Ω, ∀ g : (Fin n → ℝ) → ℝ, IsDefiningAt Ω g x → fderiv ℝ g x ≠ 0 →
      fderiv ℝ g x (AimProofs.Basins.gradient f x) = 0 := by
    intro x hx g hg hne
    have hgne : egrad g x ≠ 0 := fun h => hne ((egrad_eq_zero_iff g x).1 h)
    have hinner : ⟪egrad g x, egrad f x⟫_ℝ = fderiv ℝ g x (AimProofs.Basins.gradient f x) :=
      inner_egrad g x (AimProofs.Basins.gradient f x)
    rw [← hinner]
    by_cases hfe : egrad f x = 0
    · rw [hfe, inner_zero_right]
    · have hcond := hΩ.condition x hx g hg hgne hfe
      have hnorm : ‖egrad g x‖ ≠ 0 := norm_ne_zero_iff.2 hgne
      have hunit : ‖‖egrad g x‖⁻¹ • egrad g x‖ = 1 := by
        rw [norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ hnorm]
      have h0 := hF (f x) (hfpos x hfe) (egrad f x) _ hfe hunit hcond
      rw [inner_smul_right] at h0
      have : ⟪egrad f x, egrad g x⟫_ℝ = 0 := by
        rcases mul_eq_zero.1 h0 with h | h
        · exact absurd h (inv_ne_zero hnorm)
        · exact h
      rw [real_inner_comm] at this
      exact this
  exact AimProofs.SurfaceLaw.ae_eq_basin_of_zero_flux_of_cover tame hΩ.regularOpen
    (S := SingularSet Ω) (fun x hx hxS => by
      by_contra hreg
      exact hxS ⟨hx, hreg⟩) flux (volume_saturation_eq_zero tame hn hΩ.singularNull) hΩ.mem hΩ.onlyPeak cover

/-- **A zero-flux atom is the basin.** Let the condition `F`, for a positive field value, a nonzero gradient and a unit
normal, imply that the normal is orthogonal to the gradient (the right angle, one direction). Let `f` be a twice
continuously differentiable density, positive almost everywhere, vanishing at infinity, with countably many critical
points at positive density and a tame gradient field. Then every atom of a point `a` of `f` under `F` agrees with the
basin of `a` up to a set of volume zero, in dimension at least one. The density hypotheses serve to give coverage and
nonnegativity; `isAtom_ae_eq_basin_of_cover` takes those directly. -/
theorem isAtom_ae_eq_basin (hn : 1 ≤ n) {F : ℝ → EuclideanSpace ℝ (Fin n) → EuclideanSpace ℝ (Fin n) → Prop}
    (hF : ∀ s : ℝ, 0 < s → ∀ g m : EuclideanSpace ℝ (Fin n), g ≠ 0 → ‖m‖ = 1 → (F s g m → ⟪g, m⟫_ℝ = 0))
    {f : (Fin n → ℝ) → ℝ} (hf : ContDiff ℝ 2 f) (tame : AimProofs.BasinInt.Tame (AimProofs.Basins.gradient f))
    (pos : ∀ᵐ x : Fin n → ℝ, 0 < f x) (dec : Tendsto f (cocompact (Fin n → ℝ)) (𝓝 0))
    (count : (AimProofs.Basins.criticalSet f).Countable) {a : Fin n → ℝ} {Ω : Set (Fin n → ℝ)}
    (hΩ : IsAtom F f a Ω) :
    ∀ᵐ x : Fin n → ℝ, (x ∈ Ω ↔ x ∈ AimProofs.Basins.basin (AimProofs.Basins.gradient f) a) :=
  isAtom_ae_eq_basin_of_cover hn hF (nonneg_of_ae_pos hf.continuous pos) tame
    (AimProofs.Basins.ae_basin_peak hf pos dec count) hΩ

end Determination

section Consistency

variable {n : ℕ}

/-- The zero-flux predicate: `g` is orthogonal to `m`, independently of the scalar argument. For unit normals this
is the right-angle condition. -/
def zeroFlux (n : ℕ) : ℝ → EuclideanSpace ℝ (Fin n) → EuclideanSpace ℝ (Fin n) → Prop :=
  fun _ g m => ⟪g, m⟫_ℝ = 0

/-- A twice continuously differentiable density, positive almost everywhere, vanishing at infinity, with countably
many critical points at positive density and a tame gradient field: the fields to which the determination theorem
applies. -/
def TameDensity (f : (Fin n → ℝ) → ℝ) : Prop :=
  ContDiff ℝ 2 f ∧ (∀ᵐ x : Fin n → ℝ, 0 < f x) ∧ Tendsto f (cocompact (Fin n → ℝ)) (𝓝 0) ∧
    (AimProofs.Basins.criticalSet f).Countable ∧ AimProofs.BasinInt.Tame (AimProofs.Basins.gradient f)

/-- **The Gaussians are tame densities**: for `A > 0` and `a > 0`, `gauss A a` is a tame density. -/
theorem gauss_tameDensity {A a : ℝ} (hA : 0 < A) (ha : 0 < a) : TameDensity (gauss (n := n) A a) :=
  ⟨gauss_contDiff A a, Filter.Eventually.of_forall (gauss_pos hA), gauss_tendsto_cocompact A ha,
    gauss_criticalSet_countable hA ha, gauss_tame hA ha⟩

/-- **The right angle is a surface condition**: it is covariant, two-sided, and prescribes the constant angle
`π / 2`. -/
theorem zeroFlux_surfaceCondition : SurfaceCondition (zeroFlux n) (fun _ _ => π / 2) := by
  refine ⟨⟨?_, fun _ _ _ _ => ⟨by positivity, le_rfl⟩, continuousOn_const⟩, ?_, ?_⟩
  · intro s hs g m hg hm
    simp only [zeroFlux, Real.cos_pi_div_two, zero_mul, abs_eq_zero]
    rw [real_inner_comm]
  · intro R s g m
    simp only [zeroFlux, R.inner_map_map]
  · intro s g m
    simp only [zeroFlux, inner_neg_right, neg_eq_zero]

/-- **Every constant angle in `[0, π / 2]` is prescribed by a surface condition.** The condition `|⟨m, g⟩| = cos α₀ ‖g‖`
is covariant and two-sided, and prescribes the constant angle `α₀`. So the hypotheses of the surface law on the
boundary condition are satisfied by conditions other than the right angle, and the rigidity statements are about a
nonempty class. -/
theorem exists_surfaceCondition_const {α₀ : ℝ} (h0 : 0 ≤ α₀) (h1 : α₀ ≤ π / 2) :
    ∃ F : ℝ → EuclideanSpace ℝ (Fin n) → EuclideanSpace ℝ (Fin n) → Prop,
      SurfaceCondition F (fun _ _ => α₀) := by
  refine ⟨fun _ g m => |⟪m, g⟫_ℝ| = Real.cos α₀ * ‖g‖,
    ⟨⟨fun s hs g m hg hm => Iff.rfl, fun _ _ _ _ => ⟨h0, h1⟩, continuousOn_const⟩, ?_, ?_⟩⟩
  · intro R s g m
    simp only [R.inner_map_map, R.norm_map]
  · intro s g m
    simp only [inner_neg_left, abs_neg]

/-- **The right angle is determining on the tame densities** (at the peaks of each), in dimension at least one: any
two atoms agree with the basin of the peak, hence with each other. -/
theorem zeroFlux_determining (hn : 1 ≤ n) : Determining (zeroFlux n) {f | TameDensity f} := by
  intro f hf a _ Ω Ω' hΩ hΩ'
  obtain ⟨hf2, pos, dec, count, tame⟩ := hf
  have hF : ∀ s : ℝ, 0 < s → ∀ g m : EuclideanSpace ℝ (Fin n), g ≠ 0 → ‖m‖ = 1 →
      (zeroFlux n s g m → ⟪g, m⟫_ℝ = 0) := fun _ _ _ _ _ _ h => h
  filter_upwards [isAtom_ae_eq_basin hn hF hf2 tame pos dec count hΩ,
    isAtom_ae_eq_basin hn hF hf2 tame pos dec count hΩ'] with x h1 h2
  exact h1.trans h2.symm

/-- **The surface law, given rigidity, in dimension at least one.** If a boundary condition prescribes an angle
function that equals `π / 2` at every positive field value and positive gradient length, then, for a positive field
value, a nonzero gradient and a unit normal, it holds exactly when the normal is orthogonal to the gradient. Every atom
of any tame density agrees with the basin of its marked point up to a set of volume zero. -/
theorem surface_law_of_rigid (hn : 1 ≤ n) {F : ℝ → EuclideanSpace ℝ (Fin n) → EuclideanSpace ℝ (Fin n) → Prop}
    {α : ℝ → ℝ → ℝ} (hF : PrescribesAngle F α) (hα : ∀ s γ : ℝ, 0 < s → 0 < γ → α s γ = π / 2) :
    (∀ s : ℝ, 0 < s → ∀ g m : EuclideanSpace ℝ (Fin n), g ≠ 0 → ‖m‖ = 1 → (F s g m ↔ ⟪g, m⟫_ℝ = 0)) ∧
    (∀ f : (Fin n → ℝ) → ℝ, TameDensity f → ∀ (a : Fin n → ℝ) (Ω : Set (Fin n → ℝ)), IsAtom F f a Ω →
      ∀ᵐ x : Fin n → ℝ, (x ∈ Ω ↔ x ∈ AimProofs.Basins.basin (AimProofs.Basins.gradient f) a)) := by
  have h1 : ∀ s : ℝ, 0 < s → ∀ g m : EuclideanSpace ℝ (Fin n), g ≠ 0 → ‖m‖ = 1 →
      (F s g m ↔ ⟪g, m⟫_ℝ = 0) := by
    intro s hs g m hg hm
    rw [hF s hs g m hg hm, hα s ‖g‖ hs (norm_pos_iff.2 hg), Real.cos_pi_div_two, zero_mul, abs_eq_zero,
      real_inner_comm]
  refine ⟨h1, fun f hf a Ω hΩ => ?_⟩
  obtain ⟨hf2, pos, dec, count, tame⟩ := hf
  exact isAtom_ae_eq_basin hn (fun s hs g m hg hm h => (h1 s hs g m hg hm).1 h) hf2 tame pos dec count hΩ

/-- **The surface law for a constant angle.** Let a boundary condition prescribe a constant angle `α₀` in `[0, π / 2]`,
in dimension at least two. Let it be determining on a class of fields that contains the one Gaussian `exp (-Σᵢ xᵢ²)`.
Then `α₀ = π / 2`, and the condition is the right angle: it holds for a positive field value, a nonzero gradient and a
unit normal exactly when the normal is orthogonal to the gradient; and every atom of a tame density agrees with the
basin of its point up to a set of volume zero. -/
theorem surface_law_constant (hn : 2 ≤ n) {F : ℝ → EuclideanSpace ℝ (Fin n) → EuclideanSpace ℝ (Fin n) → Prop}
    {α₀ : ℝ} (hF : PrescribesAngle F (fun _ _ => α₀)) (h0 : 0 ≤ α₀) (h1 : α₀ ≤ π / 2)
    {𝒜 : Set ((Fin n → ℝ) → ℝ)} (hG : gauss (1 : ℝ) 1 ∈ 𝒜) (hdet : Determining F 𝒜) :
    α₀ = π / 2 ∧
    (∀ s : ℝ, 0 < s → ∀ g m : EuclideanSpace ℝ (Fin n), g ≠ 0 → ‖m‖ = 1 → (F s g m ↔ ⟪g, m⟫_ℝ = 0)) ∧
    (∀ f : (Fin n → ℝ) → ℝ, TameDensity f → ∀ (a : Fin n → ℝ) (Ω : Set (Fin n → ℝ)), IsAtom F f a Ω →
      ∀ᵐ x : Fin n → ℝ, (x ∈ Ω ↔ x ∈ AimProofs.Basins.basin (AimProofs.Basins.gradient f) a)) := by
  have hα₀ : α₀ = π / 2 := angle_eq_pi_div_two_of_const hn hF h0 h1 hG hdet
  exact ⟨hα₀, surface_law_of_rigid (by omega) hF fun s γ _ _ => hα₀⟩

/-- The interior of the closure of a set that no solution enters or leaves is again such a set, for a tame field. -/
theorem invariant_interior_closure {V : (Fin n → ℝ) → (Fin n → ℝ)} (h : AimProofs.BasinInt.Tame V)
    {Ω : Set (Fin n → ℝ)} (hΩ : AimProofs.BasinInt.Invariant V Ω) :
    AimProofs.BasinInt.Invariant V (interior (closure Ω)) := by
  intro γ hγ h0 t
  rw [congrFun (AimProofs.BasinInt.Sol.eq_flow h hγ) t]
  have hpre : (AimProofs.BasinInt.flowHomeomorph h t) ⁻¹' Ω = Ω := by
    ext x
    exact hΩ.flow_mem_iff h t x
  have h1 : (AimProofs.BasinInt.flowHomeomorph h t) ⁻¹' interior (closure Ω) = interior (closure Ω) := by
    rw [(AimProofs.BasinInt.flowHomeomorph h t).preimage_interior,
      (AimProofs.BasinInt.flowHomeomorph h t).preimage_closure, hpre]
  have h2 : γ 0 ∈ (AimProofs.BasinInt.flowHomeomorph h t) ⁻¹' interior (closure Ω) := by
    rw [h1]
    exact h0
  exact h2

/-- **Existence of the zero-flux atom, given a regular frontier.** Let `F`, for a positive field value, a nonzero
gradient and a unit normal, hold whenever the normal is orthogonal to the gradient (the right angle, one direction).
Let `f` be nonnegative with a tame gradient field, let every peak of `f` have an attracting neighborhood (as every
nondegenerate maximum has), and let `a` be a peak. If the frontier of the regularized basin of `a`, the interior of the
closure of the basin, is regular off a set of zero `(n - 1)`-dimensional Hausdorff measure, then the regularized basin
is an atom of `a` under `F`. -/
theorem isAtom_regularizedBasin {F : ℝ → EuclideanSpace ℝ (Fin n) → EuclideanSpace ℝ (Fin n) → Prop}
    (hF : ∀ s : ℝ, 0 < s → ∀ g m : EuclideanSpace ℝ (Fin n), g ≠ 0 → ‖m‖ = 1 → (⟪g, m⟫_ℝ = 0 → F s g m))
    {f : (Fin n → ℝ) → ℝ} (hnn : ∀ x, 0 ≤ f x)
    (tame : AimProofs.BasinInt.Tame (AimProofs.Basins.gradient f))
    (attract : ∀ b ∈ AimProofs.Basins.peaks f, ∃ U : Set (Fin n → ℝ), IsOpen U ∧ b ∈ U ∧
      U ⊆ AimProofs.Basins.basin (AimProofs.Basins.gradient f) b)
    {a : Fin n → ℝ} (ha : a ∈ AimProofs.Basins.peaks f)
    (hsing : Measure.hausdorffMeasure ((n : ℝ) - 1)
      (SingularSet (interior (closure (AimProofs.Basins.basin (AimProofs.Basins.gradient f) a)))) = 0) :
    IsAtom F f a (interior (closure (AimProofs.Basins.basin (AimProofs.Basins.gradient f) a))) := by
  obtain ⟨hBo, hBinv, haB, honly⟩ := AimProofs.Determination.basin_meets_hypotheses tame attract ha
  have hinv := invariant_interior_closure tame hBinv
  refine ⟨⟨interior_closure_idem, hBo.subset_interior_closure haB, ?_, hsing⟩, ?_⟩
  · intro b hb hcl
    exact honly b hb ((closure_mono interior_subset).trans closure_closure.subset hcl)
  · intro x hx g hg hgne hfne
    have hflux := hinv.fderiv_boundary_eq_zero tame hx g hg.1.differentiableAt_one hg.eventually_frontier_eq_zero
    have hinner0 : ⟪egrad g x, egrad f x⟫_ℝ = fderiv ℝ g x (AimProofs.Basins.gradient f x) :=
      inner_egrad g x (AimProofs.Basins.gradient f x)
    have hinner : ⟪egrad g x, egrad f x⟫_ℝ = 0 := by rw [hinner0]; exact hflux
    have hnorm : ‖egrad g x‖ ≠ 0 := norm_ne_zero_iff.2 hgne
    have hunit : ‖‖egrad g x‖⁻¹ • egrad g x‖ = 1 := by
      rw [norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ hnorm]
    refine hF (f x) (pos_of_egrad_ne_zero hnn hfne) (egrad f x) _ hfne hunit ?_
    rw [inner_smul_right, real_inner_comm, hinner, mul_zero]

end Consistency

end AimProofs.SurfaceLaw
