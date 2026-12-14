/- Copyright (C) 2026 Eric Brown -/
import AimProofs.IntegralsCoulomb
import Mathlib.Algebra.QuadraticDiscriminant
import Mathlib.MeasureTheory.Integral.MeanInequalities

/-! The Coulomb interaction is a positive form, and the Cauchy-Schwarz bound used to screen two-electron
integrals. -/

namespace AimProofs.Integrals

open Real MeasureTheory Set
open scoped ENNReal

/-- The Gaussian whose convolution square reproduces the one in the integral for `1/r`. -/
noncomputable def ker (ω : ℝ × R3) (x : R3) : ℝ := exp (-(2 * ω.1 ^ 2) * ‖x - ω.2‖ ^ 2)

/-- The weight on the scale `u`. -/
noncomputable def wt (u : ℝ) : ℝ := 2 / √π / (π / (4 * u ^ 2)) ^ ((3 : ℝ) / 2)

lemma wt_nonneg (u : ℝ) : 0 ≤ wt u := by
  unfold wt; positivity

@[fun_prop] lemma measurable_wt : Measurable wt := by unfold wt; fun_prop

@[fun_prop] lemma measurable_ker : Measurable fun z : (ℝ × R3) × R3 => ker z.1 z.2 := by unfold ker; fun_prop

/-- Scales `u > 0` times centres. -/
noncomputable def scales : Measure (ℝ × R3) := (volume.restrict (Ioi 0)).prod volume

instance : SFinite scales := by unfold scales; infer_instance

/-- `1/|x-y|` is a positive combination of products of one function of `x` and the same function of `y`. -/
lemma lintegral_ker {x y : R3} (h : x ≠ y) :
    ∫⁻ ω, ENNReal.ofReal (wt ω.1 * ker ω x * ker ω y) ∂scales = ENNReal.ofReal ‖x - y‖⁻¹ := by
  unfold scales
  rw [lintegral_prod _ (by unfold ker; fun_prop), ← lintegral_inv_dist h]
  refine setLIntegral_congr_fun measurableSet_Ioi fun u (hu : 0 < u) => ?_
  have h2 : 0 < 2 * u ^ 2 := by positivity
  have e : ∀ z : R3, ENNReal.ofReal (wt u * ker (u, z) x * ker (u, z) y)
      = ENNReal.ofReal (wt u) * ENNReal.ofReal
          (exp (-(2 * u ^ 2) * ‖z - x‖ ^ 2) * exp (-(2 * u ^ 2) * ‖z - y‖ ^ 2)) := by
    intro z
    rw [mul_assoc, ENNReal.ofReal_mul (wt_nonneg u), ker, ker, norm_sub_rev x, norm_sub_rev y]
  simp only [e]
  rw [lintegral_const_mul _ (by fun_prop), lintegral_gauss_gauss h2 h2.le,
    ← ENNReal.ofReal_mul (wt_nonneg u)]
  congr 1
  have a : π / (2 * u ^ 2 + 2 * u ^ 2) = π / (4 * u ^ 2) := by ring
  have b : 2 * u ^ 2 * (2 * u ^ 2) / (2 * u ^ 2 + 2 * u ^ 2) = u ^ 2 := by
    rw [div_eq_iff (by positivity)]; ring
  have c : 0 < (π / (4 * u ^ 2)) ^ ((3 : ℝ) / 2) := rpow_pos_of_pos (by positivity) _
  rw [a, b, wt, ← mul_assoc, div_mul_cancel₀ _ c.ne']

lemma integral_ker {x y : R3} (h : x ≠ y) :
    ∫ ω, wt ω.1 * ker ω x * ker ω y ∂scales = ‖x - y‖⁻¹ := by
  have n : ∀ ω : ℝ × R3, 0 ≤ wt ω.1 * ker ω x * ker ω y := fun ω =>
    mul_nonneg (mul_nonneg (wt_nonneg _) (exp_pos _).le) (exp_pos _).le
  rw [integral_eq_lintegral_of_nonneg_ae (Filter.Eventually.of_forall n)
    (by unfold ker; fun_prop : Measurable fun ω : ℝ × R3 => wt ω.1 * ker ω x * ker ω y).aestronglyMeasurable,
    lintegral_ker h, ENNReal.toReal_ofReal (by positivity)]

/-- The Coulomb interaction of two charge densities. -/
noncomputable def coulomb (f g : R3 → ℝ) : ℝ := ∫ z : R3 × R3, f z.1 * g z.2 * ‖z.1 - z.2‖⁻¹

/-- The interaction of `f` and `g` is absolutely convergent. -/
def CoulombIntegrable (f g : R3 → ℝ) : Prop :=
  Integrable fun z : R3 × R3 => f z.1 * g z.2 * ‖z.1 - z.2‖⁻¹

/-- The interaction of the absolute values, allowed to be infinite. -/
noncomputable def absCoulomb (f g : R3 → ℝ) : ℝ≥0∞ :=
  ∫⁻ z : R3 × R3, ‖f z.1‖ₑ * ‖g z.2‖ₑ * ENNReal.ofReal ‖z.1 - z.2‖⁻¹

noncomputable def absPot (f : R3 → ℝ) (ω : ℝ × R3) : ℝ≥0∞ := ∫⁻ x, ‖f x‖ₑ * ENNReal.ofReal (ker ω x)

lemma measurable_absPot {f : R3 → ℝ} (hf : Measurable f) : Measurable (absPot f) :=
  Measurable.lintegral_prod_right' (f := fun z : (ℝ × R3) × R3 => ‖f z.2‖ₑ * ENNReal.ofReal (ker z.1 z.2))
    (by fun_prop)

lemma ae_ne_pair : ∀ᵐ z : R3 × R3, z.1 ≠ z.2 := by
  rw [Measure.volume_eq_prod, Measure.ae_prod_iff_ae_ae]
  · refine Filter.Eventually.of_forall fun x => ?_
    filter_upwards [Measure.ae_ne volume x] with y hy using hy.symm
  · exact (measurableSet_eq_fun measurable_fst measurable_snd).compl

lemma absCoulomb_eq {f g : R3 → ℝ} (hf : Measurable f) (hg : Measurable g) :
    absCoulomb f g = ∫⁻ ω, ENNReal.ofReal (wt ω.1) * (absPot f ω * absPot g ω) ∂scales := by
  have s1 : absCoulomb f g = ∫⁻ z : R3 × R3, ∫⁻ ω, ENNReal.ofReal (wt ω.1)
      * ((‖f z.1‖ₑ * ENNReal.ofReal (ker ω z.1)) * (‖g z.2‖ₑ * ENNReal.ofReal (ker ω z.2))) ∂scales := by
    refine lintegral_congr_ae ?_
    filter_upwards [ae_ne_pair] with z hz
    rw [← lintegral_ker hz, ← lintegral_const_mul _ (by unfold ker; fun_prop)]
    refine lintegral_congr fun ω => ?_
    rw [ENNReal.ofReal_mul (mul_nonneg (wt_nonneg _) (by unfold ker; positivity)),
      ENNReal.ofReal_mul (wt_nonneg _)]
    ring
  rw [s1, lintegral_lintegral_swap (by unfold ker; fun_prop)]
  refine lintegral_congr fun ω => ?_
  rw [lintegral_const_mul _ (by unfold ker; fun_prop), Measure.volume_eq_prod]
  congr 1
  exact lintegral_prod_mul (f := fun x => ‖f x‖ₑ * ENNReal.ofReal (ker ω x))
    (g := fun x => ‖g x‖ₑ * ENNReal.ofReal (ker ω x)) (by unfold ker; fun_prop) (by unfold ker; fun_prop)

/-- Cauchy-Schwarz for the interaction of absolute values; it needs no convergence hypothesis. -/
theorem absCoulomb_le {f g : R3 → ℝ} (hf : Measurable f) (hg : Measurable g) :
    absCoulomb f g ≤ absCoulomb f f ^ (1 / 2 : ℝ) * absCoulomb g g ^ (1 / 2 : ℝ) := by
  have mf := measurable_absPot hf
  have mg := measurable_absPot hg
  set s : ℝ × R3 → ℝ≥0∞ := fun ω => ENNReal.ofReal (wt ω.1) ^ (1 / 2 : ℝ) with hs
  have ms : Measurable s := by rw [hs]; fun_prop
  have half : ∀ ω, s ω * s ω = ENNReal.ofReal (wt ω.1) := fun ω => by
    rw [hs]
    simp only
    rw [← ENNReal.rpow_add_of_nonneg _ _ (by norm_num) (by norm_num)]
    norm_num
  have H := ENNReal.lintegral_mul_le_Lp_mul_Lq scales Real.HolderConjugate.two_two
    (f := fun ω => s ω * absPot f ω) (g := fun ω => s ω * absPot g ω)
    (ms.mul mf).aemeasurable (ms.mul mg).aemeasurable
  have sq : ∀ (h : R3 → ℝ) ω, (s ω * absPot h ω) ^ (2 : ℝ)
      = ENNReal.ofReal (wt ω.1) * (absPot h ω * absPot h ω) := fun h ω => by
    rw [ENNReal.rpow_two, ← half]
    ring
  rw [absCoulomb_eq hf hg, absCoulomb_eq hf hf, absCoulomb_eq hg hg]
  simp only [sq, Pi.mul_apply] at H
  refine le_trans (le_of_eq (lintegral_congr fun ω => ?_)) H
  rw [← half]
  ring

lemma enorm_integrand (f g : R3 → ℝ) (z : R3 × R3) :
    ‖f z.1 * g z.2 * ‖z.1 - z.2‖⁻¹‖ₑ = ‖f z.1‖ₑ * ‖g z.2‖ₑ * ENNReal.ofReal ‖z.1 - z.2‖⁻¹ := by
  rw [enorm_mul, enorm_mul, Real.enorm_of_nonneg (inv_nonneg.2 (norm_nonneg _))]

lemma coulombIntegrable_iff {f g : R3 → ℝ} (hf : Measurable f) (hg : Measurable g) :
    CoulombIntegrable f g ↔ absCoulomb f g < ∞ := by
  have m : AEStronglyMeasurable (fun z : R3 × R3 => f z.1 * g z.2 * ‖z.1 - z.2‖⁻¹) volume :=
    (by fun_prop : Measurable fun z : R3 × R3 => f z.1 * g z.2 * ‖z.1 - z.2‖⁻¹).aestronglyMeasurable
  unfold CoulombIntegrable Integrable absCoulomb HasFiniteIntegral
  simp only [enorm_integrand, m, true_and]

/-- If both self-interactions converge, so does the mutual one. -/
theorem coulombIntegrable_cross {f g : R3 → ℝ} (hf : Measurable f) (hg : Measurable g)
    (hff : CoulombIntegrable f f) (hgg : CoulombIntegrable g g) : CoulombIntegrable f g := by
  rw [coulombIntegrable_iff hf hg]
  rw [coulombIntegrable_iff hf hf] at hff
  rw [coulombIntegrable_iff hg hg] at hgg
  exact (absCoulomb_le hf hg).trans_lt (ENNReal.mul_lt_top
    (ENNReal.rpow_lt_top_of_nonneg (by norm_num) hff.ne)
    (ENNReal.rpow_lt_top_of_nonneg (by norm_num) hgg.ne))

noncomputable def pot (f : R3 → ℝ) (ω : ℝ × R3) : ℝ := ∫ x, f x * ker ω x

/-- The interaction written as an `L²` inner product of potentials. -/
lemma coulomb_eq_pot {f g : R3 → ℝ} (hf : Measurable f) (hg : Measurable g) (h : CoulombIntegrable f g) :
    Integrable (fun ω => wt ω.1 * (pot f ω * pot g ω)) scales
      ∧ coulomb f g = ∫ ω, wt ω.1 * (pot f ω * pot g ω) ∂scales := by
  set F : (R3 × R3) × (ℝ × R3) → ℝ := fun v =>
    wt v.2.1 * ((f v.1.1 * ker v.2 v.1.1) * (g v.1.2 * ker v.2 v.1.2)) with hF
  have mF : Measurable F := by rw [hF]; unfold ker; fun_prop
  have iF : Integrable F (volume.prod scales) := by
    refine ⟨mF.aestronglyMeasurable, ?_⟩
    unfold HasFiniteIntegral
    rw [lintegral_prod _ mF.enorm.aemeasurable]
    refine lt_of_eq_of_lt ?_ ((coulombIntegrable_iff hf hg).1 h)
    refine lintegral_congr_ae ?_
    filter_upwards [ae_ne_pair] with z hz
    rw [← lintegral_ker hz, ← lintegral_const_mul _ (by unfold ker; fun_prop)]
    refine lintegral_congr fun ω => ?_
    have k : ∀ x, 0 ≤ ker ω x := fun x => (exp_pos _).le
    rw [hF]
    simp only [enorm_mul, Real.enorm_of_nonneg (wt_nonneg _), Real.enorm_of_nonneg (k _)]
    rw [ENNReal.ofReal_mul (mul_nonneg (wt_nonneg _) (k _)), ENNReal.ofReal_mul (wt_nonneg _)]
    ring
  have inner : ∀ ω, ∫ z : R3 × R3, F (z, ω) = wt ω.1 * (pot f ω * pot g ω) := fun ω => by
    rw [hF]
    simp only
    rw [integral_const_mul, Measure.volume_eq_prod,
      integral_prod_mul (fun x => f x * ker ω x) (fun y => g y * ker ω y)]
    rfl
  refine ⟨(iF.integral_prod_right).congr (Filter.Eventually.of_forall inner), ?_⟩
  have swap := integral_integral_swap (f := fun z ω => F (z, ω)) iF
  simp only [inner] at swap
  rw [← swap, coulomb]
  refine integral_congr_ae ?_
  filter_upwards [ae_ne_pair] with z hz
  rw [hF]
  simp only
  rw [← integral_ker hz, ← integral_const_mul]
  exact integral_congr_ae (Filter.Eventually.of_forall fun ω => by ring)

/-- The Coulomb self-interaction of a density of either sign is non-negative. -/
theorem coulomb_self_nonneg {f : R3 → ℝ} (hf : Measurable f) (h : CoulombIntegrable f f) : 0 ≤ coulomb f f := by
  rw [(coulomb_eq_pot hf hf h).2]
  exact integral_nonneg fun ω => mul_nonneg (wt_nonneg _) (mul_self_nonneg _)

/-- `(f|g)² ≤ (f|f)(g|g)`. -/
theorem coulomb_sq_le {f g : R3 → ℝ} (hf : Measurable f) (hg : Measurable g)
    (hff : CoulombIntegrable f f) (hgg : CoulombIntegrable g g) :
    coulomb f g ^ 2 ≤ coulomb f f * coulomb g g := by
  obtain ⟨ifg, efg⟩ := coulomb_eq_pot hf hg (coulombIntegrable_cross hf hg hff hgg)
  obtain ⟨iff', eff⟩ := coulomb_eq_pot hf hf hff
  obtain ⟨igg', egg⟩ := coulomb_eq_pot hg hg hgg
  have quad : ∀ l : ℝ, 0 ≤ coulomb g g * (l * l) + (-2 * coulomb f g) * l + coulomb f f := by
    intro l
    have n : 0 ≤ ∫ ω, wt ω.1 * ((pot f ω - l * pot g ω) * (pot f ω - l * pot g ω)) ∂scales :=
      integral_nonneg fun ω => mul_nonneg (wt_nonneg _) (mul_self_nonneg _)
    have e : ∀ ω, wt ω.1 * ((pot f ω - l * pot g ω) * (pot f ω - l * pot g ω))
        = wt ω.1 * (pot f ω * pot f ω) - 2 * l * (wt ω.1 * (pot f ω * pot g ω))
          + l * l * (wt ω.1 * (pot g ω * pot g ω)) := fun ω => by ring
    simp only [e] at n
    have i1 := iff'.sub (ifg.const_mul (2 * l))
    rw [integral_add (by exact i1) (igg'.const_mul (l * l)), integral_sub iff' (ifg.const_mul (2 * l)),
      integral_const_mul, integral_const_mul, ← eff, ← efg, ← egg] at n
    linarith
  have d := discrim_le_zero quad
  unfold discrim at d
  nlinarith

/-- The Cauchy-Schwarz bound: `|(f|g)| ≤ √(f|f) √(g|g)`. With `f = φ_a φ_b` and `g = φ_c φ_d` this is
`|(ab|cd)| ≤ Q_ab Q_cd`. -/
theorem coulomb_schwarz {f g : R3 → ℝ} (hf : Measurable f) (hg : Measurable g)
    (hff : CoulombIntegrable f f) (hgg : CoulombIntegrable g g) :
    |coulomb f g| ≤ √(coulomb f f) * √(coulomb g g) := by
  rw [← sqrt_mul (coulomb_self_nonneg hf hff), ← sqrt_sq_eq_abs]
  exact sqrt_le_sqrt (coulomb_sq_le hf hg hff hgg)

/-- A density bounded by a multiple of a spherical Gaussian has a convergent self-interaction. -/
theorem coulombIntegrable_of_le_gauss {f : R3 → ℝ} (hf : Measurable f) {p c : ℝ} (hp : 0 < p) (P : R3)
    (h : ∀ x, |f x| ≤ c * exp (-p * ‖x - P‖ ^ 2)) : CoulombIntegrable f f := by
  have hc : 0 ≤ c := nonneg_of_mul_nonneg_left ((abs_nonneg _).trans (h P)) (exp_pos _)
  rw [coulombIntegrable_iff hf hf]
  have b : ∀ x, ‖f x‖ₑ ≤ ENNReal.ofReal c * ENNReal.ofReal (exp (-p * ‖x - P‖ ^ 2)) := fun x => by
    rw [Real.enorm_eq_ofReal_abs, ← ENNReal.ofReal_mul hc]
    exact ENNReal.ofReal_le_ofReal (h x)
  have le : absCoulomb f f ≤ ∫⁻ z : R3 × R3, (ENNReal.ofReal c * ENNReal.ofReal c)
      * (ENNReal.ofReal (exp (-p * ‖z.1 - P‖ ^ 2)) * ENNReal.ofReal (exp (-p * ‖z.2 - P‖ ^ 2))
        * ENNReal.ofReal ‖z.1 - z.2‖⁻¹) := by
    refine lintegral_mono fun z => ?_
    refine (mul_le_mul_left (mul_le_mul' (b z.1) (b z.2)) _).trans (le_of_eq ?_)
    ring
  refine le.trans_lt ?_
  rw [lintegral_const_mul _ (by fun_prop), lintegral_gauss_gauss_coulomb hp hp]
  exact ENNReal.mul_lt_top (ENNReal.mul_lt_top ENNReal.ofReal_lt_top ENNReal.ofReal_lt_top)
    ENNReal.ofReal_lt_top

/-- Dropping at most `n` terms, each of size at most `τ/n`, changes a sum by at most `τ`: the rule behind the
primitive screening threshold. -/
theorem screening_error {ι : Type*} (D : Finset ι) (I : ι → ℝ) {τ : ℝ} (hτ : 0 ≤ τ) {n : ℕ} (hn : D.card ≤ n)
    (h : ∀ k ∈ D, |I k| ≤ τ / n) : |∑ k ∈ D, I k| ≤ τ := by
  refine (Finset.abs_sum_le_sum_abs _ _).trans ((Finset.sum_le_sum h).trans ?_)
  rw [Finset.sum_const, nsmul_eq_mul]
  rcases Nat.eq_zero_or_pos n with h0 | h0
  · simpa [h0] using hτ
  · rw [mul_div_assoc', div_le_iff₀ (by exact_mod_cast h0), mul_comm τ]
    exact mul_le_mul_of_nonneg_right (by exact_mod_cast hn) hτ

end AimProofs.Integrals
