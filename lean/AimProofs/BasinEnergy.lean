/-
Copyright (C) 2026 Eric C. Brown
SPDX-License-Identifier: MIT

The channels of the basin interaction energies: the mean field and the cumulant of a pair density, identical particles,
two species, and point nuclei with their self energies left out.
-/
import AimProofs.FieldEnergy
import Mathlib.MeasureTheory.Function.L2Space

namespace AimProofs

open Real MeasureTheory Set Filter
open scoped ENNReal RealInnerProductSpace

/-- The product of two one-particle densities, as a pair density. -/
def prodDensity (f g : R3 → ℝ) : R3 × R3 → ℝ := fun z => f z.1 * g z.2

/-- The electric field of a unit-charge density. -/
noncomputable def fieldOf (f : R3 → ℝ) (s : R3) : R3 := ∫ x, f x • E x s

/-! ### The field of a density with finite Coulomb self energy -/

lemma measurable_absField {f : R3 → ℝ} (hf : Measurable f) :
    Measurable fun s : R3 => ∫⁻ x, ‖f x • E x s‖ₑ :=
  Measurable.lintegral_prod_right' (f := fun p : R3 × R3 => ‖f p.2 • E p.2 p.1‖ₑ) (by unfold E; fun_prop)

/-- The square of the absolute field has a finite integral when the Coulomb self energy converges absolutely. -/
lemma lintegral_absField_sq_lt_top {f : R3 → ℝ} (hf : Measurable f) (h : CoulombFinite (prodDensity f f)) :
    ∫⁻ s : R3, (∫⁻ x, ‖f x • E x s‖ₑ) * ∫⁻ y, ‖f y • E y s‖ₑ < ⊤ := by
  have mE : ∀ s : R3, Measurable fun x : R3 => ‖f x • E x s‖ₑ := fun s => by unfold E; fun_prop
  have e : ∀ s : R3, (∫⁻ x, ‖f x • E x s‖ₑ) * ∫⁻ y, ‖f y • E y s‖ₑ
      = ∫⁻ z : R3 × R3, ‖f z.1 • E z.1 s‖ₑ * ‖f z.2 • E z.2 s‖ₑ := by
    intro s
    rw [Measure.volume_eq_prod, lintegral_prod_mul (mE s).aemeasurable (mE s).aemeasurable]
  simp only [e]
  rw [lintegral_lintegral_swap (by unfold E; fun_prop)]
  have bound : ∀ᵐ z : R3 × R3, ∫⁻ s : R3, ‖f z.1 • E z.1 s‖ₑ * ‖f z.2 • E z.2 s‖ₑ
      = ENNReal.ofReal (π ^ 3) * ‖prodDensity f f z * ‖z.1 - z.2‖⁻¹‖ₑ := by
    filter_upwards [ae_ne_pair] with z hz
    have e1 : ∀ s : R3, ‖f z.1 • E z.1 s‖ₑ * ‖f z.2 • E z.2 s‖ₑ
        = ‖prodDensity f f z‖ₑ * ENNReal.ofReal ((‖s - z.1‖ ^ 2)⁻¹ * (‖s - z.2‖ ^ 2)⁻¹) := by
      intro s
      unfold prodDensity
      rw [eNorm_smul, eNorm_smul, eNorm_mul, ENNReal.ofReal_mul (by positivity), ← norm_E, ← norm_E, ofReal_norm,
        ofReal_norm]
      ring
    simp only [e1]
    rw [lintegral_const_mul _ (by fun_prop), lintegral_abs_overlap hz, eNorm_mul, ← ofReal_norm (‖z.1 - z.2‖⁻¹),
      norm_of_nonneg (by positivity), div_eq_mul_inv, ENNReal.ofReal_mul (by positivity)]
    ring
  rw [lintegral_congr_ae bound, lintegral_const_mul' _ _ ENNReal.ofReal_ne_top]
  exact ENNReal.mul_lt_top ENNReal.ofReal_lt_top h.2

/-- The field integral converges absolutely at almost every point. -/
lemma ae_integrable_field {f : R3 → ℝ} (hf : Measurable f) (h : CoulombFinite (prodDensity f f)) :
    ∀ᵐ s : R3, Integrable fun x => f x • E x s := by
  have hm := measurable_absField hf
  filter_upwards [ae_lt_top (hm.mul hm) (lintegral_absField_sq_lt_top hf h).ne] with s hs
  refine ⟨Measurable.aestronglyMeasurable (by unfold E; fun_prop), ?_⟩
  by_contra hn
  have ht : ∫⁻ x, ‖f x • E x s‖ₑ = ⊤ := not_lt_top_iff.1 hn
  simp [ht] at hs

/-- **The mean field.** For densities with finite Coulomb self energies the field-energy density of `f ⊗ g` is
`E_f · E_g / 8π` at almost every point. -/
theorem pairField_prod {f g : R3 → ℝ} (hf : Measurable f) (hg : Measurable g) (h1 : CoulombFinite (prodDensity f f))
    (h2 : CoulombFinite (prodDensity g g)) :
    ∀ᵐ s : R3, pairField (prodDensity f g) s = (8 * π)⁻¹ * ⟪fieldOf f s, fieldOf g s⟫ := by
  filter_upwards [ae_integrable_field hf h1, ae_integrable_field hg h2] with s i1 i2
  unfold pairField fieldDensity
  congr 1
  have e : ∀ z : R3 × R3, prodDensity f g z * ⟪E z.1 s, E z.2 s⟫ = ⟪f z.1 • E z.1 s, g z.2 • E z.2 s⟫ := by
    intro z
    unfold prodDensity
    rw [real_inner_smul_left, real_inner_smul_right]
    ring
  simp only [e]
  have hI : Integrable (fun z : R3 × R3 => ⟪f z.1 • E z.1 s, g z.2 • E z.2 s⟫) (volume.prod volume) := by
    refine (i1.norm.mul_prod i2.norm).mono' (Measurable.aestronglyMeasurable ?_)
      (Eventually.of_forall fun z => norm_inner_le_norm _ _)
    have m1 : Measurable fun z : R3 × R3 => f z.1 • E z.1 s := by unfold E; fun_prop
    have m2 : Measurable fun z : R3 × R3 => g z.2 • E z.2 s := by unfold E; fun_prop
    exact Measurable.inner (𝕜 := ℝ) m1 m2
  rw [Measure.volume_eq_prod, integral_prod _ hI]
  have inner1 : ∀ x : R3, ∫ y, ⟪f x • E x s, g y • E y s⟫ = ⟪f x • E x s, fieldOf g s⟫ := fun x =>
    integral_inner i2 _
  simp only [inner1]
  have h3 : ∀ x : R3, ⟪f x • E x s, fieldOf g s⟫ = ⟪fieldOf g s, f x • E x s⟫ := fun x => real_inner_comm _ _
  simp only [h3]
  rw [integral_inner i1, real_inner_comm]
  rfl

/-! ### Mean field and cumulant -/

/-- The cumulant of a pair density with respect to two one-particle densities. -/
def cumulant (f g : R3 → ℝ) (ρ2 : R3 × R3 → ℝ) : R3 × R3 → ℝ := fun z => ρ2 z - prodDensity f g z

lemma measurable_prodDensity {f g : R3 → ℝ} (hf : Measurable f) (hg : Measurable g) : Measurable (prodDensity f g) :=
  (hf.comp measurable_fst).mul (hg.comp measurable_snd)

/-- **Identical particles.** For a species of charge `q` with density `ρ` and pair density `ρ2` (every ordered pair counted, so
that its integral is `N (N - 1)`), the energy located in the basins, the mean field `q^2 |E_ρ|^2 / 8π` plus the field energy of
the cumulant, adds up to `(q^2 / 2) ∫∫ ρ2 / |x - y|`, the interaction energy of the particles. The statistics of the
particles is not used, and neither are the counts: the identity holds for any `ρ` and `ρ2` with finite Coulomb energies, and it
is the caller's `ρ2` that makes the right side the interaction energy of `N` particles. -/
theorem sum_basin_identical {κ : Type*} [Fintype κ] {P : κ → Set R3} (hP : Partition P) (q : ℝ) {ρ : R3 → ℝ}
    {ρ2 : R3 × R3 → ℝ} (hρ : Measurable ρ) (h2 : Measurable ρ2) (hself : CoulombFinite (prodDensity ρ ρ))
    (hpair : CoulombFinite ρ2) :
    ∑ k, ∫ s in P k, q ^ 2 * ((8 * π)⁻¹ * ‖fieldOf ρ s‖ ^ 2 + pairField (cumulant ρ ρ ρ2) s)
      = q ^ 2 / 2 * coulomb ρ2 := by
  have hmp := measurable_prodDensity hρ hρ
  have hcm : Measurable (cumulant ρ ρ ρ2) := h2.sub hmp
  have hcf : CoulombFinite (cumulant ρ ρ ρ2) := by
    refine (hpair.sub hself).congr (Eventually.of_forall fun z => ?_)
    simp only [Pi.sub_apply, cumulant]
    ring
  have e : (fun s => (8 * π)⁻¹ * ‖fieldOf ρ s‖ ^ 2) =ᵐ[volume] pairField (prodDensity ρ ρ) := by
    filter_upwards [pairField_prod hρ hρ hself hself] with s hs
    rw [hs, real_inner_self_eq_norm_sq]
  have i1 : Integrable fun s => (8 * π)⁻¹ * ‖fieldOf ρ s‖ ^ 2 := (integrable_pairField hmp hself).congr e.symm
  have i2 := integrable_pairField hcm hcf
  have i12 : Integrable fun s => q ^ 2 * ((8 * π)⁻¹ * ‖fieldOf ρ s‖ ^ 2 + pairField (cumulant ρ ρ ρ2) s) :=
    (i1.add i2).const_mul (q ^ 2)
  rw [sum_partition hP i12, integral_const_mul]
  have split : ∫ s, ((8 * π)⁻¹ * ‖fieldOf ρ s‖ ^ 2 + pairField (cumulant ρ ρ ρ2) s)
      = 1 / 2 * coulomb (prodDensity ρ ρ) + 1 / 2 * coulomb (cumulant ρ ρ ρ2) := by
    rw [integral_add i1 i2, integral_congr_ae e]
    congr 1
    · exact integral_fieldDensity measurable_fst measurable_snd hmp (ae_ne_pair.mono fun _ hz _ => hz) hself
    · exact integral_fieldDensity measurable_fst measurable_snd hcm (ae_ne_pair.mono fun _ hz _ => hz) hcf
  have hc : coulomb (cumulant ρ ρ ρ2) = coulomb ρ2 - coulomb (prodDensity ρ ρ) := by
    unfold coulomb
    rw [← integral_sub hpair hself]
    refine integral_congr_ae (Eventually.of_forall fun z => ?_)
    simp only [cumulant]
    ring
  rw [split, hc]
  ring

/-- **Two species.** The pair sector of species of charges `q`, `q'` with pair density `ρ2` (its integral is `N N'`), counted
once: the field energy of `2 q q' ρ2` in the basins adds up to `q q' ∫∫ ρ2 / |x - y|`. -/
theorem sum_basin_two_species {κ : Type*} [Fintype κ] {P : κ → Set R3} (hP : Partition P) (q q' : ℝ)
    {ρ2 : R3 × R3 → ℝ} (h2 : Measurable ρ2) (hpair : CoulombFinite ρ2) :
    ∑ k, ∫ s in P k, 2 * (q * q') * pairField ρ2 s = q * q' * coulomb ρ2 := by
  simp only [integral_const_mul]
  rw [← Finset.mul_sum, sum_basin_pairField hP h2 hpair]
  ring

/-- **Two species, mean field and cumulant.** The same sector as the code writes it: `E_ρ · E_ρ' / 4π` of the mean field plus the field
of the cumulant, together `q q' ∫∫ ρ2 / |x - y|` over the basins. -/
theorem sum_basin_two_species_split {κ : Type*} [Fintype κ] {P : κ → Set R3} (hP : Partition P) (q q' : ℝ) {ρ ρ' : R3 → ℝ}
    {ρ2 : R3 × R3 → ℝ} (hρ : Measurable ρ) (hρ' : Measurable ρ') (h2 : Measurable ρ2) (h1 : CoulombFinite (prodDensity ρ ρ))
    (h1' : CoulombFinite (prodDensity ρ' ρ')) (hmix : CoulombFinite (prodDensity ρ ρ')) (hpair : CoulombFinite ρ2) :
    ∑ k, ∫ s in P k, q * q' * ((4 * π)⁻¹ * ⟪fieldOf ρ s, fieldOf ρ' s⟫ + 2 * pairField (cumulant ρ ρ' ρ2) s)
      = q * q' * coulomb ρ2 := by
  have hmp := measurable_prodDensity hρ hρ'
  have hcm : Measurable (cumulant ρ ρ' ρ2) := h2.sub hmp
  have hcf : CoulombFinite (cumulant ρ ρ' ρ2) := by
    refine (hpair.sub hmix).congr (Eventually.of_forall fun z => ?_)
    simp only [Pi.sub_apply, cumulant]
    ring
  have e : (fun s => (4 * π)⁻¹ * ⟪fieldOf ρ s, fieldOf ρ' s⟫) =ᵐ[volume] fun s => 2 * pairField (prodDensity ρ ρ') s := by
    filter_upwards [pairField_prod hρ hρ' h1 h1'] with s hs
    rw [hs]
    field_simp
    ring
  have i1 := ((integrable_pairField hmp hmix).const_mul 2).congr e.symm
  have i2 := (integrable_pairField hcm hcf).const_mul 2
  have i12 : Integrable fun s => q * q' * ((4 * π)⁻¹ * ⟪fieldOf ρ s, fieldOf ρ' s⟫ + 2 * pairField (cumulant ρ ρ' ρ2) s) :=
    (i1.add i2).const_mul (q * q')
  rw [sum_partition hP i12, integral_const_mul, integral_add i1 i2, integral_congr_ae e,
    integral_const_mul, integral_const_mul]
  have f1 : ∫ s, pairField (prodDensity ρ ρ') s = 1 / 2 * coulomb (prodDensity ρ ρ') :=
    integral_fieldDensity measurable_fst measurable_snd hmp (ae_ne_pair.mono fun _ hz _ => hz) hmix
  have f2 : ∫ s, pairField (cumulant ρ ρ' ρ2) s = 1 / 2 * coulomb (cumulant ρ ρ' ρ2) :=
    integral_fieldDensity measurable_fst measurable_snd hcm (ae_ne_pair.mono fun _ hz _ => hz) hcf
  have hc : coulomb (cumulant ρ ρ' ρ2) = coulomb ρ2 - coulomb (prodDensity ρ ρ') := by
    unfold coulomb
    rw [← integral_sub hpair hmix]
    refine integral_congr_ae (Eventually.of_forall fun z => ?_)
    simp only [cumulant]
    ring
  rw [f1, f2, hc]
  ring

/-- **One particle.** A species with no pair has `ρ2 = 0`, and its hole cancels its mean field at almost every point, not only in
the integral: the whole channel may be left out. -/
theorem one_particle_cancels {ρ : R3 → ℝ} (hρ : Measurable ρ) (hself : CoulombFinite (prodDensity ρ ρ)) :
    ∀ᵐ s : R3, (8 * π)⁻¹ * ‖fieldOf ρ s‖ ^ 2 + pairField (cumulant ρ ρ fun _ => 0) s = 0 := by
  filter_upwards [pairField_prod hρ hρ hself hself] with s hs
  have e : pairField (cumulant ρ ρ fun _ => 0) s = -pairField (prodDensity ρ ρ) s := by
    unfold pairField fieldDensity cumulant
    rw [← mul_neg, ← integral_neg]
    congr 1
    refine integral_congr_ae (Eventually.of_forall fun z => ?_)
    simp only
    ring
  rw [e, hs, real_inner_self_eq_norm_sq]
  ring

/-- **Modes.** The field energy density of a finite sum of products `∑ c_m X_m ⊗ Y_m` is `∑ c_m E_{X_m} · E_{Y_m} / 8π` at almost every
point: the hole modes of one species (`X_m = Y_m`, `c_m` the eigenvalue) and the paired modes of two species. That a given
cumulant is such a sum is the hypothesis `h`. -/
theorem pairField_modes {ι : Type*} [Fintype ι] (c : ι → ℝ) {X Y : ι → R3 → ℝ} (hX : ∀ m, Measurable (X m))
    (hY : ∀ m, Measurable (Y m)) (h1 : ∀ m, CoulombFinite (prodDensity (X m) (X m)))
    (h2 : ∀ m, CoulombFinite (prodDensity (Y m) (Y m))) {C : R3 × R3 → ℝ}
    (h : ∀ z, C z = ∑ m, c m * prodDensity (X m) (Y m) z) :
    ∀ᵐ s : R3, pairField C s = ∑ m, c m * ((8 * π)⁻¹ * ⟪fieldOf (X m) s, fieldOf (Y m) s⟫) := by
  have i1 := ae_all_iff.2 fun m => ae_integrable_field (hX m) (h1 m)
  have i2 := ae_all_iff.2 fun m => ae_integrable_field (hY m) (h2 m)
  have hp := ae_all_iff.2 fun m => pairField_prod (hX m) (hY m) (h1 m) (h2 m)
  filter_upwards [i1, i2, hp] with s j1 j2 hs
  have hI : ∀ m ∈ Finset.univ, Integrable fun z : R3 × R3 => c m * (prodDensity (X m) (Y m) z * ⟪E z.1 s, E z.2 s⟫) := by
    intro m _
    refine Integrable.const_mul ?_ _
    have m1 : Measurable fun z : R3 × R3 => (X m) z.1 • E z.1 s := by
      have := hX m
      unfold E; fun_prop
    have m2 : Measurable fun z : R3 × R3 => (Y m) z.2 • E z.2 s := by
      have := hY m
      unfold E; fun_prop
    have hb : Integrable (fun z : R3 × R3 => ⟪(X m) z.1 • E z.1 s, (Y m) z.2 • E z.2 s⟫) (volume.prod volume) :=
      ((j1 m).norm.mul_prod (j2 m).norm).mono' (Measurable.inner (𝕜 := ℝ) m1 m2).aestronglyMeasurable
        (Eventually.of_forall fun z => norm_inner_le_norm _ _)
    refine hb.congr (Eventually.of_forall fun z => ?_)
    simp only [prodDensity, real_inner_smul_left, real_inner_smul_right]
    ring
  simp only [← hs]
  unfold pairField fieldDensity
  simp only [h, Finset.sum_mul, mul_assoc]
  rw [integral_finsetSum _ hI, Finset.mul_sum]
  refine Finset.sum_congr rfl fun m _ => ?_
  rw [integral_const_mul]
  ring

/-! ### Point nuclei -/

/-- The attraction (or repulsion) integral of a density and a unit point charge converges absolutely. -/
def AttractionFinite (f : R3 → ℝ) (R : R3) : Prop := Integrable fun x => f x * ‖x - R‖⁻¹

/-- **A density and a point charge.** The cross term `E_ρ · E_R / 4π` in the basins adds up to `∫ ρ / |x - R|`, the nuclear cusp
of the field included. -/
theorem sum_basin_attraction {κ : Type*} [Fintype κ] {P : κ → Set R3} (hP : Partition P) {f : R3 → ℝ}
    (hf : Measurable f) (R : R3) (h : AttractionFinite f R) :
    ∑ k, ∫ s in P k, 2 * fieldDensity volume (fun x => x) (fun _ => R) f s = ∫ x, f x * ‖x - R‖⁻¹ := by
  simp only [integral_const_mul]
  rw [← Finset.mul_sum, sum_basin_fieldEnergy (a := fun x => x) hP measurable_id measurable_const hf
    ((Measure.ae_ne volume R).mono fun _ hx _ => hx) h]
  ring

/-- The cross density of the last theorem is `E_ρ · E_R / 4π` wherever the field integral of `ρ` converges absolutely, which is
almost everywhere when the Coulomb self energy of `ρ` is finite (`ae_integrable_field`). -/
theorem attraction_density {f : R3 → ℝ} (R s : R3) (hs : Integrable fun x => f x • E x s) :
    2 * fieldDensity volume (fun x => x) (fun _ => R) f s = (4 * π)⁻¹ * ⟪fieldOf f s, E R s⟫ := by
  unfold fieldDensity fieldOf
  rw [real_inner_comm, ← integral_inner hs]
  have e : ∀ x : R3, f x * ⟪E x s, E R s⟫ = ⟪E R s, f x • E x s⟫ := fun x => by
    rw [real_inner_smul_right, real_inner_comm]
  simp only [e]
  field_simp
  ring

/-- The density of the field energy of point charges `Z a` at `R a`, the self energy of each left out:
`(|∑ Z a E_a|^2 - ∑ (Z a)^2 |E_a|^2) / 8π`. -/
noncomputable def nuclearField {ι : Type*} [Fintype ι] (Z : ι → ℝ) (R : ι → R3) (s : R3) : ℝ :=
  (8 * π)⁻¹ * (‖∑ a, Z a • E (R a) s‖ ^ 2 - ∑ a, Z a ^ 2 * ‖E (R a) s‖ ^ 2)

/-- Taking out the self energies leaves the cross terms, at every point. -/
lemma nuclearField_eq {ι : Type*} [Fintype ι] [DecidableEq ι] (Z : ι → ℝ) (R : ι → R3) (s : R3) :
    nuclearField Z R s = ∑ a, ∑ b ∈ Finset.univ.erase a, (8 * π)⁻¹ * (Z a * Z b) * ⟪E (R a) s, E (R b) s⟫ := by
  have h : ‖∑ a, Z a • E (R a) s‖ ^ 2 = ∑ a, (Z a ^ 2 * ‖E (R a) s‖ ^ 2
      + ∑ b ∈ Finset.univ.erase a, Z a * Z b * ⟪E (R a) s, E (R b) s⟫) := by
    rw [← real_inner_self_eq_norm_sq, sum_inner]
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [inner_sum, ← Finset.add_sum_erase _ _ (Finset.mem_univ a)]
    congr 1
    · rw [real_inner_smul_left, real_inner_smul_right, real_inner_self_eq_norm_sq]
      ring
    · refine Finset.sum_congr rfl fun b _ => ?_
      rw [real_inner_smul_left, real_inner_smul_right]
      ring
  unfold nuclearField
  rw [h, Finset.sum_add_distrib, add_sub_cancel_left, Finset.mul_sum]
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun b _ => ?_
  ring

/-- **Point nuclei.** For point charges at distinct places, the total field energy less the self energy of each charge, taken
point by point, is integrable up to the nuclei, and over the basins it adds up to `(1/2) ∑_{a ≠ b} Z_a Z_b / R_ab`. -/
theorem sum_basin_nuclear {κ ι : Type*} [Fintype κ] [Fintype ι] [DecidableEq ι] {P : κ → Set R3} (hP : Partition P)
    (Z : ι → ℝ) (R : ι → R3) (hR : Function.Injective R) :
    Integrable (nuclearField Z R) ∧ ∑ k, ∫ s in P k, nuclearField Z R s
      = 1 / 2 * ∑ a, ∑ b ∈ Finset.univ.erase a, Z a * Z b / ‖R a - R b‖ := by
  have hne : ∀ a, ∀ b ∈ Finset.univ.erase a, R a ≠ R b := fun a b hb h => (Finset.ne_of_mem_erase hb) (hR h).symm
  have hi : ∀ a, ∀ b ∈ Finset.univ.erase a,
      Integrable fun s : R3 => (8 * π)⁻¹ * (Z a * Z b) * ⟪E (R a) s, E (R b) s⟫ := fun a b hb =>
    (integrable_overlap (hne a b hb)).const_mul _
  have hs : ∀ a ∈ Finset.univ, Integrable fun s : R3 =>
      ∑ b ∈ Finset.univ.erase a, (8 * π)⁻¹ * (Z a * Z b) * ⟪E (R a) s, E (R b) s⟫ := fun a _ =>
    integrable_finsetSum _ (hi a)
  have e : nuclearField Z R = fun s => ∑ a, ∑ b ∈ Finset.univ.erase a,
      (8 * π)⁻¹ * (Z a * Z b) * ⟪E (R a) s, E (R b) s⟫ := funext (nuclearField_eq Z R)
  have hI : Integrable (nuclearField Z R) := by rw [e]; exact integrable_finsetSum _ hs
  refine ⟨hI, ?_⟩
  rw [sum_partition hP hI, e, integral_finsetSum _ hs, Finset.mul_sum]
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [integral_finsetSum _ (hi a), Finset.mul_sum]
  refine Finset.sum_congr rfl fun b hb => ?_
  rw [integral_const_mul, integral_overlap (hne a b hb)]
  field_simp
  ring

end AimProofs
