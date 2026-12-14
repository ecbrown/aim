/- Copyright (C) 2026 Eric Brown -/
/-
Calculus for sesquilinear forms of two spinor fields and for covariant derivatives `∂_w + i a`, and the Dirac
equation of `OpenRegion.DiracAt` rewritten with covariant derivatives. Three space dimensions, atomic units,
electron charge -1.
-/
import AimProofs.DiracMaxwell

open Matrix Complex ComplexConjugate
open AimProofs.Open AimProofs.Maxwell
open scoped Topology

namespace AimProofs.DiracStress

variable {s : Type*} [Fintype s]

/-- The sesquilinear form `u† M v`. -/
def br (M : Matrix s s ℂ) (u v : s → ℂ) : ℂ := star u ⬝ᵥ (M *ᵥ v)

theorem br_add_right (M : Matrix s s ℂ) (u v w : s → ℂ) : br M u (v + w) = br M u v + br M u w := by
  simp [br, mulVec_add, dotProduct_add]

theorem br_sub_right (M : Matrix s s ℂ) (u v w : s → ℂ) : br M u (v - w) = br M u v - br M u w := by
  simp [br, mulVec_sub, dotProduct_sub]

theorem br_smul_right (M : Matrix s s ℂ) (u v : s → ℂ) (z : ℂ) : br M u (z • v) = z * br M u v := by
  simp [br, mulVec_smul, dotProduct_smul]

theorem br_sum_right {ι : Type*} (M : Matrix s s ℂ) (u : s → ℂ) (t : Finset ι) (f : ι → s → ℂ) :
    br M u (∑ k ∈ t, f k) = ∑ k ∈ t, br M u (f k) := by
  simp [br, mulVec_sum, dotProduct_sum]

theorem br_add_left (M : Matrix s s ℂ) (u v w : s → ℂ) : br M (u + v) w = br M u w + br M v w := by
  simp [br, add_dotProduct]

theorem br_smul_left (M : Matrix s s ℂ) (u v : s → ℂ) (z : ℂ) : br M (z • u) v = conj z * br M u v := by
  simp [br, star_smul, smul_dotProduct]

theorem br_sum_left {ι : Type*} (M : Matrix s s ℂ) (v : s → ℂ) (t : Finset ι) (f : ι → s → ℂ) :
    br M (∑ k ∈ t, f k) v = ∑ k ∈ t, br M (f k) v := by
  simp [br, star_sum, sum_dotProduct]

theorem br_mulVec_right (M N : Matrix s s ℂ) (u v : s → ℂ) : br M u (N *ᵥ v) = br (M * N) u v := by
  simp [br, mulVec_mulVec]

theorem br_mulVec_left (M N : Matrix s s ℂ) (u v : s → ℂ) : br M (N *ᵥ u) v = br (Nᴴ * M) u v := by
  unfold br
  rw [star_mulVec, ← dotProduct_mulVec, mulVec_mulVec]

theorem br_matrix_add (M N : Matrix s s ℂ) (u v : s → ℂ) : br (M + N) u v = br M u v + br N u v := by
  simp [br, add_mulVec, dotProduct_add]

theorem br_matrix_sub (M N : Matrix s s ℂ) (u v : s → ℂ) : br (M - N) u v = br M u v - br N u v := by
  simp [br, sub_mulVec, dotProduct_sub]

theorem br_matrix_neg (M : Matrix s s ℂ) (u v : s → ℂ) : br (-M) u v = -br M u v := by
  simp [br, neg_mulVec, dotProduct_neg]

theorem br_matrix_smul (M : Matrix s s ℂ) (u v : s → ℂ) (z : ℂ) : br (z • M) u v = z * br M u v := by
  simp [br, smul_mulVec, dotProduct_smul]

theorem br_matrix_zero (u v : s → ℂ) : br (0 : Matrix s s ℂ) u v = 0 := by
  simp [br]

theorem br_conj (M : Matrix s s ℂ) (u v : s → ℂ) : conj (br M u v) = br Mᴴ v u := by
  change star (star u ⬝ᵥ (M *ᵥ v)) = star v ⬝ᵥ (Mᴴ *ᵥ u)
  rw [← Matrix.star_dotProduct, star_mulVec, ← dotProduct_mulVec]

theorem br_re_adjoint (M : Matrix s s ℂ) (v : s → ℂ) : (br Mᴴ v v).re = (br M v v).re := by
  rw [← br_conj, conj_re]

theorem br_self_im {M : Matrix s s ℂ} (hM : Mᴴ = M) (v : s → ℂ) : (br M v v).im = 0 := by
  have h := br_conj M v v
  rw [hM] at h
  exact conj_eq_iff_im.1 h

/-! Derivatives. -/

theorem hasFDerivAt_br (M : Matrix s s ℂ) {χ η : ST → s → ℂ} {p : ST} (hχ : DifferentiableAt ℝ χ p)
    (hη : DifferentiableAt ℝ η p) :
    DifferentiableAt ℝ (fun q => br M (χ q) (η q)) p ∧
      ∀ w, fderiv ℝ (fun q => br M (χ q) (η q)) p w
        = br M (fderiv ℝ χ p w) (η p) + br M (χ p) (fderiv ℝ η p w) := by
  have cχ : ∀ a, HasFDerivAt (fun q => χ q a) ((ContinuousLinearMap.proj a).comp (fderiv ℝ χ p)) p :=
    fun a => hasFDerivAt_pi'.1 hχ.hasFDerivAt a
  have cη : ∀ a, HasFDerivAt (fun q => η q a) ((ContinuousLinearMap.proj a).comp (fderiv ℝ η p)) p :=
    fun a => hasFDerivAt_pi'.1 hη.hasFDerivAt a
  have hconj : ∀ a, HasFDerivAt (fun q => conj (χ q a))
      (conjCLE.toContinuousLinearMap.comp ((ContinuousLinearMap.proj a).comp (fderiv ℝ χ p))) p :=
    fun a => conjCLE.toContinuousLinearMap.hasFDerivAt.comp p (cχ a)
  have h : HasFDerivAt (fun q => ∑ a, conj (χ q a) * ∑ b, M a b * η q b)
      (∑ a, (conj (χ p a) • (∑ b, M a b • (ContinuousLinearMap.proj b).comp (fderiv ℝ η p))
        + (∑ b, M a b * η p b) • conjCLE.toContinuousLinearMap.comp ((ContinuousLinearMap.proj a).comp (fderiv ℝ χ p)))) p := by
    refine HasFDerivAt.fun_sum fun a _ => (hconj a).mul ?_
    exact HasFDerivAt.fun_sum fun b _ => (cη b).const_mul (M a b)
  have form : (fun q => br M (χ q) (η q)) = fun q => ∑ a, conj (χ q a) * ∑ b, M a b * η q b := rfl
  rw [form]
  refine ⟨h.differentiableAt, fun w => ?_⟩
  have f1 : ∀ u v : s → ℂ, br M u v = ∑ a, conj (u a) * ∑ b, M a b * v b := fun u v => rfl
  rw [h.fderiv, f1, f1, ← Finset.sum_add_distrib]
  simp only [_root_.sum_apply, _root_.add_apply, _root_.smul_apply,
    smul_eq_mul, ContinuousLinearMap.comp_apply, ContinuousLinearMap.proj_apply, ContinuousLinearEquiv.coe_coe,
    conjCLE_apply]
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [add_comm, mul_comm (∑ b, M a b * η p b)]

theorem contDiff_br (M : Matrix s s ℂ) {χ η : ST → s → ℂ} {n : WithTop ℕ∞} (hχ : ContDiff ℝ n χ)
    (hη : ContDiff ℝ n η) : ContDiff ℝ n (fun q => br M (χ q) (η q)) := by
  have cχ : ∀ a, ContDiff ℝ n (fun q => χ q a) := fun a => contDiff_pi.1 hχ a
  have cη : ∀ a, ContDiff ℝ n (fun q => η q a) := fun a => contDiff_pi.1 hη a
  change ContDiff ℝ n (fun q => ∑ a, conj (χ q a) * ∑ b, M a b * η q b)
  refine ContDiff.sum fun a _ => ContDiff.mul (conjCLE.toContinuousLinearMap.contDiff.comp (cχ a)) ?_
  exact ContDiff.sum fun b _ => contDiff_const.mul (cη b)

theorem contDiffAt_br (M : Matrix s s ℂ) {χ η : ST → s → ℂ} {n : WithTop ℕ∞} {p : ST} (hχ : ContDiffAt ℝ n χ p)
    (hη : ContDiffAt ℝ n η p) : ContDiffAt ℝ n (fun q => br M (χ q) (η q)) p := by
  have cχ : ∀ a, ContDiffAt ℝ n (fun q => χ q a) p := fun a => contDiffAt_pi.1 hχ a
  have cη : ∀ a, ContDiffAt ℝ n (fun q => η q a) p := fun a => contDiffAt_pi.1 hη a
  change ContDiffAt ℝ n (fun q => ∑ a, conj (χ q a) * ∑ b, M a b * η q b) p
  refine ContDiffAt.sum fun a _ => ContDiffAt.mul (conjCLE.toContinuousLinearMap.contDiff.contDiffAt.comp p (cχ a)) ?_
  exact ContDiffAt.sum fun b _ => contDiffAt_const.mul (cη b)

theorem differentiableAt_re {f : ST → ℂ} {p : ST} (hf : DifferentiableAt ℝ f p) :
    DifferentiableAt ℝ (fun q => (f q).re) p :=
  (reCLM.hasFDerivAt.comp p hf.hasFDerivAt).differentiableAt

theorem differentiableAt_im {f : ST → ℂ} {p : ST} (hf : DifferentiableAt ℝ f p) :
    DifferentiableAt ℝ (fun q => (f q).im) p :=
  (imCLM.hasFDerivAt.comp p hf.hasFDerivAt).differentiableAt

theorem d_re {f : ST → ℂ} {p : ST} (hf : DifferentiableAt ℝ f p) (w : ST) :
    fderiv ℝ (fun q => (f q).re) p w = (fderiv ℝ f p w).re := by
  have h : HasFDerivAt (fun q => (f q).re) (reCLM.comp (fderiv ℝ f p)) p := reCLM.hasFDerivAt.comp p hf.hasFDerivAt
  rw [h.fderiv]
  rfl

theorem d_im {f : ST → ℂ} {p : ST} (hf : DifferentiableAt ℝ f p) (w : ST) :
    fderiv ℝ (fun q => (f q).im) p w = (fderiv ℝ f p w).im := by
  have h : HasFDerivAt (fun q => (f q).im) (imCLM.comp (fderiv ℝ f p)) p := imCLM.hasFDerivAt.comp p hf.hasFDerivAt
  rw [h.fderiv]
  rfl

/-- The covariant derivative `∂_w χ + i a χ`. -/
noncomputable def cov (w : ST) (a : ST → ℝ) (χ : ST → s → ℂ) : ST → s → ℂ :=
  fun q => fderiv ℝ χ q w + (I * (a q : ℂ)) • χ q

/-- The product rule with covariant derivatives: the phase terms cancel between the two factors. -/
theorem d_br (M : Matrix s s ℂ) {χ η : ST → s → ℂ} {p : ST} (hχ : DifferentiableAt ℝ χ p)
    (hη : DifferentiableAt ℝ η p) (w : ST) (a : ST → ℝ) :
    fderiv ℝ (fun q => br M (χ q) (η q)) p w = br M (cov w a χ p) (η p) + br M (χ p) (cov w a η p) := by
  rw [(hasFDerivAt_br M hχ hη).2]
  unfold cov
  rw [br_add_left, br_add_right, br_smul_left, br_smul_right, map_mul, conj_I, conj_ofReal]
  ring

theorem d_re_br (M : Matrix s s ℂ) {χ η : ST → s → ℂ} {p : ST} (hχ : DifferentiableAt ℝ χ p)
    (hη : DifferentiableAt ℝ η p) (w : ST) (a : ST → ℝ) :
    fderiv ℝ (fun q => (br M (χ q) (η q)).re) p w = (br M (cov w a χ p) (η p) + br M (χ p) (cov w a η p)).re := by
  rw [d_re (hasFDerivAt_br M hχ hη).1, d_br M hχ hη w a]

theorem d_im_br (M : Matrix s s ℂ) {χ η : ST → s → ℂ} {p : ST} (hχ : DifferentiableAt ℝ χ p)
    (hη : DifferentiableAt ℝ η p) (w : ST) (a : ST → ℝ) :
    fderiv ℝ (fun q => (br M (χ q) (η q)).im) p w = (br M (cov w a χ p) (η p) + br M (χ p) (cov w a η p)).im := by
  rw [d_im (hasFDerivAt_br M hχ hη).1, d_br M hχ hη w a]

theorem differentiableAt_dv {χ : ST → s → ℂ} {p : ST} (hχ : ContDiffAt ℝ 2 χ p) (w : ST) :
    DifferentiableAt ℝ (fun q => fderiv ℝ χ q w) p :=
  ((hχ.fderiv_right (m := 1) (by norm_num)).clm_apply contDiffAt_const).differentiableAt one_ne_zero

theorem dv_comm {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] {f : ST → F} {p : ST}
    (hf : ContDiffAt ℝ 2 f p) (v w : ST) :
    fderiv ℝ (fun q => fderiv ℝ f q w) p v = fderiv ℝ (fun q => fderiv ℝ f q v) p w := by
  have hd : DifferentiableAt ℝ (fderiv ℝ f) p :=
    (hf.fderiv_right (m := 1) (by norm_num)).differentiableAt one_ne_zero
  have e : ∀ a b : ST, fderiv ℝ (fun q => fderiv ℝ f q b) p a = fderiv ℝ (fderiv ℝ f) p a b := by
    intro a b
    rw [fderiv_clm_apply hd (differentiableAt_const _)]
    simp
  rw [e, e]
  exact (hf.isSymmSndFDerivAt (by simp)).eq _ _

theorem hasFDerivAt_phase {a : ST → ℝ} {p : ST} (ha : DifferentiableAt ℝ a p) :
    HasFDerivAt (fun q => I * (a q : ℂ)) (I • ofRealCLM.comp (fderiv ℝ a p)) p :=
  (ofRealCLM.hasFDerivAt.comp p ha.hasFDerivAt).const_mul I

theorem differentiableAt_cov {χ : ST → s → ℂ} {a : ST → ℝ} {p : ST} (hχ : ContDiffAt ℝ 2 χ p)
    (ha : DifferentiableAt ℝ a p) (w : ST) : DifferentiableAt ℝ (cov w a χ) p :=
  (differentiableAt_dv hχ w).add ((hasFDerivAt_phase ha).differentiableAt.smul (hχ.differentiableAt two_ne_zero))

theorem contDiff_cov {χ : ST → s → ℂ} {a : ST → ℝ} (hχ : ContDiff ℝ 2 χ) (ha : ContDiff ℝ 1 a) (w : ST) :
    ContDiff ℝ 1 (cov w a χ) :=
  ((hχ.fderiv_right (m := 1) (by norm_num)).clm_apply contDiff_const).add
    ((contDiff_const.mul (ofRealCLM.contDiff.comp ha)).smul (hχ.of_le (by norm_num)))

theorem fderiv_cov {χ : ST → s → ℂ} {b : ST → ℝ} {p : ST} (hχ : ContDiffAt ℝ 2 χ p)
    (hb : DifferentiableAt ℝ b p) (v w : ST) :
    fderiv ℝ (cov v b χ) p w = fderiv ℝ (fun q => fderiv ℝ χ q v) p w
      + ((I * (b p : ℂ)) • fderiv ℝ χ p w + (I * (fderiv ℝ b p w : ℂ)) • χ p) := by
  have h : HasFDerivAt (cov v b χ) (fderiv ℝ (fun q => fderiv ℝ χ q v) p
      + ((I * (b p : ℂ)) • fderiv ℝ χ p + (I • ofRealCLM.comp (fderiv ℝ b p)).smulRight (χ p))) p :=
    (differentiableAt_dv hχ v).hasFDerivAt.add
      ((hasFDerivAt_phase hb).smul (hχ.differentiableAt two_ne_zero).hasFDerivAt)
  rw [h.fderiv]
  rfl

/-- **Commutator of covariant derivatives**: `[∂_w + i a, ∂_v + i b] χ = i (∂_w b - ∂_v a) χ`. -/
theorem cov_comm {χ : ST → s → ℂ} {a b : ST → ℝ} {p : ST} (hχ : ContDiffAt ℝ 2 χ p)
    (ha : DifferentiableAt ℝ a p) (hb : DifferentiableAt ℝ b p) (w v : ST) :
    cov w a (cov v b χ) p
      = cov v b (cov w a χ) p + (I * ((fderiv ℝ b p w - fderiv ℝ a p v : ℝ) : ℂ)) • χ p := by
  change fderiv ℝ (cov v b χ) p w + (I * (a p : ℂ)) • cov v b χ p
    = fderiv ℝ (cov w a χ) p v + (I * (b p : ℂ)) • cov w a χ p + _
  rw [fderiv_cov hχ hb, fderiv_cov hχ ha, dv_comm hχ w v]
  unfold cov
  funext k
  simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul]
  push_cast
  ring

theorem cov_congr {χ η : ST → s → ℂ} {p : ST} (h : χ =ᶠ[𝓝 p] η) (w : ST) (a : ST → ℝ) :
    cov w a χ p = cov w a η p := by
  unfold cov
  rw [h.fderiv_eq, h.eq_of_nhds]

theorem cov_add {χ η : ST → s → ℂ} {p : ST} (hχ : DifferentiableAt ℝ χ p) (hη : DifferentiableAt ℝ η p)
    (w : ST) (a : ST → ℝ) : cov w a (fun q => χ q + η q) p = cov w a χ p + cov w a η p := by
  unfold cov
  rw [fderiv_fun_add hχ hη, _root_.add_apply, smul_add]
  abel

theorem cov_sum {ι : Type*} (t : Finset ι) (χ : ι → ST → s → ℂ) {p : ST} (hχ : ∀ k ∈ t, DifferentiableAt ℝ (χ k) p)
    (w : ST) (a : ST → ℝ) : cov w a (fun q => ∑ k ∈ t, χ k q) p = ∑ k ∈ t, cov w a (χ k) p := by
  unfold cov
  rw [fderiv_fun_sum hχ, _root_.sum_apply, Finset.smul_sum, ← Finset.sum_add_distrib]

theorem hasFDerivAt_mulVec (M : Matrix s s ℂ) {χ : ST → s → ℂ} {p : ST} (hχ : DifferentiableAt ℝ χ p) :
    HasFDerivAt (fun q => M *ᵥ χ q)
      (((LinearMap.toContinuousLinearMap M.mulVecLin).restrictScalars ℝ).comp (fderiv ℝ χ p)) p :=
  ((LinearMap.toContinuousLinearMap M.mulVecLin).restrictScalars ℝ).hasFDerivAt.comp p hχ.hasFDerivAt

theorem cov_mulVec (M : Matrix s s ℂ) {χ : ST → s → ℂ} {p : ST} (hχ : DifferentiableAt ℝ χ p) (w : ST)
    (a : ST → ℝ) : cov w a (fun q => M *ᵥ χ q) p = M *ᵥ cov w a χ p := by
  unfold cov
  rw [(hasFDerivAt_mulVec M hχ).fderiv, mulVec_add, mulVec_smul]
  rfl

/-! The Dirac equation with covariant derivatives. -/

/-- `D_t = ∂_t - i φ`. -/
noncomputable def Dt (φ : ST → ℝ) (χ : ST → s → ℂ) : ST → s → ℂ := cov (1, 0) (fun q => -φ q) χ

/-- `D_k = ∂_k + i A_k / c`. -/
noncomputable def Dk (c : ℝ) (A : Fin 3 → ST → ℝ) (k : Fin 3) (χ : ST → s → ℂ) : ST → s → ℂ :=
  cov (0, Pi.single k 1) (fun q => c⁻¹ * A k q) χ

/-- The vector `-c Σ_k α_k X_k - i c² β Y`. -/
noncomputable def rhsVec (c : ℝ) (α : Fin 3 → Matrix s s ℂ) (β : Matrix s s ℂ) (X : Fin 3 → s → ℂ) (Y : s → ℂ) :
    s → ℂ :=
  (∑ k, (-(c : ℂ) • α k) *ᵥ X k) + (-(I * (c : ℂ) ^ 2) • β) *ᵥ Y

theorem br_rhs_right (c : ℝ) (α : Fin 3 → Matrix s s ℂ) (β M : Matrix s s ℂ) (u : s → ℂ) (X : Fin 3 → s → ℂ)
    (Y : s → ℂ) : br M u (rhsVec c α β X Y)
      = -(c : ℂ) * (∑ k, br (M * α k) u (X k)) - I * (c : ℂ) ^ 2 * br (M * β) u Y := by
  have h : ∀ k, br M u ((-(c : ℂ) • α k) *ᵥ X k) = -(c : ℂ) * br (M * α k) u (X k) := fun k => by
    rw [br_mulVec_right, Matrix.mul_smul, br_matrix_smul]
  unfold rhsVec
  rw [br_add_right, br_sum_right, br_mulVec_right, Matrix.mul_smul, br_matrix_smul, Finset.mul_sum]
  simp only [h]
  ring

theorem br_rhs_left (c : ℝ) (α : Fin 3 → Matrix s s ℂ) (β M : Matrix s s ℂ) (C1_herm : ∀ k, (α k)ᴴ = α k)
    (C1_herm_beta : βᴴ = β) (v : s → ℂ) (X : Fin 3 → s → ℂ) (Y : s → ℂ) : br M (rhsVec c α β X Y) v
      = -(c : ℂ) * (∑ k, br (α k * M) (X k) v) + I * (c : ℂ) ^ 2 * br (β * M) Y v := by
  have h1 : ∀ k, br M ((-(c : ℂ) • α k) *ᵥ X k) v = -(c : ℂ) * br (α k * M) (X k) v := by
    intro k
    rw [br_mulVec_left, conjTranspose_smul, C1_herm, Matrix.smul_mul, br_matrix_smul]
    simp
  have h2 : br M ((-(I * (c : ℂ) ^ 2) • β) *ᵥ Y) v = I * (c : ℂ) ^ 2 * br (β * M) Y v := by
    rw [br_mulVec_left, conjTranspose_smul, C1_herm_beta, Matrix.smul_mul, br_matrix_smul]
    simp [← Complex.ofReal_pow]
  unfold rhsVec
  rw [br_add_left, br_sum_left, h2, Finset.mul_sum]
  simp only [h1]

/-- The Dirac equation solved for the covariant time derivative. -/
theorem dirac_cov (c : ℝ) (A3_c : c ≠ 0) (α : Fin 3 → Matrix s s ℂ) (β : Matrix s s ℂ) (A : Fin 3 → ST → ℝ)
    (φ : ST → ℝ) (ψ : ST → s → ℂ) (q : ST) (C1_dirac : DiracAt (n := 2) c α β A φ ψ q) :
    Dt φ ψ q = rhsVec c α β (fun k => Dk c A k ψ q) (ψ q) := by
  have hc : (c : ℂ) ≠ 0 := ofReal_ne_zero.2 A3_c
  have hk : ∀ k : Fin 3, (-(I * (c : ℂ))) • dx k ψ q + (A k q : ℂ) • ψ q = (-(I * (c : ℂ))) • Dk c A k ψ q := by
    intro k
    unfold Dk cov dx
    rw [smul_add, smul_smul]
    congr 2
    push_cast
    field_simp
    rw [I_sq]
    ring
  have h := C1_dirac
  unfold DiracAt at h
  simp only [hk] at h
  have h' : dt ψ q = (-I) • ((∑ k, α k *ᵥ ((-(I * (c : ℂ))) • Dk c A k ψ q))
      + ((c : ℂ) ^ 2) • (β *ᵥ ψ q) - (φ q : ℂ) • ψ q) := by
    rw [← h, smul_smul, neg_mul, I_mul_I, neg_neg, one_smul]
  have e : (-I) • ∑ k, α k *ᵥ ((-(I * (c : ℂ))) • Dk c A k ψ q) = ∑ k, (-(c : ℂ) • α k) *ᵥ Dk c A k ψ q := by
    rw [Finset.smul_sum]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [mulVec_smul, smul_smul, smul_mulVec]
    congr 1
    linear_combination (c : ℂ) * I_mul_I
  unfold Dt cov rhsVec
  change dt ψ q + (I * ((-φ q : ℝ) : ℂ)) • ψ q = _
  rw [h', smul_sub, smul_add, e, smul_mulVec]
  funext a
  simp only [Pi.add_apply, Pi.sub_apply, Pi.smul_apply, smul_eq_mul]
  push_cast
  ring

/-- A covariant derivative of the Dirac equation, where it holds in a neighbourhood. -/
theorem cov_dirac (c : ℝ) (A3_c : c ≠ 0) (α : Fin 3 → Matrix s s ℂ) (β : Matrix s s ℂ) (A : Fin 3 → ST → ℝ)
    (φ : ST → ℝ) (ψ : ST → s → ℂ) (p : ST) (F1_psi : ContDiffAt ℝ 2 ψ p)
    (F1_A : ∀ k, DifferentiableAt ℝ (A k) p) (C1_dirac : ∀ᶠ q in 𝓝 p, DiracAt (n := 2) c α β A φ ψ q)
    (w : ST) (a : ST → ℝ) :
    cov w a (Dt φ ψ) p = rhsVec c α β (fun k => cov w a (Dk c A k ψ) p) (cov w a ψ p) := by
  have e : Dt φ ψ =ᶠ[𝓝 p] fun q => (∑ k, (-(c : ℂ) • α k) *ᵥ Dk c A k ψ q) + (-(I * (c : ℂ) ^ 2) • β) *ᵥ ψ q :=
    C1_dirac.mono fun q h => dirac_cov c A3_c α β A φ ψ q h
  have dD : ∀ k, DifferentiableAt ℝ (Dk c A k ψ) p := fun k =>
    differentiableAt_cov F1_psi ((F1_A k).const_mul _) _
  have dψ : DifferentiableAt ℝ ψ p := F1_psi.differentiableAt two_ne_zero
  have dM : ∀ k, DifferentiableAt ℝ (fun q => (-(c : ℂ) • α k) *ᵥ Dk c A k ψ q) p := fun k =>
    (hasFDerivAt_mulVec _ (dD k)).differentiableAt
  rw [cov_congr e, cov_add (DifferentiableAt.fun_sum fun k _ => dM k) (hasFDerivAt_mulVec _ dψ).differentiableAt,
    cov_sum _ _ (fun k _ => dM k), cov_mulVec _ dψ]
  unfold rhsVec
  congr 1
  exact Finset.sum_congr rfl fun k _ => cov_mulVec _ (dD k) _ _

end AimProofs.DiracStress
