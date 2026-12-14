/- Copyright (C) 2026 Eric Brown -/
/-
A worked certificate: the density `exp (-|x - e|^2) + exp (-|x + e|^2)` on `R^3`, `e = (1, 0, 0)`, has exactly three
critical points, a saddle with one positive and two negative Hessian eigenvalues at the origin and two points with
three negative ones. The certificate is checked by the Lean kernel in exact rational arithmetic.
-/
import AimProofs.CertifyChecker

namespace AimProofs.Certify.TwoGaussian

/-- Two Gaussians of weight and exponent 1, centred at `(1, 0, 0)` and `(-1, 0, 0)`. -/
def model : GModel 2 3 := ⟨![1, 1], ![1, 1], ![![1, 0, 0], ![-1, 0, 0]]⟩

/-- A diagonal rational array. -/
def diag3 (a b c : ℚ) : Fin 3 → Fin 3 → ℚ := ![![a, 0, 0], ![0, b, 0], ![0, 0, c]]

/-- Isolating box of the point near `(-0.9575, 0, 0)`. -/
def boxMinus : KCert 3 :=
  ⟨⟨![-393/400, -1/40, -1/40], ![-373/400, 1/40, 1/40]⟩, diag3 (-59/100) (-49/100) (-49/100), diag3 1 1 1⟩

/-- Isolating box of the origin. -/
def boxZero : KCert 3 :=
  ⟨⟨![-1/20, -1/20, -1/20], ![1/20, 1/20, 1/20]⟩, diag3 (68/100) (-68/100) (-68/100), diag3 1 1 1⟩

/-- Isolating box of the point near `(0.9575, 0, 0)`. -/
def boxPlus : KCert 3 :=
  ⟨⟨![373/400, -1/40, -1/40], ![393/400, 1/40, 1/40]⟩, diag3 (-59/100) (-49/100) (-49/100), diag3 1 1 1⟩

/-- The subdivision of the segment from `(-1, 0, 0)` to `(1, 0, 0)`. -/
def tree : Tree 3 :=
  .split 0 (1/20)
    (.split 0 (-373/400)
      (.split 0 (-393/400) (.excl 0) (.inK 0))
      (.split 0 (-1/20)
        (.split 0 (-393/800) (.split 0 (-1139/1600) (.mv ![1, 0, 0]) (.excl 0))
          (.split 0 (-433/1600) (.excl 0) (.split 0 (-513/3200) (.excl 0) (.mv ![1, 0, 0]))))
        (.inK 1)))
    (.split 0 (393/400)
      (.split 0 (373/400)
        (.split 0 (393/800)
          (.split 0 (433/1600) (.split 0 (513/3200) (.mv ![1, 0, 0]) (.excl 0)) (.excl 0))
          (.split 0 (1139/1600) (.excl 0) (.mv ![1, 0, 0])))
        (.inK 2))
      (.excl 0))

/-- The certificate. -/
def cert : Certificate 3 := ⟨⟨![-1, 0, 0], ![1, 0, 0]⟩, [boxMinus, boxZero, boxPlus], tree⟩

/-- The kernel accepts the certificate. -/
theorem cert_accepted : cert.check model = true := by decide +kernel

/-- The numbers of positive and negative eigenvalues that the checker reads in the three boxes. -/
theorem cert_types : (boxMinus.pos model = 0 ∧ boxMinus.neg model = 3) ∧
    (boxZero.pos model = 1 ∧ boxZero.neg model = 2) ∧ (boxPlus.pos model = 0 ∧ boxPlus.neg model = 3) := by
  decide +kernel

theorem grad_zero : model.grad 0 = 0 := by
  funext i
  fin_cases i <;>
    simp [GModel.grad, ggrad, gfac, GModel.rw', GModel.rα, GModel.rA, rv, model, Fin.sum_univ_two, Fin.sum_univ_three]

/-- **All critical points of a two-Gaussian density.** Exactly three on all of `R^3`: the origin, nondegenerate with
one positive and two negative eigenvalues, and one point in each of two boxes of side `1/20` around
`(±0.9575, 0, 0)`, nondegenerate with three negative eigenvalues. -/
theorem three_critical_points :
    {x | fderiv ℝ model.f x = 0}.ncard = 3 ∧
    (fderiv ℝ model.f 0 = 0 ∧
      ∃ hH : (model.hess 0).IsHermitian, (model.hess 0).det ≠ 0 ∧ numPos hH = 1 ∧ numNeg hH = 2) ∧
    (∃ x ∈ boxMinus.B.set, fderiv ℝ model.f x = 0 ∧
      ∃ hH : (model.hess x).IsHermitian, (model.hess x).det ≠ 0 ∧ numPos hH = 0 ∧ numNeg hH = 3) ∧
    (∃ x ∈ boxPlus.B.set, fderiv ℝ model.f x = 0 ∧
      ∃ hH : (model.hess x).IsHermitian, (model.hess x).det ≠ 0 ∧ numPos hH = 0 ∧ numNeg hH = 3) := by
  obtain ⟨hn, -, hk⟩ := Certificate.sound model cert cert_accepted
  have mem : boxMinus ∈ cert.ks ∧ boxZero ∈ cert.ks ∧ boxPlus ∈ cert.ks := by
    simp [cert]
  have z : fderiv ℝ model.f 0 = 0 := (fderiv_gsum_eq_zero_iff _ _ _ 0).2 grad_zero
  have z0 : (0 : Fin 3 → ℝ) ∈ boxZero.B.set := by
    intro i
    fin_cases i <;> norm_num [boxZero]
  refine ⟨hn, ⟨z, ?_⟩, ?_, ?_⟩
  · obtain ⟨x, -, -, huniq, -, hd, hH, hp, hq⟩ := hk _ mem.2.1
    obtain rfl := huniq 0 z0 z
    exact ⟨hH, hd, hp.trans cert_types.2.1.1, hq.trans cert_types.2.1.2⟩
  · obtain ⟨x, hx, he, -, -, hd, hH, hp, hq⟩ := hk _ mem.1
    exact ⟨x, hx, he, hH, hd, hp.trans cert_types.1.1, hq.trans cert_types.1.2⟩
  · obtain ⟨x, hx, he, -, -, hd, hH, hp, hq⟩ := hk _ mem.2.2
    exact ⟨x, hx, he, hH, hd, hp.trans cert_types.2.2.1, hq.trans cert_types.2.2.2⟩

/-- The model's function is the density written out. -/
theorem model_f_eq (x : Fin 3 → ℝ) :
    model.f x = Real.exp (-((x 0 - 1) ^ 2 + x 1 ^ 2 + x 2 ^ 2)) + Real.exp (-((x 0 + 1) ^ 2 + x 1 ^ 2 + x 2 ^ 2)) := by
  simp [GModel.f, gsum, gfac, GModel.rw', GModel.rα, GModel.rA, rv, model, Fin.sum_univ_two, Fin.sum_univ_three]

end AimProofs.Certify.TwoGaussian
