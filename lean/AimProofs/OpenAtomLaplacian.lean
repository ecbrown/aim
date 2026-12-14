/- Copyright (C) 2026 Eric Brown -/
/-
The time-dependent first variation of the action of the Laplacian representative of the Schroedinger Lagrangian
density, over a family of regions that move and deform.

Atomic units, one particle of unit mass, a real multiplicative potential `W`, no vector potential. The wave function
is `ψ = u + i v` with real `u`, `v`. The Laplacian representative is
`ℒ_K = Re (ψ* (i ∂_t ψ + (1/2) ∇²ψ - W ψ))`. It is the density `ℒ_G` of `OpenAtomAction` plus `(1/4) ∇²ρ`
(`lagK_eq_lagDens_add`), and it equals `(1/2) (u R_u + v R_v)` with `R_u = ∇²u - 2 ∂_t v - 2 W u` and
`R_v = ∇²v + 2 ∂_t u - 2 W v`, twice the real and imaginary parts of `i ∂_t ψ + (1/2) ∇²ψ - W ψ`; so it vanishes
wherever the Schroedinger equation holds. A region is the image of a rectangular box under a given family of maps;
its surface terms are pulled back to the faces of the box. The trial functions are `u + s α`, `v + s β`; they need
not solve any equation, and the family of regions is arbitrary: no region here is built from the density, so none is
an atom.

Results. Pointwise, for any smooth fields (no equation assumed), the term of `ℒ_K` linear in the variation is
`α R_u + β R_v + ∂_t (v α - u β) - div j` with `j = (1/2)(α ∇u - u ∇α + β ∇v - v ∇β)`: the field equations contracted
with the variation, plus a divergence in spacetime (`lagKLin_eq_divergence`). Integrated, the first variation of the
action over any smooth family of images of a box is the change of the content of `v α - u β` between the two times,
plus the field equations contracted with the variation and integrated over the region, minus the flux of `j` through
the boundary and the generator carried by the moving boundary, plus the density `ℒ_K` carried by the displacement of
the boundary (`hasDerivAt_actionK`). On a solution the field-equation term and the displacement term vanish, and no
term in the variation of the net flux of `∇ρ` appears, for every family (`hasDerivAt_actionK_on_solution`). Compare
`OpenAtomSchwinger`, where the density `ℒ_G` leaves a quarter of the variation of that net flux; for a stationary
state the same comparison is `OpenAtom.variation_equivalent_functional` at `λ = 1`. The cases of a fixed region
and of a box at rest are written out, and so is the vanishing of the first variation under a displacement of the
region alone.

Hypotheses of the integrated statements: `W` once, and `u`, `v`, `α`, `β` three times, continuously differentiable on
all of spacetime (which excludes point nuclei); the family of maps twice; `a ≤ b` for the box and `t₁ ≤ t₂` for the
interval. Where the Schroedinger equation is assumed it is assumed at the points of the unvaried region only. The
integrals are written on the box with the Jacobian determinant as weight; they are integrals over the image set only
where the map is injective with non-negative Jacobian determinant (`actionK_fixed_image`). The converse, that a
vanishing first variation for every variation implies the field equations, is not shown.

Register entries (`POSTULATES.md`): B4 (the action), B5 (variation over a region), E1 (which representative and
which condition select an atom), C6, F1, F3, F4. In the sense of section S this is layer 0, with every surface term
kept.
-/
import AimProofs.OpenAtomSchwinger

open MeasureTheory Set Matrix Metric
open AimProofs.Open (dt dx boxFlux)

namespace AimProofs.OpenAtom

variable {n : ℕ}

/-! ### The Laplacian representative and the field equations -/

/-- The Laplacian representative of the Schroedinger Lagrangian density:
`v ∂_t u - u ∂_t v + (1/2) (u ∇²u + v ∇²v) - W (u² + v²)`. -/
noncomputable def lagK (W u v : ℝ × Vec n → ℝ) : ℝ × Vec n → ℝ :=
  fun p => v p * dt u p - u p * dt v p + (1 / 2) * (u p * lapx u p + v p * lapx v p) - W p * (u p ^ 2 + v p ^ 2)

/-- The residual of the real part of the Schroedinger equation: `∇²u - 2 ∂_t v - 2 W u`. -/
noncomputable def resU (W u v : ℝ × Vec n → ℝ) : ℝ × Vec n → ℝ :=
  fun p => lapx u p - 2 * dt v p - 2 * W p * u p

/-- The residual of the imaginary part of the Schroedinger equation: `∇²v + 2 ∂_t u - 2 W v`. -/
noncomputable def resV (W u v : ℝ × Vec n → ℝ) : ℝ × Vec n → ℝ :=
  fun p => lapx v p + 2 * dt u p - 2 * W p * v p

/-- The term of `lagK` linear in the variation `(α, β)`. -/
noncomputable def lagKLin (W u v α β : ℝ × Vec n → ℝ) : ℝ × Vec n → ℝ :=
  fun p => β p * dt u p + v p * dt α p - α p * dt v p - u p * dt β p
    + (1 / 2) * (u p * lapx α p + α p * lapx u p + v p * lapx β p + β p * lapx v p)
    - 2 * W p * (u p * α p + v p * β p)

/-- Component `k` of the current of the generator, `(1/2)(α ∂_k u - u ∂_k α + β ∂_k v - v ∂_k β)`, as a field on
spacetime. -/
noncomputable def halfCurT (u v α β : ℝ × Vec n → ℝ) (k : Fin (n + 1)) : ℝ × Vec n → ℝ :=
  fun p => (1 / 2) * (α p * dx k u p - u p * dx k α p + β p * dx k v p - v p * dx k β p)

theorem lagK_eq_lagDens_add {W u v : ℝ × Vec n → ℝ} (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v) (p : ℝ × Vec n) :
    lagK W u v p = lagDens W u v p + (1 / 4) * lapx (rho u v) p := by
  rw [lapx_rho hu hv]
  unfold lagK lagDens
  ring

theorem lagK_eq_residuals (W u v : ℝ × Vec n → ℝ) (p : ℝ × Vec n) :
    lagK W u v p = (1 / 2) * (u p * resU W u v p + v p * resV W u v p) := by
  unfold lagK resU resV
  ring

theorem schrAt_iff_residuals (W u v : ℝ × Vec n → ℝ) (p : ℝ × Vec n) :
    SchrAt W u v p ↔ resU W u v p = 0 ∧ resV W u v p = 0 := by
  unfold SchrAt resU resV
  constructor
  · rintro ⟨h1, h2⟩
    exact ⟨by linarith, by linarith⟩
  · rintro ⟨h1, h2⟩
    exact ⟨by linarith, by linarith⟩

/-- The Laplacian representative vanishes wherever the Schroedinger equation holds. -/
theorem lagK_on_solution {W u v : ℝ × Vec n → ℝ} {p : ℝ × Vec n} (h : SchrAt W u v p) : lagK W u v p = 0 := by
  obtain ⟨h1, h2⟩ := (schrAt_iff_residuals W u v p).1 h
  rw [lagK_eq_residuals, h1, h2]
  ring

/-! ### Calculus on spacetime -/

theorem dx_add' {f g : ℝ × Vec n → ℝ} {p : ℝ × Vec n} (hf : DifferentiableAt ℝ f p) (hg : DifferentiableAt ℝ g p)
    (k : Fin (n + 1)) : dx k (fun q => f q + g q) p = dx k f p + dx k g p := by
  unfold dx
  rw [fderiv_fun_add hf hg]
  rfl

theorem dx_sub' {f g : ℝ × Vec n → ℝ} {p : ℝ × Vec n} (hf : DifferentiableAt ℝ f p) (hg : DifferentiableAt ℝ g p)
    (k : Fin (n + 1)) : dx k (fun q => f q - g q) p = dx k f p - dx k g p := by
  unfold dx
  rw [fderiv_fun_sub hf hg]
  rfl

theorem dx_mul' {f g : ℝ × Vec n → ℝ} {p : ℝ × Vec n} (hf : DifferentiableAt ℝ f p) (hg : DifferentiableAt ℝ g p)
    (k : Fin (n + 1)) : dx k (fun q => f q * g q) p = f p * dx k g p + g p * dx k f p := by
  unfold dx
  rw [fderiv_fun_mul hf hg]
  rfl

theorem dx_const_mul' {f : ℝ × Vec n → ℝ} {p : ℝ × Vec n} (hf : DifferentiableAt ℝ f p) (c : ℝ) (k : Fin (n + 1)) :
    dx k (fun q => c * f q) p = c * dx k f p := by
  unfold dx
  rw [fderiv_const_mul hf]
  rfl

theorem dx_neg' {f : ℝ × Vec n → ℝ} {p : ℝ × Vec n} (k : Fin (n + 1)) :
    dx k (fun q => -f q) p = -dx k f p := by
  unfold dx
  rw [fderiv_fun_neg]
  rfl

theorem dt_genDens {u v α β : ℝ × Vec n → ℝ} {p : ℝ × Vec n} (hu : DifferentiableAt ℝ u p)
    (hv : DifferentiableAt ℝ v p) (hα : DifferentiableAt ℝ α p) (hβ : DifferentiableAt ℝ β p) :
    dt (genDens u v α β) p = v p * dt α p + α p * dt v p - (u p * dt β p + β p * dt u p) := by
  unfold dt genDens
  rw [fderiv_fun_sub (hv.fun_mul hα) (hu.fun_mul hβ), fderiv_fun_mul hv hα, fderiv_fun_mul hu hβ]
  rfl

theorem lapx_add_mul {f g : ℝ × Vec n → ℝ} (hf : ContDiff ℝ 2 f) (hg : ContDiff ℝ 2 g) (s : ℝ) (p : ℝ × Vec n) :
    lapx (fun q => f q + s * g q) p = lapx f p + s * lapx g p := by
  unfold lapx
  rw [Finset.mul_sum, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun k _ => ?_
  have e : dx k (fun q => f q + s * g q) = fun q => dx k f q + s * dx k g q := by
    funext q
    exact dx_add_mul (hf.differentiable two_ne_zero q) (hg.differentiable two_ne_zero q) s k
  rw [e]
  exact dx_add_mul ((contDiff_dx' hf (m := 1) (by norm_num) k).differentiable one_ne_zero p)
    ((contDiff_dx' hg (m := 1) (by norm_num) k).differentiable one_ne_zero p) s k

/-- The Laplacian representative is quadratic in the variation. -/
theorem lagK_expand (W : ℝ × Vec n → ℝ) {u v α β : ℝ × Vec n → ℝ} (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v)
    (hα : ContDiff ℝ 2 α) (hβ : ContDiff ℝ 2 β) (s : ℝ) (p : ℝ × Vec n) :
    lagK W (fun q => u q + s * α q) (fun q => v q + s * β q) p
      = lagK W u v p + s * lagKLin W u v α β p + s ^ 2 * lagK W α β p := by
  unfold lagK lagKLin
  rw [dt_add_mul (hu.differentiable two_ne_zero p) (hα.differentiable two_ne_zero p) s,
    dt_add_mul (hv.differentiable two_ne_zero p) (hβ.differentiable two_ne_zero p) s,
    lapx_add_mul hu hα s p, lapx_add_mul hv hβ s p]
  ring

/-! ### The linear term is the field equations plus a divergence -/

theorem dx_halfCurT {u v α β : ℝ × Vec n → ℝ} (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v) (hα : ContDiff ℝ 2 α)
    (hβ : ContDiff ℝ 2 β) (k : Fin (n + 1)) (p : ℝ × Vec n) :
    dx k (halfCurT u v α β k) p
      = (1 / 2) * (α p * dx k (dx k u) p - u p * dx k (dx k α) p + β p * dx k (dx k v) p - v p * dx k (dx k β) p) := by
  have du := hu.differentiable two_ne_zero p
  have dv := hv.differentiable two_ne_zero p
  have dα := hα.differentiable two_ne_zero p
  have dβ := hβ.differentiable two_ne_zero p
  have ddu : DifferentiableAt ℝ (dx k u) p := (contDiff_dx' hu (m := 1) (by norm_num) k).differentiable one_ne_zero p
  have ddv : DifferentiableAt ℝ (dx k v) p := (contDiff_dx' hv (m := 1) (by norm_num) k).differentiable one_ne_zero p
  have ddα : DifferentiableAt ℝ (dx k α) p := (contDiff_dx' hα (m := 1) (by norm_num) k).differentiable one_ne_zero p
  have ddβ : DifferentiableAt ℝ (dx k β) p := (contDiff_dx' hβ (m := 1) (by norm_num) k).differentiable one_ne_zero p
  have m1 : DifferentiableAt ℝ (fun q => α q * dx k u q) p := dα.fun_mul ddu
  have m2 : DifferentiableAt ℝ (fun q => u q * dx k α q) p := du.fun_mul ddα
  have m3 : DifferentiableAt ℝ (fun q => β q * dx k v q) p := dβ.fun_mul ddv
  have m4 : DifferentiableAt ℝ (fun q => v q * dx k β q) p := dv.fun_mul ddβ
  have s1 : DifferentiableAt ℝ (fun q => α q * dx k u q - u q * dx k α q) p := m1.fun_sub m2
  have s2 : DifferentiableAt ℝ (fun q => α q * dx k u q - u q * dx k α q + β q * dx k v q) p := s1.fun_add m3
  have s3 : DifferentiableAt ℝ
      (fun q => α q * dx k u q - u q * dx k α q + β q * dx k v q - v q * dx k β q) p := s2.fun_sub m4
  unfold halfCurT
  rw [dx_const_mul' s3, dx_sub' s2 m4, dx_add' s1 m3, dx_sub' m1 m2, dx_mul' dα ddu, dx_mul' du ddα,
    dx_mul' dβ ddv, dx_mul' dv ddβ]
  ring

/-- The divergence of the generator current. -/
theorem sum_dx_halfCurT {u v α β : ℝ × Vec n → ℝ} (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v)
    (hα : ContDiff ℝ 2 α) (hβ : ContDiff ℝ 2 β) (p : ℝ × Vec n) :
    ∑ k, dx k (halfCurT u v α β k) p
      = (1 / 2) * (α p * lapx u p - u p * lapx α p + β p * lapx v p - v p * lapx β p) := by
  unfold lapx
  simp only [Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun k _ => ?_
  exact dx_halfCurT hu hv hα hβ k p

/-- **The linear term of the Laplacian representative, off shell.** For any smooth fields, with no equation assumed,
the term of `ℒ_K` linear in the variation is the two field equations contracted with the variation, plus the
divergence in spacetime of `(v α - u β, -j)`, where `j = (1/2)(α ∇u - u ∇α + β ∇v - v ∇β)`. -/
theorem lagKLin_eq_divergence (W : ℝ × Vec n → ℝ) {u v α β : ℝ × Vec n → ℝ} (hu : ContDiff ℝ 2 u)
    (hv : ContDiff ℝ 2 v) (hα : ContDiff ℝ 2 α) (hβ : ContDiff ℝ 2 β) (p : ℝ × Vec n) :
    lagKLin W u v α β p
      = α p * resU W u v p + β p * resV W u v p
        + (dt (genDens u v α β) p + ∑ k, dx k (fun q => -halfCurT u v α β k q) p) := by
  have du := hu.differentiable two_ne_zero p
  have dv := hv.differentiable two_ne_zero p
  have dα := hα.differentiable two_ne_zero p
  have dβ := hβ.differentiable two_ne_zero p
  rw [dt_genDens du dv dα dβ]
  simp only [dx_neg']
  rw [Finset.sum_neg_distrib, sum_dx_halfCurT hu hv hα hβ]
  unfold lagKLin resU resV
  ring

/-! ### Smoothness -/

theorem contDiff_lapx {f : ℝ × Vec n → ℝ} (hf : ContDiff ℝ 3 f) : ContDiff ℝ 1 (lapx f) := by
  unfold lapx
  exact ContDiff.sum fun k _ =>
    contDiff_dx' (contDiff_dx' hf (m := 2) (by norm_num) k) (m := 1) (by norm_num) k

theorem contDiff_lagK {W u v : ℝ × Vec n → ℝ} (hW : ContDiff ℝ 1 W) (hu : ContDiff ℝ 3 u) (hv : ContDiff ℝ 3 v) :
    ContDiff ℝ 1 (lagK W u v) := by
  have u1 : ContDiff ℝ 1 u := hu.of_le (by norm_num)
  have v1 : ContDiff ℝ 1 v := hv.of_le (by norm_num)
  have tu : ContDiff ℝ 1 (dt u) := contDiff_dt' hu (by norm_num)
  have tv : ContDiff ℝ 1 (dt v) := contDiff_dt' hv (by norm_num)
  unfold lagK
  exact (((v1.mul tu).sub (u1.mul tv)).add
    (contDiff_const.mul ((u1.mul (contDiff_lapx hu)).add (v1.mul (contDiff_lapx hv))))).sub
    (hW.mul ((u1.pow 2).add (v1.pow 2)))

theorem contDiff_lagKLin {W u v α β : ℝ × Vec n → ℝ} (hW : ContDiff ℝ 1 W) (hu : ContDiff ℝ 3 u)
    (hv : ContDiff ℝ 3 v) (hα : ContDiff ℝ 3 α) (hβ : ContDiff ℝ 3 β) : ContDiff ℝ 1 (lagKLin W u v α β) := by
  have o : ∀ f : ℝ × Vec n → ℝ, ContDiff ℝ 3 f → ContDiff ℝ 1 f := fun f hf => hf.of_le (by norm_num)
  have t : ∀ f : ℝ × Vec n → ℝ, ContDiff ℝ 3 f → ContDiff ℝ 1 (dt f) := fun f hf => contDiff_dt' hf (by norm_num)
  unfold lagKLin
  exact (((((((o β hβ).mul (t u hu)).add ((o v hv).mul (t α hα))).sub ((o α hα).mul (t v hv))).sub
    ((o u hu).mul (t β hβ))).add (contDiff_const.mul (((((o u hu).mul (contDiff_lapx hα)).add
    ((o α hα).mul (contDiff_lapx hu))).add ((o v hv).mul (contDiff_lapx hβ))).add
    ((o β hβ).mul (contDiff_lapx hv))))).sub
    ((contDiff_const.mul hW).mul (((o u hu).mul (o α hα)).add ((o v hv).mul (o β hβ)))))

theorem contDiff_resU {W u v : ℝ × Vec n → ℝ} (hW : ContDiff ℝ 1 W) (hu : ContDiff ℝ 3 u) (hv : ContDiff ℝ 3 v) :
    ContDiff ℝ 1 (resU W u v) := by
  unfold resU
  exact ((contDiff_lapx hu).sub (contDiff_const.mul (contDiff_dt' hv (by norm_num)))).sub
    ((contDiff_const.mul hW).mul (hu.of_le (by norm_num)))

theorem contDiff_resV {W u v : ℝ × Vec n → ℝ} (hW : ContDiff ℝ 1 W) (hu : ContDiff ℝ 3 u) (hv : ContDiff ℝ 3 v) :
    ContDiff ℝ 1 (resV W u v) := by
  unfold resV
  exact ((contDiff_lapx hv).add (contDiff_const.mul (contDiff_dt' hu (by norm_num)))).sub
    ((contDiff_const.mul hW).mul (hv.of_le (by norm_num)))

theorem contDiff_halfCurT {u v α β : ℝ × Vec n → ℝ} (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v)
    (hα : ContDiff ℝ 2 α) (hβ : ContDiff ℝ 2 β) (k : Fin (n + 1)) : ContDiff ℝ 1 (halfCurT u v α β k) := by
  have o : ∀ f : ℝ × Vec n → ℝ, ContDiff ℝ 2 f → ContDiff ℝ 1 f := fun f hf => hf.of_le (by norm_num)
  have x : ∀ f : ℝ × Vec n → ℝ, ContDiff ℝ 2 f → ContDiff ℝ 1 (dx k f) :=
    fun f hf => contDiff_dx' hf (m := 1) (by norm_num) k
  unfold halfCurT
  exact contDiff_const.mul ((((((o α hα).mul (x u hu)).sub ((o u hu).mul (x α hα))).add
    ((o β hβ).mul (x v hv))).sub ((o v hv).mul (x β hβ))))

/-- The generator current of a slice is the slice of the spacetime current. -/
theorem halfCur_slc {u v α β : ℝ × Vec n → ℝ} (hu : Differentiable ℝ u) (hv : Differentiable ℝ v)
    (hα : Differentiable ℝ α) (hβ : Differentiable ℝ β) (t : ℝ) (y : Vec n) (k : Fin (n + 1)) :
    halfCur (slc u t) (slc v t) (slc α t) (slc β t) y k = halfCurT u v α β k (t, y) := by
  unfold halfCur halfCurT
  rw [partialD_slc hu, partialD_slc hv, partialD_slc hα, partialD_slc hβ]
  rfl

theorem boxFlux_zero (a b : Vec n) : boxFlux a b (fun _ _ => 0) = 0 := by
  unfold boxFlux
  simp

/-! ### The regional action of the Laplacian representative and its first variation at one time -/

/-- The regional Lagrangian of the Laplacian representative of the trial function in the member `s` of the family,
at time `t`, written on the box. -/
noncomputable def LregK (W u v α β : ℝ × Vec n → ℝ) (Θ : ℝ × (ℝ × Vec n) → Vec n) (a b : Vec n) (s t : ℝ) : ℝ :=
  ∫ ξ in Icc a b, jac (slc (atTime Θ t) s) ξ
    * lagK W (fun q => u q + s * α q) (fun q => v q + s * β q) (t, Θ (s, (t, ξ)))

/-- The action of the Laplacian representative of the trial function over the member `s` of the family of regions,
between two times. -/
noncomputable def actionK (W u v α β : ℝ × Vec n → ℝ) (Θ : ℝ × (ℝ × Vec n) → Vec n) (a b : Vec n)
    (t₁ t₂ s : ℝ) : ℝ :=
  ∫ t in Icc t₁ t₂, LregK W u v α β Θ a b s t

/-- The field equations contracted with the variation and integrated over the unvaried region at time `t`:
`∫ (α R_u + β R_v)`, written on the box. It vanishes where the Schroedinger equation holds. -/
noncomputable def bulkK (W u v α β : ℝ × Vec n → ℝ) (Θ : ℝ × (ℝ × Vec n) → Vec n) (a b : Vec n) (t : ℝ) : ℝ :=
  ∫ ξ in Icc a b, jac (slc (atZero Θ) t) ξ
    * (α (t, slc (atZero Θ) t ξ) * resU W u v (t, slc (atZero Θ) t ξ)
      + β (t, slc (atZero Θ) t ξ) * resV W u v (t, slc (atZero Θ) t ξ))

/-- The current-flux term of the variation at time `t`: minus the flux of the generator current through the
boundary of the unvaried region, minus the generator carried by the moving boundary, pulled back to the faces. -/
noncomputable def currentFlux (u v α β : ℝ × Vec n → ℝ) (Θ : ℝ × (ℝ × Vec n) → Vec n) (a b : Vec n) (t : ℝ) : ℝ :=
  -boxFlux a b (pullFlux (slc (atZero Θ) t)
      (halfCur (slc u t) (slc v t) (slc α t) (slc β t) ∘ slc (atZero Θ) t))
    - boxFlux a b (fun i ξ => genDens u v α β (t, slc (atZero Θ) t ξ)
        * pullFlux (slc (atZero Θ) t) (vel (atZero Θ) t) i ξ)

/-- The density of the Laplacian representative carried by the displacement of the boundary at time `t`, pulled back
to the faces. It vanishes where the Schroedinger equation holds. -/
noncomputable def displacementK (W u v : ℝ × Vec n → ℝ) (Θ : ℝ × (ℝ × Vec n) → Vec n) (a b : Vec n) (t : ℝ) : ℝ :=
  boxFlux a b (fun i ξ => lagK W u v (t, slc (atTime Θ t) 0 ξ)
    * pullFlux (slc (atTime Θ t) 0) (vel (atTime Θ t) 0) i ξ)

/-- **The first variation of the regional Lagrangian of the Laplacian representative at one time**, off shell:
the rate of change of the content of the generator, plus the field equations contracted with the variation and
integrated over the region, plus the current-flux term, plus the density carried by the displacement. No equation is
assumed and no condition is placed on the family of regions. -/
theorem hasDerivAt_LregK {W u v α β : ℝ × Vec n → ℝ} (hW : ContDiff ℝ 1 W) (hu : ContDiff ℝ 3 u)
    (hv : ContDiff ℝ 3 v) (hα : ContDiff ℝ 3 α) (hβ : ContDiff ℝ 3 β) {Θ : ℝ × (ℝ × Vec n) → Vec n}
    (hΘ : ContDiff ℝ 2 Θ) (a b : Vec n) (hab : a ≤ b) (t : ℝ) :
    ∃ g' : ℝ, HasDerivAt (content (atZero Θ) (genDens u v α β) a b) g' t ∧
      HasDerivAt (fun s => LregK W u v α β Θ a b s t)
        (g' + (bulkK W u v α β Θ a b t + currentFlux u v α β Θ a b t + displacementK W u v Θ a b t)) 0 := by
  have o : ∀ f : ℝ × Vec n → ℝ, ContDiff ℝ 3 f → ContDiff ℝ 1 f := fun f hf => hf.of_le (by norm_num)
  have o2 : ∀ f : ℝ × Vec n → ℝ, ContDiff ℝ 3 f → ContDiff ℝ 2 f := fun f hf => hf.of_le (by norm_num)
  have cg : ContDiff ℝ 1 (genDens u v α β) := ((o v hv).mul (o α hα)).sub ((o u hu).mul (o β hβ))
  have h0 : ContDiff ℝ 2 (atZero Θ) := contDiff_atZero hΘ
  have h1 : ContDiff ℝ 2 (atTime Θ t) := contDiff_atTime hΘ t
  have s0 : slc (atTime Θ t) 0 = slc (atZero Θ) t := rfl
  have s1 : ContDiff ℝ 1 (slc (atZero Θ) t) := (contDiff_slc h0 t).of_le (by norm_num)
  have cL : ∀ k, ContDiff ℝ 1 (fun p => -halfCurT u v α β k p) := fun k =>
    (contDiff_halfCurT (o2 u hu) (o2 v hv) (o2 α hα) (o2 β hβ) k).neg
  obtain ⟨g', hg, hvol⟩ := total_derivative_at_time (Φ := atZero Θ) (g := genDens u v α β)
    (L := fun k p => -halfCurT u v α β k p) h0 cg cL a b hab t
  refine ⟨g', hg, ?_⟩
  set F : ℝ × Vec n → ℝ := fun z => lagK W u v (t, z.2) + z.1 * lagKLin W u v α β (t, z.2)
    + z.1 ^ 2 * lagK W α β (t, z.2) with hF
  have cF : ContDiff ℝ 1 F :=
    contDiff_quadratic (contDiff_slc (contDiff_lagK hW hu hv) t)
      (contDiff_slc (contDiff_lagKLin hW hu hv hα hβ) t) (contDiff_slc (contDiff_lagK hW hα hβ) t)
  have e : (fun s => LregK W u v α β Θ a b s t) = content (atTime Θ t) F a b := by
    funext s
    unfold LregK content
    refine setIntegral_congr_fun measurableSet_Icc fun ξ _ => ?_
    simp only [hF]
    rw [lagK_expand W (o2 u hu) (o2 v hv) (o2 α hα) (o2 β hβ)]
    rfl
  rw [e]
  refine (transport h1 cF a b hab 0).congr_deriv ?_
  have d : ∀ x, dt F (0, x) = lagKLin W u v α β (t, x) := fun x =>
    dt_quadratic (p := fun y => lagK W u v (t, y)) (q := fun y => lagKLin W u v α β (t, y))
      (r := fun y => lagK W α β (t, y)) cF (fun _ _ => rfl) x
  -- continuity of the two parts of the volume integrand
  have cP : Continuous (fun p : ℝ × Vec n => dt (genDens u v α β) p + ∑ k, dx k (fun p => -halfCurT u v α β k p) p) :=
    (AimProofs.Open.continuous_dt cg).add
      (continuous_finsetSum _ fun k _ => AimProofs.Open.continuous_dx (cL k) k)
  have cR : Continuous (fun p : ℝ × Vec n => α p * resU W u v p + β p * resV W u v p) :=
    ((o α hα).continuous.mul (contDiff_resU hW hu hv).continuous).add
      ((o β hβ).continuous.mul (contDiff_resV hW hu hv).continuous)
  have c1 : Continuous (fun ξ => jac (slc (atZero Θ) t) ξ
      * (dt (genDens u v α β) (t, slc (atZero Θ) t ξ)
        + ∑ k, dx k (fun p => -halfCurT u v α β k p) (t, slc (atZero Θ) t ξ))) :=
    continuous_weighted (Φ := slc (atZero Θ) t) (g := fun x => dt (genDens u v α β) (t, x)
      + ∑ k, dx k (fun p => -halfCurT u v α β k p) (t, x)) (contDiff_slc h0 t) (cP.comp (Continuous.prodMk_right t))
  have c2 : Continuous (fun ξ => jac (slc (atZero Θ) t) ξ
      * (α (t, slc (atZero Θ) t ξ) * resU W u v (t, slc (atZero Θ) t ξ)
        + β (t, slc (atZero Θ) t ξ) * resV W u v (t, slc (atZero Θ) t ξ))) :=
    continuous_weighted (Φ := slc (atZero Θ) t) (g := fun x => α (t, x) * resU W u v (t, x)
      + β (t, x) * resV W u v (t, x)) (contDiff_slc h0 t) (cR.comp (Continuous.prodMk_right t))
  have vol : ∫ ξ in Icc a b, jac (slc (atTime Θ t) 0) ξ * dt F (0, slc (atTime Θ t) 0 ξ)
      = (∫ ξ in Icc a b, jac (slc (atZero Θ) t) ξ
          * (dt (genDens u v α β) (t, slc (atZero Θ) t ξ)
            + ∑ k, dx k (fun p => -halfCurT u v α β k p) (t, slc (atZero Θ) t ξ)))
        + bulkK W u v α β Θ a b t := by
    unfold bulkK
    rw [← integral_add c1.integrableOn_Icc c2.integrableOn_Icc]
    refine setIntegral_congr_fun measurableSet_Icc fun ξ _ => ?_
    rw [s0, d, lagKLin_eq_divergence W (o2 u hu) (o2 v hv) (o2 α hα) (o2 β hβ)]
    ring
  have bd : boxFlux a b (fun i ξ => F (0, slc (atTime Θ t) 0 ξ)
      * pullFlux (slc (atTime Θ t) 0) (vel (atTime Θ t) 0) i ξ) = displacementK W u v Θ a b t := by
    unfold displacementK
    congr 1
    funext i ξ
    simp [hF]
  -- the flux of the current, `X = pullFlux (-j)`, `Z = pullFlux j`, `G` the generator carried by the boundary
  set X : Fin (n + 1) → Vec n → ℝ := fun i => pullFlux (slc (atZero Θ) t)
    (curAt (fun k p => -halfCurT u v α β k p) t ∘ slc (atZero Θ) t) i with hX
  set Z : Fin (n + 1) → Vec n → ℝ := fun i => pullFlux (slc (atZero Θ) t)
    (halfCur (slc u t) (slc v t) (slc α t) (slc β t) ∘ slc (atZero Θ) t) i with hZ
  set G : Fin (n + 1) → Vec n → ℝ := fun i ξ => genDens u v α β (t, slc (atZero Θ) t ξ)
    * pullFlux (slc (atZero Θ) t) (vel (atZero Θ) t) i ξ with hG
  have cX : ∀ i, Continuous (X i) := fun i =>
    (contDiff_pullFlux (contDiff_slc h0 t) ((contDiff_curAt cL t).comp s1) i).continuous
  have cG : ∀ i, Continuous (G i) := fun i => (contDiff_surface h0 cg t i).continuous
  have cur : ∀ i ξ, X i ξ = (-1 : ℝ) * Z i ξ := by
    intro i ξ
    have w : curAt (fun k p => -halfCurT u v α β k p) t ∘ slc (atZero Θ) t
        = fun y => (-1 : ℝ) • (halfCur (slc u t) (slc v t) (slc α t) (slc β t) ∘ slc (atZero Θ) t) y := by
      funext y k
      change -halfCurT u v α β k (t, slc (atZero Θ) t y)
        = (-1 : ℝ) * halfCur (slc u t) (slc v t) (slc α t) (slc β t) (slc (atZero Θ) t y) k
      rw [halfCur_slc (hu.differentiable (by norm_num)) (hv.differentiable (by norm_num))
        (hα.differentiable (by norm_num)) (hβ.differentiable (by norm_num))]
      ring
    simp only [hX, hZ]
    rw [w, pullFlux_smul]
  have cf : boxFlux a b (fun i ξ => X i ξ - G i ξ) = currentFlux u v α β Θ a b t := by
    have e1 : boxFlux a b (fun i ξ => X i ξ - G i ξ) = boxFlux a b X - boxFlux a b G :=
      boxFlux_sub a b X G cX cG
    have e2 : boxFlux a b Z = -boxFlux a b X := by
      have : boxFlux a b X = boxFlux a b (fun i ξ => (-1 : ℝ) * Z i ξ) := by
        congr 1
        funext i ξ
        exact cur i ξ
      rw [this, boxFlux_const_mul]
      ring
    unfold currentFlux
    rw [e1]
    change boxFlux a b X - boxFlux a b G = -boxFlux a b Z - boxFlux a b G
    rw [e2]
    ring
  rw [vol, bd, hvol, cf]
  ring

/-! ### From one time to the action -/

/-- The Jacobian determinant of the map of the box at time `t` in the member `s` of the family, as a function of
`(s, t, ξ)`, is once continuously differentiable. -/
theorem contDiff_jacTime {Θ : ℝ × (ℝ × Vec n) → Vec n} (hΘ : ContDiff ℝ 2 Θ) :
    ContDiff ℝ 1 (fun z : ℝ × (ℝ × Vec n) => jac (slc (atTime Θ z.2.1) z.1) z.2.2) := by
  have col : ∀ z : ℝ × (ℝ × Vec n), cols (slc (atTime Θ z.2.1) z.1) z.2.2
      = fun i => fderiv ℝ Θ z (0, (0, Pi.single i 1)) := by
    intro z
    funext i
    have hm : HasFDerivAt (fun y : Vec n => (z.1, (z.2.1, y)))
        ((0 : Vec n →L[ℝ] ℝ).prod ((0 : Vec n →L[ℝ] ℝ).prod (ContinuousLinearMap.id ℝ (Vec n)))) z.2.2 :=
      (hasFDerivAt_const _ _).prodMk ((hasFDerivAt_const _ _).prodMk (hasFDerivAt_id _))
    have h := (hΘ.differentiable two_ne_zero (z.1, (z.2.1, z.2.2))).hasFDerivAt.comp z.2.2 hm
    unfold cols
    rw [show slc (atTime Θ z.2.1) z.1 = Θ ∘ fun y : Vec n => (z.1, (z.2.1, y)) from rfl, h.fderiv]
    rfl
  have : (fun z : ℝ × (ℝ × Vec n) => jac (slc (atTime Θ z.2.1) z.1) z.2.2)
      = fun z => detCols (fun i => fderiv ℝ Θ z (0, (0, Pi.single i 1))) := by
    funext z
    simp only [jac, col]
  rw [this]
  exact (detCols (n := n)).contDiff.comp (contDiff_pi.2 fun i =>
    (hΘ.fderiv_right (m := 1) (by norm_num)).clm_apply contDiff_const)

/-- **Differentiation under the integral in time.** Let `H` be once continuously differentiable in the variation
parameter, the time and the label, and let `S` be a function of time such that at every time in the interval the
derivative at zero of the regional integral of `H` is the rate of change of the content of `g` over the region plus
`S`. Then the derivative at zero of the integral over the interval is the change of that content between the two
times plus the integral of `S`. -/
theorem hasDerivAt_timeIntegral {Θ : ℝ × (ℝ × Vec n) → Vec n} (hΘ : ContDiff ℝ 2 Θ) {g : ℝ × Vec n → ℝ}
    (hg : ContDiff ℝ 1 g) {H : ℝ × (ℝ × Vec n) → ℝ} (hH : ContDiff ℝ 1 H) (a b : Vec n) (t₁ t₂ : ℝ)
    (ht : t₁ ≤ t₂) {S : ℝ → ℝ}
    (hS : ∀ t ∈ Icc t₁ t₂, ∃ g' : ℝ, HasDerivAt (content (atZero Θ) g a b) g' t ∧
      HasDerivAt (fun s => ∫ ξ in Icc a b, H (s, (t, ξ))) (g' + S t) 0) :
    HasDerivAt (fun s => ∫ t in Icc t₁ t₂, ∫ ξ in Icc a b, H (s, (t, ξ)))
      (content (atZero Θ) g a b t₂ - content (atZero Θ) g a b t₁ + ∫ t in Icc t₁ t₂, S t) 0 := by
  have h0 : ContDiff ℝ 2 (atZero Θ) := contDiff_atZero hΘ
  set D : ℝ × Vec n → ℝ := fun p => fderiv ℝ H (0, p) (1, 0) with hD
  have cD : Continuous D :=
    ((hH.continuous_fderiv one_ne_zero).comp (Continuous.prodMk_right 0)).clm_apply continuous_const
  have fub : ∀ f : ℝ × Vec n → ℝ, Continuous f →
      ∫ p in Icc t₁ t₂ ×ˢ Icc a b, f p = ∫ t in Icc t₁ t₂, ∫ ξ in Icc a b, f (t, ξ) := by
    intro f hf
    rw [Measure.volume_eq_prod]
    exact setIntegral_prod f ((hf.continuousOn).integrableOn_compact (isCompact_Icc.prod isCompact_Icc))
  have eA : (fun s => ∫ t in Icc t₁ t₂, ∫ ξ in Icc a b, H (s, (t, ξ)))
      = fun s => ∫ p in Icc t₁ t₂ ×ˢ Icc a b, H (s, p) := by
    funext s
    rw [fub _ (show Continuous (fun p => H (s, p)) from hH.continuous.comp (Continuous.prodMk_right s))]
  have dA : HasDerivAt (fun s => ∫ t in Icc t₁ t₂, ∫ ξ in Icc a b, H (s, (t, ξ)))
      (∫ t in Icc t₁ t₂, ∫ ξ in Icc a b, D (t, ξ)) 0 := by
    rw [eA, ← fub D cD]
    exact hasDerivAt_integral_compact (μ := volume) H hH _ (isCompact_Icc.prod isCompact_Icc) 0
  have dL : ∀ t, HasDerivAt (fun s => ∫ ξ in Icc a b, H (s, (t, ξ))) (∫ ξ in Icc a b, D (t, ξ)) 0 := by
    intro t
    have cHt : ContDiff ℝ 1 (fun q : ℝ × Vec n => H (q.1, (t, q.2))) :=
      hH.comp (contDiff_fst.prodMk (contDiff_const.prodMk contDiff_snd))
    have h := hasDerivAt_integral_compact (μ := volume) _ cHt (Icc a b) isCompact_Icc 0
    refine h.congr_deriv (setIntegral_congr_fun measurableSet_Icc fun ξ _ => ?_)
    have hm : HasFDerivAt (fun q : ℝ × Vec n => (q.1, (t, q.2)))
        ((ContinuousLinearMap.fst ℝ ℝ (Vec n)).prod
          ((0 : ℝ × Vec n →L[ℝ] ℝ).prod (ContinuousLinearMap.snd ℝ ℝ (Vec n)))) (0, ξ) :=
      hasFDerivAt_fst.prodMk ((hasFDerivAt_const _ _).prodMk hasFDerivAt_snd)
    have c := ((hH.differentiable one_ne_zero) (0, (t, ξ))).hasFDerivAt.comp (0, ξ) hm
    rw [show (fun q : ℝ × Vec n => H (q.1, (t, q.2))) = H ∘ fun q : ℝ × Vec n => (q.1, (t, q.2)) from rfl,
      c.fderiv]
    rfl
  -- the content of `g` and its rate
  set K : ℝ × Vec n → ℝ := fun p => jac (slc (atZero Θ) p.1) p.2 * g (p.1, atZero Θ p) with hK
  have cK : ContDiff ℝ 1 K := contDiff_transported h0 hg
  set K' : ℝ → ℝ := fun t => ∫ ξ in Icc a b, dt K (t, ξ) with hK'
  have dG : ∀ t, HasDerivAt (content (atZero Θ) g a b) (K' t) t := fun t =>
    AimProofs.Open.hasDerivAt_regionIntegral K cK (Icc a b) isCompact_Icc t
  have cK' : Continuous K' :=
    continuous_parametric_integral_of_continuous (f := fun t ξ => dt K (t, ξ))
      (AimProofs.Open.continuous_dt cK) isCompact_Icc
  have cD' : Continuous (fun t => ∫ ξ in Icc a b, D (t, ξ)) :=
    continuous_parametric_integral_of_continuous (f := fun t ξ => D (t, ξ)) cD isCompact_Icc
  have surf : ∀ t ∈ Icc t₁ t₂, S t = (∫ ξ in Icc a b, D (t, ξ)) - K' t := by
    intro t ht'
    obtain ⟨g', hg', hL⟩ := hS t ht'
    have e1 : g' = K' t := hg'.unique (dG t)
    have e2 := (dL t).unique hL
    rw [e2, e1]
    ring
  have toInt : ∀ f : ℝ → ℝ, ∫ t in Icc t₁ t₂, f t = ∫ t in t₁..t₂, f t := by
    intro f
    rw [intervalIntegral.integral_of_le ht, integral_Icc_eq_integral_Ioc]
  have ftc : ∫ t in t₁..t₂, K' t = content (atZero Θ) g a b t₂ - content (atZero Θ) g a b t₁ :=
    intervalIntegral.integral_eq_sub_of_hasDerivAt (fun t _ => dG t) (cK'.intervalIntegrable _ _)
  refine dA.congr_deriv ?_
  rw [setIntegral_congr_fun measurableSet_Icc surf, toInt, toInt,
    intervalIntegral.integral_sub (cD'.intervalIntegrable _ _) (cK'.intervalIntegrable _ _), ftc]
  ring

/-- **The first variation of the action of the Laplacian representative over a moving region.** For any smooth
trial variation and any smooth family of images of a box, with no equation assumed, the first variation is the change
between the two times of the content of the generator `v α - u β`, plus the time integral of three terms: the field
equations contracted with the variation and integrated over the region, the current-flux term, and the density
carried by the displacement of the boundary. -/
theorem hasDerivAt_actionK {W u v α β : ℝ × Vec n → ℝ} (hW : ContDiff ℝ 1 W) (hu : ContDiff ℝ 3 u)
    (hv : ContDiff ℝ 3 v) (hα : ContDiff ℝ 3 α) (hβ : ContDiff ℝ 3 β) {Θ : ℝ × (ℝ × Vec n) → Vec n}
    (hΘ : ContDiff ℝ 2 Θ) (a b : Vec n) (hab : a ≤ b) (t₁ t₂ : ℝ) (ht : t₁ ≤ t₂) :
    HasDerivAt (actionK W u v α β Θ a b t₁ t₂)
      (content (atZero Θ) (genDens u v α β) a b t₂ - content (atZero Θ) (genDens u v α β) a b t₁
        + ∫ t in Icc t₁ t₂, (bulkK W u v α β Θ a b t + currentFlux u v α β Θ a b t
            + displacementK W u v Θ a b t)) 0 := by
  have o : ∀ f : ℝ × Vec n → ℝ, ContDiff ℝ 3 f → ContDiff ℝ 1 f := fun f hf => hf.of_le (by norm_num)
  have o2 : ∀ f : ℝ × Vec n → ℝ, ContDiff ℝ 3 f → ContDiff ℝ 2 f := fun f hf => hf.of_le (by norm_num)
  have cg : ContDiff ℝ 1 (genDens u v α β) := ((o v hv).mul (o α hα)).sub ((o u hu).mul (o β hβ))
  set J : ℝ × (ℝ × Vec n) → ℝ := fun z => jac (slc (atTime Θ z.2.1) z.1) z.2.2 with hJ
  have cJ : ContDiff ℝ 1 J := contDiff_jacTime hΘ
  set H : ℝ × (ℝ × Vec n) → ℝ := fun z => J z * (lagK W u v (z.2.1, Θ z)
    + z.1 * lagKLin W u v α β (z.2.1, Θ z) + z.1 ^ 2 * lagK W α β (z.2.1, Θ z)) with hH
  have cm : ContDiff ℝ 1 (fun z : ℝ × (ℝ × Vec n) => (z.2.1, Θ z)) :=
    (contDiff_fst.comp contDiff_snd).prodMk (hΘ.of_le (by norm_num))
  have cH : ContDiff ℝ 1 H := cJ.mul ((((contDiff_lagK hW hu hv).comp cm).add
    (contDiff_fst.mul ((contDiff_lagKLin hW hu hv hα hβ).comp cm))).add
    ((contDiff_fst.pow 2).mul ((contDiff_lagK hW hα hβ).comp cm)))
  have eL : ∀ s t, LregK W u v α β Θ a b s t = ∫ ξ in Icc a b, H (s, (t, ξ)) := by
    intro s t
    unfold LregK
    refine setIntegral_congr_fun measurableSet_Icc fun ξ _ => ?_
    simp only [hH, hJ]
    rw [lagK_expand W (o2 u hu) (o2 v hv) (o2 α hα) (o2 β hβ)]
  have eA : actionK W u v α β Θ a b t₁ t₂ = fun s => ∫ t in Icc t₁ t₂, ∫ ξ in Icc a b, H (s, (t, ξ)) := by
    funext s
    unfold actionK
    simp only [eL]
  rw [eA]
  refine hasDerivAt_timeIntegral hΘ cg cH a b t₁ t₂ ht ?_
  intro t _
  obtain ⟨g', hg, hL⟩ := hasDerivAt_LregK hW hu hv hα hβ hΘ a b hab t
  refine ⟨g', hg, ?_⟩
  have : (fun s => ∫ ξ in Icc a b, H (s, (t, ξ))) = fun s => LregK W u v α β Θ a b s t := by
    funext s
    exact (eL s t).symm
  rw [this]
  exact hL

/-! ### On a solution -/

/-- Where the Schroedinger equation holds on the unvaried region at time `t`, the field-equation term vanishes. -/
theorem bulkK_eq_zero {W u v α β : ℝ × Vec n → ℝ} {Θ : ℝ × (ℝ × Vec n) → Vec n} (a b : Vec n) (t : ℝ)
    (heq : ∀ ξ ∈ Icc a b, SchrAt W u v (t, Θ (0, (t, ξ)))) : bulkK W u v α β Θ a b t = 0 := by
  unfold bulkK
  refine setIntegral_eq_zero_of_forall_eq_zero fun ξ hξ => ?_
  have H : SchrAt W u v (t, slc (atZero Θ) t ξ) := heq ξ hξ
  obtain ⟨h1, h2⟩ := (schrAt_iff_residuals W u v _).1 H
  rw [h1, h2]
  ring

/-- Where the Schroedinger equation holds on the unvaried region at time `t`, the displacement term vanishes. -/
theorem displacementK_eq_zero {W u v : ℝ × Vec n → ℝ} {Θ : ℝ × (ℝ × Vec n) → Vec n} (a b : Vec n) (hab : a ≤ b)
    (t : ℝ) (heq : ∀ ξ ∈ Icc a b, SchrAt W u v (t, Θ (0, (t, ξ)))) : displacementK W u v Θ a b t = 0 := by
  unfold displacementK
  refine Eq.trans (boxFlux_congr_on hab (G := fun _ _ => 0) fun i ξ hξ => ?_) (boxFlux_zero a b)
  have H : SchrAt W u v (t, slc (atTime Θ t) 0 ξ) := heq ξ hξ
  rw [lagK_on_solution H, zero_mul]

/-- **The first variation of the action of the Laplacian representative on a solution.** For any smooth trial
variation and any smooth family of images of a box, the first variation is the change between the two times of the
content of the generator `v α - u β` plus the time integral of the current-flux term: minus the flux of the generator
current through the boundary, minus the generator carried by the moving boundary. No term in the variation of the net
flux of `∇ρ` appears, and no condition is placed on the family of regions. -/
theorem hasDerivAt_actionK_on_solution {W u v α β : ℝ × Vec n → ℝ} (hW : ContDiff ℝ 1 W) (hu : ContDiff ℝ 3 u)
    (hv : ContDiff ℝ 3 v) (hα : ContDiff ℝ 3 α) (hβ : ContDiff ℝ 3 β) {Θ : ℝ × (ℝ × Vec n) → Vec n}
    (hΘ : ContDiff ℝ 2 Θ) (a b : Vec n) (hab : a ≤ b) (t₁ t₂ : ℝ) (ht : t₁ ≤ t₂)
    (heq : ∀ t ∈ Icc t₁ t₂, ∀ ξ ∈ Icc a b, SchrAt W u v (t, Θ (0, (t, ξ)))) :
    HasDerivAt (actionK W u v α β Θ a b t₁ t₂)
      (content (atZero Θ) (genDens u v α β) a b t₂ - content (atZero Θ) (genDens u v α β) a b t₁
        + ∫ t in Icc t₁ t₂, currentFlux u v α β Θ a b t) 0 := by
  refine (hasDerivAt_actionK hW hu hv hα hβ hΘ a b hab t₁ t₂ ht).congr_deriv ?_
  have e : ∫ t in Icc t₁ t₂, (bulkK W u v α β Θ a b t + currentFlux u v α β Θ a b t
      + displacementK W u v Θ a b t) = ∫ t in Icc t₁ t₂, currentFlux u v α β Θ a b t := by
    refine setIntegral_congr_fun measurableSet_Icc fun t ht' => ?_
    rw [bulkK_eq_zero a b t (heq t ht'), displacementK_eq_zero a b hab t (heq t ht'), zero_add, add_zero]
  rw [e]

/-- **On a solution the action of the Laplacian representative vanishes** over any smooth image of a box that moves
with time, and any interval. -/
theorem regional_action_lagK_zero {W U V : ℝ × Vec n → ℝ} {Ψ : ℝ × Vec n → Vec n} (a b : Vec n) (t₁ t₂ : ℝ)
    (heq : ∀ t ∈ Icc t₁ t₂, ∀ ξ ∈ Icc a b, SchrAt W U V (t, Ψ (t, ξ))) :
    ∫ t in Icc t₁ t₂, ∫ ξ in Icc a b, jac (slc Ψ t) ξ * lagK W U V (t, Ψ (t, ξ)) = 0 := by
  refine setIntegral_eq_zero_of_forall_eq_zero fun t ht => ?_
  refine setIntegral_eq_zero_of_forall_eq_zero fun ξ hξ => ?_
  rw [lagK_on_solution (heq t ht ξ hξ), mul_zero]

/-! ### A fixed region -/

/-- The family of regions that depends neither on the variation parameter nor on time: the image of the box under `Φ`. -/
def fixedFamily (Φ : Vec n → Vec n) : ℝ × (ℝ × Vec n) → Vec n := fun z => Φ z.2.2

theorem contDiff_fixedFamily {Φ : Vec n → Vec n} (hΦ : ContDiff ℝ 2 Φ) : ContDiff ℝ 2 (fixedFamily Φ) :=
  hΦ.comp (contDiff_snd.comp contDiff_snd)

/-- A map that depends only on the label has velocity zero. -/
theorem vel_of_snd {Φ : Vec n → Vec n} (hΦ : Differentiable ℝ Φ) (s : ℝ) :
    vel (fun p : ℝ × Vec n => Φ p.2) s = fun _ => 0 := by
  funext ξ
  unfold vel dt
  have h : HasFDerivAt (fun p : ℝ × Vec n => Φ p.2)
      ((fderiv ℝ Φ ξ).comp (ContinuousLinearMap.snd ℝ ℝ (Vec n))) (s, ξ) :=
    (hΦ ξ).hasFDerivAt.comp (s, ξ) hasFDerivAt_snd
  rw [h.fderiv]
  simp

theorem pullFlux_zero (Φ : Vec n → Vec n) (i : Fin (n + 1)) (ξ : Vec n) : pullFlux Φ (fun _ => 0) i ξ = 0 := by
  have := pullFlux_smul Φ (fun _ => (0 : Vec n)) 0 i ξ
  simpa using this

/-- **A fixed region, off shell.** For the image of a box under a fixed map `Φ`, the first variation of the action
of the Laplacian representative is the change of the content of the generator, plus the time integral of the field
equations contracted with the variation, minus the flux of the generator current through the boundary. -/
theorem hasDerivAt_actionK_fixed {W u v α β : ℝ × Vec n → ℝ} (hW : ContDiff ℝ 1 W) (hu : ContDiff ℝ 3 u)
    (hv : ContDiff ℝ 3 v) (hα : ContDiff ℝ 3 α) (hβ : ContDiff ℝ 3 β) {Φ : Vec n → Vec n}
    (hΦ : ContDiff ℝ 2 Φ) (a b : Vec n) (hab : a ≤ b) (t₁ t₂ : ℝ) (ht : t₁ ≤ t₂) :
    HasDerivAt (actionK W u v α β (fixedFamily Φ) a b t₁ t₂)
      ((∫ ξ in Icc a b, jac Φ ξ * genDens u v α β (t₂, Φ ξ))
        - (∫ ξ in Icc a b, jac Φ ξ * genDens u v α β (t₁, Φ ξ))
        + ∫ t in Icc t₁ t₂, (bulkK W u v α β (fixedFamily Φ) a b t
            - boxFlux a b (pullFlux Φ (halfCur (slc u t) (slc v t) (slc α t) (slc β t) ∘ Φ)))) 0 := by
  have hv0 : ∀ s : ℝ, vel (fun p : ℝ × Vec n => Φ p.2) s = fun _ => 0 := fun s =>
    vel_of_snd (hΦ.differentiable two_ne_zero) s
  have hd : ∀ t, displacementK W u v (fixedFamily Φ) a b t = 0 := by
    intro t
    unfold displacementK
    change boxFlux a b (fun i ξ => lagK W u v (t, Φ ξ)
      * pullFlux Φ (vel (fun p : ℝ × Vec n => Φ p.2) 0) i ξ) = 0
    rw [hv0]
    simp [pullFlux_zero, boxFlux_zero]
  have hc : ∀ t, currentFlux u v α β (fixedFamily Φ) a b t
      = -boxFlux a b (pullFlux Φ (halfCur (slc u t) (slc v t) (slc α t) (slc β t) ∘ Φ)) := by
    intro t
    unfold currentFlux
    change -boxFlux a b (pullFlux Φ (halfCur (slc u t) (slc v t) (slc α t) (slc β t) ∘ Φ))
      - boxFlux a b (fun i ξ => genDens u v α β (t, Φ ξ)
        * pullFlux Φ (vel (fun p : ℝ × Vec n => Φ p.2) t) i ξ) = _
    rw [hv0]
    simp [pullFlux_zero, boxFlux_zero]
  refine (hasDerivAt_actionK hW hu hv hα hβ (contDiff_fixedFamily hΦ) a b hab t₁ t₂ ht).congr_deriv ?_
  have e : ∫ t in Icc t₁ t₂, (bulkK W u v α β (fixedFamily Φ) a b t + currentFlux u v α β (fixedFamily Φ) a b t
      + displacementK W u v (fixedFamily Φ) a b t)
      = ∫ t in Icc t₁ t₂, (bulkK W u v α β (fixedFamily Φ) a b t
        - boxFlux a b (pullFlux Φ (halfCur (slc u t) (slc v t) (slc α t) (slc β t) ∘ Φ))) := by
    refine setIntegral_congr_fun measurableSet_Icc fun t _ => ?_
    rw [hd t, hc t]
    ring
  rw [e]
  rfl

/-- **A fixed region, on a solution.** The first variation of the action of the Laplacian representative is the
change of the content of the generator minus the time integral of the flux of the generator current through the
boundary. -/
theorem hasDerivAt_actionK_fixed_on_solution {W u v α β : ℝ × Vec n → ℝ} (hW : ContDiff ℝ 1 W)
    (hu : ContDiff ℝ 3 u) (hv : ContDiff ℝ 3 v) (hα : ContDiff ℝ 3 α) (hβ : ContDiff ℝ 3 β) {Φ : Vec n → Vec n}
    (hΦ : ContDiff ℝ 2 Φ) (a b : Vec n) (hab : a ≤ b) (t₁ t₂ : ℝ) (ht : t₁ ≤ t₂)
    (heq : ∀ t ∈ Icc t₁ t₂, ∀ ξ ∈ Icc a b, SchrAt W u v (t, Φ ξ)) :
    HasDerivAt (actionK W u v α β (fixedFamily Φ) a b t₁ t₂)
      ((∫ ξ in Icc a b, jac Φ ξ * genDens u v α β (t₂, Φ ξ))
        - (∫ ξ in Icc a b, jac Φ ξ * genDens u v α β (t₁, Φ ξ))
        - ∫ t in Icc t₁ t₂, boxFlux a b (pullFlux Φ (halfCur (slc u t) (slc v t) (slc α t) (slc β t) ∘ Φ))) 0 := by
  refine (hasDerivAt_actionK_fixed hW hu hv hα hβ hΦ a b hab t₁ t₂ ht).congr_deriv ?_
  have e : ∫ t in Icc t₁ t₂, (bulkK W u v α β (fixedFamily Φ) a b t
      - boxFlux a b (pullFlux Φ (halfCur (slc u t) (slc v t) (slc α t) (slc β t) ∘ Φ)))
      = ∫ t in Icc t₁ t₂, -boxFlux a b (pullFlux Φ (halfCur (slc u t) (slc v t) (slc α t) (slc β t) ∘ Φ)) := by
    refine setIntegral_congr_fun measurableSet_Icc fun t ht' => ?_
    rw [bulkK_eq_zero (Θ := fixedFamily Φ) a b t (fun ξ hξ => heq t ht' ξ hξ), zero_sub]
  rw [e, integral_neg]
  exact (sub_eq_add_neg _ _).symm

/-- Where the map of the box is injective with non-negative Jacobian determinant, the regional action of a fixed
region is the integral over the image set. -/
theorem actionK_fixed_image (W u v α β : ℝ × Vec n → ℝ) {Φ : Vec n → Vec n} (hΦ : Differentiable ℝ Φ)
    (a b : Vec n) (hinj : InjOn Φ (Icc a b)) (hpos : ∀ ξ ∈ Icc a b, 0 ≤ jac Φ ξ) (t₁ t₂ s : ℝ) :
    actionK W u v α β (fixedFamily Φ) a b t₁ t₂ s
      = ∫ t in Icc t₁ t₂, ∫ x in Φ '' Icc a b,
          lagK W (fun q => u q + s * α q) (fun q => v q + s * β q) (t, x) := by
  unfold actionK LregK
  refine setIntegral_congr_fun measurableSet_Icc fun t _ => ?_
  exact (integral_image_box hΦ a b hinj hpos
    (fun x => lagK W (fun q => u q + s * α q) (fun q => v q + s * β q) (t, x))).symm

/-- **A fixed region that is the image set, on a solution.** If `Φ` is injective on the box with non-negative
Jacobian determinant, the first variation of the action of the Laplacian representative over the fixed region
`Ω = Φ '' [a, b]` is the change of the integral of the generator over `Ω` minus the time integral of the flux of the
generator current through the boundary, pulled back to the faces of the box. -/
theorem hasDerivAt_actionK_region_on_solution {W u v α β : ℝ × Vec n → ℝ} (hW : ContDiff ℝ 1 W)
    (hu : ContDiff ℝ 3 u) (hv : ContDiff ℝ 3 v) (hα : ContDiff ℝ 3 α) (hβ : ContDiff ℝ 3 β) {Φ : Vec n → Vec n}
    (hΦ : ContDiff ℝ 2 Φ) (a b : Vec n) (hab : a ≤ b) (hinj : InjOn Φ (Icc a b))
    (hpos : ∀ ξ ∈ Icc a b, 0 ≤ jac Φ ξ) (t₁ t₂ : ℝ) (ht : t₁ ≤ t₂)
    (heq : ∀ t ∈ Icc t₁ t₂, ∀ ξ ∈ Icc a b, SchrAt W u v (t, Φ ξ)) :
    HasDerivAt (fun s => ∫ t in Icc t₁ t₂, ∫ x in Φ '' Icc a b,
        lagK W (fun q => u q + s * α q) (fun q => v q + s * β q) (t, x))
      ((∫ x in Φ '' Icc a b, genDens u v α β (t₂, x)) - (∫ x in Φ '' Icc a b, genDens u v α β (t₁, x))
        - ∫ t in Icc t₁ t₂, boxFlux a b (pullFlux Φ (halfCur (slc u t) (slc v t) (slc α t) (slc β t) ∘ Φ))) 0 := by
  have h := hasDerivAt_actionK_fixed_on_solution hW hu hv hα hβ hΦ a b hab t₁ t₂ ht heq
  have e : (fun s => ∫ t in Icc t₁ t₂, ∫ x in Φ '' Icc a b,
        lagK W (fun q => u q + s * α q) (fun q => v q + s * β q) (t, x))
      = actionK W u v α β (fixedFamily Φ) a b t₁ t₂ := by
    funext s
    exact (actionK_fixed_image W u v α β (hΦ.differentiable two_ne_zero) a b hinj hpos t₁ t₂ s).symm
  rw [e, integral_image_box (hΦ.differentiable two_ne_zero) a b hinj hpos (fun x => genDens u v α β (t₂, x)),
    integral_image_box (hΦ.differentiable two_ne_zero) a b hinj hpos (fun x => genDens u v α β (t₁, x))]
  exact h

/-! ### A fixed box -/

theorem jac_id_eq_one (ξ : Vec n) : jac (fun y : Vec n => y) ξ = 1 := by
  unfold jac
  rw [detCols_apply]
  have : (Matrix.of fun k i => cols (fun y : Vec n => y) ξ i k) = 1 := by
    ext k i
    simp [cols, Matrix.one_apply, Pi.single_apply]
  rw [this, Matrix.det_one]

theorem pullFlux_id_eq (W : Vec n → Vec n) (i : Fin (n + 1)) (ξ : Vec n) :
    pullFlux (fun y : Vec n => y) W i ξ = W ξ i := by
  rw [pullFlux_eq_cramer]
  have : (Matrix.of fun k j => cols (fun y : Vec n => y) ξ j k) = 1 := by
    ext k j
    simp [cols, Matrix.one_apply, Pi.single_apply]
  rw [this, Matrix.cramer_one]
  rfl

/-- The action of the Laplacian representative over a box at rest. -/
theorem actionK_box (W u v α β : ℝ × Vec n → ℝ) (a b : Vec n) (t₁ t₂ s : ℝ) :
    actionK W u v α β (fixedFamily fun y => y) a b t₁ t₂ s
      = ∫ t in Icc t₁ t₂, ∫ x in Icc a b, lagK W (fun q => u q + s * α q) (fun q => v q + s * β q) (t, x) := by
  unfold actionK LregK
  refine setIntegral_congr_fun measurableSet_Icc fun t _ => ?_
  refine setIntegral_congr_fun measurableSet_Icc fun x _ => ?_
  change jac (fun y : Vec n => y) x * _ = _
  rw [jac_id_eq_one, one_mul]
  rfl

/-- **A box at rest, on a solution.** The first variation of the action of the Laplacian representative over the
box `[a, b]` is the change between the two times of the integral of the generator `v α - u β` over the box, minus the
time integral of the outward flux of the generator current through the six faces. -/
theorem hasDerivAt_actionK_box_on_solution {W u v α β : ℝ × Vec n → ℝ} (hW : ContDiff ℝ 1 W)
    (hu : ContDiff ℝ 3 u) (hv : ContDiff ℝ 3 v) (hα : ContDiff ℝ 3 α) (hβ : ContDiff ℝ 3 β)
    (a b : Vec n) (hab : a ≤ b) (t₁ t₂ : ℝ) (ht : t₁ ≤ t₂)
    (heq : ∀ t ∈ Icc t₁ t₂, ∀ x ∈ Icc a b, SchrAt W u v (t, x)) :
    HasDerivAt (fun s => ∫ t in Icc t₁ t₂, ∫ x in Icc a b,
        lagK W (fun q => u q + s * α q) (fun q => v q + s * β q) (t, x))
      ((∫ x in Icc a b, genDens u v α β (t₂, x)) - (∫ x in Icc a b, genDens u v α β (t₁, x))
        - ∫ t in Icc t₁ t₂, boxFlux a b (fun i x => halfCurT u v α β i (t, x))) 0 := by
  have h := hasDerivAt_actionK_fixed_on_solution hW hu hv hα hβ (Φ := fun y : Vec n => y) contDiff_id a b hab
    t₁ t₂ ht heq
  have e : (fun s => ∫ t in Icc t₁ t₂, ∫ x in Icc a b,
        lagK W (fun q => u q + s * α q) (fun q => v q + s * β q) (t, x))
      = actionK W u v α β (fixedFamily fun y => y) a b t₁ t₂ := by
    funext s
    exact (actionK_box W u v α β a b t₁ t₂ s).symm
  have hf : ∀ t, boxFlux a b (pullFlux (fun y : Vec n => y)
      (halfCur (slc u t) (slc v t) (slc α t) (slc β t) ∘ fun y : Vec n => y))
      = boxFlux a b (fun i x => halfCurT u v α β i (t, x)) := by
    intro t
    congr 1
    funext i x
    rw [pullFlux_id_eq]
    exact halfCur_slc (hu.differentiable (by norm_num)) (hv.differentiable (by norm_num))
      (hα.differentiable (by norm_num)) (hβ.differentiable (by norm_num)) t x i
  rw [e]
  simp only [jac_id_eq_one, one_mul, hf] at h
  exact h

/-! ### A free displacement of the region -/

theorem halfCur_zero_variation (u v : Vec n → ℝ) :
    halfCur u v (fun _ => (0 : ℝ)) (fun _ => (0 : ℝ)) = fun _ _ => 0 := by
  funext x k
  simp [halfCur, partialD]

/-- **A free displacement of the region is stationary for the Laplacian representative.** Keep the state at a
solution and vary only the family of regions, `α = β = 0`: the first variation of the action vanishes, whatever the
family. The same variation of the action of the gradient representative leaves a quarter of the net flux of `∇ρ`
swept by the boundary (`hasDerivAt_action` and `surfTerm_eq_current_net_flux`). -/
theorem actionK_displacement_stationary {W u v : ℝ × Vec n → ℝ} (hW : ContDiff ℝ 1 W) (hu : ContDiff ℝ 3 u)
    (hv : ContDiff ℝ 3 v) {Θ : ℝ × (ℝ × Vec n) → Vec n} (hΘ : ContDiff ℝ 2 Θ) (a b : Vec n) (hab : a ≤ b)
    (t₁ t₂ : ℝ) (ht : t₁ ≤ t₂) (heq : ∀ t ∈ Icc t₁ t₂, ∀ ξ ∈ Icc a b, SchrAt W u v (t, Θ (0, (t, ξ)))) :
    HasDerivAt (actionK W u v (fun _ => (0 : ℝ)) (fun _ => (0 : ℝ)) Θ a b t₁ t₂) 0 0 := by
  have h := hasDerivAt_actionK_on_solution hW hu hv (contDiff_const : ContDiff ℝ 3 fun _ : ℝ × Vec n => (0 : ℝ))
    (contDiff_const : ContDiff ℝ 3 fun _ : ℝ × Vec n => (0 : ℝ)) hΘ a b hab t₁ t₂ ht heq
  have hg : ∀ t, content (atZero Θ) (genDens u v (fun _ => (0 : ℝ)) (fun _ => (0 : ℝ))) a b t = 0 := by
    intro t
    simp [content, genDens]
  have hc : ∀ t, currentFlux u v (fun _ => (0 : ℝ)) (fun _ => (0 : ℝ)) Θ a b t = 0 := by
    intro t
    unfold currentFlux
    have e1 : halfCur (slc u t) (slc v t) (slc (fun _ : ℝ × Vec n => (0 : ℝ)) t)
        (slc (fun _ : ℝ × Vec n => (0 : ℝ)) t) = fun _ _ => 0 := halfCur_zero_variation _ _
    rw [e1]
    have e2 : ((fun _ _ => (0 : ℝ) : Vec n → Vec n) ∘ slc (atZero Θ) t) = fun _ => 0 := rfl
    rw [e2]
    have e3 : (fun i ξ => pullFlux (slc (atZero Θ) t) (fun _ => (0 : Vec n)) i ξ) = fun _ _ => 0 := by
      funext i ξ
      exact pullFlux_zero _ i ξ
    have e4 : (fun i ξ => genDens u v (fun _ : ℝ × Vec n => (0 : ℝ)) (fun _ : ℝ × Vec n => (0 : ℝ))
        (t, slc (atZero Θ) t ξ) * pullFlux (slc (atZero Θ) t) (vel (atZero Θ) t) i ξ) = fun _ _ => 0 := by
      funext i ξ
      simp [genDens]
    rw [show pullFlux (slc (atZero Θ) t) (fun _ => (0 : Vec n)) = fun _ _ => 0 from e3, e4]
    simp [boxFlux_zero]
  refine h.congr_deriv ?_
  simp [hg, hc]

/-! ### The same surface term for the gradient representative -/

/-- **The two representatives side by side.** For the gradient representative the surface term of the variation is the
current-flux term minus a quarter of the first variation of the net flux of `∇ρ` (`OpenAtomSchwinger`); the
Laplacian representative has the current-flux term alone (`hasDerivAt_actionK_on_solution`). -/
theorem surfTerm_eq_currentFlux_sub_net_flux {u v α β : ℝ × Vec n → ℝ} (hu : ContDiff ℝ 3 u) (hv : ContDiff ℝ 3 v)
    (hα : ContDiff ℝ 3 α) (hβ : ContDiff ℝ 3 β) {Θ : ℝ × (ℝ × Vec n) → Vec n} (hΘ : ContDiff ℝ 2 Θ)
    (a b : Vec n) (hab : a ≤ b) (t : ℝ) :
    ∃ N' : ℝ, HasDerivAt (Nreg u v α β Θ a b t) N' 0 ∧
      surfTerm u v α β Θ a b t = currentFlux u v α β Θ a b t - (1 / 4) * N' := by
  obtain ⟨N', hN, h⟩ := surfTerm_eq_current_net_flux hu hv hα hβ hΘ a b hab t
  refine ⟨N', hN, ?_⟩
  rw [h]
  unfold currentFlux
  rfl

end AimProofs.OpenAtom
