/- Copyright (C) 2026 Eric Brown -/
/-
The Schroedinger action over a region that moves and deforms: its value on solutions, equivalent Lagrangians, its
first variation, and where the condition on the variation of the net flux of `grad rho` comes from.

Atomic units, one particle of unit mass, a real multiplicative potential, no vector potential. The wave function is
`ψ = u + i v` with real `u`, `v`. A region is the image of a rectangular box under a given family of maps; its
surface terms are pulled back to the faces of the box. The varied fields `u + ε α`, `v + ε β` need not solve any
equation, and the family of regions is arbitrary: no region here is built from the density, so none is an atom.
Fields are smooth everywhere, which excludes point nuclei.

Register entries (`POSTULATES.md`): B4 (the action), B5 (variation over a region), E1 (which representative and
which condition select an atom), C6, F1, F3, F4. In the sense of section S this is layer 0, with every surface
term kept.
-/
import AimProofs.OpenAtomTransport

open MeasureTheory Set Matrix
open AimProofs.Open (dt dx boxFlux)

namespace AimProofs.OpenAtom

variable {n : ℕ}

/-! ### Small tools -/

theorem pullFlux_add (Φ W₁ W₂ : Vec n → Vec n) (i : Fin (n + 1)) (ξ : Vec n) :
    pullFlux Φ (fun y => W₁ y + W₂ y) i ξ = pullFlux Φ W₁ i ξ + pullFlux Φ W₂ i ξ := by
  unfold pullFlux
  simp only [detCols_eq_detRowAlternating]
  exact (Matrix.detRowAlternating (R := ℝ) (n := Fin (n + 1))).map_update_add _ _ _ _

theorem pullFlux_smul (Φ W : Vec n → Vec n) (r : ℝ) (i : Fin (n + 1)) (ξ : Vec n) :
    pullFlux Φ (fun y => r • W y) i ξ = r * pullFlux Φ W i ξ := by
  unfold pullFlux
  simp only [detCols_eq_detRowAlternating]
  exact (Matrix.detRowAlternating (R := ℝ) (n := Fin (n + 1))).map_update_smul _ _ _ _

theorem face_mem {a b : Vec n} (hab : a ≤ b) (i : Fin (n + 1)) {y : Fin n → ℝ}
    (hy : y ∈ Icc (a ∘ i.succAbove) (b ∘ i.succAbove)) :
    i.insertNth (a i) y ∈ Icc a b ∧ i.insertNth (b i) y ∈ Icc a b :=
  ⟨Fin.insertNth_mem_Icc.2 ⟨⟨le_rfl, hab i⟩, hy⟩, Fin.insertNth_mem_Icc.2 ⟨⟨hab i, le_rfl⟩, hy⟩⟩

theorem boxFlux_congr_on {a b : Vec n} (hab : a ≤ b) {F G : Fin (n + 1) → Vec n → ℝ}
    (h : ∀ i, ∀ ξ ∈ Icc a b, F i ξ = G i ξ) : boxFlux a b F = boxFlux a b G := by
  unfold boxFlux
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [setIntegral_congr_fun measurableSet_Icc fun y hy => h i _ (face_mem hab i hy).2,
    setIntegral_congr_fun measurableSet_Icc fun y hy => h i _ (face_mem hab i hy).1]

theorem dt_eq_of_hasDerivAt {F : ℝ × Vec n → ℝ} {s : ℝ} {x : Vec n} {d : ℝ} (hF : DifferentiableAt ℝ F (s, x))
    (h : HasDerivAt (fun r => F (r, x)) d s) : dt F (s, x) = d := by
  have h' : HasDerivAt (fun r => F (r, x)) (fderiv ℝ F (s, x) (1, 0)) s :=
    hF.hasFDerivAt.comp_hasDerivAt s ((hasDerivAt_id s).prodMk (hasDerivAt_const s x))
  exact h'.unique h

theorem hasDerivAt_quadratic (p q r : ℝ) : HasDerivAt (fun s : ℝ => p + s * q + s ^ 2 * r) q 0 := by
  have h1 := (hasDerivAt_id (0 : ℝ)).mul_const q
  have h2 := (hasDerivAt_pow 2 (0 : ℝ)).mul_const r
  exact ((h1.const_add p).add h2).congr_deriv (by simp)

/-- The derivative at zero of a field that is a quadratic polynomial in the parameter. -/
theorem dt_quadratic {F : ℝ × Vec n → ℝ} {p q r : Vec n → ℝ} (hF : ContDiff ℝ 1 F)
    (e : ∀ s x, F (s, x) = p x + s * q x + s ^ 2 * r x) (x : Vec n) : dt F (0, x) = q x := by
  refine dt_eq_of_hasDerivAt (hF.differentiable one_ne_zero _) ?_
  simp only [e]
  exact hasDerivAt_quadratic _ _ _

theorem contDiff_quadratic {p q r : Vec n → ℝ} (hp : ContDiff ℝ 1 p) (hq : ContDiff ℝ 1 q) (hr : ContDiff ℝ 1 r) :
    ContDiff ℝ 1 (fun z : ℝ × Vec n => p z.2 + z.1 * q z.2 + z.1 ^ 2 * r z.2) :=
  ((hp.comp contDiff_snd).add (contDiff_fst.mul (hq.comp contDiff_snd))).add
    ((contDiff_fst.pow 2).mul (hr.comp contDiff_snd))

/-! ### Stationary states: the functional `G` over a varied region -/

/-- `|ψ|² = u² + v²`. -/
def rhoS (u v : Vec n → ℝ) : Vec n → ℝ :=
  fun x => u x ^ 2 + v x ^ 2

/-- The change of the density at first order. -/
def deltaRhoS (u v α β : Vec n → ℝ) : Vec n → ℝ :=
  fun x => 2 * (u x * α x + v x * β x)

/-- The integrand `(1/2)|∇ψ|² + W |ψ|²`; `W` is the potential energy minus the energy. -/
noncomputable def gDens (W u v : Vec n → ℝ) : Vec n → ℝ :=
  fun x => (1 / 2) * ∑ k, (partialD k u x ^ 2 + partialD k v x ^ 2) + W x * (u x ^ 2 + v x ^ 2)

/-- The term of `gDens` linear in the variation. -/
noncomputable def gLin (W u v α β : Vec n → ℝ) : Vec n → ℝ :=
  fun x => ∑ k, (partialD k u x * partialD k α x + partialD k v x * partialD k β x)
    + 2 * W x * (u x * α x + v x * β x)

/-- The stationary equation `-(1/2) ∇²ψ + W ψ = 0` at a point, for both parts. -/
def StatAt (W u v : Vec n → ℝ) (x : Vec n) : Prop :=
  -(1 / 2) * lap u x + W x * u x = 0 ∧ -(1 / 2) * lap v x + W x * v x = 0

/-- The gradient as a vector field. -/
noncomputable def gradVec (f : Vec n → ℝ) : Vec n → Vec n :=
  fun x k => partialD k f x

/-- The vector `α ∇u + β ∇v`. -/
noncomputable def flowVec (u v α β : Vec n → ℝ) : Vec n → Vec n :=
  fun x k => α x * partialD k u x + β x * partialD k v x

/-- The current of the generator: `(1/2)(α ∇u - u ∇α + β ∇v - v ∇β)`. -/
noncomputable def halfCur (u v α β : Vec n → ℝ) : Vec n → Vec n :=
  fun x k => (1 / 2) * (α x * partialD k u x - u x * partialD k α x + β x * partialD k v x - v x * partialD k β x)

theorem partialD_add_smul' {f g : Vec n → ℝ} {x : Vec n} (hf : DifferentiableAt ℝ f x)
    (hg : DifferentiableAt ℝ g x) (r : ℝ) (k : Fin (n + 1)) :
    partialD k (fun y => f y + r * g y) x = partialD k f x + r * partialD k g x := by
  unfold partialD
  rw [fderiv_fun_add hf (hg.const_mul r), fderiv_const_mul hg]
  rfl

theorem partialD_mul' {f g : Vec n → ℝ} {x : Vec n} (hf : DifferentiableAt ℝ f x)
    (hg : DifferentiableAt ℝ g x) (k : Fin (n + 1)) :
    partialD k (fun y => f y * g y) x = f x * partialD k g x + g x * partialD k f x := by
  unfold partialD
  rw [fderiv_fun_mul hf hg]
  rfl

theorem gDens_expand (W : Vec n → ℝ) {u v α β : Vec n → ℝ} (hu : Differentiable ℝ u) (hv : Differentiable ℝ v)
    (hα : Differentiable ℝ α) (hβ : Differentiable ℝ β) (s : ℝ) (x : Vec n) :
    gDens W (fun y => u y + s * α y) (fun y => v y + s * β y) x
      = gDens W u v x + s * gLin W u v α β x + s ^ 2 * gDens W α β x := by
  unfold gDens gLin
  simp only [partialD_add_smul' (hu x) (hα x), partialD_add_smul' (hv x) (hβ x)]
  have : ∑ k, ((partialD k u x + s * partialD k α x) ^ 2 + (partialD k v x + s * partialD k β x) ^ 2)
      = ∑ k, (partialD k u x ^ 2 + partialD k v x ^ 2)
        + 2 * s * ∑ k, (partialD k u x * partialD k α x + partialD k v x * partialD k β x)
        + s ^ 2 * ∑ k, (partialD k α x ^ 2 + partialD k β x ^ 2) := by
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun k _ => by ring
  rw [this]
  ring

theorem contDiff_gDens {W u v : Vec n → ℝ} (hW : ContDiff ℝ 1 W) (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v) :
    ContDiff ℝ 1 (gDens W u v) :=
  (contDiff_const.mul (ContDiff.sum fun k _ => ((contDiff_partialD hu k).pow 2).add
    ((contDiff_partialD hv k).pow 2))).add (hW.mul (((hu.of_le (by norm_num)).pow 2).add ((hv.of_le (by norm_num)).pow 2)))

theorem contDiff_gLin {W u v α β : Vec n → ℝ} (hW : ContDiff ℝ 1 W) (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v)
    (hα : ContDiff ℝ 2 α) (hβ : ContDiff ℝ 2 β) : ContDiff ℝ 1 (gLin W u v α β) := by
  have o : ∀ f : Vec n → ℝ, ContDiff ℝ 2 f → ContDiff ℝ 1 f := fun f hf => hf.of_le (by norm_num)
  exact (ContDiff.sum fun k _ => ((contDiff_partialD hu k).mul (contDiff_partialD hα k)).add
    ((contDiff_partialD hv k).mul (contDiff_partialD hβ k))).add
    ((contDiff_const.mul hW).mul (((o u hu).mul (o α hα)).add ((o v hv).mul (o β hβ))))

theorem contDiff_gradVec {f : Vec n → ℝ} (hf : ContDiff ℝ 2 f) : ContDiff ℝ 1 (gradVec f) :=
  contDiff_pi.2 fun k => contDiff_partialD hf k

theorem divg_gradVec {f : Vec n → ℝ} (hf : ContDiff ℝ 2 f) (x : Vec n) : divg (gradVec f) x = lap f x := by
  unfold divg lap
  refine Finset.sum_congr rfl fun k _ => ?_
  have hd : ∀ i, DifferentiableAt ℝ (partialD i f) x := fun i => (contDiff_partialD hf i).differentiable one_ne_zero x
  have : fderiv ℝ (gradVec f) x = ContinuousLinearMap.pi fun i => fderiv ℝ (partialD i f) x :=
    (hasFDerivAt_pi.2 fun i => (hd i).hasFDerivAt).fderiv
  rw [this]
  rfl

theorem contDiff_flowVec {u v α β : Vec n → ℝ} (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v)
    (hα : ContDiff ℝ 1 α) (hβ : ContDiff ℝ 1 β) : ContDiff ℝ 1 (flowVec u v α β) :=
  contDiff_pi.2 fun k => (hα.mul (contDiff_partialD hu k)).add (hβ.mul (contDiff_partialD hv k))

theorem divg_flowVec {u v α β : Vec n → ℝ} (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v)
    (hα : ContDiff ℝ 1 α) (hβ : ContDiff ℝ 1 β) (x : Vec n) :
    divg (flowVec u v α β) x
      = ∑ k, (partialD k u x * partialD k α x + partialD k v x * partialD k β x) + α x * lap u x + β x * lap v x := by
  unfold divg lap
  rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun k _ => ?_
  have hd : ∀ i, DifferentiableAt ℝ (fun y => flowVec u v α β y i) x :=
    fun i => (contDiff_pi.1 (contDiff_flowVec hu hv hα hβ) i).differentiable one_ne_zero x
  have : fderiv ℝ (flowVec u v α β) x = ContinuousLinearMap.pi fun i => fderiv ℝ (fun y => flowVec u v α β y i) x :=
    (hasFDerivAt_pi.2 fun i => (hd i).hasFDerivAt).fderiv
  rw [this, ContinuousLinearMap.pi_apply]
  change partialD k (fun y => α y * partialD k u y + β y * partialD k v y) x = _
  have du : DifferentiableAt ℝ (partialD k u) x := (contDiff_partialD hu k).differentiable one_ne_zero x
  have dv : DifferentiableAt ℝ (partialD k v) x := (contDiff_partialD hv k).differentiable one_ne_zero x
  have dα : DifferentiableAt ℝ α x := hα.differentiable one_ne_zero x
  have dβ : DifferentiableAt ℝ β x := hβ.differentiable one_ne_zero x
  have s : partialD k (fun y => α y * partialD k u y + β y * partialD k v y) x
      = partialD k (fun y => α y * partialD k u y) x + partialD k (fun y => β y * partialD k v y) x := by
    unfold partialD
    rw [fderiv_fun_add (by exact dα.mul du) (by exact dβ.mul dv)]
    rfl
  rw [s, partialD_mul' dα du, partialD_mul' dβ dv]
  ring

theorem contDiff_rhoS {u v : Vec n → ℝ} {k : WithTop ℕ∞} (hu : ContDiff ℝ k u) (hv : ContDiff ℝ k v) :
    ContDiff ℝ k (rhoS u v) :=
  (hu.pow 2).add (hv.pow 2)

theorem partialD_rhoS {u v : Vec n → ℝ} {x : Vec n} (hu : DifferentiableAt ℝ u x) (hv : DifferentiableAt ℝ v x)
    (k : Fin (n + 1)) : partialD k (rhoS u v) x = 2 * (u x * partialD k u x + v x * partialD k v x) := by
  have e : rhoS u v = fun y => u y * u y + v y * v y := by
    funext y
    unfold rhoS
    ring
  have s : partialD k (fun y => u y * u y + v y * v y) x
      = partialD k (fun y => u y * u y) x + partialD k (fun y => v y * v y) x := by
    unfold partialD
    rw [fderiv_fun_add (by exact hu.mul hu) (by exact hv.mul hv)]
    rfl
  rw [e, s, partialD_mul' hu hu, partialD_mul' hv hv]
  ring

theorem lap_rhoS {u v : Vec n → ℝ} (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v) (x : Vec n) :
    lap (rhoS u v) x = 2 * (∑ k, (partialD k u x ^ 2 + partialD k v x ^ 2)) + 2 * (u x * lap u x + v x * lap v x) := by
  have u1 : ContDiff ℝ 1 u := hu.of_le (by norm_num)
  have v1 : ContDiff ℝ 1 v := hv.of_le (by norm_num)
  have g : gradVec (rhoS u v) = fun y => (2 : ℝ) • flowVec u v u v y := by
    funext y k
    change partialD k (rhoS u v) y = 2 * (u y * partialD k u y + v y * partialD k v y)
    rw [partialD_rhoS (u1.differentiable one_ne_zero y) (v1.differentiable one_ne_zero y)]
  have d : divg (fun y => (2 : ℝ) • flowVec u v u v y) x = 2 * divg (flowVec u v u v) x := by
    unfold divg
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [fderiv_fun_const_smul ((contDiff_flowVec hu hv u1 v1).differentiable one_ne_zero x)]
    rfl
  have s : ∑ k, (partialD k u x * partialD k u x + partialD k v x * partialD k v x)
      = ∑ k, (partialD k u x ^ 2 + partialD k v x ^ 2) :=
    Finset.sum_congr rfl fun k _ => by ring
  rw [← divg_gradVec (contDiff_rhoS hu hv), g, d, divg_flowVec hu hv u1 v1, s]
  ring

/-- On a stationary solution the integrand of `G` is `(1/4) ∇²ρ`. -/
theorem gDens_on_solution {W u v : Vec n → ℝ} (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v) {x : Vec n}
    (h : StatAt W u v x) : gDens W u v x = (1 / 4) * lap (rhoS u v) x := by
  have a : lap u x = 2 * (W x * u x) := by linarith [h.1]
  have b : lap v x = 2 * (W x * v x) := by linarith [h.2]
  rw [lap_rhoS hu hv, a, b]
  unfold gDens
  ring

/-- On a stationary solution the linear term is a divergence. -/
theorem gLin_on_solution {W u v α β : Vec n → ℝ} (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v)
    (hα : ContDiff ℝ 1 α) (hβ : ContDiff ℝ 1 β) {x : Vec n} (h : StatAt W u v x) :
    gLin W u v α β x = divg (flowVec u v α β) x := by
  have a : lap u x = 2 * (W x * u x) := by linarith [h.1]
  have b : lap v x = 2 * (W x * v x) := by linarith [h.2]
  rw [divg_flowVec hu hv hα hβ, a, b]
  unfold gLin
  ring

/-- The functional `G` of the trial function `ψ + s η` over the region at parameter value `s`. -/
noncomputable def Gval (W u v α β : Vec n → ℝ) (Θ : ℝ × Vec n → Vec n) (a b : Vec n) (s : ℝ) : ℝ :=
  ∫ ξ in Icc a b, jac (slc Θ s) ξ * gDens W (fun y => u y + s * α y) (fun y => v y + s * β y) (slc Θ s ξ)

/-- The integral of `∇²ρ` of the trial function over the region at parameter value `s`: its net flux. -/
noncomputable def Nval (u v α β : Vec n → ℝ) (Θ : ℝ × Vec n → Vec n) (a b : Vec n) (s : ℝ) : ℝ :=
  ∫ ξ in Icc a b, jac (slc Θ s) ξ * lap (rhoS (fun y => u y + s * α y) (fun y => v y + s * β y)) (slc Θ s ξ)

/-- `Nval` is the pulled-back flux of the gradient of the trial density through the faces. -/
theorem Nval_eq_flux {u v α β : Vec n → ℝ} (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v) (hα : ContDiff ℝ 2 α)
    (hβ : ContDiff ℝ 2 β) {Θ : ℝ × Vec n → Vec n} (hΘ : ContDiff ℝ 2 Θ) (a b : Vec n) (hab : a ≤ b) (s : ℝ) :
    Nval u v α β Θ a b s
      = boxFlux a b (pullFlux (slc Θ s)
          (gradVec (rhoS (fun y => u y + s * α y) (fun y => v y + s * β y)) ∘ slc Θ s)) := by
  have hρ : ContDiff ℝ 2 (rhoS (fun y => u y + s * α y) (fun y => v y + s * β y)) :=
    contDiff_rhoS (hu.add (contDiff_const.mul hα)) (hv.add (contDiff_const.mul hβ))
  rw [← image_gauss_pulled (contDiff_slc hΘ s) (contDiff_gradVec hρ) a b hab]
  unfold Nval
  simp only [divg_gradVec hρ]

/-- The first variation of `G` on a stationary solution, with every surface term: the flux of `α∇u + β∇v`, and a
quarter of `∇²ρ` swept by the moving boundary. -/
theorem hasDerivAt_Gval {W u v α β : Vec n → ℝ} (hW : ContDiff ℝ 1 W) (hu : ContDiff ℝ 2 u)
    (hv : ContDiff ℝ 2 v) (hα : ContDiff ℝ 2 α) (hβ : ContDiff ℝ 2 β) {Θ : ℝ × Vec n → Vec n}
    (hΘ : ContDiff ℝ 2 Θ) (a b : Vec n) (hab : a ≤ b) (heq : ∀ ξ ∈ Icc a b, StatAt W u v (Θ (0, ξ))) :
    HasDerivAt (Gval W u v α β Θ a b)
      (boxFlux a b (pullFlux (slc Θ 0) (flowVec u v α β ∘ slc Θ 0))
        + (1 / 4) * boxFlux a b (fun i ξ => lap (rhoS u v) (slc Θ 0 ξ) * pullFlux (slc Θ 0) (vel Θ 0) i ξ)) 0 := by
  have o : ∀ f : Vec n → ℝ, ContDiff ℝ 2 f → ContDiff ℝ 1 f := fun f hf => hf.of_le (by norm_num)
  set F : ℝ × Vec n → ℝ := fun z => gDens W u v z.2 + z.1 * gLin W u v α β z.2 + z.1 ^ 2 * gDens W α β z.2 with hF
  have cF : ContDiff ℝ 1 F :=
    contDiff_quadratic (contDiff_gDens hW hu hv) (contDiff_gLin hW hu hv hα hβ) (contDiff_gDens hW hα hβ)
  have e : Gval W u v α β Θ a b = content Θ F a b := by
    funext s
    unfold Gval content
    refine setIntegral_congr_fun measurableSet_Icc fun ξ _ => ?_
    simp only [hF]
    rw [gDens_expand W ((o u hu).differentiable one_ne_zero) ((o v hv).differentiable one_ne_zero)
      ((o α hα).differentiable one_ne_zero) ((o β hβ).differentiable one_ne_zero)]
  rw [e]
  refine (transport hΘ cF a b hab 0).congr_deriv ?_
  have d : ∀ x, dt F (0, x) = gLin W u v α β x := fun x => dt_quadratic cF (fun _ _ => rfl) x
  have vol : ∫ ξ in Icc a b, jac (slc Θ 0) ξ * dt F (0, slc Θ 0 ξ)
      = boxFlux a b (pullFlux (slc Θ 0) (flowVec u v α β ∘ slc Θ 0)) := by
    rw [← image_gauss_pulled (contDiff_slc hΘ 0) (contDiff_flowVec hu hv (o α hα) (o β hβ)) a b hab]
    refine setIntegral_congr_fun measurableSet_Icc fun ξ hξ => ?_
    simp only [d]
    have H : StatAt W u v (slc Θ 0 ξ) := heq ξ hξ
    rw [gLin_on_solution hu hv (o α hα) (o β hβ) H]
  rw [vol, ← boxFlux_const_mul]
  congr 1
  refine boxFlux_congr_on hab fun i ξ hξ => ?_
  have z : F (0, slc Θ 0 ξ) = gDens W u v (slc Θ 0 ξ) := by simp [hF]
  have H : StatAt W u v (slc Θ 0 ξ) := heq ξ hξ
  rw [z, gDens_on_solution hu hv H, mul_assoc]

/-- The first variation of the net flux: the flux of `∇δρ`, and `∇²ρ` swept by the moving boundary. -/
theorem hasDerivAt_Nval {u v α β : Vec n → ℝ} (hu : ContDiff ℝ 3 u) (hv : ContDiff ℝ 3 v) (hα : ContDiff ℝ 3 α)
    (hβ : ContDiff ℝ 3 β) {Θ : ℝ × Vec n → Vec n} (hΘ : ContDiff ℝ 2 Θ) (a b : Vec n) (hab : a ≤ b) :
    HasDerivAt (Nval u v α β Θ a b)
      (boxFlux a b (pullFlux (slc Θ 0) (gradVec (deltaRhoS u v α β) ∘ slc Θ 0))
        + boxFlux a b (fun i ξ => lap (rhoS u v) (slc Θ 0 ξ) * pullFlux (slc Θ 0) (vel Θ 0) i ξ)) 0 := by
  have two : ∀ f : Vec n → ℝ, ContDiff ℝ 3 f → ContDiff ℝ 2 f := fun f hf => hf.of_le (by norm_num)
  have cl : ∀ f : Vec n → ℝ, ContDiff ℝ 3 f → ContDiff ℝ 1 (lap f) := by
    intro f hf
    refine ContDiff.sum fun k _ => ?_
    have h2 : ContDiff ℝ 2 (partialD k f) := (hf.fderiv_right (m := 2) (by norm_num)).clm_apply contDiff_const
    exact contDiff_partialD h2 k
  have cr : ContDiff ℝ 3 (rhoS u v) := contDiff_rhoS hu hv
  have cq : ContDiff ℝ 3 (rhoS α β) := contDiff_rhoS hα hβ
  have cd : ContDiff ℝ 3 (deltaRhoS u v α β) := contDiff_const.mul ((hu.mul hα).add (hv.mul hβ))
  set F : ℝ × Vec n → ℝ := fun z => lap (rhoS u v) z.2 + z.1 * lap (deltaRhoS u v α β) z.2
    + z.1 ^ 2 * lap (rhoS α β) z.2 with hF
  have cF : ContDiff ℝ 1 F := contDiff_quadratic (cl _ cr) (cl _ cd) (cl _ cq)
  have expand : ∀ (s : ℝ) (x : Vec n),
      lap (rhoS (fun y => u y + s * α y) (fun y => v y + s * β y)) x = F (s, x) := by
    intro s x
    have e : rhoS (fun y => u y + s * α y) (fun y => v y + s * β y)
        = fun y => (rhoS u v y + s * deltaRhoS u v α β y) + s ^ 2 * rhoS α β y := by
      funext y
      unfold rhoS deltaRhoS
      ring
    have lin : ∀ (f g : Vec n → ℝ), ContDiff ℝ 2 f → ContDiff ℝ 2 g → ∀ r : ℝ, ∀ y,
        lap (fun z => f z + r * g z) y = lap f y + r * lap g y := by
      intro f g hf hg r y
      unfold lap
      rw [Finset.mul_sum, ← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun k _ => ?_
      have p : partialD k (fun z => f z + r * g z) = fun z => partialD k f z + r * partialD k g z := by
        funext z
        exact partialD_add_smul' (hf.differentiable two_ne_zero z) (hg.differentiable two_ne_zero z) r k
      rw [p]
      exact partialD_add_smul' ((contDiff_partialD hf k).differentiable one_ne_zero y)
        ((contDiff_partialD hg k).differentiable one_ne_zero y) r k
    rw [e, lin _ _ ((two _ cr).add (contDiff_const.mul (two _ cd))) (two _ cq),
      lin _ _ (two _ cr) (two _ cd)]
  have e : Nval u v α β Θ a b = content Θ F a b := by
    funext s
    unfold Nval content
    refine setIntegral_congr_fun measurableSet_Icc fun ξ _ => ?_
    simp only [expand]
  rw [e]
  refine (transport hΘ cF a b hab 0).congr_deriv ?_
  have d : ∀ x, dt F (0, x) = lap (deltaRhoS u v α β) x := fun x => dt_quadratic cF (fun _ _ => rfl) x
  have vol : ∫ ξ in Icc a b, jac (slc Θ 0) ξ * dt F (0, slc Θ 0 ξ)
      = boxFlux a b (pullFlux (slc Θ 0) (gradVec (deltaRhoS u v α β) ∘ slc Θ 0)) := by
    rw [← image_gauss_pulled (contDiff_slc hΘ 0) (contDiff_gradVec (two _ cd)) a b hab]
    simp only [d, divg_gradVec (two _ cd)]
  rw [vol]
  congr 1
  refine boxFlux_congr_on hab fun i ξ _ => ?_
  have z : F (0, slc Θ 0 ξ) = lap (rhoS u v) (slc Θ 0 ξ) := by simp [hF]
  rw [z]

/-- **Where the net-flux condition comes from.** On a stationary solution, for any trial variation and any smooth
family of regions, the first variation of `G` is the flux of the generator current plus a quarter of the first
variation of the net flux of `∇ρ`. The displacement of the boundary enters only through that variation. -/
theorem variation_eq_current_add_net_flux {W u v α β : Vec n → ℝ} (hW : ContDiff ℝ 1 W) (hu : ContDiff ℝ 3 u)
    (hv : ContDiff ℝ 3 v) (hα : ContDiff ℝ 3 α) (hβ : ContDiff ℝ 3 β) {Θ : ℝ × Vec n → Vec n}
    (hΘ : ContDiff ℝ 2 Θ) (a b : Vec n) (hab : a ≤ b) (heq : ∀ ξ ∈ Icc a b, StatAt W u v (Θ (0, ξ))) :
    ∃ N' : ℝ, HasDerivAt (Nval u v α β Θ a b) N' 0 ∧
      HasDerivAt (Gval W u v α β Θ a b)
        (boxFlux a b (pullFlux (slc Θ 0) (halfCur u v α β ∘ slc Θ 0)) + (1 / 4) * N') 0 := by
  have two : ∀ f : Vec n → ℝ, ContDiff ℝ 3 f → ContDiff ℝ 2 f := fun f hf => hf.of_le (by norm_num)
  have one : ∀ f : Vec n → ℝ, ContDiff ℝ 3 f → ContDiff ℝ 1 f := fun f hf => hf.of_le (by norm_num)
  refine ⟨_, hasDerivAt_Nval hu hv hα hβ hΘ a b hab, ?_⟩
  refine (hasDerivAt_Gval hW (two u hu) (two v hv) (two α hα) (two β hβ) hΘ a b hab heq).congr_deriv ?_
  have s1 : ContDiff ℝ 1 (slc Θ 0) := (contDiff_slc hΘ 0).of_le (by norm_num)
  have cd : ContDiff ℝ 3 (deltaRhoS u v α β) := contDiff_const.mul ((hu.mul hα).add (hv.mul hβ))
  have split : ∀ i ξ, pullFlux (slc Θ 0) (flowVec u v α β ∘ slc Θ 0) i ξ
      = pullFlux (slc Θ 0) (halfCur u v α β ∘ slc Θ 0) i ξ
        + (1 / 4) * pullFlux (slc Θ 0) (gradVec (deltaRhoS u v α β) ∘ slc Θ 0) i ξ := by
    intro i ξ
    have w : flowVec u v α β ∘ slc Θ 0
        = fun y => (halfCur u v α β ∘ slc Θ 0) y + (1 / 4 : ℝ) • (gradVec (deltaRhoS u v α β) ∘ slc Θ 0) y := by
      funext y k
      have g : partialD k (deltaRhoS u v α β) (slc Θ 0 y)
          = 2 * (u (slc Θ 0 y) * partialD k α (slc Θ 0 y) + α (slc Θ 0 y) * partialD k u (slc Θ 0 y)
            + (v (slc Θ 0 y) * partialD k β (slc Θ 0 y) + β (slc Θ 0 y) * partialD k v (slc Θ 0 y))) := by
        have du := (one u hu).differentiable one_ne_zero (slc Θ 0 y)
        have dv := (one v hv).differentiable one_ne_zero (slc Θ 0 y)
        have dα := (one α hα).differentiable one_ne_zero (slc Θ 0 y)
        have dβ := (one β hβ).differentiable one_ne_zero (slc Θ 0 y)
        have s : partialD k (deltaRhoS u v α β) (slc Θ 0 y)
            = 2 * (partialD k (fun z => u z * α z) (slc Θ 0 y) + partialD k (fun z => v z * β z) (slc Θ 0 y)) := by
          unfold partialD deltaRhoS
          have m1 : DifferentiableAt ℝ (fun z => u z * α z) (slc Θ 0 y) := du.mul dα
          have m2 : DifferentiableAt ℝ (fun z => v z * β z) (slc Θ 0 y) := dv.mul dβ
          rw [fderiv_const_mul (m1.fun_add m2), fderiv_fun_add m1 m2]
          rfl
        rw [s, partialD_mul' du dα, partialD_mul' dv dβ]
      change α (slc Θ 0 y) * partialD k u (slc Θ 0 y) + β (slc Θ 0 y) * partialD k v (slc Θ 0 y)
        = halfCur u v α β (slc Θ 0 y) k + (1 / 4) * partialD k (deltaRhoS u v α β) (slc Θ 0 y)
      rw [g]
      unfold halfCur
      ring
    rw [w, pullFlux_add, pullFlux_smul]
  have ch : ContDiff ℝ 1 (halfCur u v α β) := by
    refine contDiff_pi.2 fun k => contDiff_const.mul ?_
    exact ((((one α hα).mul (contDiff_partialD (two u hu) k)).sub ((one u hu).mul (contDiff_partialD (two α hα) k))).add
      ((one β hβ).mul (contDiff_partialD (two v hv) k))).sub ((one v hv).mul (contDiff_partialD (two β hβ) k))
  have c1 : ∀ i, Continuous (pullFlux (slc Θ 0) (halfCur u v α β ∘ slc Θ 0) i) :=
    fun i => (contDiff_pullFlux (contDiff_slc hΘ 0) (ch.comp s1) i).continuous
  have c2 : ∀ i, Continuous (pullFlux (slc Θ 0) (gradVec (deltaRhoS u v α β) ∘ slc Θ 0) i) :=
    fun i => (contDiff_pullFlux (contDiff_slc hΘ 0) ((contDiff_gradVec (two _ cd)).comp s1) i).continuous
  have f : boxFlux a b (pullFlux (slc Θ 0) (flowVec u v α β ∘ slc Θ 0))
      = boxFlux a b (pullFlux (slc Θ 0) (halfCur u v α β ∘ slc Θ 0))
        + (1 / 4) * boxFlux a b (pullFlux (slc Θ 0) (gradVec (deltaRhoS u v α β) ∘ slc Θ 0)) := by
    rw [← boxFlux_const_mul, ← boxFlux_add a b (pullFlux (slc Θ 0) (halfCur u v α β ∘ slc Θ 0))
      (fun i x => (1 / 4) * pullFlux (slc Θ 0) (gradVec (deltaRhoS u v α β) ∘ slc Θ 0) i x) c1
      (fun i => continuous_const.mul (c2 i))]
    exact boxFlux_congr_on hab fun i ξ _ => split i ξ
  rw [f]
  ring

/-- The first variation of `G` is the flux of the generator current **exactly when** the first variation of the net
flux of `∇ρ` vanishes. -/
theorem variation_is_current_iff {W u v α β : Vec n → ℝ} (hW : ContDiff ℝ 1 W) (hu : ContDiff ℝ 3 u)
    (hv : ContDiff ℝ 3 v) (hα : ContDiff ℝ 3 α) (hβ : ContDiff ℝ 3 β) {Θ : ℝ × Vec n → Vec n}
    (hΘ : ContDiff ℝ 2 Θ) (a b : Vec n) (hab : a ≤ b) (heq : ∀ ξ ∈ Icc a b, StatAt W u v (Θ (0, ξ))) :
    HasDerivAt (Gval W u v α β Θ a b) (boxFlux a b (pullFlux (slc Θ 0) (halfCur u v α β ∘ slc Θ 0))) 0
      ↔ HasDerivAt (Nval u v α β Θ a b) 0 0 := by
  obtain ⟨N', hN, hG⟩ := variation_eq_current_add_net_flux hW hu hv hα hβ hΘ a b hab heq
  constructor
  · intro h
    have := h.unique hG
    have z : N' = 0 := by linarith
    rwa [z] at hN
  · intro h
    have z : N' = 0 := hN.unique h
    rw [z, mul_zero, add_zero] at hG
    exact hG

/-- If every nearby trial pair (function, region) has zero pulled-back flux of its own `∇ρ` on every face, the
first variation of `G` is the flux of the generator current. -/
theorem variation_is_current_of_zero_flux_family {W u v α β : Vec n → ℝ} (hW : ContDiff ℝ 1 W)
    (hu : ContDiff ℝ 3 u) (hv : ContDiff ℝ 3 v) (hα : ContDiff ℝ 3 α) (hβ : ContDiff ℝ 3 β)
    {Θ : ℝ × Vec n → Vec n} (hΘ : ContDiff ℝ 2 Θ) (a b : Vec n) (hab : a ≤ b)
    (heq : ∀ ξ ∈ Icc a b, StatAt W u v (Θ (0, ξ)))
    (hflux : ∀ᶠ s in nhds (0 : ℝ), ZeroPullFlux (slc Θ s)
      (gradVec (rhoS (fun y => u y + s * α y) (fun y => v y + s * β y)) ∘ slc Θ s) a b) :
    HasDerivAt (Gval W u v α β Θ a b) (boxFlux a b (pullFlux (slc Θ 0) (halfCur u v α β ∘ slc Θ 0))) 0 := by
  rw [variation_is_current_iff hW hu hv hα hβ hΘ a b hab heq]
  have two : ∀ f : Vec n → ℝ, ContDiff ℝ 3 f → ContDiff ℝ 2 f := fun f hf => hf.of_le (by norm_num)
  refine (hasDerivAt_const (0 : ℝ) (0 : ℝ)).congr_of_eventuallyEq ?_
  filter_upwards [hflux] with s hs
  rw [Nval_eq_flux (two u hu) (two v hv) (two α hα) (two β hβ) hΘ a b hab]
  exact boxFlux_eq_zero_of_faces _ a b hs

/-- **Equivalent stationary functionals.** `G - (λ/4) ∫ ∇²ρ` differs from `G` by a total divergence. Its first
variation is the same current plus `(1 - λ)/4` times the first variation of the net flux. At `λ = 1` no condition
on the region remains. -/
theorem variation_equivalent_functional {W u v α β : Vec n → ℝ} (hW : ContDiff ℝ 1 W) (hu : ContDiff ℝ 3 u)
    (hv : ContDiff ℝ 3 v) (hα : ContDiff ℝ 3 α) (hβ : ContDiff ℝ 3 β) {Θ : ℝ × Vec n → Vec n}
    (hΘ : ContDiff ℝ 2 Θ) (a b : Vec n) (hab : a ≤ b) (heq : ∀ ξ ∈ Icc a b, StatAt W u v (Θ (0, ξ))) (l : ℝ) :
    ∃ N' : ℝ, HasDerivAt (Nval u v α β Θ a b) N' 0 ∧
      HasDerivAt (fun s => Gval W u v α β Θ a b s - (l / 4) * Nval u v α β Θ a b s)
        (boxFlux a b (pullFlux (slc Θ 0) (halfCur u v α β ∘ slc Θ 0)) + ((1 - l) / 4) * N') 0 := by
  obtain ⟨N', hN, hG⟩ := variation_eq_current_add_net_flux hW hu hv hα hβ hΘ a b hab heq
  exact ⟨N', hN, (hG.sub (hN.const_mul (l / 4))).congr_deriv (by ring)⟩

/-! ### Time-dependent states -/

/-- `ρ = u² + v²` on spacetime. -/
def rho (u v : ℝ × Vec n → ℝ) : ℝ × Vec n → ℝ :=
  fun p => u p ^ 2 + v p ^ 2

/-- The spatial Laplacian of a field on spacetime. -/
noncomputable def lapx (f : ℝ × Vec n → ℝ) : ℝ × Vec n → ℝ :=
  fun p => ∑ k, dx k (dx k f) p

/-- The Lagrangian density `Re (i conj ψ ∂_t ψ) - (1/2)|∇ψ|² - W |ψ|²`, that is `v ∂_t u - u ∂_t v - ...`. -/
noncomputable def lagDens (W u v : ℝ × Vec n → ℝ) : ℝ × Vec n → ℝ :=
  fun p => v p * dt u p - u p * dt v p - (1 / 2) * ∑ k, (dx k u p ^ 2 + dx k v p ^ 2) - W p * (u p ^ 2 + v p ^ 2)

/-- `i ∂_t ψ = -(1/2) ∇²ψ + W ψ` at a spacetime point, in real and imaginary parts. -/
def SchrAt (W u v : ℝ × Vec n → ℝ) (p : ℝ × Vec n) : Prop :=
  dt u p = -(1 / 2) * lapx v p + W p * v p ∧ -dt v p = -(1 / 2) * lapx u p + W p * u p

theorem contDiff_dt' {f : ℝ × Vec n → ℝ} {m k : WithTop ℕ∞} (hf : ContDiff ℝ k f) (h : m + 1 ≤ k) :
    ContDiff ℝ m (dt f) :=
  (hf.fderiv_right (m := m) h).clm_apply contDiff_const

theorem contDiff_dx' {f : ℝ × Vec n → ℝ} {m k : WithTop ℕ∞} (hf : ContDiff ℝ k f) (h : m + 1 ≤ k)
    (i : Fin (n + 1)) : ContDiff ℝ m (dx i f) :=
  (hf.fderiv_right (m := m) h).clm_apply contDiff_const

theorem partialD_slc {f : ℝ × Vec n → ℝ} (hf : Differentiable ℝ f) (t : ℝ) (k : Fin (n + 1)) :
    partialD k (slc f t) = slc (dx k f) t := by
  funext x
  exact fderiv_slc t x (hf _) _

theorem lap_slc {f : ℝ × Vec n → ℝ} (hf : ContDiff ℝ 2 f) (t : ℝ) (x : Vec n) : lap (slc f t) x = lapx f (t, x) := by
  unfold lap lapx
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [partialD_slc (hf.differentiable two_ne_zero),
    partialD_slc ((contDiff_dx' hf (m := 1) (by norm_num) k).differentiable one_ne_zero)]
  rfl

/-- The spatial gradient at one time. -/
noncomputable def gradx (f : ℝ × Vec n → ℝ) (t : ℝ) : Vec n → Vec n :=
  curAt (fun k => dx k f) t

theorem gradx_eq {f : ℝ × Vec n → ℝ} (hf : Differentiable ℝ f) (t : ℝ) : gradx f t = gradVec (slc f t) := by
  funext x k
  change dx k f (t, x) = partialD k (slc f t) x
  rw [partialD_slc hf]
  rfl

theorem contDiff_gradx {f : ℝ × Vec n → ℝ} (hf : ContDiff ℝ 2 f) (t : ℝ) : ContDiff ℝ 1 (gradx f t) :=
  contDiff_curAt (fun k => contDiff_dx' hf (by norm_num) k) t

theorem divg_gradx {f : ℝ × Vec n → ℝ} (hf : ContDiff ℝ 2 f) (t : ℝ) (x : Vec n) :
    divg (gradx f t) x = lapx f (t, x) := by
  rw [gradx_eq (hf.differentiable two_ne_zero), divg_gradVec (contDiff_slc hf t), lap_slc hf]

theorem contDiff_rho {u v : ℝ × Vec n → ℝ} {k : WithTop ℕ∞} (hu : ContDiff ℝ k u) (hv : ContDiff ℝ k v) :
    ContDiff ℝ k (rho u v) :=
  (hu.pow 2).add (hv.pow 2)

theorem lapx_rho {u v : ℝ × Vec n → ℝ} (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v) (p : ℝ × Vec n) :
    lapx (rho u v) p = 2 * (∑ k, (dx k u p ^ 2 + dx k v p ^ 2)) + 2 * (u p * lapx u p + v p * lapx v p) := by
  obtain ⟨t, x⟩ := p
  rw [← lap_slc (contDiff_rho hu hv), ← lap_slc hu, ← lap_slc hv]
  change lap (rhoS (slc u t) (slc v t)) x = _
  rw [lap_rhoS (contDiff_slc hu t) (contDiff_slc hv t)]
  simp only [partialD_slc (hu.differentiable two_ne_zero), partialD_slc (hv.differentiable two_ne_zero)]
  rfl

/-- On a solution the Lagrangian density is `-(1/4) ∇²ρ`. -/
theorem lagDens_on_solution {W u v : ℝ × Vec n → ℝ} (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v) {p : ℝ × Vec n}
    (h : SchrAt W u v p) : lagDens W u v p = -(1 / 4) * lapx (rho u v) p := by
  have b : dt v p = -(-(1 / 2) * lapx u p + W p * u p) := by linarith [h.2]
  rw [lapx_rho hu hv]
  unfold lagDens
  rw [h.1, b]
  ring

/-- **The regional Lagrangian of a solution** over a smooth image of a box, at one time, is minus a quarter of the
pulled-back flux of `∇ρ` through the faces. -/
theorem regional_lagrangian {W u v : ℝ × Vec n → ℝ} (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v)
    {Φ : Vec n → Vec n} (hΦ : ContDiff ℝ 2 Φ) (a b : Vec n) (hab : a ≤ b) (t : ℝ)
    (heq : ∀ ξ ∈ Icc a b, SchrAt W u v (t, Φ ξ)) :
    ∫ ξ in Icc a b, jac Φ ξ * lagDens W u v (t, Φ ξ)
      = -(1 / 4) * boxFlux a b (pullFlux Φ (gradx (rho u v) t ∘ Φ)) := by
  rw [← image_gauss_pulled hΦ (contDiff_gradx (contDiff_rho hu hv) t) a b hab, ← integral_const_mul]
  refine setIntegral_congr_fun measurableSet_Icc fun ξ hξ => ?_
  simp only [lagDens_on_solution hu hv (heq ξ hξ), divg_gradx (contDiff_rho hu hv)]
  ring

/-- **Zero flux implies a vanishing regional Lagrangian**, at each time, for a solution that may depend on time. -/
theorem regional_lagrangian_zero_of_zero_flux {W u v : ℝ × Vec n → ℝ} (hu : ContDiff ℝ 2 u)
    (hv : ContDiff ℝ 2 v) {Φ : Vec n → Vec n} (hΦ : ContDiff ℝ 2 Φ) (a b : Vec n) (hab : a ≤ b) (t : ℝ)
    (heq : ∀ ξ ∈ Icc a b, SchrAt W u v (t, Φ ξ)) (hflux : ZeroPullFlux Φ (gradx (rho u v) t ∘ Φ) a b) :
    ∫ ξ in Icc a b, jac Φ ξ * lagDens W u v (t, Φ ξ) = 0 := by
  rw [regional_lagrangian hu hv hΦ a b hab t heq, boxFlux_eq_zero_of_faces _ a b hflux, mul_zero]

/-- **Equivalent Lagrangians on a region.** Adding `(λ/4) ∇²ρ` to the density makes its regional integral on a
solution `(λ - 1)/4` times the flux of `∇ρ`; at `λ = 1` it is zero on every region, whatever its boundary. -/
theorem regional_equivalent_lagrangian {W u v : ℝ × Vec n → ℝ} (hu : ContDiff ℝ 3 u) (hv : ContDiff ℝ 3 v)
    {Φ : Vec n → Vec n} (hΦ : ContDiff ℝ 2 Φ) (a b : Vec n) (hab : a ≤ b) (t : ℝ)
    (heq : ∀ ξ ∈ Icc a b, SchrAt W u v (t, Φ ξ)) (l : ℝ) :
    ∫ ξ in Icc a b, jac Φ ξ * (lagDens W u v (t, Φ ξ) + (l / 4) * lapx (rho u v) (t, Φ ξ))
      = ((l - 1) / 4) * boxFlux a b (pullFlux Φ (gradx (rho u v) t ∘ Φ)) := by
  have u2 : ContDiff ℝ 2 u := hu.of_le (by norm_num)
  have v2 : ContDiff ℝ 2 v := hv.of_le (by norm_num)
  rw [← image_gauss_pulled hΦ (contDiff_gradx (contDiff_rho u2 v2) t) a b hab, ← integral_const_mul]
  refine setIntegral_congr_fun measurableSet_Icc fun ξ hξ => ?_
  simp only [lagDens_on_solution u2 v2 (heq ξ hξ), divg_gradx (contDiff_rho u2 v2)]
  ring

/-- **What a total derivative adds to the action of a moving region.** `∂_t g + div Λ` integrated over the region
and over time is the change of the content of `g` plus the time integral of the flux of `Λ - g v`. -/
theorem total_derivative_at_time {Φ : ℝ × Vec n → Vec n} {g : ℝ × Vec n → ℝ} {L : Fin (n + 1) → ℝ × Vec n → ℝ}
    (hΦ : ContDiff ℝ 2 Φ) (hg : ContDiff ℝ 1 g) (hL : ∀ k, ContDiff ℝ 1 (L k)) (a b : Vec n) (hab : a ≤ b) (t : ℝ) :
    ∃ g' : ℝ, HasDerivAt (content Φ g a b) g' t ∧
      ∫ ξ in Icc a b, jac (slc Φ t) ξ * (dt g (t, slc Φ t ξ) + ∑ k, dx k (L k) (t, slc Φ t ξ))
        = g' + boxFlux a b (fun i ξ => pullFlux (slc Φ t) (curAt L t ∘ slc Φ t) i ξ
            - g (t, slc Φ t ξ) * pullFlux (slc Φ t) (vel Φ t) i ξ) := by
  refine ⟨_, transport hΦ hg a b hab t, ?_⟩
  have s1 : ContDiff ℝ 1 (slc Φ t) := (contDiff_slc hΦ t).of_le (by norm_num)
  have c1 : Continuous (fun ξ => jac (slc Φ t) ξ * dt g (t, slc Φ t ξ)) :=
    (contDiff_jac (contDiff_slc hΦ t)).continuous.mul
      ((AimProofs.Open.continuous_dt hg).comp (continuous_const.prodMk s1.continuous))
  have c2 : Continuous (fun ξ => jac (slc Φ t) ξ * divg (curAt L t) (slc Φ t ξ)) :=
    continuous_weighted (contDiff_slc hΦ t) (continuous_divg (contDiff_curAt hL t))
  have c3 : ∀ i, Continuous (pullFlux (slc Φ t) (curAt L t ∘ slc Φ t) i) := fun i =>
    (contDiff_pullFlux (contDiff_slc hΦ t) ((contDiff_curAt hL t).comp s1) i).continuous
  have split : ∫ ξ in Icc a b, jac (slc Φ t) ξ * (dt g (t, slc Φ t ξ) + ∑ k, dx k (L k) (t, slc Φ t ξ))
      = (∫ ξ in Icc a b, jac (slc Φ t) ξ * dt g (t, slc Φ t ξ))
        + ∫ ξ in Icc a b, jac (slc Φ t) ξ * divg (curAt L t) (slc Φ t ξ) := by
    rw [← integral_add c1.integrableOn_Icc c2.integrableOn_Icc]
    simp only [divg_curAt hL, mul_add]
  rw [split, image_gauss_pulled (contDiff_slc hΦ t) (contDiff_curAt hL t) a b hab,
    boxFlux_sub a b _ _ c3 (fun i => (contDiff_surface hΦ hg t i).continuous)]
  ring

end AimProofs.OpenAtom
