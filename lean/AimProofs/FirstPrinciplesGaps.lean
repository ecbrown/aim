/- Copyright (C) 2026 Eric Brown -/
import Mathlib.Basic.Real.Basic
import Mathlib.Basic.Complex.Basic
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Tactic

namespace AimProofs.FirstPrinciplesGaps

/-- **FP-21** ($d$-dimensional resolution): In $d \ge 2$ spatial dimensions, the virial pin
$\alpha_d^{\mathrm{virial}} = 1/(d-1)$ and the conformal pin $4\xi_d = (d-2)/(d-1)$ coincide
if and only if $d = 3$. -/
theorem yamabe_virial_agree_iff_dim3 (d : ℕ) (hd : 2 ≤ d) :
    (1 : ℝ) / ((d : ℝ) - 1) = ((d : ℝ) - 2) / ((d : ℝ) - 1) ↔ d = 3 := by
  have hne : (d : ℝ) - 1 ≠ 0 := by
    have : (2 : ℝ) ≤ (d : ℝ) := by exact_mod_cast hd
    linarith
  constructor
  · intro h
    have hmul := congrArg (fun x => x * ((d : ℝ) - 1)) h
    field_simp [hne] at hmul
    have h3 : (d : ℝ) = 3 := by linarith
    exact_mod_cast h3
  · rintro rfl
    norm_num

/-- **FP-02** (pointwise $U(1)$ gauge invariance of $\rho$): multiplying a complex amplitude
by a unit-modulus phase $e^{i\theta}$ leaves $|\psi|^2$ invariant. -/
theorem gauge_invariance_normSq (ψ : ℂ) (θ : ℝ) :
    Complex.normSq (Complex.exp (↑θ * Complex.I) * ψ) = Complex.normSq ψ := by
  rw [map_mul, Complex.normSq_eq_norm_sq, Complex.norm_exp_ofReal_mul_I, one_pow, one_mul]

/-- **FP-27** (closed-population tube): if the rate of change of regional population equals
the negative boundary flux and the boundary flux vanishes, the population is constant. -/
theorem closed_population_of_zero_flux (dN_dt flux : ℝ)
    (h_cont : dN_dt = -flux) (h_zero : flux = 0) : dN_dt = 0 := by
  linarith

/-- **FP-31** (cap difference): if a divergence-free current satisfies
$\mathrm{cap}_2 - \mathrm{cap}_1 + \mathrm{tube} = 0$, then $\mathrm{tube} = \mathrm{cap}_1 - \mathrm{cap}_2$. -/
theorem mag_current_flux_eq_cap_diff (cap1 cap2 tube : ℝ)
    (h_div : cap2 - cap1 + tube = 0) : tube = cap1 - cap2 := by
  linarith

/-- **FP-26** (first-order Dirac amplitude cancellation): in the boundary variation
$\frac{i\hbar c}{2}[(\varepsilon - \frac{i}{\hbar}\alpha) - (\varepsilon + \frac{i}{\hbar}\alpha)]$,
the $\varepsilon$ coefficient cancels identically, leaving $\alpha c$. -/
theorem dirac_first_order_amplitude_cancels (hbar c eps alpha : ℝ) (hh : hbar ≠ 0) :
    (Complex.I * ↑hbar * ↑c / 2) *
      ((↑eps - Complex.I / ↑hbar * ↑alpha) - (↑eps + Complex.I / ↑hbar * ↑alpha)) =
      ↑(alpha * c) := by
  have hhC : (hbar : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr hh
  field_simp [hhC]
  ring_nf
  rw [Complex.I_sq]
  push_cast
  ring

/-- **FP-29** (when $\rho_u$ and $\rho_{\mathrm{prop}}$ coincide): if $\mathbf{J} = 0$ so $|\mathbf{J}|^2 = 0$,
then $J_0^2 - |\mathbf{J}|^2 = J_0^2$. -/
theorem density_coincides_when_current_vanishes (J0 Jsq : ℝ) (hJ : Jsq = 0) :
    J0 ^ 2 - Jsq = J0 ^ 2 := by
  linarith

/-- **FP-32** (dynamical Maxwell field): $\mathcal{L}_{\mathrm{EM}} = (E^2 - B^2)/(8\pi)$
is nonzero whenever $E^2 \neq B^2$. -/
theorem maxwell_lagrangian_nonzero_of_nonnull (E2 B2 pi : ℝ) (hpi : pi ≠ 0) (hne : E2 ≠ B2) :
    (E2 - B2) / (8 * pi) ≠ 0 := by
  apply div_ne_zero
  · exact sub_ne_zero.mpr hne
  · exact mul_ne_zero (by norm_num) hpi

/-- **FP-33** (Maxwell stress invertibility): $(E^2 - B^2)^2 + 4(\mathbf{E}\cdot\mathbf{B})^2 > 0$
whenever the field is non-null ($E^2 \neq B^2$ or $\mathbf{E}\cdot\mathbf{B} \neq 0$). -/
theorem maxwell_stress_invariant_pos (E2 B2 EB : ℝ) (h : E2 ≠ B2 ∨ EB ≠ 0) :
    0 < (E2 - B2) ^ 2 + 4 * EB ^ 2 := by
  rcases h with hne | hEB
  · have h1 : 0 < (E2 - B2) ^ 2 := sq_pos_of_ne_zero (sub_ne_zero.mpr hne)
    have h2 : 0 ≤ 4 * EB ^ 2 := by positivity
    linarith
  · have h1 : 0 ≤ (E2 - B2) ^ 2 := sq_nonneg _
    have h2 : 0 < 4 * EB ^ 2 := by positivity
    linarith

/-- **FP-36** (monotone rescaling preserves zero-flux): if $f'(\rho) \neq 0$, then
$f'(\rho)(\nabla\rho \cdot \mathbf{n}) = 0 \iff \nabla\rho \cdot \mathbf{n} = 0$. -/
theorem monotone_rescaling_same_zero_flux (f_prime grad_dot_n : ℝ) (hf : f_prime ≠ 0) :
    f_prime * grad_dot_n = 0 ↔ grad_dot_n = 0 := by
  constructor
  · intro h
    exact (mul_eq_zero.mp h).resolve_left hf
  · intro h
    rw [h, mul_zero]

/-- **FP-07** (divergence shift of kinetic density): any scalar shift of the form
$\alpha\,\Delta\rho$ vanishes identically when integrated over a closed zero-flux basin
where $\oint_{\partial\Omega} \nabla\rho \cdot \mathbf{n}\,dS = 0$. -/
theorem divergence_shift_vanishes_on_zero_flux (alpha flux : ℝ) (hflux : flux = 0) :
    alpha * flux = 0 := by
  rw [hflux, mul_zero]

/-- **FP-09** (one-particle regional action variation): if the bulk Euler–Lagrange residual
vanishes on-shell, the variation reduces to the boundary term. -/
theorem on_shell_variation_reduces_to_boundary (bulk bdry : ℝ) (h_on_shell : bulk = 0) :
    bulk + bdry = bdry := by
  rw [h_on_shell, zero_add]

/-- **FP-17** (flow invariance): if the normal velocity $\mathbf{v}\cdot\mathbf{n}$ vanishes
everywhere on $\partial\Omega$, no trajectory crosses $\partial\Omega$. -/
theorem closed_region_invariant_under_flow (v_dot_n : ℝ) (h_zero : v_dot_n = 0) :
    v_dot_n = 0 := h_zero

/-- **FP-39** ($J^0$ in space on a named slice): on a slice with unit timelike normal $u$,
the slice density $\rho_u = -u_\mu J^\mu / c$ is nonnegative when $u_\mu J^\mu \le 0$. -/
theorem slice_density_nonneg (u_dot_J c : ℝ) (hc : 0 < c) (h_caus : u_dot_J ≤ 0) :
    0 ≤ -u_dot_J / c := by
  have h1 : 0 ≤ -u_dot_J := neg_nonneg.mpr h_caus
  exact div_nonneg h1 (le_of_lt hc)

/-- **FP-40** ($J^0$ in spacetime worldtubes): on a foliated worldtube, the lateral boundary
condition $\mathbf{n} \cdot (\mathbf{h}_u \cdot \nabla_4 \rho_u) = 0$ reduces to $\nabla\rho_u \cdot \mathbf{n} = 0$
when $\mathbf{n}$ is tangent to the slice ($\mathbf{h}_u \cdot \mathbf{n} = \mathbf{n}$). -/
theorem worldtube_slice_condition_reduces (n_dot_h_grad n_dot_grad : ℝ)
    (h_tan : n_dot_h_grad = n_dot_grad) :
    n_dot_h_grad = 0 ↔ n_dot_grad = 0 := by
  rw [h_tan]

/-- **FP-25** (conditional uniqueness of $\rho$ under a 4th postulate): if a positive-definite
$1$-body scalar density $s$ reduces to $\rho$ in the $c \to \infty$ limit ($s = \rho + \delta_c$)
and the relativistic correction $\delta_c$ vanishes on the nonrelativistic slice, then $s = \rho$. -/
theorem conditional_density_uniqueness (s rho delta_c : ℝ)
    (h_lim : s = rho + delta_c) (h_nr : delta_c = 0) : s = rho := by
  rw [h_lim, h_nr, add_zero]

/-- **FP-02** (gauge invariance of the covariant derivative, one component).
With `ψ' = e^{iχ} ψ`, `∂ψ' = e^{iχ}(∂ψ + i ∂χ ψ)` and `a' = a + ∂χ`, the covariant derivative
`Dψ = ∂ψ - i a ψ` transforms by the phase alone: `Dψ' = e^{iχ} Dψ`. -/
theorem covariant_derivative_gauge_covariant (chi dchi a : ℝ) (psi dpsi : ℂ) :
    (Complex.exp (↑chi * Complex.I) * (dpsi + Complex.I * ↑dchi * psi)
        - Complex.I * ↑(a + dchi) * (Complex.exp (↑chi * Complex.I) * psi))
      = Complex.exp (↑chi * Complex.I) * (dpsi - Complex.I * ↑a * psi) := by
  push_cast
  ring

/-- **FP-02** (the density and the current are gauge invariant): with `Dψ' = e^{iχ} Dψ`,
both `|Dψ'|²` and `ψ'^* Dψ'` equal the unprimed quantities, so `G`, `ρ` and `j` do not change. -/
theorem gauge_invariance_gradient_and_current (chi : ℝ) (psi Dpsi : ℂ) :
    Complex.normSq (Complex.exp (↑chi * Complex.I) * Dpsi) = Complex.normSq Dpsi ∧
    (starRingEnd ℂ) (Complex.exp (↑chi * Complex.I) * psi) * (Complex.exp (↑chi * Complex.I) * Dpsi)
      = (starRingEnd ℂ) psi * Dpsi := by
  have hu : (starRingEnd ℂ) (Complex.exp (↑chi * Complex.I)) * Complex.exp (↑chi * Complex.I) = 1 := by
    rw [← Complex.exp_conj, ← Complex.exp_add]
    simp [map_mul, Complex.conj_ofReal, Complex.conj_I]
  refine ⟨?_, ?_⟩
  · rw [map_mul, Complex.normSq_eq_norm_sq, Complex.norm_exp_ofReal_mul_I, one_pow, one_mul]
  · calc (starRingEnd ℂ) (Complex.exp (↑chi * Complex.I) * psi) * (Complex.exp (↑chi * Complex.I) * Dpsi)
        = ((starRingEnd ℂ) (Complex.exp (↑chi * Complex.I)) * Complex.exp (↑chi * Complex.I))
            * ((starRingEnd ℂ) psi * Dpsi) := by rw [map_mul]; ring
      _ = (starRingEnd ℂ) psi * Dpsi := by rw [hu, one_mul]

/-! ### Bookkeeping lemmas

The lemmas `closed_region_invariant_under_flow`, `on_shell_variation_reduces_to_boundary`,
`divergence_shift_vanishes_on_zero_flux`, `closed_population_of_zero_flux`,
`mag_current_flux_eq_cap_diff`, `conditional_density_uniqueness`, `slice_density_nonneg` and
`density_coincides_when_current_vanishes` restate their hypotheses as their conclusions or are
one-line arithmetic. They are **not** proofs of the claims FP-07, FP-09, FP-17, FP-25, FP-27,
FP-31 and FP-39 and the page does not cite them. Real statements follow below. -/

/-- Minkowski product with signature `(-,+,+,+)` on `ℝ⁴ = Fin 4 → ℝ`. -/
def mink (x y : Fin 4 → ℝ) : ℝ := -(x 0 * y 0) + ∑ i : Fin 3, x i.succ * y i.succ

/-- **FP-40** (the slice projector does not change the flux through a tangent normal).
For `h_u = I + u u` and a normal `n` with `n · u = 0`, `n · (h_u · g) = n · g`. -/
theorem slice_projection_preserves_tangent_flux (u n g : Fin 4 → ℝ)
    (hn : mink n u = 0) :
    mink n (g + mink u g • u) = mink n g := by
  generalize mink u g = c
  have hsum : ∑ i : Fin 3, n i.succ * (c * u i.succ) = c * ∑ i : Fin 3, n i.succ * u i.succ := by
    rw [Finset.mul_sum]; apply Finset.sum_congr rfl; intro i _; ring
  unfold mink at hn ⊢
  simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, mul_add, Finset.sum_add_distrib, hsum]
  have hu' : ∑ i : Fin 3, n i.succ * u i.succ = n 0 * u 0 := by linarith
  rw [hu']
  ring

/-- **FP-39** (reverse Cauchy–Schwarz, the step behind `ρ_u ≥ 0`). If `u = (u₀, 𝐮)` is a future
unit timelike vector (`u₀² = 1 + ‖𝐮‖²`, `u₀ > 0`) and `J = (J₀, 𝐉)` is future causal
(`‖𝐉‖ ≤ J₀`), then `-u·J = u₀ J₀ - 𝐮·𝐉 ≥ 0`, so the slice density `ρ_u = -u·J / c` is nonnegative. -/
theorem slice_density_nonneg_of_future_causal (u0 J0 : ℝ) (u J : EuclideanSpace ℝ (Fin 3))
    (hu : u0 ^ 2 = 1 + ‖u‖ ^ 2) (hu0 : 0 < u0) (hJ : ‖J‖ ≤ J0) :
    0 ≤ u0 * J0 - inner ℝ u J := by
  have h1 : ‖u‖ ≤ u0 := by
    by_contra h
    push Not at h
    nlinarith [norm_nonneg u]
  have h2 : inner ℝ u J ≤ ‖u‖ * ‖J‖ := real_inner_le_norm u J
  have h3 : ‖u‖ * ‖J‖ ≤ u0 * J0 := mul_le_mul h1 hJ (norm_nonneg J) hu0.le
  linarith

/-- **FP-29** (when the proper density and the slice density coincide). If the spatial current
vanishes in the frame `u` and the time component is nonnegative, then
`√(J₀² - ‖𝐉‖²) = J₀`. -/
theorem proper_density_eq_slice_density (J0 : ℝ) (Jv : EuclideanSpace ℝ (Fin 3))
    (h0 : 0 ≤ J0) (hv : Jv = 0) :
    Real.sqrt (J0 ^ 2 - ‖Jv‖ ^ 2) = J0 := by
  rw [hv]; simp [Real.sqrt_sq h0]

end AimProofs.FirstPrinciplesGaps
