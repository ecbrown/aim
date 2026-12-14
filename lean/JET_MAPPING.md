# Schwinger-Bader in ρ and the polymomentum world-tube formulation

Internal research mapping for independent review. It is not a site page, passes no review gate, adds no register
entry and approves no selector: J⁰ stays the default of register E2.

Compared: the regional statements of Schwinger and Bader in the density ρ, and the formulation of the two pages
`site/articles/research-lchem-subsystem-horizons.html` and `site/articles/research-horizon-noether-spacetime.html`
with the indexed Γ of `CONVENTIONS.md` §6 (proposed notation there). Register letters are those of
`lean/POSTULATES.md`.

## 0. Labels and scope

| Label | Meaning |
| --- | --- |
| **proved** | A Lean statement of this repository, named, under its own hypotheses. The statements of `AimProofs/JetRows.lean` (names `Jet.*`) are supporting statements, none of them approved. |
| **derived** | Argued in this document. Not checked in Lean. |
| **proposed** | Asserted by the pages, or a rule one may adopt. Not derived here. |
| **choice** | A register entry that is a choice or a definition, or a restriction put in by hand. |

A register entry is always written "register A1", "register B5" and so on. A bare label such as A1, B5, C1 or D2 is a
line of this document.

Unless a line says otherwise, a "region" is a smooth image of a box, integrals are written on the box with the
Jacobian determinant as weight, and fluxes are pulled back to the faces. They equal integrals over the image set
where the map is injective with non-negative Jacobian determinant. **None of the regional integral or flux identities
below is proved for an atomic basin** (register F4 is open); S13 and B8 speak of basins of gradient flows without such
an identity. Lines are for one particle unless they say otherwise. Schrödinger lines use atomic units, ψ = u + iv, a
real potential W and no vector potential; Dirac lines use natural units.

## 1. Dictionary

| Object | Tensor form | 𝒢 form | Status |
| --- | --- | --- | --- |
| Spacetime point | x^μ = (ct, 𝐫), η = diag(+1, −1, −1, −1) | x = x^μ γ_μ in 𝒢_{1,3,0} | choice (register A1) |
| Lagrangian density | ℒ(φ^a, ∂_μφ^a, x) | the same scalar | choice (register E1; register C1) |
| Polymomenta (De Donder-Weyl) | p_a^μ = ∂ℒ/∂(∂_μφ^a) | none given | definition |
| Row of a variation δ_i | Γ_i^μ = p_a^μ δ_iφ^a | Γ_i = Γ_i^μ γ_μ | definition; for the Schrödinger density **proved** to be the derivative of ℒ in its derivative slots (`Jet.rows_are_polymomenta`) |
| Displacement of the region | ℒ δ_i x^μ, never part of a row | ℒ δ_i x | definition |
| Wall with spatial unit normal 𝐧 and normal speed u_n | ν_μ = γ_S (−u_n/c, 𝐧) | N = γ_S ((u_n/c) γ_0 + n^j γ_j), N² = −1 | derived (algebra) |
| Contraction | Γ_i^μ ν_μ = γ_S (Σ_j Γ_i^j n_j − (u_n/c) Γ_i^0) | −⟨N Γ_i⟩_0 | the identity of the two products is **proved** in the standard representation, with the scalar part a quarter of the trace (`Jet.scalar_part_contraction`); inserting ν and N is derived |
| Wall element | dΣ_μ = ν_μ dΣ with dΣ = c dt dS / γ_S | dΣ | derived |
| Spatial vectors | 𝐯, ∇, 𝐧 | v = v^j γ_j, ∇ = γ^j ∂_j, n = n^j γ_j, so that ⟨n ∇ρ⟩_0 = 𝐧·∇ρ and −⟨n v⟩_0 = 𝐧·𝐯 | derived (algebra) |

For a Schrödinger density the time component is quoted with x⁰ = ct: Γ_i^0 is c times the coefficient of δ_iψ in the
∂_t slot, so (u_n/c) Γ_i^0 is u_n times that coefficient.

The 𝒢 forms below are the tensor forms rewritten through the three dictionary rows on walls, contraction and spatial
vectors, and have the status of the tensor form only through them. "None given" means that no 𝒢 form is offered.
𝒢 expressions for matter densities in Hestenes spinors are not re-derived here.

Two rules for the wall of an atom are compared:

| Rule | Tensor form | 𝒢 form | Status |
| --- | --- | --- | --- |
| Density rule | 𝐧·∇ρ = 0 (Schrödinger); 𝐧·∇J⁰ = 0 in the nuclear rest frame (Dirac, default selector) | ⟨n ∇ρ⟩_0 = 0; ⟨n ∇J⁰⟩_0 = 0 | choice: register E1; register E2 ("a default, not a law") |
| Row rule for row i | Γ_i^μ ν_μ = 0 | ⟨N Γ_i⟩_0 = 0 | proposed as a definition of an atom or of another subsystem |

The correspondence, term by term (the lines named give the conditions):

| Schwinger-Bader in ρ | Jet term | Lines | Status |
| --- | --- | --- | --- |
| boundary expression −¼ 𝐧·∇ρ | amplitude row contracted with the wall | S3, S4 | proved for the density of register E1 |
| regional Lagrangian L(Ω) = −¼ ∮ 𝐧·∇ρ dS | integral of the divergence of row 0 | S5, S6 | proved on box images |
| K(Ω) = G(Ω) on a zero-flux region | L(Ω) = 0 | S7 | pointwise identities proved; over a region derived |
| Schwinger's variation: generator current and variation of the net flux | rows and displacement term | S8 to S10 | proved on box images |
| atomic virial theorem | dilation row | S11, V1, V2 | theorem proved on box images; row form derived |
| force balance with the stress σ | translation rows, with the displacement term and a term without divergence | T1 to T4 | proved |
| population balance of a moving region | phase row | B1 to B4 | proved on box images |
| zero flux as the definition of the atom | row rule for i = 0 | S12, section 3 | a choice in both |
| the J⁰ selector of a Dirac system | not the amplitude row, which vanishes; the nuclear-frame row of δψ = rγ⁰ψ gives it up to a spin term | C2, C3, C8 | vanishing proved; the spin form derived |

## 2. Stationary Schrödinger atom: the jet form reproduces Bader's expressions

Here "reproduces" means: for the density of register E1, the amplitude row is Bader's boundary expression
identically, its divergence is the Lagrangian density, and the rows together with the displacement term give
Schwinger's variation of an open region term by term. It does not mean that either formulation derives the choice of
density or the pointwise wall condition (lines S1 and S12).

| # | Tensor form | 𝒢 form | Status and evidence |
| --- | --- | --- | --- |
| S1 | ℒ = Re(i ψ* ∂_tψ) − ½ ∇ψ*·∇ψ − W ρ, with ρ = ψ*ψ | the same scalar | **choice** (register E1). `OpenAtom.lagDens`, `Jet.lagDens_eq_schrJet` |
| S2 | rows of δψ = α + iβ: Γ^0 = c (vα − uβ), Γ^j = −(α ∂_j u + β ∂_j v) | Γ = Γ^μ γ_μ | **proved**: `Jet.rows_are_polymomenta` |
| S3 | amplitude row, δψ = ψ/2: Γ_0^0 = 0, Γ_0^j = −¼ ∂_jρ | Γ_0 = −¼ Σ_j (∂_jρ) γ_j | **proved**: `Jet.amplitude_row` |
| S4 | Γ_0^μ ν_μ = −(γ_S/4) 𝐧·∇ρ for every wall speed, so the row rule for i = 0 is the density rule | −⟨N Γ_0⟩_0 = −(γ_S/4) ⟨n ∇ρ⟩_0 | **proved**: `Jet.amplitude_wall` |
| S5 | ∂_μ Γ_0^μ = ℒ = −¼ ∇²ρ on solutions | ⟨∂ Γ_0⟩_0 = ℒ | **proved**: `Jet.divergence_amplitude_row`, `OpenAtom.lagDens_on_solution`, `Jet.stationary_lagrangian` |
| S6 | L(Ω) = ∫_Ω ℒ d³r = ∮ Γ_0^j n_j dS = −¼ ∮ 𝐧·∇ρ dS; zero flux gives L(Ω) = 0 | L(Ω) = −∮ ⟨n Γ_0⟩_0 dS = −¼ ∮ ⟨n ∇ρ⟩_0 dS (static wall) | **proved**: `OpenAtom.regional_lagrangian`, `OpenAtom.regional_lagrangian_zero_of_zero_flux` |
| S7 | K(𝐫) − G(𝐫) = −¼ ∇²ρ for any wave function, and ℒ = −¼ ∇²ρ on solutions, so ℒ = K − G there and zero flux gives K(Ω) = G(Ω) | the same scalars | **proved** as identities with the same right side (`Core.ckineticK_sub_ckineticG`; `OpenAtom.lagDens_on_solution`, `Jet.stationary_lagrangian`); putting them together over a region is **derived** |
| S8 | for F(Ω) = ∫_Ω (½ ∇ψ*·∇ψ + Wρ) d³r (W includes −E; F is not the kinetic energy G): δF = ∮ 𝐧·𝐣_δ dS + ¼ δ ∮ 𝐧·∇ρ dS, with the generator current 𝐣_δ = ½(α∇u − u∇α + β∇v − v∇β) | δF = −∮ ⟨n j_δ⟩_0 dS + ¼ δ ∮ ⟨n ∇ρ⟩_0 dS | **proved** (headline 5): `OpenAtom.variation_eq_current_add_net_flux` |
| S9 | the pairing of F is minus the space row of ℒ and equals 𝐣_δ + ¼ ∇δρ; for δψ = rψ, r real, 𝐣_δ = 0 and the pairing is (r/2) ∇ρ | the vector with these components, minus the spatial part of Γ | **proved**: `Jet.flowVec_eq_halfCur_add`, `Jet.flowVec_amplitude` |
| S10 | the first variation of ∫dt ∫_Ω ℒ d³r over moving regions: [∫_Ω (vα − uβ) d³r] from t1 to t2, plus ∫dt ∮ (ℒ δ𝐫·𝐧 + Σ_j Γ^j n_j − (u_n/c) Γ^0) dS | end faces: (1/c) ∫ ⟨γ_0 Γ⟩_0 d³r; side wall: −∮⟨N (Γ + ℒ δx)⟩_0 dΣ | **proved**, for time-dependent states and so also stationary ones: `OpenAtom.hasDerivAt_action` with `Jet.surfTerm_eq_rows` |
| S11 | atomic virial theorem on a region with 𝐧·∇ρ = 0: ∫_Ω (2G − ρ 𝐫·∇V) d³r = −(surface virial) | none given | **proved**: `OpenAtom.schroedinger_virial_zero_flux` |
| S12 | an atom is a region bounded by surfaces with 𝐧·∇ρ = 0 pointwise, holding one attractor | ⟨n ∇ρ⟩_0 = 0 | **choice** (register E1, register B5). What is proved falls short of it: S8 involves only the variation of the net flux; an equivalent functional leaves no condition (A8); a vanishing net flux does not vanish pointwise (`OpenAtom.Line.net_flux_does_not_select`, headline 7, a statement about values) |
| S13 | almost every point lies in the basin of a peak, for a C² density that is positive almost everywhere, vanishes at infinity and has countably many critical points | none given | **proved**: `Basins.ae_basin_peak`. Nuclear cusps and the regularity of basin boundaries are not covered |
| S14 | S3 to S7 for the density ρ(𝐫) of an N-electron state: apply S3 on configuration space and integrate out the other N − 1 positions | none given | **derived**, assuming decay; the tools are `ManyBody.DomC1.D_marg` and `ManyBody.DomC1.integral_D_removed`, not joined to these rows |

### Translation rows

| # | Tensor form | 𝒢 form | Status and evidence |
| --- | --- | --- | --- |
| T1 | δψ = −∂_kψ: Γ_k^0 = c Im(ψ* ∂_kψ), Γ_k^l = Re(∂_lψ* ∂_kψ) | Γ_k = Γ_k^μ γ_μ | **proved**: `Jet.translation_rows` with S2 |
| T2 | Γ_k^l = −σ_kl + ¼ ∂_k∂_lρ, where σ_kl = ¼ ∂_k∂_lρ − Re(∂_kψ* ∂_lψ); and ∂_l (¼ ∂_k∂_lρ) = ¼ ∂_k∇²ρ | none given | the two identities are **proved**: `Jet.translation_row_vs_stress`. That the divergence is not zero in general (a Gaussian) is **derived** |
| T3 | with the displacement term on a stationary state: −(Γ_k^l + δ_kl ℒ) = σ_kl + ¼ (δ_kl ∇²ρ − ∂_k∂_lρ), whose last term has no divergence | none given | **proved**: `Jet.canonicalFlux_eq_stress`, `Jet.divergence_free_difference`, `Jet.stationary_lagrangian` |
| T4 | ∂_l σ_kl = ρ ∂_kV on a stationary state | none given | **proved**: `Core.stationary_local_force` |
| T5 | the pages' momentum entry Γ^mom_{i,j} = −σ_ij (plus the Maxwell stress) | the pages' Witt bivector, not re-derived | **proposed**. As a pointwise identity it is neither T2 nor T3. Which of the stresses that conservation allows is meant is a choice (register E5) |
| T6 | the translation row of the Maxwell field, (1/4π) F^{μλ} ∂_ν A_λ up to the sign of the variation, changes by (1/4π) F^{μλ} ∂_ν∂_λχ under A → A + ∂χ | none given | **derived**. So the gauge-invariant symmetric Maxwell stress is not the canonical row; using it is the Belinfante choice |
| T7 | a wall with σ·𝐧 = 0 needs det σ = 0 on it, with 𝐧 in the kernel | ⟨B_σ n_w⟩_1 = 0 (the pages' form, not re-derived) | the necessary condition is **derived**; whether such walls exist in given molecules is **proposed** (the pages' numbers were not examined) |

### Virial (dilation) row

| # | Tensor form | 𝒢 form | Status |
| --- | --- | --- | --- |
| V1 | stationary state in three dimensions, δ𝐫 = 𝐫 and δψ = −(𝐫·∇ + w)ψ: Γ^l + ℒ x_l = −x_k σ_kl + ((w − 1)/2) ∂_lρ + ∂_k A_kl, with A_kl = ¼ (x_k ∂_lρ − x_l ∂_kρ) antisymmetric | flux through a static wall: −⟨n Γ_V⟩_0 with Γ_V = Σ_l (Γ^l + ℒ x_l) γ_l (its γ_0 part does not enter) | **derived**: Γ^l = x_k Re(∂_lψ* ∂_kψ) + (w/2) ∂_lρ; use T2 and ℒ = −¼∇²ρ, and ∂_k A_kl = ¼ (2 ∂_lρ + x_k ∂_k∂_lρ − x_l ∇²ρ) |
| V2 | for the norm-preserving dilation w = 3/2 the divergence of V1 is 2G − ρ 𝐫·∇V | ⟨∇ Γ_V⟩_0 = 2G − ρ 𝐫·∇V | **derived** from V1 and the local virial identity (proved: `Core.stationary_local_virial`) |
| V3 | the pages' virial row −𝐫·σ − ¼∇Γ_chem is V1 with w = ½, up to the identically conserved term ∂_k A_kl; for w = 3/2 the term in ∇ρ has the opposite sign | the pages' generator e_o ∧ e_∞, not re-derived | **derived**. The weight is part of the chosen variation. The term ∂_k A_kl gives no flux through a closed surface but does change a pointwise wall condition |

## 3. Test: do the polymomenta remove the boundary ambiguity?

`CAUSAL_AIM_BRIEF_AUDIT.md` records as not established that De Donder-Weyl polymomenta or worldline parameters
remove the ambiguity of the action's boundary terms, and asks for the action, the allowed variations, the boundary
data and the observables. They differ between lines:

| Lines | Action | Allowed variations | Boundary data | Observables |
| --- | --- | --- | --- | --- |
| A1 to A7, A9 | ∫dt ∫_{Ω(t)} ℒ′ d³r, ℒ′ the density of S1 or S1 plus a divergence | smooth δψ and smooth motion of Ω (A2: variations vanishing with their first derivatives on the faces) | none on the side wall, which is what is sought | the wall condition Γ_0^μ ν_μ = 0, the regional Lagrangian, the first variation |
| A8 | F(Ω) − (λ/4) ∮ 𝐧·∇ρ dS on box images (stationary) | (α, β) and a family of images of the box | none | the first variation |
| A10 | ∫_{Ω_ε} (ℒ_D(ψ + εη) + D_ε) d⁴x | a fixed η and regions Ω_ε continuous in measure, inside a compact set where ℒ_D(ψ) = 0 | none | the derivative at ε = 0 against the integral of the linearized ℒ_D |

| # | Statement | 𝒢 form | Status and evidence |
| --- | --- | --- | --- |
| A1 | for ℒ + ∂_t g(ρ) + ∇·(𝐟ρ), 𝐟 any differentiable field, the amplitude row is Γ_0^0 = c ρ g′(ρ), Γ_0^j = −¼ ∂_jρ + f_j ρ | Γ_0 = c ρ g′(ρ) γ_0 + Σ_j (−¼ ∂_jρ + f_j ρ) γ_j | **proved**: `Jet.added_is_total_derivative`, `Jet.amplitude_row_added` |
| A2 | stationarity of an action under variations that vanish with their first derivatives on the faces of a box is unchanged by adding the integral of a divergence of a current of the fields and their first derivatives | none given | **proved** in that generality: `Action.stationary_add_divergence`. That the densities of A1 are an instance is **derived** |
| A3 | a stationary Gaussian state with 𝐟 = c_f 𝐞_1, a constant vector along the first spatial axis (Lean index 0): the planes x¹ = constant through which row 0 has no flux move from x¹ = 0 to x¹ = −2 c_f | −⟨n Γ_0⟩_0 = (x¹/2 + c_f) ρ on a plane with n = γ_1 | **proved**: `Jet.added_divergence_moves_zero_flux`. The constant vector singles out a direction |
| A4 | let the added density be ∂_μK^μ with K^μ a C¹ function of ψ alone (no explicit 𝐫 or t and no derivatives), invariant under the global phase and under spatial rotations; then it is ∂_t g(ρ) | ⟨∂K⟩_0 = ∂_t g(ρ) | **derived**: phase invariance for all fields gives K^μ(e^{iθ}ψ) − K^μ(ψ) independent of ψ; additivity in θ, continuity and period 2π make it zero, so K^μ = K^μ(ρ); rotation invariance of Σ_j K^j′(ρ) ∂_jρ makes the vector K^j′(ρ) fixed by every rotation, so it vanishes |
| A5 | under the hypotheses of A4 the condition on a static wall is 𝐧·∇ρ = 0 for every such density | ⟨n ∇ρ⟩_0 = 0 | **derived** from A1 (𝐟 = 0) and A4 |
| A6 | with an external potential W (clamped nuclei), the added density ∇·(λρ∇W), W smooth, meets every hypothesis of A4 except "no explicit 𝐫": it is of first order in ψ, invariant under the global phase, even under time reversal, and turns with the molecule. With it the static wall condition of row 0 is 𝐧·∇(ρ e^{−4λW}) = 0 | ⟨n ∇(ρ e^{−4λW})⟩_0 = 0 | **derived** from A1 with 𝐟 = λ∇W. So no symmetry of the molecule fixes the static wall; that the added terms may not depend on W is a further **choice** |
| A7 | on a moving wall Γ_0^μ ν_μ = −γ_S (¼ 𝐧·∇ρ + u_n ρ g′(ρ)) | −⟨N Γ_0⟩_0 = −γ_S (¼ ⟨n ∇ρ⟩_0 + u_n ρ g′(ρ)) | the contraction is **proved**: `Jet.amplitude_wall_added_time`. So the condition on a moving wall depends on g. Excluding g needs one more requirement (**derived**): that the density be even under time reversal (∂_t g is odd; not available with an external magnetic field), or exactly Galilean invariant (non-relativistic only; S1 is) |
| A8 | densities that differ by a multiple λ of ¼∇²ρ (second order): the variation of F(Ω) − (λ/4)∮𝐧·∇ρ dS is the current of S8 plus ((1 − λ)/4) times the variation of the net flux; at λ = 1 no condition on the region is left | none given | **proved**: `OpenAtom.variation_equivalent_functional`. In row language (**derived**): for ℒ + ∂_μK^μ the boundary term is Γ^μ + δK^μ, which for K^j = (λ/4)∂_jρ and the amplitude variation is −((1 − λ)/4) ∂_jρ, and for K without derivatives reproduces A1. Keeping λ = 0 is a restriction of the densities (register E1) |
| A9 | for a fixed density the regional statements (S8, S10, C5) are identities for a variation; none of them asks Γ_i^μ ν_μ = 0 at each point of a wall | none given | the identities are **proved**; imposing the pointwise condition is a further **choice** (register B5) |
| A10 | with the first-order form held at that of ℒ_D (section 5, D2 and D2b), adding to ℒ_D a divergence that vanishes on solutions changes what is asked of a region | none given | **proved**: `DiracBoundary.value_on_solution_does_not_fix_condition`, `DiracBoundary.first_order_form_iff` |
| A11 | worldline parametrizations of the wall | none given | **not tested** here |

**Result of the test.** It does not support the statement that polymomenta remove the ambiguity. The rows are the
boundary terms of the density one starts with, and they change when that density is changed by a divergence (A1, A2).
For the static Schrödinger wall of row 0 the condition is fixed once the added terms are restricted: no second
derivatives, functions of the fields alone, invariance under the global phase and rotations (A4, A5). "Of the fields
alone" also forbids dependence on the external potential, which no symmetry of a molecule does (A6). A moving wall
needs one more requirement (A7); the second-order family is excluded by the first restriction (A8); and the pointwise
condition itself stays a choice (A9). Each restriction is put in by hand. The audit's "not established" stands. What
this adds is a list of assumptions that would fix the static wall within a stated class.

## 4. Time dependence

| # | Tensor form | 𝒢 form | Status and evidence |
| --- | --- | --- | --- |
| B1 | phase row, δψ = −iψ: Γ_ph^0 = c ρ, Γ_ph^j = j_j = Im(ψ* ∂_jψ) | Γ_ph = J = c ρ γ_0 + j^j γ_j | **proved**: `Jet.phase_row` |
| B2 | ∂_tρ + ∇·𝐣 = 0 | ⟨∂ J⟩_0 = 0 | **proved**: `Jet.phase_row_conserved` |
| B3 | Γ_ph^μ ν_μ = γ_S (𝐧·𝐣 − u_n ρ) | −⟨N J⟩_0 | **proved**: `Jet.phase_wall` |
| B4 | dN(Ω)/dt = −∮ (𝐣 − ρ 𝐮_S)·𝐧 dS | dN/dt = ∮ ⟨N J⟩_0 / γ_S dS | **proved**: `Jet.phase_balance_moving_image`; as an integral over the image set, where the maps are injective, with `OpenAtom.transport_image_set` |
| B5 | the wall condition of the amplitude row does not contain u_n | −⟨N Γ_0⟩_0 = −(γ_S/4) ⟨n ∇ρ⟩_0 | **proved** for the density S1: `Jet.amplitude_wall` |
| B6 | at each t, L(Ω(t)) = −¼ ∮ 𝐧·∇ρ dS; the regional action is its time integral and vanishes if the flux vanishes at all times | L(Ω(t)) = −¼ ∮ ⟨n ∇ρ⟩_0 dS | **proved**: `OpenAtom.regional_action`, `OpenAtom.regional_action_zero_of_zero_flux` |
| B7 | the pages: amplitude rescaling on the world tube enforces 𝐧·∇Γ_chem = 0, and K = G, at every instant | ⟨n ∇Γ_chem⟩_0 = 0 | K = G **follows** from zero flux (B6, S7). The **enforcement is proposed**: the variation does not force the flux to vanish (S10, A9) |
| B8 | the pages: the wall moves with u_n = −∂_tΓ_chem/(length of ∇Γ_chem) | none given | **not so** (counterexample): for a model density translated rigidly (kinematics only, no equation of motion) the basin of the translated maximum is a half space whose boundary plane moves with the speed of translation. On that plane ∂_tρ = 0 and the normal derivative of ρ vanishes, so it is a zero-flux wall; away from one line ∇ρ ≠ 0 there, so the quotient vanishes (**proved**: `Jet.zero_flux_wall_speed_is_not_level_set_speed`). The quotient is the speed of a level set |
| B9 | at a bond critical point 𝐫_b the zero-flux surface moves with u_n = −(𝐞·∂_t∇ρ)/λ | none given | **derived** for a non-degenerate 𝐫_b: from ∇ρ(𝐫_b(t), t) = 0, H d𝐫_b/dt + ∂_t∇ρ = 0, and 𝐞, the unit eigenvector of H with the positive eigenvalue λ, taken along 𝐧, is the surface normal there. This agrees with the pages' formula at the saddle |
| B10 | elsewhere on that surface: along the gradient line 𝐱(s) from a point 𝐱(s0) of the surface into 𝐫_b, with dN/ds = −H N and N normal to the surface, u_n = −(1/length of N(s0)) ∫_{s0}^∞ N·∂_t∇ρ ds, N(s0) along 𝐧 | none given | **derived**, assuming the surface depends differentiably on t: the displacement η of a line obeys dη/ds = Hη + ∂_t∇ρ, so d(N·η)/ds = N·∂_t∇ρ, and N decays at 𝐫_b |
| B11 | the two rules choose different moving walls. For ψ = 1 + a cos x e^{−it/2}, near t = π the minimum of ρ near x = π/2 (density rule, row 0) moves with speed −1/(2a), while a wall obeying the row rule of the phase row moves with 𝐣/ρ = a | density rule ⟨n ∇ρ⟩_0 = 0 against ⟨N J⟩_0 = 0 | **proved**: `Jet.zero_flux_wall_is_not_current_wall`. Both are reported; the atom's wall under register E1 is the first. The state is not square integrable |
| B12 | the Keldysh average density for open systems; the pages' tunnelling population figures | none given | **proposed**, not examined |

## 5. Dirac

Density: ℒ_D = (i/2)(ψ̄ γ^μ ∂_μψ − ∂_μψ̄ γ^μ ψ) − q A_μ ψ̄ γ^μ ψ − m ψ̄ψ (**choice** of the symmetrized first-order
form; `diracLagrangian`).

| # | Tensor form | 𝒢 form | Status and evidence |
| --- | --- | --- | --- |
| C1 | rows: Γ_η^μ = (i/2)(ψ̄ γ^μ η − η̄ γ^μ ψ), the boundary current of the regional identity | Γ_η = Γ_η^μ γ_μ | **proved**: `Jet.dirac_pairing_is_boundaryCurrent` |
| C2 | the amplitude row, δψ = rψ with r a real number, vanishes identically | Γ_0 = 0 | **proved**: `Jet.dirac_amplitude_row`. So its row rule puts no condition on any wall, and 𝐧·∇J⁰ = 0 is not the condition of this row. Adding ∂_μK^μ(ψ), K without derivatives, changes the amplitude row by a function of ψ without derivatives, so no such density turns it into ∇J⁰ (**derived**) |
| C3 | a matrix in place of r gives other rows. In the nuclear frame, δψ = rγ⁰ψ (large and small parts scaled oppositely) has Γ^0 = 0 and Γ^j = r Y^j, Y = ψ†(−iβ𝛂)ψ. On solutions −2m 𝐘 = ∇J⁰ + ∂_t𝐉 + 2𝐬, with 𝐉 = ψ†𝛂ψ, D_j = ∂_j + i q A_j and s^k = ε^{jkl} Im(ψ†Σ^l D_jψ) summed over j and l. On stationary states the row rule is 𝐧·(∇J⁰ + 2𝐬) = 0: the J⁰ rule with a spin term | −⟨n Γ⟩_0 = r 𝐧·𝐘 for the vector Γ = r Y^j γ_j | **derived**: the row from C1; the identity from the Dirac equation and α^jα^k = δ^{jk} + iε^{jkl}Σ^l. The stationary form, −2cY = ∇ρ + 2s in atomic units, was re-derived independently in the review of the page `qa-q021-boundary-laws`. The variation uses γ⁰ of the nuclear frame and is not covariant |
| C4 | phase row, δψ = −iψ: Γ_ph^μ = ψ̄ γ^μ ψ = J^μ, J⁰ = ψ†ψ = Γ_e ≥ 0 | J = ψ γ_0 ψ̃ in Hestenes form (standard, not re-derived) | **proved**: `Jet.dirac_phase_row`, `Jet.dirac_current_time_component` |
| C5 | on a solution the first variation over a moving region is the integral of the linearized density over the unvaried region; on boxes, the flux of C1. With an added density D, the first-order form of ℒ_D, asked of ℒ_D + D, holds exactly when the integral of D over the varied regions is stationary | flux of C1 through the faces: −∮⟨N Γ_η⟩_0 dΣ on a side wall | **proved**: headlines 2 and 3 (`Action.regional_action_derivative_of_vanishing`, `Action.regional_action_identity_box_on_box`), `DiracBoundary.first_order_form_iff` |
| C6 | moving wall, phase row: Γ_ph^μ ν_μ = γ_S (𝐧·𝐉 − u_n J⁰) and dN/dt = −∮ (𝐉 − J⁰ 𝐮_S)·𝐧 dS | −⟨N J⟩_0 | **derived** from ∂_μJ^μ = 0 (proved: `dirac_current_conserved`) and transport (proved: `OpenAtom.balance_moving_image`); the two are in different coordinates and not joined in Lean |
| C7 | free field: no parity-even covariant bilinear current with at most one derivative (the class of `covariant_divergence_on_shell`) has on all solutions a divergence that is a non-zero multiple of ∇²(L†L + k S†S), k ≠ −1 (L, S large and small parts in the nuclear frame; k = 1 is J⁰) | no K of that class has ⟨∂K⟩_0 = κ∇²(L†L + k S†S) with κ ≠ 0 | **proved**, on one explicit polynomial solution: `DiracBoundary.no_covariant_divergence_is_frame_laplacian` |
| C8 | **the rules choose differently; all are reported.** On the standing wave along 𝐞_3 (E² = m² + p², m ≠ 0, p > 0), among planes x³ = constant: the density rule for J⁰ (default) holds where sin(p x³) cos(p x³) = 0 and fails on x³ = π/(4p); the row rule of the phase row holds on every static wall; that of the amplitude row on every wall; that of C3, where here Y^3 = −∂_3J⁰/(2m), on the same planes as the density rule | ⟨n ∇J⁰⟩_0 = 0; ⟨n J⟩_0 = 0; Γ_0 = 0; ⟨n Y⟩_0 = 0 | the failure on x³ = π/(4p) and the vanishing of the spatial current are **proved** (`Jet.dirac_current_vanishes_where_density_slope_does_not`); the full set of planes and the row of C3 are **derived**. On one-nucleus states, the table of section 8 of the reviewed page `qa-q021-boundary-laws` (record `reviews/qa-q021-boundary-laws.md`) compares spheres of ∇J⁰, ∇(ψ†βψ) and Y: for 2p1/2 the spheres of Y differ from those of ∇J⁰ even at Z = 1. **J⁰ remains the default; nothing here approves another** |
| C9 | zero net flux of ∇J⁰ through boxes does not give zero flux at each point of their faces | none given | **proved**, a statement about values: `DiracBoundary.density_net_flux_zero_not_pointwise` |
| C10 | the squared Dirac action paired with ψ† has the value −¼∇²J⁰ on eigenstates, but its equation holds for them only where the electric field or ψ vanishes | none given | **proved**: `DiracBoundary.psi_dagger_squared_value`, `DiracBoundary.psi_dagger_equation_iff` (that the equation is the Euler-Lagrange equation of that action is standard, not proved here). It is therefore not offered as a Dirac density whose amplitude row is ∇J⁰ |
| C11 | large c: where 𝐧·∇J⁰ = 0 for all large c, the limit two-spinor density φ†φ has 𝐧·∇(φ†φ) = 0, under the convergence hypotheses of register S5 | ⟨n ∇J⁰⟩_0 = 0 for all large c gives ⟨n ∇(φ†φ)⟩_0 = 0 | **proved**: `Select.zero_flux_limit`, `Select.zero_flux_limit_moving` (one direction, pointwise) |
| C12 | the amplitude row of ℒ_D vanishes for every c, so the Schrödinger amplitude row is not a limit of Dirac amplitude rows. The Dirac row that has its form is that of C3 with δψ = ½γ⁰ψ: on stationary solutions it is −(1/(4m)) (∇J⁰ + 2𝐬) in the natural units of this section, and −¼ (∇J⁰ + 2𝐬) at every c in atomic units for the density Re ψ†(i∂_t − H)ψ with H = −i c 𝛂·∇ + β c² plus potentials | none given | **derived** from C2 and C3. Convergence of that row to a Schrödinger one, and which Schrödinger density a non-relativistic limit of ℒ_D produces, are not examined |
| C13 | the pages' amplitude row (i = 0), Γ_0,j = −¼ ∇_jΓ_chem with zero flux of Γ_chem, where Γ_chem contains ψ_L†ψ_L + ψ_S†ψ_S | ⟨n ∇Γ_chem⟩_0 = 0 | **proposed**. For Dirac matter that part of Γ_chem does not come from the amplitude row of ℒ_D, which vanishes (C2); on stationary states the row of C3 gives ∇J⁰ + 2𝐬, not ∇J⁰ alone. Zero flux of J⁰, as a selector, is the default (register E2) |
| C14 | a dynamical Maxwell field: its Lagrangian does not vanish on solutions, so a moving region keeps a field term ∫ ∇·(ℒ_F 𝐕) | none given | **derived** in volume form from `BasinInt.hasDerivAt_response_carried`; no Lean statement for the field |

### What the first-order principle selects for a Dirac electron

The setting is Schwinger's form of the action principle asked of a region (a choice, register B5), for one electron in given
potentials, with the first-order density ℒ_D or ℒ_D plus an added density. "Selects" means: asks of a region
something that other regions do not meet.

**The first-order form** is, throughout this table, the integral over the unvaried region of the linearized ℒ_D (on a
box, the flux of the boundary current of ℒ_D, C1). It stays that when a density D is added: the derivative of the
action of ℒ_D + D is asked to equal it. This is the convention of the internal note of D7 ("generator form with the
Dirac currents"), and it is a choice (D2b, D10).

| # | Statement | Status and evidence |
| --- | --- | --- |
| D1 | for ℒ_D the first-order form holds for every family of regions continuous in measure, so it distinguishes none; on a box it is the flux of C1 | **proved** (C5, headlines 2 and 3) |
| D2 | for ℒ_D + D the first-order form holds exactly when the integral of D over the varied regions is stationary: one condition on a net integral | **proved**: `DiracBoundary.first_order_form_iff` |
| D2b | had the derivative of the action of ℒ_D + D been asked to equal the integral over the unvaried region of the linearized ℒ_D + D, the added density's own linear part included, a D that vanishes on the solution on a compact set holding the regions and is smooth in the variation (as in D3 and D6) would ask nothing of any family of regions continuous in measure, and D3, D6 and D7 would fall away | **derived**: the argument of headline 2 applied to the sum; headline 2 itself is proved for ℒ_D only |
| D3 | D = ∂_μJ^μ vanishes on solutions. For the rest solution and the variation −iXψ with the Hermitian X = x³(−iβα³), the derivative of its integral is twice the volume of the unvaried region, so for ℒ_D + D no region of positive volume meets the first-order form, held at ℒ_D's | **proved**: `DiracBoundary.value_on_solution_does_not_fix_condition` |
| D4 | ∂_μJ^μ is odd under time reversal, so asking for a density even under it excludes D3 (not available with a magnetic field). J changes sign under charge conjugation for anticommuting fields; for the commuting spinors of this theory J⁰ = ψ†ψ is unchanged, so it excludes nothing here | **derived**: under ψ(t) → Θψ*(−t), J⁰(t) → J⁰(−t) and 𝐉(t) → −𝐉(−t) |
| D5 | Q^μ = ∂^μ(ψ̄ψ) − i (ψ̄ σ^{μν} D_νψ − (D_νψ)‾ σ^{μν} ψ) vanishes on every solution. It is a gauge-invariant vector with one derivative, and ∂_μQ^μ is even under time reversal and parity | vanishing **proved**: `Gordon.gordon_companion` (Q is −i times its expression). The symmetry statements are **derived**: with D = iγ^μD_μ − m, Q^μ = −i (ψ̄ γ^μ Dψ − conjugate), which transforms as ∂^μ of a scalar |
| D6 | for the rest solution ψ = e^{−imt}(1, 0, 0, 0) and the variation −iXψ with the Hermitian X = x³α³, ∂_μQ^μ changes at first order by 4m. So with ℒ_D + κ ∂_μQ^μ, κ and m nonzero, the derivative of the added integral is 4mκ times the volume of the unvaried region, and no region of positive volume meets the first-order form held at ℒ_D's | **derived**: ∂_μ δQ^μ = −2 Re(ψ̄ D D (−iXψ)) on a solution, with D = iγ^μD_μ − m |
| D7 | so, with the form held at ℒ_D's, covariance, parity, gauge invariance, at most one derivative in the added current and time reversal together still do not fix what is asked of a region from the values of the density on solutions. The internal note `build/handoff/dirac-boundary/DERIVATION.md` (not reviewed, and not under version control) sorts covariant densities by their values on solutions and concludes that they select nothing or ∇(ψ̄ψ)·𝐧 = 0; under its own convention, the one used here, "nothing" holds for ℒ_D, not for every density with the value zero on solutions | **derived** from D2, D3, D5 and D6 |
| D8 | no parity-even covariant bilinear current with at most one derivative has on all solutions of the free equation a divergence that is a non-zero multiple of ∇²J⁰ (C7); the squared action paired with ψ† has the value −¼∇²J⁰ on eigenstates, but the equation the standard variation gives from it (not proved here) holds for Dirac eigenstates only where the electric field or ψ vanishes (C10); zero net flux of ∇J⁰ does not give zero flux pointwise (C9) | as in C7, C9, C10 |
| D9 | a dynamical Maxwell field leaves a boundary-shift term (C14) | **derived** |
| D10 | extending the principle to regions (register B5), holding the first-order form at ℒ_D's when a density is added rather than asking the sum's own linear part (D2, D2b), passing from a net to a pointwise condition, taking basins, and the J⁰ default (register E2) | **choices** |

## 6. Where the two rules choose different surfaces

| Case | Density rule | Row rule, tensor | Row rule, 𝒢 | Lines |
| --- | --- | --- | --- | --- |
| stationary Schrödinger, density S1, row 0 | 𝐧·∇ρ = 0 | the same | ⟨n Γ_0⟩_0 = 0 | S4 |
| the same with ℒ + ∇·(𝐟ρ) | 𝐧·∇ρ = 0 | 𝐧·(−¼∇ρ + 𝐟ρ) = 0 | ⟨n Γ_0⟩_0 = 0 with Γ_0 of A1 | A1, A3, A6 |
| moving wall, density S1, row 0 | 𝐧·∇ρ = 0 | the same | ⟨N Γ_0⟩_0 = 0 | B5 |
| moving wall with ∂_t g(ρ), row 0 | 𝐧·∇ρ = 0 | ¼ 𝐧·∇ρ + u_n ρ g′(ρ) = 0 | ⟨N Γ_0⟩_0 = 0 with Γ_0 of A1 | A7 |
| moving wall, phase row | 𝐧·∇ρ = 0 | u_n = 𝐧·𝐣/ρ | ⟨N J⟩_0 = 0 | B3, B11 |
| translation rows | 𝐧·∇ρ = 0 | σ·𝐧 = 0 if T5 is adopted; otherwise Γ_k^l n_l = 0 (T2) | ⟨n Γ_k⟩_0 = 0 | T1, T7 |
| Dirac, amplitude row | 𝐧·∇J⁰ = 0 (default) | no condition | Γ_0 = 0 | C2 |
| Dirac, phase row | 𝐧·∇J⁰ = 0 (default) | u_n = 𝐧·𝐉/J⁰ | ⟨N J⟩_0 = 0 | C6, C8 |
| Dirac, row of δψ = rγ⁰ψ, stationary | 𝐧·∇J⁰ = 0 (default) | 𝐧·(∇J⁰ + 2𝐬) = 0 | ⟨n Y⟩_0 = 0 | C3, C8 |

For exact Dirac states about one nucleus, the surfaces of several boundary rules are computed and tabulated on the
reviewed page `qa-q021-boundary-laws`; they are not repeated here.

## 7. Many particles and other rows of the pages

| # | Statement | 𝒢 form | Status |
| --- | --- | --- | --- |
| M1 | the pages' Γ_chem = ψ_L†ψ_L + ψ_S†ψ_S + Σ_a (m_e/M_a) ρ_a, called strictly positive | the pages' grade-0 form, not re-derived | **proposed**. It adds the electron-sector density Γ_e to mass-weighted nuclear densities; `AGENTS.md` keeps Γ_e and Γ_MC apart and claims neither strictly positive (an excited one-particle state has nodes: derived) |
| M2 | non-relativistic particles with kinetic terms (m_e/m_s) ½ ∇_sψ*·∇_sψ: amplitude rows with all other coordinates integrated out, summed over species at a common point of one body frame, give −¼∇Γ_MC, Γ_MC = Σ_s (m_e/m_s) ρ_s^(1) ≥ 0 | Σ_j (−¼ ∂_jΓ_MC) γ_j | **derived** as S14, species by species; the common region and frame are choices |
| R1 | transition pair of real eigenstates, one particle: 𝐣_01 = ½(Ψ_1∇Ψ_0 − Ψ_0∇Ψ_1) has ∇·𝐣_01 = (E_1 − E_0) Ψ_0Ψ_1, whence the regional transition charge and the length-velocity difference as surface integrals | ⟨n j_01⟩_0 = 0 on a wall | **derived**. Walls with 𝐧·𝐣_01 = 0 as chromophores: **proposed** |
| R2 | for a real symmetric tensor M, G_M = ½ M^{ab} ∂_aψ* ∂_bψ and K_M = −¼ (ψ* ∂_a(M^{ab} ∂_bψ) + conjugate): G_M − K_M = ¼ ∂_a (M^{ab} ∂_bρ), so n_a M^{ab} ∂_bρ = 0 on a wall gives G_M(Ω) = K_M(Ω) | the pages' form ⟨n M(∇ρ)⟩_0 = 0, not re-derived | **derived**. The wall is not unique: any region with zero net flux of M∇ρ has the equality |
| R3 | stationary states: ∇·𝐣 = 0, so the net flux of the phase row vanishes through every closed surface; for real states 𝐣 = 0 | ⟨∂ J⟩_0 = 0 | **derived** |
| R4 | the orbital coupling to a static magnetic field leaves ρ of a non-degenerate real ground state unchanged at first order, hence also walls that depend differentiably on ρ | none given | **derived**. The responses to electric fields and isotopes, and their numbers: **proposed** |
| R5 | Belinfante mass-energy walls, Compton POVM skin, Witt and osp subspace walls, two-particle cumulant walls, comparisons with ELF, and the scorecard of eleven rules | the pages' forms, not examined | **proposed**, not examined |

## 8. Statements of the two pages that this mapping does not support

1. The wall speed −∂_tΓ_chem/(length of ∇Γ_chem) (B8: a counterexample).
2. "Strictly positive" Γ_chem (M1).
3. The momentum entry −σ plus the Maxwell stress as the polymomentum row (T5, T6).
4. That amplitude rescaling enforces zero flux (B7, A9).
5. That the amplitude row gives −¼∇Γ_chem also for the Dirac part of Γ_chem, ψ_L†ψ_L + ψ_S†ψ_S: the amplitude row of
   ℒ_D vanishes (C2, C13).
6. That the metric flux "uniquely" restores G_M = K_M (R2).
7. That the rows single out a unique universal atom (section 3).
8. A partition of space "around the nuclear attractors": attractors away from nuclei have basins of their own (register E3).

Items 2 and 7 are already named in the audit banner of 4 December 2026 on the published hub page. The two pages carry
review records of their own; this document neither repeats nor revises them, and no number of those two pages is used
here.

## 9. Open

- Whether any of the restrictions of A4 to A7, including that added terms may not depend on the external potential,
  should become a register entry. None is added here, and J⁰ stays the default.
- Whether the weight of the dilation in the virial row should be fixed (V3).
- Which linear part the principle is asked to equal when a density is added (D2, D2b, D10).
- Whether the spin-corrected Dirac row (C3) should be discussed beside the J⁰ default. It is not proposed as a
  replacement.
- What of section 8 should be changed on the pages.
- Lean: the items of `GAPS.md`, section "Polymomentum rows beside Schroedinger, Bader and Dirac".
- Review: an independent review of the words at 901d871 (record `reviews/180-lean-words-2026-12-05.md` in the main
  worktree) covered the annotation words of the new modules and sections 3, 5 and 8 of this document. It asked for
  changes in text only, and passed them (text) at 24cc8a7; its two non-blocking wording points were applied after
  that. It did not cover sections 1, 2, 4, 6, 7 and 9 beyond the lines it names, or the 𝒢 forms. Lines V1 to V3 were
  reviewed separately at 24cc8a7 (`reviews/180-virial-weight-2026-12-05.md`): they hold, and for a row of the
  dilation that review finds the norm-preserving weight 3/2 the right one.
