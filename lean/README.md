# Proofs behind the energies and the atoms

## The field energy

Lean 4 proofs, on Mathlib alone, of the exact identities behind the basin interaction energies (CONVENTIONS.md, Section 3).
Hartree atomic units; `E x s = (s - x) / |s - x|^3` is the field at `s` of a unit point charge at `x`.

| Statement | Theorem |
| --- | --- |
| For `x ≠ y`, the integral over space of `E_x · E_y` is `4π / |x - y|` | `integral_overlap` |
| The field energy of any measurable pair density with finite Coulomb energy, located in the basins, adds up to half that Coulomb energy | `sum_basin_pairField` |
| The field energy of a product density is `E_f · E_g / 8π` at almost every point | `pairField_prod` |
| Identical particles: mean field plus cumulant add up to `(q²/2) ∬ ρ₂ / |x - y|` | `sum_basin_identical` |
| One particle: its hole cancels its mean field at almost every point | `one_particle_cancels` |
| A cumulant written as modes, `Σ c_m X_m ⊗ Y_m`: `Σ c_m E_{X_m} · E_{Y_m} / 8π` at almost every point | `pairField_modes` |
| Two species: `q q' ∬ ρ₂ / |x - y|` | `sum_basin_two_species`, `sum_basin_two_species_split` |
| A density and a point nucleus: `∫ ρ / |x - R|` | `sum_basin_attraction`, `attraction_density` |
| Point nuclei, the self energy of each left out point by point: `½ Σ_{a≠b} Z_a Z_b / R_ab` | `sum_basin_nuclear` |

**Hypotheses.** The Coulomb energies converge absolutely. The basins are a finite measurable partition of space, up to sets of
measure zero. Nothing is assumed about the smoothness of their boundaries, and no surface term appears.

**What is not proved.** That the basins found for a molecule are such a partition; that the integrals converge for a given wave
function; that a pair density has the counts `N(N-1)` or `N N'` (the identities hold for
any); that the mode expansion the code builds equals the cumulant; the sum of all channels as one statement; finite nuclei; coincident nuclei; periodic systems; the Gaunt and Breit channels; the kinetic energy; and anything about the C code, its quadrature
or its rounding, which the test suite covers with numbers.

## The Dirac action and the atoms

`AimProofs/DiracAction.lean` examines the claim that the first-order Dirac action selects the regions bounded by zero-flux surfaces of the
density `ψ†ψ`. The claim is false, so the zero-flux condition on `J^0` that AIM uses is a postulate about the density (CONVENTIONS.md, Section 6).

| Statement | Theorem |
| --- | --- |
| The first variation is the field equations contracted with the variation plus the divergence of a boundary current | `linearised_eq` |
| For real local rescalings `δψ = ε ψ` the surface term is zero for every region, of any shape | `dirac_every_region_closed`, `dirac_every_box_closed` |
| Where the density has a spatial slope at one point, some closed box is not bounded by zero flux | `dirac_closed_not_zeroFlux`, `dirac_claim_false` |
| If all smooth variations are admitted, `ψ = 0` on every face of a closed box whose matrix `γ^0 γ^k` is invertible | `dirac_all_variations_force_zero` |

**What is not proved.** That no other action or class of variations selects such regions: some do, and choosing one is the postulate. Point
nuclei and the Maxwell part of the action are not treated. The wider theory is proved in <https://github.com/ecbrown/QTAIM>.

## Checking

To check: `lake exe cache get && lake build` in this directory (Lean and Mathlib versions are pinned). The C build does not use it.
