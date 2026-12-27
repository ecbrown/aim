# Proofs of the field-energy identities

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

To check: `lake exe cache get && lake build` in this directory (Lean and Mathlib versions are pinned). The C build does not use it.
