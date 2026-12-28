<!-- Copyright (C) 2026 Eric C. Brown -->
# Carbon 1s shifts of the fluoromethanes: the charge of an atom is not enough

*28 December 2026, development version of AIM 1.3.0.*

**Result.** The shape of the basins matters, and not only their charges. In CF₄ the four fluorine basins act on the carbon nucleus 7.3 eV more strongly than point charges of the same size would, and the effect of the carbon basin is not proportional to its charge. A model that keeps only the charge of the carbon atom therefore misses the limit that was set for it, as follows.

**The test.** The charge of the carbon atom and the potential of its neighbours, both from AIM basins, were used to predict the carbon 1s shifts of CH₃F, CH₂F₂ and CHF₃. The mean absolute error is 0.60 eV. The limit set beforehand was 0.50 eV, so the prediction failed and AIM does not use it. The same rule with Hirshfeld and Mulliken charges has larger errors. The total electrostatic potential at the nucleus, which needs no atoms, has a much smaller one.

## The question and the rule

The 1s electron of a carbon atom is bound more strongly when the atom has lost valence electrons, and the charges of the neighbours change this further. The usual model (reference 1) for the shift against methane is

shift = *k* *q*(C) + *V*(others) + *l*

Here *q*(C) is the charge of the carbon atom and *V*(others) is the potential at the carbon nucleus of all the other atoms. The model is old, and it has been used before to compare atomic charges, those of Bader's atoms among them.

These points were written down before anything was calculated:

- *k* and *l* come from CH₄ and CF₄ only. The other three molecules are predicted, with nothing left to adjust.
- The potential of the other atoms is that of their nuclei and of the electron density in their basins, not of point charges.
- Hirshfeld and Mulliken charges, taken as point charges, and the total potential at the nucleus are treated by the same rule. The total potential has no separate parts, so a slope and a constant are fitted to it.
- The prediction fails if its mean absolute error is above 0.50 eV, or if both rival charges do better.

The predicted numbers were stored with a checksum before the measured values were looked up. The test was not blind: the values are published, and their rough trend is well known.

## The calculation

Hartree–Fock with the Dyall v2z basis, neutral ground states. The atoms are the zero-flux basins of the electron density, integrated by steepest ascent. All basins converged and no density was left unassigned. The potentials have an estimated error of about 0.001 eV.

| Molecule | *q*(C), e | *V*(others), hartree | *V*(electrons of C), hartree |
|---|---:|---:|---:|
| CH₄ | 0.13379 | 0.11766 | −14.87067 |
| CH₃F | 0.74206 | −0.19201 | −14.46125 |
| CH₂F₂ | 1.38551 | −0.54778 | −14.00205 |
| CHF₃ | 2.08874 | −0.96128 | −13.48118 |
| CF₄ | 2.87730 | −1.43679 | −12.89524 |

The last two columns add up to the total potential at the nucleus. It was also computed directly from the wavefunction, without atoms, and the two agree within 3·10⁻⁶ hartree.

## The comparison

Shifts against CH₄, in eV:

| | CH₃F | CH₂F₂ | CHF₃ | Mean absolute error |
|---|---:|---:|---:|---:|
| Measured (reference 2) | 2.70 | 5.46 | 8.20 | |
| **AIM basins** | 3.38 | 6.19 | 8.58 | **0.60** |
| Hirshfeld charges | 3.70 | 6.59 | 8.90 | 0.94 |
| Mulliken charges | 4.83 | 8.12 | 10.00 | 2.20 |
| Total potential, no atoms | 2.59 | 5.28 | 8.08 | 0.14 |

CF₄ is not a prediction. Its measured shift, 10.95 eV, fixes *k* and *l*.

## Why it failed

This was looked at after the comparison, and it does not change the result.

The model assumes that the potential of the carbon atom's own electrons changes in proportion to the charge of the atom. The basins say that it does not. From CH₄ to each of the other molecules, that potential rises by this much for each electron lost:

| | CH₃F | CH₂F₂ | CHF₃ | CF₄ |
|---|---:|---:|---:|---:|
| Hartree per electron | 0.673 | 0.694 | 0.711 | 0.720 |

A straight line from CH₄ to CF₄ therefore lies 0.78, 0.89 and 0.49 eV too high for the three molecules between them. This accounts for almost all of the difference between the AIM row and the row of the total potential. The charge is one number for a whole basin, and it does not record how the electrons that remain are distributed around the nucleus.

The atoms themselves are not in contradiction with the measurement. The potentials of the basins add up exactly to the total potential, which does well. What failed is the replacement of a basin by its charge.

## What the shape of the basins is worth

The basins were integrated with their full shape, so the potential of the hydrogen or fluorine basins at the carbon nucleus can be compared with that of point charges of the same size at their nuclei:

| | Basins, hartree | Point charges, hartree | Difference, eV |
|---|---:|---:|---:|
| CH₄, four hydrogen atoms | 0.1177 | −0.0652 | 4.98 |
| CF₄, four fluorine atoms | −1.4368 | −1.1702 | −7.26 |

In CH₄ even the sign is different. The differences are as large as the shifts themselves. They are the reason for integrating over the real basins, with their curved walls, instead of assigning charges to nuclei: the basins give the total potential exactly, atom by atom, and the charges alone do not.

### The same atom along the series

The part due to the shape is the potential of the basin at the carbon nucleus less that of a point charge of the same size. For one atom of each kind:

| | Charge of F, e | Shape of F, eV | Charge of H, e | Shape of H, eV |
|---|---:|---:|---:|---:|
| CH₄ | | | −0.033 | 1.24 |
| CH₃F | −0.722 | −0.91 | −0.007 | 1.18 |
| CH₂F₂ | −0.724 | −1.23 | 0.031 | 1.14 |
| CHF₃ | −0.725 | −1.55 | 0.086 | 1.12 |
| CF₄ | −0.719 | −1.81 | | |

The charge of fluorine is constant within 0.006 electrons, and by its charge the atom would be called transferable. The part due to its shape doubles. The C–F distance becomes 5 % shorter along the series, which is far too little to explain this. Hydrogen behaves in the opposite way: its charge changes by 0.12 electrons and the part due to its shape by 10 %. Whether an atom is transferable must therefore be asked of the whole basin, with its surface and all its properties. One number can make a changed atom look the same, or a similar atom look different.

This does not show that the zero-flux basins are the only atoms that could do so. Any division of the density into atoms adds up to the same total potential.

## What this does not show

- Three predicted molecules of one series are a small test.
- The model leaves out the relaxation of the other electrons when the 1s electron is removed. It is hidden in *k* and *l*. Reference 1 corrects for it and finds, with other wavefunctions and with a fit to all points, that Bader's charges for the fluoromethanes do follow the model.
- One basis set was used. A check with multiwavelets was planned only in case the prediction passed, and is not made.
- The rule was not changed after the comparison. A second fit to the same five molecules would not be a prediction.

## References

1. A. E. de Oliveira, P. H. Guadagnini, R. L. A. Haiduke, R. E. Bruns, *J. Phys. Chem. A* **103**, 4918 (1999).
2. W. L. Jolly, K. D. Bomben, C. J. Eyermann, *At. Data Nucl. Data Tables* **31**, 433 (1984). The values were taken from Table 1 of reference 1, which quotes them (CH₄ 290.90, CH₃F 293.60, CH₂F₂ 296.36, CHF₃ 299.10, CF₄ 301.85 eV). The original table was not consulted.
